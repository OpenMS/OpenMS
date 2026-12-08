// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#include <ipf/Peptidoforms.h>

#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/CONCEPT/Exception.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace OpenMS;
using namespace OpenMS::OpenDIA::IPF;

namespace
{
  void require(bool condition, const std::string& message)
  {
    if (!condition) throw std::runtime_error(message);
  }
  bool near(double a, double b, double tol) { return std::abs(a - b) <= tol; }
  double bIon(const std::string& sequence, std::size_t k)
  {
    return AASequence::fromString(sequence).getPrefix(k).getMonoWeight(Residue::BIon, 1);
  }
  double yIon(const std::string& sequence, std::size_t k)
  {
    return AASequence::fromString(sequence).getSuffix(k).getMonoWeight(Residue::YIon, 1);
  }
  const SiteIon* findIon(const IsomerClass& c, double mz)
  {
    for (const SiteIon& ion : c.ions)
      if (near(ion.mz, mz, 1e-4)) return &ion;
    return nullptr;
  }
}

int main()
{
  try
  {
    const PeptidoformEnumerator phospho{PeptidoformOptions{}};

    // One phosphate on S or T: two hypotheses, only b4 and y5 (and their losses) are site-determining.
    const IsomerClass c = phospho.build("PEPS(UniMod:21)TIDEK", 2);
    require(c.inferable, "PEPSTIDEK class is inferable");
    require(c.hypotheses.size() == 2 && c.placements == 2, "two placements");
    require(c.hypotheses[0].sequence == "PEPS(UniMod:21)TIDEK" && c.hypotheses[1].sequence == "PEPST(UniMod:21)IDEK",
            "hypothesis sequences: " + c.hypotheses[0].sequence + " " + c.hypotheses[1].sequence);
    require(c.hypotheses[0].sites == std::vector<std::uint16_t>{3} && !c.hypotheses[0].decoy, "hypothesis sites");
    require(c.library_hypothesis == 0, "library hypothesis");
    require(c.ions.size() == 6, "six site-determining ions, got " + std::to_string(c.ions.size()));
    require(std::is_sorted(c.ions.begin(), c.ions.end(), [](const SiteIon& a, const SiteIon& b) { return a.mz < b.mz; }),
            "ions sorted by m/z");
    const double h3po4 = 97.976896;
    const SiteIon* b4p = findIon(c, bIon("PEPS(UniMod:21)TIDEK", 4));
    const SiteIon* b4 = findIon(c, bIon("PEPSTIDEK", 4));
    const SiteIon* b4l = findIon(c, bIon("PEPS(UniMod:21)TIDEK", 4) - h3po4);
    const SiteIon* y5p = findIon(c, yIon("PEPST(UniMod:21)IDEK", 5));
    const SiteIon* y5 = findIon(c, yIon("PEPSTIDEK", 5));
    const SiteIon* y5l = findIon(c, yIon("PEPST(UniMod:21)IDEK", 5) - h3po4);
    require(b4p && b4p->support == 1 && b4p->type == 'b' && b4p->ordinal == 4 && !b4p->loss, "phospho b4 supports S4");
    require(b4 && b4->support == 2, "plain b4 supports T5");
    require(b4l && b4l->support == 1 && b4l->loss, "b4 - H3PO4 supports S4");
    require(y5p && y5p->support == 2 && y5p->type == 'y' && y5p->ordinal == 5, "phospho y5 supports T5");
    require(y5 && y5->support == 1, "plain y5 supports S4");
    require(y5l && y5l->support == 2 && y5l->loss, "y5 - H3PO4 supports T5");

    // The class key does not depend on the placement; the library hypothesis does.
    const IsomerClass c2 = phospho.build("PEPST(UniMod:21)IDEK", 2);
    require(c2.key == c.key && c2.library_hypothesis == 1, "same class, other library hypothesis");
    require(phospho.build("PEPS(UniMod:21)TIDEK", 3).key != c.key, "charge is part of the key");

    // Charge 3 adds 2+ ions.
    const IsomerClass c3 = phospho.build("PEPS(UniMod:21)TIDEK", 3);
    require(c3.ions.size() > c.ions.size(), "2+ ions at precursor charge 3");
    require(std::any_of(c3.ions.begin(), c3.ions.end(), [](const SiteIon& i) { return i.charge == 2; }), "a 2+ ion");

    // No neutral losses.
    PeptidoformOptions no_loss;
    no_loss.neutral_losses = false;
    require(PeptidoformEnumerator(no_loss).build("PEPS(UniMod:21)TIDEK", 2).ions.size() == 4, "four ions without losses");

    // An unmodified peptide is not inferable.
    const IsomerClass plain = phospho.build("PEPTIDEK", 2);
    require(!plain.inferable && plain.hypotheses.size() == 1 && plain.library_hypothesis == 0, "unmodified peptide");

    // Other modifications stay and block their residue.
    const IsomerClass ox = phospho.build("M(UniMod:35)S(UniMod:21)ATK", 2);
    require(ox.hypotheses.size() == 2, "S and T, not M");
    for (const auto& h : ox.hypotheses) require(h.sequence.rfind("M(UniMod:35)", 0) == 0, "oxidation kept: " + h.sequence);
    require(phospho.build("S(UniMod:21)C(UniMod:4)K", 2).hypotheses.size() == 1, "carbamidomethyl C is not a site");

    // Two phosphates on three sites: C(3,2) = 3.
    const IsomerClass two = phospho.build("S(UniMod:21)S(UniMod:21)SGGK", 2);
    require(two.hypotheses.size() == 3 && two.library_hypothesis == 0, "two of three sites");
    require(two.hypotheses[2].sites == (std::vector<std::uint16_t>{1, 2}), "last placement S2 S3");

    // The cap.
    PeptidoformOptions capped;
    capped.max_alternatives = 2;
    const IsomerClass big = PeptidoformEnumerator(capped).build("S(UniMod:21)S(UniMod:21)SGGK", 2);
    require(!big.inferable && big.hypotheses.empty() && big.placements == 3, "class above the cap");

    // Decoy placements.
    PeptidoformOptions decoy;
    decoy.decoy_residues = "A";
    const IsomerClass d = PeptidoformEnumerator(decoy).build("PAS(UniMod:21)GK", 2);
    require(d.hypotheses.size() == 2 && d.hypotheses[0].decoy && !d.hypotheses[1].decoy, "one decoy placement on A");
    require(d.library_hypothesis == 1 && d.inferable, "decoy class");
    // Its first hypothesis is a decoy label (UniMod:21 on A does not parse): the class null ions come from the real one,
    // PAS(UniMod:21)GK pseudo-reversed.
    const std::vector<double> decoy_null = PeptidoformEnumerator(decoy).classNullIons(d, 2);
    const std::vector<double> reversed_null = PeptidoformEnumerator(decoy).nullIons("GS(UniMod:21)APK", "PAS(UniMod:21)GK", 2, {});
    require(!decoy_null.empty(), "null ions of a class whose first hypothesis is a decoy");
    require(reversed_null.size() > std::max<std::size_t>(8, d.ions.size()) || decoy_null == reversed_null,
            "decoy class null ions from the reversed real hypothesis");

    // Placements with no room left: 6 phosphates on 6 sites have one placement (the search stops dead branches).
    const IsomerClass full = phospho.build("S(UniMod:21)S(UniMod:21)S(UniMod:21)S(UniMod:21)S(UniMod:21)S(UniMod:21)GK", 2);
    require(full.placements == 1 && full.hypotheses.size() == 1, "one placement when every site is taken");

    // Merge: a very wide merge window makes every ion shared.
    PeptidoformOptions wide;
    wide.merge_ppm = 1e6;
    require(!PeptidoformEnumerator(wide).build("PEPS(UniMod:21)TIDEK", 2).inferable, "all ions merged");

    // Null ions avoid the target ions and the excluded fragments.
    const std::vector<double> exclude{bIon("EDITS(UniMod:21)PEPK", 3)};
    const std::vector<double> null = phospho.nullIons("EDITS(UniMod:21)PEPK", "PEPS(UniMod:21)TIDEK", 2, exclude);
    require(!null.empty(), "null ions exist");
    require(std::is_sorted(null.begin(), null.end()) && std::adjacent_find(null.begin(), null.end()) == null.end(), "null ions sorted, distinct");
    const double target_b4 = bIon("PEPS(UniMod:21)TIDEK", 4);
    for (double mz : null)
    {
      require(std::abs(mz - exclude[0]) > exclude[0] * 1e-5, "excluded fragment removed");
      require(std::abs(mz - target_b4) > target_b4 * 1e-5, "target ion removed");
    }

    // Class null ions: deterministic, not target ions, capped.
    const std::vector<double> class_null = phospho.classNullIons(c, 2);
    require(!class_null.empty() && class_null.size() <= std::max<std::size_t>(8, c.ions.size()), "class null ions capped");
    require(class_null == phospho.classNullIons(c2, 2), "class null ions do not depend on the library placement");
    for (double mz : class_null) require(std::abs(mz - target_b4) > target_b4 * 1e-5, "class null ions avoid target ions");

    // A residue-specific N-terminal modification (pyro-glu on Q) does not parse after a full reversal: the N-terminal
    // residue stays in place and the class keeps its null ions (both notations).
    for (const std::string sequence : {".(UniMod:28)QS(UniMod:21)TPEK", "Q(UniMod:28)S(UniMod:21)TPEK"})
    {
      const IsomerClass pyro = phospho.build(sequence, 2);
      require(pyro.inferable && !phospho.classNullIons(pyro, 2).empty(), "null ions with an N-terminal pyro-glu: " + sequence);
    }

    // Bad settings.
    bool threw = false;
    try { PeptidoformOptions o; o.modifications = {"NoSuchMod (S)"}; PeptidoformEnumerator e(o); }
    catch (const Exception::BaseException&) { threw = true; }
    require(threw, "unknown modification throws");
    threw = false;
    try { PeptidoformOptions o; o.max_alternatives = 65; PeptidoformEnumerator e(o); }
    catch (const Exception::BaseException&) { threw = true; }
    require(threw, "max_alternatives above 64 throws");
  }
  catch (const std::exception& e)
  {
    std::cerr << "FAILED: " << e.what() << '\n';
    return 1;
  }
  std::cout << "OpenDIAPeptidoforms_test passed\n";
  return 0;
}
