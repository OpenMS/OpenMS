// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>

///////////////////////////
#include "NuXLLabelFreeQuantification.h"
///////////////////////////

#include <OpenMS/CHEMISTRY/ISOTOPEDISTRIBUTION/CoarseIsotopePatternGenerator.h>
#include <OpenMS/CHEMISTRY/ISOTOPEDISTRIBUTION/IsotopeDistribution.h>
#include <OpenMS/CHEMISTRY/ModificationsDB.h>
#include <OpenMS/CHEMISTRY/ResidueModification.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/KERNEL/FeatureMap.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/METADATA/PeptideIdentification.h>
#include <OpenMS/METADATA/ProteinIdentification.h>

#include <cmath>

using namespace OpenMS;
using namespace std;

namespace
{
  // U-H2O and C-NH3: the same sum formula
  const NuXLLabelFreeQuantification::AdductFormulas FORMULAS{
    {"U-H2O", EmpiricalFormula("C9H11N2O8P")}, {"C-NH3", EmpiricalFormula("C9H11N2O8P")}, {"U", EmpiricalFormula("C9H13N2O9P")}, {"none", EmpiricalFormula()}};

  PeptideHit hit(const string& sequence, const string& adduct, int charge = 2, bool decoy = false)
  {
    PeptideHit h(10.0, 1, charge, AASequence::fromString(sequence));
    h.setMetaValue("NuXL:NA", adduct);
    h.setMetaValue("target_decoy", decoy ? "decoy" : "target");
    PeptideEvidence evidence;
    evidence.setProteinAccession("P1");
    h.addPeptideEvidence(evidence);
    return h;
  }

  PeptideIdentification psm(const PeptideHit& h, double rt, const string& native_id)
  {
    PeptideIdentification pid;
    pid.setIdentifier("run");
    pid.setRT(rt);
    pid.setMZ(NuXLLabelFreeQuantification::precursorSequence(h, FORMULAS).getMZ(h.getCharge()));
    pid.setScoreType("NuXL:score");
    pid.setHigherScoreBetter(true);
    pid.setMetaValue("spectrum_reference", native_id);
    pid.getHits().push_back(h);
    return pid;
  }

  // MS1 spectra every second from 0 to 300 s: the isotopes of @p seq at charge 2, eluting at 150 s (sigma 5 s), and a
  // constant peak elsewhere
  MSExperiment ms1(const AASequence& seq)
  {
    const int charge = 2;
    const double mz = seq.getMZ(charge);
    const IsotopeDistribution iso = seq.getFormula(Residue::Full, 0).getIsotopeDistribution(CoarseIsotopePatternGenerator(4));
    MSExperiment run;
    for (int i = 0; i <= 300; ++i)
    {
      MSSpectrum s;
      s.setMSLevel(1);
      s.setRT(i);
      s.setNativeID("scan=" + to_string(1000 + i));
      const double elution = 1e7 * exp(-0.5 * pow((i - 150.0) / 5.0, 2));
      s.push_back(Peak1D(300.0, 1000.0));
      for (Size k = 0; k < iso.size(); ++k)
      {
        if (elution * iso[k].getIntensity() > 1.0) s.push_back(Peak1D(mz + k * Constants::C13C12_MASSDIFF_U / charge, elution * iso[k].getIntensity()));
      }
      s.push_back(Peak1D(1500.0, 1000.0));
      s.sortByPosition();
      run.addSpectrum(s);
    }
    return run;
  }
}

START_TEST(NuXLLabelFreeQuantification, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

START_SECTION(static AASequence precursorSequence(const PeptideHit& hit, const AdductFormulas& adduct_formulas))
{
  // the adduct on the C-terminus, with the mass and the formula of the precursor
  const AASequence xl = NuXLLabelFreeQuantification::precursorSequence(hit("PEPTIDEK", "U-H2O"), FORMULAS);
  TEST_EQUAL(xl.hasCTerminalModification(), true)
  TEST_REAL_SIMILAR(xl.getMonoWeight(), AASequence::fromString("PEPTIDEK").getMonoWeight() + EmpiricalFormula("C9H11N2O8P").getMonoWeight())
  TEST_EQUAL(xl.getFormula() == AASequence::fromString("PEPTIDEK").getFormula() + EmpiricalFormula("C9H11N2O8P"), true)
  // the same formula: the same precursor; another one: another
  TEST_EQUAL(NuXLLabelFreeQuantification::precursorSequence(hit("PEPTIDEK", "C-NH3"), FORMULAS) == xl, true)
  TEST_EQUAL(NuXLLabelFreeQuantification::precursorSequence(hit("PEPTIDEK", "U"), FORMULAS) == xl, false)
  // no adduct: the sequence
  TEST_EQUAL(NuXLLabelFreeQuantification::precursorSequence(hit("PEPTIDEK", ""), FORMULAS), AASequence::fromString("PEPTIDEK"))
  TEST_EQUAL(NuXLLabelFreeQuantification::precursorSequence(hit("PEPTIDEK", "none"), FORMULAS), AASequence::fromString("PEPTIDEK"))
  // a modified C-terminus: on the N-terminus; both termini modified: on the first unmodified residue
  const AASequence n_term = NuXLLabelFreeQuantification::precursorSequence(hit("PEPTIDEK.(Amidated)", "U-H2O"), FORMULAS);
  TEST_EQUAL(n_term.hasNTerminalModification(), true)
  TEST_REAL_SIMILAR(n_term.getMonoWeight(), AASequence::fromString("PEPTIDEK.(Amidated)").getMonoWeight() + EmpiricalFormula("C9H11N2O8P").getMonoWeight())
  const AASequence residue = NuXLLabelFreeQuantification::precursorSequence(hit(".(Acetyl)PEPTIDEK.(Amidated)", "U-H2O"), FORMULAS);
  TEST_EQUAL(residue[0].isModified(), true)
  TEST_REAL_SIMILAR(residue.getMonoWeight(), AASequence::fromString(".(Acetyl)PEPTIDEK.(Amidated)").getMonoWeight() + EmpiricalFormula("C9H11N2O8P").getMonoWeight())
  // an adduct without a formula
  TEST_EXCEPTION(Exception::ElementNotFound, NuXLLabelFreeQuantification::precursorSequence(hit("PEPTIDEK", "UU"), FORMULAS))

  // a localized cross-link: its adduct, a modification of the residue, is taken off (a modification it was folded with
  // stays), so that it is the same precursor as the unlocalized one
  const auto localized = [](const string& sequence, Size position, const string& id, const string& formula)
  {
    PeptideHit h = hit(sequence, "U-H2O");
    AASequence seq = h.getSequence();
    ResidueModification definition;
    definition.setId(id);
    definition.setOrigin(seq[position].getOneLetterCode()[0]);
    definition.setTermSpecificity(ResidueModification::ANYWHERE);
    definition.setFullId();
    definition.setDiffFormula(EmpiricalFormula(formula));
    definition.setDiffMonoMass(EmpiricalFormula(formula).getMonoWeight());
    definition.setDiffAverageMass(EmpiricalFormula(formula).getAverageWeight());
    seq.setModification(position, ModificationsDB::getInstance()->registerDefinition(definition));
    h.setSequence(seq);
    h.setMetaValue("CalcMass", NuXLLabelFreeQuantification::precursorSequence(hit(sequence, "U-H2O"), FORMULAS).getMZ(2));
    return h;
  };
  TEST_EQUAL(NuXLLabelFreeQuantification::precursorSequence(localized("PEPTIDEK", 7, "NuXL:U-H2O", "C9H11N2O8P"), FORMULAS) == xl, true)
  const PeptideHit folded = localized("PEPTM(Oxidation)IDEK", 4, "NuXL:U-H2O~Oxidation", "C9H11N2O9P");
  TEST_EQUAL(NuXLLabelFreeQuantification::precursorSequence(folded, FORMULAS) ==
             NuXLLabelFreeQuantification::precursorSequence(hit("PEPTM(Oxidation)IDEK", "U-H2O"), FORMULAS), true)
  TEST_EQUAL(NuXLLabelFreeQuantification::precursorSequence(folded, FORMULAS)[4].getModificationName(), "Oxidation")
  // an adduct kept as a mass delta is not taken off: not the search's precursor m/z (on E: "NuXL:U-H2O" above is on K,
  // which the mass would find)
  PeptideHit mass_delta = hit("PEPTIDEK", "U-H2O");
  AASequence with_delta = mass_delta.getSequence();
  with_delta.setModificationByDiffMonoMass(1, EmpiricalFormula("C9H11N2O8P").getMonoWeight());
  TEST_EQUAL(with_delta[1].isModified(), true)
  mass_delta.setSequence(with_delta);
  mass_delta.setMetaValue("CalcMass", xl.getMZ(2));
  TEST_EQUAL(NuXLLabelFreeQuantification::precursorSequence(mass_delta, FORMULAS).empty(), true)
}
END_SECTION

START_SECTION(static Quantifications quantify(const PeptideIdentificationList& peptide_ids, const std::vector<ProteinIdentification>& proteins, MSExperiment&& ms1, const AdductFormulas& adduct_formulas, const Settings& settings, FeatureMap* features = nullptr))
{
  vector<ProteinIdentification> proteins(1);
  proteins[0].setIdentifier("run");
  proteins[0].getHits().push_back(ProteinHit(0.0, 1, "P1", "PEPTIDEKPEPTIDEK"));

  const PeptideHit xl = hit("PEPTIDEK", "U-H2O");
  PeptideIdentificationList ids;
  ids.push_back(psm(xl, 148.0, "scan=1"));
  ids.push_back(psm(hit("PEPTIDEK", "C-NH3"), 152.0, "scan=2")); // the same precursor
  ids.push_back(psm(hit("PEPTIDEK", "U-H2O", 2, true), 150.0, "scan=3")); // a decoy: not quantified
  ids.push_back(psm(hit("PEPTIDEK", "U-H2O", 3), 151.0, "scan=4")); // charge 3: no signal

  FeatureMap features;
  const auto quant = NuXLLabelFreeQuantification::quantify(ids, proteins, ms1(NuXLLabelFreeQuantification::precursorSequence(xl, FORMULAS)), FORMULAS,
                                                           NuXLLabelFreeQuantification::Settings(), &features);
  TEST_EQUAL(quant.size(), 2)
  TEST_EQUAL(quant.count("scan=1"), 1)
  TEST_EQUAL(quant.count("scan=2"), 1)
  TEST_EQUAL(quant.count("scan=3"), 0)
  TEST_EQUAL(quant.count("scan=4"), 0)
  if (quant.size() == 2)
  {
    TEST_REAL_SIMILAR(quant.at("scan=1"), quant.at("scan=2"))
    TEST_EQUAL(quant.at("scan=1") > 1e7, true) // the area of the eluting isotopes
  }
  ABORT_IF(features.empty())
  TEST_REAL_SIMILAR(features[0].getRT(), 150.0)

  // nothing to quantify
  TEST_EQUAL(NuXLLabelFreeQuantification::quantify(PeptideIdentificationList(), proteins, MSExperiment(), FORMULAS,
                                                   NuXLLabelFreeQuantification::Settings()).empty(), true)
}
END_SECTION

START_SECTION(static Size annotate(PeptideIdentificationList& peptide_ids, const Quantifications& quantifications))
{
  PeptideIdentificationList ids;
  ids.push_back(psm(hit("PEPTIDEK", "U-H2O"), 148.0, "scan=1"));
  ids.back().getHits().push_back(hit("PEPTIDER", ""));
  ids.push_back(psm(hit("PEPTIDEK", "U-H2O"), 260.0, "scan=2"));
  const Size annotated = NuXLLabelFreeQuantification::annotate(ids, {{"scan=1", 1234.5}});
  TEST_EQUAL(annotated, 1)
  TEST_REAL_SIMILAR(ids[0].getHits()[0].getMetaValue(NuXLLabelFreeQuantification::INTENSITY), 1234.5)
  TEST_REAL_SIMILAR(ids[0].getHits()[1].getMetaValue(NuXLLabelFreeQuantification::INTENSITY), 1234.5)
  TEST_EQUAL(ids[1].getHits()[0].metaValueExists(NuXLLabelFreeQuantification::INTENSITY), false)
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
END_TEST
