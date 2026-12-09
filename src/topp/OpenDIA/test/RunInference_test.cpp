// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------
// inferRun on a synthetic run: the gate (decoys and rejected transfers are not inferred), one window per peak and class,
// the extraction plan (site and null ions), the localization of the true placement when the library placement is
// right and when it is wrong, and the class null ions with decoy residues.
#include <ipf/RunInference.h>

#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/CHEMISTRY/Residue.h>
#include <OpenMS/KERNEL/MSSpectrum.h>
#include <OpenMS/METADATA/Precursor.h>

#include <cmath>
#include <deque>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

using namespace OpenMS;
using namespace OpenMS::OpenDIA;
using namespace OpenMS::OpenDIA::IPF;

namespace
{
  void require(bool condition, const std::string& message)
  {
    if (!condition)
    {
      std::cerr << "OpenDIARunInference_test failed: " << message << '\n';
      throw std::runtime_error(message);
    }
  }

  /// b and y ions (charge 1) of a modified sequence, and the H3PO4 loss of those that hold the phospho.
  std::vector<double> fragments(const std::string& sequence)
  {
    const AASequence s = AASequence::fromString(sequence);
    std::vector<double> out;
    const auto add = [&](const AASequence& part, Residue::ResidueType type)
    {
      const double mz = part.getMZ(1, type);
      out.push_back(mz);
      if (part.toUniModString().find("UniMod:21") != std::string::npos) out.push_back(mz - 97.976896);
    };
    for (Size i = 1; i < s.size(); ++i)
    {
      add(s.getPrefix(i), Residue::BIon);
      add(s.getSuffix(i), Residue::YIon);
    }
    return out;
  }

  /// A peptide of 10 residues with one S, one T and one A. The library places the phospho on S, the truth on S or T.
  struct Peptide
  {
    std::string library, truth;
    std::size_t s = 0, t = 0;
  };

  Peptide peptide(std::mt19937& rng)
  {
    const std::string letters = "GLVIPEDNQ";
    std::string base(9, 'G');
    for (auto& c : base) c = letters[rng() % letters.size()];
    Peptide p;
    p.s = 2 + rng() % 3, p.t = 6 + rng() % 2;
    // The A comes first: with decoy residues the first placement is a decoy placement.
    base[p.s] = 'S', base[p.t] = 'T', base[1] = 'A';
    base += 'K';
    const auto with = [&](std::size_t site) { return base.substr(0, site + 1) + "(UniMod:21)" + base.substr(site + 1); };
    p.library = with(p.s);
    p.truth = with(rng() % 2 ? p.s : p.t);
    return p;
  }
}

int main()
{
  try
  {
    std::mt19937 rng(11077);
    const std::size_t n = 60;
    std::vector<Peptide> peptides;
    for (std::size_t k = 0; k < n; ++k) peptides.push_back(peptide(rng));

    AnalysisLibrary library;
    std::deque<std::string> ids;
    const auto add = [&](const std::string& sequence, bool decoy)
    {
      ids.push_back(std::to_string(library.precursors.size()));
      AnalysisLibrary::Precursor p;
      p.id = ids.back();
      p.sequence = sequence;
      p.charge = 2;
      p.mz = 900.0;
      p.decoy = decoy;
      library.precursors.push_back(p);
      return static_cast<std::uint32_t>(library.precursors.size() - 1);
    };
    RunResult result;
    const auto window = [&](std::uint32_t precursor, double apex, float score)
    {
      RunWindow w;
      w.precursor = precursor;
      w.peak.rt_apex = apex, w.peak.rt_start = apex - 10.0, w.peak.rt_end = apex + 10.0, w.peak.area = 1000.0;
      w.score = score;
      result.windows.push_back(w);
    };
    // Targets (score about 6) with their decoys (score about 0). Precursor 0's T placement is also in the library with
    // a weaker window on the same peak. The last target is a transfer of the cross-run RT pass whose decoy partner
    // scores higher: rejected, not inferred.
    std::vector<double> apex(n);
    std::normal_distribution<double> noise(0.0, 1.0);
    result.transferred.assign(2 * n + 1, 0);
    for (std::size_t k = 0; k < n; ++k)
    {
      apex[k] = 100.0 + 40.0 * static_cast<double>(k);
      const auto target = add(peptides[k].library, false);
      const bool rejected = k + 1 == n;
      window(target, apex[k], static_cast<float>(rejected ? 3.0 : 6.0 + noise(rng)));
      const auto decoy = add("DECOY_" + std::to_string(k), true);
      library.precursors[target].decoy_partner = decoy;
      window(decoy, apex[k] + 5.0, static_cast<float>(rejected ? 5.0 : noise(rng)));
      if (rejected) result.transferred[target] = 1;
    }
    std::string alternative = peptides[0].library;
    alternative.erase(alternative.find("(UniMod:21)"), 11);
    alternative.insert(peptides[0].t + 1, "(UniMod:21)");
    window(add(alternative, false), apex[0], 3.0f);
    // Unmodified targets with decoy-like scores (not inferable): a null share for the peak-group PEPs.
    for (int k = 0; k < 30; ++k)
    {
      const auto target = add("PEPTIDEK", false);
      window(target, 50.0, static_cast<float>(noise(rng)));
      const auto decoy = add("DECOY_null_" + std::to_string(k), true);
      library.precursors[target].decoy_partner = decoy;
      window(decoy, 50.0, static_cast<float>(noise(rng)));
    }
    // Detection fragments: y ions 3 to 8 of the library sequence (some hold the library site).
    for (auto& p : library.precursors)
    {
      if (p.decoy) continue;
      const AASequence s = AASequence::fromString(p.sequence);
      for (Size i = 3; i <= 8; ++i) p.scoring_mz[p.scoring_count++] = s.getSuffix(i).getMZ(1, Residue::YIon);
    }

    // Spectra: one isolation window over all precursors, a scan per second, each target's true fragments with a
    // Gaussian elution (sigma 3 s) and a little noise.
    const SpectrumReplay replay = [&](Interfaces::IMSDataConsumer& consumer, const std::vector<int>&)
    {
      std::mt19937 local(7);
      std::uniform_real_distribution<float> small(0.0f, 20.0f);
      std::vector<std::vector<double>> truth;
      for (const auto& p : peptides) truth.push_back(fragments(p.truth));
      for (double rt = 50.0; rt < apex.back() + 60.0; rt += 1.0)
      {
        MSSpectrum s;
        s.setMSLevel(2);
        s.setRT(rt);
        Precursor pre;
        pre.setMZ(900.0);
        pre.setIsolationWindowLowerOffset(600.0);
        pre.setIsolationWindowUpperOffset(600.0);
        s.setPrecursors({pre});
        for (std::size_t k = 0; k < n; ++k)
        {
          const double d = (rt - apex[k]) / 3.0;
          if (std::abs(d) > 6.0) continue;
          for (double mz : truth[k]) s.push_back(Peak1D(mz, static_cast<float>(10000.0 * std::exp(-0.5 * d * d)) + small(local)));
        }
        s.sortByPosition();
        consumer.consumeSpectrum(s);
      }
    };

    Options options;
    options.extraction_ppm = 10.0;
    std::string log;
    const PeptidoformEnumerator enumerator(options.peptidoforms);
    const RunInference out = inferRun(library, result, enumerator, options, replay, [&](const std::string& line) { log = line; });

    // Gate and one window per peak and class: the n - 1 accepted targets; not the rejected transfer, the decoys or the
    // weaker window of precursor 0's other placement.
    require(out.windows.size() == n - 1 && log.find("rejected_transfers=1 ") != std::string::npos,
            "windows " + std::to_string(out.windows.size()) + ": " + log);
    require(std::isnan(peakGroupPEPs(library, result)[2 * (n - 1)]), "a rejected transfer has no peak-group PEP");
    for (const auto& w : out.windows)
    {
      require(!library.precursors[w.precursor].decoy, "a decoy is inferred");
      require(w.precursor != 2 * (n - 1), "the rejected transfer is inferred");
      require(w.precursor < 2 * n, "the weaker window of the same peak and class is inferred");
    }
    require(out.target_ions > 0 && out.null_ions > 0 && log.find("windows_without_null_ions=0 ") != std::string::npos,
            "site and null ions: " + log);
    // Localization: the true placement wins, also where the library placement is wrong.
    std::size_t right = 0, wrong_library = 0, total_wrong_library = 0;
    for (const auto& w : out.windows)
    {
      const std::size_t k = w.precursor / 2;
      const IsomerClass cls = enumerator.build(library.precursors[w.precursor].sequence, 2);
      const std::size_t site = peptides[k].truth == peptides[k].library ? peptides[k].s : peptides[k].t;
      std::size_t h = 0;
      while (h < cls.hypotheses.size() && !(cls.hypotheses[h].sites.size() == 1 && cls.hypotheses[h].sites[0] == site)) ++h;
      require(h < cls.hypotheses.size(), "true hypothesis");
      const bool best = std::max_element(w.posterior.begin(), w.posterior.end()) - w.posterior.begin() == static_cast<std::ptrdiff_t>(h);
      right += best;
      if (peptides[k].truth != peptides[k].library) ++total_wrong_library, wrong_library += best;
    }
    require(total_wrong_library > 5 && wrong_library == total_wrong_library, "true site with a wrong library placement: " +
            std::to_string(wrong_library) + " of " + std::to_string(total_wrong_library));
    require(right == out.windows.size(), "true site: " + std::to_string(right) + " of " + std::to_string(out.windows.size()));

    // Decoy residues (A): every class keeps its null ions (the template is a non-decoy placement).
    Options decoy = options;
    decoy.peptidoforms.decoy_residues = "A";
    const PeptidoformEnumerator decoy_enumerator(decoy.peptidoforms);
    const RunInference with_decoys = inferRun(library, result, decoy_enumerator, decoy, replay, [&](const std::string& line) { log = line; });
    require(with_decoys.windows.size() == n - 1 && log.find("windows_without_null_ions=0 ") != std::string::npos,
            "null ions with decoy residues: " + log);
  }
  catch (const std::exception& e)
  {
    std::cerr << "FAILED: " << e.what() << '\n';
    return 1;
  }
  std::cout << "OpenDIARunInference_test passed\n";
  return 0;
}
