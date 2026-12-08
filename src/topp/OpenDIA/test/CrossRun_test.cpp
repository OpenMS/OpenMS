// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#include <ipf/CrossRun.h>
#include <ipf/RunInference.h>

#include <cmath>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

using namespace OpenMS::OpenDIA::IPF;

namespace
{
  void require(bool condition, const std::string& message)
  {
    if (!condition) throw std::runtime_error(message);
  }
  double normal(std::mt19937& rng)
  {
    const double u = (rng() + 0.5) / 4294967296.0, v = (rng() + 0.5) / 4294967296.0;
    return std::sqrt(-2.0 * std::log(u)) * std::cos(6.283185307179586 * v);
  }
}

int main()
{
  try
  {
    const PeptidoformEnumerator enumerator{PeptidoformOptions{}};
    const IsomerClass cls = enumerator.build("PEPS(UniMod:21)TIDEK", 2);
    const std::size_t n_ions = cls.ions.size();
    std::size_t s_ion = 0;  // an ion that only hypothesis 0 (S4) produces
    while (cls.ions[s_ion].support != 1) ++s_ion;
    const std::size_t n_null = 8;

    // The posterior helper: ions above max_ion_pep are not evidence.
    std::vector<float> flat(n_ions, 1.0f), one(n_ions, 1.0f);
    one[s_ion] = 0.01f;
    require(std::abs(windowPosteriors(0.01f, cls, flat, 0.6)[0] - windowPosteriors(0.01f, cls, flat, 0.6)[1]) < 1e-6f, "no evidence");
    require(windowPosteriors(0.01f, cls, one, 0.6)[0] > 0.98f, "a confident S4 ion localizes S4");
    // PEP 1 is the missing value: not evidence, also when max_ion_pep is 1.
    require(windowPosteriors(0.01f, cls, flat, 1.0) == windowPosteriors(0.01f, cls, flat, 0.6), "a missing ion is not evidence");
    require(evidenceCount(flat, 1.0) == 0 && evidenceCount(one, 0.6) == 1, "evidence count");

    // Background: 6 runs x 200 windows of other classes (keys differ) with null-like site and null z, so that the
    // experiment-level fit has data. Class of interest: one window per run at library RT 50.
    std::mt19937 rng(11);
    std::vector<RunInference> runs(6);
    for (std::size_t r = 0; r < runs.size(); ++r)
    {
      RunInference& run = runs[r];
      run.class_keys.push_back(cls.key);
      run.class_precursor.push_back(0);
      for (int k = 0; k < 200; ++k)
      {
        run.class_keys.push_back("background" + std::to_string(k));
        run.class_precursor.push_back(0);
        WindowInference w;
        w.isomer_class = static_cast<std::uint32_t>(k + 1);
        w.peakgroup_pep = 0.01f;
        w.library_rt = static_cast<float>(10 + k);
        w.ion_pep.assign(n_ions, 1.0f);
        w.measured = true;
        // Half the background site ions are present (z ~ 4), half absent (z ~ N(0, 1)); nulls N(0, 1).
        for (std::size_t i = 0; i < n_ions; ++i) w.site_z.push_back(static_cast<float>(i % 2 ? normal(rng) : 4.0 + normal(rng)));
        for (std::size_t i = 0; i < n_null; ++i) w.null_z.push_back(static_cast<float>(normal(rng)));
        w.posterior = windowPosteriors(w.peakgroup_pep, cls, w.ion_pep, 0.6);
        run.windows.push_back(w);
      }
      // The class of interest: the S4 ion is moderate (z 1.8) in every run, all other ions and nulls are at 0.
      WindowInference w;
      w.isomer_class = 0;
      w.peakgroup_pep = 0.01f;
      w.library_rt = 50.0f + 0.1f * static_cast<float>(r);
      w.ion_pep.assign(n_ions, 1.0f);
      w.measured = true;
      w.site_z.assign(n_ions, 0.0f);
      w.site_z[s_ion] = 1.8f;
      w.null_z.assign(n_null, 0.0f);
      w.posterior = windowPosteriors(w.peakgroup_pep, cls, w.ion_pep, 0.6);
      run.windows.push_back(w);
    }
    std::unordered_map<std::string, IsomerClass> classes{{cls.key, cls}};
    for (int k = 0; k < 200; ++k) classes.emplace("background" + std::to_string(k), cls);
    std::vector<RunInference*> pointers;
    for (auto& r : runs) pointers.push_back(&r);
    Options options;
    options.align_tolerance = 1.0;
    const CrossRunSummary summary = transferAcrossRuns(pointers, classes, options);
    require(summary.fit_site > 0 && summary.fit_null > 0, "experiment-level fit");
    // Six runs at z 1.8 combine to 1.8 x sqrt(6) = 4.4: the S4 ion becomes evidence in every run.
    for (auto& r : runs)
    {
      const auto& w = r.windows.back();
      require(w.posterior_xrun[0] > 0.9f && w.posterior[0] < 0.6f, "replicated moderate evidence localizes S4: " + std::to_string(w.posterior_xrun[0]));
      require(w.ions_used_xrun >= 1 && evidenceCount(w.ion_pep, options.max_ion_pep) == 0, "ions used: those of the reported posterior");
    }
    require(summary.links >= 15 && summary.windows_with_transfer >= 6, "links among the six runs");

    // Without links (tolerance tiny) one run's z 1.8 alone is not enough.
    for (auto& r : runs)
      for (auto& w : r.windows) w.posterior_xrun.clear();
    options.align_tolerance = 0.01;
    transferAcrossRuns(pointers, classes, options);
    for (auto& r : runs) require(r.windows.back().posterior_xrun[0] < 0.9f, "a single run's moderate evidence stays weak");

    // propagate off: no links, the same experiment-level model on each window alone.
    for (auto& r : runs)
      for (auto& w : r.windows) w.posterior_xrun.clear();
    options.align_tolerance = 1.0;
    options.propagate = false;
    const CrossRunSummary alone = transferAcrossRuns(pointers, classes, options);
    require(alone.links == 0 && alone.windows_with_transfer == 0 && alone.fit_site > 0, "propagate off: no links, a fit");
    for (auto& r : runs) require(!r.windows.back().posterior_xrun.empty() && r.windows.back().posterior_xrun[0] < 0.9f, "propagate off: no transfer");
    options.propagate = true;

    // Sources above transfer_pep (peak-group PEP) are not used.
    for (auto& r : runs)
      for (auto& w : r.windows) w.posterior_xrun.clear();
    options.align_tolerance = 1.0;
    options.transfer_pep = 0.001;
    transferAcrossRuns(pointers, classes, options);
    for (auto& r : runs) require(r.windows.back().posterior_xrun[0] < 0.9f, "sources above transfer_pep are not used");

    // An unmeasured window without links keeps its within-run posteriors.
    runs[0].windows.back().measured = false;
    runs[0].windows.back().library_rt = 500.0f;
    for (auto& r : runs)
      for (auto& w : r.windows) w.posterior_xrun.clear();
    options.transfer_pep = 0.5;
    transferAcrossRuns(pointers, classes, options);
    require(runs[0].windows.back().posterior_xrun == runs[0].windows.back().posterior, "no evidence set: within-run posteriors");

    // A second call replaces every earlier result: a linked transfer, then (without clearing) run 0's window loses its
    // evidence set and must not keep the transferred posteriors.
    runs[0].windows.back().measured = true;
    runs[0].windows.back().library_rt = 50.0f;
    transferAcrossRuns(pointers, classes, options);
    require(runs[0].windows.back().posterior_xrun[0] > 0.9f, "linked again");
    runs[0].windows.back().measured = false;
    runs[0].windows.back().library_rt = 500.0f;
    transferAcrossRuns(pointers, classes, options);
    require(runs[0].windows.back().posterior_xrun == runs[0].windows.back().posterior, "no stale transferred posteriors");

    // Peak-group PEPs with cross-run RT transfers (the transfer TDC boundary). 300 native pairs and 300 transferred
    // pairs; transfers score on another scale (their own pass). Transfer 0 scores high but its decoy partner higher: the
    // transfer TDC rejects it, so it gets no PEP (not inferred, no donor). Transfer 1 beats its decoy: a PEP of its own fit.
    {
      OpenMS::OpenDIA::AnalysisLibrary lib;
      OpenMS::OpenDIA::RunResult result;
      const std::size_t pairs = 300;
      lib.precursors.resize(4 * pairs);
      result.transferred.assign(4 * pairs, 0);
      std::mt19937 g(5);
      for (std::size_t k = 0; k < 2 * pairs; ++k)
      {
        const bool transfer = k >= pairs;
        const auto t = static_cast<std::uint32_t>(2 * k), d = static_cast<std::uint32_t>(2 * k + 1);
        lib.precursors[t].decoy_partner = d;
        lib.precursors[d].decoy = true;
        result.transferred[t] = transfer;
        OpenMS::OpenDIA::RunWindow wt, wd;
        wt.precursor = t, wd.precursor = d;
        const double shift = transfer ? 20.0 : 0.0;
        wt.score = static_cast<float>(shift + (k % 2 ? 4.0 : 0.0) + normal(g));
        wd.score = static_cast<float>(shift + normal(g));
        result.windows.push_back(wt);
        result.windows.push_back(wd);
      }
      const std::size_t rejected_t = 2 * pairs, valid_t = 2 * (pairs + 1);
      result.windows[rejected_t].score = 26.0f, result.windows[rejected_t + 1].score = 27.0f;  // the decoy wins
      result.windows[valid_t].score = 26.0f, result.windows[valid_t + 1].score = 19.0f;
      std::size_t rejected = 0;
      const std::vector<double> pep = peakGroupPEPs(lib, result, &rejected);
      require(std::isnan(pep[rejected_t]) && rejected >= 1, "a transfer rejected by its decoy is not inferred");
      require(pep[valid_t] < 0.05, "a valid transfer gets a PEP of its own fit: " + std::to_string(pep[valid_t]));
      require(std::isnan(pep[1]) && std::isfinite(pep[2]), "decoys get none, native targets one");
      // Native PEPs do not see the transfers (scored on another scale): the same as without them.
      OpenMS::OpenDIA::RunResult native = result;
      native.windows.resize(2 * pairs);
      native.transferred.clear();
      const std::vector<double> alone = peakGroupPEPs(lib, native);
      for (std::size_t p = 0; p < 2 * pairs; p += 2) require(pep[p] == alone[p], "native PEPs unchanged by transfers");
      // Pooled with the transfers (the earlier behaviour) the rejected transfer passes the default gate (0.7).
      OpenMS::OpenDIA::RunResult pooled = result;
      pooled.transferred.clear();
      require(peakGroupPEPs(lib, pooled)[rejected_t] <= 0.7, "pooled: the rejected transfer passes the gate");
    }
  }
  catch (const std::exception& e)
  {
    std::cerr << "FAILED: " << e.what() << '\n';
    return 1;
  }
  std::cout << "OpenDIACrossRun_test passed\n";
  return 0;
}
