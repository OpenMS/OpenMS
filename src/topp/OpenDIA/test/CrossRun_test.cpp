// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#include <ipf/CrossRun.h>

#include <cmath>
#include <iostream>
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
  WindowInference window(float library_rt, std::vector<float> ion_pep)
  {
    WindowInference w;
    w.peakgroup_pep = 0.01f;
    w.library_rt = library_rt;
    w.ion_pep = std::move(ion_pep);
    w.measured = true;
    return w;
  }
}

int main()
{
  try
  {
    const PeptidoformEnumerator enumerator{PeptidoformOptions{}};
    const IsomerClass cls = enumerator.build("PEPS(UniMod:21)TIDEK", 2);
    require(cls.ions.size() == 6, "six ions");
    std::size_t s_ion = 0;  // an ion that only hypothesis 0 (S4) produces
    while (cls.ions[s_ion].support != 1) ++s_ion;
    std::vector<float> confident(cls.ions.size(), 1.0f), nothing(cls.ions.size(), 1.0f);
    confident[s_ion] = 0.01f;

    // Without ion evidence both hypotheses are equal; an ion with PEP above max_ion_pep is not evidence.
    const auto flat = windowPosteriors(0.01f, cls, nothing, 0.6);
    require(std::abs(flat[0] - flat[1]) < 1e-6f, "no evidence: equal posteriors");
    const auto with = windowPosteriors(0.01f, cls, confident, 0.6);
    require(with[0] > 0.98f, "a confident S4 ion localizes S4");

    // Runs: A (confident, library RT 50), B (no evidence, 50.4: linked), C (no evidence, 60: not linked),
    // D (two windows near 50: ambiguous, no link).
    RunInference a, b, c, d;
    for (RunInference* r : {&a, &b, &c, &d}) r->class_keys = {cls.key}, r->class_precursor = {0}, r->ion_prior_absent = 0.9;
    a.windows = {window(50.0f, confident)};
    // B measured every ion at the run's prior (no information either way).
    b.windows = {window(50.4f, std::vector<float>(cls.ions.size(), 0.9f))};
    c.windows = {window(60.0f, nothing)};
    d.windows = {window(49.8f, nothing), window(50.2f, nothing)};
    for (RunInference* r : {&a, &b, &c, &d})
      for (auto& w : r->windows) w.posterior = windowPosteriors(w.peakgroup_pep, cls, w.ion_pep, 0.6);
    std::vector<RunInference*> runs{&a, &b, &c, &d};
    Options options;
    options.align_tolerance = 1.0;
    const std::unordered_map<std::string, IsomerClass> classes{{cls.key, cls}};
    const CrossRunSummary summary = transferAcrossRuns(runs, classes, options);
    require(summary.tolerance == 1.0 && summary.links == 1, "one unambiguous link (A-B): " + std::to_string(summary.links));
    require(b.windows[0].posterior_xrun[0] > 0.98f, "B receives the S4 ion from A");
    require(b.windows[0].posterior[0] < 0.6f, "the within-run posterior of B is unchanged");
    require(c.windows[0].posterior_xrun == c.windows[0].posterior, "C is too far: no transfer");
    for (const auto& w : d.windows) require(w.posterior_xrun == w.posterior, "D is ambiguous: no transfer");
    require(a.windows[0].posterior_xrun == a.windows[0].posterior, "A has nothing to receive");
    require(summary.windows_with_transfer == 1 && summary.transferred_ions == 1, "one window, one ion");

    // A chance low PEP in one run is outweighed when several linked runs measured the ion as absent.
    {
      RunInference x, y1, y2, y3;
      for (RunInference* r : {&x, &y1, &y2, &y3}) r->class_keys = {cls.key}, r->class_precursor = {0}, r->ion_prior_absent = 0.9;
      std::vector<float> weak(cls.ions.size(), 0.99f);
      weak[s_ion] = 0.3f;  // below max_ion_pep in x only
      x.windows = {window(50.0f, weak)};
      for (RunInference* r : {&y1, &y2, &y3}) r->windows = {window(50.0f, std::vector<float>(cls.ions.size(), 0.99f))};
      for (RunInference* r : {&x, &y1, &y2, &y3}) r->windows[0].posterior = windowPosteriors(0.01f, cls, r->windows[0].ion_pep, 0.6);
      std::vector<RunInference*> group{&x, &y1, &y2, &y3};
      Options o;
      o.align_tolerance = 1.0;
      transferAcrossRuns(group, classes, o);
      for (RunInference* r : {&y1, &y2, &y3}) require(r->windows[0].posterior_xrun == r->windows[0].posterior, "a weak ion in one run is not transferred");
      require(x.windows[0].posterior_xrun == x.windows[0].posterior, "native evidence is kept");
    }

    // Linked windows above transfer_pep (peak-group PEP) give nothing.
    b.windows[0].posterior_xrun.clear();
    options.transfer_pep = 0.005;
    transferAcrossRuns(runs, classes, options);
    require(b.windows[0].posterior_xrun == b.windows[0].posterior, "ions above transfer_pep stay");

    // Estimated tolerance needs 20 confident values: here there are too few, so no transfer.
    options.transfer_pep = 0.5;
    options.align_tolerance = 0.0;
    const CrossRunSummary estimated = transferAcrossRuns(runs, classes, options);
    require(estimated.tolerance == 0.0 && estimated.links == 0, "too few values to estimate the tolerance");
  }
  catch (const std::exception& e)
  {
    std::cerr << "FAILED: " << e.what() << '\n';
    return 1;
  }
  std::cout << "OpenDIACrossRun_test passed\n";
  return 0;
}
