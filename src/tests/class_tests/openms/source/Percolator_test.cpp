// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------

// MSVC doesn't expose M_PI from <cmath> by default. This must be defined
// before ANY include that transitively pulls in <cmath> — once the include
// guard fires, defining the macro later is a no-op. Several Box-Muller
// helpers in this file use `std::cos(2.0 * M_PI * rand01())`.
#define _USE_MATH_DEFINES
#include <cmath>

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

#include <OpenMS/ANALYSIS/ID/Percolator.h>
#include <OpenMS/ANALYSIS/ID/PercolatorTypes.h>
#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/FORMAT/PercolatorInfile.h>
#include <OpenMS/METADATA/PeptideEvidence.h>
#include <OpenMS/METADATA/PeptideHit.h>
#include <OpenMS/METADATA/PeptideIdentification.h>
#include <OpenMS/METADATA/PeptideIdentificationList.h>

#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iterator>
#include <limits>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <sstream>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace OpenMS;
using namespace std;

// Helper: build a moderately-separable dataset with @p n_per_class targets
// and decoys, 2 features (signal + noise), from the uniform [0, 1] numbers of
// @p rand01. Target signal ~N(+1.0, 0.6^2); decoy signal ~N(0.0, 0.6^2). Not
// trivially separable — Percolator's checkSeparationAndSetPi0 will not fire on
// this.
template<typename Rand01>
static OpenMS::RescoreInput makeModeratelySeparableRows_(std::size_t n_per_class, Rand01 rand01)
{
  auto randn = [&]() {
    double u1 = std::max(1e-9, rand01());
    return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * M_PI * rand01());
  };
  OpenMS::RescoreInput input;
  input.feature_names = OpenMS::StringList{"signal", "noise"};
  input.features.reserve(2 * n_per_class);
  input.is_decoy.reserve(2 * n_per_class);
  for (std::size_t i = 0; i < n_per_class; ++i)
  {
    input.features.push_back({+1.0 + 0.6 * randn(), rand01()});
    input.is_decoy.push_back(false);
  }
  for (std::size_t i = 0; i < n_per_class; ++i)
  {
    input.features.push_back({ 0.0 + 0.6 * randn(), rand01()});
    input.is_decoy.push_back(true);
  }
  return input;
}

// makeModeratelySeparableRows_() from std::rand()
static OpenMS::RescoreInput makeModeratelySeparableInput_(
  std::size_t n_per_class, unsigned seed)
{
  std::srand(seed);
  return makeModeratelySeparableRows_(n_per_class, []() { return static_cast<double>(std::rand()) / RAND_MAX; });
}

// makeModeratelySeparableRows_() from std::mt19937, whose output (unlike std::rand()'s) is the same on every platform,
// so that every platform scores the same rows.
static OpenMS::RescoreInput makePortableModeratelySeparableInput_(std::size_t n_per_class, unsigned seed)
{
  std::mt19937 gen(seed);
  return makeModeratelySeparableRows_(n_per_class, [&gen]() { return static_cast<double>(gen()) / 4294967296.0; });
}

// makePortableModeratelySeparableInput_() with an informative second feature ("signal2", as "signal": targets
// ~N(+1.0, 0.6^2), decoys ~N(0.0, 0.6^2); from a second std::mt19937) instead of the noise: the trained direction then
// finds far more targets than either feature alone (the initial direction), so Percolator's direction check keeps it.
// With one informative feature the trained direction can only beat that feature by chance.
static OpenMS::RescoreInput makePortableTwoSignalInput_(std::size_t n_per_class, unsigned seed)
{
  OpenMS::RescoreInput input = makePortableModeratelySeparableInput_(n_per_class, seed);
  input.feature_names = OpenMS::StringList{"signal", "signal2"};
  std::mt19937 gen(seed + 1000);
  auto rand01 = [&gen]() { return static_cast<double>(gen()) / 4294967296.0; };
  for (std::size_t i = 0; i < input.features.size(); ++i)
  {
    const double u1 = std::max(1e-9, rand01());
    const double randn = std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * M_PI * rand01());
    input.features[i][1] = (input.is_decoy[i] ? 0.0 : 1.0) + 0.6 * randn;
  }
  return input;
}

static bool medianTargetBeatsDecoy_(const OpenMS::RescoreOutput& out,
                                    const OpenMS::RescoreInput& in)
{
  std::vector<double> tt, dd;
  for (std::size_t i = 0; i < out.scores.size(); ++i)
  {
    (in.is_decoy[i] ? dd : tt).push_back(out.scores[i]);
  }
  std::sort(tt.begin(), tt.end());
  std::sort(dd.begin(), dd.end());
  return tt[tt.size() / 2] > dd[dd.size() / 2];
}

// Reads a weights file of Percolator::storeWeights() (the percolator executable's -w): its three comment lines and
// its other lines, split at tabs (by position: a feature name may start with '#').
static void readWeightsFile_(const std::string& filename, std::vector<std::string>& comments,
                             std::vector<std::vector<std::string>>& rows)
{
  comments.clear();
  rows.clear();
  std::ifstream is(filename.c_str());
  std::string line;
  while (std::getline(is, line))
  {
    if (comments.size() < 3)
    {
      comments.push_back(line);
      continue;
    }
    std::vector<std::string> fields;
    std::istringstream ls(line);
    std::string field;
    while (std::getline(ls, field, '\t')) fields.push_back(field);
    rows.push_back(fields);
  }
}

START_TEST(Percolator, "$Id$")

START_SECTION((RescoreOutput rescore(const RescoreInput& input)))
{
  // Trivially-separable two-class problem: target rows have feature[0] = +1,
  // decoy rows have feature[0] = -1.
  RescoreInput input;
  const size_t n_per_class = 200;
  input.feature_names = StringList{"separator", "noise"};
  input.features.reserve(2 * n_per_class);
  input.is_decoy.reserve(2 * n_per_class);

  for (size_t i = 0; i < n_per_class; ++i)
  {
    input.features.push_back({+1.0 + 0.01 * static_cast<double>(i),
                              static_cast<double>(i % 7)});
    input.is_decoy.push_back(false);
  }
  for (size_t i = 0; i < n_per_class; ++i)
  {
    input.features.push_back({-1.0 + 0.01 * static_cast<double>(i),
                              static_cast<double>(i % 11)});
    input.is_decoy.push_back(true);
  }

  Percolator p;
  Param param = p.getDefaults();
  param.setValue("seed", 42);
  p.setParameters(param);

  RescoreOutput out = p.rescore(input);

  TEST_EQUAL(out.scores.size(), input.features.size())
  TEST_EQUAL(out.q_values.size(), input.features.size())
  TEST_EQUAL(out.peps.size(), input.features.size())

  // Median target score should exceed median decoy score.
  vector<double> target_scores, decoy_scores;
  for (size_t i = 0; i < out.scores.size(); ++i)
  {
    (input.is_decoy[i] ? decoy_scores : target_scores).push_back(out.scores[i]);
  }
  std::sort(target_scores.begin(), target_scores.end());
  std::sort(decoy_scores.begin(), decoy_scores.end());
  const double target_median = target_scores[target_scores.size() / 2];
  const double decoy_median  = decoy_scores[decoy_scores.size() / 2];
  TEST_EQUAL(target_median > decoy_median, true)
}
END_SECTION

START_SECTION([EXTRA] reproducibility with fixed seed is bit-identical)
{
  // Cross-instance, same-seed invariance. Tightened from 1e-9 tolerance on
  // scores only to strict equality on scores, q-values, and PEPs.
  RescoreInput input;
  input.feature_names = StringList{"f"};
  const size_t n = 400;
  input.features.reserve(n);
  input.is_decoy.reserve(n);
  for (size_t i = 0; i < n; ++i)
  {
    const bool is_decoy = (i % 2 == 1);
    input.features.push_back({(is_decoy ? -1.0 : +1.0) + 0.01 * static_cast<double>(i)});
    input.is_decoy.push_back(is_decoy);
  }

  Percolator p1;
  Percolator p2;
  for (auto* p : {&p1, &p2})
  {
    Param par = p->getDefaults();
    par.setValue("seed", 17);
    par.setValue("num_threads", 1);  // bit-identicality requires single-threaded
    p->setParameters(par);
  }

  RescoreOutput out1 = p1.rescore(input);
  RescoreOutput out2 = p2.rescore(input);

  TEST_EQUAL(out1.scores.size(), out2.scores.size())
  TEST_EQUAL(out1.q_values.size(), out2.q_values.size())
  TEST_EQUAL(out1.peps.size(), out2.peps.size())

  bool bit_identical = out1.scores.size() == out2.scores.size();
  for (size_t i = 0; bit_identical && i < out1.scores.size(); ++i)
  {
    if (out1.scores[i]   != out2.scores[i])   bit_identical = false;
    if (out1.q_values[i] != out2.q_values[i]) bit_identical = false;
    if (out1.peps[i]     != out2.peps[i])     bit_identical = false;
  }
  TEST_EQUAL(bit_identical, true)
}
END_SECTION

START_SECTION([EXTRA] warm_start: TRON starts each pair from its weights of the previous iteration)
{
  // With classic_training and warm_start, TRON (solver 'tron') starts every (Cpos, Cneg) pair from the weights it
  // learned in the previous iteration instead of 0 (without classic_training every pair starts so anyway). At a loose
  // tolerance the solves stop early, so a warm start must change the result (if the start weights were discarded, warm
  // and cold runs would be identical); repeated warm runs are reproducible, and the default (no warm start) is the
  // cold training. Both runs must keep their trained weights: if the direction check fell back to the default
  // direction, both would score with it (its bias is 0 since Percolator 3.09; before, it kept the trained bias, which
  // differed between the runs). The rows are the same on every platform (std::mt19937, not std::rand()), with two
  // informative features, and the FDR is 0.05: there the trained weights find far more targets than the initial
  // direction (cold and warm: 318 and 314 targets at q <= 0.05, the better feature alone 197).
  const RescoreInput input = makePortableTwoSignalInput_(500, 11);
  auto run = [&](bool warm, double eps)
  {
    Percolator p;
    Param par = p.getDefaults();
    par.setValue("seed", 17);
    par.setValue("num_threads", 3);
    par.setValue("classic_training", "true");
    par.setValue("solver", "tron");
    par.setValue("test_fdr", 0.05);
    par.setValue("train_fdr", 0.05);
    par.setValue("tron_epsilon", eps);
    par.setValue("warm_start", warm ? "true" : "false");
    p.setParameters(par);
    RescoreOutput out = p.rescore(input);
    TEST_EQUAL(p.usedDefaultDirection(), false)
    return out;
  };
  const RescoreOutput cold = run(false, 0.3), warm = run(true, 0.3);
  TEST_EQUAL(cold.scores == warm.scores, false)
  TEST_EQUAL(run(true, 0.3).scores == warm.scores, true)
  TEST_EQUAL(medianTargetBeatsDecoy_(warm, input), true)
  Percolator p;
  TEST_EQUAL(p.getDefaults().getValue("warm_start").toString(), "false")
}
END_SECTION

START_SECTION([EXTRA] num_threads does not change the results)
{
  // num_threads limits the threads of the cross-validation loops; each fold and
  // (Cpos, Cneg) pair is trained on its own, so the result does not depend on it
  const RescoreInput input = makeModeratelySeparableInput_(500, 7);
  std::vector<RescoreOutput> outs;
  for (const int threads : {1, 3, 8})
  {
    Percolator p;
    Param par = p.getDefaults();
    par.setValue("seed", 17);
    par.setValue("num_threads", threads);
    p.setParameters(par);
    outs.push_back(p.rescore(input));
  }
  for (Size i = 1; i < outs.size(); ++i)
  {
    TEST_EQUAL(outs[0].scores == outs[i].scores, true)
    TEST_EQUAL(outs[0].q_values == outs[i].q_values, true)
    TEST_EQUAL(outs[0].peps == outs[i].peps, true)
  }
}
END_SECTION

START_SECTION([EXTRA] the large-set paths do not depend on the number of threads)
{
  // 420000 rows, all of them training (subset_max_train 0): the training sets of the folds (280000 rows) and the sorts
  // of the whole set are above the thresholds of the large-set paths: the validations scored in tasks and Newton on
  // all threads (2^17 rows), the fold chains on all threads (2^18), the parallel sorts (ParallelSort.h).
  // The OpenMP threads change (as with a TOPP tool's -threads), not only num_threads. (The nonparametric PEP: the
  // I-spline PEP's matrix products are split by Eigen by the number of threads.)
  const RescoreInput input = makePortableModeratelySeparableInput_(210000, 23);
  for (const std::string solver : {"tron", "newton"})
  {
    std::vector<RescoreOutput> outs;
    for (const int threads : {1, 4})
    {
#ifdef _OPENMP
      const int max_threads = omp_get_max_threads();
      omp_set_num_threads(threads);
#endif
      Percolator p;
      Param par = p.getDefaults();
      par.setValue("seed", 5);
      par.setValue("num_threads", threads);
      par.setValue("num_iterations", 2);
      par.setValue("subset_max_train", 0);
      par.setValue("solver", solver);
      par.setValue("pep_method", "nonparametric");
      p.setParameters(par);
      outs.push_back(p.rescore(input));
#ifdef _OPENMP
      omp_set_num_threads(max_threads);
#endif
    }
    TEST_EQUAL(outs[0].scores.size(), input.features.size())
    TEST_EQUAL(outs[0].scores == outs[1].scores, true)
    TEST_EQUAL(outs[0].q_values == outs[1].q_values, true)
    TEST_EQUAL(outs[0].peps == outs[1].peps, true)
  }
}
END_SECTION

START_SECTION([EXTRA] fold chains: the early stops of the new training give the results of one thread)
{
  // With more than one thread, CrossValidation::train runs each fold as a chain of OpenMP tasks (trainFoldChains); with
  // one thread it runs its loop over the iterations. The new training (classic_training false) can stop before
  // num_iterations: in_sample on the sum over the folds (the last fold to finish an iteration decides for all of them),
  // out_of_fold (fixed folds) on each fold's own count. Both stops must give the loop's results, and they must actually
  // happen here: the vendored code reports them on std::cerr at its default verbosity (2).
  struct CerrCapture
  {
    std::ostringstream text;
    std::streambuf* previous;
    CerrCapture() : previous(std::cerr.rdbuf(text.rdbuf())) {}
    ~CerrCapture() { std::cerr.rdbuf(previous); }
  };
  const RescoreInput input = makePortableTwoSignalInput_(5000, 29);
  for (const std::string mode : {"in_sample", "out_of_fold"})
  {
    std::vector<RescoreOutput> outs;
    std::vector<std::string> logs;
    for (const int threads : {1, 3})
    {
#ifdef _OPENMP
      const int max_threads = omp_get_max_threads();
      omp_set_num_threads(threads);
#endif
      Percolator p;
      Param par = p.getDefaults();
      par.setValue("seed", 11);
      par.setValue("num_threads", threads);
      par.setValue("classic_training", "false");
      par.setValue("subset_mode", mode);
      par.setValue("subset_max_train", mode == "out_of_fold" ? 6000 : 0);
      par.setValue("pep_method", "nonparametric");
      p.setParameters(par);
      {
        CerrCapture capture;
        outs.push_back(p.rescore(input));
        logs.push_back(capture.text.str());
      }
#ifdef _OPENMP
      omp_set_num_threads(max_threads);
#endif
    }
    // the stop of the mode: on the sum over the folds (train), or a fold on its own count
    const std::string stopped = mode == "in_sample" ? "indicate that the algorithm has converged" : " has converged (";
    TEST_TRUE(logs[0].find(stopped) != std::string::npos)
    TEST_TRUE(logs[1].find(stopped) != std::string::npos)
    TEST_TRUE(outs[0].scores == outs[1].scores)
    TEST_TRUE(outs[0].q_values == outs[1].q_values)
    TEST_TRUE(outs[0].peps == outs[1].peps)
  }
}
END_SECTION

START_SECTION([EXTRA] capped in_sample training (-N) scores as the percolator executable)
{
  // With subset_mode in_sample and a cap, each PSM of the training sample is scored by the model of the fold in which
  // it was a test PSM (rescaled per fold), the other PSMs by the average of the fold models: the executable's -N since
  // upstream a3527fac/94154bd2. The reference holds the targets that the a9783ee8 executable accepts at q <= 0.01 and
  // 0.05 on this fixture (how it was made: see the file). The fixture is the same on every platform: std::mt19937
  // uniforms combined by exact additions only (Irwin-Hall sums), one PSM per spectrum; the learned direction finds far
  // more targets than any single feature, so the direction check keeps it and the fold scoring runs. The in-process
  // results match the executable exactly here (identical sets, score correlation 1.0); scoring every PSM with the
  // average of the fold models (as before) accepted 2458 instead of 2247 targets at 1% (231 differ; 63 at 5%). A few
  // differing rows are allowed for the last bits of the solves on other platforms.
  RescoreInput input;
  {
    const std::size_t n_per_class = 10000;
    std::mt19937 gen(7);
    auto u = [&gen]() { return static_cast<double>(gen()) / 4294967296.0; };
    auto irwin_hall = [&u]()
    {
      const double a = u();
      const double b = u();
      const double c = u();
      const double d = u();
      return ((a + b) + (c + d)) - 2.0;
    };
    for (int j = 0; j < 10; ++j) input.feature_names.push_back("f" + std::to_string(j));
    for (std::size_t i = 0; i < 2 * n_per_class; ++i)
    {
      const bool decoy = i >= n_per_class;
      const bool correct = !decoy && i % 2 == 0;  // half of the targets are correct
      std::vector<double> row(10);
      for (double& v : row) v = irwin_hall() + (correct ? 0.5 : 0.0);
      input.features.push_back(row);
      input.is_decoy.push_back(decoy);
      input.scan_numbers.push_back(static_cast<int>(i + 1));
      input.spec_file_numbers.push_back(0);
      input.exp_masses.push_back(1000.0);
      input.calc_masses.push_back(1000.0);
    }
  }
  // the reference: training, q-value threshold, accepted target rows
  std::map<std::pair<std::string, std::string>, std::set<size_t>> reference;
  {
    std::ifstream is(OPENMS_GET_TEST_DATA_PATH("Percolator_test_capped_in_sample_ref.txt"));
    std::string line;
    while (std::getline(is, line))
    {
      if (line.empty() || line[0] == '#') continue;
      std::istringstream ls(line);
      std::string training, fdr;
      ls >> training >> fdr;
      std::set<size_t>& rows = reference[{training, fdr}];
      for (size_t row; ls >> row;) rows.insert(row);
    }
  }
  TEST_EQUAL(reference.size(), 4)
  for (const std::string training : {"new", "classic"})
  {
    Percolator p;
    Param par = p.getDefaults();
    par.setValue("seed", 1);                // -S 1
    par.setValue("num_threads", 2);
    par.setValue("solver", "tron");          // the optimum of the executable's solver, along its path
    par.setValue("classic_training", training == "classic" ? "true" : "false");
    par.setValue("subset_max_train", 5000);  // -N 5000 (subset_mode in_sample: the default)
    par.setValue("c_pos", 0.1);              // -p 0.1
    par.setValue("post_processing_tdc", "false");  // as the executable without -Y and --train-best-positive
    par.setValue("train_best_positive", "false");
    p.setParameters(par);
    const RescoreOutput out = p.rescore(input);
    TEST_EQUAL(p.usedDefaultDirection(), false)
    for (const auto& [fdr_text, fdr] : {std::pair<std::string, double>{"0.01", 0.01}, {"0.05", 0.05}})
    {
      std::set<size_t> accepted;
      for (size_t i = 0; i < out.q_values.size(); ++i)
      {
        if (!input.is_decoy[i] && out.q_values[i] <= fdr) accepted.insert(i);
      }
      const std::set<size_t>& expected = reference[{training, fdr_text}];
      std::vector<size_t> differing;
      std::set_symmetric_difference(accepted.begin(), accepted.end(), expected.begin(), expected.end(),
                                    std::back_inserter(differing));
      STATUS(training << " training, q <= " << fdr_text << ": " << accepted.size() << " targets (executable: "
                      << expected.size() << "), " << differing.size() << " differ")
      TEST_TRUE(expected.size() > 2000)
      TEST_TRUE(differing.size() <= 5)
    }
  }
}
END_SECTION

START_SECTION([EXTRA] train_fdr 0 is test_fdr also in the passes after a capped training)
{
  // The cross-validation selects its positives at test_fdr if train_fdr is 0; the scoring of all rows after a capped
  // training (in_sample: the scale of the scores; out_of_fold: the merge of the folds) must use the same FDR.
  const RescoreInput input = makePortableModeratelySeparableInput_(3000, 31);
  for (const std::string mode : {"in_sample", "out_of_fold"})
  {
    auto run = [&](double train_fdr)
    {
      Percolator p;
      Param par = p.getDefaults();
      par.setValue("seed", 3);
      par.setValue("num_threads", 1);
      par.setValue("test_fdr", 0.02);
      par.setValue("train_fdr", train_fdr);
      par.setValue("subset_max_train", 2000);
      par.setValue("subset_mode", mode);
      p.setParameters(par);
      return p.rescore(input);
    };
    const RescoreOutput zero = run(0.0), explicit_fdr = run(0.02);
    TEST_EQUAL(zero.scores == explicit_fdr.scores, true)
    TEST_EQUAL(zero.q_values == explicit_fdr.q_values, true)
    TEST_EQUAL(zero.peps == explicit_fdr.peps, true)
  }
}
END_SECTION

START_SECTION([EXTRA] subset_mode out_of_fold: no row is scored by a model that trained on it)
{
  // 20000 spectra with a target and a decoy hit each (rows 2s, 2s + 1); half of the targets are correct
  const std::size_t n_spectra = 20000, n_rows = 2 * n_spectra, cap = 10000;
  RescoreInput input;
  input.feature_names = StringList{"signal", "signal2", "noise"};
  std::mt19937 gen(11);
  std::normal_distribution<double> nd(0.0, 0.6);
  std::uniform_real_distribution<double> ud(0.0, 1.0);
  for (std::size_t s = 0; s < n_spectra; ++s)
  {
    const bool correct = ud(gen) < 0.5;
    input.features.push_back({(correct ? 1.0 : 0.0) + nd(gen), (correct ? 0.8 : 0.0) + nd(gen), ud(gen)});
    input.is_decoy.push_back(false);
    input.features.push_back({nd(gen), nd(gen), ud(gen)});
    input.is_decoy.push_back(true);
    for (int k = 0; k < 2; ++k)
    {
      input.scan_numbers.push_back(static_cast<int>(s));
      input.exp_masses.push_back(500.0 + 0.01 * static_cast<double>(s));
    }
  }
  auto run = [&input](const std::string& mode, int max_train, int seed, int threads, const std::string& tdc,
                      Percolator::CappedTrainingInfo* info = nullptr, std::vector<std::vector<double>>* weights = nullptr,
                      bool* default_direction = nullptr, const std::function<void(Param&)>& tweak = {},
                      const std::string& weights_file = "")
  {
    Percolator p;
    Param par = p.getDefaults();
    par.setValue("seed", seed);
    par.setValue("subset_max_train", max_train);
    par.setValue("subset_mode", mode);
    par.setValue("num_threads", threads);
    par.setValue("post_processing_tdc", tdc);
    // as ProSE (the 'logistic_regression' PEPs differ slightly with one OpenMP thread, also without a cap)
    par.setValue("pep_method", "nonparametric");
    if (tweak) tweak(par);
    p.setParameters(par);
    RescoreOutput out = p.rescore(input);
    if (info) *info = p.getCappedTrainingInfo();
    if (weights) *weights = p.getSvmWeights();
    if (default_direction) *default_direction = p.usedDefaultDirection();
    if (!weights_file.empty()) p.storeWeights(weights_file);
    return out;
  };
  // whether the weights file (storeWeights) holds the fold models of getSvmWeights(): each fold's raw feature weights
  // proportional to those of its model (the file's are rescaled by the fold's test set, as Percolator's merge does)
  auto foldsOfWeightsFile = [](const std::string& file, const std::vector<std::vector<double>>& fold_models)
  {
    std::vector<std::string> comments;
    std::vector<std::vector<std::string>> rows;
    readWeightsFile_(file, comments, rows);
    if (comments.size() != 3 || rows.size() != 9 || fold_models.size() < 3) return false;
    for (std::size_t f = 0; f < 3; ++f)
    {
      const std::vector<std::string>& raw = rows[3 * f + 2];
      const std::size_t n = fold_models[f].size() - 1; // (the bias last)
      if (raw.size() != n + 1) return false;
      double norm_file = 0.0, norm_model = 0.0;
      for (std::size_t j = 0; j < n; ++j)
      {
        norm_file += std::stod(raw[j]) * std::stod(raw[j]);
        norm_model += fold_models[f][j] * fold_models[f][j];
      }
      for (std::size_t j = 0; j < n; ++j)
      {
        if (std::abs(std::stod(raw[j]) / std::sqrt(norm_file) - fold_models[f][j] / std::sqrt(norm_model)) > 1e-3) return false;
      }
    }
    return true;
  };

  Percolator::CappedTrainingInfo info;
  std::vector<std::vector<double>> weights;
  bool default_direction = true;
  std::string oof_weights;
  NEW_TMP_FILE(oof_weights);
  const RescoreOutput out = run("out_of_fold", static_cast<int>(cap), 17, 8, "false", &info, &weights, &default_direction,
                                {}, oof_weights);
  TEST_TRUE(foldsOfWeightsFile(oof_weights, weights))
  TEST_FALSE(default_direction) // the learned fold models are kept (they differ from fold to fold)
  TEST_EQUAL(info.fold.size(), n_rows)
  TEST_EQUAL(info.sampled.size(), n_rows)
  TEST_EQUAL(info.trained_rows.size(), 3)
  TEST_EQUAL(weights.size(), 3)
  // the sample: whole spectra, at most cap rows, spread over the whole input
  std::size_t n_sampled = 0;
  bool together = true;
  std::vector<std::size_t> per_decile(10, 0);
  for (std::size_t r = 0; r < n_rows; ++r)
  {
    together = together && info.fold[r] == info.fold[r ^ 1u] && info.sampled[r] == info.sampled[r ^ 1u];
    if (info.sampled[r]) { ++n_sampled; ++per_decile[r * 10 / n_rows]; }
  }
  TEST_TRUE(together)
  TEST_TRUE(n_sampled <= cap && n_sampled + 2 > cap)
  for (std::size_t d : per_decile) TEST_TRUE(std::fabs(static_cast<double>(d) - n_sampled / 10.0) < 0.2 * n_sampled / 10.0)
  // each fold's model trained on exactly the sampled spectra of the other folds
  bool training_sets = true;
  for (int f = 0; f < 3; ++f)
  {
    std::vector<size_t> expected;
    for (std::size_t r = 0; r < n_rows; ++r) if (info.sampled[r] && info.fold[r] != f) expected.push_back(r);
    training_sets = training_sets && info.trained_rows[f] == expected;
  }
  TEST_TRUE(training_sets)
  // no row (sampled or not) is scored by a model that saw it, and every row is scored by its fold's model: the scores
  // of a fold are an increasing linear function of its model's raw score (the folds are rescaled when they are merged)
  bool unseen = true, by_fold_model = true;
  for (int f = 0; f < 3; ++f)
  {
    const std::vector<size_t>& trained = info.trained_rows[f];
    std::vector<std::pair<double, double>> raw_and_out; // (w_f . x + bias, output score)
    for (std::size_t r = 0; r < n_rows; ++r)
    {
      if (info.fold[r] != f) continue;
      unseen = unseen && !std::binary_search(trained.begin(), trained.end(), r);
      const std::vector<double>& w = weights[f];
      raw_and_out.emplace_back(input.features[r][0] * w[0] + input.features[r][1] * w[1] + input.features[r][2] * w[2] + w[3],
                               out.scores[r]);
    }
    std::sort(raw_and_out.begin(), raw_and_out.end());
    const auto& lo = raw_and_out.front();
    const auto& hi = raw_and_out.back();
    const double slope = (hi.second - lo.second) / (hi.first - lo.first);
    by_fold_model = by_fold_model && slope > 0.0;
    for (const auto& ro : raw_and_out)
    {
      const double predicted = lo.second + slope * (ro.first - lo.first);
      by_fold_model = by_fold_model && std::fabs(predicted - ro.second) <= 1e-9 * (1.0 + std::fabs(ro.second));
    }
  }
  TEST_TRUE(unseen)
  TEST_TRUE(by_fold_model)
  TEST_TRUE(medianTargetBeatsDecoy_(out, input))

  // deterministic: by the seed, for any number of threads; another seed draws another sample
  const RescoreOutput out_tdc = run("out_of_fold", static_cast<int>(cap), 17, 8, "true");
  bool same_threads = true;
  for (const int threads : {1, 3})
  {
#ifdef _OPENMP
    const int max_threads = omp_get_max_threads();
    omp_set_num_threads(threads);
#endif
    const RescoreOutput again = run("out_of_fold", static_cast<int>(cap), 17, threads, "true");
#ifdef _OPENMP
    omp_set_num_threads(max_threads);
#endif
    same_threads = same_threads && again.scores == out_tdc.scores && again.q_values == out_tdc.q_values && again.peps == out_tdc.peps;
  }
  TEST_TRUE(same_threads)
  Percolator::CappedTrainingInfo info2;
  run("out_of_fold", static_cast<int>(cap), 18, 8, "true", &info2);
  TEST_TRUE(info2.sampled != info.sampled && info2.fold != info.fold)

  // held-out labels do not reach a fold's model: relabelling the targets of spectra of fold 0 as decoys changes neither
  // fold 0's model (if the spectra are sampled; the others' models change) nor any model (if not sampled); with
  // Percolator's training options as well (nested cross-validation, warm starts, the other solvers)
  const std::vector<std::pair<std::string, std::function<void(Param&)>>> configs{
    {"default", {}},
    {"nested_xval_bins 3", [](Param& par) { par.setValue("nested_xval_bins", 3); }},
    {"warm_start", [](Param& par) { par.setValue("warm_start", "true"); }},
    {"tron", [](Param& par) { par.setValue("solver", "tron"); }},
    {"lda", [](Param& par) { par.setValue("solver", "lda"); }}};
  for (const auto& config : configs)
  {
    std::vector<std::vector<double>> weights_config;
    Percolator::CappedTrainingInfo info_config;
    run("out_of_fold", static_cast<int>(cap), 17, 8, "false", &info_config, &weights_config, nullptr, config.second);
    TEST_TRUE(info_config.fold == info.fold && info_config.sampled == info.sampled)
    std::vector<bool> labels = input.is_decoy;
    std::size_t swapped_sampled = 0, swapped_unsampled = 0;
    auto swap_fold0 = [&](bool sampled)
    {
      input.is_decoy = labels;
      std::size_t n = 0;
      for (std::size_t s = 0; s < n_spectra; s += 3)
      {
        const std::size_t r = 2 * s;
        if (info.fold[r] != 0 || static_cast<bool>(info.sampled[r]) != sampled) continue;
        input.is_decoy[r] = true; // the target becomes a second decoy: the fold's target/decoy ratio changes too
        ++n;
      }
      return n;
    };
    auto same = [](const std::vector<double>& a, const std::vector<double>& b)
    {
      bool eq = a.size() == b.size();
      for (std::size_t j = 0; eq && j < a.size(); ++j) eq = std::fabs(a[j] - b[j]) <= 1e-9 * (1.0 + std::fabs(a[j]));
      return eq;
    };
    std::vector<std::vector<double>> w_sampled, w_unsampled;
    swapped_sampled = swap_fold0(true);
    run("out_of_fold", static_cast<int>(cap), 17, 8, "false", nullptr, &w_sampled, nullptr, config.second);
    swapped_unsampled = swap_fold0(false);
    run("out_of_fold", static_cast<int>(cap), 17, 8, "false", nullptr, &w_unsampled, nullptr, config.second);
    input.is_decoy = labels;
    std::cerr << "held-out label check: " << config.first << std::endl;
    TEST_TRUE(swapped_sampled > 100 && swapped_unsampled > 100)
    TEST_TRUE(same(w_sampled[0], weights_config[0]))
    TEST_TRUE(!same(w_sampled[1], weights_config[1]) && !same(w_sampled[2], weights_config[2]))
    TEST_TRUE(same(w_unsampled[0], weights_config[0]) && same(w_unsampled[1], weights_config[1]) && same(w_unsampled[2], weights_config[2]))
  }

  // out_of_fold_avg: the sampled rows by their fold's model, the rows of unsampled spectra (which no model saw) by the
  // average of the fold models; the targets and decoys of a spectrum share their scorer
  {
    Percolator::CappedTrainingInfo info_avg;
    std::vector<std::vector<double>> weights_avg;
    const RescoreOutput out_avg = run("out_of_fold_avg", static_cast<int>(cap), 17, 8, "false", &info_avg, &weights_avg);
    TEST_EQUAL(weights_avg.size(), 4)
    TEST_TRUE(info_avg.fold == info.fold && info_avg.sampled == info.sampled && info_avg.trained_rows == info.trained_rows)
    bool scorers = info_avg.scorer.size() == n_rows, spectrum_scorer = true, avg_unseen = true;
    for (std::size_t r = 0; scorers && r < n_rows; ++r)
    {
      scorers = scorers && info_avg.scorer[r] == (info_avg.sampled[r] ? info_avg.fold[r] : 3);
      spectrum_scorer = spectrum_scorer && info_avg.scorer[r] == info_avg.scorer[r ^ 1u];
      if (!info_avg.sampled[r])
      {
        for (int f = 0; f < 3; ++f) avg_unseen = avg_unseen && !std::binary_search(info_avg.trained_rows[f].begin(), info_avg.trained_rows[f].end(), r);
      }
    }
    TEST_TRUE(scorers)
    TEST_TRUE(spectrum_scorer)
    TEST_TRUE(avg_unseen)
    // every scorer's rows are scored by its model (the fourth: the fold models' average, as in_sample's)
    bool by_scorer = true;
    for (int g = 0; g < 4; ++g)
    {
      std::vector<std::pair<double, double>> raw_and_out;
      for (std::size_t r = 0; r < n_rows; ++r)
      {
        if (info_avg.scorer[r] != g) continue;
        const std::vector<double>& w = weights_avg[g];
        raw_and_out.emplace_back(input.features[r][0] * w[0] + input.features[r][1] * w[1] + input.features[r][2] * w[2] + w[3],
                                 out_avg.scores[r]);
      }
      std::sort(raw_and_out.begin(), raw_and_out.end());
      const double slope = (raw_and_out.back().second - raw_and_out.front().second) / (raw_and_out.back().first - raw_and_out.front().first);
      by_scorer = by_scorer && slope > 0.0;
      for (const auto& ro : raw_and_out)
      {
        const double predicted = raw_and_out.front().second + slope * (ro.first - raw_and_out.front().first);
        by_scorer = by_scorer && std::fabs(predicted - ro.second) <= 1e-9 * (1.0 + std::fabs(ro.second));
      }
    }
    TEST_TRUE(by_scorer)
    // relabelling rows of unsampled spectra changes none of the four models
    {
      std::vector<bool> labels = input.is_decoy;
      for (std::size_t s = 0; s < n_spectra; s += 3)
      {
        if (!info_avg.sampled[2 * s]) input.is_decoy[2 * s] = true;
      }
      std::vector<std::vector<double>> weights_relabel;
      run("out_of_fold_avg", static_cast<int>(cap), 17, 8, "false", nullptr, &weights_relabel);
      input.is_decoy = labels;
      bool unchanged = weights_relabel.size() == 4;
      for (std::size_t g = 0; unchanged && g < 4; ++g)
      {
        for (std::size_t j = 0; j < weights_avg[g].size(); ++j)
        {
          unchanged = unchanged && std::fabs(weights_relabel[g][j] - weights_avg[g][j]) <= 1e-9 * (1.0 + std::fabs(weights_avg[g][j]));
        }
      }
      TEST_TRUE(unchanged)
    }
    // the sampled rows' scores (up to each scorer's rescaling) are those of out_of_fold: same fold models
    bool same_fold_models = true;
    for (int f = 0; f < 3; ++f)
    {
      for (std::size_t j = 0; j < weights[f].size(); ++j) same_fold_models = same_fold_models && weights_avg[f][j] == weights[f][j];
    }
    TEST_TRUE(same_fold_models)
  }

  // learning_curve: nested samples of 2000, 4000, ... rows; fold k's curve on the validation spectra of the other folds
  {
    auto curve = [&](double min_gain, int threads, int seed, Percolator::CappedTrainingInfo* ci, std::vector<std::vector<double>>* cw,
                     const std::string& weights_file = "")
    {
      return run("learning_curve", 0, seed, threads, "true", ci, cw, nullptr, [min_gain](Param& par)
      {
        par.setValue("subset_curve_start", 2000);
        par.setValue("subset_curve_min_gain", min_gain);
      }, weights_file);
    };
    Percolator::CappedTrainingInfo lc;
    std::vector<std::vector<double>> lc_w;
    std::string lc_weights;
    NEW_TMP_FILE(lc_weights);
    const RescoreOutput lc_out = curve(0.002, 8, 17, &lc, &lc_w, lc_weights);
    // the weights file: each fold's model from the sample size kept for it
    TEST_TRUE(foldsOfWeightsFile(lc_weights, lc_w))
    STATUS("learning curve: sizes kept " << lc.chosen_size[0] << ", " << lc.chosen_size[1] << ", " << lc.chosen_size[2])
    TEST_EQUAL(lc.validation_rows, n_rows / 5)
    TEST_TRUE(!lc.curve_sizes.empty() && lc.curve_sizes[0] <= 2000 && lc.curve_sizes[0] + 2 > 2000)
    TEST_EQUAL(lc_w.size(), 3)
    // the folds are out_of_fold's; the validation spectra (the rows in no training set) are about 20 % of the rows
    TEST_TRUE(lc.fold == info.fold)
    std::size_t never_trained = 0;
    for (std::size_t r = 0; r < n_rows; ++r) never_trained += lc.sampled[r] ? 0 : 1;
    TEST_TRUE(never_trained >= lc.validation_rows)
    // the stop rule: fold f keeps the model of the first size whose gain over the size before is below
    // max(min_gain * count, 2 sqrt(discordant)) (or the last size); later sizes are not evaluated for it
    bool rule = lc.chosen_size.size() == 3;
    for (std::size_t f = 0; rule && f < 3; ++f)
    {
      std::size_t keep = lc.curve_sizes.size() - 1;
      for (std::size_t k = 1; k < lc.curve_sizes.size(); ++k)
      {
        const long before = lc.curve_counts[k - 1][f], now = lc.curve_counts[k][f], d = lc.curve_discordant[k][f];
        rule = rule && d >= std::abs(now - before); // the discordant targets bound the change of the count
        if (static_cast<double>(now - before) <
            std::max(0.002 * static_cast<double>(before), 2.0 * std::sqrt(static_cast<double>(d)))) { keep = k; break; }
      }
      rule = rule && lc.chosen_size[f] == lc.curve_sizes[keep];
      for (std::size_t k = keep + 1; k < lc.curve_sizes.size(); ++k) rule = rule && lc.curve_counts[k][f] == -1;
      for (std::size_t k = 0; k <= keep; ++k) rule = rule && lc.curve_counts[k][f] >= 0;
    }
    TEST_TRUE(rule)
    // a threshold no doubling reaches: every fold that accepted validation targets at the first size stops at the
    // second (a fold at 0 targets needs a gain > 0: 0 < 0 does not stop it)
    Percolator::CappedTrainingInfo lc_stop;
    curve(10.0, 8, 17, &lc_stop, nullptr);
    bool stops_second = lc_stop.curve_sizes.size() >= 2;
    std::size_t nonzero = 0;
    for (std::size_t f = 0; stops_second && f < 3; ++f)
    {
      if (lc_stop.curve_counts[0][f] <= 0) continue;
      ++nonzero;
      stops_second = stops_second && lc_stop.chosen_size[f] == lc_stop.curve_sizes[1];
    }
    TEST_TRUE(stops_second)
    TEST_TRUE(nonzero > 0)
    // deterministic by seed and threads; another seed, another curve
    bool same_lc = true;
    for (const int threads : {1, 3})
    {
#ifdef _OPENMP
      const int max_threads = omp_get_max_threads();
      omp_set_num_threads(threads);
#endif
      Percolator::CappedTrainingInfo lc_t;
      const RescoreOutput again = curve(0.002, threads, 17, &lc_t, nullptr);
#ifdef _OPENMP
      omp_set_num_threads(max_threads);
#endif
      same_lc = same_lc && again.scores == lc_out.scores && again.q_values == lc_out.q_values && again.peps == lc_out.peps &&
                lc_t.curve_counts == lc.curve_counts && lc_t.chosen_size == lc.chosen_size;
    }
    TEST_TRUE(same_lc)
    Percolator::CappedTrainingInfo lc_seed;
    curve(0.002, 8, 18, &lc_seed, nullptr);
    TEST_TRUE(lc_seed.fold != lc.fold)
    // no label of fold 0 reaches fold 0's curve, size or model: relabelling targets of fold-0 spectra as decoys (in the
    // samples, in the validation spectra, anywhere) leaves them unchanged; the other folds' curves change
    std::vector<bool> labels = input.is_decoy;
    for (std::size_t s = 0; s < n_spectra; s += 2)
    {
      if (lc.fold[2 * s] == 0) input.is_decoy[2 * s] = true;
    }
    Percolator::CappedTrainingInfo lc_relabel;
    std::vector<std::vector<double>> lc_relabel_w;
    curve(0.002, 8, 17, &lc_relabel, &lc_relabel_w);
    input.is_decoy = labels;
    // only fold 0's own data: its size, its counts and its weights. The curve has a size as long as any fold is still
    // training, so the other folds decide how long it is: up to the longer curve's end, fold 0 has no count (-1).
    bool fold0_same = lc_relabel.chosen_size[0] == lc.chosen_size[0];
    bool others_changed = lc_relabel.curve_sizes.size() != lc.curve_sizes.size();
    const std::size_t common = std::min(lc.curve_sizes.size(), lc_relabel.curve_sizes.size());
    for (std::size_t k = 0; k < common; ++k)
    {
      fold0_same = fold0_same && lc_relabel.curve_counts[k][0] == lc.curve_counts[k][0] &&
                   (lc.curve_counts[k][0] < 0 || lc_relabel.curve_sizes[k] == lc.curve_sizes[k]);
      others_changed = others_changed || lc_relabel.curve_counts[k][1] != lc.curve_counts[k][1] ||
                       lc_relabel.curve_counts[k][2] != lc.curve_counts[k][2];
    }
    for (std::size_t k = common; k < lc.curve_sizes.size(); ++k) fold0_same = fold0_same && lc.curve_counts[k][0] == -1;
    for (std::size_t k = common; k < lc_relabel.curve_sizes.size(); ++k)
    {
      fold0_same = fold0_same && lc_relabel.curve_counts[k][0] == -1;
    }
    for (std::size_t j = 0; fold0_same && j < lc_w[0].size(); ++j)
    {
      fold0_same = fold0_same && std::fabs(lc_relabel_w[0][j] - lc_w[0][j]) <= 1e-9 * (1.0 + std::fabs(lc_w[0][j]));
    }
    TEST_TRUE(fold0_same)
    TEST_TRUE(others_changed)
    // no sample that fills the folds (a cap of one row), or the mode inert (start >= rows, also with a cap): trained
    // and scored as without a cap
    const RescoreOutput uncapped_lc = run("in_sample", 0, 17, 8, "true");
    Percolator::CappedTrainingInfo lc_fallback;
    const RescoreOutput fallback_lc = run("learning_curve", 1, 17, 8, "true", &lc_fallback, nullptr, nullptr,
                                          [](Param& par) { par.setValue("subset_curve_start", 2000); });
    TEST_EQUAL(lc_fallback.fold.size(), 0)
    TEST_TRUE(fallback_lc.scores == uncapped_lc.scores && fallback_lc.q_values == uncapped_lc.q_values)
    const RescoreOutput inert_lc = run("learning_curve", 5000, 17, 8, "true", nullptr, nullptr, nullptr,
                                       [n_rows](Param& par) { par.setValue("subset_curve_start", static_cast<int>(n_rows)); });
    TEST_TRUE(inert_lc.scores == uncapped_lc.scores && inert_lc.q_values == uncapped_lc.q_values)
  }

  // the in-sample mode (the percolator executable's) stays: no fold record, one averaged model, other scores
  Percolator::CappedTrainingInfo info_in;
  std::vector<std::vector<double>> weights_in;
  const RescoreOutput in_sample = run("in_sample", static_cast<int>(cap), 17, 8, "true", &info_in, &weights_in);
  TEST_EQUAL(info_in.fold.size(), 0)
  TEST_EQUAL(weights_in.size(), 1)
  TEST_TRUE(in_sample.scores != out_tdc.scores)

  // an inactive cap (at least the rows) and a sample that cannot fill the folds (one spectrum larger than the cap)
  // train on all rows: as without a cap
  const RescoreOutput uncapped = run("out_of_fold", 0, 17, 8, "true");
  const RescoreOutput above = run("out_of_fold", static_cast<int>(n_rows), 17, 8, "true");
  TEST_TRUE(above.scores == uncapped.scores && above.q_values == uncapped.q_values && above.peps == uncapped.peps)
  const RescoreOutput uncapped_in = run("in_sample", 0, 17, 8, "true");
  TEST_TRUE(uncapped_in.scores == uncapped.scores && uncapped_in.q_values == uncapped.q_values)
  RescoreInput one_spectrum = input;
  std::fill(one_spectrum.scan_numbers.begin(), one_spectrum.scan_numbers.end(), 1);
  std::swap(input, one_spectrum);
  Percolator::CappedTrainingInfo info_one;
  const RescoreOutput fallback = run("out_of_fold", static_cast<int>(cap), 17, 8, "false", &info_one);
  const RescoreOutput fallback_ref = run("out_of_fold", 0, 17, 8, "false");
  std::swap(input, one_spectrum);
  TEST_EQUAL(info_one.fold.size(), 0)
  // a sample of two spectra cannot fill three folds: trained on all rows, as without a cap
  Percolator::CappedTrainingInfo info_two;
  const RescoreOutput two = run("out_of_fold", 4, 17, 8, "true", &info_two);
  TEST_EQUAL(info_two.fold.size(), 0)
  TEST_TRUE(two.scores == uncapped.scores && two.q_values == uncapped.q_values)
  TEST_TRUE(fallback.scores == fallback_ref.scores && fallback.q_values == fallback_ref.q_values)
}
END_SECTION

START_SECTION([EXTRA] a feature that is not finite is 0 in every scoring path)
{
  // The wrapper scores the rows of a RescoreInput itself in out_of_fold (the second pass), in learning_curve (the
  // validation counts) and in score(input, model, reference): a value that is not finite counts there as 0, as in
  // the PSMs that Percolator trains and scores. Rows with NaN or infinite values give the results of rows with 0.
  RescoreInput zeros;
  zeros.feature_names = StringList{"signal", "signal2", "noise"};
  std::mt19937 gen(5);
  std::normal_distribution<double> nd(0.0, 0.6);
  std::uniform_real_distribution<double> ud(0.0, 1.0);
  const std::size_t n_spectra = 6000;
  for (std::size_t s = 0; s < n_spectra; ++s)
  {
    const bool correct = ud(gen) < 0.5;
    zeros.features.push_back({(correct ? 1.0 : 0.0) + nd(gen), (correct ? 0.8 : 0.0) + nd(gen), ud(gen)});
    zeros.is_decoy.push_back(false);
    zeros.features.push_back({nd(gen), nd(gen), ud(gen)});
    zeros.is_decoy.push_back(true);
    for (int k = 0; k < 2; ++k)
    {
      zeros.scan_numbers.push_back(static_cast<int>(s));
      zeros.exp_masses.push_back(500.0 + 0.01 * static_cast<double>(s));
    }
  }
  RescoreInput non_finite = zeros;
  const double values[3] = {std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity(),
                            -std::numeric_limits<double>::infinity()};
  for (std::size_t r = 3; r < zeros.features.size(); r += 97)
  {
    const std::size_t j = (r / 97) % 3;
    zeros.features[r][j] = 0.0;
    non_finite.features[r][j] = values[(r / 97) % 3];
  }
  auto sameOutput = [](const RescoreOutput& a, const RescoreOutput& b)
  {
    bool same = a.scores.size() == b.scores.size() && a.q_values.size() == b.q_values.size() && a.peps.size() == b.peps.size();
    for (std::size_t i = 0; same && i < a.scores.size(); ++i)
    {
      same = a.scores[i] == b.scores[i] && a.q_values[i] == b.q_values[i] && a.peps[i] == b.peps[i];
    }
    return same;
  };
  for (const std::string mode : {"out_of_fold", "learning_curve"})
  {
    auto run = [&mode](const RescoreInput& in)
    {
      Percolator p;
      Param par = p.getDefaults();
      par.setValue("seed", 3);
      par.setValue("subset_mode", mode);
      par.setValue("subset_max_train", mode == "out_of_fold" ? 3000 : 0);
      par.setValue("subset_curve_start", 2000);
      p.setParameters(par);
      return p.rescore(in);
    };
    const RescoreOutput with_zeros = run(zeros);
    const RescoreOutput with_non_finite = run(non_finite);
    bool finite = true;
    for (double score : with_non_finite.scores) finite = finite && std::isfinite(score);
    STATUS(mode)
    TEST_TRUE(finite)
    TEST_TRUE(sameOutput(with_non_finite, with_zeros))
  }
  {
    Percolator p;
    Param par = p.getDefaults();
    par.setValue("seed", 3);
    p.setParameters(par);
    const PercolatorModel model = p.train(zeros);
    TEST_TRUE(sameOutput(p.score(non_finite, model, zeros), p.score(zeros, model, zeros)))
    TEST_TRUE(sameOutput(p.score(non_finite, model), p.score(zeros, model)))
  }
}
END_SECTION

START_SECTION([EXTRA] q-values in expected range)
{
  // Moderately separable data. Verify q-values are bounded [0, 1] and that
  // targets scoring high have low q-values on average.
  //
  // Deliberately NOT checking strict monotonicity across score-sorted rows:
  // Percolator computes q-values per CV fold and merges by score — the
  // merged sequence can have small out-of-order runs where per-fold q-value
  // estimates differ near tied scores. That's an upstream merge quirk,
  // not a property the wrapper is obliged to enforce.
  RescoreInput input;
  input.feature_names = StringList{"f", "noise"};
  std::srand(42);
  auto rand01 = []() { return static_cast<double>(std::rand()) / RAND_MAX; };
  const size_t n_per_class = 500;
  for (size_t i = 0; i < n_per_class; ++i)
  {
    const double t = 1.0 + 0.6 * (rand01() - 0.5) * 2.0;
    const double d = 0.0 + 0.6 * (rand01() - 0.5) * 2.0;
    input.features.push_back({t, rand01()});
    input.is_decoy.push_back(false);
    input.features.push_back({d, rand01()});
    input.is_decoy.push_back(true);
  }

  Percolator p;
  RescoreOutput out = p.rescore(input);

  // Every q-value must be in [0, 1].
  for (double q : out.q_values) TEST_TRUE(q >= 0.0 && q <= 1.0 + 1e-9)
  // Every PEP must be in [0, 1].
  for (double pep : out.peps)   TEST_TRUE(pep >= 0.0 && pep <= 1.0 + 1e-9)

  // Top-scoring targets should have low mean q-value; bottom-scoring decoys
  // should have high mean q-value.
  std::vector<size_t> idx(out.scores.size());
  std::iota(idx.begin(), idx.end(), 0);
  std::sort(idx.begin(), idx.end(),
    [&](size_t a, size_t b){ return out.scores[a] > out.scores[b]; });

  double mean_q_top = 0, mean_q_bot = 0;
  const size_t window = 50;
  for (size_t k = 0; k < window; ++k) mean_q_top += out.q_values[idx[k]];
  for (size_t k = out.q_values.size() - window; k < out.q_values.size(); ++k)
    mean_q_bot += out.q_values[idx[k]];
  mean_q_top /= window;
  mean_q_bot /= window;
  TEST_EQUAL(mean_q_top < mean_q_bot, true)
}
END_SECTION

START_SECTION((void rescore(std::vector<PeptideIdentification>& peptide_ids, const StringList& feature_names)))
{
  // Build a set of PeptideIdentifications with target/decoy meta values and
  // two numeric features; run rescore; verify percolator_score / _q_value /
  // _pep meta values landed on each hit and the target mean score > decoy mean.
  std::vector<PeptideIdentification> peps;
  std::srand(7);
  auto rand01 = []() { return static_cast<double>(std::rand()) / RAND_MAX; };

  const size_t n = 800;
  for (size_t i = 0; i < n; ++i)
  {
    const bool is_decoy = (i % 2 == 1);
    PeptideIdentification pid;
    pid.setRT(static_cast<double>(i) * 0.1);
    pid.setIdentifier("run1");
    PeptideHit hit;
    hit.setScore(0.0);
    hit.setMetaValue("target_decoy", is_decoy ? "decoy" : "target");
    const double f = (is_decoy ? 0.0 : 1.0) + 0.6 * (rand01() - 0.5) * 2.0;
    hit.setMetaValue("feat_sep", f);
    hit.setMetaValue("feat_noise", rand01());
    pid.insertHit(hit);
    peps.push_back(pid);
  }

  Percolator p;
  p.rescore(peps, StringList{"feat_sep", "feat_noise"});

  // Every hit has the three new meta values.
  double target_sum = 0, decoy_sum = 0;
  size_t n_targets = 0, n_decoys = 0;
  for (const auto& pid : peps)
  {
    TEST_EQUAL(pid.getHits().size(), 1)
    const auto& hit = pid.getHits()[0];
    TEST_TRUE(hit.metaValueExists("percolator_score"))
    TEST_TRUE(hit.metaValueExists("percolator_q_value"))
    TEST_TRUE(hit.metaValueExists("percolator_pep"))
    const double s = hit.getMetaValue("percolator_score");
    if (hit.getMetaValue("target_decoy").toString() == "decoy")
    { decoy_sum += s; ++n_decoys; }
    else
    { target_sum += s; ++n_targets; }
  }
  TEST_EQUAL(n_targets > 0, true)
  TEST_EQUAL(n_decoys > 0, true)
  TEST_EQUAL(target_sum / n_targets > decoy_sum / n_decoys, true)
}
END_SECTION

START_SECTION([EXTRA] missing target_decoy meta throws)
{
  std::vector<PeptideIdentification> peps;
  for (size_t i = 0; i < 20; ++i)
  {
    PeptideIdentification pid;
    PeptideHit h;
    h.setMetaValue("feat_x", 1.0);
    pid.insertHit(h);
    peps.push_back(pid);
  }
  Percolator perc;
  TEST_EXCEPTION(Exception::InvalidValue, perc.rescore(peps, StringList{"feat_x"}))
}
END_SECTION

START_SECTION([EXTRA] string meta values are features with the numbers they hold)
{
  // Adapters that read search engine scores from text store them as string meta values
  // (e.g. SageAdapter). Such features must train the same model as the same numbers stored as
  // doubles. They used to be read through DataValue's conversion to double, which yields an
  // unrelated number for a string, so all of them ended up with a weight of zero.
  std::vector<PeptideIdentification> numeric, text;
  std::srand(11);
  auto rand01 = []() { return static_cast<double>(std::rand()) / RAND_MAX; };
  // with all the digits a double needs to read back unchanged
  auto as_text = [](double value)
  {
    std::ostringstream text;
    text << std::setprecision(std::numeric_limits<double>::max_digits10) << value;
    return text.str();
  };
  for (size_t i = 0; i < 400; ++i)
  {
    const bool is_decoy = (i % 2 == 1);
    const double sep = (is_decoy ? 0.0 : 1.0) + 0.6 * (rand01() - 0.5) * 2.0;
    const double noise = rand01();

    PeptideIdentification pid;
    pid.setRT(static_cast<double>(i) * 0.1);
    pid.setIdentifier("run1");
    PeptideHit hit;
    hit.setMetaValue("target_decoy", is_decoy ? "decoy" : "target");
    hit.setMetaValue("feat_sep", sep);
    hit.setMetaValue("feat_noise", noise);
    pid.insertHit(hit);
    numeric.push_back(pid);

    // the same numbers as text
    PeptideHit& text_hit = pid.getHits()[0];
    text_hit.setMetaValue("feat_sep", as_text(sep));
    text_hit.setMetaValue("feat_noise", as_text(noise));
    TEST_TRUE(text_hit.getMetaValue("feat_sep").valueType() == DataValue::STRING_VALUE)
    text.push_back(pid);
  }

  Percolator from_numbers;
  from_numbers.rescore(numeric, StringList{"feat_sep", "feat_noise"});
  Percolator from_text;
  from_text.rescore(text, StringList{"feat_sep", "feat_noise"});

  // one weight vector per cross-validation split
  const std::vector<std::vector<double>>& numeric_weights = from_numbers.getSvmWeights();
  const std::vector<std::vector<double>>& text_weights = from_text.getSvmWeights();
  TEST_FALSE(numeric_weights.empty())
  TEST_TRUE(text_weights == numeric_weights)
  for (size_t i = 0; i < numeric.size(); ++i)
  {
    const PeptideHit& n = numeric[i].getHits()[0];
    const PeptideHit& t = text[i].getHits()[0];
    TEST_EQUAL(double(t.getMetaValue("percolator_score")), double(n.getMetaValue("percolator_score")))
    TEST_EQUAL(double(t.getMetaValue("percolator_q_value")), double(n.getMetaValue("percolator_q_value")))
    TEST_EQUAL(double(t.getMetaValue("percolator_pep")), double(n.getMetaValue("percolator_pep")))
  }

  // text that is not a number is an error, not an unrelated number
  text[3].getHits()[0].setMetaValue("feat_noise", "n/a");
  Percolator not_a_number;
  TEST_EXCEPTION(Exception::InvalidValue, not_a_number.rescore(text, StringList{"feat_sep", "feat_noise"}))
}
END_SECTION

START_SECTION([EXTRA] output makes sense on a realistic-scale dataset)
{
  // Scale-up sanity check: 2000 PSMs (1000 targets + 1000 decoys) with a
  // mildly informative 3-feature signal. Large enough that Percolator's
  // SanityCheck should be satisfied by the training signal and NOT fall
  // back to the default-direction reset path.
  //
  // Ground truth: true positives (first 500 targets) have
  //     f0 = +2 + noise, f1 = +1 + noise, f2 = noise
  // "hard" targets (next 500) have
  //     f0 = +0.5 + noise (near decoy distribution)
  // decoys have
  //     f0 = 0 + noise, f1 = 0 + noise, f2 = noise
  //
  // Expected:
  //   * mean target score > mean decoy score
  //   * top-100 scoring rows: >= 80 are targets (easy-positive detection)
  //   * bottom-100 scoring rows: >= 80 are decoys or hard-targets
  //   * q-value at the easy-positive range: well below 0.05 for many rows
  //   * all q-values, peps in [0, 1]
  //   * at least some targets have q < 0.01 (Percolator actually "found" them)

  std::srand(2026);
  auto rand01 = []() { return static_cast<double>(std::rand()) / RAND_MAX; };
  auto randn = [&]() {
    // Box-Muller
    double u1 = std::max(1e-9, rand01());
    double u2 = rand01();
    return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * M_PI * u2);
  };

  RescoreInput input;
  input.feature_names = StringList{"f0", "f1", "noise"};
  std::vector<bool> is_easy_target;  // ground-truth easy positives
  const size_t n_easy = 500, n_hard = 500, n_dec = 1000;

  for (size_t i = 0; i < n_easy; ++i)
  {
    input.features.push_back({+2.0 + 0.5 * randn(),
                              +1.0 + 0.5 * randn(),
                              randn()});
    input.is_decoy.push_back(false);
    is_easy_target.push_back(true);
  }
  for (size_t i = 0; i < n_hard; ++i)
  {
    input.features.push_back({+0.5 + 0.5 * randn(),
                              +0.5 * randn(),
                              randn()});
    input.is_decoy.push_back(false);
    is_easy_target.push_back(false);
  }
  for (size_t i = 0; i < n_dec; ++i)
  {
    input.features.push_back({+0.0 + 0.5 * randn(),
                              +0.0 * randn(),
                              randn()});
    input.is_decoy.push_back(true);
    is_easy_target.push_back(false);
  }

  Percolator p;
  Param par = p.getDefaults();
  par.setValue("seed", 2026);
  p.setParameters(par);
  RescoreOutput out = p.rescore(input);

  const size_t n = input.features.size();
  TEST_EQUAL(out.scores.size(), n)
  TEST_EQUAL(out.q_values.size(), n)
  TEST_EQUAL(out.peps.size(), n)

  // All outputs in valid ranges
  for (double q : out.q_values) TEST_TRUE(q >= 0.0 && q <= 1.0 + 1e-9)
  for (double pep : out.peps)   TEST_TRUE(pep >= 0.0 && pep <= 1.0 + 1e-9)

  // Sort indices by descending score
  std::vector<size_t> idx(n);
  std::iota(idx.begin(), idx.end(), 0);
  std::sort(idx.begin(), idx.end(),
    [&](size_t a, size_t b){ return out.scores[a] > out.scores[b]; });

  // Top 100: should be dominated by easy targets (80+/100 is expected)
  size_t top_targets = 0, top_easy = 0;
  for (size_t k = 0; k < 100; ++k)
  {
    if (!input.is_decoy[idx[k]]) ++top_targets;
    if (is_easy_target[idx[k]])  ++top_easy;
  }
  TEST_EQUAL(top_targets >= 80, true)
  TEST_EQUAL(top_easy >= 60, true)

  // Bottom 100: should be dominated by decoys (+ hard targets)
  size_t bot_non_easy = 0;
  for (size_t k = n - 100; k < n; ++k)
  {
    if (!is_easy_target[idx[k]]) ++bot_non_easy;
  }
  TEST_EQUAL(bot_non_easy >= 80, true)

  // Percolator should find some confident targets: count rows with q < 0.01
  size_t confident = 0;
  for (size_t i = 0; i < n; ++i)
  {
    if (!input.is_decoy[i] && out.q_values[i] < 0.01) ++confident;
  }
  // On this dataset with ~500 easy positives, Percolator should identify
  // at least 50 of them at q<0.01 when training succeeds. If the
  // SanityCheck fallback kicks in this number would be 0 — which is also
  // valid Percolator behavior on degenerate inputs but would indicate
  // this test is no longer actually stressing the trained path.
  TEST_EQUAL(confident >= 50, true)

  // PEPs should anti-correlate with SVM scores (higher score → lower PEP).
  // Spearman-style check: mean PEP of top-100 scored rows should be well
  // below mean PEP of bottom-100 scored rows.
  double top_pep_sum = 0, bot_pep_sum = 0;
  for (size_t k = 0; k < 100; ++k) top_pep_sum += out.peps[idx[k]];
  for (size_t k = n - 100; k < n; ++k) bot_pep_sum += out.peps[idx[k]];
  TEST_EQUAL(top_pep_sum / 100.0 < bot_pep_sum / 100.0, true)
}
END_SECTION

START_SECTION([EXTRA] report_as_main_score promotes a Percolator output to hit.getScore())
{
  // Build a small target/decoy set with a numeric meta feature and run the
  // high-level PeptideIdentification API with report_as_main_score="q-value".
  // Verify: hit.getScore() equals percolator_q_value, score_type is "q-value",
  // higher_score_better=false, and hits are re-ranked accordingly.
  // Build one shared dataset; both rescore runs consume an independent copy.
  std::srand(3);
  auto rand01 = []() { return static_cast<double>(std::rand()) / RAND_MAX; };
  auto randn = [&]() {
    double u1 = std::max(1e-9, rand01());
    return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * M_PI * rand01());
  };
  std::vector<PeptideIdentification> source;
  const size_t n = 800;
  for (size_t i = 0; i < n; ++i)
  {
    const bool is_decoy = (i % 2 == 1);
    PeptideIdentification pid;
    pid.setIdentifier("run1");
    pid.setRT(0.1 * i);
    PeptideHit hit;
    hit.setSequence(AASequence::fromString("PEPTIDER"));
    hit.setCharge(2);
    hit.setScore(42.0);                                // pre-rescore main score
    hit.setMetaValue("target_decoy", is_decoy ? "decoy" : "target");
    // Moderate overlap: clean enough to train, not so clean that percolator
    // trips "too good separation" or the median-decoy rescale check.
    hit.setMetaValue("f", (is_decoy ? 0.0 : 1.5) + 0.9 * randn());
    pid.insertHit(hit);
    source.push_back(std::move(pid));
  }

  // Run A: report_as_main_score="q-value" — hit score should end up == q-value.
  std::vector<PeptideIdentification> peps_a = source;
  {
    Percolator p;
    Param par = p.getDefaults();
    par.setValue("seed", 3);
    par.setValue("test_fdr",  0.1);
    par.setValue("train_fdr", 0.1);
    par.setValue("report_as_main_score", "q-value");
    p.setParameters(par);
    p.rescore(peps_a, StringList{"f"});
  }

  bool all_promoted = true;
  for (const auto& pid : peps_a)
  {
    if (pid.getHits().empty()) continue;
    if (pid.getScoreType() != "q-value") { all_promoted = false; break; }
    if (pid.isHigherScoreBetter()) { all_promoted = false; break; }
    const auto& hit = pid.getHits().front();
    const double qv = hit.getMetaValue("percolator_q_value");
    if (std::abs(hit.getScore() - qv) > 1e-12) { all_promoted = false; break; }
  }
  TEST_EQUAL(all_promoted, true)

  // Run B: default report_as_main_score="none" — hit score unchanged, but
  // percolator_* meta values still stamped.
  std::vector<PeptideIdentification> peps_b = source;
  {
    Percolator p;
    Param par = p.getDefaults();
    par.setValue("seed", 3);
    par.setValue("test_fdr",  0.1);
    par.setValue("train_fdr", 0.1);
    // report_as_main_score left at default "none"
    p.setParameters(par);
    p.rescore(peps_b, StringList{"f"});
  }
  TEST_EQUAL(peps_b.front().getHits().front().getScore(), 42.0)
  TEST_TRUE(peps_b.front().getHits().front().metaValueExists("percolator_q_value"))

  // Run C/D: report_as_main_score="pep" and "svm". Each has its own
  // promoted-meta-key, score_type label, and higher_score_better orientation
  // — and each branch sets all three independently in Percolator.cpp's
  // promotion block, so they can break independently of "q-value".
  struct PromoteCase
  {
    const char* mode;          // setValue("report_as_main_score", mode)
    const char* meta_key;      // hit meta value that must equal hit.getScore()
    const char* score_type;    // expected pid.getScoreType()
    bool        higher_better; // expected pid.isHigherScoreBetter()
  };
  for (const PromoteCase tc : {
    PromoteCase{"pep", "percolator_pep", "Posterior Error Probability", false},
    PromoteCase{"svm", "percolator_score", "svm",                       true },
  })
  {
    std::vector<PeptideIdentification> peps = source;
    Percolator p;
    Param par = p.getDefaults();
    par.setValue("seed", 3);
    par.setValue("test_fdr",  0.1);
    par.setValue("train_fdr", 0.1);
    par.setValue("report_as_main_score", tc.mode);
    p.setParameters(par);
    p.rescore(peps, StringList{"f"});

    bool all_ok = true;
    for (const auto& pid : peps)
    {
      if (pid.getHits().empty()) continue;
      if (pid.getScoreType() != tc.score_type)            { all_ok = false; break; }
      if (pid.isHigherScoreBetter() != tc.higher_better)  { all_ok = false; break; }
      const auto& hit = pid.getHits().front();
      const double promoted = hit.getMetaValue(tc.meta_key);
      if (std::abs(hit.getScore() - promoted) > 1e-12)    { all_ok = false; break; }
    }
    TEST_EQUAL(all_ok, true)
  }
}
END_SECTION

START_SECTION([EXTRA] post_processing_tdc: the loser of the target-decoy competition of a spectrum is not scored)
{
  // Target i and decoy i share a spectrum: the competition keeps the better of the two. The other row is missing from
  // Percolator's output; it gets SVM score -100, q-value 1 and PEP 1, below every scored row. (It used to get SVM score
  // 0, which after the normalization is the score at the FDR threshold: a losing target kept by a caller ranked there.)
  std::srand(11);
  auto rand01 = []() { return static_cast<double>(std::rand()) / RAND_MAX; };
  auto randn = [&]() {
    double u1 = std::max(1e-9, rand01());
    return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * M_PI * rand01());
  };
  RescoreInput input;
  input.feature_names = StringList{"f0"};
  for (size_t i = 0; i < 1200; ++i)
  {
    const bool decoy = i >= 600;
    input.features.push_back({(decoy ? 0.0 : 1.5) + randn()});
    input.is_decoy.push_back(decoy);
    input.scan_numbers.push_back(static_cast<int>(i % 600));
  }
  Percolator p;
  Param par = p.getDefaults();
  par.setValue("seed", 17);
  par.setValue("test_fdr", 0.05);
  par.setValue("train_fdr", 0.05);
  par.setValue("post_processing_tdc", "true");
  p.setParameters(par);
  const RescoreOutput out = p.rescore(input);
  ABORT_IF(out.scores.size() != input.features.size())
  Size pairs_with_one_loser = 0, losers_below_scored = 0;
  double lowest_scored = std::numeric_limits<double>::infinity();
  for (size_t i = 0; i < 1200; ++i)
  {
    if (out.scores[i] != -100.0) lowest_scored = std::min(lowest_scored, out.scores[i]);
  }
  for (size_t i = 0; i < 600; ++i)
  {
    for (const auto& [loser, winner] : {std::pair{i, i + 600}, std::pair{i + 600, i}})
    {
      if (out.scores[loser] == -100.0 && out.q_values[loser] == 1.0 && out.peps[loser] == 1.0 && out.scores[winner] != -100.0)
      {
        ++pairs_with_one_loser;
        losers_below_scored += out.scores[loser] < lowest_scored;
      }
    }
  }
  TEST_EQUAL(pairs_with_one_loser, 600)
  TEST_EQUAL(losers_below_scored, 600)
}
END_SECTION

START_SECTION([EXTRA] use_pi0: true or false forces pi0 and auto decides as the executable)
{
  // Build a dataset where pi0 correction clearly matters: plenty of well-
  // separated targets mixed with decoys. With usePi0=true q-values
  // get multiplied by a pi0 < 1 estimate, so turning pi0 off raises every
  // q-value at a given rank. Asserting strict "all q_off >= q_on" is too
  // brittle (Percolator's merge step can reshuffle ties), so instead check
  // that the means diverge in the expected direction.
  std::srand(11);
  auto rand01 = []() { return static_cast<double>(std::rand()) / RAND_MAX; };
  auto randn = [&]() {
    double u1 = std::max(1e-9, rand01());
    return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * M_PI * rand01());
  };
  // Moderate separation (targets ~1.5σ above decoys). Wide enough that
  // median decoy < score at FDR (both settings train), narrow enough that
  // pi0 bootstrap has real uncertainty to correct for.
  RescoreInput input;
  input.feature_names = StringList{"f0"};
  for (size_t i = 0; i < 600; ++i)
  {
    input.features.push_back({+1.5 + 1.0 * randn()});
    input.is_decoy.push_back(false);
  }
  for (size_t i = 0; i < 600; ++i)
  {
    input.features.push_back({0.0 + 1.0 * randn()});
    input.is_decoy.push_back(true);
  }

  Percolator p_on, p_off;
  for (auto* p : {&p_on, &p_off})
  {
    Param par = p->getDefaults();
    par.setValue("seed", 17);
    par.setValue("test_fdr",  0.05);
    par.setValue("train_fdr", 0.05);
    p->setParameters(par);
  }
  {
    Param par = p_on.getParameters();
    par.setValue("use_pi0", "true");
    p_on.setParameters(par);
    par = p_off.getParameters();
    par.setValue("use_pi0", "false");
    p_off.setParameters(par);
  }

  RescoreOutput out_on  = p_on.rescore(input);
  RescoreOutput out_off = p_off.rescore(input);

  // Verify the public getPi0() contract: with use_pi0=false, the merged-set
  // pi0 estimation is bypassed and pi0 stays at the Scores constructor's
  // default 1.0 — matches the header doc claim.
  TEST_REAL_SIMILAR(p_off.getPi0(), 1.0)
  // And with use_pi0=true, pi0 is estimated from the data, so it
  // must be strictly < 1.0 on a fixture with any null fraction at all.
  TEST_TRUE(p_on.getPi0() < 1.0)

  // use_pi0=auto (default) decides as the percolator executable: pi0 only for its mix-max procedure, i.e. without
  // post_processing_tdc on input from separate target and decoy searches (a spectrum with target and decoy PSMs).
  {
    Percolator p_auto;
    Param par = p_auto.getDefaults();
    par.setValue("seed", 17);
    par.setValue("test_fdr",  0.05);
    par.setValue("train_fdr", 0.05);
    p_auto.setParameters(par);
    p_auto.rescore(input);
    TEST_REAL_SIMILAR(p_auto.getPi0(), 1.0) // post_processing_tdc (default)
    par.setValue("post_processing_tdc", "false");
    p_auto.setParameters(par);
    p_auto.rescore(input);
    TEST_REAL_SIMILAR(p_auto.getPi0(), 1.0) // each row its own spectrum: concatenated search
    RescoreInput separate = input;
    for (size_t i = 0; i < input.features.size(); ++i) separate.scan_numbers.push_back(static_cast<int>(i % 600));
    p_auto.rescore(separate);
    TEST_TRUE(p_auto.getPi0() < 1.0) // target i and decoy i share a spectrum: separate searches
  }

  // Mean target q over top-100 ranked targets should be strictly lower when
  // pi0 is on (because q is scaled by pi0 < 1).
  std::vector<size_t> idx(input.features.size());
  std::iota(idx.begin(), idx.end(), 0);
  std::sort(idx.begin(), idx.end(),
    [&](size_t a, size_t b){ return out_on.scores[a] > out_on.scores[b]; });
  double mean_on = 0, mean_off = 0;
  size_t counted = 0;
  for (size_t k = 0; k < idx.size() && counted < 100; ++k)
  {
    if (input.is_decoy[idx[k]]) continue;
    mean_on  += out_on.q_values[idx[k]];
    mean_off += out_off.q_values[idx[k]];
    ++counted;
  }
  TEST_EQUAL(counted, 100)
  TEST_TRUE(mean_on < mean_off)

  // train_use_pi0: training with pi0 and reporting without it gives the scores of use_pi0 'true' and the q-values
  // (decoys + 1) / targets on them, with and without target-decoy competition
  for (const std::string tdc : {"true", "false"})
  {
    Percolator with_pi0, trained_with_pi0;
    Param par = p_on.getParameters();
    par.setValue("post_processing_tdc", tdc);
    with_pi0.setParameters(par);
    par.setValue("use_pi0", "false");
    TEST_EQUAL(par.getValue("train_use_pi0").toString(), "same")
    par.setValue("train_use_pi0", "true");
    trained_with_pi0.setParameters(par);
    const RescoreOutput reference = with_pi0.rescore(input);
    const RescoreOutput split = trained_with_pi0.rescore(input);
    TEST_TRUE(with_pi0.getPi0() < 1.0)
    TEST_REAL_SIMILAR(trained_with_pi0.getPi0(), 1.0)
    TEST_TRUE(split.scores == reference.scores)

    std::vector<size_t> order(input.features.size());
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) { return split.scores[a] > split.scores[b]; });
    std::vector<double> expected(order.size());
    size_t targets = 0, decoys = 0;
    for (size_t k = 0; k < order.size();)
    {
      // PSMs with the same score count together (the merge of the folds makes some)
      size_t end = k;
      for (; end < order.size() && split.scores[order[end]] == split.scores[order[k]]; ++end) { ++(input.is_decoy[order[end]] ? decoys : targets); }
      std::fill(expected.begin() + k, expected.begin() + end,
                std::min(1.0, static_cast<double>(decoys + 1) / static_cast<double>(std::max<size_t>(targets, 1))));
      k = end;
    }
    for (size_t k = order.size(); k-- > 1;) { expected[k - 1] = std::min(expected[k - 1], expected[k]); }
    size_t different = 0;
    for (size_t k = 0; k < order.size(); ++k)
    {
      if (!input.is_decoy[order[k]]) { different += std::fabs(split.q_values[order[k]] - expected[k]) > 1e-9; }
    }
    TEST_EQUAL(different, 0)
  }
}
END_SECTION

START_SECTION((bool usedDefaultDirection() const))
{
  Percolator p;
  Param param = p.getDefaults();
  param.setValue("seed", 42);
  p.setParameters(param);
  TEST_FALSE(p.usedDefaultDirection())

  // Separable targets: the learned model identifies at least as many targets as the best single feature
  // and passes the sanity check. With fewer targets it would not: q-values count the decoys + 1, so a
  // held-out fold needs about 1 / test_fdr targets above its first decoy for any q < test_fdr.
  RescoreInput separable;
  separable.feature_names = StringList{"separator", "noise"};
  for (size_t i = 0; i < 600; ++i)
  {
    separable.features.push_back({+1.0 + 0.003 * static_cast<double>(i), static_cast<double>(i % 7)});
    separable.is_decoy.push_back(false);
  }
  for (size_t i = 0; i < 600; ++i)
  {
    separable.features.push_back({-1.0 + 0.003 * static_cast<double>(i), static_cast<double>(i % 11)});
    separable.is_decoy.push_back(true);
  }
  p.rescore(separable);
  TEST_FALSE(p.usedDefaultDirection())

  // Targets and decoys with the same feature values (like a blank run; low-discrepancy sequences, so targets
  // and decoys interleave): no target at q < test_fdr, so the sanity check replaces the learned model by the
  // default direction.
  RescoreInput noise;
  noise.feature_names = StringList{"f0", "f1"};
  for (size_t i = 0; i < 600; ++i)
  {
    noise.features.push_back({std::fmod(0.6180339887 * static_cast<double>(i), 1.0),
                              std::fmod(0.7548776662 * static_cast<double>(i), 1.0)});
    noise.is_decoy.push_back(i % 2 == 1);
  }
  p.rescore(noise);
  TEST_TRUE(p.usedDefaultDirection())

  // Each call reports its own outcome.
  p.train(separable);
  TEST_FALSE(p.usedDefaultDirection())
}
END_SECTION

START_SECTION([EXTRA] nonparametric PEP with fewer than 4 distinct scores)
{
  // A feature that does not separate targets from decoys and takes only two
  // values yields fewer than 4 PEP bins, which are padded to 4 for the PEP
  // spline. They used to be padded with tied scores, so the spline asserted
  // (dx > 0) in Debug builds and divided by zero in Release builds (Percolator
  // before upstream #408). Seen with ProSE -rescore, which uses these settings.
  RescoreInput input;
  input.feature_names = StringList{"f0"};
  for (size_t i = 0; i < 200; ++i)
  {
    input.features.push_back({static_cast<double>(i % 2)});
    input.is_decoy.push_back(i >= 100);
  }

  Percolator p;
  Param par = p.getDefaults();
  par.setValue("seed", 17);
  par.setValue("train_best_positive", "true");
  par.setValue("post_processing_tdc", "true");
  par.setValue("subset_max_train", 0);
  par.setValue("pep_method", "nonparametric");
  p.setParameters(par);

  RescoreOutput out = p.rescore(input);
  TEST_EQUAL(out.peps.size(), input.features.size())
  std::set<double> distinct_scores(out.scores.begin(), out.scores.end());
  TEST_TRUE(distinct_scores.size() < 4)
  bool peps_valid = true;
  for (double pep : out.peps)
  {
    peps_valid = peps_valid && std::isfinite(pep) && pep >= 0.0 && pep <= 1.0;
  }
  TEST_TRUE(peps_valid)
}
END_SECTION

START_SECTION([EXTRA] malformed input throws InvalidValue)
{
  // Empty input
  {
    Percolator p;
    RescoreInput input;
    TEST_EXCEPTION(Exception::InvalidValue, p.rescore(input))
  }
  // Length mismatch between features and is_decoy
  {
    Percolator p;
    RescoreInput input;
    input.features.push_back({1.0});
    input.features.push_back({1.0});
    input.is_decoy.push_back(false);
    TEST_EXCEPTION(Exception::InvalidValue, p.rescore(input))
  }
  // Uneven feature row lengths
  {
    Percolator p;
    RescoreInput input;
    input.features.push_back({1.0, 2.0});
    input.features.push_back({1.0});
    input.is_decoy.push_back(false);
    input.is_decoy.push_back(true);
    TEST_EXCEPTION(Exception::InvalidValue, p.rescore(input))
  }
}
END_SECTION

START_SECTION(([EXTRA] RescoreInput: the dense feature_matrix in place of features, same results))
{
  const RescoreInput nested = makeModeratelySeparableInput_(400, 11);
  RescoreInput dense = nested;
  dense.features.clear();
  for (const std::vector<double>& row : nested.features) dense.feature_matrix.insert(dense.feature_matrix.end(), row.begin(), row.end());
  TEST_EQUAL(dense.rowCount(), nested.rowCount())
  TEST_EQUAL(dense.featureCount(), 2)
  TEST_EQUAL(dense.row(5)[1], nested.features[5][1])

  // rescore(), train() and score() read the rows of either layout
  Percolator p1, p2;
  const RescoreOutput out_nested = p1.rescore(nested);
  const RescoreOutput out_dense = p2.rescore(dense);
  TEST_EQUAL(out_dense.scores == out_nested.scores, true)
  TEST_EQUAL(out_dense.q_values == out_nested.q_values, true)
  TEST_EQUAL(out_dense.peps == out_nested.peps, true)
  const PercolatorModel model_nested = p1.train(nested);
  const PercolatorModel model_dense = p2.train(dense);
  TEST_EQUAL(model_dense.weights == model_nested.weights, true)
  TEST_EQUAL(p2.score(dense, model_dense).scores == p1.score(nested, model_nested).scores, true)

  // malformed: rows in both layouts, a matrix that does not hold is_decoy.size() rows, no feature names
  RescoreInput both = dense;
  both.features = nested.features;
  TEST_EXCEPTION(Exception::InvalidValue, p1.rescore(both))
  RescoreInput short_matrix = dense;
  short_matrix.feature_matrix.pop_back();
  TEST_EXCEPTION(Exception::InvalidValue, p1.rescore(short_matrix))
  RescoreInput no_names = dense;
  no_names.feature_names.clear();
  TEST_EXCEPTION(Exception::InvalidValue, p1.rescore(no_names))
}
END_SECTION

START_SECTION((PercolatorModel train(const RescoreInput& input)))
{
  RescoreInput input = makeModeratelySeparableInput_(300, 42);

  Percolator p;
  Param par = p.getDefaults();
  par.setValue("seed", 17);
  p.setParameters(par);

  PercolatorModel model = p.train(input);

  TEST_EQUAL(model.format_version, 1)
  TEST_EQUAL(model.feature_names.size(), 2u)
  TEST_EQUAL(model.feature_names[0], "signal")
  TEST_EQUAL(model.feature_names[1], "noise")
  TEST_EQUAL(model.weights.size(), 3u)  // 2 features + 1 bias
  TEST_EQUAL(model.normalizer_type, "stdv")
  TEST_EQUAL(model.seed, 17)
  // Signal weight should be positive (targets have higher signal than decoys).
  TEST_TRUE(model.weights[0] > 0.0)
}
END_SECTION

START_SECTION((RescoreOutput score(const RescoreInput& input, const PercolatorModel& model)))
{
  // Train on A, score A. Target median score > decoy median score.
  RescoreInput input = makeModeratelySeparableInput_(300, 42);
  Percolator p;
  Param par = p.getDefaults();
  par.setValue("seed", 17);
  p.setParameters(par);

  PercolatorModel model = p.train(input);
  RescoreOutput out = p.score(input, model);

  TEST_EQUAL(out.scores.size(), input.features.size())
  TEST_EQUAL(out.q_values.size(), input.features.size())
  TEST_EQUAL(out.peps.size(), input.features.size())
  TEST_TRUE(medianTargetBeatsDecoy_(out, input))
}
END_SECTION

START_SECTION([EXTRA] train on A score disjoint B)
{
  // Independent datasets drawn from the same distribution.
  RescoreInput A = makeModeratelySeparableInput_(300, 42);
  RescoreInput B = makeModeratelySeparableInput_(300, 99);

  Percolator p;
  Param par = p.getDefaults();
  par.setValue("seed", 17);
  p.setParameters(par);

  PercolatorModel model = p.train(A);
  RescoreOutput out = p.score(B, model);

  TEST_EQUAL(out.scores.size(), B.features.size())
  TEST_TRUE(medianTargetBeatsDecoy_(out, B))
}
END_SECTION

START_SECTION([EXTRA] train then score on same overlapping input)
{
  // Exercises the unified train+score path on data that is NOT trivially
  // separable (significant target/decoy overlap). Confirms:
  //  1. checkSeparationAndSetPi0 does NOT fire (scoring the training rows
  //     with averaged weights is safe when class distributions overlap).
  //  2. q-values and PEPs land in [0, 1].
  //  3. Target median score still > decoy median.
  //  4. Scores correlate with rescore()'s CV-merge output on the same input,
  //     even though the two paths use different scoring policies (averaged
  //     weights vs per-fold weights). We check Spearman-style agreement via
  //     the fraction of concordant target/decoy pairs in the top decile —
  //     both paths should rank targets above decoys with high probability.
  RescoreInput input = makeModeratelySeparableInput_(400, 42);

  Percolator p_tr, p_re;
  for (auto* p : {&p_tr, &p_re})
  {
    Param par = p->getDefaults();
    par.setValue("seed", 17);
    p->setParameters(par);
  }

  PercolatorModel model = p_tr.train(input);
  RescoreOutput out_ts = p_tr.score(input, model);  // train+score, avg-weights
  RescoreOutput out_re = p_re.rescore(input);       // CV-merge

  // (1) and (2): q-values / PEPs bounded
  for (double q : out_ts.q_values) TEST_TRUE(q >= 0.0 && q <= 1.0 + 1e-9)
  for (double p : out_ts.peps)     TEST_TRUE(p >= 0.0 && p <= 1.0 + 1e-9)

  // (3): target median > decoy median for the train+score path
  TEST_TRUE(medianTargetBeatsDecoy_(out_ts, input))

  // (4): both paths rank targets above decoys with similar fidelity.
  // Count concordant target/decoy pairs in the top 20% of each ranking.
  auto concordantRate = [&](const RescoreOutput& o) {
    std::vector<size_t> idx(o.scores.size());
    std::iota(idx.begin(), idx.end(), 0);
    std::sort(idx.begin(), idx.end(),
      [&](size_t a, size_t b){ return o.scores[a] > o.scores[b]; });
    const size_t top = idx.size() / 5;
    size_t tgt = 0;
    for (size_t k = 0; k < top; ++k) if (!input.is_decoy[idx[k]]) ++tgt;
    return static_cast<double>(tgt) / static_cast<double>(top);
  };
  const double rate_ts = concordantRate(out_ts);
  const double rate_re = concordantRate(out_re);
  // Both should have >70% targets in the top 20% (moderate separation).
  TEST_TRUE(rate_ts > 0.70)
  TEST_TRUE(rate_re > 0.70)
  // And they should agree closely — within 10 percentage points.
  TEST_TRUE(std::abs(rate_ts - rate_re) < 0.10)
}
END_SECTION

START_SECTION((RescoreOutput score(const RescoreInput& input, const PercolatorModel& model, const RescoreInput& reference)))
{
  // A model scores rows on the scale of a reference (its training set): a row of the reference gets the score and PEP
  // that the reference's own scoring gives it, whatever other rows are scored with it, and the PEPs of other rows come
  // from the reference's score -> PEP function (non-increasing in the score), not from their own few rows.
  RescoreInput reference = makeModeratelySeparableInput_(300, 42);
  Percolator p;
  Param par = p.getDefaults();
  par.setValue("seed", 17);
  p.setParameters(par);
  const PercolatorModel model = p.train(reference);
  const RescoreOutput ref = p.score(reference, model);

  RescoreInput some;
  some.feature_names = reference.feature_names;
  std::vector<size_t> rows;
  for (size_t i = 0; i < reference.features.size(); i += 37) { rows.push_back(i); }
  for (size_t i : rows)
  {
    some.features.push_back(reference.features[i]);
    some.is_decoy.push_back(reference.is_decoy[i]);
  }
  const RescoreOutput out = p.score(some, model, reference);
  ABORT_IF(out.scores.size() != rows.size())
  for (size_t k = 0; k < rows.size(); ++k)
  {
    TEST_REAL_SIMILAR(out.scores[k], ref.scores[rows[k]])
    TEST_REAL_SIMILAR(out.peps[k], ref.peps[rows[k]])
  }
  // other rows, e.g. of a second, small set: a PEP that does not increase with the score
  const RescoreInput small = makeModeratelySeparableInput_(20, 99);
  const RescoreOutput small_out = p.score(small, model, reference);
  ABORT_IF(small_out.scores.size() != small.features.size())
  std::vector<std::pair<double, double>> by_score;
  for (size_t i = 0; i < small_out.scores.size(); ++i) { by_score.emplace_back(small_out.scores[i], small_out.peps[i]); }
  std::sort(by_score.begin(), by_score.end());
  bool non_increasing = true;
  for (size_t i = 1; i < by_score.size(); ++i) { non_increasing = non_increasing && by_score[i].second <= by_score[i - 1].second + 1e-12; }
  TEST_TRUE(non_increasing)
}
END_SECTION

START_SECTION([EXTRA] score() is reproducible: the same rows and model give the same q-values and PEPs)
{
  // pi0 is estimated by bootstrap, with Percolator's random number generator; the q-values and PEPs of score() must
  // not depend on what drew from it before (e.g. a previous score()). Several inputs, as only some are sensitive.
  // Without post_processing_tdc and with use_pi0 'true', so that pi0 is estimated (mix-max): 'auto' (default) would
  // take these rows, each its own spectrum, for a concatenated search and not estimate pi0.
  PercolatorModel model;
  model.feature_names = StringList{"signal", "noise"};
  model.weights = {2.0, 0.1, -0.5};
  model.normalizer_type = "none";
  Percolator p;
  Param par = p.getDefaults();
  par.setValue("post_processing_tdc", "false");
  par.setValue("use_pi0", "true");
  p.setParameters(par);
  Size differing_rows = 0;
  for (unsigned seed = 1; seed <= 20; ++seed)
  {
    const RescoreInput input = makePortableModeratelySeparableInput_(300, seed);
    const RescoreOutput first = p.score(input, model);
    const RescoreOutput second = p.score(input, model);
    ABORT_IF(first.peps.size() != second.peps.size() || first.q_values.size() != second.q_values.size())
    for (size_t i = 0; i < first.peps.size(); ++i)
    {
      if (first.peps[i] != second.peps[i] || first.q_values[i] != second.q_values[i]) { ++differing_rows; }
    }
  }
  TEST_EQUAL(differing_rows, 0)
}
END_SECTION

START_SECTION([EXTRA] score rejects feature-count mismatch)
{
  RescoreInput input = makeModeratelySeparableInput_(300, 42);
  Percolator p;
  PercolatorModel model = p.train(input);

  // Drop one feature from each row, keep the same feature_names (mismatch on size).
  RescoreInput bad = input;
  for (auto& row : bad.features) row.pop_back();
  bad.feature_names.pop_back();
  TEST_EXCEPTION(Exception::InvalidValue, p.score(bad, model))
}
END_SECTION

START_SECTION([EXTRA] score rejects feature-name mismatch)
{
  RescoreInput input = makeModeratelySeparableInput_(300, 42);
  Percolator p;
  PercolatorModel model = p.train(input);

  // Swap feature_names — same count, different labels at same position.
  RescoreInput bad = input;
  bad.feature_names = StringList{"signal", "different_name"};
  TEST_EXCEPTION(Exception::InvalidValue, p.score(bad, model))
}
END_SECTION

START_SECTION((void storeWeights(const std::string& filename) const))
{
  std::string file;
  NEW_TMP_FILE(file);
  Percolator p;
  Param par = p.getDefaults();
  par.setValue("seed", 17);
  p.setParameters(par);
  TEST_EXCEPTION(Exception::MissingInformation, p.storeWeights(file)) // nothing trained yet

  const RescoreInput input = makePortableModeratelySeparableInput_(300, 42);
  p.rescore(input);
  p.storeWeights(file);
  // as the percolator executable writes it with -w: three comment lines, then per fold the feature names and m0, the
  // weights of the normalized features and those of the raw features
  std::vector<std::string> comments;
  std::vector<std::vector<std::string>> rows;
  readWeightsFile_(file, comments, rows);
  TEST_EQUAL(comments.size(), 3)
  TEST_EQUAL(rows.size(), 9)
  const std::vector<std::string> header{"signal", "noise", "m0"};
  bool shape = rows.size() == 9;
  for (std::size_t f = 0; shape && f < 3; ++f)
  {
    shape = rows[3 * f] == header && rows[3 * f + 1].size() == 3 && rows[3 * f + 2].size() == 3;
  }
  TEST_TRUE(shape)
  // the raw weights (4 decimals) average to getSvmWeights()
  const std::vector<std::vector<double>>& svm_weights = p.getSvmWeights();
  TEST_EQUAL(svm_weights.size(), 1)
  TOLERANCE_ABSOLUTE(1e-4)
  for (std::size_t j = 0; shape && j < 3; ++j)
  {
    double avg = 0.0;
    for (std::size_t f = 0; f < 3; ++f) avg += std::stod(rows[3 * f + 2][j]) / 3.0;
    TEST_REAL_SIMILAR(avg, svm_weights[0][j])
  }
  TOLERANCE_ABSOLUTE(1e-5)
  // the signal separates targets from decoys in every fold
  bool signal_positive = shape;
  for (std::size_t f = 0; shape && f < 3; ++f) signal_positive = signal_positive && std::stod(rows[3 * f + 2][0]) > 0.0;
  TEST_TRUE(signal_positive)

  // train() writes its models too; score() keeps them
  auto contents = [](const std::string& filename)
  {
    std::ifstream is(filename.c_str());
    return std::string(std::istreambuf_iterator<char>(is), std::istreambuf_iterator<char>());
  };
  const std::string after_rescore = contents(file);
  PercolatorModel model = p.train(makePortableModeratelySeparableInput_(300, 7));
  p.storeWeights(file);
  const std::string after_train = contents(file);
  TEST_NOT_EQUAL(after_train, after_rescore)
  p.score(input, model);
  p.storeWeights(file);
  TEST_EQUAL(contents(file), after_train)
  // a fresh instance writes the same file for the same input and seed
  Percolator q;
  q.setParameters(par);
  q.rescore(input);
  q.storeWeights(file);
  TEST_EQUAL(contents(file), after_rescore)

  // a call that fails leaves no model to write (not the previous call's)
  RescoreInput malformed;
  malformed.features.push_back({1.0});
  malformed.features.push_back({1.0});
  malformed.is_decoy.push_back(false);
  TEST_EXCEPTION(Exception::InvalidValue, q.rescore(malformed))
  TEST_EXCEPTION(Exception::MissingInformation, q.storeWeights(file))
  q.rescore(input);
  TEST_EXCEPTION(Exception::InvalidValue, q.train(malformed))
  TEST_EXCEPTION(Exception::MissingInformation, q.storeWeights(file))

  // a feature name with a line break: the weights output can't be split by fold, so there is no weights file (and the
  // rescoring is not affected)
  RescoreInput line_break = input;
  line_break.feature_names = StringList{"sig\nnal", "noise"};
  const RescoreOutput line_break_out = q.rescore(line_break);
  TEST_EQUAL(line_break_out.scores.size(), input.features.size())
  TEST_EXCEPTION(Exception::MissingInformation, q.storeWeights(file))

  // a feature name starting with '#' is a feature name, not a comment
  RescoreInput hash_named = input;
  hash_named.feature_names = StringList{"#signal", "noise"};
  q.rescore(hash_named);
  q.storeWeights(file);
  readWeightsFile_(file, comments, rows);
  bool hash_header = comments.size() == 3 && rows.size() == 9;
  for (std::size_t f = 0; hash_header && f < 3; ++f) hash_header = rows[3 * f] == std::vector<std::string>{"#signal", "noise", "m0"};
  TEST_TRUE(hash_header)

  TEST_EXCEPTION(Exception::UnableToCreateFile, p.storeWeights(file + "_no_such_dir/x.weights"))
}
END_SECTION

START_SECTION((static void markRescoredRuns(std::vector<ProteinIdentification>& runs, const std::string& tool, const std::vector<std::pair<std::string, DataValue>>& settings, const std::string& version = VENDORED_VERSION)))
{
  std::vector<ProteinIdentification> runs(2);
  runs[0].setSearchEngine("SearchEngineX");
  runs[0].getSearchParameters().setMetaValue("Percolator:markRescoredRuns_test_stale", "from an earlier rescoring");
  runs[1].getSearchParameters().setMetaValue("extra_features", "hyperscore");
  runs[1].setScoreSoftware("Posterior Error Probability", "IDPosteriorErrorProbability", "3.7.0");
  Percolator::markRescoredRuns(runs, "SomeTool",
                               {{"markRescoredRuns_test_b", 0.05},
                                {"markRescoredRuns_test_a", "true"},
                                {"markRescoredRuns_test_c", 3},
                                {"markRescoredRuns_test_stale", DataValue::EMPTY}});
  for (const ProteinIdentification& run : runs)
  {
    TEST_EQUAL(run.getSearchEngine(), "Percolator")
    TEST_EQUAL(run.getSearchEngineVersion(), "3.09-vendored")
    TEST_EQUAL(run.getMetaValue("percolator").toString(), "SomeTool")
    const ProteinIdentification::SearchParameters& sp = run.getSearchParameters();
    TEST_REAL_SIMILAR(static_cast<double>(sp.getMetaValue("Percolator:markRescoredRuns_test_b")), 0.05)
    TEST_EQUAL(sp.getMetaValue("Percolator:markRescoredRuns_test_a").valueType(), DataValue::STRING_VALUE)
    TEST_EQUAL(sp.getMetaValue("Percolator:markRescoredRuns_test_a").toString(), "true")
    TEST_EQUAL(sp.getMetaValue("Percolator:markRescoredRuns_test_c").valueType(), DataValue::INT_VALUE)
    TEST_EQUAL(static_cast<int>(sp.getMetaValue("Percolator:markRescoredRuns_test_c")), 3)
    // an empty value removes the meta value
    TEST_FALSE(sp.metaValueExists("Percolator:markRescoredRuns_test_stale"))
  }
  // other search parameters stay; the producers of derived scores recorded before go
  TEST_EQUAL(runs[1].getSearchParameters().getMetaValue("extra_features").toString(), "hyperscore")
  TEST_EQUAL(runs[1].getScoreSoftware("Posterior Error Probability").first, "Percolator") // the search engine, as without a record
  // new meta values in the order given (the order of the output files)
  std::vector<std::string> keys;
  runs[0].getSearchParameters().getKeys(keys);
  TEST_EQUAL(ListUtils::concatenate(keys, ","),
             "Percolator:markRescoredRuns_test_b,Percolator:markRescoredRuns_test_a,Percolator:markRescoredRuns_test_c")

  // another version, e.g. of the percolator executable
  Percolator::markRescoredRuns(runs, "SomeTool", {}, "3.07");
  TEST_EQUAL(runs[0].getSearchEngineVersion(), "3.07")
}
END_SECTION

START_SECTION([EXTRA] storeWeights: the weights file holds the learned models that scored the PSMs)
{
  // Two informative features and noise, 1000 targets and 1000 decoys: the learned model passes the sanity check (unlike
  // the small test inputs, where Percolator falls back to the best single feature). After the cross-validation, each
  // fold's model is rescaled as its test set's scores were, so applying a fold's raw weights to a row's features gives
  // the row's SVM score if the row was in that fold's test set.
  std::mt19937 gen(5);
  auto rand01 = [&gen]() { return (static_cast<double>(gen()) + 0.5) / 4294967296.0; };
  auto randn = [&rand01]() { return std::sqrt(-2.0 * std::log(rand01())) * std::cos(2.0 * M_PI * rand01()); };
  RescoreInput input;
  input.feature_names = StringList{"f0", "f1", "noise"};
  for (std::size_t i = 0; i < 2000; ++i)
  {
    const bool decoy = i >= 1000;
    const double mu = decoy ? 0.0 : 1.5;
    input.features.push_back({mu + randn(), mu + randn(), randn()});
    input.is_decoy.push_back(decoy);
  }
  Percolator p;
  Param par = p.getDefaults();
  par.setValue("seed", 1);
  p.setParameters(par);
  const RescoreOutput out = p.rescore(input);
  TEST_FALSE(p.usedDefaultDirection())
  std::string file;
  NEW_TMP_FILE(file);
  p.storeWeights(file);

  std::vector<std::string> comments;
  std::vector<std::vector<std::string>> rows;
  readWeightsFile_(file, comments, rows);
  TEST_EQUAL(rows.size(), 9)
  std::vector<std::vector<double>> raw(3);
  for (std::size_t f = 0; f < 3 && rows.size() == 9; ++f)
  {
    for (const std::string& w : rows[3 * f + 2]) raw[f].push_back(std::stod(w));
  }
  // the learned models: both informative features count in every fold
  bool learned = rows.size() == 9;
  for (std::size_t f = 0; learned && f < 3; ++f) learned = raw[f].size() == 4 && raw[f][0] > 0.0 && raw[f][1] > 0.0;
  TEST_TRUE(learned)

  // every row's score is that of one fold's model (up to the printed 4 decimals of the weights), and each fold scored
  // about a third of the rows
  std::vector<std::size_t> scored_by(3, 0);
  std::size_t unexplained = 0;
  for (std::size_t i = 0; learned && i < input.features.size(); ++i)
  {
    const std::vector<double>& x = input.features[i];
    const double tolerance = 5e-5 * (1.0 + std::abs(x[0]) + std::abs(x[1]) + std::abs(x[2])) + 1e-9;
    std::size_t matches = 0;
    for (std::size_t f = 0; f < 3; ++f)
    {
      const double predicted = raw[f][0] * x[0] + raw[f][1] * x[1] + raw[f][2] * x[2] + raw[f][3];
      if (std::abs(predicted - out.scores[i]) <= tolerance)
      {
        ++matches;
        ++scored_by[f];
      }
    }
    if (matches == 0) ++unexplained;
  }
  TEST_EQUAL(unexplained, 0)
  STATUS("rows scored by the folds' models: " << scored_by[0] << ", " << scored_by[1] << ", " << scored_by[2])
  bool thirds = true;
  for (std::size_t f = 0; f < 3; ++f) thirds = thirds && scored_by[f] > 500 && scored_by[f] < 850;
  TEST_TRUE(thirds)
}
END_SECTION

START_SECTION((static void saveModel(const PercolatorModel& model, const String& filename)))
{
  RescoreInput input = makeModeratelySeparableInput_(300, 42);
  Percolator p;
  Param par = p.getDefaults();
  par.setValue("seed", 17);
  p.setParameters(par);

  PercolatorModel model = p.train(input);

  std::string tmp;
  NEW_TMP_FILE(tmp);
  Percolator::saveModel(model, tmp);

  PercolatorModel loaded = Percolator::loadModel(tmp);
  TEST_EQUAL(loaded.format_version, model.format_version)
  TEST_EQUAL(loaded.normalizer_type, model.normalizer_type)
  TEST_EQUAL(loaded.seed, model.seed)
  TEST_EQUAL(loaded.feature_names.size(), model.feature_names.size())
  for (size_t i = 0; i < model.feature_names.size(); ++i)
  {
    TEST_EQUAL(loaded.feature_names[i], model.feature_names[i])
  }
  TEST_EQUAL(loaded.weights.size(), model.weights.size())
  for (size_t i = 0; i < model.weights.size(); ++i)
  {
    TEST_REAL_SIMILAR(loaded.weights[i], model.weights[i])
  }

  // Round-trip scoring: loaded model produces identical scores.
  RescoreOutput out_mem  = p.score(input, model);
  RescoreOutput out_disk = p.score(input, loaded);
  bool all_equal = out_mem.scores.size() == out_disk.scores.size();
  for (size_t i = 0; all_equal && i < out_mem.scores.size(); ++i)
  {
    if (std::abs(out_mem.scores[i] - out_disk.scores[i]) > 1e-9) all_equal = false;
  }
  TEST_EQUAL(all_equal, true)
}
END_SECTION

START_SECTION((static PercolatorModel loadModel(const String& filename)))
{
  // Covered by the save-model round-trip section above.
  // Verify negative cases here: missing file and malformed content.
  std::string nonexistent;
  NEW_TMP_FILE(nonexistent);
  std::remove(nonexistent.c_str());
  TEST_EXCEPTION(Exception::FileNotFound, Percolator::loadModel(nonexistent))

  auto writeModel = [](const std::string& path, const std::string& body) {
    std::ofstream os(path.c_str());
    os << body;
  };

  // Unsupported format_version
  {
    std::string tmp; NEW_TMP_FILE(tmp);
    writeModel(tmp,
      "format_version: 99\n"
      "normalizer: stdv\n"
      "seed: 1\n"
      "n_features: 1\n"
      "bias: 0.1\n"
      "x\t0.5\n");
    TEST_EXCEPTION(Exception::ParseError, Percolator::loadModel(tmp))
  }

  // Missing 'bias' header
  {
    std::string tmp; NEW_TMP_FILE(tmp);
    writeModel(tmp,
      "format_version: 1\n"
      "normalizer: stdv\n"
      "seed: 1\n"
      "n_features: 1\n"
      "x\t0.5\n");
    TEST_EXCEPTION(Exception::ParseError, Percolator::loadModel(tmp))
  }

  // Unknown header key (typoed 'normalize:' instead of 'normalizer:')
  {
    std::string tmp; NEW_TMP_FILE(tmp);
    writeModel(tmp,
      "format_version: 1\n"
      "normalize: stdv\n"
      "normalizer: stdv\n"
      "seed: 1\n"
      "n_features: 1\n"
      "bias: 0.1\n"
      "x\t0.5\n");
    TEST_EXCEPTION(Exception::ParseError, Percolator::loadModel(tmp))
  }

  // Invalid normalizer value
  {
    std::string tmp; NEW_TMP_FILE(tmp);
    writeModel(tmp,
      "format_version: 1\n"
      "normalizer: bogus\n"
      "seed: 1\n"
      "n_features: 1\n"
      "bias: 0.1\n"
      "x\t0.5\n");
    TEST_EXCEPTION(Exception::ParseError, Percolator::loadModel(tmp))
  }

  // Duplicate header key
  {
    std::string tmp; NEW_TMP_FILE(tmp);
    writeModel(tmp,
      "format_version: 1\n"
      "format_version: 1\n"
      "normalizer: stdv\n"
      "seed: 1\n"
      "n_features: 1\n"
      "bias: 0.1\n"
      "x\t0.5\n");
    TEST_EXCEPTION(Exception::ParseError, Percolator::loadModel(tmp))
  }

  // Declared n_features does not match actual feature row count
  {
    std::string tmp; NEW_TMP_FILE(tmp);
    writeModel(tmp,
      "format_version: 1\n"
      "normalizer: stdv\n"
      "seed: 1\n"
      "n_features: 2\n"  // claims 2 but only 1 row below
      "bias: 0.1\n"
      "x\t0.5\n");
    TEST_EXCEPTION(Exception::ParseError, Percolator::loadModel(tmp))
  }
}
END_SECTION

START_SECTION([EXTRA] feature named 'm0' round-trips through save/load)
{
  // Regression test: the earlier on-disk format reserved 'm0' as a bias-row
  // sentinel, which would corrupt any model whose features happened to carry
  // that name. Moving bias into the header makes feature names fully opaque.
  RescoreInput input = makeModeratelySeparableInput_(300, 42);
  // Rename the first feature to 'm0' on both the input and (implicitly) the
  // trained model.
  input.feature_names[0] = "m0";

  Percolator p;
  Param par = p.getDefaults();
  par.setValue("seed", 17);
  p.setParameters(par);

  PercolatorModel model = p.train(input);
  TEST_EQUAL(model.feature_names[0], "m0")

  std::string tmp; NEW_TMP_FILE(tmp);
  Percolator::saveModel(model, tmp);

  PercolatorModel loaded = Percolator::loadModel(tmp);
  TEST_EQUAL(loaded.feature_names.size(), model.feature_names.size())
  TEST_EQUAL(loaded.feature_names[0], "m0")
  TEST_EQUAL(loaded.feature_names[1], "noise")
  TEST_EQUAL(loaded.weights.size(), model.weights.size())
  for (size_t i = 0; i < model.weights.size(); ++i)
  {
    TEST_REAL_SIMILAR(loaded.weights[i], model.weights[i])
  }

  // Scoring with the loaded model produces identical results.
  RescoreOutput out_mem  = p.score(input, model);
  RescoreOutput out_disk = p.score(input, loaded);
  bool all_equal = out_mem.scores.size() == out_disk.scores.size();
  for (size_t i = 0; all_equal && i < out_mem.scores.size(); ++i)
  {
    if (std::abs(out_mem.scores[i] - out_disk.scores[i]) > 1e-9) all_equal = false;
  }
  TEST_EQUAL(all_equal, true)
}
END_SECTION

START_SECTION([EXTRA] score rejects empty feature_names on either side)
{
  RescoreInput input = makeModeratelySeparableInput_(300, 42);

  Percolator p;
  PercolatorModel model = p.train(input);
  TEST_EQUAL(model.feature_names.empty(), false)

  // Empty input feature_names — model has names, input doesn't.
  {
    RescoreInput no_names = input;
    no_names.feature_names.clear();
    TEST_EXCEPTION(Exception::InvalidValue, p.score(no_names, model))
  }

  // Empty model feature_names — constructed by hand to simulate a corrupted
  // or partially-built model. Weight count must still satisfy the n_feat+1
  // precondition so the mismatch is specifically about names.
  {
    PercolatorModel bad_model;
    bad_model.format_version = 1;
    bad_model.weights = std::vector<double>(input.features.front().size() + 1, 0.1);
    bad_model.normalizer_type = "stdv";
    // feature_names deliberately left empty
    TEST_EXCEPTION(Exception::InvalidValue, p.score(input, bad_model))
  }
}
END_SECTION

START_SECTION([EXTRA] same-instance consecutive calls are bit-identical)
{
  // Guards against persistent-RNG / leaked-global-state regressions: a
  // second rescore() on the same instance must produce exactly the same
  // output as the first.
  RescoreInput input = makeModeratelySeparableInput_(500, 123);

  Percolator p;
  Param par = p.getDefaults();
  par.setValue("seed", 123);
  par.setValue("num_threads", 1);  // bit-identicality requires single-threaded
  p.setParameters(par);

  RescoreOutput out1 = p.rescore(input);
  RescoreOutput out2 = p.rescore(input);

  TEST_EQUAL(out1.scores.size(), out2.scores.size())
  TEST_EQUAL(out1.q_values.size(), out2.q_values.size())
  TEST_EQUAL(out1.peps.size(), out2.peps.size())

  bool bit_identical = out1.scores.size() == out2.scores.size();
  for (size_t i = 0; bit_identical && i < out1.scores.size(); ++i)
  {
    if (out1.scores[i]   != out2.scores[i])   bit_identical = false;
    if (out1.q_values[i] != out2.q_values[i]) bit_identical = false;
    if (out1.peps[i]     != out2.peps[i])     bit_identical = false;
  }
  TEST_EQUAL(bit_identical, true)
}
END_SECTION

START_SECTION([EXTRA] input-order invariance Jaccard characterization)
{
  // Documents the input-order dependence the docstring calls out. Asserts
  // Pearson r >= 0.99 on scores (after un-permuting) and Jaccard >= 0.95
  // on accepted-target sets at q <= 0.05 (without pi0, no target of this
  // fixture reaches q <= 0.01).
  //
  // Prerequisite: populate stable scan_numbers on `base` BEFORE shuffling.
  // The CV fold hash incorporates scan_numbers (defaults to row_index when
  // empty). Without stable scans, shuffling reassigns CV folds, which
  // dominates the measurement. Populating stable scans isolates the
  // intrinsic algorithmic order-sensitivity we actually want to bound.
  RescoreInput base = makeModeratelySeparableInput_(800, 456);
  base.scan_numbers.resize(base.features.size());
  for (size_t i = 0; i < base.scan_numbers.size(); ++i)
  {
    base.scan_numbers[i] = static_cast<int>(i + 1);
  }

  std::vector<size_t> perm(base.features.size());
  std::iota(perm.begin(), perm.end(), 0);
  std::mt19937 rng(456);
  std::vector<size_t> perm_shuf = perm;
  std::shuffle(perm_shuf.begin(), perm_shuf.end(), rng);

  auto permuteInput = [](const RescoreInput& in, const std::vector<size_t>& p) {
    RescoreInput out;
    out.feature_names = in.feature_names;
    out.features.reserve(p.size());
    out.is_decoy.reserve(p.size());
    out.scan_numbers.reserve(p.size());
    for (size_t i : p)
    {
      out.features.push_back(in.features[i]);
      out.is_decoy.push_back(in.is_decoy[i]);
      out.scan_numbers.push_back(in.scan_numbers[i]);
    }
    return out;
  };

  Percolator p1, p2;
  for (auto* p : {&p1, &p2})
  {
    Param par = p->getDefaults();
    par.setValue("seed", 456);
    p->setParameters(par);
  }

  RescoreOutput out1 = p1.rescore(permuteInput(base, perm));
  RescoreOutput out2 = p2.rescore(permuteInput(base, perm_shuf));

  // Un-permute out2 so row i refers to base row i.
  const size_t n = out1.scores.size();
  std::vector<double> scores2_aligned(n), qvals2_aligned(n);
  for (size_t i = 0; i < perm_shuf.size(); ++i)
  {
    scores2_aligned[perm_shuf[i]] = out2.scores[i];
    qvals2_aligned[perm_shuf[i]] = out2.q_values[i];
  }

  // Pearson r on aligned scores.
  double sx = 0, sy = 0, sxx = 0, syy = 0, sxy = 0;
  for (size_t i = 0; i < n; ++i)
  {
    const double x = out1.scores[i];
    const double y = scores2_aligned[i];
    sx += x; sy += y; sxx += x * x; syy += y * y; sxy += x * y;
  }
  const double nf = static_cast<double>(n);
  const double num = nf * sxy - sx * sy;
  const double den = std::sqrt((nf * sxx - sx * sx) * (nf * syy - sy * sy));
  const double r = (den > 1e-15) ? num / den : 0.0;
  TEST_TRUE(r >= 0.99)

  // Jaccard on accepted-target set at q <= 0.05.
  std::set<size_t> a, b;
  for (size_t i = 0; i < n; ++i)
  {
    if (base.is_decoy[i]) continue;
    if (out1.q_values[i]  <= 0.05) a.insert(i);
    if (qvals2_aligned[i] <= 0.05) b.insert(i);
  }
  TEST_EQUAL(a.empty(), false)
  std::set<size_t> inter, uni;
  std::set_intersection(a.begin(), a.end(), b.begin(), b.end(),
                        std::inserter(inter, inter.begin()));
  std::set_union(a.begin(), a.end(), b.begin(), b.end(),
                 std::inserter(uni, uni.begin()));
  const double jaccard = uni.empty() ? 1.0
    : static_cast<double>(inter.size()) / static_cast<double>(uni.size());
  TEST_TRUE(jaccard >= 0.95)
}
END_SECTION

START_SECTION([EXTRA] seed change produces different but statistically equivalent scores)
{
  // Negative control: two different seeds must produce different scores
  // (catches seed-not-wired-through bugs) but Pearson r >= 0.9 and
  // |cA - cB| / max(cA, cB) <= 0.20 at q <= 0.10 (statistical equivalence).
  //
  // Why q <= 0.10: lower thresholds sit on the q-value "cliff" of this
  // moderately separable fixture, where small score shifts move many targets
  // across the threshold even when Pearson r is ~0.985. Over 20 inputs of this
  // generator (seeds 780-799), the ratio exceeds 0.20 at q <= 0.05 for 8 of them
  // (one seed may even reach no target), at q <= 0.10 for none (max 0.20); with
  // use_pi0 'true' 7 resp. 1. This input: q <= 0.05 189 vs 201, q <= 0.10 313
  // vs 308. Portable input (std::mt19937), so every platform tests the same rows.
  RescoreInput input = makePortableModeratelySeparableInput_(800, 789);

  Percolator p17, p42;
  {
    Param par = p17.getDefaults();
    par.setValue("seed", 17);
    p17.setParameters(par);
  }
  {
    Param par = p42.getDefaults();
    par.setValue("seed", 42);
    p42.setParameters(par);
  }

  RescoreOutput out17 = p17.rescore(input);
  RescoreOutput out42 = p42.rescore(input);

  // Not bit-identical.
  bool any_diff = false;
  for (size_t i = 0; i < out17.scores.size(); ++i)
  {
    if (out17.scores[i] != out42.scores[i]) { any_diff = true; break; }
  }
  TEST_EQUAL(any_diff, true)

  // Pearson r >= 0.9.
  const size_t n = out17.scores.size();
  double sx = 0, sy = 0, sxx = 0, syy = 0, sxy = 0;
  for (size_t i = 0; i < n; ++i)
  {
    const double x = out17.scores[i];
    const double y = out42.scores[i];
    sx += x; sy += y; sxx += x * x; syy += y * y; sxy += x * y;
  }
  const double nf = static_cast<double>(n);
  const double num = nf * sxy - sx * sy;
  const double den = std::sqrt((nf * sxx - sx * sx) * (nf * syy - sy * sy));
  const double r = (den > 1e-15) ? num / den : 0.0;
  TEST_TRUE(r >= 0.9)

  // Count ratio at q <= 0.10 (targets only).
  int c17 = 0, c42 = 0;
  for (size_t i = 0; i < n; ++i)
  {
    if (input.is_decoy[i]) continue;
    if (out17.q_values[i] <= 0.10) ++c17;
    if (out42.q_values[i] <= 0.10) ++c42;
  }
  const int maxc = std::max(c17, c42);
  const double ratio = (maxc > 0)
    ? static_cast<double>(std::abs(c17 - c42)) / static_cast<double>(maxc)
    : 0.0;
  TEST_TRUE(ratio <= 0.20)
}
END_SECTION

START_SECTION([EXTRA] normalizer="none" trains and produces sensible output)
{
  // The "none" path goes through NoNormalizer (vendored thirdparty/percolator/
  // NoNormalizer.cpp), which is a different vtable than StdvNormalizer/
  // UniNormalizer. Untested elsewhere — there is no upstream CLI flag
  // (Percolator binary only enables NONORM via --static + --init-weights),
  // so this is an in-process-only check.
  std::srand(2027);
  auto rand01 = []() { return static_cast<double>(std::rand()) / RAND_MAX; };
  auto randn  = [&]() {
    double u1 = std::max(1e-9, rand01());
    return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * M_PI * rand01());
  };

  RescoreInput input;
  input.feature_names = StringList{"f0", "f1", "noise"};
  for (size_t i = 0; i < 600; ++i)
  {
    input.features.push_back({+2.0 + 0.5 * randn(), +1.0 + 0.5 * randn(), randn()});
    input.is_decoy.push_back(false);
  }
  for (size_t i = 0; i < 600; ++i)
  {
    input.features.push_back({0.0 + 0.5 * randn(), 0.0 + 0.5 * randn(), randn()});
    input.is_decoy.push_back(true);
  }

  // Run with normalizer="none"
  Percolator p_none;
  RescoreOutput out_none;
  {
    Param par = p_none.getDefaults();
    par.setValue("seed", 2027);
    par.setValue("normalizer", "none");
    p_none.setParameters(par);
    out_none = p_none.rescore(input);
  }

  // Output ranges sane
  TEST_EQUAL(out_none.scores.size(), input.features.size())
  for (double q   : out_none.q_values) TEST_TRUE(q   >= 0.0 && q   <= 1.0 + 1e-9)
  for (double pep : out_none.peps)     TEST_TRUE(pep >= 0.0 && pep <= 1.0 + 1e-9)

  // SVM separates: mean target score > mean decoy score
  double sum_t = 0, sum_d = 0; size_t nt = 0, nd = 0;
  for (size_t i = 0; i < input.features.size(); ++i)
  {
    if (input.is_decoy[i]) { sum_d += out_none.scores[i]; ++nd; }
    else                   { sum_t += out_none.scores[i]; ++nt; }
  }
  TEST_TRUE((sum_t / nt) > (sum_d / nd))

  // Compare to default normalizer="stdv": ranking should be similar
  // (same SVM problem on the same features) — but the SVM weights are
  // learned on differently-scaled inputs (standardized vs raw), so the
  // raw-space weight vectors must have visibly different magnitudes.
  Percolator p_stdv;
  RescoreOutput out_stdv;
  {
    Param par = p_stdv.getDefaults();
    par.setValue("seed", 2027);
    // normalizer left at default "stdv"
    p_stdv.setParameters(par);
    out_stdv = p_stdv.rescore(input);
  }
  // Pearson r >= 0.95 — same data, different rescaling, expect highly correlated
  double sx=0, sy=0, sxx=0, syy=0, sxy=0;
  const size_t n = input.features.size();
  for (size_t i = 0; i < n; ++i)
  {
    const double x = out_none.scores[i];
    const double y = out_stdv.scores[i];
    sx += x; sy += y; sxx += x*x; syy += y*y; sxy += x*y;
  }
  const double nf = static_cast<double>(n);
  const double r  = (nf*sxx - sx*sx > 1e-15 && nf*syy - sy*sy > 1e-15)
    ? (nf*sxy - sx*sy) / std::sqrt((nf*sxx - sx*sx) * (nf*syy - sy*sy)) : 0.0;
  TEST_TRUE(r >= 0.95)

  // Stronger signal that the NoNormalizer path was actually exercised:
  // require the majority of rows (≥10%) to differ between the two runs,
  // not just "any single row" which a 1-ULP-elsewhere code path could
  // produce. With NoNormalizer the SVM trains in raw-feature space and
  // converges to a different separating hyperplane; the merged-then-
  // per-fold-rescaled scores end up shuffled enough that many rows
  // disagree. Empirically observed > 80% disagree on this fixture.
  size_t n_diff = 0;
  for (size_t i = 0; i < n; ++i)
  {
    if (out_none.scores[i] != out_stdv.scores[i]) ++n_diff;
  }
  TEST_TRUE(n_diff >= n / 10)
}
END_SECTION

START_SECTION([EXTRA] initial_direction explicit feature with and without "-" inversion)
{
  // Auto-direction (empty initial_direction) iterates every feature in both
  // signs and picks the most discriminative. Explicit initial_direction takes
  // a separate branch via SanityCheck::setInitDefaultDirName — and the "-"
  // prefix flips sign. Neither branch is exercised by the parity tests
  // (which all leave it empty). Asserts: both modes train and produce
  // sensible output; both correlate well with auto-direction; "-f0" is
  // NOT bit-identical to "f0"; an unknown feature name throws.
  std::srand(2028);
  auto rand01 = []() { return static_cast<double>(std::rand()) / RAND_MAX; };
  auto randn  = [&]() {
    double u1 = std::max(1e-9, rand01());
    return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * M_PI * rand01());
  };
  RescoreInput input;
  input.feature_names = StringList{"f0", "f1", "noise"};
  for (size_t i = 0; i < 600; ++i)
  {
    input.features.push_back({+2.0 + 0.5 * randn(), +1.0 + 0.5 * randn(), randn()});
    input.is_decoy.push_back(false);
  }
  for (size_t i = 0; i < 600; ++i)
  {
    input.features.push_back({0.0 + 0.5 * randn(), 0.0 + 0.5 * randn(), randn()});
    input.is_decoy.push_back(true);
  }

  auto run_with = [&](const std::string& dir) -> RescoreOutput {
    Percolator p;
    Param par = p.getDefaults();
    par.setValue("seed", 2028);
    par.setValue("initial_direction", dir);
    p.setParameters(par);
    return p.rescore(input);
  };

  RescoreOutput out_auto = run_with("");        // baseline: auto-select
  RescoreOutput out_pos  = run_with("f0");      // explicit positive direction
  RescoreOutput out_neg  = run_with("-f0");     // explicit inverted direction

  // auto and "f0" should both separate (mean target > mean decoy) — both
  // pick a direction in which f0 is positively informative. "-f0" tells the
  // SVM "lower f0 = better target" on data where higher f0 actually means
  // target, so the SVM may end up inverted; we don't claim separation there.
  for (const auto* out : {&out_auto, &out_pos})
  {
    double st=0, sd=0; size_t nt=0, nd=0;
    for (size_t i = 0; i < input.features.size(); ++i)
    {
      if (input.is_decoy[i]) { sd += out->scores[i]; ++nd; }
      else                   { st += out->scores[i]; ++nt; }
    }
    TEST_TRUE((st / nt) > (sd / nd))
  }

  // "-f0" tells the SVM to start with "lower f0 = better target". On data
  // where higher f0 actually means target, the wrong starting direction
  // either leaves the SVM separating in the inverted direction (decoys
  // get higher scores) or yields no usable separation at all. Either way,
  // mean(target) - mean(decoy) under "-f0" must NOT be a meaningfully
  // positive number the way it is under "f0" — that actively confirms the
  // "-" prefix flowed through to SanityCheck::setInitDefaultDirName, not
  // just that two arrays disagree at the LSB.
  double pos_t=0, pos_d=0, neg_t=0, neg_d=0;
  size_t nt=0, nd=0;
  for (size_t i = 0; i < input.features.size(); ++i)
  {
    if (input.is_decoy[i]) { pos_d += out_pos.scores[i]; neg_d += out_neg.scores[i]; ++nd; }
    else                   { pos_t += out_pos.scores[i]; neg_t += out_neg.scores[i]; ++nt; }
  }
  const double pos_sep = (pos_t / nt) - (pos_d / nd);  // expect strongly positive
  const double neg_sep = (neg_t / nt) - (neg_d / nd);  // expect ≤ 0 or near-zero
  TEST_TRUE(pos_sep > 0.5)            // "f0" gives clear separation
  TEST_TRUE(neg_sep <= 0.5 * pos_sep) // "-f0" gives at most half the gap
                                      // (typically near 0 or negative)

  // Unknown feature name must throw InvalidValue (caught by SanityCheck path).
  {
    Percolator p;
    Param par = p.getDefaults();
    par.setValue("seed", 2028);
    par.setValue("initial_direction", "no_such_feature");
    p.setParameters(par);
    TEST_EXCEPTION(Exception::InvalidValue, p.rescore(input))
  }
}
END_SECTION

START_SECTION([EXTRA] target_decoy_metavalue overrides the meta-key for high-level rescore)
{
  // The high-level rescore(vector<PeptideIdentification>&, ...) reads the
  // target/decoy label from a configurable meta key. Default is
  // "target_decoy"; a caller can override (e.g., "my_td"). Asserts: rescore
  // honors the override; mismatch between param and actual meta keys throws.
  std::srand(2029);
  auto rand01 = []() { return static_cast<double>(std::rand()) / RAND_MAX; };
  auto randn  = [&]() {
    double u1 = std::max(1e-9, rand01());
    return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * M_PI * rand01());
  };

  // Build PeptideIdentifications with the custom meta key "my_td"
  // (and NOT setting "target_decoy"). 800 PSMs, 50/50 split.
  std::vector<PeptideIdentification> peps;
  for (size_t i = 0; i < 800; ++i)
  {
    const bool is_decoy = (i % 2 == 1);
    PeptideIdentification pid;
    pid.setIdentifier("run1");
    pid.setRT(0.1 * i);
    PeptideHit hit;
    hit.setSequence(AASequence::fromString("PEPTIDER"));
    hit.setCharge(2);
    hit.setMetaValue("my_td", is_decoy ? "decoy" : "target");
    hit.setMetaValue("f", (is_decoy ? 0.0 : 1.5) + 0.9 * randn());
    pid.insertHit(hit);
    peps.push_back(std::move(pid));
  }

  // Run with the custom key — should succeed and stamp percolator_* metas.
  std::vector<PeptideIdentification> peps_ok = peps;
  {
    Percolator p;
    Param par = p.getDefaults();
    par.setValue("seed", 2029);
    par.setValue("test_fdr",  0.1);
    par.setValue("train_fdr", 0.1);
    par.setValue("target_decoy_metavalue", "my_td");
    p.setParameters(par);
    p.rescore(peps_ok, StringList{"f"});
  }
  TEST_TRUE(peps_ok.front().getHits().front().metaValueExists("percolator_q_value"))

  // Run with default param ("target_decoy") on the same data — must throw
  // because the hits only have "my_td", not "target_decoy".
  std::vector<PeptideIdentification> peps_bad = peps;
  {
    Percolator p;
    Param par = p.getDefaults();
    par.setValue("seed", 2029);
    par.setValue("test_fdr",  0.1);
    par.setValue("train_fdr", 0.1);
    // target_decoy_metavalue left at default "target_decoy"
    p.setParameters(par);
    TEST_EXCEPTION(Exception::InvalidValue, p.rescore(peps_bad, StringList{"f"}))
  }
}
END_SECTION

START_SECTION([EXTRA] TRON solver capture for BLAS-to-Eigen migration)
{
  // CHARACTERIZATION TEST for the TRON-based SVM solver in
  // src/openms/thirdparty/percolator/{ssl,tron}.cpp. Pins down the
  // numeric output of L2_SVM_MFN(...) on a fixed deterministic dataset
  // so that a future replacement of tron.cpp's extern "C" BLAS calls
  // (dnrm2_, ddot_, daxpy_, dscal_) with Eigen equivalents can verify
  // the math is unchanged.
  //
  // The test goes through the public Percolator::train() API. With:
  //   - explicit c_pos > 0 AND c_neg > 0  -> single (cpos, cfrac) grid
  //     point, no SVM grid search
  //   - num_iterations = 1                -> ONE doStep per fold per CV iter
  //   - nested_xval_bins = 1              -> no nested grid
  //   - num_threads = 1                   -> deterministic OMP order
  //   - 3 folds (default)                 -> 3 L2_SVM_MFN calls total
  // ...the only math layer that meaningfully varies is the SVM solver
  // itself; the averaged weights returned by getSvmWeights() are
  // therefore a strong signal for any solver-internal drift.
  //
  // If a BLAS-to-Eigen migration is mathematically equivalent (same
  // ordering of multiply-accumulates), the captured values below should
  // round-trip bit-identically. Practical Eigen rewrites typically pick
  // up ~1e-12 to ~1e-10 relative drift due to SIMD / loop fusion, hence
  // the 1e-8 tolerance — tight enough to flag any algorithmic divergence,
  // loose enough to absorb rounding-mode variance.

  // Build a 200-row, 4-feature linearly-separable fixture using a
  // closed-form deterministic generator (no RNG, no platform-specific
  // libm — only IEEE doubles).
  RescoreInput input;
  input.feature_names = StringList{"f0", "f1", "f2", "f3"};
  for (int i = 0; i < 200; ++i)
  {
    const bool is_target = (i < 100);
    const double sign = is_target ? +1.0 : -1.0;
    // Deterministic "noise" pattern using only integer multiplies and
    // double divides — bit-stable across compilers / libms.
    const double n0 = (((i * 7) % 17) - 8) / 30.0;
    const double n1 = (((i * 11) % 13) - 6) / 30.0;
    const double n2 = (((i * 13) % 11) - 5) / 30.0;
    const double n3 = (((i * 17) % 19) - 9) / 30.0;
    input.features.push_back({
      sign * 1.0 + n0,    // f0: strong target/decoy signal
      sign * 0.5 + n1,    // f1: weak  target/decoy signal
      n2,                 // f2: pure noise
      n3,                 // f3: pure noise
    });
    input.is_decoy.push_back(!is_target);
  }

  Percolator p;
  Param par = p.getDefaults();
  par.setValue("seed",                1);
  par.setValue("c_pos",               1.0);   // explicit -> single grid value
  par.setValue("c_neg",               1.0);   // explicit -> single grid value
  par.setValue("num_iterations",      1);
  par.setValue("nested_xval_bins",    1);
  par.setValue("test_fdr",            0.05);
  par.setValue("train_fdr",           0.05);
  par.setValue("num_threads",         1);
  par.setValue("post_processing_tdc", "false");
  par.setValue("train_best_positive", "false");
  par.setValue("normalizer",          "stdv");
  par.setValue("initial_direction",   "f0");  // skip auto-direction
                                              // (which calls L2_SVM_MFN once
                                              // per feature × 2 signs).
  p.setParameters(par);

  PercolatorModel model = p.train(input);

  // Snapshot of the averaged SVM weights (raw feature space, bias last).
  // Captured 2026-04-26 with TRON (vendored liblinear v2.11) + extern "C"
  // BLAS routines (dnrm2_, ddot_, daxpy_, dscal_) -> system libblas.so.3.
  // After the BLAS-to-Eigen migration, regenerate the values below ONLY
  // if the diff exceeds 1e-8 relative AND the diff is judged acceptable
  // (e.g., reduce-precision ordering in Eigen vectorization). Any
  // unexplained drift means the rewrite changed the math.
  TOLERANCE_RELATIVE(1e-8)
  TEST_EQUAL(model.weights.size(), 5u)  // 4 features + bias slot
  TEST_REAL_SIMILAR(model.weights[0],  /* f0 */     0.322043788444676)
  TEST_REAL_SIMILAR(model.weights[1],  /* f1 */     0.539442429779238)
  TEST_REAL_SIMILAR(model.weights[2],  /* f2 */    -0.0742443430244037)
  TEST_REAL_SIMILAR(model.weights[3],  /* f3 */     0.105641051671916)
  TEST_REAL_SIMILAR(model.weights[4],  /* bias */  -0.408004346094467)

  // Capture a few RescoreOutput values too — verifies the score-prediction
  // path (raw_score = features . weights + bias) hasn't drifted along with
  // any rewrite of the solver. The 200-row fixture maps to RescoreOutput
  // rows 1:1; we sample 4 representative rows (top, two mids, last).
  RescoreOutput out = p.score(input, model);
  TEST_EQUAL(out.scores.size(), 200u)
  TEST_REAL_SIMILAR(out.scores[0],   /* row 0   */    5.27386027410112)
  TEST_REAL_SIMILAR(out.scores[50],  /* row 50  */    6.7241872137246)
  TEST_REAL_SIMILAR(out.scores[100], /* row 100 */   -1.01713704846917)
  TEST_REAL_SIMILAR(out.scores[199], /* row 199 */   -0.648701128332891)
}
END_SECTION

START_SECTION((Size rescorePSMs(PeptideIdentificationList& peptide_ids, const StringList& feature_set, const std::string& enzyme, int min_charge, int max_charge, const std::string& score_type)))
{
  // 300 target and 300 decoy PSMs (one spectrum each); target search engine scores are higher on average.
  const std::string aas = "ACDEFGHILMNPQSTVWY";
  auto makeIds = [&]()
  {
    PeptideIdentificationList ids;
    for (int i = 0; i < 600; ++i)
    {
      const bool decoy = i % 2 == 1;
      std::string seq;
      for (int k = 0; k < 8 + i % 5; ++k) seq += aas[(i * 7 + k * 13) % aas.size()];
      seq += 'K';
      PeptideHit hit;
      hit.setSequence(AASequence::fromString(seq));
      hit.setCharge(2);
      // deterministic noise in [-1, 1): std::normal_distribution differs between standard libraries
      hit.setScore((decoy ? 0.0 : 2.0) + 2.0 * std::fmod(i * 0.6180339887498949, 1.0) - 1.0);
      hit.setMetaValue("target_decoy", decoy ? "decoy" : "target");
      PeptideEvidence ev(decoy ? "DECOY_P" + std::to_string(i) : "P" + std::to_string(i), 0, 0, 'K', 'A');
      hit.setPeptideEvidences({ev});
      PeptideIdentification pid;
      pid.setScoreType("hyperscore");
      pid.setHigherScoreBetter(true);
      pid.setMZ(hit.getSequence().getMZ(2));
      pid.setRT(10.0 * i);
      pid.setMetaValue("spectrum_reference", "scan=" + std::to_string(i + 1));
      pid.setHits({hit});
      ids.push_back(pid);
    }
    return ids;
  };

  StringList feature_set = PercolatorInfile::getStandardFeatureSet(2, 2);
  feature_set.push_back("score");
  feature_set.push_back("Peptide");
  feature_set.push_back("Proteins");

  PeptideIdentificationList ids = makeIds();
  // input meta value with a PIN column name: must survive the PIN meta value cleanup
  ids[0].getHits()[0].setMetaValue("CalcMass", 1234.5);
  std::vector<double> original_scores;
  for (const auto& pid : ids) original_scores.push_back(pid.getHits()[0].getScore());

  Percolator perc;
  const Size n = perc.rescorePSMs(ids, feature_set, "trypsin", 2, 2, "q-value");
  TEST_EQUAL(n, 600)
  Size confident_targets = 0, confident_decoys = 0;
  bool all_annotated = true, no_pin_left = true;
  for (Size i = 0; i < ids.size(); ++i)
  {
    TEST_EQUAL(ids[i].getScoreType(), "q-value")
    TEST_EQUAL(ids[i].isHigherScoreBetter(), false)
    const PeptideHit& hit = ids[i].getHits()[0];
    all_annotated = all_annotated && hit.metaValueExists("MS:1001491") && hit.metaValueExists("MS:1001492")
                    && hit.metaValueExists("MS:1001493")
                    && double(hit.getMetaValue("hyperscore")) == original_scores[i]
                    && hit.getScore() == double(hit.getMetaValue("MS:1001491"));
    no_pin_left = no_pin_left && !hit.metaValueExists("ScanNr") && !hit.metaValueExists("ExpMass")
                  && !hit.metaValueExists("enzN") && !hit.metaValueExists("peplen") && !hit.metaValueExists("score")
                  && (i == 0 || !hit.metaValueExists("CalcMass"));
    // the score feature separates targets from decoys: as with the percolator executable (210 targets, 1 decoy at
    // q <= 0.01 with -Y on the .pin of these PSMs), most targets and few decoys reach q <= 0.01
    if (hit.getScore() <= 0.01) ++(hit.isDecoy() ? confident_decoys : confident_targets);
  }
  TEST_EQUAL(all_annotated, true)
  TEST_EQUAL(no_pin_left, true)
  TEST_REAL_SIMILAR(double(ids[0].getHits()[0].getMetaValue("CalcMass")), 1234.5)
  TEST_EQUAL(confident_targets > 200, true)
  TEST_EQUAL(confident_decoys < 5, true)

  // svm and pep as main score
  PeptideIdentificationList ids_pep = makeIds();
  perc.rescorePSMs(ids_pep, feature_set, "trypsin", 2, 2, "pep");
  TEST_EQUAL(ids_pep[0].getScoreType(), "Posterior Error Probability")
  TEST_REAL_SIMILAR(ids_pep[0].getHits()[0].getScore(), double(ids_pep[0].getHits()[0].getMetaValue("MS:1001493")))
  PeptideIdentificationList ids_svm = makeIds();
  perc.rescorePSMs(ids_svm, feature_set, "trypsin", 2, 2, "svm");
  TEST_EQUAL(ids_svm[0].getScoreType(), "svm")
  TEST_EQUAL(ids_svm[0].isHigherScoreBetter(), true)

  // an identification without hits first and a hit that cannot be rescored (no peptide evidence):
  // the others are still rescored; the unrescored hit gets the executable's "not identified" values
  PeptideIdentification no_hits;
  no_hits.setScoreType("hyperscore");
  auto makeMixedIds = [&]()
  {
    PeptideIdentificationList ids_m = makeIds();
    ids_m.insert(ids_m.begin(), no_hits);
    PeptideHit no_evidence = ids_m[1].getHits()[0];
    no_evidence.setPeptideEvidences({});
    no_evidence.setScore(25.0);
    ids_m[1].getHits().push_back(no_evidence);
    return ids_m;
  };
  PeptideIdentificationList ids_mixed = makeMixedIds();
  TEST_EQUAL(perc.rescorePSMs(ids_mixed, feature_set, "trypsin", 2, 2, "q-value"), 600)
  TEST_EQUAL(ids_mixed[0].getScoreType(), "q-value")
  const PeptideHit& unrescored = ids_mixed[1].getHits()[1];
  TEST_REAL_SIMILAR(unrescored.getScore(), 1.0)
  TEST_REAL_SIMILAR(double(unrescored.getMetaValue("MS:1001491")), 1.0)
  TEST_REAL_SIMILAR(double(unrescored.getMetaValue("MS:1001493")), 1.0)
  TEST_REAL_SIMILAR(double(unrescored.getMetaValue("MS:1001492")), -100.0)
  TEST_REAL_SIMILAR(double(unrescored.getMetaValue("hyperscore")), 25.0)
  TEST_EQUAL(double(ids_mixed[1].getHits()[0].getMetaValue("MS:1001492")) > -100.0, true) // rescored
  PeptideIdentificationList ids_mixed_svm = makeMixedIds();
  perc.rescorePSMs(ids_mixed_svm, feature_set, "trypsin", 2, 2, "svm");
  TEST_REAL_SIMILAR(ids_mixed_svm[1].getHits()[1].getScore(), -100.0)

  // a hit scored by an earlier rescoring and not by this one loses its percolator_score/_q_value/_pep and
  // percolator_peptide_q_value/_pep, which would pass for this rescoring's; in the first identification with hits
  // (updated serially, by name) and in a later one (updated in parallel, by name index); with and without peptide-level
  // estimates
  for (const bool peptide_level : {false, true})
  for (const bool best_hit_only : {false, true})
  {
    Percolator perc_stale;
    Param prm = perc_stale.getParameters();
    prm.setValue("peptide_level", peptide_level ? "true" : "false");
    perc_stale.setParameters(prm);
    PeptideIdentificationList ids_stale = makeMixedIds();
    ids_stale[5].getHits().push_back(ids_stale[1].getHits()[1]);
    for (Size i : {1, 5})
    {
      PeptideHit& stale = ids_stale[i].getHits()[1];
      stale.setMetaValue("percolator_score", 3.0);
      stale.setMetaValue("percolator_q_value", 0.001);
      stale.setMetaValue("percolator_pep", 0.002);
      stale.setMetaValue("percolator_peptide_q_value", 0.001);
      stale.setMetaValue("percolator_peptide_pep", 0.002);
    }
    perc_stale.rescorePSMs(ids_stale, feature_set, "trypsin", 2, 2, "q-value", best_hit_only);
    Size stale_left = 0;
    for (Size i : {1, 5})
    {
      const PeptideHit& unscored = ids_stale[i].getHits()[1];
      if (!best_hit_only) { TEST_REAL_SIMILAR(double(unscored.getMetaValue("MS:1001492")), -100.0) } // (not scored)
      for (const char* key : {"percolator_score", "percolator_q_value", "percolator_pep", "percolator_peptide_q_value", "percolator_peptide_pep"})
      {
        stale_left += unscored.metaValueExists(key);
      }
    }
    TEST_EQUAL(stale_left, 0)
    // the scored hits keep theirs (without best_hit_only)
    if (!best_hit_only) { TEST_EQUAL(ids_stale[5].getHits()[0].metaValueExists("percolator_score"), true) }
    TEST_EQUAL(ids_stale[5].getHits()[0].metaValueExists("percolator_peptide_q_value"), peptide_level)
  }

  // errors leave the input untouched
  PeptideIdentificationList only_empty;
  only_empty.push_back(no_hits);
  TEST_EXCEPTION(Exception::MissingInformation, perc.rescorePSMs(only_empty, feature_set, "trypsin", 2, 2))
  PeptideIdentificationList empty;
  TEST_EXCEPTION(Exception::MissingInformation, perc.rescorePSMs(empty, feature_set, "trypsin", 2, 2))
  PeptideIdentificationList untouched = makeIds();
  TEST_EXCEPTION(Exception::InvalidValue, perc.rescorePSMs(untouched, feature_set, "trypsin", 2, 2, "hyperscore"))
  TEST_EXCEPTION(Exception::MissingInformation, perc.rescorePSMs(untouched, StringList{"SpecId", "Label", "Peptide"}, "trypsin", 2, 2))
  TEST_EQUAL(untouched[0].getScoreType(), "hyperscore")
  TEST_EQUAL(untouched[0].getHits()[0].metaValueExists("ScanNr"), false)
}
END_SECTION

START_SECTION((Size rescorePSMs(PeptideIdentificationList& peptide_ids, const StringList& feature_set, const std::string& enzyme, int min_charge, int max_charge, const std::string& score_type, bool best_hit_only)))
{
  // best_hit_only: the best hit of each identification (the first after PeptideIdentification::sort(), of hits tied with
  // it the one with the highest SVM score) is the same hit with the same score and meta values as without; the others
  // carry no Percolator meta values. Three hits per spectrum, one of them without peptide evidence in some spectra (not
  // rescored), an identification without hits first.
  const std::string aas = "ACDEFGHILMNPQSTVWY";
  auto makeIds = [&]()
  {
    PeptideIdentificationList ids;
    PeptideIdentification no_hits;
    no_hits.setScoreType("hyperscore");
    ids.push_back(no_hits);
    for (int i = 0; i < 400; ++i)
    {
      PeptideIdentification pid;
      pid.setScoreType("hyperscore");
      pid.setHigherScoreBetter(true);
      pid.setRT(10.0 * i);
      pid.setMetaValue("spectrum_reference", "scan=" + std::to_string(i + 1));
      std::vector<PeptideHit> hits;
      for (int h = 0; h < 3; ++h)
      {
        const bool decoy = (i + h) % 2 == 1;
        std::string seq;
        for (int k = 0; k < 8 + (i + h) % 5; ++k) seq += aas[(i * 7 + h * 3 + k * 13) % aas.size()];
        seq += 'K';
        PeptideHit hit;
        hit.setSequence(AASequence::fromString(seq));
        hit.setCharge(2);
        hit.setScore((decoy ? 0.0 : 2.0) + 2.0 * std::fmod((3 * i + h) * 0.6180339887498949, 1.0) - 1.0 - 0.5 * h);
        hit.setMetaValue("target_decoy", decoy ? "decoy" : "target");
        if (!(h == 2 && i % 7 == 0)) hit.setPeptideEvidences({PeptideEvidence(decoy ? "DECOY_P" + std::to_string(i) : "P" + std::to_string(i), 0, 0, 'K', 'A')});
        hits.push_back(hit);
      }
      pid.setMZ(hits[0].getSequence().getMZ(2));
      pid.setHits(hits);
      ids.push_back(pid);
    }
    return ids;
  };
  StringList feature_set = PercolatorInfile::getStandardFeatureSet(2, 2);
  feature_set.push_back("score");
  feature_set.push_back("Peptide");
  feature_set.push_back("Proteins");
  // the best hit as a caller that keeps one finds it: the first after sort(), of the hits tied with it a scored one
  // before an unscored one (SVM score -100, q-value and PEP 1), then the one with the highest SVM score (without
  // best_hit_only all hits have one; with it only the best)
  const auto svm_of = [](const PeptideHit& hit)
  {
    return hit.metaValueExists("MS:1001492") ? double(hit.getMetaValue("MS:1001492")) : -std::numeric_limits<double>::infinity();
  };
  const auto best_of = [&](PeptideIdentification& pid) -> const PeptideHit&
  {
    pid.sort();
    const std::vector<PeptideHit>& hits = pid.getHits();
    size_t b = 0;
    const auto rank = [&](const PeptideHit& h)
    {
      const bool unscored = svm_of(h) == -100.0 && double(h.getMetaValue("MS:1001491", 0.0)) == 1.0
                            && double(h.getMetaValue("MS:1001493", 0.0)) == 1.0;
      return std::make_pair(h.metaValueExists("MS:1001492") ? (unscored ? 1 : 2) : 0, svm_of(h));
    };
    for (size_t j = 1; j < hits.size() && hits[j].getScore() == hits[0].getScore(); ++j)
    {
      if (rank(hits[j]) > rank(hits[b])) b = j;
    }
    return hits[b];
  };
  for (const std::string score_type : {"q-value", "pep", "svm"})
  {
    PeptideIdentificationList all = makeIds(), best = makeIds();
    Percolator perc;
    const Size n_all = perc.rescorePSMs(all, feature_set, "trypsin", 2, 2, score_type);
    const Size n_best = perc.rescorePSMs(best, feature_set, "trypsin", 2, 2, score_type, true);
    TEST_EQUAL(n_all, n_best)
    bool same = all.size() == best.size();
    Size without_meta = 0, loser_ties = 0, loser_best = 0;
    for (Size i = 0; same && i < all.size(); ++i)
    {
      same = all[i].getScoreType() == best[i].getScoreType() && all[i].isHigherScoreBetter() == best[i].isHigherScoreBetter();
      if (all[i].getHits().empty()) continue;
      const PeptideHit& chosen = best_of(best[i]);
      same = same && best_of(all[i]) == chosen;
      for (Size j = 0; j < best[i].getHits().size(); ++j)
      {
        const PeptideHit& other = best[i].getHits()[j];
        if (&other == &chosen) continue;
        if (!other.metaValueExists("MS:1001491") && !other.metaValueExists("percolator_score")) ++without_meta;
      }
      for (Size j = 0; j < all[i].getHits().size(); ++j) same = same && best[i].getHits()[j].getScore() == all[i].getHits()[j].getScore();
      // a loser of the target-decoy competition (SVM score -100, q-value and PEP 1) tied at the top with a scored hit:
      // never the best
      const std::vector<PeptideHit>& hits = all[i].getHits();
      bool loser = false, scored = false;
      for (Size j = 0; j < hits.size() && hits[j].getScore() == hits[0].getScore(); ++j)
      {
        (svm_of(hits[j]) == -100.0 ? loser : scored) = true;
      }
      if (loser && scored)
      {
        ++loser_ties;
        loser_best += svm_of(chosen) == -100.0;
      }
    }
    TEST_EQUAL(same, true)
    TEST_EQUAL(without_meta, 800)
    TEST_EQUAL(loser_best, 0)
    if (score_type == "q-value") { TEST_EQUAL(loser_ties > 0, true) } // (the fixture has such ties)
    // rescored again, with best_hit_only: the Percolator scores of the first rescoring are gone from the hits that are
    // not the best now, so that they cannot pass for this rescoring's
    PeptideIdentificationList again = all; // the same input, rescored with all hits: tells which hit is the best
    perc.rescorePSMs(all, feature_set, "trypsin", 2, 2, score_type, true);
    perc.rescorePSMs(again, feature_set, "trypsin", 2, 2, score_type);
    // per identification: exactly one hit, the best, carries all six values, the others none
    Size ids_with_hits = 0, one_hit_with_all = 0;
    for (Size i = 0; i < all.size(); ++i)
    {
      if (all[i].getHits().empty()) continue;
      ++ids_with_hits;
      Size with_all = 0, with_any = 0;
      const PeptideHit* carrier = nullptr;
      for (const PeptideHit& hit : all[i].getHits())
      {
        Size n = 0;
        for (const char* key : {"MS:1001492", "MS:1001491", "MS:1001493", "percolator_score", "percolator_q_value", "percolator_pep"})
        {
          n += hit.metaValueExists(key);
        }
        if (n == 6) { carrier = &hit; }
        with_all += n == 6;
        with_any += n > 0;
      }
      one_hit_with_all += with_all == 1 && with_any == 1 && *carrier == best_of(again[i]);
    }
    TEST_EQUAL(one_hit_with_all, ids_with_hits)
  }

  // ties: a copy of the first hit after it (same features, same new score, different sequence-free identity): the first
  // of the tied hits is the best, as PeptideIdentification::sort() keeps it first
  for (const std::string score_type : {"q-value", "svm"})
  {
    PeptideIdentificationList all = makeIds(), best = makeIds();
    for (PeptideIdentificationList* ids : {&all, &best})
    {
      for (Size i = 1; i < ids->size(); ++i)
      {
        std::vector<PeptideHit>& hits = (*ids)[i].getHits();
        PeptideHit copy = hits[0];
        copy.setMetaValue("tie_marker", 1);
        hits.insert(hits.begin() + 1, copy);
      }
    }
    Percolator perc;
    perc.rescorePSMs(all, feature_set, "trypsin", 2, 2, score_type);
    perc.rescorePSMs(best, feature_set, "trypsin", 2, 2, score_type, true);
    bool same = true, original_first = true;
    Size tied = 0;
    for (Size i = 1; i < all.size(); ++i)
    {
      const PeptideHit& chosen = best_of(best[i]);
      same = same && best_of(all[i]) == chosen;
      // a tie for the best score between the original and its copy: the original (first) of the two is the best one.
      // (Not every tie at the top is theirs: in target-decoy competition the original, whose row comes first, wins the
      // tie with its copy, which Percolator breaks by the input line since 3.09; the hits that lose get an SVM score of
      // -100 and a q-value of 1, so with a winner at a q-value of 1 the copy can tie with another losing hit.)
      if (all[i].getHits()[0].getScore() == all[i].getHits()[1].getScore() &&
          all[i].getHits()[0].getSequence() == all[i].getHits()[1].getSequence())
      {
        ++tied;
        original_first = original_first && !chosen.metaValueExists("tie_marker");
      }
    }
    TEST_EQUAL(same, true)
    TEST_EQUAL(original_first, true)
    TEST_EQUAL(tied > 0, true)
  }

  // a NaN new score (an original score of NaN under the old score type "percolator_q_value", which is the q-value then):
  // all hits of that identification are written, as without best_hit_only
  {
    StringList no_score_features = PercolatorInfile::getStandardFeatureSet(2, 2);
    no_score_features.push_back("Peptide");
    no_score_features.push_back("Proteins");
    PeptideIdentificationList all = makeIds(), best = makeIds();
    for (PeptideIdentificationList* ids : {&all, &best})
    {
      for (Size i = 1; i < ids->size(); ++i) (*ids)[i].setScoreType("percolator_q_value");
      (*ids)[5].getHits()[1].setScore(std::numeric_limits<double>::quiet_NaN());
    }
    Percolator perc;
    perc.rescorePSMs(all, no_score_features, "trypsin", 2, 2, "q-value");
    perc.rescorePSMs(best, no_score_features, "trypsin", 2, 2, "q-value", true);
    auto same_value = [](double a, double b) { return a == b || (std::isnan(a) && std::isnan(b)); };
    bool same = all[5].getHits().size() == best[5].getHits().size();
    for (Size j = 0; same && j < all[5].getHits().size(); ++j)
    {
      const PeptideHit& a = all[5].getHits()[j];
      const PeptideHit& b = best[5].getHits()[j];
      std::vector<std::string> keys_a, keys_b;
      a.getKeys(keys_a);
      b.getKeys(keys_b);
      same = keys_a == keys_b && same_value(a.getScore(), b.getScore());
      for (const std::string& key : keys_a)
      {
        const DataValue& va = a.getMetaValue(key);
        same = same && (va.valueType() != DataValue::DOUBLE_VALUE ? va == b.getMetaValue(key)
                                                                   : same_value(double(va), double(b.getMetaValue(key))));
      }
    }
    TEST_EQUAL(same, true)
    TEST_EQUAL(std::isnan(best[5].getHits()[1].getScore()), true)
    TEST_EQUAL(best[5].getHits()[2].metaValueExists("MS:1001491"), true) // (not the best hit, written)
    TEST_EQUAL(best[6].getHits()[1].metaValueExists("MS:1001491") && best[6].getHits()[2].metaValueExists("MS:1001491"), false)
  }

  // an old score type named like a Percolator value: the original score kept under that name replaces the Percolator
  // value there, and the canonical fields are those meta values (as when they were read back from the hits)
  for (const std::string old_type : {"percolator_q_value", "percolator_score", "percolator_pep"})
  {
    PeptideIdentificationList all = makeIds(), best = makeIds();
    std::vector<std::vector<double>> original(all.size());
    for (Size i = 0; i < all.size(); ++i)
    {
      all[i].setScoreType(old_type);
      best[i].setScoreType(old_type);
      for (const PeptideHit& hit : all[i].getHits()) original[i].push_back(hit.getScore());
    }
    Percolator perc;
    perc.rescorePSMs(all, feature_set, "trypsin", 2, 2, "q-value");
    perc.rescorePSMs(best, feature_set, "trypsin", 2, 2, "q-value", true);
    bool kept = true, same = true;
    for (Size i = 1; i < all.size(); ++i)
    {
      for (Size j = 0; j < all[i].getHits().size(); ++j)
      {
        const PeptideHit& hit = all[i].getHits()[j];
        if (!hit.getPeptideEvidences().empty())
        {
          kept = kept && double(hit.getMetaValue(old_type)) == original[i][j];
          if (old_type == "percolator_q_value") kept = kept && hit.getScore() == original[i][j];
        }
      }
      const PeptideHit& chosen = best_of(best[i]);
      same = same && best_of(all[i]) == chosen;
    }
    TEST_EQUAL(kept, true)
    TEST_EQUAL(same, true)
  }
}
END_SECTION

START_SECTION(([EXTRA] rescorePSMs: meta values as when the PIN features were stamped and removed again))
{
  // 300 target and 300 decoy PSMs with the old score type "score", a PIN column name: the original score that the
  // write-back keeps under the old score type was removed with the stamped column, unless the hit had that meta value
  // before (it then holds the score); an input 'mass' meta value got the PIN value (the precursor m/z).
  auto makeIds = [&]()
  {
    PeptideIdentificationList ids;
    const std::string aas = "ACDEFGHILMNPQSTVWY";
    for (int i = 0; i < 600; ++i)
    {
      const bool decoy = i % 2 == 1;
      std::string seq;
      for (int k = 0; k < 8 + i % 5; ++k) seq += aas[(i * 7 + k * 13) % aas.size()];
      seq += 'K';
      PeptideHit hit;
      hit.setSequence(AASequence::fromString(seq));
      hit.setCharge(2);
      hit.setScore((decoy ? 0.0 : 2.0) + 2.0 * std::fmod(i * 0.6180339887498949, 1.0) - 1.0);
      hit.setMetaValue("target_decoy", decoy ? "decoy" : "target");
      hit.setPeptideEvidences({PeptideEvidence(decoy ? "DECOY_P" + std::to_string(i) : "P" + std::to_string(i), 0, 0, 'K', 'A')});
      if (i == 4) hit.setMetaValue("score", 99.0);
      if (i == 6) hit.setMetaValue("mass", 1.0);
      PeptideIdentification pid;
      pid.setScoreType("score");
      pid.setHigherScoreBetter(true);
      pid.setMZ(hit.getSequence().getMZ(2) + 0.001 * (i % 7));
      pid.setRT(10.0 * i);
      pid.setMetaValue("spectrum_reference", "scan=" + std::to_string(i + 1));
      pid.setHits({hit});
      ids.push_back(pid);
    }
    return ids;
  };
  StringList feature_set = PercolatorInfile::getStandardFeatureSet(2, 2);
  feature_set.insert(feature_set.end(), {"score", "Peptide", "Proteins"});
  PeptideIdentificationList ids = makeIds();
  const PeptideIdentificationList before = makeIds();
  Percolator perc;
  TEST_EQUAL(perc.rescorePSMs(ids, feature_set, "trypsin", 2, 2, "q-value"), 600)
  TEST_EQUAL(ids[0].getHits()[0].metaValueExists("score"), false)
  TEST_EQUAL(double(ids[4].getHits()[0].getMetaValue("score")), before[4].getHits()[0].getScore())
  TEST_EQUAL(double(ids[6].getHits()[0].getMetaValue("mass")), before[6].getMZ())
  TEST_EQUAL(ids[6].getHits()[0].metaValueExists("ExpMass"), false)

  // the feature matrix: one row per hit, the input left as it is; the feature names may alias the output
  RescoreInput input;
  Percolator::PSMRowLocations rows;
  Percolator::buildPSMRescoreInput(before, feature_set, "trypsin", 2, 2, input, rows);
  TEST_EQUAL(input.rowCount(), 600)
  TEST_EQUAL(rows.size(), 600)
  TEST_EQUAL(before == makeIds(), true)
  const StringList numeric = input.feature_names;
  PercolatorInfile::buildFeatureMatrix(before, input.feature_names, "trypsin", 2, 2, input, rows);
  TEST_EQUAL(input.feature_names == numeric, true)
  TEST_EQUAL(input.featureCount(), numeric.size())
}
END_SECTION

START_SECTION(([EXTRA] peptide_level: Percolator peptide-level q-values and PEPs, as the executable without -U))
{
  RescoreInput in = makeModeratelySeparableInput_(600, 7);
  const size_t n = in.features.size();
  // peptides: 4 PSMs per peptide (keys repeat); decoy peptides are separate entries, also with a target's key
  in.peptide_keys.resize(n);
  for (size_t i = 0; i < n; ++i) in.peptide_keys[i] = std::string(in.is_decoy[i] ? "D" : "T") + std::to_string(i % 150);
  in.peptide_keys[n - 1] = "T7";
  // target-decoy competition: the first 40 decoys share the spectrum of the first 40 targets
  in.scan_numbers.resize(n);
  in.exp_masses.assign(n, 500.0);
  for (size_t i = 0; i < n; ++i) in.scan_numbers[i] = static_cast<int>(i >= 600 && i < 640 ? i - 600 : i);

  Percolator p;
  Param prm = p.getDefaults();
  prm.setValue("seed", 3);
  prm.setValue("pep_method", "nonparametric");
  p.setParameters(prm);
  const RescoreOutput off = p.rescore(in);
  TEST_EQUAL(off.peptide_q_values.empty() && off.peptide_peps.empty(), true)
  prm.setValue("peptide_level", "true");
  p.setParameters(prm);
  const RescoreOutput on = p.rescore(in);
  // the PSM level is unchanged
  TEST_EQUAL(on.scores == off.scores && on.q_values == off.q_values && on.peps == off.peps, true)
  TEST_EQUAL(on.peptide_q_values.size(), n)
  TEST_EQUAL(on.peptide_peps.size(), n)
  // without keys: nothing at the peptide level
  RescoreInput no_keys = in;
  no_keys.peptide_keys.clear();
  TEST_EQUAL(p.rescore(no_keys).peptide_q_values.empty(), true)
  // wrong number of keys
  RescoreInput bad_keys = in;
  bad_keys.peptide_keys.pop_back();
  TEST_EXCEPTION(Exception::InvalidValue, p.rescore(bad_keys))

  // reference: the TDC winners (losers: score -100, q-value 1, PEP 1), best score per (label, key), q-values
  // (D + 1) / max(T, 1) per group of tied scores (pi0 = 1), the minimum over the lower ranks, at most 1
  std::vector<bool> winner(n);
  size_t losers = 0;
  for (size_t i = 0; i < n; ++i)
  {
    winner[i] = !(on.scores[i] == -100.0 && on.q_values[i] == 1.0 && on.peps[i] == 1.0);
    losers += winner[i] ? 0 : 1;
  }
  TEST_EQUAL(losers, 40)
  std::map<std::pair<bool, std::string>, double> best;
  for (size_t i = 0; i < n; ++i)
  {
    if (!winner[i]) continue;
    auto [it, inserted] = best.emplace(std::make_pair(bool(in.is_decoy[i]), in.peptide_keys[i]), on.scores[i]);
    if (!inserted) it->second = std::max(it->second, on.scores[i]);
  }
  std::vector<std::pair<double, std::pair<bool, std::string>>> peps;
  for (const auto& [k, sc] : best) peps.emplace_back(sc, k);
  std::sort(peps.begin(), peps.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
  std::vector<double> q(peps.size());
  double targets = 0.0, decoys = 1.0;
  for (size_t r = 0; r < peps.size();)
  {
    size_t e = r;
    while (e < peps.size() && peps[e].first == peps[r].first) { (peps[e].second.first ? decoys : targets) += 1.0; ++e; }
    for (size_t k = r; k < e; ++k) q[k] = std::min(1.0, decoys / std::max(1.0, targets));
    r = e;
  }
  for (size_t r = q.size(); r-- > 1;) q[r - 1] = std::min(q[r - 1], q[r]);
  std::map<std::pair<bool, std::string>, double> expected;
  for (size_t r = 0; r < peps.size(); ++r) expected[peps[r].second] = q[r];
  TEST_EQUAL(expected.size(), 301) // 150 target and 150 decoy keys, and the decoy with a target's key
  double max_diff = 0.0;
  bool pep_ok = true;
  for (size_t i = 0; i < n; ++i)
  {
    const auto it = expected.find(std::make_pair(bool(in.is_decoy[i]), in.peptide_keys[i]));
    const double want = it == expected.end() ? 1.0 : it->second;
    max_diff = std::max(max_diff, std::fabs(on.peptide_q_values[i] - want));
    pep_ok = pep_ok && on.peptide_peps[i] >= 0.0 && on.peptide_peps[i] <= 1.0;
  }
  TEST_REAL_SIMILAR(max_diff, 0.0)
  TEST_EQUAL(pep_ok, true)
  // rows of one peptide share its values
  bool shared = true;
  for (size_t i = 0; i < n; ++i)
  {
    for (size_t j = i + 1; j < n; j += 150)
    {
      if (in.peptide_keys[i] == in.peptide_keys[j] && in.is_decoy[i] == in.is_decoy[j])
      {
        shared = shared && on.peptide_q_values[i] == on.peptide_q_values[j] && on.peptide_peps[i] == on.peptide_peps[j];
      }
    }
  }
  TEST_EQUAL(shared, true)
  // fewer peptides than distinct peptides of the PSMs at the same q-value (the roll-up counts each peptide once)
  std::set<std::string> psm_peptides, peptide_level;
  for (size_t i = 0; i < n; ++i)
  {
    if (in.is_decoy[i]) continue;
    if (on.q_values[i] <= 0.05) psm_peptides.insert(in.peptide_keys[i]);
    if (on.peptide_q_values[i] <= 0.05) peptide_level.insert(in.peptide_keys[i]);
  }
  STATUS("peptides at 5 %: distinct of the PSMs " << psm_peptides.size() << ", peptide level " << peptide_level.size())
  TEST_EQUAL(peptide_level.size() > 0, true)
}
END_SECTION

START_SECTION(([EXTRA] peptide_level: the same estimates with one thread and with several (PL-PAR, from 16384 PSMs on)))
{
  // 40,000 rows: scores with many ties (features rounded), keys shared by many PSMs and by targets and decoys, and
  // target-decoy competition (losers stay in the input, not in the PSM set: they take the estimates of their peptide)
  RescoreInput in = makeModeratelySeparableInput_(20000, 11);
  const size_t n = in.features.size();
  for (auto& f : in.features)
  {
    f[0] = std::round(f[0] * 20.0) / 20.0;
    f[1] = std::round(f[1] * 4.0) / 4.0;
  }
  in.peptide_keys.resize(n);
  for (size_t i = 0; i < n; ++i) in.peptide_keys[i] = "PEP" + std::to_string((i * 7919) % 3001);
  in.scan_numbers.resize(n);
  in.exp_masses.assign(n, 500.0);
  for (size_t i = 0; i < n; ++i) in.scan_numbers[i] = static_cast<int>(i >= 20000 && i < 22000 ? i - 20000 : i);
  std::vector<RescoreOutput> outs;
  for (const int threads : {1, 3, 8})
  {
    Percolator p;
    Param prm = p.getDefaults();
    prm.setValue("seed", 5);
    prm.setValue("num_threads", threads);
    prm.setValue("peptide_level", "true");
    p.setParameters(prm);
    outs.push_back(p.rescore(in));
  }
  TEST_EQUAL(outs[0].peptide_q_values.size(), n)
  for (size_t k = 1; k < outs.size(); ++k)
  {
    TEST_EQUAL(outs[0].scores == outs[k].scores && outs[0].q_values == outs[k].q_values, true)
    TEST_EQUAL(outs[0].peptide_q_values == outs[k].peptide_q_values, true)
    TEST_EQUAL(outs[0].peptide_peps == outs[k].peptide_peps, true)
  }
  size_t below_one = 0;
  for (double q : outs[0].peptide_q_values) below_one += q < 1.0 ? 1 : 0;
  TEST_EQUAL(below_one > n / 2, true)
}
END_SECTION

START_SECTION(([EXTRA] rescorePSMs with peptide_level: percolator_peptide_q_value and percolator_peptide_pep on the hits))
{
  // 900 spectra, each peptide (sequence and label) seen in 3 of them; target search engine scores higher on average
  const std::string aas = "ACDEFGHILMNPQSTVWY";
  auto makeIds = [&]()
  {
    PeptideIdentificationList ids;
    for (int i = 0; i < 900; ++i)
    {
      const bool decoy = i % 2 == 1;
      const int pep = (i / 2) % 150;
      // distinct sequences: two residues encode the peptide; decoys are the reversed bodies
      std::string body = std::string(1, aas[pep % aas.size()]) + aas[(pep / aas.size()) % aas.size()] + "GALSTVE";
      if (decoy) std::reverse(body.begin(), body.end());
      const std::string seq = body + 'K';
      PeptideHit hit;
      hit.setSequence(AASequence::fromString(pep % 10 == 0 ? "M(Oxidation)" + seq : seq));
      hit.setCharge(2);
      hit.setScore((decoy ? 0.0 : 2.0) + 2.0 * std::fmod(i * 0.6180339887498949, 1.0) - 1.0);
      hit.setMetaValue("target_decoy", decoy ? "decoy" : "target");
      PeptideEvidence ev(decoy ? "DECOY_P" + std::to_string(pep) : "P" + std::to_string(pep), 0, 0, 'K', 'A');
      hit.setPeptideEvidences({ev});
      PeptideIdentification pid;
      pid.setScoreType("hyperscore");
      pid.setHigherScoreBetter(true);
      pid.setMZ(hit.getSequence().getMZ(2));
      pid.setRT(10.0 * i);
      pid.setMetaValue("spectrum_reference", "scan=" + std::to_string(i + 1));
      pid.setHits({hit});
      ids.push_back(pid);
    }
    return ids;
  };
  StringList feature_set = PercolatorInfile::getStandardFeatureSet(2, 2);
  feature_set.push_back("score");
  feature_set.push_back("Peptide");
  feature_set.push_back("Proteins");

  Percolator perc;
  PeptideIdentificationList ids_off = makeIds();
  perc.rescorePSMs(ids_off, feature_set, "trypsin", 2, 2, "q-value");
  TEST_EQUAL(ids_off[0].getHits()[0].metaValueExists("percolator_peptide_q_value"), false)
  Param prm = perc.getParameters();
  prm.setValue("peptide_level", "true");
  perc.setParameters(prm);
  PeptideIdentificationList ids = makeIds();
  TEST_EQUAL(perc.rescorePSMs(ids, feature_set, "trypsin", 2, 2, "q-value"), 900)
  std::map<std::pair<bool, std::string>, std::pair<double, double>> of_peptide;
  bool all = true, consistent = true, psm_level_same = true;
  size_t targets_1pct = 0;
  std::set<std::string> psm_peptides_1pct;
  for (size_t i = 0; i < ids.size(); ++i)
  {
    const PeptideHit& hit = ids[i].getHits()[0];
    const PeptideHit& hit_off = ids_off[i].getHits()[0];
    psm_level_same = psm_level_same && hit.getScore() == hit_off.getScore()
                     && double(hit.getMetaValue("MS:1001492")) == double(hit_off.getMetaValue("MS:1001492"));
    all = all && hit.metaValueExists("percolator_peptide_q_value") && hit.metaValueExists("percolator_peptide_pep");
    if (!all) break;
    const double q = hit.getMetaValue("percolator_peptide_q_value"), pep = hit.getMetaValue("percolator_peptide_pep");
    auto [it, inserted] = of_peptide.emplace(std::make_pair(hit.isDecoy(), hit.getSequence().toString()), std::make_pair(q, pep));
    consistent = consistent && (inserted || it->second == std::make_pair(q, pep));
    if (!hit.isDecoy() && hit.getScore() <= 0.05) psm_peptides_1pct.insert(hit.getSequence().toString());
  }
  // (at 5 %: with 150 target peptides, q <= 1 % would need 100 targets above the first decoy)
  for (const auto& [k, v] : of_peptide) targets_1pct += !k.first && v.first <= 0.05 ? 1 : 0;
  TEST_EQUAL(all, true)
  TEST_EQUAL(consistent, true)
  TEST_EQUAL(psm_level_same, true)
  TEST_EQUAL(of_peptide.size(), 300)
  STATUS("target peptides at 5 %: peptide level " << targets_1pct << ", distinct of the 5 % PSMs " << psm_peptides_1pct.size())
  TEST_EQUAL(targets_1pct > 50, true)

  // algorithm 'reset': its own peptide-level q-value only. A RESET call leaves no weights file of the Percolator
  // training before it, also if it fails (here: an invalid salt)
  std::string reset_weights;
  NEW_TMP_FILE(reset_weights);
  perc.storeWeights(reset_weights);
  prm.setValue("algorithm", "reset");
  prm.setValue("reset:salt", "not a number");
  perc.setParameters(prm);
  PeptideIdentificationList ids_bad_salt = makeIds();
  TEST_EXCEPTION(Exception::InvalidValue, perc.rescorePSMs(ids_bad_salt, feature_set, "trypsin", 2, 2, "q-value"))
  TEST_EXCEPTION(Exception::MissingInformation, perc.storeWeights(reset_weights))
  prm.setValue("reset:salt", "5");
  prm.setValue("reset:iterations", 2);
  perc.setParameters(prm);
  PeptideIdentificationList ids_reset = makeIds();
  perc.rescorePSMs(ids_reset, feature_set, "trypsin", 2, 2, "q-value");
  TEST_EQUAL(ids_reset[0].getHits()[0].metaValueExists("percolator_peptide_q_value"), false)
  TEST_EQUAL(ids_reset[0].getHits()[0].metaValueExists("RESET:peptide_q_value"), true)
  // RESET trains no Percolator model to write as the executable's weights file
  TEST_EXCEPTION(Exception::MissingInformation, perc.storeWeights(reset_weights))
  // a stem table that cannot be written: the PSMs keep the scores they had
  prm.setValue("reset:stem_table", reset_weights + "_missing_directory/stems.tsv");
  perc.setParameters(prm);
  PeptideIdentificationList ids_no_table = makeIds();
  const double score_before = ids_no_table[0].getHits()[0].getScore();
  TEST_EXCEPTION(Exception::UnableToCreateFile, perc.rescorePSMs(ids_no_table, feature_set, "trypsin", 2, 2, "q-value"))
  TEST_EQUAL(ids_no_table[0].getScoreType(), "hyperscore")
  TEST_EQUAL(ids_no_table[0].getHits()[0].getScore(), score_before)
  TEST_EQUAL(ids_no_table[0].getHits()[0].metaValueExists("percolator_q_value"), false)
  prm.setValue("reset:stem_table", "");
  perc.setParameters(prm);
  // RESET values of an earlier rescoring do not stay where this one writes none: on a hit it does not score, as the
  // decoy role of a target, and on every hit after a rescoring with algorithm 'percolator'
  PeptideIdentificationList ids_stale = makeIds();
  PeptideHit no_evidence = ids_stale[2].getHits()[0]; // (a target)
  no_evidence.setPeptideEvidences({});
  ids_stale[2].getHits().push_back(no_evidence);
  for (PeptideHit& hit : ids_stale[2].getHits())
  {
    hit.setMetaValue("RESET:peptide_q_value", 0.5);
    hit.setMetaValue("RESET:decoy_role", "training");
  }
  perc.rescorePSMs(ids_stale, feature_set, "trypsin", 2, 2, "q-value");
  const PeptideHit& target = ids_stale[2].getHits()[0];
  const PeptideHit& unscored = ids_stale[2].getHits()[1];
  TEST_EQUAL(target.isDecoy(), false)
  TEST_EQUAL(target.metaValueExists("RESET:peptide_q_value") && double(target.getMetaValue("RESET:peptide_q_value")) != 0.5, true)
  TEST_EQUAL(target.metaValueExists("RESET:decoy_role"), false)
  TEST_REAL_SIMILAR(double(unscored.getMetaValue("MS:1001492")), -100.0) // (not scored)
  TEST_EQUAL(unscored.metaValueExists("RESET:peptide_q_value") || unscored.metaValueExists("RESET:decoy_role"), false)
  prm.setValue("algorithm", "percolator");
  perc.setParameters(prm);
  perc.rescorePSMs(ids_reset, feature_set, "trypsin", 2, 2, "q-value");
  Size reset_left = 0;
  for (const PeptideIdentification& id : ids_reset)
  {
    for (const PeptideHit& hit : id.getHits())
    {
      reset_left += hit.metaValueExists("RESET:peptide_q_value") + hit.metaValueExists("RESET:decoy_role");
    }
  }
  TEST_EQUAL(reset_left, 0)
}
END_SECTION

START_SECTION((PercolatorModel trainPSMs(PeptideIdentificationList& peptide_ids, const StringList& feature_set, const std::string& enzyme, int min_charge, int max_charge)))
{
  // see scorePSMs()
  NOT_TESTABLE
}
END_SECTION

START_SECTION((Size scorePSMs(PeptideIdentificationList& peptide_ids, const PercolatorModel& model, PeptideIdentificationList& reference_ids, const StringList& feature_set, const std::string& enzyme, int min_charge, int max_charge, const std::string& score_type)))
{
  // 300 target and 300 decoy PSMs; a model trained on them scores a few of them again: the scores and PEPs that the
  // whole set gives them, the PSMs of the reference unchanged, no PIN meta values left
  const std::string aas = "ACDEFGHILMNPQSTVWY";
  PeptideIdentificationList ids;
  for (int i = 0; i < 600; ++i)
  {
    const bool decoy = i % 2 == 1;
    std::string seq;
    for (int k = 0; k < 8 + i % 5; ++k) seq += aas[(i * 7 + k * 13) % aas.size()];
    seq += 'K';
    PeptideHit hit;
    hit.setSequence(AASequence::fromString(seq));
    hit.setCharge(2);
    hit.setScore((decoy ? 0.0 : 2.0) + 2.0 * std::fmod(i * 0.6180339887498949, 1.0) - 1.0);
    hit.setMetaValue("target_decoy", decoy ? "decoy" : "target");
    hit.setPeptideEvidences({PeptideEvidence(decoy ? "DECOY_P" + std::to_string(i) : "P" + std::to_string(i), 0, 0, 'K', 'A')});
    PeptideIdentification pid;
    pid.setScoreType("hyperscore");
    pid.setHigherScoreBetter(true);
    pid.setMZ(hit.getSequence().getMZ(2));
    pid.setRT(10.0 * i);
    pid.setMetaValue("spectrum_reference", "scan=" + std::to_string(i + 1));
    pid.setHits({hit});
    ids.push_back(pid);
  }
  StringList feature_set = PercolatorInfile::getStandardFeatureSet(2, 2);
  feature_set.push_back("score");
  feature_set.push_back("Peptide");
  feature_set.push_back("Proteins");

  Percolator perc;
  PeptideIdentificationList training = ids;
  const PercolatorModel model = perc.trainPSMs(training, feature_set, "trypsin", 2, 2);
  TEST_TRUE(training == ids) // not changed
  PeptideIdentificationList all = ids, some;
  for (Size i = 0; i < ids.size(); i += 50) { some.push_back(ids[i]); }
  TEST_EQUAL(perc.scorePSMs(all, model, training, feature_set, "trypsin", 2, 2, "q-value"), 600)
  TEST_EQUAL(perc.scorePSMs(some, model, training, feature_set, "trypsin", 2, 2, "pep"), some.size())
  TEST_TRUE(training == ids)
  for (Size k = 0; k < some.size(); ++k)
  {
    const PeptideHit& hit = some[k].getHits()[0];
    const PeptideHit& among_all = all[k * 50].getHits()[0];
    TEST_REAL_SIMILAR(double(hit.getMetaValue("MS:1001492")), double(among_all.getMetaValue("MS:1001492")))
    TEST_REAL_SIMILAR(double(hit.getMetaValue("MS:1001493")), double(among_all.getMetaValue("MS:1001493")))
    TEST_STRING_EQUAL(some[k].getScoreType(), "Posterior Error Probability")
    TEST_REAL_SIMILAR(hit.getScore(), double(hit.getMetaValue("MS:1001493")))
    TEST_FALSE(hit.metaValueExists("ScanNr") || hit.metaValueExists("enzN") || hit.metaValueExists("peplen"))
  }
}
END_SECTION

END_TEST
