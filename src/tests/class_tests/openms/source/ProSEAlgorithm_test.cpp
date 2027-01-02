// Copyright (c) 2002-present, The OpenMS Team -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: $
// $Authors: $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/test_config.h>

///////////////////////////
#include <OpenMS/ANALYSIS/ID/PROSE/ProSEAlgorithm.h>
#include <mutex>
#include <thread>
#include <OpenMS/SYSTEM/SysInfo.h>
///////////////////////////

#include <OpenMS/ANALYSIS/ID/CoIsolationDetector.h>
#include <OpenMS/ANALYSIS/ID/FalseDiscoveryRate.h>
#include <OpenMS/ANALYSIS/ID/OpenSearchModificationAnalysis.h>
#include <OpenMS/ANALYSIS/ID/PeptideIndexing.h>
#include <OpenMS/DATASTRUCTURES/FASTAContainer.h>
#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/CHEMISTRY/ISOTOPEDISTRIBUTION/CoarseIsotopePatternGenerator.h>
#include <OpenMS/CHEMISTRY/DecoyGenerator.h>
#include <OpenMS/CHEMISTRY/ModifiedPeptideGenerator.h>
#include <OpenMS/CHEMISTRY/ProteaseDB.h>
#include <OpenMS/CHEMISTRY/ProteaseDigestion.h>
#include <OpenMS/ANALYSIS/OPENSWATH/MRMDecoy.h>
#include <OpenMS/CHEMISTRY/TheoreticalSpectrumGenerator.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/FORMAT/FASTAFile.h>
#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/FORMAT/MzMLFile.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/KERNEL/MSSpectrum.h>
#include <OpenMS/MATH/MathFunctions.h>
#include <OpenMS/PROCESSING/ID/IDFilter.h>
#include <OpenMS/IONMOBILITY/IMTypes.h>
#include <OpenMS/SYSTEM/File.h>
#include <OpenMS/SYSTEM/TempFiles.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <functional>
#include <iterator>
#include <limits>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <sstream>
#include <string_view>
#include <tuple>
#include <iomanip>
#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <new>

#ifdef _OPENMP
#include <omp.h>
#endif
// The allocation-failure section below starts this test program as a child process (by /proc/self/exe) and replaces
// the global operator new of this program; the replacement must also receive the allocations of libOpenMS. That is the
// case on Linux (and checked at run time, see allocFaultReachesLibOpenMS()); elsewhere, without /proc, or if
// OPENMS_TEST_NO_FAULT_INJECTION is defined, the section is skipped with a message.
#if defined(__linux__) && !defined(OPENMS_TEST_NO_FAULT_INJECTION)
#define FAULT_INJECTION_TESTS 1
#else
#define FAULT_INJECTION_TESTS 0
#endif

#if FAULT_INJECTION_TESTS
#ifndef OPENMS_TEST_SELF_EXE
#define OPENMS_TEST_SELF_EXE "/proc/self/exe" // the running test program (another path checks the skip without /proc)
#endif
#include <OpenMS/SYSTEM/File.h>
#include <spawn.h>
#include <sys/wait.h>
#include <unistd.h>
extern char** environ;
#endif

#if FAULT_INJECTION_TESTS
// Fault injection for the allocation tests below. Armed on one thread, the n-th allocation of that thread after arming
// runs action() or, without an action, throws std::bad_alloc; allocations made inside action() are not counted. A
// failed nothrow allocation returns nullptr to its caller and sets nothrow_failed. Over-aligned allocations (operator
// new with std::align_val_t) are not replaced and not counted.
namespace AllocFault
{
  thread_local long countdown = 0;
  thread_local bool fired = false;
  thread_local bool nothrow_failed = false;
  thread_local bool in_action = false;
  thread_local void (*action)() = nullptr;
  void arm(long n, void (*on_fire)() = nullptr) { fired = false; nothrow_failed = false; action = on_fire; countdown = n; }
  void disarm() { countdown = 0; action = nullptr; }
}
void* operator new(std::size_t size)
{
  if (AllocFault::countdown > 0 && !AllocFault::in_action && --AllocFault::countdown == 0)
  {
    AllocFault::fired = true;
    if (AllocFault::action == nullptr) throw std::bad_alloc();
    AllocFault::in_action = true;
    AllocFault::action();
    AllocFault::in_action = false;
  }
  if (void* p = std::malloc(size == 0 ? 1 : size)) return p;
  throw std::bad_alloc();
}
void* operator new[](std::size_t size) { return ::operator new(size); }
void* operator new(std::size_t size, const std::nothrow_t&) noexcept
{
  try { return ::operator new(size); } catch (...) { AllocFault::nothrow_failed = true; return nullptr; }
}
void* operator new[](std::size_t size, const std::nothrow_t&) noexcept
{
  try { return ::operator new(size); } catch (...) { AllocFault::nothrow_failed = true; return nullptr; }
}
void operator delete(void* p) noexcept { std::free(p); }
void operator delete[](void* p) noexcept { std::free(p); }
void operator delete(void* p, std::size_t) noexcept { std::free(p); }
void operator delete[](void* p, std::size_t) noexcept { std::free(p); }
void operator delete(void* p, const std::nothrow_t&) noexcept { std::free(p); }
void operator delete[](void* p, const std::nothrow_t&) noexcept { std::free(p); }
#endif

#ifdef _OPENMP
  #include <omp.h>
#endif

using namespace OpenMS;
using namespace std;

// Test subclass exposing internal state for white-box assertions on
// asymmetric bounds, calibration-pass results, and the mod-match tolerance helper.
//
// The `friend class ProSEAlgorithm_test;` declaration in the
// production header makes the `using` re-exposure below legal.
//
// Note: `fragment_index_` is NOT a member of ProSEAlgorithm — it
// lives on the SearchContext and is a local reference during search(). Tests that
// need to observe FragmentIndex state must do so via prepareContext() + the
// context-taking search() overload before/after the restore hook fires.
class ProSEAlgorithm_test : public ProSEAlgorithm
{
public:
  using ProSEAlgorithm::AnnotatedHit_;
  using ProSEAlgorithm::precursor_mass_tolerance_lower_;
  using ProSEAlgorithm::precursor_mass_tolerance_upper_;
  using ProSEAlgorithm::precursor_mass_tolerance_unit_;
  using ProSEAlgorithm::computeModMatchTolerance_;
  using ProSEAlgorithm::last_calibration_result_;
  using ProSEAlgorithm::last_run_stats_;
  using ProSEAlgorithm::scoringMaxCharge_;
  using ProSEAlgorithm::last_mod_match_tolerance_used_;
  using ProSEAlgorithm::bestRescoredHitFirst_;
  using ProSEAlgorithm::refreshToleranceEstimates_;
  using ProSEAlgorithm::rescoreFilesTogether_;
  using ProSEAlgorithm::ReuseRun_;
  using ProSEAlgorithm::trainReuseModel_;
  using ProSEAlgorithm::rescoreWithReuseModel_;
  using ProSEAlgorithm::pool_files_;
  using ProSEAlgorithm::CalibrationResult_;
  using ProSEAlgorithm::MzRecalibration_;
  using ProSEAlgorithm::OBSERVED_PRECURSOR_MZ;
  using ProSEAlgorithm::OBSERVED_COISOLATED_MZ;
  using ProSEAlgorithm::applyRecalibration_;
  using ProSEAlgorithm::calibrationPassWindow_;
  using ProSEAlgorithm::preprocessSpectra_;
  using ProSEAlgorithm::mass_accuracy_score_;
  using ProSEAlgorithm::DeisotopingSettings_;
  using ProSEAlgorithm::PeakCharges_;
  using ProSEAlgorithm::deisotoping_;
  using ProSEAlgorithm::localFragmentEvidence_;
  using ProSEAlgorithm::localPeakDensities_;
  using ProSEAlgorithm::resolveDecoyStrategy_;
  using ProSEAlgorithm::DecoyStrategy_;
  using ProSEAlgorithm::buildDecoyAugmentedDB_;
  using ProSEAlgorithm::ProteinMapping_;
  using ProSEAlgorithm::buildProteinMapping_;
  using ProSEAlgorithm::applyProteinMapping_;
  using ProSEAlgorithm::annotateIonPriors_;
  using ProSEAlgorithm::reversedNoiseSequence_;
  using ProSEAlgorithm::fragment_mass_tolerance_;
  using ProSEAlgorithm::poolSearchedFiles_;
  using ProSEAlgorithm::residualSpectrum_;
  using ProSEAlgorithm::transferSample_;
  using ProSEAlgorithm::tdcQValues_;
  using ProSEAlgorithm::warnIfNoPsmPasses_;
  using ProSEAlgorithm::CandidatePoolStats_;
  using ProSEAlgorithm::collectRunStatistics_;
  using ProSEAlgorithm::measuredCoverage_;
};

// The q-values of PSMs (score, higher is better; decoy) by their definition: the lowest (D + 1) / T, at most 1, over
// the score thresholds that a PSM passes
std::vector<double> plusOneQValues(const std::vector<std::pair<double, bool>>& psms)
{
  std::vector<double> q(psms.size(), 1.0);
  for (const auto& [threshold, unused] : psms)
  {
    Size targets = 0, decoys = 0;
    for (const auto& [score, decoy] : psms)
    {
      if (score >= threshold) { (decoy ? decoys : targets) += 1; }
    }
    if (targets == 0) { continue; }
    const double estimate = static_cast<double>(decoys + 1) / static_cast<double>(targets);
    for (Size i = 0; i < psms.size(); ++i)
    {
      if (psms[i].first >= threshold) { q[i] = std::min(q[i], estimate); }
    }
  }
  return q;
}

// A progress display that counts how often a progress display starts and ends, and throws when one with the label
// prefix throw_at starts (the scoring of the main search: after the calibration pass).
class CountingProgressLogger : public ProgressLogger::ProgressLoggerImpl
{
public:
  CountingProgressLogger(int& starts, int& ends, const std::string& throw_at = "") :
    starts_(starts), ends_(ends), throw_at_(throw_at)
  {
  }
  void startProgress(const SignedSize, const SignedSize, const std::string& label, const int) const override
  {
    if (!throw_at_.empty() && label.rfind(throw_at_, 0) == 0)
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "injected by the test", label);
    }
    ++starts_;
  }
  void setProgress(const SignedSize, const int) const override {}
  SignedSize nextProgress() const override { return 0; }
  void endProgress(const int, UInt64) const override { ++ends_; }

private:
  int& starts_;
  int& ends_;
  std::string throw_at_;
};

// A progress display that records its events: the kind ('s' start, 'e' end), the recursion depth that the ProgressLogger
// passes (the nesting level of the step: 0 for an outer step) and the label of a start.
struct ProgressEvent
{
  char kind;
  int depth;
  std::string label;
};
class RecordingProgressLogger : public ProgressLogger::ProgressLoggerImpl
{
public:
  explicit RecordingProgressLogger(std::vector<ProgressEvent>& events) : events_(events) {}
  void startProgress(const SignedSize, const SignedSize, const std::string& label, const int depth) const override
  {
    events_.push_back({'s', depth, label});
  }
  void setProgress(const SignedSize, const int) const override {}
  SignedSize nextProgress() const override { return 0; }
  void endProgress(const int depth, UInt64) const override { events_.push_back({'e', depth, ""}); }

private:
  std::vector<ProgressEvent>& events_;
};

// Sets the number of OpenMP threads of the calling thread for its scope. With one thread the multi-file search reads no
// file in the background: the mzML reader shares the static step depth of the ProgressLogger with the search (atomic,
// so free of data races, but the nesting of displays of different threads interleaves), so with threads the depths
// that the search sees are not reliable.
class ScopedOpenMPThreads
{
public:
  explicit ScopedOpenMPThreads([[maybe_unused]] int threads)
  {
#ifdef _OPENMP
    saved_ = omp_get_max_threads();
    omp_set_num_threads(threads);
#endif
  }
  ~ScopedOpenMPThreads()
  {
#ifdef _OPENMP
    omp_set_num_threads(saved_);
#endif
  }
  ScopedOpenMPThreads(const ScopedOpenMPThreads&) = delete;
  ScopedOpenMPThreads& operator=(const ScopedOpenMPThreads&) = delete;

private:
  [[maybe_unused]] int saved_ = 1;
};

#if FAULT_INJECTION_TESTS
// whether the replacement of operator new above receives an allocation made inside libOpenMS (it does not, e.g., with
// a statically linked C++ runtime)
static void noAllocFaultAction() {}
static bool allocFaultReachesLibOpenMS()
{
  AllocFault::arm(1, &noAllocFaultAction);
  const std::string name = File::getUniqueName(false);
  const bool fired = AllocFault::fired;
  AllocFault::disarm();
  return fired && !name.empty();
}

// The child process of the section "preprocessSpectra_ - an allocation failure ... reaches the caller": every allocation
// of the calling thread in preprocessSpectra_() fails once, one after the other. Exit code 0: every failure reached the
// caller as an exception, at least one as std::bad_alloc; only a failed nothrow allocation (reported to its caller as
// nullptr, e.g. the temporary buffer of std::stable_sort) may be handled inside. A failure that leaves an OpenMP region
// terminates the process.
static long alloc_fault_child_n = 0;
static int preprocessAllocFaultChild()
{
  std::set_terminate([] {
    std::fprintf(stderr, "alloc-fault child: std::terminate at allocation %ld\n", alloc_fault_child_n);
    std::fflush(stderr);
    std::abort();
  });
#ifdef _OPENMP
  omp_set_num_threads(4);
#endif
  const auto make_exp = []
  {
    PeakMap exp;
    for (int s = 0; s < 8; ++s)
    {
      MSSpectrum spec;
      spec.setMSLevel(2);
      spec.setRT(1.0 + s);
      Precursor prec;
      prec.setMZ(500.0 + s);
      prec.setCharge(2);
      spec.getPrecursors().push_back(prec);
      for (double mz : {110.07, 120.08, 130.10, 200.10, 201.10, 300.20, 350.25, 500.30})
      {
        Peak1D p;
        p.setMZ(mz + s);
        p.setIntensity(1000.0f);
        spec.push_back(p);
      }
      exp.addSpectrum(spec);
    }
    return exp;
  };
  {
    PeakMap warm_up = make_exp(); // singletons and caches that are built on first use
    ProSEAlgorithm_test::preprocessSpectra_(warm_up, 0.05, false, true, 0, 20);
  }
  long caught = 0, other = 0, nothrow = 0, swallowed = 0, first_swallowed = 0;
  for (alloc_fault_child_n = 1; alloc_fault_child_n < 10000000; ++alloc_fault_child_n)
  {
    PeakMap exp = make_exp();
    bool threw = false;
    AllocFault::arm(alloc_fault_child_n);
    try
    {
      ProSEAlgorithm_test::preprocessSpectra_(exp, 0.05, false, true, 0, 20);
    }
    catch (const std::bad_alloc&)
    {
      ++caught;
      threw = true;
    }
    catch (...)
    {
      ++other;
      threw = true;
    }
    const bool fired = AllocFault::fired;
    const bool nothrow_failed = AllocFault::nothrow_failed;
    AllocFault::disarm();
    if (!fired) break; // past the last allocation of preprocessSpectra_()
    if (threw) continue;
    if (nothrow_failed) ++nothrow;
    else if (swallowed++ == 0) first_swallowed = alloc_fault_child_n;
  }
  std::printf("alloc-fault child: %ld allocations failed one at a time; std::bad_alloc reached the caller %ld times, "
              "another exception %ld times; a failed nothrow allocation was handled %ld times; another failure did not "
              "reach the caller %ld times (first at allocation %ld)\n",
              alloc_fault_child_n - 1, caught, other, nothrow, swallowed, first_swallowed);
  std::fflush(stdout);
  return caught > 0 && swallowed == 0 ? 0 : 2;
}
#endif

// --- Shared calibration fixture -------------------------------------------------
//
// Tests 7 and 8 share: a small protein database, a list of synthetic MS2 spectra
// with per-spectrum scattered precursor errors whose median is ~+7 ppm, and
// identical algorithm parameters. The free functions below build the fixture to
// keep the tests' top-level assertions focused.
//
// Design:
//   1. Digest the test protein into tryptic peptides, keep those >= 8 residues
//      so the TSG + preprocess pipeline produces enough fragment peaks to score.
//   2. For each kept peptide, generate a synthetic MS2 spectrum and apply a
//      per-spectrum ppm-level precursor error from a scattered distribution
//      centered on +7 ppm.
//   3. User window [20, 30] ppm is wide enough that:
//        - the candidate look-up in computeMassWindow_() finds the theoretical
//          peptide (max applied error < 30)
//        - the wrong-match filter at ProSEAlgorithm.cpp:1584 passes every hit
//      and the calibration result is a genuine tightening relative to user
//      bounds rather than a clamp-to-user artifact.
//   4. calibration:min_psms = 5 bypasses the top-50% score crop (ProSEAlgorithm.cpp:1571)
//      for our small fixture (only ~12 hits) so the full scattered distribution
//      reaches the median/MAD estimator.
//
// Error distribution rationale:
//   The 12-element error vector below has median = 7.0 and a spread such that
//   precursor_spread = median(|e-7|) + 3 * MAD(|e-7|) > 7, keeping
//   extreme_bias = false. See comments in ProSEAlgorithm.cpp runCalibrationPass_.
static vector<FASTAFile::FASTAEntry> calibration_fasta_db_()
{
  return {
    {"P01", "Test", "MSDEREKVLGFHQRMPNASTICYWDLKEGFVRTHQPSANLDIKCMYKWTE"
                    "RHASGDFLKPIVEQNCTMYRGWSADELKHPFNQGTICMSYREWDAVLKPH"
                    "GITNSEYRQWDLKAPMFHCVSITGNREYWDKLMPAHFQCSTVINEYRWDLK"
                    "APMHSCFTGQNVIREYWDKLMSPAHCFQNTSGIVREYWDKLHMPASCFQGN"},
  };
}

// etd_ions: c/z+1 instead of b/y fragments; fragment_ppm_shift: every fragment peak shifted by this error (the precursor
// errors are per spectrum, ppm_shifts)
static PeakMap build_calibration_spectra_(const vector<double>& ppm_shifts, bool etd_ions = false, double fragment_ppm_shift = 0.0)
{
  // Digest the test protein into tryptic peptides >= 8 residues.
  ProteaseDigestion digester;
  digester.setEnzyme("Trypsin");
  digester.setMissedCleavages(1);

  vector<AASequence> peptides;
  for (const auto& entry : calibration_fasta_db_())
  {
    AASequence protein = AASequence::fromString(entry.sequence);
    digester.digest(protein, peptides, 8, 40);
  }

  TheoreticalSpectrumGenerator tsg;
  Param tsg_param = tsg.getParameters();
  tsg_param.setValue("add_first_prefix_ion", "true");
  tsg_param.setValue("add_metainfo", "true");
  if (etd_ions)
  {
    tsg_param.setValue("add_b_ions", "false");
    tsg_param.setValue("add_y_ions", "false");
    tsg_param.setValue("add_c_ions", "true");
    tsg_param.setValue("add_zp1_ions", "true");
  }
  tsg.setParameters(tsg_param);

  PeakMap spectra;
  double rt = 100.0;
  Size emitted = 0;
  for (const auto& pep : peptides)
  {
    if (emitted >= ppm_shifts.size()) break;
    if (pep.size() < 8) continue;

    int charge = 2;
    MSSpectrum spec;
    // Two fragment charges (b+y at z=1 and z=2) — matches the working pattern
    // used by the Synthetic modification discovery test. Short peptides with
    // only z=1 ions get stripped to nothing by the downstream preprocessing
    // pipeline (Deisotoper + WindowMower + NLargest).
    tsg.getSpectrum(spec, pep, 1, std::min<int>(charge - 1, 2));
    spec.sortByPosition();
    if (spec.size() < 10) continue;
    if (fragment_ppm_shift != 0.0)
    {
      for (Peak1D& peak : spec) { peak.setMZ(peak.getMZ() * (1.0 + fragment_ppm_shift * 1e-6)); }
    }

    spec.setMSLevel(2);
    spec.setRT(rt);
    rt += 1.0;

    Precursor prec;
    double mz = pep.getMZ(charge);
    prec.setMZ(mz * (1.0 + ppm_shifts[emitted] * 1e-6));
    prec.setCharge(charge);
    spec.setPrecursors({prec});
    spec.setNativeID("spectrum=" + StringUtils::toStr(spectra.size()));

    spectra.addSpectrum(std::move(spec));
    ++emitted;
  }
  return spectra;
}

static void configure_calibration_params_(ProSEAlgorithm& algo,
                                          double lower_ppm,
                                          double upper_ppm,
                                          Size min_psms = 3)
{
  Param p = algo.getParameters();
  p.setValue("precursor:mass_tolerance_lower", lower_ppm);
  p.setValue("precursor:mass_tolerance_upper", upper_ppm);
  p.setValue("precursor:mass_tolerance_unit", "ppm");
  p.setValue("fragment:mass_tolerance", 20.0);
  p.setValue("fragment:mass_tolerance_unit", "ppm");
  p.setValue("fragment:min_ion_index", 0);
  p.setValue("calibration:enabled", "true");
  p.setValue("calibration:precursor_sigma_factor", 4.0); // these sections test the precursor window (off by default)
  p.setValue("calibration:subset_ratio", 1.0);
  // min_psms is chosen per-test. When min_psms > cal_hits/2, the top-50% score
  // crop at ProSEAlgorithm.cpp:1571 is skipped and every collected error reaches the
  // estimator. For our small fixture that's what we want.
  p.setValue("calibration:min_psms", static_cast<Int>(min_psms));
  p.setValue("decoys", "ignore");
  p.setValue("peptide:min_size", 7);
  p.setValue("peptide:max_size", 40);
  p.setValue("peptide:missed_cleavages", 1);
  algo.setParameters(p);
}

// ---------------------------------------------------------------------------
// Appends @p per_protein spectra per protein of decoy peptides: the pseudo-reversed protein
// that ProSE generates as decoy (DecoyGenerator::reversePeptides() with trypsin), digested
// without missed cleavages and with Carbamidomethyl (C), so that a search with decoys
// yields decoy PSMs by construction. The other synthetic spectra are noise-free and
// explained by their targets: without these spectra, no decoy is ever a top hit.
// ---------------------------------------------------------------------------
void addDecoySpectra(PeakMap& spectra, const std::vector<FASTAFile::FASTAEntry>& fasta_db, Size per_protein, double& rt)
{
  ProteaseDigestion digester;
  digester.setEnzyme("Trypsin");
  digester.setMissedCleavages(0);
  const ModifiedPeptideGenerator::MapToResidueType fixed_mods =
    ModifiedPeptideGenerator::getModifications({"Carbamidomethyl (C)"});
  TheoreticalSpectrumGenerator tsg;
  Param tsg_param = tsg.getParameters();
  tsg_param.setValue("add_first_prefix_ion", "true");
  tsg_param.setValue("add_metainfo", "true");
  tsg.setParameters(tsg_param);
  DecoyGenerator decoy_generator;
  for (const auto& entry : fasta_db)
  {
    // Match ProSE's default: preserve the initial Met when generating decoys.
    const bool preserve_met = entry.sequence.size() > 1 && entry.sequence[0] == 'M';
    std::string decoy_sequence
      = decoy_generator.reversePeptides(AASequence::fromString(preserve_met ? entry.sequence.substr(1) : entry.sequence), "Trypsin").toString();
    if (preserve_met) { decoy_sequence.insert(decoy_sequence.begin(), 'M'); }
    const AASequence decoy_protein = AASequence::fromString(decoy_sequence);
    std::vector<AASequence> peptides;
    digester.digest(decoy_protein, peptides, 8, 40);
    peptides.resize(std::min(peptides.size(), per_protein));
    for (AASequence& pep : peptides)
    {
      ModifiedPeptideGenerator::applyFixedModifications(fixed_mods, pep);
      MSSpectrum spec;
      tsg.getSpectrum(spec, pep, 1, 1);
      spec.sortByPosition();
      spec.setMSLevel(2);
      spec.setRT(rt);
      rt += 0.1;
      Precursor prec;
      prec.setMZ(pep.getMZ(2));
      prec.setCharge(2);
      spec.setPrecursors({prec});
      spec.setNativeID("spectrum=" + StringUtils::toStr(spectra.size()));
      spectra.addSpectrum(std::move(spec));
    }
  }
}

// ---------------------------------------------------------------------------
// Shared synthetic search problem for the protein-FDR contract tests below.
// 10 proteins + many modified-precursor spectra under a wide precursor window, plus
// spectra of decoy peptides, so ProSEAlgorithm with decoys=true reliably produces BOTH
// target and decoy protein hits — the prerequisite for exercising picked-protein FDR.
// ---------------------------------------------------------------------------
void buildSyntheticProteinFDRData(std::vector<FASTAFile::FASTAEntry>& fasta_db, PeakMap& spectra)
{
  fasta_db = {
    {"P01", "Protein01",
     "MSDEREKVLGFHQRMPNASTICYWDLKEGFVRTHQPSANLDIKCMYKWTE"
     "RHASGDFLKPIVEQNCTMYRGWSADELKHPFNQGTICMSYREWDAVLKPH"
     "GITNSEYRQWDLKAPMFHCVSITGNREYWDKLMPAHFQCSTVINEYRWDLK"
     "APMHSCFTGQNVIREYWDKLMSPAHCFQNTSGIVREYWDKLHMPASCFQGN"},
    {"P02", "Protein02",
     "MKAILNHVGSTFREDWQCPYLKMISGDTFNHRVAWQECPLKYMTGISNHFR"
     "DVEWAQCPLKTMIYGSNHFRDVEWAQCPKLIMTGSYNHFRDVEWAQCKPLIM"
     "TGSYHFNRDVEWAQCPKLITMGSYHFNRDVEWAQCPKLITMGSYHNFRDVEW"
     "AQCPKLITMGSYHFNRDVEWAQCPKLITMGSYHFNRDVEWAQCPKLITMGSY"},
    {"P03", "Protein03",
     "MGHYIKLTPNRESWDVAFQCKMHGYILKTPNRESWDVAFQCKMHGLIYTKP"
     "NRESWDVAFQCKHMGIYLTKPNRESWDVAFQCKMHGIYLKTNPRESWDVAFQ"
     "CKMHGYLIKTPNRESWDVAFQCKMHGIYLTKPNRESWDVAFQCKMHGIYLTK"
     "PNRESWDVAFQCKMHGIYLTKPNRESWDVAFQCKMHGIYLTKPNRESWDVAF"},
    {"P04", "Protein04",
     "MSVDNKTHFRGECAWYPILQMSDKTNHFRGEVAWCYQPILKMSDETKNHFRG"
     "VAWCEQYPILKMSDTKENHFRGVAWCEYQPILKMSDETKHNFRGVACWEYQPI"
     "LKMSDETKNHFRGVAWCEYQPILKMSDETKNHFRGVAWCEYQPILKMSDETNK"
     "HFRGVAWCEYQPILKMSDETKNHFRGVAWCEYQPILKMSDETKNHFRGVAWCE"},
    {"P05", "Protein05",
     "MAKLFGYNRSTECWDIPHQVMKALYFGNRSTWECDIPHQVKMALGFYNRSTWE"
     "CDIPHQVKMALFGYNRSTEWCDIPHQVKMAFGLYNRSTWECDIPHQVKMALFY"
     "GNRSTEWCDIPHQVKMALFGYNRSTEWCDIPHQVKMALFGYNRSTEWCDIPHQ"
     "VKMALFGYNRSTEWCDIPHQVKMALFGYNRSTEWCDIPHQVKMALFGYNRSTE"},
    {"P06", "Protein06",
     "MTGYLSKFHERNDICWPAQVMTGLYSKHFERNDICWPAQVMTGLYSKFHRNDE"
     "ICWPAQVKMTGYLSKFHERNDICWPAQVKMTGLYSKHFERNDICWPAQVKMTG"
     "LYKSFHERNDICWPAQVKMTGLYSKHFERNDICWPAQVKMTGLYSKFHERNDIC"
     "WPAQVKMTGLYSKFHERNDICWPAQVKMTGLYSKFHERNDICWPAQVKMTGLY"},
    {"P07", "Protein07",
     "MDIKHWNRSYPLCTGEFAQVKMDIHKWNRSYPLCTGFAEQVKMDIKHWNRSYP"
     "LCTGFEAQVKMDIHKWNRSYPLCTGEFAQVKMDIKHWNRSYPLCTGFEAQVKM"
     "DIHKWNRSYPLCTGEFAQVKMDIHKWNRSYPLCTGFEAQVKMDIHKWNRSYPL"
     "CTGFEAQVKMDIHKWNRSYPLCTGFEAQVKMDIHKWNRSYPLCTGFEAQVKMD"},
    {"P08", "Protein08",
     "MEYKFADLHGSNTCRWQPIVKMEYFKADLHGSNTCRWQPVIKMEYFKADLHGS"
     "NTCRWQPIVKMEYFKADLHGSNTRWCQPIVKMEYFDKALGHSNTRWCQPIVKM"
     "EYFKADLGHSNTCRWQPIVKMEYFKADLHGSNTCRWQPIVKMEYFKADLHGSN"
     "TCRWQPIVKMEYFKADLHGSNTCRWQPIVKMEYFKADLHGSNTCRWQPIVKME"},
    {"P09", "Protein09",
     "MQHWVDESYRFTNGPILCKAMQHWVDESYRTFNGPILCKAMQHWVEDYSRTFNG"
     "PILCKAMQHWVEDYSRFTNGPILCKAMQHWVEDYSRFTNGPILCKAMQHWVEDY"
     "SRFTNGPILCKAMQHWVEDYSRFTNGPILCKAMQHWVEDYSRFTNGPILCKAMQ"
     "HWVEDYSRFTNGPILCKAMQHWVEDYSRFTNGPILCKAMQHWVEDYSRFTNGPI"},
    {"P10", "Protein10",
     "MTEFLNQGDKSYCRHWPIVAMTEFNLQGDKSYCRHWPIVAMTEFLNQGDKSYCR"
     "HWPIVAMTEFLNQGDKSYCHRRWPIVAMTEFLNQGDKSYCRHWPIVAMTEFLNQ"
     "GDKSYCRHWPIVAMTEFLNQGDKSYCRHWPIVAMTEFLNQGDKSYCRHWPIVAM"
     "TEFLNQGDKSYCRHWPIVAMTEFLNQGDKSYCRHWPIVAMTEFLNQGDKSYCR"},
  };

  ProteaseDigestion digester;
  digester.setEnzyme("Trypsin");
  digester.setMissedCleavages(1);
  ModifiedPeptideGenerator::MapToResidueType fixed_mods =
    ModifiedPeptideGenerator::getModifications({"Carbamidomethyl (C)"});

  std::vector<AASequence> all_peptides;
  for (const auto& entry : fasta_db)
  {
    AASequence protein = AASequence::fromString(entry.sequence);
    std::vector<AASequence> peptides;
    digester.digest(protein, peptides, 7, 40);
    for (auto& pep : peptides)
    {
      ModifiedPeptideGenerator::applyFixedModifications(fixed_mods, pep);
      all_peptides.push_back(std::move(pep));
    }
  }

  const std::vector<double> shift_masses = {15.9949, 79.9663, 42.0106, 0.9840, 28.0314, 31.9898, 203.0794};
  std::mt19937 rng(42);
  TheoreticalSpectrumGenerator tsg;
  Param tsg_param = tsg.getParameters();
  tsg_param.setValue("add_first_prefix_ion", "true");
  tsg_param.setValue("add_metainfo", "true");
  tsg.setParameters(tsg_param);

  double rt = 100.0;
  const Size target_per_shift = 300;
  for (double shift : shift_masses)
  {
    std::vector<size_t> indices(all_peptides.size());
    std::iota(indices.begin(), indices.end(), 0);
    std::shuffle(indices.begin(), indices.end(), rng);
    Size created = 0;
    for (size_t idx : indices)
    {
      if (created >= target_per_shift) break;
      const AASequence& pep = all_peptides[idx];
      if (pep.size() < 8) continue;
      int charge = 2 + (int)(rng() % 3);
      MSSpectrum spec;
      tsg.getSpectrum(spec, pep, 1, std::min(charge - 1, 2));
      spec.sortByPosition();
      if (spec.size() < 10) continue;
      spec.setMSLevel(2);
      spec.setRT(rt);
      rt += 0.1;
      double shifted_mz = pep.getMZ(charge) + shift / (double)charge;
      Precursor prec;
      prec.setMZ(shifted_mz);
      prec.setCharge(charge);
      spec.setPrecursors({prec});
      spec.setNativeID("spectrum=" + StringUtils::toStr(spectra.size()));
      spectra.addSpectrum(std::move(spec));
      created++;
    }
  }
  addDecoySpectra(spectra, fasta_db, 2, rt);
}

// A run with one ETD spectrum (c/z+1 ions) and one HCD spectrum, each tagged with its activation
// method as in mzML, for the ions:by_activation tests below. The HCD spectrum holds c/z+1 peaks
// besides its b/y peaks: scored with b/y ions only, as HCD spectra are, they stay unannotated.
static PeakMap build_etd_hcd_spectra_()
{
  PeakMap spectra;
  auto add_spectrum = [&spectra](const std::string& seq_str, bool etd)
  {
    TheoreticalSpectrumGenerator tsg;
    Param tsg_param = tsg.getParameters();
    tsg_param.setValue("add_b_ions", etd ? "false" : "true");
    tsg_param.setValue("add_y_ions", etd ? "false" : "true");
    tsg_param.setValue("add_c_ions", "true");
    tsg_param.setValue("add_zp1_ions", "true");
    tsg.setParameters(tsg_param);
    const AASequence seq = AASequence::fromString(seq_str);
    MSSpectrum spec;
    tsg.getSpectrum(spec, seq, 1, 1);
    spec.sortByPosition();
    spec.setMSLevel(2);
    spec.setRT(100.0 + spectra.size());
    Precursor prec;
    prec.setMZ(seq.getMZ(2));
    prec.setCharge(2);
    prec.setActivationMethods({etd ? Precursor::ActivationMethod::ETD : Precursor::ActivationMethod::HCD});
    spec.setPrecursors({prec});
    spec.setNativeID("spectrum=" + StringUtils::toStr(spectra.size()));
    spectra.addSpectrum(std::move(spec));
  };
  add_spectrum("VLGFHQR", true);
  add_spectrum("THQPSANLDIK", false);
  return spectra;
}

// HCD spectrum with the y ions of THQPSANLDIK and, by chance, the c and z+1 ions of NDSIQLHTAPK, a
// peptide of the same composition and hence the same precursor mass. Matched against c and z+1 ions
// as well, NDSIQLHTAPK explains more peaks than THQPSANLDIK; matched against b/y ions, it explains
// hardly any.
static MSSpectrum build_displacement_hcd_spectrum_()
{
  auto ions = [](const std::string& seq_str, bool y, bool c_zp1)
  {
    TheoreticalSpectrumGenerator tsg;
    Param tsg_param = tsg.getParameters();
    tsg_param.setValue("add_b_ions", "false");
    tsg_param.setValue("add_y_ions", y ? "true" : "false");
    tsg_param.setValue("add_c_ions", c_zp1 ? "true" : "false");
    tsg_param.setValue("add_zp1_ions", c_zp1 ? "true" : "false");
    tsg.setParameters(tsg_param);
    MSSpectrum ion_spectrum;
    tsg.getSpectrum(ion_spectrum, AASequence::fromString(seq_str), 1, 1);
    return ion_spectrum;
  };
  MSSpectrum spec = ions("THQPSANLDIK", true, false);
  for (const Peak1D& peak : ions("NDSIQLHTAPK", false, true)) spec.push_back(peak);
  spec.sortByPosition();
  spec.setMSLevel(2);
  spec.setRT(200.0);
  Precursor prec;
  prec.setMZ(AASequence::fromString("THQPSANLDIK").getMZ(2));
  prec.setCharge(2);
  prec.setActivationMethods({Precursor::ActivationMethod::HCD});
  spec.setPrecursors({prec});
  spec.setNativeID("spectrum=hcd");
  return spec;
}

static void configure_by_activation_params_(ProSEAlgorithm& algo, bool by_activation)
{
  Param p = algo.getParameters();
  p.setValue("precursor:mass_tolerance_lower", 10.0);
  p.setValue("precursor:mass_tolerance_upper", 10.0);
  p.setValue("precursor:mass_tolerance_unit", "ppm");
  p.setValue("fragment:mass_tolerance", 20.0);
  p.setValue("fragment:mass_tolerance_unit", "ppm");
  p.setValue("modifications:fixed", vector<string>{});
  p.setValue("modifications:variable", vector<string>{});
  p.setValue("decoys", "ignore");
  p.setValue("peptide:min_size", 7);
  p.setValue("peptide:max_size", 40);
  p.setValue("peptide:missed_cleavages", 1);
  p.setValue("ions:by_activation", by_activation ? "true" : "false");
  algo.setParameters(p);
}

// top hit per spectrum, keyed by native ID
static std::map<std::string, PeptideHit> top_hits_by_spectrum_(PeptideIdentificationList& pep_ids)
{
  std::map<std::string, PeptideHit> top_hits;
  for (PeptideIdentification& pid : pep_ids)
  {
    if (pid.getHits().empty()) continue;
    pid.sort();
    top_hits[pid.getSpectrumReference()] = pid.getHits()[0];
  }
  return top_hits;
}

static Size count_annotations_(const PeptideHit& hit, const std::string& prefix)
{
  Size n = 0;
  for (const auto& pa : hit.getPeakAnnotations())
  {
    if (StringUtils::hasPrefix(pa.annotation, prefix)) ++n;
  }
  return n;
}

// ---------------------------------------------------------------------------
// annotate:self_trained_ion_priors
// ---------------------------------------------------------------------------
static const std::vector<std::string> ion_prior_features_ = {
  Constants::UserParam::ION_PRIOR_LLR, Constants::UserParam::ION_PRIOR_EXPLAINED, Constants::UserParam::ION_PRIOR_TOPK_OBSERVED};

// The synthetic protein-FDR problem (targets, generated decoys, decoy spectra) with ion priors on
// and no PSM filtering, so every scored hit is reported.
static void configure_ion_prior_params_(ProSEAlgorithm& algo, Size min_psms, double train_fdr, const std::string& decoys = "generate")
{
  Param p = algo.getParameters();
  p.setValue("precursor:mass_tolerance_lower", 500.0);
  p.setValue("precursor:mass_tolerance_upper", 500.0);
  p.setValue("precursor:mass_tolerance_unit", "Da");
  p.setValue("fragment:mass_tolerance", 20.0);
  p.setValue("fragment:mass_tolerance_unit", "ppm");
  p.setValue("modifications:fixed", std::vector<std::string>{"Carbamidomethyl (C)"});
  p.setValue("decoys", decoys);
  p.setValue("FDR:PSM", 0.0);
  p.setValue("FDR:protein", 0.0);
  p.setValue("report:top_hits", 3);
  p.setValue("annotate:self_trained_ion_priors", "true");
  p.setValue("annotate:ion_prior_min_psms", static_cast<Int>(min_psms));
  p.setValue("annotate:ion_prior_train_fdr", train_fdr);
  p.setValue("annotate:ion_prior_features", ion_prior_features_);
  p.setValue("rescore", "false"); // the native scores of every hit (Percolator keeps the best hit and replaces them)
  algo.setParameters(p);
}

// Hits and violations: a hit violates when a feature is missing, not finite, out of [0, 1] for the
// fractions, or (with expect_zero) not 0.
static std::pair<Size, Size> check_ion_prior_annotations_(const PeptideIdentificationList& pep_ids, bool expect_zero)
{
  Size hits = 0, violations = 0;
  for (const PeptideIdentification& pid : pep_ids)
  {
    for (const PeptideHit& hit : pid.getHits())
    {
      ++hits;
      bool complete = true;
      for (const std::string& feature : ion_prior_features_) complete = complete && hit.metaValueExists(feature);
      if (! complete)
      {
        ++violations;
        continue;
      }
      const double llr = hit.getMetaValue(Constants::UserParam::ION_PRIOR_LLR);
      const double explained = hit.getMetaValue(Constants::UserParam::ION_PRIOR_EXPLAINED);
      const double topk = hit.getMetaValue(Constants::UserParam::ION_PRIOR_TOPK_OBSERVED);
      bool valid = std::isfinite(llr) && explained >= 0.0 && explained <= 1.0 && topk >= 0.0 && topk <= 1.0;
      if (expect_zero) valid = valid && llr == 0.0 && explained == 0.0 && topk == 0.0;
      if (! valid) ++violations;
    }
  }
  return {hits, violations};
}

static std::string extra_features_(const ProteinIdentification& protein_id)
{
  const auto& sp = protein_id.getSearchParameters();
  return sp.metaValueExists("extra_features") ? sp.getMetaValue("extra_features").toString() : std::string();
}

static bool lists_feature_(const ProteinIdentification& protein_id, const std::string& feature)
{
  const StringList features = ListUtils::create<std::string>(extra_features_(protein_id));
  return std::find(features.begin(), features.end(), feature) != features.end();
}

// One line per hit: spectrum, sequence, charge, native score and the three ion-prior features (17 digits)
static std::vector<std::string> ion_prior_rows_(const PeptideIdentificationList& pep_ids)
{
  std::vector<std::string> rows;
  for (const PeptideIdentification& pid : pep_ids)
  {
    for (const PeptideHit& hit : pid.getHits())
    {
      std::ostringstream row;
      row << std::setprecision(17) << pid.getSpectrumReference() << ' ' << hit.getSequence().toString() << ' ' << hit.getCharge()
          << ' ' << hit.getScore();
      for (const std::string& feature : ion_prior_features_)
      {
        row << ' ' << (hit.metaValueExists(feature) ? static_cast<double>(hit.getMetaValue(feature)) : std::nan(""));
      }
      rows.push_back(row.str());
    }
  }
  return rows;
}

// Protein mapping tests: a fragment index of c.db and a hit for each of its peptides without ambiguous residues
// (three per identification), with the parameters PeptideIndexing runs with
struct MappingCase
{
  vector<FASTAFile::FASTAEntry> db;
  FragmentIndex index;
  vector<UInt32> candidates;
  vector<ProteinIdentification> proteins;
  PeptideIdentificationList peptides;
  Param indexer_parameters;
};

static void prepareMappingCase(MappingCase& c, const string& enzyme, const string& clip, const string& deduplicate,
                               const vector<string>& fixed, const vector<string>& variable, Int aaa_max, Size min_size = 5)
{
  Param p = c.index.getParameters();
  p.setValue("decoys", "false");
  p.setValue("enzyme", enzyme);
  p.setValue("peptide:min_size", static_cast<int>(min_size));
  p.setValue("peptide:missed_cleavages", 2);
  p.setValue("peptide:clip_nterm_methionine", clip);
  p.setValue("peptide:deduplicate", deduplicate);
  p.setValue("modifications:fixed", fixed);
  p.setValue("modifications:variable", variable);
  p.setValue("modifications:variable_max_per_peptide", 1);
  c.index.setParameters(p);
  c.index.build(c.db);
  c.candidates.clear();
  c.peptides.clear();
  c.proteins.assign(1, ProteinIdentification());
  c.proteins[0].setIdentifier("run");
  c.proteins[0].setSearchEngine("ProSE");
  vector<PeptideHit> hits;
  for (UInt32 i = 0; i < c.index.getPeptides().size(); ++i)
  {
    const FragmentIndex::Peptide& peptide = c.index.getPeptides()[i];
    const string residues = c.db[peptide.protein_idx].sequence.substr(peptide.sequence_.first, peptide.sequence_.second);
    if (residues.find_first_of("BJZX") != string::npos) continue;
    c.candidates.push_back(i);
    PeptideHit hit;
    hit.setSequence(c.index.reconstructModifiedSequence(peptide, c.db));
    hit.setScore(static_cast<double>(i));
    hits.push_back(hit);
    if (hits.size() == 3)
    {
      c.peptides.push_back(PeptideIdentification());
      c.peptides.back().setIdentifier("run");
      c.peptides.back().setHits(hits);
      hits.clear();
    }
  }
  PeptideIndexing indexer;
  Param pi = indexer.getParameters();
  pi.setValue("decoy_string", "DECOY_");
  pi.setValue("decoy_string_position", "prefix");
  pi.setValue("enzyme:name", enzyme);
  pi.setValue("enzyme:specificity", "full");
  pi.setValue("missing_decoy_action", "silent");
  pi.setValue("aaa_max", aaa_max);
  c.indexer_parameters = pi;
}

// The sequences that the protein mapping looks up for the spans of @p protein over ambiguous residues, by brute force:
// every span of one of the @p lengths with 1 to @p aaa_max ambiguous residues, once per combination of the residues
// they stand for (B, J, Z: 2; X: the 22 letters other than B, J, Z, X)
static Size ambiguousSpanLookups(const string& protein, const std::set<Size>& lengths, Size aaa_max)
{
  const auto stands_for = [](char c) -> Size { return (c == 'B' || c == 'J' || c == 'Z') ? 2 : (c == 'X' ? 22 : 1); };
  Size total = 0;
  for (const Size length : lengths)
  {
    for (Size start = 0; start + length <= protein.size(); ++start)
    {
      Size ambiguous = 0, combinations = 1;
      for (Size i = start; i < start + length; ++i)
      {
        if (stands_for(protein[i]) == 1) continue;
        ++ambiguous;
        combinations *= stands_for(protein[i]);
      }
      if (ambiguous >= 1 && ambiguous <= aaa_max) total += combinations;
    }
  }
  return total;
}


// Adopt the floating point meta values of 'reference' that differ by less than 1e-6, i.e. ignore rounding errors.
static void adopt_similar_meta_values_(MetaInfoInterface& target, const MetaInfoInterface& reference)
{
  std::vector<UInt> keys;
  reference.getKeys(keys);
  for (const UInt key : keys)
  {
    const DataValue& expected = reference.getMetaValue(key);
    const DataValue& value = target.getMetaValue(key);
    if (expected.valueType() == DataValue::DOUBLE_VALUE && value.valueType() == DataValue::DOUBLE_VALUE
        && expected.getUnitType() == value.getUnitType() && expected.getUnit() == value.getUnit()
        && fabs(static_cast<double>(expected) - static_cast<double>(value)) < 1e-6)
    {
      target.setMetaValue(key, expected);
    }
  }
}

// Equality of hits, except for rounding errors of meta values
static bool similar_(std::vector<PeptideHit> hits, const std::vector<PeptideHit>& reference)
{
  for (Size i = 0; i < std::min(hits.size(), reference.size()); ++i)
  {
    adopt_similar_meta_values_(hits[i], reference[i]);
  }
  return hits == reference;
}

static bool similar_(PeptideIdentificationList ids, const PeptideIdentificationList& reference)
{
  for (Size i = 0; i < std::min(ids.size(), reference.size()); ++i)
  {
    adopt_similar_meta_values_(ids[i], reference[i]);
    for (Size j = 0; j < std::min(ids[i].getHits().size(), reference[i].getHits().size()); ++j)
    {
      adopt_similar_meta_values_(ids[i].getHits()[j], reference[i].getHits()[j]);
    }
  }
  return ids == reference;
}

START_TEST(ProSEAlgorithm, "$Id$")

#if FAULT_INJECTION_TESTS
// child process of the allocation-failure section below
if (std::getenv("OPENMS_PROSE_TEST_ALLOC_FAULT_CHILD") != nullptr)
{
  const int child_rc = preprocessAllocFaultChild();
  std::fflush(nullptr);
  std::_Exit(child_rc);
}
#endif

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

ProSEAlgorithm* ptr = nullptr;
ProSEAlgorithm* null_ptr = nullptr;

START_SECTION(ProSEAlgorithm())
{
  ptr = new ProSEAlgorithm();
  TEST_NOT_EQUAL(ptr, null_ptr)
}
END_SECTION

START_SECTION(~ProSEAlgorithm())
{
  delete ptr;
}
END_SECTION

START_SECTION(([EXTRA] default mass tolerances))
{
  ProSEAlgorithm algo;
  Param p = algo.getParameters();
  TEST_REAL_SIMILAR((double)p.getValue("precursor:mass_tolerance_lower"), 10.0)
  TEST_REAL_SIMILAR((double)p.getValue("precursor:mass_tolerance_upper"), 10.0)
  TEST_STRING_EQUAL(p.getValue("precursor:mass_tolerance_unit").toString(), "ppm")
  TEST_REAL_SIMILAR((double)p.getValue("fragment:mass_tolerance"), 20.0)
  TEST_STRING_EQUAL(p.getValue("fragment:mass_tolerance_unit").toString(), "ppm")
}
END_SECTION

START_SECTION(([EXTRA] PercolatorTraining defaults: CalcMass off, as the tool default of rescoring:calc_mass_feature))
{
  const ProSEAlgorithm::PercolatorTraining training;
  TEST_EQUAL(training.calc_mass_feature, false)
  ProSEAlgorithm algo;
  TEST_EQUAL(algo.getParameters().getValue("rescoring:calc_mass_feature").toBool(), false)
}
END_SECTION

START_SECTION(([EXTRA] resolveDecoyStrategy_ / buildDecoyAugmentedDB_: auto/generate/ignore))
{
  // Target+decoy database (50% decoys, conventional DECOY_ prefix).
  const std::vector<FASTAFile::FASTAEntry> td_db = {
    FASTAFile::FASTAEntry("sp|P1|A", "", "PEPTIDEKAAR"),
    FASTAFile::FASTAEntry("sp|P2|B", "", "SAMPLERPEPTIDEK"),
    FASTAFile::FASTAEntry("DECOY_sp|P1|A", "", "RAAKEDITPEP"),
    FASTAFile::FASTAEntry("DECOY_sp|P2|B", "", "KEDITPEPRELPMAS") };
  // Target-only database.
  const std::vector<FASTAFile::FASTAEntry> t_db = {
    FASTAFile::FASTAEntry("sp|P1|A", "", "PEPTIDEKAAR"),
    FASTAFile::FASTAEntry("sp|P2|B", "", "SAMPLERPEPTIDEK") };

  auto count_prefix = [](const std::vector<FASTAFile::FASTAEntry>& db, const std::string& pre)
  {
    Size n = 0;
    for (const auto& e : db) if (e.identifier.rfind(pre, 0) == 0) ++n;
    return n;
  };

  // --- auto: reuse existing decoys (detected), do not generate -------------
  {
    ProSEAlgorithm_test algo;
    Param p = algo.getParameters();
    p.setValue("decoys", "auto");
    algo.setParameters(p);
    ProSEAlgorithm_test::DecoyStrategy_ s = algo.resolveDecoyStrategy_(td_db);
    TEST_EQUAL(s.generate, false)
    TEST_EQUAL(s.strip_existing, false)
    TEST_EQUAL(s.have_decoys, true)
    TEST_STRING_EQUAL(s.decoy_string, "DECOY_")
    TEST_EQUAL(s.is_prefix, true)
    // DB is searched unchanged.
    std::vector<FASTAFile::FASTAEntry> built = algo.buildDecoyAugmentedDB_(td_db, s);
    TEST_EQUAL(built.size(), 4)
    TEST_EQUAL(count_prefix(built, "DECOY_"), 2)
  }

  // --- auto: no decoys present -> generate them ---------------------------
  {
    ProSEAlgorithm_test algo;
    Param p = algo.getParameters();
    p.setValue("decoys", "auto");
    algo.setParameters(p);
    ProSEAlgorithm_test::DecoyStrategy_ s = algo.resolveDecoyStrategy_(t_db);
    TEST_EQUAL(s.generate, true)
    TEST_EQUAL(s.strip_existing, false)
    TEST_EQUAL(s.have_decoys, true)
    TEST_STRING_EQUAL(s.decoy_string, "DECOY_")
    std::vector<FASTAFile::FASTAEntry> built = algo.buildDecoyAugmentedDB_(t_db, s);
    TEST_EQUAL(built.size(), 4)             // 2 targets + 2 generated decoys
    TEST_EQUAL(count_prefix(built, "DECOY_"), 2)
  }

  // --- ignore: strip existing decoys, search targets only -----------------
  {
    ProSEAlgorithm_test algo;
    Param p = algo.getParameters();
    p.setValue("decoys", "ignore");
    algo.setParameters(p);
    ProSEAlgorithm_test::DecoyStrategy_ s = algo.resolveDecoyStrategy_(td_db);
    TEST_EQUAL(s.generate, false)
    TEST_EQUAL(s.strip_existing, true)
    TEST_EQUAL(s.have_decoys, false)
    std::vector<FASTAFile::FASTAEntry> built = algo.buildDecoyAugmentedDB_(td_db, s);
    TEST_EQUAL(built.size(), 2)             // decoys removed
    TEST_EQUAL(count_prefix(built, "DECOY_"), 0)
  }

  // --- generate: strip pre-existing decoys, then regenerate from targets ---
  {
    ProSEAlgorithm_test algo;
    Param p = algo.getParameters();
    p.setValue("decoys", "generate");
    algo.setParameters(p);
    ProSEAlgorithm_test::DecoyStrategy_ s = algo.resolveDecoyStrategy_(td_db);
    TEST_EQUAL(s.generate, true)
    TEST_EQUAL(s.strip_existing, true)
    TEST_EQUAL(s.have_decoys, true)
    std::vector<FASTAFile::FASTAEntry> built = algo.buildDecoyAugmentedDB_(td_db, s);
    TEST_EQUAL(built.size(), 4)             // 2 targets + 2 freshly generated
    TEST_EQUAL(count_prefix(built, "DECOY_"), 2)
  }

  // --- custom marker outside the common vocabulary: literal fall-back -----
  {
    ProSEAlgorithm_test algo;
    Param p = algo.getParameters();
    p.setValue("decoys", "auto");
    p.setValue("decoy_prefix", "BOGUS_");
    algo.setParameters(p);
    const std::vector<FASTAFile::FASTAEntry> custom_db = {
      FASTAFile::FASTAEntry("sp|P1|A", "", "PEPTIDEKAAR"),
      FASTAFile::FASTAEntry("BOGUS_sp|P1|A", "", "RAAKEDITPEP") };
    ProSEAlgorithm_test::DecoyStrategy_ s = algo.resolveDecoyStrategy_(custom_db);
    TEST_EQUAL(s.generate, false)           // existing decoys recognised via fall-back
    TEST_EQUAL(s.have_decoys, true)
    TEST_STRING_EQUAL(s.decoy_string, "BOGUS_")
    TEST_EQUAL(s.is_prefix, true)
  }

  // --- auto: reuse decoys detected by a SUFFIX marker (prefix/suffix aware) -----
  // Headline #9634 feature: decoys can be marked as a suffix (e.g. from DecoyDatabase
  // with -decoy_string_position suffix). DecoyHelper detects it; ProSE must reuse them
  // (not double-generate) and thread is_prefix=false through the whole FDR chain.
  {
    ProSEAlgorithm_test algo;
    Param p = algo.getParameters();
    p.setValue("decoys", "auto");
    algo.setParameters(p);
    const std::vector<FASTAFile::FASTAEntry> suffix_db = {
      FASTAFile::FASTAEntry("sp|P1|A", "", "PEPTIDEKAAR"),
      FASTAFile::FASTAEntry("sp|P2|B", "", "SAMPLERPEPTIDEK"),
      FASTAFile::FASTAEntry("sp|P1|A_decoy", "", "RAAKEDITPEP"),
      FASTAFile::FASTAEntry("sp|P2|B_decoy", "", "KEDITPEPRELPMAS") };
    ProSEAlgorithm_test::DecoyStrategy_ s = algo.resolveDecoyStrategy_(suffix_db);
    TEST_EQUAL(s.generate, false)           // reuse existing, do not generate
    TEST_EQUAL(s.strip_existing, false)
    TEST_EQUAL(s.have_decoys, true)
    TEST_EQUAL(s.is_prefix, false)          // detected as a SUFFIX marker
    // searched unchanged (no double-generation -> no *_decoy_decoy entries).
    std::vector<FASTAFile::FASTAEntry> built = algo.buildDecoyAugmentedDB_(suffix_db, s);
    TEST_EQUAL(built.size(), 4)
  }

  // --- stop codons: trailing ones are removed, an entry of stop codons only is dropped ---
  // The emptied entry used to reach DecoyGenerator::reversePeptides(), which crashes on a
  // protein without residues.
  {
    ProSEAlgorithm_test algo;
    Param p = algo.getParameters();
    p.setValue("decoys", "generate");
    algo.setParameters(p);
    const std::vector<FASTAFile::FASTAEntry> stop_db = {
      FASTAFile::FASTAEntry("sp|P1|A", "", "PEPTIDEKAAR*"),
      FASTAFile::FASTAEntry("sp|P2|B", "", "**") };
    ProSEAlgorithm_test::DecoyStrategy_ s = algo.resolveDecoyStrategy_(stop_db);
    std::vector<FASTAFile::FASTAEntry> built = algo.buildDecoyAugmentedDB_(stop_db, s);
    TEST_EQUAL(built.size(), 2)             // P1 and its decoy
    for (const auto& e : built)
    {
      TEST_EQUAL(e.sequence.size(), 11)
      TEST_EQUAL(e.identifier.find("P2"), std::string::npos)
    }
  }

  // --- auto: supplied decoys far from one per target are refused ---
  // A few DECOY_ entries (found literally: too few for DecoyHelper's 40 % rule) among many targets would make every
  // q-value far too low; far more decoys than targets far too high. 'generate' replaces them.
  {
    std::vector<FASTAFile::FASTAEntry> few_decoys;
    for (int i = 0; i < 9; ++i) { few_decoys.emplace_back("sp|P" + std::to_string(i) + "|A", "", "PEPTIDEKAAR"); }
    few_decoys.emplace_back("DECOY_sp|P0|A", "", "RAAKEDITPEP");
    std::vector<FASTAFile::FASTAEntry> many_decoys = {FASTAFile::FASTAEntry("sp|P1|A", "", "PEPTIDEKAAR")};
    for (int i = 0; i < 3; ++i) { many_decoys.emplace_back("DECOY_sp|P1|A" + std::to_string(i), "", "RAAKEDITPEP"); }
    ProSEAlgorithm_test algo;
    Param p = algo.getParameters();
    p.setValue("decoys", "auto");
    algo.setParameters(p);
    TEST_EXCEPTION(Exception::InvalidParameter, algo.resolveDecoyStrategy_(few_decoys))
    TEST_EXCEPTION(Exception::InvalidParameter, algo.resolveDecoyStrategy_(many_decoys))
    // at the bounds (1 of 2, 2 of 1) they are reused
    TEST_EQUAL(algo.resolveDecoyStrategy_({few_decoys[0], few_decoys[1], few_decoys[9]}).generate, false)
    TEST_EQUAL(algo.resolveDecoyStrategy_({many_decoys[0], many_decoys[1], many_decoys[2]}).generate, false)
    p.setValue("decoys", "generate");
    algo.setParameters(p);
    ProSEAlgorithm_test::DecoyStrategy_ s = algo.resolveDecoyStrategy_(few_decoys);
    TEST_EQUAL(s.strip_existing, true)
    TEST_EQUAL(algo.buildDecoyAugmentedDB_(few_decoys, s).size(), 18) // 9 targets, 9 generated decoys
  }

  // --- auto: '_rev' / '_REV' suffix decoys (e.g. of the battle test's databases) are recognised ---
  for (const std::string suffix : {"_rev", "_REV"})
  {
    ProSEAlgorithm_test algo;
    Param p = algo.getParameters();
    p.setValue("decoys", "auto");
    algo.setParameters(p);
    const std::vector<FASTAFile::FASTAEntry> rev_db = {
      FASTAFile::FASTAEntry("VIMSS1", "", "PEPTIDEKAAR"),
      FASTAFile::FASTAEntry("VIMSS2", "", "SAMPLERPEPTIDEK"),
      FASTAFile::FASTAEntry("VIMSS1" + suffix, "", "RAAKEDITPEP"),
      FASTAFile::FASTAEntry("VIMSS2" + suffix, "", "KEDITPEPRELPMAS") };
    ProSEAlgorithm_test::DecoyStrategy_ s = algo.resolveDecoyStrategy_(rev_db);
    TEST_EQUAL(s.generate, false)
    TEST_EQUAL(s.have_decoys, true)
    TEST_STRING_EQUAL(s.decoy_string, suffix)
    TEST_EQUAL(s.is_prefix, false)
  }

  // --- auto, generate: decoys under a name ProSE does not know are refused, not searched as targets ---
  // They would be reported as identifications, and the decoys generated from them would repeat target peptides.
  {
    const std::vector<FASTAFile::FASTAEntry> unknown_db = {
      FASTAFile::FASTAEntry("sp|P1|A", "", "PEPTIDEKAAR"),
      FASTAFile::FASTAEntry("sp|P2|B", "", "SAMPLERPEPTIDEK"),
      FASTAFile::FASTAEntry("zz1", "", "RAAKEDITPEP"),
      FASTAFile::FASTAEntry("zz2", "", "KEDITPEPRELPMAS") };
    for (const std::string mode : {"auto", "generate"})
    {
      ProSEAlgorithm_test algo;
      Param p = algo.getParameters();
      p.setValue("decoys", mode);
      algo.setParameters(p);
      TEST_EXCEPTION(Exception::InvalidParameter, algo.resolveDecoyStrategy_(unknown_db))
      // the stop codon at the end of the targets does not hide them
      std::vector<FASTAFile::FASTAEntry> stop_db = unknown_db;
      stop_db[0].sequence += "*";
      stop_db[1].sequence += "*";
      TEST_EXCEPTION(Exception::InvalidParameter, algo.resolveDecoyStrategy_(stop_db))
      // nor do lowercase residues, which are searched as uppercase ones
      std::vector<FASTAFile::FASTAEntry> lowercase_db = unknown_db;
      lowercase_db[2].sequence = "raakeditpep";
      lowercase_db[3].sequence = "keditpeprelpmas";
      TEST_EXCEPTION(Exception::InvalidParameter, algo.resolveDecoyStrategy_(lowercase_db))
      // named by the user, they are known
      p.setValue("decoy_prefix", "zz");
      algo.setParameters(p);
      TEST_EQUAL(algo.resolveDecoyStrategy_(unknown_db).have_decoys, true)
      TEST_EQUAL(algo.resolveDecoyStrategy_(unknown_db).generate, mode == "generate")
    }
    // the message names repeated target peptides only where the generated decoys repeat them: decoys made with 'reverse',
    // also as the fallback of 'keep_termini' in a semi-specific search
    for (const auto& [method, specificity, repeats] : std::vector<std::tuple<std::string, std::string, bool>> {
           {"reverse", "full", true}, {"keep_termini", "full", false}, {"keep_termini", "semi", true}})
    {
      ProSEAlgorithm_test algo;
      Param p = algo.getParameters();
      p.setValue("decoy_method", method);
      p.setValue("peptide:enzyme_specificity", specificity);
      algo.setParameters(p);
      std::string message;
      try { algo.resolveDecoyStrategy_(unknown_db); }
      catch (const Exception::InvalidParameter& e) { message = e.what(); }
      TEST_EQUAL(StringUtils::hasSubstring(message, "reported as targets"), true)
      TEST_EQUAL(StringUtils::hasSubstring(message, "would repeat target peptides"), repeats)
    }
    // no decoys are used or made: nothing to refuse
    ProSEAlgorithm_test algo;
    Param p = algo.getParameters();
    p.setValue("decoys", "ignore");
    algo.setParameters(p);
    TEST_EQUAL(algo.resolveDecoyStrategy_(unknown_db).have_decoys, false)
  }

  // --- auto: palindromes, a few reversed pairs and short ones that meet their reverse by chance are no decoys ---
  {
    std::vector<FASTAFile::FASTAEntry> targets = {
      FASTAFile::FASTAEntry("sp|P1|A", "", "PEPTIDEKAAR"),
      FASTAFile::FASTAEntry("sp|P2|B", "", "RAAKEDITPEP"),
      FASTAFile::FASTAEntry("sp|P3|C", "", "SAMPLERPEPTIDEK"),
      FASTAFile::FASTAEntry("sp|P4|D", "", "KEDITPEPR"),
      FASTAFile::FASTAEntry("sp|P5|E", "", "MKAKM"), // reads the same both ways
      FASTAFile::FASTAEntry("sp|P6|F", "", "ACDEFGHIK") };
    ProSEAlgorithm_test algo;
    TEST_EQUAL(algo.resolveDecoyStrategy_(targets).generate, true) // 2 of 6
    // repeated entries of an in-memory database are searched once, and counted once
    targets.push_back(targets[0]);
    targets.push_back(targets[0]);
    TEST_EQUAL(algo.resolveDecoyStrategy_(targets).generate, true) // 2 of 6, not 4 of 8
    // (nor do the repeats raise the length from which on sequences count)
    std::vector<FASTAFile::FASTAEntry> repeats(19, FASTAFile::FASTAEntry("sp|P1|A", "", "AC"));
    repeats.emplace_back("zz1", "", "CA");
    TEST_EXCEPTION(Exception::InvalidParameter, algo.resolveDecoyStrategy_(repeats))
    targets = {FASTAFile::FASTAEntry("sp|P1|A", "", "PEPTIDEKAAR")};
    for (const std::string& pair : {"EI", "GT", "AV", "LK", "MN", "DS", "FW", "HY", "PQ", "CR", "AE"})
    {
      targets.emplace_back("sp|" + pair, "", pair);
      targets.emplace_back("sp|r" + pair, "", std::string(pair.rbegin(), pair.rend()));
    }
    TEST_EQUAL(algo.resolveDecoyStrategy_(targets).generate, true) // 22 of 23, but of two residues
  }
}
END_SECTION

START_SECTION((static Size removeDuplicateProteins(std::vector<FASTAFile::FASTAEntry>& db, const std::string& source)))
{
  // A database concatenated with itself (or contaminants added twice): every protein once, in file order.
  std::vector<FASTAFile::FASTAEntry> db = {
    FASTAFile::FASTAEntry("sp|P1|A", "first", "PEPTIDEKAAR"),
    FASTAFile::FASTAEntry("sp|P2|B", "", "SAMPLERPEPTIDEK"),
    FASTAFile::FASTAEntry("sp|P1|A", "second", "PEPTIDEKAAR"),
    FASTAFile::FASTAEntry("CON_P3", "", "KEDITPEPR"),
    FASTAFile::FASTAEntry("sp|P2|B", "", "SAMPLERPEPTIDEK"),
    FASTAFile::FASTAEntry("CON_P3", "", "KEDITPEPR") };
  TEST_EQUAL(ProSEAlgorithm::removeDuplicateProteins(db, "test.fasta"), 3)
  ABORT_IF(db.size() != 3)
  TEST_STRING_EQUAL(db[0].identifier, "sp|P1|A")
  TEST_STRING_EQUAL(db[0].description, "first")
  TEST_STRING_EQUAL(db[1].identifier, "sp|P2|B")
  TEST_STRING_EQUAL(db[2].identifier, "CON_P3")
  TEST_EQUAL(ProSEAlgorithm::removeDuplicateProteins(db, "test.fasta"), 0)
  TEST_EQUAL(db.size(), 3)

  // One accession with two sequences: refused, with the accession and the file in the message.
  db.emplace_back("sp|P2|B", "", "SAMPLERPEPTIDEKK");
  const std::vector<FASTAFile::FASTAEntry> before = db;
  bool named = false;
  try
  {
    ProSEAlgorithm::removeDuplicateProteins(db, "test.fasta");
  }
  catch (const Exception::ParseError& e)
  {
    const std::string what = e.what();
    named = what.find("'sp|P2|B'") != std::string::npos && what.find("test.fasta") != std::string::npos;
  }
  TEST_TRUE(named)
  TEST_TRUE(db == before)

  // The searches remove the repeats of an in-memory database too: the pg view of the QPX output refuses repeated
  // accessions.
  std::vector<FASTAFile::FASTAEntry> twice = {FASTAFile::FASTAEntry("sp|P1|A", "", "PEPTIDEKAAR"),
                                              FASTAFile::FASTAEntry("sp|P1|A", "", "PEPTIDEKAAR")};
  ProSEAlgorithm_test algo;
  ProSEAlgorithm_test::DecoyStrategy_ s = algo.resolveDecoyStrategy_(twice);
  TEST_EQUAL(algo.buildDecoyAugmentedDB_(twice, s).size(), 2) // the target and its generated decoy
}
END_SECTION

START_SECTION(([EXTRA] Synthetic modification discovery - open search))
{
  // =========================================================================
  // Strategy: Generate fragments from unmodified+Carbamidomethyl sequences
  //   (ensuring perfect fragment matching), but shift precursor m/z by the
  //   modification mass (creating the delta mass for open search discovery).
  //   This mimics real open search data where fragment ions match the
  //   unmodified backbone and the precursor reveals the mass shift.
  // =========================================================================

  // Modifications to test: {name, mass_shift_Da}
  struct ModDef
  {
    string name;
    double mass;
  };

  vector<ModDef> test_mods = {
    {"Oxidation (M)",            15.9949},
    {"Phospho (S)",              79.9663},
    {"Phospho (T)",              79.9663},
    {"Acetyl (K)",               42.0106},
    {"Deamidated (N)",            0.9840},
    {"Methyl (R)",               14.0157},
    {"Dimethyl (K)",             28.0314},
    {"Carbamyl (K)",             43.0058},
    {"Dioxidation (M)",          31.9898},
    {"HexNAc (S)",              203.0794},
    {"Acetyl (Protein N-term)",  42.0106},
    {"Formyl (Protein N-term)",  27.9949},
    {"Unknown (artificial)",    123.4560},  // artificial mass not matching any known modification
  };

  // =========================================================================
  // Create synthetic protein database
  // =========================================================================
  vector<FASTAFile::FASTAEntry> fasta_db = {
    {"P01", "Protein01",
     "MSDEREKVLGFHQRMPNASTICYWDLKEGFVRTHQPSANLDIKCMYKWTE"
     "RHASGDFLKPIVEQNCTMYRGWSADELKHPFNQGTICMSYREWDAVLKPH"
     "GITNSEYRQWDLKAPMFHCVSITGNREYWDKLMPAHFQCSTVINEYRWDLK"
     "APMHSCFTGQNVIREYWDKLMSPAHCFQNTSGIVREYWDKLHMPASCFQGN"},
    {"P02", "Protein02",
     "MKAILNHVGSTFREDWQCPYLKMISGDTFNHRVAWQECPLKYMTGISNHFR"
     "DVEWAQCPLKTMIYGSNHFRDVEWAQCPKLIMTGSYNHFRDVEWAQCKPLIM"
     "TGSYHFNRDVEWAQCPKLITMGSYHFNRDVEWAQCPKLITMGSYHNFRDVEW"
     "AQCPKLITMGSYHFNRDVEWAQCPKLITMGSYHFNRDVEWAQCPKLITMGSY"},
    {"P03", "Protein03",
     "MGHYIKLTPNRESWDVAFQCKMHGYILKTPNRESWDVAFQCKMHGLIYTKP"
     "NRESWDVAFQCKHMGIYLTKPNRESWDVAFQCKMHGIYLKTNPRESWDVAFQ"
     "CKMHGYLIKTPNRESWDVAFQCKMHGIYLTKPNRESWDVAFQCKMHGIYLTK"
     "PNRESWDVAFQCKMHGIYLTKPNRESWDVAFQCKMHGIYLTKPNRESWDVAF"},
    {"P04", "Protein04",
     "MSVDNKTHFRGECAWYPILQMSDKTNHFRGEVAWCYQPILKMSDETKNHFRG"
     "VAWCEQYPILKMSDTKENHFRGVAWCEYQPILKMSDETKHNFRGVACWEYQPI"
     "LKMSDETKNHFRGVAWCEYQPILKMSDETKNHFRGVAWCEYQPILKMSDETNK"
     "HFRGVAWCEYQPILKMSDETKNHFRGVAWCEYQPILKMSDETKNHFRGVAWCE"},
    {"P05", "Protein05",
     "MAKLFGYNRSTECWDIPHQVMKALYFGNRSTWECDIPHQVKMALGFYNRSTWE"
     "CDIPHQVKMALFGYNRSTEWCDIPHQVKMAFGLYNRSTWECDIPHQVKMALFY"
     "GNRSTEWCDIPHQVKMALFGYNRSTEWCDIPHQVKMALFGYNRSTEWCDIPHQ"
     "VKMALFGYNRSTEWCDIPHQVKMALFGYNRSTEWCDIPHQVKMALFGYNRSTE"},
    {"P06", "Protein06",
     "MTGYLSKFHERNDICWPAQVMTGLYSKHFERNDICWPAQVMTGLYSKFHRNDE"
     "ICWPAQVKMTGYLSKFHERNDICWPAQVKMTGLYSKHFERNDICWPAQVKMTG"
     "LYKSFHERNDICWPAQVKMTGLYSKHFERNDICWPAQVKMTGLYSKFHERNDIC"
     "WPAQVKMTGLYSKFHERNDICWPAQVKMTGLYSKFHERNDICWPAQVKMTGLY"},
    {"P07", "Protein07",
     "MDIKHWNRSYPLCTGEFAQVKMDIHKWNRSYPLCTGFAEQVKMDIKHWNRSYP"
     "LCTGFEAQVKMDIHKWNRSYPLCTGEFAQVKMDIKHWNRSYPLCTGFEAQVKM"
     "DIHKWNRSYPLCTGEFAQVKMDIHKWNRSYPLCTGFEAQVKMDIHKWNRSYPL"
     "CTGFEAQVKMDIHKWNRSYPLCTGFEAQVKMDIHKWNRSYPLCTGFEAQVKMD"},
    {"P08", "Protein08",
     "MEYKFADLHGSNTCRWQPIVKMEYFKADLHGSNTCRWQPVIKMEYFKADLHGS"
     "NTCRWQPIVKMEYFKADLHGSNTRWCQPIVKMEYFDKALGHSNTRWCQPIVKM"
     "EYFKADLGHSNTCRWQPIVKMEYFKADLHGSNTCRWQPIVKMEYFKADLHGSN"
     "TCRWQPIVKMEYFKADLHGSNTCRWQPIVKMEYFKADLHGSNTCRWQPIVKME"},
    {"P09", "Protein09",
     "MQHWVDESYRFTNGPILCKAMQHWVDESYRTFNGPILCKAMQHWVEDYSRTFNG"
     "PILCKAMQHWVEDYSRFTNGPILCKAMQHWVEDYSRFTNGPILCKAMQHWVEDY"
     "SRFTNGPILCKAMQHWVEDYSRFTNGPILCKAMQHWVEDYSRFTNGPILCKAMQ"
     "HWVEDYSRFTNGPILCKAMQHWVEDYSRFTNGPILCKAMQHWVEDYSRFTNGPI"},
    {"P10", "Protein10",
     "MTEFLNQGDKSYCRHWPIVAMTEFNLQGDKSYCRHWPIVAMTEFLNQGDKSYCR"
     "HWPIVAMTEFLNQGDKSYCHRRWPIVAMTEFLNQGDKSYCRHWPIVAMTEFLNQ"
     "GDKSYCRHWPIVAMTEFLNQGDKSYCRHWPIVAMTEFLNQGDKSYCRHWPIVAM"
     "TEFLNQGDKSYCRHWPIVAMTEFLNQGDKSYCRHWPIVAMTEFLNQGDKSYCR"},
  };

  // =========================================================================
  // Digest proteins
  // =========================================================================
  ProteaseDigestion digester;
  digester.setEnzyme("Trypsin");
  digester.setMissedCleavages(1);

  // Digest and apply Carbamidomethyl(C) - this is what the search engine will do
  ModifiedPeptideGenerator::MapToResidueType fixed_mods =
    ModifiedPeptideGenerator::getModifications({"Carbamidomethyl (C)"});

  vector<AASequence> all_peptides;
  for (const auto& entry : fasta_db)
  {
    AASequence protein = AASequence::fromString(entry.sequence);
    vector<AASequence> peptides;
    digester.digest(protein, peptides, 7, 40);
    for (auto& pep : peptides)
    {
      ModifiedPeptideGenerator::applyFixedModifications(fixed_mods, pep);
      all_peptides.push_back(std::move(pep));
    }
  }

  OPENMS_LOG_INFO << "[TEST] Total tryptic peptides (with Carbamidomethyl): " << all_peptides.size() << std::endl;
  TEST_TRUE(all_peptides.size() > 50)

  // =========================================================================
  // Generate spectra: unmodified fragments + shifted precursor
  // =========================================================================
  mt19937 rng(42);

  TheoreticalSpectrumGenerator tsg;
  Param tsg_param = tsg.getParameters();
  tsg_param.setValue("add_first_prefix_ion", "true");
  tsg_param.setValue("add_metainfo", "true");
  tsg.setParameters(tsg_param);

  PeakMap spectra;
  double rt = 100.0;
  Size total_spectra = 0;
  map<string, Size> mod_spectrum_count;

  const Size target_per_mod = 400;

  for (const auto& mod_def : test_mods)
  {
    // Shuffle peptides and take first target_per_mod
    vector<size_t> indices(all_peptides.size());
    iota(indices.begin(), indices.end(), 0);
    shuffle(indices.begin(), indices.end(), rng);

    Size created = 0;
    for (size_t idx : indices)
    {
      if (created >= target_per_mod) break;
      const AASequence& pep = all_peptides[idx];
      if (pep.size() < 8) continue; // need enough fragments

      int charge = 2 + (int)(rng() % 3); // charge 2-4

      // Generate theoretical spectrum from the unmodified+Carbamidomethyl peptide
      MSSpectrum spec;
      tsg.getSpectrum(spec, pep, 1, min(charge - 1, 2));
      spec.sortByPosition();
      if (spec.size() < 10) continue; // need enough fragment peaks

      spec.setMSLevel(2);
      spec.setRT(rt);
      rt += 0.1;

      // Set precursor: true m/z of unmodified peptide + modification mass shift
      double unmod_mz = pep.getMZ(charge);
      double shifted_mz = unmod_mz + mod_def.mass / (double)charge;

      Precursor prec;
      prec.setMZ(shifted_mz);
      prec.setCharge(charge);
      spec.setPrecursors({prec});
      spec.setNativeID("spectrum=" + StringUtils::toStr(spectra.size()));

      spectra.addSpectrum(std::move(spec));
      created++;
      total_spectra++;
    }

    mod_spectrum_count[mod_def.name] = created;
    OPENMS_LOG_INFO << "[TEST] " << mod_def.name << ": " << created << " spectra" << std::endl;
  }

  OPENMS_LOG_INFO << "[TEST] Total spectra: " << total_spectra << std::endl;
  TEST_TRUE(total_spectra > 2000)

  // =========================================================================
  // Configure and run open search
  // =========================================================================
  ProSEAlgorithm algo;
  Param p = algo.getParameters();
  p.setValue("precursor:mass_tolerance_lower", 500.0);
  p.setValue("precursor:mass_tolerance_upper", 500.0);
  p.setValue("precursor:mass_tolerance_unit", "Da");
  p.setValue("fragment:mass_tolerance", 20.0);
  p.setValue("fragment:mass_tolerance_unit", "ppm");
  p.setValue("modifications:fixed", vector<string>{"Carbamidomethyl (C)"});
  p.setValue("modifications:variable", vector<string>{});
  p.setValue("decoys", "ignore");
  p.setValue("peptide:min_size", 7);
  p.setValue("peptide:max_size", 40);
  p.setValue("peptide:missed_cleavages", 1);
  p.setValue("report:top_hits", 1);
  algo.setParameters(p);

  auto result = algo.searchWithModificationAnalysis(spectra, fasta_db, "");

  // =========================================================================
  // Verify results
  // =========================================================================
  TEST_EQUAL(result.exit_code == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  TEST_EQUAL(result.is_open_search, true)

  OPENMS_LOG_INFO << "[TEST] Total PSMs: " << result.peptide_ids.size() << std::endl;
  TEST_TRUE(result.peptide_ids.size() > 500)

  // Log PTM analysis results
  for (const auto& ptm : result.modification_analysis.ptm_stats.entries)
  {
    OPENMS_LOG_INFO << "[TEST] PTM: " << ptm.name
                    << " (count=" << ptm.count
                    << ", theo_mass=" << ptm.theoretical_mass
                    << ", obs_mass=" << ptm.observed_mass << ")" << std::endl;
  }

  // Log delta mass entries (the core of modification discovery)
  OPENMS_LOG_INFO << "[TEST] Delta mass entries: "
                  << result.modification_analysis.delta_mass_stats.entries.size() << std::endl;
  for (const auto& dm : result.modification_analysis.delta_mass_stats.entries)
  {
    if (dm.count >= 10)
    {
      OPENMS_LOG_INFO << "[TEST] DeltaMass=" << dm.delta_mass
                      << " count=" << dm.count
                      << " mapped=" << dm.mapped_modification << std::endl;
    }
  }

  // ===================================================================
  // Verify delta mass bins: the heart of modification discovery.
  // The delta mass histogram should contain bins at each modification mass
  // we injected, with counts close to the number of spectra generated.
  // ===================================================================
  const auto& dm_entries = result.modification_analysis.delta_mass_stats.entries;
  TEST_TRUE(!dm_entries.empty())
  TEST_TRUE(result.modification_analysis.delta_mass_stats.total_psms > 0)

  // Build a lookup: delta_mass -> count
  map<double, Size> dm_counts; // key = rounded delta mass
  for (const auto& dm : dm_entries)
  {
    dm_counts[dm.delta_mass] = dm.count;
  }

  // Expected delta masses and minimum expected counts
  vector<pair<string, double>> must_find = {
    {"Oxidation (M)",             15.9949},
    {"Phospho (S/T/Y)",           79.9663},
    {"Acetyl (K/N-term)",         42.0106},
    {"Deamidated (N/Q)",           0.9840},
    {"Methyl (R)",                14.0157},
    {"Dimethyl (K)",              28.0314},
    {"Carbamyl (K)",              43.0058},
    {"Dioxidation (M)",           31.9898},
    {"HexNAc (S)",              203.0794},
    {"Formyl (Protein N-term)",   27.9949},
  };

  for (const auto& [label, expected_mass] : must_find)
  {
    // Find a delta mass bin within 0.05 Da of the expected mass
    bool found = false;
    Size count = 0;
    for (const auto& [dm, cnt] : dm_counts)
    {
      if (fabs(dm - expected_mass) < 0.05)
      {
        found = true;
        count = cnt;
        break;
      }
    }
    if (!found)
    {
      OPENMS_LOG_INFO << "[TEST] MISSING delta mass bin for " << label
                      << " (expected ~" << expected_mass << " Da)" << std::endl;
    }
    else
    {
      OPENMS_LOG_INFO << "[TEST] Found delta mass for " << label
                      << ": count=" << count << std::endl;
      // Each modification should have significant counts (we generated ~378 per mod)
      TEST_TRUE(count >= 100)
    }
    TEST_EQUAL(found, true)
  }

  // ===================================================================
  // Verify that the artificial unknown modification (123.456 Da) is
  // present in the delta mass histogram but NOT mapped to a known mod.
  // ===================================================================
  {
    bool found_unknown_bin = false;
    for (const auto& dm : dm_entries)
    {
      if (fabs(dm.delta_mass - 123.456) < 0.05)
      {
        found_unknown_bin = true;
        OPENMS_LOG_INFO << "[TEST] Unknown delta mass bin at " << dm.delta_mass
                        << ": count=" << dm.count
                        << " mapped='" << dm.mapped_modification << "'"
                        << " is_known=" << dm.is_known_modification << std::endl;
        TEST_TRUE(dm.count >= 50)
        TEST_EQUAL(dm.is_known_modification, false)
        break;
      }
    }
    TEST_EQUAL(found_unknown_bin, true)
  }
}
END_SECTION

START_SECTION(([EXTRA] FDR-filtered modification discovery))
{
  // =========================================================================
  // Same synthetic data as the open search test, but with FDR filtering
  // before modification analysis. Demonstrates the workflow:
  //   1. Search with decoys
  //   2. Compute q-values via FalseDiscoveryRate
  //   3. Filter by FDR threshold
  //   4. Remove decoy hits
  //   5. Run modification analysis on filtered results
  // =========================================================================

  struct ModDef
  {
    string name;
    double mass;
  };

  vector<ModDef> test_mods = {
    {"Oxidation (M)",            15.9949},
    {"Phospho (S)",              79.9663},
    {"Phospho (T)",              79.9663},
    {"Acetyl (K)",               42.0106},
    {"Deamidated (N)",            0.9840},
    {"Methyl (R)",               14.0157},
    {"Dimethyl (K)",             28.0314},
    {"Carbamyl (K)",             43.0058},
    {"Dioxidation (M)",          31.9898},
    {"HexNAc (S)",              203.0794},
    {"Acetyl (Protein N-term)",  42.0106},
    {"Formyl (Protein N-term)",  27.9949},
    {"Unknown (artificial)",    123.4560},
  };

  // Reuse the same protein database
  vector<FASTAFile::FASTAEntry> fasta_db = {
    {"P01", "Protein01",
     "MSDEREKVLGFHQRMPNASTICYWDLKEGFVRTHQPSANLDIKCMYKWTE"
     "RHASGDFLKPIVEQNCTMYRGWSADELKHPFNQGTICMSYREWDAVLKPH"
     "GITNSEYRQWDLKAPMFHCVSITGNREYWDKLMPAHFQCSTVINEYRWDLK"
     "APMHSCFTGQNVIREYWDKLMSPAHCFQNTSGIVREYWDKLHMPASCFQGN"},
    {"P02", "Protein02",
     "MKAILNHVGSTFREDWQCPYLKMISGDTFNHRVAWQECPLKYMTGISNHFR"
     "DVEWAQCPLKTMIYGSNHFRDVEWAQCPKLIMTGSYNHFRDVEWAQCKPLIM"
     "TGSYHFNRDVEWAQCPKLITMGSYHFNRDVEWAQCPKLITMGSYHNFRDVEW"
     "AQCPKLITMGSYHFNRDVEWAQCPKLITMGSYHFNRDVEWAQCPKLITMGSY"},
    {"P03", "Protein03",
     "MGHYIKLTPNRESWDVAFQCKMHGYILKTPNRESWDVAFQCKMHGLIYTKP"
     "NRESWDVAFQCKHMGIYLTKPNRESWDVAFQCKMHGIYLKTNPRESWDVAFQ"
     "CKMHGYLIKTPNRESWDVAFQCKMHGIYLTKPNRESWDVAFQCKMHGIYLTK"
     "PNRESWDVAFQCKMHGIYLTKPNRESWDVAFQCKMHGIYLTKPNRESWDVAF"},
    {"P04", "Protein04",
     "MSVDNKTHFRGECAWYPILQMSDKTNHFRGEVAWCYQPILKMSDETKNHFRG"
     "VAWCEQYPILKMSDTKENHFRGVAWCEYQPILKMSDETKHNFRGVACWEYQPI"
     "LKMSDETKNHFRGVAWCEYQPILKMSDETKNHFRGVAWCEYQPILKMSDETNK"
     "HFRGVAWCEYQPILKMSDETKNHFRGVAWCEYQPILKMSDETKNHFRGVAWCE"},
    {"P05", "Protein05",
     "MAKLFGYNRSTECWDIPHQVMKALYFGNRSTWECDIPHQVKMALGFYNRSTWE"
     "CDIPHQVKMALFGYNRSTEWCDIPHQVKMAFGLYNRSTWECDIPHQVKMALFY"
     "GNRSTEWCDIPHQVKMALFGYNRSTEWCDIPHQVKMALFGYNRSTEWCDIPHQ"
     "VKMALFGYNRSTEWCDIPHQVKMALFGYNRSTEWCDIPHQVKMALFGYNRSTE"},
    {"P06", "Protein06",
     "MTGYLSKFHERNDICWPAQVMTGLYSKHFERNDICWPAQVMTGLYSKFHRNDE"
     "ICWPAQVKMTGYLSKFHERNDICWPAQVKMTGLYSKHFERNDICWPAQVKMTG"
     "LYKSFHERNDICWPAQVKMTGLYSKHFERNDICWPAQVKMTGLYSKFHERNDIC"
     "WPAQVKMTGLYSKFHERNDICWPAQVKMTGLYSKFHERNDICWPAQVKMTGLY"},
    {"P07", "Protein07",
     "MDIKHWNRSYPLCTGEFAQVKMDIHKWNRSYPLCTGFAEQVKMDIKHWNRSYP"
     "LCTGFEAQVKMDIHKWNRSYPLCTGEFAQVKMDIKHWNRSYPLCTGFEAQVKM"
     "DIHKWNRSYPLCTGEFAQVKMDIHKWNRSYPLCTGFEAQVKMDIHKWNRSYPL"
     "CTGFEAQVKMDIHKWNRSYPLCTGFEAQVKMDIHKWNRSYPLCTGFEAQVKMD"},
    {"P08", "Protein08",
     "MEYKFADLHGSNTCRWQPIVKMEYFKADLHGSNTCRWQPVIKMEYFKADLHGS"
     "NTCRWQPIVKMEYFKADLHGSNTRWCQPIVKMEYFDKALGHSNTRWCQPIVKM"
     "EYFKADLGHSNTCRWQPIVKMEYFKADLHGSNTCRWQPIVKMEYFKADLHGSN"
     "TCRWQPIVKMEYFKADLHGSNTCRWQPIVKMEYFKADLHGSNTCRWQPIVKME"},
    {"P09", "Protein09",
     "MQHWVDESYRFTNGPILCKAMQHWVDESYRTFNGPILCKAMQHWVEDYSRTFNG"
     "PILCKAMQHWVEDYSRFTNGPILCKAMQHWVEDYSRFTNGPILCKAMQHWVEDY"
     "SRFTNGPILCKAMQHWVEDYSRFTNGPILCKAMQHWVEDYSRFTNGPILCKAMQ"
     "HWVEDYSRFTNGPILCKAMQHWVEDYSRFTNGPILCKAMQHWVEDYSRFTNGPI"},
    {"P10", "Protein10",
     "MTEFLNQGDKSYCRHWPIVAMTEFNLQGDKSYCRHWPIVAMTEFLNQGDKSYCR"
     "HWPIVAMTEFLNQGDKSYCHRRWPIVAMTEFLNQGDKSYCRHWPIVAMTEFLNQ"
     "GDKSYCRHWPIVAMTEFLNQGDKSYCRHWPIVAMTEFLNQGDKSYCRHWPIVAM"
     "TEFLNQGDKSYCRHWPIVAMTEFLNQGDKSYCRHWPIVAMTEFLNQGDKSYCR"},
  };

  // Digest proteins
  ProteaseDigestion digester;
  digester.setEnzyme("Trypsin");
  digester.setMissedCleavages(1);

  ModifiedPeptideGenerator::MapToResidueType fixed_mods =
    ModifiedPeptideGenerator::getModifications({"Carbamidomethyl (C)"});

  vector<AASequence> all_peptides;
  for (const auto& entry : fasta_db)
  {
    AASequence protein = AASequence::fromString(entry.sequence);
    vector<AASequence> peptides;
    digester.digest(protein, peptides, 7, 40);
    for (auto& pep : peptides)
    {
      ModifiedPeptideGenerator::applyFixedModifications(fixed_mods, pep);
      all_peptides.push_back(std::move(pep));
    }
  }
  TEST_TRUE(all_peptides.size() > 50)

  // Generate spectra with shifted precursors
  mt19937 rng(42);
  TheoreticalSpectrumGenerator tsg;
  Param tsg_param = tsg.getParameters();
  tsg_param.setValue("add_first_prefix_ion", "true");
  tsg_param.setValue("add_metainfo", "true");
  tsg.setParameters(tsg_param);

  PeakMap spectra;
  double rt = 100.0;
  const Size target_per_mod = 400;

  for (const auto& mod_def : test_mods)
  {
    vector<size_t> indices(all_peptides.size());
    iota(indices.begin(), indices.end(), 0);
    shuffle(indices.begin(), indices.end(), rng);

    Size created = 0;
    for (size_t idx : indices)
    {
      if (created >= target_per_mod) break;
      const AASequence& pep = all_peptides[idx];
      if (pep.size() < 8) continue;

      int charge = 2 + (int)(rng() % 3);
      MSSpectrum spec;
      tsg.getSpectrum(spec, pep, 1, min(charge - 1, 2));
      spec.sortByPosition();
      if (spec.size() < 10) continue;

      spec.setMSLevel(2);
      spec.setRT(rt);
      rt += 0.1;

      double unmod_mz = pep.getMZ(charge);
      double shifted_mz = unmod_mz + mod_def.mass / (double)charge;

      Precursor prec;
      prec.setMZ(shifted_mz);
      prec.setCharge(charge);
      spec.setPrecursors({prec});
      spec.setNativeID("spectrum=" + StringUtils::toStr(spectra.size()));

      spectra.addSpectrum(std::move(spec));
      created++;
    }
  }
  addDecoySpectra(spectra, fasta_db, 2, rt); // decoy PSMs for the FDR filter to remove
  TEST_TRUE(spectra.size() > 2000)

  // =========================================================================
  // Step 1: Search with decoys enabled
  // =========================================================================
  ProSEAlgorithm algo;
  Param p = algo.getParameters();
  p.setValue("precursor:mass_tolerance_lower", 500.0);
  p.setValue("precursor:mass_tolerance_upper", 500.0);
  p.setValue("precursor:mass_tolerance_unit", "Da");
  p.setValue("fragment:mass_tolerance", 20.0);
  p.setValue("fragment:mass_tolerance_unit", "ppm");
  p.setValue("modifications:fixed", vector<string>{"Carbamidomethyl (C)"});
  p.setValue("modifications:variable", vector<string>{});
  p.setValue("decoys", "auto");  // Enable decoys for FDR
  p.setValue("peptide:min_size", 7);
  p.setValue("peptide:max_size", 40);
  p.setValue("peptide:missed_cleavages", 1);
  p.setValue("report:top_hits", 1);
  p.setValue("rescore", "false"); // ProSE's own scores and FDR (the rescoring has its own section)
  algo.setParameters(p);

  vector<ProteinIdentification> prot_ids;
  PeptideIdentificationList pep_ids;
  auto ec = algo.search(spectra, fasta_db, prot_ids, pep_ids);

  TEST_EQUAL(ec == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  Size total_before = pep_ids.size();
  OPENMS_LOG_INFO << "[TEST FDR] Total PSMs before filtering: " << total_before << std::endl;
  TEST_TRUE(total_before > 500)

  // =========================================================================
  // Step 2: Compute q-values via target-decoy FDR
  // =========================================================================
  FalseDiscoveryRate fdr_calculator;
  fdr_calculator.apply(pep_ids);

  // =========================================================================
  // Step 3: Filter at 5% FDR, remove decoys, clean up
  // =========================================================================
  IDFilter::filterHitsByScore(pep_ids, 0.05);
  IDFilter::removeDecoyHits(pep_ids);
  IDFilter::removeEmptyIdentifications(pep_ids);

  Size total_after = pep_ids.size();
  OPENMS_LOG_INFO << "[TEST FDR] PSMs after FDR filtering: " << total_after << std::endl;
  TEST_TRUE(total_after > 0)
  TEST_TRUE(total_after < total_before)

  // =========================================================================
  // Step 4: Run modification analysis on filtered results
  // =========================================================================
  OpenSearchModificationAnalysis mod_analyzer;
  auto mod_result = mod_analyzer.analyzeModificationsWithStatistics(
    pep_ids, 500.0, false, false, "");

  const auto& dm_entries = mod_result.delta_mass_stats.entries;
  TEST_TRUE(!dm_entries.empty())

  OPENMS_LOG_INFO << "[TEST FDR] Delta mass entries after filtering: "
                  << dm_entries.size() << std::endl;
  for (const auto& dm : dm_entries)
  {
    if (dm.count >= 10)
    {
      OPENMS_LOG_INFO << "[TEST FDR] DeltaMass=" << dm.delta_mass
                      << " count=" << dm.count
                      << " mapped=" << dm.mapped_modification << std::endl;
    }
  }

  // Verify that major modifications survive FDR filtering
  vector<pair<string, double>> must_find = {
    {"Oxidation (M)",     15.9949},
    {"Phospho (S/T/Y)",   79.9663},
    {"Acetyl (K/N-term)", 42.0106},
    {"Deamidated (N/Q)",   0.9840},
    {"Dimethyl (K)",      28.0314},
    {"Dioxidation (M)",   31.9898},
    {"HexNAc (S)",       203.0794},
  };

  Size found_count = 0;
  for (const auto& [label, expected_mass] : must_find)
  {
    for (const auto& dm : dm_entries)
    {
      if (fabs(dm.delta_mass - expected_mass) < 0.05 && dm.count >= 10)
      {
        OPENMS_LOG_INFO << "[TEST FDR] Found " << label
                        << ": count=" << dm.count << std::endl;
        found_count++;
        break;
      }
    }
  }
  // At least 4 out of 7 major modifications should survive FDR filtering
  OPENMS_LOG_INFO << "[TEST FDR] Found " << found_count << "/"
                  << must_find.size() << " major modifications" << std::endl;
  TEST_TRUE(found_count >= 4)
}
END_SECTION

START_SECTION(([EXTRA] Closed search baseline))
{
  vector<FASTAFile::FASTAEntry> fasta_db = {
    {"P01", "Test", "MSDEREKVLGFHQRMPNASTICYWDLKEGFVRTHQPSANLDIKCMYKWTE"
                    "RHASGDFLKPIVEQNCTMYRGWSADELKHPFNQGTICMSYREWDAVLKPH"},
  };

  TheoreticalSpectrumGenerator tsg;
  Param tsg_param = tsg.getParameters();
  tsg_param.setValue("add_first_prefix_ion", "true");
  tsg_param.setValue("add_metainfo", "true");
  tsg.setParameters(tsg_param);

  // Generate spectra for known peptides with fixed Carbamidomethyl(C) + variable Oxidation(M)
  vector<string> test_seqs = {
    "VLGFHQR",
    "M(Oxidation)PNASTIC(Carbamidomethyl)YWDLK",
    "EGFVRTHQPSANLDK",
    "PIVEQNC(Carbamidomethyl)TM(Oxidation)YR",
  };

  PeakMap spectra;
  double rt = 100.0;
  for (const auto& seq_str : test_seqs)
  {
    AASequence seq = AASequence::fromString(seq_str);
    int charge = 2;
    MSSpectrum spec;
    tsg.getSpectrum(spec, seq, 1, 1);
    spec.sortByPosition();
    spec.setMSLevel(2);
    spec.setRT(rt);
    rt += 1.0;

    Precursor prec;
    prec.setMZ(seq.getMZ(charge));
    prec.setCharge(charge);
    spec.setPrecursors({prec});
    spec.setNativeID("spectrum=" + StringUtils::toStr(spectra.size()));

    spectra.addSpectrum(std::move(spec));
  }

  ProSEAlgorithm algo;
  Param p = algo.getParameters();
  p.setValue("precursor:mass_tolerance_lower", 10.0);
  p.setValue("precursor:mass_tolerance_upper", 10.0);
  p.setValue("precursor:mass_tolerance_unit", "ppm");
  p.setValue("fragment:mass_tolerance", 20.0);
  p.setValue("fragment:mass_tolerance_unit", "ppm");
  p.setValue("modifications:fixed", vector<string>{"Carbamidomethyl (C)"});
  p.setValue("modifications:variable", vector<string>{"Oxidation (M)"});
  p.setValue("decoys", "ignore");
  p.setValue("peptide:min_size", 7);
  p.setValue("peptide:max_size", 40);
  p.setValue("peptide:missed_cleavages", 1);
  algo.setParameters(p);

  vector<ProteinIdentification> prot_ids;
  PeptideIdentificationList pep_ids;
  auto ec = algo.search(spectra, fasta_db, prot_ids, pep_ids);

  TEST_EQUAL(ec == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  TEST_TRUE(pep_ids.size() > 0)
  TEST_EQUAL(prot_ids.size(), 1)
  TEST_EQUAL(prot_ids[0].getSearchEngine(), "ProSE")
}
END_SECTION

START_SECTION(([EXTRA] chimeric:enabled identifies a co-isolated precursor in what the best hit leaves of the spectrum))
{
  // VLGFHQR (2+) is selected; SDDEFYYTDK (3+) lies 0.57 Th below it in the isolation window
  vector<FASTAFile::FASTAEntry> fasta_db = {{"P01", "Test", "GASPRSDDEFYYTDKVLGFHQRGEPTIDENWK"}};
  const AASequence selected = AASequence::fromString("VLGFHQR");
  const AASequence coisolated = AASequence::fromString("SDDEFYYTDK");

  // survey scan with the averagine envelopes of both precursors
  auto add_envelope = [](MSSpectrum& s, double mono_mz, int charge, double total)
  {
    const IsotopeDistribution dist = CoarseIsotopePatternGenerator(5).estimateFromPeptideWeight((mono_mz - Constants::PROTON_MASS_U) * charge);
    for (Size k = 0; k < dist.size(); ++k)
    {
      s.emplace_back(mono_mz + k * Constants::C13C12_MASSDIFF_U / charge, total * dist[k].getIntensity());
    }
  };
  MSSpectrum ms1;
  ms1.setMSLevel(1);
  ms1.setRT(99.0);
  ms1.setNativeID("scan=1");
  add_envelope(ms1, selected.getMZ(2), 2, 1e7);
  add_envelope(ms1, coisolated.getMZ(3), 3, 5e6);
  ms1.sortByPosition();

  // MS2 spectrum with the b and y ions of both, those of the co-isolated precursor at half intensity
  TheoreticalSpectrumGenerator tsg;
  MSSpectrum ms2, ions;
  tsg.getSpectrum(ms2, selected, 1, 1);
  tsg.getSpectrum(ions, coisolated, 1, 1);
  for (Peak1D peak : ions)
  {
    peak.setIntensity(peak.getIntensity() * 0.5f);
    ms2.push_back(peak);
  }
  ms2.sortByPosition();
  ms2.setMSLevel(2);
  ms2.setRT(100.0);
  ms2.setNativeID("scan=2");
  Precursor precursor;
  precursor.setMZ(selected.getMZ(2));
  precursor.setCharge(2);
  precursor.setIsolationWindowLowerOffset(1.0);
  precursor.setIsolationWindowUpperOffset(1.0);
  ms2.setPrecursors({precursor});

  auto configure = [](ProSEAlgorithm& algo, bool chimeric)
  {
    Param p = algo.getParameters();
    p.setValue("precursor:mass_tolerance_lower", 10.0);
    p.setValue("precursor:mass_tolerance_upper", 10.0);
    p.setValue("fragment:mass_tolerance", 20.0);
    p.setValue("fragment:mass_tolerance_unit", "ppm");
    p.setValue("modifications:fixed", vector<string>{});
    p.setValue("modifications:variable", vector<string>{});
    p.setValue("decoys", "ignore");
    p.setValue("peptide:min_size", 7);
    p.setValue("chimeric:enabled", chimeric ? "true" : "false");
    algo.setParameters(p);
  };
  auto search = [&](bool chimeric, bool with_survey_scan, PeakMap& spectra)
  {
    spectra.clear(true);
    if (with_survey_scan) spectra.addSpectrum(ms1);
    spectra.addSpectrum(ms2);
    ProSEAlgorithm algo;
    configure(algo, chimeric);
    vector<ProteinIdentification> prot_ids;
    PeptideIdentificationList pep_ids;
    TEST_EQUAL(algo.search(spectra, fasta_db, prot_ids, pep_ids) == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
    return std::make_pair(prot_ids, pep_ids);
  };

  PeakMap spectra;
  const auto [plain_proteins, plain] = search(false, false, spectra);
  TEST_EQUAL(plain.size(), 1)
  ABORT_IF(plain.empty())
  TEST_EQUAL(plain[0].getHits()[0].getSequence(), selected)
  TEST_EQUAL(plain[0].getHits()[0].metaValueExists(ProSEAlgorithm::CHIMERIC_RANK), false)

  const auto [proteins, chimeric] = search(true, true, spectra);
  TEST_EQUAL(spectra.size(), 1) // the survey scan is not searched and the residual spectrum is removed again
  TEST_EQUAL(chimeric.size(), 2)
  ABORT_IF(chimeric.size() != 2)
  TEST_EQUAL(chimeric[0].getHits()[0].getSequence(), selected)
  TEST_EQUAL(int(chimeric[0].getHits()[0].getMetaValue(ProSEAlgorithm::CHIMERIC_RANK)), 1)
  TEST_EQUAL(chimeric[1].getHits()[0].getSequence(), coisolated)
  TEST_EQUAL(chimeric[1].getHits()[0].getCharge(), 3)
  TEST_EQUAL(int(chimeric[1].getHits()[0].getMetaValue(ProSEAlgorithm::CHIMERIC_RANK)), 2)
  TEST_REAL_SIMILAR(chimeric[1].getMZ(), coisolated.getMZ(3))
  TEST_EQUAL(chimeric[1].getSpectrumReference(), "scan=2")
  TEST_EQUAL(int(chimeric[1].getMetaValue("scan_index")), 0)
  TEST_EQUAL(extra_features_(proteins[0]).find(ProSEAlgorithm::CHIMERIC_RANK) != std::string::npos, true)

  // without survey scans, nothing is co-isolated
  const auto [no_survey_proteins, no_survey] = search(true, false, spectra);
  TEST_EQUAL(no_survey.size(), 1)

  // the file-based search reads the survey scans
  spectra.clear(true);
  spectra.addSpectrum(ms1);
  spectra.addSpectrum(ms2);
  std::string tmp_mzml, tmp_fasta;
  NEW_TMP_FILE(tmp_mzml)
  tmp_mzml += ".mzML";
  NEW_TMP_FILE(tmp_fasta)
  tmp_fasta += ".fasta";
  FileHandler().storeExperiment(tmp_mzml, spectra, {FileTypes::MZML});
  FASTAFile().store(tmp_fasta, fasta_db);
  ProSEAlgorithm from_file;
  configure(from_file, true);
  vector<ProteinIdentification> file_proteins;
  PeptideIdentificationList file_peptides;
  TEST_EQUAL(from_file.search(tmp_mzml, tmp_fasta, file_proteins, file_peptides) == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  TEST_EQUAL(file_peptides.size(), 2)
  ABORT_IF(file_peptides.size() != 2)
  TEST_EQUAL(file_peptides[1].getHits()[0].getSequence(), coisolated)
  TEST_EQUAL(file_peptides[1].getSpectrumReference(), "scan=2")

  // a second co-isolated precursor, GEPTIDENWK (3+, 31.9 Th below the selected one, less intense): searched after
  // SDDEFYYTDK, in what both other PSMs leave; a co-isolated precursor has at most chimeric:top_hits hits, none with
  // the best hit's peptide
  const AASequence second = AASequence::fromString("GEPTIDENWK");
  MSSpectrum ms1_two = ms1;
  add_envelope(ms1_two, second.getMZ(3), 3, 3e6);
  ms1_two.sortByPosition();
  MSSpectrum ms2_two = ms2, second_ions;
  tsg.getSpectrum(second_ions, second, 1, 1);
  for (Peak1D peak : second_ions)
  {
    peak.setIntensity(peak.getIntensity() * 0.3f);
    ms2_two.push_back(peak);
  }
  ms2_two.sortByPosition();
  Precursor wide = precursor;
  wide.setIsolationWindowLowerOffset(33.0);
  ms2_two.setPrecursors({wide});
  PeakMap two;
  two.addSpectrum(ms1_two);
  two.addSpectrum(ms2_two);
  ProSEAlgorithm two_algo;
  configure(two_algo, true);
  Param two_param = two_algo.getParameters();
  two_param.setValue("report:top_hits", 5);
  two_param.setValue("chimeric:top_hits", 2);
  two_algo.setParameters(two_param);
  vector<ProteinIdentification> two_proteins;
  PeptideIdentificationList two_peptides;
  TEST_EQUAL(two_algo.search(two, fasta_db, two_proteins, two_peptides) == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  TEST_EQUAL(two_peptides.size(), 3)
  ABORT_IF(two_peptides.size() != 3)
  TEST_EQUAL(two_peptides[0].getHits()[0].getSequence(), selected)
  TEST_EQUAL(two_peptides[1].getHits()[0].getSequence(), coisolated)
  TEST_EQUAL(two_peptides[2].getHits()[0].getSequence(), second)
  TEST_EQUAL(two_peptides[2].getHits()[0].getCharge(), 3)
  for (Size i = 1; i < 3; ++i)
  {
    TEST_EQUAL(two_peptides[i].getHits().empty() || two_peptides[i].getHits().size() > 2, false)
    for (const PeptideHit& hit : two_peptides[i].getHits())
    {
      TEST_EQUAL(int(hit.getMetaValue(ProSEAlgorithm::CHIMERIC_RANK)), 2)
      TEST_EQUAL(hit.getSequence() == selected, false)
    }
    TEST_EQUAL(int(two_peptides[i].getMetaValue("scan_index")), 0)
  }
}
END_SECTION

START_SECTION(([EXTRA] residualSpectrum_ leaves out the claimed peaks and keeps the data arrays aligned))
{
  MSSpectrum spectrum;
  spectrum.setNativeID("scan=7");
  spectrum.getFloatDataArrays().resize(1);
  for (int k = 0; k < 5; ++k)
  {
    spectrum.emplace_back(100.0 + k, 10.0f * (k + 1));
    spectrum.getFloatDataArrays()[0].push_back(static_cast<float>(k));
  }
  spectrum.setMetaValue(CoIsolationDetector::META_MZ, DoubleList{500.0});
  spectrum.setMetaValue(CoIsolationDetector::META_CHARGE, IntList{2});
  Precursor coisolated;
  coisolated.setMZ(500.0);
  coisolated.setCharge(2);
  const MSSpectrum residual = ProSEAlgorithm_test::residualSpectrum_(spectrum, {1, 3}, coisolated);
  TEST_EQUAL(residual.size(), 3)
  ABORT_IF(residual.size() != 3)
  TEST_REAL_SIMILAR(residual[0].getMZ(), 100.0)
  TEST_REAL_SIMILAR(residual[1].getMZ(), 102.0)
  TEST_REAL_SIMILAR(residual[2].getMZ(), 104.0)
  TEST_EQUAL(residual.getFloatDataArrays()[0].size(), 3)
  TEST_REAL_SIMILAR(residual.getFloatDataArrays()[0][1], 2.0)
  TEST_EQUAL(residual.getPrecursors().size(), 1)
  TEST_REAL_SIMILAR(residual.getPrecursors()[0].getMZ(), 500.0)
  TEST_EQUAL(residual.getPrecursors()[0].getCharge(), 2)
  TEST_EQUAL(residual.getNativeID(), "scan=7")
  TEST_EQUAL(residual.metaValueExists(CoIsolationDetector::META_MZ), false)
  TEST_EQUAL(residual.metaValueExists(CoIsolationDetector::META_CHARGE), false)
  TEST_EQUAL(ProSEAlgorithm_test::residualSpectrum_(spectrum, {}, coisolated).size(), 5)
}
END_SECTION

START_SECTION(([EXTRA] Closed search with c/z ions toggled - ETD-style fragmentation))
{
  // ProSE can score c/z fragment ions (e.g. ETD/ECD data) via the
  // ions:add_c_ions / ions:add_z_ions toggles. Build spectra that contain ONLY
  // c/z ions and confirm a c/z-enabled search identifies the peptides and annotates
  // c/z fragment peaks only (candidate generation, scoring and the reported fragment
  // annotations all use the c/z ions), while a default (b/y) search on the same
  // spectra does not -- the c/z peaks are shifted ~16-17 Da from b/y and cannot be
  // matched as b/y.
  vector<FASTAFile::FASTAEntry> fasta_db = {
    {"P01", "Test", "MSDEREKVLGFHQRMPNASTICYWDLKEGFVRTHQPSANLDIKCMYKWTE"
                    "RHASGDFLKPIVEQNCTMYRGWSADELKHPFNQGTICMSYREWDAVLKPH"},
  };

  // TheoreticalSpectrumGenerator configured to emit c/z ions only
  TheoreticalSpectrumGenerator tsg;
  Param tsg_param = tsg.getParameters();
  tsg_param.setValue("add_b_ions", "false");
  tsg_param.setValue("add_y_ions", "false");
  tsg_param.setValue("add_c_ions", "true");
  tsg_param.setValue("add_z_ions", "true");
  tsg_param.setValue("add_metainfo", "true");
  tsg.setParameters(tsg_param);

  // fully-tryptic peptides of the protein with no C/M (no fixed/variable mods)
  vector<string> test_seqs = { "VLGFHQR", "THQPSANLDIK" };

  PeakMap spectra;
  double rt = 100.0;
  for (const auto& seq_str : test_seqs)
  {
    AASequence seq = AASequence::fromString(seq_str);
    int charge = 2;
    MSSpectrum spec;
    tsg.getSpectrum(spec, seq, 1, 1);
    spec.sortByPosition();
    spec.setMSLevel(2);
    spec.setRT(rt);
    rt += 1.0;
    Precursor prec;
    prec.setMZ(seq.getMZ(charge));
    prec.setCharge(charge);
    spec.setPrecursors({prec});
    spec.setNativeID("spectrum=" + StringUtils::toStr(spectra.size()));
    spectra.addSpectrum(std::move(spec));
  }

  auto run_search = [&](bool enable_cz) {
    ProSEAlgorithm algo;
    Param p = algo.getParameters();
    p.setValue("precursor:mass_tolerance_lower", 10.0);
    p.setValue("precursor:mass_tolerance_upper", 10.0);
    p.setValue("precursor:mass_tolerance_unit", "ppm");
    p.setValue("fragment:mass_tolerance", 20.0);
    p.setValue("fragment:mass_tolerance_unit", "ppm");
    p.setValue("modifications:fixed", vector<string>{});
    p.setValue("modifications:variable", vector<string>{});
    p.setValue("decoys", "ignore");
    p.setValue("annotate:PSM", vector<string>{Constants::UserParam::FRAGMENT_ANNOTATION_USERPARAM});
    p.setValue("peptide:min_size", 7);
    p.setValue("peptide:max_size", 40);
    p.setValue("peptide:missed_cleavages", 1);
    if (enable_cz)
    {
      p.setValue("ions:add_b_ions", "false");
      p.setValue("ions:add_y_ions", "false");
      p.setValue("ions:add_c_ions", "true");
      p.setValue("ions:add_z_ions", "true");
    }
    algo.setParameters(p);
    PeakMap spectra_for_run = spectra; // (the search preprocesses the spectra it is given)
    vector<ProteinIdentification> prot_ids;
    PeptideIdentificationList pep_ids;
    auto ec = algo.search(spectra_for_run, fasta_db, prot_ids, pep_ids);
    TEST_EQUAL(ec == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
    return pep_ids;
  };

  // (1) c/z-enabled search identifies the peptides from the c/z spectra
  PeptideIdentificationList cz_ids = run_search(true);
  TEST_TRUE(cz_ids.size() > 0)
  std::set<std::string> found;
  for (const auto& pid : cz_ids)
    for (const auto& hit : pid.getHits())
      found.insert(hit.getSequence().toUnmodifiedString());
  TEST_EQUAL(found.count("VLGFHQR") + found.count("THQPSANLDIK") > 0, true)
  // ... and annotates c/z fragment peaks, no others
  bool saw_c_or_z_annotation = false;
  bool saw_other_fragment_annotation = false;
  for (const auto& pid : cz_ids)
  {
    for (const auto& hit : pid.getHits())
    {
      for (const auto& annotation : hit.getPeakAnnotations())
      {
        TEST_TRUE(!annotation.annotation.empty())
        if (annotation.annotation.empty()) { continue; }
        const char ion_type = annotation.annotation[0];
        if (ion_type == 'c' || ion_type == 'z') { saw_c_or_z_annotation = true; }
        else { saw_other_fragment_annotation = true; }
      }
    }
  }
  TEST_TRUE(saw_c_or_z_annotation)
  TEST_EQUAL(saw_other_fragment_annotation, false)

  // (2) a default (b/y) search on the same c/z spectra matches nothing
  PeptideIdentificationList by_ids = run_search(false);
  Size by_hits = 0;
  for (const auto& pid : by_ids) by_hits += pid.getHits().size();
  TEST_EQUAL(by_hits, 0)
}
END_SECTION

START_SECTION(([EXTRA] Closed search with c/z+1 ions - ETD fragmentation))
{
  // ETD, EThcD and ETciD spectra are dominated by c and z+1 (z-dot) ions. z+1 ions are one
  // hydrogen atom heavier than the z ions of ions:add_z_ions (y - NH3), so only
  // ions:add_zp1_ions matches the C-terminal fragments of such spectra.
  vector<FASTAFile::FASTAEntry> fasta_db = {
    {"P01", "Test", "MSDEREKVLGFHQRMPNASTICYWDLKEGFVRTHQPSANLDIKCMYKWTE"
                    "RHASGDFLKPIVEQNCTMYRGWSADELKHPFNQGTICMSYREWDAVLKPH"},
  };

  TheoreticalSpectrumGenerator tsg;
  Param tsg_param = tsg.getParameters();
  tsg_param.setValue("add_b_ions", "false");
  tsg_param.setValue("add_y_ions", "false");
  tsg_param.setValue("add_c_ions", "true");
  tsg_param.setValue("add_zp1_ions", "true");
  tsg.setParameters(tsg_param);

  const vector<string> test_seqs = { "VLGFHQR", "THQPSANLDIK" };
  PeakMap spectra;
  for (const auto& seq_str : test_seqs)
  {
    const AASequence seq = AASequence::fromString(seq_str);
    MSSpectrum spec;
    tsg.getSpectrum(spec, seq, 1, 1);
    spec.sortByPosition();
    spec.setMSLevel(2);
    spec.setRT(100.0 + spectra.size());
    Precursor prec;
    prec.setMZ(seq.getMZ(2));
    prec.setCharge(2);
    spec.setPrecursors({prec});
    spec.setNativeID("spectrum=" + StringUtils::toStr(spectra.size()));
    spectra.addSpectrum(std::move(spec));
  }

  // top hit per spectrum, keyed by sequence
  auto run_search = [&](const std::string& z_ion_series) {
    ProSEAlgorithm algo;
    Param p = algo.getParameters();
    p.setValue("precursor:mass_tolerance_lower", 10.0);
    p.setValue("precursor:mass_tolerance_upper", 10.0);
    p.setValue("precursor:mass_tolerance_unit", "ppm");
    p.setValue("fragment:mass_tolerance", 20.0);
    p.setValue("fragment:mass_tolerance_unit", "ppm");
    p.setValue("modifications:fixed", vector<string>{});
    p.setValue("modifications:variable", vector<string>{});
    p.setValue("decoys", "ignore");
    p.setValue("peptide:min_size", 7);
    p.setValue("peptide:max_size", 40);
    p.setValue("peptide:missed_cleavages", 1);
    p.setValue("ions:add_b_ions", "false");
    p.setValue("ions:add_y_ions", "false");
    p.setValue("ions:add_c_ions", "true");
    p.setValue(z_ion_series, "true");
    algo.setParameters(p);
    vector<ProteinIdentification> prot_ids;
    PeptideIdentificationList pep_ids;
    auto ec = algo.search(spectra, fasta_db, prot_ids, pep_ids);
    TEST_EQUAL(ec == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
    std::map<std::string, PeptideHit> top_hits;
    for (PeptideIdentification& pid : pep_ids)
    {
      if (pid.getHits().empty()) continue;
      pid.sort();
      top_hits[pid.getHits()[0].getSequence().toUnmodifiedString()] = pid.getHits()[0];
    }
    return top_hits;
  };

  // (1) with z+1 ions, both peptides are identified and all their z+1 ions are matched.
  // z+1 ordinals ("z.3+") count for the longest ion series: z1..z(n-1) is one run longer
  // than c2..c(n-1) (the spectra have no c1).
  std::map<std::string, PeptideHit> zp1_hits = run_search("ions:add_zp1_ions");
  TEST_EQUAL(zp1_hits.size(), test_seqs.size())
  for (const auto& seq_str : test_seqs)
  {
    ABORT_IF(zp1_hits.count(seq_str) != 1)
    const PeptideHit& hit = zp1_hits[seq_str];
    const int n_suffix = static_cast<int>(seq_str.size()) - 1;
    TEST_EQUAL(static_cast<int>(hit.getMetaValue(Constants::UserParam::MATCHED_SUFFIX_IONS)), n_suffix)
    TEST_EQUAL(static_cast<int>(hit.getMetaValue(Constants::UserParam::LONGEST_PEPTIDE_ION_SEQUENCE)), n_suffix)
    Size zp1_annotations = 0;
    for (const auto& pa : hit.getPeakAnnotations())
    {
      if (StringUtils::hasPrefix(pa.annotation, "z.")) ++zp1_annotations;
    }
    TEST_EQUAL(zp1_annotations, static_cast<Size>(n_suffix))
  }

  // (2) ProSE's z ions (y - NH3) miss every z+1 peak; the c ions alone still identify a peptide
  std::map<std::string, PeptideHit> z_hits = run_search("ions:add_z_ions");
  TEST_FALSE(z_hits.empty())
  for (const auto& [seq_str, hit] : z_hits)
  {
    TEST_EQUAL(static_cast<int>(hit.getMetaValue(Constants::UserParam::MATCHED_SUFFIX_IONS)), 0)
  }
}
END_SECTION

START_SECTION(([EXTRA] ions:by_activation scores electron-activated spectra with c/z+1 ions))
{
  // With the default ion series (b/y), ions:by_activation (default on) adds c and z+1 ions for
  // the ETD spectrum only; the HCD spectrum is scored with b/y ions alone, so its c/z+1 peaks
  // stay unannotated.
  vector<FASTAFile::FASTAEntry> fasta_db = {
    {"P01", "Test", "MSDEREKVLGFHQRMPNASTICYWDLKEGFVRTHQPSANLDIKCMYKWTE"
                    "RHASGDFLKPIVEQNCTMYRGWSADELKHPFNQGTICMSYREWDAVLKPH"},
  };
  PeakMap spectra = build_etd_hcd_spectra_();

  ProSEAlgorithm algo;
  configure_by_activation_params_(algo, true);
  vector<ProteinIdentification> prot_ids;
  PeptideIdentificationList pep_ids;
  TEST_EQUAL(algo.search(spectra, fasta_db, prot_ids, pep_ids) == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  std::map<std::string, PeptideHit> hits = top_hits_by_spectrum_(pep_ids);
  ABORT_IF(hits.count("spectrum=0") != 1 || hits.count("spectrum=1") != 1)

  const PeptideHit& etd_hit = hits["spectrum=0"];
  TEST_STRING_EQUAL(etd_hit.getSequence().toUnmodifiedString(), "VLGFHQR")
  TEST_EQUAL(static_cast<int>(etd_hit.getMetaValue(Constants::UserParam::MATCHED_SUFFIX_IONS)), 6)
  TEST_EQUAL(count_annotations_(etd_hit, "z."), 6)

  const PeptideHit& hcd_hit = hits["spectrum=1"];
  TEST_STRING_EQUAL(hcd_hit.getSequence().toUnmodifiedString(), "THQPSANLDIK")
  TEST_EQUAL(count_annotations_(hcd_hit, "y") > 0, true)
  TEST_EQUAL(count_annotations_(hcd_hit, "c"), 0)
  TEST_EQUAL(count_annotations_(hcd_hit, "z."), 0)

  // switched off, the ETD spectrum is scored with b/y ions only and none of its peaks match
  PeakMap spectra_off = build_etd_hcd_spectra_();
  ProSEAlgorithm algo_off;
  configure_by_activation_params_(algo_off, false);
  vector<ProteinIdentification> prot_ids_off;
  PeptideIdentificationList pep_ids_off;
  TEST_EQUAL(algo_off.search(spectra_off, fasta_db, prot_ids_off, pep_ids_off) == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  std::map<std::string, PeptideHit> hits_off = top_hits_by_spectrum_(pep_ids_off);
  TEST_EQUAL(hits_off.count("spectrum=0"), 0)
  TEST_EQUAL(hits_off.count("spectrum=1"), 1)
}
END_SECTION

START_SECTION(([EXTRA] ions:by_activation selects the candidates of other spectra with their ion series alone))
{
  // Only one candidate per spectrum is scored. For the HCD spectrum it must be THQPSANLDIK, as when
  // the spectrum is searched alone, also when an ETD spectrum in the same run makes the index hold
  // c and z+1 ions: against those, NDSIQLHTAPK matches more peaks.
  vector<FASTAFile::FASTAEntry> fasta_db = {
    {"P01", "Test", "MSDEREKVLGFHQRMPNASTICYWDLKEGFVRTHQPSANLDIKCMYKWTE"
                    "RHASGDFLKPIVEQNCTMYRGWSADELKHPFNQGTICMSYREWDAVLKPH"},
    {"P02", "Competitor", "MSGRNDSIQLHTAPKWEAGR"},
  };
  ProSEAlgorithm algo;
  configure_by_activation_params_(algo, true);
  Param p = algo.getParameters();
  p.setValue("scoring:max_candidates_per_spectrum", 1);
  algo.setParameters(p);

  PeakMap hcd_alone;
  hcd_alone.addSpectrum(build_displacement_hcd_spectrum_());
  vector<ProteinIdentification> prot_ids;
  PeptideIdentificationList pep_ids;
  TEST_EQUAL(algo.search(hcd_alone, fasta_db, prot_ids, pep_ids) == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  std::map<std::string, PeptideHit> alone = top_hits_by_spectrum_(pep_ids);
  ABORT_IF(alone.count("spectrum=hcd") != 1)
  TEST_STRING_EQUAL(alone["spectrum=hcd"].getSequence().toUnmodifiedString(), "THQPSANLDIK")

  PeakMap mixed = build_etd_hcd_spectra_();
  PeakMap run;
  run.addSpectrum(mixed[0]); // ETD spectrum of VLGFHQR
  run.addSpectrum(build_displacement_hcd_spectrum_());
  vector<ProteinIdentification> prot_ids_mixed;
  PeptideIdentificationList pep_ids_mixed;
  TEST_EQUAL(algo.search(run, fasta_db, prot_ids_mixed, pep_ids_mixed) == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  std::map<std::string, PeptideHit> hits = top_hits_by_spectrum_(pep_ids_mixed);
  ABORT_IF(hits.count("spectrum=0") != 1)
  TEST_STRING_EQUAL(hits["spectrum=0"].getSequence().toUnmodifiedString(), "VLGFHQR")
  TEST_EQUAL(hits.count("spectrum=hcd"), 1)
  ABORT_IF(hits.count("spectrum=hcd") != 1)
  TEST_STRING_EQUAL(hits["spectrum=hcd"].getSequence().toUnmodifiedString(), "THQPSANLDIK")
  TEST_REAL_SIMILAR(hits["spectrum=hcd"].getScore(), alone["spectrum=hcd"].getScore())
}
END_SECTION

START_SECTION(([EXTRA] ions:by_activation leaves a prepared context unchanged))
{
  // prepareContext(fasta_db) does not know the spectra, so its index holds the configured b/y ions
  // only. search() must not change the context (concurrent searches may share it): for the ETD
  // spectrum it builds a temporary index with c and z+1 ions. prepareContext(fasta_db, true)
  // prepares a context that has them.
  vector<FASTAFile::FASTAEntry> fasta_db = {
    {"P01", "Test", "MSDEREKVLGFHQRMPNASTICYWDLKEGFVRTHQPSANLDIKCMYKWTE"
                    "RHASGDFLKPIVEQNCTMYRGWSADELKHPFNQGTICMSYREWDAVLKPH"},
  };
  ProSEAlgorithm algo;
  configure_by_activation_params_(algo, true);
  ProSEAlgorithm::SearchContext ctx = algo.prepareContext(fasta_db);
  TEST_EQUAL(ctx.electron_ions, false)
  const Size fragments_before = ctx.fragment_index.getNumFragments();

  PeakMap spectra = build_etd_hcd_spectra_();
  vector<ProteinIdentification> prot_ids;
  PeptideIdentificationList pep_ids;
  TEST_EQUAL(algo.search(spectra, ctx, prot_ids, pep_ids) == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  TEST_EQUAL(ctx.electron_ions, false)
  TEST_EQUAL(ctx.fragment_index.getNumFragments(), fragments_before)
  std::map<std::string, PeptideHit> hits = top_hits_by_spectrum_(pep_ids);
  ABORT_IF(hits.count("spectrum=0") != 1)
  TEST_STRING_EQUAL(hits["spectrum=0"].getSequence().toUnmodifiedString(), "VLGFHQR")
  TEST_EQUAL(count_annotations_(hits["spectrum=0"], "z."), 6)

  ProSEAlgorithm::SearchContext electron_ctx = algo.prepareContext(fasta_db, true);
  TEST_EQUAL(electron_ctx.electron_ions, true)
  TEST_EQUAL(electron_ctx.fragment_index.getNumFragments() > fragments_before, true)
}
END_SECTION

START_SECTION(([EXTRA] ions:by_activation gives each file of a multi-file search the results it gets alone))
{
  // An HCD file and an ETD file searched together, in both orders, without and with chunks
  // (database:chunk_size). The ETD file makes the index hold c and z+1 ions. The HCD spectrum is the
  // one above: matched against these ions, NDSIQLHTAPK (in the same chunk) would displace
  // THQPSANLDIK. Each file must get the top hit it gets alone.
  vector<FASTAFile::FASTAEntry> fasta_db = {
    {"P01", "Test", "MSDEREKTHQPSANLDIKCMYKWTERNDSIQLHTAPKWEAGR"},
    {"P02", "Test", "MSDEREKVLGFHQRMPNASTICYWDLKEGFVR"},
  };
  PeakMap etd_spectra, hcd_spectra;
  etd_spectra.addSpectrum(build_etd_hcd_spectra_()[0]);
  hcd_spectra.addSpectrum(build_displacement_hcd_spectrum_());
  std::string etd_file, hcd_file;
  NEW_TMP_FILE(etd_file)
  etd_file += ".mzML";
  NEW_TMP_FILE(hcd_file)
  hcd_file += ".mzML";
  FileHandler().storeExperiment(etd_file, etd_spectra, {FileTypes::MZML});
  FileHandler().storeExperiment(hcd_file, hcd_spectra, {FileTypes::MZML});

  ProSEAlgorithm algo;
  configure_by_activation_params_(algo, true);
  Param p = algo.getParameters();
  p.setValue("scoring:max_candidates_per_spectrum", 1);
  algo.setParameters(p);
  const ProSEAlgorithm::SearchContext electron_ctx = algo.prepareContext(fasta_db, true);
  const Size electron_fragments = electron_ctx.fragment_index.getNumFragments();
  Size chunked_peptides = 0, chunked_fragments = 0;
  for (const auto& protein : fasta_db)
  {
    const auto chunk = algo.prepareContext(vector<FASTAFile::FASTAEntry> {protein}, true);
    chunked_peptides += chunk.fragment_index.getPeptides().size();
    chunked_fragments += chunk.fragment_index.getNumFragments();
  }

  // the top hit of each file searched alone
  p.setValue("annotate:local_fragment_evidence", "true");
  algo.setParameters(p);
  auto search_alone = [&algo, &fasta_db](PeakMap alone)
  {
    vector<ProteinIdentification> prot_ids;
    PeptideIdentificationList pep_ids;
    algo.search(alone, fasta_db, prot_ids, pep_ids);
    return top_hits_by_spectrum_(pep_ids);
  };
  const std::map<std::string, PeptideHit> hcd_alone = search_alone(hcd_spectra);
  const std::map<std::string, PeptideHit> etd_alone = search_alone(etd_spectra);
  ABORT_IF(hcd_alone.size() != 1 || etd_alone.size() != 1)
  TEST_STRING_EQUAL(hcd_alone.begin()->second.getSequence().toUnmodifiedString(), "THQPSANLDIK")
  TEST_STRING_EQUAL(etd_alone.begin()->second.getSequence().toUnmodifiedString(), "VLGFHQR")
  TEST_EQUAL(count_annotations_(etd_alone.begin()->second, "z."), 6)

  auto test_same_top_hit = [](PeptideIdentificationList& pep_ids, const std::map<std::string, PeptideHit>& alone)
  {
    std::map<std::string, PeptideHit> hits = top_hits_by_spectrum_(pep_ids);
    TEST_EQUAL(hits.size(), 1)
    if (hits.size() != 1) return;
    TEST_EQUAL(hits.begin()->second.getSequence(), alone.begin()->second.getSequence())
    TEST_REAL_SIMILAR(hits.begin()->second.getScore(), alone.begin()->second.getScore())
    // Local fragment evidence uses each file's own retained peak lists.
    for (const std::string& feature : {Constants::UserParam::CHANCE_MATCH_SURPRISE, Constants::UserParam::MASS_COMPETITION_EVIDENCE})
    {
      ABORT_IF(! hits.begin()->second.metaValueExists(feature) || ! alone.begin()->second.metaValueExists(feature))
      TEST_REAL_SIMILAR(static_cast<double>(hits.begin()->second.getMetaValue(feature)), static_cast<double>(alone.begin()->second.getMetaValue(feature)))
    }
  };

  for (int chunk_size : {0, 1})
  {
    p.setValue("database:chunk_size", chunk_size);
    algo.setParameters(p);
    auto hcd_first = algo.searchWithModificationAnalysis(vector<std::string>{hcd_file, etd_file}, fasta_db, vector<std::string>{}, "", false);
    auto etd_first = algo.searchWithModificationAnalysis(vector<std::string>{etd_file, hcd_file}, fasta_db, vector<std::string>{}, "", false);
    ABORT_IF(hcd_first.per_file.size() != 2 || etd_first.per_file.size() != 2)
    for (const auto* res : {&hcd_first, &etd_first})
    {
      TEST_EQUAL(res->shared.chunked, chunk_size > 0)
      // Peptides shared between proteins are indexed once per index, hence once per chunk.
      TEST_EQUAL(res->shared.indexed_peptides, chunk_size > 0 ? chunked_peptides : electron_ctx.fragment_index.getPeptides().size())
      TEST_EQUAL(res->shared.indexed_fragments, chunk_size > 0 ? chunked_fragments : electron_fragments)
    }
    test_same_top_hit(hcd_first.per_file[0].peptide_ids, hcd_alone);
    test_same_top_hit(etd_first.per_file[1].peptide_ids, hcd_alone);
    test_same_top_hit(hcd_first.per_file[1].peptide_ids, etd_alone);
    test_same_top_hit(etd_first.per_file[0].peptide_ids, etd_alone);
  }
}
END_SECTION

START_SECTION(([EXTRA] ions:by_activation rebuilds the index of a single file with the peptides its spectra reach))
{
  // One mzML file whose only electron-activated spectrum lies beyond the first 8 MiB, which the search of a single file
  // scans for an electron-based activation before it builds the index while the file is read (with more than one
  // thread). The index is then built without c and z+1 ions and rebuilt with them once the spectra are read. As the
  // single build at one thread, the rebuild holds only the peptides that the spectra reach, and the summary counts the
  // peptides and the fragments of the index that is searched (#11002). At 2 threads the first build does not wait for
  // the spectra (it holds every peptide), at 8 it does (it holds the peptides they reach).
  const vector<FASTAFile::FASTAEntry> fasta_db = {
    {"P01", "Test", "MSDEREKTHQPSANLDIKCMYKWTERNDSIQLHTAPKWEAGR"},
    {"P02", "Test", "MSDEREKVLGFHQRMPNASTICYWDLKEGFVR"},
  };
  // HCD spectra of noise at the precursor of THQPSANLDIK, stored uncompressed (the default; 16 bytes of base64 per peak),
  // then the ETD spectrum of VLGFHQR
  PeakMap spectra;
  std::mt19937 rng(11002);
  std::uniform_real_distribution<double> noise_mz(150.0, 1500.0);
  const double hcd_precursor_mz = AASequence::fromString("THQPSANLDIK").getMZ(2);
  for (Size s = 0; s < 600; ++s)
  {
    MSSpectrum spec;
    for (Size i = 0; i < 1000; ++i) { spec.emplace_back(noise_mz(rng), 0.5f); }
    spec.sortByPosition();
    spec.setMSLevel(2);
    spec.setRT(1.0 + static_cast<double>(s));
    Precursor prec;
    prec.setMZ(hcd_precursor_mz);
    prec.setCharge(2);
    prec.setActivationMethods({Precursor::ActivationMethod::HCD});
    spec.setPrecursors({prec});
    spec.setNativeID("spectrum=" + StringUtils::toStr(s));
    spectra.addSpectrum(std::move(spec));
  }
  MSSpectrum etd = build_etd_hcd_spectra_()[0];
  etd.setRT(1000.0);
  etd.setNativeID("spectrum=etd");
  spectra.addSpectrum(std::move(etd));
  std::string file;
  NEW_TMP_FILE_EXT(file, ".mzML") // registers the name with its extension: the 10 MB file is removed at the end
  FileHandler().storeExperiment(file, spectra, {FileTypes::MZML});
  // the preconditions: the first 8 MiB name no electron-based activation (the terms that ProSE looks for), the file does
  {
    const Size head_bytes = Size(8) << 20;
    TEST_TRUE(File::fileSize(file) > head_bytes)
    std::ifstream in(file, std::ios::binary);
    std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    const auto names_electron_activation = [](std::string_view part)
    {
      return part.find("MS:1000250") != std::string_view::npos || part.find("MS:1000598") != std::string_view::npos
             || part.find("MS:1003182") != std::string_view::npos || part.find("MS:1002631") != std::string_view::npos;
    };
    TEST_FALSE(names_electron_activation(std::string_view(text).substr(0, head_bytes)))
    TEST_TRUE(names_electron_activation(text))
  }

  ProSEAlgorithm algo;
  configure_by_activation_params_(algo, true);
  Param p = algo.getParameters();
  p.setValue("rescore", "false");
  algo.setParameters(p);
  // the peptides of the database, against which the restriction shows
  const Size all_peptides = algo.prepareContext(fasta_db, true).fragment_index.getPeptides().size();

  struct IndexedSearch
  {
    Size peptides = 0;
    Size fragments = 0;
    Size rebuilds = 0; // of the index, with c and z+1 ions
    std::map<std::string, PeptideHit> hits;
  };
  const auto search_file = [&](int threads)
  {
    IndexedSearch result;
    std::vector<ProgressEvent> events;
    algo.setLogger(new RecordingProgressLogger(events));
    {
      ScopedOpenMPThreads scoped(threads);
      ProSEAlgorithm::MultiFileSearchResult res = algo.searchWithModificationAnalysis(vector<std::string>{file}, fasta_db, vector<std::string>{}, "", false);
      TEST_EQUAL(res.per_file.size(), 1)
      if (res.per_file.size() == 1)
      {
        TEST_TRUE(res.per_file[0].exit_code == ProSEAlgorithm::ExitCodes::EXECUTION_OK)
        result.hits = top_hits_by_spectrum_(res.per_file[0].peptide_ids);
      }
      TEST_FALSE(res.shared.chunked)
      result.peptides = res.shared.indexed_peptides;
      result.fragments = res.shared.indexed_fragments;
    }
    algo.setLogType(ProgressLogger::NONE); // the events end here
    result.rebuilds = static_cast<Size>(std::count_if(events.begin(), events.end(), [](const ProgressEvent& e)
      { return e.kind == 's' && e.label == "Building fragment index with c and z+1 ions..."; }));
    return result;
  };

  // one thread: the spectra are read first, and one index is built, with c and z+1 ions, of the peptides they reach
  const IndexedSearch one_thread = search_file(1);
  TEST_EQUAL(one_thread.rebuilds, 0)
  TEST_TRUE(one_thread.peptides > 0 && one_thread.peptides < all_peptides)
  ABORT_IF(one_thread.hits.count("spectrum=etd") != 1)
  const PeptideHit& etd_hit = one_thread.hits.at("spectrum=etd");
  TEST_STRING_EQUAL(etd_hit.getSequence().toUnmodifiedString(), "VLGFHQR")
  TEST_EQUAL(count_annotations_(etd_hit, "z."), 6)

  for (int threads : {2, 8})
  {
    const IndexedSearch threaded = search_file(threads);
    // The background read usually takes longer than the steps before the build; if it ends first, the index is built
    // once, as at one thread.
    STATUS("threads " << threads << ": " << threaded.rebuilds << " rebuild(s) of the index with c and z+1 ions")
    TEST_TRUE(threaded.rebuilds <= 1)
    TEST_EQUAL(threaded.peptides, one_thread.peptides)
    TEST_EQUAL(threaded.fragments, one_thread.fragments)
    ABORT_IF(threaded.hits.count("spectrum=etd") != 1)
    TEST_EQUAL(threaded.hits.at("spectrum=etd").getSequence(), etd_hit.getSequence())
    TEST_REAL_SIMILAR(threaded.hits.at("spectrum=etd").getScore(), etd_hit.getScore())
  }
}
END_SECTION

START_SECTION(([EXTRA] Ion mobility annotation))
{
  // Create a small protein database
  vector<FASTAFile::FASTAEntry> fasta_db = {
    {"P01", "Test", "MSDEREKVLGFHQRMPNASTICYWDLKEGFVRTHQPSANLDIKCMYKWTE"
                    "RHASGDFLKPIVEQNCTMYRGWSADELKHPFNQGTICMSYREWDAVLKPH"},
  };

  TheoreticalSpectrumGenerator tsg;
  Param tsg_param = tsg.getParameters();
  tsg_param.setValue("add_first_prefix_ion", "true");
  tsg_param.setValue("add_metainfo", "true");
  tsg.setParameters(tsg_param);

  // Generate spectra with drift times set (simulating DDA-PASEF)
  vector<string> test_seqs = {"VLGFHQR", "EGFVRTHQPSANLDIK"};
  vector<double> test_ims = {0.85, 1.12}; // 1/K0 values

  PeakMap spectra;
  double rt = 100.0;
  for (Size i = 0; i < test_seqs.size(); ++i)
  {
    AASequence seq = AASequence::fromString(test_seqs[i]);
    int charge = 2;
    MSSpectrum spec;
    tsg.getSpectrum(spec, seq, 1, 1);
    spec.sortByPosition();
    spec.setMSLevel(2);
    spec.setRT(rt);
    rt += 1.0;

    // Set ion mobility (simulates BrukerTimsFile DDA-PASEF loading)
    spec.setDriftTime(test_ims[i]);
    spec.setDriftTimeUnit(DriftTimeUnit::VSSC);

    Precursor prec;
    prec.setMZ(seq.getMZ(charge));
    prec.setCharge(charge);
    spec.setPrecursors({prec});
    spec.setNativeID("spectrum=" + StringUtils::toStr(spectra.size()));

    spectra.addSpectrum(std::move(spec));
  }

  ProSEAlgorithm algo;
  Param p = algo.getParameters();
  p.setValue("precursor:mass_tolerance_lower", 10.0);
  p.setValue("precursor:mass_tolerance_upper", 10.0);
  p.setValue("precursor:mass_tolerance_unit", "ppm");
  p.setValue("fragment:mass_tolerance", 20.0);
  p.setValue("fragment:mass_tolerance_unit", "ppm");
  p.setValue("modifications:fixed", vector<string>{});
  p.setValue("modifications:variable", vector<string>{});
  p.setValue("decoys", "ignore");
  p.setValue("peptide:min_size", 7);
  p.setValue("peptide:max_size", 40);
  p.setValue("peptide:missed_cleavages", 1);
  algo.setParameters(p);

  vector<ProteinIdentification> prot_ids;
  PeptideIdentificationList pep_ids;
  auto ec = algo.search(spectra, fasta_db, prot_ids, pep_ids);

  TEST_EQUAL(ec == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  TEST_EQUAL(prot_ids.size(), 1)
  TEST_EQUAL(pep_ids.size(), 2) // one PSM per input spectrum

  // Verify IM annotation on every PeptideIdentification — both values must appear
  bool has_085 = false, has_112 = false;
  for (const auto& pid : pep_ids)
  {
    TEST_EQUAL(pid.metaValueExists(Constants::UserParam::IM), true)
    double im_val = pid.getMetaValue(Constants::UserParam::IM);
    TEST_TRUE(im_val > 0.0)
    if (fabs(im_val - 0.85) < 1e-6) has_085 = true;
    if (fabs(im_val - 1.12) < 1e-6) has_112 = true;
  }
  TEST_TRUE(has_085) // first spectrum's IM (0.85) found
  TEST_TRUE(has_112) // second spectrum's IM (1.12) found

  // Verify IM unit on ProteinIdentification
  TEST_EQUAL(prot_ids[0].metaValueExists(Constants::UserParam::IM), true)
  TEST_STRING_EQUAL(StringUtils::toStr(prot_ids[0].getMetaValue(Constants::UserParam::IM)), "1/K0")
}
END_SECTION

START_SECTION(([EXTRA] FAIMS compensation voltage annotation))
{
  // A FAIMS compensation voltage is the spectrum's drift time with unit FAIMS_COMPENSATION_VOLTAGE (as the
  // Thermo and mzML readers set it). It is written as FAIMS_CV, which the FAIMS-aware tools read, not as IM.
  vector<FASTAFile::FASTAEntry> fasta_db = {
    {"P01", "Test", "MSDEREKVLGFHQRMPNASTICYWDLKEGFVRTHQPSANLDIKCMYKWTE"
                    "RHASGDFLKPIVEQNCTMYRGWSADELKHPFNQGTICMSYREWDAVLKPH"},
  };

  TheoreticalSpectrumGenerator tsg;
  Param tsg_param = tsg.getParameters();
  tsg_param.setValue("add_first_prefix_ion", "true");
  tsg_param.setValue("add_metainfo", "true");
  tsg.setParameters(tsg_param);

  vector<string> test_seqs = {"VLGFHQR", "EGFVRTHQPSANLDIK"};
  vector<double> test_cvs = {-45.0, -65.0};

  PeakMap spectra;
  double rt = 100.0;
  for (Size i = 0; i < test_seqs.size(); ++i)
  {
    AASequence seq = AASequence::fromString(test_seqs[i]);
    int charge = 2;
    MSSpectrum spec;
    tsg.getSpectrum(spec, seq, 1, 1);
    spec.sortByPosition();
    spec.setMSLevel(2);
    spec.setRT(rt);
    rt += 1.0;
    spec.setDriftTime(test_cvs[i]);
    spec.setDriftTimeUnit(DriftTimeUnit::FAIMS_COMPENSATION_VOLTAGE);

    Precursor prec;
    prec.setMZ(seq.getMZ(charge));
    prec.setCharge(charge);
    spec.setPrecursors({prec});
    spec.setNativeID("spectrum=" + StringUtils::toStr(spectra.size()));

    spectra.addSpectrum(std::move(spec));
  }

  ProSEAlgorithm algo;
  Param p = algo.getParameters();
  p.setValue("precursor:mass_tolerance_lower", 10.0);
  p.setValue("precursor:mass_tolerance_upper", 10.0);
  p.setValue("precursor:mass_tolerance_unit", "ppm");
  p.setValue("fragment:mass_tolerance", 20.0);
  p.setValue("fragment:mass_tolerance_unit", "ppm");
  p.setValue("modifications:fixed", vector<string>{});
  p.setValue("modifications:variable", vector<string>{});
  p.setValue("decoys", "ignore");
  p.setValue("peptide:min_size", 7);
  p.setValue("peptide:max_size", 40);
  p.setValue("peptide:missed_cleavages", 1);
  algo.setParameters(p);

  vector<ProteinIdentification> prot_ids;
  PeptideIdentificationList pep_ids;
  auto ec = algo.search(spectra, fasta_db, prot_ids, pep_ids);

  TEST_EQUAL(ec == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  TEST_EQUAL(prot_ids.size(), 1)
  TEST_EQUAL(pep_ids.size(), 2)

  bool has_45 = false, has_65 = false;
  for (const auto& pid : pep_ids)
  {
    TEST_FALSE(pid.metaValueExists(Constants::UserParam::IM))
    TEST_TRUE(pid.metaValueExists(Constants::UserParam::FAIMS_CV))
    const double cv = pid.getMetaValue(Constants::UserParam::FAIMS_CV);
    if (fabs(cv + 45.0) < 1e-6) has_45 = true;
    if (fabs(cv + 65.0) < 1e-6) has_65 = true;
  }
  TEST_TRUE(has_45)
  TEST_TRUE(has_65)

  // No ion mobility values, so no IM unit on the run
  TEST_FALSE(prot_ids[0].metaValueExists(Constants::UserParam::IM))
}
END_SECTION

START_SECTION(([EXTRA] Edge cases - empty inputs))
{
  // Empty spectra
  {
    PeakMap empty_spectra;
    vector<FASTAFile::FASTAEntry> fasta_db = {{"P01", "Test", "MSDEREKVLGFHQR"}};

    ProSEAlgorithm algo;
    Param p = algo.getParameters();
    p.setValue("decoys", "ignore");
    algo.setParameters(p);

    vector<ProteinIdentification> prot_ids;
    PeptideIdentificationList pep_ids;
    auto ec = algo.search(empty_spectra, fasta_db, prot_ids, pep_ids);
    TEST_EQUAL(ec == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
    TEST_EQUAL(pep_ids.size(), 0)
  }

  // Empty FASTA database: FragmentIndex does not handle empty databases gracefully,
  // so we skip this edge case (it would crash in FragmentIndex::build).
  // This is an existing limitation, not specific to the in-memory overload.
}
END_SECTION

START_SECTION(([EXTRA] Stop codons in the database: a trailing one is removed, an inner one does not abort the search))
{
  // Sequences translated from genomes (e.g. SGD's yeast database) end with a stop codon ('*'), and
  // a few contain one. P02's VLGFHQ*R has the precursor mass and fragments of VLGFHQR: it used to
  // be indexed, and scoring it aborted the search, because AASequence parses '*' as a weightless
  // X. DIVSAGSLYL, the C-terminal peptide of P03, is only searchable without the stop codon.
  vector<FASTAFile::FASTAEntry> fasta_db = {
    {"P01", "Test", "MSDEREKVLGFHQRMPNASTICYWDLKEGFVRTHQPSANLDIK*"},
    {"P02", "Test", "MSTEKVLGFHQ*RGWSADEK*"},
    {"P03", "Test", "MDSTEKLIHRDIVSAGSLYL*"},
  };

  TheoreticalSpectrumGenerator tsg;
  Param tsg_param = tsg.getParameters();
  tsg_param.setValue("add_first_prefix_ion", "true");
  tsg.setParameters(tsg_param);

  PeakMap spectra;
  for (const std::string seq_str : {"VLGFHQR", "DIVSAGSLYL"})
  {
    const AASequence seq = AASequence::fromString(seq_str);
    MSSpectrum spec;
    tsg.getSpectrum(spec, seq, 1, 1);
    spec.sortByPosition();
    spec.setMSLevel(2);
    spec.setRT(100.0 + spectra.size());
    Precursor prec;
    prec.setMZ(seq.getMZ(2));
    prec.setCharge(2);
    spec.setPrecursors({prec});
    spec.setNativeID("spectrum=" + StringUtils::toStr(spectra.size()));
    spectra.addSpectrum(std::move(spec));
  }

  ProSEAlgorithm algo;
  Param p = algo.getParameters();
  p.setValue("precursor:mass_tolerance_lower", 10.0);
  p.setValue("precursor:mass_tolerance_upper", 10.0);
  p.setValue("precursor:mass_tolerance_unit", "ppm");
  p.setValue("fragment:mass_tolerance", 20.0);
  p.setValue("fragment:mass_tolerance_unit", "ppm");
  p.setValue("modifications:fixed", vector<string>{});
  p.setValue("modifications:variable", vector<string>{});
  p.setValue("decoys", "ignore");
  p.setValue("peptide:min_size", 7);
  p.setValue("peptide:max_size", 40);
  p.setValue("peptide:missed_cleavages", 1);
  algo.setParameters(p);

  vector<ProteinIdentification> prot_ids;
  PeptideIdentificationList pep_ids;
  auto ec = algo.search(spectra, fasta_db, prot_ids, pep_ids);
  TEST_EQUAL(ec == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)

  std::map<std::string, const PeptideHit*> top_hits;
  for (PeptideIdentification& pid : pep_ids)
  {
    pid.sort();
    for (const PeptideHit& hit : pid.getHits())
    {
      TEST_EQUAL(hit.getSequence().toString().find('X'), std::string::npos)
    }
    if (!pid.getHits().empty()) top_hits[pid.getHits()[0].getSequence().toString()] = &pid.getHits()[0];
  }
  TEST_EQUAL(top_hits.size(), 2)
  TEST_EQUAL(top_hits.count("VLGFHQR"), 1)
  ABORT_IF(top_hits.count("DIVSAGSLYL") != 1)
  const std::vector<PeptideEvidence>& evidences = top_hits["DIVSAGSLYL"]->getPeptideEvidences();
  ABORT_IF(evidences.size() != 1)
  TEST_STRING_EQUAL(evidences[0].getProteinAccession(), "P03")
  TEST_EQUAL(evidences[0].getAAAfter(), PeptideEvidence::C_TERMINAL_AA)
}
END_SECTION

START_SECTION((ExitCodes search(const std::string &, const std::string &, std::vector<ProteinIdentification> &, PeptideIdentificationList &) const))
{
  // The single-file (file-path) search applies protein-level picked FDR, because a single
  // input file IS a complete experiment. This locks the valid single-file protein-FDR path
  // that the ProSE TOPP tool relies on for 1-input runs (see the single-file block in ProSE.cpp).
  std::vector<FASTAFile::FASTAEntry> fasta_db;
  PeakMap spectra;
  buildSyntheticProteinFDRData(fasta_db, spectra);
  TEST_TRUE(spectra.size() > 500)

  std::string tmp_mzml;
  NEW_TMP_FILE(tmp_mzml)
  tmp_mzml += ".mzML";
  FileHandler().storeExperiment(tmp_mzml, spectra, {FileTypes::MZML});
  std::string tmp_fasta;
  NEW_TMP_FILE(tmp_fasta)
  tmp_fasta += ".fasta";
  FASTAFile().store(tmp_fasta, fasta_db);

  ProSEAlgorithm algo;
  Param p = algo.getParameters();
  p.setValue("precursor:mass_tolerance_lower", 500.0);
  p.setValue("precursor:mass_tolerance_upper", 500.0);
  p.setValue("precursor:mass_tolerance_unit", "Da");
  p.setValue("fragment:mass_tolerance", 20.0);
  p.setValue("fragment:mass_tolerance_unit", "ppm");
  p.setValue("modifications:fixed", std::vector<std::string>{"Carbamidomethyl (C)"});
  p.setValue("decoys", "generate");
  p.setValue("FDR:PSM", 0.05);
  p.setValue("FDR:protein", 0.5);   // lenient: keep proteins but exercise the picked-FDR path
  p.setValue("rescore", "false"); // ProSE's own scores and FDR (the rescoring has its own section)
  algo.setParameters(p);

  std::vector<ProteinIdentification> prot_ids;
  PeptideIdentificationList pep_ids;
  auto ec = algo.search(tmp_mzml, tmp_fasta, prot_ids, pep_ids);
  TEST_EQUAL(ec == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  TEST_EQUAL(prot_ids.size(), 1)
  TEST_TRUE(prot_ids[0].getHits().size() > 0)

  // Protein FDR ran: picked-protein FDR + cleanup removes the decoy proteins from the report.
  Size decoy_proteins = 0;
  for (const auto& ph : prot_ids[0].getHits())
  {
    if (ph.getAccession().rfind("DECOY_", 0) == 0) { ++decoy_proteins; }
  }
  TEST_EQUAL(decoy_proteins, 0)

  // The FDR-filtered result must be a valid idXML: storing throws on dangling protein
  // references (groups or peptide evidence pointing at removed decoy proteins).
  std::string tmp_out;
  NEW_TMP_FILE(tmp_out)
  tmp_out += ".idXML";
  FileHandler().storeIdentifications(tmp_out, prot_ids, pep_ids, {FileTypes::IDXML});
  std::vector<ProteinIdentification> rprot;
  PeptideIdentificationList rpep;
  FileHandler().loadIdentifications(tmp_out, rprot, rpep, {FileTypes::IDXML});
  TEST_EQUAL(rprot.size(), 1)
  Size reloaded_decoys = 0;
  for (const auto& ph : rprot[0].getHits()) { if (ph.getAccession().rfind("DECOY_", 0) == 0) { ++reloaded_decoys; } }
  TEST_EQUAL(reloaded_decoys, 0)
}
END_SECTION

START_SECTION(([EXTRA] file-based single-file search retains decoys when protein FDR is OFF))
{
  // Decoy reporting is tied to protein-level FDR, NOT to PSM-level FDR. With FDR:protein==0
  // the single-file (file-path) search must RETAIN decoys after PSM filtering: they are the
  // intermediate evidence a later/global protein FDR or cross-file merge needs. (FDR:protein>0
  // finalizes and removes them — see the section above.) This pins the decoupling of PSM-level
  // FDR from decoy removal.
  std::vector<FASTAFile::FASTAEntry> fasta_db;
  PeakMap spectra;
  buildSyntheticProteinFDRData(fasta_db, spectra);

  std::string tmp_mzml;
  NEW_TMP_FILE(tmp_mzml)
  tmp_mzml += ".mzML";
  FileHandler().storeExperiment(tmp_mzml, spectra, {FileTypes::MZML});
  std::string tmp_fasta;
  NEW_TMP_FILE(tmp_fasta)
  tmp_fasta += ".fasta";
  FASTAFile().store(tmp_fasta, fasta_db);

  ProSEAlgorithm algo;
  Param p = algo.getParameters();
  p.setValue("precursor:mass_tolerance_lower", 500.0);
  p.setValue("precursor:mass_tolerance_upper", 500.0);
  p.setValue("precursor:mass_tolerance_unit", "Da");
  p.setValue("fragment:mass_tolerance", 20.0);
  p.setValue("fragment:mass_tolerance_unit", "ppm");
  p.setValue("modifications:fixed", std::vector<std::string>{"Carbamidomethyl (C)"});
  p.setValue("decoys", "generate");
  p.setValue("FDR:PSM", 0.5);       // PSM filtering ON (lenient, so decoys survive the q-value cut) ...
  p.setValue("FDR:protein", 0.0);   // ... but protein FDR OFF -> decoys must be retained
  p.setValue("rescore", "false"); // ProSE's own scores and FDR (the rescoring has its own section)
  algo.setParameters(p);

  std::vector<ProteinIdentification> prot_ids;
  PeptideIdentificationList pep_ids;
  auto ec = algo.search(tmp_mzml, tmp_fasta, prot_ids, pep_ids);
  TEST_EQUAL(ec == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  TEST_EQUAL(prot_ids.size(), 1)

  // Decoy proteins survive (no protein-FDR finalization happened).
  Size decoy_proteins = 0;
  for (const auto& ph : prot_ids[0].getHits())
  {
    if (ph.getAccession().rfind("DECOY_", 0) == 0) { ++decoy_proteins; }
  }
  TEST_TRUE(decoy_proteins > 0)

  // Decoy PSMs survive PSM-level FDR filtering (PSM FDR annotates + filters, never strips decoys).
  Size decoy_psms = 0;
  for (const auto& pid : pep_ids)
  {
    for (const auto& hit : pid.getHits())
    {
      if (hit.metaValueExists("target_decoy")
          && hit.getMetaValue("target_decoy").toString().find("decoy") != std::string::npos) { ++decoy_psms; }
    }
  }
  TEST_TRUE(decoy_psms > 0)

  // The decoy-retaining result is still valid idXML (stores + reloads).
  std::string tmp_out;
  NEW_TMP_FILE(tmp_out)
  tmp_out += ".idXML";
  FileHandler().storeIdentifications(tmp_out, prot_ids, pep_ids, {FileTypes::IDXML});
  std::vector<ProteinIdentification> rprot;
  PeptideIdentificationList rpep;
  FileHandler().loadIdentifications(tmp_out, rprot, rpep, {FileTypes::IDXML});
  TEST_EQUAL(rprot.size(), 1)
}
END_SECTION

START_SECTION(([EXTRA] in-memory search applies PSM-level FDR only, never protein FDR))
{
  // Per-file / multi-file searches must NOT apply protein FDR: FDR does not compose across
  // runs, so picked-protein FDR is valid only on a COMPLETE set (a single file, or the merged
  // aggregate). This pins the "PSM-only" contract of the in-memory search() overload used by
  // the multi-file wrapper — applying protein FDR per file would inflate the combined FDR.
  std::vector<FASTAFile::FASTAEntry> fasta_db;
  PeakMap spectra;
  buildSyntheticProteinFDRData(fasta_db, spectra);

  ProSEAlgorithm algo;
  Param p = algo.getParameters();
  p.setValue("precursor:mass_tolerance_lower", 500.0);
  p.setValue("precursor:mass_tolerance_upper", 500.0);
  p.setValue("precursor:mass_tolerance_unit", "Da");
  p.setValue("fragment:mass_tolerance", 20.0);
  p.setValue("fragment:mass_tolerance_unit", "ppm");
  p.setValue("modifications:fixed", std::vector<std::string>{"Carbamidomethyl (C)"});
  p.setValue("decoys", "generate");
  p.setValue("FDR:PSM", 0.0);       // no PSM filtering, so decoys are retained...
  p.setValue("FDR:protein", 0.5);   // ...and this overload must NOT remove them via protein FDR
  p.setValue("rescore", "false"); // ProSE's own scores and FDR (the rescoring has its own section)
  algo.setParameters(p);

  std::vector<ProteinIdentification> prot_ids;
  PeptideIdentificationList pep_ids;
  auto ec = algo.search(spectra, fasta_db, prot_ids, pep_ids);
  TEST_EQUAL(ec == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  TEST_EQUAL(prot_ids.size(), 1)

  // Protein FDR was NOT applied by this overload: decoy proteins survive (picked-protein FDR
  // would have removed them). That is the multi-file/per-file path's intended contract.
  Size decoy_proteins = 0;
  for (const auto& ph : prot_ids[0].getHits())
  {
    if (ph.getAccession().rfind("DECOY_", 0) == 0) { ++decoy_proteins; }
  }
  TEST_TRUE(decoy_proteins > 0)
}
END_SECTION

START_SECTION(([EXTRA] in-memory search retains decoys after PSM-level FDR filtering))
{
  // PSM-level FDR must NOT remove decoys (decoupled from decoy removal): the in-memory search()
  // overload produces per-file/multi-file results that a later protein FDR or cross-file merge
  // relies on having decoys for. With FDR:PSM>0 and FDR:protein==0, decoy PSMs that pass the
  // q-value threshold are retained (previously they were stripped here).
  std::vector<FASTAFile::FASTAEntry> fasta_db;
  PeakMap spectra;
  buildSyntheticProteinFDRData(fasta_db, spectra);

  ProSEAlgorithm algo;
  Param p = algo.getParameters();
  p.setValue("precursor:mass_tolerance_lower", 500.0);
  p.setValue("precursor:mass_tolerance_upper", 500.0);
  p.setValue("precursor:mass_tolerance_unit", "Da");
  p.setValue("fragment:mass_tolerance", 20.0);
  p.setValue("fragment:mass_tolerance_unit", "ppm");
  p.setValue("modifications:fixed", std::vector<std::string>{"Carbamidomethyl (C)"});
  p.setValue("decoys", "generate");
  p.setValue("FDR:PSM", 0.5);       // PSM filtering ON (lenient) ...
  p.setValue("FDR:protein", 0.0);   // ... protein FDR OFF -> decoys retained
  p.setValue("rescore", "false"); // ProSE's own scores and FDR (the rescoring has its own section)
  algo.setParameters(p);

  std::vector<ProteinIdentification> prot_ids;
  PeptideIdentificationList pep_ids;
  auto ec = algo.search(spectra, fasta_db, prot_ids, pep_ids);
  TEST_EQUAL(ec == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  TEST_EQUAL(prot_ids.size(), 1)

  // Decoy PSMs survive PSM-level FDR (the contract this overload now pins).
  Size decoy_psms = 0;
  for (const auto& pid : pep_ids)
  {
    for (const auto& hit : pid.getHits())
    {
      if (hit.metaValueExists("target_decoy")
          && hit.getMetaValue("target_decoy").toString().find("decoy") != std::string::npos) { ++decoy_psms; }
    }
  }
  TEST_TRUE(decoy_psms > 0)
}
END_SECTION

START_SECTION((SearchResult searchWithModificationAnalysis(const std::string &, const std::string &, const std::string &) const))
{
  // A single input is a complete experiment: both single-file overloads apply FDR:protein as search(file) does
  // (protein inference, picked-protein FDR, decoys removed), after the modification analysis.
  std::vector<FASTAFile::FASTAEntry> fasta_db;
  PeakMap spectra;
  buildSyntheticProteinFDRData(fasta_db, spectra);
  std::string tmp_mzml;
  NEW_TMP_FILE(tmp_mzml)
  tmp_mzml += ".mzML";
  FileHandler().storeExperiment(tmp_mzml, spectra, {FileTypes::MZML});
  std::string tmp_fasta;
  NEW_TMP_FILE(tmp_fasta)
  tmp_fasta += ".fasta";
  FASTAFile().store(tmp_fasta, fasta_db);

  ProSEAlgorithm algo;
  Param p = algo.getParameters();
  p.setValue("precursor:mass_tolerance_lower", 500.0);
  p.setValue("precursor:mass_tolerance_upper", 500.0);
  p.setValue("precursor:mass_tolerance_unit", "Da");
  p.setValue("fragment:mass_tolerance", 20.0);
  p.setValue("fragment:mass_tolerance_unit", "ppm");
  p.setValue("modifications:fixed", std::vector<std::string>{"Carbamidomethyl (C)"});
  p.setValue("decoys", "generate");
  p.setValue("rescore", "false"); // ProSE's own FDR (the rescoring has its own section)
  p.setValue("FDR:PSM", 0.05);
  p.setValue("FDR:protein", 0.5);
  algo.setParameters(p);

  const auto accessions = [](const std::vector<ProteinIdentification>& runs)
  {
    std::vector<std::string> acc;
    for (const ProteinHit& hit : runs.at(0).getHits()) { acc.push_back(hit.getAccession() + "=" + std::to_string(hit.getScore())); }
    std::sort(acc.begin(), acc.end());
    return runs.at(0).getScoreType() + ":" + ListUtils::concatenate(acc, ",");
  };
  const auto matched = [](const PeptideIdentificationList& peptide_ids)
  {
    return static_cast<Size>(std::count_if(peptide_ids.begin(), peptide_ids.end(), [](const auto& pid) { return !pid.getHits().empty(); }));
  };
  const auto decoy_psms = [](const PeptideIdentificationList& peptide_ids)
  {
    Size n = 0;
    for (const auto& pid : peptide_ids) { for (const auto& hit : pid.getHits()) { n += hit.isDecoy(); } }
    return n;
  };
  std::vector<ProteinIdentification> prot_ids;
  PeptideIdentificationList pep_ids;
  TEST_EQUAL(algo.search(tmp_mzml, tmp_fasta, prot_ids, pep_ids) == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  TEST_EQUAL(decoy_psms(pep_ids), 0)
  TEST_EQUAL(prot_ids.at(0).getHits().size(), 10) // P01-P10

  ProSEAlgorithm::SearchResult from_file = algo.searchWithModificationAnalysis(tmp_mzml, tmp_fasta);
  TEST_EQUAL(from_file.exit_code == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  TEST_EQUAL(from_file.is_open_search, true)
  TEST_EQUAL(accessions(from_file.protein_ids), accessions(prot_ids))
  TEST_EQUAL(decoy_psms(from_file.peptide_ids), 0)
  // the statistics describe the returned identifications (after protein FDR)
  TEST_EQUAL(from_file.stats.decoy_psms, 0)
  TEST_EQUAL(from_file.stats.matched_spectra, matched(from_file.peptide_ids))

  PeakMap spectra_baseline = spectra; // the in-memory overload takes its spectra by non-const reference
  ProSEAlgorithm::SearchResult in_memory = algo.searchWithModificationAnalysis(spectra, fasta_db);
  TEST_EQUAL(in_memory.exit_code == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  TEST_EQUAL(accessions(in_memory.protein_ids), accessions(prot_ids))
  TEST_EQUAL(decoy_psms(in_memory.peptide_ids), 0)
  TEST_EQUAL(in_memory.stats.decoy_psms, 0)
  TEST_EQUAL(in_memory.stats.matched_spectra, matched(in_memory.peptide_ids))

  // The modification analysis runs before protein FDR, so its tables equal those of the same search
  // without FDR:protein, although the identifications differ (the baseline keeps the decoy PSMs).
  const auto tables = [](const ProSEAlgorithm::SearchResult& r)
  {
    const auto& dm = r.modification_analysis.delta_mass_stats;
    const auto& ptm = r.modification_analysis.ptm_stats;
    std::vector<std::string> rows;
    for (const auto& e : dm.entries)
    {
      std::ostringstream row;
      row << std::setprecision(10) << "dm " << e.delta_mass << ' ' << e.count << ' ' << e.unique_peptides << ' '
          << e.num_charge_states << ' ' << e.percentage << ' ' << e.mapped_modification;
      rows.push_back(row.str());
    }
    for (const auto& e : ptm.entries)
    {
      std::ostringstream row;
      row << std::setprecision(10) << "ptm " << e.name << ' ' << e.theoretical_mass << ' ' << e.observed_mass << ' '
          << e.count << ' ' << e.unique_peptides << ' ' << e.num_charge_states << ' ' << e.percentage << ' ' << e.target_residues;
      for (const auto& rc : e.residue_counts) { row << ' ' << rc.first << '=' << rc.second; }
      rows.push_back(row.str());
    }
    std::sort(rows.begin(), rows.end());
    std::ostringstream totals;
    totals << std::setprecision(10) << dm.total_psms << ' ' << dm.modified_psms << ' ' << dm.unmodified_psms << ' '
           << dm.mean_delta_mass << ' ' << dm.median_delta_mass << ' ' << ptm.total_modified_psms << ' '
           << ptm.unknown_modification_psms << ' ' << ptm.num_unique_modifications << '|';
    return totals.str() + ListUtils::concatenate(rows, ";");
  };
  p.setValue("FDR:protein", 0.0);
  ProSEAlgorithm baseline_algo;
  baseline_algo.setParameters(p);
  ProSEAlgorithm::SearchResult baseline_file = baseline_algo.searchWithModificationAnalysis(tmp_mzml, tmp_fasta);
  TEST_EQUAL(baseline_file.exit_code == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  TEST_TRUE(decoy_psms(baseline_file.peptide_ids) > 0)
  TEST_EQUAL(tables(from_file), tables(baseline_file))
  ProSEAlgorithm::SearchResult baseline_memory = baseline_algo.searchWithModificationAnalysis(spectra_baseline, fasta_db);
  TEST_EQUAL(baseline_memory.exit_code == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  TEST_TRUE(decoy_psms(baseline_memory.peptide_ids) > 0)
  TEST_EQUAL(tables(in_memory), tables(baseline_memory))
}
END_SECTION

START_SECTION((void setKeepPreFdrPsms(bool keep)))
{
  // The multi-file search returns the PSMs of each file from before FDR:PSM only when asked to, and only
  // those of that file: a snapshot left by an earlier search of the same object must not be handed out.
  std::vector<FASTAFile::FASTAEntry> fasta_db;
  PeakMap spectra;
  buildSyntheticProteinFDRData(fasta_db, spectra);
  std::string tmp_mzml;
  NEW_TMP_FILE(tmp_mzml)
  tmp_mzml += ".mzML";
  FileHandler().storeExperiment(tmp_mzml, spectra, {FileTypes::MZML});
  std::string tmp_fasta;
  NEW_TMP_FILE(tmp_fasta)
  tmp_fasta += ".fasta";
  FASTAFile().store(tmp_fasta, fasta_db);

  ProSEAlgorithm algo;
  Param p = algo.getParameters();
  p.setValue("precursor:mass_tolerance_lower", 500.0);
  p.setValue("precursor:mass_tolerance_upper", 500.0);
  p.setValue("precursor:mass_tolerance_unit", "Da");
  p.setValue("fragment:mass_tolerance", 20.0);
  p.setValue("fragment:mass_tolerance_unit", "ppm");
  p.setValue("modifications:fixed", std::vector<std::string>{"Carbamidomethyl (C)"});
  p.setValue("decoys", "generate");
  p.setValue("rescore", "false"); // ProSE's own FDR (the rescoring has its own section)
  p.setValue("FDR:PSM", 0.05);
  algo.setParameters(p);

  const auto decoy_psms = [](const PeptideIdentificationList& peptide_ids)
  {
    Size n = 0;
    for (const auto& pid : peptide_ids) { for (const auto& hit : pid.getHits()) { n += hit.isDecoy(); } }
    return n;
  };
  const std::vector<std::string> files = {tmp_mzml};

  // default: no copy
  ProSEAlgorithm::MultiFileSearchResult plain = algo.searchWithModificationAnalysis(files, tmp_fasta);
  ABORT_IF(plain.per_file.size() != 1)
  TEST_EQUAL(plain.per_file[0].exit_code == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  TEST_EQUAL(plain.per_file[0].pre_fdr_peptide_ids.empty(), true)

  // asked for: the PSMs before FDR:PSM, decoys included
  algo.setKeepPreFdrPsms(true);
  ProSEAlgorithm::MultiFileSearchResult kept = algo.searchWithModificationAnalysis(files, tmp_fasta);
  ABORT_IF(kept.per_file.size() != 1)
  TEST_EQUAL(kept.per_file[0].peptide_ids.size(), plain.per_file[0].peptide_ids.size())
  TEST_EQUAL(kept.per_file[0].pre_fdr_peptide_ids.size() >= kept.per_file[0].peptide_ids.size(), true)
  TEST_EQUAL(decoy_psms(kept.per_file[0].pre_fdr_peptide_ids) > 0, true)
  // oracle: the same file searched without FDR:PSM (search scores, not q-values; nothing filtered)
  const auto psms = [](const PeptideIdentificationList& peptide_ids)
  {
    std::vector<std::string> out;
    for (const auto& pid : peptide_ids)
    {
      for (const auto& hit : pid.getHits())
      {
        out.push_back(pid.getSpectrumReference() + " " + hit.getSequence().toString() + " " + std::to_string(hit.getScore()) + (hit.isDecoy() ? " decoy" : ""));
      }
    }
    std::sort(out.begin(), out.end());
    return out;
  };
  ProSEAlgorithm no_fdr;
  Param p0 = p;
  p0.setValue("FDR:PSM", 0.0);
  no_fdr.setParameters(p0);
  std::vector<ProteinIdentification> prot_0;
  PeptideIdentificationList pep_0;
  TEST_EQUAL(no_fdr.search(tmp_mzml, tmp_fasta, prot_0, pep_0) == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  TEST_EQUAL(psms(kept.per_file[0].pre_fdr_peptide_ids) == psms(pep_0), true)
  TEST_EQUAL(psms(kept.per_file[0].peptide_ids) == psms(pep_0), false) // FDR:PSM did change the result

  // a search of the same object with the copy on, then the copy off: the next result has no copy
  std::vector<ProteinIdentification> prot_ids;
  PeptideIdentificationList pep_ids;
  TEST_EQUAL(algo.search(spectra, fasta_db, prot_ids, pep_ids) == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  algo.setKeepPreFdrPsms(false);
  ProSEAlgorithm::MultiFileSearchResult after = algo.searchWithModificationAnalysis(files, tmp_fasta);
  ABORT_IF(after.per_file.size() != 1)
  TEST_EQUAL(after.per_file[0].exit_code == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  TEST_EQUAL(after.per_file[0].pre_fdr_peptide_ids.size(), 0)
}
END_SECTION

START_SECTION(([EXTRA] prepareContext + context-based search produces same IDs as single-shot search))
{
  // Build a tiny synthetic dataset where we know the search returns hits.
  // Then verify that:
  //   1. search(spectra, fasta_db, ...) (single-shot, builds index internally)
  //   2. prepareContext(fasta_db) + search(spectra, ctx, ...) (context reuse)
  // produce identical PSM counts (same internal pipeline).

  vector<FASTAFile::FASTAEntry> fasta_db = {
    {"P01", "Test01",
     "MSDEREKVLGFHQRMPNASTICYWDLKEGFVRTHQPSANLDIKCMYKWTE"
     "RHASGDFLKPIVEQNCTMYRGWSADELKHPFNQGTICMSYREWDAVLKPH"},
    {"P02", "Test02",
     "MKAILNHVGSTFREDWQCPYLKMISGDTFNHRVAWQECPLKYMTGISNHFR"
     "DVEWAQCPLKTMIYGSNHFRDVEWAQCPKLIMTGSYNHFRDVEWAQCKPLIM"},
  };

  // Generate spectra from a few tryptic peptides (closed search, perfect matches).
  ProteaseDigestion digester;
  digester.setEnzyme("Trypsin");
  digester.setMissedCleavages(1);

  ModifiedPeptideGenerator::MapToResidueType fixed_mods =
    ModifiedPeptideGenerator::getModifications({"Carbamidomethyl (C)"});

  TheoreticalSpectrumGenerator tsg;
  Param tsg_param = tsg.getParameters();
  tsg_param.setValue("add_first_prefix_ion", "true");
  tsg_param.setValue("add_metainfo", "true");
  tsg.setParameters(tsg_param);

  PeakMap spectra;
  double rt = 100.0;
  for (const auto& entry : fasta_db)
  {
    AASequence protein = AASequence::fromString(entry.sequence);
    vector<AASequence> peptides;
    digester.digest(protein, peptides, 7, 40);
    for (auto& pep : peptides)
    {
      ModifiedPeptideGenerator::applyFixedModifications(fixed_mods, pep);
      if (pep.size() < 8) continue;

      MSSpectrum spec;
      tsg.getSpectrum(spec, pep, 1, 1);
      spec.sortByPosition();
      if (spec.size() < 10) continue;

      spec.setMSLevel(2);
      spec.setRT(rt);
      rt += 0.1;

      Precursor prec;
      prec.setMZ(pep.getMZ(2));
      prec.setCharge(2);
      spec.setPrecursors({prec});
      spec.setNativeID("spectrum=" + StringUtils::toStr(spectra.size()));

      spectra.addSpectrum(std::move(spec));
    }
  }
  TEST_TRUE(spectra.size() > 5)

  ProSEAlgorithm algo;
  Param p = algo.getParameters();
  p.setValue("precursor:mass_tolerance_lower", 20.0);
  p.setValue("precursor:mass_tolerance_upper", 20.0);
  p.setValue("precursor:mass_tolerance_unit", "ppm");
  p.setValue("fragment:mass_tolerance", 20.0);
  p.setValue("fragment:mass_tolerance_unit", "ppm");
  p.setValue("modifications:fixed", vector<string>{"Carbamidomethyl (C)"});
  p.setValue("modifications:variable", vector<string>{});
  p.setValue("decoys", "ignore");
  algo.setParameters(p);

  // Path A: single-shot search (builds + tears down the index internally).
  PeakMap spectra_a = spectra; // search() preprocesses in place
  vector<ProteinIdentification> prot_a;
  PeptideIdentificationList pep_a;
  auto ec_a = algo.search(spectra_a, fasta_db, prot_a, pep_a);
  TEST_EQUAL(ec_a == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  TEST_TRUE(pep_a.size() > 0)

  // Path B: prepareContext + context-based search.
  PeakMap spectra_b = spectra;
  ProSEAlgorithm::SearchContext ctx = algo.prepareContext(fasta_db);
  TEST_EQUAL(ctx.fragment_index.isBuild(), true)
  vector<ProteinIdentification> prot_b;
  PeptideIdentificationList pep_b;
  auto ec_b = algo.search(spectra_b, ctx, prot_b, pep_b);
  TEST_EQUAL(ec_b == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)

  // Both paths must yield the same number of PSMs (the search engine itself is
  // deterministic when decoys are disabled).
  TEST_EQUAL(pep_a.size(), pep_b.size())

  // Compare top-hit sequences spectrum-by-spectrum: they should match exactly.
  TEST_EQUAL(prot_a.size(), prot_b.size())
  for (Size i = 0; i < pep_a.size(); ++i)
  {
    TEST_EQUAL(pep_a[i].getHits().empty(), pep_b[i].getHits().empty())
    if (!pep_a[i].getHits().empty() && !pep_b[i].getHits().empty())
    {
      TEST_STRING_EQUAL(pep_a[i].getHits()[0].getSequence().toString(),
                        pep_b[i].getHits()[0].getSequence().toString())
    }
  }

  // Reusing the same context for a second search must also work.
  PeakMap spectra_c = spectra;
  vector<ProteinIdentification> prot_c;
  PeptideIdentificationList pep_c;
  auto ec_c = algo.search(spectra_c, ctx, prot_c, pep_c);
  TEST_EQUAL(ec_c == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  TEST_EQUAL(pep_c.size(), pep_b.size())
}
END_SECTION

START_SECTION((MultiFileSearchResult searchWithModificationAnalysis(const std::vector<std::string>&, const std::vector<FASTAFile::FASTAEntry>&, const std::vector<std::string>&, const std::string&, bool) const))
{
  // Verify the multi-file in-memory FASTA overload validates input list lengths.
  ProSEAlgorithm algo;
  Param p = algo.getParameters();
  p.setValue("decoys", "ignore");
  algo.setParameters(p);

  vector<FASTAFile::FASTAEntry> fasta_db = {{"P01", "Test", "MSDEREKVLGFHQRMPNASTICYWDLK"}};
  vector<std::string> in_files = {"a.mzML", "b.mzML"};
  vector<std::string> mismatched_base_names = {"a"}; // wrong size

  TEST_EXCEPTION(Exception::InvalidParameter,
                 algo.searchWithModificationAnalysis(in_files, fasta_db, mismatched_base_names, ""))

  // Empty input file list returns INPUT_FILE_EMPTY (no exception).
  auto empty_res = algo.searchWithModificationAnalysis(std::vector<std::string>{}, fasta_db, std::vector<std::string>{}, "");
  TEST_EQUAL(empty_res.per_file.empty(), true)
  TEST_EQUAL(empty_res.aggregate.exit_code == ProSEAlgorithm::ExitCodes::INPUT_FILE_EMPTY, true)
}
END_SECTION

START_SECTION((MultiFileSearchResult searchWithModificationAnalysis(const std::vector<std::string>&, const std::string&, const std::vector<std::string>&, const std::string&, bool) const))
{
  // With several threads, the file-based searches read an mzML file on a helper thread while the
  // index is built (the multi-file search the next file while the current one is searched), in
  // chunks of spectra parsed in parallel. Two files with MS1 spectra between the MS2 spectra and a
  // chromatogram, the first one indexed: each must get exactly the PSMs of the in-memory search of
  // its MS2 spectra, read with FileHandler: from search(file) those of search(spectra, ...), from the
  // multi-file search those of searchWithModificationAnalysis(spectra, ...), which, like it, also
  // annotates the PSMs of an open search with the modification analysis.
  vector<FASTAFile::FASTAEntry> fasta_db;
  PeakMap synthetic;
  buildSyntheticProteinFDRData(fasta_db, synthetic);
  std::string fasta_file;
  NEW_TMP_FILE(fasta_file)
  fasta_file += ".fasta";
  FASTAFile().store(fasta_file, fasta_db);

  vector<std::string> files(2);
  for (Size f = 0; f < files.size(); ++f)
  {
    PeakMap run;
    for (Size i = f; i < synthetic.size(); i += files.size())
    {
      if (i % 4 == f) // an MS1 spectrum before every other MS2 spectrum
      {
        MSSpectrum ms1 = synthetic[i];
        ms1.setMSLevel(1);
        ms1.setPrecursors({});
        ms1.setNativeID(synthetic[i].getNativeID() + " ms1");
        run.addSpectrum(std::move(ms1));
      }
      run.addSpectrum(synthetic[i]);
    }
    MSChromatogram tic;
    tic.setNativeID("TIC");
    tic.setChromatogramType(ChromatogramSettings::ChromatogramType::TOTAL_ION_CURRENT_CHROMATOGRAM);
    for (const MSSpectrum& spectrum : run) { tic.push_back(ChromatogramPeak(spectrum.getRT(), spectrum.calculateTIC())); }
    run.addChromatogram(std::move(tic));
    NEW_TMP_FILE(files[f])
    files[f] += "_" + StringUtils::toStr(f) + ".mzML";
    MzMLFile mzml;
    mzml.getOptions().setWriteIndex(f == 0);
    mzml.store(files[f], run);
  }

  ProSEAlgorithm algo;
  Param p = algo.getParameters();
  p.setValue("precursor:mass_tolerance_lower", 500.0); // the spectra carry modification mass shifts
  p.setValue("precursor:mass_tolerance_upper", 500.0);
  p.setValue("precursor:mass_tolerance_unit", "Da");
  p.setValue("fragment:mass_tolerance", 20.0);
  p.setValue("fragment:mass_tolerance_unit", "ppm");
  p.setValue("modifications:fixed", vector<std::string>{"Carbamidomethyl (C)"});
  p.setValue("decoys", "generate");
  p.setValue("FDR:PSM", 0.0);
  p.setValue("FDR:protein", 0.0);
  p.setValue("rescore", "false"); // ProSE's own scores and FDR (the rescoring has its own section)
  algo.setParameters(p);

  // the run identifier holds the time of the search
  const auto same_psms = [](PeptideIdentificationList a, PeptideIdentificationList b)
  {
    if (a.size() != b.size()) { return false; }
    for (Size i = 0; i < a.size(); ++i)
    {
      a[i].setIdentifier("");
      b[i].setIdentifier("");
      if (a[i] != b[i]) { return false; }
    }
    return true;
  };
  vector<PeptideIdentificationList> expected(files.size()), expected_analysed(files.size());
  for (Size f = 0; f < files.size(); ++f)
  {
    PeakMap spectra;
    FileHandler fh;
    fh.getOptions().clearMSLevels();
    fh.getOptions().addMSLevel(2);
    fh.loadExperiment(files[f], spectra, {FileTypes::MZML});
    spectra.sortSpectra(true);
    PeakMap spectra_copy = spectra; // the searches preprocess the spectra in place
    vector<ProteinIdentification> prot_ids;
    algo.search(spectra, fasta_db, prot_ids, expected[f]);
    TEST_TRUE(expected[f].size() > 500)
    expected_analysed[f] = algo.searchWithModificationAnalysis(spectra_copy, fasta_db, "").peptide_ids;
  }

#ifdef _OPENMP
  const int threads = omp_get_max_threads();
  omp_set_num_threads(8);
#endif
  for (Size f = 0; f < files.size(); ++f)
  {
    vector<ProteinIdentification> prot_ids;
    PeptideIdentificationList pep_ids;
    TEST_EQUAL(algo.search(files[f], fasta_file, prot_ids, pep_ids) == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
    TEST_EQUAL(same_psms(pep_ids, expected[f]), true)
  }
  ProSEAlgorithm::MultiFileSearchResult res = algo.searchWithModificationAnalysis(files, fasta_file, vector<std::string>{}, "", false);
#ifdef _OPENMP
  omp_set_num_threads(12); // from 12 threads on, the first file is post-processed next to the search of the second one
  const ProSEAlgorithm::MultiFileSearchResult overlapped = algo.searchWithModificationAnalysis(files, fasta_file, vector<std::string>{}, "", false);
  omp_set_num_threads(threads);
#if _OPENMP >= 201307
  const bool unbound = omp_get_proc_bind() == omp_proc_bind_false;
#else
  const bool unbound = true;
#endif
  // the overlap ran wherever each thread has its own OpenMP thread count and threads are not bound, but not with libomp
  TEST_EQUAL(overlapped.shared.files_overlapped, !SysInfo::ompRuntimeIsLLVM() && unbound && !SysInfo::ompThreadCountIsGlobal())

  // An unreadable third file fails on the main thread while the second one is post-processed next to it: the second
  // file still reaches the consumer, as without the overlap.
  {
    std::string corrupt;
    NEW_TMP_FILE(corrupt)
    corrupt += "_corrupt.mzML";
    {
      std::ifstream in(files[1], std::ios::binary);
      const std::string content((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
      std::ofstream(corrupt, std::ios::binary) << content.substr(0, content.size() / 2) << "<garbage";
    }
    std::vector<Size> consumed;
    algo.setFileResultConsumer([&consumed](Size index, const ProSEAlgorithm::SearchResult&) { consumed.push_back(index); });
    omp_set_num_threads(12);
    bool threw = false;
    try { algo.searchWithModificationAnalysis(vector<std::string>{files[0], files[1], corrupt}, fasta_file, vector<std::string>{}, "", false); }
    catch (...) { threw = true; }
    omp_set_num_threads(threads);
    algo.setFileResultConsumer({});
    TEST_TRUE(threw)
    TEST_EQUAL(consumed.size(), 2)
  }
  for (Size f = 0; f < files.size(); ++f) { TEST_TRUE(f < overlapped.per_file.size() && same_psms(overlapped.per_file[f].peptide_ids, expected_analysed[f])) }
#endif
  ABORT_IF(res.per_file.size() != files.size())
  for (Size f = 0; f < files.size(); ++f)
  {
    TEST_EQUAL(res.per_file[f].exit_code == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
    TEST_EQUAL(same_psms(res.per_file[f].peptide_ids, expected_analysed[f]), true)
    TEST_EQUAL(res.per_file[f].protein_ids[0].getSearchParameters().db, fasta_file)
  }
}
END_SECTION

START_SECTION(([EXTRA] PSM annotations - matched ion counts, longest run, fragment annotations))
{
  // Create a small FASTA database with one protein containing a single tryptic peptide
  vector<FASTAFile::FASTAEntry> fasta_db = {
    {"P01", "TestProtein", "PEPTIDEK"}
  };

  // Generate a synthetic MS2 spectrum from a known tryptic peptide
  AASequence peptide = AASequence::fromString("PEPTIDEK");
  TheoreticalSpectrumGenerator tsg;
  Param tsg_param(tsg.getParameters());
  tsg_param.setValue("add_metainfo", "true");
  tsg_param.setValue("add_first_prefix_ion", "true");
  tsg.setParameters(tsg_param);

  PeakSpectrum theo;
  tsg.getSpectrum(theo, peptide, 1, 1);

  // Build a PeakMap with one MS2 spectrum
  PeakMap exp;
  MSSpectrum ms2;
  ms2.setMSLevel(2);
  ms2.setRT(100.0);
  Precursor prec;
  prec.setMZ(peptide.getMZ(2));  // charge 2
  prec.setCharge(2);
  ms2.setPrecursors({prec});

  // Copy theoretical peaks to experimental (perfect match)
  for (const auto& p : theo)
  {
    ms2.emplace_back(p.getMZ(), p.getIntensity());
  }
  ms2.sortByPosition();
  exp.addSpectrum(std::move(ms2));

  // Configure search engine
  ProSEAlgorithm algo;
  Param p = algo.getParameters();
  p.setValue("precursor:mass_tolerance_lower", 10.0);
  p.setValue("precursor:mass_tolerance_upper", 10.0);
  p.setValue("precursor:mass_tolerance_unit", "ppm");
  p.setValue("fragment:mass_tolerance", 10.0);
  p.setValue("fragment:mass_tolerance_unit", "ppm");
  p.setValue("enzyme", "Trypsin");
  p.setValue("peptide:missed_cleavages", 0);
  p.setValue("peptide:min_size", 5);
  p.setValue("peptide:max_size", 40);
  p.setValue("annotate:PSM", vector<string>{"ALL"});
  p.setValue("modifications:fixed", vector<string>{});
  p.setValue("modifications:variable", vector<string>{});
  algo.setParameters(p);

  vector<ProteinIdentification> prot_ids;
  PeptideIdentificationList pep_ids;
  algo.search(exp, fasta_db, prot_ids, pep_ids);

  // Should have found our peptide
  TEST_EQUAL(pep_ids.size(), 1)
  TEST_EQUAL(pep_ids[0].getHits().size() >= 1, true)

  const PeptideHit& hit = pep_ids[0].getHits()[0];
  TEST_EQUAL(hit.getSequence(), peptide)

  // Verify matched ion count annotations exist and are positive
  TEST_EQUAL(hit.metaValueExists(Constants::UserParam::NUM_MATCHED_PEAKS), true)
  TEST_EQUAL(hit.metaValueExists(Constants::UserParam::MATCHED_PREFIX_IONS), true)
  TEST_EQUAL(hit.metaValueExists(Constants::UserParam::MATCHED_SUFFIX_IONS), true)
  TEST_EQUAL(hit.metaValueExists(Constants::UserParam::LONGEST_PEPTIDE_ION_SEQUENCE), true)

  int num_matched = hit.getMetaValue(Constants::UserParam::NUM_MATCHED_PEAKS);
  int prefix_ions = hit.getMetaValue(Constants::UserParam::MATCHED_PREFIX_IONS);
  int suffix_ions = hit.getMetaValue(Constants::UserParam::MATCHED_SUFFIX_IONS);
  int longest_run = hit.getMetaValue(Constants::UserParam::LONGEST_PEPTIDE_ION_SEQUENCE);

  TEST_EQUAL(num_matched > 0, true)
  TEST_EQUAL(num_matched, prefix_ions + suffix_ions)
  TEST_EQUAL(prefix_ions > 0, true)
  TEST_EQUAL(suffix_ions > 0, true)

  // Perfect match: longest run should be substantial (peptide length - 1 for one series)
  TEST_EQUAL(longest_run >= 3, true)

  // Delta score is emitted on every retained hit. With a single database peptide,
  // there is no competing candidate, so delta = full score (same "no competition
  // = maximum delta" convention as Sage/MSFragger).
  TEST_EQUAL(hit.metaValueExists(Constants::UserParam::DELTA_SCORE), true)
  double delta = hit.getMetaValue(Constants::UserParam::DELTA_SCORE);
  TEST_REAL_SIMILAR(delta, hit.getScore())

  // MIC = sum of experimental intensities over matched peaks. The synthetic
  // spectrum copies theoretical peaks into the experimental one, so MIC should
  // equal the sum of theoretical peak intensities. Verifies the MIC code
  // accumulates exactly once per matched peak (no double-counting).
  TEST_EQUAL(hit.metaValueExists(Constants::UserParam::MATCHED_ION_CURRENT), true)
  double expected_mic = 0.0;
  for (const auto& p : theo) { expected_mic += p.getIntensity(); }
  double mic = hit.getMetaValue(Constants::UserParam::MATCHED_ION_CURRENT);
  TEST_REAL_SIMILAR(mic, expected_mic)

  // Verify fragment annotations
  const auto& annotations = hit.getPeakAnnotations();
  TEST_EQUAL(annotations.empty(), false)
  // Each annotation should have mz > 0, non-empty name, and charge >= 1
  for (const auto& ann : annotations)
  {
    TEST_EQUAL(ann.mz > 0.0, true)
    TEST_EQUAL(ann.annotation.empty(), false)
    TEST_EQUAL(ann.charge >= 1, true)
  }

  // Local evidence is on by default and independent of annotate:PSM. Switching it off
  // removes both columns and keeps the candidates and native score.
  TEST_EQUAL(p.getValue("annotate:local_fragment_evidence").toString(), "true")
  TEST_TRUE(hit.metaValueExists(Constants::UserParam::CHANCE_MATCH_SURPRISE))
  p.setValue("annotate:local_fragment_evidence", "false");
  algo.setParameters(p);
  vector<ProteinIdentification> plain_proteins;
  PeptideIdentificationList plain_peptides;
  algo.search(exp, fasta_db, plain_proteins, plain_peptides);
  ABORT_IF(plain_peptides.size() != pep_ids.size())
  const auto& plain_hit = plain_peptides[0].getHits()[0];
  TEST_EQUAL(plain_hit.getSequence(), hit.getSequence())
  TEST_REAL_SIMILAR(plain_hit.getScore(), hit.getScore())
  TEST_FALSE(plain_hit.metaValueExists(Constants::UserParam::CHANCE_MATCH_SURPRISE))
  TEST_FALSE(plain_hit.metaValueExists(Constants::UserParam::MASS_COMPETITION_EVIDENCE))
  TEST_TRUE(plain_proteins[0].getSearchParameters().getMetaValue("extra_features").toString().find(Constants::UserParam::CHANCE_MATCH_SURPRISE) == string::npos)
  TEST_EQUAL(plain_proteins[0].getSearchParameters().getMetaValue("annotate:local_fragment_evidence").toString(), "false")
  // Both numerical columns reach the PIN feature list, also without annotate:PSM.
  p.setValue("annotate:local_fragment_evidence", "true");
  p.setValue("annotate:PSM", vector<string>{});
  algo.setParameters(p);
  vector<ProteinIdentification> evidence_proteins;
  PeptideIdentificationList evidence_peptides;
  algo.search(exp, fasta_db, evidence_proteins, evidence_peptides);
  TEST_EQUAL(evidence_peptides.size(), pep_ids.size())
  const auto& evidence_hit = evidence_peptides[0].getHits()[0];
  TEST_EQUAL(evidence_hit.getSequence(), hit.getSequence())
  TEST_REAL_SIMILAR(evidence_hit.getScore(), hit.getScore())
  TEST_TRUE(static_cast<double>(evidence_hit.getMetaValue(Constants::UserParam::CHANCE_MATCH_SURPRISE)) > 0.0)
  TEST_TRUE(static_cast<double>(evidence_hit.getMetaValue(Constants::UserParam::MASS_COMPETITION_EVIDENCE)) > 0.0)
  TEST_TRUE(evidence_hit.getPeakAnnotations().empty())
  const auto& evidence_params = evidence_proteins[0].getSearchParameters();
  TEST_TRUE(evidence_params.getMetaValue("extra_features").toString().find(Constants::UserParam::CHANCE_MATCH_SURPRISE) != string::npos)
  TEST_TRUE(evidence_params.getMetaValue("extra_features").toString().find(Constants::UserParam::MASS_COMPETITION_EVIDENCE) != string::npos)
  TEST_EQUAL(evidence_params.getMetaValue("annotate:local_fragment_evidence").toString(), "true")
  p.setValue("fragment:mass_tolerance", 0.0);
  TEST_EXCEPTION(Exception::InvalidParameter, algo.setParameters(p))
}
END_SECTION

START_SECTION(([EXTRA] local fragment evidence - density, ambiguity, charge and tolerance))
{
  auto theory = [](const vector<double>& masses, const vector<int>& charges)
  {
    MSSpectrum spectrum;
    for (double mz : masses) spectrum.emplace_back(mz, 1.0);
    DataArrays::IntegerDataArray ion_charges;
    ion_charges.insert(ion_charges.end(), charges.begin(), charges.end());
    spectrum.getIntegerDataArrays().push_back(ion_charges);
    return spectrum;
  };
  auto evidence = [&](const MSSpectrum& spectrum, const MSSpectrum& theoretical, double tolerance, bool ppm = false)
  {
    return ProSEAlgorithm_test::localFragmentEvidence_(spectrum, theoretical,
      ProSEAlgorithm_test::localPeakDensities_(spectrum), tolerance, ppm);
  };

  MSSpectrum sparse;
  sparse.emplace_back(100.0, 10.0);
  const auto intact = theory({100.0}, {1});
  const auto alone = evidence(sparse, intact, 0.5);
  TEST_REAL_SIMILAR(alone.chance_match_surprise, -std::log(0.01))
  TEST_REAL_SIMILAR(alone.mass_competition_evidence, 1.0 / 1.01) // Excludes the ion itself.

  // Nearby unmatched peaks reduce confidence, remote peaks do not. The
  // +/-50 m/z endpoints are inclusive, and windows keep their fixed width.
  MSSpectrum crowded;
  for (double mz : {50.0, 100.0, 120.0, 150.0, 200.01}) crowded.emplace_back(mz, 1.0);
  const auto densities = ProSEAlgorithm_test::localPeakDensities_(crowded);
  TEST_REAL_SIMILAR(densities[1], 0.04)
  const auto near = evidence(crowded, intact, 0.5);
  TEST_REAL_SIMILAR(near.chance_match_surprise, -std::log(0.04))
  TEST_REAL_SIMILAR(near.mass_competition_evidence, 1.0 / 1.04)
  MSSpectrum remote = sparse;
  remote.emplace_back(500.0, 100.0);
  TEST_REAL_SIMILAR(evidence(remote, intact, 0.5).chance_match_surprise, alone.chance_match_surprise)

  // Two coincident ion identities share one peak: both are matched, but each
  // receives half the approximate competition credit (no hard peak assignment).
  const auto coincident = evidence(sparse, theory({100.0, 100.0}, {1, 1}), 0.5);
  TEST_REAL_SIMILAR(coincident.chance_match_surprise, 2.0 * alone.chance_match_surprise)
  TEST_REAL_SIMILAR(coincident.mass_competition_evidence, 2.0 / 2.01)

  // Only the 100 m/z intact ion matches. Generic neutral losses of the other
  // ion create competition, but never an additional credited fragment match.
  const auto water = evidence(sparse, theory({100.0, 118.010565}, {1, 1}), 0.01);
  TEST_REAL_SIMILAR(water.mass_competition_evidence, 1.0 / 2.01)
  const auto ammonia = evidence(sparse, theory({100.0, 117.026549}, {1, 1}), 0.01);
  TEST_REAL_SIMILAR(ammonia.mass_competition_evidence, 1.0 / 2.01)
  const auto charge2_remote = evidence(sparse, theory({100.0, 118.010565}, {1, 2}), 0.01);
  TEST_REAL_SIMILAR(charge2_remote.mass_competition_evidence, 1.0 / 1.01)
  const auto charge2_loss = evidence(sparse, theory({100.0, 109.0052825}, {1, 2}), 0.01);
  TEST_REAL_SIMILAR(charge2_loss.mass_competition_evidence, 1.0 / 2.01)

  MSSpectrum shifted;
  shifted.emplace_back(500.004, 1.0);
  const auto ppm_match = evidence(shifted, theory({500.0}, {1}), 10.0, true);
  TEST_REAL_SIMILAR(ppm_match.chance_match_surprise, -std::log(0.0001))
  TEST_REAL_SIMILAR(ppm_match.mass_competition_evidence, 1.0 / 1.01)
  TEST_REAL_SIMILAR(evidence(shifted, theory({500.0}, {1}), 5.0, true).chance_match_surprise, 0.0)
  TEST_REAL_SIMILAR(evidence(sparse, intact, 100.0).chance_match_surprise, 0.0) // Chance >= 1.
  TEST_REAL_SIMILAR(evidence(MSSpectrum{}, intact, 0.5).mass_competition_evidence, 0.0)
  TEST_REAL_SIMILAR(evidence(sparse, MSSpectrum{}, 0.5).chance_match_surprise, 0.0)
  TEST_REAL_SIMILAR(evidence(sparse, theory({200.0}, {1}), 0.5).mass_competition_evidence, 0.0)

  // Preserve weak peaks for annotations while the search retains only its top
  // peak. Sorting by RT must keep the two peak lists aligned across spectra.
  PeakMap search_spectra, evidence_spectra;
  for (int i : {2, 1})
  {
    MSSpectrum spectrum{{100.0 * i, 10.0}, {100.0 * i + 25.0, 0.0}, {100.0 * i + 50.0, 1.0}};
    spectrum.setRT(10.0 * i);
    spectrum.setNativeID("scan=" + std::to_string(i));
    search_spectra.addSpectrum(spectrum);
  }
  ProSEAlgorithm_test::preprocessSpectra_(search_spectra, 0.5, false, false, 1, 20, "auto", ProSEAlgorithm_test::DeisotopingSettings_{}, nullptr, false, &evidence_spectra);
  TEST_EQUAL(search_spectra.size(), evidence_spectra.size())
  TEST_EQUAL(search_spectra[0].getNativeID(), "scan=1")
  for (Size i = 0; i < search_spectra.size(); ++i)
  {
    TEST_EQUAL(search_spectra[i].getNativeID(), evidence_spectra[i].getNativeID())
    TEST_EQUAL(search_spectra[i].size(), 1)
    TEST_EQUAL(evidence_spectra[i].size(), 2)
  }
  const auto weak_ion = theory({150.0}, {1});
  TEST_REAL_SIMILAR(evidence(search_spectra[0], weak_ion, 0.5).chance_match_surprise, 0.0)
  TEST_REAL_SIMILAR(evidence(evidence_spectra[0], weak_ion, 0.5).chance_match_surprise, -std::log(0.02))
}
END_SECTION

START_SECTION(([EXTRA] local fragment evidence on the ions of the scored charges of an annotation spectrum))
{
  // Annotation reuses its theoretical spectrum (charges 1..Z) and restricts the evidence to the scored
  // charges; the result must equal the evidence on a spectrum generated with only those charges, bit for bit.
  TheoreticalSpectrumGenerator tsg;
  Param p = tsg.getParameters();
  p.setValue("add_first_prefix_ion", "true");
  p.setValue("add_metainfo", "true");
  tsg.setParameters(p);
  const AASequence peptide = AASequence::fromString("PEPTIDEKAM(Oxidation)R");
  MSSpectrum all;
  tsg.getSpectrum(all, peptide, 1, 3);
  MSSpectrum observed;
  for (Size i = 0; i < all.size(); i += 2) observed.emplace_back(all[i].getMZ() + 0.003, 1.0);
  for (double mz = 120.0; mz < 1500.0; mz += 7.3) observed.emplace_back(mz, 0.5);
  observed.sortByPosition();
  const auto densities = ProSEAlgorithm_test::localPeakDensities_(observed);
  std::vector<double> buffer;
  for (int z : {1, 2, 3})
  {
    MSSpectrum exact;
    tsg.getSpectrum(exact, peptide, 1, z);
    for (bool ppm : {false, true})
    {
      const double tolerance = ppm ? 20.0 : 0.02;
      const auto expected = ProSEAlgorithm_test::localFragmentEvidence_(observed, exact, densities, tolerance, ppm);
      const auto restricted = ProSEAlgorithm_test::localFragmentEvidence_(observed, all, z, densities, tolerance, ppm, buffer);
      TEST_EQUAL(expected.mass_competition_evidence > 0.0, true)
      TEST_EQUAL(restricted.chance_match_surprise == expected.chance_match_surprise, true)
      TEST_EQUAL(restricted.mass_competition_evidence == expected.mass_competition_evidence, true)
    }
  }
}
END_SECTION

START_SECTION(([EXTRA] calibration preserves asymmetric bias - normal case))
{
  // User sets an asymmetric [20, 30] ppm window (skewed toward a known positive
  // bias). The scattered +7 ppm distribution keeps |shift| < spread so the
  // calibration writeback path runs and the algo-level members get rewritten
  // to the calibrated (cal_lower, cal_upper) window.
  //
  // PLAN DEVIATION: the plan asked for [20, 5] ppm + a uniform +7 ppm shift.
  //   - [lower=20, upper=5] = [-20, +5], so the wrong-match filter at
  //     ProSEAlgorithm.cpp:1584 rejects every +7 ppm hit.
  //   - A uniform shift gives residual spread ~ 1e-6, so |shift| >> spread
  //     and extreme_bias triggers (same pathology as test 9).
  //   - The plan's SimpleSearchEngine_1.mzML fixture does not exist in
  //     src/tests/class_tests/openms/data/. The existing tests in this file
  //     are all synthetic, so we follow that idiom.
  // We preserve the plan's intent (asymmetric user window + non-extreme
  // calibration result) by widening to [20, 30] and scattering the shift.
  //
  // Shift distribution (12 values): median = 7.0, spread ~ 8 ppm,
  //   |shift| (= 7) < spread -> extreme_bias = false.
  const vector<double> ppm_shifts = {
    0.0, 2.0, 4.0, 5.0, 6.0, 7.0, 7.0, 8.0, 9.0, 10.0, 12.0, 14.0
  };
  PeakMap spectra = build_calibration_spectra_(ppm_shifts);
  auto fasta_db = calibration_fasta_db_();

  ProSEAlgorithm_test algo;
  configure_calibration_params_(algo, /*lower_ppm*/ 20.0, /*upper_ppm*/ 30.0,
                                /*min_psms*/ 3);
  // The windows are median +/- k sigma of the errors: with k = 4 the wide synthetic spread of this fixture (sigma
  // 3.7 ppm) reaches the configured 20 ppm side; k = 3 keeps both sides tightened, which this section asserts
  {
    Param p = algo.getParameters();
    p.setValue("calibration:sigma_factor", 3.0);
    p.setValue("calibration:precursor_sigma_factor", 3.0);
    algo.setParameters(p);
  }

  vector<ProteinIdentification> prot_ids;
  PeptideIdentificationList pep_ids;
  auto ec = algo.search(spectra, fasta_db, prot_ids, pep_ids);
  TEST_EQUAL(ec == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)

  const auto& cal = algo.last_calibration_result_;
  TEST_EQUAL(cal.success, true)
  TEST_EQUAL(cal.extreme_bias, false)
  // Fixture's ppm_shifts are all positive, so the calibration direction must
  // come out positive too. Spread is strictly positive by construction.
  TEST_EQUAL(cal.precursor_shift > 0.0, true)
  TEST_EQUAL(cal.precursor_spread > 0.0, true)
  // |shift| < spread is the precondition for the writeback block (extreme_bias
  // already asserted false above, but state it as a positive numerical check).
  TEST_EQUAL(std::abs(cal.precursor_shift) < cal.precursor_spread, true)

  // Positive bias => cal_lower > cal_upper. Under the (lower, upper) convention
  // signed error e = observed - theoretical lies in [-cal_upper, +cal_lower]; a
  // strictly-positive bias means the +99.5% quantile exceeds the |-0.5% quantile|,
  // so cal_lower (= max positive error) must exceed cal_upper (= |max negative error|).
  // A regression that swapped the endpoints would flip the ordering.
  TEST_EQUAL(cal.cal_lower > cal.cal_upper, true)
  // Both tightened from user-configured (20, 30); std::min cap inactive, so
  // the functional identities above are unconstrained.
  TEST_EQUAL(cal.cal_lower < 20.0, true)
  TEST_EQUAL(cal.cal_upper < 30.0, true)
  // Post-search, the tolerance members have been RESTORED to the user-configured
  // values to avoid per-file state leaks in the multi-file wrapper (which reuses a
  // single ProSEAlgorithm instance across files). The calibrated
  // values are observable via last_calibration_result_, which is checked above.
  TEST_REAL_SIMILAR(algo.precursor_mass_tolerance_lower_, 20.0)
  TEST_REAL_SIMILAR(algo.precursor_mass_tolerance_upper_, 30.0)

  // Raw retrieval must also be used during the independent calibration pass.
  const auto processed_calibration = cal;
  Param raw_params = algo.getParameters();
  raw_params.setValue("fragment:query_spectrum", "raw");
  algo.setParameters(raw_params);
  spectra = build_calibration_spectra_(ppm_shifts);
  vector<ProteinIdentification> raw_proteins;
  PeptideIdentificationList raw_peptides;
  algo.search(spectra, fasta_db, raw_proteins, raw_peptides);
  TEST_TRUE(algo.last_calibration_result_.success)
  TEST_REAL_SIMILAR(algo.last_calibration_result_.cal_lower, processed_calibration.cal_lower)
  TEST_REAL_SIMILAR(algo.last_calibration_result_.cal_upper, processed_calibration.cal_upper)
  TEST_REAL_SIMILAR(algo.last_calibration_result_.fragment_tolerance, processed_calibration.fragment_tolerance)
}
END_SECTION

START_SECTION(([EXTRA] calibration windows are median +/- k sigma of the errors, within the floor and the configured tolerance))
{
  // The fixture above: the pass finds four of its twelve spectra (the preprocessing strips the others), so the
  // expected windows are computed from the offset and sigma the pass reports, with k = 3 and no top-50 % crop
  // (min_psms 3 > 4 / 2): cal_lower = median + 3 sigma, cal_upper = 3 sigma - median, each within [2.5 ppm, the
  // configured side]; the fragment tolerance within [10 ppm, the configured 20 ppm].
  const vector<double> ppm_shifts = {
    0.0, 2.0, 4.0, 5.0, 6.0, 7.0, 7.0, 8.0, 9.0, 10.0, 12.0, 14.0
  };
  PeakMap spectra = build_calibration_spectra_(ppm_shifts);
  auto fasta_db = calibration_fasta_db_();

  ProSEAlgorithm_test algo;
  configure_calibration_params_(algo, /*lower_ppm*/ 20.0, /*upper_ppm*/ 30.0, /*min_psms*/ 3);
  {
    Param p = algo.getParameters();
    p.setValue("calibration:sigma_factor", 3.0);
    p.setValue("calibration:precursor_sigma_factor", 3.0);
    algo.setParameters(p);
  }
  vector<ProteinIdentification> prot_ids;
  PeptideIdentificationList pep_ids;
  TEST_EQUAL(algo.search(spectra, fasta_db, prot_ids, pep_ids) == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  const auto cal = algo.last_calibration_result_;
  TEST_EQUAL(cal.success, true)
  TEST_EQUAL(cal.extreme_bias, false)
  TEST_EQUAL(cal.psms >= 3, true)
  TEST_EQUAL(cal.precursor_shift > 0.0 && cal.precursor_sigma > 0.0, true)
  TEST_REAL_SIMILAR(cal.cal_lower, std::clamp(cal.precursor_shift + 3.0 * cal.precursor_sigma, 2.5, 20.0))
  TEST_REAL_SIMILAR(cal.cal_upper, std::clamp(3.0 * cal.precursor_sigma - cal.precursor_shift, 2.5, 30.0))
  TEST_EQUAL(cal.fragment_tolerance >= 10.0 - 1e-9 && cal.fragment_tolerance <= 20.0 + 1e-9, true)
  TEST_EQUAL(cal.fragment_peaks > 0, true)

  // The caps: a configured side tighter than the measurement is kept (the calibration only tightens; the pass still
  // searched with 20 ppm), and the floor of 5 ppm holds the lower side up, but never above the configured side
  ProSEAlgorithm_test capped;
  configure_calibration_params_(capped, /*lower_ppm*/ 10.0, /*upper_ppm*/ 3.0, /*min_psms*/ 3);
  {
    Param p = capped.getParameters();
    p.setValue("calibration:sigma_factor", 3.0);
    p.setValue("calibration:precursor_sigma_factor", 3.0);
    p.setValue("calibration:min_precursor_tolerance", 5.0);
    capped.setParameters(p);
  }
  spectra = build_calibration_spectra_(ppm_shifts);
  vector<ProteinIdentification> capped_proteins;
  PeptideIdentificationList capped_peptides;
  TEST_EQUAL(capped.search(spectra, fasta_db, capped_proteins, capped_peptides) == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  const auto& cap = capped.last_calibration_result_;
  TEST_EQUAL(cap.success, true)
  // the same PSMs: the pass windows cover the fixture either way, and the single-use index, restricted to the spectra,
  // holds the peptides of the pass windows (20 ppm), not only those of the configured 3 ppm
  TEST_REAL_SIMILAR(cap.precursor_shift, cal.precursor_shift)
  TEST_REAL_SIMILAR(cap.cal_lower, std::clamp(cap.precursor_shift + 3.0 * cap.precursor_sigma, 5.0, 10.0))
  TEST_REAL_SIMILAR(cap.cal_upper, 3.0)  // floor 5 is above the configured 3: the configured side wins
}
END_SECTION

START_SECTION(([EXTRA] calibration pass windows: at least 20 ppm; in Da twice the configured window, up to 0.5 Da))
{
  TEST_REAL_SIMILAR(ProSEAlgorithm_test::calibrationPassWindow_(10.0, true), 20.0)
  TEST_REAL_SIMILAR(ProSEAlgorithm_test::calibrationPassWindow_(30.0, true), 30.0)
  TEST_REAL_SIMILAR(ProSEAlgorithm_test::calibrationPassWindow_(0.02, false), 0.04) // high-resolution MS2 in Da
  TEST_REAL_SIMILAR(ProSEAlgorithm_test::calibrationPassWindow_(0.35, false), 0.5)  // ion trap
  TEST_REAL_SIMILAR(ProSEAlgorithm_test::calibrationPassWindow_(1.0, false), 1.0)

  // A Da fragment tolerance on high-resolution MS2 tightens: the floor is 0.02 Da (it was 0.2 Da, above any
  // high-resolution Da setting), and the pass searches with 0.2 Da instead of 0.5 Da
  PeakMap spectra = build_calibration_spectra_({0.0, 2.0, 4.0, 5.0, 6.0, 7.0, 7.0, 8.0, 9.0, 10.0, 12.0, 14.0});
  auto fasta_db = calibration_fasta_db_();
  ProSEAlgorithm_test algo;
  configure_calibration_params_(algo, /*lower_ppm*/ 20.0, /*upper_ppm*/ 30.0, /*min_psms*/ 3);
  Param p = algo.getParameters();
  p.setValue("fragment:mass_tolerance", 0.1);
  p.setValue("fragment:mass_tolerance_unit", "Da");
  algo.setParameters(p);
  vector<ProteinIdentification> prot_ids;
  PeptideIdentificationList pep_ids;
  TEST_EQUAL(algo.search(spectra, fasta_db, prot_ids, pep_ids) == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  const auto& cal = algo.last_calibration_result_;
  TEST_EQUAL(cal.success, true)
  TEST_EQUAL(cal.fragment_tolerance >= 0.02 - 1e-9 && cal.fragment_tolerance < 0.1, true)
}
END_SECTION

START_SECTION(([EXTRA] MzRecalibration_::fit models the error per RT chunk, the median or a line in m/z, and correct() removes it))
{
  using Model = ProSEAlgorithm_test::MzRecalibration_;
  // 200 points at rt 0..199: error 2 + 0.004 mz ppm in the first half of the run, 6 + 0.004 mz in the second; two outliers
  vector<double> errors, mzs, rts;
  for (Size i = 0; i < 200; ++i)
  {
    const double mz = 300.0 + 5.0 * i, rt = static_cast<double>(i);
    errors.push_back((rt < 100.0 ? 2.0 : 6.0) + 0.004 * mz);
    mzs.push_back(mz);
    rts.push_back(rt);
  }
  errors[10] += 40.0;
  errors[150] -= 40.0;

  // offset, one chunk: the median of all errors, at any m/z and RT
  const Model offset = Model::fit(errors, mzs, rts, 1, 10, false, true);
  TEST_EQUAL(offset.active(), true)
  TEST_EQUAL(offset.chunks.size(), 1)
  vector<double> sorted = errors;
  std::sort(sorted.begin(), sorted.end());
  const double median = (sorted[99] + sorted[100]) / 2.0;
  TEST_REAL_SIMILAR(offset.error(500.0, 50.0), median)
  TEST_REAL_SIMILAR(offset.error(1200.0, 180.0), median)
  TEST_REAL_SIMILAR(offset.correct(1000.0, 0.0), 1000.0 - median * 1e-6 * 1000.0)
  TEST_EQUAL(offset.toString().substr(0, 3), "ppm")

  // linear, two chunks (centres rt 50 and 150): each chunk's line without its outlier, interpolated in between
  const Model linear = Model::fit(errors, mzs, rts, 2, 10, true, true);
  TEST_EQUAL(linear.chunks.size(), 2)
  TEST_REAL_SIMILAR(linear.chunks[0].rt, 50.0)
  TEST_REAL_SIMILAR(linear.chunks[1].rt, 150.0)
  TEST_REAL_SIMILAR(linear.chunks[0].intercept, 2.0)
  TEST_REAL_SIMILAR(linear.chunks[0].slope, 0.004)
  TEST_EQUAL(linear.chunks[0].points, 99)
  TEST_REAL_SIMILAR(linear.chunks[1].intercept, 6.0)
  TEST_REAL_SIMILAR(linear.chunks[1].slope, 0.004)
  TEST_REAL_SIMILAR(linear.error(1000.0, 0.0), 6.0)     // before the first centre: the first chunk
  TEST_REAL_SIMILAR(linear.error(1000.0, 199.0), 10.0)  // after the last: the last chunk
  TEST_REAL_SIMILAR(linear.error(1000.0, 100.0), 8.0)   // midway between the centres
  TEST_REAL_SIMILAR(linear.correct(1000.0, 0.0), 1000.0 * (1.0 - 6e-6))

  // fewer chunks than asked when a chunk would hold less than min_points points
  const Model few = Model::fit(errors, mzs, rts, 10, 50, false, true);
  TEST_EQUAL(few.chunks.size(), 4)

  // Da: the error is subtracted as it is
  const Model da = Model::fit({0.1, 0.1, 0.1}, {500.0, 600.0, 700.0}, {1.0, 2.0, 3.0}, 1, 1, false, false);
  TEST_REAL_SIMILAR(da.correct(500.0, 1.0), 499.9)
  TEST_EQUAL(da.toString().substr(0, 2), "Da")

  // uncorrect() inverts correct() (the fragment annotations report the observed m/z): exactly for an offset, to within
  // 1e-9 for a line in m/z
  TEST_EQUAL(std::fabs(offset.uncorrect(offset.correct(1000.0, 50.0), 50.0) - 1000.0) < 1e-9, true)
  TEST_EQUAL(std::fabs(linear.uncorrect(linear.correct(1500.0, 100.0), 100.0) - 1500.0) < 1e-9, true)
  TEST_EQUAL(std::fabs(linear.uncorrect(linear.correct(300.0, 0.0), 0.0) - 300.0) < 1e-9, true)
  TEST_EQUAL(std::fabs(da.uncorrect(da.correct(500.0, 1.0), 1.0) - 500.0) < 1e-9, true)

  // Chunks whose calibration PSMs are mostly false matches take the model of their neighbours (OpenMS/OpenMS#10885):
  // eight chunks of 60 points; in the first five 45 correct points near 0.2 ppm and 15 false ones spread over the
  // +/- 20 ppm of the calibration pass, 5 of them decoy hits; in the last three 6 correct points and 54 false ones
  // between +5 and +20 ppm (as PEG late in a run, matched to targets and decoys alike), 20 of them decoy hits
  {
    vector<double> e8, mz8, rt8;
    vector<char> d8;
    for (Size c = 0; c < 8; ++c)
    {
      const Size correct = c < 5 ? 45 : 6, decoys = c < 5 ? 5 : 20;
      for (Size i = 0; i < 60; ++i)
      {
        const double u = std::fmod(0.6180339887 * static_cast<double>(60 * c + i + 1), 1.0); // spread over [0, 1)
        e8.push_back(i < correct ? 0.2 + 0.5 * std::sin(static_cast<double>(i)) : (c < 5 ? -20.0 + 40.0 * u : 5.0 + 15.0 * u));
        mz8.push_back(400.0 + 37.0 * static_cast<double>((7 * i) % 11));
        rt8.push_back(static_cast<double>(60 * c + i));
        d8.push_back(i >= 60 - decoys ? 1 : 0);
      }
    }
    // without the decoys: the median of a chunk of false matches is theirs
    const Model plain = Model::fit(e8, mz8, rt8, 8, 50, false, true);
    for (Size c = 5; c < 8; ++c) { TEST_EQUAL(plain.chunks[c].intercept > 5.0, true) }
    for (const bool lin : {false, true})
    {
      const Model m = Model::fit(e8, mz8, rt8, 8, 50, lin, true, &d8);
      TEST_EQUAL(m.chunks.size(), 8)
      for (Size c = 0; c < 8; ++c)
      {
        TEST_EQUAL(m.chunks[c].decoys, c < 5 ? 5 : 20)
        TEST_EQUAL(m.chunks[c].from_neighbours, c >= 5)
        TEST_EQUAL(std::fabs(m.chunks[c].intercept + m.chunks[c].slope * 550.0 - 0.2) < 1.0, true)
      }
      for (Size c = 5; c < 8; ++c) // at the end of the run: the model of the last chunk before them
      {
        TEST_REAL_SIMILAR(m.chunks[c].intercept, m.chunks[4].intercept)
        TEST_REAL_SIMILAR(m.chunks[c].slope, m.chunks[4].slope)
      }
      TEST_EQUAL(m.toString().find(", 20 decoys: mostly false matches)") != std::string::npos, true)
    }
    // the same flags without such a chunk change nothing
    const vector<char> few(d8.size(), 0);
    const Model same = Model::fit(e8, mz8, rt8, 8, 50, false, true, &few);
    for (Size c = 0; c < 8; ++c) { TEST_EQUAL(same.chunks[c].intercept, plain.chunks[c].intercept) }
    TEST_EQUAL(same.toString(), plain.toString())
  }

  // ... while a drift of the instrument, of correct PSMs, is followed: -18 ppm in the last of ten chunks, 1 decoy hit
  // among its 60 points; and a chunk inside the run takes the model interpolated between its neighbours at its RT
  {
    vector<double> ed, mzd, rtd;
    vector<char> dd;
    for (Size c = 0; c < 10; ++c)
    {
      for (Size i = 0; i < 60; ++i)
      {
        const bool false_match = c == 4 && i < 40; // chunk 4: 40 false matches at +12 ppm, 16 of them decoys
        ed.push_back(c == 9 ? -18.0 + 0.5 * std::sin(static_cast<double>(i))
                            : (false_match ? 12.0 : 0.1 * static_cast<double>(c)) + 0.3 * std::sin(static_cast<double>(i)));
        mzd.push_back(500.0);
        rtd.push_back(static_cast<double>(60 * c + i));
        dd.push_back((c == 9 && i == 7) || (false_match && i % 5 < 2) ? 1 : 0);
      }
    }
    const Model d = Model::fit(ed, mzd, rtd, 10, 50, false, true, &dd);
    TEST_EQUAL(d.chunks.size(), 10)
    TEST_EQUAL(d.chunks[9].from_neighbours, false)
    TEST_EQUAL(d.chunks[9].decoys, 1)
    TEST_EQUAL(std::fabs(d.chunks[9].intercept + 18.0) < 1.0, true)
    TEST_EQUAL(d.chunks[4].from_neighbours, true)
    TEST_EQUAL(d.chunks[4].decoys, 16)
    const double w = (d.chunks[4].rt - d.chunks[3].rt) / (d.chunks[5].rt - d.chunks[3].rt);
    TEST_REAL_SIMILAR(d.chunks[4].intercept, (1.0 - w) * d.chunks[3].intercept + w * d.chunks[5].intercept)
    TEST_EQUAL(std::fabs(d.chunks[4].intercept - 0.4) < 0.3, true)
  }

  // every chunk mostly false matches: the median of all points, one offset for the run
  {
    const vector<double> e{1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0}, x(8, 500.0), t{1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0};
    const vector<char> all_decoys{1, 0, 1, 0, 1, 0, 1, 0};
    const Model a = Model::fit(e, x, t, 2, 4, true, true, &all_decoys);
    TEST_EQUAL(a.chunks.size(), 2)
    for (const auto& chunk : a.chunks)
    {
      TEST_EQUAL(chunk.from_neighbours, true)
      TEST_REAL_SIMILAR(chunk.intercept, 4.5)
      TEST_EQUAL(chunk.slope, 0.0)
    }
    // flags that do not match the points: inactive
    const vector<char> short_flags(3, 0);
    TEST_EQUAL(Model::fit(e, x, t, 2, 4, false, true, &short_flags).active(), false)
  }

  // nothing to fit: inactive
  const Model none = Model::fit({}, {}, {}, 1, 1, true, true);
  TEST_EQUAL(none.active(), false)
  TEST_REAL_SIMILAR(none.error(500.0, 1.0), 0.0)
  TEST_REAL_SIMILAR(none.correct(500.0, 1.0), 500.0)
  TEST_REAL_SIMILAR(none.uncorrect(500.0, 1.0), 500.0)
  TEST_STRING_EQUAL(none.toString(), "")
}
END_SECTION

START_SECTION(([EXTRA] MzRecalibration_::fit with 'curve' follows a fragment error that bends with m/z, among random matches))
{
  using Model = ProSEAlgorithm_test::MzRecalibration_;
  // the fragment error (ppm) of a time-of-flight calibration with too few terms, a cubic in sqrt(m/z): -86 ppm at m/z 175,
  // -33 at 500, +8 at 1800
  const auto truth = [](double mz)
  {
    const double s = std::sqrt(mz);
    return ((2.58811297e-03 * s - 3.31940750e-01) * s + 1.51304632e+01) * s - 2.34471092e+02;
  };
  std::mt19937 gen(1); // (its raw output: the same numbers on every platform)
  const auto uniform = [&gen]() { return static_cast<double>(gen()) / 4294967296.0; };
  vector<double> errors, mzs, rts;
  for (Size i = 0; i < 6000; ++i)
  {
    const double mz = 150.0 + 1850.0 * uniform();
    const double rt = 100.0 * uniform();
    double noise = -6.0; // sigma 1: the sum of 12 uniform numbers
    for (int k = 0; k < 12; ++k) noise += uniform();
    // the fragment's own peak (sigma 3 ppm) and a random peak within 150 ppm
    errors.push_back(truth(mz) + 3.0 * noise);
    errors.push_back(300.0 * uniform() - 150.0);
    mzs.insert(mzs.end(), 2, mz);
    rts.insert(rts.end(), 2, rt);
  }
  const Model model = Model::fit(errors, mzs, rts, 2, 1000, false, true, nullptr, true);
  TEST_EQUAL(model.chunks.size(), 2)
  for (const double mz : {175.0, 300.0, 500.0, 800.0, 1200.0, 1800.0})
  {
    TEST_EQUAL(std::fabs(model.error(mz, 50.0) - truth(mz)) < 1.5, true)
  }
  TEST_REAL_SIMILAR(model.error(50.0, 50.0), model.error(100.0, 50.0)) // constant beyond the fitted m/z range
  TEST_REAL_SIMILAR(model.uncorrect(model.correct(300.0, 50.0), 50.0), 300.0)
  TEST_EQUAL(model.toString().find("cubic in t = sqrt(mz)") != std::string::npos, true)
  // too few points for a curve: no model (the median of all peaks near the fragments is no calibration)
  const Model few = Model::fit({1.0, 2.0, 3.0}, {200.0, 500.0, 900.0}, {1.0, 2.0, 3.0}, 1, 1, false, true, nullptr, true);
  TEST_EQUAL(few.active(), false)
  TEST_EQUAL(model.curve(), true)
  // a cluster of random matches that outnumbers the true peaks of its m/z bins (+100 ppm at m/z 1000 to 1090) is left out
  vector<double> errors2 = errors, mzs2 = mzs, rts2 = rts;
  for (int i = 0; i < 400; ++i)
  {
    errors2.push_back(100.0 + 2.0 * uniform() - 1.0);
    mzs2.push_back(1000.0 + 90.0 * uniform());
    rts2.push_back(100.0 * uniform());
  }
  const Model contaminated = Model::fit(errors2, mzs2, rts2, 1, 1000, false, true, nullptr, true);
  for (const double mz : {175.0, 300.0, 500.0, 800.0, 1200.0, 1800.0})
  {
    TEST_EQUAL(std::fabs(contaminated.error(mz, 50.0) - truth(mz)) < 1.5, true)
  }
  // an error that is not a number: no model
  errors2[0] = std::numeric_limits<double>::quiet_NaN();
  TEST_EQUAL(Model::fit(errors2, mzs2, rts2, 1, 1000, false, true, nullptr, true).active(), false)
}
END_SECTION

START_SECTION(([EXTRA] calibration:recalibrate 'curve' corrects the measured peaks once and searches the spectra made from them again))
{
  // a fragment error (ppm) that bends with m/z, half the curve of the section above: -43 at m/z 175, -17 at 500,
  // +4 at 1800 (the low fragments are outside the 20 ppm of the first calibration pass)
  const auto truth = [](double mz)
  {
    const double s = std::sqrt(mz);
    return 0.5 * (((2.58811297e-03 * s - 3.31940750e-01) * s + 1.51304632e+01) * s - 2.34471092e+02);
  };
  const vector<double> ppm_shifts = {6.0, 7.0, 7.0, 8.0, 6.5, 7.5, 7.0, 6.8, 7.2, 7.1, 6.9, 7.3};
  const PeakMap base = build_calibration_spectra_(ppm_shifts);
  PeakMap spectra; // ten measurements of every spectrum: a curve needs more than a hundred fragment peaks
  for (Size rep = 0; rep < 10; ++rep)
  {
    for (MSSpectrum spec : base)
    {
      for (Peak1D& peak : spec) { peak.setMZ(peak.getMZ() * (1.0 + truth(peak.getMZ()) * 1e-6)); }
      spec.setRT(spec.getRT() + 100.0 * static_cast<double>(rep));
      spec.setNativeID("spectrum=" + StringUtils::toStr(spectra.size()));
      spectra.addSpectrum(std::move(spec));
    }
  }
  const PeakMap observed = spectra;
  auto fasta_db = calibration_fasta_db_();
  ProSEAlgorithm_test algo;
  configure_calibration_params_(algo, /*lower_ppm*/ 20.0, /*upper_ppm*/ 30.0, /*min_psms*/ 3);
  {
    Param p = algo.getParameters();
    p.setValue("calibration:recalibrate", "curve");
    p.setValue("calibration:precursor_sigma_factor", 0.0);
    algo.setParameters(p);
  }
  vector<ProteinIdentification> prot_ids;
  PeptideIdentificationList pep_ids;
  TEST_EQUAL(algo.search(spectra, fasta_db, prot_ids, pep_ids) == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  const auto& cal = algo.last_calibration_result_;
  TEST_EQUAL(cal.success, true)
  TEST_EQUAL(cal.fragment_recalibration.active(), true)
  TEST_EQUAL(cal.fragment_recalibration.toString().find("cubic in t = sqrt(mz)") != std::string::npos, true)
  TEST_EQUAL(cal.fragment_recalibration.chunks.size(), 1) // one curve per run
  TEST_EQUAL(cal.fragment_recalibration.curve(), true)
  TEST_EQUAL(cal.appliedFragmentRecalibration() == nullptr, true) // the annotations report the searched (corrected) m/z
  TEST_EQUAL(std::fabs(cal.fragment_shift) < 1.0, true)
  // a searched peak is a measured one with the error removed once (not twice: both calibration passes fit the
  // curve to the peaks as measured); the curve is constant beyond the fitted m/z range, hence not every peak
  const auto test_corrected_once = [&](const PeakMap& searched, const PeptideIdentificationList& ids)
  {
    Size psms = 0, peaks = 0, corrected_once = 0;
    for (const auto& pid : ids)
    {
      if (pid.getHits().empty()) continue;
      const Size scan = static_cast<Size>(static_cast<int>(pid.getMetaValue("scan_index")));
      TEST_EQUAL(searched[scan].empty(), false)
      for (const Peak1D& peak : searched[scan])
      {
        const double measured = observed[scan][observed[scan].findNearest(peak.getMZ())].getMZ();
        ++peaks;
        if (std::fabs((measured / peak.getMZ() - 1.0) * 1e6 - truth(peak.getMZ())) < 2.0) ++corrected_once;
      }
      ++psms;
    }
    TEST_EQUAL(psms >= 30, true)
    // (97 %: a spectrum of the calibration subset corrected twice, a tenth of the spectra, would fail it)
    TEST_EQUAL(corrected_once * 100 >= peaks * 97, true)
  };
  test_corrected_once(spectra, pep_ids);
  // the fragment errors of the run summary are those after the curve: labelled so, with no recommended tolerance
  // (it would hold only for a search that subtracts the same curve)
  TEST_EQUAL(algo.last_run_stats_.frag_err_after_curve, true)
  TEST_EQUAL(algo.last_run_stats_.frag_tol_valid, true)
  {
    std::ostringstream summary;
    ProSEAlgorithm::renderRunSummary(algo.last_run_stats_, ProSEAlgorithm::SharedSearchStats(),
                                     OpenSearchModificationAnalysis::OpenSearchAnalysisResult(), false, summary);
    const std::string text = summary.str();
    const Size line = text.find("[ProSE] Fragment     :");
    TEST_EQUAL(line != std::string::npos, true)
    const std::string fragment_line = text.substr(line, text.find('\n', line) - line);
    TEST_EQUAL(fragment_line.find("after the curve") != std::string::npos, true)
    TEST_EQUAL(fragment_line.find("recommend") == std::string::npos, true)
  }
  // the same through the chunked search (database:chunk_size > 0)
  {
    PeakMap chunked = observed;
    ProSEAlgorithm_test algo3;
    configure_calibration_params_(algo3, /*lower_ppm*/ 20.0, /*upper_ppm*/ 30.0, /*min_psms*/ 3);
    Param p = algo3.getParameters();
    p.setValue("calibration:recalibrate", "curve");
    p.setValue("calibration:precursor_sigma_factor", 0.0);
    p.setValue("database:chunk_size", 1);
    algo3.setParameters(p);
    vector<ProteinIdentification> prot_ids3;
    PeptideIdentificationList pep_ids3;
    TEST_EQUAL(algo3.search(chunked, fasta_db, prot_ids3, pep_ids3) == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
    TEST_EQUAL(algo3.last_calibration_result_.fragment_recalibration.curve(), true)
    test_corrected_once(chunked, pep_ids3);
    TEST_EQUAL(algo3.last_run_stats_.frag_err_after_curve, true)
  }
  // without the peaks as measured (fragment:query_spectrum processed): no curve, the line
  PeakMap again = observed;
  ProSEAlgorithm_test algo2;
  configure_calibration_params_(algo2, /*lower_ppm*/ 20.0, /*upper_ppm*/ 30.0, /*min_psms*/ 3);
  {
    Param p = algo2.getParameters();
    p.setValue("calibration:recalibrate", "curve");
    p.setValue("calibration:precursor_sigma_factor", 0.0);
    p.setValue("fragment:query_spectrum", "processed");
    algo2.setParameters(p);
  }
  vector<ProteinIdentification> prot_ids2;
  PeptideIdentificationList pep_ids2;
  TEST_EQUAL(algo2.search(again, fasta_db, prot_ids2, pep_ids2) == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  TEST_EQUAL(algo2.last_calibration_result_.success, true)
  TEST_EQUAL(algo2.last_calibration_result_.fragment_recalibration.curve(), false)
  TEST_EQUAL(algo2.last_run_stats_.frag_err_after_curve, false) // the line: the annotations report the m/z as observed
}
END_SECTION

START_SECTION(([EXTRA] calibration:recalibrate corrects the precursor m/z and the fragment peaks in place, reports the observed m/z and records the models))
{
  // Precursor errors around +7 ppm, every fragment peak at +5 ppm
  const vector<double> ppm_shifts = {6.0, 7.0, 7.0, 8.0, 6.5, 7.5, 7.0, 6.8, 7.2, 7.1, 6.9, 7.3};
  PeakMap spectra = build_calibration_spectra_(ppm_shifts, /*etd_ions*/ false, /*fragment_ppm_shift*/ 5.0);
  const PeakMap observed = spectra; // the search corrects the spectra in place
  auto fasta_db = calibration_fasta_db_();

  ProSEAlgorithm_test algo;
  configure_calibration_params_(algo, /*lower_ppm*/ 20.0, /*upper_ppm*/ 30.0, /*min_psms*/ 3);
  {
    Param p = algo.getParameters();
    p.setValue("calibration:recalibrate", "offset");
    p.setValue("calibration:precursor_sigma_factor", 0.0);
    algo.setParameters(p);
  }
  vector<ProteinIdentification> prot_ids;
  PeptideIdentificationList pep_ids;
  TEST_EQUAL(algo.search(spectra, fasta_db, prot_ids, pep_ids) == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  const auto& cal = algo.last_calibration_result_;
  TEST_EQUAL(cal.success, true)
  TEST_EQUAL(cal.recalibrated(), true)
  // the models: the median error (one chunk), ppm; the residual offset is zero
  TEST_EQUAL(cal.precursor_recalibration.chunks.size(), 1)
  TEST_EQUAL(cal.precursor_recalibration.ppm, true)
  TEST_REAL_SIMILAR(cal.precursor_recalibration.chunks[0].intercept, cal.precursor_raw_shift)
  TEST_EQUAL(cal.precursor_raw_shift > 5.0 && cal.precursor_raw_shift < 9.0, true)
  TEST_EQUAL(std::fabs(cal.precursor_shift) < 1e-6, true)
  TEST_EQUAL(cal.fragment_recalibration.active(), true)
  TEST_EQUAL(cal.fragment_raw_shift > 4.0 && cal.fragment_raw_shift < 6.0, true)
  TEST_EQUAL(std::fabs(cal.fragment_shift) < 0.5, true)
  TEST_EQUAL(cal.fragment_tolerance >= 5.0 - 1e-9 && cal.fragment_tolerance <= 20.0 + 1e-9, true)
  // the spectra: corrected in place, the observed precursor m/z kept; the PSMs: the observed m/z, the residual error,
  // and fragment annotations of the peaks' observed m/z (5 ppm away from the corrected ones)
  Size psms = 0, annotations = 0;
  for (const auto& pid : pep_ids)
  {
    if (pid.getHits().empty()) continue;
    const Size scan = static_cast<Size>(static_cast<int>(pid.getMetaValue("scan_index")));
    const double observed_mz = observed[scan].getPrecursors()[0].getMZ();
    const Precursor& precursor = spectra[scan].getPrecursors()[0];
    TEST_EQUAL(std::fabs(pid.getMZ() - observed_mz) < 1e-9, true)
    for (const PeptideHit::PeakAnnotation& pa : pid.getHits()[0].getPeakAnnotations())
    {
      const Int nearest = observed[scan].findNearest(pa.mz);
      TEST_EQUAL(nearest >= 0 && std::fabs(observed[scan][nearest].getMZ() - pa.mz) < 1e-6, true)
      ++annotations;
    }
    TEST_REAL_SIMILAR(static_cast<double>(precursor.getMetaValue(ProSEAlgorithm_test::OBSERVED_PRECURSOR_MZ)), observed_mz)
    TEST_REAL_SIMILAR(precursor.getMZ(), observed_mz * (1.0 - cal.precursor_raw_shift * 1e-6))
    TEST_REAL_SIMILAR(spectra[scan][0].getMZ(), observed[scan][0].getMZ() * (1.0 - cal.fragment_recalibration.chunks[0].intercept * 1e-6))
    const double residual = pid.getHits()[0].getMetaValue(Constants::UserParam::PRECURSOR_ERROR_PPM_USERPARAM);
    TEST_EQUAL(std::fabs(residual) < 2.0, true)
    ++psms;
  }
  TEST_EQUAL(psms >= 3, true)
  TEST_EQUAL(annotations > 0, true)
  // the search parameters record the mode, the models and the errors before and after
  const ProteinIdentification::SearchParameters& sp = prot_ids[0].getSearchParameters();
  TEST_STRING_EQUAL(sp.getMetaValue("calibration:recalibrate").toString(), "offset")
  TEST_EQUAL(static_cast<int>(sp.getMetaValue("calibration:recalibrate_rt_chunks")), 1)
  TEST_STRING_EQUAL(sp.getMetaValue("calibration:precursor_model").toString(), cal.precursor_recalibration.toString())
  TEST_STRING_EQUAL(sp.getMetaValue("calibration:fragment_model").toString(), cal.fragment_recalibration.toString())
  TEST_REAL_SIMILAR(static_cast<double>(sp.getMetaValue("calibration:precursor_error_offset")), cal.precursor_raw_shift)
  TEST_REAL_SIMILAR(static_cast<double>(sp.getMetaValue("calibration:precursor_residual_offset")), cal.precursor_shift)
  TEST_REAL_SIMILAR(static_cast<double>(sp.getMetaValue("calibration:fragment_error_offset")), cal.fragment_raw_shift)
  TEST_REAL_SIMILAR(static_cast<double>(sp.getMetaValue("calibration:precursor_measured_error")),
                    std::fabs(cal.precursor_raw_shift) + 4.0 * cal.precursor_raw_sigma)
  TEST_REAL_SIMILAR(static_cast<double>(sp.getMetaValue("calibration:precursor_residual_measured_error")),
                    std::fabs(cal.precursor_shift) + 4.0 * cal.precursor_sigma)
  // ... and the run statistics carry them for the summary
  ProSEAlgorithm::RunStatistics stats;
  algo.collectRunStatistics_(spectra, prot_ids, pep_ids, stats);
  TEST_EQUAL(stats.recalibration.empty(), false)
  TEST_EQUAL(std::any_of(stats.recalibration.begin(), stats.recalibration.end(),
                         [](const auto& r) { return r.first == "recalibrate" && r.second.toString() == "offset"; }), true)
  // ... whose tolerance estimate has the errors as observed on both sides: of the PSMs' precursor m/z and of their
  // fragment annotations (the residual errors are the calibration:*_residual_* records). The estimate needs 10 PSMs,
  // more than the fixture gives: of the PSMs repeated ten times, which leaves the medians as they are.
  PeptideIdentificationList repeated;
  for (int copy = 0; copy < 10; ++copy)
  {
    for (const auto& pid : pep_ids) { if (!pid.getHits().empty()) repeated.push_back(pid); }
  }
  ProSEAlgorithm::RunStatistics repeated_stats;
  algo.collectRunStatistics_(spectra, prot_ids, repeated, repeated_stats);
  TEST_EQUAL(repeated_stats.prec_tol_valid, true)
  TEST_EQUAL(repeated_stats.frag_tol_valid, true)
  TEST_EQUAL(repeated_stats.prec_err_median > 5.0 && repeated_stats.prec_err_median < 9.0, true)
  TEST_EQUAL(repeated_stats.frag_err_median > 4.0 && repeated_stats.frag_err_median < 6.0, true)

  // mode none (the default): nothing corrected, no models recorded, and the errors as measured
  PeakMap untouched = build_calibration_spectra_(ppm_shifts, false, 5.0);
  ProSEAlgorithm_test plain;
  configure_calibration_params_(plain, 20.0, 30.0, 3);
  {
    Param p = plain.getParameters();
    p.setValue("calibration:precursor_sigma_factor", 0.0);
    plain.setParameters(p);
  }
  vector<ProteinIdentification> plain_prot_ids;
  PeptideIdentificationList plain_pep_ids;
  TEST_EQUAL(plain.search(untouched, fasta_db, plain_prot_ids, plain_pep_ids) == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  const auto& none = plain.last_calibration_result_;
  TEST_EQUAL(none.success, true)
  TEST_EQUAL(none.recalibrated(), false)
  TEST_REAL_SIMILAR(none.precursor_raw_shift, none.precursor_shift)
  TEST_REAL_SIMILAR(none.precursor_shift, cal.precursor_raw_shift) // the same PSMs: the same measured offset
  TEST_EQUAL(plain_prot_ids[0].getSearchParameters().metaValueExists("calibration:recalibrate"), false)
  // ... but the measured errors, |offset| + 4 sigma
  TEST_REAL_SIMILAR(static_cast<double>(plain_prot_ids[0].getSearchParameters().getMetaValue("calibration:precursor_measured_error")),
                    std::fabs(none.precursor_shift) + 4.0 * none.precursor_sigma)
  // ... whether they describe the run (the coverage of the measured error; the untrusted case: TOPP_ProSE_4, whose
  // fragment error comes from three PSMs and covers less than 95 % of their peaks), and the PSMs they come from
  const ProteinIdentification::SearchParameters& plain_sp = plain_prot_ids[0].getSearchParameters();
  TEST_EQUAL(none.precursor_measured_coverage > 0.0 && none.precursor_measured_coverage <= 1.0, true)
  TEST_EQUAL(none.precursor_measurement_trusted, none.precursor_measured_coverage >= 0.98)
  TEST_EQUAL(none.fragment_measurement_trusted, none.fragment_peaks >= 3 && none.fragment_measured_coverage >= 0.95)
  TEST_STRING_EQUAL(plain_sp.getMetaValue("calibration:precursor_measurement_trusted").toString(),
                    none.precursor_measurement_trusted ? "true" : "false")
  TEST_STRING_EQUAL(plain_sp.getMetaValue("calibration:fragment_measurement_trusted").toString(),
                    none.fragment_measurement_trusted ? "true" : "false")
  TEST_EQUAL(static_cast<int>(plain_sp.getMetaValue("calibration:psms")), static_cast<int>(none.psms))
  // with the recalibration the coverage is of the errors as measured, before the correction: the same PSMs, the same value
  TEST_REAL_SIMILAR(cal.precursor_measured_coverage, none.precursor_measured_coverage)
  // the coverage itself: one error mode is covered; a second mode (a lock mass that drops out) is not, and is below
  // the 98 % (precursor) / 95 % (fragment) a trusted measurement needs
  const vector<double> one_mode = {6.8, 7.0, 7.1, 6.9, 7.2, 7.0, 6.95, 7.05, 7.0, 6.9};
  TEST_REAL_SIMILAR(ProSEAlgorithm_test::measuredCoverage_(one_mode, false), 1.0)
  TEST_REAL_SIMILAR(ProSEAlgorithm_test::measuredCoverage_(one_mode, true), 1.0)
  const vector<double> two_modes = {0.1, -0.1, 0.0, 0.05, -0.05, 0.2, -0.2, 0.0, 10.0, 10.2};
  TEST_REAL_SIMILAR(ProSEAlgorithm_test::measuredCoverage_(two_modes, false), 0.8)
  TEST_REAL_SIMILAR(ProSEAlgorithm_test::measuredCoverage_(two_modes, true), 0.8)
  TEST_REAL_SIMILAR(ProSEAlgorithm_test::measuredCoverage_({}, false), 0.0)
  // (an untrusted measurement end to end, recorded as false: TOPP_ProSE_4_calibration_records)
  TEST_REAL_SIMILAR(untouched[0].getPrecursors()[0].getMZ(), observed[0].getPrecursors()[0].getMZ())
  TEST_EQUAL(untouched[0].getPrecursors()[0].metaValueExists(ProSEAlgorithm_test::OBSERVED_PRECURSOR_MZ), false)
  ProSEAlgorithm::RunStatistics plain_stats;
  plain.collectRunStatistics_(untouched, plain_prot_ids, plain_pep_ids, plain_stats);
  TEST_EQUAL(plain_stats.recalibration.empty(), false) // the measured errors
  TEST_EQUAL(std::none_of(plain_stats.recalibration.begin(), plain_stats.recalibration.end(),
                          [](const auto& r) { return r.first == "recalibrate"; }), true)
}
END_SECTION

START_SECTION(([EXTRA] calibration:recalibrate offset in Da finds highly charged precursors in the index of a single run))
{
  // Precursors measured 0.018 m/z too high, tolerance 0.02 Da. The correction moves the precursor mass at charge 4 by
  // 0.072 Da, further than the windows of the calibration pass (0.04 Da) and of the search (0.02 Da) add up to: the
  // index, which holds the peptides that the spectra can reach, must hold this one.
  const auto fasta_db = calibration_fasta_db_();
  const auto search_shifted = [&](double mz_shift)
  {
    PeakMap spectra = build_calibration_spectra_(vector<double>(12, 0.0));
    Precursor& last = spectra[spectra.size() - 1].getPrecursors()[0];
    last.setMZ((last.getMZ() + Constants::PROTON_MASS_U) / 2.0); // charge 2 -> 4
    last.setCharge(4);
    for (MSSpectrum& spec : spectra) { spec.getPrecursors()[0].setMZ(spec.getPrecursors()[0].getMZ() + mz_shift); }

    ProSEAlgorithm_test algo;
    configure_calibration_params_(algo, 20.0, 20.0, /*min_psms*/ 3);
    Param p = algo.getParameters();
    p.setValue("precursor:mass_tolerance_unit", "Da");
    p.setValue("precursor:mass_tolerance_lower", 0.02);
    p.setValue("precursor:mass_tolerance_upper", 0.02);
    p.setValue("calibration:recalibrate", "offset");
    p.setValue("calibration:precursor_sigma_factor", 0.0);
    algo.setParameters(p);
    vector<ProteinIdentification> prot_ids;
    PeptideIdentificationList pep_ids;
    TEST_TRUE(algo.search(spectra, fasta_db, prot_ids, pep_ids) == ProSEAlgorithm::ExitCodes::EXECUTION_OK)
    TEST_TRUE(algo.last_calibration_result_.recalibrated())
    std::map<std::string, std::string> sequences;
    for (const auto& [reference, hit] : top_hits_by_spectrum_(pep_ids)) { sequences[reference] = hit.getSequence().toString(); }
    return sequences;
  };
  const auto expected = search_shifted(0.0);
  TEST_EQUAL(expected.count("spectrum=11"), 1) // the one of charge 4
  TEST_TRUE(search_shifted(0.018) == expected)
}
END_SECTION

START_SECTION(([EXTRA] calibration:recalibrate corrects the co-isolated precursors by the precursor model, keeping their observed m/z))
{
  ProSEAlgorithm_test algo;
  ProSEAlgorithm_test::CalibrationResult_ cal;
  cal.success = true;
  cal.precursor_recalibration.chunks.push_back({100.0, 7.0, 0.0, 10}); // +7 ppm
  cal.fragment_recalibration.chunks.push_back({100.0, 5.0, 0.0, 10});  // +5 ppm
  MSSpectrum spectrum;
  spectrum.setMSLevel(2);
  spectrum.setRT(100.0);
  Precursor precursor;
  precursor.setMZ(700.0);
  precursor.setCharge(2);
  spectrum.setPrecursors({precursor});
  spectrum.push_back(Peak1D(400.0, 1.0f));
  spectrum.setMetaValue(CoIsolationDetector::META_MZ, DoubleList{500.0, 600.0});
  spectrum.setMetaValue(CoIsolationDetector::META_CHARGE, IntList{2, 3});
  PeakMap spectra;
  spectra.addSpectrum(spectrum);
  const auto close = [](double a, double b) { return std::fabs(a - b) < 1e-9; };

  algo.applyRecalibration_(cal, spectra, nullptr, nullptr);
  TEST_EQUAL(close(spectra[0].getPrecursors()[0].getMZ(), 700.0 * (1.0 - 7e-6)), true)
  TEST_EQUAL(close(spectra[0][0].getMZ(), 400.0 * (1.0 - 5e-6)), true)
  DoubleList mzs = spectra[0].getMetaValue(CoIsolationDetector::META_MZ);
  TEST_EQUAL(mzs.size(), 2)
  TEST_EQUAL(close(mzs[0], 500.0 * (1.0 - 7e-6)) && close(mzs[1], 600.0 * (1.0 - 7e-6)), true)
  DoubleList observed = spectra[0].getMetaValue(ProSEAlgorithm_test::OBSERVED_COISOLATED_MZ);
  TEST_EQUAL(observed.size(), 2)
  TEST_EQUAL(observed[0] == 500.0 && observed[1] == 600.0, true)
  // the fragment annotations undo the fragment model: the peak as observed
  TEST_EQUAL(close(cal.fragment_recalibration.uncorrect(spectra[0][0].getMZ(), 100.0), 400.0), true)

  // a second correction keeps the first observation
  algo.applyRecalibration_(cal, spectra, nullptr, nullptr);
  observed = spectra[0].getMetaValue(ProSEAlgorithm_test::OBSERVED_COISOLATED_MZ);
  TEST_EQUAL(observed.size() == 2 && observed[0] == 500.0 && observed[1] == 600.0, true)
  TEST_EQUAL(static_cast<double>(spectra[0].getPrecursors()[0].getMetaValue(ProSEAlgorithm_test::OBSERVED_PRECURSOR_MZ)) == 700.0, true)

  // the residual spectrum of a co-isolated precursor carries neither list
  const MSSpectrum residual = ProSEAlgorithm_test::residualSpectrum_(spectra[0], {}, precursor);
  TEST_EQUAL(residual.metaValueExists(CoIsolationDetector::META_MZ), false)
  TEST_EQUAL(residual.metaValueExists(ProSEAlgorithm_test::OBSERVED_COISOLATED_MZ), false)

  // without a successful calibration nothing is corrected
  PeakMap untouched;
  untouched.addSpectrum(spectrum);
  cal.success = false;
  algo.applyRecalibration_(cal, untouched, nullptr, nullptr);
  TEST_EQUAL(untouched[0].getPrecursors()[0].getMZ() == 700.0 && untouched[0][0].getMZ() == 400.0, true)
  TEST_EQUAL(untouched[0].metaValueExists(ProSEAlgorithm_test::OBSERVED_COISOLATED_MZ), false)
}
END_SECTION

START_SECTION(([EXTRA] MzRecalibration_::curveDistance, the convergence measure of the 'curve' calibration passes))
{
  using Model = ProSEAlgorithm_test::MzRecalibration_;
  Model a, b, line;
  a.chunks.push_back({100.0, -20.0, 30.0, 100, 0.0, 0.0, 10.0, std::sqrt(2000.0)});
  std::vector<double> mzs; // fragments evenly over m/z 200-1800
  for (int k = 0; k <= 100; ++k) { mzs.push_back(200.0 + 16.0 * k); }
  b = a;
  TEST_REAL_SIMILAR(Model::curveDistance(a, b, mzs), 0.0)
  b.chunks.front().intercept += 1.0; // the whole curve 1 ppm higher
  TEST_REAL_SIMILAR(Model::curveDistance(a, b, mzs), 1.0)
  b = a;
  b.chunks.front().c3 = 2.0; // + 2 t^3: 0.03 ppm at m/z 1000, 1.3 ppm at m/z 150
  std::vector<double> few_low(99, 1000.0);
  few_low.push_back(150.0); // one fragment of a hundred at the low end, where the curves differ
  TEST_EQUAL(Model::curveDistance(a, b, few_low) < 0.1, true)
  TEST_EQUAL(Model::curveDistance(a, b, {150.0}) > 1.0, true)
  line.chunks.push_back({100.0, 5.0, 0.0, 10}); // not a curve
  TEST_EQUAL(std::isinf(Model::curveDistance(a, line, mzs)), true)
  TEST_EQUAL(std::isinf(Model::curveDistance(a, a, {})), true)
}
END_SECTION

START_SECTION(([EXTRA] calibration:recalibrate curve corrects a charge-reduced peak in place at the m/z it was measured at))
{
  // a doubly charged envelope (400, 400.5), a singly charged one (600, 601) and a lone peak (700); the deisotoper moves
  // the doubly charged one to its singly charged ion, 2 * 400 - proton
  MSSpectrum spectrum;
  spectrum.setMSLevel(2);
  spectrum.setRT(100.0);
  Precursor precursor;
  precursor.setMZ(900.0);
  precursor.setCharge(3);
  spectrum.setPrecursors({precursor});
  const double c13 = Constants::C13C12_MASSDIFF_U;
  for (const Peak1D& peak : {Peak1D(400.0, 100.0f), Peak1D(400.0 + c13 / 2.0, 50.0f), Peak1D(600.0, 80.0f),
                             Peak1D(600.0 + c13, 40.0f), Peak1D(700.0, 30.0f)}) { spectrum.push_back(peak); }
  PeakMap spectra, evidence, query;
  spectra.addSpectrum(spectrum);
  ProSEAlgorithm_test::PeakCharges_ charges;
  ProSEAlgorithm_test::preprocessSpectra_(spectra, 20.0, true, true, 400, 100, "auto", ProSEAlgorithm_test::DeisotopingSettings_{2, false, false},
                                          nullptr, false, &evidence, &query, &charges);
  const double proton = Constants::PROTON_MASS_U;
  const double reduced = 2.0 * 400.0 - proton;
  TEST_EQUAL(spectra[0].size(), 3)
  TEST_REAL_SIMILAR(spectra[0][2].getMZ(), reduced)
  TEST_EQUAL(spectra[0].getIntegerDataArrays().empty(), true) // (the charges are not left in the spectrum)
  TEST_EQUAL(charges.searched.size() == 1 && charges.searched[0] == std::vector<std::uint8_t>({1, 0, 2}), true)
  TEST_EQUAL(charges.deisotoped.size() == 1 && charges.deisotoped[0] == std::vector<std::uint8_t>({1, 0, 2}), true)

  // a curve: -20 + 30 t ppm, t the scaled sqrt(m/z) over m/z 100-2000 (-32.7 ppm at m/z 400, -18.4 at m/z 799)
  ProSEAlgorithm_test::CalibrationResult_ cal;
  cal.success = true;
  cal.fragment_recalibration.ppm = true;
  cal.fragment_recalibration.chunks.push_back({100.0, -20.0, 30.0, 100, 0.0, 0.0, 10.0, std::sqrt(2000.0)});
  const auto model = cal.fragment_recalibration.at(100.0);
  const double expected_reduced = 2.0 * model.correct(400.0) - proton;
  TEST_EQUAL(std::fabs(model.correct(reduced) - expected_reduced) > 0.005, true) // (correcting at 799 would be wrong)
  ProSEAlgorithm_test algo;
  algo.applyRecalibration_(cal, spectra, &query, &evidence, nullptr, &charges);
  const auto close = [](double a, double b) { return std::fabs(a - b) < 1e-7; };
  for (const PeakMap* corrected : {&spectra, &evidence})
  {
    const MSSpectrum& s = (*corrected)[0];
    TEST_EQUAL(s.size(), 3)
    TEST_EQUAL(close(s[0].getMZ(), model.correct(600.0)) && close(s[1].getMZ(), model.correct(700.0)), true)
    TEST_EQUAL(close(s[2].getMZ(), expected_reduced), true)
  }
  TEST_EQUAL(query[0].size(), 5) // the peaks as measured, each at its m/z
  TEST_EQUAL(close(query[0][0].getMZ(), model.correct(400.0)) && close(query[0][4].getMZ(), model.correct(700.0)), true)
  TEST_EQUAL(charges.searched.empty() && charges.deisotoped.empty(), true) // (only needed for the correction)
}
END_SECTION

START_SECTION(([EXTRA] calibration scores candidates with the configured ion series))
{
  // Same fixture as above, but with ETD-type spectra (c/z+1 ions) and a search for c/z+1
  // ions only. The calibration pass must score its candidates with these ions; a
  // generator left at the b/y defaults matches none of their peaks and calibration fails.
  const vector<double> ppm_shifts = {
    0.0, 2.0, 4.0, 5.0, 6.0, 7.0, 7.0, 8.0, 9.0, 10.0, 12.0, 14.0
  };
  PeakMap spectra = build_calibration_spectra_(ppm_shifts, /*etd_ions*/ true);
  auto fasta_db = calibration_fasta_db_();

  ProSEAlgorithm_test algo;
  configure_calibration_params_(algo, /*lower_ppm*/ 20.0, /*upper_ppm*/ 30.0,
                                /*min_psms*/ 3);
  Param p = algo.getParameters();
  p.setValue("ions:add_b_ions", "false");
  p.setValue("ions:add_y_ions", "false");
  p.setValue("ions:add_c_ions", "true");
  p.setValue("ions:add_zp1_ions", "true");
  algo.setParameters(p);

  vector<ProteinIdentification> prot_ids;
  PeptideIdentificationList pep_ids;
  auto ec = algo.search(spectra, fasta_db, prot_ids, pep_ids);
  TEST_EQUAL(ec == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)

  const auto& cal = algo.last_calibration_result_;
  TEST_EQUAL(cal.success, true)
  TEST_EQUAL(cal.extreme_bias, false)
  TEST_EQUAL(cal.precursor_shift > 0.0, true)
}
END_SECTION

START_SECTION(([EXTRA] OpenSearchModificationAnalysis received post-calibration tolerance))
{
  // Double-bookkeeping regression guard: OpenSearchModificationAnalysis must be
  // called with the CALIBRATED mod-match tolerance, not the pre-calibration
  // user-configured one.
  //
  // We observe this via the `last_mod_match_tolerance_used_` hook, which captures
  // what computeModMatchTolerance_() returned at the moment the OSMA call fired.
  // Post-search, the tolerance members are restored to user values (see previous
  // test), so calling computeModMatchTolerance_() directly after search() would
  // return the user-configured value — the opposite of what we want to check.
  const vector<double> ppm_shifts = {
    0.0, 2.0, 4.0, 5.0, 6.0, 7.0, 7.0, 8.0, 9.0, 10.0, 12.0, 14.0
  };
  PeakMap spectra = build_calibration_spectra_(ppm_shifts);
  auto fasta_db = calibration_fasta_db_();

  ProSEAlgorithm_test algo;
  configure_calibration_params_(algo, /*lower_ppm*/ 20.0, /*upper_ppm*/ 30.0,
                                /*min_psms*/ 3);

  vector<ProteinIdentification> prot_ids;
  PeptideIdentificationList pep_ids;
  auto ec = algo.search(spectra, fasta_db, prot_ids, pep_ids);
  TEST_EQUAL(ec == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)

  const auto& cal = algo.last_calibration_result_;
  TEST_EQUAL(cal.success, true)
  TEST_EQUAL(cal.extreme_bias, false)

  // OSMA must have received the calibrated min(cal_lower, cal_upper) — NOT the
  // user-configured min(20, 30) = 20.
  const double expected = std::min(cal.cal_lower, cal.cal_upper);
  TEST_REAL_SIMILAR(algo.last_mod_match_tolerance_used_, expected)
  TEST_NOT_EQUAL(algo.last_mod_match_tolerance_used_, 20.0)
}
END_SECTION

START_SECTION(([EXTRA] calibration extreme-bias path preserves user bounds))
{
  // Uniform +50 ppm shift → residual median/MAD collapse to ~0 → spread = 1e-6
  // (the floor in runCalibrationPass_). |shift| = 50 >> spread, so extreme_bias
  // triggers and the writeback block is skipped: algo members stay at the
  // user-configured values.
  //
  // User window [100, 100] ppm is wide enough that (a) the candidate look-up
  // finds the theoretical peptide (the +50 ppm error is within the [-100, +100]
  // window), and (b) the wrong-match filter passes every hit.
  const vector<double> ppm_shifts(12, 50.0); // uniform
  PeakMap spectra = build_calibration_spectra_(ppm_shifts);
  auto fasta_db = calibration_fasta_db_();

  ProSEAlgorithm_test algo;
  configure_calibration_params_(algo, /*lower_ppm*/ 100.0, /*upper_ppm*/ 100.0,
                                /*min_psms*/ 3);

  vector<ProteinIdentification> prot_ids;
  PeptideIdentificationList pep_ids;
  auto ec = algo.search(spectra, fasta_db, prot_ids, pep_ids);
  TEST_EQUAL(ec == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)

  const auto& cal = algo.last_calibration_result_;
  TEST_EQUAL(cal.success, true)
  TEST_EQUAL(cal.extreme_bias, true)
  // User bounds unchanged — no writeback happened.
  TEST_REAL_SIMILAR(algo.precursor_mass_tolerance_lower_, 100.0)
  TEST_REAL_SIMILAR(algo.precursor_mass_tolerance_upper_, 100.0)
}
END_SECTION

START_SECTION(([EXTRA] collectRunStatistics_: the MS2 spectra recorded as profile spectra and those of a precursor charge outside precursor:min_charge..max_charge))
{
  // four MS2 spectra: profile of charge 2, centroided of charge 2, 3 and without a charge (searched with every charge
  // of the range); precursor:min_charge 3
  ProSEAlgorithm_test algo;
  Param p = algo.getParameters();
  p.setValue("precursor:min_charge", 3);
  algo.setParameters(p);
  PeakMap spectra;
  for (const auto& [type, charge] : std::vector<std::pair<SpectrumSettings::SpectrumType, int>>{
         {SpectrumSettings::SpectrumType::PROFILE, 2}, {SpectrumSettings::SpectrumType::CENTROID, 2},
         {SpectrumSettings::SpectrumType::CENTROID, 3}, {SpectrumSettings::SpectrumType::CENTROID, 0}})
  {
    MSSpectrum spectrum;
    spectrum.setMSLevel(2);
    spectrum.setType(type);
    Precursor precursor;
    precursor.setMZ(500.0);
    precursor.setCharge(charge);
    spectrum.setPrecursors({precursor});
    spectra.addSpectrum(spectrum);
  }
  MSSpectrum ms1;
  ms1.setMSLevel(1);
  ms1.setType(SpectrumSettings::SpectrumType::PROFILE);
  spectra.addSpectrum(ms1); // not counted
  ProSEAlgorithm::RunStatistics stats;
  algo.collectRunStatistics_(spectra, {}, {}, stats);
  TEST_EQUAL(stats.ms2_spectra, 4)
  TEST_EQUAL(stats.profile_spectra, 1)
  TEST_EQUAL(stats.charge_out_of_range_spectra, 2)
}
END_SECTION

START_SECTION(([EXTRA] rescore_reuse joint: a file rescored after all searches keeps the spectra counts of its search))
{
  // three MS2 spectra: one recorded as profile spectrum, one of a precursor charge outside precursor:min_charge..max_charge
  PeakMap spectra;
  MzMLFile().load(OPENMS_GET_TEST_DATA_PATH("../../../topp/SimpleSearchEngine_1.mzML"), spectra);
  ABORT_IF(spectra.size() != 3)
  spectra[0].setType(SpectrumSettings::SpectrumType::PROFILE);
  spectra[1].getPrecursors()[0].setCharge(6);
  std::string file;
  NEW_TMP_FILE_EXT(file, ".mzML");
  MzMLFile().store(file, spectra);
  ProSEAlgorithm algo;
  Param p = algo.getParameters();
  p.setValue("rescore_reuse:mode", "joint");
  algo.setParameters(p);
  const auto results = algo.searchWithModificationAnalysis(StringList{file, file},
                                                           OPENMS_GET_TEST_DATA_PATH("../../../topp/SimpleSearchEngine_1.fasta"));
  TEST_EQUAL(results.per_file.size(), 2)
  for (const auto& result : results.per_file)
  {
    TEST_EQUAL(result.stats.ms2_spectra, 3)
    TEST_EQUAL(result.stats.profile_spectra, 1)
    TEST_EQUAL(result.stats.charge_out_of_range_spectra, 1)
  }
}
END_SECTION

START_SECTION((void setParameterNamePrefix(const std::string& prefix)))
{
  // the parameters a search refuses are named as the user sets them (e.g. in the ProSE tool, under 'Search:')
  const auto message_of = [](const std::function<void()>& f) -> std::string
  {
    try
    {
      f();
    }
    catch (const Exception::InvalidParameter& e)
    {
      return e.what();
    }
    return "";
  };
  for (const std::string prefix : {"", "Search:"})
  {
    ProSEAlgorithm_test algo;
    algo.setParameterNamePrefix(prefix);
    const Param defaults = algo.getParameters();
    Param p = defaults;
    p.setValue("precursor:min_charge", 6);
    TEST_TRUE(message_of([&]() { algo.setParameters(p); }).find(prefix + "precursor:min_charge (6) is larger than " + prefix
                                                                  + "precursor:max_charge (5)") != std::string::npos)
    p = defaults;
    p.setValue("peptide:motif", "(A");
    TEST_TRUE(message_of([&]() { algo.setParameters(p); }).find(prefix + "peptide:motif '(A' is not a valid regular expression")
              != std::string::npos)
    p = defaults;
    p.setValue("fragment:mass_tolerance", 0.0);
    TEST_TRUE(message_of([&]() { algo.setParameters(p); }).find(prefix + "fragment:mass_tolerance must be finite and positive")
              != std::string::npos)
    p = defaults;
    p.setValue("precursor:mass_tolerance_lower", 0.0);
    p.setValue("precursor:mass_tolerance_upper", 0.0);
    TEST_TRUE(message_of([&]() { algo.setParameters(p); }).find("zero width: " + prefix + "precursor:mass_tolerance_lower + "
                                                                  + prefix + "precursor:mass_tolerance_upper must be > 0")
              != std::string::npos)
    // decoys=auto refuses a database with far fewer decoys than targets
    p = defaults;
    p.setValue("decoys", "auto");
    algo.setParameters(p);
    std::vector<FASTAFile::FASTAEntry> db;
    for (Size i = 0; i < 50; ++i)
    {
      db.emplace_back((i == 0 ? "DECOY_P" : "P") + std::to_string(i), "", "PEPTIDEK");
    }
    TEST_TRUE(message_of([&]() { algo.resolveDecoyStrategy_(db); }).find(prefix + "decoys=auto: the protein database has 1 decoy")
              != std::string::npos)
  }
}
END_SECTION

START_SECTION(([EXTRA] collectRunStatistics_: signed mass errors of the target PSMs, of the precursor corrected by the isotope error))
{
  // 12 target PSMs at -2.1, -2.0 and -1.9 ppm, every fourth matched at its first 13C peak (isotope_error +1, observed
  // minus theoretical, the default report:isotope_error_convention), with a y3+ and a b2++ fragment at +2.5 ppm and a
  // y3 with a neutral loss (not a fragment error); 5 decoy PSMs at +50 ppm and 5 PSMs without target/decoy annotation
  // at +60 ppm, with fragments at +100 ppm, left out
  ProSEAlgorithm_test algo;
  const AASequence sequence = AASequence::fromString("PEPTIDEK");
  const double precursor_mz = sequence.getMZ(2);
  const double y3 = sequence.getSuffix(3).getMZ(1, Residue::YIon), b2 = sequence.getPrefix(2).getMZ(2, Residue::BIon);
  PeptideIdentificationList ids;
  auto add = [&](double ppm, int isotope_error, double fragment_ppm, bool decoy)
  {
    PeptideHit hit;
    hit.setSequence(sequence);
    hit.setCharge(2);
    hit.setScore(10.0);
    if (decoy || ppm < 40.0) { hit.setMetaValue(Constants::UserParam::TARGET_DECOY, decoy ? "decoy" : "target"); }
    hit.setMetaValue(Constants::UserParam::ISOTOPE_ERROR, isotope_error);
    std::vector<PeptideHit::PeakAnnotation> annotations(3);
    annotations[0].annotation = "y3+"; annotations[0].charge = 1; annotations[0].mz = y3 * (1.0 + fragment_ppm * 1e-6);
    annotations[1].annotation = "b2++"; annotations[1].charge = 2; annotations[1].mz = b2 * (1.0 + fragment_ppm * 1e-6);
    annotations[2].annotation = "y3-H2O1+"; annotations[2].charge = 1; annotations[2].mz = y3 - 1.0;
    hit.setPeakAnnotations(annotations);
    PeptideIdentification id;
    id.setMZ(precursor_mz * (1.0 + ppm * 1e-6) + isotope_error * Constants::C13C12_MASSDIFF_U / 2.0);
    id.setHits({hit});
    ids.push_back(id);
  };
  for (int i = 0; i < 12; ++i) { add(-2.0 + 0.1 * (i % 3 - 1), i % 4 == 0 ? 1 : 0, 2.5, false); }
  for (int i = 0; i < 5; ++i) { add(50.0, 0, 100.0, true); }
  for (int i = 0; i < 5; ++i) { add(60.0, 0, 100.0, false); } // without target/decoy annotation: left out too
  ProSEAlgorithm::RunStatistics stats;
  algo.collectRunStatistics_(PeakMap(), {}, ids, stats);
  TEST_EQUAL(stats.target_psms, 12)
  TEST_EQUAL(stats.decoy_psms, 5)
  TEST_EQUAL(stats.prec_tol_valid, true)
  TEST_REAL_SIMILAR(stats.prec_err_median, -2.0)
  TEST_REAL_SIMILAR(stats.prec_err_mad, 0.1)
  TEST_REAL_SIMILAR(stats.prec_err_recommended, 3.0) // ceil(2.0 + 3 * 1.4826 * 0.1)
  TEST_EQUAL(stats.frag_tol_valid, true)
  TEST_REAL_SIMILAR(stats.frag_err_median, 2.5)
  TEST_REAL_SIMILAR(stats.frag_err_mad, 0.0)
  TEST_REAL_SIMILAR(stats.frag_err_recommended, 3.0)

  // fewer than 10 target PSMs: no estimate
  ids.erase(ids.begin() + 3, ids.begin() + 12);
  ProSEAlgorithm::RunStatistics few;
  algo.collectRunStatistics_(PeakMap(), {}, ids, few);
  TEST_EQUAL(few.prec_tol_valid, false)
  TEST_EQUAL(few.frag_tol_valid, false)
}
END_SECTION

START_SECTION((static std::string renderTotalTime(const SharedSearchStats& sh)))
{
  ProSEAlgorithm::SharedSearchStats sh;
  sh.seconds_total = 28.14;
  sh.seconds_output = 18.1;
  TEST_STRING_EQUAL(ProSEAlgorithm::renderTotalTime(sh), "total 28.1s | search of the file(s) 10.0s | outputs 18.1s")
  sh.seconds_qpx_extended = 12.71;
  TEST_STRING_EQUAL(ProSEAlgorithm::renderTotalTime(sh),
                    "total 28.1s | search of the file(s) 10.0s | outputs 18.1s (of which -qpx_extended 12.7s)")
}
END_SECTION

START_SECTION(([EXTRA] computeModMatchTolerance_ returns min(lower, upper)))
{
  // Pure unit test — no search, no calibration. Pins the min() reduction rule
  // so a future change to max() or midpoint is caught.
  ProSEAlgorithm_test algo;
  Param p = algo.getParameters();
  p.setValue("precursor:mass_tolerance_unit", "ppm");

  p.setValue("precursor:mass_tolerance_lower", 5.0);
  p.setValue("precursor:mass_tolerance_upper", 50.0);
  algo.setParameters(p);
  TEST_REAL_SIMILAR(algo.computeModMatchTolerance_(), 5.0)

  p.setValue("precursor:mass_tolerance_lower", 50.0);
  p.setValue("precursor:mass_tolerance_upper", 5.0);
  algo.setParameters(p);
  TEST_REAL_SIMILAR(algo.computeModMatchTolerance_(), 5.0)

  // Da unit
  p.setValue("precursor:mass_tolerance_unit", "Da");
  p.setValue("precursor:mass_tolerance_lower", 0.5);
  p.setValue("precursor:mass_tolerance_upper", 2.0);
  algo.setParameters(p);
  TEST_REAL_SIMILAR(algo.computeModMatchTolerance_(), 0.5)
}
END_SECTION

START_SECTION(([EXTRA] preprocessSpectra_ never aborts; gates deisotoping on the Deisotoper limit (OpenMS#9619)))
{
  // Regression for OpenMS#9619: preprocessSpectra_ must never let Deisotoper throw
  // inside its OpenMP region (an escaping exception calls std::terminate). It gates
  // the Deisotoper call on Deisotoper::isToleranceSupported(), so even
  // deisotope_requested=true with a low-resolution (out-of-range) tolerance is a
  // safe no-op rather than an abort. Mode resolution (auto/true/false) is covered
  // via the param in the next section.
  auto make_exp = []()
  {
    PeakMap exp;
    MSSpectrum s;
    s.setMSLevel(2);
    s.setRT(1.0);
    Precursor prec;
    prec.setMZ(500.0);
    prec.setCharge(2);
    s.getPrecursors().push_back(prec);
    for (double mz : {110.07, 120.08, 130.10, 200.10, 201.10, 300.20, 350.25, 500.30})
    {
      Peak1D p;
      p.setMZ(mz);
      p.setIntensity(1000.0f);
      s.push_back(p);
    }
    exp.addSpectrum(s);
    return exp;
  };

  // Low-resolution tolerance: requested true OR false -> never throws (deisotoping
  // is skipped because the tolerance is out of the Deisotoper's supported range).
  {
    PeakMap exp = make_exp();
    ProSEAlgorithm_test::preprocessSpectra_(exp, 0.5, false, true, 0, 20);
    TEST_EQUAL(exp.size(), 1)
    TEST_EQUAL(exp[0].empty(), false)
  }
  {
    PeakMap exp = make_exp();
    ProSEAlgorithm_test::preprocessSpectra_(exp, 150.0, true, true, 0, 20);
    TEST_EQUAL(exp.size(), 1)
  }
  {
    PeakMap exp = make_exp();
    ProSEAlgorithm_test::preprocessSpectra_(exp, 0.5, false, false, 0, 20);
    TEST_EQUAL(exp.size(), 1)
  }

  // High-resolution tolerance: requested true -> deisotoping path runs (no throw);
  // requested false -> skipped.
  {
    PeakMap exp = make_exp();
    ProSEAlgorithm_test::preprocessSpectra_(exp, 0.05, false, true, 0, 20);
    TEST_EQUAL(exp.size(), 1)
  }
  {
    PeakMap exp = make_exp();
    ProSEAlgorithm_test::preprocessSpectra_(exp, 20.0, true, false, 0, 20);
    TEST_EQUAL(exp.size(), 1)
  }
}
END_SECTION

START_SECTION(([EXTRA] preprocessSpectra_ - an allocation failure, also in the per-thread filter copies, reaches the caller))
{
#if FAULT_INJECTION_TESTS
  // The filters were copied per thread on entry to the OpenMP region (firstprivate), outside the exception guard of
  // the loop body, so a failing copy (std::bad_alloc) terminated the process. A child process (this test program, see
  // preprocessAllocFaultChild()) fails every allocation of preprocessSpectra_() on the calling thread once, one after
  // the other; it must exit normally.
  if (::access(OPENMS_TEST_SELF_EXE, X_OK) != 0)
  {
    STATUS("SKIPPED: " OPENMS_TEST_SELF_EXE " is not available (e.g. /proc is not mounted), so this test program "
           "cannot start itself as the child process")
  }
  else if (!allocFaultReachesLibOpenMS())
  {
    STATUS("SKIPPED: the replacement of operator new in this test program does not receive the allocations of "
           "libOpenMS (e.g. a statically linked C++ runtime)")
  }
  else
  {
    std::vector<std::string> env_strings;
    for (char** e = environ; *e != nullptr; ++e) env_strings.emplace_back(*e);
    env_strings.emplace_back("OPENMS_PROSE_TEST_ALLOC_FAULT_CHILD=1");
    std::vector<char*> envp;
    for (std::string& e : env_strings) envp.push_back(&e[0]);
    envp.push_back(nullptr);
    char arg0[] = "ProSEAlgorithm_test";
    char* child_argv[] = {arg0, nullptr};
    pid_t pid = 0;
    const int spawn_rc = ::posix_spawn(&pid, OPENMS_TEST_SELF_EXE, nullptr, nullptr, child_argv, envp.data());
    TEST_EQUAL(spawn_rc, 0)
    int status = 0;
    pid_t waited = -1;
    if (spawn_rc == 0)
    {
      do { waited = ::waitpid(pid, &status, 0); } while (waited < 0 && errno == EINTR);
    }
    TEST_EQUAL(waited, pid) // the status below is the child's (e.g. not ECHILD after an ignored SIGCHLD)
    TEST_FALSE(waited == pid && WIFSIGNALED(status)) // e.g. SIGABRT: std::terminate
    TEST_EQUAL(waited == pid && WIFEXITED(status) ? WEXITSTATUS(status) : -1, 0)
  }
#else
  STATUS("SKIPPED: fault injection (a replacement of the global operator new that also receives the allocations "
         "of libOpenMS, in a child process started by /proc/self/exe) is available on Linux only, and not if "
         "OPENMS_TEST_NO_FAULT_INJECTION is defined")
#endif
}
END_SECTION

START_SECTION(([EXTRA] deisotoping keeps a fragment ion that has a small peak one isotope spacing below it))
{
  // b2 of TMTpro-YMATQLLAK-TMTpro (eclipse_tmtpro_10855, scan 30241): the TMTpro label's isotope
  // impurity puts a 5% peak 1.00335 Da below the ion. That peak must not become the monoisotopic
  // peak of the envelope; previously the ion and its +1 isotope were removed as its isotopes.
  // Regular envelopes are still deisotoped: a 1+ envelope keeps its monoisotopic peak only, and
  // a 2+ envelope is converted to its singly charged m/z.
  PeakMap exp;
  MSSpectrum s;
  s.setMSLevel(2);
  s.setRT(1.0);
  Precursor prec;
  prec.setMZ(600.0);
  prec.setCharge(3);
  s.getPrecursors().push_back(prec);
  const std::vector<std::pair<double, float>> peaks = {
    {450.2500, 0.50f}, {450.7517, 0.20f}, {451.2534, 0.05f},     // 2+ envelope
    {598.3157, 0.04f}, {599.3193, 0.74f}, {600.3250, 0.10f},     // shadow peak, ion, +1 isotope
    {700.4000, 1.00f}, {701.4034, 0.35f}, {702.4067, 0.08f}};    // 1+ envelope
  for (const auto& [mz, intensity] : peaks) s.emplace_back(mz, intensity);
  exp.addSpectrum(s);
  ProSEAlgorithm_test::preprocessSpectra_(exp, 20.0, true, true, 0, 20);

  auto has_peak = [&exp](double mz)
  {
    return std::any_of(exp[0].begin(), exp[0].end(), [mz](const Peak1D& p) { return std::fabs(p.getMZ() - mz) <= 20e-6 * mz; });
  };
  TEST_EQUAL(has_peak(599.3193), true)   // the fragment ion survives
  TEST_EQUAL(has_peak(700.4000), true)   // 1+ envelope: monoisotopic peak kept ...
  TEST_EQUAL(has_peak(701.4034), false)  // ... isotopes removed
  TEST_EQUAL(has_peak(702.4067), false)
  TEST_EQUAL(has_peak(450.2500), false)  // 2+ envelope converted ...
  TEST_EQUAL(has_peak(450.2500 * 2.0 - Constants::PROTON_MASS_U), true)  // ... to its 1+ m/z
}
END_SECTION

START_SECTION(([EXTRA] fragment:deisotope_* settings: two-peak envelopes, summed intensity, charges up to the precursor charge))
{
  // One spectrum of a 2+ precursor (20 ppm) with four isotope situations:
  //  - a singly charged ion with its M+1 peak only (two-peak 1+ envelope),
  //  - a regular three-peak 2+ envelope,
  //  - an ion with a weaker peak 1/3 Th above it by chance (a two-peak "3+" envelope),
  //  - an ion with its M+1 peak 1/2 Th above it (a two-peak 2+ envelope).
  using Settings = ProSEAlgorithm_test::DeisotopingSettings_;
  const double c13 = Constants::C13C12_MASSDIFF_U;
  const std::vector<std::pair<double, float>> peaks = {
    {400.2000, 1.00f}, {400.2000 + c13, 0.40f},                              // 1+ ion and M+1
    {450.2500, 0.50f}, {450.2500 + c13 / 2, 0.20f}, {450.2500 + c13, 0.05f}, // 2+ envelope, three peaks
    {600.0000, 0.80f}, {600.0000 + c13 / 3, 0.10f},                          // 1+ ion and a chance peak 1/3 Th above
    {750.0000, 0.60f}, {750.0000 + c13 / 2, 0.20f}};                         // two-peak 2+ envelope
  auto run = [&peaks](const Settings& settings, int precursor_charge, double precursor_mz)
  {
    PeakMap exp;
    MSSpectrum s;
    s.setMSLevel(2);
    s.setRT(1.0);
    Precursor prec;
    prec.setMZ(precursor_mz);
    prec.setCharge(precursor_charge);
    s.getPrecursors().push_back(prec);
    for (const auto& [mz, intensity] : peaks) s.emplace_back(mz, intensity);
    exp.addSpectrum(s);
    ProSEAlgorithm_test::preprocessSpectra_(exp, 20.0, true, true, 0, 20, "auto", settings);
    return exp[0];
  };
  // intensity of the peak at mz, or -1 if there is none
  auto intensity = [](const MSSpectrum& s, double mz)
  {
    for (const Peak1D& p : s) { if (std::fabs(p.getMZ() - mz) <= 20e-6 * mz) return static_cast<double>(p.getIntensity()); }
    return -1.0;
  };
  const double two_plus_mz = 450.2500 * 2 - Constants::PROTON_MASS_U;
  const double chance_three_plus_mz = 600.0 * 3 - 2 * Constants::PROTON_MASS_U;
  const double two_peak_two_plus_mz = 750.0 * 2 - Constants::PROTON_MASS_U;

  // Earlier behaviour (the defaults of DeisotopingSettings_): three peaks, charges 1-3, own intensity.
  {
    const MSSpectrum s = run(Settings{}, 2, 1000.0);
    TEST_EQUAL(s.size(), 7)
    TEST_REAL_SIMILAR(intensity(s, 400.2000), 1.0)
    TEST_REAL_SIMILAR(intensity(s, 400.2000 + c13), 0.4)  // M+1 of the two-peak envelope stays
    TEST_REAL_SIMILAR(intensity(s, two_plus_mz), 0.5)     // the three-peak 2+ envelope is converted, own intensity
    TEST_REAL_SIMILAR(intensity(s, 600.0), 0.8)
    TEST_REAL_SIMILAR(intensity(s, 750.0), 0.6)
  }
  // Two-peak envelopes with summed intensity, charges 1-3.
  Settings two_peaks;
  two_peaks.min_peaks = 2;
  two_peaks.sum_intensity = true;
  {
    const MSSpectrum s = run(two_peaks, 2, 1000.0);
    TEST_EQUAL(s.size(), 4)
    TEST_REAL_SIMILAR(intensity(s, 400.2000), 1.4)        // the monoisotopic peak carries the envelope's intensity ...
    TEST_REAL_SIMILAR(intensity(s, 400.2000 + c13), -1.0) // ... and its M+1 peak is gone
    TEST_REAL_SIMILAR(intensity(s, two_plus_mz), 0.75)
    TEST_REAL_SIMILAR(intensity(s, 600.0), -1.0)          // the chance pair moves the 1+ ion to a "3+" m/z
    TEST_REAL_SIMILAR(intensity(s, chance_three_plus_mz), 0.9)
    TEST_REAL_SIMILAR(intensity(s, two_peak_two_plus_mz), 0.8) // the two-peak 2+ envelope is converted
  }
  // Charges up to the precursor charge (2): the chance "3+" pair is not tried; 2+ envelopes still are.
  Settings capped = two_peaks;
  capped.charge_cap_precursor = true;
  {
    const MSSpectrum s = run(capped, 2, 1000.0);
    TEST_EQUAL(s.size(), 5)
    TEST_REAL_SIMILAR(intensity(s, 400.2000), 1.4)
    TEST_REAL_SIMILAR(intensity(s, two_plus_mz), 0.75)
    TEST_REAL_SIMILAR(intensity(s, 600.0), 0.8)
    TEST_REAL_SIMILAR(intensity(s, 600.0 + c13 / 3), 0.1)
    TEST_REAL_SIMILAR(intensity(s, chance_three_plus_mz), -1.0)
    TEST_REAL_SIMILAR(intensity(s, two_peak_two_plus_mz), 0.8)
  }
  // A 1+ precursor admits singly charged envelopes only; an unknown precursor charge (0) admits charges 1-3.
  {
    const MSSpectrum s = run(capped, 1, 2000.0);
    TEST_REAL_SIMILAR(intensity(s, 750.0), 0.6)
    TEST_REAL_SIMILAR(intensity(s, two_peak_two_plus_mz), -1.0)
    const MSSpectrum u = run(capped, 0, 2000.0);
    TEST_REAL_SIMILAR(intensity(u, 750.0), -1.0)
    TEST_REAL_SIMILAR(intensity(u, two_peak_two_plus_mz), 0.8)
    TEST_REAL_SIMILAR(intensity(u, chance_three_plus_mz), 0.9)
  }

  // Parameters: the defaults are the Sage-like rule; the earlier rule (= DeisotopingSettings_{}) maps as named.
  ProSEAlgorithm_test algo;
  TEST_EQUAL(algo.deisotoping_.min_peaks, 2)
  TEST_EQUAL(algo.deisotoping_.charge_cap_precursor, true)
  TEST_EQUAL(algo.deisotoping_.sum_intensity, true)
  Param p = algo.getParameters();
  p.setValue("fragment:deisotope_min_peaks", 3);
  p.setValue("fragment:deisotope_charge_cap", "none");
  p.setValue("fragment:deisotope_sum_intensity", "false");
  algo.setParameters(p);
  TEST_EQUAL(algo.deisotoping_.min_peaks, Settings{}.min_peaks)
  TEST_EQUAL(algo.deisotoping_.charge_cap_precursor, Settings{}.charge_cap_precursor)
  TEST_EQUAL(algo.deisotoping_.sum_intensity, Settings{}.sum_intensity)
}
END_SECTION

START_SECTION(([EXTRA] peptidoform deduplication preserves protein evidence and candidate statistics across chunks))
{
  // Eight target proteins and one decoy hold the same peptide. Without deduplication its copies fill
  // the candidate cap; with it, the cap holds three distinct sequences in every search path.
  const AASequence peptide = AASequence::fromString("THQPSANLDIK");
  vector<FASTAFile::FASTAEntry> db;
  for (int i = 0; i < 8; ++i)
  {
    db.push_back({"P" + std::to_string(i), "", peptide.toString()});
  }
  db.push_back({"DECOY_shared", "", peptide.toString()});
  db.push_back({"P_variant", "", "THQPSALNDIK"});
  db.push_back({"DECOY_variant", "", "THQPSADNLIK"});
  // decoys far from the precursor mass, so that 'decoys' auto takes the database (at least one decoy per two targets)
  for (int i = 0; i < 3; ++i) { db.push_back({"DECOY_heavy" + std::to_string(i), "", std::string(20 + i, 'W') + "K"}); }

  MSSpectrum spectrum;
  TheoreticalSpectrumGenerator generator;
  Param gp = generator.getParameters();
  gp.setValue("add_first_prefix_ion", "true");
  generator.setParameters(gp);
  generator.getSpectrum(spectrum, peptide, 1, 1);
  spectrum.setMSLevel(2);
  spectrum.setNativeID("scan=1");
  Precursor precursor;
  precursor.setMZ(peptide.getMZ(2));
  precursor.setCharge(2);
  spectrum.setPrecursors({precursor});
  PeakMap input;
  input.addSpectrum(spectrum);
  std::string input_file;
  NEW_TMP_FILE(input_file)
  FileHandler().storeExperiment(input_file, input, {FileTypes::MZML});

  ProSEAlgorithm algo;
  Param p = algo.getParameters();
  p.setValue("fragment:mass_tolerance", 20.0);
  p.setValue("fragment:mass_tolerance_unit", "ppm");
  p.setValue("fragment:deisotope", "false");
  p.setValue("fragment:min_mz", 0);
  p.setValue("fragment:min_ion_index", 0);
  p.setValue("fragment:min_matched_ions", 3);
  p.setValue("peptide:missed_cleavages", 0);
  p.setValue("scoring:max_candidates_per_spectrum", 3);
  p.setValue("report:top_hits", 10);
  p.setValue("rescore", "false"); // the search's hits (a run with rescoring keeps rescoring:top_hits for Percolator)
  p.setValue("calibration:enabled", "false");
  p.setValue("FDR:PSM", 0.0);
  p.setValue("FDR:protein", 0.0);
  p.setValue("modifications:fixed", vector<string> {});
  p.setValue("modifications:variable", vector<string> {});
  p.setValue("annotate:PSM", vector<string> {"ALL"});
  p.setValue("peptide:deduplicate", "false");
  algo.setParameters(p);
  PeakMap spectra = input;
  vector<ProteinIdentification> proteins;
  PeptideIdentificationList legacy;
  algo.search(spectra, db, proteins, legacy);
  ABORT_IF(legacy.size() != 1)
  TEST_EQUAL(legacy[0].getHits().size(), 3)
  for (const auto& hit : legacy[0].getHits())
  {
    TEST_EQUAL(hit.getSequence(), peptide) // Protein copies exhaust the candidate cap.
  }

  p.setValue("peptide:deduplicate", "true");
  vector<PeptideHit> reference;
  for (Int chunk_size : {0, 1, 4})
  {
    p.setValue("database:chunk_size", chunk_size);
    algo.setParameters(p);
    spectra = input;
    PeptideIdentificationList ids;
    algo.search(spectra, db, proteins, ids);
    ABORT_IF(ids.size() != 1)
    const auto& hits = ids[0].getHits();
    TEST_EQUAL(hits.size(), 3)
    TEST_EQUAL(hits[0].getSequence(), peptide)
    TEST_EQUAL(hits[0].extractProteinAccessionsSet().size(), 9)
    TEST_EQUAL(hits[0].getMetaValue("target_decoy").toString(), "target+decoy")
    TEST_REAL_SIMILAR(static_cast<double>(hits[0].getMetaValue(Constants::UserParam::LN_NUM_CANDIDATES)), std::log1p(3.0))
    TEST_TRUE(static_cast<double>(hits[0].getMetaValue(Constants::UserParam::DELTA_SCORE)) > 0.0)
    set<string> sequences;
    for (const auto& hit : hits)
    {
      sequences.insert(hit.getSequence().toString());
      if (hit.getSequence().toString() == "THQPSADNLIK") { TEST_EQUAL(hit.getMetaValue("target_decoy").toString(), "decoy") }
    }
    TEST_EQUAL(sequences.size(), 3)
    if (chunk_size == 0) reference = hits;
    else
      TEST_TRUE(hits == reference)

    const auto multi = algo.searchWithModificationAnalysis(vector<string> {input_file, input_file}, db, vector<string> {}, "", false);
    TEST_EQUAL(multi.per_file.size(), 2)
    for (const auto& file : multi.per_file)
    {
      ABORT_IF(file.peptide_ids.size() != 1)
      TEST_TRUE(similar_(file.peptide_ids[0].getHits(), reference))
    }
  }
  // More distinct matches than the cap. Put the best peptide in a later partition.
  // Local scoring would inflate the pool (and its z-score and delta-score features).
  std::rotate(db.begin(), db.begin() + 9, db.end());
  p.setValue("scoring:max_candidates_per_spectrum", 2);
  for (const auto& dedup : {"true", "false"})
  {
    p.setValue("peptide:deduplicate", dedup);
    for (Int chunk_size : {0, 1, 3})
    {
      p.setValue("database:chunk_size", chunk_size);
      algo.setParameters(p);
      spectra = input;
      PeptideIdentificationList ids;
      algo.search(spectra, db, proteins, ids);
      ABORT_IF(ids.size() != 1)
      const auto& hits = ids[0].getHits();
      ABORT_IF(hits.size() != 2)
      TEST_EQUAL(hits[0].getSequence(), peptide)
      TEST_REAL_SIMILAR(static_cast<double>(hits[0].getMetaValue(Constants::UserParam::LN_NUM_CANDIDATES)), std::log1p(2.0))
      if (chunk_size == 0) reference = hits;
      else TEST_TRUE(hits == reference)
      const auto multi = algo.searchWithModificationAnalysis(vector<string> {input_file, input_file}, db, vector<string> {}, "", false);
      TEST_EQUAL(multi.per_file.size(), 2)
      for (const auto& file : multi.per_file)
      {
        ABORT_IF(file.peptide_ids.size() != 1)
        TEST_TRUE(similar_(file.peptide_ids[0].getHits(), reference))
      }
    }
  }
}
END_SECTION

START_SECTION(([EXTRA] fragment:min_matched_ions counts the ions of the scoring, not only those of the fragment index))
{
  // A sparse spectrum of five ions: b2, y1 and y2, which fragment:min_ion_index 2 keeps out of the index, and b5 and y5.
  // The index matches two of them; scored, the candidate matches all five. As Sage's min_matched_peaks, the minimum
  // applies to the five: with 4 the peptide is found, with 6 it is not. (Applied to the two index matches, 4 would
  // have dropped the candidate before it was scored.)
  const AASequence peptide = AASequence::fromString("THQPSANLDIK");
  const vector<FASTAFile::FASTAEntry> db = {{"P1", "", peptide.toString()}};
  MSSpectrum full;
  TheoreticalSpectrumGenerator generator;
  Param gp = generator.getParameters();
  gp.setValue("add_metainfo", "true");
  generator.setParameters(gp);
  generator.getSpectrum(full, peptide, 1, 1);
  const set<std::string> kept_ions = {"b2+", "y1+", "y2+", "b5+", "y5+"};
  MSSpectrum spectrum;
  ABORT_IF(full.getStringDataArrays().empty())
  const auto& names = full.getStringDataArrays()[0];
  for (Size i = 0; i < full.size(); ++i)
  {
    if (kept_ions.count(names[i]) > 0) spectrum.push_back(full[i]);
  }
  TEST_EQUAL(spectrum.size(), kept_ions.size())
  spectrum.setMSLevel(2);
  spectrum.setNativeID("scan=1");
  Precursor precursor;
  precursor.setMZ(peptide.getMZ(2));
  precursor.setCharge(2);
  spectrum.setPrecursors({precursor});

  ProSEAlgorithm algo;
  Param p = algo.getParameters();
  p.setValue("fragment:mass_tolerance", 20.0);
  p.setValue("fragment:mass_tolerance_unit", "ppm");
  p.setValue("fragment:deisotope", "false");
  p.setValue("fragment:min_mz", 0);
  p.setValue("fragment:min_ion_index", 2);
  p.setValue("peptide:missed_cleavages", 0);
  p.setValue("decoys", "ignore");
  p.setValue("rescore", "false");
  p.setValue("calibration:enabled", "false");
  p.setValue("FDR:PSM", 0.0);
  p.setValue("FDR:protein", 0.0);
  p.setValue("modifications:fixed", vector<string> {});
  p.setValue("modifications:variable", vector<string> {});
  p.setValue("annotate:PSM", vector<string> {"ALL"});
  for (int min_matched : {4, 6})
  {
    p.setValue("fragment:min_matched_ions", min_matched);
    algo.setParameters(p);
    PeakMap spectra;
    spectra.addSpectrum(spectrum);
    vector<ProteinIdentification> proteins;
    PeptideIdentificationList ids;
    algo.search(spectra, db, proteins, ids);
    Size hits = 0;
    for (const auto& id : ids)
    {
      for (const auto& hit : id.getHits())
      {
        ++hits;
        TEST_EQUAL(hit.getSequence(), peptide)
        TEST_EQUAL(static_cast<int>(hit.getMetaValue(Constants::UserParam::NUM_MATCHED_PEAKS)), 5)
      }
    }
    TEST_EQUAL(hits, min_matched == 4 ? 1 : 0)
  }
}
END_SECTION

START_SECTION(([EXTRA] every hit gets its own delta score and z-score, not those of the best hit of its spectrum))
{
  // The z-score of any score against the pool; zScore() is that of the best one. Pool 9, 6, 3: mean 6, population
  // SD sqrt(6).
  ProSEAlgorithm_test::CandidatePoolStats_ stats;
  const vector<AASequence> peptides = {AASequence::fromString("PEPTIDEK"), AASequence::fromString("SAMPLER"), AASequence::fromString("THQPSK")};
  stats.add(6.0, peptides[0]);
  stats.add(9.0, peptides[1]);
  stats.add(3.0, peptides[2]);
  TEST_REAL_SIMILAR(stats.zScore(), 3.0 / std::sqrt(6.0))
  TEST_EQUAL(stats.zScore(), stats.zScore(stats.best))
  TEST_EQUAL(stats.zScore(6.0), 0.0)
  TEST_REAL_SIMILAR(stats.zScore(3.0), -3.0 / std::sqrt(6.0))
  // fewer than two candidates, or all of them scored the same: 0 for every score
  ProSEAlgorithm_test::CandidatePoolStats_ single;
  single.add(5.0, peptides[0]);
  TEST_EQUAL(single.zScore(5.0), 0.0)
  ProSEAlgorithm_test::CandidatePoolStats_ flat;
  flat.add(5.0, peptides[0]);
  flat.add(5.0, peptides[1]);
  TEST_EQUAL(flat.zScore(5.0), 0.0)

  // Three peptides of the same mass compete for one spectrum of the first; all three are reported (report:top_hits).
  // The pool holds exactly these three candidates (decoys 'ignore'), so its statistics follow from their scores.
  const AASequence peptide = AASequence::fromString("THQPSANLDIK");
  const vector<FASTAFile::FASTAEntry> db = {{"P1", "", peptide.toString()}, {"P2", "", "THQPSALNDIK"},
                                            {"P3", "", "THQPSADNLIK"}};
  MSSpectrum spectrum;
  TheoreticalSpectrumGenerator().getSpectrum(spectrum, peptide, 1, 1);
  spectrum.setMSLevel(2);
  spectrum.setNativeID("scan=1");
  Precursor precursor;
  precursor.setMZ(peptide.getMZ(2));
  precursor.setCharge(2);
  spectrum.setPrecursors({precursor});
  ProSEAlgorithm algo;
  Param p = algo.getParameters();
  p.setValue("fragment:mass_tolerance", 20.0);
  p.setValue("fragment:mass_tolerance_unit", "ppm");
  p.setValue("fragment:deisotope", "false");
  p.setValue("fragment:min_mz", 0);
  p.setValue("fragment:min_ion_index", 0);
  p.setValue("fragment:min_matched_ions", 3);
  p.setValue("peptide:missed_cleavages", 0);
  p.setValue("report:top_hits", 10);
  p.setValue("rescore", "false");
  p.setValue("decoys", "ignore");
  p.setValue("calibration:enabled", "false");
  p.setValue("FDR:PSM", 0.0);
  p.setValue("FDR:protein", 0.0);
  p.setValue("modifications:fixed", vector<string> {});
  p.setValue("modifications:variable", vector<string> {});
  p.setValue("annotate:PSM", vector<string> {"ALL"});
  algo.setParameters(p);
  PeakMap spectra;
  spectra.addSpectrum(spectrum);
  vector<ProteinIdentification> proteins;
  PeptideIdentificationList ids;
  algo.search(spectra, db, proteins, ids);
  ABORT_IF(ids.size() != 1)
  const vector<PeptideHit>& hits = ids[0].getHits();
  ABORT_IF(hits.size() != 3)
  TEST_EQUAL(hits[0].getSequence(), peptide)
  TEST_TRUE(hits[0].getScore() > hits[1].getScore())
  auto feature = [](const PeptideHit& hit, const std::string& name) { return static_cast<double>(hit.getMetaValue(name)); };
  double sum = 0.0, sumsq = 0.0;
  for (const PeptideHit& hit : hits)
  {
    sum += hit.getScore();
    sumsq += hit.getScore() * hit.getScore();
    // the size of the scored search space is one value per spectrum
    TEST_REAL_SIMILAR(feature(hit, Constants::UserParam::LN_NUM_CANDIDATES), std::log1p(3.0))
  }
  const double mean = sum / 3.0;
  const double sd = std::sqrt(sumsq / 3.0 - mean * mean);
  // the best hit: best minus runner-up
  TEST_REAL_SIMILAR(feature(hits[0], Constants::UserParam::DELTA_SCORE), hits[0].getScore() - hits[1].getScore())
  for (Size rank = 0; rank < hits.size(); ++rank)
  {
    // a hit below the best: its own score minus the best (<= 0), as Sage's delta_best
    if (rank > 0)
    {
      TEST_TRUE(feature(hits[rank], Constants::UserParam::DELTA_SCORE) <= 0.0)
      TEST_REAL_SIMILAR(feature(hits[rank], Constants::UserParam::DELTA_SCORE), hits[rank].getScore() - hits[0].getScore())
    }
    // every hit: the z-score of its own score against the pool
    TEST_REAL_SIMILAR(feature(hits[rank], Constants::UserParam::HYPERSCORE_ZSCORE), (hits[rank].getScore() - mean) / sd)
  }
  TEST_TRUE(feature(hits[1], Constants::UserParam::HYPERSCORE_ZSCORE) < feature(hits[0], Constants::UserParam::HYPERSCORE_ZSCORE))
}
END_SECTION

START_SECTION(([EXTRA] the same peptide with I instead of L is no competitor of the best hit))
{
  // I and L have the same mass, so a spectrum cannot tell THQPSANLDIK from THQPSANIDIK: both get the same score. The
  // margin of the best hit is the one to the best other peptide (THQPSALNDIK), whether or not its twin is searched.
  const AASequence peptide = AASequence::fromString("THQPSANLDIK");
  const vector<FASTAFile::FASTAEntry> without_twin = {{"P1", "", peptide.toString()}, {"P2", "", "THQPSALNDIK"}};
  vector<FASTAFile::FASTAEntry> with_twin = without_twin;
  with_twin.emplace_back("P3", "", "THQPSANIDIK");
  MSSpectrum spectrum;
  TheoreticalSpectrumGenerator().getSpectrum(spectrum, peptide, 1, 1);
  spectrum.setMSLevel(2);
  spectrum.setNativeID("scan=1");
  Precursor precursor;
  precursor.setMZ(peptide.getMZ(2));
  precursor.setCharge(2);
  spectrum.setPrecursors({precursor});
  ProSEAlgorithm algo;
  Param p = algo.getParameters();
  p.setValue("fragment:mass_tolerance", 20.0);
  p.setValue("fragment:mass_tolerance_unit", "ppm");
  p.setValue("fragment:deisotope", "false");
  p.setValue("fragment:min_mz", 0);
  p.setValue("fragment:min_ion_index", 0);
  p.setValue("fragment:min_matched_ions", 3);
  p.setValue("peptide:missed_cleavages", 0);
  p.setValue("report:top_hits", 10);
  p.setValue("rescore", "false");
  p.setValue("decoys", "ignore");
  p.setValue("calibration:enabled", "false");
  p.setValue("FDR:PSM", 0.0);
  p.setValue("FDR:protein", 0.0);
  p.setValue("modifications:fixed", vector<string> {});
  p.setValue("modifications:variable", vector<string> {});
  algo.setParameters(p);
  auto hits_of = [&](const vector<FASTAFile::FASTAEntry>& db)
  {
    PeakMap spectra;
    spectra.addSpectrum(spectrum);
    vector<ProteinIdentification> proteins;
    PeptideIdentificationList ids;
    algo.search(spectra, db, proteins, ids);
    return ids.empty() ? vector<PeptideHit> {} : ids[0].getHits();
  };
  auto delta = [](const PeptideHit& hit) { return static_cast<double>(hit.getMetaValue(Constants::UserParam::DELTA_SCORE)); };

  // The summary itself, in every order of the candidates; the twins may also differ in score (another precursor charge)
  vector<pair<double, AASequence>> candidates = {{9.0, peptide}, {9.0, AASequence::fromString("THQPSANIDIK")},
                                                 {7.0, AASequence::fromString("THQPSANIDLK")}, {5.0, AASequence::fromString("THQPSALNDIK")},
                                                 {4.0, AASequence::fromString("THQPSAIN(Deamidated)DLK")}};
  auto by_score_and_sequence = [](const auto& a, const auto& b)
  {
    return a.first != b.first ? a.first < b.first : a.second.toString() < b.second.toString();
  };
  sort(candidates.begin(), candidates.end(), by_score_and_sequence);
  bool same_margin = true;
  do
  {
    ProSEAlgorithm_test::CandidatePoolStats_ stats;
    for (const auto& [score, sequence] : candidates) { stats.add(score, sequence); }
    same_margin = same_margin && stats.count == 5 && stats.best == 9.0 && stats.second_best == 5.0
      && stats.deltaScore(7.0, peptide) == 2.0 && stats.deltaScore(5.0, AASequence::fromString("THQPSALNDLK")) == -4.0;
  } while (next_permutation(candidates.begin(), candidates.end(), by_score_and_sequence));
  TEST_TRUE(same_margin)
  // a modification makes another peptide
  using Pool = ProSEAlgorithm_test::CandidatePoolStats_;
  TEST_TRUE(Pool::peptideKey(AASequence::fromString("PEPTIDEM(Oxidation)K")) == Pool::peptideKey(AASequence::fromString("PEPTLDEM(Oxidation)K")))
  TEST_TRUE(Pool::peptideKey(AASequence::fromString("PEPTIDEM(Oxidation)K")) != Pool::peptideKey(AASequence::fromString("PEPTIDEMK")))

  const vector<PeptideHit> alone = hits_of(without_twin);
  ABORT_IF(alone.size() != 2)
  const double margin = alone[0].getScore() - alone[1].getScore();
  TEST_TRUE(margin > 1.0)
  TEST_REAL_SIMILAR(delta(alone[0]), margin)

  const vector<PeptideHit> hits = hits_of(with_twin);
  ABORT_IF(hits.size() != 3)
  TEST_REAL_SIMILAR(hits[0].getScore(), hits[1].getScore())
  // both twins lead the other peptide by the same margin, which has its own (negative) distance to them
  TEST_REAL_SIMILAR(delta(hits[0]), margin)
  TEST_REAL_SIMILAR(delta(hits[1]), margin)
  TEST_EQUAL(hits[2].getSequence().toString(), "THQPSALNDIK")
  TEST_REAL_SIMILAR(delta(hits[2]), -margin)
}
END_SECTION

START_SECTION(([EXTRA] a candidate that fragment:min_matched_ions drops is in its pool, but not its best or runner-up))
{
  // Pool 9 (not reportable), 6, 3: mean, SD and count over all three, best and runner-up over the other two
  ProSEAlgorithm_test::CandidatePoolStats_ stats;
  stats.add(9.0, AASequence::fromString("PEPTIDEK"), false);
  stats.add(6.0, AASequence::fromString("SAMPLER"));
  stats.add(3.0, AASequence::fromString("THQPSK"));
  TEST_EQUAL(stats.count, 3)
  TEST_EQUAL(stats.best, 6.0)
  TEST_EQUAL(stats.second_best, 3.0)
  TEST_REAL_SIMILAR(stats.deltaScore(), 3.0)
  TEST_EQUAL(stats.zScore(), 0.0) // 6 is the mean of the pool

  // Two peptides of the same mass. GASPVTLK matches four intense peaks (b3, b4, y3, y4), VTLGASPK five weak ones
  // (b3, b4, y3, y4, y5); every ion belongs to one of them. With fragment:min_matched_ions 4 both are reported,
  // GASPVTLK first; with 5 only VTLGASPK: its delta score is its own score (GASPVTLK is not its runner-up), and the
  // pool still counts both candidates.
  const AASequence strong = AASequence::fromString("GASPVTLK");
  const AASequence weak = AASequence::fromString("VTLGASPK");
  const vector<FASTAFile::FASTAEntry> db = {{"P1", "", strong.toString()}, {"P2", "", weak.toString()}};
  TheoreticalSpectrumGenerator generator;
  Param gp = generator.getParameters();
  gp.setValue("add_metainfo", "true");
  generator.setParameters(gp);
  MSSpectrum spectrum;
  for (const auto& [sequence, ions, intensity] : {std::make_tuple(strong, set<std::string> {"b3+", "b4+", "y3+", "y4+"}, 100.0f),
                                                  std::make_tuple(weak, set<std::string> {"b3+", "b4+", "y3+", "y4+", "y5+"}, 1.0f)})
  {
    MSSpectrum full;
    generator.getSpectrum(full, sequence, 1, 1);
    ABORT_IF(full.getStringDataArrays().empty())
    for (Size i = 0; i < full.size(); ++i)
    {
      if (ions.count(full.getStringDataArrays()[0][i]) == 0) continue;
      Peak1D peak = full[i];
      peak.setIntensity(intensity);
      spectrum.push_back(peak);
    }
  }
  TEST_EQUAL(spectrum.size(), 9)
  spectrum.sortByPosition();
  spectrum.setMSLevel(2);
  spectrum.setNativeID("scan=1");
  Precursor precursor;
  precursor.setMZ(strong.getMZ(2));
  precursor.setCharge(2);
  spectrum.setPrecursors({precursor});

  ProSEAlgorithm algo;
  Param p = algo.getParameters();
  p.setValue("fragment:mass_tolerance", 20.0);
  p.setValue("fragment:mass_tolerance_unit", "ppm");
  p.setValue("fragment:deisotope", "false");
  p.setValue("fragment:min_mz", 0);
  p.setValue("fragment:min_ion_index", 0);
  p.setValue("peptide:missed_cleavages", 0);
  p.setValue("report:top_hits", 5);
  p.setValue("rescore", "false");
  p.setValue("decoys", "ignore");
  p.setValue("calibration:enabled", "false");
  p.setValue("FDR:PSM", 0.0);
  p.setValue("FDR:protein", 0.0);
  p.setValue("modifications:fixed", vector<string> {});
  p.setValue("modifications:variable", vector<string> {});
  p.setValue("annotate:PSM", vector<string> {"ALL"});
  auto feature = [](const PeptideHit& hit, const std::string& name) { return static_cast<double>(hit.getMetaValue(name)); };
  double strong_score = 0.0;
  for (int min_matched : {4, 5})
  {
    p.setValue("fragment:min_matched_ions", min_matched);
    algo.setParameters(p);
    PeakMap spectra;
    spectra.addSpectrum(spectrum);
    vector<ProteinIdentification> proteins;
    PeptideIdentificationList ids;
    algo.search(spectra, db, proteins, ids);
    ABORT_IF(ids.size() != 1)
    const vector<PeptideHit>& hits = ids[0].getHits();
    TEST_EQUAL(hits.size(), min_matched == 4 ? 2 : 1)
    ABORT_IF(hits.empty())
    if (min_matched == 4)
    {
      ABORT_IF(hits.size() != 2)
      TEST_EQUAL(hits[0].getSequence(), strong)
      TEST_EQUAL(hits[1].getSequence(), weak)
      strong_score = hits[0].getScore();
      TEST_REAL_SIMILAR(feature(hits[0], Constants::UserParam::DELTA_SCORE), hits[0].getScore() - hits[1].getScore())
      continue;
    }
    const PeptideHit& hit = hits[0];
    TEST_EQUAL(hit.getSequence(), weak)
    TEST_TRUE(hit.getScore() < strong_score)
    // no reportable runner-up: best minus 0
    TEST_REAL_SIMILAR(feature(hit, Constants::UserParam::DELTA_SCORE), hit.getScore())
    // the pool still holds both candidates, and the reported one is the lower of two: z-score -1
    TEST_REAL_SIMILAR(feature(hit, Constants::UserParam::LN_NUM_CANDIDATES), std::log1p(2.0))
    TEST_REAL_SIMILAR(feature(hit, Constants::UserParam::HYPERSCORE_ZSCORE), -1.0)
  }
}
END_SECTION

START_SECTION(([EXTRA] peptidoform deduplication keeps separate charge and isotope hypotheses))
{
  const AASequence peptide = AASequence::fromString("THQPSANLDIK");
  const vector<FASTAFile::FASTAEntry> db = {{"P1", "", peptide.toString()}, {"P2", "", peptide.toString()}};
  MSSpectrum spectrum;
  TheoreticalSpectrumGenerator().getSpectrum(spectrum, peptide, 1, 1);
  spectrum.setMSLevel(2);
  spectrum.setNativeID("scan=1");
  Precursor precursor;
  spectrum.setPrecursors({precursor});
  ProSEAlgorithm algo;
  Param p = algo.getParameters();
  p.setValue("peptide:deduplicate", "true");
  p.setValue("fragment:mass_tolerance", 20.0);
  p.setValue("fragment:mass_tolerance_unit", "ppm");
  p.setValue("fragment:deisotope", "false");
  p.setValue("fragment:min_matched_ions", 3);
  p.setValue("precursor:mass_tolerance_unit", "Da");
  p.setValue("precursor:min_charge", 2);
  p.setValue("precursor:max_charge", 3);
  p.setValue("precursor:isotope_error_min", 0);
  p.setValue("precursor:isotope_error_max", 1);
  p.setValue("report:top_hits", 10);
  p.setValue("calibration:enabled", "false");
  p.setValue("FDR:PSM", 0.0);
  p.setValue("decoys", "ignore");
  p.setValue("modifications:fixed", vector<string> {});
  p.setValue("modifications:variable", vector<string> {});
  p.setValue("annotate:PSM", vector<string> {"ALL"});
  for (bool unknown_charge : {false, true})
  {
    // Closed windows overlap two isotope assignments; the open window admits
    // two precursor charges but (by design) no separate isotope hypotheses.
    const double tolerance = unknown_charge ? 1000.0 : 0.75;
    p.setValue("precursor:mass_tolerance_lower", tolerance);
    p.setValue("precursor:mass_tolerance_upper", tolerance);
    spectrum.getPrecursors()[0].setMZ(peptide.getMZ(2) - (unknown_charge ? 0.0 : 0.25));
    spectrum.getPrecursors()[0].setCharge(unknown_charge ? 0 : 2);
    for (Int chunk_size : {0, 1})
    {
      p.setValue("database:chunk_size", chunk_size);
      algo.setParameters(p);
      PeakMap spectra;
      spectra.addSpectrum(spectrum);
      vector<ProteinIdentification> proteins;
      PeptideIdentificationList ids;
      algo.search(spectra, db, proteins, ids);
      ABORT_IF(ids.size() != 1)
      TEST_EQUAL(ids[0].getHits().size(), 2)
      set<int> hypotheses;
      for (const auto& hit : ids[0].getHits())
      {
        TEST_EQUAL(hit.getSequence(), peptide)
        TEST_REAL_SIMILAR(static_cast<double>(hit.getMetaValue(Constants::UserParam::LN_NUM_CANDIDATES)), std::log1p(2.0))
        hypotheses.insert(unknown_charge ? hit.getCharge() : static_cast<int>(hit.getMetaValue(Constants::UserParam::ISOTOPE_ERROR)));
      }
      // isotope errors 0 and +1 searched (added to the observed mass) are reported as observed minus theoretical
      TEST_TRUE(hypotheses == (unknown_charge ? set<int> {2, 3} : set<int> {0, -1}))
    }
  }
}
END_SECTION

START_SECTION(([EXTRA] scoring:fragment_charges scores multiply charged fragments of spectra that are not deisotoped))
{
  // Only doubly charged fragments of a 3+ precursor, as ion-trap CID spectra often hold them.
  const AASequence peptide = AASequence::fromString("THQPSANLDIK");
  const vector<FASTAFile::FASTAEntry> fasta_db = {{"P01", "Test", peptide.toString()}};
  TheoreticalSpectrumGenerator tsg;
  MSSpectrum spec;
  tsg.getSpectrum(spec, peptide, 2, 2);
  spec.setMSLevel(2);
  spec.setRT(100.0);
  spec.setNativeID("scan=1");
  Precursor prec;
  prec.setMZ(peptide.getMZ(3));
  prec.setCharge(3);
  prec.setActivationMethods({Precursor::ActivationMethod::CID});
  spec.setPrecursors({prec});

  ProSEAlgorithm algo;
  Param p = algo.getParameters();
  TEST_EQUAL(p.getValue("scoring:fragment_charges").toString(), "auto")
  p.setValue("fragment:mass_tolerance", 0.01);
  p.setValue("fragment:mass_tolerance_unit", "Da");
  p.setValue("fragment:deisotope", "false");
  p.setValue("fragment:min_ion_index", 0);
  p.setValue("fragment:min_matched_ions", 3);
  p.setValue("fragment:min_mz", 0);
  p.setValue("decoys", "ignore");
  p.setValue("calibration:enabled", "false");
  p.setValue("modifications:fixed", vector<string>{});
  p.setValue("modifications:variable", vector<string>{});
  p.setValue("annotate:PSM", vector<string>{"ALL"});
  p.setValue("FDR:PSM", 0.0);

  auto search = [&](const Param& params, int charge, vector<ProteinIdentification>& proteins)
  {
    algo.setParameters(params);
    PeakMap spectra;
    MSSpectrum input = spec;
    input.getPrecursors()[0].setCharge(charge);
    input.getPrecursors()[0].setMZ(peptide.getMZ(charge));
    spectra.addSpectrum(input);
    PeptideIdentificationList peptides;
    const auto result = algo.search(spectra, fasta_db, proteins, peptides);
    TEST_TRUE(result == ProSEAlgorithm::ExitCodes::EXECUTION_OK)
    return peptides;
  };
  vector<ProteinIdentification> proteins;
  p.setValue("scoring:fragment_charges", "single");
  TEST_TRUE(search(p, 3, proteins).empty()) // 1+ theory cannot explain the doubly charged peaks.
  ABORT_IF(proteins.size() != 1)
  TEST_EQUAL(proteins[0].getSearchParameters().getMetaValue("scoring:fragment_charges_resolved").toString(), "single")

  p.setValue("scoring:fragment_charges", "multiple");
  const auto multiple = search(p, 3, proteins);
  ABORT_IF(multiple.size() != 1 || multiple[0].getHits().empty())
  const PeptideHit& hit = multiple[0].getHits()[0];
  TEST_EQUAL(hit.getSequence(), peptide)
  TEST_TRUE(hit.getScore() > 0.0)
  TEST_TRUE(static_cast<int>(hit.getMetaValue(Constants::UserParam::NUM_MATCHED_PEAKS)) >= 10)
  const double matched_prefix = hit.getMetaValue(Constants::UserParam::MATCHED_PREFIX_IONS);
  TEST_REAL_SIMILAR(static_cast<double>(hit.getMetaValue(Constants::UserParam::MATCHED_PREFIX_IONS_FRACTION)), matched_prefix / (2.0 * peptide.size()))
  TEST_FALSE(hit.getPeakAnnotations().empty())
  for (const auto& annotation : hit.getPeakAnnotations())
  {
    TEST_EQUAL(annotation.charge, 2)
  }
  TEST_EQUAL(proteins[0].getSearchParameters().getMetaValue("scoring:fragment_charges").toString(), "multiple")
  TEST_EQUAL(proteins[0].getSearchParameters().getMetaValue("scoring:fragment_charges_resolved").toString(), "multiple")
  // Unknown precursor charge: the hit takes the charge that was scored, and so do its annotations.
  {
    algo.setParameters(p);
    PeakMap spectra;
    MSSpectrum input = spec;
    input.getPrecursors()[0].setCharge(0);
    spectra.addSpectrum(input);
    PeptideIdentificationList unknown_charge;
    TEST_TRUE(algo.search(spectra, fasta_db, proteins, unknown_charge) == ProSEAlgorithm::ExitCodes::EXECUTION_OK)
    ABORT_IF(unknown_charge.size() != 1 || unknown_charge[0].getHits().empty())
    const PeptideHit& unknown_hit = unknown_charge[0].getHits()[0];
    TEST_EQUAL(unknown_hit.getSequence(), peptide)
    TEST_EQUAL(unknown_hit.getCharge(), 3)
    TEST_FALSE(unknown_hit.getPeakAnnotations().empty())
    for (const auto& annotation : unknown_hit.getPeakAnnotations())
    {
      TEST_EQUAL(annotation.charge, 2)
    }
  }
  TEST_TRUE(search(p, 2, proteins).empty()) // A 2+ precursor gets no 2+ fragments.
  p.setValue("fragment:max_charge", 1);
  TEST_TRUE(search(p, 3, proteins).empty()) // The fragment charge cap applies.
  p.setValue("fragment:max_charge", 2);

  // 'auto' scores multiple charges exactly when the spectra are not deisotoped: with
  // fragment:deisotope=false, and at an ion-trap tolerance the deisotoper does not support.
  const auto explicit_multiple = search(p, 3, proteins);
  p.setValue("scoring:fragment_charges", "auto");
  for (int chunk_size : {0, 1})
  {
    p.setValue("database:chunk_size", chunk_size);
    const auto automatic = search(p, 3, proteins);
    ABORT_IF(automatic.size() != 1)
    TEST_TRUE(automatic[0].getHits() == explicit_multiple[0].getHits())
    TEST_EQUAL(proteins[0].getSearchParameters().getMetaValue("scoring:fragment_charges").toString(), "auto")
    TEST_EQUAL(proteins[0].getSearchParameters().getMetaValue("scoring:fragment_charges_resolved").toString(), "multiple")
  }
  p.setValue("database:chunk_size", 0);
  p.setValue("fragment:deisotope", "auto");
  p.setValue("fragment:mass_tolerance", 0.5);
  TEST_EQUAL(search(p, 3, proteins).size(), 1)
  TEST_EQUAL(proteins[0].getSearchParameters().getMetaValue("scoring:fragment_charges_resolved").toString(), "multiple")
  // High-resolution spectra are deisotoped to charge 1, so 'auto' keeps single charges.
  p.setValue("fragment:mass_tolerance", 20.0);
  p.setValue("fragment:mass_tolerance_unit", "ppm");
  search(p, 3, proteins);
  ABORT_IF(proteins.size() != 1)
  TEST_EQUAL(proteins[0].getSearchParameters().getMetaValue("scoring:fragment_charges_resolved").toString(), "single")
  // the deisotoping rule is recorded with the search parameters
  TEST_EQUAL(static_cast<int>(proteins[0].getSearchParameters().getMetaValue("fragment:deisotope_min_peaks")), 2)
  TEST_EQUAL(proteins[0].getSearchParameters().getMetaValue("fragment:deisotope_charge_cap").toString(), "precursor")
  TEST_EQUAL(proteins[0].getSearchParameters().getMetaValue("fragment:deisotope_sum_intensity").toString(), "true")

  // The precursor-calibration pass scores with the same fragment charges.
  p.setValue("fragment:deisotope", "false");
  p.setValue("fragment:mass_tolerance", 0.01);
  p.setValue("fragment:mass_tolerance_unit", "Da");
  p.setValue("calibration:enabled", "true");
  p.setValue("calibration:precursor_sigma_factor", 4.0); // these sections test the precursor window (off by default)
  p.setValue("calibration:subset_ratio", 1.0);
  p.setValue("calibration:min_psms", 1);
  ProSEAlgorithm_test calibrated;
  calibrated.setParameters(p);
  TEST_EQUAL(calibrated.scoringMaxCharge_(3), 2)
  TEST_EQUAL(calibrated.scoringMaxCharge_(2), 1)
  PeakMap spectra;
  spectra.addSpectrum(spec);
  PeptideIdentificationList peptide_ids;
  TEST_TRUE(calibrated.search(spectra, fasta_db, proteins, peptide_ids) == ProSEAlgorithm::ExitCodes::EXECUTION_OK)
  TEST_TRUE(calibrated.last_calibration_result_.success)
  TEST_EQUAL(peptide_ids.size(), 1)
}
END_SECTION

START_SECTION(([EXTRA] raw retrieval recovers a candidate removed by scoring peak selection))
{
  const AASequence peptide = AASequence::fromString("THQPSANLDIK");
  const vector<FASTAFile::FASTAEntry> db = {{"P01", "", peptide.toString()}, {"P02", "", "VLVLDTDYK"}};
  MSSpectrum spectrum;
  TheoreticalSpectrumGenerator generator;
  Param gp = generator.getParameters();
  gp.setValue("add_metainfo", "true");
  generator.setParameters(gp);
  generator.getSpectrum(spectrum, peptide, 1, 1);
  // The most intense peak is y2, which fragment:min_ion_index 2 keeps out of the fragment index: the one peak that
  // peaks:keep_n 1 leaves cannot retrieve the candidate, the raw spectrum can.
  ABORT_IF(spectrum.getStringDataArrays().empty())
  Size y2_peaks = 0;
  for (Size i = 0; i < spectrum.size(); ++i)
  {
    if (spectrum.getStringDataArrays()[0][i] == "y2+") { spectrum[i].setIntensity(2.0f); ++y2_peaks; }
  }
  TEST_EQUAL(y2_peaks, 1)
  spectrum.getStringDataArrays().clear();
  spectrum.setMSLevel(2);
  spectrum.setNativeID("scan=1");
  Precursor precursor;
  precursor.setMZ(peptide.getMZ(2));
  precursor.setCharge(2);
  spectrum.setPrecursors({precursor});
  PeakMap input;
  input.addSpectrum(spectrum);
  std::string input_file;
  NEW_TMP_FILE(input_file)
  FileHandler().storeExperiment(input_file, input, {FileTypes::MZML});

  ProSEAlgorithm algo;
  Param p = algo.getParameters();
  TEST_EQUAL(p.getValue("fragment:query_spectrum").toString(), "auto")
  TEST_EQUAL(p.getValue("peaks:window_type").toString(), "auto")
  p.setValue("peaks:keep_n", 1);
  p.setValue("fragment:min_ion_index", 2);
  p.setValue("fragment:deisotope", "false");
  p.setValue("fragment:mass_tolerance", 20.0);
  p.setValue("fragment:mass_tolerance_unit", "ppm");
  p.setValue("decoys", "ignore");
  p.setValue("calibration:enabled", "false");
  p.setValue("FDR:PSM", 0.0);
  p.setValue("modifications:fixed", vector<string> {});
  p.setValue("modifications:variable", vector<string> {});
  // fragment:min_matched_ions counts the matches among the scored peaks, also for a candidate of raw retrieval: at the
  // default (5), the raw spectrum retrieves the candidate (more than five index matches), but its one scoring peak
  // matches one ion, so it is not reported.
  TEST_EQUAL(static_cast<int>(p.getValue("fragment:min_matched_ions")), 5)
  p.setValue("fragment:query_spectrum", "raw");
  algo.setParameters(p);
  {
    PeakMap spectra = input;
    vector<ProteinIdentification> proteins;
    PeptideIdentificationList peptides;
    algo.search(spectra, db, proteins, peptides);
    TEST_EQUAL(peptides.size(), 0)
  }
  // With 1, the one scoring peak suffices.
  p.setValue("fragment:min_matched_ions", 1);
  {
    // keep_n=1 leaves one scoring peak, y2; HyperScore of one matched peak of (normalized) intensity 1 is ln(1 + 1).
    const double expected_score = std::log1p(1.0);
    for (const std::string mode : {"processed", "raw", "auto"}) // 'auto' resolves to 'raw' at 20 ppm
    {
      p.setValue("fragment:query_spectrum", mode);
      for (Int chunk_size : {0, 1})
      {
        p.setValue("database:chunk_size", chunk_size);
        algo.setParameters(p);
        PeakMap spectra = input;
        vector<ProteinIdentification> proteins;
        PeptideIdentificationList peptides;
        algo.search(spectra, db, proteins, peptides);
        TEST_EQUAL(peptides.size(), mode == "processed" ? 0 : 1)
        if (! peptides.empty())
        {
          TEST_EQUAL(peptides[0].getHits()[0].getSequence(), peptide)
          TEST_REAL_SIMILAR(peptides[0].getHits()[0].getScore(), expected_score)
          TEST_EQUAL(proteins[0].getSearchParameters().getMetaValue("fragment:query_spectrum").toString(), mode)
          TEST_EQUAL(proteins[0].getSearchParameters().getMetaValue("fragment:query_spectrum_resolved").toString(), "raw")
          TEST_EQUAL(peptides[0].getScoreType(), "ln(hyperscore)")
        }
        const auto files = algo.searchWithModificationAnalysis(vector<std::string> {input_file, input_file}, db, vector<std::string> {}, "", false);
        TEST_EQUAL(files.per_file.size(), 2)
        for (const auto& result : files.per_file)
        {
          TEST_EQUAL(result.peptide_ids.size(), peptides.size())
          if (! result.peptide_ids.empty())
          {
            TEST_EQUAL(result.peptide_ids[0].getHits()[0].getSequence(), peptide)
            TEST_REAL_SIMILAR(result.peptide_ids[0].getHits()[0].getScore(), expected_score)
          }
        }
      }
    }
  }
  // At an ion-trap tolerance, 'auto' retrieves candidates with the processed peak list.
  p.setValue("fragment:query_spectrum", "auto");
  p.setValue("fragment:mass_tolerance", 0.5);
  p.setValue("fragment:mass_tolerance_unit", "Da");
  p.setValue("database:chunk_size", 0);
  algo.setParameters(p);
  {
    PeakMap spectra = input;
    vector<ProteinIdentification> proteins;
    PeptideIdentificationList peptides;
    algo.search(spectra, db, proteins, peptides);
    ABORT_IF(proteins.size() != 1)
    TEST_EQUAL(proteins[0].getSearchParameters().getMetaValue("fragment:query_spectrum_resolved").toString(), "processed")
  }
}
END_SECTION

START_SECTION(([EXTRA] high resolution local filtering preserves short final windows and aligned peak data))
{
  auto filter = [](double tolerance, bool ppm, const std::string& mode) {
    PeakMap exp;
    MSSpectrum spectrum;
    spectrum.setMSLevel(2);
    spectrum.setNativeID("scan=17");
    const std::vector<double> mz {100.0, 110.0, 120.0, 200.0, 201.0};
    const std::vector<float> intensity {5.0f, 5.0f, 5.0f, 7.0f, 2.0f};
    spectrum.getFloatDataArrays().emplace_back();
    spectrum.getFloatDataArrays().back().setName("ion_mobility");
    spectrum.getStringDataArrays().emplace_back();
    spectrum.getStringDataArrays().back().setName("annotation");
    spectrum.getIntegerDataArrays().emplace_back();
    spectrum.getIntegerDataArrays().back().setName("original_index");
    for (Size i = 0; i < mz.size(); ++i)
    {
      Peak1D peak;
      peak.setMZ(mz[i]);
      peak.setIntensity(intensity[i]);
      spectrum.push_back(peak);
      spectrum.getIntegerDataArrays().back().push_back(static_cast<Int>(i));
      spectrum.getFloatDataArrays().back().push_back(static_cast<float>(i) / 10.0f);
      spectrum.getStringDataArrays().back().push_back(std::to_string(i));
    }
    exp.addSpectrum(spectrum);
    ProSEAlgorithm_test::preprocessSpectra_(exp, tolerance, ppm, false, 400, 2, mode);
    return exp[0];
  };

  const MSSpectrum full = filter(20.0, true, "auto");
  TEST_EQUAL(full.size(), 4)
  TEST_EQUAL(full.getNativeID(), "scan=17")
  TEST_REAL_SIMILAR(full[0].getMZ(), 100.0)
  TEST_REAL_SIMILAR(full[1].getMZ(), 110.0)
  TEST_REAL_SIMILAR(full[2].getMZ(), 200.0)
  TEST_REAL_SIMILAR(full[3].getMZ(), 201.0)
  TEST_EQUAL(full.getIntegerDataArrays()[0][0], 0)
  TEST_EQUAL(full.getIntegerDataArrays()[0][1], 1)
  TEST_EQUAL(full.getIntegerDataArrays()[0][2], 3)
  TEST_EQUAL(full.getIntegerDataArrays()[0][3], 4)
  TEST_EQUAL(full.getFloatDataArrays()[0].getName(), "ion_mobility")
  TEST_EQUAL(full.getStringDataArrays()[0].getName(), "annotation")
  for (Size i = 0; i < full.size(); ++i)
  {
    const Int original_index = full.getIntegerDataArrays()[0][i];
    TEST_REAL_SIMILAR(full.getFloatDataArrays()[0][i], original_index / 10.0)
    TEST_EQUAL(full.getStringDataArrays()[0][i], std::to_string(original_index))
  }
  TEST_TRUE(full == filter(20.0, true, "jump_full"))
  TEST_TRUE(full == filter(100.0, true, "auto"))
  TEST_TRUE(full == filter(0.1, false, "auto"))
  TEST_TRUE(full == filter(0.5, false, "jump_full"))

  // Legacy jump filtering rounds the short final window's quota down to zero.
  const MSSpectrum legacy = filter(20.0, true, "jump");
  TEST_EQUAL(legacy.size(), 2)
  TEST_TRUE(legacy == filter(0.5, false, "auto"))
  TEST_TRUE(legacy == filter(101.0, true, "auto"))
  TEST_TRUE(legacy == filter(0.1001, false, "auto"))

  PeakMap empty;
  empty.addSpectrum(MSSpectrum());
  ProSEAlgorithm_test::preprocessSpectra_(empty, 20.0, true, false, 400, 20);
  TEST_TRUE(empty[0].empty())

  PeakMap singleton;
  MSSpectrum spectrum;
  Peak1D peak;
  peak.setMZ(1000.0);
  peak.setIntensity(1000.0);
  spectrum.push_back(peak);
  singleton.addSpectrum(spectrum);
  ProSEAlgorithm_test::preprocessSpectra_(singleton, 20.0, true, false, 400, 20);
  TEST_EQUAL(singleton[0].size(), 1)
  TEST_REAL_SIMILAR(singleton[0][0].getMZ(), 1000.0)
}
END_SECTION


START_SECTION(([EXTRA] auto peak retention (peaks:keep_n=0) is resolution-aware))
{
  // Low-resolution fragment tolerances admit many spurious matches; auto retention keeps far
  // fewer peaks at low-res than at high-res (where behavior is unchanged). A dense spectrum so
  // the cap actually bites.
  auto dense = []() {
    PeakMap exp; MSSpectrum s; s.setMSLevel(2);
    Precursor p; p.setMZ(800.0); p.setCharge(2); s.setPrecursors({p}); s.setRT(1.0);
    for (int i = 0; i < 500; ++i) { Peak1D pk; pk.setMZ(150.0 + i * 3.0); pk.setIntensity(1.0 + (i % 50)); s.push_back(pk); }
    s.sortByPosition(); exp.addSpectrum(s); return exp;
  };
  PeakMap hi = dense();  // high-res (0.02 Da, within deisotoper range) -> legacy cap (400)
  ProSEAlgorithm_test::preprocessSpectra_(hi, 0.02, false, false, 0, 20);
  PeakMap lo = dense();  // low-res (0.5 Da) -> auto formula -> ~80
  ProSEAlgorithm_test::preprocessSpectra_(lo, 0.5, false, false, 0, 20);
  TEST_TRUE(lo[0].size() < hi[0].size())   // low-res retains strictly fewer peaks
  TEST_TRUE(lo[0].size() <= 90)            // auto cap at 0.5 Da is 80 (+ headroom)
  TEST_TRUE(lo[0].size() >= 60)            // clamp floor
  PeakMap ov = dense();                    // explicit value overrides auto, any resolution
  ProSEAlgorithm_test::preprocessSpectra_(ov, 0.5, false, false, 50, 20);
  TEST_TRUE(ov[0].size() <= 50)
}
END_SECTION

START_SECTION(([EXTRA] fragment:deisotope parameter + validation (OpenMS#9619)))
{
  ProSEAlgorithm_test algo;
  // Default is the instrument-aware "auto".
  TEST_EQUAL(algo.getParameters().getValue("fragment:deisotope").toString(), "auto")

  // deisotope=true with a low-resolution (Da > 0.1) tolerance is rejected up front,
  // rather than aborting later inside the search.
  Param p = algo.getParameters();
  p.setValue("fragment:deisotope", "true");
  p.setValue("fragment:mass_tolerance", 0.5);
  p.setValue("fragment:mass_tolerance_unit", "Da");
  TEST_EXCEPTION(Exception::InvalidParameter, algo.setParameters(p))

  // deisotope=true with a high-resolution tolerance is accepted.
  p.setValue("fragment:mass_tolerance", 0.02);
  p.setValue("fragment:mass_tolerance_unit", "Da");
  algo.setParameters(p);
  TEST_EQUAL(algo.getParameters().getValue("fragment:deisotope").toString(), "true")

  // "auto" and "false" accept any tolerance (incl. low-res).
  p.setValue("fragment:deisotope", "auto");
  p.setValue("fragment:mass_tolerance", 0.5);
  p.setValue("fragment:mass_tolerance_unit", "Da");
  algo.setParameters(p);
  p.setValue("fragment:deisotope", "false");
  algo.setParameters(p);
  TEST_EQUAL(algo.getParameters().getValue("fragment:deisotope").toString(), "false")
}
END_SECTION

START_SECTION(([EXTRA] preprocessSpectra_ removes only peaks without intensity, so results do not depend on the intensity scale))
{
  // Zero-intensity peaks are dropped; every positive intensity survives, however small on an
  // absolute scale. The ThresholdMower default of 0.05 absolute, applied before normalization,
  // deleted real peaks from intensity-scaled spectra.
  {
    PeakMap exp;
    MSSpectrum s;
    s.setMSLevel(2);
    s.setRT(1.0);
    Precursor prec;
    prec.setMZ(500.0);
    prec.setCharge(2);
    s.getPrecursors().push_back(prec);
    const std::vector<std::pair<double, float>> peaks = {
      {110.07, 0.0f}, {120.08, 1e-4f}, {130.10, 0.01f}, {200.10, 0.04f}, {300.20, 0.5f}, {350.25, 1.0f}};
    for (const auto& [mz, intensity] : peaks) s.emplace_back(mz, intensity);
    exp.addSpectrum(s);
    ProSEAlgorithm_test::preprocessSpectra_(exp, 20.0, true, false, 0, 20);
    ABORT_IF(exp.size() != 1)
    TEST_EQUAL(exp[0].size(), 5) // the empty peak is gone, the weak ones stay
    TEST_REAL_SIMILAR(exp[0][0].getMZ(), 120.08)
    TEST_TRUE(exp[0][0].getIntensity() > 0.0f)
  }

  // Spectra scaled to a base peak of 1e-3 (every peak below the old cutoff) give the same
  // identifications and scores as the unscaled spectra.
  const vector<double> no_shift(12, 0.0);
  PeakMap spectra = build_calibration_spectra_(no_shift);
  PeakMap scaled = spectra;
  for (MSSpectrum& spectrum : scaled)
  {
    for (Peak1D& peak : spectrum) peak.setIntensity(peak.getIntensity() * 1e-3f);
  }
  auto fasta_db = calibration_fasta_db_();

  ProSEAlgorithm algo;
  configure_calibration_params_(algo, 20.0, 30.0, 3);
  Param p = algo.getParameters();
  p.setValue("calibration:enabled", "false");
  algo.setParameters(p);

  vector<ProteinIdentification> prot_ids, scaled_prot_ids;
  PeptideIdentificationList pep_ids, scaled_pep_ids;
  TEST_EQUAL(algo.search(spectra, fasta_db, prot_ids, pep_ids) == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  TEST_EQUAL(algo.search(scaled, fasta_db, scaled_prot_ids, scaled_pep_ids) == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  const std::map<std::string, PeptideHit> hits = top_hits_by_spectrum_(pep_ids);
  const std::map<std::string, PeptideHit> scaled_hits = top_hits_by_spectrum_(scaled_pep_ids);
  TEST_TRUE(hits.size() > 0)
  TEST_EQUAL(scaled_hits.size(), hits.size())
  for (const auto& [reference, hit] : hits)
  {
    const auto it = scaled_hits.find(reference);
    TEST_EQUAL(it != scaled_hits.end(), true)
    if (it == scaled_hits.end()) continue;
    TEST_EQUAL(it->second.getSequence(), hit.getSequence())
    TEST_EQUAL(it->second.getCharge(), hit.getCharge())
    TEST_REAL_SIMILAR(it->second.getScore(), hit.getScore())
  }
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
START_SECTION(([EXTRA] ProSE searches initial methionine loss by default in single and chunked multi - file searches))
{
  const vector<FASTAFile::FASTAEntry> database {{"target", "", "MPEPTIDER"}, {"DECOY_control", "", "MPEPTIDEK"}};
  vector<AASequence> sequences {AASequence::fromString("PEPTIDER"), AASequence::fromString("PEPTIDER"), AASequence::fromString("PEPTIDEK"),
                                AASequence::fromString("MPEPTIDER")};
  sequences[1].setNTerminalModification("Acetyl (Protein N-term)");
  PeakMap original;
  for (Size i = 0; i < sequences.size(); ++i)
  {
    MSSpectrum spectrum;
    TheoreticalSpectrumGenerator().getSpectrum(spectrum, sequences[i], 1, 1);
    spectrum.sortByPosition();
    spectrum.setMSLevel(2);
    spectrum.setRT(i + 1);
    spectrum.setNativeID("scan=" + std::to_string(i + 1));
    Precursor precursor;
    precursor.setCharge(2);
    precursor.setMZ(sequences[i].getMZ(2));
    spectrum.setPrecursors({precursor});
    original.addSpectrum(spectrum);
  }
  std::string spectrum_file;
  NEW_TMP_FILE(spectrum_file)
  spectrum_file += ".mzML";
  FileHandler().storeExperiment(spectrum_file, original, {FileTypes::MZML});
  ProSEAlgorithm algo;
  auto p = algo.getParameters();
  TEST_TRUE(p.getValue("peptide:clip_nterm_methionine").toBool())
  p.setValue("calibration:enabled", "false");
  p.setValue("fragment:deisotope", "false");
  p.setValue("fragment:min_ion_index", 0);
  p.setValue("precursor:isotope_error_min", 0);
  p.setValue("precursor:isotope_error_max", 0);
  p.setValue("modifications:fixed", StringList {});
  p.setValue("modifications:variable", StringList {"Acetyl (Protein N-term)"});
  p.setValue("modifications:variable_max_per_peptide", 1);
  p.setValue("peptide:missed_cleavages", 0);
  algo.setParameters(p);

  auto check = [&](const vector<ProteinIdentification>& proteins, const PeptideIdentificationList& peptides, bool enabled) {
    TEST_EQUAL(peptides.size(), enabled ? 4 : 1)
    TEST_EQUAL(proteins.size(), 1)
    if (! proteins.empty()) { TEST_EQUAL(proteins[0].getSearchParameters().getMetaValue("peptide:clip_nterm_methionine").toBool(), enabled) }
    for (const auto& id : peptides)
    {
      const Size i = static_cast<Size>(std::stoi(id.getSpectrumReference().substr(5)) - 1);
      TEST_EQUAL(id.getHits().size(), 1)
      if (id.getHits().empty() || i >= sequences.size()) { continue; }
      const auto& hit = id.getHits()[0];
      TEST_EQUAL(hit.getSequence(), sequences[i])
      TEST_EQUAL(hit.getMetaValue("target_decoy").toString(), i == 2 ? "decoy" : "target")
      TEST_TRUE(hit.getScore() > 0)
      TEST_EQUAL(hit.getPeptideEvidences().size(), 1)
      for (const auto& evidence : hit.getPeptideEvidences())
      {
        TEST_EQUAL(evidence.getStart(), i == 3 ? 0 : 1)
        TEST_EQUAL(evidence.getEnd(), 8)
        if (i != 3) { TEST_EQUAL(evidence.getAABefore(), 'M') }
      }
    }
  };
  vector<ProteinIdentification> proteins;
  PeptideIdentificationList peptides;
  PeakMap spectra = original;
  TEST_TRUE(algo.search(spectra, database, proteins, peptides) == ProSEAlgorithm::ExitCodes::EXECUTION_OK)
  check(proteins, peptides, true);

  for (bool enabled : {true, false})
  {
    p.setValue("peptide:clip_nterm_methionine", enabled ? "true" : "false");
    for (int chunk_size : {0, 1})
    {
      p.setValue("database:chunk_size", chunk_size);
      algo.setParameters(p);
      auto result = algo.searchWithModificationAnalysis(vector<string> {spectrum_file, spectrum_file}, database, {}, "", false);
      TEST_EQUAL(result.per_file.size(), 2)
      TEST_EQUAL(result.shared.chunked, chunk_size > 0)
      for (const auto& file : result.per_file)
      {
        check(file.protein_ids, file.peptide_ids, enabled);
      }
    }
  }
}
END_SECTION

START_SECTION(([EXTRA] generated decoys preserve initial methionine when clipping is enabled))
{
  const vector<FASTAFile::FASTAEntry> database {{"protein", "", "MACDEKAGHILR"}, {"non_m", "", "ACDEKAGHILR"}, {"single_m", "", "M"}};
  for (bool enabled : {false, true})
  {
    for (const string specificity : {"full", "none"})
    {
      ProSEAlgorithm_test algo;
      auto p = algo.getParameters();
      p.setValue("decoys", "generate");
      p.setValue("peptide:clip_nterm_methionine", enabled ? "true" : "false");
      p.setValue("peptide:enzyme_specificity", specificity);
      algo.setParameters(p);
      auto strategy = algo.resolveDecoyStrategy_(database);
      auto result = algo.buildDecoyAugmentedDB_(database, strategy);
      TEST_EQUAL(result.size(), 6)
      DecoyGenerator generator;
      for (const auto& original : database)
      {
        auto expected = original.sequence;
        const bool preserve_met = enabled && expected.size() > 1 && expected[0] == 'M';
        if (preserve_met) { expected.erase(0, 1); }
        const auto seq = AASequence::fromString(expected);
        expected = (specificity == "none" ? generator.reverseProtein(seq) : generator.reversePeptides(seq, "Trypsin")).toString();
        if (preserve_met) { expected.insert(expected.begin(), 'M'); }
        for (const auto& entry : result)
        {
          if (entry.identifier == original.identifier) { TEST_EQUAL(entry.sequence, original.sequence) }
          if (entry.identifier == "DECOY_" + original.identifier) { TEST_EQUAL(entry.sequence, expected) }
        }
      }
    }
  }
}
END_SECTION

START_SECTION(([EXTRA] report:isotope_error_convention: isotope_error is reported as observed minus theoretical))
{
  // Three tryptic peptides of one protein; their precursors are selected one 13C spacing above the monoisotopic
  // peak (+1, observed heavier), at it (0) and one 13C spacing below it (-1). The search window covers -1..+1.
  const vector<FASTAFile::FASTAEntry> fasta_db = {
    {"P01", "Test", "MSDEREKVLGFHQRMPNASTICYWDLKEGFVRTHQPSANLDIKCMYKWTE"
                    "RHASGDFLKPIVEQNCTMYRGWSADELKHPFNQGTICMSYREWDAVLKPH"},
  };
  const vector<pair<string, int>> expected = {{"GWSADELK", 1}, {"THQPSANLDIK", 0}, {"HPFNQGTIC(Carbamidomethyl)MSYR", -1}};
  TheoreticalSpectrumGenerator tsg;
  Param tsg_param = tsg.getParameters();
  tsg_param.setValue("add_first_prefix_ion", "true");
  tsg.setParameters(tsg_param);
  PeakMap spectra;
  for (const auto& [sequence, observed_minus_theoretical] : expected)
  {
    const AASequence seq = AASequence::fromString(sequence);
    const int charge = 2;
    MSSpectrum spec;
    tsg.getSpectrum(spec, seq, 1, 1);
    spec.sortByPosition();
    spec.setMSLevel(2);
    spec.setRT(100.0 + spectra.size());
    Precursor prec;
    prec.setMZ(seq.getMZ(charge) + observed_minus_theoretical * Constants::C13C12_MASSDIFF_U / charge);
    prec.setCharge(charge);
    spec.setPrecursors({prec});
    spec.setNativeID("scan=" + StringUtils::toStr(spectra.size() + 1));
    spectra.addSpectrum(std::move(spec));
  }

  ProSEAlgorithm algo;
  Param p = algo.getParameters();
  TEST_STRING_EQUAL(p.getValue("report:isotope_error_convention").toString(), "observed_minus_theoretical")
  p.setValue("precursor:mass_tolerance_lower", 10.0);
  p.setValue("precursor:mass_tolerance_upper", 10.0);
  p.setValue("precursor:isotope_error_min", -1);
  p.setValue("precursor:isotope_error_max", 1);
  p.setValue("modifications:fixed", vector<string>{"Carbamidomethyl (C)"});
  p.setValue("modifications:variable", vector<string>{});
  p.setValue("decoys", "ignore");
  p.setValue("peptide:missed_cleavages", 0);
  for (const string convention : {"observed_minus_theoretical", "theoretical_minus_observed"})
  {
    p.setValue("report:isotope_error_convention", convention);
    algo.setParameters(p);
    PeakMap input = spectra;
    vector<ProteinIdentification> prot_ids;
    PeptideIdentificationList pep_ids;
    TEST_TRUE(algo.search(input, fasta_db, prot_ids, pep_ids) == ProSEAlgorithm::ExitCodes::EXECUTION_OK)
    TEST_EQUAL(pep_ids.size(), expected.size())
    const int sign = convention == "observed_minus_theoretical" ? 1 : -1;
    for (const auto& pid : pep_ids)
    {
      const Size i = static_cast<Size>(std::stoi(pid.getSpectrumReference().substr(5)) - 1);
      ABORT_IF(pid.getHits().empty() || i >= expected.size())
      const PeptideHit& hit = pid.getHits()[0];
      TEST_STRING_EQUAL(hit.getSequence().toString(), expected[i].first)
      TEST_EQUAL(static_cast<int>(hit.getMetaValue(Constants::UserParam::ISOTOPE_ERROR)), sign * expected[i].second)
      // the precursor error is the isotope-corrected one under either convention
      TEST_TRUE(std::abs(static_cast<double>(hit.getMetaValue(Constants::UserParam::PRECURSOR_ERROR_PPM_USERPARAM))) < 0.1)
    }
    // the search parameters record the convention unless it is the legacy one
    ABORT_IF(prot_ids.size() != 1)
    const auto& sp = prot_ids[0].getSearchParameters();
    TEST_EQUAL(sp.metaValueExists("isotope_error_convention"), sign == 1)
    if (sign == 1) { TEST_STRING_EQUAL(sp.getMetaValue("isotope_error_convention").toString(), "observed_minus_theoretical") }
  }
}
END_SECTION

START_SECTION(([EXTRA] scoring:method=mass_accuracy agrees with HyperScore for exact matches and discounts shifted ones in every search path))
{
  // One noise-free spectrum of THQPSANLDIK: with exact fragment m/z every matched ion has weight 1
  // and the weighted score equals HyperScore; a uniform +7 ppm error (one kernel SD) discounts it.
  const AASequence peptide = AASequence::fromString("THQPSANLDIK");
  const vector<FASTAFile::FASTAEntry> db = {{"P01", "", peptide.toString()}, {"P02", "", "VLVLDTDYK"}};
  auto make_input = [&peptide](double shift_ppm)
  {
    MSSpectrum spectrum;
    TheoreticalSpectrumGenerator().getSpectrum(spectrum, peptide, 1, 1);
    for (auto& peak : spectrum) { peak.setMZ(peak.getMZ() * (1.0 + shift_ppm * 1e-6)); }
    spectrum.setMSLevel(2);
    spectrum.setNativeID("scan=1");
    Precursor precursor;
    precursor.setMZ(peptide.getMZ(2));
    precursor.setCharge(2);
    spectrum.setPrecursors({precursor});
    PeakMap input;
    input.addSpectrum(spectrum);
    return input;
  };

  ProSEAlgorithm algo;
  Param p = algo.getParameters();
  TEST_EQUAL(p.getValue("scoring:method").toString(), "auto")
  TEST_REAL_SIMILAR(static_cast<double>(p.getValue("scoring:mass_error_sd")), 7.0)
  p.setValue("fragment:deisotope", "false");
  p.setValue("fragment:mass_tolerance", 20.0);
  p.setValue("fragment:mass_tolerance_unit", "ppm");
  p.setValue("decoys", "ignore");
  p.setValue("FDR:PSM", 0.0);
  p.setValue("modifications:fixed", vector<string> {});
  p.setValue("modifications:variable", vector<string> {});

  // score of the single top hit for (method, shift, chunk size); the multi-file path must agree
  auto top_score = [&](const std::string& method, double shift_ppm, Int chunk_size)
  {
    p.setValue("scoring:method", method);
    p.setValue("database:chunk_size", chunk_size);
    algo.setParameters(p);
    PeakMap spectra = make_input(shift_ppm);
    vector<ProteinIdentification> proteins;
    PeptideIdentificationList peptides;
    algo.search(spectra, db, proteins, peptides);
    TEST_EQUAL(peptides.size(), 1)
    if (peptides.empty() || proteins.empty()) return -1.0;
    TEST_EQUAL(peptides[0].getHits()[0].getSequence(), peptide)
    const bool weighted = method != "hyperscore"; // 'auto' resolves to mass_accuracy at 20 ppm
    TEST_EQUAL(peptides[0].getScoreType(), "ln(hyperscore)") // the weighted score keeps the score type
    const auto& search_parameters = proteins[0].getSearchParameters();
    // recorded only when the weighted score is used; HyperScore searches keep their parameter list
    TEST_EQUAL(search_parameters.metaValueExists("scoring:method"), weighted)
    if (weighted)
    {
      TEST_EQUAL(search_parameters.getMetaValue("scoring:method").toString(), method)
      TEST_EQUAL(search_parameters.getMetaValue("scoring:method_resolved").toString(), "mass_accuracy")
      TEST_REAL_SIMILAR(static_cast<double>(search_parameters.getMetaValue("scoring:mass_error_sd")), 7.0)
    }

    // chunk-major multi-file path
    std::string input_file;
    NEW_TMP_FILE(input_file)
    FileHandler().storeExperiment(input_file, make_input(shift_ppm), {FileTypes::MZML});
    const auto files = algo.searchWithModificationAnalysis(vector<std::string> {input_file, input_file}, db, vector<std::string> {}, "", false);
    TEST_EQUAL(files.per_file.size(), 2)
    for (const auto& result : files.per_file)
    {
      TEST_EQUAL(result.peptide_ids.size(), 1)
      if (! result.peptide_ids.empty())
      {
        TEST_REAL_SIMILAR(result.peptide_ids[0].getHits()[0].getScore(), peptides[0].getHits()[0].getScore())
      }
    }
    return peptides[0].getHits()[0].getScore();
  };

  for (Int chunk_size : {0, 1})
  {
    const double hyperscore = top_score("hyperscore", 0.0, chunk_size);
    TEST_REAL_SIMILAR(top_score("mass_accuracy", 0.0, chunk_size), hyperscore)
    TEST_REAL_SIMILAR(top_score("auto", 0.0, chunk_size), hyperscore)
    // HyperScore does not see an error inside the tolerance; the mass-accuracy score does.
    TEST_REAL_SIMILAR(top_score("hyperscore", 7.0, chunk_size), hyperscore)
    const double shifted = top_score("mass_accuracy", 7.0, chunk_size);
    TEST_TRUE(shifted > 0.0)
    TEST_TRUE(shifted < hyperscore)
    TEST_REAL_SIMILAR(top_score("auto", 7.0, chunk_size), shifted)
  }

  // 'auto' uses HyperScore at Da and at low-resolution ppm tolerances; 'mass_accuracy' applies everywhere.
  ProSEAlgorithm_test resolved;
  auto resolve = [&](const std::string& method, double tolerance, const std::string& unit)
  {
    Param q = resolved.getParameters();
    q.setValue("scoring:method", method);
    q.setValue("fragment:mass_tolerance", tolerance);
    q.setValue("fragment:mass_tolerance_unit", unit);
    resolved.setParameters(q);
    return resolved.mass_accuracy_score_;
  };
  TEST_TRUE(resolve("auto", 20.0, "ppm"))
  TEST_TRUE(resolve("auto", 100.0, "ppm"))
  TEST_FALSE(resolve("auto", 150.0, "ppm"))
  TEST_FALSE(resolve("auto", 0.02, "Da"))
  TEST_FALSE(resolve("auto", 0.5, "Da"))
  TEST_TRUE(resolve("mass_accuracy", 0.5, "Da"))
  TEST_FALSE(resolve("hyperscore", 20.0, "ppm"))

  for (double invalid : {0.0, -1.0, std::numeric_limits<double>::infinity(), std::numeric_limits<double>::quiet_NaN()})
  {
    Param invalid_param = p;
    invalid_param.setValue("scoring:method", "mass_accuracy");
    invalid_param.setValue("scoring:mass_error_sd", invalid);
    TEST_EXCEPTION(Exception::BaseException, algo.setParameters(invalid_param))
  }
}
END_SECTION

START_SECTION(([EXTRA] self-trained ion priors annotate every hit without changing the native search))
{
  std::vector<FASTAFile::FASTAEntry> fasta_db;
  PeakMap spectra;
  buildSyntheticProteinFDRData(fasta_db, spectra);

  // The reference: the same search without ion priors.
  ProSEAlgorithm plain;
  configure_ion_prior_params_(plain, 5, 0.5);
  Param plain_param = plain.getParameters();
  plain_param.setValue("annotate:self_trained_ion_priors", "false");
  plain.setParameters(plain_param);
  PeakMap plain_spectra = spectra;
  std::vector<ProteinIdentification> plain_prot_ids;
  PeptideIdentificationList plain_pep_ids;
  TEST_EQUAL(plain.search(plain_spectra, fasta_db, plain_prot_ids, plain_pep_ids) == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  ABORT_IF(plain_prot_ids.empty() || plain_pep_ids.empty())
  Size plain_annotated = 0;
  for (const auto& pid : plain_pep_ids)
  {
    for (const auto& hit : pid.getHits())
    {
      for (const std::string& feature : ion_prior_features_) if (hit.metaValueExists(feature)) ++plain_annotated;
    }
  }
  // switched off: no feature, nothing recorded
  TEST_EQUAL(plain_annotated, 0)
  TEST_EQUAL(lists_feature_(plain_prot_ids[0], Constants::UserParam::ION_PRIOR_LLR), false)
  TEST_EQUAL(plain_prot_ids[0].getSearchParameters().metaValueExists("ion_prior:trained"), false)
  TEST_EQUAL(plain_prot_ids[0].getSearchParameters().metaValueExists("annotate:self_trained_ion_priors"), false)

  ProSEAlgorithm algo;
  configure_ion_prior_params_(algo, 5, 0.5);
  PeakMap algo_spectra = spectra;
  std::vector<ProteinIdentification> prot_ids;
  PeptideIdentificationList pep_ids;
  TEST_EQUAL(algo.search(algo_spectra, fasta_db, prot_ids, pep_ids) == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  ABORT_IF(prot_ids.empty() || pep_ids.empty())

  // recorded in the search parameters, features appended to the ones the search already reports
  const ProteinIdentification::SearchParameters& sp = prot_ids[0].getSearchParameters();
  TEST_STRING_EQUAL(sp.getMetaValue("annotate:self_trained_ion_priors").toString(), "true")
  TEST_STRING_EQUAL(sp.getMetaValue("annotate:ion_prior_model").toString(), "rich")
  TEST_STRING_EQUAL(sp.getMetaValue("annotate:ion_prior_peaks").toString(), "all")
  // every setting that determines the features is recorded
  TEST_EQUAL(static_cast<int>(sp.getMetaValue("annotate:ion_prior_max_fragment_charge")), 2)
  TEST_REAL_SIMILAR(static_cast<double>(sp.getMetaValue("annotate:ion_prior_train_fdr")), 0.5)
  TEST_EQUAL(static_cast<int>(sp.getMetaValue("annotate:ion_prior_min_psms")), 5)
  TEST_STRING_EQUAL(sp.getMetaValue("ion_prior:trained").toString(), "true")
  const int training_psms = sp.getMetaValue("ion_prior:training_psms");
  const IntList fold_training_psms = sp.getMetaValue("ion_prior:fold_training_psms");
  ABORT_IF(fold_training_psms.size() != 2)
  TEST_EQUAL(fold_training_psms[0] + fold_training_psms[1], training_psms)
  TEST_TRUE(fold_training_psms[0] >= 5)
  TEST_TRUE(fold_training_psms[1] >= 5)
  for (const std::string& feature : ion_prior_features_)
  {
    TEST_EQUAL(lists_feature_(prot_ids[0], feature), true)
  }
  const std::string plain_extra = extra_features_(plain_prot_ids[0]);
  TEST_EQUAL(extra_features_(prot_ids[0]).rfind(plain_extra, 0), 0)
  TEST_TRUE(extra_features_(prot_ids[0]).size() > plain_extra.size())

  // every hit annotated, values in range
  const auto [hits, violations] = check_ion_prior_annotations_(pep_ids, false);
  TEST_TRUE(hits > 0)
  TEST_EQUAL(violations, 0)

  // Native scores and candidate lists are those of the plain search.
  ABORT_IF(pep_ids.size() != plain_pep_ids.size())
  Size same = 0;
  for (Size i = 0; i < pep_ids.size(); ++i)
  {
    const std::vector<PeptideHit>& a = pep_ids[i].getHits();
    const std::vector<PeptideHit>& b = plain_pep_ids[i].getHits();
    if (a.size() != b.size()) continue;
    bool equal = true;
    for (Size h = 0; h < a.size(); ++h)
    {
      equal = equal && a[h].getSequence() == b[h].getSequence() && a[h].getCharge() == b[h].getCharge() && a[h].getScore() == b[h].getScore()
              && a[h].getMetaValue("target_decoy") == b[h].getMetaValue("target_decoy");
    }
    if (equal) ++same;
  }
  TEST_EQUAL(same, pep_ids.size())

  // The best hits follow the run's fragmentation pattern: positive evidence for most of them, and
  // more on average than the lower-ranked candidates of the same spectra.
  Size top = 0, positive = 0, others = 0;
  double top_llr = 0.0, other_llr = 0.0;
  for (const PeptideIdentification& pid : pep_ids)
  {
    const std::vector<PeptideHit>& hits_of = pid.getHits();
    if (hits_of.empty()) continue;
    const double llr = hits_of[0].getMetaValue(Constants::UserParam::ION_PRIOR_LLR);
    ++top;
    top_llr += llr;
    if (llr > 0.0) ++positive;
    for (Size h = 1; h < hits_of.size(); ++h)
    {
      other_llr += static_cast<double>(hits_of[h].getMetaValue(Constants::UserParam::ION_PRIOR_LLR));
      ++others;
    }
  }
  TEST_TRUE(top > 0)
  TEST_TRUE(positive * 2 > top)
  TEST_TRUE(top_llr / static_cast<double>(top) > 0.0)
  TEST_TRUE(others > 0)
  TEST_TRUE(top_llr / static_cast<double>(top) > other_llr / static_cast<double>(std::max<Size>(others, 1)))

  // The default features: ion_prior_llr and ion_prior_explained, with the values of the run that writes all three.
  {
    ProSEAlgorithm defaults;
    configure_ion_prior_params_(defaults, 5, 0.5);
    Param dp = defaults.getParameters();
    dp.setValue("annotate:ion_prior_features", ProSEAlgorithm().getParameters().getValue("annotate:ion_prior_features"));
    defaults.setParameters(dp);
    PeakMap default_spectra = spectra;
    std::vector<ProteinIdentification> default_prot_ids;
    PeptideIdentificationList default_pep_ids;
    TEST_EQUAL(defaults.search(default_spectra, fasta_db, default_prot_ids, default_pep_ids) == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
    ABORT_IF(default_prot_ids.empty() || default_pep_ids.size() != pep_ids.size())
    TEST_STRING_EQUAL(default_prot_ids[0].getSearchParameters().getMetaValue("annotate:ion_prior_features").toString(),
                      Constants::UserParam::ION_PRIOR_LLR + "," + Constants::UserParam::ION_PRIOR_EXPLAINED)
    TEST_EQUAL(lists_feature_(default_prot_ids[0], Constants::UserParam::ION_PRIOR_LLR), true)
    TEST_EQUAL(lists_feature_(default_prot_ids[0], Constants::UserParam::ION_PRIOR_EXPLAINED), true)
    TEST_EQUAL(lists_feature_(default_prot_ids[0], Constants::UserParam::ION_PRIOR_TOPK_OBSERVED), false)
    TEST_EQUAL(extra_features_(default_prot_ids[0]), plain_extra + "," + Constants::UserParam::ION_PRIOR_LLR + "," + Constants::UserParam::ION_PRIOR_EXPLAINED)
    Size same_values = 0, default_hits = 0, with_topk = 0;
    for (Size i = 0; i < default_pep_ids.size(); ++i)
    {
      for (Size h = 0; h < default_pep_ids[i].getHits().size() && h < pep_ids[i].getHits().size(); ++h)
      {
        const PeptideHit& a = default_pep_ids[i].getHits()[h];
        const PeptideHit& b = pep_ids[i].getHits()[h];
        ++default_hits;
        if (a.metaValueExists(Constants::UserParam::ION_PRIOR_TOPK_OBSERVED)) ++with_topk;
        if (a.getMetaValue(Constants::UserParam::ION_PRIOR_LLR) == b.getMetaValue(Constants::UserParam::ION_PRIOR_LLR)
            && a.getMetaValue(Constants::UserParam::ION_PRIOR_EXPLAINED) == b.getMetaValue(Constants::UserParam::ION_PRIOR_EXPLAINED)) ++same_values;
      }
    }
    TEST_EQUAL(default_hits, hits)
    TEST_EQUAL(same_values, hits)
    TEST_EQUAL(with_topk, 0)

    // no feature selected: no ion priors
    dp.setValue("annotate:ion_prior_features", std::vector<std::string>{});
    defaults.setParameters(dp);
    PeakMap none_spectra = spectra;
    std::vector<ProteinIdentification> none_prot_ids;
    PeptideIdentificationList none_pep_ids;
    TEST_EQUAL(defaults.search(none_spectra, fasta_db, none_prot_ids, none_pep_ids) == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
    ABORT_IF(none_prot_ids.empty())
    TEST_EQUAL(extra_features_(none_prot_ids[0]), plain_extra)
    TEST_EQUAL(none_prot_ids[0].getSearchParameters().metaValueExists("ion_prior:trained"), false)
  }

  // The other model and peak choice: annotated as well, recorded, the native search unchanged.
  for (const auto& [model, peaks] : std::vector<std::pair<std::string, std::string>>{{"basic", "all"}, {"rich", "scored"}, {"basic", "scored"}})
  {
    ProSEAlgorithm variant;
    configure_ion_prior_params_(variant, 5, 0.5);
    Param vp = variant.getParameters();
    vp.setValue("annotate:ion_prior_model", model);
    vp.setValue("annotate:ion_prior_peaks", peaks);
    variant.setParameters(vp);
    PeakMap variant_spectra = spectra;
    std::vector<ProteinIdentification> variant_prot_ids;
    PeptideIdentificationList variant_pep_ids;
    TEST_EQUAL(variant.search(variant_spectra, fasta_db, variant_prot_ids, variant_pep_ids) == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
    ABORT_IF(variant_prot_ids.empty() || variant_pep_ids.size() != pep_ids.size())
    TEST_STRING_EQUAL(variant_prot_ids[0].getSearchParameters().getMetaValue("annotate:ion_prior_model").toString(), model)
    TEST_STRING_EQUAL(variant_prot_ids[0].getSearchParameters().getMetaValue("annotate:ion_prior_peaks").toString(), peaks)
    TEST_STRING_EQUAL(variant_prot_ids[0].getSearchParameters().getMetaValue("ion_prior:trained").toString(), "true")
    const auto [variant_hits, variant_violations] = check_ion_prior_annotations_(variant_pep_ids, false);
    TEST_EQUAL(variant_hits, hits)
    TEST_EQUAL(variant_violations, 0)
    Size variant_same = 0;
    for (Size i = 0; i < variant_pep_ids.size(); ++i)
    {
      if (variant_pep_ids[i].getHits().size() == pep_ids[i].getHits().size()
          && variant_pep_ids[i].getHits()[0].getSequence() == pep_ids[i].getHits()[0].getSequence()
          && variant_pep_ids[i].getHits()[0].getScore() == pep_ids[i].getHits()[0].getScore()) ++variant_same;
    }
    TEST_EQUAL(variant_same, pep_ids.size())
  }
}
END_SECTION

START_SECTION(([EXTRA] fixed terminal modifications that apply to some peptides only are rejected with the parameters))
{
  // FragmentIndex::checkFixedModifications() at setParameters(), before any input is read
  for (const StringList& fixed : vector<StringList>{{"Acetyl (Protein N-term)"}, {"Gln->pyro-Glu (N-term Q)"},
                                                    {"TMT6plex (N-term)", "Acetyl (N-term)"}})
  {
    ProSEAlgorithm algo;
    Param p = algo.getParameters();
    p.setValue("modifications:fixed", fixed);
    TEST_EXCEPTION(Exception::InvalidParameter, algo.setParameters(p))
  }
  ProSEAlgorithm algo;
  Param p = algo.getParameters();
  p.setValue("modifications:fixed", StringList {"Carbamidomethyl (C)", "TMT6plex (K)", "TMT6plex (N-term)"});
  algo.setParameters(p);
  TEST_EQUAL(ListUtils::toStringList<std::string>(algo.getParameters().getValue("modifications:fixed")).size(), 3)
}
END_SECTION

START_SECTION(([EXTRA] decoys=auto warns when the supplied decoys do not start with M as often as the targets))
{
  // With initial-Met clipping, reversed decoys (which end with the target's Met) leave the clipped N-terminal
  // peptides without decoy counterparts. Generated decoys keep the initial Met; supplied ones are only reported.
  const vector<FASTAFile::FASTAEntry> reversed {{"t1", "", "MACDEKAGHILR"}, {"t2", "", "MKLPEPTIDER"},
                                                {"DECOY_t1", "", "RLIHGAKEDCAM"}, {"DECOY_t2", "", "REDITPEPLKM"}};
  const vector<FASTAFile::FASTAEntry> met_kept {{"t1", "", "MACDEKAGHILR"}, {"t2", "", "MKLPEPTIDER"},
                                                {"DECOY_t1", "", "MRLIHGAKEDCA"}, {"DECOY_t2", "", "MREDITPEPLK"}};
  auto warnings = [](const vector<FASTAFile::FASTAEntry>& db, const string& clip)
  {
    ProSEAlgorithm_test algo;
    Param p = algo.getParameters();
    p.setValue("decoys", "auto");
    p.setValue("peptide:clip_nterm_methionine", clip);
    algo.setParameters(p);
    std::ostringstream log;
    OPENMS_LOG_WARN.insert(log);
    const auto strategy = algo.resolveDecoyStrategy_(db);
    const auto result = algo.buildDecoyAugmentedDB_(db, strategy);
    OPENMS_LOG_WARN.remove(log);
    TEST_EQUAL(result.size(), db.size())
    return log.str();
  };
  const string warning = warnings(reversed, "true");
  TEST_TRUE(warning.find("2 of 2 target proteins but only 0 of 2 decoy proteins") != string::npos)
  TEST_EQUAL(warnings(reversed, "false"), "")
  TEST_EQUAL(warnings(met_kept, "true"), "")
}
END_SECTION

START_SECTION(([EXTRA] rescoring:terminal_features is off for every search of a context whose decoys rarely start with M))
{
  // The decoys of the database are reversed proteins, which lose the initial Met: the N-terminal rescoring options are
  // switched off whichever object built the context, and whatever its own options were.
  std::vector<FASTAFile::FASTAEntry> db;
  FASTAFile().load(OPENMS_GET_TEST_DATA_PATH("../../../topp/ProSE_reversed_decoys.fasta"), db);
  for (const std::string builder_option : {"true", "false"})
  {
    ProSEAlgorithm builder, other;
    Param p = builder.getParameters();
    p.setValue("decoys", "auto");
    p.setValue("rescore", "false");
    p.setValue("rescoring:terminal_features", builder_option);
    builder.setParameters(p);
    ProSEAlgorithm::SearchContext ctx = builder.prepareContext(db);
    p.setValue("rescoring:terminal_features", "true");
    other.setParameters(p);
    PeakMap spectra;
    MzMLFile().load(OPENMS_GET_TEST_DATA_PATH("../../../topp/SimpleSearchEngine_1.mzML"), spectra);
    std::vector<ProteinIdentification> proteins;
    PeptideIdentificationList peptides;
    TEST_TRUE(other.search(spectra, ctx, proteins, peptides) == ProSEAlgorithm::ExitCodes::EXECUTION_OK)
    ABORT_IF(proteins.empty())
    const auto& sp = proteins[0].getSearchParameters();
    TEST_EQUAL(sp.getMetaValue("rescoring:terminal_features").toString(), "false")
    TEST_TRUE(sp.metaValueExists("rescoring:nterm_options_disabled"))
    Size hits = 0, with_feature = 0;
    for (const PeptideIdentification& id : peptides)
    {
      for (const PeptideHit& hit : id.getHits())
      {
        ++hits;
        with_feature += hit.metaValueExists("met_clipped");
      }
    }
    TEST_TRUE(hits > 0)
    TEST_EQUAL(with_feature, 0)
  }
}
END_SECTION

START_SECTION(([EXTRA] mass accuracy scoring retains its kernel during calibration))
{
  ProSEAlgorithm_test algo;
  configure_calibration_params_(algo, 20.0, 30.0, 3);
  Param p = algo.getParameters();
  p.setValue("scoring:method", "mass_accuracy");
  p.setValue("scoring:mass_error_sd", 9.0);
  algo.setParameters(p);
  PeakMap spectra = build_calibration_spectra_({0.0, 2.0, 4.0, 5.0, 6.0, 7.0, 7.0, 8.0, 9.0, 10.0, 12.0, 14.0});
  vector<ProteinIdentification> proteins;
  PeptideIdentificationList peptides;
  TEST_TRUE(algo.search(spectra, calibration_fasta_db_(), proteins, peptides) == ProSEAlgorithm::ExitCodes::EXECUTION_OK)
  TEST_TRUE(algo.last_calibration_result_.success)
  TEST_FALSE(peptides.empty())
  ABORT_IF(proteins.empty())
  const auto& params = proteins[0].getSearchParameters();
  TEST_EQUAL(params.getMetaValue("scoring:method").toString(), "mass_accuracy")
  TEST_REAL_SIMILAR(static_cast<double>(params.getMetaValue("scoring:mass_error_sd")), 9.0)
  TEST_EQUAL(params.getMetaValue("scoring:method_resolved").toString(), "mass_accuracy")
  for (const auto& peptide : peptides)
  {
    TEST_EQUAL(peptide.getScoreType(), "ln(hyperscore)")
  }
}
END_SECTION

START_SECTION((void annotatePsmQValues(PeptideIdentificationList& peptide_ids) const))
{
  // Best hits of 2+ and 3+ precursors. When fragment charges 1..2 are scored for 3+ precursors, their scores run
  // higher for targets and decoys alike: here every 3+ decoy outscores every 2+ PSM.
  auto make_ids = []()
  {
    PeptideIdentificationList ids;
    auto add = [&ids](int charge, double score, bool decoy)
    {
      PeptideIdentification id;
      id.setScoreType("ln(hyperscore)");
      id.setHigherScoreBetter(true);
      id.setIdentifier("run");
      PeptideHit hit(score, 1, charge, AASequence::fromString(decoy ? "KEDITPEP" : "PEPTIDEK"));
      hit.setTargetDecoyType(decoy ? PeptideHit::TargetDecoyType::DECOY : PeptideHit::TargetDecoyType::TARGET);
      // a lower-ranked hit of the other label, which must not change the competition
      PeptideHit second(score - 5.0, 2, charge, AASequence::fromString(decoy ? "PEPTIDER" : "REDITPEP"));
      second.setTargetDecoyType(decoy ? PeptideHit::TargetDecoyType::TARGET : PeptideHit::TargetDecoyType::DECOY);
      id.setHits({second, hit}); // unsorted on purpose
      ids.push_back(id);
    };
    for (int i = 0; i < 300; ++i) { add(2, 20.0 - i * 0.05, false); }       // 2+ targets: 20 .. 5.05
    for (int i = 0; i < 30; ++i) { add(2, 4.0 - i * 0.1, true); }           // 2+ decoys below all 2+ targets
    for (int i = 0; i < 300; ++i) { add(3, 60.0 - i * 0.1, false); }        // 3+ targets: 60 .. 30.1
    for (int i = 0; i < 30; ++i) { add(3, 30.0 - i * 0.2, true); }          // 3+ decoys: 30 .. 24.2
    add(4, 70.0, false); // 4+ scores two fragment charges too: it competes with the 3+ PSMs
    ids.push_back(PeptideIdentification()); // a spectrum without hits
    return ids;
  };
  // the score and label of the best hit of each PSM
  auto best_hits = [](const PeptideIdentificationList& ids)
  {
    std::vector<std::pair<double, bool>> best;
    for (const PeptideIdentification& id : ids)
    {
      const PeptideHit& hit = *std::max_element(id.getHits().begin(), id.getHits().end(), [](const PeptideHit& a, const PeptideHit& b) { return a.getScore() < b.getScore(); });
      best.emplace_back(hit.getScore(), hit.isDecoy());
    }
    return best;
  };
  // (D + 1) / T q-values of the PSMs selected by @p keep, competing alone (by spectrum index)
  auto reference = [&make_ids, &best_hits](const std::function<bool(const PeptideIdentification&)>& keep)
  {
    PeptideIdentificationList all = make_ids(), part;
    std::vector<Size> index;
    for (Size i = 0; i < all.size(); ++i)
    {
      if (keep(all[i])) { part.push_back(all[i]); index.push_back(i); }
    }
    const std::vector<double> values = plusOneQValues(best_hits(part));
    std::map<Size, double> q;
    for (Size k = 0; k < part.size(); ++k) { q[index[k]] = values[k]; }
    return q;
  };
  auto best_charge = [](const PeptideIdentification& id) { return id.getHits().empty() ? 0 : std::max_element(id.getHits().begin(), id.getHits().end(), [](const PeptideHit& a, const PeptideHit& b) { return a.getScore() < b.getScore(); })->getCharge(); };
  const auto q_pooled = reference([](const PeptideIdentification& id) { return ! id.getHits().empty(); });
  const auto q_two = reference([&](const PeptideIdentification& id) { return best_charge(id) == 2; });
  const auto q_more = reference([&](const PeptideIdentification& id) { return best_charge(id) >= 3; });

  auto annotate = [&make_ids](double tolerance, const std::string& unit, const std::string& groups, int max_charge = 2)
  {
    ProSEAlgorithm algo;
    Param p = algo.getParameters();
    TEST_EQUAL(p.getValue("FDR:PSM_groups").toString(), "scored_charges")
    p.setValue("fragment:mass_tolerance", tolerance);
    p.setValue("fragment:mass_tolerance_unit", unit);
    p.setValue("fragment:max_charge", max_charge);
    p.setValue("FDR:PSM_groups", groups);
    algo.setParameters(p);
    PeptideIdentificationList ids = make_ids();
    algo.annotatePsmQValues(ids);
    return ids;
  };
  auto accepted = [](const PeptideIdentificationList& ids)
  {
    Size n = 0;
    for (const auto& id : ids) { n += ! id.getHits().empty() && ! id.getHits()[0].isDecoy() && id.getHits()[0].getScore() <= 0.01; }
    return n;
  };

  // 0.5 Da: spectra are not deisotoped, 3+ and 4+ precursors are scored with two fragment charges.
  const PeptideIdentificationList original = make_ids();
  const PeptideIdentificationList grouped = annotate(0.5, "Da", "scored_charges");
  ABORT_IF(grouped.size() != 662)
  for (Size i = 0; i + 1 < grouped.size(); ++i)
  {
    TEST_EQUAL(grouped[i].getHits().size(), 1) // the best hit is kept
    TEST_EQUAL(grouped[i].getScoreType(), "q-value")
    const auto& q = best_charge(original[i]) == 2 ? q_two : q_more;
    TEST_REAL_SIMILAR(grouped[i].getHits()[0].getScore(), q.at(i))
  }
  TEST_EQUAL(grouped.back().getHits().size(), 0)
  TEST_EQUAL(grouped.back().getScoreType(), "q-value")
  TEST_EQUAL(accepted(grouped), 601) // all 2+, 3+ and 4+ targets

  // fragment:max_charge 3: the 4+ PSM is scored with three fragment charges, so it forms a competition of its own.
  // That competition has no decoy here, so all PSMs compete together.
  const PeptideIdentificationList grouped_three = annotate(0.5, "Da", "scored_charges", 3);
  ABORT_IF(grouped_three.size() != grouped.size())
  for (Size i = 0; i + 1 < grouped_three.size(); ++i)
  {
    TEST_REAL_SIMILAR(grouped_three[i].getHits()[0].getScore(), q_pooled.at(i))
  }
  TEST_EQUAL(accepted(grouped_three), 301)

  const PeptideIdentificationList pooled = annotate(0.5, "Da", "pooled");
  for (Size i = 0; i + 1 < pooled.size(); ++i)
  {
    TEST_REAL_SIMILAR(pooled[i].getHits()[0].getScore(), q_pooled.at(i))
  }
  TEST_EQUAL(accepted(pooled), 301) // the 3+ decoys lift every 2+ q-value above 1%

  // 20 ppm: deisotoped spectra are scored with charge-1 fragments only, so there is one group.
  const PeptideIdentificationList high_resolution = annotate(20.0, "ppm", "scored_charges");
  for (Size i = 0; i + 1 < high_resolution.size(); ++i)
  {
    TEST_REAL_SIMILAR(high_resolution[i].getHits()[0].getScore(), q_pooled.at(i))
  }

  // A group without decoys falls back to one competition.
  {
    ProSEAlgorithm algo;
    Param p = algo.getParameters();
    p.setValue("fragment:mass_tolerance", 0.5);
    p.setValue("fragment:mass_tolerance_unit", "Da");
    algo.setParameters(p);
    PeptideIdentificationList ids = make_ids(), no_two_decoys;
    for (auto& id : ids)
    {
      if (best_charge(id) == 2 && id.getHits().size() == 2 && std::max(id.getHits()[0].getScore(), id.getHits()[1].getScore()) < 5.0) { continue; }
      no_two_decoys.push_back(id);
    }
    ABORT_IF(!no_two_decoys.back().getHits().empty()) // the spectrum without hits
    PeptideIdentificationList with_hits = no_two_decoys;
    with_hits.pop_back();
    const std::vector<double> expected = plusOneQValues(best_hits(with_hits));
    algo.annotatePsmQValues(no_two_decoys);
    ABORT_IF(expected.size() + 1 != no_two_decoys.size())
    for (Size i = 0; i < expected.size(); ++i)
    {
      TEST_REAL_SIMILAR(no_two_decoys[i].getHits()[0].getScore(), expected[i])
    }
  }
}
END_SECTION

// Adds a decoy with I instead of L (or the reverse) to the spectra whose best hit is a target with one of them.
const auto add_decoy_twins = [](PeptideIdentificationList& peptides)
{
  Size twins = 0;
  for (PeptideIdentification& id : peptides)
  {
    if (id.getHits().empty() || id.getHits()[0].isDecoy()) { continue; }
    PeptideHit twin = id.getHits()[0];
    std::string sequence = twin.getSequence().toString();
    int depth = 0;
    for (char& c : sequence)
    {
      depth += (c == '(') - (c == ')');
      if (depth == 0 && (c == 'I' || c == 'L')) { c = c == 'I' ? 'L' : 'I'; }
    }
    if (sequence == twin.getSequence().toString()) { continue; }
    twin.setSequence(AASequence::fromString(sequence));
    twin.setTargetDecoyType(PeptideHit::TargetDecoyType::DECOY);
    // tied with the target, or found with another charge and score
    const bool tied = twins % 2 == 0;
    if (!tied)
    {
      twin.setCharge(twin.getCharge() == 2 ? 3 : 2);
      twin.setScore(twin.getScore() - 0.5);
    }
    id.getHits().insert(id.getHits().begin() + (tied ? 0 : 1), twin);
    ++twins;
  }
  return twins;
};

// Search results shared by the rescoreWithPercolator() and applyDeferredPsmFDR() sections: the ProSE search of
// TOPP_ProSE_11_rescore, before and after Percolator rescoring.
std::vector<ProteinIdentification> percolator_search_proteins;
PeptideIdentificationList percolator_search_peptides;
std::vector<ProteinIdentification> percolator_rescored_proteins;
PeptideIdentificationList percolator_rescored_peptides;

START_SECTION(([EXTRA] annotatePsmQValues without a decoy PSM gives the conservative q-value 1/T, which FDR:PSM does not lift))
{
  // Three target PSMs and no decoy (e.g. a small run against a few proteins): D/T would be 0 for every PSM, so any
  // threshold would pass them; (D + 1) / T is 1/3.
  PeptideIdentificationList ids;
  for (const double score : {30.0, 20.0, 10.0})
  {
    PeptideIdentification id;
    id.setScoreType("ln(hyperscore)");
    id.setHigherScoreBetter(true);
    id.setIdentifier("run");
    PeptideHit hit(score, 1, 2, AASequence::fromString("PEPTIDEK"));
    hit.setTargetDecoyType(PeptideHit::TargetDecoyType::TARGET);
    id.setHits({hit});
    ids.push_back(id);
  }
  ProSEAlgorithm algo;
  algo.annotatePsmQValues(ids);
  for (const PeptideIdentification& id : ids)
  {
    TEST_STRING_EQUAL(id.getScoreType(), "q-value")
    ABORT_IF(id.getHits().size() != 1)
    TEST_REAL_SIMILAR(id.getHits()[0].getScore(), 1.0 / 3.0)
    TEST_TRUE(id.getHits()[0].metaValueExists("ln(hyperscore)_score")) // the search engine score is kept
  }
  // a decoy below the targets does not lower the estimate of the targets to 0 either: (0 + 1) / 2
  ids.back().getHits()[0].setTargetDecoyType(PeptideHit::TargetDecoyType::DECOY);
  ids.back().getHits()[0].setScore(10.0);
  for (PeptideIdentification& id : ids) { id.setScoreType("ln(hyperscore)"); id.setHigherScoreBetter(true); }
  ids[0].getHits()[0].setScore(30.0);
  ids[1].getHits()[0].setScore(20.0);
  algo.annotatePsmQValues(ids);
  TEST_REAL_SIMILAR(ids[0].getHits()[0].getScore(), 0.5)
  TEST_REAL_SIMILAR(ids[1].getHits()[0].getScore(), 0.5)
}
END_SECTION

START_SECTION((static void tdcQValues_(PeptideIdentificationList& peptide_ids)))
{
  // PSMs of one run by a higher-better score; decoys where marked
  auto make_ids = [](const std::vector<std::pair<double, bool>>& psms)
  {
    PeptideIdentificationList ids;
    for (const auto& [score, decoy] : psms)
    {
      PeptideIdentification id;
      id.setScoreType("MS:1001492");
      id.setHigherScoreBetter(true);
      id.setIdentifier("run");
      PeptideHit hit(score, 1, 2, AASequence::fromString("PEPTIDEK"));
      hit.setTargetDecoyType(decoy ? PeptideHit::TargetDecoyType::DECOY : PeptideHit::TargetDecoyType::TARGET);
      id.setHits({hit});
      ids.push_back(id);
    }
    return ids;
  };
  // ten targets above one decoy: FalseDiscoveryRate's D/T is 0 for the targets, (D + 1) / T (as Percolator) 1/10;
  // without the decoy both give 1/10, so a poor decoy must not let the targets pass a lower threshold
  std::vector<std::pair<double, bool>> psms;
  for (int i = 0; i < 10; ++i) { psms.emplace_back(20.0 - i, false); }
  psms.emplace_back(1.0, true);
  PeptideIdentificationList ids = make_ids(psms);
  ProSEAlgorithm_test::tdcQValues_(ids);
  for (Size i = 0; i < 10; ++i) { TEST_REAL_SIMILAR(ids[i].getHits()[0].getScore(), 0.1) }
  TEST_REAL_SIMILAR(ids[10].getHits()[0].getScore(), 0.2) // (1 + 1) / 10
  TEST_STRING_EQUAL(ids[0].getScoreType(), "q-value")
  psms.pop_back();
  ids = make_ids(psms);
  ProSEAlgorithm_test::tdcQValues_(ids);
  for (const PeptideIdentification& id : ids) { TEST_REAL_SIMILAR(id.getHits()[0].getScore(), 0.1) }

  // a decoy between targets, ties scored together, and the minimum of the estimate at and below a score: (D + 1) / T is
  // 1/1, 2/1 (decoy), 2/3 (two tied targets), 2/4, so the q-values are 0.5 for all but the decoy, which gets 0.5 as well
  ids = make_ids({{10.0, false}, {9.0, true}, {8.0, false}, {8.0, false}, {7.0, false}});
  ProSEAlgorithm_test::tdcQValues_(ids);
  for (const PeptideIdentification& id : ids) { TEST_REAL_SIMILAR(id.getHits()[0].getScore(), 0.5) }

  // a PSM with an invalid score gets q-value 1 and changes nothing for the others, as a target or as a decoy
  const double nan = std::numeric_limits<double>::quiet_NaN(), infinity = std::numeric_limits<double>::infinity();
  ids = make_ids({{10.0, false}, {nan, false}, {9.0, false}, {nan, true}, {infinity, true}, {8.0, false}, {-infinity, false}, {1.0, true}});
  ProSEAlgorithm_test::tdcQValues_(ids);
  for (Size i : {0, 2, 5}) { TEST_REAL_SIMILAR(ids[i].getHits()[0].getScore(), 1.0 / 3.0) }
  for (Size i : {1, 3, 4, 6}) { TEST_REAL_SIMILAR(ids[i].getHits()[0].getScore(), 1.0) }
  TEST_REAL_SIMILAR(ids[7].getHits()[0].getScore(), 2.0 / 3.0)
  ids = make_ids({{nan, false}, {nan, true}});
  ProSEAlgorithm_test::tdcQValues_(ids);
  for (const PeptideIdentification& id : ids) { TEST_REAL_SIMILAR(id.getHits()[0].getScore(), 1.0) }
}
END_SECTION

START_SECTION((static bool annotatePeptideQValues(PeptideIdentificationList& peptide_ids, Size* target_peptides_1pct = nullptr)))
{
  // Rescored PSMs (the kept hit of each spectrum) of two runs: sequence, label, Percolator PEP and PSM q-value
  struct Psm
  {
    std::string sequence, label;
    double pep, q;
    std::string run;
  };
  auto make_ids = [](const std::vector<Psm>& psms)
  {
    PeptideIdentificationList ids;
    for (const Psm& psm : psms)
    {
      PeptideIdentification id;
      id.setIdentifier(psm.run);
      id.setScoreType("q-value");
      id.setHigherScoreBetter(false);
      PeptideHit hit(psm.q, 1, 2, AASequence::fromString(psm.sequence));
      hit.setMetaValue("target_decoy", psm.label);
      hit.setMetaValue("percolator_pep", psm.pep);
      hit.setMetaValue("percolator_q_value", psm.q);
      id.setHits({hit});
      ids.push_back(id);
    }
    return ids;
  };
  const std::string& name = Constants::UserParam::PEPTIDE_Q_VALUE;
  auto q_of = [&name](const PeptideIdentification& id)
  {
    return id.getHits().empty() || !id.getHits()[0].metaValueExists(name) ? -1.0 : static_cast<double>(id.getHits()[0].getMetaValue(name));
  };
  auto any_value = [&name](const PeptideIdentificationList& ids)
  {
    return std::any_of(ids.begin(), ids.end(), [&name](const PeptideIdentification& id)
      { return std::any_of(id.getHits().begin(), id.getHits().end(), [&name](const PeptideHit& hit) { return hit.metaValueExists(name); }); });
  };

  // The peptides (unmodified sequences) by PEP, the target and decoy peptides accepted at that PEP, and FalseDiscoveryRate's
  // (D + 1) / T (FalseDiscoveryRate::applyBasicPeptideLevel(), 'conservative'):
  //   PEPTIDEMK (the best of its PSMs: two runs, and PEPTIDEM(Oxidation)K)  1 0  1/1
  //   ELVISLIVESK                                                           2 0  1/2
  //   SAMPLERK                                                              3 0  1/3
  //   KMEDITPEP, decoy (the better of its two PSMs)                         3 1  2/3
  //   LASTPEPTIDEK                                                          4 1  2/4
  //   QNTHERPEPK                                                            5 1  2/5
  //   SHAREDPEPK, target+decoy (a target)                                   6 1  2/6
  //   TIEDPEPTIDEK, EDITPEPMK (decoy) and KEDITPEPDEIT (decoy), equal PEP   7 3  4/7, for all three (accepted together)
  //   NANPEPTIDEK (a PEP that is not a number ranks last)                   8 3  4/8
  // The q-value of a peptide is the lowest FDR at its PEP or above, and each PSM gets that of its peptide (the PSM
  // q-values play no part): 2/6 for the peptides down to SHAREDPEPK, 4/8 for the tied three and NANPEPTIDEK.
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const std::vector<Psm> psms = {
    {"KMEDITPEP", "decoy", 0.5, 0.4, "run_b"},
    {"PEPTIDEMK", "target", 1e-3, 2e-3, "run_a"},
    {"NANPEPTIDEK", "target", nan, 0.1, "run_a"},
    {"ELVISLIVESK", "target", 2e-3, 3e-3, "run_a"},
    {"TIEDPEPTIDEK", "target", 0.05, 0.06, "run_b"},
    {"EDITPEPMK", "decoy", 0.05, 0.07, "run_a"},
    {"KEDITPEPDEIT", "decoy", 0.05, 0.05, "run_a"},
    {"SAMPLERK", "target", 3e-3, 4e-3, "run_b"},
    {"PEPTIDEM(Oxidation)K", "target", 4e-3, 5e-3, "run_a"},
    {"KMEDITPEP", "decoy", 0.01, 0.02, "run_a"},
    {"LASTPEPTIDEK", "target", 0.02, 0.03, "run_b"},
    {"PEPTIDEMK", "target", 1e-4, 1e-3, "run_b"},
    {"QNTHERPEPK", "target", 0.03, 0.04, "run_a"},
    {"SHAREDPEPK", "target+decoy", 0.04, 0.05, "run_b"}};
  const std::vector<double> expected = {1.0 / 3, 1.0 / 3, 0.5, 1.0 / 3, 0.5, 0.5, 0.5, 1.0 / 3, 1.0 / 3, 1.0 / 3, 1.0 / 3, 1.0 / 3, 1.0 / 3, 1.0 / 3};
  PeptideIdentificationList ids = make_ids(psms);
  // a lower-ranked hit with a value from before, and a spectrum without hits
  PeptideHit second(0.5, 2, 2, AASequence::fromString("ELVISLIVESR"));
  second.setMetaValue("target_decoy", "target");
  second.setMetaValue(name, 0.001);
  ids[3].getHits().push_back(second);
  ids.push_back(PeptideIdentification());
  Size target_peptides_1pct = 99;
  TEST_TRUE(ProSEAlgorithm::annotatePeptideQValues(ids, &target_peptides_1pct))
  TEST_EQUAL(target_peptides_1pct, 0)
  ABORT_IF(ids.size() != psms.size() + 1)
  for (Size i = 0; i < psms.size(); ++i)
  {
    TEST_REAL_SIMILAR(q_of(ids[i]), expected[i])
    TEST_REAL_SIMILAR(ids[i].getHits()[0].getScore(), psms[i].q) // the PSM q-values stay
  }
  TEST_FALSE(ids[3].getHits()[1].metaValueExists(name)) // only the first hit is ranked
  TEST_TRUE(ids.back().getHits().empty())

  // target_peptides_1pct: by PEP, 150 target peptides, a decoy, 100 targets and 10 decoys. (D + 1) / T is 1/150
  // after the first 150, 2/150 at the decoy, 2/250 after the next 100, then 3/250 .. 12/250: all 250 targets (and the
  // decoy among them, which is not counted) have q <= 0.01, the 10 decoys at the end 0.012 and more.
  const std::string residues = "ACDEFGHIKLMNPQRSTVWY";
  std::vector<Psm> many;
  for (Size i = 0; i < 261; ++i)
  {
    const bool decoy = i == 150 || i > 250;
    const std::string tail = std::string(1, residues[i / 20]) + residues[i % 20] + "K";
    many.push_back({(decoy ? "KEDITPEP" : "PEPTIDE") + tail, decoy ? "decoy" : "target", 1e-4 * double(i + 1), 1e-4 * double(i + 1), "run"});
  }
  ids = make_ids(many);
  TEST_TRUE(ProSEAlgorithm::annotatePeptideQValues(ids, &target_peptides_1pct))
  TEST_EQUAL(target_peptides_1pct, 250)
  TEST_REAL_SIMILAR(q_of(ids[0]), 1.0 / 150)
  TEST_REAL_SIMILAR(q_of(ids[150]), 2.0 / 250)
  TEST_REAL_SIMILAR(q_of(ids[200]), 2.0 / 250)
  TEST_REAL_SIMILAR(q_of(ids[251]), 3.0 / 250)
  TEST_REAL_SIMILAR(q_of(ids[260]), 12.0 / 250)

  // PEPs within 1e-12 of each other are accepted together, also if they are different numbers: the PEPs of the most
  // confident peptides (far below 1e-12) and PEPs next to each other elsewhere, here in the last group. Two targets
  // ((0 + 1) / 2), then a decoy and a target ((1 + 1) / 3).
  const std::vector<Psm> near_equal = {
    {"PEPTIDEMK", "target", 1e-15, 1e-3, "run"},
    {"ELVISLIVESK", "target", 3e-15, 1e-3, "run"},
    {"KMEDITPEP", "decoy", 0.5, 0.4, "run"},
    {"SAMPLERK", "target", 0.5 + 5e-13, 0.4, "run"}};
  TEST_NOT_EQUAL(near_equal[2].pep, near_equal[3].pep)
  ids = make_ids(near_equal);
  TEST_TRUE(ProSEAlgorithm::annotatePeptideQValues(ids))
  ABORT_IF(ids.size() != near_equal.size())
  TEST_REAL_SIMILAR(q_of(ids[0]), 0.5)
  TEST_REAL_SIMILAR(q_of(ids[1]), 0.5)
  TEST_REAL_SIMILAR(q_of(ids[2]), 2.0 / 3.0)
  TEST_REAL_SIMILAR(q_of(ids[3]), 2.0 / 3.0)

  // A PSM without a PEP (e.g. of a run that Percolator did not rescore) or without a label: no peptide-level q-values,
  // and none of before is left
  for (const std::string missing : {"percolator_pep", "target_decoy"})
  {
    ids = make_ids(psms);
    TEST_TRUE(ProSEAlgorithm::annotatePeptideQValues(ids))
    ids[5].getHits()[0].removeMetaValue(missing);
    TEST_FALSE(ProSEAlgorithm::annotatePeptideQValues(ids, &target_peptides_1pct))
    TEST_EQUAL(target_peptides_1pct, 0)
    TEST_FALSE(any_value(ids))
  }

  PeptideIdentificationList none;
  target_peptides_1pct = 99;
  TEST_TRUE(ProSEAlgorithm::annotatePeptideQValues(none, &target_peptides_1pct))
  TEST_EQUAL(target_peptides_1pct, 0)
}
END_SECTION

START_SECTION((static PercolatorRescoring rescoreWithPercolator(std::vector<ProteinIdentification>& protein_ids, PeptideIdentificationList& peptide_ids, int threads)))
{
  // n PSMs of one run with peptide evidences, every third one a decoy (if decoys)
  auto make_ids = [](Size n, bool decoys, std::vector<ProteinIdentification>& proteins, PeptideIdentificationList& peptides)
  {
    proteins.assign(1, ProteinIdentification());
    proteins[0].setIdentifier("run");
    proteins[0].setSearchEngine("ProSE");
    peptides.clear();
    for (Size i = 0; i < n; ++i)
    {
      const bool decoy = decoys && i % 3 == 0;
      PeptideIdentification id;
      id.setIdentifier("run");
      id.setScoreType("ln(hyperscore)");
      id.setHigherScoreBetter(true);
      PeptideHit hit(20.0 - 0.01 * i, 1, 2, AASequence::fromString(decoy ? "KEDITPEP" : "PEPTIDEK"));
      hit.setTargetDecoyType(decoy ? PeptideHit::TargetDecoyType::DECOY : PeptideHit::TargetDecoyType::TARGET);
      id.setHits({hit});
      peptides.push_back(id);
    }
  };
  auto unchanged = [](const std::vector<ProteinIdentification>& proteins, const PeptideIdentificationList& peptides,
                      const std::vector<ProteinIdentification>& proteins_before, const PeptideIdentificationList& peptides_before)
  {
    return proteins == proteins_before && peptides == peptides_before;
  };

  std::vector<ProteinIdentification> proteins, proteins_before;
  PeptideIdentificationList peptides, peptides_before;

  // too few PSMs
  make_ids(99, true, proteins, peptides);
  proteins_before = proteins;
  peptides_before = peptides;
  ProSEAlgorithm::PercolatorRescoring rescoring = ProSEAlgorithm::rescoreWithPercolator(proteins, peptides, 1);
  TEST_FALSE(rescoring.applied)
  TEST_EQUAL(rescoring.skipped_reason, "Only 99 PSMs, Percolator rescoring needs at least 100.")
  TEST_TRUE(unchanged(proteins, peptides, proteins_before, peptides_before))

  // no run
  make_ids(150, true, proteins, peptides);
  proteins.clear();
  peptides_before = peptides;
  rescoring = ProSEAlgorithm::rescoreWithPercolator(proteins, peptides, 1);
  TEST_FALSE(rescoring.applied)
  TEST_EQUAL(rescoring.skipped_reason, "No search run (protein identification) to rescore the PSMs of.")
  TEST_TRUE(peptides == peptides_before)

  // no decoys
  make_ids(150, false, proteins, peptides);
  proteins_before = proteins;
  peptides_before = peptides;
  rescoring = ProSEAlgorithm::rescoreWithPercolator(proteins, peptides, 0);
  TEST_FALSE(rescoring.applied)
  TEST_TRUE(rescoring.skipped_reason.starts_with("No decoy PSMs"))
  TEST_TRUE(unchanged(proteins, peptides, proteins_before, peptides_before))

  // Percolator fails: without peptide evidences no PSM gets the PIN features
  make_ids(150, true, proteins, peptides);
  proteins_before = proteins;
  peptides_before = peptides;
  rescoring = ProSEAlgorithm::rescoreWithPercolator(proteins, peptides, 1);
  TEST_FALSE(rescoring.applied)
  TEST_TRUE(rescoring.skipped_reason.starts_with("Percolator failed: "))
  TEST_TRUE(unchanged(proteins, peptides, proteins_before, peptides_before))

  // A real search, as TOPP_ProSE_11_rescore (ProSE_6_fdr.ini) without its FDR and without the rescoring
  // of the search itself: Percolator gets all PSMs with ProSE's scores.
  ProSEAlgorithm algo;
  Param p = algo.getParameters();
  p.setValue("rescore", "false");
  p.setValue("decoys", "generate");
  p.setValue("precursor:mass_tolerance_lower", 20.0);
  p.setValue("precursor:mass_tolerance_upper", 20.0);
  p.setValue("precursor:mass_tolerance_unit", "ppm");
  p.setValue("fragment:mass_tolerance", 10.0);
  p.setValue("fragment:mass_tolerance_unit", "ppm");
  p.setValue("modifications:fixed", std::vector<std::string>{"Carbamidomethyl (C)"});
  p.setValue("modifications:variable", std::vector<std::string>{"Oxidation (M)"});
  p.setValue("FDR:PSM", 0.0);
  p.setValue("FDR:protein", 0.0);
  algo.setParameters(p);
  algo.setLogType(ProgressLogger::NONE);
  const auto ec = algo.search(OPENMS_GET_TEST_DATA_PATH("../../../topp/THIRDPARTY/DatabaseSuitability_in_spec.mzML"),
                              OPENMS_GET_TEST_DATA_PATH("../../../topp/THIRDPARTY/DatabaseSuitability_database.fasta"),
                              percolator_search_proteins, percolator_search_peptides);
  TEST_TRUE(ec == ProSEAlgorithm::ExitCodes::EXECUTION_OK)
  TEST_EQUAL(percolator_search_proteins.size(), 1)
  TEST_TRUE(percolator_search_peptides.size() >= 100)
  ABORT_IF(percolator_search_proteins.size() != 1 || percolator_search_peptides.size() < 100)

  percolator_rescored_proteins = percolator_search_proteins;
  percolator_rescored_peptides = percolator_search_peptides;
  rescoring = ProSEAlgorithm::rescoreWithPercolator(percolator_rescored_proteins, percolator_rescored_peptides, 2);
  TEST_TRUE(rescoring.applied)
  TEST_EQUAL(rescoring.skipped_reason, "")
  TEST_EQUAL(rescoring.warning, "") // the learned model passed Percolator's sanity check
  TEST_EQUAL(percolator_rescored_peptides.size(), percolator_search_peptides.size())

  // q-values as main scores, the best hit per spectrum, and Percolator's SVM score and PEP as meta values
  Size hits = 0, decoy_hits = 0, accepted = 0;
  bool scores_are_q_values = true, svm_and_pep = true;
  for (const PeptideIdentification& id : percolator_rescored_peptides)
  {
    TEST_EQUAL(id.getScoreType(), "q-value")
    TEST_FALSE(id.isHigherScoreBetter())
    TEST_TRUE(id.getHits().size() <= 1)
    for (const PeptideHit& hit : id.getHits())
    {
      ++hits;
      decoy_hits += hit.isDecoy();
      accepted += !hit.isDecoy() && hit.getScore() <= 0.01;
      scores_are_q_values = scores_are_q_values && hit.getScore() >= 0.0 && hit.getScore() <= 1.0;
      svm_and_pep = svm_and_pep && hit.metaValueExists("MS:1001492") && hit.metaValueExists("MS:1001493");
    }
  }
  TEST_TRUE(hits > 0)
  TEST_TRUE(decoy_hits > 0) // no FDR filter yet
  TEST_TRUE(accepted > 0)
  TEST_TRUE(scores_are_q_values)
  TEST_TRUE(svm_and_pep)

  // the q-value of each PSM's peptide among the run's peptides, annotatePeptideQValues() on all its PSMs: one per
  // unmodified sequence (the forms of a peptide with and without a modification share it)
  PeptideIdentificationList recomputed = percolator_rescored_peptides;
  TEST_TRUE(ProSEAlgorithm::annotatePeptideQValues(recomputed))
  std::map<std::string, double> q_of_peptide;
  Size other_q = 0, not_one_per_peptide = 0;
  for (Size i = 0; i < percolator_rescored_peptides.size(); ++i)
  {
    if (percolator_rescored_peptides[i].getHits().empty()) { continue; }
    const PeptideHit& hit = percolator_rescored_peptides[i].getHits()[0];
    TEST_TRUE(hit.metaValueExists(Constants::UserParam::PEPTIDE_Q_VALUE))
    if (!hit.metaValueExists(Constants::UserParam::PEPTIDE_Q_VALUE)) { continue; }
    const double q = static_cast<double>(hit.getMetaValue(Constants::UserParam::PEPTIDE_Q_VALUE));
    other_q += q != static_cast<double>(recomputed[i].getHits()[0].getMetaValue(Constants::UserParam::PEPTIDE_Q_VALUE));
    const auto [it, inserted] = q_of_peptide.emplace(hit.getSequence().toUnmodifiedString(), q);
    not_one_per_peptide += !inserted && it->second != q;
  }
  TEST_FALSE(q_of_peptide.empty())
  TEST_EQUAL(other_q, 0)
  TEST_EQUAL(not_one_per_peptide, 0)

  // the run is marked as post-processed by Percolator
  const ProteinIdentification& run = percolator_rescored_proteins[0];
  TEST_EQUAL(run.getSearchEngine(), "Percolator")
  TEST_EQUAL(run.getSearchEngineVersion(), "3.09-vendored")
  TEST_EQUAL(run.getMetaValue("percolator").toString(), "ProSE")
  const ProteinIdentification::SearchParameters& sp = run.getSearchParameters();
  TEST_EQUAL(sp.getMetaValue("Percolator:peptide_level_fdrs").toString(), "false")
  TEST_EQUAL(sp.getMetaValue("Percolator:protein_level_fdrs").toString(), "false")
  TEST_EQUAL(sp.getMetaValue("Percolator:post_processing_tdc").toString(), "true")
  TEST_EQUAL(sp.getMetaValue("Percolator:train_best_positive").toString(), "true")
  TEST_EQUAL(static_cast<int>(sp.getMetaValue("Percolator:subset_max_train")), 0)
  TEST_TRUE(sp.metaValueExists("Percolator:testFDR"))
  TEST_TRUE(sp.metaValueExists("Percolator:trainFDR"))
  TEST_TRUE(sp.metaValueExists("Percolator:maxiter"))
  TEST_TRUE(sp.metaValueExists("Percolator:seed"))
  // the search engine's own search parameters are kept
  TEST_EQUAL(sp.db, percolator_search_proteins[0].getSearchParameters().db)
  TEST_TRUE(sp.metaValueExists("extra_features"))

  // A decoy with I instead of L (or the reverse) of a target hit of the same spectrum is that target for the spectrum, as
  // an identical decoy is ('target+decoy'): the result is the one without it. Percolator would give the decoy the tie.
  std::vector<ProteinIdentification> twin_proteins = percolator_search_proteins;
  PeptideIdentificationList twin_peptides = percolator_search_peptides;
  const Size twins = add_decoy_twins(twin_peptides);
  TEST_TRUE(twins > 50)
  const PeptideIdentificationList with_twins = twin_peptides;
  rescoring = ProSEAlgorithm::rescoreWithPercolator(twin_proteins, twin_peptides, 2);
  TEST_TRUE(rescoring.applied)
  TEST_TRUE(twin_peptides == percolator_rescored_peptides)

  // The same holds for the training of the models that rescore_reuse shares between files.
  {
    ProSEAlgorithm_test reuse;
    auto rescored_by_model_of = [&](PeptideIdentificationList training)
    {
      const auto model = reuse.trainReuseModel_({ProSEAlgorithm_test::ReuseRun_{0, &percolator_search_proteins, &training}}, 2);
      std::vector<ProteinIdentification> model_proteins = percolator_search_proteins;
      PeptideIdentificationList model_peptides = percolator_search_peptides;
      TEST_TRUE(reuse.rescoreWithReuseModel_(model_proteins, model_peptides, 0, *model, false, 2, nullptr).applied)
      return model_peptides;
    };
    TEST_TRUE(similar_(rescored_by_model_of(with_twins), rescored_by_model_of(percolator_search_peptides)))
  }

  // A run that is not rescored keeps these decoys: if there are no other decoys, and if Percolator fails.
  for (const bool other_decoys : {false, true})
  {
    make_ids(150, other_decoys, proteins, peptides);
    PeptideHit twin = peptides[1].getHits()[0];
    TEST_FALSE(twin.isDecoy())
    twin.setSequence(AASequence::fromString("PEPTLDEK"));
    twin.setTargetDecoyType(PeptideHit::TargetDecoyType::DECOY);
    peptides[1].getHits().insert(peptides[1].getHits().begin(), twin);
    peptides[4].getHits().push_back(twin);
    proteins_before = proteins;
    peptides_before = peptides;
    rescoring = ProSEAlgorithm::rescoreWithPercolator(proteins, peptides, 1);
    TEST_FALSE(rescoring.applied)
    TEST_TRUE(rescoring.skipped_reason.starts_with(other_decoys ? "Percolator failed: " : "No decoy PSMs"))
    TEST_TRUE(unchanged(proteins, peptides, proteins_before, peptides_before))
  }
}
END_SECTION

START_SECTION((bool applyDeferredPsmFDR(const std::vector<ProteinIdentification>& protein_ids, PeptideIdentificationList& peptide_ids, bool rescored, double psm_fdr, PeptideIdentificationList* inference_only_psms = nullptr) const))
{
  ABORT_IF(percolator_search_peptides.empty() || percolator_rescored_peptides.empty())
  ProSEAlgorithm algo;
  auto all_hits_within = [](const PeptideIdentificationList& peptides, double fdr)
  {
    Size hits = 0;
    for (const PeptideIdentification& id : peptides)
    {
      for (const PeptideHit& hit : id.getHits())
      {
        if (id.getScoreType() != "q-value" || hit.getScore() > fdr) { return Size(0); }
        ++hits;
      }
    }
    return hits;
  };

  // rescored: filtered on Percolator's q-values, targets and decoys alike
  {
    PeptideIdentificationList peptides = percolator_rescored_peptides;
    Size expected = 0;
    for (const PeptideIdentification& id : peptides)
    {
      for (const PeptideHit& hit : id.getHits()) { expected += hit.getScore() <= 0.05; }
    }
    TEST_TRUE(algo.applyDeferredPsmFDR(percolator_rescored_proteins, peptides, true, 0.05))
    TEST_TRUE(expected > 0)
    TEST_EQUAL(all_hits_within(peptides, 0.05), expected)
  }

  // not rescored: q-values from the search engine scores first (annotatePsmQValues), then the filter
  {
    PeptideIdentificationList peptides = percolator_search_peptides;
    PeptideIdentificationList expected = percolator_search_peptides;
    algo.annotatePsmQValues(expected);
    IDFilter::filterHitsByScore(expected, 0.05);
    TEST_TRUE(algo.applyDeferredPsmFDR(percolator_search_proteins, peptides, false, 0.05))
    TEST_TRUE(all_hits_within(peptides, 0.05) > 0)
    TEST_TRUE(peptides == expected)
  }

  // The PSMs between psm_fdr and FDR:protein_inference_PSM (default 0.1), for the protein inference: together with the
  // filtered PSMs, those of the filter at 0.1.
  for (const bool rescored : {true, false})
  {
    const std::vector<ProteinIdentification>& proteins = rescored ? percolator_rescored_proteins : percolator_search_proteins;
    PeptideIdentificationList peptides = rescored ? percolator_rescored_peptides : percolator_search_peptides;
    PeptideIdentificationList looser = peptides, inference_only;
    TEST_TRUE(algo.applyDeferredPsmFDR(proteins, looser, rescored, 0.1))
    TEST_TRUE(algo.applyDeferredPsmFDR(proteins, peptides, rescored, 0.002, &inference_only))
    TEST_TRUE(all_hits_within(peptides, 0.002) > 0)
    TEST_TRUE(!inference_only.empty())
    TEST_EQUAL(all_hits_within(inference_only, 0.1), inference_only.size())
    Size above = 0;
    for (const PeptideIdentification& id : inference_only) { above += id.getHits()[0].getScore() > 0.002; }
    TEST_EQUAL(above, inference_only.size())
    const auto with_hits = [](const PeptideIdentificationList& ids)
    {
      return static_cast<Size>(std::count_if(ids.begin(), ids.end(), [](const PeptideIdentification& id) { return !id.getHits().empty(); }));
    };
    TEST_EQUAL(with_hits(peptides) + inference_only.size(), with_hits(looser))
    // nothing with FDR:protein_inference_PSM at or below psm_fdr, or without a filter
    ProSEAlgorithm same;
    Param p = same.getParameters();
    p.setValue("FDR:protein_inference_PSM", 0.002);
    same.setParameters(p);
    peptides = rescored ? percolator_rescored_peptides : percolator_search_peptides;
    TEST_TRUE(same.applyDeferredPsmFDR(proteins, peptides, rescored, 0.002, &inference_only))
    TEST_EQUAL(inference_only.size(), 0)
    inference_only.resize(1);
    TEST_FALSE(algo.applyDeferredPsmFDR(proteins, peptides, rescored, 0.0, &inference_only))
    TEST_EQUAL(inference_only.size(), 0)
  }

  // not rescored and no decoy proteins: nothing changes
  {
    std::vector<ProteinIdentification> proteins = percolator_search_proteins;
    std::vector<ProteinHit> targets;
    for (const ProteinHit& hit : proteins[0].getHits())
    {
      if (hit.getMetaValue("target_decoy").toString() != "decoy") { targets.push_back(hit); }
    }
    TEST_TRUE(targets.size() < proteins[0].getHits().size())
    proteins[0].setHits(targets);
    PeptideIdentificationList peptides = percolator_search_peptides;
    TEST_FALSE(algo.applyDeferredPsmFDR(proteins, peptides, false, 0.05))
    TEST_TRUE(peptides == percolator_search_peptides)
  }

  // no FDR, no runs or no PSMs: nothing changes
  {
    PeptideIdentificationList peptides = percolator_rescored_peptides;
    TEST_FALSE(algo.applyDeferredPsmFDR(percolator_rescored_proteins, peptides, true, 0.0))
    TEST_TRUE(peptides == percolator_rescored_peptides)
    TEST_FALSE(algo.applyDeferredPsmFDR({}, peptides, true, 0.05))
    TEST_TRUE(peptides == percolator_rescored_peptides)
    PeptideIdentificationList none;
    TEST_FALSE(algo.applyDeferredPsmFDR(percolator_rescored_proteins, none, true, 0.05))
  }
}
END_SECTION

START_SECTION(([EXTRA] rescore: the searches rescore every run with Percolator before the FDR filters, by default))
{
  TEST_EQUAL(ProSEAlgorithm().getParameters().getValue("rescore").toString(), "true")

  const std::string spectra_file = OPENMS_GET_TEST_DATA_PATH("../../../topp/THIRDPARTY/DatabaseSuitability_in_spec.mzML");
  const std::string database_file = OPENMS_GET_TEST_DATA_PATH("../../../topp/THIRDPARTY/DatabaseSuitability_database.fasta");
  const std::string small_spectra_file = OPENMS_GET_TEST_DATA_PATH("../../../topp/SimpleSearchEngine_1.mzML");
  const std::string small_database_file = OPENMS_GET_TEST_DATA_PATH("../../../topp/SimpleSearchEngine_1.fasta");
  // the settings of TOPP_ProSE_11_rescore (ProSE_6_fdr.ini); 'rescore' as given (empty: the default)
  auto configure = [](ProSEAlgorithm& algo, const std::string& rescore, double psm_fdr, double protein_fdr)
  {
    Param p = algo.getParameters();
    p.setValue("decoys", "generate");
    p.setValue("precursor:mass_tolerance_lower", 20.0);
    p.setValue("precursor:mass_tolerance_upper", 20.0);
    p.setValue("precursor:mass_tolerance_unit", "ppm");
    p.setValue("fragment:mass_tolerance", 10.0);
    p.setValue("fragment:mass_tolerance_unit", "ppm");
    p.setValue("modifications:fixed", std::vector<std::string>{"Carbamidomethyl (C)"});
    p.setValue("modifications:variable", std::vector<std::string>{"Oxidation (M)"});
    p.setValue("FDR:PSM", psm_fdr);
    p.setValue("FDR:protein", protein_fdr);
    if (!rescore.empty()) { p.setValue("rescore", rescore); }
    algo.setParameters(p);
    algo.setLogType(ProgressLogger::NONE);
  };
  // hits whose score is a q-value <= max_q in a q-value identification (0 if any is not)
  auto q_value_hits = [](const PeptideIdentificationList& peptides, double max_q)
  {
    Size hits = 0;
    for (const PeptideIdentification& id : peptides)
    {
      if (id.getScoreType() != "q-value" || id.isHigherScoreBetter() || id.getHits().size() > 1) { return Size(0); }
      for (const PeptideHit& hit : id.getHits())
      {
        if (hit.getScore() < 0.0 || hit.getScore() > max_q) { return Size(0); }
        ++hits;
      }
    }
    return hits;
  };

#ifdef _OPENMP
  // From 12 threads on, a file is post-processed next to the search of the next one (not with libomp): also with
  // Percolator, whose OpenMP tasks must not belong to a thread that ends (use after free in libomp), and with the same PSMs.
  {
    ScopedOpenMPThreads scoped_threads(12);
    const std::vector<std::string> files(3, spectra_file);
    ProSEAlgorithm sequential;
    configure(sequential, "", 0.05, 0.0);
    Param p = sequential.getParameters();
    p.setValue("low_memory", "true"); // no overlap
    sequential.setParameters(p);
    const ProSEAlgorithm::MultiFileSearchResult expected = sequential.searchWithModificationAnalysis(files, database_file);
    ProSEAlgorithm algo;
    configure(algo, "", 0.05, 0.0);
    for (Size run = 0; run < 3; ++run) // (libomp does not crash in every search)
    {
      const ProSEAlgorithm::MultiFileSearchResult res = algo.searchWithModificationAnalysis(files, database_file);
      ABORT_IF(res.per_file.size() != files.size() || expected.per_file.size() != files.size())
      for (Size f = 0; f < files.size(); ++f)
      {
        TEST_TRUE(res.per_file[f].percolator.applied)
        const PeptideIdentificationList& ids = res.per_file[f].peptide_ids;
        const PeptideIdentificationList& expected_ids = expected.per_file[f].peptide_ids;
        ABORT_IF(ids.empty() || ids.size() != expected_ids.size())
        bool same = true;
        for (Size i = 0; i < ids.size(); ++i) { same = same && ids[i].getHits() == expected_ids[i].getHits(); }
        TEST_TRUE(same)
      }
    }
  }
#endif

  // Default, several files: each run is rescored on its own and reports the outcome; FDR:PSM is applied to
  // Percolator's q-values. The second file has no PSM against this database: it keeps ProSE's scores, with the reason,
  // and is no reason to rescore the files together (a file with PSMs too few for a model of its own is, see the
  // section of mergeFileResults() below).
  {
    ProSEAlgorithm algo;
    configure(algo, "", 0.05, 0.0);
    ProSEAlgorithm::MultiFileSearchResult mfres =
      algo.searchWithModificationAnalysis(std::vector<std::string>{spectra_file, small_spectra_file}, database_file);
    ABORT_IF(mfres.per_file.size() != 2)
    const ProSEAlgorithm::SearchResult& rescored = mfres.per_file[0];
    TEST_TRUE(rescored.exit_code == ProSEAlgorithm::ExitCodes::EXECUTION_OK)
    TEST_TRUE(rescored.percolator.applied)
    TEST_EQUAL(rescored.percolator.skipped_reason, "")
    ABORT_IF(rescored.protein_ids.empty())
    TEST_EQUAL(rescored.protein_ids[0].getSearchEngine(), "Percolator")
    TEST_TRUE(q_value_hits(rescored.peptide_ids, 0.05) > 0)
    TEST_TRUE(rescored.stats.fdr_applied)
    TEST_TRUE(rescored.stats.achieved_psm_fdr <= 0.05)

    TEST_EQUAL(rescored.percolator.warning, "")
    TEST_TRUE(rescored.pre_fdr_peptide_ids.empty()) // the copy for a pooled rescoring is released

    const ProSEAlgorithm::SearchResult& small = mfres.per_file[1];
    TEST_TRUE(small.exit_code == ProSEAlgorithm::ExitCodes::EXECUTION_OK)
    TEST_FALSE(small.percolator.applied)
    TEST_TRUE(small.percolator.skipped_reason.starts_with("Only 0 PSMs"))
    ABORT_IF(small.protein_ids.empty())
    TEST_EQUAL(small.protein_ids[0].getSearchEngine(), "ProSE")
    // pooled under the engine of the files with PSMs
    ABORT_IF(mfres.aggregate.protein_ids.size() != 1)
    TEST_EQUAL(mfres.aggregate.protein_ids[0].getSearchEngine(), "Percolator")
    TEST_EQUAL(mfres.aggregate.peptide_ids.size(), rescored.peptide_ids.size() + small.peptide_ids.size())
  }

  // The copy for a Percolator .pin (setKeepPreFdrPsms) is taken before the rescoring: ProSE's own scores, every
  // reported hit and the decoys, i.e. the PSMs of the same search without rescoring and without FDR:PSM.
  {
    const auto psms = [](const PeptideIdentificationList& peptide_ids)
    {
      std::vector<std::string> out;
      for (const auto& pid : peptide_ids)
      {
        for (const auto& hit : pid.getHits())
        {
          out.push_back(pid.getSpectrumReference() + " " + pid.getScoreType() + " " + hit.getSequence().toString() + " "
                        + std::to_string(hit.getScore()) + (hit.isDecoy() ? " decoy" : ""));
        }
      }
      std::sort(out.begin(), out.end());
      return out;
    };
    ProSEAlgorithm algo;
    configure(algo, "", 0.05, 0.0);
    algo.setKeepPreFdrPsms(true);
    ProSEAlgorithm::MultiFileSearchResult mfres =
      algo.searchWithModificationAnalysis(std::vector<std::string>{spectra_file}, database_file);
    ABORT_IF(mfres.per_file.size() != 1)
    TEST_TRUE(mfres.per_file[0].percolator.applied)
    ProSEAlgorithm plain;
    configure(plain, "false", 0.0, 0.0);
    std::vector<ProteinIdentification> prot_plain;
    PeptideIdentificationList pep_plain;
    TEST_TRUE(plain.search(spectra_file, database_file, prot_plain, pep_plain) == ProSEAlgorithm::ExitCodes::EXECUTION_OK)
    TEST_FALSE(pep_plain.empty())
    TEST_TRUE(psms(mfres.per_file[0].pre_fdr_peptide_ids) == psms(pep_plain))
  }

  // rescore_reuse: the default trains on every run ('per_file', no record of the reuse); 'joint' trains two cross-fitted
  // models on the runs of all files and rescores each file with them, 'static' trains them on the first file and rescores
  // the later ones after their search (with the domain-shift check), 'own' trains each file's own models. The file with
  // too few PSMs is skipped in every mode. q-values come per file.
  {
    TEST_EQUAL(ProSEAlgorithm().getParameters().getValue("rescore_reuse:mode").toString(), "per_file")
    const std::vector<std::string> files{spectra_file, spectra_file, small_spectra_file};
    auto reuse_record = [](const ProSEAlgorithm::SearchResult& r, const std::string& key) -> std::string
    {
      if (r.protein_ids.empty()) return "";
      const auto& sp = r.protein_ids[0].getSearchParameters();
      return sp.metaValueExists(key) ? sp.getMetaValue(key).toString() : std::string();
    };
    for (const std::string mode : {"per_file", "joint", "static", "own"})
    {
      ProSEAlgorithm algo;
      configure(algo, "", 0.05, 0.0);
      Param p = algo.getParameters();
      p.setValue("rescore_reuse:mode", mode);
      p.setValue("rescore_reuse:max_train", 1000); // fewer than the PSMs of a file: the cap applies
      algo.setParameters(p);
      // setFileResultConsumer(): the final result of every file but the last, right after its search, except those whose
      // rescoring is deferred ('joint': all; 'static': the training file); the same as the search returns
      std::mutex consumed_mutex;
      std::vector<std::pair<Size, PeptideIdentificationList>> consumed;
      std::vector<int> consumer_threads; // SysInfo::ompThreadsOfThisThread() in the consumer
      // The reader and the consumer run on helper threads that lend threads of the search: afterwards the caller's
      // number of OpenMP threads must be the one it had. (MSVC's vcomp keeps one number for the process: a helper that
      // set its own share left it there, and the rest of the run used the reader's quarter of the threads.)
      ScopedOpenMPThreads scoped_threads(4);
#ifdef _OPENMP
      const int threads_before = omp_get_max_threads();
#endif
      algo.setFileResultConsumer([&](Size index, const ProSEAlgorithm::SearchResult& r)
      {
        std::lock_guard<std::mutex> lock(consumed_mutex);
        consumed.emplace_back(index, r.peptide_ids);
        consumer_threads.push_back(SysInfo::ompThreadsOfThisThread());
      });
      ProSEAlgorithm::MultiFileSearchResult mfres = algo.searchWithModificationAnalysis(files, database_file);
#ifdef _OPENMP
      TEST_EQUAL(omp_get_max_threads(), threads_before)
      for (const int t : consumer_threads) { TEST_EQUAL(t >= 1 && t <= threads_before, true) }
#endif
      ABORT_IF(mfres.per_file.size() != 3)
      {
        const std::vector<Size> expected = mode == "joint" ? std::vector<Size>{} : mode == "static" ? std::vector<Size>{1}
                                                                                                    : std::vector<Size>{0, 1};
        TEST_EQUAL(consumed.size(), expected.size())
        for (Size c = 0; c < std::min(consumed.size(), expected.size()); ++c)
        {
          TEST_EQUAL(consumed[c].first, expected[c])
          TEST_TRUE(consumed[c].second == mfres.per_file[expected[c]].peptide_ids)
          TEST_FALSE(consumed[c].second.empty())
        }
      }
      for (Size i = 0; i < 2; ++i)
      {
        const ProSEAlgorithm::SearchResult& r = mfres.per_file[i];
        TEST_TRUE(r.exit_code == ProSEAlgorithm::ExitCodes::EXECUTION_OK)
        TEST_TRUE(r.percolator.applied)
        ABORT_IF(r.protein_ids.empty())
        TEST_EQUAL(r.protein_ids[0].getSearchEngine(), "Percolator")
        TEST_TRUE(q_value_hits(r.peptide_ids, 0.05) > 0)
        TEST_TRUE(r.stats.fdr_applied)
        TEST_TRUE(r.stats.achieved_psm_fdr <= 0.05)
        if (mode == "per_file")
        {
          TEST_EQUAL(r.percolator.model, "")
          TEST_EQUAL(reuse_record(r, "Percolator:rescore_reuse_mode"), "")
        }
        else
        {
          TEST_EQUAL(reuse_record(r, "Percolator:rescore_reuse_mode"), mode)
          TEST_TRUE(r.percolator.model.starts_with(mode + " (cross-fitted models trained on "))
          TEST_EQUAL(reuse_record(r, "Percolator:rescore_reuse_model"), r.percolator.model)
          // 'joint': both files train; 'static': the first; 'own': each its own
          const std::string trained_by = mode == "joint" ? "file(s) 1,2)" : mode == "static" ? "file(s) 1)"
                                         : i == 0 ? "file(s) 1)" : "file(s) 2)";
          TEST_TRUE(r.percolator.model.ends_with(trained_by))
          // the domain-shift check only for a file rescored with the static models of others (the same spectra here)
          TEST_EQUAL(reuse_record(r, "Percolator:rescore_reuse_shift").empty(), !(mode == "static" && i == 1))
        }
      }
      const ProSEAlgorithm::SearchResult& skipped = mfres.per_file[2];
      TEST_FALSE(skipped.percolator.applied)
      TEST_TRUE(skipped.percolator.skipped_reason.starts_with("Only "))
    }
  }

  // Off: ProSE's own scores, nothing attempted.
  {
    ProSEAlgorithm algo;
    configure(algo, "false", 0.0, 0.0);
    ProSEAlgorithm::SearchResult native = algo.searchWithModificationAnalysis(spectra_file, database_file);
    TEST_TRUE(native.exit_code == ProSEAlgorithm::ExitCodes::EXECUTION_OK)
    TEST_FALSE(native.percolator.applied)
    TEST_EQUAL(native.percolator.skipped_reason, "")
    ABORT_IF(native.protein_ids.empty() || native.peptide_ids.empty())
    TEST_EQUAL(native.protein_ids[0].getSearchEngine(), "ProSE")
    bool native_scores = true;
    for (const PeptideIdentification& id : native.peptide_ids)
    {
      native_scores = native_scores && id.getScoreType() == "ln(hyperscore)" && id.isHigherScoreBetter();
    }
    TEST_TRUE(native_scores)
  }

  // Too few PSMs: the default search gives the reason and exactly the PSMs of the search with 'rescore' off.
  {
    ProSEAlgorithm on, off;
    configure(on, "", 0.0, 0.0);
    configure(off, "false", 0.0, 0.0);
    ProSEAlgorithm::SearchResult on_result = on.searchWithModificationAnalysis(small_spectra_file, small_database_file);
    ProSEAlgorithm::SearchResult off_result = off.searchWithModificationAnalysis(small_spectra_file, small_database_file);
    TEST_TRUE(on_result.exit_code == ProSEAlgorithm::ExitCodes::EXECUTION_OK)
    TEST_FALSE(on_result.percolator.applied)
    TEST_TRUE(on_result.percolator.skipped_reason.starts_with("Only "))
    TEST_TRUE(on_result.percolator.skipped_reason.find("Percolator rescoring needs at least 100") != std::string::npos)
    TEST_FALSE(on_result.peptide_ids.empty())
    // the run identifier holds the time of the search
    for (ProSEAlgorithm::SearchResult* result : {&on_result, &off_result})
    {
      for (PeptideIdentification& id : result->peptide_ids) { id.setIdentifier(""); }
    }
    TEST_TRUE(on_result.peptide_ids == off_result.peptide_ids)
  }

  // The file-based search(): rescoring, then FDR:PSM and the protein FDR on the rescored PSMs.
  {
    ProSEAlgorithm algo;
    configure(algo, "", 0.05, 0.05);
    std::vector<ProteinIdentification> proteins;
    PeptideIdentificationList peptides;
    TEST_TRUE(algo.search(spectra_file, database_file, proteins, peptides) == ProSEAlgorithm::ExitCodes::EXECUTION_OK)
    ABORT_IF(proteins.size() != 1)
    TEST_EQUAL(proteins[0].getSearchEngine(), "Percolator")
    TEST_TRUE(q_value_hits(peptides, 0.05) > 0)
    TEST_TRUE(proteins[0].getHits().size() > 0)
    Size decoy_proteins = 0, decoy_psms = 0;
    for (const ProteinHit& hit : proteins[0].getHits()) { decoy_proteins += hit.getAccession().starts_with("DECOY_"); }
    for (const PeptideIdentification& id : peptides)
    {
      for (const PeptideHit& hit : id.getHits()) { decoy_psms += hit.isDecoy(); }
    }
    TEST_EQUAL(decoy_proteins, 0) // the protein FDR's finalization removes the decoys
    TEST_EQUAL(decoy_psms, 0)
  }
}
END_SECTION

START_SECTION(([EXTRA] rescoring:top_hits: Percolator rescores the top hits of each spectrum, independently of report:top_hits))
{
  // the defaults: Percolator's Newton solver on the best two hits of each spectrum
  TEST_EQUAL(ProSEAlgorithm().getParameters().getValue("rescore_solver").toString(), "newton")
  TEST_EQUAL(static_cast<int>(ProSEAlgorithm().getParameters().getValue("rescoring:top_hits")), 2)
  TEST_EQUAL(ProSEAlgorithm::PercolatorTraining().solver, "newton")

  const std::string spectra_file = OPENMS_GET_TEST_DATA_PATH("../../../topp/THIRDPARTY/DatabaseSuitability_in_spec.mzML");
  const std::string database_file = OPENMS_GET_TEST_DATA_PATH("../../../topp/THIRDPARTY/DatabaseSuitability_database.fasta");
  const std::string small_spectra_file = OPENMS_GET_TEST_DATA_PATH("../../../topp/SimpleSearchEngine_1.mzML");
  std::string db = database_file; // of the next searches
  // the settings of TOPP_ProSE_11_rescore (ProSE_6_fdr.ini), without FDR filters
  auto run = [&](int report_top_hits, int rescore_top_hits, bool keep_pre_fdr, const std::vector<std::string>& files,
                 const std::string& decoys = "generate", double precursor_ppm = 20.0)
  {
    ProSEAlgorithm algo;
    Param p = algo.getParameters();
    p.setValue("decoys", decoys);
    p.setValue("precursor:mass_tolerance_lower", precursor_ppm);
    p.setValue("precursor:mass_tolerance_upper", precursor_ppm);
    p.setValue("precursor:mass_tolerance_unit", "ppm");
    p.setValue("fragment:mass_tolerance", 10.0);
    p.setValue("fragment:mass_tolerance_unit", "ppm");
    p.setValue("modifications:fixed", std::vector<std::string>{"Carbamidomethyl (C)"});
    p.setValue("modifications:variable", std::vector<std::string>{"Oxidation (M)"});
    p.setValue("FDR:PSM", 0.0);
    p.setValue("FDR:protein", 0.0);
    p.setValue("report:top_hits", report_top_hits);
    p.setValue("rescoring:top_hits", rescore_top_hits);
    algo.setParameters(p);
    algo.setLogType(ProgressLogger::NONE);
    algo.setKeepPreFdrPsms(keep_pre_fdr);
    return algo.searchWithModificationAnalysis(files, db);
  };
  auto max_hits = [](const PeptideIdentificationList& peptide_ids)
  {
    Size n = 0;
    for (const auto& pid : peptide_ids) n = std::max(n, pid.getHits().size());
    return n;
  };
  // the PSMs without the run identifier (it carries the time of the search)
  auto same_psms = [](PeptideIdentificationList a, PeptideIdentificationList b)
  {
    for (auto& pid : a) pid.setIdentifier("");
    for (auto& pid : b) pid.setIdentifier("");
    return a == b;
  };
  auto record = [](const ProSEAlgorithm::SearchResult& r) -> std::string
  {
    if (r.protein_ids.empty()) return "none";
    const auto& sp = r.protein_ids[0].getSearchParameters();
    return sp.metaValueExists("Percolator:top_hits") ? sp.getMetaValue("Percolator:top_hits").toString() : std::string();
  };

  // 0 = report:top_hits (earlier ProSE versions): Percolator rescores the two reported hits, nothing is recorded
  ProSEAlgorithm::MultiFileSearchResult legacy = run(2, 0, false, {spectra_file});
  ABORT_IF(legacy.per_file.size() != 1 || !legacy.per_file[0].percolator.applied)
  TEST_EQUAL(record(legacy.per_file[0]), "")
  TEST_EQUAL(max_hits(legacy.per_file[0].peptide_ids), 1)

  // report:top_hits 10 does not change what Percolator rescores (the same PSMs, scores and meta values); the rescored
  // run records rescoring:top_hits
  ProSEAlgorithm::MultiFileSearchResult decoupled = run(10, 2, false, {spectra_file});
  ABORT_IF(decoupled.per_file.size() != 1 || !decoupled.per_file[0].percolator.applied)
  TEST_EQUAL(record(decoupled.per_file[0]), "2")
  TEST_TRUE(same_psms(decoupled.per_file[0].peptide_ids, legacy.per_file[0].peptide_ids))
  std::vector<ProteinIdentification> proteins = decoupled.per_file[0].protein_ids;
  ABORT_IF(proteins.size() != legacy.per_file[0].protein_ids.size())
  for (Size i = 0; i < proteins.size(); ++i)
  {
    proteins[i].getSearchParameters().removeMetaValue("Percolator:top_hits");
    proteins[i].setDateTime(legacy.per_file[0].protein_ids[i].getDateTime()); // (the time of the search)
    proteins[i].setIdentifier(legacy.per_file[0].protein_ids[i].getIdentifier());
  }
  TEST_TRUE(proteins == legacy.per_file[0].protein_ids)

  // with a .pin copy: the copy holds report:top_hits hits per spectrum (as without rescoring), Percolator still rescores
  // two; with more reported hits than rescored ones the search keeps the reported ones for the copy. (A search with a
  // .pin copy stores the peak annotations of the hits at once instead of deferring them: compared with such a search.)
  ProSEAlgorithm::MultiFileSearchResult legacy_pin = run(2, 0, true, {spectra_file});
  ABORT_IF(legacy_pin.per_file.size() != 1 || !legacy_pin.per_file[0].percolator.applied)
  for (const int report : {1, 3})
  {
    ProSEAlgorithm::MultiFileSearchResult pin = run(report, 2, true, {spectra_file});
    ABORT_IF(pin.per_file.size() != 1 || !pin.per_file[0].percolator.applied)
    TEST_TRUE(same_psms(pin.per_file[0].peptide_ids, legacy_pin.per_file[0].peptide_ids))
    TEST_TRUE(max_hits(pin.per_file[0].pre_fdr_peptide_ids) <= Size(report))
    ProSEAlgorithm::MultiFileSearchResult plain_pin = run(report, 0, true, {spectra_file});
    ABORT_IF(plain_pin.per_file.size() != 1)
    TEST_TRUE(same_psms(pin.per_file[0].pre_fdr_peptide_ids, plain_pin.per_file[0].pre_fdr_peptide_ids))
  }

  // a run that Percolator skips (too few PSMs) reports report:top_hits hits per spectrum, not rescoring:top_hits
  db = OPENMS_GET_TEST_DATA_PATH("../../../topp/SimpleSearchEngine_1.fasta");
  ProSEAlgorithm::MultiFileSearchResult skipped = run(1, 3, false, {small_spectra_file});
  ABORT_IF(skipped.per_file.size() != 1)
  TEST_FALSE(skipped.per_file[0].percolator.applied)
  TEST_FALSE(skipped.per_file[0].peptide_ids.empty())
  TEST_EQUAL(max_hits(skipped.per_file[0].peptide_ids), 1)
  TEST_EQUAL(record(skipped.per_file[0]), "")

  // a target-only search (decoys 'ignore': Percolator cannot rescore it) reports report:top_hits hits, as without
  // rescoring (review round 1: the hits were cut to rescoring:top_hits before Percolator skipped the run). A wide precursor
  // window gives the spectra more candidates.
  db = database_file;
  ProSEAlgorithm::MultiFileSearchResult target_only = run(4, 2, false, {spectra_file}, "ignore", 1000.0);
  ABORT_IF(target_only.per_file.size() != 1)
  TEST_FALSE(target_only.per_file[0].percolator.applied)
  ProSEAlgorithm::MultiFileSearchResult target_only_legacy = run(4, 0, false, {spectra_file}, "ignore", 1000.0);
  ABORT_IF(target_only_legacy.per_file.size() != 1)
  TEST_TRUE(max_hits(target_only_legacy.per_file[0].peptide_ids) > 2) // (spectra with more hits than rescoring:top_hits)
  TEST_TRUE(same_psms(target_only.per_file[0].peptide_ids, target_only_legacy.per_file[0].peptide_ids))
}
END_SECTION

// mergeFileResults(), the pooled evaluation of the ProSE tool's -out_merged, on the search of TOPP_ProSE_13_merged: the
// settings of ProSE_6_fdr.ini (generated decoys, Percolator rescoring, FDR:PSM 0.05) with FDR:protein 0.05, on the TOPP
// file and a copy of it. The first section runs the search, and the [EXTRA] sections merge copies of its result, but
// for the two on files that share a basename and without decoys, which merge a target-only search of such files.
const std::string merge_spectra_file = OPENMS_GET_TEST_DATA_PATH("../../../topp/THIRDPARTY/DatabaseSuitability_in_spec.mzML");
const std::string merge_database_file = OPENMS_GET_TEST_DATA_PATH("../../../topp/THIRDPARTY/DatabaseSuitability_database.fasta");
const auto configure_merge = [](ProSEAlgorithm& algo, const std::string& decoys)
{
  Param p = algo.getParameters();
  p.setValue("decoys", decoys);
  p.setValue("precursor:mass_tolerance_lower", 20.0);
  p.setValue("precursor:mass_tolerance_upper", 20.0);
  p.setValue("precursor:mass_tolerance_unit", "ppm");
  p.setValue("fragment:mass_tolerance", 10.0);
  p.setValue("fragment:mass_tolerance_unit", "ppm");
  p.setValue("modifications:fixed", std::vector<std::string>{"Carbamidomethyl (C)"});
  p.setValue("modifications:variable", std::vector<std::string>{"Oxidation (M)"});
  p.setValue("FDR:PSM", 0.05);
  p.setValue("FDR:protein", 0.05);
  // the merge tests need decoy PSMs within the 5 % PSM FDR of this small fixture: with the second hits of the spectra
  // in the rescoring as well (rescoring:top_hits 2) none is left; the top hits only, as Percolator gets them by default
  p.setValue("rescoring:top_hits", 1);
  algo.setParameters(p);
  algo.setLogType(ProgressLogger::NONE);
};
// the 'id_merge_index' values of the PSMs (-1: none)
const auto merge_indices = [](const PeptideIdentificationList& peptides)
{
  std::set<int> indices;
  for (const PeptideIdentification& id : peptides)
  {
    indices.insert(id.metaValueExists(Constants::UserParam::ID_MERGE_INDEX)
                     ? static_cast<int>(id.getMetaValue(Constants::UserParam::ID_MERGE_INDEX)) : -1);
  }
  return indices;
};
// the target PSMs (spectrum and sequence), sorted: what the protein FDR's finalization keeps, as it removes the decoy hits
const auto target_psms = [](const PeptideIdentificationList& peptides)
{
  std::vector<std::string> psms;
  for (const PeptideIdentification& id : peptides)
  {
    for (const PeptideHit& hit : id.getHits())
    {
      if (!hit.isDecoy()) { psms.push_back(id.getSpectrumReference() + " " + hit.getSequence().toString()); }
    }
  }
  std::sort(psms.begin(), psms.end());
  return psms;
};
// The 'peptide q-value' of the PSMs per peptide (unmodified sequence) in @p q_of_peptide; false if a first hit with a
// Percolator PEP has none, another hit has one, two PSMs of a peptide have different ones, or none has one
const auto peptide_q_values = [](const PeptideIdentificationList& peptides, std::map<std::string, double>& q_of_peptide)
{
  q_of_peptide.clear();
  for (const PeptideIdentification& id : peptides)
  {
    const std::vector<PeptideHit>& hits = id.getHits();
    for (Size h = 0; h < hits.size(); ++h)
    {
      const bool has = hits[h].metaValueExists(Constants::UserParam::PEPTIDE_Q_VALUE);
      if (h > 0 ? has : has != hits[h].metaValueExists("percolator_pep")) { return false; }
      if (!has) { continue; }
      const double q = static_cast<double>(hits[h].getMetaValue(Constants::UserParam::PEPTIDE_Q_VALUE));
      const auto [it, inserted] = q_of_peptide.emplace(hits[h].getSequence().toUnmodifiedString(), q);
      if (!inserted && it->second != q) { return false; }
    }
  }
  return !q_of_peptide.empty();
};
// Whether the PSMs carry the 'peptide q-value' of their own run as @p own (peptide_q_values() of the run's PSMs before),
// for every peptide they have
const auto own_peptide_q_values = [&peptide_q_values](const PeptideIdentificationList& peptides, const std::map<std::string, double>& own)
{
  std::map<std::string, double> values;
  if (!peptide_q_values(peptides, values)) { return false; }
  return std::all_of(values.begin(), values.end(), [&own](const std::pair<const std::string, double>& v)
    { const auto it = own.find(v.first); return it != own.end() && it->second == v.second; });
};
// Whether the 'peptide q-value' of each PSM is that of annotatePeptideQValues() on the PSMs (of a run, all of them)
const auto run_peptide_q_values = [](const PeptideIdentificationList& peptides)
{
  PeptideIdentificationList recomputed = peptides;
  if (!ProSEAlgorithm::annotatePeptideQValues(recomputed)) { return false; }
  Size with = 0;
  for (Size i = 0; i < peptides.size(); ++i)
  {
    if (peptides[i].getHits().empty()) { continue; }
    const PeptideHit& hit = peptides[i].getHits()[0];
    if (!hit.metaValueExists(Constants::UserParam::PEPTIDE_Q_VALUE)) { return false; }
    if (static_cast<double>(hit.getMetaValue(Constants::UserParam::PEPTIDE_Q_VALUE))
        != static_cast<double>(recomputed[i].getHits()[0].getMetaValue(Constants::UserParam::PEPTIDE_Q_VALUE))) { return false; }
    ++with;
  }
  return with > 0;
};
StringList merge_files;
ProSEAlgorithm::MultiFileSearchResult merge_search;

START_SECTION((MergedResult mergeFileResults(MultiFileSearchResult& result, const StringList& in_spectra_files, bool remove_decoys = true) const))
{
  std::string copy_file;
  NEW_TMP_FILE_EXT(copy_file, ".mzML")
  File::remove(copy_file); // left over if an earlier run failed; File::copy() does not overwrite
  TEST_TRUE(File::copy(merge_spectra_file, copy_file))
  merge_files = {merge_spectra_file, copy_file};
  ProSEAlgorithm algo;
  configure_merge(algo, "generate");
  merge_search = algo.searchWithModificationAnalysis(merge_files, merge_database_file);
  ABORT_IF(merge_search.per_file.size() != 2)
  // each file's own 'peptide q-value' (annotatePeptideQValues() on its PSMs), per peptide
  std::vector<std::map<std::string, double>> own_q(merge_search.per_file.size());
  for (Size i = 0; i < merge_search.per_file.size(); ++i)
  {
    const ProSEAlgorithm::SearchResult& file = merge_search.per_file[i];
    TEST_TRUE(file.exit_code == ProSEAlgorithm::ExitCodes::EXECUTION_OK)
    TEST_TRUE(file.percolator.applied)
    TEST_TRUE(peptide_q_values(file.peptide_ids, own_q[i]))
  }
  ABORT_IF(merge_search.aggregate.protein_ids.size() != 1) // the search pooled the files
  // the pooled run has decoy proteins and decoy PSMs, which the protein FDR's finalization removes
  const auto& pooled_proteins = merge_search.aggregate.protein_ids[0].getHits();
  TEST_TRUE(std::any_of(pooled_proteins.begin(), pooled_proteins.end(),
                        [](const ProteinHit& hit) { return hit.getAccession().starts_with("DECOY_"); }))
  TEST_TRUE(target_psms(merge_search.aggregate.peptide_ids).size() < merge_search.aggregate.peptide_ids.size())

  ProSEAlgorithm::MultiFileSearchResult result = merge_search;
  ProSEAlgorithm::MergedResult merged = algo.mergeFileResults(result, merge_files);

  // the PSMs of both files, but for the decoy PSMs
  const Size psms_0 = target_psms(merge_search.per_file[0].peptide_ids).size();
  const Size psms_1 = target_psms(merge_search.per_file[1].peptide_ids).size();
  TEST_TRUE(psms_0 > 0 && psms_1 > 0)
  TEST_EQUAL(merged.peptide_ids.size(), psms_0 + psms_1)
  TEST_TRUE(merge_indices(merged.peptide_ids) == (std::set<int>{0, 1}))
  TEST_EQUAL(merged.protein_ids.size(), 1)
  TEST_TRUE(merged.protein_fdr_applied)
  ABORT_IF(merged.protein_ids.size() != 1)
  StringList run_paths;
  merged.protein_ids[0].getPrimaryMSRunPath(run_paths);
  TEST_TRUE(run_paths == merge_files)

  // no decoys left, and every peptide evidence references a protein of the run
  std::set<std::string> accessions;
  for (const ProteinHit& hit : merged.protein_ids[0].getHits()) { accessions.insert(hit.getAccession()); }
  TEST_FALSE(accessions.empty())
  Size other_runs = 0, decoy_hits = 0, evidences = 0, dangling = 0;
  for (const PeptideIdentification& id : merged.peptide_ids)
  {
    other_runs += id.getIdentifier() != merged.protein_ids[0].getIdentifier();
    for (const PeptideHit& hit : id.getHits())
    {
      decoy_hits += hit.isDecoy();
      for (const PeptideEvidence& evidence : hit.getPeptideEvidences())
      {
        ++evidences;
        dangling += !accessions.contains(evidence.getProteinAccession());
      }
    }
  }
  TEST_EQUAL(other_runs, 0)
  TEST_EQUAL(decoy_hits, 0)
  TEST_TRUE(evidences > 0)
  TEST_EQUAL(dangling, 0)
  TEST_FALSE(std::any_of(accessions.begin(), accessions.end(), [](const std::string& acc) { return acc.starts_with("DECOY_"); }))

  // the identifications were moved out of the pooled aggregate
  TEST_TRUE(result.aggregate.protein_ids.empty())
  TEST_TRUE(result.aggregate.peptide_ids.empty())

  // Peptide-level q-values across the files: those of annotatePeptideQValues() on the pooled PSMs before the protein
  // FDR, decoys included (the search's pooled aggregate), on every PSM. Back in the files, each PSM has its own run's.
  PeptideIdentificationList pooled = merge_search.aggregate.peptide_ids;
  Size target_peptides_1pct = 0;
  TEST_TRUE(ProSEAlgorithm::annotatePeptideQValues(pooled, &target_peptides_1pct))
  TEST_TRUE(target_peptides_1pct > 0)
  std::map<std::string, double> pooled_q; // per file, spectrum and sequence
  const auto psm_key = [](const PeptideIdentification& id)
  {
    return id.getMetaValue(Constants::UserParam::ID_MERGE_INDEX).toString() + " " + id.getSpectrumReference() + " "
           + id.getHits()[0].getSequence().toString();
  };
  for (const PeptideIdentification& id : pooled)
  {
    if (!id.getHits().empty()) { pooled_q[psm_key(id)] = static_cast<double>(id.getHits()[0].getMetaValue(Constants::UserParam::PEPTIDE_Q_VALUE)); }
  }
  Size compared = 0, with_hits = 0;
  for (const PeptideIdentification& id : merged.peptide_ids)
  {
    if (id.getHits().empty()) { continue; }
    ++with_hits;
    const PeptideHit& hit = id.getHits()[0];
    TEST_TRUE(hit.metaValueExists(Constants::UserParam::PEPTIDE_Q_VALUE))
    const auto it = pooled_q.find(psm_key(id));
    TEST_TRUE(it != pooled_q.end())
    if (it == pooled_q.end() || !hit.metaValueExists(Constants::UserParam::PEPTIDE_Q_VALUE)) { continue; }
    TEST_REAL_SIMILAR(static_cast<double>(hit.getMetaValue(Constants::UserParam::PEPTIDE_Q_VALUE)), it->second)
    ++compared;
  }
  TEST_TRUE(with_hits > 0)
  TEST_EQUAL(compared, with_hits)
  // the files' own values, kept for the split
  ABORT_IF(merged.file_peptide_q_values.size() != 2)
  for (Size i = 0; i < 2; ++i)
  {
    const std::map<std::string, double> kept(merged.file_peptide_q_values[i].begin(), merged.file_peptide_q_values[i].end());
    TEST_TRUE(kept == own_q[i])
  }
  ProSEAlgorithm::splitMergedPsms(merged, result);
  for (Size i = 0; i < result.per_file.size(); ++i) { TEST_TRUE(own_peptide_q_values(result.per_file[i].peptide_ids, own_q[i])) }
}
END_SECTION

// the target-only search of the next section, merged again in the section without decoys
StringList merge_same_name_files;
ProSEAlgorithm::MultiFileSearchResult merge_target_only_search;

START_SECTION(([EXTRA] mergeFileResults keeps files apart that share a basename))
{
  // Copies of the same name in two directories, searched target-only (decoys 'ignore'), which needs no Percolator run.
  // The search pools them, and without its pooled aggregate the merge pools the runs of the files itself: either way
  // the PSMs keep apart by file.
  TempDir dir_a, dir_b;
  merge_same_name_files = {dir_a.getPath() + "/ProSE_merge.mzML", dir_b.getPath() + "/ProSE_merge.mzML"};
  for (const std::string& file : merge_same_name_files) { TEST_TRUE(File::copy(merge_spectra_file, file)) }
  ProSEAlgorithm algo;
  configure_merge(algo, "ignore");
  merge_target_only_search = algo.searchWithModificationAnalysis(merge_same_name_files, merge_database_file);
  ABORT_IF(merge_target_only_search.per_file.size() != 2 || merge_target_only_search.aggregate.protein_ids.empty())

  ProSEAlgorithm::MultiFileSearchResult pooled = merge_target_only_search;
  ProSEAlgorithm::MergedResult merged = algo.mergeFileResults(pooled, merge_same_name_files);
  TEST_TRUE(merge_indices(merged.peptide_ids) == (std::set<int>{0, 1}))

  ProSEAlgorithm::MultiFileSearchResult unpooled = merge_target_only_search;
  unpooled.aggregate.protein_ids.clear();
  unpooled.aggregate.peptide_ids.clear();
  merged = algo.mergeFileResults(unpooled, merge_same_name_files);
  TEST_TRUE(merge_indices(merged.peptide_ids) == (std::set<int>{0, 1}))
}
END_SECTION

START_SECTION(([EXTRA] PSM q-values are (decoys + 1) / targets whether Percolator scored the PSMs or not, and a file without a PSM at FDR:PSM is named))
{
  TEST_STRING_EQUAL(ProSEAlgorithm().getParameters().getValue("rescoring:use_pi0").toString(), "false")
  TEST_STRING_EQUAL(ProSEAlgorithm::PercolatorTraining().use_pi0, "false")
  TEST_TRUE(ProSEAlgorithm::PercolatorTraining().train_use_pi0)
  TEST_STRING_EQUAL(ProSEAlgorithm().getParameters().getValue("rescoring:train_use_pi0").toString(), "true")

  // 60 spectra: fewer than 100 PSMs, so Percolator does not rescore this file when it is searched alone
  PeakMap all, some;
  FileHandler().loadExperiment(merge_spectra_file, all, {FileTypes::MZML});
  for (const MSSpectrum& spectrum : all)
  {
    if (spectrum.getMSLevel() == 2 && some.size() < 60) { some.addSpectrum(spectrum); }
  }
  std::string small_file;
  NEW_TMP_FILE_EXT(small_file, ".mzML")
  FileHandler().storeExperiment(small_file, some, {FileTypes::MZML});

  const auto search = [&](const StringList& files, double psm_fdr, std::string& warnings, const std::string& name = "", const std::string& value = "")
  {
    ProSEAlgorithm algo;
    configure_merge(algo, "generate");
    Param p = algo.getParameters();
    p.setValue("FDR:PSM", psm_fdr);
    if (!name.empty()) { p.setValue(name, value); }
    algo.setParameters(p);
    std::ostringstream captured;
    OPENMS_LOG_WARN.insert(captured);
    ProSEAlgorithm::MultiFileSearchResult result = algo.searchWithModificationAnalysis(files, merge_database_file);
    OPENMS_LOG_WARN.remove(captured);
    warnings = captured.str();
    return result;
  };
  const auto occurrences = [](const std::string& text, const std::string& what)
  {
    Size n = 0;
    for (Size pos = text.find(what); pos != std::string::npos; pos = text.find(what, pos + 1)) { ++n; }
    return n;
  };

  // FDR:PSM 1: q-values of all PSMs. Alone, the large file is rescored, the small one is not; next to the large one it
  // gets the scores of the large one's model.
  for (const StringList& files : {StringList{merge_spectra_file}, StringList{small_file}, StringList{merge_spectra_file, small_file}})
  {
    std::string warnings;
    const ProSEAlgorithm::MultiFileSearchResult result = search(files, 1.0, warnings);
    ABORT_IF(result.per_file.size() != files.size())
    TEST_EQUAL(occurrences(warnings, "passes FDR:PSM"), 0)
    for (Size f = 0; f < files.size(); ++f)
    {
      const ProSEAlgorithm::SearchResult& file = result.per_file[f];
      TEST_EQUAL(file.percolator.applied, files[f] != small_file || files.size() > 1)
      const std::string score = file.percolator.applied ? "MS:1001492" : "ln(hyperscore)_score";
      std::vector<std::pair<double, bool>> psms;
      std::vector<double> q_values;
      for (const PeptideIdentification& id : file.peptide_ids)
      {
        if (id.getHits().empty()) { continue; }
        const PeptideHit& hit = id.getHits()[0];
        ABORT_IF(!hit.metaValueExists(score))
        psms.emplace_back(static_cast<double>(hit.getMetaValue(score)), hit.isDecoy());
        q_values.push_back(hit.getScore());
      }
      ABORT_IF(psms.empty())
      const std::vector<double> expected = plusOneQValues(psms);
      Size different = 0;
      for (Size i = 0; i < psms.size(); ++i) { different += std::fabs(q_values[i] - expected[i]) > 1e-9; }
      TEST_EQUAL(different, 0)
      TEST_REAL_SIMILAR(file.stats.lowest_psm_q_value, *std::min_element(expected.begin(), expected.end()))
    }
  }

  // A threshold that no file can reach: no PSM, and one warning per file that names it, on every path
  for (const StringList& files : {StringList{merge_spectra_file}, StringList{small_file}, StringList{merge_spectra_file, small_file}})
  {
    std::string warnings;
    const ProSEAlgorithm::MultiFileSearchResult result = search(files, 1e-6, warnings);
    ABORT_IF(result.per_file.size() != files.size())
    for (Size f = 0; f < files.size(); ++f)
    {
      TEST_TRUE(result.per_file[f].stats.lowest_psm_q_value > 1e-6)
      TEST_EQUAL(result.per_file[f].stats.target_psms, 0)
      TEST_EQUAL(occurrences(warnings, "No PSM of " + File::basename(files[f]) + " passes FDR:PSM"), 1)
    }
    TEST_EQUAL(occurrences(warnings, "passes FDR:PSM"), files.size())
    TEST_EQUAL(occurrences(warnings, "These are too few for this threshold"), files.size())
  }

  // The cause named by the warning: too few target PSMs for the threshold, or decoys among the best PSMs
  {
    ProSEAlgorithm_test algo;
    Param p = algo.getParameters();
    p.setValue("FDR:PSM", 0.01);
    algo.setParameters(p);
    const auto warning = [&algo](Size targets, double lowest, bool charge_groups = false)
    {
      ProSEAlgorithm::RunStatistics stats;
      stats.fdr_applied = true;
      stats.psm_fdr_targets = targets;
      stats.psm_fdr_charge_groups = charge_groups;
      stats.lowest_psm_q_value = lowest;
      std::ostringstream captured;
      OPENMS_LOG_WARN.insert(captured);
      algo.warnIfNoPsmPasses_(stats);
      OPENMS_LOG_WARN.remove(captured);
      return captured.str();
    };
    TEST_EQUAL(occurrences(warning(50, 0.02), "(50 target PSMs). These are too few for this threshold"), 1)
    TEST_EQUAL(occurrences(warning(270, 0.942), "(270 target PSMs). Too many decoys rank among the best PSMs."), 1)
    TEST_EQUAL(occurrences(warning(120, 1.0 / 60.0, true), "or each charge group (FDR:PSM_groups) has too few target PSMs."), 1)
    TEST_TRUE(warning(270, 0.005).empty())
    // with pi0 in the q-values, and with those of RESET, neither cause has to hold
    for (const auto& [name, value] : {std::pair<std::string, std::string>{"rescoring:use_pi0", "true"}, {"rescore_method", "reset"}})
    {
      Param other = p;
      other.setValue(name, value);
      algo.setParameters(other);
      const std::string without_cause = warning(50, 0.02);
      TEST_EQUAL(occurrences(without_cause, "(50 target PSMs)."), 1)
      TEST_EQUAL(occurrences(without_cause, "too few") + occurrences(without_cause, "Too many"), 0)
    }
  }

  // pooled PSM FDR: the threshold does not apply to each file, so no file is named
  {
    std::string warnings;
    const ProSEAlgorithm::MultiFileSearchResult result =
      search(StringList{merge_spectra_file, small_file}, 1e-6, warnings, "FDR:PSM_scope", "pooled");
    TEST_TRUE(result.pooled_psm_fdr)
    TEST_EQUAL(occurrences(warnings, "passes FDR:PSM"), 0)
  }

  // rescoring:use_pi0 'true' and the default have the same scores (both train with pi0); its q-values are lower
  {
    std::string warnings;
    const ProSEAlgorithm::MultiFileSearchResult without = search(StringList{merge_spectra_file}, 1.0, warnings);
    const ProSEAlgorithm::MultiFileSearchResult with_pi0 = search(StringList{merge_spectra_file}, 1.0, warnings, "rescoring:use_pi0", "true");
    ABORT_IF(without.per_file.size() != 1 || with_pi0.per_file.size() != 1)
    const PeptideIdentificationList& a = without.per_file[0].peptide_ids;
    const PeptideIdentificationList& b = with_pi0.per_file[0].peptide_ids;
    ABORT_IF(a.size() != b.size())
    Size compared = 0, different = 0;
    for (Size i = 0; i < a.size(); ++i)
    {
      if (a[i].getHits().empty() || b[i].getHits().empty()) { continue; }
      ++compared;
      different += static_cast<double>(a[i].getHits()[0].getMetaValue("MS:1001492")) != static_cast<double>(b[i].getHits()[0].getMetaValue("MS:1001492"));
    }
    TEST_TRUE(compared > 0)
    TEST_EQUAL(different, 0)
    TEST_TRUE(with_pi0.per_file[0].stats.lowest_psm_q_value < without.per_file[0].stats.lowest_psm_q_value)
  }

  // search() of one file names it as well, with the whole database and in chunks; a later search in memory has no file
  for (const int chunk_size : {0, 20}) // (the database has 98 proteins)
  {
    ProSEAlgorithm algo;
    configure_merge(algo, "generate");
    Param p = algo.getParameters();
    p.setValue("FDR:PSM", 1e-6);
    p.setValue("database:chunk_size", chunk_size);
    algo.setParameters(p);
    std::vector<ProteinIdentification> proteins;
    PeptideIdentificationList peptides;
    std::ostringstream captured;
    OPENMS_LOG_WARN.insert(captured);
    const ProSEAlgorithm::ExitCodes of_file = algo.search(small_file, merge_database_file, proteins, peptides);
    const std::string file_warnings = captured.str();
    captured.str("");
    std::vector<FASTAFile::FASTAEntry> database;
    FASTAFile().load(merge_database_file, database);
    PeakMap spectra = some;
    const ProSEAlgorithm::ExitCodes in_memory = algo.search(spectra, database, proteins, peptides);
    OPENMS_LOG_WARN.remove(captured);
    TEST_TRUE(of_file == ProSEAlgorithm::ExitCodes::EXECUTION_OK)
    TEST_TRUE(in_memory == ProSEAlgorithm::ExitCodes::EXECUTION_OK)
    TEST_EQUAL(occurrences(file_warnings, "No PSM of " + File::basename(small_file) + " passes FDR:PSM"), 1)
    TEST_EQUAL(occurrences(file_warnings, "passes FDR:PSM"), 1)
    TEST_EQUAL(occurrences(captured.str(), "No PSM passes FDR:PSM"), 1)
  }
}
END_SECTION

START_SECTION(([EXTRA] a file too small for its own Percolator model gets the scores of a model of the other files, and mergeFileResults ranks the proteins by PEP))
{
  // The second input has 60 spectra: fewer than 100 PSMs, too few for a Percolator model of its own. The first input is
  // rescored on its own, exactly as when it is searched alone; the second gets the scores of a model trained on the
  // first one's PSMs, on that model's scale, with its PEPs, and q-values of its own (target-decoy competition of its
  // PSMs on that score); the merge ranks the proteins by PEP.
  PeakMap all, some;
  FileHandler().loadExperiment(merge_spectra_file, all, {FileTypes::MZML});
  for (const MSSpectrum& spectrum : all)
  {
    if (spectrum.getMSLevel() == 2 && some.size() < 60) { some.addSpectrum(spectrum); }
  }
  std::string small_file;
  NEW_TMP_FILE_EXT(small_file, ".mzML")
  FileHandler().storeExperiment(small_file, some, {FileTypes::MZML});
  const StringList files = {merge_spectra_file, small_file};
  // the PSMs as (spectrum, sequence, score)
  const auto psms = [](const PeptideIdentificationList& ids)
  {
    std::vector<std::tuple<std::string, std::string, double>> out;
    for (const PeptideIdentification& id : ids)
    {
      for (const PeptideHit& hit : id.getHits()) { out.emplace_back(id.getSpectrumReference(), hit.getSequence().toString(), hit.getScore()); }
    }
    return out;
  };
  for (const double psm_fdr : {0.05, 0.0})
  {
    ProSEAlgorithm algo;
    configure_merge(algo, "generate");
    Param p = algo.getParameters();
    p.setValue("FDR:PSM", psm_fdr);
    algo.setParameters(p);
    ProSEAlgorithm::MultiFileSearchResult result = algo.searchWithModificationAnalysis(files, merge_database_file);
    ABORT_IF(result.per_file.size() != 2)
    ProSEAlgorithm::MultiFileSearchResult large_alone = algo.searchWithModificationAnalysis(StringList{merge_spectra_file}, merge_database_file);
    ABORT_IF(large_alone.per_file.size() != 1)
    // the large file: as alone
    TEST_TRUE(result.per_file[0].percolator.applied)
    TEST_EQUAL(result.per_file[0].percolator.warning, "")
    TEST_TRUE(psms(result.per_file[0].peptide_ids) == psms(large_alone.per_file[0].peptide_ids))
    std::map<std::string, double> large_q;
    TEST_TRUE(peptide_q_values(result.per_file[0].peptide_ids, large_q))
    if (psm_fdr == 0.0) { TEST_TRUE(run_peptide_q_values(result.per_file[0].peptide_ids)) } // all its PSMs
    // the small file: the transferred model, and a note in its outcome (the run view's rescoring_warning)
    const ProSEAlgorithm::SearchResult& small = result.per_file[1];
    TEST_TRUE(small.percolator.applied)
    TEST_TRUE(small.percolator.warning.starts_with("Percolator could not rescore this input on its own (Only "))
    TEST_TRUE(small.percolator.warning.find("model trained on the PSMs of the 1 input(s)") != std::string::npos)
    TEST_STRING_EQUAL(small.protein_ids[0].getSearchEngine(), "Percolator")
    const PeptideIdentificationList& small_psms = small.peptide_ids;
    if (psm_fdr == 0.0) { TEST_FALSE(small_psms.empty()) }
    // the small file's PSMs: Percolator's score and PEP, and q-values of their own competition on that score
    Size without_pep = 0;
    PeptideIdentificationList by_svm;
    for (const PeptideIdentification& id : small_psms)
    {
      if (id.getHits().empty()) { continue; }
      without_pep += !id.getHits()[0].metaValueExists("MS:1001493") || !id.getHits()[0].metaValueExists("MS:1001492");
      TEST_STRING_EQUAL(id.getScoreType(), "q-value")
      TEST_REAL_SIMILAR(double(id.getHits()[0].getMetaValue("MS:1001491")), id.getHits()[0].getScore())
      PeptideIdentification copy = id;
      copy.getHits()[0].setScore(double(id.getHits()[0].getMetaValue("MS:1001492")));
      copy.setScoreType("svm");
      copy.setHigherScoreBetter(true);
      by_svm.push_back(copy);
    }
    TEST_EQUAL(without_pep, 0)
    // no Percolator peptide level of its own run (the transferred model scores none), but its own 'peptide q-value', on
    // the PEPs of that model, as a file rescored on its own
    const auto percolator_peptide_level = [](const PeptideIdentification& id)
    {
      return std::any_of(id.getHits().begin(), id.getHits().end(), [](const PeptideHit& hit)
        { return hit.metaValueExists("percolator_peptide_q_value"); });
    };
    TEST_TRUE(std::none_of(small_psms.begin(), small_psms.end(), percolator_peptide_level))
    const bool small_has_hits = std::any_of(small_psms.begin(), small_psms.end(),
                                            [](const PeptideIdentification& id) { return !id.getHits().empty(); });
    std::map<std::string, double> small_q;
    TEST_EQUAL(peptide_q_values(small_psms, small_q), small_has_hits)
    if (psm_fdr == 0.0) // all PSMs of the file: its own target-decoy q-values, (D + 1) / T as Percolator's
    {
      TEST_TRUE(run_peptide_q_values(small_psms))
      ProSEAlgorithm_test::tdcQValues_(by_svm);
      Size other_q = 0;
      for (Size i = 0, k = 0; i < small_psms.size(); ++i)
      {
        if (small_psms[i].getHits().empty()) { continue; }
        other_q += std::fabs(small_psms[i].getHits()[0].getScore() - by_svm[k].getHits()[0].getScore()) > 1e-12;
        ++k;
      }
      TEST_EQUAL(other_q, 0)
    }

    ProSEAlgorithm::MergedResult merged = algo.mergeFileResults(result, files);
    TEST_TRUE(merged.protein_fdr_applied)
    ABORT_IF(merged.protein_ids.size() != 1)
    TEST_STRING_EQUAL(merged.protein_ids[0].getSearchEngine(), "Percolator")
    TEST_FALSE(merged.protein_ids[0].getHits().empty())
    for (const ProteinHit& hit : merged.protein_ids[0].getHits())
    {
      TEST_TRUE(hit.metaValueExists("Posterior Probability_score")) // the inference ranked the proteins by PEP
    }
    // both files were rescored, so the pooled PSMs, those of the small file too, have peptide-level q-values across both
    Size without_peptide_q = 0;
    for (const PeptideIdentification& id : merged.peptide_ids)
    {
      without_peptide_q += !id.getHits().empty() && !id.getHits()[0].metaValueExists(Constants::UserParam::PEPTIDE_Q_VALUE);
    }
    TEST_EQUAL(without_peptide_q, 0)
    std::string out_file;
    NEW_TMP_FILE_EXT(out_file, ".idXML")
    FileHandler().storeIdentifications(out_file, merged.protein_ids, merged.peptide_ids, {FileTypes::IDXML});

    // Had the file not been rescored (as when the PSMs of all files are too few for a model): the merge scores the
    // proteins of all files by ProSE's score, on its copies of the PSMs only: the PSMs keep their own scores (with
    // FDR:PSM 0 Percolator's q-values and ProSE's score).
    ProSEAlgorithm alone;
    configure_merge(alone, "generate");
    alone.setParameters(p);
    ProSEAlgorithm::MultiFileSearchResult small_alone = alone.searchWithModificationAnalysis(StringList{small_file}, merge_database_file);
    ABORT_IF(small_alone.per_file.size() != 1)
    TEST_FALSE(small_alone.per_file[0].percolator.applied)
    ProSEAlgorithm::MultiFileSearchResult mixed = algo.searchWithModificationAnalysis(StringList{merge_spectra_file}, merge_database_file);
    mixed.per_file.push_back(small_alone.per_file[0]);
    merged = algo.mergeFileResults(mixed, files);
    TEST_TRUE(merged.protein_fdr_applied)
    ABORT_IF(merged.protein_ids.size() != 1)
    TEST_STRING_EQUAL(merged.protein_ids[0].getSearchEngine(), "ProSE")
    for (const ProteinHit& hit : merged.protein_ids[0].getHits())
    {
      TEST_TRUE(hit.metaValueExists("ln(hyperscore)_score"))
    }
    // the PSMs of each file with the score type of its PSMs before the merge
    std::map<int, std::set<std::string>> score_types;
    for (const PeptideIdentification& id : merged.peptide_ids)
    {
      score_types[static_cast<int>(id.getMetaValue(Constants::UserParam::ID_MERGE_INDEX))].insert(id.getScoreType());
    }
    // one main score type in the pooled run: q-values, Percolator's for the rescored file, target-decoy q-values of
    // ProSE's score for the other (with FDR:PSM 0 too, unfiltered; its 21 PSMs pass 5 % without a decoy, 1/21)
    TEST_TRUE(score_types[0] == std::set<std::string>{"q-value"}) // rescored
    TEST_TRUE(score_types[1] == std::set<std::string>{"q-value"}) // not rescored
    // no peptide-level q-values across the files, which only the rescored file's PSMs could take part in (its own
    // values are no FDR of the pooled peptides)
    Size with_peptide_q = 0;
    for (const PeptideIdentification& id : merged.peptide_ids)
    {
      for (const PeptideHit& hit : id.getHits()) { with_peptide_q += hit.metaValueExists(Constants::UserParam::PEPTIDE_Q_VALUE); }
    }
    TEST_EQUAL(with_peptide_q, 0)
  }
}
END_SECTION

START_SECTION(([EXTRA] bestRescoredHitFirst_: of hits tied under the new score, the one Percolator scored best))
{
  MetaInfoRegistry& registry = MetaInfoInterface::metaRegistry();
  const UInt svm = registry.registerName("MS:1001492"), q = registry.registerName("MS:1001491"), pep = registry.registerName("MS:1001493");
  // a hit with new score (q-value) @p score; with @p with_values, Percolator's SVM score, q-value and PEP
  const auto hit = [&](const std::string& sequence, double score, bool with_values, double svm_score, double q_value, double pep_value)
  {
    PeptideHit h(score, 0, 2, AASequence::fromString(sequence));
    if (with_values)
    {
      h.setMetaValue(svm, svm_score);
      h.setMetaValue(q, q_value);
      h.setMetaValue(pep, pep_value);
    }
    return h;
  };
  const auto first = [&](std::vector<PeptideHit> hits)
  {
    PeptideIdentification id;
    id.setScoreType("q-value");
    id.setHigherScoreBetter(false);
    id.setHits(hits);
    ProSEAlgorithm_test::bestRescoredHitFirst_(id, svm, q, pep);
    return id.getHits()[0].getSequence().toString();
  };
  // the loser of target-decoy competition (not scored: -100, 1, 1) first, tied with its winner at q-value 1: the winner
  TEST_STRING_EQUAL(first({hit("LSSERK", 1.0, true, -100.0, 1.0, 1.0), hit("WINNERK", 1.0, true, -2.0, 1.0, 0.99)}), "WINNERK")
  // ... also when the winner's SVM score is below the placeholder's
  TEST_STRING_EQUAL(first({hit("LSSERK", 1.0, true, -100.0, 1.0, 1.0), hit("WINNERK", 1.0, true, -150.0, 1.0, 1.0)}), "WINNERK")
  // a hit without Percolator values (best_hit_only wrote them to the best hit only): the one with them
  TEST_STRING_EQUAL(first({hit("ATHERK", 1.0, false, 0.0, 0.0, 0.0), hit("VESTK", 1.0, true, -3.0, 1.0, 1.0)}), "VESTK")
  // two scored hits tied: the higher SVM score
  TEST_STRING_EQUAL(first({hit("LAWK", 0.5, true, -1.0, 0.5, 0.9), hit("HIGHK", 0.5, true, 1.0, 0.5, 0.8)}), "HIGHK")
  // not tied: the best new score, whatever the rest
  TEST_STRING_EQUAL(first({hit("LSSERK", 1.0, true, -100.0, 1.0, 1.0), hit("MTTERK", 0.01, false, 0.0, 0.0, 0.0)}), "MTTERK")
  // nothing to break: the order of the sort (stable)
  TEST_STRING_EQUAL(first({hit("FIRSTK", 1.0, false, 0.0, 0.0, 0.0), hit("SECNDK", 1.0, false, 0.0, 0.0, 0.0)}), "FIRSTK")
}
END_SECTION

START_SECTION(([EXTRA] a file rescored with the other files gets the tolerance estimates and modification analysis of its new PSMs))
{
  // A small file that Percolator cannot rescore on its own gets new PSMs from the rescoring with the other file
  // (rescoreFilesTogether_()): its tolerance estimates and, in an open search, its modification analysis are those of
  // these PSMs, not of the ones they replaced. The search's own values are replaced by markers here and the rescoring
  // is repeated, so that a value left over shows.
  PeakMap all, some;
  FileHandler().loadExperiment(merge_spectra_file, all, {FileTypes::MZML});
  for (const MSSpectrum& spectrum : all)
  {
    if (spectrum.getMSLevel() == 2 && some.size() < 60) { some.addSpectrum(spectrum); }
  }
  std::string small_file;
  NEW_TMP_FILE_EXT(small_file, ".mzML")
  FileHandler().storeExperiment(small_file, some, {FileTypes::MZML});
  const StringList files = {merge_spectra_file, small_file};
  // the tolerance estimates of a file are those of its final PSMs
  const auto check_tolerances = [](const ProSEAlgorithm_test& algo, const ProSEAlgorithm::SearchResult& file)
  {
    ProSEAlgorithm::RunStatistics fresh;
    algo.refreshToleranceEstimates_(fresh, file.peptide_ids);
    TEST_EQUAL(file.stats.prec_tol_valid, fresh.prec_tol_valid)
    TEST_REAL_SIMILAR(file.stats.prec_err_median, fresh.prec_err_median)
    TEST_REAL_SIMILAR(file.stats.prec_err_mad, fresh.prec_err_mad)
    TEST_EQUAL(file.stats.frag_tol_valid, fresh.frag_tol_valid)
    TEST_REAL_SIMILAR(file.stats.frag_err_median, fresh.frag_err_median)
    TEST_REAL_SIMILAR(file.stats.frag_err_mad, fresh.frag_err_mad)
  };
  // (open search) the modification analysis of a file is that of its final PSMs, with the tolerance of the file
  const auto check_analysis = [](const ProSEAlgorithm::SearchResult& file, double tolerance)
  {
    PeptideIdentificationList copy = file.peptide_ids;
    const OpenSearchModificationAnalysis::OpenSearchAnalysisResult analysis =
      OpenSearchModificationAnalysis().analyzeModificationsWithStatistics(copy, tolerance, false);
    const auto& have = file.modification_analysis.delta_mass_stats;
    const auto& want = analysis.delta_mass_stats;
    TEST_EQUAL(have.total_psms, want.total_psms)
    TEST_EQUAL(have.entries.size(), want.entries.size())
    for (Size k = 0; k < std::min(have.entries.size(), want.entries.size()); ++k)
    {
      TEST_EQUAL(have.entries[k].count, want.entries[k].count)
      TEST_STRING_EQUAL(have.entries[k].mapped_modification, want.entries[k].mapped_modification)
    }
  };
  for (const bool open_search : {false, true})
  {
    ProSEAlgorithm_test algo;
    configure_merge(algo, "generate");
    if (open_search)
    {
      Param p = algo.getParameters();
      p.setValue("precursor:mass_tolerance_lower", 500.0);
      p.setValue("precursor:mass_tolerance_upper", 500.0);
      p.setValue("precursor:mass_tolerance_unit", "Da");
      p.setValue("modifications:variable", std::vector<std::string>{});
      algo.setParameters(p);
    }
    algo.setKeepPreFdrPsms(true); // (for the repeated rescoring)
    ProSEAlgorithm::MultiFileSearchResult result = algo.searchWithModificationAnalysis(files, merge_database_file);
    ABORT_IF(result.per_file.size() != 2)
    ProSEAlgorithm::SearchResult& small = result.per_file[1];
    TEST_TRUE(small.percolator.warning.starts_with("Percolator could not rescore this input on its own"))
    TEST_EQUAL(small.is_open_search, open_search)
    ABORT_IF(small.peptide_ids.empty())
    const double tolerance = algo.last_mod_match_tolerance_used_; // (of the last file, the small one)
    // as the search left it (with the tolerance and output file it recorded for the file)
    check_tolerances(algo, small);
    if (open_search) { check_analysis(small, tolerance); }
    // the markers, and the rescoring again
    small.percolator = ProSEAlgorithm::PercolatorRescoring();
    small.percolator.skipped_reason = "test";
    small.stats.prec_tol_valid = small.stats.frag_tol_valid = true;
    small.stats.prec_err_median = small.stats.frag_err_median = 123.0;
    small.modification_analysis.delta_mass_stats.total_psms = 99999;
    algo.pool_files_ = files.size();
    algo.rescoreFilesTogether_(result, files, {{0.0, std::string()}, {tolerance, std::string()}});
    TEST_TRUE(small.percolator.applied)
    check_tolerances(algo, small);
    if (open_search) { check_analysis(small, tolerance); }
    else { TEST_EQUAL(small.modification_analysis.delta_mass_stats.total_psms, 99999) } // (closed search: none)

    // Decoy I/L twins of targets take part neither in the training of the model of the other files nor in the scoring
    // with it: the result is the one without them.
    if (!open_search)
    {
      Param p = algo.getParameters();
      p.setValue("rescoring:top_hits", 0); // no cut, which would count the twins
      p.setValue("FDR:PSM", 0.0);
      p.setValue("FDR:protein", 0.0);
      algo.setParameters(p);
      algo.pool_files_ = files.size();
      const auto rescored = [&](bool in_training, bool in_small)
      {
        ProSEAlgorithm::MultiFileSearchResult copy = result;
        copy.per_file[1].percolator = ProSEAlgorithm::PercolatorRescoring();
        copy.per_file[1].percolator.skipped_reason = "test";
        if (in_training) { TEST_TRUE(add_decoy_twins(copy.per_file[0].pre_fdr_peptide_ids) > 50) }
        if (in_small) { TEST_TRUE(add_decoy_twins(copy.per_file[1].pre_fdr_peptide_ids) > 5) }
        algo.rescoreFilesTogether_(copy, files, {});
        TEST_TRUE(copy.per_file[1].percolator.applied)
        return copy.per_file[1].peptide_ids;
      };
      const PeptideIdentificationList without = rescored(false, false);
      TEST_FALSE(without.empty())
      TEST_TRUE(similar_(rescored(true, false), without))
      TEST_TRUE(similar_(rescored(false, true), without))
    }
  }
  // rescore_reuse joint (closed searches only): every file is rescored after all are searched
  // (finishDeferredRescoring_()); its tolerance estimates are those of its final PSMs
  {
    ProSEAlgorithm_test algo;
    configure_merge(algo, "generate");
    Param p = algo.getParameters();
    p.setValue("rescore_reuse:mode", "joint");
    algo.setParameters(p);
    ProSEAlgorithm::MultiFileSearchResult result = algo.searchWithModificationAnalysis(files, merge_database_file);
    ABORT_IF(result.per_file.size() != 2)
    for (const ProSEAlgorithm::SearchResult& file : result.per_file)
    {
      TEST_TRUE(file.percolator.applied)
      check_tolerances(algo, file);
    }
  }
}
END_SECTION

START_SECTION(([EXTRA] a file whose own Percolator model is rejected by the sanity check gets the model of the other files))
{
  // Percolator's sanity check replaces a model it rejects by its best single feature (e.g. the precursor mass), which
  // can rank the second hits of the spectra above the first and pass no PSM (PXD000865 Lys-C runs, reanalysis PXD089020: about 240 target and
  // 2-5 decoy PSMs). In a multi-file search such a file is rescored like a file too small for a model of its own: with
  // a model trained on the other files. The small file: spectra with a PSM in the large one, nearly all targets.
  PeakMap all;
  FileHandler().loadExperiment(merge_spectra_file, all, {FileTypes::MZML});
  ProSEAlgorithm probe;
  configure_merge(probe, "generate");
  Param p = probe.getParameters();
  p.setValue("rescoring:top_hits", 2);
  probe.setParameters(p);
  ProSEAlgorithm::MultiFileSearchResult large = probe.searchWithModificationAnalysis(StringList{merge_spectra_file}, merge_database_file);
  ABORT_IF(large.per_file.size() != 1)
  std::vector<std::string> target_refs, decoy_refs;
  for (const PeptideIdentification& id : large.per_file[0].peptide_ids)
  {
    if (id.getHits().empty()) continue;
    (id.getHits()[0].isDecoy() ? decoy_refs : target_refs).push_back(id.getSpectrumReference());
  }
  bool found = false;
  for (const Size n : {250, 300, 400}) // fewer: under 100 PSMs, no Percolator at all
  {
    for (const Size decoys : {0, 1})
    {
      if (n > target_refs.size() || decoys > decoy_refs.size()) continue;
      std::set<std::string> keep(target_refs.begin(), target_refs.begin() + n);
      keep.insert(decoy_refs.begin(), decoy_refs.begin() + decoys);
      PeakMap some;
      for (const MSSpectrum& spectrum : all) { if (keep.count(spectrum.getNativeID())) some.addSpectrum(spectrum); }
      std::string small_file;
      NEW_TMP_FILE_EXT(small_file, ".mzML")
      FileHandler().storeExperiment(small_file, some, {FileTypes::MZML});
      ProSEAlgorithm alone;
      configure_merge(alone, "generate");
      alone.setParameters(p);
      ProSEAlgorithm::MultiFileSearchResult own = alone.searchWithModificationAnalysis(StringList{small_file}, merge_database_file);
      ABORT_IF(own.per_file.size() != 1)
      if (!own.per_file[0].percolator.warning.starts_with("Percolator's sanity check rejected")) continue;
      found = true;
      ProSEAlgorithm algo;
      configure_merge(algo, "generate");
      algo.setParameters(p);
      ProSEAlgorithm::MultiFileSearchResult result = algo.searchWithModificationAnalysis(StringList{merge_spectra_file, small_file}, merge_database_file);
      ABORT_IF(result.per_file.size() != 2)
      TEST_TRUE(result.per_file[0].percolator.applied)
      TEST_TRUE(result.per_file[1].percolator.applied)
      TEST_TRUE(result.per_file[1].percolator.warning.starts_with(
        "Percolator could not rescore this input on its own (Percolator's sanity check rejected"))
      TEST_TRUE(result.per_file[1].percolator.skipped_reason.empty())
      // the accepted file: exactly as searched alone
      const auto psm_tuples = [](const PeptideIdentificationList& ids)
      {
        std::vector<std::tuple<std::string, std::string, double>> out;
        for (const PeptideIdentification& id : ids)
        {
          for (const PeptideHit& hit : id.getHits()) { out.emplace_back(id.getSpectrumReference(), hit.getSequence().toString(), hit.getScore()); }
        }
        return out;
      };
      TEST_TRUE(psm_tuples(result.per_file[0].peptide_ids) == psm_tuples(large.per_file[0].peptide_ids))
      const auto& rescued = result.per_file[1].peptide_ids;
      TEST_FALSE(rescued.empty())
      for (const auto& id : rescued)
      {
        ABORT_IF(id.getHits().empty())
        TEST_FALSE(id.getHits()[0].getPeakAnnotations().empty())
      }

      // A shared model can also fail its sanity check (PXD000865, 1834 FTMS). Keep its cross-fitted
      // scores and per-file q-values even when Percolator chose the single-feature direction.
      ProSEAlgorithm joint;
      configure_merge(joint, "generate");
      p.setValue("rescore_reuse:mode", "joint");
      joint.setParameters(p);
      const auto shared = joint.searchWithModificationAnalysis(StringList{small_file, small_file}, merge_database_file);
      ABORT_IF(shared.per_file.size() != 2)
      for (const auto& file : shared.per_file)
      {
        TEST_TRUE(file.percolator.applied)
        TEST_FALSE(file.percolator.model.empty())
        TEST_TRUE(file.percolator.skipped_reason.empty())
        TEST_FALSE(file.percolator.warning.starts_with("Percolator could not rescore"))
      }
      // A chunked search cannot reuse models ('joint' falls back to Percolator trained on each file): the rejected
      // model is retried with the model of the other files, as with 'per_file'.
      ProSEAlgorithm chunked;
      configure_merge(chunked, "generate");
      p.setValue("database:chunk_size", 50); // two chunks of the 49 proteins and their decoys
      chunked.setParameters(p);
      const auto in_chunks = chunked.searchWithModificationAnalysis(StringList{merge_spectra_file, small_file}, merge_database_file);
      ABORT_IF(in_chunks.per_file.size() != 2)
      TEST_TRUE(in_chunks.per_file[0].percolator.model.empty())
      TEST_TRUE(in_chunks.per_file[1].percolator.warning.starts_with(
        "Percolator could not rescore this input on its own (Percolator's sanity check rejected"))
      // Every file's own model rejected: all are rescored together, with one model.
      ProSEAlgorithm both;
      configure_merge(both, "generate");
      Param q = p;
      q.setValue("rescore_reuse:mode", "per_file");
      q.setValue("database:chunk_size", 0);
      both.setParameters(q);
      const auto all_rejected = both.searchWithModificationAnalysis(StringList{small_file, small_file}, merge_database_file);
      ABORT_IF(all_rejected.per_file.size() != 2)
      for (const auto& file : all_rejected.per_file)
      {
        TEST_TRUE(file.percolator.applied)
        TEST_TRUE(file.percolator.warning.starts_with("Percolator could not rescore any input on its own"))
      }
      break;
    }
    if (found) break;
  }
  TEST_TRUE(found) // the fixture still has a subset whose own model is rejected
}
END_SECTION


START_SECTION(([EXTRA] files all too small for their own Percolator model are rescored together))
{
  // Eight inputs of 80 spectra each: none has PSMs enough for a model of its own, together they have. One model for the
  // PSMs of all of them (cross-validated), q-values per file.
  PeakMap all;
  FileHandler().loadExperiment(merge_spectra_file, all, {FileTypes::MZML});
  StringList files;
  std::string base;
  NEW_TMP_FILE_EXT(base, ".mzML")
  for (Size f = 0; f < 8; ++f)
  {
    PeakMap part;
    Size seen = 0;
    for (const MSSpectrum& spectrum : all)
    {
      if (spectrum.getMSLevel() != 2) { continue; }
      if (seen >= f * 80 && seen < (f + 1) * 80) { part.addSpectrum(spectrum); }
      ++seen;
    }
    const std::string file = base + "_" + std::to_string(f) + ".mzML";
    FileHandler().storeExperiment(file, part, {FileTypes::MZML});
    files.push_back(file);
  }
  ProSEAlgorithm algo;
  configure_merge(algo, "generate");
  ProSEAlgorithm::MultiFileSearchResult result = algo.searchWithModificationAnalysis(files, merge_database_file);
  ABORT_IF(result.per_file.size() != 8)
  Size with_psms = 0;
  for (const ProSEAlgorithm::SearchResult& file : result.per_file)
  {
    TEST_TRUE(file.percolator.applied)
    TEST_TRUE(file.percolator.warning.starts_with("Percolator could not rescore any input on its own"))
    with_psms += !file.peptide_ids.empty();
    for (const PeptideIdentification& id : file.peptide_ids)
    {
      for (const PeptideHit& hit : id.getHits()) { TEST_TRUE(hit.metaValueExists("MS:1001493")) }
    }
    // each file's own 'peptide q-value', on the PEPs of the joint model (if a PSM passed FDR:PSM)
    const bool has_hits = std::any_of(file.peptide_ids.begin(), file.peptide_ids.end(),
                                      [](const PeptideIdentification& id) { return !id.getHits().empty(); });
    std::map<std::string, double> q_of_peptide;
    TEST_EQUAL(peptide_q_values(file.peptide_ids, q_of_peptide), has_hits)
  }
  TEST_TRUE(with_psms > 0)

  // Keep the joint model's PSM q-values. With at most 80 spectra per file, the per-file
  // (decoys + 1) / targets estimate above cannot reach 1%, even with no decoys ahead.
  Param params = algo.getParameters();
  TEST_EQUAL(params.getValue("FDR:PSM_scope").toString(), "auto")
  TEST_FALSE(result.pooled_psm_fdr)
  params.setValue("FDR:PSM", 0.01);
  params.setValue("FDR:protein", 0.0);
  algo.setParameters(params);
  auto few = algo.searchWithModificationAnalysis(files, merge_database_file);
  TEST_FALSE(few.pooled_psm_fdr)
  StringList many = files;
  many.insert(many.end(), files.begin(), files.end());
  auto automatic = algo.searchWithModificationAnalysis(many, merge_database_file);
  TEST_TRUE(automatic.pooled_psm_fdr)
  ABORT_IF(automatic.per_file.empty())
  TEST_TRUE(automatic.per_file.front().percolator.warning.starts_with("Automatic pooled"))
  params.setValue("FDR:PSM_scope", "per_file");
  algo.setParameters(params);
  auto forced = algo.searchWithModificationAnalysis(many, merge_database_file);
  TEST_FALSE(forced.pooled_psm_fdr)
  for (const auto& file : forced.per_file)
  {
    for (const auto& id : file.peptide_ids) { TEST_TRUE(id.getHits().empty()) }
  }

  params.setValue("FDR:PSM_scope", "pooled");
  algo.setParameters(params);
  auto joint = algo.searchWithModificationAnalysis(files, merge_database_file);
  ABORT_IF(joint.per_file.size() != files.size())
  Size accepted = 0;
  for (const auto& file : joint.per_file)
  {
    TEST_TRUE(file.percolator.applied)
    ABORT_IF(file.protein_ids.empty())
    TEST_EQUAL(file.protein_ids.front().getSearchParameters().getMetaValue("FDR:PSM_scope").toString(), "pooled")
    for (const auto& id : file.peptide_ids)
    {
      TEST_FALSE(id.metaValueExists(Constants::UserParam::ID_MERGE_INDEX))
      for (const auto& hit : id.getHits())
      {
        TEST_TRUE(hit.getScore() <= 0.01)
        TEST_REAL_SIMILAR(hit.getScore(), static_cast<double>(hit.getMetaValue("percolator_q_value")))
        if (!hit.isDecoy()) ++accepted;
      }
    }
  }
  TEST_TRUE(accepted > 0)

  std::map<std::string, double> before, after;
  PeptideIdentificationList combined;
  for (const auto& file : joint.per_file)
  {
    combined.insert(combined.end(), file.peptide_ids.begin(), file.peptide_ids.end());
  }
  TEST_TRUE(peptide_q_values(combined, before))
  auto merged_pool = algo.mergeFileResults(joint, files, false);
  TEST_TRUE(peptide_q_values(merged_pool.peptide_ids, after))
  TEST_TRUE(before == after)
  ABORT_IF(merged_pool.protein_ids.empty())
  TEST_EQUAL(merged_pool.protein_ids.front().getSearchParameters().getMetaValue("FDR:PSM_scope").toString(), "pooled")

  // With no PSM filter, independently recompute peptide q-values over the complete competition.
  params.setValue("FDR:PSM", 0.0);
  algo.setParameters(params);
  auto unfiltered = algo.searchWithModificationAnalysis(files, merge_database_file);
  combined.clear();
  for (const auto& file : unfiltered.per_file)
  {
    combined.insert(combined.end(), file.peptide_ids.begin(), file.peptide_ids.end());
  }
  TEST_TRUE(run_peptide_q_values(combined))
  for (const std::string mode : {"joint", "static", "own"})
  {
    params.setValue("rescore_reuse:mode", mode);
    TEST_EXCEPTION(Exception::IllegalArgument, algo.setParameters(params))
  }
  params.setValue("rescore_reuse:mode", "per_file");
  // A requested pooled analysis must not silently return unfiltered search scores.
  params.setValue("rescore", "false");
  TEST_EXCEPTION(Exception::IllegalArgument, algo.setParameters(params))
  params.setValue("rescore", "true");
  params.setValue("decoys", "ignore");
  TEST_EXCEPTION(Exception::IllegalArgument, algo.setParameters(params))
}
END_SECTION

START_SECTION((static std::vector<Size> transferSample_(const PeptideIdentificationList& ids, Size max_psms, Size hits_per_spectrum)))
{
  // 1000 spectra with 1, 2 or 3 hits, one without
  PeptideIdentificationList ids;
  for (Size k = 0; k < 1000; ++k)
  {
    PeptideIdentification& id = ids.emplace_back();
    id.setSpectrumReference("scan=" + StringUtils::toStr(k));
    id.setRT(10.0 + k);
    id.setMZ(400.0 + 0.5 * k);
    for (Size h = 0; h <= k % 3; ++h) { id.getHits().emplace_back(); }
  }
  ids[500].getHits().clear();
  const auto psms = [&](const std::vector<Size>& rows, Size per)
  {
    Size n = 0;
    for (Size r : rows) { n += std::min(ids[r].getHits().size(), per); }
    return n;
  };
  // below the cap: every spectrum with hits, in order
  const std::vector<Size> all = ProSEAlgorithm_test::transferSample_(ids, 100000, 2);
  TEST_EQUAL(all.size(), 999)
  TEST_TRUE(std::is_sorted(all.begin(), all.end()))
  // a cap counts the hits a spectrum contributes (at most hits_per_spectrum), and takes whole spectra
  const std::vector<Size> some = ProSEAlgorithm_test::transferSample_(ids, 301, 2);
  TEST_TRUE(psms(some, 2) <= 301)
  TEST_TRUE(psms(some, 2) >= 300)
  TEST_TRUE(std::is_sorted(some.begin(), some.end()))
  TEST_TRUE(std::find(some.begin(), some.end(), Size(500)) == some.end())
  // random, not the first spectra
  TEST_TRUE(some.back() > 600)
  TEST_TRUE(some.front() < 400)
  // the sample of a sublist that contains it is the same spectra (the copy a file keeps after its rescoring)
  PeptideIdentificationList sub;
  std::vector<Size> sub_of; // position in ids
  for (Size r = 0; r < ids.size(); ++r)
  {
    if (r % 3 == 0 || std::binary_search(some.begin(), some.end(), r)) { sub.push_back(ids[r]); sub_of.push_back(r); }
  }
  std::vector<Size> again;
  for (Size r : ProSEAlgorithm_test::transferSample_(sub, 301, 2)) { again.push_back(sub_of[r]); }
  TEST_TRUE(again == some)
  PeptideIdentificationList only;
  for (Size r : some) { only.push_back(ids[r]); }
  TEST_EQUAL(ProSEAlgorithm_test::transferSample_(only, 301, 2).size(), some.size())
  // reproducible
  TEST_TRUE(ProSEAlgorithm_test::transferSample_(ids, 301, 2) == some)
}
END_SECTION

START_SECTION(([EXTRA] with a training cap, a multi-file search keeps only the PSMs the transferred model may train on, and the transfer is the same as with all))
{
  // A run given twice, rescored on its own each time, and a small file between that Percolator cannot rescore on its
  // own; the transferred model trains on at most 600 PSMs (300 of each). The search keeps only the PSMs that may train
  // it (unless it returns the copies, setKeepPreFdrPsms()); the small file gets the same scores either way.
  PeakMap all, small;
  FileHandler().loadExperiment(merge_spectra_file, all, {FileTypes::MZML});
  for (const MSSpectrum& spectrum : all)
  {
    if (spectrum.getMSLevel() == 2 && small.size() < 60) { small.addSpectrum(spectrum); }
  }
  std::string small_file;
  NEW_TMP_FILE_EXT(small_file, ".mzML")
  FileHandler().storeExperiment(small_file, small, {FileTypes::MZML});
  const StringList files = {merge_spectra_file, small_file, merge_spectra_file};
  // the PSMs as (spectrum, sequence, score, SVM score, PEP)
  const auto psms = [](const PeptideIdentificationList& ids)
  {
    std::vector<std::tuple<std::string, std::string, double, double, double>> out;
    for (const PeptideIdentification& id : ids)
    {
      for (const PeptideHit& hit : id.getHits())
      {
        out.emplace_back(id.getSpectrumReference(), hit.getSequence().toString(), hit.getScore(),
                         double(hit.getMetaValue("MS:1001492")), double(hit.getMetaValue("MS:1001493")));
      }
    }
    return out;
  };
  std::vector<ProSEAlgorithm::MultiFileSearchResult> results;
  for (const bool keep : {false, true})
  {
    ProSEAlgorithm algo;
    configure_merge(algo, "generate");
    Param p = algo.getParameters();
    p.setValue("percolator:max_train_psms", 600);
    p.setValue("FDR:PSM", 0.0); // all PSMs, also all of the small file
    algo.setParameters(p);
    algo.setKeepPreFdrPsms(keep);
    results.push_back(algo.searchWithModificationAnalysis(files, merge_database_file));
    ABORT_IF(results.back().per_file.size() != 3)
  }
  const ProSEAlgorithm::MultiFileSearchResult& sampled = results[0];
  const ProSEAlgorithm::MultiFileSearchResult& kept = results[1];
  const std::string transferred = "Percolator could not rescore this input on its own";
  for (Size i : {Size(0), Size(2)})
  {
    TEST_TRUE(sampled.per_file[i].percolator.applied)
    TEST_FALSE(sampled.per_file[i].percolator.warning.starts_with(transferred))
  }
  TEST_TRUE(sampled.per_file[1].percolator.warning.starts_with(transferred))
  // the files rescored on their own have more PSMs than the cap (so that the search kept only a sample of each)
  TEST_TRUE(kept.per_file[0].pre_fdr_peptide_ids.size() + kept.per_file[2].pre_fdr_peptide_ids.size() > 1000)
  for (Size i = 0; i < 3; ++i)
  {
    TEST_TRUE(sampled.per_file[i].pre_fdr_peptide_ids.empty()) // released at the end
    TEST_FALSE(sampled.per_file[i].peptide_ids.empty())
    TEST_TRUE(psms(sampled.per_file[i].peptide_ids) == psms(kept.per_file[i].peptide_ids))
  }
}
END_SECTION

START_SECTION(([EXTRA] percolator:max_train_psms caps the PSMs Percolator trains on, and every PSM is scored))
{
  // Below the cap (the default) nothing changes; with a cap of 300 Percolator trains on a sample of the PSMs, scores
  // all of them, and finds about as many at the FDR.
  const auto targets_at_fdr = [](const PeptideIdentificationList& ids)
  {
    Size n = 0;
    for (const PeptideIdentification& id : ids) { n += !id.getHits().empty() && !id.getHits()[0].isDecoy(); }
    return n;
  };
  ProSEAlgorithm uncapped, capped, zero;
  for (ProSEAlgorithm* algo : {&uncapped, &capped, &zero}) { configure_merge(*algo, "generate"); }
  Param p = capped.getParameters();
  TEST_EQUAL(int(p.getValue("percolator:max_train_psms")), 500000)
  p.setValue("percolator:max_train_psms", 300);
  capped.setParameters(p);
  p.setValue("percolator:max_train_psms", 0);
  zero.setParameters(p);
  const ProSEAlgorithm::SearchResult a = uncapped.searchWithModificationAnalysis(merge_spectra_file, merge_database_file);
  const ProSEAlgorithm::SearchResult b = capped.searchWithModificationAnalysis(merge_spectra_file, merge_database_file);
  const ProSEAlgorithm::SearchResult c = zero.searchWithModificationAnalysis(merge_spectra_file, merge_database_file);
  TEST_TRUE(a.percolator.applied && b.percolator.applied && c.percolator.applied)
  TEST_EQUAL(targets_at_fdr(a.peptide_ids), targets_at_fdr(c.peptide_ids)) // the default cap is above this run
  const double ratio = static_cast<double>(targets_at_fdr(b.peptide_ids)) / static_cast<double>(targets_at_fdr(a.peptide_ids));
  TEST_TRUE(ratio > 0.8 && ratio < 1.2)
  TEST_EQUAL(int(b.protein_ids[0].getSearchParameters().getMetaValue("Percolator:subset_max_train")), 300)
}
END_SECTION

START_SECTION(([EXTRA] mergeFileResults gives the files their PSMs back if the pooled evaluation fails))
{
  // Pooled by moving the PSMs out of the files (no aggregate); the protein inference fails (injected): the exception
  // is passed on, and each file has its PSMs again, as before, as PSMs of its run (without 'id_merge_index').
  ABORT_IF(merge_search.per_file.size() != 2)
  const auto psms = [](const PeptideIdentificationList& ids)
  {
    std::vector<std::tuple<std::string, std::string, std::string, double, bool>> out;
    for (const PeptideIdentification& id : ids)
    {
      for (const PeptideHit& hit : id.getHits())
      {
        out.emplace_back(id.getIdentifier(), id.getSpectrumReference(), hit.getSequence().toString(), hit.getScore(),
                         id.metaValueExists(Constants::UserParam::ID_MERGE_INDEX));
      }
    }
    return out;
  };
  for (const std::string step : {"Pooled protein inference and protein FDR", "Pooled protein inference"})
  {
    ProSEAlgorithm algo;
    configure_merge(algo, "generate");
    if (step == "Pooled protein inference")
    {
      Param p = algo.getParameters();
      p.setValue("FDR:protein", 0.0);
      algo.setParameters(p);
    }
    int starts = 0, ends = 0;
    algo.setLogger(new CountingProgressLogger(starts, ends, step));
    ProSEAlgorithm::MultiFileSearchResult result = merge_search;
    result.aggregate.protein_ids.clear();
    result.aggregate.peptide_ids.clear();
    TEST_EXCEPTION(Exception::InvalidValue, algo.mergeFileResults(result, merge_files))
    for (Size i = 0; i < 2; ++i)
    {
      TEST_FALSE(result.per_file[i].peptide_ids.empty())
      TEST_TRUE(psms(result.per_file[i].peptide_ids) == psms(merge_search.per_file[i].peptide_ids))
    }
    TEST_EQUAL(starts, ends)
  }
}
END_SECTION

START_SECTION(([EXTRA] the parts of the files of the pooled result: an input given twice, and a protein FDR that no protein passes))
{
  // One file given twice is two inputs: each gets its own part of the pooled result, the same PSMs (half of the pooled
  // ones each). At 2 % no protein passes (47 targets, 2 decoys: at least 1/48): the pooled result and every file have
  // no PSM.
  const StringList twice = {merge_spectra_file, merge_spectra_file};
  for (const double protein_fdr : {0.05, 0.02})
  {
    ProSEAlgorithm algo;
    configure_merge(algo, "generate");
    Param p = algo.getParameters();
    p.setValue("FDR:protein", protein_fdr);
    p.setValue("rescore", "false");
    algo.setParameters(p);
    ProSEAlgorithm::MultiFileSearchResult result = algo.searchWithModificationAnalysis(twice, merge_database_file, {}, "", false);
    ABORT_IF(result.per_file.size() != 2)
    ProSEAlgorithm::MergedResult merged = algo.mergeFileResults(result, twice);
    const Size pooled = merged.peptide_ids.size();
    ProSEAlgorithm::splitMergedPsms(merged, result);
    TEST_EQUAL(result.per_file[0].peptide_ids.size() + result.per_file[1].peptide_ids.size(), pooled)
    TEST_TRUE(target_psms(result.per_file[0].peptide_ids) == target_psms(result.per_file[1].peptide_ids))
    if (protein_fdr == 0.05)
    {
      TEST_EQUAL(pooled, 1790)
      TEST_EQUAL(result.per_file[0].protein_ids[0].getHits().size(), 47)
    }
    else
    {
      TEST_EQUAL(pooled, 0)
      TEST_TRUE(result.per_file[0].protein_ids[0].getHits().empty())
    }
  }
}
END_SECTION

START_SECTION(([EXTRA] mergeFileResults skips failed files))
{
  ABORT_IF(merge_search.per_file.size() != 2)
  ProSEAlgorithm algo;
  configure_merge(algo, "generate");
  // A failed second file, and no pooled aggregate (as with build_pooled_aggregate false; the search itself would pool
  // the file that was searched): the merge pools the runs of the searched files.
  ProSEAlgorithm::MultiFileSearchResult result = merge_search;
  result.per_file[1].exit_code = ProSEAlgorithm::ExitCodes::INPUT_FILE_EMPTY;
  result.aggregate.protein_ids.clear();
  result.aggregate.peptide_ids.clear();
  ProSEAlgorithm::MergedResult merged = algo.mergeFileResults(result, merge_files);
  TEST_EQUAL(merged.protein_ids.size(), 1)
  TEST_TRUE(merged.protein_fdr_applied)
  TEST_TRUE(target_psms(merged.peptide_ids) == target_psms(merge_search.per_file[0].peptide_ids))
  TEST_EQUAL(merged.peptide_ids.size(), target_psms(merge_search.per_file[0].peptide_ids).size())
  TEST_TRUE(merge_indices(merged.peptide_ids) == (std::set<int>{0}))

  // no file searched: nothing to pool
  result = merge_search;
  for (ProSEAlgorithm::SearchResult& file : result.per_file) { file.exit_code = ProSEAlgorithm::ExitCodes::INPUT_FILE_EMPTY; }
  result.aggregate.protein_ids.clear();
  result.aggregate.peptide_ids.clear();
  merged = algo.mergeFileResults(result, merge_files);
  TEST_TRUE(merged.protein_ids.empty())
  TEST_TRUE(merged.peptide_ids.empty())
  TEST_FALSE(merged.protein_fdr_applied)
}
END_SECTION

START_SECTION(([EXTRA] mergeFileResults rejects input files that are not those of the search))
{
  // The run lists the input files, and 'id_merge_index' indexes them: one entry per file of the search.
  ABORT_IF(merge_search.per_file.size() != 2)
  ProSEAlgorithm algo;
  configure_merge(algo, "generate");
  ProSEAlgorithm::MultiFileSearchResult result = merge_search;
  const StringList too_few = {merge_files[0]};
  const StringList too_many = {merge_files[0], merge_files[1], merge_files[1]};
  TEST_EXCEPTION(Exception::IllegalArgument, algo.mergeFileResults(result, too_few))
  TEST_EXCEPTION(Exception::IllegalArgument, algo.mergeFileResults(result, too_many))
  // nothing was moved out
  TEST_EQUAL(result.aggregate.peptide_ids.size(), merge_search.aggregate.peptide_ids.size())
  TEST_EQUAL(result.per_file[0].peptide_ids.size(), merge_search.per_file[0].peptide_ids.size())
}
END_SECTION

START_SECTION(([EXTRA] mergeFileResults of a single file keeps the run of the file))
{
  // The search of one file builds no pooled aggregate, so the merge always pools the runs of the files itself. It moves
  // only their PSMs out of the result: the runs (search parameters, meta values such as 'peptdeep_nce', run paths) stay.
  // 'rescore' is not needed here, and would add a Percolator run.
  ProSEAlgorithm algo;
  configure_merge(algo, "generate");
  Param p = algo.getParameters();
  p.setValue("rescore", "false");
  algo.setParameters(p);
  const StringList single_file = {merge_spectra_file};
  const ProSEAlgorithm::MultiFileSearchResult search = algo.searchWithModificationAnalysis(single_file, merge_database_file);
  ABORT_IF(search.per_file.size() != 1)
  TEST_TRUE(search.per_file[0].exit_code == ProSEAlgorithm::ExitCodes::EXECUTION_OK)
  TEST_TRUE(search.aggregate.protein_ids.empty())
  ABORT_IF(search.per_file[0].protein_ids.empty())
  const Size psms = target_psms(search.per_file[0].peptide_ids).size();
  TEST_TRUE(psms > 0)

  ProSEAlgorithm::MultiFileSearchResult result = search;
  ProSEAlgorithm::MergedResult merged = algo.mergeFileResults(result, single_file);
  TEST_EQUAL(merged.protein_ids.size(), 1)
  TEST_TRUE(merged.protein_fdr_applied)
  ABORT_IF(merged.protein_ids.size() != 1)
  TEST_FALSE(merged.protein_ids[0].getHits().empty())
  StringList run_paths;
  merged.protein_ids[0].getPrimaryMSRunPath(run_paths);
  TEST_TRUE(run_paths == single_file)
  TEST_EQUAL(merged.peptide_ids.size(), psms) // the decoy PSMs are removed
  TEST_TRUE(target_psms(merged.peptide_ids) == target_psms(search.per_file[0].peptide_ids))
  TEST_TRUE(merge_indices(merged.peptide_ids) == (std::set<int>{0}))

  // the run of the file is kept as the search returned it, its PSMs were moved out
  TEST_FALSE(result.per_file[0].protein_ids.empty())
  TEST_TRUE(result.per_file[0].protein_ids == search.per_file[0].protein_ids)
  TEST_TRUE(result.per_file[0].peptide_ids.empty())
}
END_SECTION

START_SECTION(([EXTRA] poolSearchedFiles_ gives the runs one search engine also when no file has a PSM left))
{
  // a file that Percolator rescored but whose PSMs all failed FDR:PSM, and one without matches: their runs (Percolator's,
  // ProSE's) still get one engine, ProSE's, which IDMergerAlgorithm requires of runs without PSMs as well
  ABORT_IF(merge_search.per_file.size() != 2)
  ProSEAlgorithm::MultiFileSearchResult result = merge_search;
  for (ProSEAlgorithm::SearchResult& pf : result.per_file) { pf.peptide_ids.clear(); }
  result.per_file[0].percolator.applied = true;
  result.per_file[0].protein_ids[0].setSearchEngine("Percolator");
  result.per_file[0].protein_ids[0].setSearchEngineVersion("3.07");
  std::vector<ProteinIdentification> pooled_proteins;
  PeptideIdentificationList pooled_peptides;
  ProSEAlgorithm_test::poolSearchedFiles_(result.per_file, false, merge_files, pooled_proteins, pooled_peptides);
  ABORT_IF(pooled_proteins.size() != 1)
  TEST_STRING_EQUAL(pooled_proteins[0].getSearchEngine(), merge_search.per_file[1].protein_ids[0].getSearchEngine())
  TEST_EQUAL(pooled_peptides.size(), 0)
  TEST_STRING_EQUAL(result.per_file[0].protein_ids[0].getSearchEngine(), "Percolator") // the runs of the files stay
}
END_SECTION

START_SECTION(([EXTRA] poolSearchedFiles_ pools files that the calibration gave different tolerances))
{
  // The run of a file reports the tolerances it was searched with, and the calibration may narrow them for one file
  // and not for another. IDMergerAlgorithm refuses runs with different tolerances, so the pooled copies get the
  // configured ones, and the pooled run lists those of each input.
  ABORT_IF(merge_search.per_file.size() != 2)
  ABORT_IF(merge_search.per_file[0].protein_ids.empty() || merge_search.per_file[1].protein_ids.empty())
  const ProteinIdentification::SearchParameters configured = merge_search.per_file[0].protein_ids[0].getSearchParameters();
  auto with_tolerances = [&](double precursor, double fragment)
  {
    ProSEAlgorithm::MultiFileSearchResult result = merge_search;
    ProteinIdentification::SearchParameters sp = result.per_file[1].protein_ids[0].getSearchParameters();
    sp.precursor_mass_tolerance = precursor;
    sp.fragment_mass_tolerance = fragment;
    result.per_file[1].protein_ids[0].setSearchParameters(sp);
    return result;
  };
  const double narrow_precursor = configured.precursor_mass_tolerance / 2.0;
  const double narrow_fragment = configured.fragment_mass_tolerance / 4.0;
  const std::string& precursor_list = ProSEAlgorithm::INPUT_PRECURSOR_TOLERANCES;
  const std::string& fragment_list = ProSEAlgorithm::INPUT_FRAGMENT_TOLERANCES;
  std::vector<ProteinIdentification> pooled_proteins;
  PeptideIdentificationList pooled_peptides;

  // the same tolerances: pooled as before, and nothing is listed
  ProSEAlgorithm::MultiFileSearchResult same = merge_search;
  ProSEAlgorithm_test::poolSearchedFiles_(same.per_file, false, merge_files, pooled_proteins, pooled_peptides,
                                          configured.precursor_mass_tolerance * 3.0, configured.fragment_mass_tolerance * 3.0);
  ABORT_IF(pooled_proteins.size() != 1)
  TEST_REAL_SIMILAR(pooled_proteins[0].getSearchParameters().precursor_mass_tolerance, configured.precursor_mass_tolerance)
  TEST_REAL_SIMILAR(pooled_proteins[0].getSearchParameters().fragment_mass_tolerance, configured.fragment_mass_tolerance)
  TEST_FALSE(pooled_proteins[0].getSearchParameters().metaValueExists(precursor_list))
  TEST_FALSE(pooled_proteins[0].getSearchParameters().metaValueExists(fragment_list))
  const Size pooled_psms = pooled_peptides.size();

  // the second file with narrower tolerances: the pooled run has the configured ones and lists those of the inputs
  ProSEAlgorithm::MultiFileSearchResult narrowed = with_tolerances(narrow_precursor, narrow_fragment);
  ProSEAlgorithm_test::poolSearchedFiles_(narrowed.per_file, false, merge_files, pooled_proteins, pooled_peptides,
                                          configured.precursor_mass_tolerance, configured.fragment_mass_tolerance);
  ABORT_IF(pooled_proteins.size() != 1)
  TEST_EQUAL(pooled_peptides.size(), pooled_psms)
  const ProteinIdentification::SearchParameters pooled = pooled_proteins[0].getSearchParameters();
  TEST_REAL_SIMILAR(pooled.precursor_mass_tolerance, configured.precursor_mass_tolerance)
  TEST_REAL_SIMILAR(pooled.fragment_mass_tolerance, configured.fragment_mass_tolerance)
  ABORT_IF(!pooled.metaValueExists(precursor_list) || !pooled.metaValueExists(fragment_list))
  const DoubleList precursor_of_input = pooled.getMetaValue(precursor_list);
  const DoubleList fragment_of_input = pooled.getMetaValue(fragment_list);
  ABORT_IF(precursor_of_input.size() != 2 || fragment_of_input.size() != 2)
  TEST_REAL_SIMILAR(precursor_of_input[0], configured.precursor_mass_tolerance)
  TEST_REAL_SIMILAR(precursor_of_input[1], narrow_precursor)
  TEST_REAL_SIMILAR(fragment_of_input[0], configured.fragment_mass_tolerance)
  TEST_REAL_SIMILAR(fragment_of_input[1], narrow_fragment)
  // the runs of the files stay
  TEST_REAL_SIMILAR(narrowed.per_file[1].protein_ids[0].getSearchParameters().precursor_mass_tolerance, narrow_precursor)
  TEST_REAL_SIMILAR(narrowed.per_file[1].protein_ids[0].getSearchParameters().fragment_mass_tolerance, narrow_fragment)
  TEST_FALSE(narrowed.per_file[1].protein_ids[0].getSearchParameters().metaValueExists(fragment_list))

  // only the fragment tolerance differs, and no configured tolerances are given: the widest of the files
  ProSEAlgorithm::MultiFileSearchResult fragment_only = with_tolerances(configured.precursor_mass_tolerance, narrow_fragment);
  ProSEAlgorithm_test::poolSearchedFiles_(fragment_only.per_file, false, merge_files, pooled_proteins, pooled_peptides);
  ABORT_IF(pooled_proteins.size() != 1)
  TEST_EQUAL(pooled_peptides.size(), pooled_psms)
  TEST_REAL_SIMILAR(pooled_proteins[0].getSearchParameters().precursor_mass_tolerance, configured.precursor_mass_tolerance)
  TEST_REAL_SIMILAR(pooled_proteins[0].getSearchParameters().fragment_mass_tolerance, configured.fragment_mass_tolerance)
  TEST_TRUE(pooled_proteins[0].getSearchParameters().metaValueExists(fragment_list))

  // a failed file is not pooled and not compared: the file that is pooled keeps its tolerances
  ProSEAlgorithm::MultiFileSearchResult failed = with_tolerances(narrow_precursor, narrow_fragment);
  failed.per_file[0].exit_code = ProSEAlgorithm::ExitCodes::UNKNOWN_ERROR;
  ProSEAlgorithm_test::poolSearchedFiles_(failed.per_file, false, merge_files, pooled_proteins, pooled_peptides,
                                          configured.precursor_mass_tolerance, configured.fragment_mass_tolerance);
  ABORT_IF(pooled_proteins.size() != 1)
  TEST_REAL_SIMILAR(pooled_proteins[0].getSearchParameters().fragment_mass_tolerance, narrow_fragment)
  TEST_FALSE(pooled_proteins[0].getSearchParameters().metaValueExists(fragment_list))

  // mergeFileResults() (the evaluation of -out_merged) pools such files with the tolerances of the instance
  ProSEAlgorithm algo;
  configure_merge(algo, "generate");
  ProSEAlgorithm::MultiFileSearchResult to_merge = with_tolerances(narrow_precursor, narrow_fragment);
  to_merge.aggregate.protein_ids.clear(); // (no pooled aggregate: the files are pooled here)
  to_merge.aggregate.peptide_ids.clear();
  const ProSEAlgorithm::MergedResult merged = algo.mergeFileResults(to_merge, merge_files);
  ABORT_IF(merged.protein_ids.size() != 1)
  TEST_TRUE(merged.protein_ids[0].getSearchParameters().metaValueExists(precursor_list))
  TEST_TRUE(merged.protein_ids[0].getSearchParameters().metaValueExists(fragment_list))
}
END_SECTION

START_SECTION(([EXTRA] mergeFileResults and the pooled aggregate give each PSM the input position of its file, also after a failed file))
{
  // IDMergerAlgorithm numbers only the files it pools, while the pooled run lists all input files: with the first file
  // failed, the PSMs of the second one must carry index 1 (the second file of the run), not 0.
  ABORT_IF(merge_search.per_file.size() != 2)
  ProSEAlgorithm algo;
  configure_merge(algo, "generate");
  const std::vector<std::string> file_1_psms = target_psms(merge_search.per_file[1].peptide_ids);
  ProSEAlgorithm::MultiFileSearchResult result = merge_search;
  result.per_file[0].exit_code = ProSEAlgorithm::ExitCodes::INPUT_FILE_EMPTY;

  // the pooling of the search's aggregate, which copies the identifications of the files
  std::vector<ProteinIdentification> pooled_proteins;
  PeptideIdentificationList pooled_peptides;
  ProSEAlgorithm_test::poolSearchedFiles_(result.per_file, false, merge_files, pooled_proteins, pooled_peptides);
  ABORT_IF(pooled_proteins.size() != 1)
  StringList run_paths;
  pooled_proteins[0].getPrimaryMSRunPath(run_paths);
  TEST_TRUE(run_paths == merge_files)
  TEST_EQUAL(pooled_peptides.size(), merge_search.per_file[1].peptide_ids.size())
  TEST_TRUE(merge_indices(pooled_peptides) == (std::set<int>{1}))
  TEST_EQUAL(result.per_file[1].peptide_ids.size(), merge_search.per_file[1].peptide_ids.size()) // copied

  // mergeFileResults on such a pooled aggregate (the search's) keeps the indices
  result.aggregate.protein_ids = pooled_proteins;
  result.aggregate.peptide_ids = pooled_peptides;
  ProSEAlgorithm::MergedResult merged = algo.mergeFileResults(result, merge_files);
  TEST_TRUE(merge_indices(merged.peptide_ids) == (std::set<int>{1}))
  TEST_TRUE(target_psms(merged.peptide_ids) == file_1_psms)

  // mergeFileResults without an aggregate pools the files itself
  result = merge_search;
  result.per_file[0].exit_code = ProSEAlgorithm::ExitCodes::INPUT_FILE_EMPTY;
  result.aggregate.protein_ids.clear();
  result.aggregate.peptide_ids.clear();
  merged = algo.mergeFileResults(result, merge_files);
  TEST_TRUE(merge_indices(merged.peptide_ids) == (std::set<int>{1}))
  TEST_TRUE(target_psms(merged.peptide_ids) == file_1_psms)

  // a failed file between two others: the third file keeps index 2
  result = merge_search;
  result.per_file.insert(result.per_file.begin() + 1, merge_search.per_file[1]);
  result.per_file[1].exit_code = ProSEAlgorithm::ExitCodes::INPUT_FILE_EMPTY;
  result.aggregate.protein_ids.clear();
  result.aggregate.peptide_ids.clear();
  const StringList three_files = {merge_files[0], "failed.mzML", merge_files[1]};
  merged = algo.mergeFileResults(result, three_files);
  TEST_TRUE(merge_indices(merged.peptide_ids) == (std::set<int>{0, 2}))
}
END_SECTION

START_SECTION(([EXTRA] mergeFileResults without decoys infers proteins but applies no protein FDR))
{
  // the target-only search of the section on files that share a basename
  ABORT_IF(merge_target_only_search.per_file.size() != 2)
  ProSEAlgorithm algo;
  configure_merge(algo, "ignore");
  ProSEAlgorithm::MultiFileSearchResult result = merge_target_only_search;
  TEST_FALSE(result.have_decoys)
  const Size psms = result.per_file[0].peptide_ids.size() + result.per_file[1].peptide_ids.size();
  ProSEAlgorithm::MergedResult merged = algo.mergeFileResults(result, merge_same_name_files);
  TEST_EQUAL(merged.protein_ids.size(), 1)
  TEST_FALSE(merged.protein_fdr_applied)
  ABORT_IF(merged.protein_ids.size() != 1)
  TEST_FALSE(merged.protein_ids[0].getHits().empty())
  TEST_EQUAL(merged.protein_ids[0].getInferenceEngine(), "TOPPProteinInference")
  TEST_FALSE(merged.protein_ids[0].getIndistinguishableProteins().empty())
  TEST_TRUE(psms > 0)
  TEST_EQUAL(merged.peptide_ids.size(), psms) // nothing removed
  TEST_TRUE(merge_indices(merged.peptide_ids) == (std::set<int>{0, 1}))
}
END_SECTION

START_SECTION(([EXTRA] mergeFileResults keeps decoys when asked))
{
  // With remove_decoys false the merge infers the proteins and applies the picked-protein FDR and its filter as by
  // default, but keeps the decoy PSMs and the decoy proteins that pass; it only drops the references to the proteins
  // the filter removed, so that the result can still be stored.
  ABORT_IF(merge_search.per_file.size() != 2)
  ProSEAlgorithm algo;
  configure_merge(algo, "generate");
  ProSEAlgorithm::MultiFileSearchResult result = merge_search;
  const ProSEAlgorithm::MergedResult with_decoys = algo.mergeFileResults(result, merge_files, false);
  result = merge_search;
  const ProSEAlgorithm::MergedResult without_decoys = algo.mergeFileResults(result, merge_files);
  TEST_TRUE(with_decoys.protein_fdr_applied)
  TEST_TRUE(without_decoys.protein_fdr_applied)
  ABORT_IF(with_decoys.protein_ids.size() != 1 || without_decoys.protein_ids.size() != 1)

  // every PSM of the pooled aggregate is kept, the decoys among them, and the targets are those of the default
  Size decoy_psms = 0;
  for (const PeptideIdentification& id : with_decoys.peptide_ids)
  {
    for (const PeptideHit& hit : id.getHits()) { decoy_psms += hit.isDecoy(); }
  }
  TEST_TRUE(decoy_psms > 0)
  TEST_EQUAL(with_decoys.peptide_ids.size(), merge_search.aggregate.peptide_ids.size())
  TEST_TRUE(target_psms(with_decoys.peptide_ids) == target_psms(without_decoys.peptide_ids))
  TEST_TRUE(merge_indices(with_decoys.peptide_ids) == (std::set<int>{0, 1}))

  // the proteins carry the q-values of the picked-protein FDR, all within FDR:protein; the decoys among them are kept,
  // and the targets are those of the default
  const ProteinIdentification& run = with_decoys.protein_ids[0];
  TEST_STRING_EQUAL(run.getScoreType(), "q-value")
  TEST_FALSE(run.getHits().empty())
  std::set<std::string> accessions, target_accessions, default_accessions;
  Size above_fdr = 0;
  for (const ProteinHit& hit : run.getHits())
  {
    accessions.insert(hit.getAccession());
    if (!hit.getAccession().starts_with("DECOY_")) { target_accessions.insert(hit.getAccession()); }
    above_fdr += hit.getScore() > 0.05;
  }
  std::map<std::string, double> default_q_values;
  for (const ProteinHit& hit : without_decoys.protein_ids[0].getHits())
  {
    default_accessions.insert(hit.getAccession());
    default_q_values[hit.getAccession()] = hit.getScore();
  }
  TEST_EQUAL(above_fdr, 0)
  TEST_TRUE(accessions.size() > target_accessions.size()) // decoy proteins passed the filter
  TEST_TRUE(target_accessions == default_accessions)
  Size other_q_values = 0;
  for (const ProteinHit& hit : run.getHits())
  {
    const auto it = default_q_values.find(hit.getAccession());
    other_q_values += it != default_q_values.end() && it->second != hit.getScore();
  }
  TEST_EQUAL(other_q_values, 0) // keeping the decoys does not change the q-values of the targets

  // no dangling references: every evidence and every group names a protein of the run, and the result can be stored
  Size evidences = 0, dangling = 0;
  for (const PeptideIdentification& id : with_decoys.peptide_ids)
  {
    for (const PeptideHit& hit : id.getHits())
    {
      for (const PeptideEvidence& evidence : hit.getPeptideEvidences())
      {
        ++evidences;
        dangling += !accessions.contains(evidence.getProteinAccession());
      }
    }
  }
  TEST_TRUE(evidences > 0)
  TEST_EQUAL(dangling, 0)
  Size dangling_in_groups = 0;
  for (const auto* groups : {&run.getIndistinguishableProteins(), &run.getProteinGroups()})
  {
    for (const ProteinIdentification::ProteinGroup& group : *groups)
    {
      for (const std::string& accession : group.accessions) { dangling_in_groups += !accessions.contains(accession); }
    }
  }
  TEST_EQUAL(dangling_in_groups, 0)
  std::string out_file;
  NEW_TMP_FILE_EXT(out_file, ".idXML")
  FileHandler().storeIdentifications(out_file, with_decoys.protein_ids, with_decoys.peptide_ids, {FileTypes::IDXML});
  std::vector<ProteinIdentification> stored_proteins;
  PeptideIdentificationList stored_peptides;
  FileHandler().loadIdentifications(out_file, stored_proteins, stored_peptides, {FileTypes::IDXML});
  TEST_EQUAL(stored_proteins.size(), 1)
  TEST_EQUAL(stored_peptides.size(), with_decoys.peptide_ids.size())
}
END_SECTION

START_SECTION((static bool applyCompleteSetProteinFDR(std::vector<ProteinIdentification>& protein_ids, PeptideIdentificationList& peptide_ids, const std::string& decoy_string, bool decoy_is_prefix, double protein_fdr, bool remove_decoys, const PeptideIdentificationList& inference_only_psms)))
{
  // One file of the merge search is a complete set on its own. With remove_decoys false the decoy PSMs and the decoy
  // proteins that pass stay, as in mergeFileResults(); the targets and their q-values are those of the default.
  ABORT_IF(merge_search.per_file.size() != 2)
  const ProSEAlgorithm::SearchResult& file = merge_search.per_file[0];
  std::vector<ProteinIdentification> kept_proteins = file.protein_ids, removed_proteins = file.protein_ids;
  PeptideIdentificationList kept_peptides = file.peptide_ids, removed_peptides = file.peptide_ids;
  TEST_EQUAL(ProSEAlgorithm::applyCompleteSetProteinFDR(kept_proteins, kept_peptides, "DECOY_", true, 0.05, false, {}), true)
  TEST_EQUAL(ProSEAlgorithm::applyCompleteSetProteinFDR(removed_proteins, removed_peptides, "DECOY_", true, 0.05, true, {}), true)
  TEST_STRING_EQUAL(kept_proteins[0].getScoreType(), "q-value")
  TEST_STRING_EQUAL(removed_proteins[0].getScoreType(), "q-value")
  Size decoy_psms = 0;
  for (const PeptideIdentification& id : kept_peptides)
  {
    for (const PeptideHit& hit : id.getHits()) { decoy_psms += hit.isDecoy(); }
  }
  TEST_TRUE(decoy_psms > 0)
  TEST_TRUE(target_psms(kept_peptides) == target_psms(removed_peptides))
  TEST_TRUE(target_psms(removed_peptides).size() == removed_peptides.size()) // the default removes the decoys
  std::map<std::string, double> q_values;
  for (const ProteinHit& hit : removed_proteins[0].getHits()) { q_values[hit.getAccession()] = hit.getScore(); }
  Size decoy_proteins = 0, targets = 0, other_q_values = 0;
  for (const ProteinHit& hit : kept_proteins[0].getHits())
  {
    if (hit.getAccession().starts_with("DECOY_")) { ++decoy_proteins; continue; }
    ++targets;
    const auto it = q_values.find(hit.getAccession());
    other_q_values += it == q_values.end() || it->second != hit.getScore();
  }
  TEST_TRUE(decoy_proteins > 0)
  TEST_EQUAL(targets, q_values.size())
  TEST_EQUAL(other_q_values, 0)
  std::string out_file;
  NEW_TMP_FILE_EXT(out_file, ".idXML")
  FileHandler().storeIdentifications(out_file, kept_proteins, kept_peptides, {FileTypes::IDXML});

  // No decoy protein is left after the inference, which uses the best hit of each PSM only (the decoy here is the second
  // hit of the only PSM): the FDR is applied as (0 + 1) / targets, 1 for the only target. It passes a threshold of 1 only;
  // at 5 % neither the protein nor its PSM is reported. Skipped, and false: an empty decoy marker, or no inferred protein.
  std::vector<ProteinIdentification> proteins(1);
  proteins[0].setIdentifier("run");
  PeptideIdentificationList peptides(1);
  peptides[0].setIdentifier("run");
  peptides[0].setScoreType("ln(hyperscore)");
  peptides[0].setHigherScoreBetter(true);
  for (const std::string accession : {"P1", "DECOY_P1"})
  {
    const std::string target_decoy = accession.starts_with("DECOY_") ? "decoy" : "target";
    ProteinHit protein;
    protein.setAccession(accession);
    protein.setMetaValue("target_decoy", target_decoy);
    proteins[0].insertHit(protein);
    PeptideHit hit(target_decoy == "target" ? 10.0 : 5.0, 0, 2,
                   AASequence::fromString(target_decoy == "target" ? "PEPTIDEK" : "EDITPEPK"));
    PeptideEvidence evidence;
    evidence.setProteinAccession(accession);
    hit.addPeptideEvidence(evidence);
    hit.setMetaValue("target_decoy", target_decoy);
    peptides[0].insertHit(hit);
  }
  std::vector<ProteinIdentification> unmarked_proteins = proteins;
  PeptideIdentificationList unmarked_peptides = peptides;
  std::vector<ProteinIdentification> strict_proteins = proteins, no_proteins = proteins;
  PeptideIdentificationList strict_peptides = peptides, no_peptides;
  // Decoys only, kept: without a target the q-value is 1. The warning that nothing can pass comes at 5 %, not at 100 %.
  for (const double protein_fdr : {0.05, 1.0})
  {
    std::vector<ProteinIdentification> decoy_proteins = proteins;
    PeptideIdentificationList decoy_peptides = peptides;
    decoy_peptides[0].setHits({peptides[0].getHits()[1]});
    std::ostringstream captured;
    OPENMS_LOG_WARN.insert(captured);
    TEST_TRUE(ProSEAlgorithm::applyCompleteSetProteinFDR(decoy_proteins, decoy_peptides, "DECOY_", true, protein_fdr, false, {}))
    OPENMS_LOG_WARN.remove(captured);
    TEST_EQUAL(decoy_proteins[0].getHits().size(), protein_fdr == 1.0 ? 1 : 0)
    TEST_EQUAL(decoy_peptides.size(), protein_fdr == 1.0 ? 1 : 0)
    TEST_EQUAL(captured.str().find("No protein can pass FDR:protein") == std::string::npos, protein_fdr == 1.0)
  }
  TEST_EQUAL(ProSEAlgorithm::applyCompleteSetProteinFDR(proteins, peptides, "DECOY_", true, 1.0, true, {}), true)
  TEST_EQUAL(proteins[0].getHits().size(), 1)
  TEST_STRING_EQUAL(proteins[0].getHits()[0].getAccession(), "P1")
  TEST_STRING_EQUAL(proteins[0].getScoreType(), "q-value")
  TEST_REAL_SIMILAR(proteins[0].getHits()[0].getScore(), 1.0)
  TEST_EQUAL(peptides.size(), 1)
  TEST_EQUAL(ProSEAlgorithm::applyCompleteSetProteinFDR(strict_proteins, strict_peptides, "DECOY_", true, 0.05, true, {}), true)
  TEST_EQUAL(strict_proteins[0].getHits().size(), 0)
  TEST_EQUAL(strict_peptides.size(), 0)
  TEST_EQUAL(ProSEAlgorithm::applyCompleteSetProteinFDR(unmarked_proteins, unmarked_peptides, "", true, 0.05, true, {}), false)
  TEST_EQUAL(ProSEAlgorithm::applyCompleteSetProteinFDR(no_proteins, no_peptides, "DECOY_", true, 0.05, true, {}), false)
  TEST_EQUAL(no_proteins[0].getHits().size(), 0)
}
END_SECTION

// A run of five target proteins and the decoy of a sixth, for the protein inference and the protein FDR on PSMs of a
// looser cutoff. The PSMs carry q-values as main score (as after FDR:PSM or Percolator), and the PEP (Percolator's meta
// value MS:1001493) or the search engine score (meta value 'ln(hyperscore)_score', as FDR:PSM keeps it).
struct InferenceRun
{
  std::vector<ProteinIdentification> proteins;
  PeptideIdentificationList reported;       // q <= 0.01 (FDR:PSM)
  PeptideIdentificationList inference_only; // 0.01 < q <= 0.1 (FDR:protein_inference_PSM)
};
const auto make_inference_run = [](bool pep)
{
  InferenceRun run;
  run.proteins.resize(1);
  run.proteins[0].setIdentifier("run");
  for (const std::string accession : {"T1", "T2", "T3", "T4", "T5", "DECOY_T6"})
  {
    ProteinHit protein;
    protein.setAccession(accession);
    protein.setMetaValue("target_decoy", accession.starts_with("DECOY_") ? "decoy" : "target");
    run.proteins[0].insertHit(protein);
  }
  const auto add = [&](PeptideIdentificationList& list, const std::string& sequence, const std::string& accession,
                       double q_value, double posterior_error_probability)
  {
    PeptideIdentification id;
    id.setIdentifier("run");
    id.setScoreType("q-value");
    id.setHigherScoreBetter(false);
    PeptideHit hit(q_value, 1, 2, AASequence::fromString(sequence));
    PeptideEvidence evidence;
    evidence.setProteinAccession(accession);
    hit.addPeptideEvidence(evidence);
    hit.setMetaValue("target_decoy", accession.starts_with("DECOY_") ? "decoy" : "target");
    if (pep) { hit.setMetaValue("MS:1001493", posterior_error_probability); }
    else { hit.setMetaValue("ln(hyperscore)_score", 100.0 * (1.0 - posterior_error_probability)); } // same order
    id.setHits({hit});
    list.push_back(id);
  };
  // The q-values rank T1 and T2 first (a tie), the PEPs (or search engine scores) rank T2 below the decoy. T4 has a
  // reported PSM only with a q-value in the looser set (the protein must not be reported), T5 none at all.
  add(run.reported, "PEPTIDEAK", "T1", 0.0, 0.001);
  add(run.reported, "PEPTIDEBK", "T2", 0.0, 0.3);
  add(run.reported, "PEPTIDECK", "T3", 0.005, 0.05);
  add(run.inference_only, "PEPTIDEDK", "T4", 0.02, 0.01);
  add(run.inference_only, "PEPTIDEFK", "DECOY_T6", 0.05, 0.2);
  return run;
};
const auto accessions_of = [](const ProteinIdentification& run)
{
  std::vector<std::string> accessions;
  for (const ProteinHit& hit : run.getHits()) { accessions.push_back(hit.getAccession()); }
  std::sort(accessions.begin(), accessions.end());
  return ListUtils::concatenate(accessions, ",");
};

START_SECTION((static std::string inferProteins(std::vector<ProteinIdentification>& protein_ids, const PeptideIdentificationList& peptide_ids, const PeptideIdentificationList& inference_only_psms = PeptideIdentificationList())))
{
  // the best score of each protein over the best hits of the PSMs that reference it ('target+decoy' PSMs are evidence for
  // the target proteins only)
  const auto best_scores = [](const PeptideIdentificationList& peptides, const std::function<double(const PeptideHit&)>& score)
  {
    std::map<std::string, double> best;
    for (const PeptideIdentification& id : peptides)
    {
      if (id.getHits().empty()) { continue; }
      const PeptideHit& hit = id.getHits()[0];
      const bool target_and_decoy = hit.getMetaValue("target_decoy").toString() == "target+decoy";
      for (const std::string& accession : hit.extractProteinAccessionsSet())
      {
        if (target_and_decoy && accession.starts_with("DECOY_")) { continue; }
        auto [it, inserted] = best.emplace(accession, score(hit));
        if (!inserted) { it->second = std::max(it->second, score(hit)); }
      }
    }
    return best;
  };
  // the proteins with a score other than the expected one
  const auto other_scores = [](const ProteinIdentification& run, const std::map<std::string, double>& expected)
  {
    Size other = 0;
    for (const ProteinHit& hit : run.getHits())
    {
      const auto it = expected.find(hit.getAccession());
      other += it == expected.end() || std::fabs(it->second - hit.getScore()) > 1e-9;
    }
    return other;
  };

  // Rescored by Percolator: q-values as main score, the PEP as meta value MS:1001493. A protein scores with the
  // posterior probability (1 - PEP) of its best PSM, i.e. the lowest PEP. The PSMs stay unchanged.
  {
    ABORT_IF(percolator_rescored_peptides.empty())
    std::vector<ProteinIdentification> proteins = percolator_rescored_proteins;
    PeptideIdentificationList peptides = percolator_rescored_peptides;
    ProSEAlgorithm().applyDeferredPsmFDR(proteins, peptides, true, 0.05); // the reported PSMs of FDR:PSM 0.05
    const PeptideIdentificationList before = peptides;
    TEST_EQUAL(peptides[0].getScoreType(), "q-value")
    TEST_STRING_EQUAL(ProSEAlgorithm::inferProteins(proteins, peptides), "PEP")
    TEST_TRUE(peptides == before)
    TEST_EQUAL(proteins[0].getScoreType(), "Posterior Probability")
    TEST_TRUE(proteins[0].isHigherScoreBetter())
    const auto expected = best_scores(peptides, [](const PeptideHit& hit) { return 1.0 - double(hit.getMetaValue("MS:1001493")); });
    TEST_TRUE(proteins[0].getHits().size() > 10)
    TEST_EQUAL(proteins[0].getHits().size(), expected.size()) // the proteins without PSMs are gone
    TEST_EQUAL(other_scores(proteins[0], expected), 0)
  }

  // Not rescored, after FDR:PSM: q-values as main score, the search engine score as meta value 'ln(hyperscore)_score'.
  // A protein scores with the best (highest) HyperScore of its PSMs.
  {
    ABORT_IF(percolator_search_peptides.empty())
    std::vector<ProteinIdentification> proteins = percolator_search_proteins;
    PeptideIdentificationList peptides = percolator_search_peptides;
    ProSEAlgorithm().applyDeferredPsmFDR(proteins, peptides, false, 0.05);
    TEST_EQUAL(peptides[0].getScoreType(), "q-value")
    TEST_STRING_EQUAL(ProSEAlgorithm::inferProteins(proteins, peptides), "RAW")
    TEST_EQUAL(proteins[0].getScoreType(), "ln(hyperscore)")
    TEST_TRUE(proteins[0].isHigherScoreBetter())
    const auto expected = best_scores(peptides, [](const PeptideHit& hit) { return double(hit.getMetaValue("ln(hyperscore)_score")); });
    TEST_TRUE(proteins[0].getHits().size() > 10)
    TEST_EQUAL(other_scores(proteins[0], expected), 0)
  }

  // Not rescored, without FDR:PSM: the search engine score is the main score.
  {
    std::vector<ProteinIdentification> proteins = percolator_search_proteins;
    PeptideIdentificationList peptides = percolator_search_peptides;
    IDFilter::keepNBestHits(peptides, 1);
    TEST_STRING_EQUAL(ProSEAlgorithm::inferProteins(proteins, peptides), "RAW")
    TEST_EQUAL(proteins[0].getScoreType(), "ln(hyperscore)")
    const auto expected = best_scores(peptides, [](const PeptideHit& hit) { return hit.getScore(); });
    TEST_EQUAL(other_scores(proteins[0], expected), 0)
  }

  // The inference-only PSMs count as evidence (T4 and the decoy), with their own identifiers ignored.
  for (const bool pep : {true, false})
  {
    InferenceRun run = make_inference_run(pep);
    for (PeptideIdentification& id : run.inference_only) { id.setIdentifier("another run"); }
    TEST_STRING_EQUAL(ProSEAlgorithm::inferProteins(run.proteins, run.reported), pep ? "PEP" : "RAW")
    TEST_STRING_EQUAL(accessions_of(run.proteins[0]), "T1,T2,T3")
    run = make_inference_run(pep);
    TEST_STRING_EQUAL(ProSEAlgorithm::inferProteins(run.proteins, run.reported, run.inference_only), pep ? "PEP" : "RAW")
    TEST_STRING_EQUAL(accessions_of(run.proteins[0]), "DECOY_T6,T1,T2,T3,T4")
  }
}
END_SECTION

START_SECTION(([EXTRA] applyCompleteSetProteinFDR infers the proteins on the reported and the inference-only PSMs, by PEP or search engine score))
{
  for (const bool pep : {true, false})
  {
    // Only the inference-only PSMs have a decoy: without them, the three proteins of the reported PSMs have the q-value
    // (0 + 1) / 3. They pass at 40 %; at 30 % neither they nor their PSMs are reported.
    InferenceRun run = make_inference_run(pep);
    TEST_TRUE(ProSEAlgorithm::applyCompleteSetProteinFDR(run.proteins, run.reported, "DECOY_", true, 0.4, true, {}))
    TEST_STRING_EQUAL(accessions_of(run.proteins[0]), "T1,T2,T3")
    TEST_EQUAL(run.proteins[0].getScoreType(), "q-value")
    for (const ProteinHit& hit : run.proteins[0].getHits()) { TEST_REAL_SIMILAR(hit.getScore(), 1.0 / 3.0) }
    TEST_EQUAL(run.proteins[0].getIndistinguishableProteins().size(), 3)
    TEST_EQUAL(run.reported.size(), 3)
    run = make_inference_run(pep);
    TEST_TRUE(ProSEAlgorithm::applyCompleteSetProteinFDR(run.proteins, run.reported, "DECOY_", true, 0.3, true, {}))
    TEST_EQUAL(run.proteins[0].getHits().size(), 0)
    TEST_EQUAL(run.proteins[0].getIndistinguishableProteins().size(), 0)
    TEST_EQUAL(run.reported.size(), 0)

    // With them, the decoy (PEP 0.2) ranks above T2 (PEP 0.3, although its q-value is 0). With FalseDiscoveryRate's
    // conservative estimate (D + 1) / T (T1 1/1, T4 1/2, T3 1/3, decoy 2/3, T2 2/4), T2 gets the q-value 1/2 and fails
    // the protein FDR of 40 %, T1 and T3 (1/3) pass. T4 passes too (PEP 0.01), but has no reported PSM: it is not
    // reported, nor are the decoy and T5. Ranked by the q-values, all targets would rank above the decoy (T2 tied with
    // T1) and pass, with q-value 1/4.
    run = make_inference_run(pep);
    const PeptideIdentificationList reported = run.reported;
    TEST_TRUE(ProSEAlgorithm::applyCompleteSetProteinFDR(run.proteins, run.reported, "DECOY_", true, 0.4, true, run.inference_only))
    TEST_STRING_EQUAL(accessions_of(run.proteins[0]), "T1,T3")
    TEST_EQUAL(run.proteins[0].getScoreType(), "q-value")
    for (const ProteinHit& hit : run.proteins[0].getHits())
    {
      // the score of the inference, which the picked-protein FDR keeps as meta value
      TEST_TRUE(hit.metaValueExists(pep ? "Posterior Probability_score" : "ln(hyperscore)_score"))
      TEST_REAL_SIMILAR(hit.getScore(), 1.0 / 3.0)
    }
    // the reported PSMs stay, but for T2's, whose only protein failed (it would be reported without a protein); every
    // group holds reported proteins only
    ABORT_IF(run.reported.size() != reported.size() - 1)
    for (Size i : {0, 2})
    {
      const Size kept = i == 0 ? 0 : 1;
      TEST_EQUAL(run.reported[kept].getHits()[0].getSequence(), reported[i].getHits()[0].getSequence())
      TEST_EQUAL(run.reported[kept].getHits()[0].getScore(), reported[i].getHits()[0].getScore())
      TEST_EQUAL(run.reported[kept].getHits()[0].getPeptideEvidences().size(), 1)
    }
    Size grouped = 0;
    for (const auto& group : run.proteins[0].getIndistinguishableProteins())
    {
      for (const std::string& accession : group.accessions) { grouped += accession == "T1" || accession == "T3"; }
      TEST_EQUAL(group.accessions.size(), 1)
    }
    TEST_EQUAL(grouped, 2)
    std::string out_file;
    NEW_TMP_FILE_EXT(out_file, ".idXML")
    FileHandler().storeIdentifications(out_file, run.proteins, run.reported, {FileTypes::IDXML});

    // The decoys kept (remove_decoys false): the decoy fails the filter, and the targets are as above.
    run = make_inference_run(pep);
    TEST_TRUE(ProSEAlgorithm::applyCompleteSetProteinFDR(run.proteins, run.reported, "DECOY_", true, 0.4, false, run.inference_only))
    TEST_STRING_EQUAL(accessions_of(run.proteins[0]), "T1,T3")
  }

  // A 'target+decoy' PSM is no evidence for its decoy protein (OpenMS/OpenMS#11327): if no other PSM supports a decoy, the
  // protein FDR is (0 + 1) / 3 as above. The decoy protein is removed, and so is the reference of the PSM to it (idXML
  // could not be stored otherwise). The PSM stays.
  InferenceRun run = make_inference_run(true);
  run.reported[0].getHits()[0].setMetaValue("target_decoy", "target+decoy");
  run.reported[0].getHits()[0].addPeptideEvidence(PeptideEvidence("DECOY_T6"));
  TEST_TRUE(ProSEAlgorithm::applyCompleteSetProteinFDR(run.proteins, run.reported, "DECOY_", true, 0.4, true, {}))
  TEST_STRING_EQUAL(accessions_of(run.proteins[0]), "T1,T2,T3")
  TEST_REAL_SIMILAR(run.proteins[0].getHits()[0].getScore(), 1.0 / 3.0)
  TEST_EQUAL(run.reported.size(), 3)
  ABORT_IF(run.reported[0].getHits().size() != 1)
  TEST_TRUE(run.reported[0].getHits()[0].extractProteinAccessionsSet() == std::set<std::string>{"T1"})
  std::string out_file;
  NEW_TMP_FILE_EXT(out_file, ".idXML")
  FileHandler().storeIdentifications(out_file, run.proteins, run.reported, {FileTypes::IDXML});
}
END_SECTION

START_SECTION(([EXTRA] applyCompleteSetProteinFDR filters the protein groups at their own q-values and removes the PSMs of failed proteins))
{
  // Ten proteins, one PSM each, ranked by PEP; T1 and T1b share their only peptide, an indistinguishable group. The
  // picked FDR of the proteins counts both, that of the groups the group once, with FalseDiscoveryRate's (D+1)/T:
  //   rank      T1,T1b  T2   T3   T4   T5   D1   T6   T7   D2   T8
  //   proteins  1/2    1/3  1/4  1/5  1/6  2/6  2/7  2/8  3/8  3/9   -> q 0.167 (T1 .. T5), 0.25 (T6, T7), 0.333 (T8)
  //   groups    1/1    1/2  1/3  1/4  1/5  2/5  2/6  2/7  3/7  3/8   -> q 0.2 (T1 .. T5), 0.286 (T6, T7), 0.375 (T8)
  // At 27 %, T6 and T7 pass as proteins but not as groups: neither they nor their groups and PSMs are reported.
  std::vector<ProteinIdentification> proteins(1);
  proteins[0].setIdentifier("run");
  PeptideIdentificationList peptides;
  const std::vector<std::pair<std::vector<std::string>, double>> psms = {
    {{"T1", "T1b"}, 0.001}, {{"T2"}, 0.002}, {{"T3"}, 0.003}, {{"T4"}, 0.004}, {{"T5"}, 0.005},
    {{"DECOY_D1"}, 0.006}, {{"T6"}, 0.007}, {{"T7"}, 0.008}, {{"DECOY_D2"}, 0.009}, {{"T8"}, 0.010}};
  const std::string residues = "ACDEFGHMNQ"; // a peptide each
  for (Size i = 0; i < psms.size(); ++i)
  {
    const auto& [accessions, pep] = psms[i];
    const std::string target_decoy = accessions[0].starts_with("DECOY_") ? "decoy" : "target";
    PeptideHit hit(0.0, 1, 2, AASequence::fromString("PEPTIDE" + std::string(1, residues[i]) + "K"));
    for (const std::string& accession : accessions)
    {
      ProteinHit protein;
      protein.setAccession(accession);
      protein.setMetaValue("target_decoy", target_decoy);
      proteins[0].insertHit(protein);
      PeptideEvidence evidence;
      evidence.setProteinAccession(accession);
      hit.addPeptideEvidence(evidence);
    }
    hit.setMetaValue("target_decoy", target_decoy);
    hit.setMetaValue("MS:1001493", pep);
    PeptideIdentification id;
    id.setIdentifier("run");
    id.setScoreType("q-value");
    id.setHigherScoreBetter(false);
    id.setHits({hit});
    peptides.push_back(id);
  }
  TEST_TRUE(ProSEAlgorithm::applyCompleteSetProteinFDR(proteins, peptides, "DECOY_", true, 0.27, true, {}))
  TEST_STRING_EQUAL(accessions_of(proteins[0]), "T1,T1b,T2,T3,T4,T5")
  const auto& groups = proteins[0].getIndistinguishableProteins();
  TEST_EQUAL(groups.size(), 5)
  for (const ProteinIdentification::ProteinGroup& group : groups)
  {
    TEST_TRUE(group.probability <= 0.27)
    TEST_EQUAL(group.accessions.size(), group.accessions[0] == "T1" || group.accessions[0] == "T1b" ? 2 : 1)
  }
  // the PSMs of the reported proteins; every one has a protein
  TEST_EQUAL(peptides.size(), 5)
  for (const PeptideIdentification& id : peptides)
  {
    TEST_TRUE(!id.getHits().empty() && !id.getHits()[0].getPeptideEvidences().empty())
  }
  std::string out_file;
  NEW_TMP_FILE_EXT(out_file, ".idXML")
  FileHandler().storeIdentifications(out_file, proteins, peptides, {FileTypes::IDXML});
}
END_SECTION

START_SECTION((static void splitMergedPsms(MergedResult& merged, MultiFileSearchResult& result)))
{
  // Two input files of the PSMs of the protein group test above, alternately: the pooled protein FDR at 23 % keeps
  // T1, T1b and T2 .. T5 and removes T6 .. T8 (their groups fail) with their PSMs, and the decoys. Each file then gets
  // its part of the pooled PSMs, so that its outputs agree with -out_merged.
  const std::vector<std::pair<std::vector<std::string>, double>> psms = {
    {{"T1", "T1b"}, 0.001}, {{"T2"}, 0.002}, {{"T3"}, 0.003}, {{"T4"}, 0.004}, {{"T5"}, 0.005},
    {{"DECOY_D1"}, 0.006}, {{"T6"}, 0.007}, {{"T7"}, 0.008}, {{"DECOY_D2"}, 0.009}, {{"T8"}, 0.010}};
  const std::string residues = "ACDEFGHMNQ"; // a peptide each
  // Also with the same file given twice: each occurrence is an input with its own share.
  for (const bool same_path : {false, true})
  {
  const StringList files = same_path ? StringList{"split.mzML", "split.mzML"} : StringList{"split_a.mzML", "split_b.mzML"};
  ProSEAlgorithm::MultiFileSearchResult result;
  result.have_decoys = true;
  result.decoy_string = "DECOY_";
  result.decoy_is_prefix = true;
  result.per_file.resize(2);
  for (Size f = 0; f < 2; ++f)
  {
    ProSEAlgorithm::SearchResult& pf = result.per_file[f];
    pf.exit_code = ProSEAlgorithm::ExitCodes::EXECUTION_OK;
    pf.percolator.applied = true;
    pf.protein_ids.resize(1);
    pf.protein_ids[0].setIdentifier("run_" + files[f] + "_" + std::to_string(f));
    pf.protein_ids[0].setSearchEngine("Percolator");
    pf.protein_ids[0].setPrimaryMSRunPath({files[f]});
  }
  for (Size i = 0; i < psms.size(); ++i)
  {
    ProSEAlgorithm::SearchResult& pf = result.per_file[i % 2];
    const auto& [accessions, pep] = psms[i];
    const std::string target_decoy = accessions[0].starts_with("DECOY_") ? "decoy" : "target";
    PeptideHit hit(0.0, 1, 2, AASequence::fromString("PEPTIDE" + std::string(1, residues[i]) + "K"));
    for (const std::string& accession : accessions)
    {
      ProteinHit protein;
      protein.setAccession(accession);
      protein.setMetaValue("target_decoy", target_decoy);
      pf.protein_ids[0].insertHit(protein);
      PeptideEvidence evidence;
      evidence.setProteinAccession(accession);
      hit.addPeptideEvidence(evidence);
    }
    hit.setMetaValue("target_decoy", target_decoy);
    hit.setMetaValue("MS:1001493", pep);
    PeptideIdentification id;
    id.setIdentifier(pf.protein_ids[0].getIdentifier());
    id.setScoreType("q-value");
    id.setHigherScoreBetter(false);
    id.setSpectrumReference("scan=" + std::to_string(i + 1));
    id.setHits({hit});
    pf.peptide_ids.push_back(id);
  }
  ProSEAlgorithm algo;
  Param p = algo.getParameters();
  p.setValue("FDR:protein", 0.23);
  algo.setParameters(p);
  ProSEAlgorithm::MergedResult merged = algo.mergeFileResults(result, files);
  TEST_TRUE(merged.protein_fdr_applied)
  TEST_EQUAL(merged.peptide_ids.size(), 5)
  const PeptideIdentificationList pooled = merged.peptide_ids;

  ProSEAlgorithm::splitMergedPsms(merged, result);
  TEST_TRUE(merged.peptide_ids.empty())
  // file a: T1/T1b, T3, T5; file b: T2, T4, in the order of the files, as PSMs of their runs
  const auto sequences = [](const PeptideIdentificationList& ids)
  {
    StringList out;
    for (const PeptideIdentification& id : ids) { out.push_back(id.getHits()[0].getSequence().toString()); }
    return ListUtils::concatenate(out, ",");
  };
  TEST_STRING_EQUAL(sequences(result.per_file[0].peptide_ids), "PEPTIDEAK,PEPTIDEDK,PEPTIDEFK")
  TEST_STRING_EQUAL(sequences(result.per_file[1].peptide_ids), "PEPTIDECK,PEPTIDEEK")
  for (Size f = 0; f < 2; ++f)
  {
    const ProSEAlgorithm::SearchResult& pf = result.per_file[f];
    for (const PeptideIdentification& id : pf.peptide_ids)
    {
      TEST_STRING_EQUAL(id.getIdentifier(), pf.protein_ids[0].getIdentifier())
      TEST_FALSE(id.metaValueExists(Constants::UserParam::ID_MERGE_INDEX))
    }
  }
  // the proteins of each file: those its PSMs reference, all of them passing the pooled protein FDR, with their pooled
  // q-values and groups (the group of T1 and T1b, and one of each other protein)
  TEST_STRING_EQUAL(accessions_of(result.per_file[0].protein_ids[0]), "T1,T1b,T3,T5")
  TEST_STRING_EQUAL(accessions_of(result.per_file[1].protein_ids[0]), "T2,T4")
  std::map<std::string, double> pooled_q;
  for (const ProteinHit& hit : merged.protein_ids[0].getHits()) { pooled_q[hit.getAccession()] = hit.getScore(); }
  for (Size f = 0; f < 2; ++f)
  {
    const ProteinIdentification& run = result.per_file[f].protein_ids[0];
    TEST_STRING_EQUAL(run.getScoreType(), "q-value")
    TEST_FALSE(run.isHigherScoreBetter())
    for (const ProteinHit& hit : run.getHits()) { TEST_REAL_SIMILAR(hit.getScore(), pooled_q[hit.getAccession()]) }
    TEST_EQUAL(run.getIndistinguishableProteins().size(), f == 0 ? 3 : 2)
    for (const auto& group : run.getIndistinguishableProteins()) { TEST_TRUE(group.probability <= 0.23) }
  }
  Size in_files = result.per_file[0].peptide_ids.size() + result.per_file[1].peptide_ids.size();
  TEST_EQUAL(in_files, pooled.size())

  // PSMs without the input position of their file: refused, nothing is changed
  ProSEAlgorithm::MergedResult unassigned;
  unassigned.peptide_ids = pooled;
  for (PeptideIdentification& id : unassigned.peptide_ids) { id.removeMetaValue(Constants::UserParam::ID_MERGE_INDEX); }
  const PeptideIdentificationList before = result.per_file[0].peptide_ids;
  TEST_EXCEPTION(Exception::IllegalArgument, ProSEAlgorithm::splitMergedPsms(unassigned, result))
  TEST_EQUAL(unassigned.peptide_ids.size(), pooled.size())
  TEST_TRUE(result.per_file[0].peptide_ids == before)
  }
}
END_SECTION

START_SECTION((static void removeUnreportedProteins(std::vector<ProteinIdentification>& protein_ids, const PeptideIdentificationList& peptide_ids, const PeptideIdentificationList& also_referencing = PeptideIdentificationList())))
{
  // The run of make_inference_run(): T1 .. T3 have reported PSMs, T4 and the decoy inference-only ones, T5 none.
  InferenceRun run = make_inference_run(true);
  ProteinIdentification::ProteinGroup group;
  group.accessions = {"T4", "T5"};
  run.proteins[0].getIndistinguishableProteins().push_back(group);
  group.accessions = {"T5"};
  run.proteins[0].getIndistinguishableProteins().push_back(group);
  run.proteins[0].getProteinGroups().push_back(group);
  std::vector<ProteinIdentification> proteins = run.proteins;
  ProSEAlgorithm::removeUnreportedProteins(proteins, run.reported, run.inference_only);
  TEST_STRING_EQUAL(accessions_of(proteins[0]), "DECOY_T6,T1,T2,T3,T4")
  ABORT_IF(proteins[0].getIndistinguishableProteins().size() != 1)
  TEST_TRUE(proteins[0].getIndistinguishableProteins()[0].accessions == std::vector<std::string>{"T4"})
  TEST_TRUE(proteins[0].getProteinGroups().empty())
  ProSEAlgorithm::removeUnreportedProteins(proteins, run.reported);
  TEST_STRING_EQUAL(accessions_of(proteins[0]), "T1,T2,T3")
  TEST_TRUE(proteins[0].getIndistinguishableProteins().empty())

  // The runs are matched by identifier, in both lists: PSMs of another run keep no protein of this one.
  run = make_inference_run(true);
  for (PeptideIdentification& id : run.inference_only) { id.setIdentifier("another run"); }
  proteins = run.proteins;
  ProSEAlgorithm::removeUnreportedProteins(proteins, run.reported, run.inference_only);
  TEST_STRING_EQUAL(accessions_of(proteins[0]), "T1,T2,T3")
  for (PeptideIdentification& id : run.reported) { id.setIdentifier("another run"); }
  proteins = run.proteins;
  ProSEAlgorithm::removeUnreportedProteins(proteins, run.reported, run.inference_only);
  TEST_TRUE(proteins[0].getHits().empty())
}
END_SECTION

START_SECTION(([EXTRA] inferProteins scores a pooled set of which Percolator rescored only some files by the search engine score))
{
  // The PSMs of T1 have a PEP (rescored: q-value as main score, the HyperScore as meta value 'ln(hyperscore)'), those
  // of T2 and T3 none (not rescored, after FDR:PSM: 'ln(hyperscore)_score'; or without it: the main score). Every
  // protein scores with its best 'ln(hyperscore)', not some with a PEP and others with a HyperScore.
  std::vector<ProteinIdentification> proteins(1);
  proteins[0].setIdentifier("run");
  for (const std::string accession : {"T1", "T2", "T3"})
  {
    ProteinHit protein;
    protein.setAccession(accession);
    protein.setMetaValue("target_decoy", "target");
    proteins[0].insertHit(protein);
  }
  PeptideIdentificationList peptides;
  const auto add = [&](const std::string& sequence, const std::string& accession, const std::string& score_type,
                       double score, const std::string& meta, double value)
  {
    PeptideIdentification id;
    id.setIdentifier("run");
    id.setScoreType(score_type);
    id.setHigherScoreBetter(score_type != "q-value");
    PeptideHit hit(score, 1, 2, AASequence::fromString(sequence));
    PeptideEvidence evidence;
    evidence.setProteinAccession(accession);
    hit.addPeptideEvidence(evidence);
    hit.setMetaValue("target_decoy", "target");
    if (!meta.empty()) { hit.setMetaValue(meta, value); }
    if (accession == "T1") { hit.setMetaValue("MS:1001493", 0.001); }
    id.setHits({hit});
    peptides.push_back(id);
  };
  add("PEPTIDEAK", "T1", "q-value", 0.0, "ln(hyperscore)", 12.0);
  add("PEPTIDECK", "T1", "q-value", 0.001, "ln(hyperscore)", 14.0);
  add("PEPTIDEDK", "T2", "q-value", 0.002, "ln(hyperscore)_score", 20.0);
  add("PEPTIDEEK", "T3", "ln(hyperscore)", 9.0, "", 0.0);
  const PeptideIdentificationList before = peptides;
  TEST_STRING_EQUAL(ProSEAlgorithm::inferProteins(proteins, peptides), "RAW")
  TEST_TRUE(peptides == before) // the PSMs themselves are not changed
  TEST_STRING_EQUAL(proteins[0].getScoreType(), "ln(hyperscore)")
  std::map<std::string, double> scores;
  for (const ProteinHit& hit : proteins[0].getHits()) { scores[hit.getAccession()] = hit.getScore(); }
  TEST_REAL_SIMILAR(scores["T1"], 14.0)
  TEST_REAL_SIMILAR(scores["T2"], 20.0)
  TEST_REAL_SIMILAR(scores["T3"], 9.0)
}
END_SECTION

START_SECTION(([EXTRA] FDR:protein_inference_PSM: the protein inference of the searches uses the PSMs up to it, the reported PSMs stay those of FDR:PSM))
{
  TEST_EQUAL(double(ProSEAlgorithm().getParameters().getValue("FDR:protein_inference_PSM")), 0.1)
  const std::string spectra_file = OPENMS_GET_TEST_DATA_PATH("../../../topp/THIRDPARTY/DatabaseSuitability_in_spec.mzML");
  const std::string database_file = OPENMS_GET_TEST_DATA_PATH("../../../topp/THIRDPARTY/DatabaseSuitability_database.fasta");
  // the settings of TOPP_ProSE_6_fdr (ProSE_6_fdr.ini) with ProSE's own scores, and an FDR:PSM that leaves PSMs between it
  // and FDR:protein_inference_PSM
  const auto configure = [](ProSEAlgorithm& algo, double protein_fdr, double inference_psm_fdr)
  {
    Param p = algo.getParameters();
    p.setValue("decoys", "generate");
    p.setValue("rescore", "false");
    p.setValue("precursor:mass_tolerance_lower", 20.0);
    p.setValue("precursor:mass_tolerance_upper", 20.0);
    p.setValue("precursor:mass_tolerance_unit", "ppm");
    p.setValue("fragment:mass_tolerance", 10.0);
    p.setValue("fragment:mass_tolerance_unit", "ppm");
    p.setValue("modifications:fixed", std::vector<std::string>{"Carbamidomethyl (C)"});
    p.setValue("modifications:variable", std::vector<std::string>{"Oxidation (M)"});
    p.setValue("FDR:PSM", 0.002);
    p.setValue("FDR:protein", protein_fdr);
    p.setValue("FDR:protein_inference_PSM", inference_psm_fdr);
    algo.setParameters(p);
    algo.setLogType(ProgressLogger::NONE);
  };
  const auto psms = [](const PeptideIdentificationList& peptides)
  {
    std::vector<std::string> list;
    for (const PeptideIdentification& id : peptides)
    {
      for (const PeptideHit& hit : id.getHits())
      {
        std::ostringstream psm;
        psm << id.getSpectrumReference() << ' ' << hit.getSequence().toString() << ' ' << hit.getScore();
        list.push_back(psm.str());
      }
    }
    std::sort(list.begin(), list.end());
    return list;
  };
  // the q-values of the inference-only PSMs are above FDR:PSM and at most FDR:protein_inference_PSM
  const auto within = [](const PeptideIdentificationList& peptides, double low, double high)
  {
    Size hits = 0;
    for (const PeptideIdentification& id : peptides)
    {
      if (!id.getHits().empty() && id.getScoreType() != "q-value") { return Size(0); }
      for (const PeptideHit& hit : id.getHits())
      {
        if (hit.getScore() <= low || hit.getScore() > high) { return Size(0); }
        ++hits;
      }
    }
    return hits;
  };

  // The multi-file search keeps the PSMs between FDR:PSM and FDR:protein_inference_PSM for the protein FDR (only with
  // FDR:protein), and the PSMs it reports are those of FDR:PSM either way.
  ProSEAlgorithm looser, same, no_protein_fdr;
  configure(looser, 0.05, 0.1);
  configure(same, 0.05, 0.0);
  configure(no_protein_fdr, 0.0, 0.1);
  const std::vector<std::string> files{spectra_file};
  ProSEAlgorithm::MultiFileSearchResult looser_search = looser.searchWithModificationAnalysis(files, database_file);
  ProSEAlgorithm::MultiFileSearchResult same_search = same.searchWithModificationAnalysis(files, database_file);
  ProSEAlgorithm::MultiFileSearchResult no_fdr_search = no_protein_fdr.searchWithModificationAnalysis(files, database_file);
  ABORT_IF(looser_search.per_file.size() != 1 || same_search.per_file.size() != 1 || no_fdr_search.per_file.size() != 1)
  const Size inference_only = within(looser_search.per_file[0].inference_only_peptide_ids, 0.002, 0.1);
  TEST_TRUE(inference_only > 0)
  TEST_EQUAL(inference_only, looser_search.per_file[0].inference_only_peptide_ids.size())
  TEST_EQUAL(same_search.per_file[0].inference_only_peptide_ids.size(), 0)
  TEST_EQUAL(no_fdr_search.per_file[0].inference_only_peptide_ids.size(), 0)
  TEST_TRUE(psms(looser_search.per_file[0].peptide_ids) == psms(same_search.per_file[0].peptide_ids))
  TEST_TRUE(within(looser_search.per_file[0].peptide_ids, -1.0, 0.002) > 0)

  // The single-file searches finalize the protein FDR on the looser set: the same reported PSMs, the protein scores of
  // the inference are the search engine scores (no rescoring), and the proteins are those of the reported PSMs.
  const auto check_single_file = [&](const std::vector<ProteinIdentification>& looser_proteins, const PeptideIdentificationList& looser_peptides,
                                     const std::vector<ProteinIdentification>& same_proteins, const PeptideIdentificationList& same_peptides)
  {
    TEST_TRUE(psms(looser_peptides) == psms(same_peptides))
    TEST_TRUE(!looser_peptides.empty())
    TEST_EQUAL(looser_proteins.size(), 1)
    TEST_EQUAL(same_proteins.size(), 1)
    if (looser_proteins.size() != 1) { return; }
    TEST_EQUAL(looser_proteins[0].getScoreType(), "q-value")
    std::set<std::string> referenced;
    for (const PeptideIdentification& id : looser_peptides)
    {
      for (const PeptideHit& hit : id.getHits())
      {
        for (const std::string& accession : hit.extractProteinAccessionsSet()) { referenced.insert(accession); }
      }
    }
    Size unreferenced = 0, inference_scores = 0;
    for (const ProteinHit& hit : looser_proteins[0].getHits())
    {
      unreferenced += !referenced.contains(hit.getAccession());
      inference_scores += hit.metaValueExists("ln(hyperscore)_score");
    }
    TEST_EQUAL(unreferenced, 0)
    TEST_EQUAL(inference_scores, looser_proteins[0].getHits().size())
  };
  // Each single-file path hands the search's inference-only PSMs to the protein FDR: its inference reports them (the
  // INFO line of applyCompleteSetProteinFDR()), as many as the multi-file search kept, and none with the cutoff at 0.
  const auto inference_log = [](const std::function<void()>& run)
  {
    std::ostringstream captured;
    OPENMS_LOG_INFO.insert(captured);
    run();
    OPENMS_LOG_INFO.remove(captured);
    return captured.str();
  };
  const std::string used = "(" + StringUtils::toStr(inference_only) + " of them up to FDR:protein_inference_PSM";
  const std::string unused = "(0 of them up to FDR:protein_inference_PSM";
  {
    std::vector<ProteinIdentification> looser_proteins, same_proteins;
    PeptideIdentificationList looser_peptides, same_peptides;
    const std::string looser_log = inference_log([&]() {
      TEST_TRUE(looser.search(spectra_file, database_file, looser_proteins, looser_peptides) == ProSEAlgorithm::ExitCodes::EXECUTION_OK)
    });
    const std::string same_log = inference_log([&]() {
      TEST_TRUE(same.search(spectra_file, database_file, same_proteins, same_peptides) == ProSEAlgorithm::ExitCodes::EXECUTION_OK)
    });
    TEST_TRUE(looser_log.find(used) != std::string::npos)
    TEST_TRUE(same_log.find(unused) != std::string::npos)
    check_single_file(looser_proteins, looser_peptides, same_proteins, same_peptides);
  }
  {
    ProSEAlgorithm::SearchResult looser_result, same_result;
    const std::string looser_log = inference_log([&]() { looser_result = looser.searchWithModificationAnalysis(spectra_file, database_file); });
    const std::string same_log = inference_log([&]() { same_result = same.searchWithModificationAnalysis(spectra_file, database_file); });
    TEST_TRUE(looser_log.find(used) != std::string::npos)
    TEST_TRUE(same_log.find(unused) != std::string::npos)
    TEST_EQUAL(looser_result.inference_only_peptide_ids.size(), 0) // used and released
    check_single_file(looser_result.protein_ids, looser_result.peptide_ids, same_result.protein_ids, same_result.peptide_ids);
  }
  {
    // the in-memory overload
    PeakMap looser_spectra, same_spectra;
    FileHandler().loadExperiment(spectra_file, looser_spectra, {FileTypes::MZML});
    same_spectra = looser_spectra;
    std::vector<FASTAFile::FASTAEntry> fasta_db;
    FASTAFile().load(database_file, fasta_db);
    ProSEAlgorithm::SearchResult looser_result, same_result;
    const std::string looser_log = inference_log([&]() { looser_result = looser.searchWithModificationAnalysis(looser_spectra, fasta_db); });
    const std::string same_log = inference_log([&]() { same_result = same.searchWithModificationAnalysis(same_spectra, fasta_db); });
    TEST_TRUE(looser_log.find(used) != std::string::npos)
    TEST_TRUE(same_log.find(unused) != std::string::npos)
    TEST_EQUAL(looser_result.inference_only_peptide_ids.size(), 0) // used and released
    check_single_file(looser_result.protein_ids, looser_result.peptide_ids, same_result.protein_ids, same_result.peptide_ids);
  }
}
END_SECTION

START_SECTION(([EXTRA] mergeFileResults infers the proteins with the inference-only PSMs of the files))
{
  // The search of the first mergeFileResults section (FDR:PSM 0.05, FDR:protein 0.05, Percolator): its files keep the
  // PSMs up to FDR:protein_inference_PSM (0.1) for the protein FDR, which the merge uses and moves out. Two
  // inference-only PSMs are added to the first file: a decoy PSM of the decoy of the weakest reported protein, with the
  // best PEP, so that the decoy wins their picked pair and ranks first (the picked FDR estimates the FDR from the winner
  // of each pair: one more decoy above every protein raises every q-value), and a target PSM of a new protein, which is
  // not reported (no reported PSM). The pooled PSMs do not depend on them.
  ABORT_IF(merge_search.per_file.size() != 2)
  ProSEAlgorithm algo;
  configure_merge(algo, "generate");
  const auto inference_log = [](const std::function<void()>& run)
  {
    std::ostringstream captured;
    OPENMS_LOG_INFO.insert(captured);
    run();
    OPENMS_LOG_INFO.remove(captured);
    return captured.str();
  };

  ProSEAlgorithm::MultiFileSearchResult plain = merge_search;
  plain.aggregate = ProSEAlgorithm::SearchResult(); // pool the files in the merge
  for (ProSEAlgorithm::SearchResult& file : plain.per_file) { file.inference_only_peptide_ids.clear(); }
  ProSEAlgorithm::MergedResult merged_plain = algo.mergeFileResults(plain, merge_files);
  TEST_TRUE(merged_plain.protein_fdr_applied)
  ABORT_IF(merged_plain.protein_ids.size() != 1 || merged_plain.protein_ids[0].getHits().empty())
  // the weakest reported protein (lowest posterior probability of the inference)
  const ProteinHit* weakest = nullptr;
  for (const ProteinHit& protein : merged_plain.protein_ids[0].getHits())
  {
    TEST_TRUE(protein.metaValueExists("Posterior Probability_score")) // scored with the PEP (Percolator rescored the files)
    if (weakest == nullptr || double(protein.getMetaValue("Posterior Probability_score")) < double(weakest->getMetaValue("Posterior Probability_score")))
    {
      weakest = &protein;
    }
  }
  ABORT_IF(weakest == nullptr)
  const std::string target = weakest->getAccession();
  ABORT_IF(double(weakest->getMetaValue("Posterior Probability_score")) >= 1.0)

  ProSEAlgorithm::MultiFileSearchResult with_extra = merge_search;
  with_extra.aggregate = ProSEAlgorithm::SearchResult();
  ProSEAlgorithm::SearchResult& first = with_extra.per_file[0];
  ABORT_IF(first.peptide_ids.empty() || first.peptide_ids[0].getHits().empty())
  const auto add_inference_only = [&first](const std::string& sequence, const std::string& accession, bool decoy)
  {
    PeptideIdentification extra = first.peptide_ids[0];
    PeptideHit& hit = extra.getHits()[0];
    hit.setScore(0.08);
    hit.setSequence(AASequence::fromString(sequence));
    PeptideEvidence evidence;
    evidence.setProteinAccession(accession);
    hit.setPeptideEvidences({evidence});
    hit.setMetaValue("target_decoy", decoy ? "decoy" : "target");
    hit.setMetaValue("MS:1001493", 0.0);
    first.inference_only_peptide_ids.push_back(extra);
    std::vector<ProteinHit>& proteins = first.protein_ids[0].getHits();
    if (std::none_of(proteins.begin(), proteins.end(), [&](const ProteinHit& p) { return p.getAccession() == accession; }))
    {
      ProteinHit protein;
      protein.setAccession(accession);
      protein.setMetaValue("target_decoy", decoy ? "decoy" : "target");
      proteins.push_back(protein);
    }
  };
  Size inference_only = 2;
  for (const ProSEAlgorithm::SearchResult& file : merge_search.per_file) { inference_only += file.inference_only_peptide_ids.size(); }
  add_inference_only("PEPTIDEXTRAK", "EXTRA_PROTEIN", false);
  add_inference_only("KARTXEDITPEP", "DECOY_" + target, true);

  ProSEAlgorithm::MergedResult merged_with_extra;
  const std::string log = inference_log([&]() { merged_with_extra = algo.mergeFileResults(with_extra, merge_files); });
  TEST_TRUE(log.find("(" + StringUtils::toStr(inference_only) + " of them up to FDR:protein_inference_PSM") != std::string::npos)
  TEST_TRUE(merged_with_extra.protein_fdr_applied)
  for (const ProSEAlgorithm::SearchResult& file : with_extra.per_file) { TEST_EQUAL(file.inference_only_peptide_ids.size(), 0) }
  TEST_TRUE(target_psms(merged_with_extra.peptide_ids) == target_psms(merged_plain.peptide_ids))
  ABORT_IF(merged_with_extra.protein_ids.size() != 1)
  std::map<std::string, double> plain_q, extra_q;
  for (const ProteinHit& protein : merged_plain.protein_ids[0].getHits()) { plain_q[protein.getAccession()] = protein.getScore(); }
  for (const ProteinHit& protein : merged_with_extra.protein_ids[0].getHits()) { extra_q[protein.getAccession()] = protein.getScore(); }
  TEST_FALSE(extra_q.empty())
  TEST_FALSE(extra_q.contains("EXTRA_PROTEIN"))
  Size lower = 0, higher = 0, new_proteins = 0;
  for (const auto& [accession, q] : extra_q)
  {
    const auto it = plain_q.find(accession);
    if (it == plain_q.end()) { ++new_proteins; continue; }
    lower += q < it->second - 1e-12;
    higher += q > it->second + 1e-12;
  }
  TEST_EQUAL(new_proteins, 0)
  TEST_EQUAL(lower, 0)
  TEST_EQUAL(higher, extra_q.size()) // the inference-only decoy ranks above every protein
}
END_SECTION

START_SECTION(([EXTRA] the multi-file search reports one outer progress step per file))
{
  // The search reports an outer step per input file, "Searching <file> (i of n)...", so that a caller can tell which
  // file is being searched; the steps of the search of the file (index build, filtering, scoring, ...) nest one level
  // below it. The searches here run with a progress display that records its events, and with one OpenMP thread (see
  // ScopedOpenMPThreads), unless said otherwise.
  // The depth that the ProgressLogger passes is its static step counter, which threaded searches before (also those of
  // other sections of this test) can leave off zero. So the depths are taken relative to the first event of a search,
  // the start of the step of its first file.
  TempDir dir;
  const StringList files = {dir.getPath() + "/ProSE_13_a.mzML", dir.getPath() + "/ProSE_13_b.mzML"};
  for (const std::string& file : files)
  {
    File::remove(file); // File::copy() does not overwrite
    TEST_TRUE(File::copy(merge_spectra_file, file))
  }
  const std::vector<std::string> outer_steps = {"Searching ProSE_13_a.mzML (1 of 2)...", "Searching ProSE_13_b.mzML (2 of 2)..."};

  // 'rescore' is not needed here, and would add a Percolator run
  const auto configure_progress = [&](ProSEAlgorithm& algo, std::vector<ProgressEvent>& events)
  {
    configure_merge(algo, "generate");
    Param p = algo.getParameters();
    p.setValue("rescore", "false");
    algo.setParameters(p);
    algo.setLogger(new RecordingProgressLogger(events)); // after configure_merge(), which sets the log type
  };
  // the depth of the first event, to which the others are relative
  const auto base_depth = [](const std::vector<ProgressEvent>& events) { return events.empty() ? 0 : events.front().depth; };
  // the labels of the starts of the steps of a depth, relative to the first event (-1: all depths)
  const auto labels = [&](const std::vector<ProgressEvent>& events, int depth)
  {
    const int base = base_depth(events);
    std::vector<std::string> result;
    for (const ProgressEvent& event : events)
    {
      if (event.kind == 's' && (depth < 0 || event.depth - base == depth)) { result.push_back(event.label); }
    }
    return result;
  };
  // Events that break the nesting of the steps: a start has the depth of the steps open, an end that of its start, and
  // an end has a start; plus the steps that are still open at the end. Depths relative to the first event.
  const auto nesting_errors = [&](const std::vector<ProgressEvent>& events)
  {
    const int base = base_depth(events);
    Size errors = 0;
    int open = 0;
    for (const ProgressEvent& event : events)
    {
      if (event.kind == 's')
      {
        errors += event.depth - base != open;
        ++open;
      }
      else if (open == 0)
      {
        ++errors;
      }
      else
      {
        --open;
        errors += event.depth - base != open;
      }
    }
    return errors + static_cast<Size>(open);
  };

  {
    // two files: one outer step each, in input order, with the steps of the file inside it
    ScopedOpenMPThreads one_thread(1);
    ProSEAlgorithm algo;
    std::vector<ProgressEvent> events;
    configure_progress(algo, events);
    const ProSEAlgorithm::MultiFileSearchResult result = algo.searchWithModificationAnalysis(files, merge_database_file);
    ABORT_IF(result.per_file.size() != 2)
    for (const ProSEAlgorithm::SearchResult& file : result.per_file)
    {
      TEST_TRUE(file.exit_code == ProSEAlgorithm::ExitCodes::EXECUTION_OK)
    }
    TEST_TRUE(labels(events, 0) == outer_steps)
    TEST_EQUAL(nesting_errors(events), 0)
    // the first event starts the first file, the last one ends the second; each has steps of its own inside
    ABORT_IF(events.empty())
    const int base = base_depth(events);
    TEST_TRUE(events.front().kind == 's')
    TEST_STRING_EQUAL(events.front().label, outer_steps[0])
    TEST_TRUE(events.back().kind == 'e' && events.back().depth == base)
    Size inner_steps_of_file[2] = {0, 0};
    Size file_index = 0;
    for (const ProgressEvent& event : events)
    {
      if (event.kind != 's') { continue; }
      if (event.depth == base) { ++file_index; }
      else if (file_index >= 1 && file_index <= 2) { ++inner_steps_of_file[file_index - 1]; }
    }
    TEST_TRUE(inner_steps_of_file[0] > 0)
    TEST_TRUE(inner_steps_of_file[1] > 0)
  }

  {
    // With the threads of the machine, a file is read in the background, and the index is built while the first one is
    // read; that build is inside the step of the first file as well. The depths are not reliable then (see
    // ScopedOpenMPThreads), but the steps of the files, their order and the balance of starts and ends are.
    ProSEAlgorithm algo;
    std::vector<ProgressEvent> events;
    configure_progress(algo, events);
    const ProSEAlgorithm::MultiFileSearchResult result = algo.searchWithModificationAnalysis(files, merge_database_file);
    TEST_EQUAL(result.per_file.size(), 2)
    std::vector<std::string> searching;
    for (const std::string& label : labels(events, -1))
    {
      if (label.starts_with("Searching ")) { searching.push_back(label); }
    }
    TEST_TRUE(searching == outer_steps)
    ABORT_IF(events.empty())
    TEST_STRING_EQUAL(events.front().label, outer_steps[0])
    TEST_EQUAL(std::count_if(events.begin(), events.end(), [](const ProgressEvent& e) { return e.kind == 's'; }),
               std::count_if(events.begin(), events.end(), [](const ProgressEvent& e) { return e.kind == 'e'; }))
  }

  {
    // Files whose search fails (here: an empty database) end their step as well, before the next file.
    ScopedOpenMPThreads one_thread(1);
    ProSEAlgorithm algo;
    std::vector<ProgressEvent> events;
    configure_progress(algo, events);
    const std::vector<FASTAFile::FASTAEntry> no_proteins;
    const ProSEAlgorithm::MultiFileSearchResult result = algo.searchWithModificationAnalysis(files, no_proteins);
    ABORT_IF(result.per_file.size() != 2)
    for (const ProSEAlgorithm::SearchResult& file : result.per_file)
    {
      TEST_FALSE(file.exit_code == ProSEAlgorithm::ExitCodes::EXECUTION_OK)
    }
    TEST_TRUE(labels(events, 0) == outer_steps)
    TEST_EQUAL(nesting_errors(events), 0)
  }

  {
    // ... and so does a file that throws: its step ends while the exception leaves the search, and the next search
    // starts at the depth of the first one again (no step was left open).
    ScopedOpenMPThreads one_thread(1);
    ProSEAlgorithm algo;
    std::vector<ProgressEvent> events;
    configure_progress(algo, events);
    const std::string missing_file = dir.getPath() + "/ProSE_13_missing.mzML";
    TEST_EXCEPTION(Exception::FileNotFound, algo.searchWithModificationAnalysis(StringList{missing_file}, merge_database_file))
    TEST_TRUE(labels(events, 0) == std::vector<std::string>{"Searching ProSE_13_missing.mzML (1 of 1)..."})
    TEST_EQUAL(nesting_errors(events), 0)
    const int first_search_depth = base_depth(events);
    events.clear();
    algo.searchWithModificationAnalysis(StringList{files[0]}, std::vector<FASTAFile::FASTAEntry>{});
    TEST_TRUE(labels(events, 0) == std::vector<std::string>{"Searching ProSE_13_a.mzML (1 of 1)..."})
    TEST_EQUAL(nesting_errors(events), 0)
    TEST_EQUAL(base_depth(events), first_search_depth)
  }
}
END_SECTION

START_SECTION(([EXTRA] self-trained ion priors write zero features without enough confident PSMs in either half, and nothing in target-only searches))
{
  std::vector<FASTAFile::FASTAEntry> fasta_db;
  PeakMap spectra;
  buildSyntheticProteinFDRData(fasta_db, spectra);

  auto run = [&](Size min_psms, double train_fdr, const std::string& decoys, IntList& fold_training_psms)
  {
    ProSEAlgorithm algo;
    configure_ion_prior_params_(algo, min_psms, train_fdr, decoys);
    PeakMap run_spectra = spectra;
    std::vector<ProteinIdentification> prot_ids;
    PeptideIdentificationList pep_ids;
    TEST_EQUAL(algo.search(run_spectra, fasta_db, prot_ids, pep_ids) == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
    TEST_EQUAL(prot_ids.empty() || pep_ids.empty(), false)
    if (prot_ids.empty() || pep_ids.empty()) return;
    const auto& sp = prot_ids[0].getSearchParameters();
    TEST_STRING_EQUAL(sp.getMetaValue("ion_prior:trained").toString(), "false")
    fold_training_psms = sp.getMetaValue("ion_prior:fold_training_psms");
    // the columns stay complete for Percolator
    for (const std::string& feature : ion_prior_features_)
    {
      TEST_EQUAL(lists_feature_(prot_ids[0], feature), true)
    }
    const auto [hits, violations] = check_ion_prior_annotations_(pep_ids, true);
    TEST_TRUE(hits > 0)
    TEST_EQUAL(violations, 0)
  };

  IntList fold_training_psms;
  // more training PSMs required than the run has; the confident ones are still counted
  run(1000000, 0.5, "generate", fold_training_psms);
  ABORT_IF(fold_training_psms.size() != 2)
  TEST_TRUE(fold_training_psms[0] > 0)
  TEST_TRUE(fold_training_psms[1] > 0)
  // the minimum applies to each half: one half above it does not suffice
  const Size larger = static_cast<Size>(std::max(fold_training_psms[0], fold_training_psms[1]));
  const Size smaller = static_cast<Size>(std::min(fold_training_psms[0], fold_training_psms[1]));
  if (larger > smaller)
  {
    run(smaller + 1, 0.5, "generate", fold_training_psms);
    TEST_EQUAL(static_cast<Size>(std::max(fold_training_psms[0], fold_training_psms[1])), larger)
  }
  // a q-value threshold nothing reaches
  run(5, 0.0, "generate", fold_training_psms);
  TEST_EQUAL(fold_training_psms[0] + fold_training_psms[1], 0)

  // A target-only search (decoys=ignore) has no target-decoy competition to select training PSMs, and Percolator cannot
  // use it: nothing is learned or written, and the output equals the one with the ion priors off.
  auto target_only = [&](bool ion_priors, std::vector<ProteinIdentification>& prot_ids, PeptideIdentificationList& pep_ids)
  {
    ProSEAlgorithm algo;
    configure_ion_prior_params_(algo, 5, 0.5, "ignore");
    Param p = algo.getParameters();
    p.setValue("annotate:self_trained_ion_priors", ion_priors ? "true" : "false");
    algo.setParameters(p);
    PeakMap run_spectra = spectra;
    TEST_EQUAL(algo.search(run_spectra, fasta_db, prot_ids, pep_ids) == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  };
  std::vector<ProteinIdentification> on_prot_ids, off_prot_ids;
  PeptideIdentificationList on_pep_ids, off_pep_ids;
  target_only(true, on_prot_ids, on_pep_ids);
  target_only(false, off_prot_ids, off_pep_ids);
  ABORT_IF(on_prot_ids.empty() || off_prot_ids.empty() || on_pep_ids.empty() || on_pep_ids.size() != off_pep_ids.size())
  const auto& on_sp = on_prot_ids[0].getSearchParameters();
  TEST_EQUAL(on_sp.metaValueExists("annotate:self_trained_ion_priors"), false)
  TEST_EQUAL(on_sp.metaValueExists("ion_prior:trained"), false)
  TEST_EQUAL(extra_features_(on_prot_ids[0]), extra_features_(off_prot_ids[0]))
  for (const std::string& feature : ion_prior_features_)
  {
    TEST_EQUAL(lists_feature_(on_prot_ids[0], feature), false)
  }
  Size target_only_hits = 0, target_only_annotated = 0, target_only_same = 0;
  for (Size i = 0; i < on_pep_ids.size(); ++i)
  {
    const std::vector<PeptideHit>& a = on_pep_ids[i].getHits();
    const std::vector<PeptideHit>& b = off_pep_ids[i].getHits();
    bool equal = a.size() == b.size();
    for (Size h = 0; h < a.size(); ++h)
    {
      ++target_only_hits;
      for (const std::string& feature : ion_prior_features_) if (a[h].metaValueExists(feature)) ++target_only_annotated;
      equal = equal && h < b.size() && a[h].getSequence() == b[h].getSequence() && a[h].getScore() == b[h].getScore();
    }
    if (equal) ++target_only_same;
  }
  TEST_TRUE(target_only_hits > 0)
  TEST_EQUAL(target_only_annotated, 0)
  TEST_EQUAL(target_only_same, on_pep_ids.size())
}
END_SECTION

START_SECTION(([EXTRA] self-trained ion priors are cross-fitted: the features of a PSM do not depend on its own half of the spectra))
{
  std::vector<FASTAFile::FASTAEntry> fasta_db;
  PeakMap spectra;
  buildSyntheticProteinFDRData(fasta_db, spectra);

  // The identifications, labelled by PeptideIndexing, without ion priors.
  ProSEAlgorithm_test plain;
  configure_ion_prior_params_(plain, 5, 0.5);
  Param p = plain.getParameters();
  p.setValue("annotate:self_trained_ion_priors", "false");
  plain.setParameters(p);
  PeakMap searched = spectra;
  std::vector<ProteinIdentification> prot_ids;
  PeptideIdentificationList pep_ids;
  TEST_EQUAL(plain.search(searched, fasta_db, prot_ids, pep_ids) == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  ABORT_IF(prot_ids.empty() || pep_ids.empty())

  // The spectra and peak lists as the search with ion priors sees them.
  ProSEAlgorithm_test algo;
  configure_ion_prior_params_(algo, 5, 0.5);
  PeakMap preprocessed = spectra;
  FragmentIonLikelihoodModel::PeakLists evidence;
  ProSEAlgorithm_test::preprocessSpectra_(preprocessed, 20.0, true, true, 0, 20, "auto", ProSEAlgorithm_test::DeisotopingSettings_{}, &evidence, false);
  TEST_EQUAL(evidence.size(), preprocessed.size())
  TEST_TRUE(evidence.totalPeaks() > 0)

  auto annotate = [&algo, &preprocessed, &evidence, &prot_ids](PeptideIdentificationList ids) {
    std::vector<ProteinIdentification> proteins = prot_ids;
    algo.annotateIonPriors_(preprocessed, evidence, proteins, ids);
    TEST_STRING_EQUAL(proteins[0].getSearchParameters().getMetaValue("ion_prior:trained").toString(), "true")
    return ids;
  };
  const PeptideIdentificationList reference = annotate(pep_ids);
  const auto [hits, violations] = check_ion_prior_annotations_(reference, false);
  TEST_TRUE(hits > 0)
  TEST_EQUAL(violations, 0)

  // Flip the target/decoy label of the best target of each half in turn. The features of the PSMs of
  // that half stay exactly the same (they are scored by the model of the other half); the other half's
  // features change (its model lost a training PSM).
  for (Size fold = 0; fold < 2; ++fold)
  {
    PeptideIdentificationList flipped = pep_ids;
    Size best = flipped.size();
    double best_score = -std::numeric_limits<double>::infinity();
    for (Size i = 0; i < flipped.size(); ++i)
    {
      if (flipped[i].getHits().empty()) continue;
      const Size scan = static_cast<int>(flipped[i].getMetaValue("scan_index"));
      const PeptideHit& top_hit = flipped[i].getHits()[0];
      if (scan % 2 != fold || top_hit.getMetaValue("target_decoy").toString() == "decoy") continue;
      if (top_hit.getScore() > best_score) { best_score = top_hit.getScore(); best = i; }
    }
    ABORT_IF(best == flipped.size())
    flipped[best].getHits()[0].setMetaValue("target_decoy", "decoy");
    const PeptideIdentificationList result = annotate(flipped);
    ABORT_IF(result.size() != reference.size())
    Size same_half_changed = 0, other_half_changed = 0;
    for (Size i = 0; i < result.size(); ++i)
    {
      if (result[i].getHits().empty()) continue;
      const Size scan = static_cast<int>(result[i].getMetaValue("scan_index"));
      bool changed = false;
      for (Size h = 0; h < result[i].getHits().size(); ++h)
      {
        for (const std::string& feature : ion_prior_features_)
        {
          changed = changed || static_cast<double>(result[i].getHits()[h].getMetaValue(feature))
                                 != static_cast<double>(reference[i].getHits()[h].getMetaValue(feature));
        }
      }
      if (changed) ++(scan % 2 == fold ? same_half_changed : other_half_changed);
    }
    TEST_EQUAL(same_half_changed, 0)
    TEST_TRUE(other_half_changed > 0)
  }

  // The run-level gate (annotate:ion_prior_min_psms applies to each half) is where the labels of a half reach its own
  // features. With the minimum at the training count of the smaller half, the search is trained and its features are
  // those of any lower minimum; flipping the label of that half's best target leaves the half below the minimum, and
  // every feature of BOTH halves falls back to 0, those of the half whose label changed included.
  {
    std::vector<ProteinIdentification> proteins = prot_ids;
    PeptideIdentificationList ids = pep_ids;
    algo.annotateIonPriors_(preprocessed, evidence, proteins, ids);
    const IntList folds = proteins[0].getSearchParameters().getMetaValue("ion_prior:fold_training_psms");
    ABORT_IF(folds.size() != 2)
    const Size gate_fold = folds[0] <= folds[1] ? 0 : 1;
    const Size min_psms = static_cast<Size>(folds[gate_fold]);
    ABORT_IF(min_psms < 1)

    ProSEAlgorithm_test gated;
    configure_ion_prior_params_(gated, min_psms, 0.5);
    std::vector<ProteinIdentification> at_gate_proteins = prot_ids;
    PeptideIdentificationList at_gate = pep_ids;
    gated.annotateIonPriors_(preprocessed, evidence, at_gate_proteins, at_gate);
    TEST_STRING_EQUAL(at_gate_proteins[0].getSearchParameters().getMetaValue("ion_prior:trained").toString(), "true")
    TEST_EQUAL(ion_prior_rows_(at_gate) == ion_prior_rows_(reference), true)

    PeptideIdentificationList flipped = pep_ids;
    Size best = flipped.size();
    double best_score = -std::numeric_limits<double>::infinity();
    for (Size i = 0; i < flipped.size(); ++i)
    {
      if (flipped[i].getHits().empty()) continue;
      const Size scan = static_cast<int>(flipped[i].getMetaValue("scan_index"));
      const PeptideHit& top_hit = flipped[i].getHits()[0];
      if (scan % 2 != gate_fold || top_hit.getMetaValue("target_decoy").toString() == "decoy") continue;
      if (top_hit.getScore() > best_score) { best_score = top_hit.getScore(); best = i; }
    }
    ABORT_IF(best == flipped.size())
    flipped[best].getHits()[0].setMetaValue("target_decoy", "decoy");
    std::vector<ProteinIdentification> flipped_proteins = prot_ids;
    gated.annotateIonPriors_(preprocessed, evidence, flipped_proteins, flipped);
    const auto& sp = flipped_proteins[0].getSearchParameters();
    TEST_STRING_EQUAL(sp.getMetaValue("ion_prior:trained").toString(), "false")
    const IntList flipped_folds = sp.getMetaValue("ion_prior:fold_training_psms");
    ABORT_IF(flipped_folds.size() != 2)
    TEST_TRUE(static_cast<Size>(flipped_folds[gate_fold]) < min_psms)
    // the all-zero fallback: every hit keeps the complete feature columns, all of them 0
    const auto [flipped_hits, flipped_violations] = check_ion_prior_annotations_(flipped, true);
    TEST_EQUAL(flipped_hits, hits)
    TEST_EQUAL(flipped_violations, 0)
    // ... which changes features in both halves: the trained features were not all 0
    ABORT_IF(flipped.size() != reference.size())
    std::array<Size, 2> changed{0, 0};
    for (Size i = 0; i < flipped.size(); ++i)
    {
      if (flipped[i].getHits().empty()) continue;
      const Size scan = static_cast<int>(flipped[i].getMetaValue("scan_index"));
      bool differs = false;
      for (Size h = 0; h < flipped[i].getHits().size(); ++h)
      {
        for (const std::string& feature : ion_prior_features_)
        {
          differs = differs || static_cast<double>(flipped[i].getHits()[h].getMetaValue(feature))
                                 != static_cast<double>(reference[i].getHits()[h].getMetaValue(feature));
        }
      }
      if (differs) ++changed[scan % 2];
    }
    TEST_TRUE(changed[0] > 0)
    TEST_TRUE(changed[1] > 0)
  }

  // A half without a decoy hit still has the target-decoy estimate (0 + 1) / T of a search with decoys: with every
  // best hit of the odd half labelled target, all of its scorable PSMs train (T >= 2 reaches q <= 0.5).
  {
    PeptideIdentificationList no_decoy_half = pep_ids;
    Size odd_psms = 0;
    for (PeptideIdentification& pid : no_decoy_half)
    {
      if (pid.getHits().empty()) continue;
      const Size scan = static_cast<int>(pid.getMetaValue("scan_index"));
      if (scan % 2 != 1) continue;
      for (PeptideHit& hit : pid.getHits()) hit.setMetaValue("target_decoy", "target");
      if (scan < evidence.size() && evidence.peaks(scan) > 0) ++odd_psms;
    }
    TEST_TRUE(odd_psms >= 2)
    std::vector<ProteinIdentification> proteins = prot_ids;
    algo.annotateIonPriors_(preprocessed, evidence, proteins, no_decoy_half);
    const auto& sp = proteins[0].getSearchParameters();
    TEST_STRING_EQUAL(sp.getMetaValue("ion_prior:trained").toString(), "true")
    const IntList folds = sp.getMetaValue("ion_prior:fold_training_psms");
    ABORT_IF(folds.size() != 2)
    TEST_EQUAL(static_cast<Size>(folds[1]), odd_psms)
  }

  // Annotation is deterministic: the same input gives bit-identical features.
  TEST_EQUAL(ion_prior_rows_(annotate(pep_ids)) == ion_prior_rows_(reference), true)

  // the noise hypothesis: all but the C-terminal residue reversed, modifications kept
  TEST_STRING_EQUAL(ProSEAlgorithm_test::reversedNoiseSequence_(AASequence::fromString("PEPM(Oxidation)TIDEK")).toString(), "EDITM(Oxidation)PEPK")
  TEST_STRING_EQUAL(ProSEAlgorithm_test::reversedNoiseSequence_(AASequence::fromString("AK")).toString(), "AK")
}
END_SECTION

START_SECTION(([EXTRA] closed multi-file mass partitions reproduce unpartitioned peptides with duplicate proteins))
{
  std::vector<FASTAFile::FASTAEntry> db;
  PeakMap spectra;
  buildSyntheticProteinFDRData(db, spectra);
  auto copy = db.front();
  copy.identifier += "_copy";
  db.push_back(copy);
  std::string file;
  NEW_TMP_FILE(file)
  file += ".mzML";
  FileHandler().storeExperiment(file, spectra, {FileTypes::MZML});
  std::vector<std::string> expected;
  for (const std::string strategy : {"protein", "mass", "compact", "scheduled"})
  {
    ProSEAlgorithm engine;
    configure_ion_prior_params_(engine, 5, 0.5);
    Param p = engine.getParameters();
    p.setValue("precursor:mass_tolerance_unit", "ppm");
    p.setValue("precursor:mass_tolerance_lower", 20.0);
    p.setValue("precursor:mass_tolerance_upper", 20.0);
    p.setValue("modifications:variable", std::vector<std::string>{"Oxidation (M)"});
    p.setValue("calibration:enabled", "false");
    p.setValue("database:chunk_size", strategy == "protein" ? 0 : 2);
    p.setValue("database:partition_strategy", strategy);
    engine.setParameters(p);
    auto result = engine.searchWithModificationAnalysis(std::vector<std::string>{file, file}, db, std::vector<std::string>{}, "", false);
    ABORT_IF(result.per_file.size() != 2)
    for (const auto& per_file : result.per_file)
    {
      const auto rows = ion_prior_rows_(per_file.peptide_ids);
      TEST_TRUE(!rows.empty())
      if (expected.empty()) expected = rows;
      TEST_TRUE(expected == rows)
    }
  }
}
END_SECTION

START_SECTION(([EXTRA] self-trained ion priors are learned per file and agree between the single-file, chunked and multi-file searches))
{
  std::vector<FASTAFile::FASTAEntry> fasta_db;
  PeakMap spectra;
  buildSyntheticProteinFDRData(fasta_db, spectra);
  std::string spectra_file;
  NEW_TMP_FILE(spectra_file)
  spectra_file += ".mzML";
  FileHandler().storeExperiment(spectra_file, spectra, {FileTypes::MZML});
  PeakMap stored;
  FileHandler().loadExperiment(spectra_file, stored, {FileTypes::MZML});

  for (const int chunk_size : {0, 3})
  {
    ProSEAlgorithm algo;
    configure_ion_prior_params_(algo, 5, 0.5);
    Param p = algo.getParameters();
    p.setValue("database:chunk_size", chunk_size);
    algo.setParameters(p);

    // single file, in memory: search(spectra, ctx) without chunks, searchChunked_ with chunks
    PeakMap single_spectra = stored;
    std::vector<ProteinIdentification> prot_ids;
    PeptideIdentificationList pep_ids;
    TEST_EQUAL(algo.search(single_spectra, fasta_db, prot_ids, pep_ids) == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
    ABORT_IF(prot_ids.empty() || pep_ids.empty())
    TEST_STRING_EQUAL(prot_ids[0].getSearchParameters().getMetaValue("ion_prior:trained").toString(), "true")
    const auto [hits, violations] = check_ion_prior_annotations_(pep_ids, false);
    TEST_TRUE(hits > 0)
    TEST_EQUAL(violations, 0)
    const std::vector<std::string> single_rows = ion_prior_rows_(pep_ids);

    // The same file twice in one multi-file search (per file with a shared index without chunks,
    // chunk-major with chunks): each file trains its own models on identical data and gets the
    // features of the single-file search.
    ProSEAlgorithm::MultiFileSearchResult result =
      algo.searchWithModificationAnalysis(std::vector<std::string>{spectra_file, spectra_file}, fasta_db, std::vector<std::string>{}, "", false);
    ABORT_IF(result.per_file.size() != 2 || result.per_file[0].protein_ids.empty() || result.per_file[1].protein_ids.empty())
    for (const auto& per_file : result.per_file)
    {
      TEST_STRING_EQUAL(per_file.protein_ids[0].getSearchParameters().getMetaValue("ion_prior:trained").toString(), "true")
      TEST_EQUAL(per_file.protein_ids[0].getSearchParameters().getMetaValue("ion_prior:training_psms"),
                 prot_ids[0].getSearchParameters().getMetaValue("ion_prior:training_psms"))
      TEST_EQUAL(ion_prior_rows_(per_file.peptide_ids) == single_rows, true)
    }
  }
}
END_SECTION

START_SECTION(([EXTRA] protein mapping from the fragment index writes what PeptideIndexing writes))
{
  // Peptides in several target and decoy proteins, at position 1 and 2 of proteins that start with M (also after a
  // residue that is no cleavage site), behind non-cleavage sites (A, KP), and across ambiguous residues B, J, Z, X.
  const vector<string> blocks = {"MPEPCIDEMK", "QPEPTIDEMR", "AMDEQK", "MSTQMPEPK", "GGQMSTMK", "CMQEDK", "QQMMCR", "PEPTIDEK", "AWDLKPEPK"};
  const vector<string> ambiguous = {"QPEPTXDEMR", "AMBEQK", "AMDZQK", "PEPTJDEK", "GGXMSTMK", "PEPTXDBK", "PXPTXDXK", "CMQEDX", "ZPEPTIDEK"};
  std::mt19937 rng(5);
  vector<FASTAFile::FASTAEntry> db;
  for (int i = 0; i < 80; ++i)
  {
    const vector<string> starts = {"M", "MA", "MAS", "", ""};
    string sequence = starts[i % starts.size()];
    const int n_blocks = 1 + static_cast<int>(rng() % 4);
    for (int b = 0; b < n_blocks; ++b)
    {
      sequence += (rng() % 5 == 0) ? ambiguous[rng() % ambiguous.size()] : blocks[rng() % blocks.size()];
      if (rng() % 5 == 0) sequence += "A";
    }
    db.push_back({(i % 3 == 0 ? "DECOY_P" : "P") + std::to_string(i), "", sequence});
  }
  struct Config { string enzyme, clip, deduplicate; vector<string> fixed, variable; Int aaa_max; Size min_size = 5; };
  const vector<Config> configs = {
    {"Trypsin", "true", "true", {"Carbamidomethyl (C)"}, {"Oxidation (M)"}, 3},
    {"Trypsin", "false", "true", {"Carbamidomethyl (C)"}, {"Oxidation (M)"}, 3},
    {"Trypsin", "true", "false", {"Carbamidomethyl (C)"}, {"Oxidation (M)"}, 3},
    {"Trypsin/P", "true", "true", {}, {}, 3},
    {"Trypsin/P", "false", "false", {"Carbamidomethyl (C)"}, {"Oxidation (M)", "Acetyl (N-term)"}, 1},
    {"Lys-C", "true", "true", {"Carbamidomethyl (C)", "TMT6plex (N-term)", "TMT6plex (K)"}, {"Oxidation (M)"}, 3},
    {"Trypsin", "true", "true", {"Carbamidomethyl (C)"}, {"Carbamidomethyl (C)", "Oxidation (M)"}, 2}, // deduplicated as strings
    // protein-terminal modifications: the spans from a pass over the database (the index entries of a span depend on
    // its position in its protein)
    {"Trypsin", "true", "true", {"Carbamidomethyl (C)"}, {"Oxidation (M)", "Acetyl (Protein N-term)"}, 3},
    {"Trypsin", "false", "false", {}, {"Acetyl (Protein N-term)", "Amidated (Protein C-term)"}, 3},
    {"Lys-C", "true", "true", {"Carbamidomethyl (C)"}, {"Oxidation (M)", "Acetyl (Protein N-term)"}, 2},
    // short peptides (prefixes of 1 to 4 residues; keys of fewer than 8) and an enzyme whose rule is not a simple one
    // (Lys-N: the cleavage validity from ProteaseDigestion's regex)
    {"Trypsin", "true", "true", {}, {"Acetyl (Protein N-term)"}, 3, 1},
    {"Trypsin/P", "false", "false", {}, {"Oxidation (M)", "Acetyl (Protein N-term)"}, 3, 3},
    {"Lys-N", "true", "true", {}, {"Acetyl (Protein N-term)"}, 3, 2}};
  Size mapped = 0, m_start = 0, over_ambiguous = 0, shared = 0;
  for (const Config& config : configs)
  {
    MappingCase c;
    c.db = db;
    prepareMappingCase(c, config.enzyme, config.clip, config.deduplicate, config.fixed, config.variable, config.aaa_max, config.min_size);
    TEST_TRUE(c.peptides.size() > 10)
    vector<ProteinIdentification> proteins = c.proteins;
    PeptideIdentificationList peptides = c.peptides;
    const ProSEAlgorithm_test::ProteinMapping_ mapping = ProSEAlgorithm_test::buildProteinMapping_(c.index, c.db, c.candidates, c.indexer_parameters);
    TEST_STRING_EQUAL(mapping.fallback_reason, "")
    string reason;
    TEST_TRUE(ProSEAlgorithm_test::applyProteinMapping_(mapping, c.db, c.indexer_parameters, proteins, peptides, reason))
    TEST_STRING_EQUAL(reason, "")

    PeptideIndexing indexer;
    indexer.setParameters(c.indexer_parameters);
    vector<FASTAFile::FASTAEntry> db_copy = c.db;
    TEST_EQUAL(indexer.run(db_copy, c.proteins, c.peptides) == PeptideIndexing::ExitCodes::EXECUTION_OK, true)
    TEST_TRUE(peptides == c.peptides)
    TEST_TRUE(proteins == c.proteins)
    // what the database exercised
    for (const auto& id : c.peptides)
    {
      for (const auto& hit : id.getHits())
      {
        ++mapped;
        shared += hit.getMetaValue("target_decoy").toString() == "target+decoy" ? 1 : 0;
        for (const PeptideEvidence& evidence : hit.getPeptideEvidences())
        {
          const string& protein = std::find_if(c.db.begin(), c.db.end(), [&](const auto& e) { return e.identifier == evidence.getProteinAccession(); })->sequence;
          const string span = protein.substr(evidence.getStart(), evidence.getEnd() - evidence.getStart() + 1);
          over_ambiguous += span.find_first_of("BJZX") != string::npos ? 1 : 0;
          m_start += (evidence.getStart() == 2 && protein[0] == 'M' && protein[1] != 'K' && protein[1] != 'R') ? 1 : 0;
        }
      }
    }
  }
  TEST_TRUE(mapped > 1000)
  TEST_TRUE(shared > 0)
  TEST_TRUE(m_start > 0)
  TEST_TRUE(over_ambiguous > 0)
}
END_SECTION

START_SECTION(([EXTRA] protein mapping from the fragment index leaves PeptideIndexing what it cannot reproduce))
{
  const vector<FASTAFile::FASTAEntry> base = {{"P1", "", "MAPEPTIDEKAMDEQKGGQMSTMK"}, {"P2", "", "QPEPTIDEMRPEPTIDEK"},
                                              {"DECOY_P3", "", "KEDITPEPRMEDTPEPQ"}, {"P4", "", "PEPTIDEKAMXEQK"}};
  // {database change, index modifications, PeptideIndexing parameter change}
  struct Case { string what; vector<FASTAFile::FASTAEntry> db; vector<string> variable; string key; ParamValue value; };
  vector<Case> cases;
  cases.push_back({"stretch of more than aaa_max X", base, {}, "", ParamValue()});
  cases.back().db[3].sequence = "PEPTIDEKAMXXXXEQK";
  cases.push_back({"symbol", base, {}, "", ParamValue()});
  cases.back().db[1].sequence = "QPEPTIDEMR*";
  cases.push_back({"mismatches", base, {}, "mismatches_max", ParamValue(1)});
  cases.push_back({"I/L", base, {}, "IL_equivalent", ParamValue("true")});
  cases.push_back({"no N-terminal cleavage", base, {}, "allow_nterm_protein_cleavage", ParamValue("false")});
  cases.push_back({"semi-specific", base, {}, "enzyme:specificity", ParamValue("semi")});
  cases.push_back({"other enzyme", base, {}, "enzyme:name", ParamValue("Lys-C")});
  cases.push_back({"protein sequences", base, {}, "write_protein_sequence", ParamValue("true")});
  cases.push_back({"decoy detection", base, {}, "decoy_string", ParamValue("")});
  for (const Case& test_case : cases)
  {
    MappingCase c;
    c.db = test_case.db;
    prepareMappingCase(c, "Trypsin", "true", "true", {}, test_case.variable, 3);
    if (!test_case.key.empty()) c.indexer_parameters.setValue(test_case.key, test_case.value);
    vector<ProteinIdentification> proteins = c.proteins;
    PeptideIdentificationList peptides = c.peptides;
    const ProSEAlgorithm_test::ProteinMapping_ mapping = ProSEAlgorithm_test::buildProteinMapping_(c.index, c.db, c.candidates, c.indexer_parameters);
    string reason;
    TEST_FALSE(ProSEAlgorithm_test::applyProteinMapping_(mapping, c.db, c.indexer_parameters, proteins, peptides, reason))
    TEST_TRUE(!reason.empty())
    TEST_TRUE(peptides == c.peptides) // unchanged
    TEST_TRUE(proteins == c.proteins)
  }
  // more spans over ambiguous residues than the lookup budget (2^22): decided before any lookup, from an exact count; beyond
  // it the proteins with ambiguous residues are searched for the sequences (Aho-Corasick), with the same result.
  // Proteins without cleavage sites (no peptides of their own) with B, Z, J and isolated X around them, added up to the
  // budget and one more.
  {
    const string ambiguous_protein = string(25, 'A') + "BGZJAX" + string(3, 'G') + "X" + string(25, 'A');
    MappingCase probe;
    probe.db = base;
    probe.db.push_back({"AMB", "", ambiguous_protein});
    prepareMappingCase(probe, "Trypsin", "true", "true", {}, {}, 3);
    std::set<Size> lengths;
    for (const UInt32 candidate : probe.candidates) lengths.insert(probe.index.getPeptides()[candidate].sequence_.second);
    const Size per_protein = ambiguousSpanLookups(ambiguous_protein, lengths, 3);
    TEST_TRUE(per_protein > 0)
    Size in_base = 0;
    for (const auto& entry : base) in_base += ambiguousSpanLookups(entry.sequence, lengths, 3);
    const Size budget = Size(1) << 22;
    const Size under = (budget - in_base) / per_protein; // proteins that fit
    for (const Size copies : {under, under + 1})
    {
      MappingCase c;
      c.db = base;
      for (Size i = 0; i < copies; ++i) c.db.push_back({"AMB" + std::to_string(i), "", ambiguous_protein});
      prepareMappingCase(c, "Trypsin", "true", "true", {}, {}, 3);
      TEST_TRUE(c.candidates.size() == probe.candidates.size()) // the same lengths
      const ProSEAlgorithm_test::ProteinMapping_ mapping = ProSEAlgorithm_test::buildProteinMapping_(c.index, c.db, c.candidates, c.indexer_parameters);
      vector<ProteinIdentification> proteins = c.proteins;
      PeptideIdentificationList peptides = c.peptides;
      string reason;
      {
        TEST_STRING_EQUAL(mapping.fallback_reason, "")
        TEST_TRUE(ProSEAlgorithm_test::applyProteinMapping_(mapping, c.db, c.indexer_parameters, proteins, peptides, reason))
        PeptideIndexing indexer;
        indexer.setParameters(c.indexer_parameters);
        vector<FASTAFile::FASTAEntry> db_copy = c.db;
        TEST_EQUAL(indexer.run(db_copy, c.proteins, c.peptides) == PeptideIndexing::ExitCodes::EXECUTION_OK, true)
        TEST_TRUE(peptides == c.peptides)
        TEST_TRUE(proteins == c.proteins)
      }
    }
  }
  // identifications the mapping does not cover
  {
    MappingCase c;
    c.db = base;
    prepareMappingCase(c, "Trypsin", "true", "true", {}, {}, 3);
    const ProSEAlgorithm_test::ProteinMapping_ mapping = ProSEAlgorithm_test::buildProteinMapping_(c.index, c.db, c.candidates, c.indexer_parameters);
    TEST_STRING_EQUAL(mapping.fallback_reason, "")
    string reason;
    // a hit whose sequence was not among the candidates
    PeptideIdentificationList peptides = c.peptides;
    vector<ProteinIdentification> proteins = c.proteins;
    peptides[0].getHits()[0].setSequence(AASequence::fromString("GGQMSTMKQPEPTIDEMR"));
    TEST_FALSE(ProSEAlgorithm_test::applyProteinMapping_(mapping, c.db, c.indexer_parameters, proteins, peptides, reason))
    TEST_TRUE(proteins == c.proteins)
    // no hits, two runs, results of X! Tandem
    peptides.clear();
    TEST_FALSE(ProSEAlgorithm_test::applyProteinMapping_(mapping, c.db, c.indexer_parameters, proteins, peptides, reason))
    peptides = c.peptides;
    proteins.push_back(proteins[0]);
    TEST_FALSE(ProSEAlgorithm_test::applyProteinMapping_(mapping, c.db, c.indexer_parameters, proteins, peptides, reason))
    proteins = c.proteins;
    proteins[0].setSearchEngine("XTandem");
    TEST_FALSE(ProSEAlgorithm_test::applyProteinMapping_(mapping, c.db, c.indexer_parameters, proteins, peptides, reason))
    TEST_TRUE(peptides == c.peptides)
  }
}
END_SECTION

START_SECTION(([EXTRA] peptide:protein_mapping index and PeptideIndexing give the same search results))
{
  // Target and decoy proteins share peptides; one protein starts with M followed by a residue that is no cleavage site
  const vector<string> peptides = {"THQPSANLDIK", "VLGFHQRMPNASTICYWDLK", "EGFVRTHQPSANLDIK", "GWSADELK", "HPFNQGTICMSYR"};
  vector<FASTAFile::FASTAEntry> db = {
    {"P1", "", "MSDEREKVLGFHQRMPNASTICYWDLKEGFVRTHQPSANLDIKCMYKWTE"},
    {"P2", "", "MATHQPSANLDIKHASGDFLKPIVEQNCTMYRGWSADELK"},
    {"P3", "", "RHASGDFLKPIVEQNCTMYRGWSADELKHPFNQGTICMSYR"},
    {"DECOY_P4", "", "KDLWYCITSANPMRQHFGLVKERTHQPSANLDIK"},
    {"DECOY_P5", "", "WWWWWWWWWWWWWWWWWWWWK"}}; // that 'decoys' auto takes the database (one decoy per two targets at least)
  TheoreticalSpectrumGenerator tsg;
  Param tsg_param = tsg.getParameters();
  tsg_param.setValue("add_first_prefix_ion", "true");
  tsg.setParameters(tsg_param);
  PeakMap spectra;
  for (const string& sequence : peptides)
  {
    const AASequence peptide = AASequence::fromString(sequence);
    MSSpectrum spectrum;
    tsg.getSpectrum(spectrum, peptide, 1, 1);
    spectrum.setMSLevel(2);
    spectrum.setRT(100.0 + spectra.size());
    spectrum.setNativeID("scan=" + std::to_string(spectra.size()));
    Precursor precursor;
    precursor.setMZ(peptide.getMZ(2));
    precursor.setCharge(2);
    spectrum.setPrecursors({precursor});
    spectra.addSpectrum(spectrum);
  }
  ProSEAlgorithm algo;
  Param p = algo.getParameters();
  p.setValue("fragment:mass_tolerance", 20.0);
  p.setValue("fragment:mass_tolerance_unit", "ppm");
  p.setValue("fragment:deisotope", "false");
  p.setValue("fragment:min_matched_ions", 3);
  p.setValue("fragment:min_mz", 0);
  p.setValue("fragment:min_ion_index", 0);
  p.setValue("report:top_hits", 10);
  p.setValue("modifications:fixed", vector<string> {});
  p.setValue("peptide:missed_cleavages", 2);
  p.setValue("decoys", "auto");
  // with protein-terminal modifications, the index lists the spans of a protein terminus with their own entries: the
  // spans of the hits are found by a pass over the database instead (also with the decoys of keep_termini)
  for (const vector<string>& variable : {vector<string> {"Oxidation (M)"}, vector<string> {"Oxidation (M)", "Acetyl (Protein N-term)"},
                                         vector<string> {"Acetyl (Protein N-term)", "Amidated (Protein C-term)"}})
  {
  for (const string decoys : {"auto", "generate"})
  {
  p.setValue("modifications:variable", variable);
  p.setValue("decoys", decoys);
  p.setValue("decoy_method", "keep_termini");
  vector<ProteinIdentification> proteins[2];
  PeptideIdentificationList ids[2];
  for (int i = 0; i < 2; ++i)
  {
    p.setValue("peptide:protein_mapping", i == 0 ? "index" : "PeptideIndexing");
    algo.setParameters(p);
    PeakMap input = spectra;
    TEST_EQUAL(algo.search(input, db, proteins[i], ids[i]) == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
    // the run identifier and date are those of the moment of the search
    for (auto& id : ids[i]) id.setIdentifier("");
    proteins[i][0].setIdentifier("");
    proteins[i][0].setDateTime(DateTime());
  }
  TEST_EQUAL(ids[0].size(), peptides.size())
  TEST_EQUAL(ids[1].size(), peptides.size())
  TEST_TRUE(ids[0] == ids[1])
  TEST_TRUE(proteins[0] == proteins[1])
  Size target_decoy = 0;
  for (const auto& id : ids[0])
  {
    for (const auto& hit : id.getHits()) target_decoy += hit.getMetaValue("target_decoy").toString() == "target+decoy" ? 1 : 0;
  }
  if (decoys == "auto") TEST_TRUE(target_decoy > 0)
  }
  }
}
END_SECTION

START_SECTION(([EXTRA] resolveDecoyStrategy_ detects the decoy marker of large databases as DecoyHelper does))
{
  // Large enough for the parallel detection; checked against DecoyHelper::findDecoyString()
  const auto make_db = [](const std::function<string(Size)>& identifier)
  {
    vector<FASTAFile::FASTAEntry> db;
    for (Size i = 0; i < 10000; ++i) db.push_back({identifier(i), "", "PEPTIDEK"});
    return db;
  };
  const vector<vector<FASTAFile::FASTAEntry>> dbs = {
    make_db([](Size i) { return (i % 2 ? "DECOY_" : "") + string("P") + std::to_string(i); }),
    make_db([](Size i) { return (i % 2 ? (i < 9000 ? "DECOY_" : "decoy_") : "") + string("P") + std::to_string(i); }), // last spelling
    make_db([](Size i) { return (i % 5 < 3 ? "rev_" : "") + string("sp|P") + std::to_string(i); }),
    make_db([](Size i) { return string("P") + std::to_string(i) + (i % 2 ? "_REVERSED" : ""); }),
    make_db([](Size i) { return string("P") + std::to_string(i) + (i % 2 ? "_rev" : ""); }),
    make_db([](Size i) { return (i % 4 == 1 ? "DECOY_" : "") + string("P") + std::to_string(i) + (i % 4 == 3 ? "_decoy" : ""); }), // as often
    make_db([](Size i) { return (i % 10 == 1 ? "XXX_" : "") + string("P") + std::to_string(i); }), // too few
    make_db([](Size i) { return (i % 2 ? (i % 3 ? "DECOY_" : "REV_") : "") + string("P") + std::to_string(i); })}; // no single one
  for (const auto& db : dbs)
  {
    FASTAContainer<TFI_Vector> container(db);
    const DecoyHelper::Result expected = DecoyHelper::findDecoyString(container, true);
    ProSEAlgorithm_test algo;
    Param p = algo.getParameters();
    p.setValue("decoys", "auto");
    p.setValue("decoy_prefix", "NOT_IN_THE_DATABASE_");
    algo.setParameters(p);
    // The decoys are those of the detected spelling (as PeptideIndexing finds them): of the second database, whose
    // decoys carry two spellings, only 500 of 10000 entries. So few decoys are refused.
    if (expected.success)
    {
      const Size decoys = static_cast<Size>(std::count_if(db.begin(), db.end(), [&](const FASTAFile::FASTAEntry& e)
        { return expected.is_prefix ? e.identifier.starts_with(expected.name) : e.identifier.ends_with(expected.name); }));
      if (decoys < (db.size() - decoys) / 2)
      {
        TEST_EQUAL(decoys, 500)
        TEST_EXCEPTION(Exception::InvalidParameter, algo.resolveDecoyStrategy_(db))
        continue;
      }
    }
    const ProSEAlgorithm_test::DecoyStrategy_ s = algo.resolveDecoyStrategy_(db);
    TEST_EQUAL(s.generate, !expected.success)
    if (expected.success)
    {
      TEST_STRING_EQUAL(s.decoy_string, expected.name)
      TEST_EQUAL(s.is_prefix, expected.is_prefix)
    }
  }
}
END_SECTION

START_SECTION(([EXTRA] fragment:mass_tolerance must be finite and positive for every scoring method))
{
  // HyperScore::computeMassAccuracy() rejects such a tolerance; it is checked when the parameters are set, not
  // on a worker thread of the parallel scoring loop (where it terminated the process). HyperScore and the fragment
  // index cannot match with it either: 0, negative and NaN tolerances gave no hits and infinity inflated scores, so
  // 'auto' and 'hyperscore' reject it too.
  for (const std::string method : {"mass_accuracy", "auto", "hyperscore"})
  {
    for (const std::string unit : {"ppm", "Da"})
    {
      for (const double tolerance : {0.0, -1.0, std::numeric_limits<double>::infinity(), std::numeric_limits<double>::quiet_NaN()})
      {
        for (const std::string local_evidence : {"false", "true"})
        {
          ProSEAlgorithm_test prose;
          Param p = prose.getParameters();
          p.setValue("scoring:method", method);
          p.setValue("fragment:mass_tolerance", tolerance);
          p.setValue("fragment:mass_tolerance_unit", unit);
          p.setValue("annotate:local_fragment_evidence", local_evidence);
          p.setValue("fragment:deisotope", "false");
          p.setValue("calibration:enabled", "false");
          TEST_EXCEPTION(Exception::InvalidParameter, prose.setParameters(p))
        }
      }
    }
  }
  ProSEAlgorithm_test prose;
  Param p = prose.getParameters();
  p.setValue("scoring:method", "auto");
  p.setValue("fragment:mass_tolerance", 20.0);
  p.setValue("fragment:mass_tolerance_unit", "ppm");
  prose.setParameters(p);
  TEST_EQUAL(prose.mass_accuracy_score_, true)
  p.setValue("fragment:mass_tolerance", 0.5);
  p.setValue("fragment:mass_tolerance_unit", "Da");
  prose.setParameters(p);
  TEST_EQUAL(prose.mass_accuracy_score_, false)
}
END_SECTION

START_SECTION(([EXTRA] every variable modification that a fixed one excludes is reported))
{
  // A residue and a terminus carry one modification each, so the index does not apply a variable modification where a
  // fixed one sits on the same residue (Carbamidomethyl (C) fixed and variable, Glutathione (C) with Carbamidomethyl
  // (C) fixed) or terminus (also one with a residue preference, Gln->pyro-Glu (N-term Q) with TMT6plex (N-term)
  // fixed). Each is reported. For a modification that is fixed as well, the remedy is to remove the fixed one.
  const auto warnings = [](const std::vector<std::string>& fixed, const std::vector<std::string>& variable)
  {
    std::ostringstream captured;
    OPENMS_LOG_WARN.insert(captured);
    ProSEAlgorithm algo;
    Param p = algo.getParameters();
    p.setValue("modifications:fixed", fixed);
    p.setValue("modifications:variable", variable);
    algo.setParameters(p);
    OPENMS_LOG_WARN.remove(captured);
    return captured.str();
  };
  const std::string fixed_too = "remove it from modifications:fixed";
  {
    const std::string w = warnings({"Carbamidomethyl (C)"}, {"Carbamidomethyl (C)"});
    TEST_EQUAL(w.find("'Carbamidomethyl (C)' is not searched") != std::string::npos, true)
    TEST_EQUAL(w.find(fixed_too) != std::string::npos, true)
  }
  {
    const std::string w = warnings({"Carbamidomethyl (C)"}, {"Glutathione (C)", "Oxidation (M)"});
    TEST_EQUAL(w.find("'Glutathione (C)' is not searched") != std::string::npos, true)
    TEST_EQUAL(w.find(fixed_too) == std::string::npos, true)
    TEST_EQUAL(w.find("'Oxidation (M)'") == std::string::npos, true)
  }
  {
    const std::string w = warnings({"TMT6plex (N-term)"}, {"Gln->pyro-Glu (N-term Q)"});
    TEST_EQUAL(w.find("'Gln->pyro-Glu (N-term Q)' is not searched") != std::string::npos, true)
  }
  {
    const std::string w = warnings({"TMT6plex (N-term)"}, {"TMT6plex (N-term)", "Deamidated (N)"});
    TEST_EQUAL(w.find("'TMT6plex (N-term)' is not searched") != std::string::npos, true)
    TEST_EQUAL(w.find(fixed_too) != std::string::npos, true)
  }
  {
    // searched: a residue-specific terminal modification next to a fixed modification of the residue
    const std::string w = warnings({"Carbamidomethyl (C)"}, {"Ammonia-loss (N-term C)", "Oxidation (M)", "Acetyl (N-term)"});
    TEST_EQUAL(w.find("is not searched") == std::string::npos, true)
  }
}
END_SECTION

START_SECTION(([EXTRA] an exception after the calibration pass leaves the tolerances and the progress display as they were))
{
  // Calibration narrows the precursor tolerances of the instance (and of the index of the search context) for the main
  // search; they were restored only on the return paths. An exception after the calibration pass (a worker exception
  // that the scoring loop rethrows, std::bad_alloc, ...) left them narrowed for the next search of a caller that
  // catches it. Here the progress display throws when the scoring starts. Both search paths: one search context and
  // database chunks (database:chunk_size).
  const vector<double> ppm_shifts = {0.0, 2.0, 4.0, 5.0, 6.0, 7.0, 7.0, 8.0, 9.0, 10.0, 12.0, 14.0};
  vector<FASTAFile::FASTAEntry> fasta_db = calibration_fasta_db_();
  fasta_db.push_back({"P02", "Test", "MKWVTFISLLLLFSSAYSRGVFRRDTHKSEIAHRFKDLGEEHFKGLVLIAFSQYLQQCPFDEHVK"});
  for (const Int chunk_size : {0, 1})
  {
    const auto configure = [chunk_size](ProSEAlgorithm& algo)
    {
      configure_calibration_params_(algo, /*lower_ppm*/ 20.0, /*upper_ppm*/ 30.0, /*min_psms*/ 3);
      Param p = algo.getParameters();
      p.setValue("database:chunk_size", chunk_size);
      algo.setParameters(p);
    };
    ProSEAlgorithm_test fresh;
    configure(fresh);
    PeakMap spectra = build_calibration_spectra_(ppm_shifts);
    vector<ProteinIdentification> fresh_proteins;
    PeptideIdentificationList fresh_peptides;
    fresh.search(spectra, fasta_db, fresh_proteins, fresh_peptides);

    ProSEAlgorithm_test algo;
    configure(algo);
    int starts = 0, ends = 0;
    algo.setLogger(new CountingProgressLogger(starts, ends, "Scoring"));
    std::ostringstream info;
    OPENMS_LOG_INFO.insert(info);
    spectra = build_calibration_spectra_(ppm_shifts);
    vector<ProteinIdentification> proteins;
    PeptideIdentificationList peptides;
    TEST_EXCEPTION(Exception::InvalidValue, algo.search(spectra, fasta_db, proteins, peptides))
    OPENMS_LOG_INFO.remove(info);
    TEST_EQUAL(info.str().find("-> window [-") != std::string::npos, true) // the calibration narrowed the window
    TEST_REAL_SIMILAR(algo.precursor_mass_tolerance_lower_, 20.0)
    TEST_REAL_SIMILAR(algo.precursor_mass_tolerance_upper_, 30.0)
    TEST_EQUAL(starts, ends)

    // the instance searches as a fresh one
    algo.setLogType(ProgressLogger::NONE);
    spectra = build_calibration_spectra_(ppm_shifts);
    proteins.clear();
    peptides.clear();
    algo.search(spectra, fasta_db, proteins, peptides);
    TEST_EQUAL(peptides.size(), fresh_peptides.size())
    ABORT_IF(peptides.size() != fresh_peptides.size())
    for (Size i = 0; i < peptides.size(); ++i)
    {
      TEST_EQUAL(peptides[i].getHits().size(), fresh_peptides[i].getHits().size())
      if (!peptides[i].getHits().empty() && !fresh_peptides[i].getHits().empty())
      {
        TEST_EQUAL(peptides[i].getHits()[0].getSequence(), fresh_peptides[i].getHits()[0].getSequence())
        TEST_REAL_SIMILAR(peptides[i].getHits()[0].getScore(), fresh_peptides[i].getHits()[0].getScore())
      }
    }
  }

  // A worker exception of the scoring or calibration loop (HyperScore::computeMassAccuracy() rejects the tolerance,
  // set here past setParameters()) is rethrown after the loop; the progress display it started ends as well.
  for (const std::string calibration : {"false", "true"})
  {
    ProSEAlgorithm_test algo;
    configure_calibration_params_(algo, 20.0, 30.0, 3);
    Param p = algo.getParameters();
    p.setValue("scoring:method", "mass_accuracy");
    p.setValue("calibration:enabled", calibration);
    algo.setParameters(p);
    algo.fragment_mass_tolerance_ = 0.0;
    int starts = 0, ends = 0;
    algo.setLogger(new CountingProgressLogger(starts, ends));
    PeakMap spectra = build_calibration_spectra_(ppm_shifts);
    vector<ProteinIdentification> proteins;
    PeptideIdentificationList peptides;
    TEST_EXCEPTION(Exception::InvalidParameter, algo.search(spectra, fasta_db, proteins, peptides))
    TEST_EQUAL(starts > 0, true)
    TEST_EQUAL(starts, ends)
  }
}
END_SECTION

START_SECTION(([EXTRA] rescore_reuse:max_train draws its training spectra at random from the whole run))
{
  // (user rule: a capped training samples from the entire input, seeded, by spectrum; not the first N)
  const Size n = 100000;
  for (const UInt64 seed : {UInt64(1), UInt64(42)})
  {
    for (const double fraction : {0.02, 0.1, 0.5})
    {
      std::vector<Size> per_decile(10, 0);
      Size drawn = 0, last = 0;
      for (Size s = 0; s < n; ++s)
      {
        if (!ProSEAlgorithm::reuseTrainingDraw(seed, 0, s, fraction)) continue;
        ++drawn;
        ++per_decile[s * 10 / n];
        last = s;
      }
      const double expected = 0.95 * fraction * static_cast<double>(n);
      TEST_TRUE(std::fabs(static_cast<double>(drawn) - expected) < 0.05 * expected)
      // not a prefix: every tenth of the run contributes about its share, the sample reaches the end of the run
      for (const Size d : per_decile) TEST_TRUE(std::fabs(static_cast<double>(d) - expected / 10.0) < 0.2 * expected / 10.0)
      TEST_TRUE(last >= n - n / 100)
      // seeded: the same draw again, another seed or file draws other spectra
      Size same = 0, other_seed = 0, other_file = 0;
      for (Size s = 0; s < 2000; ++s)
      {
        const bool a = ProSEAlgorithm::reuseTrainingDraw(seed, 0, s, fraction);
        same += a == ProSEAlgorithm::reuseTrainingDraw(seed, 0, s, fraction) ? 1 : 0;
        other_seed += a != ProSEAlgorithm::reuseTrainingDraw(seed + 1, 0, s, fraction) ? 1 : 0;
        other_file += a != ProSEAlgorithm::reuseTrainingDraw(seed, 1, s, fraction) ? 1 : 0;
      }
      TEST_EQUAL(same, 2000)
      TEST_TRUE(other_seed > 0)
      TEST_TRUE(other_file > 0)
    }
    // calibration and training draws are disjoint at every fraction (also both at 1, where together they draw every
    // spectrum); the calibration spectra are about 5 % of the run and spread over it as well
    Size drawn_all = 0, calibration_all = 0, both = 0, neither = 0;
    std::vector<Size> calibration_per_decile(10, 0);
    for (Size s = 0; s < n; ++s)
    {
      const bool t = ProSEAlgorithm::reuseTrainingDraw(seed, 0, s, 1.0), c = ProSEAlgorithm::reuseCalibrationDraw(seed, 0, s, 1.0);
      drawn_all += t ? 1 : 0;
      calibration_all += c ? 1 : 0;
      both += t && c ? 1 : 0;
      neither += !t && !c ? 1 : 0;
      if (c) ++calibration_per_decile[s * 10 / n];
      for (const double f : {0.1, 0.5})
      {
        both += ProSEAlgorithm::reuseTrainingDraw(seed, 0, s, f) && ProSEAlgorithm::reuseCalibrationDraw(seed, 0, s, f) ? 1 : 0;
      }
    }
    TEST_EQUAL(both, 0)
    TEST_EQUAL(neither, 0)
    TEST_TRUE(std::fabs(static_cast<double>(drawn_all) - 0.95 * n) < 0.01 * n)
    TEST_TRUE(std::fabs(static_cast<double>(calibration_all) - 0.05 * n) < 0.01 * n)
    for (const Size d : calibration_per_decile) TEST_TRUE(std::fabs(static_cast<double>(d) - 0.005 * n) < 0.2 * 0.005 * n)
  }
}
END_SECTION

START_SECTION(([EXTRA] decoy_method keep_termini: the DecoyDatabase construction gives one decoy per target candidate in every subclass))
{
  // Trypsin/P, clipping on, Oxidation (M): every target peptide occurrence (internal, protein N-terminal with M, without
  // M, Met-clipped) has a decoy occurrence of the same subclass, start and length. Expected decoys written by hand from
  // DecoyDatabase's rule: per tryptic segment (no missed cleavage) the first and last residue and every K, R, P stay.
  vector<FASTAFile::FASTAEntry> fasta_db = {
    {"P1", "", "MAGESTLKDEFGHIKPLMNQSTAR"},   // segments MAGESTLK | DEFGHIK | PLMNQSTAR
    {"P2", "", "SAGEFTLKWVYDNMR"},             // no initial M
    {"P3", "", "MQACDEFGKNPWTYVHDER"},         // Met-clip of QACDEFGK
  };
  ProSEAlgorithm algo;
  Param p = algo.getParameters();
  p.setValue("decoys", "generate");
  p.setValue("decoy_method", "keep_termini");
  p.setValue("decoy_parity_report", "true");
  p.setValue("enzyme", "Trypsin/P");
  p.setValue("peptide:clip_nterm_methionine", "true");
  p.setValue("peptide:min_size", 4);
  p.setValue("peptide:max_size", 40);
  p.setValue("peptide:missed_cleavages", 2);
  p.setValue("modifications:fixed", std::vector<std::string>{});
  p.setValue("modifications:variable", std::vector<std::string>{"Oxidation (M)"});
  algo.setParameters(p);
  ProSEAlgorithm::SearchContext ctx = algo.prepareContext(fasta_db);
  std::map<std::string, std::string> seq;
  for (const auto& e : ctx.db) seq[e.identifier] = e.sequence;
  TEST_EQUAL(ctx.db.size(), 6)
  TEST_STRING_EQUAL(seq["DECOY_P1"], "MLTSEGAKDIHGFEKPATSQNMLR")
  TEST_STRING_EQUAL(seq["DECOY_P2"], "SLTFEGAKWMNDYVR")
  TEST_STRING_EQUAL(seq["DECOY_P3"], "MGFEDCAQKNPEDHVYTWR")
  // occurrence parity per (subclass): kept index entries + occurrences removed by deduplication
  std::map<std::pair<bool, int>, Size> occ;
  const auto& peps = ctx.fragment_index.getPeptides();
  auto add = [&](UInt32 prot, Size start)
  {
    const FASTAFile::FASTAEntry& e = ctx.db[prot];
    const bool decoy = e.identifier.rfind("DECOY_", 0) == 0;
    const int cls = start == 0 ? (e.sequence[0] == 'M' ? 1 : 2) : ((start == 1 && e.sequence[0] == 'M') ? 3 : 0);
    ++occ[{decoy, cls}];
  };
  for (const auto& pe : peps) add(pe.protein_idx, pe.sequence_.first);
  for (const auto& ro : ctx.fragment_index.getRemovedOccurrences()) add(ro.protein_idx, ro.start);
  for (int cls = 0; cls < 4; ++cls) TEST_EQUAL((occ[{false, cls}]), (occ[{true, cls}]))
  TEST_TRUE(occ[std::make_pair(false, 3)] > 0)
  TEST_TRUE(occ[std::make_pair(false, 1)] > 0)
  TEST_TRUE(occ[std::make_pair(false, 2)] > 0)

  // with variable Acetyl (Protein N-term): the acetylated protein N-terminal and Met-clipped peptidoforms of targets and
  // decoys are equal in number per subclass
  {
    Param pa = p;
    pa.setValue("modifications:variable", std::vector<std::string>{"Oxidation (M)", "Acetyl (Protein N-term)"});
    algo.setParameters(pa);
    ProSEAlgorithm::SearchContext ctx_ac = algo.prepareContext(fasta_db);
    std::map<std::pair<bool, int>, Size> acetylated;
    const auto& peps_ac = ctx_ac.fragment_index.getPeptides();
    for (const auto& pe : peps_ac)
    {
      const AASequence seq = ctx_ac.fragment_index.reconstructModifiedSequence(pe, ctx_ac.db);
      if (!seq.hasNTerminalModification()) continue;
      const FASTAFile::FASTAEntry& e = ctx_ac.db[pe.protein_idx];
      const int cls = pe.sequence_.first == 0 ? 1 : 3;
      ++acetylated[std::make_pair(e.identifier.rfind("DECOY_", 0) == 0, cls)];
    }
    TEST_TRUE(acetylated[std::make_pair(false, 1)] > 0)
    TEST_TRUE(acetylated[std::make_pair(false, 3)] > 0)
    TEST_EQUAL(acetylated[std::make_pair(false, 1)], acetylated[std::make_pair(true, 1)])
    TEST_EQUAL(acetylated[std::make_pair(false, 3)], acetylated[std::make_pair(true, 3)])
  }

  // default decoy_method 'reverse' unchanged: DecoyGenerator::reversePeptides with the initial Met kept
  p.setValue("decoy_method", "reverse");
  algo.setParameters(p);
  ProSEAlgorithm::SearchContext ctx_rev = algo.prepareContext(fasta_db);
  DecoyGenerator dg;
  for (const auto& e : ctx_rev.db)
  {
    if (e.identifier.rfind("DECOY_", 0) != 0) continue;
    const std::string t = std::find_if(fasta_db.begin(), fasta_db.end(), [&](const auto& x) { return "DECOY_" + x.identifier == e.identifier; })->sequence;
    const bool met = t[0] == 'M';
    std::string expected = dg.reversePeptides(AASequence::fromString(met ? t.substr(1) : t), "Trypsin/P").toString();
    if (met) expected.insert(expected.begin(), 'M');
    TEST_STRING_EQUAL(e.sequence, expected)
  }
}
END_SECTION

START_SECTION(([EXTRA] decoy_method keep_termini: every enzyme, the decoys have the cleavage sites of their targets))
{
  // Random proteins (with K, R, P, M and runs of them; also the ambiguity codes X, B, J and Z) and every enzyme: the
  // generated decoys equal the construction with ProteaseDigestion::digestUnmodified() (regex; so the segments without
  // the regex are the same) in which every residue the cleavage rule names and P stay in place, and they have the
  // cleavage sites of their target. Lys-N's rule is not of the simple form (regex path); 1000 proteins, so that the
  // decoys are generated in parallel.
  std::mt19937 rng(11);
  const std::string letters = "ACDEFGHIKLMNPQRSTVWYKRPKRPXBJZ";
  vector<FASTAFile::FASTAEntry> fasta_db;
  for (int i = 0; i < 1000; ++i)
  {
    std::string sequence = (i % 3 == 0) ? "M" : "";
    const int length = 1 + static_cast<int>(rng() % 60);
    for (int k = 0; k < length; ++k) sequence += letters[rng() % letters.size()];
    fasta_db.push_back({"P" + std::to_string(i), "", sequence});
  }
  // boundaries: sites at 1 and at size - 1, consecutive sites, a blocked site, a site at the end; blocked sites of
  // other enzymes (Chymotrypsin, Glu-C+P) and the paired sites of Formic_acid
  for (const std::string sequence : {"K", "AK", "KA", "KKA", "KP", "KRP", "MKR", "RPKA", "DEKKRRPPMD", "FWYLMDE",
                                     "AGFPDEKSTL", "GWPAYPSLTEPKD", "ADGDDSEDAK"})
  {
    fasta_db.push_back({"B" + std::to_string(fasta_db.size()), "", sequence});
  }
  // every enzyme of the ProteaseDB that keep_termini accepts (simple rules without the regex, the others with it)
  StringList enzymes;
  ProteaseDB::getInstance()->getAllNames(enzymes);
  enzymes.erase(std::remove_if(enzymes.begin(), enzymes.end(), [](const std::string& e)
                { return e == EnzymaticDigestion::UnspecificCleavage || e == EnzymaticDigestion::NoCleavage; }), enzymes.end());
  TEST_TRUE(enzymes.size() > 20)
  for (const std::string& enzyme : enzymes)
  {
    ProSEAlgorithm algo;
    Param p = algo.getParameters();
    p.setValue("decoys", "generate");
    p.setValue("decoy_method", "keep_termini");
    p.setValue("enzyme", enzyme);
    p.setValue("peptide:min_size", 6);
    p.setValue("modifications:fixed", std::vector<std::string>{});
    p.setValue("modifications:variable", std::vector<std::string>{});
    algo.setParameters(p);
    ProSEAlgorithm::SearchContext ctx = algo.prepareContext(fasta_db);
    ProteaseDigestion digestion;
    digestion.setEnzyme(enzyme);
    digestion.setMissedCleavages(0);
    digestion.setSpecificity(EnzymaticDigestion::SPEC_FULL);
    std::map<std::string, std::string> decoy_of;
    for (const auto& e : ctx.db) if (e.identifier.rfind("DECOY_", 0) == 0) decoy_of[e.identifier.substr(6)] = e.sequence;
    TEST_EQUAL(decoy_of.size(), fasta_db.size())
    // the residues that stay in place: the letters of the cleavage rule (no rule here has a range) and P
    std::string fixed = "P";
    for (const char c : ProteaseDB::getInstance()->getEnzyme(enzyme)->getRegEx())
    {
      if (c >= 'A' && c <= 'Z' && fixed.find(c) == std::string::npos) fixed += c;
    }
    Size equal = 0, same_sites = 0;
    for (const auto& target : fasta_db)
    {
      std::vector<std::pair<Size, Size>> spans, decoy_spans;
      digestion.digestUnmodified(target.sequence, spans, 1, 0);
      std::string expected = target.sequence;
      for (const auto& [start, length] : spans)
      {
        expected.replace(start, length, MRMDecoy::reversePeptideLight(target.sequence.substr(start, length), {}, true, true, fixed).first);
      }
      const std::string& decoy = decoy_of[target.identifier];
      equal += decoy == expected ? 1 : 0;
      digestion.digestUnmodified(decoy, decoy_spans, 1, 0);
      same_sites += decoy_spans == spans ? 1 : 0;
    }
    TEST_EQUAL(equal, fasta_db.size())
    TEST_EQUAL(same_sites, fasta_db.size())
    // Trypsin/P: the decoys of the fixed residues "KRP" (DecoyDatabase -Decoy:non_shuffle_pattern K,P,R) are unchanged
    if (enzyme == "Trypsin/P")
    {
      Size krp = 0;
      for (const auto& target : fasta_db)
      {
        std::vector<std::pair<Size, Size>> spans;
        digestion.digestUnmodified(target.sequence, spans, 1, 0);
        std::string expected = target.sequence;
        for (const auto& [start, length] : spans)
        {
          expected.replace(start, length, MRMDecoy::reversePeptideLight(target.sequence.substr(start, length), {}, true, true, "KRP").first);
        }
        krp += decoy_of[target.identifier] == expected ? 1 : 0;
      }
      TEST_EQUAL(krp, fasta_db.size())
    }
  }
}
END_SECTION

START_SECTION(([EXTRA] decoy_method keep_termini with Chymotrypsin: F, Y, W, L before P stay in place))
{
  // Written by hand. Chymotrypsin cleaves after F, Y, W, L (and J, X) unless P follows. In AGFPDEKSTL the F before P
  // lies inside the only segment: A, F, P and L stay, the rest is reversed. With the fixed residues K, R, P of Trypsin
  // the F moved instead (ATSPEDKFGL, a new site after F). GWPAYPSLTEPKD, segments GWPAYPSL | TEPKD: W and Y before P
  // stay, the decoy has the one site after L (K, R, P: GSPYAPWL, new sites after Y and W).
  vector<FASTAFile::FASTAEntry> fasta_db = {{"P1", "", "AGFPDEKSTL"}, {"P2", "", "GWPAYPSLTEPKD"}, {"P3", "", "MSTYEAKFGWLDR"}};
  ProSEAlgorithm algo;
  Param p = algo.getParameters();
  p.setValue("decoys", "generate");
  p.setValue("decoy_method", "keep_termini");
  p.setValue("enzyme", "Chymotrypsin");
  p.setValue("peptide:min_size", 4);
  p.setValue("modifications:fixed", std::vector<std::string>{});
  p.setValue("modifications:variable", std::vector<std::string>{});
  algo.setParameters(p);
  ProSEAlgorithm::SearchContext ctx = algo.prepareContext(fasta_db);
  std::map<std::string, std::string> seq;
  for (const auto& e : ctx.db) seq[e.identifier] = e.sequence;
  TEST_EQUAL(ctx.db.size(), 6)
  TEST_STRING_EQUAL(seq["DECOY_P1"], "ATFPSKEDGL")
  TEST_STRING_EQUAL(seq["DECOY_P2"], "GWPSYPALTKPED")
  // segments MSTY | EAKF | GW | L | DR: the first and last residue of each stay; K is reversed like the residues other
  // than F, Y, W, L, J, X and P (K, R, P kept it in place: MTSYEAKFGWLDR)
  TEST_STRING_EQUAL(seq["DECOY_P3"], "MTSYEKAFGWLDR")
}
END_SECTION

START_SECTION(([EXTRA] AnnotatedHit_::hasBetterScore orders equal scores as develop, with modifications by id))
{
  using Hit = ProSEAlgorithm_test::AnnotatedHit_;
  const auto hit = [](const std::string& sequence)
  {
    Hit h;
    h.sequence = AASequence::fromString(sequence);
    h.score = 10.0;
    h.applied_charge = 2;
    return h;
  };
  // positional isomers: no modification comes first, so the later site wins (AASequence::operator< on develop)
  const Hit early = hit("PEPS(Phospho)TSIDEK"), late = hit("PEPSTS(Phospho)IDEK");
  TEST_TRUE(Hit::hasBetterScore(late, early))
  TEST_FALSE(Hit::hasBetterScore(early, late))
  TEST_EQUAL(Hit::hasBetterScore(late, early), late.sequence < early.sequence)
  TEST_TRUE(Hit::hasBetterScore(hit("PEPSTSIDEK"), hit(".(Acetyl)PEPSTSIDEK")))
  // two modifications of one residue: by full id, not by address
  TEST_TRUE(Hit::hasBetterScore(hit("PEPM(Dioxidation)IDEK"), hit("PEPM(Oxidation)IDEK")))
  TEST_FALSE(Hit::hasBetterScore(hit("PEPM(Oxidation)IDEK"), hit("PEPM(Dioxidation)IDEK")))
  // a higher score still wins, and identical sequences fall back to the charge
  Hit better = early;
  better.score = 11.0;
  TEST_TRUE(Hit::hasBetterScore(better, late))
  Hit charge3 = late;
  charge3.applied_charge = 3;
  TEST_TRUE(Hit::hasBetterScore(late, charge3))
}
END_SECTION

START_SECTION((static void stratumQValues(PeptideIdentificationList& peptide_ids)))
{
  // grouped TDC per stratum: q = (decoys + 1) / targets, ties decoys first, monotone from the bottom
  struct H { double score; bool decoy; char before; int start; bool rescored; };
  const std::vector<H> hs = {
    {5, false, 'K', 10, true}, {4, false, 'K', 10, true}, {4, true, 'K', 10, true}, {3, false, 'R', 20, true},
    {2, true, 'K', 30, true}, {1, false, 'K', 40, true},                        // stratum other
    {9, false, PeptideEvidence::N_TERMINAL_AA, 0, true}, {8, false, 'M', 1, true},  // stratum protein_nterm
    {7, false, 'K', 5, false}};                                                  // not rescored
  PeptideIdentificationList pids;
  for (const H& h : hs)
  {
    PeptideHit hit;
    hit.setSequence(AASequence::fromString("PEPTIDEK"));
    hit.setTargetDecoyType(h.decoy ? PeptideHit::TargetDecoyType::DECOY : PeptideHit::TargetDecoyType::TARGET);
    if (h.rescored) hit.setMetaValue("percolator_score", h.score);
    PeptideEvidence ev;
    ev.setProteinAccession(h.decoy ? "DECOY_P" : "P");
    ev.setAABefore(h.before);
    ev.setStart(h.start);
    hit.setPeptideEvidences(std::vector<PeptideEvidence>{ev});
    PeptideIdentification pid;
    pid.setHits(std::vector<PeptideHit>{hit});
    pids.push_back(pid);
  }
  // a Met-clipped evidence together with an internal one: stratum 'other'
  {
    PeptideEvidence a, b;
    a.setAABefore('M'); a.setStart(1); b.setAABefore('K'); b.setStart(50);
    pids[5].getHits()[0].setPeptideEvidences(std::vector<PeptideEvidence>{a, b});
  }
  ProSEAlgorithm::stratumQValues(pids);
  const std::vector<double> expected = {2.0 / 3, 2.0 / 3, 2.0 / 3, 2.0 / 3, 0.75, 0.75, 0.5, 0.5, 1.0};
  const std::vector<std::string> stratum = {"other", "other", "other", "other", "other", "other", "protein_nterm", "protein_nterm", ""};
  for (Size i = 0; i < pids.size(); ++i)
  {
    const PeptideHit& hit = pids[i].getHits()[0];
    TEST_REAL_SIMILAR(double(hit.getMetaValue("stratum_q_value")), expected[i])
    TEST_STRING_EQUAL(hit.metaValueExists("stratum") ? hit.getMetaValue("stratum").toString() : std::string(), stratum[i])
  }
  // Large strata (the parallel stable sort), many ties, and strata with NaN scores (the former sort of rows of the former
  // size): the q-values of the former serial annotation, computed here as it did
  for (const bool with_nan : {false, true})
  {
    std::mt19937 rng(with_nan ? 7 : 3);
    PeptideIdentificationList many;
    for (Size i = 0; i < 80000; ++i) // (stratum 'other' above 65,536 rows: the parallel stable sort without NaN)
    {
      PeptideHit hit;
      hit.setSequence(AASequence::fromString("PEPTIDEK"));
      const bool decoy = rng() % 3 == 0;
      hit.setTargetDecoyType(decoy ? PeptideHit::TargetDecoyType::DECOY : PeptideHit::TargetDecoyType::TARGET);
      const double score = (with_nan && rng() % 50 == 0) ? std::numeric_limits<double>::quiet_NaN() : static_cast<double>(rng() % 200) / 8.0;
      hit.setMetaValue("percolator_score", score);
      PeptideEvidence ev;
      ev.setAABefore(rng() % 10 == 0 ? PeptideEvidence::N_TERMINAL_AA : 'K');
      ev.setStart(rng() % 10 == 0 ? 0 : 20);
      hit.setPeptideEvidences(std::vector<PeptideEvidence>{ev});
      PeptideIdentification pid;
      pid.setHits(std::vector<PeptideHit>{hit});
      many.push_back(pid);
    }
    // the former annotation (int16)
    struct Row { double score; bool decoy; Size index; };
    std::vector<Row> rows[2];
    for (Size i = 0; i < many.size(); ++i)
    {
      const PeptideHit& hit = many[i].getHits()[0];
      const int g = hit.getPeptideEvidences()[0].getAABefore() == PeptideEvidence::N_TERMINAL_AA ? 1 : 0;
      rows[g].push_back({static_cast<double>(hit.getMetaValue("percolator_score")), hit.isDecoy(), i});
    }
    std::vector<double> expected_q(many.size(), -1.0);
    for (auto& r : rows)
    {
      std::stable_sort(r.begin(), r.end(), [](const Row& a, const Row& b) { return a.score > b.score || (a.score == b.score && a.decoy && !b.decoy); });
      std::vector<double> q(r.size());
      Size targets = 0, decoys = 0;
      for (Size i = 0; i < r.size(); ++i)
      {
        (r[i].decoy ? decoys : targets) += 1;
        q[i] = std::min(1.0, static_cast<double>(decoys + 1) / static_cast<double>(std::max<Size>(targets, 1)));
      }
      for (Size i = r.size(); i-- > 1;) q[i - 1] = std::min(q[i - 1], q[i]);
      for (Size i = 0; i < r.size(); ++i) expected_q[r[i].index] = q[i];
    }
    ProSEAlgorithm::stratumQValues(many);
    Size equal = 0;
    for (Size i = 0; i < many.size(); ++i) equal += static_cast<double>(many[i].getHits()[0].getMetaValue("stratum_q_value")) == expected_q[i] ? 1 : 0;
    TEST_EQUAL(equal, many.size())
  }
}
END_SECTION

END_TEST
