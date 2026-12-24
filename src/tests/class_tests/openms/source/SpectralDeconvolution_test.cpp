// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Jihyung Kim$
// $Authors: Jihyung Kim$
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

///////////////////////////
#include <OpenMS/ANALYSIS/TOPDOWN/SpectralDeconvolution.h>
#include <OpenMS/FORMAT/MzMLFile.h>
///////////////////////////

using namespace OpenMS;
using namespace std;

/// makes the protected setter available, as FLASHDeconvAlgorithm of OpenMS-TopDown does
struct SharingDeconvolution : SpectralDeconvolution
{
  using SpectralDeconvolution::setSharedAveragine_;
};

/// Reads the private pools, to test that their memory is freed: access is not checked for the arguments of an explicit instantiation.
template <auto... pools>
struct PoolReader
{
  /// allocated elements of the pools
  friend std::vector<Size> poolCapacities(const SpectralDeconvolution& sd)
  {
    return {Size((sd.*pools).capacity())...};
  }
};
std::vector<Size> poolCapacities(const SpectralDeconvolution& sd);
template struct PoolReader<&SpectralDeconvolution::mz_intensities_pool_, &SpectralDeconvolution::exact_mz_positions_pool_,
                           &SpectralDeconvolution::mz_bin_index_reverse_pool_, &SpectralDeconvolution::peak_bin_numbers_pool_,
                           &SpectralDeconvolution::candidate_pool_>;

/// true if both spectra are not empty and hold the same masses (mono mass, intensity, charge and peaks)
bool sameMasses(const DeconvolvedSpectrum& a, const DeconvolvedSpectrum& b)
{
  if (a.empty() || a.size() != b.size()) { return false; }
  for (Size i = 0; i < a.size(); ++i)
  {
    if (! (a[i] == b[i]) || a[i].getRepAbsCharge() != b[i].getRepAbsCharge() || a[i].size() != b[i].size()) { return false; }
    for (Size j = 0; j < a[i].size(); ++j)
    {
      if (a[i][j].mz != b[i][j].mz || a[i][j].intensity != b[i][j].intensity) { return false; }
    }
  }
  return true;
}

START_TEST(SpectralDeconvolution, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

SpectralDeconvolution* ptr = 0;
SpectralDeconvolution* null_ptr = 0;
START_SECTION(SpectralDeconvolution())
{
  ptr = new SpectralDeconvolution();
  TEST_NOT_EQUAL(ptr, null_ptr)
}
END_SECTION

START_SECTION(~SpectralDeconvolution())
{
  delete ptr;
}
END_SECTION


/// < public methods without tests >
/// - default constructors and operators are not used (copy, move, assignment)
/// - setTargetMasses : only private member (which can not be accessed) is affected
/// - getDecoyDeconvolvedSpectrum, isDecoy, addPreviouslyDeconvolvedMonoMass, clearPreviouslyDeconvolvedMonoMasses: under development
/// - getAvgPPMError

SpectralDeconvolution fd_algo = SpectralDeconvolution();
Param fd_param;
fd_param.setValue("min_charge", 5);
fd_param.setValue("max_charge", 20);

START_SECTION((static int getNominalMass(const double mass)))
{
  double tmp_mass1 = 10000;
  double tmp_mass2 = 25000;

  TEST_EQUAL(fd_algo.getNominalMass(tmp_mass1), 9995);
  TEST_EQUAL(fd_algo.getNominalMass(tmp_mass2), 24987);
}
END_SECTION

START_SECTION((void calculateAveragine(const bool use_RNA_averagine)))
{
  fd_param.setValue("max_mass", 2000.);
  fd_algo.setParameters(fd_param);

  SpectralDeconvolution tmp_algo = SpectralDeconvolution();
  fd_param.setValue("max_mass", 100.);
  tmp_algo.setParameters(fd_param);

  fd_algo.calculateAveragine(false);
  tmp_algo.calculateAveragine(true);
  const auto &precalculated_avg = fd_algo.getAveragine();
  const auto &precalculated_avg_tmp = tmp_algo.getAveragine();

  TEST_EQUAL(precalculated_avg.getMaxIsotopeIndex(), 199);
  TEST_EQUAL(precalculated_avg.getApexIndex(50), 0);
  TOLERANCE_ABSOLUTE(0.1)
  TEST_REAL_SIMILAR(precalculated_avg.getAverageMassDelta(50), 0.0296591659229435);

  TEST_EQUAL(precalculated_avg_tmp.getMaxIsotopeIndex(), 199);
  TEST_EQUAL(precalculated_avg_tmp.getApexIndex(50), 0);
  TEST_REAL_SIMILAR(precalculated_avg_tmp.getAverageMassDelta(50), 0.025145817950033234);
}
END_SECTION

START_SECTION((PrecalculatedAveragine& getAveragine()))
{
  const auto &precalculated_avg = fd_algo.getAveragine();

  TEST_EQUAL(precalculated_avg.getMaxIsotopeIndex(), 199);
  TEST_EQUAL(precalculated_avg.getApexIndex(50), 0);
  TEST_REAL_SIMILAR(precalculated_avg.getAverageMassDelta(50), 0.0296591659229435);
}
END_SECTION

// load test data
PeakMap input;
MzMLFile().load(OPENMS_GET_TEST_DATA_PATH("FLASHDeconv_sample_input1.mzML"), input);

// resetting fd_algo based on the test data
fd_param.setValue("max_mass", 50000.);
fd_algo.setParameters(fd_param);
fd_algo.calculateAveragine(false);

START_SECTION(DeconvolvedSpectrum& getDeconvolvedSpectrum())
{
  fd_algo.performSpectrumDeconvolution(input[3], 4, PeakGroup());

  DeconvolvedSpectrum d_ms1_spec = fd_algo.getDeconvolvedSpectrum();
  for (auto pg : d_ms1_spec) {
    std::cout << pg.getMonoMass() << std::endl;
  }
  // TEST_EQUAL(d_ms1_spec.size(), 6);
}
END_SECTION

START_SECTION([EXTRA] performSpectrumDeconvolution needs an averagine from 50 Da to max_mass)
{
  const auto deconvolve = [&](SpectralDeconvolution& algo) { algo.performSpectrumDeconvolution(input[3], 4, PeakGroup()); };
  const auto with_max_mass = [&](double max_mass) {
    SpectralDeconvolution algo;
    Param param = fd_param;
    param.setValue("max_mass", max_mass);
    algo.setParameters(param);
    return algo;
  };

  // never calculated
  SpectralDeconvolution algo = with_max_mass(50000.);
  TEST_EXCEPTION(Exception::InvalidParameter, deconvolve(algo))

  // too short; the parameter may also follow the averagine
  SpectralDeconvolution light = with_max_mass(10000.);
  light.calculateAveragine(false);
  algo.setAveragine(light.getAveragine());
  TEST_EXCEPTION(Exception::InvalidParameter, deconvolve(algo))
  Param param = algo.getParameters();
  param.setValue("max_mass", 10000.);
  algo.setParameters(param);
  deconvolve(algo);
  TEST_FALSE(algo.getDeconvolvedSpectrum().empty())
  param.setValue("max_mass", 10001.);
  algo.setParameters(param);
  TEST_EXCEPTION(Exception::InvalidParameter, deconvolve(algo))

  // starts above 50 Da
  CoarseIsotopePatternGenerator generator(300);
  algo.setAveragine(FLASHHelperClasses::PrecalculatedAveragine(5000., 20000., 25., generator, false));
  TEST_EXCEPTION(Exception::InvalidParameter, deconvolve(algo))

  // one that reaches further is fine
  algo.setAveragine(fd_algo.getAveragine());
  deconvolve(algo);
  TEST_FALSE(algo.getDeconvolvedSpectrum().empty())

  // calculateAveragine covers max_mass, also after an MSn spectrum whose precursor is lighter
  PeakGroup precursor(1, 2, true);
  precursor.push_back(FLASHHelperClasses::LogMzPeak());
  precursor.setMonoisotopicMass(1000.);
  algo.performSpectrumDeconvolution(input[5], 6, precursor);
  algo.calculateAveragine(false);
  deconvolve(algo);
  TEST_FALSE(algo.getDeconvolvedSpectrum().empty())
}
END_SECTION

START_SECTION((DeconvolvedSpectrum& performSpectrumDeconvolution(const MSSpectrum &spec, const std::vector< DeconvolvedSpectrum > &survey_scans, const int scan_number, const bool write_detail, const std::map< int, std::vector< std::vector< double >>> &precursor_map_for_FLASHIda)))
{
  fd_algo.performSpectrumDeconvolution(input[3], 4, PeakGroup());
  DeconvolvedSpectrum d_ms1_spec = fd_algo.getDeconvolvedSpectrum();
  fd_algo.performSpectrumDeconvolution(input[5], 6, PeakGroup());
  DeconvolvedSpectrum d_ms2_spec = fd_algo.getDeconvolvedSpectrum();
  TEST_EQUAL(d_ms1_spec.getScanNumber(), 4);
  // TEST_EQUAL(d_ms1_spec.size(), 6);
  Precursor precursor = d_ms2_spec.getPrecursor();
  TOLERANCE_ABSOLUTE(1);
  TEST_EQUAL(d_ms1_spec.getPrecursorPeakGroup().size(), 0);
  TEST_EQUAL(d_ms2_spec.getPrecursorPeakGroup().size(), 0);
  TEST_EQUAL(precursor.getCharge(), 9);
  TOLERANCE_ABSOLUTE(100);
  TEST_REAL_SIMILAR(precursor.getIntensity(), 12293.4);
}
END_SECTION

START_SECTION(([EXTRA] void setSharedAveragine_(std::shared_ptr<const PrecalculatedAveragine> avg)))
{
  SpectralDeconvolution own_algo;
  SharingDeconvolution shared_algo;
  own_algo.setParameters(fd_param);
  own_algo.calculateAveragine(false);
  shared_algo.setParameters(fd_param);

  TEST_EXCEPTION(Exception::InvalidParameter, shared_algo.setSharedAveragine_(nullptr))

  auto shared = std::make_shared<const SpectralDeconvolution::PrecalculatedAveragine>(own_algo.getAveragine());
  shared_algo.setSharedAveragine_(shared);
  TEST_TRUE(&shared_algo.getAveragine() == shared.get())

  // the same averagine, owned or shared, finds the same masses
  own_algo.performSpectrumDeconvolution(input[3], 4, PeakGroup());
  shared_algo.performSpectrumDeconvolution(input[3], 4, PeakGroup());
  TEST_TRUE(sameMasses(own_algo.getDeconvolvedSpectrum(), shared_algo.getDeconvolvedSpectrum()))

  // calculateAveragine and setAveragine return to the own averagine, which is complete again
  shared_algo.calculateAveragine(false);
  TEST_FALSE(&shared_algo.getAveragine() == shared.get())
  shared_algo.performSpectrumDeconvolution(input[3], 4, PeakGroup());
  own_algo.performSpectrumDeconvolution(input[3], 4, PeakGroup());
  TEST_TRUE(sameMasses(own_algo.getDeconvolvedSpectrum(), shared_algo.getDeconvolvedSpectrum()))
  shared_algo.setSharedAveragine_(shared);
  shared_algo.setAveragine(*shared);
  TEST_FALSE(&shared_algo.getAveragine() == shared.get())
  shared_algo.performSpectrumDeconvolution(input[3], 4, PeakGroup());
  own_algo.performSpectrumDeconvolution(input[3], 4, PeakGroup());
  TEST_TRUE(sameMasses(own_algo.getDeconvolvedSpectrum(), shared_algo.getDeconvolvedSpectrum()))

  // setAveragine takes over the values it is given
  SpectralDeconvolution::PrecalculatedAveragine marked = *shared;
  marked.setMaxIsotopeIndex(123);
  TEST_NOT_EQUAL(shared->getMaxIsotopeIndex(), 123)
  shared_algo.setSharedAveragine_(shared);
  shared_algo.setAveragine(marked);
  TEST_EQUAL(shared_algo.getAveragine().getMaxIsotopeIndex(), 123)
}
END_SECTION

START_SECTION((void releasePools()))
{
  SpectralDeconvolution kept, released;
  for (auto* sd : {&kept, &released})
  {
    sd->setParameters(fd_param);
    sd->calculateAveragine(false);
    sd->performSpectrumDeconvolution(input[3], 4, PeakGroup());
  }

  // the memory is freed, the result survives
  for (Size capacity : poolCapacities(released)) { TEST_TRUE(capacity > 0) }
  released.releasePools();
  for (Size capacity : poolCapacities(released)) { TEST_EQUAL(capacity, 0) }
  TEST_TRUE(sameMasses(kept.getDeconvolvedSpectrum(), released.getDeconvolvedSpectrum()))

  // deconvolving again gives the same as without releasing the pools
  kept.performSpectrumDeconvolution(input[3], 4, PeakGroup());
  released.performSpectrumDeconvolution(input[3], 4, PeakGroup());
  TEST_TRUE(sameMasses(kept.getDeconvolvedSpectrum(), released.getDeconvolvedSpectrum()))
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
START_SECTION((static float getCosine(const std::vector<float>& a, int a_start, int a_end, const IsotopeDistribution& b, int offset, int min_iso_len)))
{
  IsotopeDistribution b;
  b.set({Peak1D(0.0, 4.0), Peak1D(1.0, 3.0)});
  TEST_REAL_SIMILAR(SpectralDeconvolution::getCosine({4.0f, 3.0f}, 0, 2, b, 0, 2), 1.0)
  TEST_REAL_SIMILAR(SpectralDeconvolution::getCosine({3.0f, 4.0f}, 0, 2, b, 0, 2), 24.0 / 25.0)
  TEST_EQUAL(SpectralDeconvolution::getCosine({0.0f, 0.0f}, 0, 2, b, 0, 2), 0.0)
}
END_SECTION


END_TEST

