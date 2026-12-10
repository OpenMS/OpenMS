// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
// 
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg$
// $Authors: Timo Sachsenberg$
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

///////////////////////////
#include <OpenMS/ANALYSIS/ID/PScore.h>
///////////////////////////

#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/KERNEL/MSSpectrum.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/CHEMISTRY/TheoreticalSpectrumGenerator.h>

using namespace OpenMS;
using namespace std;

// MS2 spectrum (m/z, intensity) used by the peak level and PScore tests
PeakSpectrum createTestSpectrum()
{
  return PeakSpectrum{
    {139.42, 318.52},
    {149.93, 61870.99},
    {169.65, 62074.22},
    {189.30, 53737.85},
    {202.28, 49410.25},
    {207.82, 17038.71},
    {219.72, 73629.98},
    {230.02, 47218.89},
    {231.51, 89935.22},
    {263.88, 81685.67},
    {318.38, 11876.49},
    {362.22, 91984.30},
    {389.84, 35049.17},
    {489.86, 55259.42},
    {508.47, 63411.68},
    {521.44, 42096.49},
    {546.98, 7133.92},
    {562.72, 47540.11},
    {579.61, 63350.29},
    {600.60, 29075.85},
    {628.64, 41030.62},
    {629.66, 51153.79},
    {630.37, 31411.63},
    {652.64, 26967.56},
    {712.18, 29235.72}
  };
}

START_TEST(PScore, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

PScore* ptr = nullptr;
PScore* null_ptr = nullptr;
START_SECTION(PScore())
{
	ptr = new PScore();
	TEST_NOT_EQUAL(ptr, null_ptr)
}
END_SECTION

START_SECTION(~PScore())
{
	delete ptr;
}
END_SECTION

START_SECTION((static std::vector<Size> calculateIntensityRankInMZWindow(const std::vector< double > &mz, const std::vector< double > &intensities, double mz_window)))
{
  std::vector< double > mz;
  std::vector< double > intensities;

  // simple increasing sequence
  for (Size m = 0; m < 100; ++m)
  {
    mz.push_back(m);
    intensities.push_back(m);
  }

  // test window size
  std::vector<Size> ranks = PScore::calculateIntensityRankInMZWindow(mz, intensities, 9.9);
  TEST_EQUAL(ranks.size(), mz.size());

  for (Size i = 0; i != ranks.size() - 4; ++i)
  {
    TEST_EQUAL(ranks[i], 4);
  }

  ranks = PScore::calculateIntensityRankInMZWindow(mz, intensities, 10.1);
  TEST_EQUAL(ranks.size(), mz.size());

  for (Size i = 0; i != ranks.size() - 5; ++i)
  {
    TEST_EQUAL(ranks[i], 5);
  }
}
END_SECTION

START_SECTION((static std::vector<std::vector<Size> > calculateRankMap(const PeakMap &peak_map, double mz_window=100)))
{
  // Convenience function. Calculations tested via calculateIntensityRankInMZWindow
}
END_SECTION

START_SECTION((static std::map<Size, PeakSpectrum> calculatePeakLevelSpectra(const PeakSpectrum &spec, const std::vector< Size > &ranks, Size min_level=2, Size max_level=10)))
{
  PeakSpectrum spec = createTestSpectrum();
  vector<double> mz, intensities;
  for (Size i = 0; i != spec.size(); ++i)
  {
    mz.push_back(spec[i].getMZ());
    intensities.push_back(spec[i].getIntensity());
  }

  std::vector<Size> ranks = PScore::calculateIntensityRankInMZWindow(mz, intensities, 100.0);
  TEST_EQUAL(ranks.size(), spec.size())

  std::map<Size, PeakSpectrum > pls = PScore::calculatePeakLevelSpectra(spec, ranks, 0, 1);
  TEST_EQUAL(pls.size(), 2)

  // top intensity peaks in +- 50 Th neighborhood
  TEST_REAL_SIMILAR(pls[0][0].getMZ(), 169.65);
  TEST_REAL_SIMILAR(pls[0][1].getMZ(), 231.51);
  TEST_REAL_SIMILAR(pls[0][2].getMZ(), 362.22);
  TEST_REAL_SIMILAR(pls[0][3].getMZ(), 508.47);
  TEST_REAL_SIMILAR(pls[0][4].getMZ(), 579.61);
  TEST_REAL_SIMILAR(pls[0][5].getMZ(), 629.66);
  TEST_REAL_SIMILAR(pls[0][6].getMZ(), 712.18);

  // top two intensity peaks in +- 50 Th neighborhood
  TEST_REAL_SIMILAR(pls[1][0].getMZ(), 149.93);
  TEST_REAL_SIMILAR(pls[1][1].getMZ(), 169.65);
  TEST_REAL_SIMILAR(pls[1][2].getMZ(), 231.51);
  TEST_REAL_SIMILAR(pls[1][3].getMZ(), 263.88);
  TEST_REAL_SIMILAR(pls[1][4].getMZ(), 318.38);
  TEST_REAL_SIMILAR(pls[1][5].getMZ(), 362.22);
  TEST_REAL_SIMILAR(pls[1][6].getMZ(), 389.84);
  TEST_REAL_SIMILAR(pls[1][7].getMZ(), 489.86);
  TEST_REAL_SIMILAR(pls[1][8].getMZ(), 508.47);
  TEST_REAL_SIMILAR(pls[1][9].getMZ(), 562.72);
  TEST_REAL_SIMILAR(pls[1][10].getMZ(), 579.61);
  TEST_REAL_SIMILAR(pls[1][11].getMZ(), 629.66);
  TEST_REAL_SIMILAR(pls[1][12].getMZ(), 712.18);
}
END_SECTION

START_SECTION((static double computePScore(double fragment_mass_tolerance, bool fragment_mass_tolerance_unit_ppm, const std::map< Size, PeakSpectrum > &peak_level_spectra, const std::vector< PeakSpectrum > &theo_spectra, double mz_window=100.0)))
{
  // Convenience function. Calculations tested via computePScore
}
END_SECTION

START_SECTION((static double computePScore(double fragment_mass_tolerance, bool fragment_mass_tolerance_unit_ppm, const std::map< Size, PeakSpectrum > &peak_level_spectra, const PeakSpectrum &theo_spectrum, double mz_window=100.0)))
{
  PeakSpectrum spec = createTestSpectrum();
  vector<double> mz, intensities;
  for (Size i = 0; i != spec.size(); ++i)
  {
    mz.push_back(spec[i].getMZ());
    intensities.push_back(spec[i].getIntensity());
  }

  PeakSpectrum theo_spec;
  for (Size i = 0; i != spec.size(); ++i)
  {
    Peak1D p;
    p.setMZ(spec[i].getMZ());
    p.setIntensity(spec[i].getIntensity());
    theo_spec.push_back(p);
  }

  std::vector<Size> ranks = PScore::calculateIntensityRankInMZWindow(mz, intensities, 100.0);
  std::map<Size, PeakSpectrum > pls = PScore::calculatePeakLevelSpectra(spec, ranks, 0, 0);

  double pscore_all_match_top_1 = PScore::computePScore(0.1, true, pls, theo_spec);
  pls = PScore::calculatePeakLevelSpectra(spec, ranks, 0, 1);
  double pscore_all_match_top_2 = PScore::computePScore(0.1, true, pls, theo_spec);

  TEST_REAL_SIMILAR(pscore_all_match_top_1, 83.867454)
  TEST_REAL_SIMILAR(pscore_all_match_top_2, 154.682242)

  AASequence peptide = AASequence::fromString("IFSQVGK");
  TheoreticalSpectrumGenerator tg;
  Param param(tg.getParameters());
  param.setValue("add_first_prefix_ion", "true");
  tg.setParameters(param);
  spec.clear(true);
  tg.getSpectrum(spec, peptide, 1, 1);
  TEST_EQUAL(spec.size(), 12)

  mz.clear();
  intensities.clear();

  for (Size i = 0; i != spec.size(); ++i)
  {
    mz.push_back(spec[i].getMZ());
    intensities.push_back(spec[i].getIntensity());
  }

  ranks = PScore::calculateIntensityRankInMZWindow(mz, intensities, 100.0);
  pls = PScore::calculatePeakLevelSpectra(spec, ranks, 0, 0);
  double all_match = PScore::computePScore(0.1, true, pls, spec);
  TEST_REAL_SIMILAR(all_match, 240)
}
END_SECTION

START_SECTION((static double massCorrectionTerm(double mass)))
{
  // Not tested
}
END_SECTION

START_SECTION((static double cleavageCorrectionTerm(Size cleavages, bool consecutive_cleavage)))
{
  // Not tested
}
END_SECTION

START_SECTION((static double modificationCorrectionTerm(Size modifications)))
{
  // Not tested
}
END_SECTION


/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
END_TEST



