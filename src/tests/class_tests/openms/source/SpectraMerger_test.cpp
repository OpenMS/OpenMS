// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow $
// $Authors: Chris Bielow, Andreas Bertsch, Lars Nilse $
// --------------------------------------------------------------------------
//

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/test_config.h>

///////////////////////////

#include <OpenMS/PROCESSING/SPECTRAMERGING/SpectraMerger.h>
#include <OpenMS/ML/CLUSTERING/ClusterFunctor.h>
#include <OpenMS/KERNEL/StandardTypes.h>
#include <OpenMS/FORMAT/MzMLFile.h>
#include <OpenMS/KERNEL/MSExperiment.h>

using namespace OpenMS;
using namespace std;

///////////////////////////

START_TEST(SpectraMerger, "$Id$")

/////////////////////////////////////////////////////////////

SpectraMerger* e_ptr = nullptr;
SpectraMerger* e_nullPointer = nullptr;
START_SECTION((SpectraMerger()))
	e_ptr = new SpectraMerger;
	TEST_NOT_EQUAL(e_ptr, e_nullPointer)
END_SECTION

START_SECTION((~SpectraMerger()))
	delete e_ptr;
END_SECTION

e_ptr = new SpectraMerger();

START_SECTION((SpectraMerger(const SpectraMerger& source)))
	SpectraMerger copy(*e_ptr);
	TEST_EQUAL(copy.getParameters(), e_ptr->getParameters())
END_SECTION

START_SECTION((SpectraMerger& operator=(const SpectraMerger& source)))
	SpectraMerger copy;
	copy = *e_ptr;
	TEST_EQUAL(copy.getParameters(), e_ptr->getParameters())
END_SECTION

START_SECTION((template < typename MapType > void mergeSpectraBlockWise(MapType &exp)))
	PeakMap exp, exp2;
	MzMLFile().load(OPENMS_GET_TEST_DATA_PATH("SpectraMerger_input_2.mzML"), exp);
	TEST_EQUAL(exp.size(), 144)

  exp2 = exp;

	SpectraMerger merger;
  Param p;
  p.setValue("mz_binning_width", 0.0001, "Max m/z distance of two peaks to be merged.", {"advanced"});
  p.setValue("mz_binning_width_unit", "Da", "Unit in which the distance between two peaks is given.", {"advanced"});

  p.setValue("block_method:rt_block_size", 5);
  p.setValue("block_method:ms_levels", ListUtils::create<Int>("1"));
  merger.setParameters(p);
  merger.mergeSpectraBlockWise(exp);
  TEST_EQUAL(exp.size(), 130);
  exp=exp2;

  p.setValue("block_method:rt_block_size", 4);
  p.setValue("block_method:ms_levels", ListUtils::create<Int>("2"));
  merger.setParameters(p);
  merger.mergeSpectraBlockWise(exp);
  TEST_EQUAL(exp.size(), 50);
  TEST_REAL_SIMILAR(exp[0].getRT(),201.0275)
  TEST_REAL_SIMILAR(exp[1].getRT(),204.34075)
  TEST_EQUAL(exp[1].getMSLevel(), 2);
  TEST_EQUAL(exp[2].getMSLevel(), 1);
  exp=exp2;

  p.setValue("block_method:rt_block_size", 4);
  p.setValue("block_method:ms_levels", ListUtils::create<Int>("1,2"));
  merger.setParameters(p);
  merger.mergeSpectraBlockWise(exp);
  TEST_EQUAL(exp.size(), 37);

END_SECTION

START_SECTION((template < typename MapType > void mergeSpectraPrecursors(MapType &exp)))
	PeakMap exp;
	MzMLFile().load(OPENMS_GET_TEST_DATA_PATH("SpectraMerger_input_precursor.mzML"), exp);

	SpectraMerger merger;
	TEST_EQUAL(exp.size(), 17)

  Param p;
  p.setValue("mz_binning_width", 0.3, "Max m/z distance of two peaks to be merged.", {"advanced"});

  p.setValue("mz_binning_width_unit", "Da", "Unit in which the distance between two peaks is given.", {"advanced"});

  // same precursor MS/MS merging
 	p.setValue("precursor_method:mz_tolerance", 10e-5, "Max m/z distance of the precursor entries of two spectra to be merged in [Da].");
  p.setValue("precursor_method:rt_tolerance", 5.0, "Max RT distance of the precursor entries of two spectra to be merged in [s].");
  merger.setParameters(p);
  merger.mergeSpectraPrecursors(exp);

  PeakMap exp2;
  MzMLFile().load(OPENMS_GET_TEST_DATA_PATH("SpectraMerger_output_precursor.mzML"), exp2);

	TEST_EQUAL(exp.size(), exp2.size());
  ABORT_IF(exp.size() != exp2.size());

  for (Size i=0;i<exp.size();++i)
  {
    TEST_EQUAL(exp[i].size(), exp2[i].size())
    TEST_EQUAL(exp[i].getMSLevel (), exp2[i].getMSLevel ())
  }

END_SECTION

START_SECTION([EXTRA] mergeSpectraPrecursors merges chains of similar precursors)
{
  // RT and m/z of MS2 spectra; tolerances are 5 s and 0.01 Da, i.e. precursors are linked if d_rt / 5 + d_mz / 0.01 < 2
  const vector<pair<double, double>> precursors =
  {
    {10.0, 500.0},
    {11.0, 600.0},
    {14.0, 500.005}, // linked to the first one
    {18.0, 500.01},  // linked to the previous one, but not to the first one
    {23.0, 500.02},  // both differences are as large as the tolerance: not linked
    {100.0, 500.0},  // too late
    {101.0, 500.02}  // m/z too different
  };
  auto create = [&precursors]()
  {
    PeakMap exp;
    for (const auto& [rt, mz] : precursors)
    {
      MSSpectrum spectrum;
      spectrum.setRT(rt);
      spectrum.setMSLevel(2);
      Precursor precursor;
      precursor.setMZ(mz);
      spectrum.setPrecursors({precursor});
      spectrum.emplace_back(100.0, 1.0f);
      exp.addSpectrum(spectrum);
    }
    return exp;
  };
  SpectraMerger merger;
  Param p;
  p.setValue("precursor_method:rt_tolerance", 5.0);
  p.setValue("precursor_method:mz_tolerance", 0.01);
  merger.setParameters(p);
  PeakMap exp = create();
  merger.mergeSpectraPrecursors(exp);

  ABORT_IF(exp.size() != 5)
  vector<float> intensities; // number of merged spectra
  for (const MSSpectrum& spectrum : exp) intensities.push_back(spectrum[0].getIntensity());
  sort(intensities.begin(), intensities.end());
  TEST_REAL_SIMILAR(intensities[3], 1.0)
  TEST_REAL_SIMILAR(intensities[4], 3.0)

  // at least two MS2 spectra are needed
  PeakMap single;
  single.addSpectrum(create()[0]);
  TEST_EXCEPTION(ClusterFunctor::InsufficientInput, merger.mergeSpectraPrecursors(single))
}
END_SECTION

START_SECTION((bool areMassesMatched(double mz1, double mz2, double tol_ppm, int max_c)))
  SpectraMerger merger;
  bool non_matched = merger.areMassesMatched(100, 1000, 10, 5);
  bool matched = merger.areMassesMatched(1000, 1000.001, 10, 5);

  TEST_EQUAL(non_matched, false);
  TEST_EQUAL(matched, true);
END_SECTION

START_SECTION((template < typename MapType > void averageGaussian(MapType &exp)))
	PeakMap exp;
	MzMLFile().load(OPENMS_GET_TEST_DATA_PATH("SpectraMerger_input_3.mzML"), exp);    // profile mode

	SpectraMerger merger;
	TEST_EQUAL(exp.size(), 28)

  Param p;
  p.setValue("mz_binning_width", 0.0001, "Max m/z distance of two peaks to be merged.", {"advanced"});
  p.setValue("mz_binning_width_unit", "Da", "Unit in which the distance between two peaks is given.", {"advanced"});

  // same precursor MS/MS merging
 	p.setValue("average_gaussian:spectrum_type", "automatic", "Spectrum type of the MS level to be averaged");
 	p.setValue("average_gaussian:ms_level", 1, "Average spectra of this level. All other spectra remain unchanged.");
  p.setValue("average_gaussian:rt_FWHM", 5.0, "FWHM of Gauss curve in seconds to be averaged over.");
  p.setValue("average_gaussian:cutoff", 0.01, "Intensity cutoff for Gaussian. The Gaussian RT profile decreases from 1 at its apex to 0 at infinity. Spectra for which the intensity of the Gaussian drops below the cutoff do not contribute to the average.", {"advanced"});
  merger.setParameters(p);
  merger.average(exp,"gaussian");

  PeakMap exp2;
  MzMLFile().load(OPENMS_GET_TEST_DATA_PATH("SpectraMerger_output_3.mzML"), exp2);

	TEST_EQUAL(exp.size(), exp2.size());
  ABORT_IF(exp.size() != exp2.size());

  for (Size i=0;i<exp.size();++i)
  {
    TEST_EQUAL(exp[i].size(), exp2[i].size())
    TEST_EQUAL(exp[i].getMSLevel (), exp2[i].getMSLevel ())
    Size non_zero = 0;
    for (Size j = 0; j < exp[i].size(); ++j)
    {
      TEST_REAL_SIMILAR(exp[i][j].getMZ(), exp2[i][j].getMZ())
      TEST_REAL_SIMILAR(exp[i][j].getIntensity(), exp2[i][j].getIntensity())
      if (exp[i][j].getIntensity() > 0.0)
      {
        ++non_zero;
      }
    }
    TEST_TRUE(non_zero > 0)
  }

END_SECTION

START_SECTION((template < typename MapType > void averageGaussian(MapType &exp)))
	PeakMap exp;
	MzMLFile().load(OPENMS_GET_TEST_DATA_PATH("SpectraMerger_input_4.mzML"), exp);    // centroid mode

	SpectraMerger merger;
	TEST_EQUAL(exp.size(), 28)

  Param p;
  p.setValue("mz_binning_width", 0.0001, "Max m/z distance of two peaks to be merged.", {"advanced"});
  p.setValue("mz_binning_width_unit", "Da", "Unit in which the distance between two peaks is given.", {"advanced"});

  // same precursor MS/MS merging
 	p.setValue("average_gaussian:spectrum_type", "automatic", "Spectrum type of the MS level to be averaged");
 	p.setValue("average_gaussian:ms_level", 1, "Average spectra of this level. All other spectra remain unchanged.");
  p.setValue("average_gaussian:rt_FWHM", 5.0, "FWHM of Gauss curve in seconds to be averaged over.");
  p.setValue("average_gaussian:cutoff", 0.01, "Intensity cutoff for Gaussian. The Gaussian RT profile decreases from 1 at its apex to 0 at infinity. Spectra for which the intensity of the Gaussian drops below the cutoff do not contribute to the average.", {"advanced"});
  merger.setParameters(p);
  merger.average(exp,"gaussian");

  PeakMap exp2;
  MzMLFile().load(OPENMS_GET_TEST_DATA_PATH("SpectraMerger_output_4.mzML"), exp2);

	TEST_EQUAL(exp.size(), exp2.size());
  ABORT_IF(exp.size() != exp2.size());

  for (Size i=0;i<exp.size();++i)
  {
    TEST_EQUAL(exp[i].size(), exp2[i].size())
    TEST_EQUAL(exp[i].getMSLevel (), exp2[i].getMSLevel ())
  }

END_SECTION

START_SECTION(([EXTRA] averageProfileSpectra_ non-zero intensities across full index range))
{
  auto makeProfileExp = [](double mz_start, Size n_points, double step, double peak_center, double intensity_scale)
  {
    PeakMap sim;
    for (int s = 0; s < 3; ++s)
    {
      MSSpectrum spec;
      spec.setMSLevel(1);
      spec.setType(SpectrumSettings::SpectrumType::PROFILE);
      spec.setRT(10.0 + s * 1.0);
      for (Size k = 0; k < n_points; ++k)
      {
        double mz = mz_start + k * step;
        double d = mz - peak_center;
        double inten = intensity_scale / (1.0 + d * d * 100.0);
        spec.push_back(Peak1D(mz, inten));
      }
      sim.addSpectrum(spec);
    }
    return sim;
  };

  // Case 1: High m/z, few points (mz_start = 500.0 > n_points = 41), Top-Hat with Da binning.
  // All 3 scans have identical profiles and fall into the 5-scan Top-Hat block, so weighted sum
  // produces >0 intensities near the apex rather than 0.0.
  PeakMap sim_tophat = makeProfileExp(500.0, 41, 0.05, 501.0, 1000.0);
  SpectraMerger tophat_merger;
  Param tp = tophat_merger.getParameters();
  tp.setValue("mz_binning_width", 0.01);
  tp.setValue("mz_binning_width_unit", "Da");
  tp.setValue("average_tophat:spectrum_type", "profile");
  tp.setValue("average_tophat:rt_range", 5.0);
  tp.setValue("average_tophat:rt_unit", "scans");
  tophat_merger.setParameters(tp);
  tophat_merger.average(sim_tophat, "tophat");

  TEST_EQUAL(sim_tophat.size(), 3)
  ABORT_IF(sim_tophat.size() != 3)
  double tophat_apex = 0.0;
  for (const auto& pk : sim_tophat[1])
  {
    if (pk.getMZ() > 500.97 && pk.getMZ() < 501.03 && pk.getIntensity() > tophat_apex)
    {
      tophat_apex = pk.getIntensity();
    }
  }
  TEST_TRUE(tophat_apex > 500.0)

  // Case 2: Gaussian profile averaging where mz_positions.size() (60) > spline.getPosMin() (25.0):
  // low-index peaks (index < 25) must not be clipped to zero while high-index peaks are weighted.
  PeakMap sim_partial = makeProfileExp(25.0, 60, 0.05, 25.5, 1000.0);
  SpectraMerger partial_merger;
  Param pp = partial_merger.getParameters();
  pp.setValue("mz_binning_width", 10.0);
  pp.setValue("mz_binning_width_unit", "ppm");
  pp.setValue("average_gaussian:spectrum_type", "profile");
  pp.setValue("average_gaussian:rt_FWHM", 2.0);
  partial_merger.setParameters(pp);
  partial_merger.average(sim_partial, "gaussian");

  TEST_EQUAL(sim_partial.size(), 3)
  ABORT_IF(sim_partial.size() != 3)
  double low_idx_apex = 0.0;
  for (const auto& pk : sim_partial[1])
  {
    if (pk.getMZ() > 25.47 && pk.getMZ() < 25.53 && pk.getIntensity() > low_idx_apex)
    {
      low_idx_apex = pk.getIntensity();
    }
  }
  TEST_TRUE(low_idx_apex > 500.0)

  // Boundary check: even index 1 (immediately above spline.getPosMin()) is populated when getPosMin() == 500.0,
  // whereas an earlier start-index bug (Size i = spline.getPosMin()) skipped indices [0..499].
  TEST_TRUE(sim_tophat[1].size() > 2)
  TEST_TRUE(sim_tophat[1][1].getIntensity() > 0.0)

  // Empty experiment boundary: averaging an empty PeakMap throws InvalidParameter
  // because no spectra match the configured MS level.
  PeakMap empty_exp;
  TEST_EXCEPTION(Exception::InvalidParameter, partial_merger.average(empty_exp, "gaussian"))
  TEST_EXCEPTION(Exception::InvalidParameter, tophat_merger.average(empty_exp, "tophat"))
}
END_SECTION

delete e_ptr;

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
END_TEST
