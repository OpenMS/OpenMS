// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

///////////////////////////
#include <OpenMS/ANALYSIS/QUANTITATION/IsobaricSpectrumQuantifier.h>
///////////////////////////

#include <OpenMS/ANALYSIS/QUANTITATION/TMTSixPlexQuantitationMethod.h>
#include <OpenMS/ANALYSIS/QUANTITATION/TMTTenPlexQuantitationMethod.h>
#include <OpenMS/IONMOBILITY/IMTypes.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/ML/NNLS/NonNegativeLeastSquaresSolver.h>
#include <OpenMS/CONCEPT/LogStream.h>

#include <cmath>
#include <limits>
#include <sstream>
#include <utility>
#include <vector>

using namespace OpenMS;
using namespace std;

using Status = IsobaricSpectrumQuantifier::Status;

namespace
{
  // an MS1 spectrum with the precursor at 500 Th (and, if given, a peak of another ion in its isolation window)
  MSSpectrum ms1(const std::string& native_id, double rt, double interference = 0.0)
  {
    MSSpectrum s;
    s.setMSLevel(1);
    s.setNativeID(native_id);
    s.setRT(rt);
    s.push_back(Peak1D(500.0, 100.0));
    if (interference > 0.0)
    {
      s.push_back(Peak1D(500.3, interference));
    }
    s.sortByPosition();
    return s;
  }

  // an MS2 spectrum of the precursor at 500 Th (charge 2, isolation window +-1 Th); with reporter ions, if given
  MSSpectrum ms2(const std::string& native_id, double rt, const std::vector<double>& reporters = {},
                 const IsobaricQuantitationMethod* method = nullptr)
  {
    MSSpectrum s;
    s.setMSLevel(2);
    s.setNativeID(native_id);
    s.setRT(rt);
    Precursor p;
    p.setMZ(500.0);
    p.setCharge(2);
    p.setIsolationWindowLowerOffset(1.0);
    p.setIsolationWindowUpperOffset(1.0);
    s.getPrecursors().push_back(p);
    for (Size i = 0; i < reporters.size(); ++i)
    {
      s.push_back(Peak1D(method->getChannelInformation()[i].center, reporters[i]));
    }
    s.push_back(Peak1D(300.0, 50.0)); // a fragment
    s.sortByPosition();
    return s;
  }

  // an SPS-MS3 spectrum of the MS2 spectrum @p parent, with reporter ions
  MSSpectrum ms3(const std::string& native_id, const std::string& parent, double rt, const std::vector<double>& reporters,
                 const IsobaricQuantitationMethod& method)
  {
    MSSpectrum s;
    s.setMSLevel(3);
    s.setNativeID(native_id);
    s.setRT(rt);
    Precursor p;
    p.setMZ(300.0);
    p.setMetaValue("spectrum_ref", parent);
    s.getPrecursors().push_back(p);
    for (Size i = 0; i < reporters.size(); ++i)
    {
      s.push_back(Peak1D(method.getChannelInformation()[i].center, reporters[i]));
    }
    s.sortByPosition();
    return s;
  }

  const std::vector<double> REPORTERS = {1000.0, 2000.0, 3000.0, 4000.0, 5000.0, 6000.0};

  // the noise sampled by the instrument, on its own grid (not that of the peaks): noise 10 + (m/z - 100) and baseline
  // 1 + (m/z - 100) / 10 between 100 and 160 Th, linear (so the interpolation is exact)
  const std::vector<double> NOISE_MZ = {100.0, 130.0, 160.0};
  const std::vector<double> NOISE = {10.0, 40.0, 70.0};
  const std::vector<double> BASELINE = {1.0, 4.0, 7.0};
  double noiseAt(double mz) { return 10.0 + (mz - 100.0); }
  double baselineAt(double mz) { return 1.0 + (mz - 100.0) / 10.0; }

  MSSpectrum withNoise(MSSpectrum s, const std::vector<double>& mz = NOISE_MZ, const std::vector<double>& noise = NOISE,
                       const std::vector<double>& baseline = BASELINE)
  {
    s.setMetaValue("sampled noise m/z array", mz);
    s.setMetaValue("sampled noise intensity array", noise);
    if (!baseline.empty()) { s.setMetaValue("sampled noise baseline array", baseline); }
    return s;
  }

  Param withoutCorrection(const IsobaricSpectrumQuantifier& q)
  {
    Param p = q.getParameters();
    p.setValue("isotope_correction", "false");
    p.setValue("purity_interpolation", "false");
    return p;
  }
}

START_TEST(IsobaricSpectrumQuantifier, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

TMTSixPlexQuantitationMethod tmt6;

IsobaricSpectrumQuantifier* ptr = nullptr;
IsobaricSpectrumQuantifier* null_ptr = nullptr;
START_SECTION(explicit IsobaricSpectrumQuantifier(const IsobaricQuantitationMethod& method))
{
  ptr = new IsobaricSpectrumQuantifier(tmt6);
  TEST_NOT_EQUAL(ptr, null_ptr)
  const Param& p = ptr->getParameters();
  TEST_EQUAL(p.size(), 8)
  TEST_REAL_SIMILAR(double(p.getValue("reporter_mass_shift")), 0.002)
  TEST_EQUAL(p.getValue("isotope_correction").toString(), "true")
  TEST_EQUAL(p.getValue("calculate_id_purity").toString(), "false")
  TEST_EQUAL(p.getValue("calculate_ms3_purity").toString(), "true")
  TEST_EQUAL(p.getValue("sn_subtract_baseline").toString(), "true")
  TEST_EQUAL(&ptr->getMethod(), &tmt6)
}
END_SECTION

START_SECTION(~IsobaricSpectrumQuantifier())
{
  delete ptr;
}
END_SECTION

START_SECTION(static bool hasMS3(const MSExperiment& exp))
{
  MSExperiment exp;
  exp.addSpectrum(ms1("scan=1", 1.0));
  exp.addSpectrum(ms2("scan=2", 2.0, REPORTERS, &tmt6));
  TEST_FALSE(IsobaricSpectrumQuantifier::hasMS3(exp))
  exp.addSpectrum(ms3("scan=3", "scan=2", 3.0, REPORTERS, tmt6));
  TEST_TRUE(IsobaricSpectrumQuantifier::hasMS3(exp))
}
END_SECTION

START_SECTION(static bool interpolateSampledNoise(const MSSpectrum& spec, const std::vector<double>& mzs, std::vector<double>& noise, std::vector<double>& baseline))
{
  std::vector<double> noise, baseline;
  // linear interpolation on the grid, at a grid point, at its ends; NaN outside (no extrapolation)
  TEST_TRUE(IsobaricSpectrumQuantifier::interpolateSampledNoise(withNoise(MSSpectrum()), {115.0, 130.0, 100.0, 160.0, 99.0, 161.0}, noise, baseline))
  TEST_EQUAL(noise.size(), 6)
  TEST_EQUAL(baseline.size(), 6)
  TEST_REAL_SIMILAR(noise[0], 25.0)
  TEST_REAL_SIMILAR(baseline[0], 2.5)
  TEST_REAL_SIMILAR(noise[1], 40.0)
  TEST_REAL_SIMILAR(baseline[1], 4.0)
  TEST_REAL_SIMILAR(noise[2], 10.0)
  TEST_REAL_SIMILAR(noise[3], 70.0)
  TEST_TRUE(std::isnan(noise[4]))
  TEST_TRUE(std::isnan(baseline[4]))
  TEST_TRUE(std::isnan(noise[5]))

  // a non-finite m/z is not on the grid
  TEST_TRUE(IsobaricSpectrumQuantifier::interpolateSampledNoise(withNoise(MSSpectrum()), {std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity()}, noise, baseline))
  TEST_EQUAL(noise.size(), 3)
  for (Size i = 0; i < 3; ++i)
  {
    TEST_TRUE(std::isnan(noise[i]))
    TEST_TRUE(std::isnan(baseline[i]))
  }

  // a grid in descending m/z is sorted with its values
  TEST_TRUE(IsobaricSpectrumQuantifier::interpolateSampledNoise(withNoise(MSSpectrum(), {160.0, 130.0, 100.0}, {70.0, 40.0, 10.0}, {7.0, 4.0, 1.0}), {115.0}, noise, baseline))
  TEST_REAL_SIMILAR(noise[0], 25.0)
  TEST_REAL_SIMILAR(baseline[0], 2.5)

  // a single grid point: only its own m/z
  TEST_TRUE(IsobaricSpectrumQuantifier::interpolateSampledNoise(withNoise(MSSpectrum(), {130.0}, {40.0}, {4.0}), {130.0, 131.0}, noise, baseline))
  TEST_REAL_SIMILAR(noise[0], 40.0)
  TEST_TRUE(std::isnan(noise[1]))

  // without (or with an unusable) baseline array: the noise, and NaN for the baseline
  TEST_TRUE(IsobaricSpectrumQuantifier::interpolateSampledNoise(withNoise(MSSpectrum(), NOISE_MZ, NOISE, {}), {115.0}, noise, baseline))
  TEST_REAL_SIMILAR(noise[0], 25.0)
  TEST_TRUE(std::isnan(baseline[0]))
  TEST_TRUE(IsobaricSpectrumQuantifier::interpolateSampledNoise(withNoise(MSSpectrum(), NOISE_MZ, NOISE, {1.0, 4.0}), {115.0}, noise, baseline))
  TEST_TRUE(std::isnan(baseline[0]))

  // no usable noise: no arrays, arrays of different lengths, empty or non-finite ones
  TEST_FALSE(IsobaricSpectrumQuantifier::interpolateSampledNoise(MSSpectrum(), {115.0}, noise, baseline))
  TEST_EQUAL(noise.size(), 0)
  TEST_EQUAL(baseline.size(), 0)
  TEST_FALSE(IsobaricSpectrumQuantifier::interpolateSampledNoise(withNoise(MSSpectrum(), NOISE_MZ, {10.0, 40.0}), {115.0}, noise, baseline))
  TEST_FALSE(IsobaricSpectrumQuantifier::interpolateSampledNoise(withNoise(MSSpectrum(), {}, {}, {}), {115.0}, noise, baseline))
  TEST_FALSE(IsobaricSpectrumQuantifier::interpolateSampledNoise(withNoise(MSSpectrum(), NOISE_MZ, {10.0, std::numeric_limits<double>::quiet_NaN(), 70.0}), {115.0}, noise, baseline))
  MSSpectrum only_mz;
  only_mz.setMetaValue("sampled noise m/z array", NOISE_MZ);
  TEST_FALSE(IsobaricSpectrumQuantifier::interpolateSampledNoise(only_mz, {115.0}, noise, baseline))
}
END_SECTION

START_SECTION(std::vector<Result> quantify(const MSExperiment& exp, const std::vector<Size>& ms2_indices, Summary* summary = nullptr))
{
  // MS2 reporters, without isotope correction and without MS1 (no purity)
  {
    MSExperiment exp;
    exp.addSpectrum(ms2("scan=1", 1.0, REPORTERS, &tmt6));
    IsobaricSpectrumQuantifier q(tmt6);
    q.setParameters(withoutCorrection(q));
    IsobaricSpectrumQuantifier::Summary summary;
    const auto results = q.quantify(exp, {0}, &summary);
    TEST_EQUAL(results.size(), 1)
    TEST_TRUE(results[0].status == Status::QUANTIFIED)
    TEST_EQUAL(results[0].id_index, 0)
    TEST_EQUAL(results[0].quant_index, 0)
    TEST_EQUAL(results[0].intensities.size(), 6)
    for (Size i = 0; i < REPORTERS.size(); ++i)
    {
      TEST_REAL_SIMILAR(results[0].intensities[i], REPORTERS[i])
    }
    TEST_REAL_SIMILAR(results[0].quant_purity, -1.0)
    TEST_REAL_SIMILAR(results[0].id_purity, -1.0)
    TEST_FALSE(summary.has_ms3)
    TEST_EQUAL(summary.quantified, 1)
    TEST_EQUAL(summary.channel_qc.size(), 6)
    TEST_EQUAL(summary.channel_qc[0].mz_deltas.size(), 1)
    TEST_REAL_SIMILAR(summary.channel_qc[0].mz_deltas[0], 0.0)
  }

  // isotope correction: the NNLS solution with the correction matrix of the method
  {
    MSExperiment exp;
    exp.addSpectrum(ms2("scan=1", 1.0, REPORTERS, &tmt6));
    IsobaricSpectrumQuantifier q(tmt6);
    const auto results = q.quantify(exp, {0});
    Matrix<double> m = tmt6.getIsotopeCorrectionMatrix();
    std::vector<double> b = REPORTERS, expected = REPORTERS;
    NonNegativeLeastSquaresSolver::solve(m, b, expected);
    TEST_TRUE(results[0].status == Status::QUANTIFIED)
    for (Size i = 0; i < expected.size(); ++i)
    {
      TEST_REAL_SIMILAR(results[0].intensities[i], expected[i])
    }
  }

  // min_reporter_intensity: channels below it are zero; a missing reporter ion is zero
  {
    MSExperiment exp;
    exp.addSpectrum(ms2("scan=1", 1.0, {1000.0, 50.0, 3000.0}, &tmt6));
    IsobaricSpectrumQuantifier q(tmt6);
    Param p = withoutCorrection(q);
    p.setValue("min_reporter_intensity", 100.0);
    q.setParameters(p);
    const auto results = q.quantify(exp, {0});
    TEST_REAL_SIMILAR(results[0].intensities[0], 1000.0)
    TEST_REAL_SIMILAR(results[0].intensities[1], 0.0)
    TEST_REAL_SIMILAR(results[0].intensities[2], 3000.0)
    TEST_REAL_SIMILAR(results[0].intensities[3], 0.0)
  }

  // indices of other spectra, and out of range
  {
    MSExperiment exp;
    exp.addSpectrum(ms1("scan=1", 1.0));
    exp.addSpectrum(ms2("scan=2", 2.0, REPORTERS, &tmt6));
    IsobaricSpectrumQuantifier q(tmt6);
    IsobaricSpectrumQuantifier::Summary summary;
    const auto results = q.quantify(exp, {0, 5, 1}, &summary);
    TEST_TRUE(results[0].status == Status::NOT_MS2)
    TEST_TRUE(results[1].status == Status::NOT_MS2)
    TEST_TRUE(results[2].status == Status::QUANTIFIED)
    TEST_TRUE(results[0].intensities.empty())
    TEST_EQUAL(summary.not_ms2, 2)
    TEST_EQUAL(summary.quantified, 1)
    // not quantified: no reporter ion statistics
    TEST_TRUE(std::isnan(summary.channel_qc[0].mz_deltas[0]))
  }

  // a scan window that does not reach the reporter ions
  {
    MSExperiment exp;
    MSSpectrum s = ms2("scan=1", 1.0, REPORTERS, &tmt6);
    ScanWindow w;
    w.begin = 200.0;
    w.end = 2000.0;
    s.getInstrumentSettings().getScanWindows().push_back(w);
    exp.addSpectrum(s);
    IsobaricSpectrumQuantifier q(tmt6);
    IsobaricSpectrumQuantifier::Summary summary;
    const auto results = q.quantify(exp, {0}, &summary);
    TEST_TRUE(results[0].status == Status::SCAN_WINDOW_INCOMPLETE)
    TEST_TRUE(results[0].intensities.empty())
    TEST_EQUAL(summary.scan_window_incomplete, 1)
  }

  // the MS1 precursor purity: the precursor's share of the intensity in its isolation window
  {
    MSExperiment exp;
    exp.addSpectrum(ms1("scan=1", 1.0, 100.0));
    exp.addSpectrum(ms2("scan=2", 2.0, REPORTERS, &tmt6));
    exp.addSpectrum(ms1("scan=3", 3.0));
    IsobaricSpectrumQuantifier q(tmt6);
    q.setParameters(withoutCorrection(q));
    auto results = q.quantify(exp, {1});
    TEST_REAL_SIMILAR(results[0].quant_purity, 0.5)
    TEST_REAL_SIMILAR(results[0].id_purity, 0.5)

    // interpolated with the next MS1 spectrum (purity 1) at the RT of the MS2 spectrum: halfway
    Param p = q.getParameters();
    p.setValue("purity_interpolation", "true");
    q.setParameters(p);
    results = q.quantify(exp, {1});
    TEST_REAL_SIMILAR(results[0].quant_purity, 0.75)
  }

  // a purity of 0, not unknown (-1), if the isolation window holds no precursor signal: only interference or nothing at
  // all (as before: e.g. the precursor purity filters of IsobaricChannelExtractor remove such spectra), also with the
  // interpolation
  {
    const auto survey = [](const std::string& native_id, double rt, const std::vector<Peak1D>& peaks)
    {
      MSSpectrum s;
      s.setMSLevel(1);
      s.setNativeID(native_id);
      s.setRT(rt);
      for (const Peak1D& peak : peaks) { s.push_back(peak); }
      return s;
    };
    // the precursor (500 Th) without intensity and an interferent inside the window (+-1 Th); a peak outside it only
    const std::vector<Peak1D> interference = {Peak1D(500.0, 0.0f), Peak1D(500.3, 100.0f)};
    const std::vector<Peak1D> empty = {Peak1D(400.0, 100.0f)};
    for (const bool interpolation : {false, true})
    {
      IsobaricSpectrumQuantifier q(tmt6);
      Param p = withoutCorrection(q);
      p.setValue("purity_interpolation", interpolation ? "true" : "false");
      q.setParameters(p);
      for (const auto& [first, next] : std::vector<std::pair<std::vector<Peak1D>, std::vector<Peak1D>>>{
             {interference, interference}, {empty, empty}, {empty, interference}, {interference, empty}})
      {
        MSExperiment exp;
        exp.addSpectrum(survey("scan=1", 1.0, first));
        exp.addSpectrum(ms2("scan=2", 2.0, REPORTERS, &tmt6));
        exp.addSpectrum(survey("scan=3", 3.0, next));
        const auto results = q.quantify(exp, {1});
        TEST_REAL_SIMILAR(results[0].quant_purity, 0.0)
        TEST_REAL_SIMILAR(results[0].id_purity, 0.0)
      }
    }
  }

  // FAIMS: the survey scan of the same compensation voltage, not the preceding one of another
  {
    MSExperiment exp;
    MSSpectrum survey_40 = ms1("scan=1", 1.0);        // CV -40: the precursor alone
    MSSpectrum survey_60 = ms1("scan=2", 1.5, 100.0); // CV -60: with another ion
    MSSpectrum fragments = ms2("scan=3", 2.0, REPORTERS, &tmt6);
    for (auto [s, cv] : std::vector<std::pair<MSSpectrum*, double>>{{&survey_40, -40.0}, {&survey_60, -60.0}, {&fragments, -40.0}})
    {
      s->setDriftTimeUnit(DriftTimeUnit::FAIMS_COMPENSATION_VOLTAGE);
      s->setDriftTime(cv);
    }
    exp.addSpectrum(survey_40);
    exp.addSpectrum(survey_60);
    exp.addSpectrum(fragments);
    IsobaricSpectrumQuantifier q(tmt6);
    q.setParameters(withoutCorrection(q));
    const auto results = q.quantify(exp, {2});
    TEST_REAL_SIMILAR(results[0].quant_purity, 1.0)
  }

  // FAIMS, MS2 spectrum without a CV: the next survey scan for the interpolation has the CV of its survey scan
  // (not the -60 V one in between: interpolated with it, the purity would be 0.75)
  {
    MSExperiment exp;
    MSSpectrum survey_40 = ms1("scan=1", 1.0);        // CV -40: the precursor alone
    MSSpectrum fragments = ms2("scan=2", 2.0, REPORTERS, &tmt6);
    MSSpectrum survey_60 = ms1("scan=3", 3.0, 100.0); // CV -60: with another ion (purity 0.5)
    MSSpectrum next_40 = ms1("scan=4", 4.0);          // CV -40: the precursor alone
    for (auto [s, cv] : std::vector<std::pair<MSSpectrum*, double>>{{&survey_40, -40.0}, {&survey_60, -60.0}, {&next_40, -40.0}})
    {
      s->setDriftTimeUnit(DriftTimeUnit::FAIMS_COMPENSATION_VOLTAGE);
      s->setDriftTime(cv);
    }
    exp.addSpectrum(survey_40);
    exp.addSpectrum(fragments);
    exp.addSpectrum(survey_60);
    exp.addSpectrum(next_40);
    IsobaricSpectrumQuantifier q(tmt6);
    Param p = withoutCorrection(q);
    p.setValue("purity_interpolation", "true");
    q.setParameters(p);
    const auto results = q.quantify(exp, {1});
    TEST_REAL_SIMILAR(results[0].quant_purity, 1.0)
  }

  // SPS-MS3: the reporter ions of the MS3 spectrum; an MS2 spectrum without one is not quantified
  {
    MSExperiment exp;
    exp.addSpectrum(ms1("scan=1", 1.0, 100.0));
    exp.addSpectrum(ms2("scan=2", 2.0));
    exp.addSpectrum(ms3("scan=3", "scan=2", 2.1, REPORTERS, tmt6));
    exp.addSpectrum(ms2("scan=4", 3.0, REPORTERS, &tmt6));
    IsobaricSpectrumQuantifier q(tmt6);
    q.setParameters(withoutCorrection(q));
    IsobaricSpectrumQuantifier::Summary summary;
    auto results = q.quantify(exp, {1, 3}, &summary);
    TEST_TRUE(summary.has_ms3)
    TEST_TRUE(results[0].status == Status::QUANTIFIED)
    TEST_EQUAL(results[0].id_index, 1)
    TEST_EQUAL(results[0].quant_index, 2)
    TEST_REAL_SIMILAR(results[0].intensities[5], 6000.0)
    TEST_REAL_SIMILAR(results[0].quant_purity, 1.0) // the SPS precursors (no isolation window given)
    TEST_REAL_SIMILAR(results[0].id_purity, -1.0)  // only with calculate_id_purity
    TEST_TRUE(results[1].status == Status::NO_MS3)
    TEST_EQUAL(results[1].quant_index, -1)
    TEST_EQUAL(summary.no_ms3, 1)

    // the purity of the SPS precursors only with calculate_ms3_purity
    {
      IsobaricSpectrumQuantifier without_ms3_purity(tmt6);
      Param p = withoutCorrection(without_ms3_purity);
      p.setValue("calculate_ms3_purity", "false");
      without_ms3_purity.setParameters(p);
      const auto r = without_ms3_purity.quantify(exp, {1});
      TEST_TRUE(r[0].status == Status::QUANTIFIED)
      TEST_REAL_SIMILAR(r[0].intensities[5], 6000.0)
      TEST_REAL_SIMILAR(r[0].quant_purity, -1.0)
    }

    Param p = q.getParameters();
    p.setValue("calculate_id_purity", "true");
    q.setParameters(p);
    results = q.quantify(exp, {1});
    TEST_REAL_SIMILAR(results[0].id_purity, 0.5)
  }

  // SPS-MS3: an MS3 spectrum without a precursor spectrum reference belongs to the preceding MS2 spectrum. The MS1
  // purity is interpolated with the next MS1 spectrum after the MS2 spectrum, also if that comes before the MS3 spectrum.
  {
    MSExperiment exp;
    exp.addSpectrum(ms1("scan=1", 1.0));        // purity 1
    exp.addSpectrum(ms2("scan=2", 2.0));
    exp.addSpectrum(ms1("scan=3", 3.0, 100.0)); // purity 0.5
    MSSpectrum unreferenced = ms3("scan=4", "", 3.5, REPORTERS, tmt6);
    unreferenced.getPrecursors()[0].removeMetaValue("spectrum_ref");
    exp.addSpectrum(unreferenced);
    exp.addSpectrum(ms1("scan=5", 5.0));        // purity 1
    IsobaricSpectrumQuantifier q(tmt6);
    Param p = withoutCorrection(q);
    p.setValue("calculate_id_purity", "true");
    p.setValue("purity_interpolation", "true");
    q.setParameters(p);
    const auto results = q.quantify(exp, {1});
    TEST_TRUE(results[0].status == Status::QUANTIFIED)
    TEST_EQUAL(results[0].quant_index, 3)
    TEST_REAL_SIMILAR(results[0].intensities[5], 6000.0)
    TEST_REAL_SIMILAR(results[0].id_purity, 0.75) // halfway between scan 1 and scan 3, not scan 5
  }

  // SPS-MS3: the first usable MS3 spectrum of an MS2 spectrum, not an empty one or one whose scan window does not
  // reach the reporter ions; if none is usable, the first one
  {
    MSExperiment exp;
    exp.addSpectrum(ms1("scan=1", 1.0));
    exp.addSpectrum(ms2("scan=2", 2.0));
    exp.addSpectrum(ms3("scan=3", "scan=2", 2.1, {}, tmt6));                                     // empty
    MSSpectrum narrow = ms3("scan=4", "scan=2", 2.2, {1.0, 1.0, 1.0, 1.0, 1.0, 1.0}, tmt6);
    ScanWindow w;
    w.begin = 200.0;
    w.end = 2000.0;
    narrow.getInstrumentSettings().getScanWindows().push_back(w);
    exp.addSpectrum(narrow);                                                                     // scan window
    exp.addSpectrum(ms3("scan=5", "scan=2", 2.3, REPORTERS, tmt6));
    exp.addSpectrum(ms2("scan=6", 3.0));
    narrow.getPrecursors()[0].setMetaValue("spectrum_ref", "scan=6");
    narrow.setNativeID("scan=7");
    exp.addSpectrum(narrow);                                                                     // of scan=6, unusable
    IsobaricSpectrumQuantifier q(tmt6);
    q.setParameters(withoutCorrection(q));
    const auto results = q.quantify(exp, {1, 5});
    TEST_TRUE(results[0].status == Status::QUANTIFIED)
    TEST_EQUAL(results[0].quant_index, 4)
    TEST_REAL_SIMILAR(results[0].intensities[0], 1000.0)
    TEST_TRUE(results[1].status == Status::SCAN_WINDOW_INCOMPLETE)
    TEST_EQUAL(results[1].quant_index, 6)
  }
}
END_SECTION

START_SECTION(std::vector<Result> quantifyPairs(const MSExperiment& exp, const std::vector<std::pair<Size, Size>>& spectrum_pairs, Summary* summary = nullptr))
{
  // the caller chooses the quantification spectra: here not the first MS3 spectrum (CID) of the MS2 spectrum, but
  // the second one (HCD); and each of them, as IsobaricChannelExtractor does with select_activation "any"
  MSExperiment exp;
  exp.addSpectrum(ms1("scan=1", 1.0));
  exp.addSpectrum(ms2("scan=2", 2.0, REPORTERS, &tmt6));
  MSSpectrum cid = ms3("scan=3", "scan=2", 2.1, {600.0, 500.0, 400.0, 300.0, 200.0, 100.0}, tmt6);
  cid.getPrecursors()[0].setActivationMethods({Precursor::ActivationMethod::CID});
  exp.addSpectrum(cid);
  MSSpectrum hcd = ms3("scan=4", "scan=2", 2.2, REPORTERS, tmt6);
  hcd.getPrecursors()[0].setActivationMethods({Precursor::ActivationMethod::HCD});
  exp.addSpectrum(hcd);
  exp.addSpectrum(ms2("scan=5", 3.0));
  exp.addSpectrum(ms3("scan=6", "scan=5", 3.1, REPORTERS, tmt6));

  IsobaricSpectrumQuantifier q(tmt6);
  Param p = withoutCorrection(q);
  p.setValue("calculate_id_purity", "true");
  q.setParameters(p);
  IsobaricSpectrumQuantifier::Summary summary;
  const auto results = q.quantifyPairs(exp, std::vector<std::pair<Size, Size>>{{1, 3}, {1, 2}, {0, 0}}, &summary);
  TEST_EQUAL(results.size(), 3)
  TEST_TRUE(results[0].status == Status::QUANTIFIED)
  TEST_EQUAL(results[0].id_index, 1)
  TEST_EQUAL(results[0].quant_index, 3)
  TEST_EQUAL(exp[results[0].quant_index].getNativeID(), "scan=4")
  for (Size i = 0; i < REPORTERS.size(); ++i)
  {
    TEST_REAL_SIMILAR(results[0].intensities[i], REPORTERS[i])
  }
  TEST_REAL_SIMILAR(results[0].id_purity, 1.0) // the MS1 purity of the MS2 precursor
  TEST_TRUE(results[1].status == Status::QUANTIFIED)
  TEST_EQUAL(results[1].quant_index, 2)
  TEST_REAL_SIMILAR(results[1].intensities[0], 600.0)
  TEST_TRUE(results[2].status == Status::NOT_MS2)
  TEST_TRUE(summary.has_ms3)
  TEST_EQUAL(summary.quantified, 2)
  TEST_EQUAL(summary.not_ms2, 1)
  TEST_EQUAL(summary.channel_qc[0].mz_deltas.size(), 3)

  // the MS2 spectrum itself: quantified from its own reporter ions, with the MS1 purity as quantification purity
  const auto own = q.quantifyPairs(exp, std::vector<std::pair<Size, Size>>{{1, 1}});
  TEST_TRUE(own[0].status == Status::QUANTIFIED)
  TEST_EQUAL(own[0].quant_index, 1)
  TEST_REAL_SIMILAR(own[0].intensities[5], 6000.0)
  TEST_REAL_SIMILAR(own[0].quant_purity, 1.0)

  // a quantification spectrum that is neither the MS2 spectrum nor one of its MS3 spectra
  TEST_EXCEPTION(Exception::InvalidValue, q.quantifyPairs(exp, std::vector<std::pair<Size, Size>>{{1, 5}}))
  TEST_EXCEPTION(Exception::InvalidValue, q.quantifyPairs(exp, std::vector<std::pair<Size, Size>>{{1, 0}}))
  TEST_EXCEPTION(Exception::InvalidValue, q.quantifyPairs(exp, std::vector<std::pair<Size, Size>>{{1, 99}}))

  // nothing is logged per spectrum: an SPS-MS3 spectrum with one precursor per SPS ion (MSExperiment's
  // getFirstProductSpectrum() warns about those), and an empty reporter scan (zero in every channel, no reporter ion
  // statistics; the extractor would warn about it)
  {
    MSExperiment exp;
    exp.addSpectrum(ms1("scan=1", 1.0));
    exp.addSpectrum(ms2("scan=2", 2.0));
    MSSpectrum sps = ms3("scan=3", "scan=2", 2.2, REPORTERS, tmt6);
    for (double mz : {350.0, 400.0})
    {
      Precursor p;
      p.setMZ(mz);
      p.setMetaValue("spectrum_ref", "scan=2");
      sps.getPrecursors().push_back(p);
    }
    exp.addSpectrum(sps);
    exp.addSpectrum(ms2("scan=4", 3.0));
    exp.addSpectrum(ms3("scan=5", "scan=4", 3.1, {}, tmt6)); // empty

    IsobaricSpectrumQuantifier q(tmt6);
    q.setParameters(withoutCorrection(q));
    // the warnings of the quantification of @p ms2_index (a single spectrum: the first iteration of the parallel
    // loop, i.e. on this thread, whose log stream is captured)
    auto warnings = [&](Size ms2_index, IsobaricSpectrumQuantifier::Summary& summary)
    {
      OPENMS_LOG_WARN.flush();
      OPENMS_LOG_WARN.rdbuf()->clearCache();
      std::ostringstream captured;
      OPENMS_LOG_WARN.insert(captured);
      try
      {
        q.quantify(exp, {ms2_index}, &summary);
      }
      catch (...)
      {
        OPENMS_LOG_WARN.remove(captured);
        throw;
      }
      OPENMS_LOG_WARN.flush(); // a line ending in '\n' waits in the buffer until then
      OPENMS_LOG_WARN.remove(captured);
      return captured.str();
    };
    IsobaricSpectrumQuantifier::Summary ignored;
    TEST_EQUAL(warnings(1, ignored), "")
    TEST_EQUAL(warnings(3, ignored), "")

    IsobaricSpectrumQuantifier::Summary summary;
    const auto results = q.quantify(exp, {1, 3}, &summary);
    TEST_TRUE(results[0].status == Status::QUANTIFIED)
    TEST_EQUAL(results[0].quant_index, 2)
    TEST_REAL_SIMILAR(results[0].intensities[5], 6000.0)
    TEST_TRUE(results[1].status == Status::QUANTIFIED)
    TEST_EQUAL(results[1].quant_index, 4)
    TEST_EQUAL(results[1].intensities.size(), 6)
    TEST_REAL_SIMILAR(results[1].intensities[0], 0.0)
    TEST_REAL_SIMILAR(results[1].intensities[5], 0.0)
    TEST_EQUAL(summary.channel_qc.size(), 6)
    TEST_REAL_SIMILAR(summary.channel_qc[5].mz_deltas[0], 0.0)
    TEST_TRUE(std::isnan(summary.channel_qc[5].mz_deltas[1]))

    // without a summary, the same results (no reporter ion statistics are collected)
    const auto without = q.quantify(exp, {1, 3});
    TEST_EQUAL(without.size(), 2)
    for (Size i = 0; i < without.size(); ++i)
    {
      TEST_TRUE(without[i].status == results[i].status)
      TEST_EQUAL(without[i].quant_index, results[i].quant_index)
      TEST_EQUAL(without[i].intensities.size(), results[i].intensities.size())
      for (Size channel = 0; channel < without[i].intensities.size(); ++channel)
      {
        TEST_REAL_SIMILAR(without[i].intensities[channel], results[i].intensities[channel])
      }
    }
  }
}
END_SECTION

START_SECTION(std::vector<Result> quantifyAll(const MSExperiment& exp, Summary* summary = nullptr))
{
  MSExperiment exp;
  exp.addSpectrum(ms1("scan=1", 1.0));
  exp.addSpectrum(ms2("scan=2", 2.0, REPORTERS, &tmt6));
  exp.addSpectrum(ms2("scan=3", 2.5, REPORTERS, &tmt6));
  exp.addSpectrum(ms1("scan=4", 3.0));
  IsobaricSpectrumQuantifier q(tmt6);
  IsobaricSpectrumQuantifier::Summary summary;
  const auto results = q.quantifyAll(exp, &summary);
  TEST_EQUAL(results.size(), 2)
  TEST_EQUAL(results[0].id_index, 1)
  TEST_EQUAL(results[1].id_index, 2)
  TEST_EQUAL(summary.quantified, 2)

  // an MS2 spectrum without precursor (as can be passed before identification): quantified, with unknown purity
  MSExperiment no_precursor;
  no_precursor.addSpectrum(ms1("scan=1", 1.0));
  MSSpectrum fragments = ms2("scan=2", 2.0, REPORTERS, &tmt6);
  fragments.getPrecursors().clear();
  no_precursor.addSpectrum(fragments);
  no_precursor.addSpectrum(ms1("scan=3", 3.0));
  for (const std::string interpolation : {"true", "false"})
  {
    IsobaricSpectrumQuantifier q2(tmt6);
    Param p = withoutCorrection(q2);
    p.setValue("purity_interpolation", interpolation);
    q2.setParameters(p);
    const auto no_precursor_results = q2.quantifyAll(no_precursor);
    TEST_EQUAL(no_precursor_results.size(), 1)
    TEST_TRUE(no_precursor_results[0].status == Status::QUANTIFIED)
    TEST_REAL_SIMILAR(no_precursor_results[0].intensities[5], 6000.0)
    TEST_REAL_SIMILAR(no_precursor_results[0].quant_purity, -1.0)
    TEST_REAL_SIMILAR(no_precursor_results[0].id_purity, -1.0)
  }

  // a method set to resolved TMT 6-plex after the parameters: the reporter mass shift is checked again before quantifying
  TMTSixPlexQuantitationMethod later;
  IsobaricSpectrumQuantifier q3(later);
  Param p3 = q3.getParameters();
  p3.setValue("reporter_mass_shift", 0.01); // accepted for nominal reporter ions
  q3.setParameters(p3);
  Param mp = later.getParameters();
  mp.setValue("reporter_resolution", "resolved");
  later.setParameters(mp);
  TEST_EXCEPTION(Exception::InvalidParameter, q3.quantifyAll(exp))
}
END_SECTION

START_SECTION(void printStats(const Summary& summary) const)
{
  MSExperiment exp;
  MSSpectrum s = ms2("scan=1", 1.0, REPORTERS, &tmt6);
  s[0].setMZ(s[0].getMZ() + 0.001); // the first reporter ion is 0.001 Th above its m/z: a negative deviation
  s.sortByPosition();
  exp.addSpectrum(s);
  exp.addSpectrum(ms2("scan=2", 2.0)); // no reporter ions
  IsobaricSpectrumQuantifier q(tmt6);
  IsobaricSpectrumQuantifier::Summary summary;
  q.quantify(exp, {0, 1}, &summary);
  q.printStats(summary);
  q.printStats(summary);
  // the statistics are left as they are: one entry per spectrum, NaN for the spectrum without reporter ions
  TEST_EQUAL(summary.channel_qc[0].mz_deltas.size(), 2)
  TEST_REAL_SIMILAR(summary.channel_qc[0].mz_deltas[0], -0.001) // theoretical minus observed m/z, not made absolute
  TEST_TRUE(std::isnan(summary.channel_qc[0].mz_deltas[1]))
  // a summary no quantify() call has filled (regression: it was indexed per channel)
  IsobaricSpectrumQuantifier::Summary empty;
  q.printStats(empty);
  TEST_TRUE(empty.channel_qc.empty())
}
END_SECTION

START_SECTION(([EXTRA] SPS-MS3: an MS3 spectrum whose precursor references a spectrum that is not there))
{
  // e.g. an mzML filtered to a subset of spectra: the MS2 spectrum scan=5 was removed. Its MS3 spectrum is not
  // quantified for the preceding MS2 spectrum scan=2 (MSExperiment::getPrecursorSpectrum() falls back to it).
  // An MS3 spectrum without a reference belongs to the preceding MS2 spectrum. A reference resolves to an MS2
  // spectrum before the MS3 spectrum only: scan=10 references scan=11, which follows it.
  MSExperiment exp;
  exp.addSpectrum(ms1("scan=1", 1.0));
  exp.addSpectrum(ms2("scan=2", 2.0));
  exp.addSpectrum(ms3("scan=6", "scan=5", 2.1, REPORTERS, tmt6));
  exp.addSpectrum(ms2("scan=7", 3.0));
  exp.addSpectrum(ms3("scan=8", "", 3.1, REPORTERS, tmt6));
  exp.addSpectrum(ms3("scan=10", "scan=11", 3.2, REPORTERS, tmt6));
  exp.addSpectrum(ms2("scan=11", 4.0));
  IsobaricSpectrumQuantifier q(tmt6);
  q.setParameters(withoutCorrection(q));
  const auto results = q.quantify(exp, {1, 3, 6});
  TEST_TRUE(results[0].status == Status::NO_MS3)
  TEST_EQUAL(results[0].quant_index, -1)
  TEST_TRUE(results[1].status == Status::QUANTIFIED)
  TEST_EQUAL(results[1].quant_index, 4)
  TEST_TRUE(results[2].status == Status::NO_MS3)
  TEST_EQUAL(results[2].quant_index, -1)
}
END_SECTION

START_SECTION(([EXTRA] signal-to-noise ratios from the noise sampled by the instrument))
{
  const auto& channels = tmt6.getChannelInformation();
  // without isotope correction: S/N = (I - B) / N at the theoretical reporter m/z, the uncorrected values kept
  {
    MSExperiment exp;
    exp.addSpectrum(withNoise(ms2("scan=1", 1.0, REPORTERS, &tmt6)));
    IsobaricSpectrumQuantifier q(tmt6);
    q.setParameters(withoutCorrection(q));
    IsobaricSpectrumQuantifier::Summary summary;
    const auto results = q.quantify(exp, {0}, &summary);
    TEST_TRUE(results[0].status == Status::QUANTIFIED)
    TEST_EQUAL(summary.with_sn, 1)
    TEST_EQUAL(results[0].noise.size(), 6)
    TEST_EQUAL(results[0].baseline.size(), 6)
    TEST_EQUAL(results[0].uncorrected_sn.size(), 6)
    TEST_EQUAL(results[0].sn.size(), 6)
    for (Size i = 0; i < 6; ++i)
    {
      const double mz = channels[i].center;
      TEST_REAL_SIMILAR(results[0].uncorrected_intensities[i], REPORTERS[i])
      TEST_REAL_SIMILAR(results[0].noise[i], noiseAt(mz))
      TEST_REAL_SIMILAR(results[0].baseline[i], baselineAt(mz))
      TEST_REAL_SIMILAR(results[0].uncorrected_sn[i], (REPORTERS[i] - baselineAt(mz)) / noiseAt(mz))
      TEST_REAL_SIMILAR(results[0].sn[i], results[0].uncorrected_sn[i])
    }
  }

  // a negative baseline: (I - B) / N for the reporter ions found, zero for a channel without a reporter ion
  {
    std::vector<double> reporters = REPORTERS;
    reporters[2] = 0.0;
    MSExperiment exp;
    exp.addSpectrum(withNoise(ms2("scan=1", 1.0, reporters, &tmt6), NOISE_MZ, NOISE, {-50.0, -50.0, -50.0}));
    IsobaricSpectrumQuantifier q(tmt6);
    q.setParameters(withoutCorrection(q));
    const auto results = q.quantify(exp, {0});
    TEST_EQUAL(results[0].uncorrected_sn.size(), 6)
    TEST_REAL_SIMILAR(results[0].uncorrected_intensities[2], 0.0)
    TEST_REAL_SIMILAR(results[0].baseline[2], -50.0)
    TEST_REAL_SIMILAR(results[0].uncorrected_sn[2], 0.0)
    TEST_REAL_SIMILAR(results[0].sn[2], 0.0)
    TEST_REAL_SIMILAR(results[0].uncorrected_sn[0], (REPORTERS[0] + 50.0) / noiseAt(channels[0].center))
  }

  // sn_subtract_baseline false: I / N, also without a baseline array (whose baseline is NaN)
  {
    MSExperiment exp;
    exp.addSpectrum(withNoise(ms2("scan=1", 1.0, REPORTERS, &tmt6), NOISE_MZ, NOISE, {}));
    IsobaricSpectrumQuantifier q(tmt6);
    Param p = withoutCorrection(q);
    p.setValue("sn_subtract_baseline", "false");
    q.setParameters(p);
    const auto results = q.quantify(exp, {0});
    TEST_EQUAL(results[0].sn.size(), 6)
    TEST_TRUE(std::isnan(results[0].baseline[0]))
    TEST_REAL_SIMILAR(results[0].sn[0], REPORTERS[0] / noiseAt(channels[0].center))
    // subtracting a baseline that is not there: no S/N
    IsobaricSpectrumQuantifier with_baseline(tmt6);
    with_baseline.setParameters(withoutCorrection(with_baseline));
    TEST_EQUAL(with_baseline.quantify(exp, {0})[0].sn.size(), 0)
  }

  // isotope correction: the impurities describe how the ions of a label spread over the channels (I = A x); the
  // S/N divides each channel by its own noise (here unequal: 10 + (m/z - 100)), so the corrected S/N is x / N.
  // Observed intensities made from known x (zero baseline): the corrected S/N must give x / N back
  {
    const Matrix<double> A = tmt6.getIsotopeCorrectionMatrix();
    const auto observed = [&A](const std::vector<double>& x)
    {
      std::vector<double> intensities(x.size(), 0.0);
      for (Size i = 0; i < x.size(); ++i)
      {
        for (Size j = 0; j < x.size(); ++j) { intensities[i] += A(i, j) * x[j]; }
      }
      return intensities;
    };
    Param p = IsobaricSpectrumQuantifier(tmt6).getParameters();
    p.setValue("purity_interpolation", "false");
    // the reporter peaks are single precision: compare to an absolute tolerance far below the S/N of the label
    TOLERANCE_ABSOLUTE(1e-2)
    // the ions of one label only (1,000,000 in 126), with noise falling with m/z (from about 104 at 126 Th to 99 at
    // 131 Th): the other channels keep an S/N of zero (with A instead of D^-1 A D, 127 would get an S/N of about 9)
    {
      const std::vector<double> x = {1.0e6, 0.0, 0.0, 0.0, 0.0, 0.0};
      MSExperiment exp;
      exp.addSpectrum(withNoise(ms2("scan=1", 1.0, observed(x), &tmt6), NOISE_MZ, {130.0, 100.0, 70.0}, {0.0, 0.0, 0.0}));
      IsobaricSpectrumQuantifier q(tmt6);
      q.setParameters(p);
      const auto results = q.quantify(exp, {0});
      TEST_EQUAL(results[0].sn.size(), 6)
      TEST_REAL_SIMILAR(results[0].intensities[1], 0.0)
      for (Size i = 0; i < 6; ++i)
      {
        const double noise = 130.0 - (channels[i].center - 100.0);
        TEST_REAL_SIMILAR(results[0].noise[i], noise)
        TEST_REAL_SIMILAR(results[0].sn[i], x[i] / noise)
      }
      // the impurity of 126 in 127 is there before the correction: 8.6 of its 108.9 ions (main peak 100 %), S/N about 768
      TEST_REAL_SIMILAR(results[0].uncorrected_sn[1], x[0] * 8.6 / 108.9 / (130.0 - (channels[1].center - 100.0)))
    }
    // all labels
    {
      const std::vector<double> x = {1000.0, 2000.0, 3000.0, 4000.0, 5000.0, 6000.0};
      MSExperiment exp;
      exp.addSpectrum(withNoise(ms2("scan=1", 1.0, observed(x), &tmt6), NOISE_MZ, NOISE, {0.0, 0.0, 0.0}));
      IsobaricSpectrumQuantifier q(tmt6);
      q.setParameters(p);
      const auto results = q.quantify(exp, {0});
      for (Size i = 0; i < 6; ++i)
      {
        TEST_REAL_SIMILAR(results[0].intensities[i], x[i])
        TEST_REAL_SIMILAR(results[0].sn[i], x[i] / noiseAt(channels[i].center))
      }
      TEST_NOT_EQUAL(results[0].sn[0], results[0].uncorrected_sn[0])
    }
    TOLERANCE_ABSOLUTE(1e-5)
  }

  // a channel without reporter ion has S/N zero (not negative); one set to zero by min_reporter_intensity too
  {
    MSExperiment exp;
    exp.addSpectrum(withNoise(ms2("scan=1", 1.0, {1000.0, 50.0, 3000.0}, &tmt6)));
    IsobaricSpectrumQuantifier q(tmt6);
    Param p = withoutCorrection(q);
    p.setValue("min_reporter_intensity", 100.0);
    q.setParameters(p);
    const auto results = q.quantify(exp, {0});
    TEST_REAL_SIMILAR(results[0].uncorrected_sn[1], (50.0 - baselineAt(channels[1].center)) / noiseAt(channels[1].center))
    TEST_REAL_SIMILAR(results[0].sn[1], 0.0)
    TEST_REAL_SIMILAR(results[0].uncorrected_intensities[1], 50.0)
    TEST_REAL_SIMILAR(results[0].intensities[1], 0.0)
    TEST_REAL_SIMILAR(results[0].uncorrected_sn[3], 0.0)
    TEST_REAL_SIMILAR(results[0].sn[3], 0.0)
    TEST_REAL_SIMILAR(results[0].sn[0], (1000.0 - baselineAt(channels[0].center)) / noiseAt(channels[0].center))
  }

  // no S/N at all (never a partial one, never noise zero): without noise arrays, with a reporter m/z outside the
  // grid, with zero noise at a reporter, without a baseline array (subtracted by default); the intensities are
  // quantified all the same, and the summary counts each reason
  {
    MSExperiment exp;
    exp.addSpectrum(ms2("scan=1", 1.0, REPORTERS, &tmt6));
    exp.addSpectrum(withNoise(ms2("scan=2", 2.0, REPORTERS, &tmt6), {100.0, 130.0}, {10.0, 40.0}, {1.0, 4.0}));
    exp.addSpectrum(withNoise(ms2("scan=3", 3.0, REPORTERS, &tmt6), NOISE_MZ, {0.0, 0.0, 0.0}));
    exp.addSpectrum(withNoise(ms2("scan=4", 4.0, REPORTERS, &tmt6), NOISE_MZ, NOISE, {}));
    IsobaricSpectrumQuantifier q(tmt6);
    q.setParameters(withoutCorrection(q));
    IsobaricSpectrumQuantifier::Summary summary;
    const auto results = q.quantify(exp, {0, 1, 2, 3}, &summary);
    TEST_EQUAL(summary.quantified, 4)
    TEST_EQUAL(summary.with_sn, 0)
    TEST_EQUAL(summary.sn_no_noise_data, 1)
    TEST_EQUAL(summary.sn_outside_noise_grid, 1)
    TEST_EQUAL(summary.sn_nonpositive_noise, 1)
    TEST_EQUAL(summary.sn_no_baseline, 1)
    for (const auto& result : results)
    {
      TEST_TRUE(result.status == Status::QUANTIFIED)
      TEST_REAL_SIMILAR(result.intensities[0], REPORTERS[0])
      TEST_EQUAL(result.uncorrected_intensities.size(), 6)
      TEST_EQUAL(result.noise.size(), 0)
      TEST_EQUAL(result.baseline.size(), 0)
      TEST_EQUAL(result.uncorrected_sn.size(), 0)
      TEST_EQUAL(result.sn.size(), 0)
    }
  }

  // SPS-MS3: the noise of the MS3 spectrum, which holds the reporter ions (not that of the MS2 spectrum)
  {
    MSExperiment exp;
    exp.addSpectrum(ms1("scan=1", 1.0));
    exp.addSpectrum(withNoise(ms2("scan=2", 2.0), NOISE_MZ, {1.0, 1.0, 1.0}, {0.0, 0.0, 0.0}));
    exp.addSpectrum(withNoise(ms3("scan=3", "scan=2", 3.0, REPORTERS, tmt6)));
    IsobaricSpectrumQuantifier q(tmt6);
    q.setParameters(withoutCorrection(q));
    const auto results = q.quantify(exp, {1});
    TEST_EQUAL(results[0].quant_index, 2)
    TEST_REAL_SIMILAR(results[0].noise[0], noiseAt(channels[0].center))
    TEST_REAL_SIMILAR(results[0].sn[5], (REPORTERS[5] - baselineAt(channels[5].center)) / noiseAt(channels[5].center))
  }
}
END_SECTION

START_SECTION(([EXTRA] invalid parameters))
{
  // a reporter_mass_shift too large for TMT 10-plex is refused, as by IsobaricChannelExtractor
  TMTTenPlexQuantitationMethod tmt10;
  IsobaricSpectrumQuantifier q10(tmt10);
  Param p = q10.getParameters();
  p.setValue("reporter_mass_shift", 0.004);
  TEST_EXCEPTION(Exception::InvalidParameter, q10.setParameters(p))
  TMTSixPlexQuantitationMethod method;
  IsobaricSpectrumQuantifier q(method);
  q.setParameters(p); // fine for 6-plex
  TEST_REAL_SIMILAR(double(q.getParameters().getValue("reporter_mass_shift")), 0.004)

  // a correction matrix that cannot be parsed is refused, but only if the isotope correction is on
  Param mp = method.getParameters();
  mp.setValue("correction_matrix", std::vector<std::string>{"not a matrix"});
  method.setParameters(mp);
  MSExperiment exp;
  exp.addSpectrum(ms2("scan=1", 1.0, REPORTERS, &method));
  IsobaricSpectrumQuantifier with_correction(method);
  TEST_EXCEPTION(Exception::InvalidParameter, with_correction.quantify(exp, {0}))
  IsobaricSpectrumQuantifier without_correction(method);
  without_correction.setParameters(withoutCorrection(without_correction));
  const auto results = without_correction.quantify(exp, {0});
  TEST_TRUE(results[0].status == Status::QUANTIFIED)
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
END_TEST
