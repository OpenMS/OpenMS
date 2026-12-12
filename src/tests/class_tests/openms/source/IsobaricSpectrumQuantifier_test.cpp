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

#include <sstream>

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
  TEST_EQUAL(p.size(), 7)
  TEST_REAL_SIMILAR(double(p.getValue("reporter_mass_shift")), 0.002)
  TEST_EQUAL(p.getValue("isotope_correction").toString(), "true")
  TEST_EQUAL(p.getValue("calculate_id_purity").toString(), "false")
  TEST_EQUAL(p.getValue("calculate_ms3_purity").toString(), "true")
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
