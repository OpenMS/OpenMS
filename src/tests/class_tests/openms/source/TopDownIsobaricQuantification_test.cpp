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
#include <OpenMS/ANALYSIS/TOPDOWN/TopDownIsobaricQuantification.h>
///////////////////////////

#include <OpenMS/ANALYSIS/QUANTITATION/TMTSixPlexQuantitationMethod.h>
#include <OpenMS/ANALYSIS/TOPDOWN/DeconvolvedSpectrum.h>
#include <OpenMS/ANALYSIS/TOPDOWN/PeakGroup.h>
#include <OpenMS/ANALYSIS/TOPDOWN/TopDownHelperClasses.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/ML/NNLS/NonNegativeLeastSquaresSolver.h>

using namespace OpenMS;
using namespace std;

namespace
{
  const TMTSixPlexQuantitationMethod TMT6;

  MSSpectrum ms1(const std::string& native_id, double rt)
  {
    MSSpectrum s;
    s.setMSLevel(1);
    s.setNativeID(native_id);
    s.setRT(rt);
    s.push_back(Peak1D(800.0, 1e5));
    return s;
  }

  // an MS2 spectrum of a precursor at @p mz, with reporter ions (none: no reporter ions)
  MSSpectrum ms2(const std::string& native_id, double rt, double mz, const std::vector<double>& reporters,
                 Precursor::ActivationMethod activation = Precursor::ActivationMethod::HCD)
  {
    MSSpectrum s;
    s.setMSLevel(2);
    s.setNativeID(native_id);
    s.setRT(rt);
    Precursor p;
    p.setMZ(mz);
    p.setCharge(10);
    p.setIsolationWindowLowerOffset(1.0);
    p.setIsolationWindowUpperOffset(1.0);
    p.getActivationMethods().insert(activation);
    s.getPrecursors().push_back(p);
    for (Size i = 0; i < reporters.size(); ++i)
    {
      s.push_back(Peak1D(TMT6.getChannelInformation()[i].center, reporters[i]));
    }
    s.push_back(Peak1D(500.0, 50.0)); // a fragment
    s.sortByPosition();
    return s;
  }

  // an SPS-MS3 spectrum of the MS2 spectrum @p parent, with reporter ions
  MSSpectrum ms3(const std::string& native_id, const std::string& parent, double rt, const std::vector<double>& reporters,
                 Precursor::ActivationMethod activation)
  {
    MSSpectrum s;
    s.setMSLevel(3);
    s.setNativeID(native_id);
    s.setRT(rt);
    Precursor p;
    p.setMZ(500.0);
    p.setMetaValue("spectrum_ref", parent);
    p.getActivationMethods().insert(activation);
    s.getPrecursors().push_back(p);
    for (Size i = 0; i < reporters.size(); ++i)
    {
      s.push_back(Peak1D(TMT6.getChannelInformation()[i].center, reporters[i]));
    }
    s.sortByPosition();
    return s;
  }

  // the deconvolved spectrum of exp[index] (scan number index + 1), with a precursor of mass @p mass from scan @p precursor_scan
  DeconvolvedSpectrum deconvolved(const MSExperiment& exp, Size index, double mass, int precursor_scan)
  {
    DeconvolvedSpectrum d(static_cast<int>(index) + 1);
    d.setOriginalSpectrum(exp[index]);
    if (exp[index].getMSLevel() > 1)
    {
      PeakGroup pg(1, 10, true);
      pg.push_back(FLASHHelperClasses::LogMzPeak(Peak1D(exp[index].getPrecursors()[0].getMZ(), 1e5), true));
      pg.setMonoisotopicMass(mass);
      pg.setScanNumber(precursor_scan);
      d.setPrecursorPeakGroup(pg);
    }
    return d;
  }

  std::vector<double> add(const std::vector<double>& a, const std::vector<double>& b, double factor = 1.0)
  {
    std::vector<double> r(a.size());
    for (Size i = 0; i < a.size(); ++i) r[i] = factor * (a[i] + b[i]);
    return r;
  }

  std::vector<double> corrected(std::vector<double> raw)
  {
    Matrix<double> m = TMT6.getIsotopeCorrectionMatrix();
    std::vector<double> x;
    NonNegativeLeastSquaresSolver::solve(m, raw, x);
    return x;
  }

  const std::vector<double> R1 = {1000.0, 2000.0, 3000.0, 4000.0, 5000.0, 6000.0};
  const std::vector<double> R2 = {600.0, 500.0, 400.0, 300.0, 200.0, 100.0};
  const std::vector<double> R7 = {100.0, 0.0, 300.0, 400.0, 500.0, 600.0}; // one channel without signal

  // scans (= index + 1): 1 MS1; 2, 3 MS2 (HCD) of the same precursor; 4 MS2 (CID) of the same precursor;
  // 5 MS2 of another precursor without reporter ions; 6 MS1; 7 MS2 with an empty channel
  MSExperiment experiment()
  {
    MSExperiment exp;
    exp.addSpectrum(ms1("scan=1", 10.0));
    exp.addSpectrum(ms2("scan=2", 11.0, 800.0, R1));
    exp.addSpectrum(ms2("scan=3", 12.0, 800.0, R2));
    exp.addSpectrum(ms2("scan=4", 13.0, 800.0, R1, Precursor::ActivationMethod::CID));
    exp.addSpectrum(ms2("scan=5", 14.0, 850.0, {}));
    exp.addSpectrum(ms1("scan=6", 20.0));
    exp.addSpectrum(ms2("scan=7", 21.0, 900.0, R7));
    return exp;
  }

  std::vector<DeconvolvedSpectrum> deconvolvedSpectra(const MSExperiment& exp)
  {
    return {deconvolved(exp, 0, 0.0, 0), deconvolved(exp, 1, 7990.0, 1), deconvolved(exp, 2, 7990.0, 1),
            deconvolved(exp, 3, 7990.0, 1), deconvolved(exp, 4, 8490.0, 1), deconvolved(exp, 6, 8990.0, 6)};
  }

  void testVector(const std::vector<double>& actual, const std::vector<double>& expected)
  {
    TEST_EQUAL(actual.size(), expected.size())
    for (Size i = 0; i < std::min(actual.size(), expected.size()); ++i)
    {
      TEST_REAL_SIMILAR(actual[i], expected[i])
    }
  }
}

START_TEST(TopDownIsobaricQuantification, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

TopDownIsobaricQuantification* ptr = nullptr;
TopDownIsobaricQuantification* null_ptr = nullptr;

START_SECTION(TopDownIsobaricQuantification())
{
  ptr = new TopDownIsobaricQuantification();
  TEST_NOT_EQUAL(ptr, null_ptr)
  TEST_EQUAL(ptr->getParameters().getValue("type"), "none")
}
END_SECTION

START_SECTION(~TopDownIsobaricQuantification())
{
  delete ptr;
}
END_SECTION

START_SECTION(void quantify(const MSExperiment& exp, std::vector<DeconvolvedSpectrum>& deconvolved_spectra, const std::vector<TopDownHelperClasses::MassFeature>& mass_features))
{
  const MSExperiment exp = experiment();
  const std::vector<TopDownHelperClasses::MassFeature> no_features;

  // type "none": nothing is quantified
  {
    TopDownIsobaricQuantification q;
    std::vector<DeconvolvedSpectrum> spectra = deconvolvedSpectra(exp);
    q.quantify(exp, spectra, no_features);
    for (const auto& d : spectra) TEST_EQUAL(d.getQuantities().empty(), true)
  }

  // without isotope correction: the reporter intensities of all HCD MS2 spectra of a survey scan with the same
  // precursor m/z are summed, and merged over the spectra of the same precursor mass
  {
    TopDownIsobaricQuantification q;
    Param p = q.getParameters();
    p.setValue("type", "tmt6plex");
    p.setValue("isotope_correction", "false");
    q.setParameters(p);
    std::vector<DeconvolvedSpectrum> spectra = deconvolvedSpectra(exp);
    q.quantify(exp, spectra, no_features);

    TEST_EQUAL(spectra[0].getQuantities().empty(), true) // MS1
    for (Size i : {1, 2, 3}) // scans 2, 3 and 4 (CID: not quantified itself, but of the same precursor)
    {
      const auto iq = spectra[i].getQuantities();
      TEST_EQUAL(iq.scan, spectra[i].getScanNumber())
      testVector(iq.quantities, add(R1, R2));
      testVector(iq.merged_quantities, add(R1, R2, 3.0));
    }
    TEST_EQUAL(spectra[4].getQuantities().empty(), true) // no reporter ions
    testVector(spectra[5].getQuantities().quantities, R7);
    testVector(spectra[5].getQuantities().merged_quantities, R7);
  }

  // only fully quantified spectra: scan 7 has an empty channel
  {
    TopDownIsobaricQuantification q;
    Param p = q.getParameters();
    p.setValue("type", "tmt6plex");
    p.setValue("isotope_correction", "false");
    p.setValue("only_fully_quantified", "true");
    q.setParameters(p);
    std::vector<DeconvolvedSpectrum> spectra = deconvolvedSpectra(exp);
    q.quantify(exp, spectra, no_features);
    testVector(spectra[1].getQuantities().quantities, add(R1, R2));
    TEST_EQUAL(spectra[5].getQuantities().empty(), true)
  }

  // with isotope correction (the default): each spectrum is corrected before the sum
  {
    TopDownIsobaricQuantification q;
    Param p = q.getParameters();
    p.setValue("type", "tmt6plex");
    q.setParameters(p);
    std::vector<DeconvolvedSpectrum> spectra = deconvolvedSpectra(exp);
    q.quantify(exp, spectra, no_features);
    TOLERANCE_RELATIVE(1.0001)
    testVector(spectra[1].getQuantities().quantities, add(corrected(R1), corrected(R2)));
    testVector(spectra[1].getQuantities().merged_quantities, add(corrected(R1), corrected(R2), 3.0));
    testVector(spectra[5].getQuantities().quantities, corrected(R7));
  }

  // an MS2 spectrum at the RT of the next MS1 spectrum is quantified (regression: the reporter intensities were
  // assigned to the scan with the same RT, which could be the MS1 spectrum)
  {
    MSExperiment same_rt;
    same_rt.addSpectrum(ms1("scan=1", 10.0));
    same_rt.addSpectrum(ms2("scan=2", 11.0, 800.0, R1));
    same_rt.addSpectrum(ms1("scan=3", 11.0));
    TopDownIsobaricQuantification q;
    Param p = q.getParameters();
    p.setValue("type", "tmt6plex");
    p.setValue("isotope_correction", "false");
    q.setParameters(p);
    std::vector<DeconvolvedSpectrum> spectra = {deconvolved(same_rt, 1, 7990.0, 1)};
    q.quantify(same_rt, spectra, no_features);
    testVector(spectra[0].getQuantities().quantities, R1);
  }

  // SPS-MS3: an MS2 spectrum whose first MS3 spectrum is not HCD is quantified from its next (HCD) MS3 spectrum
  // (regression: only the first MS3 spectrum was considered, and the MS2 spectrum was not quantified)
  {
    MSExperiment sps;
    sps.addSpectrum(ms1("scan=1", 10.0));
    sps.addSpectrum(ms2("scan=2", 11.0, 800.0, {}));
    sps.addSpectrum(ms3("scan=3", "scan=2", 11.5, R2, Precursor::ActivationMethod::CID));
    sps.addSpectrum(ms3("scan=4", "scan=2", 12.0, R1, Precursor::ActivationMethod::HCD));
    TopDownIsobaricQuantification q;
    Param p = q.getParameters();
    p.setValue("type", "tmt6plex");
    p.setValue("isotope_correction", "false");
    q.setParameters(p);
    std::vector<DeconvolvedSpectrum> spectra = {deconvolved(sps, 1, 7990.0, 1)};
    q.quantify(sps, spectra, no_features);
    testVector(spectra[0].getQuantities().quantities, R1);
  }
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
END_TEST
