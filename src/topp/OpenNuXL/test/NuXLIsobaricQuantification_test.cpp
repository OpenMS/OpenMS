// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>

///////////////////////////
#include "NuXLIsobaricQuantification.h"
///////////////////////////

#include <OpenMS/FORMAT/MzMLFile.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/METADATA/PeptideIdentification.h>

using namespace OpenMS;
using namespace std;

namespace
{
  // TMT 6-plex reporter ions
  const vector<double> TMT6_MZ{126.127726, 127.124761, 128.134436, 129.131471, 130.141145, 131.138180};

  MSSpectrum spectrum(UInt level, double rt, const string& native_id)
  {
    MSSpectrum s;
    s.setMSLevel(level);
    s.setRT(rt);
    s.setNativeID(native_id);
    return s;
  }

  // MS1 with the precursor at 500 and an interfering peak of the same intensity in the isolation window
  MSSpectrum ms1(double rt, const string& native_id)
  {
    MSSpectrum s = spectrum(1, rt, native_id);
    s.push_back(Peak1D(500.0, 1000.0));
    s.push_back(Peak1D(500.7, 1000.0));
    return s;
  }

  Precursor precursor(double mz)
  {
    Precursor p;
    p.setMZ(mz);
    p.setCharge(2);
    p.setIsolationWindowLowerOffset(1.0);
    p.setIsolationWindowUpperOffset(1.0);
    return p;
  }

  // reporter ions with intensities 100, 200, ..., 600 (times @p factor)
  void addReporters(MSSpectrum& s, double factor = 1.0)
  {
    for (Size c = 0; c < TMT6_MZ.size(); ++c)
    {
      s.push_back(Peak1D(TMT6_MZ[c], 100.0 * (c + 1) * factor));
    }
    s.sortByPosition();
  }

  // the noise sampled by the instrument (as a Thermo Orbitrap records it): constant @p noise and @p baseline from 100 to 200 Th
  void addNoise(MSSpectrum& s, double noise, double baseline, bool with_baseline = true)
  {
    s.setMetaValue("sampled noise m/z array", vector<double>{100.0, 200.0});
    s.setMetaValue("sampled noise intensity array", vector<double>{noise, noise});
    if (with_baseline) { s.setMetaValue("sampled noise baseline array", vector<double>{baseline, baseline}); }
  }

  PeptideHit hit(double score)
  {
    PeptideHit h;
    h.setScore(score);
    return h;
  }
}

START_TEST(NuXLIsobaricQuantification, "$Id$")

NuXLIsobaricQuantification::Settings no_correction;
no_correction.type = "tmt6plex";
no_correction.isotope_correction = false;

START_SECTION((static StringList types()))
{
  const StringList t = NuXLIsobaricQuantification::types();
  TEST_EQUAL(t.front(), "none")
  // the valid strings of OpenNuXL's 'isobaric:type' (which nuxl-gui reads from its source as a literal list): keep them in step
  const StringList opennuxl{"none", "tmt6plex", "tmt10plex", "tmt11plex", "tmt16plex", "tmt18plex", "tmt32plex", "tmt35plex", "itraq4plex", "itraq8plex"};
  TEST_EQUAL(t.size(), opennuxl.size())
  TEST_EQUAL(ListUtils::concatenate(t, ","), ListUtils::concatenate(opennuxl, ","))
}
END_SECTION

START_SECTION((static std::vector<std::string> channelNames(const std::string& type)))
{
  TEST_EQUAL(NuXLIsobaricQuantification::channelNames("none").size(), 0)
  const vector<string> tmt6 = NuXLIsobaricQuantification::channelNames("tmt6plex");
  TEST_EQUAL(tmt6.size(), 6)
  TEST_EQUAL(tmt6.front(), "126")
  TEST_EQUAL(tmt6.back(), "131")
  const vector<string> tmt10 = NuXLIsobaricQuantification::channelNames("tmt10plex");
  TEST_EQUAL(tmt10.size(), 10)
  TEST_EQUAL(tmt10[1], "127N")
  TEST_EXCEPTION(Exception::InvalidParameter, NuXLIsobaricQuantification::channelNames("tmt7plex"))
}
END_SECTION

START_SECTION((static void checkSettings(const Settings& settings)))
{
  NuXLIsobaricQuantification::Settings s;
  NuXLIsobaricQuantification::checkSettings(s); // "none"
  s.type = "tmt6plex";
  NuXLIsobaricQuantification::checkSettings(s); // the default matrix
  // the data sheet of a lot (TMT6plex 90066, lot XH351170)
  s.correction_matrix = {"0.0/0.0/8.3/0.3", "0.0/0.1/7.8/0.1", "0.0/1.3/5.7/0.1", "0.0/1.5/5.7/0.1", "0.0/3.1/3.6/0.0", "0.1/2.9/3.8/0.0"};
  NuXLIsobaricQuantification::checkSettings(s);
  s.isotope_correction = false;
  s.correction_matrix.pop_back(); // checked also when not used: five rows for six channels
  TEST_EXCEPTION(Exception::InvalidParameter, NuXLIsobaricQuantification::checkSettings(s))
  s.correction_matrix.push_back("0.1/2.9/3.8"); // three columns
  TEST_EXCEPTION(Exception::InvalidValue, NuXLIsobaricQuantification::checkSettings(s))
  s.correction_matrix.back() = "0.1/2.9/x/0.0";
  TEST_EXCEPTION(Exception::InvalidValue, NuXLIsobaricQuantification::checkSettings(s))
  // not a percentage either
  for (const std::string cell : {"nan", "NaN", "inf", "-inf", "100.1", "-0.1"})
  {
    s.correction_matrix.back() = "0.1/2.9/" + cell + "/0.0";
    TEST_EXCEPTION(Exception::InvalidValue, NuXLIsobaricQuantification::checkSettings(s))
  }
  s.type = "tmt7plex";
  TEST_EXCEPTION(Exception::InvalidParameter, NuXLIsobaricQuantification::checkSettings(s))
  // resolved reporter ions: TMT 6-plex only, with a reporter mass shift of at most 0.003 Th
  NuXLIsobaricQuantification::Settings resolved;
  resolved.type = "tmt6plex";
  resolved.reporter_resolution = "resolved";
  NuXLIsobaricQuantification::checkSettings(resolved);
  resolved.reporter_mass_shift = 0.003;
  NuXLIsobaricQuantification::checkSettings(resolved);
  resolved.reporter_mass_shift = 0.01; // takes the C/N partner (6.3 mTh) for an empty channel
  TEST_EXCEPTION(Exception::InvalidParameter, NuXLIsobaricQuantification::checkSettings(resolved))
  resolved.reporter_resolution = "nominal";
  NuXLIsobaricQuantification::checkSettings(resolved);
  resolved.reporter_resolution = "high";
  TEST_EXCEPTION(Exception::InvalidParameter, NuXLIsobaricQuantification::checkSettings(resolved))
  resolved.reporter_resolution = "resolved";
  resolved.reporter_mass_shift = 0.002;
  resolved.type = "tmt10plex";
  TEST_EXCEPTION(Exception::InvalidParameter, NuXLIsobaricQuantification::checkSettings(resolved))
  // TMT 10-plex: the same limit, now checked before the search too
  resolved.reporter_resolution = "nominal";
  resolved.reporter_mass_shift = 0.01;
  TEST_EXCEPTION(Exception::InvalidParameter, NuXLIsobaricQuantification::checkSettings(resolved))
}
END_SECTION

START_SECTION((static StringList metaValueNames(const std::string& type)))
{
  TEST_EQUAL(NuXLIsobaricQuantification::metaValueNames("none").size(), 0)
  const StringList names = NuXLIsobaricQuantification::metaValueNames("tmt6plex");
  TEST_EQUAL(names.size(), 14)
  TEST_EQUAL(names.front(), "isobaric_intensity_126")
  TEST_EQUAL(names[5], "isobaric_intensity_131")
  TEST_EQUAL(names[6], "isobaric_purity")
  TEST_EQUAL(names[7], "isobaric_quant_spectrum")
  TEST_EQUAL(names[8], "isobaric_sn_126") // after the columns that were there before the S/N
  TEST_EQUAL(names.back(), "isobaric_sn_131")
}
END_SECTION

START_SECTION((static Quantifications quantify(const MSExperiment& exp, const Settings& settings)))
{
  // MS2: MS1, MS2 (reporters), MS2 (no precursor), MS1
  MSExperiment exp;
  exp.addSpectrum(ms1(1.0, "scan=1"));
  MSSpectrum quantified = spectrum(2, 2.0, "scan=2");
  quantified.setPrecursors({precursor(500.0)});
  addReporters(quantified);
  exp.addSpectrum(quantified);
  MSSpectrum no_precursor = spectrum(2, 3.0, "scan=3");
  addReporters(no_precursor, 2.0);
  exp.addSpectrum(no_precursor);
  exp.addSpectrum(ms1(4.0, "scan=4"));

  NuXLIsobaricQuantification::Quantifications q = NuXLIsobaricQuantification::quantify(exp, no_correction);
  TEST_EQUAL(q.size(), 2)
  ABORT_IF(q.count("scan=2") == 0)
  const auto& q2 = q.at("scan=2");
  TEST_EQUAL(q2.intensities.size(), 6)
  for (Size c = 0; c < 6; ++c)
  {
    TEST_REAL_SIMILAR(q2.intensities[c], 100.0 * (c + 1))
  }
  TEST_REAL_SIMILAR(q2.purity, 0.5) // half of the isolation window's intensity is the precursor's
  TEST_EQUAL(q2.quant_spectrum, "")
  ABORT_IF(q.count("scan=3") == 0)
  TEST_REAL_SIMILAR(q.at("scan=3").intensities[5], 1200.0)
  TEST_EQUAL(q.at("scan=3").purity, -1.0) // no precursor: unknown
  TEST_EQUAL(q2.sn.size(), 0) // no noise sampled by the instrument: no S/N (not zero)

  // the S/N of the reporter ions, from the noise sampled by the instrument: (I - B) / N
  {
    MSExperiment noisy = exp;
    addNoise(noisy[1], 10.0, 50.0);
    const auto sn = NuXLIsobaricQuantification::quantify(noisy, no_correction);
    ABORT_IF(sn.count("scan=2") == 0)
    TEST_EQUAL(sn.at("scan=2").sn.size(), 6)
    for (Size c = 0; c < 6; ++c)
    {
      TEST_REAL_SIMILAR(sn.at("scan=2").sn[c], (100.0 * (c + 1) - 50.0) / 10.0)
    }
    TEST_REAL_SIMILAR(sn.at("scan=2").intensities[0], 100.0) // the intensities as without noise
    TEST_EQUAL(sn.at("scan=3").sn.size(), 0)                  // scan=3 has no noise

    // without baseline subtraction: I / N
    NuXLIsobaricQuantification::Settings no_baseline = no_correction;
    no_baseline.sn_subtract_baseline = false;
    const auto sn_nb = NuXLIsobaricQuantification::quantify(noisy, no_baseline);
    TEST_REAL_SIMILAR(sn_nb.at("scan=2").sn[0], 10.0)
    TEST_REAL_SIMILAR(sn_nb.at("scan=2").sn[5], 60.0)

    // no baseline array: no S/N if the baseline is to be subtracted, I / N if not
    MSExperiment no_baseline_array = exp;
    addNoise(no_baseline_array[1], 10.0, 0.0, false);
    TEST_EQUAL(NuXLIsobaricQuantification::quantify(no_baseline_array, no_correction).at("scan=2").sn.size(), 0)
    TEST_REAL_SIMILAR(NuXLIsobaricQuantification::quantify(no_baseline_array, no_baseline).at("scan=2").sn[5], 60.0)

    // a reporter ion outside the sampled noise (no extrapolation), or zero noise: no S/N
    MSExperiment outside = exp;
    outside[1].setMetaValue("sampled noise m/z array", vector<double>{127.0, 200.0});
    outside[1].setMetaValue("sampled noise intensity array", vector<double>{10.0, 10.0});
    TEST_EQUAL(NuXLIsobaricQuantification::quantify(outside, no_baseline).at("scan=2").sn.size(), 0)
    MSExperiment zero = exp;
    addNoise(zero[1], 0.0, 0.0);
    TEST_EQUAL(NuXLIsobaricQuantification::quantify(zero, no_correction).at("scan=2").sn.size(), 0)

    // with isotope correction, the S/N is corrected too (and stays positive here)
    NuXLIsobaricQuantification::Settings with_correction = no_correction;
    with_correction.isotope_correction = true;
    const auto sn_corrected = NuXLIsobaricQuantification::quantify(noisy, with_correction).at("scan=2").sn;
    TEST_EQUAL(sn_corrected.size(), 6)
    for (double v : sn_corrected) { TEST_EQUAL(v > 0.0, true) }
  }

  // isotope correction (the default): the intensities change, but stay positive
  NuXLIsobaricQuantification::Settings correction = no_correction;
  correction.isotope_correction = true;
  const auto corrected = NuXLIsobaricQuantification::quantify(exp, correction).at("scan=2").intensities;
  TEST_EQUAL(corrected.size(), 6)
  TEST_EQUAL(corrected != q2.intensities, true)
  for (double i : corrected) { TEST_EQUAL(i > 0.0, true) }

  // a matrix of the lot: without impurities, nothing changes
  NuXLIsobaricQuantification::Settings pure = correction;
  pure.correction_matrix = StringList(6, "0.0/0.0/0.0/0.0");
  const auto unchanged = NuXLIsobaricQuantification::quantify(exp, pure).at("scan=2").intensities;
  for (Size c = 0; c < 6; ++c) { TEST_REAL_SIMILAR(unchanged[c], 100.0 * (c + 1)) }
  // 10 % of 126 at +1 Th (127), nothing else, relative to the main peak as on the data sheet: 126 measured 100 is the
  // main peak of a label of 110, whose other 10 are in 127 (measured 200)
  pure.correction_matrix[0] = "0.0/0.0/10.0/0.0";
  const auto one = NuXLIsobaricQuantification::quantify(exp, pure).at("scan=2").intensities;
  TEST_REAL_SIMILAR(one[0], 110.0)
  TEST_REAL_SIMILAR(one[1], 190.0)
  for (Size c = 2; c < 6; ++c) { TEST_REAL_SIMILAR(one[c], 100.0 * (c + 1)) }
  // the matrix is used only with isotope correction
  NuXLIsobaricQuantification::Settings unused = no_correction;
  unused.correction_matrix = pure.correction_matrix;
  TEST_REAL_SIMILAR(NuXLIsobaricQuantification::quantify(exp, unused).at("scan=2").intensities[1], 200.0)
  // a malformed matrix
  pure.correction_matrix.pop_back();
  TEST_EXCEPTION(Exception::InvalidParameter, NuXLIsobaricQuantification::quantify(exp, pure))

  // TMT 6-plex reporter ions resolved from their 13C partners, labels of 200, 100, 200, 100, 200 and 100 of the lot
  // XH351170: each label loses all its impurities, but only those of two 13C (-2, +2) land on a measured channel. The
  // data sheet gives them relative to the main peak (100 %), e.g. 126 (impurities 8.6 %): 100 of 108.6 ions in 126,
  // 8.3 at 127C, 0.3 at 128C; 128C (7.1 %): 100 of 107.1 of 200, and 0.3 of 108.6 of 126 (and 0.0 of 130C)
  const StringList lot{"0.0/0.0/8.3/0.3", "0.0/0.1/7.8/0.1", "0.0/1.3/5.7/0.1", "0.0/1.5/5.7/0.1", "0.0/3.1/3.6/0.0", "0.1/2.9/3.8/0.0"};
  const vector<double> labels{200.0, 100.0, 200.0, 100.0, 200.0, 100.0};
  const vector<double> measured{200.0 * 100.0 / 108.6,
                                100.0 * 100.0 / 108.0,
                                200.0 * 100.0 / 107.1 + 200.0 * 0.3 / 108.6,
                                100.0 * 100.0 / 107.3 + 100.0 * 0.1 / 108.0 + 100.0 * 0.1 / 106.8,
                                200.0 * 100.0 / 106.7 + 200.0 * 0.1 / 107.1,
                                100.0 * 100.0 / 106.8 + 100.0 * 0.1 / 107.3};
  MSExperiment resolved_exp;
  resolved_exp.addSpectrum(ms1(1.0, "scan=1"));
  MSSpectrum resolved_ms2 = spectrum(2, 2.0, "scan=2");
  resolved_ms2.setPrecursors({precursor(500.0)});
  for (Size c = 0; c < TMT6_MZ.size(); ++c) { resolved_ms2.push_back(Peak1D(TMT6_MZ[c], measured[c])); }
  resolved_exp.addSpectrum(resolved_ms2);
  NuXLIsobaricQuantification::Settings resolved = correction;
  resolved.correction_matrix = lot;
  resolved.reporter_resolution = "resolved";
  const auto recovered = NuXLIsobaricQuantification::quantify(resolved_exp, resolved).at("scan=2").intensities;
  for (Size c = 0; c < 6; ++c) { TEST_REAL_SIMILAR(recovered[c], labels[c]) }
  // the -1/+1 impurities set to zero instead: they no longer reduce the label's own channel either (126: 184.2 is
  // taken as 100 of 100.3 ions of the label), all channels come out 6.3 to 7.6 % low
  NuXLIsobaricQuantification::Settings zeroed = correction;
  zeroed.correction_matrix = {"0.0/0.0/0.0/0.3", "0.0/0.0/0.0/0.1", "0.0/0.0/0.0/0.1", "0.0/0.0/0.0/0.1", "0.0/0.0/0.0/0.0", "0.1/0.0/0.0/0.0"};
  const auto low = NuXLIsobaricQuantification::quantify(resolved_exp, zeroed).at("scan=2").intensities;
  for (Size c = 0; c < 6; ++c) { TEST_TRUE(low[c] < 0.94 * labels[c]) }
  // the lot's matrix without resolved reporter ions takes the -1/+1 impurities from the next channels, which never
  // got them: 126 (whose +1 impurity is 8.3 %) comes out higher than the labels' 2:1 against 127
  resolved.reporter_resolution = "nominal";
  const auto nominal = NuXLIsobaricQuantification::quantify(resolved_exp, resolved).at("scan=2").intensities;
  TEST_TRUE(nominal[0] / nominal[1] > 2.2)

  // SPS-MS3: MS1, MS2, MS3 (reporters), MS2 without MS3
  MSExperiment sps;
  sps.addSpectrum(ms1(1.0, "scan=1"));
  MSSpectrum ms2 = spectrum(2, 2.0, "scan=2");
  ms2.setPrecursors({precursor(500.0)});
  sps.addSpectrum(ms2);
  MSSpectrum ms3 = spectrum(3, 2.1, "scan=3");
  Precursor sps_precursor = precursor(700.0);
  sps_precursor.setMetaValue("spectrum_ref", "scan=2");
  ms3.setPrecursors({sps_precursor});
  addReporters(ms3);
  sps.addSpectrum(ms3);
  MSSpectrum lonely = spectrum(2, 3.0, "scan=4");
  lonely.setPrecursors({precursor(500.0)});
  sps.addSpectrum(lonely);

  q = NuXLIsobaricQuantification::quantify(sps, no_correction);
  TEST_EQUAL(q.size(), 1) // scan=4 has no MS3 spectrum
  ABORT_IF(q.count("scan=2") == 0)
  TEST_EQUAL(q.at("scan=2").quant_spectrum, "scan=3")
  TEST_REAL_SIMILAR(q.at("scan=2").intensities[0], 100.0)
  TEST_REAL_SIMILAR(q.at("scan=2").purity, 0.5) // the MS2 spectrum's (MS1) purity, not that of the MS3 spectrum

  NuXLIsobaricQuantification::Settings none;
  TEST_EXCEPTION(Exception::InvalidParameter, NuXLIsobaricQuantification::quantify(exp, none))
  // TMT 10-plex channels are too close for a large tolerance
  NuXLIsobaricQuantification::Settings wide;
  wide.type = "tmt10plex";
  wide.reporter_mass_shift = 0.01;
  TEST_EXCEPTION(Exception::InvalidParameter, NuXLIsobaricQuantification::quantify(exp, wide))
}
END_SECTION

START_SECTION((static bool useOriginalPeaks(MSExperiment& searched, MSExperiment&& original)))
{
  // an original run (not sorted by RT), and as 'pcrecalibration' writes it: a corrected precursor, the MS2 peaks
  // shifted by the global fragment error (+10 ppm), sorted by RT; with native IDs renewed to 'spectrum=<index>' if
  // one of the original IDs has no '='
  auto original_run = [](const std::vector<std::string>& ids)
  {
    MSExperiment exp;
    exp.addSpectrum(ms1(1.0, ids[0]));
    for (Size k : {1, 2})
    {
      MSSpectrum s = spectrum(2, k == 1 ? 3.0 : 2.0, ids[k]); // the second MS2 spectrum is the earlier one
      s.getPrecursors().push_back(precursor(500.0));
      addReporters(s, static_cast<double>(k));
      s.getFloatDataArrays().resize(1);
      s.getFloatDataArrays()[0].setName("ion mobility");
      s.getFloatDataArrays()[0].assign(s.size(), 0.8f);
      exp.addSpectrum(s);
    }
    return exp;
  };
  auto recalibrated = [&](const std::vector<std::string>& ids, bool renew)
  {
    MSExperiment exp = original_run(ids);
    for (Size j = 0; renew && j < exp.size(); ++j) { exp[j].setNativeID("spectrum=" + std::to_string(j)); }
    for (Size j = 1; j < exp.size(); ++j)
    {
      exp[j].getPrecursors()[0].setMZ(500.005);
      for (Peak1D& p : exp[j]) { p.setMZ(p.getMZ() * (1.0 + 10e-6)); }
    }
    exp.sortSpectra(false);
    return exp;
  };
  // with a reporter window narrower than the shift, only the original peaks are found
  NuXLIsobaricQuantification::Settings narrow = no_correction;
  narrow.reporter_mass_shift = 0.0005;

  // renewed native IDs: paired by the index in them
  {
    const std::vector<std::string> ids{"1", "2", "3"};
    MSExperiment searched = recalibrated(ids, true);
    TEST_EQUAL(searched[1].getNativeID(), "spectrum=2") // sorted by RT
    TEST_TRUE(NuXLIsobaricQuantification::useOriginalPeaks(searched, original_run(ids)))
    TEST_EQUAL(searched[1].getNativeID(), "spectrum=2")              // that of the PSMs
    TEST_REAL_SIMILAR(searched[1].getPrecursors()[0].getMZ(), 500.005) // corrected
    TEST_REAL_SIMILAR(searched[1][0].getMZ(), TMT6_MZ[0])              // the original peaks
    TEST_EQUAL(searched[1].getFloatDataArrays().size(), 1)             // with their data arrays
    TEST_EQUAL(searched[1].getFloatDataArrays()[0].size(), searched[1].size())
    TEST_EQUAL(searched[0].getNativeID(), "spectrum=0")              // MS1 spectra are not touched
    const auto quant = NuXLIsobaricQuantification::quantify(searched, narrow);
    TEST_EQUAL(quant.size(), 2)
    TEST_REAL_SIMILAR(quant.at("spectrum=1").intensities[5], 600.0)  // each spectrum its own reporter ions
    TEST_REAL_SIMILAR(quant.at("spectrum=2").intensities[5], 1200.0)
  }

  // native IDs kept: paired by them
  {
    const std::vector<std::string> ids{"scan=1", "scan=2", "scan=3"};
    MSExperiment searched = recalibrated(ids, false);
    MSExperiment original = original_run(ids);
    addNoise(original[2], 10.0, 0.0); // the recalibrated spectra have no noise (written from a read without it)
    TEST_TRUE(NuXLIsobaricQuantification::useOriginalPeaks(searched, std::move(original)))
    TEST_TRUE(searched[1].metaValueExists("sampled noise intensity array")) // the original's meta values, the noise included
    TEST_FALSE(searched[2].metaValueExists("sampled noise intensity array"))
    const auto quant = NuXLIsobaricQuantification::quantify(searched, narrow);
    TEST_REAL_SIMILAR(quant.at("scan=2").intensities[5], 600.0)
    TEST_REAL_SIMILAR(quant.at("scan=3").intensities[5], 1200.0)
    TEST_EQUAL(quant.at("scan=3").sn.size(), 6) // the S/N from the original's noise
    TEST_EQUAL(quant.at("scan=2").sn.size(), 0)
  }

  // SPS-MS3 written and read back as mzML: the writer renews the native IDs (one has no '=') but not the MS3
  // spectrum's reference to its MS2 spectrum, which is translated
  {
    MSExperiment original;
    original.addSpectrum(ms1(1.0, "1"));
    MSSpectrum ms2 = spectrum(2, 2.0, "2");
    ms2.getPrecursors().push_back(precursor(500.0));
    original.addSpectrum(ms2);
    MSSpectrum ms3 = spectrum(3, 2.1, "3");
    Precursor sps_precursor;
    sps_precursor.setMZ(300.0);
    sps_precursor.setMetaValue("spectrum_ref", "2");
    ms3.setPrecursors({sps_precursor});
    addReporters(ms3);
    original.addSpectrum(ms3);
    std::string file;
    NEW_TMP_FILE(file)
    MzMLFile().store(file, original);
    MSExperiment searched;
    MzMLFile().load(file, searched);
    TEST_EQUAL(searched[1].getNativeID(), "spectrum=1")
    TEST_EQUAL(searched[2].getPrecursors()[0].getMetaValue("spectrum_ref").toString(), "2") // not renewed
    TEST_TRUE(NuXLIsobaricQuantification::useOriginalPeaks(searched, std::move(original)))
    TEST_EQUAL(searched[2].getPrecursors()[0].getMetaValue("spectrum_ref").toString(), "spectrum=1")
    const auto quant = NuXLIsobaricQuantification::quantify(searched, no_correction);
    TEST_EQUAL(quant.count("spectrum=1"), 1)
    TEST_EQUAL(quant.at("spectrum=1").quant_spectrum, "spectrum=2")
    TEST_REAL_SIMILAR(quant.at("spectrum=1").intensities[5], 600.0)
  }

  // spectra without their original: left as they are
  {
    const std::vector<std::string> ids{"1", "2", "3"};
    MSExperiment searched = recalibrated(ids, true);
    const MSExperiment searched_copy = searched;
    MSExperiment fewer = original_run(ids);
    fewer.getSpectra().pop_back();
    MSExperiment other_levels = original_run(ids);
    other_levels[1].setMSLevel(3);
    MSExperiment other_rt = original_run(ids);
    other_rt[2].setRT(2.5);
    TEST_FALSE(NuXLIsobaricQuantification::useOriginalPeaks(searched, std::move(fewer)))
    TEST_FALSE(NuXLIsobaricQuantification::useOriginalPeaks(searched, std::move(other_levels)))
    TEST_FALSE(NuXLIsobaricQuantification::useOriginalPeaks(searched, std::move(other_rt)))
    TEST_TRUE(searched == searched_copy)
  }

  // no unique pairing: rejected before any peaks are moved
  {
    // two searched spectra naming the same original (renewed IDs, and kept ones)
    for (bool renew : {true, false})
    {
      // the writer renews the IDs only if one has no '='
      const std::vector<std::string> ids = renew ? std::vector<std::string>{"1", "2", "3"}
                                                 : std::vector<std::string>{"scan=1", "scan=2", "scan=3"};
      MSExperiment searched = recalibrated(ids, renew);
      searched[2] = searched[1]; // the same native ID, MS level and retention time
      const MSExperiment searched_copy = searched;
      TEST_FALSE(NuXLIsobaricQuantification::useOriginalPeaks(searched, original_run(ids)))
      TEST_TRUE(searched == searched_copy)
    }
    // two original spectra with the same native ID, MS level and retention time, as in the searched spectra
    const std::vector<std::string> ids{"scan=1", "scan=2", "scan=2"};
    MSExperiment original = original_run(ids);
    original[2].setRT(3.0);
    MSExperiment searched = recalibrated(ids, false);
    searched[1].setRT(3.0);
    const MSExperiment searched_copy = searched;
    TEST_FALSE(NuXLIsobaricQuantification::useOriginalPeaks(searched, std::move(original)))
    TEST_TRUE(searched == searched_copy)
    // an index in a renewed native ID beyond the experiment, too large for a number
    for (const std::string& id : {"spectrum=3", "spectrum=999999999999999999999999", "spectrum=+1", "spectrum="})
    {
      const std::vector<std::string> renewed_ids{"1", "2", "3"};
      MSExperiment renewed = recalibrated(renewed_ids, true);
      renewed[2].setNativeID(id);
      TEST_FALSE(NuXLIsobaricQuantification::useOriginalPeaks(renewed, original_run(renewed_ids)))
    }
  }
}
END_SECTION

START_SECTION((static Size annotate(PeptideIdentificationList& peptide_ids, const Quantifications& quantifications, const std::vector<std::string>& channel_names)))
{
  const vector<string> channels = NuXLIsobaricQuantification::channelNames("tmt6plex");
  NuXLIsobaricQuantification::Quantifications q;
  q["scan=2"] = {{1.0, 2.0, 3.0, 4.0, 5.0, 6.0}, 0.75, "", {}};
  q["scan=5"] = {{0.0, 0.0, 0.0, 0.0, 0.0, 0.0}, -1.0, "scan=6", {}};

  PeptideIdentificationList ids(4);
  ids[0].setMetaValue("spectrum_reference", "scan=2");
  ids[0].setHits({hit(2.0), hit(1.0)});
  ids[1].setMetaValue("spectrum_reference", "scan=3"); // not quantified
  ids[1].setHits({hit(2.0)});
  ids[2].setHits({hit(2.0)}); // no spectrum reference
  ids[3].setMetaValue("spectrum_reference", "scan=5");
  ids[3].setHits({hit(2.0)});

  TEST_EQUAL(NuXLIsobaricQuantification::annotate(ids, q, channels), 2)
  for (const PeptideHit& h : ids[0].getHits())
  {
    TEST_REAL_SIMILAR(h.getMetaValue("isobaric_intensity_126"), 1.0)
    TEST_REAL_SIMILAR(h.getMetaValue("isobaric_intensity_131"), 6.0)
    TEST_REAL_SIMILAR(h.getMetaValue("isobaric_purity"), 0.75)
    TEST_EQUAL(h.metaValueExists("isobaric_quant_spectrum"), false)
  }
  TEST_EQUAL(ids[1].getHits()[0].metaValueExists("isobaric_intensity_126"), false)
  TEST_EQUAL(ids[2].getHits()[0].metaValueExists("isobaric_intensity_126"), false)
  const PeptideHit& h3 = ids[3].getHits()[0];
  TEST_REAL_SIMILAR(h3.getMetaValue("isobaric_intensity_126"), 0.0)
  TEST_EQUAL(h3.metaValueExists("isobaric_purity"), false) // unknown
  TEST_EQUAL(h3.getMetaValue("isobaric_quant_spectrum"), "scan=6")

  for (const PeptideHit& h : ids[0].getHits()) { TEST_EQUAL(h.metaValueExists("isobaric_sn_126"), false) } // no noise data

  // the S/N, if the spectrum has it
  {
    NuXLIsobaricQuantification::Quantifications with_sn = q;
    with_sn["scan=2"].sn = {10.0, 20.0, 30.0, 40.0, 50.0, 0.0};
    PeptideIdentificationList sn_ids(1);
    sn_ids[0].setMetaValue("spectrum_reference", "scan=2");
    sn_ids[0].setHits({hit(2.0), hit(1.0)});
    TEST_EQUAL(NuXLIsobaricQuantification::annotate(sn_ids, with_sn, channels), 1)
    for (const PeptideHit& h : sn_ids[0].getHits())
    {
      TEST_REAL_SIMILAR(h.getMetaValue("isobaric_sn_126"), 10.0)
      TEST_REAL_SIMILAR(h.getMetaValue("isobaric_sn_131"), 0.0)
      TEST_REAL_SIMILAR(h.getMetaValue("isobaric_intensity_131"), 6.0)
    }
    // annotated again without S/N: the earlier S/N is removed
    TEST_EQUAL(NuXLIsobaricQuantification::annotate(sn_ids, q, channels), 1)
    for (const PeptideHit& h : sn_ids[0].getHits()) { TEST_EQUAL(h.metaValueExists("isobaric_sn_126"), false) }
    // S/N of another number of channels
    with_sn["scan=2"].sn.pop_back();
    TEST_EXCEPTION(Exception::InvalidParameter, NuXLIsobaricQuantification::annotate(sn_ids, with_sn, channels))
  }

  // annotating again changes nothing
  TEST_EQUAL(NuXLIsobaricQuantification::annotate(ids, q, channels), 2)
  TEST_REAL_SIMILAR(ids[0].getHits()[1].getMetaValue("isobaric_intensity_129"), 4.0)

  // the channels of another method
  TEST_EXCEPTION(Exception::InvalidParameter, NuXLIsobaricQuantification::annotate(ids, q, NuXLIsobaricQuantification::channelNames("tmt10plex")))
}
END_SECTION

END_TEST
