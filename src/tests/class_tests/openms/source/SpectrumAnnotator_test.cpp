// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
// 
// --------------------------------------------------------------------------
// $Maintainer: Mathias Walzer $
// $Authors: Mathias Walzer, Samuel Wein $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>

///////////////////////////
#include <OpenMS/CHEMISTRY/SpectrumAnnotator.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <algorithm>
#include <cmath>
///////////////////////////

using namespace OpenMS;
using namespace std;

START_TEST(SpectrumAnnotator, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

SpectrumAnnotator* ptr = nullptr;
SpectrumAnnotator* null_ptr = nullptr;
START_SECTION((static Size computeLongestIonSeries(const std::vector<bool>& matched_positions, Size max_missing)))
{
  TEST_EQUAL(SpectrumAnnotator::computeLongestIonSeries({}), 0)
  TEST_EQUAL(SpectrumAnnotator::computeLongestIonSeries({false, false}), 0)
  TEST_EQUAL(SpectrumAnnotator::computeLongestIonSeries({false, true, true, false, true}), 2)
  TEST_EQUAL(SpectrumAnnotator::computeLongestIonSeries({true, false, true, false, true}), 1)
  TEST_EQUAL(SpectrumAnnotator::computeLongestIonSeries({true, false, true, false, true}, 1), 3)
  TEST_EQUAL(SpectrumAnnotator::computeLongestIonSeries({true, false, false, true, true}, 1), 2)
  TEST_EQUAL(SpectrumAnnotator::computeLongestIonSeries({true, false, false, true, true}, 2), 3)
  TEST_EQUAL(SpectrumAnnotator::computeLongestIonSeries({false, false, true, false, false}, 2), 1)
  // Alternative peak/charge matches at one ordinal still count only once.
  const std::vector<Size> duplicated {1, 1, 3, 3, 4, 8};
  TEST_EQUAL(SpectrumAnnotator::computeLongestIonSeries(duplicated.begin(), duplicated.end(), 1, [](Size ordinal) { return ordinal; }), 3)
  // Exhaustively compare the shared counter with an independent ordinal-path oracle.
  for (unsigned mask = 0; mask < 256; ++mask)
  {
    std::vector<bool> present(8, false);
    std::vector<Size> positions;
    for (Size i = 0; i < present.size(); ++i)
    {
      present[i] = (mask & (1u << i)) != 0;
      if (present[i]) { positions.push_back(i); }
    }
    for (Size gap = 0; gap <= 2; ++gap)
    {
      Size expected = 0;
      for (Size first = 0; first < positions.size(); ++first)
      {
        for (Size past = first + 1; past <= positions.size(); ++past)
        {
          bool connected = true;
          for (Size i = first + 1; i < past; ++i)
          {
            connected = connected && positions[i] - positions[i - 1] <= gap + 1;
          }
          if (connected) { expected = std::max(expected, past - first); }
        }
      }
      TEST_EQUAL(SpectrumAnnotator::computeLongestIonSeries(present, gap), expected)
      TEST_EQUAL(SpectrumAnnotator::computeLongestIonSeries(positions.begin(), positions.end(), gap, [](Size ordinal) { return ordinal; }), expected)
    }
  }
}
END_SECTION

START_SECTION(SpectrumAnnotator())
{
	ptr = new SpectrumAnnotator();
	TEST_NOT_EQUAL(ptr, null_ptr)
}
END_SECTION

START_SECTION(~SpectrumAnnotator())
{
	delete ptr;
}
END_SECTION

TheoreticalSpectrumGenerator tg = TheoreticalSpectrumGenerator();
Param tgp(tg.getDefaults());
tgp.setValue("add_metainfo", "true");
tgp.setValue("add_y_ions", "true");
tgp.setValue("add_b_ions", "true");
tg.setParameters(tgp);
SpectrumAlignment sa;
Param sap = sa.getDefaults();
sap.setValue("tolerance", 0.1, "...");
sa.setParameters(sap);
SpectrumAnnotator annot;
AASequence peptide = AASequence::fromString("IFSQVGK");
PeptideHit hit;
hit.setSequence(peptide);
hit.setCharge(2);
PeakSpectrum spec;
spec.setMSLevel(2);
Peak1D p;
double peaklist[] = {147.113, 204.135, 303.203, 431.262, 518.294, 665.362, 261.16, 348.192, 476.251, 575.319, 632.341};
size_t pls = 11; // peaklist size

for (Size i = 0; i != pls; ++i)
{
  p.setIntensity(1.1f);
  p.setMZ(peaklist[i]);
  spec.push_back(p);
}
PeptideIdentification pi;
pi.setHits(std::vector<PeptideHit>(1,hit));

START_SECTION((void SpectrumAnnotator::annotateMatches(PeakSpectrum& spec, const PeptideHit& ph, const TheoreticalSpectrumGenerator& tg, const SpectrumAlignment& sa) const))

  annot.annotateMatches(spec, hit, tg, sa);
  string annotlist[] = {"y1+", "y2+", "b2+", "y3+", "b3+", "y4+", "b4+", "y5+", "b5+", "b6+", "y6+"};

  PeakSpectrum::StringDataArray types = spec.getStringDataArrays().front();

  ABORT_IF(spec.size() != types.size() || types.size() != pls)
  for (size_t i = 0; i < spec.size(); ++i)
  {
    TEST_STRING_EQUAL(types[i], annotlist[i])
  }
  TEST_REAL_SIMILAR(spec.getMetaValue("fragment_mass_tolerance"),0.1)
END_SECTION

START_SECTION((void SpectrumAnnotator::addIonMatchStatistics(PeptideIdentification& pi, const MSSpectrum& spec, const TheoreticalSpectrumGenerator& tg, const SpectrumAlignment& sa) const))

  annot.addIonMatchStatistics(pi,spec,tg,sa);
  for (size_t i = 0; i < pi.getHits().size(); ++i)
  {
    TEST_EQUAL(pi.getHits()[i].getMetaValue("peak_number"),11)
    TEST_REAL_SIMILAR(static_cast<double>(pi.getHits()[i].getMetaValue("sum_intensity")), 12.1)
    TEST_EQUAL(pi.getHits()[i].getMetaValue("matched_ion_number"),11)
    TEST_REAL_SIMILAR(static_cast<double>(pi.getHits()[i].getMetaValue("matched_intensity")), 12.1)
    TEST_STRING_EQUAL(pi.getHits()[i].getMetaValue("matched_ions"),"y1+,y2+,b2+,y3+,b3+,y4+,b4+,y5+,b5+,b6+,y6+")
    TEST_STRING_EQUAL(pi.getHits()[i].getMetaValue("max_series_type"),"y")
    TEST_EQUAL(pi.getHits()[i].getMetaValue("max_series_size"),6)
    TEST_REAL_SIMILAR(pi.getHits()[i].getMetaValue("sn_by_matched_intensity"),0)
    TEST_REAL_SIMILAR(pi.getHits()[i].getMetaValue("sn_by_median_intensity"),0)
    TEST_EQUAL(pi.getHits()[i].getMetaValue("precursor_in_ms2"), false)
    TEST_REAL_SIMILAR(pi.getHits()[i].getMetaValue("topN_meanfragmenterror"),0.00051117)
    TEST_REAL_SIMILAR(pi.getHits()[i].getMetaValue("topN_MSEfragmenterror"),0)
    TEST_REAL_SIMILAR(pi.getHits()[i].getMetaValue("topN_stddevfragmenterror"),0.0002534)
    TEST_REAL_SIMILAR(pi.getHits()[i].getMetaValue("median_fragment_error"),0.0003167)
    TEST_REAL_SIMILAR(pi.getHits()[i].getMetaValue("IQR_fragment_error"),0.000486)
    TEST_REAL_SIMILAR(pi.getHits()[i].getMetaValue("NTermIonCurrentRatio"),0.454545)
    TEST_REAL_SIMILAR(pi.getHits()[i].getMetaValue("CTermIonCurrentRatio"),0.545454)
  }
END_SECTION

START_SECTION([EXTRA] addIonMatchStatistics: fragment error statistics for small and even numbers of matches)
{
  TOLERANCE_ABSOLUTE(1e-12)
  for (Size n : {Size(2), Size(3), Size(4), Size(10)})
  {
    PeakSpectrum s;
    s.setMSLevel(2);
    for (Size i = 0; i < n; ++i)
    {
      s.push_back(Peak1D(peaklist[i], float(1 + i))); // distinct intensities -> well-defined topN
    }
    PeptideIdentification pid;
    pid.setHits(std::vector<PeptideHit>(1, hit));
    annot.addIonMatchStatistics(pid, s, tg, sa);
    // no precursors -> s stays sorted by ascending intensity
    const auto& names = s.getStringDataArrays()[0];  // IonNames
    const auto& errors = s.getFloatDataArrays()[0];  // IonMatchError
    std::vector<double> fe, topn;
    for (Size i = s.size(); i-- > 0;)
    {
      if (names[i].empty()) continue;
      fe.push_back(errors[i]);
      if (topn.size() < 7) topn.push_back(errors[i]);
    }
    TEST_EQUAL(fe.size(), n)
    ABORT_IF(fe.empty())
    topn.resize(7, 0.0); // topNmatch_fragmenterrors defaults to 7, missing entries count as 0
    std::sort(fe.begin(), fe.end());
    const Size m = fe.size();
    double sum = 0, sq = 0;
    for (double e : topn) { sum += e; sq += e * e; }
    const PeptideHit& h = pid.getHits()[0];
    TEST_REAL_SIMILAR(h.getMetaValue("median_fragment_error"), m % 2 ? fe[m / 2] : (fe[m / 2 - 1] + fe[m / 2]) / 2.0)
    TEST_REAL_SIMILAR(h.getMetaValue("IQR_fragment_error"), fe[m / 4 + m / 2] - fe[m / 4])
    TEST_REAL_SIMILAR(h.getMetaValue("topN_meanfragmenterror"), sum / 7)
    TEST_REAL_SIMILAR(h.getMetaValue("topN_MSEfragmenterror"), sq / 7)
  }
  TOLERANCE_ABSOLUTE(1e-5)
}
END_SECTION

START_SECTION((void SpectrumAnnotator::addPeakAnnotationsToPeptideHit(PeptideHit& ph, const PeakSpectrum& spec, const TheoreticalSpectrumGenerator& tg, const SpectrumAlignment& sa, bool include_unmatched_peaks) const))
  // Create a fresh PeptideHit for testing
  PeptideHit test_hit;
  test_hit.setSequence(peptide);
  test_hit.setCharge(2);

  // Create a fresh spectrum (copy of the test data)
  PeakSpectrum test_spec;
  test_spec.setMSLevel(2);
  Peak1D test_p;
  for (Size i = 0; i != pls; ++i)
  {
    test_p.setIntensity(1.1f);
    test_p.setMZ(peaklist[i]);
    test_spec.push_back(test_p);
  }

  // Test with include_unmatched_peaks = false (default behavior)
  annot.addPeakAnnotationsToPeptideHit(test_hit, test_spec, tg, sa, false);

  // Verify the PeakAnnotations were set correctly
  const std::vector<PeptideHit::PeakAnnotation>& pas = test_hit.getPeakAnnotations();
  
  // We expect 11 annotations (same as the number of matched peaks)
  TEST_EQUAL(pas.size(), 11)
  
  // Verify the annotations contain the expected ion names
  StringList expected_ions = ListUtils::create<std::string>("y1+,y2+,b2+,y3+,b3+,y4+,b4+,y5+,b5+,b6+,y6+");
  StringList found_ions;
  for (const auto& pa : pas)
  {
    found_ions.push_back(pa.annotation);
    // Verify that mz and intensity are set
    TEST_NOT_EQUAL(pa.mz, -1.0)
    TEST_REAL_SIMILAR(pa.intensity, 1.1f)
  }
  
  // Sort both lists for comparison (since order may vary based on spectrum alignment)
  std::sort(expected_ions.begin(), expected_ions.end());
  std::sort(found_ions.begin(), found_ions.end());
  TEST_EQUAL(found_ions.size(), expected_ions.size())
  for (size_t i = 0; i < found_ions.size(); ++i)
  {
    TEST_STRING_EQUAL(found_ions[i], expected_ions[i])
  }

  // Test with include_unmatched_peaks = true
  // Add some unmatched peaks to the spectrum
  PeakSpectrum test_spec_with_unmatched{
    // Add some peaks that will NOT match
    {100.0, 0.5f}, // This m/z won't match any theoretical ion
    {1000.0, 0.5f} // This m/z also won't match
  };
  test_spec_with_unmatched.setMSLevel(2);
  // Add the original matched peaks
  for (Size i = 0; i != pls; ++i)
  {
    test_p.setIntensity(1.1f);
    test_p.setMZ(peaklist[i]);
    test_spec_with_unmatched.push_back(test_p);
  }

  PeptideHit test_hit2;
  test_hit2.setSequence(peptide);
  test_hit2.setCharge(2);
  
  annot.addPeakAnnotationsToPeptideHit(test_hit2, test_spec_with_unmatched, tg, sa, true);
  
  const std::vector<PeptideHit::PeakAnnotation>& pas2 = test_hit2.getPeakAnnotations();
  
  // We expect 13 annotations (11 matched + 2 unmatched)
  TEST_EQUAL(pas2.size(), 13)
  
  // Count annotated and unannotated peaks
  size_t annotated_count = 0;
  size_t unannotated_count = 0;
  for (const auto& pa : pas2)
  {
    if (pa.annotation.empty())
    {
      unannotated_count++;
    }
    else
    {
      annotated_count++;
    }
    // All peaks should have mz and intensity set
    TEST_NOT_EQUAL(pa.mz, -1.0)
  }
  
  TEST_EQUAL(annotated_count, 11)  // 11 matched peaks
  TEST_EQUAL(unannotated_count, 2) // 2 unmatched peaks
END_SECTION

START_SECTION((SpectrumAnnotator(const SpectrumAnnotator& source)))
{
  // getParameters() cannot see the members updateMembers_() caches, so check that a
  // copy honours the source's configuration: 'max_series' off means no max_series_* .
  SpectrumAnnotator configured;
  Param p(configured.getParameters());
  p.setValue("max_series", "false");
  configured.setParameters(p);
  SpectrumAnnotator configured_copy(configured);

  PeptideIdentification pi_copy;
  pi_copy.setHits(std::vector<PeptideHit>(1, hit));
  configured_copy.addIonMatchStatistics(pi_copy, spec, tg, sa);
  ABORT_IF(pi_copy.getHits().empty())
  TEST_EQUAL(pi_copy.getHits()[0].metaValueExists("peak_number"), true)      // annotation ran
  TEST_EQUAL(pi_copy.getHits()[0].metaValueExists("max_series_type"), false) // but max_series was off
}
END_SECTION

START_SECTION((SpectrumAnnotator& operator=(const SpectrumAnnotator& source)))
{
  // same for assignment
  SpectrumAnnotator configured;
  Param p(configured.getParameters());
  p.setValue("max_series", "false");
  configured.setParameters(p);
  SpectrumAnnotator assigned;
  assigned = configured;

  PeptideIdentification pi_assigned;
  pi_assigned.setHits(std::vector<PeptideHit>(1, hit));
  assigned.addIonMatchStatistics(pi_assigned, spec, tg, sa);
  ABORT_IF(pi_assigned.getHits().empty())
  TEST_EQUAL(pi_assigned.getHits()[0].metaValueExists("peak_number"), true)
  TEST_EQUAL(pi_assigned.getHits()[0].metaValueExists("max_series_type"), false)
}
END_SECTION

START_SECTION([EXTRA] addIonMatchStatistics handles zero matches and zero noise intensities without NaN or Inf)
{
  // 1. Non-empty spectrum with zero matched ions: NTermIonCurrentRatio, CTermIonCurrentRatio,
  //    and sn_by_matched_intensity must be 0 rather than NaN.
  {
    PeakSpectrum unmatched_spec;
    unmatched_spec.setMSLevel(2);
    unmatched_spec.push_back(Peak1D(50.0, 10.0f));
    unmatched_spec.push_back(Peak1D(60.0, 20.0f));
    unmatched_spec.push_back(Peak1D(70.0, 30.0f));

    PeptideIdentification pid;
    pid.setHits({hit});
    annot.addIonMatchStatistics(pid, unmatched_spec, tg, sa);
    ABORT_IF(pid.getHits().empty())
    const PeptideHit& h = pid.getHits()[0];
    TEST_EQUAL(static_cast<Size>(h.getMetaValue("matched_ion_number")), 0)
    const double n_ratio = h.getMetaValue("NTermIonCurrentRatio");
    const double c_ratio = h.getMetaValue("CTermIonCurrentRatio");
    const double sn_matched = h.getMetaValue("sn_by_matched_intensity");
    const double sn_median = h.getMetaValue("sn_by_median_intensity");
    TEST_TRUE(std::isfinite(n_ratio))
    TEST_TRUE(std::isfinite(c_ratio))
    TEST_TRUE(std::isfinite(sn_matched))
    TEST_TRUE(std::isfinite(sn_median))
    TEST_REAL_SIMILAR(n_ratio, 0.0)
    TEST_REAL_SIMILAR(c_ratio, 0.0)
    TEST_REAL_SIMILAR(sn_matched, 0.0)
    // median = 20.0; noise = {10, 20} (avg 15), signal = {30} (avg 30) -> 30 / 15 = 2.0
    TEST_REAL_SIMILAR(sn_median, 2.0)
  }

  // 2. Partial match where unmatched noise peaks all have 0 intensity: median = 0 and unmatched intensity = 0
  //    must yield finite 0 instead of Inf for sn_by_matched_intensity and sn_by_median_intensity.
  {
    PeakSpectrum zero_noise_spec;
    zero_noise_spec.setMSLevel(2);
    zero_noise_spec.push_back(Peak1D(50.0, 0.0f));
    zero_noise_spec.push_back(Peak1D(60.0, 0.0f));
    zero_noise_spec.push_back(Peak1D(peaklist[0], 100.0f)); // y1+

    PeptideIdentification pid;
    pid.setHits({hit});
    annot.addIonMatchStatistics(pid, zero_noise_spec, tg, sa);
    ABORT_IF(pid.getHits().empty())
    const PeptideHit& h = pid.getHits()[0];
    TEST_EQUAL(static_cast<Size>(h.getMetaValue("matched_ion_number")), 1)
    const double sn_matched = h.getMetaValue("sn_by_matched_intensity");
    const double sn_median = h.getMetaValue("sn_by_median_intensity");
    TEST_TRUE(std::isfinite(sn_matched))
    TEST_TRUE(std::isfinite(sn_median))
    TEST_REAL_SIMILAR(sn_matched, 0.0)
    TEST_REAL_SIMILAR(sn_median, 0.0)
  }

  // 3. Zero-intensity lower half (median == 0) with both positive matched and positive unmatched signal:
  //    sn_by_median_intensity must stay finite (0.0), while sn_by_matched_intensity stays valid.
  {
    PeakSpectrum mixed_spec;
    mixed_spec.setMSLevel(2);
    mixed_spec.push_back(Peak1D(50.0, 0.0f));
    mixed_spec.push_back(Peak1D(60.0, 0.0f));
    mixed_spec.push_back(Peak1D(70.0, 0.0f));
    mixed_spec.push_back(Peak1D(80.0, 10.0f));
    mixed_spec.push_back(Peak1D(peaklist[0], 100.0f)); // y1+

    PeptideIdentification pid;
    pid.setHits({hit});
    annot.addIonMatchStatistics(pid, mixed_spec, tg, sa);
    ABORT_IF(pid.getHits().empty())
    const PeptideHit& h = pid.getHits()[0];
    const double sn_matched = h.getMetaValue("sn_by_matched_intensity");
    const double sn_median = h.getMetaValue("sn_by_median_intensity");
    TEST_TRUE(std::isfinite(sn_matched))
    TEST_TRUE(std::isfinite(sn_median))
    TEST_REAL_SIMILAR(sn_median, 0.0)
    // matched mean = 100 / 1 = 100; unmatched mean = 10 / 4 = 2.5 -> 40.0
    TEST_REAL_SIMILAR(sn_matched, 40.0)
  }
}
END_SECTION

START_SECTION([EXTRA] annotateMatches and addIonMatchStatistics handle empty sequence and generator without metainfo)
{
  // Empty peptide sequence must not underflow size() - 1
  {
    PeakSpectrum s;
    s.setMSLevel(2);
    s.push_back(Peak1D(150.0, 10.0f));
    PeptideHit empty_hit;
    empty_hit.setCharge(2);
    PeptideIdentification pid;
    pid.setHits({empty_hit});
    annot.addIonMatchStatistics(pid, s, tg, sa);
    ABORT_IF(pid.getHits().empty())
    TEST_EQUAL(static_cast<Size>(pid.getHits()[0].getMetaValue("matched_ion_number")), 0)
    TEST_REAL_SIMILAR(static_cast<double>(pid.getHits()[0].getMetaValue("sn_by_matched_intensity")), 0.0)
  }

  // TheoreticalSpectrumGenerator with add_metainfo = "false" must preserve real ion matches and caller parameters
  {
    TheoreticalSpectrumGenerator tg_default;
    TheoreticalSpectrumGenerator tg_expected(tg_default);
    Param tg_expected_p(tg_expected.getParameters());
    tg_expected_p.setValue("add_metainfo", "true");
    tg_expected.setParameters(tg_expected_p);

    PeakSpectrum s_default = spec;
    PeakSpectrum s_expected = spec;
    annot.annotateMatches(s_default, hit, tg_default, sa);
    annot.annotateMatches(s_expected, hit, tg_expected, sa);
    ABORT_IF(s_default.getStringDataArrays().size() != 1 || s_expected.getStringDataArrays().size() != 1)
    ABORT_IF(s_default.getIntegerDataArrays().size() != 1 || s_expected.getIntegerDataArrays().size() != 1)
    TEST_EQUAL(s_default.getStringDataArrays()[0].size(), s_expected.getStringDataArrays()[0].size())
    for (Size i = 0; i < s_expected.getStringDataArrays()[0].size(); ++i)
    {
      TEST_STRING_EQUAL(s_default.getStringDataArrays()[0][i], s_expected.getStringDataArrays()[0][i])
      TEST_EQUAL(s_default.getIntegerDataArrays()[0][i], s_expected.getIntegerDataArrays()[0][i])
    }

    PeakSpectrum s_stats_default = spec;
    PeakSpectrum s_stats_expected = spec;
    PeptideIdentification pid_default, pid_expected;
    pid_default.setHits({hit});
    pid_expected.setHits({hit});
    annot.addIonMatchStatistics(pid_default, s_stats_default, tg_default, sa);
    annot.addIonMatchStatistics(pid_expected, s_stats_expected, tg_expected, sa);
    ABORT_IF(pid_default.getHits().empty() || pid_expected.getHits().empty())
    const PeptideHit& h_def = pid_default.getHits()[0];
    const PeptideHit& h_exp = pid_expected.getHits()[0];
    TEST_EQUAL(static_cast<Size>(h_def.getMetaValue("matched_ion_number")), static_cast<Size>(h_exp.getMetaValue("matched_ion_number")))
    TEST_TRUE(static_cast<Size>(h_def.getMetaValue("matched_ion_number")) > 0)
    TEST_REAL_SIMILAR(static_cast<double>(h_def.getMetaValue("matched_intensity")), static_cast<double>(h_exp.getMetaValue("matched_intensity")))
    TEST_STRING_EQUAL(h_def.getMetaValue("matched_ions"), h_exp.getMetaValue("matched_ions"))
    TEST_REAL_SIMILAR(static_cast<double>(h_def.getMetaValue("NTermIonCurrentRatio")), static_cast<double>(h_exp.getMetaValue("NTermIonCurrentRatio")))
    TEST_REAL_SIMILAR(static_cast<double>(h_def.getMetaValue("CTermIonCurrentRatio")), static_cast<double>(h_exp.getMetaValue("CTermIonCurrentRatio")))

    PeptideHit hit_pa_default = hit;
    PeptideHit hit_pa_expected = hit;
    annot.addPeakAnnotationsToPeptideHit(hit_pa_default, spec, tg_default, sa, false);
    annot.addPeakAnnotationsToPeptideHit(hit_pa_expected, spec, tg_expected, sa, false);
    TEST_EQUAL(hit_pa_default.getPeakAnnotations().size(), hit_pa_expected.getPeakAnnotations().size())
    for (Size i = 0; i < hit_pa_expected.getPeakAnnotations().size(); ++i)
    {
      TEST_STRING_EQUAL(hit_pa_default.getPeakAnnotations()[i].annotation, hit_pa_expected.getPeakAnnotations()[i].annotation)
      TEST_EQUAL(hit_pa_default.getPeakAnnotations()[i].charge, hit_pa_expected.getPeakAnnotations()[i].charge)
    }

    // Preserve other non-default parameters and keep the caller's generator unchanged
    TheoreticalSpectrumGenerator tg_b_only;
    Param b_only_p(tg_b_only.getParameters());
    b_only_p.setValue("add_y_ions", "false");
    tg_b_only.setParameters(b_only_p);
    PeakSpectrum s_b_only = spec;
    PeptideIdentification pid_b_only;
    pid_b_only.setHits({hit});
    annot.addIonMatchStatistics(pid_b_only, s_b_only, tg_b_only, sa);
    ABORT_IF(pid_b_only.getHits().empty())
    const std::string matched_b = pid_b_only.getHits()[0].getMetaValue("matched_ions").toString();
    TEST_TRUE(matched_b.find("b") != std::string::npos)
    TEST_TRUE(matched_b.find("y") == std::string::npos)
    TEST_STRING_EQUAL(tg_default.getParameters().getValue("add_metainfo"), "false")
    TEST_STRING_EQUAL(tg_b_only.getParameters().getValue("add_metainfo"), "false")
  }

  // Single-peak and all-zero-intensity matched spectra stay finite
  {
    PeakSpectrum single_peak;
    single_peak.setMSLevel(2);
    single_peak.push_back(Peak1D(peaklist[0], 0.0f));
    PeptideIdentification pid;
    pid.setHits({hit});
    annot.addIonMatchStatistics(pid, single_peak, tg, sa);
    ABORT_IF(pid.getHits().empty())
    const PeptideHit& h = pid.getHits()[0];
    TEST_REAL_SIMILAR(static_cast<double>(h.getMetaValue("NTermIonCurrentRatio")), 0.0)
    TEST_REAL_SIMILAR(static_cast<double>(h.getMetaValue("CTermIonCurrentRatio")), 0.0)
    TEST_REAL_SIMILAR(static_cast<double>(h.getMetaValue("sn_by_matched_intensity")), 0.0)
    TEST_REAL_SIMILAR(static_cast<double>(h.getMetaValue("sn_by_median_intensity")), 0.0)
  }
}
END_SECTION

START_SECTION([EXTRA] one-residue peptide with c/x ions enabled does not throw (issue #11394))
{
  // TheoreticalSpectrumGenerator throws InvalidSize for c/x ions on peptides with fewer than
  // two residues; SpectrumAnnotator must disable those ion types on a local generator copy
  // instead of letting the exception escape (inside IDFileConverter's OpenMP loop an escaping
  // exception calls std::terminate).
  TheoreticalSpectrumGenerator tg_cx(tg);
  Param tg_cx_p(tg_cx.getParameters());
  tg_cx_p.setValue("add_c_ions", "true");
  tg_cx_p.setValue("add_x_ions", "true");
  tg_cx.setParameters(tg_cx_p);
  PeptideHit k_hit;
  k_hit.setSequence(AASequence::fromString("K"));
  k_hit.setCharge(2);
  PeakSpectrum k_spec;
  k_spec.setMSLevel(2);
  k_spec.push_back(Peak1D(147.113, 100.0f)); // full-peptide mass; no fragment ions exist for one residue
  k_spec.push_back(Peak1D(50.0, 20.0f));     // unmatched
  PeakSpectrum k_spec_matches = k_spec;
  annot.annotateMatches(k_spec_matches, k_hit, tg_cx, sa);
  TEST_EQUAL(k_spec_matches.getStringDataArrays().size(), 1)
  PeptideIdentification k_pid;
  k_pid.setHits({k_hit});
  PeakSpectrum k_spec_stats = k_spec;
  annot.addIonMatchStatistics(k_pid, k_spec_stats, tg_cx, sa);
  ABORT_IF(k_pid.getHits().empty())
  const PeptideHit& k_h = k_pid.getHits()[0];
  TEST_EQUAL(static_cast<Size>(k_h.getMetaValue("matched_ion_number")), 0)
  TEST_REAL_SIMILAR(static_cast<double>(k_h.getMetaValue("matched_intensity")), 0.0)
  TEST_EQUAL(static_cast<int>(k_h.getMetaValue("max_series_size")), 0)
  TEST_REAL_SIMILAR(static_cast<double>(k_h.getMetaValue("NTermIonCurrentRatio")), 0.0)
  TEST_REAL_SIMILAR(static_cast<double>(k_h.getMetaValue("CTermIonCurrentRatio")), 0.0)
  PeptideHit k_hit_pa = k_hit;
  annot.addPeakAnnotationsToPeptideHit(k_hit_pa, k_spec, tg_cx, sa, false);
  TEST_EQUAL(k_hit_pa.getPeakAnnotations().size(), 0)
  // the caller's generator parameters stay untouched
  TEST_STRING_EQUAL(tg_cx.getParameters().getValue("add_c_ions"), "true")
  TEST_STRING_EQUAL(tg_cx.getParameters().getValue("add_x_ions"), "true")
}
END_SECTION
/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
END_TEST



