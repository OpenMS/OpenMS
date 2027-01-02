// Copyright (c) 2002-present, OpenMS Team -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

///////////////////////////

#include <OpenMS/ANALYSIS/ID/PeptDeepRescoring.h>
#include <OpenMS/ML/PEPTDEEP/PeptDeepMS2Inference.h>
#include <OpenMS/ML/PEPTDEEP/PeptDeepUtils.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/METADATA/PeptideIdentificationList.h>
#include <OpenMS/METADATA/ProteinIdentification.h>
#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/SYSTEM/File.h>

#include <limits>
#include <cmath>

///////////////////////////

using namespace OpenMS;
using namespace std;

// The models the build downloads for the ONNX tests; the class-test CMake copies them
// next to this test's data. Same files PeptDeepInference_test loads.
const std::string ms2_model_path = "data/peptdeep_ms2_dynamic.onnx";
const std::string rt_model_path = "data/peptdeep_rt_dynamic.onnx";

namespace
{
  /// A PSM whose peak annotations are the b/y ions of @p seq, so the observed side is a
  /// plausible spectrum for it rather than noise.
  PeptideHit makeHit_(const std::string& seq, int charge, double score,
                      const std::vector<std::pair<std::string, double>>& peaks)
  {
    PeptideHit hit;
    hit.setSequence(AASequence::fromString(seq));
    hit.setCharge(charge);
    hit.setScore(score);
    std::vector<PeptideHit::PeakAnnotation> anns;
    for (const auto& [name, intensity] : peaks)
    {
      PeptideHit::PeakAnnotation pa;
      pa.annotation = name;
      pa.charge = 1;
      pa.mz = 100.0 + anns.size();
      pa.intensity = intensity;
      anns.push_back(pa);
    }
    hit.setPeakAnnotations(anns);
    return hit;
  }

  PeptideIdentification makeId_(const std::string& run_id, double rt, const PeptideHit& hit)
  {
    PeptideIdentification pi;
    pi.setIdentifier(run_id);
    pi.setRT(rt);
    pi.setHigherScoreBetter(true);
    pi.setHits({hit});
    return pi;
  }
}

START_TEST(PeptDeepRescoring, "$Id$")

/////////////////////////////////////////////////////////////

PeptDeepRescoring* ptr = nullptr;
PeptDeepRescoring* null_ptr = nullptr;

START_SECTION((PeptDeepRescoring()))
  ptr = new PeptDeepRescoring();
  TEST_NOT_EQUAL(ptr, null_ptr)
END_SECTION

START_SECTION((~PeptDeepRescoring()))
  delete ptr;
END_SECTION

START_SECTION((static StringList featureNames()))
{
  StringList names = PeptDeepRescoring::featureNames();
  TEST_EQUAL(names.size(), 5)
  // The order is part of the contract: it is what gets appended to extra_features.
  TEST_STRING_EQUAL(names[0], Constants::UserParam::MS2_COSINE)
  TEST_STRING_EQUAL(names[1], Constants::UserParam::MS2_SPECTRAL_ANGLE)
  TEST_STRING_EQUAL(names[2], Constants::UserParam::MS2_PEARSON)
  TEST_STRING_EQUAL(names[3], Constants::UserParam::MS2_FRAC_PRED_FOUND)
  TEST_STRING_EQUAL(names[4], Constants::UserParam::RT_ABS_ERROR)
}
END_SECTION

START_SECTION([EXTRA] default parameters)
{
  PeptDeepRescoring r;
  Param p = r.getParameters();
  // Models have no sensible default, so they start empty and annotate() refuses to run.
  TEST_STRING_EQUAL(p.getValue("ms2_model").toString(), "")
  TEST_STRING_EQUAL(p.getValue("rt_model").toString(), "")
  // A negative NCE means "select it from the data".
  TEST_REAL_SIMILAR((double)p.getValue("nce"), -1.0)
  TEST_STRING_EQUAL(p.getValue("rt_model_type").toString(), "b_spline")
  TEST_STRING_EQUAL(p.getValue("instrument").toString(), "QE")
  // Nothing has been run yet.
  TEST_REAL_SIMILAR(r.getUsedNCE(), -1.0)
}
END_SECTION

START_SECTION([EXTRA] annotate() refuses to run without models)
{
  PeptDeepRescoring r;
  PeakMap exp;
  vector<ProteinIdentification> prot(1);
  PeptideIdentificationList peps;
  PeptideIdentification pi;
  PeptideHit hit;
  hit.setSequence(AASequence::fromString("PEPTIDEK"));
  hit.setCharge(2);
  pi.setHits({hit});
  peps.push_back(pi);

  // Both model paths empty: the features cannot be computed at all.
  TEST_EXCEPTION(Exception::MissingInformation, r.annotate(exp, prot, peps))

  // A configured but absent model must fail loudly rather than silently emit zeros.
  Param p = r.getParameters();
  p.setValue("ms2_model", "does_not_exist_ms2.onnx");
  p.setValue("rt_model", "does_not_exist_rt.onnx");
  r.setParameters(p);
  TEST_EXCEPTION(Exception::FileNotFound, r.annotate(exp, prot, peps))
}
END_SECTION

START_SECTION([EXTRA] annotate() is a no-op on empty input)
{
  PeptDeepRescoring r;
  Param p = r.getParameters();
  p.setValue("ms2_model", OPENMS_GET_TEST_DATA_PATH("PeptDeepRescoring_test.txt"));
  p.setValue("rt_model", OPENMS_GET_TEST_DATA_PATH("PeptDeepRescoring_test.txt"));
  r.setParameters(p);

  PeakMap exp;
  vector<ProteinIdentification> prot(1);
  PeptideIdentificationList peps;
  // No PSMs: returns before touching the ONNX runtime, so the placeholder files above
  // are never actually loaded.
  r.annotate(exp, prot, peps);
  TEST_EQUAL(peps.size(), 0)
  TEST_EQUAL(r.getNumPSMs(), 0)
  TEST_EQUAL(r.getNumPredictedPSMs(), 0)
}
END_SECTION

START_SECTION([EXTRA] annotate() writes every feature and registers them per run)
{
  // Skip rather than fail if the downloaded models are not beside the test binary: the
  // build normally provides them, but a hand-run binary may not see them.
  if (!File::exists(ms2_model_path) || !File::exists(rt_model_path))
  {
    STATUS("PeptDeep ONNX models not found next to the test; skipping the end-to-end section.")
  }
  else
  {
    // Two runs, so the per-run grouping, calibration and feature registration are all
    // exercised rather than assumed.
    const std::vector<std::pair<std::string, double>> peaks =
      {{"b2", 500.0}, {"y3", 900.0}, {"y4", 750.0}, {"b3", 300.0}, {"y5", 620.0}, {"y6", 410.0}};

    PeptideIdentificationList peps;
    // Enough PSMs that each run's confident half (calibration_quantile 0.5) still clears
    // the four points the retention-time fit needs -- otherwise calibration is skipped
    // and rt_abs_error is a constant zero that asserts nothing.
    const std::vector<std::string> seqs =
      {"PEPTIDEK", "TESTPEPTIDER", "ELVISLIVESK", "SAMPLERPEPTIDEK",
       "LNGGKPVDEK", "VATVSLPRK", "AGGDLSTVEK", "YLDGTSLSPK",
       "IADPEHLVK", "GFTVSGNLTK", "SLYPQEDVK", "NVLDTGAPIK",
       "TFSDLPHLDK", "QALEGSVTLK", "MDSTEPPYSQK", "HVLTSIGEK",
       "WGADLSPVEK", "CFAENGTLVK", "RPLDSNVTEK", "DYSAQLTPGK"};
    for (Size i = 0; i < seqs.size(); ++i)
    {
      const std::string run = (i % 2 == 0) ? "run_A" : "run_B";
      // Retention times increase with index so the calibration has a real trend to fit.
      peps.push_back(makeId_(run, 100.0 + 40.0 * i, makeHit_(seqs[i], 2, 20.0 - i, peaks)));
    }

    std::vector<ProteinIdentification> prot(2);
    prot[0].setIdentifier("run_A");
    prot[1].setIdentifier("run_B");

    PeptDeepRescoring r;
    Param p = r.getParameters();
    p.setValue("ms2_model", ms2_model_path);
    p.setValue("rt_model", rt_model_path);
    // Fixing the NCE keeps the test off the grid scan, which would otherwise dominate
    // its runtime for no extra coverage of the write-back path.
    p.setValue("nce", 30.0);
    p.setValue("rt_model_type", "linear");
    r.setParameters(p);

    PeakMap exp;
    r.annotate(exp, prot, peps);

    // Every hit carries every feature. A feature present on only some PSMs of a run is
    // dropped for all of them by Percolator, so partial annotation is a real failure.
    for (const PeptideIdentification& pi : peps)
    {
      for (const PeptideHit& hit : pi.getHits())
      {
        for (const std::string& f : PeptDeepRescoring::featureNames())
        {
          TEST_EQUAL(hit.metaValueExists(f), true)
        }
      }
    }

    // Both runs must be told about the features, not just the first ProteinIdentification.
    for (const ProteinIdentification& prot_run : prot)
    {
      const ProteinIdentification::SearchParameters& sp = prot_run.getSearchParameters();
      TEST_EQUAL(sp.metaValueExists("extra_features"), true)
      StringList registered =
        ListUtils::create<std::string>(sp.getMetaValue("extra_features").toString(), ',');
      for (const std::string& f : PeptDeepRescoring::featureNames())
      {
        TEST_EQUAL(std::find(registered.begin(), registered.end(), f) != registered.end(), true)
      }
    }

    // The fixed NCE must be reported back rather than a stale or unset value.
    TEST_REAL_SIMILAR(r.getUsedNCE(), 30.0)

    // Every PSM is annotated and got a prediction, so all of them count as predicted.
    TEST_EQUAL(r.getNumPSMs(), seqs.size())
    TEST_EQUAL(r.getNumPredictedPSMs(), seqs.size())

    // A negative calibration error means the fit was skipped, which would leave
    // rt_abs_error a constant zero and make the checks below vacuous.
    TEST_EQUAL(r.getRTCalibrationError() >= 0.0, true)

    // Cosine is a similarity, so it has to stay in range whatever the model emits.
    for (const PeptideIdentification& pi : peps)
    {
      const double cos = pi.getHits()[0].getMetaValue(Constants::UserParam::MS2_COSINE);
      TEST_EQUAL(cos >= -1.0 && cos <= 1.0, true)
      const double frac = pi.getHits()[0].getMetaValue(Constants::UserParam::MS2_FRAC_PRED_FOUND);
      TEST_EQUAL(frac >= 0.0 && frac <= 1.0, true)
      const double rt_err = pi.getHits()[0].getMetaValue(Constants::UserParam::RT_ABS_ERROR);
      TEST_EQUAL(rt_err >= 0.0, true)
    }
  }
}
END_SECTION

START_SECTION([EXTRA] a singly charged precursor is compared on its charge 1 fragments only)
{
  if (!File::exists(ms2_model_path) || !File::exists(rt_model_path))
  {
    STATUS("PeptDeep ONNX models not found next to the test; skipping.")
  }
  else
  {
    // peptdeep masks the fragment charges above the precursor's, so an observed doubly charged fragment of a
    // singly charged precursor must not enter its similarity; for a doubly charged precursor it does.
    const std::vector<std::pair<std::string, double>> peaks =
      {{"b2", 500.0}, {"y3", 900.0}, {"y4", 750.0}, {"b3", 300.0}, {"y5", 620.0}, {"y6", 410.0}};
    const std::vector<std::string> seqs =
      {"PEPTIDEK", "TESTPEPTIDER", "ELVISLIVESK", "SAMPLERPEPTIDEK", "LNGGKPVDEK", "VATVSLPRK", "AGGDLSTVEK",
       "YLDGTSLSPK", "IADPEHLVK", "GFTVSGNLTK"};
    auto features = [&](int charge, bool with_doubly_charged_peak) {
      PeptideIdentificationList peps;
      for (Size i = 0; i < seqs.size(); ++i)
      {
        PeptideHit hit = makeHit_(seqs[i], charge, 20.0 - i, peaks);
        if (with_doubly_charged_peak)
        {
          std::vector<PeptideHit::PeakAnnotation> anns = hit.getPeakAnnotations();
          PeptideHit::PeakAnnotation pa;
          pa.annotation = "y4++";
          pa.charge = 2;
          pa.mz = 300.0;
          pa.intensity = 5000.0;
          anns.push_back(pa);
          hit.setPeakAnnotations(anns);
        }
        peps.push_back(makeId_("run_A", 100.0 + 40.0 * i, hit));
      }
      std::vector<ProteinIdentification> prot(1);
      prot[0].setIdentifier("run_A");
      PeptDeepRescoring r;
      Param p = r.getParameters();
      p.setValue("ms2_model", ms2_model_path);
      p.setValue("rt_model", rt_model_path);
      p.setValue("nce", 30.0);
      p.setValue("rt_model_type", "linear");
      r.setParameters(p);
      PeakMap exp;
      r.annotate(exp, prot, peps);
      std::vector<double> cosines;
      for (const PeptideIdentification& pi : peps)
      {
        cosines.push_back(pi.getHits()[0].getMetaValue(Constants::UserParam::MS2_COSINE));
      }
      return cosines;
    };
    const std::vector<double> z1 = features(1, false), z1_with = features(1, true);
    for (Size i = 0; i < seqs.size(); ++i) { TEST_REAL_SIMILAR(z1_with[i], z1[i]) }
    const std::vector<double> z2 = features(2, false), z2_with = features(2, true);
    Size changed = 0;
    for (Size i = 0; i < seqs.size(); ++i) { if (std::fabs(z2_with[i] - z2[i]) > 1e-6) { ++changed; } }
    TEST_EQUAL(changed > 0, true) // the peak counts for a doubly charged precursor
  }
}
END_SECTION

START_SECTION([EXTRA] a singly charged PSM whose peaks are the predicted charge 1 ions scores a cosine of 1)
{
  if (!File::exists(ms2_model_path) || !File::exists(rt_model_path))
  {
    STATUS("PeptDeep ONNX models not found next to the test; skipping.")
  }
  else
  {
    // The case ProSE produces: it annotates fragments up to charge (precursor charge - 1), at least 1, so a singly
    // charged PSM carries charge 1 annotations only. Its observed intensities are the model's own charge 1
    // prediction, the best possible match. For peptides like QYDGRPLEEGIAR the model puts most of the b/y intensity
    // into the charge 2 channels; compared against observed zeros, these would lower the cosine (to about 0.27).
    const std::vector<std::string> seqs = {"QYDGRPLEEGIAR", "IFAMDGPKPASYLSVSFCNR", "EGDPNLGVIAETLTEHGTR", "PEPTIDEK",
                                           "TESTPEPTIDER", "ELVISLIVESK", "LNGGKPVDEK", "VATVSLPRK", "AGGDLSTVEK", "YLDGTSLSPK"};
    PeptDeepMS2Inference ms2(ms2_model_path, 1, 64);
    const int64_t qe = ML::instrumentIndex("QE"); // PeptDeepRescoring's default instrument
    PeptideIdentificationList peps;
    double z2_share_max = 0.0;
    for (Size i = 0; i < seqs.size(); ++i)
    {
      const Size length = AASequence::fromString(seqs[i]).size();
      const std::vector<float> pred = ms2.predictMS2({seqs[i]}, {1.0f}, {30.0f}, {qe}).front();
      PeptideHit hit;
      hit.setSequence(AASequence::fromString(seqs[i]));
      hit.setCharge(1);
      hit.setScore(20.0 - i);
      std::vector<PeptideHit::PeakAnnotation> anns;
      double z1_sum = 0.0, z2_sum = 0.0;
      for (Size ordinal = 1; ordinal < length; ++ordinal)
      {
        for (const char type : {'b', 'y'})
        {
          z2_sum += pred[PeptDeepMS2Inference::ionIndex(length, type, ordinal, 2)];
          const float v = pred[PeptDeepMS2Inference::ionIndex(length, type, ordinal, 1)];
          z1_sum += v;
          if (v <= 0.0f) { continue; }
          PeptideHit::PeakAnnotation pa;
          pa.annotation = std::string(1, type) + std::to_string(ordinal) + "+";
          pa.charge = 1;
          pa.mz = 100.0 + anns.size();
          pa.intensity = v;
          anns.push_back(pa);
        }
      }
      z2_share_max = std::max(z2_share_max, z2_sum / (z1_sum + z2_sum));
      hit.setPeakAnnotations(anns);
      peps.push_back(makeId_("run_A", 100.0 + 40.0 * i, hit));
    }
    TEST_EQUAL(z2_share_max > 0.5, true) // the set has peptides whose charge 2 channels carry most of the intensity

    std::vector<ProteinIdentification> prot(1);
    prot[0].setIdentifier("run_A");
    PeptDeepRescoring r;
    Param p = r.getParameters();
    p.setValue("ms2_model", ms2_model_path);
    p.setValue("rt_model", rt_model_path);
    p.setValue("nce", 30.0);
    p.setValue("rt_model_type", "linear");
    r.setParameters(p);
    PeakMap exp;
    r.annotate(exp, prot, peps);
    TOLERANCE_ABSOLUTE(1e-4)
    for (const PeptideIdentification& pi : peps)
    {
      TEST_REAL_SIMILAR(pi.getHits()[0].getMetaValue(Constants::UserParam::MS2_COSINE), 1.0)
    }
  }
}
END_SECTION

START_SECTION([EXTRA] lower-ranked hits and decoys do not enter the calibration)
{
  if (!File::exists(ms2_model_path) || !File::exists(rt_model_path))
  {
    STATUS("PeptDeep ONNX models not found next to the test; skipping the calibration-set section.")
  }
  else
  {
    const std::vector<std::pair<std::string, double>> peaks =
      {{"b2", 500.0}, {"y3", 900.0}, {"y4", 750.0}, {"b3", 300.0}, {"y5", 620.0}, {"y6", 410.0}};
    const std::vector<std::string> seqs =
      {"PEPTIDEK", "TESTPEPTIDER", "ELVISLIVESK", "SAMPLERPEPTIDEK",
       "LNGGKPVDEK", "VATVSLPRK", "AGGDLSTVEK", "YLDGTSLSPK",
       "IADPEHLVK", "GFTVSGNLTK", "SLYPQEDVK", "NVLDTGAPIK"};
    // Second-ranked candidates scoring just below their spectrum's best hit, and decoys
    // scoring above every target, at retention times that break the trend.
    const std::vector<std::string> others =
      {"KEDITPEP", "RDITPEPTSET", "KSEVILSIVLE", "KEDITPEPRELPMAS",
       "KEDVPKGGNL", "KRPLSVTAV", "KEVTSLDGGA", "KPSLSTGDLY",
       "KVLHEPDAI", "KTLNGSVTFG", "KVDEQPYLS", "KIPAGTDLVN"};

    auto run = [&](bool with_others, PeptideIdentificationList& peps)
    {
      for (Size i = 0; i < seqs.size(); ++i)
      {
        PeptideIdentification pi = makeId_("run_A", 100.0 + 40.0 * i, makeHit_(seqs[i], 2, 20.0 - i, peaks));
        if (with_others)
        {
          std::vector<PeptideHit> hits = pi.getHits();
          hits.push_back(makeHit_(others[i], 2, 19.5 - i, peaks));
          pi.setHits(hits);
        }
        peps.push_back(pi);
      }
      if (with_others)
      {
        for (Size i = 0; i < 6; ++i)
        {
          PeptideHit decoy = makeHit_(others[i], 2, 30.0 + i, peaks);
          decoy.setTargetDecoyType(PeptideHit::TargetDecoyType::DECOY);
          peps.push_back(makeId_("run_A", 500.0 - 80.0 * i, decoy));
        }
      }
      std::vector<ProteinIdentification> prot(1);
      prot[0].setIdentifier("run_A");
      PeptDeepRescoring r;
      Param p = r.getParameters();
      p.setValue("ms2_model", ms2_model_path);
      p.setValue("rt_model", rt_model_path);
      p.setValue("nce", 30.0);
      p.setValue("rt_model_type", "linear");
      r.setParameters(p);
      PeakMap exp;
      r.annotate(exp, prot, peps);
      return r.getRTCalibrationError();
    };

    PeptideIdentificationList alone, mixed;
    const double error_alone = run(false, alone);
    const double error_mixed = run(true, mixed);
    TEST_EQUAL(error_alone >= 0.0, true)
    // The same six best target hits calibrate both runs, so the fit, and with it every
    // best hit's residual, is the same.
    TOLERANCE_ABSOLUTE(1e-3)
    TEST_REAL_SIMILAR(error_mixed, error_alone)
    for (Size i = 0; i < seqs.size(); ++i)
    {
      TEST_REAL_SIMILAR(double(mixed[i].getHits()[0].getMetaValue(Constants::UserParam::RT_ABS_ERROR)),
                        double(alone[i].getHits()[0].getMetaValue(Constants::UserParam::RT_ABS_ERROR)))
    }
  }
}
END_SECTION

START_SECTION([EXTRA] a run without peak annotations is reported rather than silently zeroed)
{
  if (!File::exists(ms2_model_path) || !File::exists(rt_model_path))
  {
    STATUS("PeptDeep ONNX models not found next to the test; skipping the mixed-annotation section.")
  }
  else
  {
    // run_A carries annotations, run_B does not. The global "no PSM has annotations"
    // guard does not fire here, so without a per-run check run_B would receive four
    // MS2 features that are exactly zero for every PSM -- a constant block Percolator
    // reads as a run separator rather than as evidence.
    const std::vector<std::pair<std::string, double>> peaks =
      {{"b2", 400.0}, {"y3", 900.0}, {"y4", 650.0}, {"b3", 280.0}, {"y5", 520.0}};
    const std::vector<std::pair<std::string, double>> none;

    PeptideIdentificationList peps;
    const std::vector<std::string> seqs =
      {"PEPTIDEK", "TESTPEPTIDER", "ELVISLIVESK", "LNGGKPVDEK",
       "VATVSLPRK", "AGGDLSTVEK", "YLDGTSLSPK", "IADPEHLVK"};
    for (Size i = 0; i < seqs.size(); ++i)
    {
      const bool run_a = (i % 2 == 0);
      peps.push_back(makeId_(run_a ? "run_A" : "run_B", 150.0 + 35.0 * i,
                             makeHit_(seqs[i], 2, 20.0 - i, run_a ? peaks : none)));
    }

    std::vector<ProteinIdentification> prot(2);
    prot[0].setIdentifier("run_A");
    prot[1].setIdentifier("run_B");

    PeptDeepRescoring r;
    Param p = r.getParameters();
    p.setValue("ms2_model", ms2_model_path);
    p.setValue("rt_model", rt_model_path);
    p.setValue("nce", 30.0);
    p.setValue("rt_model_type", "linear");
    r.setParameters(p);

    PeakMap exp;
    // Must not throw: one run is annotated, so the input is usable -- the unannotated
    // run is a warning, not a fatal error.
    r.annotate(exp, prot, peps);

    // The features are still written everywhere (dropping them for one run would leave
    // Percolator with a ragged feature set), but run_B's MS2 values are all zero and
    // run_A's are not. That asymmetry is exactly what the warning exists to announce.
    double run_a_cosine_sum = 0.0, run_b_cosine_sum = 0.0;
    for (const PeptideIdentification& pi : peps)
    {
      for (const PeptideHit& hit : pi.getHits())
      {
        TEST_EQUAL(hit.metaValueExists(Constants::UserParam::MS2_COSINE), true)
        const double c = hit.getMetaValue(Constants::UserParam::MS2_COSINE);
        if (pi.getIdentifier() == "run_A") { run_a_cosine_sum += c; } else { run_b_cosine_sum += c; }
      }
    }
    TEST_REAL_SIMILAR(run_b_cosine_sum, 0.0)
    TEST_EQUAL(run_a_cosine_sum > 0.0, true)
    // Only run_A's PSMs carry computed MS2 features; run_B's are zero-filled.
    TEST_EQUAL(r.getNumPSMs(), seqs.size())
    TEST_EQUAL(r.getNumPredictedPSMs(), seqs.size() / 2)
  }
}
END_SECTION

START_SECTION([EXTRA] every run lacking annotations is still a hard error)
{
  PeptDeepRescoring r;
  Param p = r.getParameters();
  p.setValue("ms2_model", ms2_model_path);
  p.setValue("rt_model", rt_model_path);
  r.setParameters(p);

  // Two runs, neither annotated: nothing can be computed, so this must still throw
  // rather than degrade to a file of zeros.
  PeptideIdentificationList peps;
  peps.push_back(makeId_("run_A", 100.0, makeHit_("PEPTIDEK", 2, 20.0, {})));
  peps.push_back(makeId_("run_B", 200.0, makeHit_("TESTPEPTIDER", 2, 19.0, {})));
  std::vector<ProteinIdentification> prot(2);
  prot[0].setIdentifier("run_A");
  prot[1].setIdentifier("run_B");

  PeakMap exp;
  TEST_EXCEPTION(Exception::MissingInformation, r.annotate(exp, prot, peps))
}
END_SECTION

START_SECTION([EXTRA] automatic NCE selection scans the grid and reports its choice)
{
  if (!File::exists(ms2_model_path) || !File::exists(rt_model_path))
  {
    STATUS("PeptDeep ONNX models not found next to the test; skipping the NCE section.")
  }
  else
  {
    // No collision energy anywhere (the PeakMap is empty), so the grid centres on
    // nce_fallback and the scan runs over centre +/- halfwidth. This is the only section
    // that reaches the candidate loop; a fixed NCE skips it entirely.
    const std::vector<std::pair<std::string, double>> peaks =
      {{"b2", 400.0}, {"y3", 900.0}, {"y4", 650.0}, {"b3", 280.0}, {"y5", 520.0}};

    PeptideIdentificationList peps;
    const std::vector<std::string> seqs =
      {"PEPTIDEK", "TESTPEPTIDER", "ELVISLIVESK", "LNGGKPVDEK",
       "VATVSLPRK", "AGGDLSTVEK", "YLDGTSLSPK", "IADPEHLVK"};
    for (Size i = 0; i < seqs.size(); ++i)
    {
      peps.push_back(makeId_("run_A", 200.0 + 30.0 * i, makeHit_(seqs[i], 2, 20.0 - i, peaks)));
    }

    std::vector<ProteinIdentification> prot(1);
    prot[0].setIdentifier("run_A");

    PeptDeepRescoring r;
    Param p = r.getParameters();
    p.setValue("ms2_model", ms2_model_path);
    p.setValue("rt_model", rt_model_path);
    p.setValue("nce", -1.0);            // negative: select from the data
    p.setValue("nce_fallback", 30.0);
    p.setValue("nce_grid_halfwidth", 6.0);
    p.setValue("nce_grid_step", 2.0);
    p.setValue("rt_model_type", "linear");
    r.setParameters(p);

    PeakMap exp;
    r.annotate(exp, prot, peps);

    // Whatever it picked has to come from the grid it was given.
    const double used = r.getUsedNCE();
    TEST_EQUAL(used >= 24.0 && used <= 36.0, true)
    // And it must be a grid point, not an interpolation.
    TEST_REAL_SIMILAR(std::fmod(used - 24.0, 2.0), 0.0)
  }
}
END_SECTION

START_SECTION((void selectNCE(const PeakMap& spectra, std::vector<ProteinIdentification>& protein_ids, const PeptideIdentificationList& peptide_ids)))
{
  // Without a model it cannot select, with an absent one it must fail loudly; no PSMs: nothing to do.
  {
    PeptDeepRescoring r;
    PeakMap exp;
    vector<ProteinIdentification> prot(1);
    PeptideIdentificationList peps;
    peps.push_back(makeId_("run_A", 100.0, makeHit_("PEPTIDEK", 2, 10.0, {{"y3", 1.0}})));
    TEST_EXCEPTION(Exception::MissingInformation, r.selectNCE(exp, prot, peps))
    Param p = r.getParameters();
    p.setValue("ms2_model", "does_not_exist_ms2.onnx");
    r.setParameters(p);
    TEST_EXCEPTION(Exception::FileNotFound, r.selectNCE(exp, prot, peps))
    p.setValue("ms2_model", OPENMS_GET_TEST_DATA_PATH("PeptDeepRescoring_test.txt")); // never loaded: no PSMs
    r.setParameters(p);
    PeptideIdentificationList none;
    r.selectNCE(exp, prot, none);
    TEST_EQUAL(prot[0].metaValueExists(PeptDeepRescoring::NCE_META_VALUE), false)
  }
  if (!File::exists(ms2_model_path) || !File::exists(rt_model_path))
  {
    STATUS("PeptDeep ONNX models not found next to the test; skipping the selectNCE() comparison with annotate().")
  }
  else
  {
    // The same selection as annotate() (same sample, same scan), without the predictions of all PSMs and the features:
    // the run gets the NCE annotate() would have used, and the PSMs and search parameters stay as they are.
    const std::vector<std::pair<std::string, double>> peaks =
      {{"b2", 400.0}, {"y3", 900.0}, {"y4", 650.0}, {"b3", 280.0}, {"y5", 520.0}};
    PeptideIdentificationList peps;
    const std::vector<std::string> seqs =
      {"PEPTIDEK", "TESTPEPTIDER", "ELVISLIVESK", "LNGGKPVDEK",
       "VATVSLPRK", "AGGDLSTVEK", "YLDGTSLSPK", "IADPEHLVK"};
    for (Size i = 0; i < seqs.size(); ++i)
    {
      peps.push_back(makeId_("run_A", 200.0 + 30.0 * i, makeHit_(seqs[i], 2, 20.0 - i, peaks)));
    }
    std::vector<ProteinIdentification> prot(1);
    prot[0].setIdentifier("run_A");

    PeptDeepRescoring r;
    Param p = r.getParameters();
    p.setValue("ms2_model", ms2_model_path);
    p.setValue("rt_model", rt_model_path);
    p.setValue("rt_model_type", "linear");
    r.setParameters(p);
    PeakMap exp;

    std::vector<ProteinIdentification> annotated_prot = prot;
    PeptideIdentificationList annotated = peps;
    r.annotate(exp, annotated_prot, annotated);
    const double annotate_nce = r.getUsedNCE();

    std::vector<ProteinIdentification> selected_prot = prot;
    r.selectNCE(exp, selected_prot, peps);
    TEST_REAL_SIMILAR(r.getUsedNCE(), annotate_nce)
    TEST_EQUAL(selected_prot[0].metaValueExists(PeptDeepRescoring::NCE_META_VALUE), true)
    TEST_REAL_SIMILAR(double(selected_prot[0].getMetaValue(PeptDeepRescoring::NCE_META_VALUE)),
                      double(annotated_prot[0].getMetaValue(PeptDeepRescoring::NCE_META_VALUE)))
    // no features: neither on the PSMs nor registered for the rescoring
    TEST_EQUAL(peps[0].getHits()[0].metaValueExists(Constants::UserParam::MS2_COSINE), false)
    TEST_EQUAL(selected_prot[0].getSearchParameters().metaValueExists("extra_features"), false)
    TEST_EQUAL(r.getNumPredictedPSMs(), 0)

    // a fixed NCE is taken as it is
    p.setValue("nce", 27.0);
    r.setParameters(p);
    std::vector<ProteinIdentification> fixed_prot = prot;
    r.selectNCE(exp, fixed_prot, peps);
    TEST_REAL_SIMILAR(double(fixed_prot[0].getMetaValue(PeptDeepRescoring::NCE_META_VALUE)), 27.0)
  }
}
END_SECTION

START_SECTION([EXTRA] the NCE of each run is recorded on the run)
{
  // The name of the meta value is public, and fixed: consumers of stored results read it.
  TEST_STRING_EQUAL(PeptDeepRescoring::NCE_META_VALUE, "peptdeep_nce")

  if (!File::exists(ms2_model_path) || !File::exists(rt_model_path))
  {
    STATUS("PeptDeep ONNX models not found next to the test; skipping the recorded-NCE section.")
  }
  else
  {
    // The two-run fixture of the end-to-end section, plus a third run that has no PSMs
    // and so is never annotated. The recorded NCE is what lets a consumer of the result
    // (e.g. a viewer predicting mirror spectra) predict at the energy the search used.
    const std::vector<std::pair<std::string, double>> peaks =
      {{"b2", 500.0}, {"y3", 900.0}, {"y4", 750.0}, {"b3", 300.0}, {"y5", 620.0}, {"y6", 410.0}};
    const std::vector<std::string> seqs =
      {"PEPTIDEK", "TESTPEPTIDER", "ELVISLIVESK", "SAMPLERPEPTIDEK",
       "LNGGKPVDEK", "VATVSLPRK", "AGGDLSTVEK", "YLDGTSLSPK",
       "IADPEHLVK", "GFTVSGNLTK", "SLYPQEDVK", "NVLDTGAPIK",
       "TFSDLPHLDK", "QALEGSVTLK", "MDSTEPPYSQK", "HVLTSIGEK",
       "WGADLSPVEK", "CFAENGTLVK", "RPLDSNVTEK", "DYSAQLTPGK"};

    // Runs the fixture with the given NCE (negative: select it). With record_ce the
    // spectra carry a collision energy of ce_a for run_A's PSMs and ce_b for run_B's,
    // which is what centres each run's scan grid; without it the grid centres on the
    // nce_fallback of 30.
    auto annotateRuns = [&](double nce, bool record_ce, double ce_a, double ce_b,
                            std::vector<ProteinIdentification>& prot, bool etd_run = false)
    {
      PeptideIdentificationList peps;
      PeakMap exp;
      for (Size i = 0; i < seqs.size(); ++i)
      {
        const bool run_a = (i % 2 == 0);
        PeptideIdentification pi = makeId_(run_a ? "run_A" : "run_B", 100.0 + 40.0 * i,
                                           makeHit_(seqs[i], 2, 20.0 - i, peaks));
        const std::string native_id = "scan=" + std::to_string(i + 1);
        pi.setSpectrumReference(native_id);
        peps.push_back(pi);
        if (record_ce)
        {
          MSSpectrum spec;
          spec.setMSLevel(2);
          spec.setNativeID(native_id);
          Precursor prec;
          // run_B records an NCE, as the Thermo RAW reader does; a "collision energy" in eV next to it is not used
          if (!run_a) { prec.setMetaValue("normalized collision energy", ce_b); }
          prec.setMetaValue("collision energy", run_a ? ce_a : 90.0);
          spec.setPrecursors({prec});
          exp.addSpectrum(spec);
          if (etd_run && !run_a)
          {
            // the same native ID in another run, without an energy
            spec.setPrecursors({Precursor()});
            exp.addSpectrum(spec);
          }
        }
      }
      prot.assign(3, ProteinIdentification());
      prot[0].setIdentifier("run_A");
      prot[1].setIdentifier("run_B");
      prot[2].setIdentifier("run_without_psms");

      PeptDeepRescoring r;
      Param p = r.getParameters();
      p.setValue("ms2_model", ms2_model_path);
      p.setValue("rt_model", rt_model_path);
      p.setValue("nce", nce);
      p.setValue("rt_model_type", "linear");
      r.setParameters(p);
      r.annotate(exp, prot, peps);
    };

    // A fixed NCE is the one the predictions used, on every annotated run.
    {
      std::vector<ProteinIdentification> prot;
      annotateRuns(30.0, false, 0.0, 0.0, prot);
      for (Size k = 0; k < 2; ++k)
      {
        TEST_EQUAL(prot[k].metaValueExists("peptdeep_nce"), true)
        TEST_EQUAL(prot[k].getMetaValue("peptdeep_nce").valueType(), DataValue::DOUBLE_VALUE)
        TEST_REAL_SIMILAR(double(prot[k].getMetaValue("peptdeep_nce")), 30.0)
      }
      // No PSMs, nothing annotated, nothing to record.
      TEST_EQUAL(prot[2].metaValueExists("peptdeep_nce"), false)
    }

    // Selected from the data: a point of the scanned grid (centre 30, half-width 6, step 2).
    {
      std::vector<ProteinIdentification> prot;
      annotateRuns(-1.0, false, 0.0, 0.0, prot);
      for (Size k = 0; k < 2; ++k)
      {
        TEST_EQUAL(prot[k].metaValueExists("peptdeep_nce"), true)
        const double used = prot[k].getMetaValue("peptdeep_nce");
        TEST_EQUAL(used >= 24.0 && used <= 36.0, true)
        TEST_REAL_SIMILAR(std::fmod(used - 24.0, 2.0), 0.0)
      }
      TEST_EQUAL(prot[2].metaValueExists("peptdeep_nce"), false)
    }

    // Each run records its own scan. The recorded collision energies put the two grids
    // far apart (16..28 and 32..44), so a value copied from one run onto the other, or
    // the last run's onto both, cannot pass.
    {
      std::vector<ProteinIdentification> prot;
      annotateRuns(-1.0, true, 22.0, 38.0, prot);
      TEST_EQUAL(prot[0].metaValueExists("peptdeep_nce"), true)
      TEST_EQUAL(prot[1].metaValueExists("peptdeep_nce"), true)
      const double used_a = prot[0].getMetaValue("peptdeep_nce");
      const double used_b = prot[1].getMetaValue("peptdeep_nce");
      TEST_EQUAL(used_a >= 16.0 && used_a <= 28.0, true)
      TEST_EQUAL(used_b >= 32.0 && used_b <= 44.0, true)
      TEST_REAL_SIMILAR(std::fmod(used_a - 16.0, 2.0), 0.0)
      TEST_REAL_SIMILAR(std::fmod(used_b - 32.0, 2.0), 0.0)
    }

    // Native IDs of run_B occur both with and without an energy, so it is not known which spectrum its PSMs refer to:
    // the energy of 38 is not used for it, and its grid centres on the remaining energies (run_A's 22).
    {
      std::vector<ProteinIdentification> prot;
      annotateRuns(-1.0, true, 22.0, 38.0, prot, true);
      const double used_b = prot[1].getMetaValue("peptdeep_nce");
      TEST_EQUAL(used_b >= 16.0 && used_b <= 28.0, true)
    }

    // Values that cannot be an energy are ignored: the grid centres on the nce_fallback of 30.
    for (double bad : {1e20, 0.0, -5.0, std::numeric_limits<double>::quiet_NaN()})
    {
      std::vector<ProteinIdentification> prot;
      annotateRuns(-1.0, true, bad, bad, prot);
      for (Size k = 0; k < 2; ++k)
      {
        const double used = prot[k].getMetaValue("peptdeep_nce");
        TEST_EQUAL(used >= 24.0 && used <= 36.0, true)
      }
    }

    // Run identifiers that match no ProteinIdentification: the features fall back to the
    // first one, and the NCE goes with them.
    {
      PeptideIdentificationList peps;
      for (Size i = 0; i < 10; ++i)
      {
        peps.push_back(makeId_("run_A", 100.0 + 40.0 * i, makeHit_(seqs[i], 2, 20.0 - i, peaks)));
      }
      std::vector<ProteinIdentification> prot(1);
      prot[0].setIdentifier("unrelated");

      PeptDeepRescoring r;
      Param p = r.getParameters();
      p.setValue("ms2_model", ms2_model_path);
      p.setValue("rt_model", rt_model_path);
      p.setValue("nce", 28.0);
      p.setValue("rt_model_type", "linear");
      r.setParameters(p);
      PeakMap exp;
      r.annotate(exp, prot, peps);

      TEST_EQUAL(prot[0].getSearchParameters().metaValueExists("extra_features"), true)
      TEST_EQUAL(prot[0].metaValueExists("peptdeep_nce"), true)
      TEST_REAL_SIMILAR(double(prot[0].getMetaValue("peptdeep_nce")), 28.0)
    }
  }
}
END_SECTION

START_SECTION([EXTRA] a matching peptide scores a higher cosine than a mismatched one)
{
  if (!File::exists(ms2_model_path) || !File::exists(rt_model_path))
  {
    STATUS("PeptDeep ONNX models not found next to the test; skipping the discrimination section.")
  }
  else
  {
    // Give both hits the annotations of the SAME observed spectrum. Only the first hit's
    // sequence produced it, so its prediction should agree with it better than the other's.
    // This is what the feature exists to do; if it fails, the ion mapping is wrong.
    const std::string observed_seq = "SAMPLERPEPTIDEK";
    const std::vector<std::pair<std::string, double>> peaks =
      {{"y2", 800.0}, {"y3", 950.0}, {"y4", 700.0}, {"y5", 500.0},
       {"b2", 300.0}, {"b3", 450.0}, {"b4", 260.0}};

    PeptideIdentificationList peps;
    peps.push_back(makeId_("run_A", 300.0, makeHit_(observed_seq, 2, 20.0, peaks)));
    peps.push_back(makeId_("run_A", 300.0, makeHit_("KEDITPEPRELPMAS", 2, 19.0, peaks)));
    // A few more so the run has enough points to calibrate at all.
    const std::vector<std::string> filler = {"PEPTIDEK", "TESTPEPTIDER", "ELVISLIVESK", "AGGDLSTVEK"};
    for (Size i = 0; i < filler.size(); ++i)
    {
      peps.push_back(makeId_("run_A", 400.0 + 50.0 * i, makeHit_(filler[i], 2, 18.0 - i, peaks)));
    }

    std::vector<ProteinIdentification> prot(1);
    prot[0].setIdentifier("run_A");

    PeptDeepRescoring r;
    Param p = r.getParameters();
    p.setValue("ms2_model", ms2_model_path);
    p.setValue("rt_model", rt_model_path);
    p.setValue("nce", 30.0);
    p.setValue("rt_model_type", "linear");
    r.setParameters(p);

    PeakMap exp;
    r.annotate(exp, prot, peps);

    const double matched = peps[0].getHits()[0].getMetaValue(Constants::UserParam::MS2_COSINE);
    const double mismatched = peps[1].getHits()[0].getMetaValue(Constants::UserParam::MS2_COSINE);
    TEST_EQUAL(matched > mismatched, true)
  }
}
END_SECTION

/////////////////////////////////////////////////////////////
END_TEST
