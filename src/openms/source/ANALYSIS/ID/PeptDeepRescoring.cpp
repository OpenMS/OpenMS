// Copyright (c) 2002-present, OpenMS Team -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------

#include <OpenMS/ANALYSIS/ID/PeptDeepRescoring.h>

#include <OpenMS/ANALYSIS/MAPMATCHING/TransformationModelBSpline.h>
#include <OpenMS/ANALYSIS/MAPMATCHING/TransformationModelLinear.h>
#include <OpenMS/ANALYSIS/MAPMATCHING/TransformationModelLowess.h>
#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/KERNEL/MSSpectrum.h>
#include <OpenMS/METADATA/PeptideHit.h>
#include <OpenMS/METADATA/PeptideIdentificationList.h>
#include <OpenMS/METADATA/Precursor.h>
#include <OpenMS/METADATA/ProteinIdentification.h>
#include <OpenMS/ML/PEPTDEEP/PeptDeepMS2Inference.h>
#include <OpenMS/ML/PEPTDEEP/PeptDeepRTInference.h>
#include <OpenMS/ML/PEPTDEEP/PeptDeepUtils.h>
#include <OpenMS/SYSTEM/File.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <numeric>
#include <optional>
#include <string>
#include <string_view>
#include <tuple>
#include <vector>

namespace
{
  using namespace OpenMS;

  /// (ion type, charge, ordinal) -> intensity
  using IonMap = std::map<std::tuple<char, int, int>, double>;

  /// Observed fragment intensities from a hit's peak annotations.
  IonMap observedIons_(const PeptideHit& hit)
  {
    IonMap out;
    for (const PeptideHit::PeakAnnotation& pa : hit.getPeakAnnotations())
    {
      const std::string& ann = pa.annotation;
      // Annotations look like "y5+", "b12++"; take the leading ion letter and its ordinal.
      Size i = 0;
      while (i < ann.size() && !(ann[i] >= 'a' && ann[i] <= 'z')) { ++i; }
      if (i >= ann.size()) { continue; }
      const char type = ann[i];
      if (type != 'a' && type != 'b' && type != 'c' && type != 'x' && type != 'y' && type != 'z') { continue; }
      Size j = i + 1;
      int ordinal = 0;
      while (j < ann.size() && ann[j] >= '0' && ann[j] <= '9') { ordinal = ordinal * 10 + (ann[j] - '0'); ++j; }
      if (ordinal == 0) { continue; }
      const int z = pa.charge > 0 ? pa.charge : 1;
      out[std::make_tuple(type, z, ordinal)] += pa.intensity;
    }
    return out;
  }

  /// Predicted b/y intensities, keyed like observedIons_() (the layout of the prediction:
  /// PeptDeepMS2Inference::ionIndex(), with @p channels values per cleavage position): of the fragment charges a
  /// precursor of charge @p precursor_charge has (PeptDeepMS2Inference::maxFragmentCharge(); peptdeep's libraries and
  /// spectrum matching mask the others, although its rescoring features use all channels: like a masked spectral
  /// angle, the other charges are left out on both sides). Ions predicted at (about) 0 are kept: an observed peak
  /// where the model predicts none is evidence against the match.
  IonMap predictedIons_(const std::vector<float>& flat, Size pep_len, Size channels, int precursor_charge)
  {
    IonMap out;
    const int max_z = PeptDeepMS2Inference::maxFragmentCharge(precursor_charge);
    for (Size ordinal = 1; ordinal < pep_len; ++ordinal)
    {
      for (const char type : {'b', 'y'})
      {
        for (int z = 1; z <= max_z; ++z)
        {
          const Size i = PeptDeepMS2Inference::ionIndex(pep_len, type, ordinal, z, channels);
          if (i < flat.size()) { out[std::make_tuple(type, z, static_cast<int>(ordinal))] = flat[i]; }
        }
      }
    }
    return out;
  }

  /// The values per cleavage position of the prediction @p flat of a peptide of @p length residues
  Size ionChannels_(const std::vector<float>& flat, Size length)
  {
    const Size channels = (length > 1 && !flat.empty()) ? flat.size() / (length - 1) : PeptDeepMS2Inference::ION_CHANNELS;
    return channels == 0 ? PeptDeepMS2Inference::ION_CHANNELS : channels;
  }

  struct Similarity
  {
    double cosine = 0.0;
    double spectral_angle = 0.0;
    double pearson = 0.0;
    double frac_found = 0.0;
  };

  /// Agreement between predicted and observed intensities over the predicted ion set.
  /// Predicted ions that were never matched enter with an observed intensity of 0.
  Similarity similarity_(const IonMap& pred, const IonMap& obs, int min_ordinal, Size pep_len,
                         double strong_fraction)
  {
    std::vector<double> p, o;
    p.reserve(pred.size()); o.reserve(pred.size());
    for (const auto& [key, pv] : pred)
    {
      const int ordinal = std::get<2>(key);
      if (ordinal < min_ordinal || ordinal > static_cast<int>(pep_len) - 1) { continue; }
      p.push_back(pv);
      const auto it = obs.find(key);
      o.push_back(it == obs.end() ? 0.0 : it->second);
    }
    Similarity s;
    if (p.empty()) { return s; }

    const double sum_p = std::accumulate(p.begin(), p.end(), 0.0);
    const double sum_o = std::accumulate(o.begin(), o.end(), 0.0);
    if (sum_p <= 0.0 || sum_o <= 0.0) { return s; }

    double dot = 0.0, np2 = 0.0, no2 = 0.0;
    for (Size i = 0; i < p.size(); ++i) { dot += p[i] * o[i]; np2 += p[i] * p[i]; no2 += o[i] * o[i]; }
    if (np2 <= 0.0 || no2 <= 0.0) { return s; }
    s.cosine = std::clamp(dot / (std::sqrt(np2) * std::sqrt(no2)), -1.0, 1.0);
    s.spectral_angle = 1.0 - 2.0 * std::acos(s.cosine) / Constants::PI;

    const double mp = sum_p / p.size(), mo = sum_o / o.size();
    double cov = 0.0, vp = 0.0, vo = 0.0;
    for (Size i = 0; i < p.size(); ++i)
    {
      cov += (p[i] - mp) * (o[i] - mo);
      vp += (p[i] - mp) * (p[i] - mp);
      vo += (o[i] - mo) * (o[i] - mo);
    }
    s.pearson = (vp > 0.0 && vo > 0.0) ? std::clamp(cov / std::sqrt(vp * vo), -1.0, 1.0) : 0.0;

    const double peak = *std::max_element(p.begin(), p.end());
    Size strong = 0, strong_found = 0;
    for (Size i = 0; i < p.size(); ++i)
    {
      if (p[i] > strong_fraction * peak) { ++strong; if (o[i] > 0.0) { ++strong_found; } }
    }
    s.frac_found = strong > 0 ? static_cast<double>(strong_found) / static_cast<double>(strong) : 0.0;
    return s;
  }

}

namespace OpenMS
{
  PeptDeepRescoring::PeptDeepRescoring() :
    DefaultParamHandler("PeptDeepRescoring")
  {
    defaults_.setValue("ms2_model", "", "Path to the PeptDeep MS2 fragment-intensity ONNX model. Required.");
    defaults_.setValue("rt_model", "", "Path to the PeptDeep retention-time ONNX model. Required.");

    defaults_.setValue("instrument", "QE", "Instrument class passed to the MS2 model. An instrument that is not in this list is best approximated by the closest one that is; the automatic NCE calibration absorbs some of the difference.");
    // Taken from the model rather than restated: these are peptdeep's names, in peptdeep's order.
    std::vector<std::string> instrument_names;
    instrument_names.reserve(ML::ALPHAPEPTDEEP_INSTRUMENTS.size());
    for (const std::string_view name : ML::ALPHAPEPTDEEP_INSTRUMENTS) { instrument_names.emplace_back(name); }
    defaults_.setValidStrings("instrument", instrument_names);

    defaults_.setValue("nce", -1.0, "Normalised collision energy for the MS2 model. Negative selects it automatically: a grid centred on the collision energy recorded in the spectra is scored on a sample of confident PSMs and the best is kept. The instrument's own value is only a starting point -- the model's NCE scale does not coincide with it.");
    defaults_.setValue("nce_grid_halfwidth", 6.0, "Half-width of the automatic NCE search grid around its centre.", {"advanced"});
    defaults_.setMinFloat("nce_grid_halfwidth", 0.0);
    defaults_.setValue("nce_grid_step", 2.0, "Step size of the automatic NCE search grid.", {"advanced"});
    defaults_.setMinFloat("nce_grid_step", 0.1);
    defaults_.setValue("nce_fallback", 30.0, "NCE grid centre used when the spectra do not record a collision energy.", {"advanced"});
    defaults_.setValue("nce_sample_size", 2000, "Number of confident PSMs scored per candidate NCE.", {"advanced"});
    defaults_.setMinInt("nce_sample_size", 50);

    defaults_.setValue("calibration_quantile", 0.5, "Fraction of the calibration candidates (the best-scoring hit of each spectrum, if it is not a decoy), ranked by search score, held out of the calibration sets. 0.5 fits on the better-scoring half. Selection uses the search score rather than spectral similarity, so the RT feature stays independent of the MS2 features.", {"advanced"});
    defaults_.setMinFloat("calibration_quantile", 0.0);
    defaults_.setMaxFloat("calibration_quantile", 0.99);

    defaults_.setValue("rt_model_type", "b_spline", "Model mapping predicted onto observed retention time.");
    defaults_.setValidStrings("rt_model_type", {"b_spline", "lowess", "linear"});
    defaults_.setValue("rt_num_nodes", 5, "Number of B-spline nodes for the retention-time calibration. Fewer means smoother; an over-flexible fit tracks the calibration set instead of the gradient.", {"advanced"});
    defaults_.setMinInt("rt_num_nodes", 2);

    defaults_.setValue("ms2_min_ordinal", 1, "Ignore predicted fragments below this ordinal.", {"advanced"});
    defaults_.setMinInt("ms2_min_ordinal", 1);
    defaults_.setValue("ms2_strong_fraction", 0.05, "An ion counts as confidently predicted, for ms2_frac_pred_found, above this fraction of the peptide's most intense predicted ion.", {"advanced"});
    defaults_.setMinFloat("ms2_strong_fraction", 0.0);
    defaults_.setMaxFloat("ms2_strong_fraction", 1.0);

    defaults_.setValue("batch_size", 64, "Peptides per ONNX inference call. The calls run side by side, one per thread (see 'threads'): small ones keep the threads evenly busy and the memory low.", {"advanced"});
    defaults_.setMinInt("batch_size", 1);
    defaults_.setValue("threads", 4, "Threads of the predictions: the model runs (one per batch of peptides of one length) run side by side, each on one thread.", {"advanced"});
    defaults_.setMinInt("threads", 1);

    defaultsToParam_();
  }

  PeptDeepRescoring::~PeptDeepRescoring() = default;

  void PeptDeepRescoring::updateMembers_()
  {
    ms2_model_ = param_.getValue("ms2_model").toString();
    rt_model_ = param_.getValue("rt_model").toString();
    instrument_ = param_.getValue("instrument").toString();
    nce_ = param_.getValue("nce");
    nce_grid_halfwidth_ = param_.getValue("nce_grid_halfwidth");
    nce_grid_step_ = param_.getValue("nce_grid_step");
    nce_fallback_ = param_.getValue("nce_fallback");
    nce_sample_size_ = static_cast<Size>((int)param_.getValue("nce_sample_size"));
    calibration_quantile_ = param_.getValue("calibration_quantile");
    rt_model_type_ = param_.getValue("rt_model_type").toString();
    rt_num_nodes_ = static_cast<Size>((int)param_.getValue("rt_num_nodes"));
    ms2_min_ordinal_ = (int)param_.getValue("ms2_min_ordinal");
    ms2_strong_fraction_ = param_.getValue("ms2_strong_fraction");
    batch_size_ = static_cast<Size>((int)param_.getValue("batch_size"));
    threads_ = (int)param_.getValue("threads");
  }

  StringList PeptDeepRescoring::featureNames()
  {
    return {Constants::UserParam::MS2_COSINE,
            Constants::UserParam::MS2_SPECTRAL_ANGLE,
            Constants::UserParam::MS2_PEARSON,
            Constants::UserParam::MS2_FRAC_PRED_FOUND,
            Constants::UserParam::RT_ABS_ERROR};
  }

  double PeptDeepRescoring::getUsedNCE() const { return used_nce_; }

  double PeptDeepRescoring::getRTCalibrationError() const { return rt_calibration_error_; }

  Size PeptDeepRescoring::getNumPSMs() const { return num_psms_; }

  Size PeptDeepRescoring::getNumPredictedPSMs() const { return num_predicted_psms_; }

  PeptDeepRescoring::PSMRows PeptDeepRescoring::gatherPSMs_(const PeptideIdentificationList& peptide_ids)
  {
    // ---- gather the PSMs, and the distinct (sequence, charge) pairs to predict ----
    PSMRows psms;
    std::map<std::pair<std::string, int>, Size> seen;
    // Counted per run, not per file: a merged input where one run carries peak
    // annotations and another does not would otherwise pass the global check below and
    // leave the unannotated run with four MS2 features that are silently zero for every
    // one of its PSMs -- a constant block that Percolator reads as a run separator.
    std::map<std::string, Size> annotated_by_run;
    // Runs are calibrated separately, so keep their rows apart (PSMRows::rows_by_run). std::map
    // keeps the order stable, which keeps the log output reproducible.

    for (Size pi = 0; pi < peptide_ids.size(); ++pi)
    {
      const std::vector<PeptideHit>& hits = peptide_ids[pi].getHits();
      // Only a spectrum's best hit can calibrate, and only if it is not a decoy: the other
      // hits are wrong for every spectrum that has a correct best hit.
      const bool higher_better = peptide_ids[pi].isHigherScoreBetter();
      Size best = 0;
      for (Size h = 1; h < hits.size(); ++h)
      {
        if (higher_better ? hits[h].getScore() > hits[best].getScore() : hits[h].getScore() < hits[best].getScore()) { best = h; }
      }
      for (Size h = 0; h < hits.size(); ++h)
      {
        const AASequence& seq = hits[h].getSequence();
        if (seq.empty()) { continue; }
        const std::string& run_id = peptide_ids[pi].getIdentifier();
        annotated_by_run.try_emplace(run_id, 0);
        if (!hits[h].getPeakAnnotations().empty()) { ++annotated_by_run[run_id]; }
        const std::string str = seq.toString();
        int z = hits[h].getCharge();
        if (z <= 0) { z = 2; }
        const auto key = std::make_pair(str, z);
        auto it = seen.find(key);
        if (it == seen.end())
        {
          it = seen.emplace(key, psms.uniq_seq.size()).first;
          psms.uniq_seq.push_back(str);
          psms.uniq_charge.push_back(static_cast<float>(z));
        }
        // The run identifier is what keeps NCE and RT calibration per-run, so it has to
        // still distinguish the runs by the time we get here -- see the note on annotate().
        psms.rows_by_run[peptide_ids[pi].getIdentifier()].push_back(psms.rows.size());
        psms.rows.push_back(Row{pi, h, seq.size(), it->second, hits[h].getScore(), h == best && !hits[h].isDecoy()});
      }
    }
    if (psms.rows.empty()) { return psms; }

    StringList unannotated_runs;
    for (const auto& [run_id, n] : annotated_by_run)
    {
      if (n == 0) { unannotated_runs.push_back(run_id); }
    }
    if (unannotated_runs.size() == annotated_by_run.size())
    {
      throw Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
        "No PSM carries peak annotations, so every MS2 feature would be zero. Re-run the "
        "search with fragment annotation enabled (ProSE: annotate:PSM contains 'ALL' or "
        "'fragment_annotation').");
    }
    if (!unannotated_runs.empty())
    {
      // Some runs are annotated and some are not. Say so rather than emitting a block of
      // zeros that looks like a real measurement: those runs' MS2 features carry no
      // information, and pooling them with annotated runs biases the rescoring.
      OPENMS_LOG_WARN << "[PeptDeepRescoring] no peak annotations in "
                      << unannotated_runs.size() << " of " << annotated_by_run.size()
                      << " identification runs (" << ListUtils::concatenate(unannotated_runs, ", ")
                      << "); their MS2 features will be zero for every PSM while other runs carry "
                         "real values. Re-run the search with fragment annotation enabled for all "
                         "runs, or rescore the runs separately." << '\n';
    }
    return psms;
  }

  std::map<std::string, double> PeptDeepRescoring::collisionEnergies_(const PeakMap& spectra)
  {
    // Collision energy per spectrum, keyed by native ID so each run can pick out its
    // own spectra. Built once; the PeakMap is not otherwise needed.
    //
    // Native IDs are unique within a run, not across runs -- scan numbering restarts
    // per file -- so a PeakMap spanning several runs can hold the same ID twice. Where
    // two such spectra disagree on the collision energy, or only one of them has one
    // (e.g. HCD in one run and ETD in the other), there is no way to tell which run a
    // PSM's reference meant, so the entry is dropped rather than resolved arbitrarily;
    // those runs then fall back to the median over everything observed.
    std::map<std::string, std::optional<double>> recorded;
    std::set<std::string> ambiguous_ids;
    for (const MSSpectrum& sp : spectra)
    {
      if (sp.getMSLevel() != 2 || sp.getPrecursors().empty()) { continue; }
      const Precursor& prec = sp.getPrecursors()[0];
      // Prefer an energy that is recorded as NCE. Converters such as ThermoRawFileParser and msconvert
      // write the NCE of Thermo instruments as "collision energy" (in eV), so take that otherwise.
      const char* energy = prec.metaValueExists("normalized collision energy") ? "normalized collision energy" : "collision energy";
      std::optional<double> ce;
      if (prec.metaValueExists(energy))
      {
        // Values that cannot be an energy (0, NaN, or huge ones that the NCE grid could not step through) count as none.
        const double value = static_cast<double>(prec.getMetaValue(energy));
        if (value > 0.0 && value < 1000.0) { ce = value; }
      }
      const auto [it, inserted] = recorded.emplace(sp.getNativeID(), ce);
      if (!inserted && (it->second.has_value() != ce.has_value() || (ce && std::abs(*it->second - *ce) > 1e-6)))
      {
        ambiguous_ids.insert(sp.getNativeID());
      }
    }
    std::map<std::string, double> collision_energies;
    for (const auto& [id, ce] : recorded)
    {
      if (ce && ambiguous_ids.count(id) == 0) { collision_energies.emplace(id, *ce); }
    }
    if (!ambiguous_ids.empty())
    {
      OPENMS_LOG_WARN << "[PeptDeepRescoring] " << ambiguous_ids.size()
                      << " spectrum identifiers occur more than once with differing collision "
                         "energies; those spectra are excluded from collision-energy selection." << '\n';
    }
    return collision_energies;
  }

  void PeptDeepRescoring::storeNCE_(std::vector<ProteinIdentification>& protein_ids, const std::map<std::string, double>& nce_by_run)
  {
    if (nce_by_run.empty()) { return; }
    bool any_matched = false;
    for (ProteinIdentification& prot : protein_ids)
    {
      const auto it = nce_by_run.find(prot.getIdentifier());
      if (it == nce_by_run.end()) { continue; }
      any_matched = true;
      prot.setMetaValue(NCE_META_VALUE, it->second);
    }
    if (!any_matched && !protein_ids.empty())
    {
      // The runs are all folded onto the first entry (see annotate()), so a single NCE can
      // only stand for them if they agree (always so for a fixed 'nce'); otherwise record
      // none rather than an arbitrary run's.
      const double first_nce = nce_by_run.begin()->second;
      if (std::all_of(nce_by_run.begin(), nce_by_run.end(),
                      [&](const auto& kv) { return kv.second == first_nce; }))
      {
        protein_ids[0].setMetaValue(NCE_META_VALUE, first_nce);
      }
    }
  }

  bool PeptDeepRescoring::startCall_(const PeptideIdentificationList& peptide_ids, const StringList& models, const std::string& what)
  {
    // Diagnostics describe the call that is about to happen, not the previous one.
    used_nce_ = -1.0;
    rt_calibration_error_ = -1.0;
    num_psms_ = 0;
    num_predicted_psms_ = 0;
    for (const PeptideIdentification& pid : peptide_ids) { num_psms_ += pid.getHits().size(); }

    for (const std::string& m : models)
    {
      if (m.empty())
      {
        throw Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, what);
      }
    }
    for (const std::string& m : models)
    {
      if (!File::exists(m))
      {
        throw Exception::FileNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, m);
      }
    }
    return !peptide_ids.empty();
  }

  void PeptDeepRescoring::annotate(const PeakMap& spectra,
                                   std::vector<ProteinIdentification>& protein_ids,
                                   PeptideIdentificationList& peptide_ids)
  {
    if (!startCall_(peptide_ids, {ms2_model_, rt_model_}, "PeptDeepRescoring needs both 'ms2_model' and 'rt_model' to be set.")) { return; }

    const PSMRows psms = gatherPSMs_(peptide_ids);
    if (psms.rows.empty()) { return; }
    const std::vector<Row>& rows = psms.rows;
    const std::map<std::string, std::vector<Size>>& rows_by_run = psms.rows_by_run;
    const std::map<std::string, double> collision_energies = collisionEnergies_(spectra);

    // Loading a model is expensive, so both sessions are created once and reused by
    // every run.
    PeptDeepMS2Inference ms2(ms2_model_, threads_, batch_size_);
    PeptDeepRTInference rt(rt_model_, threads_, batch_size_);

    if (rows_by_run.size() > 1)
    {
      OPENMS_LOG_INFO << "[PeptDeepRescoring] " << rows_by_run.size()
                      << " identification runs; calibrating each separately." << std::endl;
    }
    // The NCE each run's predictions used, recorded on the run below. used_nce_ only
    // keeps the last one.
    std::map<std::string, double> nce_by_run;
    for (const auto& [run_id, run_rows] : rows_by_run)
    {
      // Score orientation is a property of the run, not of the container: a merged file
      // can hold runs from engines that disagree on it, and picking the wrong direction
      // would calibrate on the *worst* PSMs.
      const bool higher_better = peptide_ids[rows[run_rows.front()].pi].isHigherScoreBetter();
      annotateRun_(run_id, collision_energies, peptide_ids, psms, run_rows, higher_better, ms2, rt);
      nce_by_run[run_id] = used_nce_;
    }

    // ---- register the features for rescoring, per run ----
    // Each PeptideIdentification names its run, so the features belong on that run's
    // ProteinIdentification rather than unconditionally on the first one.
    StringList names = featureNames();
    bool any_matched = false;
    for (ProteinIdentification& prot : protein_ids)
    {
      if (rows_by_run.find(prot.getIdentifier()) == rows_by_run.end()) { continue; }
      any_matched = true;
      ProteinIdentification::SearchParameters sp = prot.getSearchParameters();
      StringList features = sp.metaValueExists("extra_features")
        ? ListUtils::create<std::string>(sp.getMetaValue("extra_features").toString(), ',')
        : StringList();
      for (const std::string& f : names)
      {
        if (std::find(features.begin(), features.end(), f) == features.end()) { features.push_back(f); }
      }
      sp.setMetaValue("extra_features", ListUtils::concatenate(features, ","));
      prot.setSearchParameters(sp);
    }
    if (!any_matched && !protein_ids.empty())
    {
      // Identifiers do not line up (e.g. hand-assembled input): fall back to the first
      // run rather than silently dropping the features.
      ProteinIdentification::SearchParameters sp = protein_ids[0].getSearchParameters();
      StringList features = sp.metaValueExists("extra_features")
        ? ListUtils::create<std::string>(sp.getMetaValue("extra_features").toString(), ',')
        : StringList();
      for (const std::string& f : names)
      {
        if (std::find(features.begin(), features.end(), f) == features.end()) { features.push_back(f); }
      }
      sp.setMetaValue("extra_features", ListUtils::concatenate(features, ","));
      protein_ids[0].setSearchParameters(sp);
    }
    // The NCE of each run, on the run (on the first one, as the features, if no identifier matches)
    storeNCE_(protein_ids, nce_by_run);

    // Stable, machine-checkable summary (pipelines such as quantms grep for it).
    OPENMS_LOG_INFO << "[PeptDeepRescoring] Predicted features added: " << num_predicted_psms_
                    << " / " << num_psms_ << " PSMs (" << ListUtils::concatenate(names, ", ")
                    << "), NCE=" << used_nce_ << std::endl;
  }

  void PeptDeepRescoring::selectNCE(const PeakMap& spectra,
                                    std::vector<ProteinIdentification>& protein_ids,
                                    const PeptideIdentificationList& peptide_ids)
  {
    if (!startCall_(peptide_ids, {ms2_model_}, "PeptDeepRescoring::selectNCE() needs 'ms2_model' to be set.")) { return; }
    PeptDeepMS2Inference ms2(ms2_model_, threads_, batch_size_);
    selectNCE_(spectra, protein_ids, peptide_ids, ms2);
  }

  void PeptDeepRescoring::selectNCE(const PeakMap& spectra,
                                    std::vector<ProteinIdentification>& protein_ids,
                                    const PeptideIdentificationList& peptide_ids,
                                    PeptDeepMS2Inference& ms2_inference)
  {
    if (!startCall_(peptide_ids, {}, "")) { return; }
    selectNCE_(spectra, protein_ids, peptide_ids, ms2_inference);
  }

  void PeptDeepRescoring::selectNCE_(const PeakMap& spectra,
                                     std::vector<ProteinIdentification>& protein_ids,
                                     const PeptideIdentificationList& peptide_ids,
                                     PeptDeepMS2Inference& ms2)
  {
    const PSMRows psms = gatherPSMs_(peptide_ids);
    if (psms.rows.empty()) { return; }
    const std::map<std::string, double> collision_energies = collisionEnergies_(spectra);
    std::map<std::string, double> nce_by_run;
    for (const auto& [run_id, run_rows] : psms.rows_by_run)
    {
      const bool higher_better = peptide_ids[psms.rows[run_rows.front()].pi].isHigherScoreBetter();
      const std::vector<Size> confident = confidentRows_(psms.rows, run_rows, higher_better);
      double centre = 0.0, median_cosine = 0.0;
      used_nce_ = selectRunNCE_(collision_energies, peptide_ids, psms, run_rows, confident, ms2, centre, median_cosine);
      nce_by_run[run_id] = used_nce_;
    }
    storeNCE_(protein_ids, nce_by_run);
  }

  std::vector<Size> PeptDeepRescoring::confidentRows_(const std::vector<Row>& rows, const std::vector<Size>& run_rows,
                                                      bool higher_better) const
  {
    // Confident PSMs of this run, used both to score NCE candidates and to fit the RT
    // calibration. Ranking by search score keeps this independent of the MS2 features.
    std::vector<Size> by_score;
    for (Size i : run_rows)
    {
      if (rows[i].calibration_candidate) { by_score.push_back(i); }
    }
    if (by_score.empty()) { by_score = run_rows; } // e.g. a run holding only decoy hits
    std::sort(by_score.begin(), by_score.end(), [&](Size a, Size b)
      { return higher_better ? rows[a].score > rows[b].score : rows[a].score < rows[b].score; });
    const Size n_conf = std::max<Size>(1, static_cast<Size>(by_score.size() * (1.0 - calibration_quantile_)));
    return std::vector<Size>(by_score.begin(), by_score.begin() + std::min(n_conf, by_score.size()));
  }

  double PeptDeepRescoring::selectRunNCE_(const std::map<std::string, double>& collision_energies,
                                          const PeptideIdentificationList& peptide_ids,
                                          const PSMRows& psms,
                                          const std::vector<Size>& run_rows,
                                          const std::vector<Size>& confident,
                                          PeptDeepMS2Inference& ms2,
                                          double& centre,
                                          double& median_cosine)
  {
    const std::vector<Row>& rows = psms.rows;
    const std::vector<std::string>& uniq_seq = psms.uniq_seq;
    const std::vector<float>& uniq_charge = psms.uniq_charge;
    double nce = nce_;
    if (nce > 0.0) { return nce; }

    const int64_t instrument = ML::instrumentIndex(instrument_);
    // Centre the grid on what the instrument recorded for *this run's* spectra.
    // Runs acquired at different collision energies otherwise share a grid that can
    // exclude one of their optima.
    std::vector<double> ces;
    for (Size i : run_rows)
    {
      const auto it = collision_energies.find(peptide_ids[rows[i].pi].getSpectrumReference());
      if (it != collision_energies.end()) { ces.push_back(it->second); }
    }
    if (ces.empty())
    {
      // No usable spectrum references (older files, or identifications not linked to
      // these spectra): fall back to every collision energy we saw.
      for (const auto& [ref, ce] : collision_energies) { (void)ref; ces.push_back(ce); }
    }
    centre = nce_fallback_;
    if (!ces.empty())
    {
      std::nth_element(ces.begin(), ces.begin() + ces.size() / 2, ces.end());
      centre = ces[ces.size() / 2];
    }

    std::vector<double> grid;
    for (double x = centre - nce_grid_halfwidth_; x <= centre + nce_grid_halfwidth_ + 1e-9; x += nce_grid_step_)
    {
      if (x > 0.0) { grid.push_back(x); }
    }
    if (grid.empty()) { grid.push_back(centre); }

    // Sample only from the confident set, so the selected NCE follows the same
    // calibration_quantile as the retention-time fit.
    std::vector<Size> sample(confident.begin(),
                             confident.begin() + std::min(nce_sample_size_, confident.size()));
    // Each peptide (with its charge) of the sample is predicted once per candidate energy, as
    // those of the run are in annotateRun_(), however many of the sampled PSMs identify it.
    // Predicted PSM by PSM, a sample that repeats its peptides took several times the
    // inference, in larger batches.
    std::vector<std::string> s_seq;
    std::vector<float> s_charge;
    std::vector<Size> s_pred; // position of the prediction for sample[k]
    constexpr Size not_predicted = std::numeric_limits<Size>::max();
    std::vector<Size> s_pos(uniq_seq.size(), not_predicted); // key -> position in s_seq
    // The observed spectrum does not depend on the candidate energy, so parse the peak
    // annotations once here rather than once per grid point.
    std::vector<IonMap> s_obs;
    s_pred.reserve(sample.size()); s_obs.reserve(sample.size());
    for (Size i : sample)
    {
      Size& pos = s_pos[rows[i].key];
      if (pos == not_predicted)
      {
        pos = s_seq.size();
        s_seq.push_back(uniq_seq[rows[i].key]);
        s_charge.push_back(uniq_charge[rows[i].key]);
      }
      s_pred.push_back(pos);
      s_obs.push_back(observedIons_(peptide_ids[rows[i].pi].getHits()[rows[i].hit]));
    }

    double best_median = -1.0;
    nce = centre;
    startProgress(0, grid.size(), "Selecting collision energy...");
    Size done = 0;
    for (double cand : grid)
    {
      const std::vector<float> s_nce(s_seq.size(), static_cast<float>(cand));
      const std::vector<int64_t> s_inst(s_seq.size(), instrument);
      const std::vector<std::vector<float>> pred = ms2.predictMS2(s_seq, s_charge, s_nce, s_inst);

      std::vector<double> cosines;
      cosines.reserve(sample.size());
      for (Size k = 0; k < sample.size(); ++k)
      {
        const Row& r = rows[sample[k]];
        const std::vector<float>& p = pred[s_pred[k]];
        cosines.push_back(similarity_(predictedIons_(p, r.len, ionChannels_(p, r.len), static_cast<int>(s_charge[s_pred[k]])),
                                      s_obs[k], ms2_min_ordinal_, r.len, ms2_strong_fraction_).cosine);
      }
      std::nth_element(cosines.begin(), cosines.begin() + cosines.size() / 2, cosines.end());
      const double med = cosines[cosines.size() / 2];
      OPENMS_LOG_DEBUG << "[PeptDeepRescoring] NCE " << cand << " -> median cosine " << med << '\n';
      if (med > best_median) { best_median = med; nce = cand; }
      setProgress(++done);
    }
    endProgress();
    median_cosine = best_median;
    return nce;
  }

  void PeptDeepRescoring::annotateRun_(const std::string& run_id,
                                       const std::map<std::string, double>& collision_energies,
                                       PeptideIdentificationList& peptide_ids,
                                       const PSMRows& psms,
                                       const std::vector<Size>& run_rows,
                                       bool higher_better,
                                       PeptDeepMS2Inference& ms2,
                                       PeptDeepRTInference& rt)
  {
    if (run_rows.empty()) { return; }
    const std::vector<Row>& rows = psms.rows;
    const std::vector<std::string>& uniq_seq = psms.uniq_seq;
    const std::vector<float>& uniq_charge = psms.uniq_charge;

    // Confident PSMs of this run, used both to score NCE candidates and to fit the RT
    // calibration.
    const std::vector<Size> confident = confidentRows_(rows, run_rows, higher_better);

    const int64_t instrument = ML::instrumentIndex(instrument_);

    // ---- normalised collision energy ----
    double centre = 0.0, best_median = -1.0;
    const double nce = selectRunNCE_(collision_energies, peptide_ids, psms, run_rows, confident, ms2, centre, best_median);
    if (nce_ <= 0.0)
    {
      OPENMS_LOG_INFO << "[PeptDeepRescoring] run '" << run_id << "': NCE " << nce
                      << " selected from a grid centred on " << centre
                      << " (median cosine " << best_median << ")" << std::endl;
    }
    used_nce_ = nce;

    // ---- predictions for this run's distinct peptides ----
    std::vector<Size> keys;
    keys.reserve(run_rows.size());
    for (Size i : run_rows) { keys.push_back(rows[i].key); }
    std::sort(keys.begin(), keys.end());
    keys.erase(std::unique(keys.begin(), keys.end()), keys.end());
    std::map<Size, Size> key_pos;
    std::vector<std::string> seqs;
    std::vector<float> charges;
    seqs.reserve(keys.size()); charges.reserve(keys.size());
    for (Size k : keys) { key_pos[k] = seqs.size(); seqs.push_back(uniq_seq[k]); charges.push_back(uniq_charge[k]); }

    startProgress(0, 2, "Predicting fragment intensities and retention times...");
    const std::vector<float> nces(seqs.size(), static_cast<float>(nce));
    const std::vector<int64_t> instruments(seqs.size(), instrument);
    const std::vector<std::vector<float>> ms2_pred = ms2.predictMS2(seqs, charges, nces, instruments);
    setProgress(1);
    const std::vector<float> rt_pred = rt.predictRT(seqs);
    setProgress(2);
    endProgress();

    // ---- MS2 agreement ----
    std::map<Size, Similarity> sims;
    for (Size i : run_rows)
    {
      const Row& r = rows[i];
      const std::vector<float>& pred = ms2_pred[key_pos[r.key]];
      const PeptideHit& hit = peptide_ids[r.pi].getHits()[r.hit];
      sims[i] = similarity_(predictedIons_(pred, r.len, ionChannels_(pred, r.len), static_cast<int>(charges[key_pos[r.key]])),
                            observedIons_(hit),
                            ms2_min_ordinal_, r.len, ms2_strong_fraction_);
    }

    // ---- retention time calibration ----
    // Predicted RT is in the model's own units; map it onto this run's gradient before
    // taking a residual, otherwise the feature measures the unit mismatch.
    TransformationModel::DataPoints points;
    points.reserve(confident.size());
    for (Size i : confident)
    {
      points.emplace_back(static_cast<double>(rt_pred[key_pos[rows[i].key]]), peptide_ids[rows[i].pi].getRT());
    }

    std::map<Size, double> rt_err;
    if (points.size() >= 4)
    {
      std::unique_ptr<TransformationModel> model;
      Param mp;
      try
      {
        if (rt_model_type_ == "b_spline")
        {
          TransformationModelBSpline::getDefaultParameters(mp);
          mp.setValue("num_nodes", static_cast<int>(rt_num_nodes_));
          model = std::make_unique<TransformationModelBSpline>(points, mp);
        }
        else if (rt_model_type_ == "lowess")
        {
          TransformationModelLowess::getDefaultParameters(mp);
          model = std::make_unique<TransformationModelLowess>(points, mp);
        }
        else
        {
          TransformationModelLinear::getDefaultParameters(mp);
          model = std::make_unique<TransformationModelLinear>(points, mp);
        }
      }
      catch (Exception::BaseException& e)
      {
        OPENMS_LOG_WARN << "[PeptDeepRescoring] retention-time calibration (" << rt_model_type_
                        << ") failed (" << e.getName() << "); falling back to a linear fit." << '\n';
        model.reset();
      }
      if (!model)
      {
        Param lp;
        TransformationModelLinear::getDefaultParameters(lp);
        model = std::make_unique<TransformationModelLinear>(points, lp);
      }

      for (Size i : run_rows)
      {
        const double fitted = model->evaluate(static_cast<double>(rt_pred[key_pos[rows[i].key]]));
        rt_err[i] = std::abs(peptide_ids[rows[i].pi].getRT() - fitted);
      }
      std::vector<double> conf_residuals;
      conf_residuals.reserve(confident.size());
      for (Size i : confident) { conf_residuals.push_back(rt_err[i]); }
      if (!conf_residuals.empty())
      {
        std::nth_element(conf_residuals.begin(), conf_residuals.begin() + conf_residuals.size() / 2, conf_residuals.end());
        rt_calibration_error_ = conf_residuals[conf_residuals.size() / 2];
      }
      OPENMS_LOG_INFO << "[PeptDeepRescoring] run '" << run_id << "': retention-time calibration ("
                      << rt_model_type_ << ") on " << points.size() << " PSMs, median residual "
                      << rt_calibration_error_ << " s" << std::endl;
    }
    else
    {
      OPENMS_LOG_WARN << "[PeptDeepRescoring] run '" << run_id << "': only " << points.size()
                      << " confident PSMs, too few to calibrate retention time; "
                      << Constants::UserParam::RT_ABS_ERROR
                      << " will be 0 for every PSM of this run while other runs carry real "
                         "residuals." << '\n';
    }

    // ---- write the features back ----
    // Every hit of this run gets every feature: a feature present on only some PSMs of
    // a run is dropped for all of them by the Percolator feature-set check.
    std::map<Size, std::vector<Size>> rows_by_pi;
    for (Size i : run_rows) { rows_by_pi[rows[i].pi].push_back(i); }
    for (const auto& [pi, idxs] : rows_by_pi)
    {
      std::vector<PeptideHit> hits = peptide_ids[pi].getHits();
      std::map<Size, Size> row_of_hit;
      for (Size i : idxs) { row_of_hit[rows[i].hit] = i; }
      for (Size h = 0; h < hits.size(); ++h)
      {
        const auto it = row_of_hit.find(h);
        Similarity s;
        double e = 0.0;
        if (it != row_of_hit.end())
        {
          const auto si = sims.find(it->second);
          if (si != sims.end())
          {
            s = si->second;
            if (!hits[h].getPeakAnnotations().empty()) { ++num_predicted_psms_; }
          }
          const auto ei = rt_err.find(it->second);
          if (ei != rt_err.end()) { e = ei->second; }
        }
        hits[h].setMetaValue(Constants::UserParam::MS2_COSINE, s.cosine);
        hits[h].setMetaValue(Constants::UserParam::MS2_SPECTRAL_ANGLE, s.spectral_angle);
        hits[h].setMetaValue(Constants::UserParam::MS2_PEARSON, s.pearson);
        hits[h].setMetaValue(Constants::UserParam::MS2_FRAC_PRED_FOUND, s.frac_found);
        hits[h].setMetaValue(Constants::UserParam::RT_ABS_ERROR, e);
      }
      peptide_ids[pi].setHits(std::move(hits));
    }
  }

} // namespace OpenMS
