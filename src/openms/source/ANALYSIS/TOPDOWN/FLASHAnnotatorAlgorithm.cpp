// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Kyowon Jeong $
// $Authors: Kyowon Jeong $
// --------------------------------------------------------------------------

#include <OpenMS/ANALYSIS/TOPDOWN/FLASHAnnotatorAlgorithm.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHHelperClasses.h>
#include <OpenMS/ANALYSIS/TOPDOWN/TopDownHelperClasses.h>
#include <OpenMS/CHEMISTRY/ISOTOPEDISTRIBUTION/CoarseIsotopePatternGenerator.h>
#include <OpenMS/CHEMISTRY/Residue.h>
#include <OpenMS/CHEMISTRY/ResidueDB.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/FORMAT/MzMLFile.h>
#include <OpenMS/INTERFACES/IMSDataConsumer.h>
#include <OpenMS/METADATA/ExperimentalSettings.h>
#include <OpenMS/METADATA/SpectrumLookup.h>
#include <OpenMS/PROCESSING/CENTROIDING/PeakPickerHiRes.h>
#include <boost/math/special_functions/gamma.hpp>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <cstdlib>
#include <numeric>
#include <unordered_map>

namespace OpenMS
{
namespace
{
  /// internal (residue) monoisotopic masses by one-letter code; 0 for codes without a residue of positive mass
  const std::vector<double>& residueMasses()
  {
    static const std::vector<double> masses = [] {
      std::vector<double> m(256, 0.0);
      const ResidueDB* db = ResidueDB::getInstance();
      for (int c = 'A'; c <= 'Z'; c++)
      {
        const Residue* r = db->getResidue((unsigned char)c);
        if (r == nullptr) continue;
        double w = r->getMonoWeight(Residue::Internal);
        if (w <= 0) continue;
        m[c] = w;
        m[c - 'A' + 'a'] = w;
      }
      return m;
    }();
    return masses;
  }

  // the index of the first peak at or above low in the whole spectrum (the size if none)
  inline int firstPeakAtOrAbove(const FLASHAnnotatorAlgorithm::PeakArrays& spec, double low)
  {
    const double* base = spec.mzs.data();
    const int size = (int)spec.mzs.size();
    const auto& buckets = spec.bucket_start;
    if (buckets.empty()) return (int)(std::lower_bound(base, base + size, low) - base);
    const double b = std::floor(low / FLASHAnnotatorAlgorithm::PeakArrays::bucket_width);
    if (b < 0) return 0;
    if (b + 1 >= (double)buckets.size()) return size;
    return (int)(std::lower_bound(base + buckets[(Size)b], base + buckets[(Size)b + 1], low) - base);
  }

  /**
    Index of the observed peak nearest to @p target within [target - w, target + w], or -1 (the first of equally near
    peaks wins). The first index with m/z >= target - w is searched in [lo, hi), which must contain it (or hi if it is
    hi), and returned in @p lb so that the next isotope peak can be searched in a narrower range.
  */
  // the index of the peak nearest to target within w among peaks lo .. hi - 1, -1 if none; lb is the first index in lo .. hi at or above
  // target - w. With the bucket index of the spectrum, that index is searched in one bucket only: the first peak at or above target - w
  // of the whole spectrum lies between the starts of its bucket and the next, and clamped to lo .. hi it is the one of the range.
  inline int nearestPeak(const FLASHAnnotatorAlgorithm::PeakArrays& spec, int lo, int hi, double target, double w, int& lb)
  {
    const double* base = spec.mzs.data();
    const int size = (int)spec.mzs.size();
    lb = std::max(lo, std::min(hi, firstPeakAtOrAbove(spec, target - w)));
    int best = -1;
    double best_d = 0;
    for (int i = lb; i < size && base[i] <= target + w; i++)
    {
      double d = std::abs(base[i] - target);
      if (best < 0 || d < best_d)
      {
        best = i;
        best_d = d;
      }
    }
    return best;
  }
} // namespace

FLASHAnnotatorAlgorithm::FLASHAnnotatorAlgorithm(): DefaultParamHandler("FLASHAnnotatorAlgorithm")
{
  setDefaultParams_();
}

void FLASHAnnotatorAlgorithm::setDefaultParams_()
{
  defaults_.setValue("tol", -1.0,
                     "Fragment mass tolerance (ppm): the tolerance for matching isotope peaks to observed peaks, after calibration. It "
                     "should be the MS2 tolerance of the deconvolution the PrSMs come from (FLASHDeconv -SD:tol); FLASHTnT sets it to the "
                     "tolerance of its deconvolved input. -1: not given. A PrSM table does not carry the tolerance, so 10 ppm "
                     "(FLASHDeconv's default) is then used and FLASHAnnotator says so.");
  defaults_.setMinFloat("tol", -1.0);

  defaults_.setValue("calibrate", "true",
                     "Correct the observed m/z by the median ppm error of the fragment envelopes matched at calibration_tol "
                     "(computed per PrSM, from its b/y fragments).");
  defaults_.setValidStrings("calibrate", {"true", "false"});

  defaults_.setValue("calibration_ions", "all",
                     "Ion types whose fragment envelopes the calibration is estimated from. "
                     "all (default): every annotated ion type, i.e. the ion types of the spectrum's fragmentation. "
                     "by (the default before): the b and y fragments when b or y is among the ion types (every ion type otherwise); with c "
                     "and z forms plus y, as for electron-based fragmentation, that is the y fragments alone, often fewer than an "
                     "estimate needs or matched by chance. The rule of calibration_estimate is the same for both; with b and y as the "
                     "only ion types, or with neither among them, both choices are the same.");
  defaults_.setValidStrings("calibration_ions", {"by", "all"});
  defaults_.setValue("calibration_estimate", "window",
                     "How the m/z calibration of a PrSM is estimated. window (default): described last. median: the median of the errors "
                     "of all envelopes matched at calibration_tol (the default before); chance matches, which are spread over the whole "
                     "window, pull it towards 0, so an offset near or beyond 'tol' is not found. densest: the median of the densest 10 ppm of the errors, taken only when that window "
                     "holds at least 5 envelopes and more than a flat spread explains (Poisson, P below 0.001); otherwise no correction. "
                     "best: the PrSM is annotated with each estimate and the annotation with more matched fragments beyond those of its "
                     "decoy shifts is kept (the median one if equal; targets and decoys alike; twice the time). "
                     "window: median, densest and best take, per fragment and charge, the peak nearest to the uncalibrated position within "
                     "calibration_tol, which in a dense spectrum is often a chance peak nearer than the real one, so their estimates are "
                     "biased towards 0. window instead records every offset within 30 ppm (calibration_tol is not used) at which a peak at "
                     "the most abundant isotope has the envelope's other isotope peaks at the same offset (within half of tol; at least "
                     "min_peaks), and takes the densest 10 ppm of these offsets by the rule of densest; no calibration if no window "
                     "passes. In every case the decoy shifts are annotated with the calibration of the PrSM.");
  defaults_.setValidStrings("calibration_estimate", {"median", "densest", "best", "window"});
  defaults_.setValue("calibration_tol", 20.0, "Tolerance (ppm) of the calibration pass.");
  defaults_.setMinFloat("calibration_tol", 0.0);

  defaults_.setValue("ion_type", std::vector<std::string> {"b", "y"}, "Ion types to annotate.");
  defaults_.setValidStrings("ion_type", {"b", "c", "a", "y", "z", "x", "zp1", "zp2"});

  defaults_.setValue("ion_type_detection", "false",
                     "Choose the ion types of each PrSM within the pool of its spectrum. 'false': every ion type of the pool is annotated. "
                     "'true': the pool gives the candidates, and for each PrSM only the ion types that the spectrum supports above chance "
                     "are annotated. The pool is 'ion_type': with FLASHAnnotator -ion_type auto, the ion types of the spectrum's own "
                     "fragmentation method (or of -fragmentation), e.g. b y for HCD and CID, b c y z zp1 for EThcD, EChcD and ECD-HCD, "
                     "c zp1 y for ETD and ECD, so a collisional spectrum is never given c or z ions; with ion types given explicitly, "
                     "those for every spectrum. Complementary ion types are tested together, as sets: b with y, "
                     "a with x, and c with one of z, z+1 and z+2 (a type given without its partner is tested alone). A set is kept when "
                     "its bonds not covered by the sets already kept exceed those of the decoy shifts of even index (Poisson, P below "
                     "0.01 divided by the number of sets left); the strongest set is taken first. The kept ion types are reported per "
                     "PrSM (DetectedIonTypes); 'none' if no set passes. Needs at least two decoy shifts.");
  defaults_.setValidStrings("ion_type_detection", {"true", "false"});

  defaults_.setValue("ion_type_detection_loss_check", "false",
                     "With ion_type_detection, tell z ions from the ammonia losses of y ions, which have the z mass (y - NH3 = z; its next "
                     "isotopes fall on z+1 and z+2). 'true': until c is kept for the PrSM, a z form (z, z+1, z+2) is tested only if its bonds "
                     "not yet covered exceed those of the water losses of the same y ions (y - H2O, matched as one more world; Poisson, P "
                     "below 0.01); otherwise its set is tested without it. Ammonia and water losses of y come at similar rates, so z-like "
                     "envelopes that are y - NH3 do not exceed y - H2O; once c ions are found, electron-based fragmentation is shown and the z "
                     "forms are tested as usual. Needs y among the candidates (otherwise no check). 'false': no check.");
  defaults_.setValidStrings("ion_type_detection_loss_check", {"true", "false"});

  defaults_.setValue("min_peaks", 3, "Minimum number of matched isotope peaks of an envelope, the most abundant one included.");
  defaults_.setMinInt("min_peaks", 1);

  defaults_.setValue("min_rel_isotope_intensity", 0.1,
                     "Isotope peaks of at least this intensity relative to the most abundant one are predicted.");
  defaults_.setMinFloat("min_rel_isotope_intensity", 0.0);
  defaults_.setMaxFloat("min_rel_isotope_intensity", 1.0);

  defaults_.setValue("min_cos", 0.8, "Minimum cosine between predicted and observed isotope intensities (unmatched peaks count as 0).");
  defaults_.setMinFloat("min_cos", -1.0);
  defaults_.setMaxFloat("min_cos", 1.0);

  defaults_.setValue("min_pearson", 0.7,
                     "Minimum Pearson correlation between predicted and observed isotope intensities (unmatched peaks count as "
                     "0). It rejects flat runs of peaks that pass the cosine.");
  defaults_.setMinFloat("min_pearson", -1.0);
  defaults_.setMaxFloat("min_pearson", 1.0);

  defaults_.setValue("min_mass_per_charge", 300.0, "Fragment charges are capped at floor(fragment mass / this value).");
  defaults_.setMinFloat("min_mass_per_charge", 1.0);

  defaults_.setValue("max_mass", 200000.0, "Fragments heavier than this are not annotated.");
  defaults_.setMinFloat("max_mass", 100.0);

  // whole multiples (9, 13, 21, 33, 39, 53) of 1.000495 Da, the spacing of the peptide mass bands
  defaults_.setValue("decoy_shifts",
                     std::vector<double> {-53.026235, -39.019305, -33.016335, -21.010395, -13.006435, -9.004455, 9.004455, 13.006435,
                                          21.010395, 33.016335, 39.019305, 53.026235},
                     "Mass shifts (Da) of the decoy fragment sets that measure the chance match rate of each PrSM in its own "
                     "spectrum. Whole multiples of 1.000495 Da keep the decoy masses in the peptide mass bands, where random "
                     "fragments lie; shifts between the bands match less often and underestimate the chance rate. Empty: no "
                     "chance rate, no RawScore and no RawLLR.");

  defaults_.setValue("p1", 0.3, "Probability that a fragment of a correct proteoform is observed, for the log-likelihood ratio.");
  defaults_.setMinFloat("p1", 1e-6);
  defaults_.setMaxFloat("p1", 1.0 - 1e-6);

  defaults_.setValue("report_decoy_envelopes", "false",
                     "Also report the accepted envelopes of the decoy fragment sets (every charge), e.g. to study how chance envelopes "
                     "differ from real ones.");
  defaults_.setValidStrings("report_decoy_envelopes", {"true", "false"});
  defaults_.addTag("report_decoy_envelopes", "advanced");

  defaults_.setValue("min_peaks_small", 2,
                     "Fragments with fewer than min_peaks predicted isotope peaks (small fragments) are annotated if all their predicted "
                     "peaks, at least this many, are matched (cosine only: two points always correlate). 0: not annotated.");
  defaults_.setMinInt("min_peaks_small", 0);

  defaults_.setValue("terminal_calibration", std::vector<double> {0.479, 0.697},
                     "c0, c1: -log10 P(RawScore >= s) = c0 + c1 s (s >= 1; linear from 0 below), the tail of RawScore for shuffled "
                     "proteoforms (composition-preserving shuffles of E. coli lysate PrSMs). Used for FAScore.");
  defaults_.setValue("internal_calibration", std::vector<double> {-5.050, 0.671, -0.405},
                     "a, b, c: logit P(K >= k | n) = a + b log10(n) + c k, the chance of k counted internal pieces among n tested ones, "
                     "fitted on shuffled proteoforms under the default internal-ion rule (internal_alpha 0.05, automatic internal_tol). Used "
                     "for FAScore; refit it when that rule is changed.");

  defaults_.setValue("internal_ions", "true",
                     "Annotate internal fragments (both ends inside the proteoform). The cleavage after a residue is authentic if pieces of "
                     "consecutive lengths that all end with that residue, or all start right after it, are accepted (a ladder giving a tag): "
                     "the number of pieces a tag needs is taken from the decoy shifts (internal_alpha), separately after Asp, before Pro "
                     "and elsewhere, or fixed (internal_alpha 0: internal_min_tag_length_asp, _pro and internal_min_tag_length). Tag pieces "
                     "count; internal_extension decides which other pieces at authentic cleavages count. The same decoy shifts measure "
                     "their chance rate. Internal fragments need a determined N-terminus: a PrSM whose start position is undetermined (-1) "
                     "gets none, because with an open N-terminus a b ion of the true proteoform has the mass of an internal piece.");
  defaults_.setValidStrings("internal_ions", {"true", "false"});

  defaults_.setValue("internal_max_length", 150, "Longest internal piece (residues) that is tested.");
  defaults_.setMinInt("internal_max_length", 2);

  defaults_.setValue("internal_min_tag_length_asp", 3,
                     "Tag length (consecutive pieces - 1) that makes a cleavage after Asp authentic (aspartic acid effect). On native "
                     "spectra of 34 E. coli proteins, tag sites of length 3 after Asp are 4% chance (12 decoy mass shifts), length 2 14%.");
  defaults_.setMinInt("internal_min_tag_length_asp", 1);

  defaults_.setValue("internal_min_tag_length_pro", 4,
                     "Tag length (consecutive pieces - 1) that makes a cleavage before Pro authentic (proline effect). A cleavage after "
                     "Asp and before Pro takes the smaller of the two thresholds. The value of internal_min_tag_length treats Pro like "
                     "any other residue. On native spectra of 34 E. coli proteins, tags of length 4 before Pro are 4% chance, length 3 9%.");
  defaults_.setMinInt("internal_min_tag_length_pro", 1);

  defaults_.setValue("internal_min_tag_length", 5,
                     "Tag length that makes any other cleavage authentic. On raw peaks of the 20260715 targeted set, 3 adds chance "
                     "coverage of ~1.1 points, 5 ~0.02.");
  defaults_.setMinInt("internal_min_tag_length", 1);

  defaults_.setValue("internal_charge_switch", 0.45,
                     "Charge density of the precursor, in charges per kDa (1000 / isolation target m/z, whatever the oligomer state), "
                     "above which the thresholds after Asp and before Pro are exchanged. With few charges (native precursors) the "
                     "cleavage after Asp dominates; with mobile protons (denatured or small precursors) the cleavage before Pro takes "
                     "over. 0: never exchanged. Without a precursor m/z the thresholds are used as given.");
  defaults_.setMinFloat("internal_charge_switch", 0.0);

  defaults_.setValue("internal_alpha", 0.05,
                     "Tag lengths from the decoy shifts. For the cleavages after Asp, before Pro and elsewhere separately, a tag needs "
                     "the smallest number of pieces at which the decoy shifts give at most this share of the cleavages found in the "
                     "PrSM. Half of the shifts choose the lengths; the other half measure the chance that is reported "
                     "(RawInternalChanceBonds). Needs at least two decoy shifts. 0: the fixed lengths internal_min_tag_length_asp, "
                     "internal_min_tag_length_pro and internal_min_tag_length (with internal_charge_switch).");
  defaults_.setMinFloat("internal_alpha", 0.0);
  defaults_.setMaxFloat("internal_alpha", 1.0);

  defaults_.setValue("internal_tol", 0.0,
                     "Tolerance (ppm) of internal pieces. Their mass errors are measured from a line in m/z fitted to the errors of "
                     "the terminal fragments of the PrSM (at least 8 envelopes over more than 200 m/z; without a line, from 0 with "
                     "tol). 0: twice the spread of the terminal errors around the line, between 1 ppm and tol. A positive value is "
                     "used as given. A negative value: tol and no line (the behaviour before this option).");

  defaults_.setValue("internal_piece_types", "by",
                     "Internal ion types that are tested. 'by': only pieces with a b-type C-end and a y-type N-end, the product of two "
                     "collisional cleavages; b and y must be among the ion types, else no internal piece is tested. 'all': every pair "
                     "of a prefix and a suffix ion type given. In EChcD spectra of native proteins only the b/y type exceeded chance "
                     "(27 tag sites after Asp against 2.1), and c/z+1 pieces lie one hydrogen above b/y pieces.");
  defaults_.setValidStrings("internal_piece_types", {"by", "all"});

  defaults_.setValue("internal_extension", "none",
                     "Which accepted internal pieces with an end at an authentic cleavage count beyond its tags: 'none', 'tag1' (pieces "
                     "with a neighbor one residue longer or shorter sharing that end, i.e. a tag of length one) or 'all'. For a PrSM "
                     "whose start or end position is undetermined (-1), 'none' is used. Over 196 native identifications 'tag1' added "
                     "341 bonds, 284 of them expected by chance.");
  defaults_.setValidStrings("internal_extension", {"none", "tag1", "all"});

  defaultsToParam_();
}

void FLASHAnnotatorAlgorithm::updateMembers_()
{
  tol_ = param_.getValue("tol");
  if (tol_ < 0) tol_ = 10.0; // not given: FLASHDeconv's default tolerance (FLASHTnT always gives it, FLASHAnnotator warns)
  calibrate_on_ = param_.getValue("calibrate").toString() == "true";
  cal_tol_ = param_.getValue("calibration_tol");
  calibration_all_ions_ = param_.getValue("calibration_ions").toString() == "all";
  {
    const std::string estimate = param_.getValue("calibration_estimate").toString();
    calibration_estimate_ = estimate == "densest" ? 1 : (estimate == "best" ? 2 : (estimate == "window" ? 3 : 0));
  }
  min_peaks_ = param_.getValue("min_peaks");
  min_rel_iso_ = param_.getValue("min_rel_isotope_intensity");
  min_cos_ = param_.getValue("min_cos");
  min_pearson_ = param_.getValue("min_pearson");
  min_mass_per_charge_ = param_.getValue("min_mass_per_charge");
  max_mass_ = param_.getValue("max_mass");
  decoy_shifts_ = param_.getValue("decoy_shifts").toDoubleVector();
  p1_ = param_.getValue("p1");
  report_decoys_ = param_.getValue("report_decoy_envelopes").toString() == "true";
  detect_ion_types_ = param_.getValue("ion_type_detection").toString() == "true";
  loss_check_ = param_.getValue("ion_type_detection_loss_check").toString() == "true";
  internal_on_ = param_.getValue("internal_ions").toString() == "true";
  min_peaks_small_ = param_.getValue("min_peaks_small");
  terminal_calibration_ = param_.getValue("terminal_calibration").toDoubleVector();
  internal_calibration_ = param_.getValue("internal_calibration").toDoubleVector();
  if (terminal_calibration_.size() != 2) terminal_calibration_ = {0.479, 0.697};
  if (internal_calibration_.size() != 3) internal_calibration_ = {-5.050, 0.671, -0.405};
  internal_max_length_ = param_.getValue("internal_max_length");
  min_run_asp_ = (int)param_.getValue("internal_min_tag_length_asp") + 1;
  min_run_other_ = (int)param_.getValue("internal_min_tag_length") + 1;
  min_run_pro_ = (int)param_.getValue("internal_min_tag_length_pro") + 1;
  charge_switch_ = param_.getValue("internal_charge_switch");
  internal_by_only_ = param_.getValue("internal_piece_types").toString() == "by";
  internal_alpha_ = param_.getValue("internal_alpha");
  internal_tol_ = param_.getValue("internal_tol");
  const std::string extension = param_.getValue("internal_extension").toString();
  extension_min_run_ = extension == "all" ? 1 : (extension == "tag1" ? 2 : 0);

  // same fragment masses as FLASHTaggerAlgorithm and FLASHExtenderAlgorithm: internal residue sum + ion type shift
  ion_types_.clear();
  ion_shifts_.clear();
  ion_is_prefix_.clear();
  for (const auto& ion_str : param_.getValue("ion_type").toStringVector())
  {
    if (std::find(ion_types_.begin(), ion_types_.end(), ion_str) != ion_types_.end()) continue;
    double shift;
    bool prefix;
    if (ion_str == "a") { shift = Residue::getInternalToAIon().getMonoWeight(); prefix = true; }
    else if (ion_str == "b") { shift = Residue::getInternalToBIon().getMonoWeight(); prefix = true; }
    else if (ion_str == "c") { shift = Residue::getInternalToCIon().getMonoWeight(); prefix = true; }
    else if (ion_str == "x") { shift = Residue::getInternalToXIon().getMonoWeight(); prefix = false; }
    else if (ion_str == "y") { shift = Residue::getInternalToYIon().getMonoWeight(); prefix = false; }
    else if (ion_str == "z") { shift = Residue::getInternalToZIon().getMonoWeight(); prefix = false; }
    else if (ion_str == "zp1") { shift = Residue::getInternalToZp1Ion().getMonoWeight(); prefix = false; }
    else if (ion_str == "zp2") { shift = Residue::getInternalToZp2Ion().getMonoWeight(); prefix = false; }
    else { continue; }
    ion_types_.push_back(ion_str);
    ion_shifts_.push_back(shift);
    ion_is_prefix_.push_back(prefix);
  }

  // calibration uses the b and y fragments (as the prototype did); all ion types if neither is given
  bool has_by = std::find(ion_types_.begin(), ion_types_.end(), "b") != ion_types_.end()
                || std::find(ion_types_.begin(), ion_types_.end(), "y") != ion_types_.end();
  ion_for_calibration_.clear();
  for (const auto& ion : ion_types_)
  {
    ion_for_calibration_.push_back(calibration_all_ions_ || ! has_by || ion == "b" || ion == "y");
  }

  // ion types of the same terminus whose shifts differ by a few isotope spacings (z, z+1, z+2) match the same envelope one
  // or two isotope peaks apart: they form one fragment hypothesis for the score
  const int ion_count = (int)ion_types_.size();
  ion_group_.assign(ion_count, -1);
  ion_group_count_ = 0;
  for (int t = 0; t < ion_count; t++)
  {
    if (ion_group_[t] >= 0) continue;
    ion_group_[t] = ion_group_count_;
    // grow the group of t: an ion type joins it if it is equivalent to any member
    for (bool grown = true; grown;)
    {
      grown = false;
      for (int u = t + 1; u < ion_count; u++)
      {
        if (ion_group_[u] >= 0 || ion_is_prefix_[u] != ion_is_prefix_[t]) continue;
        for (int v = t; v < ion_count; v++)
        {
          if (ion_group_[v] != ion_group_count_) continue;
          const double diff = ion_shifts_[u] - ion_shifts_[v];
          const int offset = (int)std::round(diff / Constants::C13C12_MASSDIFF_U);
          if (offset == 0 || std::abs(offset) > max_isotope_offset_) continue;
          if (std::abs(diff - offset * Constants::C13C12_MASSDIFF_U) > isotope_equivalence_tol_) continue;
          ion_group_[u] = ion_group_count_;
          grown = true;
          break;
        }
      }
    }
    ion_group_count_++;
  }

  // internal ion types: an N-end from a suffix-type cleavage and a C-end from a prefix-type cleavage (b/y: residue sum)
  internal_offsets_.clear();
  internal_ion_types_.clear();
  const double water = Residue::getInternalToFull().getMonoWeight();
  for (int c = 0; c < ion_count; c++)
  {
    if (! ion_is_prefix_[c]) continue;
    for (int n = 0; n < ion_count; n++)
    {
      if (ion_is_prefix_[n]) continue;
      if (internal_by_only_ && ! (ion_types_[c] == "b" && ion_types_[n] == "y")) continue;
      const double off = ion_shifts_[c] + ion_shifts_[n] - water;
      if (std::any_of(internal_offsets_.begin(), internal_offsets_.end(), [off](double o) { return std::abs(o - off) < 1e-4; })) continue;
      internal_offsets_.push_back(off);
      internal_ion_types_.push_back(ion_types_[c] + "/" + ion_types_[n]);
    }
  }
}

const std::vector<std::string>& FLASHAnnotatorAlgorithm::getIonTypes() const
{
  return ion_types_;
}

const std::vector<std::string>& FLASHAnnotatorAlgorithm::getInternalIonTypes() const
{
  return internal_ion_types_;
}

int FLASHAnnotatorAlgorithm::requiredPeaks_(int predicted) const
{
  if (predicted >= min_peaks_) return min_peaks_;
  // small fragments, with fewer predicted isotope peaks: all of them
  if (min_peaks_small_ > 0 && predicted >= min_peaks_small_) return predicted;
  return -1;
}

double FLASHAnnotatorAlgorithm::calibratedTerminalLog10P_(double score) const
{
  // the shuffle-null tail of RawScore: -log10 P(RawScore >= s) = c0 + c1 s above s = 1, linear from 0 below
  if (score <= 0) return 0;
  const double at_one = terminal_calibration_[0] + terminal_calibration_[1];
  return score < 1 ? score * at_one : terminal_calibration_[0] + terminal_calibration_[1] * score;
}

double FLASHAnnotatorAlgorithm::internalLog10P_(int k, int n) const
{
  if (k <= 0 || n <= 0) return 0;
  // logit P(K >= k | n) = a + b log10(n) + c k, from internal pieces counted for shuffled proteoforms
  const double z = internal_calibration_[0] + internal_calibration_[1] * std::log10((double)n) + internal_calibration_[2] * k;
  // -log10 of 1 / (1 + exp(-z)), computed without overflow
  const double log_p = z >= 0 ? -std::log1p(std::exp(-z)) : z - std::log1p(std::exp(z));
  return std::max(0.0, -log_p / std::log(10.0));
}

double FLASHAnnotatorAlgorithm::densityAt_(const PeakArrays& spec, double mz)
{
  auto lo = std::lower_bound(spec.mzs.begin(), spec.mzs.end(), mz - 1.0);
  auto hi = std::upper_bound(spec.mzs.begin(), spec.mzs.end(), mz + 1.0);
  return (double)(hi - lo) / 2.0;
}

double FLASHAnnotatorAlgorithm::rankOf_(const std::vector<double>& sorted_intensities, double intensity)
{
  if (sorted_intensities.empty()) return 0.0;
  return (double)(std::upper_bound(sorted_intensities.begin(), sorted_intensities.end(), intensity) - sorted_intensities.begin())
         / (double)sorted_intensities.size();
}

void FLASHAnnotatorAlgorithm::PeakArrays::indexBuckets()
{
  bucket_start.clear();
  if (mzs.empty()) return;
  const Size count = (Size)std::floor(mzs.back() / bucket_width) + 2;
  bucket_start.resize(count);
  Size i = 0;
  for (Size b = 0; b < count; b++)
  {
    while (i < mzs.size() && mzs[i] < (double)b * bucket_width) i++;
    bucket_start[b] = (int)i;
  }
}

void FLASHAnnotatorAlgorithm::PeakOccupancy::build(const PeakArrays& spec)
{
  bits.clear();
  if (spec.mzs.empty()) return;
  first_mz = spec.mzs.front();
  last_mz = spec.mzs.back();
  // bins_per_th is a power of two: mz * bins_per_th is exact, and the bin of a peak in [low, high] lies between the bins of low and high
  first_bin = std::floor(first_mz * bins_per_th);
  const double bins = std::floor(last_mz * bins_per_th) - first_bin + 1;
  // not built for an unusual m/z range; nor with negative m/z, where the bucket search of nearestPeak starts at the first peak
  if (! (first_mz >= 0 && bins >= 1 && bins <= (double)(1 << 24))) return;
  bits.assign(((Size)bins + 63) / 64, 0);
  double previous = first_mz;
  for (const double mz : spec.mzs)
  {
    if (! (mz >= previous && mz <= last_mz)) // not sorted: not built
    {
      bits.clear();
      return;
    }
    previous = mz;
    const Size b = (Size)(std::floor(mz * bins_per_th) - first_bin);
    bits[b >> 6] |= UInt64(1) << (b & 63);
  }
}

bool FLASHAnnotatorAlgorithm::PeakOccupancy::mayHavePeak(double low, double high) const
{
  if (bits.empty()) return true;
  // a peak in [low, high] lies in [l, h], the window within the peaks' m/z range
  const double l = std::max(low, first_mz);
  const double h = std::min(high, last_mz);
  if (l > h) return false;
  if (! (l <= h)) return true; // not a number: searched
  const Size lo = (Size)(std::floor(l * bins_per_th) - first_bin);
  const Size hi = (Size)(std::floor(h * bins_per_th) - first_bin);
  for (Size word = lo >> 6; word <= hi >> 6; word++)
  {
    UInt64 m = bits[word];
    if (word == lo >> 6) m &= ~UInt64(0) << (lo & 63);
    if (word == hi >> 6) m &= ~UInt64(0) >> (63 - (hi & 63));
    if (m != 0) return true;
  }
  return false;
}

void FLASHAnnotatorAlgorithm::toPeakArrays(const MSSpectrum& spec, PeakArrays& peaks)
{
  peaks.mzs.clear();
  peaks.intensities.clear();
  peaks.mzs.reserve(spec.size());
  peaks.intensities.reserve(spec.size());

  if (spec.isSorted())
  {
    for (const auto& p : spec)
    {
      if (p.getIntensity() <= 0) continue;
      peaks.mzs.push_back(p.getMZ());
      peaks.intensities.push_back(p.getIntensity());
    }
    peaks.indexBuckets();
    return;
  }

  std::vector<std::pair<double, double>> sorted;
  sorted.reserve(spec.size());
  for (const auto& p : spec)
  {
    if (p.getIntensity() <= 0) continue;
    sorted.emplace_back(p.getMZ(), p.getIntensity());
  }
  std::sort(sorted.begin(), sorted.end());
  for (const auto& [mz, intensity] : sorted)
  {
    peaks.mzs.push_back(mz);
    peaks.intensities.push_back(intensity);
  }
  peaks.indexBuckets();
}

double FLASHAnnotatorAlgorithm::getProteoformMass(const std::string& sequence, const std::vector<Modification>& modifications)
{
  static const double water = Residue::getInternalToFull().getMonoWeight();
  const auto& aa = residueMasses();
  double mass = water;
  for (const char c : sequence)
  {
    double m = aa[(unsigned char)c];
    if (m <= 0) return -1;
    mass += m;
  }
  for (const auto& mod : modifications)
  {
    mass += mod.mass;
  }
  return mass;
}

namespace
{
  // average residue masses (Residue::Internal), indexed by the residue letter
  const std::vector<double>& averageResidueMasses()
  {
    static const std::vector<double> masses = [] {
      std::vector<double> m(256, 0.0);
      const ResidueDB* db = ResidueDB::getInstance();
      for (int c = 'A'; c <= 'Z'; c++)
      {
        const Residue* r = db->getResidue((unsigned char)c);
        if (r == nullptr) continue;
        double w = r->getAverageWeight(Residue::Internal);
        if (w <= 0) continue;
        m[c] = w;
        m[c - 'A' + 'a'] = w;
      }
      return m;
    }();
    return masses;
  }
  constexpr int oligomer_max_charge = 60;
  constexpr int oligomer_max_copies_mixed = 4;
  constexpr double oligomer_proton = 1.00728;

  /// every composition of the proteins up to @p max_mass: n copies of one protein (n * lightest mass <= max_mass) and, with several proteins,
  /// 0-4 copies of each (at least two present), each with every combination of the proteins' mass variants; @p add(copies, variant, mass)
  template<typename Add>
  void forEachComposition(const std::vector<FLASHAnnotatorAlgorithm::OligomerProtein>& proteins, double max_mass, Add&& add)
  {
    // the mass variants of the proteins present, one per protein, each combination
    auto enumerate = [&](const std::vector<int>& copies) {
      std::vector<int> present;
      for (int i = 0; i < (int)proteins.size(); i++)
      {
        if (copies[i] > 0) present.push_back(i);
      }
      std::vector<int> variant(proteins.size(), -1), index(present.size(), 0);
      while (true)
      {
        double mass = 0;
        for (Size k = 0; k < present.size(); k++)
        {
          variant[present[k]] = index[k];
          mass += copies[present[k]] * proteins[present[k]].masses[index[k]].second;
        }
        add(copies, variant, mass);
        Size k = 0;
        for (; k < present.size(); k++)
        {
          if (++index[k] < (int)proteins[present[k]].masses.size()) break;
          index[k] = 0;
        }
        if (k == present.size()) break;
      }
    };
    // n copies of one protein
    for (Size i = 0; i < proteins.size(); i++)
    {
      // the lightest positive mass bounds the copies (a mass variant of zero or less never ends them; @p add takes no such composition)
      double lightest = std::numeric_limits<double>::max();
      for (const auto& m : proteins[i].masses)
      {
        if (m.second > 0) lightest = std::min(lightest, m.second);
      }
      for (int n = 1; n * lightest <= max_mass; n++)
      {
        std::vector<int> copies(proteins.size(), 0);
        copies[i] = n;
        enumerate(copies);
      }
    }
    // 0-4 copies of each protein, at least two proteins present
    if (proteins.size() > 1)
    {
      std::vector<int> c(proteins.size(), 0);
      while (true)
      {
        Size k = 0;
        for (; k < c.size(); k++)
        {
          if (++c[k] <= oligomer_max_copies_mixed) break;
          c[k] = 0;
        }
        if (k == c.size()) break;
        int present = 0;
        for (int x : c) present += x > 0 ? 1 : 0;
        if (present >= 2) enumerate(c);
      }
    }
  }
}

double FLASHAnnotatorAlgorithm::getAverageMass(const std::string& sequence)
{
  static const double water = Residue::getInternalToFull().getAverageWeight();
  const auto& aa = averageResidueMasses();
  double mass = water;
  for (const char c : sequence)
  {
    const double m = aa[(unsigned char)c];
    if (m <= 0) return -1;
    mass += m;
  }
  return mass;
}

double FLASHAnnotatorAlgorithm::averageMinusMonoMass(const std::string& sequence)
{
  const double average = getAverageMass(sequence), mono = getProteoformMass(sequence, {});
  if (average < 0 || mono < 0) return std::numeric_limits<double>::quiet_NaN();
  return average - mono;
}

std::vector<FLASHAnnotatorAlgorithm::OligomerCandidate> FLASHAnnotatorAlgorithm::oligomerCandidates(const std::vector<OligomerProtein>& proteins,
                                                                                                    double isolation_mz, bool inside_only,
                                                                                                    double lower, double upper, int charge)
{
  std::vector<OligomerCandidate> out;
  const double unit = isolation_mz - oligomer_proton;
  if (unit <= 0 || proteins.empty()) return out;
  for (const auto& p : proteins)
  {
    if (p.masses.empty()) return out;
  }
  // a charge given by the user is the highest charge tested (1 to it), else 60
  const int top_charge = charge > 0 ? std::min(charge, oligomer_max_charge) : oligomer_max_charge;
  const double max_mass = top_charge * unit + unit / 2;
  // inside_only: stoichiometry (copies) -> its candidate with the smallest |difference| over all charges and mass variants inside the window
  std::map<std::vector<int>, OligomerCandidate> inside;
  auto add = [&](const std::vector<int>& copies, const std::vector<int>& variant, double mass) {
    if (mass <= 0 || mass > max_mass + unit) return;
    int g = 0;
    for (int c : copies) g = std::gcd(g, c);
    auto make = [&](int z) {
      OligomerCandidate c;
      c.copies = copies; c.variant = variant; c.charge = z; c.ion_mass = z * unit; c.composition_mass = mass; c.difference = c.ion_mass - mass;
      return c;
    };
    if (inside_only)
    {
      // the composition's m/z mass / z + proton within [m/z - lower, m/z + upper]
      const int z_low = std::max(1, (int)std::floor(mass / (unit + upper))), z_high = std::min(top_charge, (int)std::ceil(mass / std::max(1e-9, unit - lower)));
      for (int z = z_low; z <= z_high; z++)
      {
        if (std::gcd(g, z) != 1) continue;
        const double composition_mz = mass / z;
        if (composition_mz < unit - lower - 1e-9 || composition_mz > unit + upper + 1e-9) continue;
        const auto c = make(z);
        const auto it = inside.find(copies);
        if (it == inside.end() || std::fabs(c.difference) < std::fabs(it->second.difference)) inside[copies] = c;
      }
      return;
    }
    const int z0 = std::min(top_charge, (int)std::lround(mass / unit));
    bool found = false;
    OligomerCandidate best;
    for (int z = z0 - 1; z <= z0 + 1; z++)
    {
      if (z < 1 || z > top_charge || std::gcd(g, z) != 1) continue;
      const auto c = make(z);
      if (! found || std::fabs(c.difference) < std::fabs(best.difference)) { best = c; found = true; }
    }
    if (found) out.push_back(best);
  };
  forEachComposition(proteins, max_mass, add);
  if (inside_only)
  {
    for (auto& kv : inside) out.push_back(std::move(kv.second));
  }
  std::sort(out.begin(), out.end(), [](const OligomerCandidate& a, const OligomerCandidate& b) { return std::fabs(a.difference) < std::fabs(b.difference); });
  return out;
}

double FLASHAnnotatorAlgorithm::oligomerChance(const std::vector<OligomerProtein>& proteins, double isolation_mz, double lower, double upper, int charge)
{
  int one = 0;
  for (int side = -1; side <= 1; side += 2)
  {
    for (int i = 0; i < 100; i++)
    {
      const double offset = side * (5.0 + 45.0 * (i + 0.5) / 100.0);
      if (oligomerCandidates(proteins, isolation_mz + offset, true, lower, upper, charge).size() == 1) one++;
    }
  }
  return one / 200.0;
}

std::vector<FLASHAnnotatorAlgorithm::OligomerCandidate> FLASHAnnotatorAlgorithm::oligomerCandidatesByMass(const std::vector<OligomerProtein>& proteins,
                                                                                                          double ion_mass, double tolerance,
                                                                                                          double isolation_mz)
{
  std::vector<OligomerCandidate> out;
  if (ion_mass <= 0 || proteins.empty()) return out;
  for (const auto& p : proteins)
  {
    if (p.masses.empty()) return out;
  }
  // stoichiometry (copies) -> its mass variants closest to the ion mass, within the tolerance
  std::map<std::vector<int>, OligomerCandidate> inside;
  auto add = [&](const std::vector<int>& copies, const std::vector<int>& variant, double mass) {
    if (mass <= 0 || std::fabs(ion_mass - mass) > tolerance) return;
    OligomerCandidate c;
    c.copies = copies; c.variant = variant; c.ion_mass = ion_mass; c.composition_mass = mass; c.difference = ion_mass - mass;
    // the charge at which the composition's m/z is closest to the isolation m/z (0 without one): written only, never used to filter
    c.charge = isolation_mz > oligomer_proton ? std::max(1, (int)std::lround(mass / (isolation_mz - oligomer_proton))) : 0;
    const auto it = inside.find(copies);
    if (it == inside.end() || std::fabs(c.difference) < std::fabs(it->second.difference)) inside[copies] = c;
  };
  forEachComposition(proteins, ion_mass + tolerance, add);
  for (auto& kv : inside) out.push_back(std::move(kv.second));
  std::sort(out.begin(), out.end(), [](const OligomerCandidate& a, const OligomerCandidate& b) { return std::fabs(a.difference) < std::fabs(b.difference); });
  return out;
}

double FLASHAnnotatorAlgorithm::oligomerChanceByMass(const std::vector<OligomerProtein>& proteins, double ion_mass, double tolerance)
{
  // decoy ion masses: shifted to either side by at least twice the tolerance (the true composition is then outside) and at least 0.1% of
  // the mass, over a further 1% of the mass, 100 per side evenly spaced (the m/z rule's 5-50 m/z is about 0.1-1.2% of the mass)
  const double first = std::max(2.0 * tolerance, 0.001 * ion_mass), span = 0.01 * ion_mass;
  int one = 0;
  for (int side = -1; side <= 1; side += 2)
  {
    for (int i = 0; i < 100; i++)
    {
      const double offset = side * (first + span * (i + 0.5) / 100.0);
      if (oligomerCandidatesByMass(proteins, ion_mass + offset, tolerance).size() == 1) one++;
    }
  }
  return one / 200.0;
}

void FLASHAnnotatorAlgorithm::ensureIsotopeTable_(double mass)
{
  mass = std::min(mass, max_mass_);
  if (table_min_rel_iso_ == min_rel_iso_ && table_.max_mass >= mass && ! table_.apex_pos.empty()) return;

  // bins at min_mass_ + b * bin_width_ (50, 75, ... Da) as PrecalculatedAveragine(50, max mass, 25) in
  // SpectralDeconvolution::calculateAveragine, up to the bin nearest to mass
  const int bin_count = std::max(2, (int)std::floor((mass - min_mass_) / bin_width_) + 2);
  const double top_mass = min_mass_ + (bin_count - 1) * bin_width_;

  CoarseIsotopePatternGenerator generator(300);
  auto max_iso = generator.estimateFromPeptideWeight(top_mass);
  max_iso.trimRight(0.0001 * max_iso.getMostAbundant().getIntensity());
  const int max_isotope = std::max(200, (int)max_iso.size());

  std::vector<std::vector<int>> iso_index(bin_count);
  std::vector<std::vector<double>> iso_rel(bin_count);
  std::vector<int> apex_pos(bin_count, 0), mono_pos(bin_count, -1);

  // the distribution of a bin does not depend on the other bins, so chunks of bins are computed in parallel, each by its
  // own PrecalculatedAveragine. Each bin is then flattened into its kept peaks.
  const int chunk_size = 100;
  const int chunk_count = (bin_count + chunk_size - 1) / chunk_size;
#pragma omp parallel for schedule(dynamic)
  for (int c = 0; c < chunk_count; c++)
  {
    const int first = c * chunk_size;
    const int last = std::min(bin_count, first + chunk_size) - 1;
    CoarseIsotopePatternGenerator chunk_generator(max_isotope);
    FLASHHelperClasses::PrecalculatedAveragine avg(min_mass_ + first * bin_width_, min_mass_ + last * bin_width_, bin_width_, chunk_generator, false);
    for (int b = first; b <= last; b++)
    {
      const IsotopeDistribution iso = avg.get(min_mass_ + b * bin_width_);
      Size apex = 0;
      for (Size k = 1; k < iso.size(); k++)
      {
        if (iso[k].getIntensity() > iso[apex].getIntensity()) apex = k;
      }
      const double apex_intensity = iso.size() == 0 ? 0.0 : (double)iso[apex].getIntensity();
      if (apex_intensity <= 0) continue;
      for (Size k = 0; k < iso.size(); k++)
      {
        const double rel = iso[k].getIntensity() / apex_intensity;
        if (rel <= 0 || rel < min_rel_iso_) continue;
        if (k == apex) apex_pos[b] = (int)iso_rel[b].size();
        if (k == 0) mono_pos[b] = 0;
        iso_index[b].push_back((int)k);
        iso_rel[b].push_back(rel);
      }
    }
  }

  table_ = IsotopeTable();
  table_.max_mass = top_mass;
  table_.offset.resize(bin_count + 1, 0);
  table_.apex_pos = apex_pos;
  table_.mono_pos = mono_pos;
  table_.rel_sum.resize(bin_count, 0);
  table_.rel_sum_sq.resize(bin_count, 0);
  for (int b = 0; b < bin_count; b++)
  {
    table_.offset[b] = (int)table_.iso_index.size();
    for (Size j = 0; j < iso_rel[b].size(); j++)
    {
      table_.iso_index.push_back(iso_index[b][j]);
      table_.iso_rel.push_back(iso_rel[b][j]);
      table_.rel_sum[b] += iso_rel[b][j];
      table_.rel_sum_sq[b] += iso_rel[b][j] * iso_rel[b][j];
    }
  }
  table_.offset[bin_count] = (int)table_.iso_index.size();
  table_min_rel_iso_ = min_rel_iso_;
}

int FLASHAnnotatorAlgorithm::massToBin_(double mass) const
{
  // the same rounding as PrecalculatedAveragine::massToIndex_
  int bin = (int)std::round(std::max(.0, mass - min_mass_) / bin_width_);
  return std::min(bin, (int)table_.apex_pos.size() - 1);
}

void FLASHAnnotatorAlgorithm::getIsotopeEnvelope(double mono_mass, int charge, std::vector<double>& mzs, std::vector<double>& intensities)
{
  mzs.clear();
  intensities.clear();
  if (charge <= 0 || mono_mass <= 0) return;
  ensureIsotopeTable_(mono_mass + bin_width_);
  const int bin = massToBin_(mono_mass);
  for (int j = table_.offset[bin]; j < table_.offset[bin + 1]; j++)
  {
    mzs.push_back((mono_mass + table_.iso_index[j] * Constants::C13C12_MASSDIFF_U + charge * Constants::PROTON_MASS_U) / charge);
    intensities.push_back(table_.iso_rel[j]);
  }
}

bool FLASHAnnotatorAlgorithm::getFragments(const PrSM& prsm, std::vector<Fragment>& fragments, std::vector<Fragment>* span_fragments) const
{
  fragments.clear();
  if (span_fragments != nullptr) span_fragments->clear();
  const auto& aa = residueMasses();
  const int length = (int)prsm.sequence.size();
  std::vector<double> prefix_mass(length + 1, .0);
  for (int i = 0; i < length; i++)
  {
    double m = aa[(unsigned char)prsm.sequence[i]];
    if (m <= 0) return false;
    prefix_mass[i + 1] = prefix_mass[i] + m;
  }

  // modification ranges, clamped into the proteoform
  std::vector<std::pair<int, int>> ranges;
  ranges.reserve(prsm.modifications.size());
  for (const auto& mod : prsm.modifications)
  {
    int s = std::max(0, std::min(length - 1, std::min(mod.start, mod.end)));
    int e = std::max(0, std::min(length - 1, std::max(mod.start, mod.end)));
    ranges.emplace_back(s, e);
  }

  fragments.reserve(2 * ion_types_.size() * (Size)std::max(0, length));
  for (int t = 0; t < (int)ion_types_.size(); t++)
  {
    const bool prefix = ion_is_prefix_[t];
    if ((prefix && ! prsm.known_n_term) || (! prefix && ! prsm.known_c_term)) continue;
    for (int len = 1; len < length; len++)
    {
      // residues [first, last] of the fragment
      const int first = prefix ? 0 : length - len;
      const int last = prefix ? len - 1 : length - 1;
      double mod_mass = 0;
      bool split = false;
      for (Size m = 0; m < ranges.size(); m++)
      {
        if (ranges[m].first >= first && ranges[m].second <= last) { mod_mass += prsm.modifications[m].mass; }
        else if (ranges[m].second >= first && ranges[m].first <= last)
        {
          split = true; // the fragment contains only part of the modification range: its mass is unknown
        }
      }
      if (split && span_fragments == nullptr) continue;

      Fragment f;
      f.ion_type = t;
      f.length = len;
      f.bond = prefix ? len : length - len;
      f.mono_mass = prefix_mass[last + 1] - prefix_mass[first] + ion_shifts_[t] + mod_mass;
      if (f.mono_mass <= 0 || f.mono_mass > max_mass_) continue;
      f.max_charge = (int)std::floor(f.mono_mass / min_mass_per_charge_);
      if (prsm.precursor_charge > 0) f.max_charge = std::min(f.max_charge, prsm.precursor_charge);
      if (f.max_charge < 1) continue;
      (split ? *span_fragments : fragments).push_back(f);
    }
  }
  return true;
}

bool FLASHAnnotatorAlgorithm::matchEnvelope_(const PeakArrays& spec, const PeakOccupancy& occupancy, double mono_mass, int bin, int z, double cal_factor,
                                             EnvelopeMatch& match) const
{
  const int begin = table_.offset[bin];
  if (requiredPeaks_(table_.offset[bin + 1] - begin) < 0) return false;
  // predicted m/z on the observed scale (observed / cal_factor is the calibrated m/z), and the tolerance with it
  const double scale = cal_factor / z;
  const double base = mono_mass + z * Constants::PROTON_MASS_U;
  const double tol = tol_ * 1e-6;
  // the most abundant peak is required: not searched if its window holds no peak (most envelopes)
  const double target = (base + table_.iso_index[begin + table_.apex_pos[bin]] * Constants::C13C12_MASSDIFF_U) * scale;
  if (! occupancy.mayHavePeak(target - target * tol, target + target * tol)) return false;
  return searchEnvelope_(spec, occupancy, base, scale, bin, match);
}

bool FLASHAnnotatorAlgorithm::searchEnvelope_(const PeakArrays& spec, const PeakOccupancy& occupancy, double base, double scale, int bin,
                                              EnvelopeMatch& match) const
{
  const int begin = table_.offset[bin];
  const int end = table_.offset[bin + 1];
  const int predicted = end - begin;
  const int required = requiredPeaks_(predicted);
  const int size = (int)spec.mzs.size();
  const int apex = begin + table_.apex_pos[bin];
  const double tol = tol_ * 1e-6;

  // the most abundant peak first: it is required
  double target = (base + table_.iso_index[apex] * Constants::C13C12_MASSDIFF_U) * scale;
  int apex_lb;
  const int apex_peak = nearestPeak(spec, 0, size, target, target * tol, apex_lb);
  if (apex_peak < 0) return false;
  const double apex_low = target - target * tol;

  match.peaks.clear();
  match.peaks.push_back(apex_peak);
  // intensities relative to the observed most abundant peak (cosine and Pearson are scale free)
  const double apex_intensity = spec.intensities[apex_peak];
  double sxy = table_.iso_rel[apex], sy = 1.0, syy = 1.0, intensity = apex_intensity;
  int matched = 1;
  int unsearched = predicted - 1;

  // isotope peaks above the most abundant one, in increasing m/z. A window that holds no peak is not searched (the search finds
  // none), so lb, where the next search starts, does not move up to it: caught up if a later window starts below a skipped one
  int lb = apex_lb;
  bool skipped = false;
  double skipped_low = 0; // the highest start of the windows skipped since the last search
  for (int j = apex + 1; j < end; j++)
  {
    target = (base + table_.iso_index[j] * Constants::C13C12_MASSDIFF_U) * scale;
    const double w = target * tol;
    int peak = -1;
    if (occupancy.mayHavePeak(target - w, target + w))
    {
      if (skipped && target - w < skipped_low) lb = std::max(lb, firstPeakAtOrAbove(spec, skipped_low));
      skipped = false;
      peak = nearestPeak(spec, lb, size, target, w, lb);
    }
    else if (! skipped || target - w > skipped_low)
    {
      skipped = true;
      skipped_low = target - w;
    }
    unsearched--;
    if (peak < 0)
    {
      if (matched + unsearched < required) return false;
      continue;
    }
    const double y = spec.intensities[peak] / apex_intensity;
    match.peaks.push_back(peak);
    matched++;
    sxy += table_.iso_rel[j] * y;
    sy += y;
    syy += y * y;
    intensity += spec.intensities[peak];
  }
  // and below it, in decreasing m/z. A window that holds no peak is skipped only if no earlier window started below it (its search
  // would start at its first peak and find none); lb, where the next search starts, is caught up as above
  lb = apex_lb;
  skipped = false; // skipped_low: the lowest start of the windows skipped since the last search
  double min_low = apex_low; // the lowest start of the windows so far
  for (int j = apex - 1; j >= begin; j--)
  {
    target = (base + table_.iso_index[j] * Constants::C13C12_MASSDIFF_U) * scale;
    const double w = target * tol;
    const double low = target - w;
    int peak = -1;
    if (low <= min_low && ! occupancy.mayHavePeak(low, target + w))
    {
      if (! skipped || low < skipped_low) skipped_low = low;
      skipped = true;
    }
    else
    {
      if (skipped && low > skipped_low) lb = std::min(lb, firstPeakAtOrAbove(spec, skipped_low));
      skipped = false;
      peak = nearestPeak(spec, 0, lb, target, w, lb);
    }
    min_low = std::min(min_low, low);
    unsearched--;
    if (peak < 0)
    {
      if (matched + unsearched < required) return false;
      continue;
    }
    const double y = spec.intensities[peak] / apex_intensity;
    match.peaks.push_back(peak);
    matched++;
    sxy += table_.iso_rel[j] * y;
    sy += y;
    syy += y * y;
    intensity += spec.intensities[peak];
  }
  if (matched < required) return false;

  const double sx = table_.rel_sum[bin];
  const double sxx = table_.rel_sum_sq[bin];
  const double cosine = sxy / std::sqrt(sxx * syy);
  if (cosine < min_cos_) return false;

  const double n = predicted;
  const double var = (n * sxx - sx * sx) * (n * syy - sy * sy);
  const double pearson = var > 0 ? (n * sxy - sx * sy) / std::sqrt(var) : 0.0;
  if (predicted > 2 && pearson < min_pearson_) return false; // two points always correlate perfectly

  match.matched = matched;
  match.apex_peak = apex_peak;
  match.cosine = cosine;
  match.pearson = pearson;
  match.intensity = intensity;
  return true;
}

double FLASHAnnotatorAlgorithm::calibrate_(const PeakArrays& spec, const std::vector<Fragment>& fragments, int& count, int estimate) const
{
  count = 0;
  if (spec.mzs.empty()) return 0;
  const int size = (int)spec.mzs.size();
  const double min_mz = spec.mzs.front();
  const double max_mz = spec.mzs.back();
  const bool window = estimate == 3, densest = estimate == 1;
  constexpr double window_range = 30.0; // ppm, the search range of the window estimate
  const double tol = (window ? window_range : cal_tol_) * 1e-6;
  const double isotope_tol = 0.5 * tol_ * 1e-6; // window: the isotopes of an envelope share its offset
  std::vector<double> errors;

  for (const auto& f : fragments)
  {
    if (! ion_for_calibration_[f.ion_type]) continue;
    const int bin = massToBin_(f.mono_mass);
    const int begin = table_.offset[bin];
    const int end = table_.offset[bin + 1];
    const int predicted = end - begin;
    if (predicted < min_peaks_) continue;
    const int apex = begin + table_.apex_pos[bin];
    const int mono = table_.mono_pos[bin] < 0 ? -1 : begin + table_.mono_pos[bin];

    for (int z = 1; z <= f.max_charge; z++)
    {
      const double base = f.mono_mass + z * Constants::PROTON_MASS_U;
      const double low = (base + table_.iso_index[begin] * Constants::C13C12_MASSDIFF_U) / z;
      const double high = (base + table_.iso_index[end - 1] * Constants::C13C12_MASSDIFF_U) / z;
      if (low * (1 - tol) > max_mz) continue;
      if (high * (1 + tol) < min_mz) break; // higher charges are further below

      if (window)
      {
        // every peak within the range of the most abundant isotope is a candidate offset; it counts when the other isotopes have peaks at
        // the same offset (at least min_peaks_ of the envelope in all)
        const double apex_target = (base + table_.iso_index[apex] * Constants::C13C12_MASSDIFF_U) / z;
        for (int i = firstPeakAtOrAbove(spec, apex_target * (1 - tol)); i < size && spec.mzs[i] <= apex_target * (1 + tol); i++)
        {
          const double scale = spec.mzs[i] / apex_target;
          int matched = 1, unsearched = predicted - 1, lb = 0;
          for (int j = begin; j < end && matched + unsearched >= min_peaks_; j++)
          {
            if (j == apex) continue;
            const double t = (base + table_.iso_index[j] * Constants::C13C12_MASSDIFF_U) / z * scale;
            unsearched--;
            if (nearestPeak(spec, 0, size, t, t * isotope_tol, lb) >= 0) matched++;
          }
          if (matched >= min_peaks_) errors.push_back((scale - 1.0) * 1e6);
        }
        continue;
      }

      // the error is measured on the monoisotopic peak if it is kept and matched, else on the most abundant one
      double target = (base + table_.iso_index[apex] * Constants::C13C12_MASSDIFF_U) / z;
      int apex_lb, lb;
      const int apex_peak = nearestPeak(spec, 0, size, target, target * tol, apex_lb);
      int mono_peak = -1;
      if (mono >= 0 && mono != apex)
      {
        const double mono_target = base / z;
        mono_peak = nearestPeak(spec, 0, apex_lb, mono_target, mono_target * tol, lb);
      }
      else if (mono == apex) { mono_peak = apex_peak; }
      if (apex_peak < 0 && mono_peak < 0) continue;

      int matched = (apex_peak >= 0 ? 1 : 0) + (mono >= 0 && mono != apex && mono_peak >= 0 ? 1 : 0);
      int unsearched = predicted - 1 - (mono >= 0 && mono != apex ? 1 : 0);
      bool fail = matched + unsearched < min_peaks_;
      lb = apex_lb;
      for (int j = apex + 1; j < end && ! fail; j++)
      {
        target = (base + table_.iso_index[j] * Constants::C13C12_MASSDIFF_U) / z;
        unsearched--;
        if (nearestPeak(spec, lb, size, target, target * tol, lb) >= 0) matched++;
        else fail = matched + unsearched < min_peaks_;
      }
      lb = apex_lb;
      for (int j = apex - 1; j >= begin && ! fail; j--)
      {
        if (j == mono) continue;
        target = (base + table_.iso_index[j] * Constants::C13C12_MASSDIFF_U) / z;
        unsearched--;
        if (nearestPeak(spec, 0, lb, target, target * tol, lb) >= 0) matched++;
        else fail = matched + unsearched < min_peaks_;
      }
      if (fail || matched < min_peaks_) continue;

      const int ref = mono_peak >= 0 ? mono : apex;
      const int ref_peak = mono_peak >= 0 ? mono_peak : apex_peak;
      const double expected = (base + table_.iso_index[ref] * Constants::C13C12_MASSDIFF_U) / z;
      errors.push_back((spec.mzs[ref_peak] - expected) / expected * 1e6);
    }
  }

  count = (int)errors.size();
  if (count < min_calibration_envelopes_) return 0;
  if (densest || window)
  {
    double offset = 0;
    int in_window = 0;
    return densestErrorWindow(errors, window ? window_range : cal_tol_, offset, in_window, 10.0, min_calibration_envelopes_) ? offset : 0.0;
  }
  const Size mid = errors.size() / 2;
  std::nth_element(errors.begin(), errors.begin() + mid, errors.end());
  double median = errors[mid];
  if (errors.size() % 2 == 0)
  {
    median = (median + *std::max_element(errors.begin(), errors.begin() + mid)) / 2.0;
  }
  return median;
}

bool FLASHAnnotatorAlgorithm::densestErrorWindow(std::vector<double> errors, double range, double& offset, int& count, double window, int min_count,
                                                double p_max)
{
  offset = 0;
  count = 0;
  if (errors.empty() || range <= 0) return false;
  std::sort(errors.begin(), errors.end());
  Size best_first = 0, best_count = 0, last = 0;
  for (Size first = 0; first < errors.size(); first++)
  {
    while (last < errors.size() && errors[last] - errors[first] <= window) last++;
    if (last - first > best_count)
    {
      best_count = last - first;
      best_first = first;
    }
  }
  const double expected = std::max(0.5, (double)errors.size() * window / (2 * range));
  if ((int)best_count < min_count || boost::math::gamma_p((double)best_count, expected) >= p_max) return false; // P(X >= k), X ~ Poisson
  count = (int)best_count;
  const Size mid = best_first + best_count / 2;
  offset = best_count % 2 == 1 ? errors[mid] : 0.5 * (errors[mid - 1] + errors[mid]);
  return true;
}

void FLASHAnnotatorAlgorithm::annotateOne_(const PeakArrays& spec, const std::vector<double>& sorted_intensities, const PrSM& prsm, Result& result,
                                          int estimate) const
{
  if (estimate < 0 && calibration_estimate_ == 2 && calibrate_on_)
  {
    Result other;
    annotateOne_(spec, sorted_intensities, prsm, result, 0);
    annotateOne_(spec, sorted_intensities, prsm, other, 1);
    // the scores are computed later, over the PrSMs of a spectrum: here the matched fragments beyond the PrSM's own decoy fragments decide
    const double sets = std::max<double>(1.0, (double)decoy_shifts_.size());
    if (other.matched_fragments - other.decoy_matched_fragments / sets > result.matched_fragments - result.decoy_matched_fragments / sets) result = std::move(other);
    return;
  }
  const int used_estimate = estimate < 0 ? calibration_estimate_ : estimate;
  auto density_at = [&spec](double mz) { return densityAt_(spec, mz); };
  auto rank_of = [&sorted_intensities](double intensity) { return rankOf_(sorted_intensities, intensity); };
  std::vector<Fragment> fragments, span_fragments;
  if (! getFragments(prsm, fragments, &span_fragments)) return;

  const int length = (int)prsm.sequence.size();
  result.annotated = true;
  result.envelopes.clear();

  int cal_count = 0;
  const double cal_ppm = calibrate_on_ ? calibrate_(spec, fragments, cal_count, used_estimate) : 0.0;
  const double cal_factor = 1.0 + cal_ppm * 1e-6;
  result.calibration_ppm = cal_ppm;
  result.calibration_envelopes = cal_count;

  const bool empty = spec.mzs.empty();
  const double min_mz = empty ? 0 : spec.mzs.front();
  const double max_mz = empty ? 0 : spec.mzs.back();
  const double tol = tol_ * 1e-6;
  PeakOccupancy occupancy;
  occupancy.build(spec);

  // ion types read from the spectrum: fragments of the ion types it does not support are dropped before anything is counted
  if (detect_ion_types_ && decoy_shifts_.size() >= 2)
  {
    const std::vector<char> keep = empty ? std::vector<char>(ion_types_.size(), 0) : detectIonTypes_(spec, occupancy, fragments, cal_factor, length);
    auto dropped = [&keep](const Fragment& f) { return ! keep[f.ion_type]; };
    fragments.erase(std::remove_if(fragments.begin(), fragments.end(), dropped), fragments.end());
    span_fragments.erase(std::remove_if(span_fragments.begin(), span_fragments.end(), dropped), span_fragments.end());
    for (Size t = 0; t < ion_types_.size(); t++)
    {
      if (! keep[t]) continue;
      if (! result.detected_ion_types.empty()) result.detected_ion_types += ",";
      result.detected_ion_types += ion_types_[t];
    }
    if (result.detected_ion_types.empty()) result.detected_ion_types = "none";
  }

  // fragment hypotheses (ion type group, length): ion types whose envelopes fall on the same peaks count once
  const int hypothesis_count = ion_group_count_ * std::max(1, length);
  std::vector<char> testable(hypothesis_count, 0), matched(hypothesis_count, 0);

  // target fragments: every accepted envelope is recorded
  std::vector<char> covered(std::max(1, length), 0);
  std::vector<char> terminal_peaks(spec.mzs.size(), 0); // peaks of accepted terminal envelopes
  EnvelopeMatch match;
  for (const auto& f : fragments)
  {
    if (empty) break; // nothing can match; no hypothesis is testable
    const int bin = massToBin_(f.mono_mass);
    const int predicted = table_.offset[bin + 1] - table_.offset[bin];
    if (requiredPeaks_(predicted) < 0) continue; // can never be accepted, not a hypothesis
    const double apex_shift = table_.iso_index[table_.offset[bin] + table_.apex_pos[bin]] * Constants::C13C12_MASSDIFF_U;
    const int hypothesis = ion_group_[f.ion_type] * length + f.length;
    for (int z = 1; z <= f.max_charge; z++)
    {
      const double apex_mz = (f.mono_mass + apex_shift + z * Constants::PROTON_MASS_U) / z;
      const double observed = apex_mz * cal_factor;
      if (observed * (1 - tol) > max_mz) continue;
      if (observed * (1 + tol) < min_mz) break; // higher charges are further below
      testable[hypothesis] = 1;
      if (! matchEnvelope_(spec, occupancy, f.mono_mass, bin, z, cal_factor, match)) continue;
      matched[hypothesis] = 1;
      covered[f.bond] = 1;
      for (int k : match.peaks) terminal_peaks[k] = 1;

      Envelope e;
      e.ion_type = f.ion_type;
      e.length = f.length;
      e.bond = f.bond;
      e.charge = z;
      e.mono_mass = f.mono_mass;
      e.most_abundant_mz = apex_mz;
      e.matched_peaks = match.matched;
      e.predicted_peaks = predicted;
      e.cosine = match.cosine;
      e.pearson = match.pearson;
      e.intensity = match.intensity;
      e.ppm_error = (spec.mzs[match.apex_peak] / cal_factor - apex_mz) / apex_mz * 1e6;
      e.intensity_rank = rank_of(spec.intensities[match.apex_peak]);
      e.local_density = density_at(spec.mzs[match.apex_peak]);
      result.envelopes.push_back(e);
    }
  }
  // fragments across an unlocalized modification range: their mass is unknown, so they are never matched, but they are hypotheses the
  // proteoform makes (a long range would otherwise shrink the hypotheses to the few fragments outside it and inflate the score)
  for (const auto& f : span_fragments)
  {
    if (empty) break;
    const int bin = massToBin_(f.mono_mass);
    if (requiredPeaks_(table_.offset[bin + 1] - table_.offset[bin]) < 0) continue;
    const double apex_shift = table_.iso_index[table_.offset[bin] + table_.apex_pos[bin]] * Constants::C13C12_MASSDIFF_U;
    for (int z = 1; z <= f.max_charge; z++)
    {
      const double observed = (f.mono_mass + apex_shift + z * Constants::PROTON_MASS_U) / z * cal_factor;
      if (observed * (1 - tol) > max_mz) continue;
      if (observed * (1 + tol) < min_mz) break;
      testable[ion_group_[f.ion_type] * length + f.length] = 1;
      break;
    }
  }
  const int hypotheses = (int)std::count(testable.begin(), testable.end(), 1);
  const int matched_hypotheses = (int)std::count(matched.begin(), matched.end(), 1);

  // decoy fragments: each target fragment (its isotope pattern and charges) moved by a mass shift; counts only, and only
  // for the testable target hypotheses, so that at most K * n decoy hypotheses match
  int decoy_matched = 0;
  std::vector<char> decoy_matched_hypothesis(hypothesis_count, 0);
  for (Size s = 0; s < decoy_shifts_.size() && hypotheses > 0; s++)
  {
    const double shift = decoy_shifts_[s];
    std::fill(decoy_matched_hypothesis.begin(), decoy_matched_hypothesis.end(), 0);
    for (Size i = 0; i < fragments.size() + span_fragments.size(); i++)
    {
      const auto& f = i < fragments.size() ? fragments[i] : span_fragments[i - fragments.size()];
      const int hypothesis = ion_group_[f.ion_type] * length + f.length;
      if (! testable[hypothesis] || (decoy_matched_hypothesis[hypothesis] && ! report_decoys_)) continue;
      const double mono_mass = f.mono_mass + shift;
      if (mono_mass <= 0) continue;
      const int bin = massToBin_(f.mono_mass);
      if (requiredPeaks_(table_.offset[bin + 1] - table_.offset[bin]) < 0) continue;
      const double apex_shift = table_.iso_index[table_.offset[bin] + table_.apex_pos[bin]] * Constants::C13C12_MASSDIFF_U;
      for (int z = 1; z <= f.max_charge; z++)
      {
        const double apex_mz = (mono_mass + apex_shift + z * Constants::PROTON_MASS_U) / z;
        const double observed = apex_mz * cal_factor;
        if (observed * (1 - tol) > max_mz) continue;
        if (observed * (1 + tol) < min_mz) break;
        if (matchEnvelope_(spec, occupancy, mono_mass, bin, z, cal_factor, match))
        {
          if (! decoy_matched_hypothesis[hypothesis]) decoy_matched++; // a hypothesis counts once, whatever the number of charges and ion types
          decoy_matched_hypothesis[hypothesis] = 1;
          if (! report_decoys_) break;
          Envelope e;
          e.ion_type = f.ion_type;
          e.length = f.length;
          e.bond = f.bond;
          e.charge = z;
          e.mono_mass = mono_mass;
          e.most_abundant_mz = apex_mz;
          e.matched_peaks = match.matched;
          e.predicted_peaks = table_.offset[bin + 1] - table_.offset[bin];
          e.cosine = match.cosine;
          e.pearson = match.pearson;
          e.intensity = match.intensity;
          e.ppm_error = (spec.mzs[match.apex_peak] / cal_factor - apex_mz) / apex_mz * 1e6;
          e.intensity_rank = rank_of(spec.intensities[match.apex_peak]);
          e.local_density = density_at(spec.mzs[match.apex_peak]);
          e.decoy_shift = shift;
          result.envelopes.push_back(e);
        }
      }
    }
  }

  int covered_bonds = 0;
  for (int b = 1; b < length; b++)
  {
    covered_bonds += covered[b];
  }
  result.covered_bonds = covered_bonds;
  result.coverage = length > 1 ? 100.0 * covered_bonds / (length - 1) : 0.0;
  result.matched_fragments = matched_hypotheses;
  result.fragment_hypotheses = hypotheses;
  result.decoy_matched_fragments = decoy_matched;

  if (! internal_on_ || empty || length < 5) return;
  // undetermined N-terminus (with or without a determined C-terminus): a b ion of the proteoform that really starts at residue i has
  // exactly the mass of an internal b/y piece starting at i, so no internal piece is tested, counted or reported. An undetermined
  // C-terminus alone does not have this problem (a y ion differs from the internal piece by water).
  if (! prsm.known_n_term) return;

  // internal pieces [first, last], both ends inside the proteoform, 2 .. internal_max_length residues, every internal ion type
  const auto& aa = residueMasses();
  std::vector<double> prefix(length + 1, .0);
  for (int i = 0; i < length; i++)
  {
    prefix[i + 1] = prefix[i] + aa[(unsigned char)prsm.sequence[i]];
  }
  InternalPieces pieces;
  pieces.length = length;
  pieces.offsets = (int)internal_offsets_.size();
  pieces.max_length = internal_max_length_;
  pieces.base.assign(length, 0);
  int total = 0;
  for (int first = 1; first < length; first++)
  {
    pieces.base[first] = total;
    if (first <= length - 3) total += (pieces.lastMax(first) - first) * pieces.offsets;
  }
  pieces.mono_mass.assign(total, -1.0);
  pieces.max_charge.assign(total, 0);
  int testable_pieces = 0; // pieces (first, last) testable with at least one internal ion type
  for (int first = 1; first <= length - 3; first++)
  {
    for (int last = first + 1; last <= pieces.lastMax(first); last++)
    {
      double mass = prefix[last + 1] - prefix[first];
      bool split = false;
      for (const auto& mod : prsm.modifications)
      {
        const int ms = std::min(mod.start, mod.end), me = std::max(mod.start, mod.end);
        if (ms >= first && me <= last) mass += mod.mass;
        else if (me >= first && ms <= last) split = true; // the piece splits the modification range: its mass is unknown
      }
      if (split) continue;
      bool testable = false;
      for (int o = 0; o < pieces.offsets; o++)
      {
        const double mono_mass = mass + internal_offsets_[o];
        if (mono_mass <= 0 || mono_mass > max_mass_) continue;
        int max_charge = (int)std::floor(mono_mass / min_mass_per_charge_);
        if (prsm.precursor_charge > 0) max_charge = std::min(max_charge, prsm.precursor_charge);
        if (max_charge < 1) continue;
        const int bin = massToBin_(mono_mass);
        if (table_.offset[bin + 1] - table_.offset[bin] < min_peaks_) continue;
        // testable: a charge whose most abundant peak lies in the spectrum's m/z range
        const double apex_shift = table_.iso_index[table_.offset[bin] + table_.apex_pos[bin]] * Constants::C13C12_MASSDIFF_U;
        bool in_range = false;
        for (int z = 1; z <= max_charge && ! in_range; z++)
        {
          const double observed = (mono_mass + apex_shift + z * Constants::PROTON_MASS_U) / z * cal_factor;
          in_range = observed * (1 - tol) <= max_mz && observed * (1 + tol) >= min_mz;
        }
        if (! in_range) continue;
        const int idx = pieces.index(first, last, o);
        pieces.mono_mass[idx] = mono_mass;
        pieces.max_charge[idx] = max_charge;
        testable = true;
      }
      if (testable) testable_pieces++;
    }
  }

  // mass errors of internal pieces are measured from the line in m/z through the errors of the terminal envelopes of this PrSM, and
  // the tolerance follows the spread of those errors around the line: the terminal fragments tell how accurate this spectrum is
  double line_offset = 0, line_slope = 0, internal_tol_ppm = tol_;
  if (internal_tol_ >= 0)
  {
    std::vector<double> xs, ys;
    for (const auto& e : result.envelopes)
    {
      if (e.first >= 0 || e.decoy_shift != 0) continue;
      xs.push_back(e.most_abundant_mz);
      ys.push_back(e.ppm_error);
    }
    bool line = false;
    if (xs.size() >= 8)
    {
      const auto [x_min, x_max] = std::minmax_element(xs.begin(), xs.end());
      if (*x_max - *x_min > 200.0)
      {
        const double n = (double)xs.size();
        const double mx = std::accumulate(xs.begin(), xs.end(), 0.0) / n, my = std::accumulate(ys.begin(), ys.end(), 0.0) / n;
        double sxx = 0, sxy = 0;
        for (Size k = 0; k < xs.size(); k++)
        {
          sxx += (xs[k] - mx) * (xs[k] - mx);
          sxy += (xs[k] - mx) * (ys[k] - my);
        }
        line_slope = sxy / sxx;
        line_offset = my - line_slope * mx;
        line = true;
        if (internal_tol_ == 0)
        {
          // twice the spread: the range from the 16th to the 84th percentile of the errors around the line
          std::vector<double> res(xs.size());
          for (Size k = 0; k < xs.size(); k++) res[k] = ys[k] - (line_offset + line_slope * xs[k]);
          std::sort(res.begin(), res.end());
          auto quantile = [&res](double q) {
            const double pos = q * (res.size() - 1);
            const Size lo = (Size)std::floor(pos);
            const Size hi = std::min(res.size() - 1, lo + 1);
            return res[lo] + (pos - lo) * (res[hi] - res[lo]);
          };
          internal_tol_ppm = std::min(tol_, std::max(1.0, quantile(0.84) - quantile(0.16)));
        }
      }
    }
    if (internal_tol_ > 0) internal_tol_ppm = std::min(tol_, internal_tol_);
    (void)line;
  }

  // the target and, when chance is to be measured, the decoy shifts
  const bool from_decoys = internal_alpha_ > 0 && decoy_shifts_.size() >= 2;
  const bool decoy_worlds = from_decoys || report_decoys_;
  std::vector<InternalWorld> worlds(1 + (decoy_worlds ? decoy_shifts_.size() : 0));
  matchInternal_(spec, occupancy, sorted_intensities, pieces, terminal_peaks, cal_factor, 0.0, line_offset, line_slope, internal_tol_ppm, true, worlds[0]);
  for (Size s = 0; decoy_worlds && s < decoy_shifts_.size(); s++)
  {
    matchInternal_(spec, occupancy, sorted_intensities, pieces, terminal_peaks, cal_factor, decoy_shifts_[s], line_offset, line_slope, internal_tol_ppm,
                   report_decoys_, worlds[s + 1]);
  }

  // pieces a tag needs at each cleavage: from the decoy shifts (every second shift chooses; the others measure the chance), or fixed
  std::array<int, 3> tag_pieces {0, 0, 0};
  std::vector<Size> judging;
  const bool high_charge = charge_switch_ > 0 && prsm.precursor_mz > 0 && 1000.0 / prsm.precursor_mz > charge_switch_;
  if (from_decoys)
  {
    std::vector<Size> choosing;
    for (Size s = 0; s < decoy_shifts_.size(); s++) (s % 2 == 0 ? choosing : judging).push_back(s + 1);
    tag_pieces = chooseTagLengths_(prsm.sequence, worlds, choosing);
  }
  else
  {
    tag_pieces = {high_charge ? min_run_pro_ : min_run_asp_, high_charge ? min_run_asp_ : min_run_pro_, min_run_other_};
    for (Size s = 0; decoy_worlds && s < decoy_shifts_.size(); s++) judging.push_back(s + 1);
  }
  const int never = std::numeric_limits<int>::max() / 2;
  std::vector<int> site_min_run(length, never);
  for (int a = 0; a + 1 < length; a++)
  {
    const bool asp = prsm.sequence[a] == 'D' || prsm.sequence[a] == 'd';
    const bool pro = prsm.sequence[a + 1] == 'P' || prsm.sequence[a + 1] == 'p';
    int pieces_needed = tag_pieces[asp ? 0 : (pro ? 1 : 2)];
    // fixed lengths: a cleavage after Asp and before Pro takes the smaller of the two
    if (! from_decoys && asp && pro) pieces_needed = std::min(tag_pieces[0], tag_pieces[1]);
    if (pieces_needed > 0) site_min_run[a] = pieces_needed;
  }

  // no extension where the proteoform's start or end is undetermined: its "internal" pieces may touch the real terminus
  const int extension_min_run = (prsm.known_n_term && prsm.known_c_term) ? extension_min_run_ : 0;
  std::vector<char> authentic, decoy_authentic;
  const auto counted = countInternal_(pieces, worlds[0], site_min_run, extension_min_run, std::vector<char>(length, 0), true, result.envelopes, authentic);

  auto new_bonds = [&covered, length](const std::set<std::pair<int, int>>& counted_pieces) {
    std::vector<char> added(length + 1, 0);
    for (const auto& [first, last] : counted_pieces)
    {
      added[first] = 1;    // bond between first - 1 and first
      added[last + 1] = 1; // bond between last and last + 1
    }
    int n = 0;
    for (int b = 1; b < length; b++) n += added[b] && ! covered[b];
    return n;
  };
  int decoy_counted = -1;
  double chance_bonds = 0;
  for (Size s = 0; decoy_worlds && s < decoy_shifts_.size(); s++)
  {
    decoy_counted = std::max(0, decoy_counted);
    const auto decoy_pieces = countInternal_(pieces, worlds[s + 1], site_min_run, extension_min_run, authentic, report_decoys_, result.envelopes, decoy_authentic);
    decoy_counted += (int)decoy_pieces.size();
    if (std::find(judging.begin(), judging.end(), s + 1) != judging.end()) chance_bonds += new_bonds(decoy_pieces);
  }

  std::vector<char> covered_all = covered;
  for (const auto& [first, last] : counted)
  {
    covered_all[first] = 1;    // bond between first - 1 and first
    covered_all[last + 1] = 1; // bond between last and last + 1
  }
  int covered_all_bonds = 0;
  for (int b = 1; b < length; b++)
  {
    covered_all_bonds += covered_all[b];
  }
  result.internal_hypotheses = testable_pieces;
  result.internal_matched = (int)counted.size();
  result.internal_decoy_matched = decoy_counted;
  result.authentic_cleavages = (int)std::count(authentic.begin(), authentic.end(), 1);
  result.covered_bonds_with_internal = covered_all_bonds;
  result.coverage_with_internal = 100.0 * covered_all_bonds / (length - 1);
  result.internal_chance_bonds = judging.empty() ? -1.0 : chance_bonds / judging.size();
  result.internal_tag_pieces_asp = tag_pieces[0];
  result.internal_tag_pieces_pro = tag_pieces[1];
  result.internal_tag_pieces_other = tag_pieces[2];
  result.internal_tol_ppm = internal_tol_ppm;
  result.internal_line_offset = line_offset;
  result.internal_line_slope = line_slope;
}

std::vector<char> FLASHAnnotatorAlgorithm::detectIonTypes_(const PeakArrays& spec, const PeakOccupancy& occupancy, const std::vector<Fragment>& fragments,
                                                           double cal_factor, int length) const
{
  const int types = (int)ion_types_.size();
  auto index_of = [this](const std::string& name) {
    const auto it = std::find(ion_types_.begin(), ion_types_.end(), name);
    return it == ion_types_.end() ? -1 : (int)(it - ion_types_.begin());
  };
  // loss check: one more world holding the water losses of the y ions (y - H2O), the reference rate of neutral losses for the z forms
  const int y_index = loss_check_ ? index_of("y") : -1;
  const int loss_world = y_index >= 0 ? 1 + (int)decoy_shifts_.size() : -1;
  const int worlds = 1 + (int)decoy_shifts_.size() + (loss_world >= 0 ? 1 : 0); // 0: target, s + 1: decoy shift s, last: y - H2O
  constexpr double water_mass = 18.0105646863;
  const int width = std::max(1, length);
  std::vector<char> bonds((Size)worlds * types * width, 0); // [world][type][bond]: an envelope of the type matched at the bond
  auto at = [&](int w, int t, int b) -> char& { return bonds[((Size)w * types + t) * width + b]; };
  const double min_mz = spec.mzs.front(), max_mz = spec.mzs.back(), tol = tol_ * 1e-6;
  EnvelopeMatch match;
  for (int w = 0; w < worlds; w++)
  {
    const double shift = w == 0 ? 0.0 : (w == loss_world ? -water_mass : decoy_shifts_[w - 1]);
    for (const auto& f : fragments)
    {
      if (f.bond < 0 || f.bond >= width || at(w, f.ion_type, f.bond)) continue;
      if (w == loss_world && f.ion_type != y_index) continue;
      const double mono_mass = f.mono_mass + shift;
      if (mono_mass <= 0) continue;
      const int bin = massToBin_(f.mono_mass); // the isotope pattern of the target fragment, as for the decoy fragments of the score
      if (requiredPeaks_(table_.offset[bin + 1] - table_.offset[bin]) < 0) continue;
      const double apex_shift = table_.iso_index[table_.offset[bin] + table_.apex_pos[bin]] * Constants::C13C12_MASSDIFF_U;
      for (int z = 1; z <= f.max_charge; z++)
      {
        const double observed = (mono_mass + apex_shift + z * Constants::PROTON_MASS_U) / z * cal_factor;
        if (observed * (1 - tol) > max_mz) continue;
        if (observed * (1 + tol) < min_mz) break;
        if (! matchEnvelope_(spec, occupancy, mono_mass, bin, z, cal_factor, match)) continue;
        at(w, f.ion_type, f.bond) = 1;
        break;
      }
    }
  }

  // candidate sets: complementary ion types together; a type given without its partner alone
  std::vector<std::vector<int>> sets;
  std::vector<char> placed(types, 0);
  auto add_set = [&](std::vector<int> members) {
    members.erase(std::remove(members.begin(), members.end(), -1), members.end());
    if (members.empty()) return;
    for (int m : members) placed[m] = 1;
    sets.push_back(members);
  };
  add_set({index_of("b"), index_of("y")});
  add_set({index_of("a"), index_of("x")});
  const int c = index_of("c");
  bool c_paired = false;
  for (const char* zname : {"z", "zp1", "zp2"})
  {
    const int zi = index_of(zname);
    if (zi < 0) continue;
    if (c >= 0) { add_set({c, zi}); c_paired = true; }
    else add_set({zi});
  }
  if (c >= 0 && ! c_paired) add_set({c});
  for (int t = 0; t < types; t++)
  {
    if (! placed[t]) add_set({t});
  }

  std::vector<Size> choosing;
  for (Size s = 0; s < decoy_shifts_.size(); s += 2) choosing.push_back(s + 1);
  std::vector<char> keep(types, 0), covered(width, 0), set_done(sets.size(), 0);
  auto uncovered_bonds = [&](int w, const std::vector<int>& set) {
    int n = 0;
    for (int b = 1; b < length; b++)
    {
      if (covered[b]) continue;
      for (int t : set)
      {
        if (at(w, t, b)) { n++; break; }
      }
    }
    return n;
  };
  std::vector<char> z_form(types, 0);
  if (loss_world >= 0)
  {
    for (const char* zname : {"z", "zp1", "zp2"})
    {
      if (index_of(zname) >= 0) z_form[index_of(zname)] = 1;
    }
  }
  // the members of a set that are tested: with the loss check and c not yet kept, a z form only if its bonds not yet covered exceed
  // those of y - H2O (y - NH3 has the z mass)
  auto tested_members = [&](const std::vector<int>& set) {
    std::vector<int> members;
    for (int t : set)
    {
      if (z_form[t] && (c < 0 || ! keep[c]))
      {
        const int k = uncovered_bonds(0, {t});
        const double losses = std::max(0.5, (double)uncovered_bonds(loss_world, {y_index}));
        if (k == 0 || boost::math::gamma_p((double)k, losses) >= 0.01) continue;
      }
      members.push_back(t);
    }
    return members;
  };
  std::vector<std::vector<int>> tested(sets.size());
  while (true)
  {
    const Size left = (Size)std::count(set_done.begin(), set_done.end(), 0);
    if (left == 0) break;
    double best_p = 2.0;
    int best = -1;
    for (Size i = 0; i < sets.size(); i++)
    {
      if (set_done[i]) continue;
      tested[i] = tested_members(sets[i]);
      if (tested[i].empty()) continue;
      const int k = uncovered_bonds(0, tested[i]);
      double lambda = 0;
      for (Size w : choosing) lambda += uncovered_bonds((int)w, tested[i]);
      lambda = std::max(0.5, lambda / (double)choosing.size());
      const double p = k > 0 ? boost::math::gamma_p((double)k, lambda) : 1.0; // P(X >= k), X ~ Poisson(lambda)
      if (p < best_p) { best_p = p; best = (int)i; }
    }
    if (best < 0 || best_p >= 0.01 / (double)left) break;
    set_done[best] = 1;
    for (int t : tested[best])
    {
      keep[t] = 1;
      for (int b = 1; b < length; b++) covered[b] |= at(0, t, b);
    }
    // a set sharing members with the kept one (c with another z form) is still tested for its other member
    for (Size i = 0; i < sets.size(); i++)
    {
      if (! set_done[i] && std::all_of(sets[i].begin(), sets[i].end(), [&keep](int t) { return keep[t] != 0; })) set_done[i] = 1;
    }
  }
  return keep;
}

void FLASHAnnotatorAlgorithm::matchInternal_(const PeakArrays& spec, const PeakOccupancy& occupancy, const std::vector<double>& sorted_intensities,
                                             const InternalPieces& pieces, const std::vector<char>& terminal_peaks, double cal_factor, double shift,
                                             double line_offset, double line_slope, double tol_ppm, bool keep_envelopes, InternalWorld& world) const
{
  const double tol = tol_ * 1e-6;
  const double min_mz = spec.mzs.front();
  const double max_mz = spec.mzs.back();
  const int length = pieces.length;
  const int offsets = pieces.offsets;

  // every piece at every charge; the envelopes of accepted pieces are kept for the record
  auto& accepted = world.accepted;
  accepted.assign(pieces.mono_mass.size(), 0);
  world.envelopes.clear();
  EnvelopeMatch match;
  for (int first = 1; first <= length - 3; first++)
  {
    for (int last = first + 1; last <= pieces.lastMax(first); last++)
    {
      for (int o = 0; o < offsets; o++)
      {
        const int idx = pieces.index(first, last, o);
        if (pieces.mono_mass[idx] < 0) continue;
        const double mono_mass = pieces.mono_mass[idx] + shift;
        if (mono_mass <= 0) continue;
        const int bin = massToBin_(pieces.mono_mass[idx]);
        const double apex_shift = table_.iso_index[table_.offset[bin] + table_.apex_pos[bin]] * Constants::C13C12_MASSDIFF_U;
        for (int z = 1; z <= pieces.max_charge[idx]; z++)
        {
          const double apex_mz = (mono_mass + apex_shift + z * Constants::PROTON_MASS_U) / z;
          const double observed = apex_mz * cal_factor;
          if (observed * (1 - tol) > max_mz) continue;
          if (observed * (1 + tol) < min_mz) break;
          if (! matchEnvelope_(spec, occupancy, mono_mass, bin, z, cal_factor, match) || terminal_peaks[match.apex_peak]) continue;
          // the most abundant peak within the internal tolerance of the line of the terminal envelopes
          const double ppm_error = (spec.mzs[match.apex_peak] / cal_factor - apex_mz) / apex_mz * 1e6;
          if (std::abs(ppm_error - (line_offset + line_slope * apex_mz)) > tol_ppm) continue;
          accepted[idx] = 1;
          if (! keep_envelopes) break;
          Envelope e;
          e.ion_type = o;
          e.first = first;
          e.length = last - first + 1;
          e.bond = first;
          e.charge = z;
          e.mono_mass = mono_mass;
          e.most_abundant_mz = apex_mz;
          e.matched_peaks = match.matched;
          e.predicted_peaks = table_.offset[bin + 1] - table_.offset[bin];
          e.cosine = match.cosine;
          e.pearson = match.pearson;
          e.intensity = match.intensity;
          e.ppm_error = ppm_error;
          e.intensity_rank = rankOf_(sorted_intensities, spec.intensities[match.apex_peak]);
          e.local_density = densityAt_(spec, spec.mzs[match.apex_peak]);
          e.decoy_shift = shift;
          world.envelopes[idx].push_back(e);
        }
      }
    }
  }

  // runs: for the cleavage after residue a and one internal ion type, accepted pieces of consecutive lengths that all end with
  // a, or all start right after it. run_end / run_start: the size of a piece's run in the group of its last / first residue.
  world.run_end.assign(accepted.size(), 0);
  world.run_start.assign(accepted.size(), 0);
  world.site_end.assign(length, 0);
  world.site_start.assign(length, 0);
  std::vector<int> run;
  auto flush = [&run](int a, std::vector<int>& run_size, std::vector<int>& site) {
    site[a] = std::max(site[a], (int)run.size());
    for (int k : run) run_size[k] = (int)run.size();
    run.clear();
  };
  for (int a = 0; a <= length - 2; a++)
  {
    for (int o = 0; o < offsets; o++)
    {
      // pieces [first, a] in order of increasing length
      int prev_first = -1;
      for (int first = a - 1; a <= length - 2 && first >= 1 && a - first < internal_max_length_; first--)
      {
        const int idx = pieces.index(first, a, o);
        if (! accepted[idx] || prev_first != first + 1) flush(a, world.run_end, world.site_end);
        if (accepted[idx])
        {
          run.push_back(idx);
          prev_first = first;
        }
        else prev_first = -1;
      }
      flush(a, world.run_end, world.site_end);
      // pieces [a + 1, last] in order of increasing length
      int prev_last = -1;
      for (int last = a + 2; a + 1 <= length - 3 && last <= pieces.lastMax(a + 1); last++)
      {
        const int idx = pieces.index(a + 1, last, o);
        if (! accepted[idx] || prev_last != last - 1) flush(a, world.run_start, world.site_start);
        if (accepted[idx])
        {
          run.push_back(idx);
          prev_last = last;
        }
        else prev_last = -1;
      }
      flush(a, world.run_start, world.site_start);
    }
  }
}

std::set<std::pair<int, int>> FLASHAnnotatorAlgorithm::countInternal_(const InternalPieces& pieces, const InternalWorld& world, const std::vector<int>& site_min_run,
                                                                      int extension_min_run, const std::vector<char>& given_authentic, bool record,
                                                                      std::vector<Envelope>& envelopes, std::vector<char>& authentic) const
{
  const int length = pieces.length;
  const int offsets = pieces.offsets;
  authentic.assign(length, 0);
  for (int a = 0; a < length; a++)
  {
    if (std::max(world.site_end[a], world.site_start[a]) >= site_min_run[a]) authentic[a] = 1;
  }

  std::set<std::pair<int, int>> counted;
  for (int first = 1; first <= length - 3; first++)
  {
    for (int last = first + 1; last <= pieces.lastMax(first); last++)
    {
      for (int o = 0; o < offsets; o++)
      {
        const int idx = pieces.index(first, last, o);
        if (! world.accepted[idx]) continue;
        const int a_end = last, a_start = first - 1;
        bool count = world.run_end[idx] >= site_min_run[a_end] || world.run_start[idx] >= site_min_run[a_start]; // tag pieces
        if (! count && extension_min_run > 0)
        {
          count = ((authentic[a_end] || given_authentic[a_end]) && world.run_end[idx] >= extension_min_run)
                  || ((authentic[a_start] || given_authentic[a_start]) && world.run_start[idx] >= extension_min_run);
        }
        if (! count) continue;
        counted.emplace(first, last);
        if (record)
        {
          const auto it = world.envelopes.find(idx);
          if (it != world.envelopes.end()) envelopes.insert(envelopes.end(), it->second.begin(), it->second.end());
        }
      }
    }
  }
  return counted;
}

std::array<int, 3> FLASHAnnotatorAlgorithm::chooseTagLengths_(const std::string& sequence, const std::vector<InternalWorld>& worlds,
                                                              const std::vector<Size>& choosing) const
{
  // cleavage classes: after Asp (0), before Pro (1), elsewhere (2). A cleavage has two sides (pieces ending with a, pieces starting
  // after a), each a site of its own. sites[w][c][k]: sites of class c in world w whose longest run has at least k + 2 pieces.
  const int length = (int)sequence.size();
  const int max_k = 14; // tags of 2 .. 15 pieces
  auto site_counts = [&](const InternalWorld& world) {
    std::array<std::vector<double>, 3> n;
    for (auto& v : n) v.assign(max_k, 0.0);
    for (int a = 0; a + 1 < length; a++)
    {
      const bool asp = sequence[a] == 'D' || sequence[a] == 'd';
      const bool pro = sequence[a + 1] == 'P' || sequence[a + 1] == 'p';
      const int c = asp ? 0 : (pro ? 1 : 2);
      for (int run : {world.site_end[a], world.site_start[a]})
      {
        for (int k = 0; k < max_k && run >= k + 2; k++) n[c][k] += 1;
      }
    }
    return n;
  };
  const auto target = site_counts(worlds[0]);
  std::array<std::vector<double>, 3> decoy;
  for (auto& v : decoy) v.assign(max_k, 0.0);
  for (Size w : choosing)
  {
    const auto n = site_counts(worlds[w]);
    for (int c = 0; c < 3; c++)
    {
      for (int k = 0; k < max_k; k++) decoy[c][k] += n[c][k] / choosing.size();
    }
  }
  // chance falls by a constant factor with each further piece: the factor between the two longest tag lengths that still have
  // at least half a decoy site per shift (at most 0.5); a class with too few decoys takes the factor of all classes, else 0.25
  auto factor = [max_k](const std::vector<double>& d) {
    int last = -1;
    for (int k = 0; k < max_k; k++)
    {
      if (d[k] >= 0.5) last = k;
    }
    return last >= 1 && d[last - 1] > 0 ? std::min(0.5, d[last] / d[last - 1]) : -1.0;
  };
  std::vector<double> all(max_k, 0.0);
  for (int k = 0; k < max_k; k++) all[k] = decoy[0][k] + decoy[1][k] + decoy[2][k];
  const double factor_all = factor(all);

  std::array<int, 3> pieces_needed {0, 0, 0};
  for (int c = 0; c < 3; c++)
  {
    double r = factor(decoy[c]);
    if (r < 0) r = factor_all >= 0 ? factor_all : 0.25;
    int last = -1;
    for (int k = 0; k < max_k; k++)
    {
      if (decoy[c][k] > 0) last = k;
    }
    for (int k = 0; k < max_k; k++)
    {
      if (target[c][k] <= 0) break;
      double expected = decoy[c][k];
      // beyond the longest decoy run: continued geometrically (without any decoy site, from 1/12 of a site at two pieces)
      if (expected <= 0) expected = last >= 0 ? decoy[c][last] * std::pow(r, k - last) : std::pow(r, k) / 12.0;
      if (expected / target[c][k] <= internal_alpha_)
      {
        pieces_needed[c] = k + 2;
        break;
      }
    }
  }
  return pieces_needed;
}

double FLASHAnnotatorAlgorithm::binomialTailScore(int n, int k, double p)
{
  if (k <= 0 || n <= 0) return 0;
  if (k > n) k = n;
  if (p <= 0) return max_score_;
  if (p >= 1) return 0;

  const double log_p = std::log(p);
  const double log_q = std::log1p(-p);
  const double log_n_fact = std::lgamma(n + 1.0);
  auto log_pmf = [&](int j) { return log_n_fact - std::lgamma(j + 1.0) - std::lgamma(n - j + 1.0) + j * log_p + (n - j) * log_q; };

  // the terms of the upper tail grow up to the mode and decrease after it; sum them relative to the largest one
  const int mode = std::min(n, (int)std::floor((n + 1) * p));
  const int top = std::max(k, mode);
  const double log_top = log_pmf(top);
  double sum = 0;
  for (int j = k; j <= n; j++)
  {
    const double d = log_pmf(j) - log_top;
    if (j > top && d < -50) break; // the rest is negligible
    sum += std::exp(d);
  }
  const double score = -(log_top + std::log(sum)) / std::log(10.0);
  return std::max(0.0, std::min(max_score_, score));
}

void FLASHAnnotatorAlgorithm::annotate(const std::vector<PeakArrays>& spectra, const std::vector<PrSM>& prsms, std::vector<Result>& results)
{
  results.assign(prsms.size(), Result());

  // the isotope table must cover the heaviest fragment. It is computed here, once, before the parallel region.
  const auto& aa = residueMasses();
  double max_fragment_mass = 0;
  for (const auto& prsm : prsms)
  {
    double mass = 0;
    for (const char c : prsm.sequence)
    {
      mass += aa[(unsigned char)c];
    }
    for (const auto& mod : prsm.modifications)
    {
      mass += std::max(.0, mod.mass);
    }
    max_fragment_mass = std::max(max_fragment_mass, mass + 100.0); // + the largest ion type shift
  }
  ensureIsotopeTable_(max_fragment_mass);

  // longest proteoforms first, so that the dynamic schedule does not end with a long one
  std::vector<int> order(prsms.size());
  std::iota(order.begin(), order.end(), 0);
  std::stable_sort(order.begin(), order.end(), [&prsms](int a, int b) { return prsms[a].sequence.size() > prsms[b].sequence.size(); });

  const int spectrum_count = (int)spectra.size();
  // sorted intensities of the spectra that are annotated (for the intensity rank of the envelopes)
  std::vector<std::vector<double>> sorted_intensities(spectra.size());
  std::vector<char> used(spectra.size(), 0);
  for (const auto& prsm : prsms)
  {
    if (prsm.spectrum_index >= 0 && prsm.spectrum_index < spectrum_count) used[prsm.spectrum_index] = 1;
  }
#pragma omp parallel for schedule(dynamic)
  for (int s = 0; s < spectrum_count; s++)
  {
    if (! used[s]) continue;
    sorted_intensities[s] = spectra[s].intensities;
    std::sort(sorted_intensities[s].begin(), sorted_intensities[s].end());
  }

#pragma omp parallel for schedule(dynamic)
  for (int i = 0; i < (int)order.size(); i++)
  {
    const int index = order[i];
    const PrSM& prsm = prsms[index];
    if (prsm.spectrum_index < 0 || prsm.spectrum_index >= spectrum_count) continue;
    annotateOne_(spectra[prsm.spectrum_index], sorted_intensities[prsm.spectrum_index], prsm, results[index]);
  }

  // scores (serial: std::lgamma need not be thread safe). Without a testable hypothesis there is nothing to score.
  // The chance rate is that of the spectrum: the decoy fragments of every PrSM annotated on it here, over all their hypotheses. A rate of
  // each PrSM's own decoys (a few matches among some hundred tests) differed several-fold between PrSMs of one spectrum by chance, which
  // decided between them more than their matched fragments did.
  const double decoy_sets = (double)decoy_shifts_.size();
  std::vector<double> spectrum_decoys(spectrum_count, 0.0), spectrum_tests(spectrum_count, 0.0);
  for (Size i = 0; i < results.size(); i++)
  {
    const auto& r = results[i];
    if (! r.annotated || decoy_shifts_.empty() || r.fragment_hypotheses <= 0) continue;
    spectrum_decoys[prsms[i].spectrum_index] += r.decoy_matched_fragments;
    spectrum_tests[prsms[i].spectrum_index] += decoy_sets * r.fragment_hypotheses;
  }
  for (Size i = 0; i < results.size(); i++)
  {
    auto& r = results[i];
    if (! r.annotated || decoy_shifts_.empty() || r.fragment_hypotheses <= 0) continue;
    const int n = r.fragment_hypotheses;
    const int k = r.matched_fragments;
    const int s = prsms[i].spectrum_index;
    const double p0 = (spectrum_decoys[s] + 1.0) / (spectrum_tests[s] + 2.0);
    r.chance_rate = p0;
    r.score = binomialTailScore(n, k, p0);
    r.llr = k * std::log(p1_ / p0) + (n - k) * std::log((1.0 - p1_) / (1.0 - p0));
    if (r.internal_hypotheses > 0)
    {
      // from the calibration model: the chance of at least one counted piece, and -log10 P(K >= k | n)
      r.internal_chance_rate = std::pow(10.0, -internalLog10P_(1, r.internal_hypotheses));
      r.internal_score = internalLog10P_(r.internal_matched, r.internal_hypotheses);
    }
    // FAScore: the calibrated terminal and internal p-values combined (Fisher, chi-square with 4 degrees of freedom)
    const double log10_pt = calibratedTerminalLog10P_(r.score);
    const double log10_pi = internalLog10P_(r.internal_matched, r.internal_hypotheses);
    const double x = 2.0 * std::log(10.0) * (log10_pt + log10_pi);           // -2 ln(p_t p_i)
    const double log_p = -x / 2.0 + std::log1p(x / 2.0);                     // ln P(chi2_4 >= x)
    r.fa_score = std::min(max_score_, std::max(0.0, -log_p / std::log(10.0)));
  }
}

namespace
{
  /// keeps, of the spectra read by MzMLFile::transform, the first MSn spectrum of every needed scan number
  class NeededSpectraConsumer : public Interfaces::IMSDataConsumer
  {
  public:
    /// with @p scan_from_index, scan numbers are spectrum index + 1 unless the native ID carries one (all spectra must be read)
    NeededSpectraConsumer(const std::set<int>& needed_scans, bool scan_from_index, std::map<int, MSSpectrum>& out):
      needed_scans_(needed_scans), scan_from_index_(scan_from_index), out_(out)
    {
    }
    void setExperimentalSettings(const ExperimentalSettings& settings) override
    {
      // as FLASHDeconvAlgorithm::getScanNumber
      type_accession_ = "MS:1000768";
      if (! settings.getSourceFiles().empty() && ! settings.getSourceFiles()[0].getNativeIDTypeAccession().empty())
      {
        type_accession_ = settings.getSourceFiles()[0].getNativeIDTypeAccession();
      }
    }
    void setExpectedSize(Size, Size) override
    {
    }
    void consumeSpectrum(SpectrumType& spec) override
    {
      const int index = read_count_++;
      std::vector<std::string> native_ids;
      StringUtils::split(spec.getNativeID(), ",", native_ids);
      int scan = native_ids.empty() ? -1 : SpectrumLookup::extractScanNumber(native_ids.back(), type_accession_);
      if (scan < 0)
      {
        without_scan_number_ = true;
        if (! scan_from_index_) return;
        scan = index + 1;
      }
      if (spec.getMSLevel() < 2 || needed_scans_.find(scan) == needed_scans_.end() || out_.find(scan) != out_.end()) return;
      out_[scan] = std::move(spec);
    }
    void consumeChromatogram(ChromatogramType&) override
    {
    }
    int readCount() const
    {
      return read_count_;
    }
    bool withoutScanNumber() const
    {
      return without_scan_number_;
    }

  private:
    const std::set<int>& needed_scans_;
    bool scan_from_index_;
    std::map<int, MSSpectrum>& out_;
    std::string type_accession_ = "MS:1000768";
    int read_count_ = 0;
    bool without_scan_number_ = false;
  };
} // namespace

Size FLASHAnnotatorAlgorithm::loadSpectra(const std::string& mzml_file, const std::set<int>& scans, std::map<int, MSSpectrum>& spectra,
                                          [[maybe_unused]] bool thermo_profile)
{
  if (FileHandler::getTypeByFileName(mzml_file) == FileTypes::RAW)
  {
#ifdef WITH_THERMO_RAW
    // a Thermo .raw file, read with Thermo's peak picking (centroided) as TopDownHelperClasses::loadExperiment reads it, MSn spectra only;
    // its native IDs always hold the scan number
    PeakMap map;
    FileHandler file_handler;
    PeakFileOptions options = file_handler.getOptions();
    options.setMSLevels({2, 3, 4, 5});
    file_handler.setOptions(options);
    if (thermo_profile) { TopDownHelperClasses::loadExperiment(mzml_file, map, options, ProgressLogger::NONE, true); } // the scans as acquired
    else { file_handler.loadExperiment(mzml_file, map, {FileTypes::RAW}, ProgressLogger::NONE); }
    NeededSpectraConsumer consumer(scans, false, spectra);
    for (auto& spec : map) consumer.consumeSpectrum(spec);
    return consumer.readCount();
#else
    throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                      "'" + mzml_file + "' is a Thermo .raw file, which this build cannot read (OpenMS built without WITH_THERMO_RAW): "
                                      "convert it to mzML first, e.g. with ThermoRawFileParser.");
#endif
  }
  if (TopDownHelperClasses::isBrukerTims(mzml_file))
  {
    // a Bruker timsTOF .d directory, read and numbered as TopDownHelperClasses::loadExperiment reads it for FLASHDeconv
    PeakMap map;
    PeakFileOptions options;
    options.setMSLevels({2, 3, 4, 5});
    TopDownHelperClasses::loadExperiment(mzml_file, map, options, ProgressLogger::NONE);
    NeededSpectraConsumer consumer(scans, false, spectra);
    consumer.setExperimentalSettings(map);
    for (auto& spec : map) consumer.consumeSpectrum(spec);
    return consumer.readCount();
  }
  MzMLFile mzml;
  mzml.setLogType(ProgressLogger::NONE);
  PeakFileOptions options = mzml.getOptions();
  options.setMSLevels({2, 3, 4, 5});
  // chromatograms are not skipped: with setSkipChromatograms(true), MzMLHandler ends a progress it did not start
  mzml.setOptions(options);
  NeededSpectraConsumer consumer(scans, false, spectra);
  mzml.transform(mzml_file, &consumer, true);
  Size read = consumer.readCount();
  if (consumer.withoutScanNumber())
  {
    // scan numbers then come from the spectrum indices, which require all spectra
    spectra.clear();
    options.setMSLevels({});
    mzml.setOptions(options);
    NeededSpectraConsumer all(scans, true, spectra);
    mzml.transform(mzml_file, &all, true);
    read = all.readCount();
  }
  return read;
}

// At most this many peaks per spectrum (FLASHDeconv's cap for centroided spectra): a spectrum with more (e.g. a long-transient profile
// spectrum, 327,756 centroided peaks) keeps its most intense ones. In such a spectrum about 17 % of random fragment hypotheses found an
// envelope (0.4-2 % in the others), shuffled sequences reached 32 % terminal and 100 % internal coverage; with the cap 8 % and 12 %.
static constexpr Size max_peak_count_ = 30000;

static void keepMostIntensePeaks_(FLASHAnnotatorAlgorithm::PeakArrays& peaks)
{
  const Size n = peaks.mzs.size();
  if (n <= max_peak_count_) return;
  std::vector<Size> order(n);
  std::iota(order.begin(), order.end(), 0);
  // the most intense first, equal intensities by m/z (deterministic)
  std::nth_element(order.begin(), order.begin() + max_peak_count_, order.end(), [&](Size l, Size r) {
    if (peaks.intensities[l] != peaks.intensities[r]) return peaks.intensities[l] > peaks.intensities[r];
    return l < r;
  });
  std::vector<char> keep(n, 0);
  for (Size k = 0; k < max_peak_count_; k++) keep[order[k]] = 1;
  Size o = 0;
  for (Size t = 0; t < n; t++)
  {
    if (! keep[t]) continue;
    peaks.mzs[o] = peaks.mzs[t];
    peaks.intensities[o] = peaks.intensities[t];
    o++;
  }
  peaks.mzs.resize(o);
  peaks.intensities.resize(o);
  peaks.indexBuckets();
}

bool FLASHAnnotatorAlgorithm::toCentroidedPeakArrays(const MSSpectrum& spec, PeakArrays& peaks)
{
  if (spec.getType(true) == SpectrumSettings::SpectrumType::PROFILE)
  {
    PeakPickerHiRes picker;
    MSSpectrum picked;
    picker.pick(spec, picked);
    toPeakArrays(picked, peaks);
    keepMostIntensePeaks_(peaks);
    return true;
  }
  toPeakArrays(spec, peaks);
  keepMostIntensePeaks_(peaks);
  return false;
}

int FLASHAnnotatorAlgorithm::precursorChargeCap(const MSSpectrum& raw, double precursor_mass, int& reason, double proteoform_mass)
{
  int raw_charge = 0;
  double precursor_mz = 0, low = 0, high = 0;
  if (! raw.getPrecursors().empty())
  {
    const auto& precursor = raw.getPrecursors()[0];
    raw_charge = precursor.getCharge();
    precursor_mz = precursor.getMZ();
    low = precursor_mz - precursor.getIsolationWindowLowerOffset();
    high = precursor_mz + precursor.getIsolationWindowUpperOffset();
  }
  std::vector<double> iso_mzs, iso_intensities;
  // true if an isotope peak of mass at charge z lies in [low, high]
  auto in_window = [&](double mass, int z) {
    getIsotopeEnvelope(mass, z, iso_mzs, iso_intensities);
    return ! iso_mzs.empty() && iso_mzs.front() <= high && iso_mzs.back() >= low;
  };
  // the charge at which the precursor mass has the isolation target m/z
  const int implied_charge = (precursor_mass > 0 && precursor_mz > Constants::PROTON_MASS_U)
                               ? std::max(1, (int)std::round(precursor_mass / (precursor_mz - Constants::PROTON_MASS_U)))
                               : 0;
  if (raw_charge == 1 && implied_charge <= 0 && proteoform_mass > 0 && precursor_mz > Constants::PROTON_MASS_U
      && precursor_mz - Constants::PROTON_MASS_U < 0.99 * proteoform_mass)
  {
    // no precursor mass to check the raw charge against, and a 1+ precursor would be lighter than the proteoform: the 1 Thermo
    // records when the charge is not determined (native runs). Only 1: the sequence of a PrSM without determined termini may be
    // longer than its proteoform, so a higher raw charge is kept (FLASHTnT_1: 14+ at m/z 761 for a 331-residue stretch).
    reason = 5;
    return 0;
  }
  if (raw_charge > 0)
  {
    // a harmonic or co-isolated raw charge does not fit the proteoform: fragments above it would never be tried
    if (implied_charge <= 0 || implied_charge == raw_charge || in_window(precursor_mass, raw_charge))
    {
      reason = 0;
      return raw_charge;
    }
    if (in_window(precursor_mass, implied_charge))
    {
      reason = 1;
      return implied_charge;
    }
    reason = 2;
    return std::max(raw_charge, implied_charge);
  }
  if (implied_charge > 0)
  {
    reason = 3;
    return implied_charge;
  }
  reason = 4;
  return 0;
}

bool FLASHAnnotatorAlgorithm::precursorEnvelope(const PeakArrays& spec, double mass, double low, double high, int& decoy_matched, int& decoy_tried)
{
  decoy_matched = 0;
  decoy_tried = 0;
  if (mass <= 0 || high <= low || low <= Constants::PROTON_MASS_U || spec.mzs.empty()) return false;
  double top = mass;
  for (double shift : decoy_shifts_) top = std::max(top, mass + shift);
  if (top + 200.0 > max_mass_) return false;
  ensureIsotopeTable_(top + 200.0);
  PeakOccupancy occupancy;
  occupancy.build(spec);
  auto accepted = [&](double m) {
    if (m <= 0) return false;
    const int bin = massToBin_(m);
    // the charges at which the envelope can reach into the window; the most abundant peak has to lie in it
    const int z_low = std::max(1, (int)std::floor(m / (high - Constants::PROTON_MASS_U)) - 1);
    const int z_high = (int)std::ceil((m + 200.0) / (low - Constants::PROTON_MASS_U)) + 1;
    for (int z = z_low; z <= z_high; z++)
    {
      EnvelopeMatch match;
      if (! matchEnvelope_(spec, occupancy, m, bin, z, 1.0, match) || match.apex_peak < 0) continue;
      const double mz = spec.mzs[match.apex_peak];
      if (mz >= low && mz <= high) return true;
    }
    return false;
  };
  for (double shift : decoy_shifts_)
  {
    decoy_tried++;
    decoy_matched += accepted(mass + shift) ? 1 : 0;
  }
  return accepted(mass);
}

Size FLASHAnnotatorAlgorithm::chooseCandidate(const std::vector<Candidate>& candidates, char& step, double raw_margin)
{
  step = 'd';
  if (candidates.empty()) return 0;
  std::vector<Size> left(candidates.size());
  std::iota(left.begin(), left.end(), (Size)0);
  Size first = 0; // the candidate reported without the choice
  for (Size i = 1; i < candidates.size(); i++)
    if (candidates[i].rank < candidates[first].rank) first = i;
  auto narrow = [&](bool Candidate::*passes, char name) {
    std::vector<Size> kept;
    for (Size i : left)
      if (candidates[i].*passes) kept.push_back(i);
    if (kept.empty() || kept.size() == left.size()) return;
    if (step == 'd' && std::find(kept.begin(), kept.end(), first) == kept.end()) step = name;
    left.swap(kept);
  };
  narrow(&Candidate::precursor, 'a');
  narrow(&Candidate::termini, 'b');
  Size usual = left[0];
  for (Size i : left)
    if (candidates[i].rank < candidates[usual].rank) usual = i;
  Size best = usual;
  for (Size i : left)
    if (candidates[i].raw >= candidates[usual].raw + raw_margin && candidates[i].raw > candidates[best].raw) best = i;
  if (step == 'd' && best != first) step = 'c';
  return best;
}
} // namespace OpenMS
