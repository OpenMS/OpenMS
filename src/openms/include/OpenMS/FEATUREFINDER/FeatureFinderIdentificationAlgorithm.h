// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Hendrik Weisser $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/ANALYSIS/TARGETED/TargetedExperiment.h>
#include <OpenMS/ANALYSIS/MAPMATCHING/TransformationDescription.h>
#include <OpenMS/ANALYSIS/OPENSWATH/MRMFeatureFinderScoring.h>
#include <OpenMS/CONCEPT/ProgressLogger.h>
#include <OpenMS/DATASTRUCTURES/DefaultParamHandler.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/FEATUREFINDER/FeatureFinderAlgorithmPickedHelperStructs.h>
#include <OpenMS/METADATA/ID/IdentificationData.h>
#include <OpenMS/METADATA/PeptideIdentificationList.h>

#include <vector>
#include <fstream>
#include <map>
#include <optional>

namespace OpenMS {
/**
  @brief ID-guided MS1 feature finder; the algorithm behind @ref TOPP_FeatureFinderIdentification.

  Uses peptide identifications as targets to drive chromatogram extraction from MS1 data,
  builds a per-peptide assay library on the fly, scores extracted peak groups with
  @ref MRMFeatureFinderScoring, and emits a @ref FeatureMap of quantified features.

  @section FFid_inputs Inputs

  Peptide identifications (@p identifications, as identification data) are the high-confidence
  anchors used to define the candidate elution windows: the best match of each identification.

  Optional @p seeds from an upstream untargeted feature finder can also be added. Seeds (and offset
  peptides, see @c add_mass_offset_peptides) are pseudo identifications: identifications without
  matches, with the meta value @c SeedFeatureID (and @c OffsetPeptide), in the first run of the
  identification data (or a run added for them). The feature candidates (@c candidates_out) keep
  them; the output does not.

  @section FFid_faims FAIMS handling

  If the input @ref PeakMap carries multiple FAIMS compensation voltages, @ref run splits
  the data via @ref IMDataConverter::splitByFAIMSCV, runs the per-CV pipeline in a fresh
  algorithm instance per group (identifications filtered by @c FAIMS_CV through
  @ref FAIMSHelper::filterIdentificationsByFAIMSCV), annotates the resulting features with the
  @c FAIMS_CV meta value, and merges everything back into the caller's @p features.
  IDs without a @c FAIMS_CV are processed against @em every CV group for backward
  compatibility. In the multi-FAIMS case, @ref getLibrary returns an empty library because
  each CV group has its own assay library.

  @section FFid_sideeffects ID-list transformations inside run()

  The identifications are taken by value (see the run() signature), so the @em caller's
  data is never observably modified. The transformations described here happen
  on the function's local copy and influence which identifications reach @p features:

  - Each identification keeps its best match only (identifications without matches are dropped).
  - FFid meta values are added to each identification that is quantified before it is
    written into @p features.
  - If @p seeds carries IDs, those are appended to the local copy of @p peptides
    before scoring.

  @section FFid_primary Primary MS-run path

  After feature detection the @ref FeatureMap's @c primaryMSRunPath is set to the
  @c ms_data_'s recorded run path; if that is not a valid / readable mzML, @p spectra_file
  is used as a fallback annotation (see @ref MSExperiment overload of
  @ref FeatureMap::setPrimaryMSRunPath).

  @ingroup FeatureFinder
*/
class OPENMS_DLLAPI FeatureFinderIdentificationAlgorithm :
  public DefaultParamHandler
{
public:
  /// Default constructor; installs the FFid parameters (see class docs)
  FeatureFinderIdentificationAlgorithm();

  /**
    @brief Run the FFid pipeline; for FAIMS data this dispatches one run per CV group and merges results.

    See the class brief for the seeds list, the FAIMS handling, the side effects on the
    input ID list, and the primary-MS-run-path fallback semantics.

    The features link their identifications in the identification data of @p features, which has the runs of
    @p identifications; identifications that no feature links are the unassigned ones.

    @param[in]  identifications Peptide identifications (taken by value). Each identification of the local copy keeps its best match and gets FFid meta values before being written into @p features; the caller's data is not modified.
    @param[out] features      Quantified feature map; pre-existing contents are cleared for FAIMS data and replaced.
    @param[in]  seeds         Optional pre-detected features from an untargeted feature finder.
    @param[in]  spectra_file  Source mzML path used as a fallback for @c primaryMSRunPath annotation when the MSExperiment's own path isn't usable.
  */
  void run(
    IdentificationData identifications,
    FeatureMap& features,
    const FeatureMap& seeds = FeatureMap(),
    const std::string& spectra_file = ""
    );

  /// As run() with identification data, for peptide and protein identifications (converted with IdentificationDataConverter::importIDs())
  void run(
    const PeptideIdentificationList& peptides,
    const std::vector<ProteinIdentification>& proteins,
    FeatureMap& features,
    const FeatureMap& seeds = FeatureMap(),
    const std::string& spectra_file = ""
    );

  /// Filter an existing candidate @ref FeatureMap in place and (optionally) fit elution models (entry point used to re-process candidates exported via the @c candidates_out parameter).
  /// Peptide identifications of @p features (e.g. of a featureXML file) are converted to identification data first.
  void runOnCandidates(FeatureMap& features);

  /**
    @brief Mutable access to the cached MS1 data.
    @return Reference to the cached @ref PeakMap (already pre-processed by @ref run when called after run()).
  */
  PeakMap& getMSData();
  /**
    @brief Read-only access to the cached MS1 data.
    @return Const reference to the cached @ref PeakMap.
  */
  const PeakMap& getMSData() const;

  /**
    @brief Copy the MS1 spectra of @p ms_data into the algorithm instance; useful from pyOpenMS where moving is awkward.
    @param[in] ms_data Source @ref PeakMap; copied into the internal cache, which keeps only its MS1 spectra (all other MS levels are dropped).
  */
  void setFromMS1Data(const PeakMap& ms_data); // for pyOpenMS
  /**
    @brief Move the MS1 spectra of @p ms_data into the algorithm instance (no copy).
    @param[in] ms_data Source @ref PeakMap; moved into the internal cache, which keeps only its MS1 spectra (all other MS levels are dropped). @ref getMSData will later expose the cached (possibly preprocessed) copy, not the original.
  */
  void setFromMS1Data(PeakMap&& ms_data); // moves peak data and saves the copy. Note that getMSData() will give back a processed/modified version.

  /**
    @brief Mutable access to the accumulated extracted chromatograms (XICs) from the last @ref run.
    @return Reference to the accumulated XIC @ref PeakMap; empty unless the parameter @c keep_chromatograms is "true".
  */
  PeakMap& getChromatograms();
  /**
    @brief Read-only access to the accumulated extracted chromatograms.
    @return Const reference to the accumulated XIC @ref PeakMap; empty unless the parameter @c keep_chromatograms is "true".
  */
  const PeakMap& getChromatograms() const;

  /**
    @brief Mutable access to the progress logger used by the algorithm.
    @return Reference to the @ref ProgressLogger (configure log type, etc.).
  */
  ProgressLogger& getProgressLogger();
  /**
    @brief Read-only access to the progress logger.
    @return Const reference to the @ref ProgressLogger.
  */
  const ProgressLogger& getProgressLogger() const;

  /**
    @brief Mutable access to the assay library used / produced by the last @ref run.
    @return Reference to the @ref TargetedExperiment library.
    @note For multi-FAIMS inputs this returns an empty library because each CV group has its own internal library.
  */
  TargetedExperiment& getLibrary();
  /**
    @brief Read-only access to the assay library used / produced by the last @ref run.
    @return Const reference to the @ref TargetedExperiment library (empty for multi-FAIMS inputs — see the non-const overload).
  */
  const TargetedExperiment& getLibrary() const;

protected:

  typedef FeatureFinderAlgorithmPickedHelperStructs::MassTrace MassTrace;
  typedef FeatureFinderAlgorithmPickedHelperStructs::MassTraces MassTraces;

  /**
    @brief An identification to quantify: the best match of an identification of the input, or a pseudo identification
    (of a seed or an offset peptide, see addSeeds_() and addOffsetPeptides_()) without a match

    The identifications of the output are made from these entries (see setOutputIdentifications_()).
  */
  struct IDEntry
  {
    std::string run_uuid; ///< the run of the identification (for a pseudo identification, the run for those)
    IdentificationData::SourceId source; ///< the source of the identification in its run
    IdentificationData::Observation observation; ///< RT, m/z and meta values (e.g. ion mobility, FAIMS CV)
    std::optional<IdentificationData::MatchData> match; ///< the best match (none for a pseudo identification)
    std::vector<std::optional<double>> scores; ///< the scores of the match, in the columns of its run
    std::optional<double> score; ///< the primary score of the match
    bool higher_better = true; ///< whether a higher primary score is better
    AASequence sequence; ///< the sequence of the match (for a pseudo identification, pseudoSequence_())
    Int charge = 0;
    double rt = 0.0;
    double mz = 0.0;
  };

  /// mapping: RT (not necessarily unique) -> identification (index in entries_)
  typedef std::multimap<double, Size> RTMap;
  /// mapping: charge -> (RT -> identification)
  typedef std::map<Int, RTMap> ChargeMap;
  /// mapping: sequence -> charge -> ID information
  typedef std::map<AASequence, ChargeMap> PeptideMap;
  /// mapping: peptide ref. -> (RT -> identification)
  typedef std::map<std::string, RTMap> PeptideRefRTMap;

  PeptideMap peptide_map_;

  /// the identification data of the input (its runs make the runs of the output)
  IdentificationData input_;
  /// the identifications to quantify, those that addPeptideToMap_() ignores, and pseudo identifications
  std::vector<IDEntry> entries_;
  /// the run and source of pseudo identifications (see addPseudoRun_())
  std::string pseudo_run_uuid_;
  IdentificationData::SourceId pseudo_source_;
  /// whether the run of pseudo identifications was added for them (and is removed with them)
  bool pseudo_run_added_ = false;
  /// the next IDs of identifications and matches of the output (see addOutputIdentification_())
  UInt64 next_query_id_ = 0;
  UInt64 next_match_id_ = 0;

  Size n_peptides_ = 0; ///< number of peptides

  Size batch_size_; ///< nr of peptides to use at the same time during chromatogram extraction
  double rt_window_; ///< RT window width
  double mz_window_; ///< m/z window width
  bool mz_window_ppm_; ///< m/z window width is given in PPM (not Da)?

  double mapping_tolerance_; ///< RT tolerance for mapping IDs to features

  double isotope_pmin_; ///< min. isotope probability for peptide assay
  Size n_isotopes_; ///< number of isotopes for peptide assay

  double peak_width_;
  double min_peak_width_;
  double signal_to_noise_;

  std::string elution_model_;

  // output file (before filtering)
  std::string candidates_out_;

  /// If set (FAIMS: one instance per CV group), the candidates are stored here instead of written to candidates_out_
  FeatureMap* candidates_sink_ = nullptr;

  Size debug_level_;

  void updateMembers_() override;

  /// Write @p candidates to candidates_out_ (featureXML or featureparquet)
  void storeCandidates_(const FeatureMap& candidates) const;

  /// region in RT in which a peptide elutes:
  struct RTRegion
  {
    double start, end;
    ChargeMap ids; ///< peptide IDs (per charge) in this region
  };

  /**
   * @brief Ion mobility statistics for a peptide in a specific RT region and charge state
   *
   * This structure stores statistical measures of ion mobility values collected from
   * peptide identifications within a single RT region. These statistics are used for:
   * - Chromatogram extraction with appropriate IM windows (using median)
   * - Feature annotation for quality control (all three values)
   * - Detecting potential mis-identifications (large min-max spread may indicate issues)
   *
   * All values default to -1.0 to indicate missing/unavailable IM data.
   */
  struct IMStats
  {
    double median = -1.0; ///< Median IM value (robust central tendency, used for extraction)
    double min = -1.0;    ///< Minimum IM value (lower bound of IM distribution)
    double max = -1.0;    ///< Maximum IM value (upper bound of IM distribution)
  };

  /// predicate for filtering features by overall quality:
  struct FeatureFilterQuality
  {
    bool operator()(const Feature& feature)
    {
      return feature.getOverallQuality() == 0.0;
    }
  } feature_filter_quality_;

  /// comparison functor for (unassigned) identifications: by sequence, charge and RT
  struct PeptideCompare
  {
    bool operator()(const IDEntry& p1, const IDEntry& p2) const
    {
      const std::string seq1 = p1.sequence.toString();
      const std::string seq2 = p2.sequence.toString();
      if (seq1 == seq2)
      {
        if (p1.charge == p2.charge)
        {
          return p1.rt < p2.rt;
        }
        return p1.charge < p2.charge;
      }
      return seq1 < seq2;
    }
  } peptide_compare_;

  /// comparison functor for features
  struct FeatureCompare
  {
    bool operator()(const Feature& f1, const Feature& f2)
    {
      const std::string ref1 = StringUtils::toStr(f1.getMetaValue("PeptideRef"));
      const std::string ref2 = StringUtils::toStr(f2.getMetaValue("PeptideRef"));
      if (ref1 == ref2)
      {
        return f1.getRT() < f2.getRT();
      }
      return ref1 < ref2;
    }
  } feature_compare_;

  PeakMap ms_data_; ///< input LC-MS data
  PeakMap chrom_data_; ///< accumulated chromatograms (XICs)
  bool keep_chromatograms_ = false; ///< keep the chromatograms of every batch in chrom_data_ (parameter keep_chromatograms)
  TargetedExperiment library_; ///< assays for peptides (cleared per chunk during processing)
  TargetedExperiment output_library_; ///< accumulated assays for output (populated from library_ before clearing)

  bool quantify_decoys_;
  double add_mass_offset_peptides_{0.0}; ///< non-zero if for every feature an additional offset features should be extracted
  double seed_apex_rt_tolerance_{5.0}; ///< max allowed RT deviation (s) between seed apex and detected feature apex; seed-derived features exceeding this are removed (0 = disabled)
  bool use_psm_cutoff_;
  double psm_score_cutoff_;
  /// identifications that addPeptideToMap_() ignores (decoys, matches below the score cutoff): unassigned in the output
  std::vector<Size> unassignedIDs_;

  const double seed_rt_window_ = 60.0; ///< extraction window used for seeds (smaller than rt_window_ as we know the exact apex positions)

  std::map<std::string, double> isotope_probs_; ///< isotope probabilities of transitions
  /**
   * @brief Ion mobility statistics per peptide reference (peptide sequence/charge:region)
   *
   * Maps from full peptide reference (e.g., "PEPTIDE/2:1") to IM statistics.
   * Populated during createAssayLibrary_() and used during annotateFeatures_()
   * to add IM_median, IM_min, and IM_max meta-values to features.
   */
  std::map<std::string, IMStats> im_stats_;

  /**
   * @brief Global ion mobility statistics from all peptide identifications
   *
   * Calculated from peptide identifications BEFORE seeds are added (ensuring we only
   * learn from real IDs with IM annotation). Provides context for the typical IM range
   * in the dataset.
   */
  IMStats global_im_stats_;

  MRMFeatureFinderScoring feat_finder_; ///< OpenSWATH feature finder

  ProgressLogger prog_log_;

  /// generate transitions (isotopic traces) for a peptide ion and add them to the library:
  void generateTransitions_(const std::string& peptide_id, double mz, Int charge,
                            const IsotopeDistribution& iso_dist);

  void addPeptideRT_(TargetedExperiment::Peptide& peptide, double rt) const;

  /// get regions in which peptide eludes (ideally only one) by clustering RT elution times
  void getRTRegions_(ChargeMap& peptide_data, std::vector<RTRegion>& rt_regions, bool clear_IDs = true) const;

  /**
   * @brief Calculate ion mobility statistics for peptide identifications in an RT region
   *
   * Computes median, min, and max IM values from peptide identifications within
   * the given RT region (across all charge states). Individual IDs lacking IM
   * annotation are skipped (with warning), and statistics are calculated from the
   * remaining IDs with valid IM data. The median is used for robust central tendency
   * estimation and is more resistant to outliers than the mean.
   *
   * Seeds from untargeted feature finders may or may not have an IM meta value set,
   * depending on the feature finder. If IM is annotated on the seed, it is used for
   * targeted extraction. If not, the seed is extracted across the full IM range
   * (ChromatogramExtractor disables IM filtering when ion_mobility < 0).
   *
   * Note: RT region boundaries are determined from ALL IDs (including those without IM),
   * so this only affects IM statistics calculation, not RT extraction.
   *
   * @param[in] r RT region containing peptide identifications grouped by charge state
   * @return IMStats structure with median/min/max, or {-1, -1, -1} if no valid IM data
   *
   * @see IMStats for details on the returned structure
   */
  IMStats getRTRegionIMStats_(const RTRegion& r);

  /**
   * @brief Calculate global IM statistics from MS data and peptide identifications
   *
   * Uses MSExperiment::getMinMobility()/getMaxMobility() to get the full IM range
   * from raw data (min/max), and calculates median from peptide identifications
   * for robust central tendency. Must be called BEFORE addSeeds_() to ensure
   * global statistics are based only on identified peptides.
   *
   * Seeds may or may not have IM annotation depending on the feature finder.
   * Seeds with IM annotation use their own IM value; seeds without IM are
   * extracted across the full IM range of the dataset.
   */
  void calculateGlobalIMStats_();

  /// assign the identifications of an assay to its best feature (in @p feature_ids), the others are @p unassigned
  void annotateFeaturesFinalizeAssay_(
    FeatureMap& features,
    std::map<Size, std::vector<Size> >& feat_ids,
    RTMap& rt_internal,
    std::vector<std::vector<Size>>& feature_ids,
    std::vector<Size>& unassigned);

  /// annotate identified features with m/z, isotope probabilities, etc.; @p feature_ids gets the identifications
  /// (entries) assigned to each feature, @p unassigned the others
  void annotateFeatures_(FeatureMap& features, PeptideRefRTMap& ref_rt_map,
                         std::vector<std::vector<Size>>& feature_ids, std::vector<Size>& unassigned);

  /// collect the identifications of @p data (in the order of their export) as entries
  void collectEntries_(IdentificationData&& data);

  /// set the run (and source) of pseudo identifications: the first run of the input, or one added for them
  void addPseudoRun_();

  /// add @p entry as identification (with its match) to @p data, linked by @p feature if given
  void addOutputIdentification_(IdentificationData& data, const IDEntry& entry, Feature* feature);

  /**
    @brief Make the identification data of @p features from the runs of the input and the entries: those assigned to
    each feature (@p feature_ids, in the order of the features), then the @p unassigned ones

    The identifications get IDs in this order, the order of their export.
  */
  void setOutputIdentifications_(FeatureMap& features, const std::vector<std::vector<Size>>& feature_ids,
                                 const std::vector<Size>& unassigned);

  void ensureConvexHulls_(Feature& feature) const;

  /// Store the candidates (if requested and @p store_candidates), filter them and fit elution models
  void postProcess_(FeatureMap& features, bool store_candidates = true);

  /// Helper functions for run()
  /// @throw Exception::IllegalArgument if there is no MS data (spectra) to extract chromatograms from
  void checkMSData_() const;
  void initializeFeatureFinder_();
  double calculateRTWindow_() const;
  void removeSeedPseudoIDs_(FeatureMap& features);

  /// The sequence under which pseudo identifications are stored internally (a residue with a mass that does not occur)
  static const AASequence& pseudoSequence_();
  /// Is @p match the pseudo match of a seed or offset peptide (in feature candidates of former versions)?
  static bool isSeedPseudoMatch_(const IdentificationData::MatchData& match);
  /// Is @p observation a pseudo identification (of a seed or offset peptide)?
  static bool isPseudoID_(const IdentificationData::Observation& observation);
  /// The sequence of the first match of @p id (of a pseudo identification: pseudoSequence_()), for statistics
  static std::string sequenceKey_(const IdentificationData::QueryMatches& id);

  /// Calculate RT bounds with optional tolerance expansion
  std::pair<double, double> calculateRTBounds_(double rt_min, double rt_max) const;

  /// some statistics on detected features
  void statistics_(const FeatureMap& features) const;

  /// creates an assay library out of the peptide sequences and their RT elution windows
  /// the PeptideMap is mutable since we clear it on-the-go
  /// @p clear_IDs set to false to keep IDs in internal charge maps (only needed for debugging purposes)
  void createAssayLibrary_(const PeptideMap::iterator& begin, const PeptideMap::iterator& end, PeptideRefRTMap& ref_rt_map, bool clear_IDs = true);

  /// Add the identification @p index (of entries_) to @p peptide_map, unless it is ignored (see unassignedIDs_)
  void addPeptideToMap_(Size index, PeptideMap& peptide_map);

  void filterFeatures_(FeatureMap& features);

  /// Core processing logic for a single (non-FAIMS or single FAIMS group) dataset
  /// Called by run() either directly or for each FAIMS CV group
  void runSingleGroup_(
    IdentificationData identifications,
    FeatureMap& features,
    const FeatureMap& seeds,
    const std::string& spectra_file);

  // seeds for untargeted extraction
  Size addSeeds_(const FeatureMap& seeds);

  // quant. decoys
  Size addOffsetPeptides_(double offset);

  /// Chunks an iterator range (allowing advance and distance) into batches of size batch_size.
  /// Last batch might be smaller.
  template <typename It>
  std::vector<std::pair<It,It>>
  chunk_(It range_from, It range_to, const std::ptrdiff_t batch_size)
  {
    /* Aliases, to make the rest of the code more readable. */
    using std::vector;
    using std::pair;
    using std::make_pair;
    using std::distance;
    using diff_t = std::ptrdiff_t;

    /* Total item number and batch_size size. */
    const diff_t total {distance(range_from, range_to)};
    const diff_t num {total / batch_size};

    vector<pair<It,It>> chunks(num);

    It batch_end {range_from};

    /* Use the 'generate' algorithm to create batches. */
    std::generate(begin(chunks), end(chunks), [&batch_end, batch_size]()
    {
      It batch_start {batch_end };

      std::advance(batch_end, batch_size);
      return make_pair(batch_start, batch_end);
    });

    /* The last batch_size's end must always be 'range_to'. */
    if (chunks.empty())
    {
      chunks.emplace_back(range_from, range_to);
    }
    else
    {
      chunks.back().second = range_to;
    }

    return chunks;
  }
}; // namespace OpenMS
} // namespace OpenMS
 