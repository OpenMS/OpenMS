// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Kyowon Jeong $
// $Authors: Kyowon Jeong $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/ANALYSIS/TOPDOWN/FLASHAnnotatorAlgorithm.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHDeconvAlgorithm.h>
#include <OpenMS/ANALYSIS/TOPDOWN/ProteoformDatabase.h>
#include <OpenMS/CHEMISTRY/Residue.h>
#include <OpenMS/CHEMISTRY/ResidueDB.h>
#include <OpenMS/DATASTRUCTURES/DefaultParamHandler.h>
#include <OpenMS/FORMAT/FASTAFile.h>
#include <OpenMS/ANALYSIS/TOPDOWN/TopDownHelperClasses.h>
#include <OpenMS/METADATA/ProteinHit.h>
#include <array>
#include <functional>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <set>

namespace OpenMS
{
/// learned PrSM scoring loaded from scoring_model (defined in FLASHTnTAlgorithm.cpp)
struct LearnedScoringModel;

/**
@brief
@ingroup Topdown
*/

class OPENMS_DLLAPI FLASHTnTAlgorithm : public DefaultParamHandler, public ProgressLogger
{
public:
  /// constructor
  FLASHTnTAlgorithm();

  /// destructor
  ~FLASHTnTAlgorithm() override = default;

  /// copy constructor (the parameters with the members set from them, the scoring model, the raw spectrum loader and the results)
  FLASHTnTAlgorithm(const FLASHTnTAlgorithm&) = default;

  /// move constructor
  FLASHTnTAlgorithm(FLASHTnTAlgorithm&& other) = default;

  /// assignment operator (as the copy constructor)
  FLASHTnTAlgorithm& operator=(const FLASHTnTAlgorithm& other) = default;

  /// Find sequence tags from @p mzs and @p intensities then store them in @p tags.
  /**
    @brief
    Decoy or MS level 1 spectra are removed by this process.
    Overlapping PeakGroups in merged spectra are also removed.

    @param[in] map spectra deconvolved by FLASHDeconv.
    @param[in] fasta_entry fasta entry to searched against: the database entries (with @p db, its entries' letters in the same order)
    @param[in] db the database of the entries (ProteoformDatabase::loadPEFF: several entries per protein, fixed modifications); nullptr: the
    entries are the proteins (ProteoformDatabase::fromFASTA)

  */
  void run(const MSExperiment& map, const std::vector<FASTAFile::FASTAEntry>& fasta_entry, const ProteoformDatabase* db = nullptr);
  void getProteoformHitsMatchedBy(const TopDownHelperClasses::Tag& tag, std::vector<ProteinHit>& hits) const;
  void getTags(std::vector<TopDownHelperClasses::Tag>& tags) const;
  void getProteoforms(std::vector<ProteinHit>& hits) const
  {
    for (const auto& hit : proteoform_hits_)
    {
      hits.push_back(hit);
    }
  }
  /// the PrSMs, as getProteoforms copies them
  const std::vector<ProteinHit>& getProteoforms() const
  {
    return proteoform_hits_;
  }
  /// the tags, as getTags copies them
  const std::vector<TopDownHelperClasses::Tag>& getTags() const
  {
    return tags_;
  }
  /// positions in getProteoforms() of the PrSMs matched by the tag of index @p tag_index; nullptr if none
  const std::vector<int>* getProteoformIndicesMatchedBy(int tag_index) const
  {
    auto it = matching_hits_indices_.find(tag_index);
    return it == matching_hits_indices_.end() ? nullptr : &it->second;
  }
  /// the protein-level hits, as getProteinHits copies them
  const std::vector<ProteinHit>& getProteinHits() const
  {
    return protein_hits_;
  }
  /// free the results (PrSMs, protein hits, tags) with all threads; they are empty afterwards
  void releaseResults();
  /// the ion types of the last run, comma-separated, when ion_type was auto (from the fragmentation method); empty when they were given
  const std::string& getIonTypesFromFragmentation() const
  {
    return ion_types_from_fragmentation_;
  }

  double getMaxTotalModificationMass() const
  {
    return max_total_mod_mass_;
  }

  /// a function that loads the raw MSn spectra of the given scan numbers (FLASHAnnotatorAlgorithm::loadSpectra on the raw mzML)
  using RawSpectrumLoader = std::function<void(const std::set<int>&, std::map<int, MSSpectrum>&)>;

  /// With a loader, every PrSM (targets and decoys alike) is annotated on its raw spectrum before the FDR (FLASHAnnotatorAlgorithm with its
  /// defaults and raw:tol) and ranked by its extension score plus 8 times its raw score.
  void setRawSpectrumLoader(RawSpectrumLoader loader)
  {
    raw_loader_ = std::move(loader);
  }

  /// The proteins known to be in the sample (FLASHTnT -target), by the identifier of their database entry. With native mode, a target
  /// protein that the search did not report in a spectrum is characterized there all the same (the target round of run()), and every
  /// PrSM gets the meta values TargetProtein (1: reported by the search; 2: characterized on request only) and DecoyMargin.
  void setTargetProteins(std::set<std::string> identifiers)
  {
    target_proteins_ = std::move(identifiers);
  }

  /// The protein-level hits, as they were ranked before proteoform characterization. Filled in
  /// both modes, so a run can be used to shortlist proteins even when the extension is performed.
  void getProteinHits(std::vector<ProteinHit>& hits) const
  {
    for (const auto& hit : protein_hits_)
    {
      hits.push_back(hit);
    }
  }

protected:
  void updateMembers_() override;
  /// implemented for DefaultParamHandler
  void setDefaultParams_();

private:
  /// the ion types resolved from the fragmentation method in run() (ion_type auto), comma-separated; empty when given
  std::string ion_types_from_fragmentation_;

  Param tagger_param_, extender_param_, gapped_param_, annotator_param_;
  RawSpectrumLoader raw_loader_;
  /// the identifiers of the target proteins (setTargetProteins)
  std::set<std::string> target_proteins_;
  /// the raw spectra of loadRawSpectra_, by position (raw_slot_: scan to position): their peaks centroided into raw_peaks_ and removed
  /// from raw_spectra_, which keep the precursor information
  std::vector<MSSpectrum> raw_spectra_;
  std::vector<FLASHAnnotatorAlgorithm::PeakArrays> raw_peaks_;
  std::map<int, int> raw_slot_;
  /// how many of the loaded raw spectra were profile spectra (centroided here)
  int raw_profile_count_ = 0;
  /// load the raw spectra of @p scans (raw_loader_) for annotateOnRawSpectra_
  void loadRawSpectra_(const std::set<int>& scans);
  /// free the raw spectra of loadRawSpectra_
  void releaseRawSpectra_();
  /// annotate every hit of @p hits on its raw spectrum (loaded by loadRawSpectra_) and set the combined score
  void annotateOnRawSpectra_(std::vector<ProteinHit>& hits) const;
  /// the raw evidence of the PrSMs of each proteoform combined (meta values CombinedPrSMs, CombinedCoverage, CombinedCoverageChance on its
  /// representative): @p clusters as markRepresentativeProteoformHits_ returns them, @p qvalues the PrSM q-values, a PrSM taking part if its
  /// q-value is at most @p rep_q (with @p use_fdr; otherwise only the representative's own termini and modifications count)
  void setCombinedCoverage_(const std::vector<std::vector<Size>>& clusters, const std::vector<double>& qvalues, double rep_q, bool use_fdr);
  /// native mode: a terminus of a PrSM without a proteoform mass whose side has no more fragments on the raw spectrum than chance is
  /// reported undetermined (-1)
  void setNativeTermini_();
  /// the chance test of setNativeTermini_ for the hits @p hits of proteoform_hits_ (their raw spectra are loaded here and stay loaded):
  /// per hit and side (0: N, 1: C), 1 if the side's terminal fragment envelopes are as likely by chance, 0 if not, -1 if not tested (the
  /// position is open, no raw spectrum or the PrSM could not be annotated)
  std::vector<std::array<int, 2>> nativeSidesAtChance_(const std::vector<Size>& hits);
  /// the proteoform level of every hit (meta value ProteoformLevel: 1, 2A, 2B, 2C, 2D, 3, 4 or 5), by the five-level classification of
  /// proteoform identifications (Smith et al., Nat. Methods 16, 939-940, 2019); @p db the database of the search (the genes of its proteins)
  void setProteoformLevels_(const ProteoformDatabase& db);
  /// the raw-spectrum PrSM of @p hit (its proteoform, bounded by the entry where a terminus is open) and its given precursor mass (-1:
  /// none); false if its spectrum is not loaded
  bool toRawPrSM_(const ProteinHit& hit, FLASHAnnotatorAlgorithm::PrSM& prsm, double& precursor_mass) const;
  /// the raw-evidence score of a hit for the path alternatives of the extension (8 x raw score, as annotateOnRawSpectra_ adds it); the
  /// raw spectra must stay loaded while it is used
  std::function<double(const ProteinHit&)> alternativeRawScorer_(bool shift_corrected = true) const;
  /// path alternatives per candidate protein and extension mode (native: 2, else 0)
  int path_alternatives_ = 0;
  int native_path_pool_ = 0;        ///< native_path_pool
  bool native_path_window_ = true;  ///< native_path_window
  /// one PrSM per spectrum: the one with the lowest q-value among the PrSMs of its own FDR class (@p choice_qvalues, per PrSM of @p hits;
  /// each class counted against its own decoys before the choice), then a determined mass and termini, then the higher score, then the
  /// coverage, then the earlier PrSM; @p label and @p score_name go into the log line
  /// @p alternatives (optional) takes, per spectrum, the best PrSM of each of up to three other proteins than the one reported
  static void keepBestPerSpectrum_(std::vector<ProteinHit>& hits, const std::string& label, const std::string& score_name,
                                   const std::vector<double>& choice_qvalues, std::vector<ProteinHit>* alternatives = nullptr);
  /// FLASH_TRACE_FEATURES: every candidate PrSM before the spectrum's choice, appended to @p file (diagnostics)
  void traceCandidates_(const std::vector<ProteinHit>& hits, const char* file) const;
  /// learned PrSM scoring (scoring_model): its choice weights and confidence trees; null when off
  std::shared_ptr<const LearnedScoringModel> scoring_model_;
  /// protein q-values from the two best PrSMs of each protein (protein_ranking top_two_prsms) instead of its best proteoform
  bool protein_top_two_ = false;
  /// protein_ranking best_score: a protein ranked by the score of its best proteoform, targets and decoys in one list
  bool protein_best_score_ = false;
  /// protein_ranking model: protein q-values from the learned confidence of each protein's best PrSM (with the learned scoring)
  bool protein_model_fdr_ = false;
  /// with scoring_model_: weight of the free shift's search space (log10 shiftedCandidateCount) taken from a determined blind-shift PrSM's confidence
  double shift_penalty_ = 0.0;
  /// class "undetermined, both termini": decoy weight factor (PrSM and proteoform q-values) and pseudo-count of decoys (PrSM q-values)
  double undetermined_decoy_weight_ = 1.0;
  double undetermined_pseudo_decoys_ = 0.0;
  /// class "undetermined, open terminus" reported apart (PrSM q-value 1)
  bool open_terminus_separate_ = false;
  /// with scoring_model_: the spectrum's PrSM chosen by the model's choice score, the others removed, and its score replaced by the model's
  /// confidence (the combined score kept as meta value CombinedScore). @p spectra: the deconvolved spectra by scan number.
  void applyLearnedScoring_(std::vector<ProteinHit>& hits, const std::map<int, const MSSpectrum*>& spectra) const;
  /// residual search rounds of chimeric spectra after the first search (0: off)
  int chimeric_rounds_ = 0;
  /// candidates from gapped tags: off, fallback (spectra without sequence-tag candidates), both, only
  std::string gapped_mode_ = "fallback";
  /// candidates from terminal ladders (residue sums from an intact protein terminus) in every spectrum
  bool terminal_ladders_ = true;
  /// candidates from precursor-anchored ladders (windows whose unmodified mass is the precursor mass) in every spectrum with a precursor mass
  bool precursor_ladders_ = true;
  /// search cascade: sequence tags and ladders in every spectrum, then gapped tags only in the spectra the first stage identifies nothing in
  bool search_cascade_ = true;
  /// search spectra with MS1-based PrSMs again with decoy precursor masses, as decoys of the precursor in the FDR
  bool decoy_precursor_ = false;
  /// co-isolation: an MS1 mass reported by PrSMs of different proteins stays with the protein that explains it best
  bool one_proteoform_per_feature_ = true;
  /// native and targeted runs: candidates of every source chosen by the decoy margin of their spectrum, every candidate's PrSM reported
  bool native_ = false;
  /// native: log the best target and decoy candidate scores per spectrum, round and source (native_margin_report)
  bool native_margin_report_ = false;
  /// native: the decoy margin is raised by log10 of the candidate sources searched (native_source_correction)
  bool native_source_correction_ = true;
  /// native: the base of the decoy margin (native_margin)
  double native_margin_ = 2.5;
  /// native: sliding ladders scored one ion series at a time (sliding_ladder_series single)
  bool sliding_single_series_ = false;
  /// native: the stricter margin of a sliding ladder without a mass and with an undetermined terminus (native_ladder_rule)
  bool native_ladder_rule_ = true;
  /// native: the decoys of the sliding-ladder source (native_ladder_decoys): 0 the database's, 1 reversed targets, 2 shifted masses
  int native_ladder_decoys_ = 0;
  /// native_ladder_decoys shift: the number of decoy shifts used (0: all)
  std::vector<double> native_ladder_decoy_shifts_;
  bool native_raw_decision_ = false;
  bool native_candidate_choice_ = false;
  bool native_termini_shift_rule_ = false;
  double raw_score_weight_ = 8.0; ///< raw:score_weight
  double raw_path_weight_ = 8.0;  ///< raw:path_weight (the choice among path alternatives)
  bool extension_loglr_ = false; ///< ex:extension_score loglr: extension score in log10 units, added to the raw score without a weight
  bool run_mass_offset_ = false; ///< run_mass_offset (default mode): one MS2 mass offset per run
  bool run_mass_offset_ms1_ = false; ///< run_mass_offset both: the precursor masses by an MS1 offset of the run
  bool native_mass_offset_ = false; ///< native_mass_offset: the spectrum's mass offset is removed before the extension
  /// candidate_score unified: tag candidates scored as the mass ladders score an anchor
  bool unified_candidate_score_ = false;
  /// tag_shift_dedup: the shifts of a tag candidate side that agree within the tolerance count once
  bool tag_shift_dedup_ = false;
  /// tag_window: 0 flank, 1 plain, 2 diff (FLASHTaggerAlgorithm::scoreShifts)
  int tag_window_ = 0;
  double decoy_factor_ = 0, pro_fdr_ = 1;
  /// how many nodes (massses) will be used
  /// at most this many masses (best Qscore first) per spectrum are used: 400, lysate MS2 spectra rarely have this many masses; no cap with
  /// native_ (native spectra have 440-570 masses from centroid input, and the cap cut key ladder masses)
  Size max_node_cntr_ = 400;
  double max_total_mod_mass_ = 0;

  bool keep_decoy_ = false;
  bool keep_underdetermined_ = true;
  /// several PrSMs per spectrum (native only)
  bool multiple_hits_per_spec_ = false;
  bool protein_level_only_ = false;
  int max_protein_hits_ = 50;
  int min_protein_hits_ = 5;
  double protein_fdr_ = 0.1;
  std::vector<ProteinHit> proteoform_hits_;
  /// PrSMs of other proteins that lost a spectrum's choice (keepBestPerSpectrum_), for the choice among similar proteins before the FDR
  std::vector<ProteinHit> alternative_hits_;
  std::vector<ProteinHit> protein_hits_;
  std::vector<TopDownHelperClasses::Tag> tags_;
  std::map<int, std::vector<int>> matching_hits_indices_;
  static bool areConsistent_(const ProteinHit& a, const ProteinHit& b, double tol) ;
  /// number of blind modifications of a proteoform hit (variable modifications excluded)
  static Size blindModCount_(const ProteinHit& hit);
  /// precursor_FDR: the group of a PrSM for the decoy precursors (0: no blind modification, 1: common ones only, 2: others)
  static int precursorGroup_(const ProteinHit& hit);
  /// Groups the PrSMs of each protein into proteoforms (areConsistent_ with the representative) and marks the representatives
  /// (meta values Index, Representative, PrSMIndices). With @p by_qvalue, only PrSMs in an FDR class (@p hit_class >= 0) take part, and a
  /// determined PrSM with PrSM q-value (@p qvalues) <= @p rep_q, then the lowest q-value, comes first as representative; otherwise every
  /// PrSM takes part. Then a PrSM with a mass comes first, then the best scoring. Returns the proteoforms as positions in proteoform_hits_,
  /// the representative first, in the order of their representatives.
  std::vector<std::vector<Size>> markRepresentativeProteoformHits_(double tol, const std::vector<int>& hit_class, const std::vector<double>& qvalues,
                                                                   double rep_q, bool by_qvalue);
  /// Protein-level q-values (meta value ProteinQvalue on every hit). @p hit_class is the FDR class of each hit (-1: none; such a hit takes
  /// no part), @p qvalues its PrSM q-value, @p decoys and @p decoy_weights its decoy flag and weight, @p clusters the proteoforms
  /// (positions in proteoform_hits_, the representative first), @p rep_q the PrSM q-value of a passing PrSM, @p db the database (the
  /// processed forms of a protein, for a whole-protein PrSM).
  void setProteinQvalues_(const std::vector<int>& hit_class, const std::vector<double>& qvalues, const std::vector<bool>& decoys,
                          const std::vector<double>& decoy_weights, const std::vector<std::vector<Size>>& clusters, double rep_q,
                          const ProteoformDatabase& db);
  /// protein indices (into @p db's proteins; the fasta indices of a FASTA search) of the proteins (targets and decoys) whose run-level
  /// q-value passes protein_fdr_, from each protein's best tag-based score over its entries in protein_hits_, and of their partners
  std::set<Size> getProteinsPassingFDR_(const ProteoformDatabase& db) const;
  /// @p fixed: per sequence, (position, mass) of its fixed modifications in the sequence (nullptr: none). Per sequence, its rounded
  /// prefix (@p vec_pro) and suffix (@p rev_vec_pro) residue sums, distinct, in the iteration order of an unordered_set of them
  static void vectorizeProteinSequence_(const std::vector<std::string>& cleaned_protein_seqs,
                            std::vector<std::vector<int>>& vec_pro,
                            std::vector<std::vector<int>>& rev_vec_pro,
                            const std::vector<std::vector<std::pair<int, double>>>* fixed = nullptr);
};
} // namespace OpenMS