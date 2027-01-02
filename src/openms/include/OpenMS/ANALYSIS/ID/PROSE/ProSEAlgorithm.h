// Copyright (c) 2002-present, The OpenMS Team -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer:  $
// $Authors: Raphael Förster $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/CONCEPT/ProgressLogger.h>
#include <OpenMS/DATASTRUCTURES/DefaultParamHandler.h>

#include <OpenMS/ANALYSIS/ID/FragmentIndex.h>
#include <OpenMS/ANALYSIS/ID/FragmentIonLikelihoodModel.h>
#include <OpenMS/ANALYSIS/ID/OpenSearchModificationAnalysis.h>
#include <OpenMS/CHEMISTRY/EnzymaticDigestion.h>
#include <OpenMS/CHEMISTRY/ModifiedPeptideGenerator.h>
#include <OpenMS/CHEMISTRY/ResidueModification.h>
#include <OpenMS/FORMAT/FASTAFile.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/METADATA/PeptideIdentificationList.h>

#include <algorithm>   // std::min (used by inline computeModMatchTolerance_)
#include <cmath>       // std::sqrt (MzRecalibration_::Chunk::error)
#include <functional>  // std::hash (ProteinMapping_), std::function (FileResultConsumer, loadSpectra)
#include <iosfwd>      // std::ostream (renderRunSummary / renderModificationSummary)
#include <limits>
#include <map>
#include <memory>      // std::shared_ptr (released_hits_)
#include <string>      // std::string (renderRunSummaryJson return / manifest)
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <utility>     // std::pair (renderRunSummaryJson manifest)
#include <vector>

namespace OpenMS
{

class Percolator;
class TheoreticalSpectrumGenerator;

/**
  @brief Fragment-index-based peptide database search algorithm.

  Provides a self-contained search engine that matches MS/MS spectra against a protein
  database using an FI (Fragment Index). Typical usage:
  - Configure parameters via DefaultParamHandler (mass tolerances, enzyme, charges, etc.)
  - Call search() with an input spectrum file (mzML or Bruker .d) and a FASTA database to populate identification
    outputs (ProteinIdentification and PeptideIdentificationList)

  Notes:
  - Used by the ProSE TOPP tool
*/
class OPENMS_DLLAPI ProSEAlgorithm :
  public DefaultParamHandler,
  public ProgressLogger
{
  public:
    ProSEAlgorithm(); 

    /// PSM meta value of a chimeric search (chimeric:enabled): 1 for a PSM of the selected precursor, 2 for one of a
    /// precursor co-isolated with it
    static constexpr const char* CHIMERIC_RANK = "chimeric_rank";

    /// With 'decoys' auto, the decoys of the database are reused only if there are at least this many decoys per target
    /// protein (and at most MAX_DECOYS_PER_TARGET); otherwise the search refuses the database (Exception::InvalidParameter)
    static constexpr double MIN_DECOYS_PER_TARGET = 0.5;
    /// See MIN_DECOYS_PER_TARGET
    static constexpr double MAX_DECOYS_PER_TARGET = 2.0;

    /// Meta values of the search parameters of a pooled run (the aggregate of a multi-file search, mergeFileResults())
    /// whose inputs were searched with different tolerances, which a calibration that narrows them per input gives: the
    /// precursor and the fragment mass tolerance of each input (a list with one entry per input, in the order of the
    /// inputs and in the tolerance units; -1 for an input that was not pooled, e.g. a failed one). The pooled run
    /// itself then reports the configured tolerances. Not set if all pooled inputs were searched with the same ones.
    static constexpr const char* INPUT_PRECURSOR_TOLERANCES = "input_precursor_mass_tolerances";
    /// See INPUT_PRECURSOR_TOLERANCES
    static constexpr const char* INPUT_FRAGMENT_TOLERANCES = "input_fragment_mass_tolerances";

    /// Exit codes
    enum class ExitCodes
    {
      EXECUTION_OK,
      INPUT_FILE_EMPTY,
      UNEXPECTED_RESULT,
      UNKNOWN_ERROR,
      ILLEGAL_PARAMETERS
    };

    /**
     * @brief Per-run identification statistics for the end-of-search report.
     *
     * Populated by collectRunStatistics_() once a single spectrum file has been
     * searched (post-FDR), plus a few fields captured at well-defined points
     * during search() (target/decoy counts pre-FDR, achieved q-value, timing).
     * All counts refer to one input file. Cross-file/shared facts (database,
     * fragment index, configuration) live in SharedSearchStats instead.
     */
    struct RunStatistics
    {
      std::string input_file;                  ///< spectrum file this run searched (basename or path)
      Size ms2_spectra = 0;                    ///< number of MS2 spectra in the input
      Size profile_spectra = 0;                ///< MS2 spectra recorded as profile (not centroided) spectra
      Size charge_out_of_range_spectra = 0;    ///< MS2 spectra not searched: their charge is outside precursor:min/max_charge
      Size matched_spectra = 0;                ///< spectra with >=1 retained PSM in the final IDs (after FDR, if applied)
      Size target_psms = 0;                    ///< target PSMs in the final IDs (after FDR, if applied)
      Size decoy_psms = 0;                     ///< decoy PSMs in the final IDs (after FDR, if applied)
      bool fdr_applied = false;                ///< true if PSM-level FDR filtering ran
      double achieved_psm_fdr = -1.0;          ///< max retained q-value after FDR (<0 = n/a)
      Size psm_fdr_targets = 0;                ///< target PSMs before FDR:PSM filtered (0 if it was not applied)
      bool psm_fdr_charge_groups = false;      ///< the PSMs may have competed in charge groups (FDR:PSM_groups), each with its own targets
      double lowest_psm_q_value = -1.0;        ///< lowest PSM q-value before FDR:PSM filtered (<0 = n/a); above FDR:PSM, no PSM passes
      Size unique_peptides = 0;                ///< distinct peptide sequences among top hits
      Size unique_proteins = 0;                ///< distinct protein accessions among top hits
      std::map<Int, Size> charge_histogram;    ///< precursor charge -> PSM count
      std::map<Size, Size> missed_cleavage_histogram; ///< missed cleavages -> PSM count
      bool score_stats_valid = false;          ///< true if hyperscore_* below are meaningful
      double hyperscore_min = 0.0;
      double hyperscore_median = 0.0;
      double hyperscore_max = 0.0;
      /// Mass error estimate (ppm) of the top hits of the target PSMs (at least 10): the median of the signed errors
      /// (observed minus theoretical; of the precursor corrected by the hit's isotope error, in an open search of the
      /// PSMs without a delta mass, within 0.05 Da of zero, only), their median absolute
      /// deviation from it (unscaled), and the recommended symmetric tolerance ceil(|median| + 3 * 1.4826 * MAD)
      bool prec_tol_valid = false;             ///< true if precursor-error estimate present
      double prec_err_median = 0.0, prec_err_mad = 0.0, prec_err_recommended = 0.0;
      /// The same of the annotated b and y fragment peaks (without neutral losses) of these PSMs; within the searched
      /// fragment tolerance (unmatched peaks have no error)
      bool frag_tol_valid = false;             ///< true if fragment-error estimate present
      double frag_err_median = 0.0, frag_err_mad = 0.0, frag_err_recommended = 0.0;
      /// true if the fragment errors are those of peaks corrected by a calibration:recalibrate 'curve' model: they hold
      /// only for a search that subtracts the same curve, so the reports give no recommended fragment tolerance then
      bool frag_err_after_curve = false;
      double seconds_search = 0.0;             ///< scoring + post-processing wall time
      double seconds_calibration = 0.0;        ///< calibration pass wall time (0 if disabled)
      double seconds_fdr = 0.0;                ///< FDR filtering wall time (0 if not applied)
      /// calibration: the 'calibration:*' records of the search parameters (the measured errors; with calibration:recalibrate
      /// the mode, the models and the residual errors), as name without the prefix and value; empty without a calibration
      std::vector<std::pair<std::string, DataValue>> recalibration;
    };

    /**
     * @brief Configuration, database and fragment-index facts shared across all
     * input files of one ProSE invocation.
     *
     * Computed once (the fragment index is built once and reused), so these
     * costs/counts must NOT be summed per file. Populated by the multi-file
     * searchWithModificationAnalysis() overloads.
     */
    struct SharedSearchStats
    {
      std::string database_file;               ///< FASTA path (empty for in-memory db)
      std::string enzyme;
      double precursor_tol_lower = 0.0, precursor_tol_upper = 0.0;
      std::string precursor_tol_unit;
      double fragment_tol = 0.0;
      std::string fragment_tol_unit;
      Int min_charge = 0, max_charge = 0;
      Size missed_cleavages = 0;
      std::vector<std::string> fixed_mods, variable_mods, ion_series;
      bool open_search = false;
      bool calibration_enabled = false;
      std::string recalibrate;                 ///< calibration:recalibrate ("none", or empty, when the spectra are not corrected)
      bool peptide_mass_mode = false;
      bool chunked = false;
      bool files_overlapped = false;           ///< a file was post-processed next to the search of the next one
      std::string decoy_mode;                  ///< "generated" | "external" | "none (target-only)"
      double psm_fdr_threshold = 0.0, protein_fdr_threshold = 0.0;
      Size db_target_proteins = 0;             ///< target entries in the searched (augmented) db
      Size db_decoy_proteins = 0;              ///< decoy entries in the searched (augmented) db
      Size indexed_peptides = 0;               ///< peptides in the fragment index (summed over chunks)
      Size indexed_fragments = 0;              ///< theoretical fragments in the index (summed over chunks)
      double seconds_index_build = 0.0;        ///< decoy generation + fragment index build wall time
      double seconds_total = 0.0;              ///< whole-search wall time (set by the caller)
      double seconds_output = 0.0;             ///< of seconds_total, the wall time after the search of the files: the outputs (set by the caller)
      double seconds_qpx_extended = 0.0;       ///< of seconds_output, ProSE's -qpx_extended work: the spectra and predictions of the PSMs (set by the caller)
    };

    /**
     * @brief Outcome of the Percolator rescoring of one search run (see rescoreWithPercolator() and the parameter 'rescore').
     *
     * With 'rescore' off nothing is attempted: @c applied is false and @c skipped_reason empty.
     */
    struct PercolatorRescoring
    {
      /// True if the PSMs were rescored
      bool applied = false;
      /// Why the PSMs were not rescored, as a sentence to show to the user (empty if @c applied or not attempted)
      std::string skipped_reason;
      /// A caveat of an applied rescoring, as a sentence to show to the user (empty if none): Percolator's
      /// sanity check replaced the learned model by the best single feature (Percolator::usedDefaultDirection())
      std::string warning;
      /// True if Percolator's sanity check rejected the learned model of the final scoring as a whole, so that the best
      /// single feature scored the PSMs (Percolator::rejectedLearnedModel(); see @c warning). Not set if only some fold
      /// models were replaced.
      bool used_default_direction = false;
      /// With 'rescore_reuse:mode' other than per_file: the models that scored the PSMs, as a phrase to show to the user (empty:
      /// Percolator trained on the run itself, or a model of the other files, see @c warning)
      std::string model;
    };

    /**
     * @brief Options of Percolator's training for the rescoring (the parameters 'rescoring:...'; the defaults are
     *        ProSE's training: all PSMs, 10 iterations)
     */
    struct PercolatorTraining
    {
      int subset_max_train = 0;  ///< train on at most this many PSMs (drawn by spectrum, then all are scored; 0 = all)
      std::string subset_mode = "out_of_fold"; ///< with a cap: Percolator's 'subset_mode' ("out_of_fold" | "out_of_fold_avg" | "in_sample" | "learning_curve")
      int curve_start = 100000;                ///< learning_curve: rows of the first sample
      double curve_min_gain = 0.002;           ///< learning_curve: relative gain below which a fold stops
      int iterations = 10;       ///< iterations of the cross-validation training
      double tron_epsilon = 1e-7;  ///< stopping tolerance of the SVM solver (TRON)
      bool warm_start = false;     ///< SVM trainings start from the previous iteration's weights (classic training)
      bool classic_training = false; ///< Percolator's training up to 3.09 (parameter 'rescoring:classic_training')
      bool single_cneg = false;    ///< one Cneg candidate instead of three
      std::string solver = "newton"; ///< Percolator's SVM solver (parameter 'rescore_solver', default 'newton')
      std::string use_pi0 = "false"; ///< pi0 estimate in the q-values and PEPs ('rescoring:use_pi0': true, false (the executable with TDC), auto)
      bool train_use_pi0 = true;   ///< pi0 estimate in the q-values that scale the scores of Percolator's cross-validation folds, not in the reported ones ('rescoring:train_use_pi0')
      bool calc_mass_feature = false; ///< Percolator trains on CalcMass ('rescoring:calc_mass_feature'; off, as the tool's default and OpenMS develop since #10717)
      bool fixed_enzyme_termini = false; ///< protein termini are enzymatic sites for enzN/enzC ('rescoring:fixed_enzyme_termini'; UNSAFE: breaks FDR control with Met clipping, keep false)
      bool peptide_level = true;   ///< also Percolator's peptide-level q-values and PEPs (parameter 'rescoring:peptide_level', default)
    };

    /**
      @brief rescoring:stratum_q_values: grouped target-decoy competition on the best hit of every spectrum that has the meta
      value percolator_score; stratum 'protein_nterm' (an evidence at a protein N-terminus, or only Met-clipped
      evidences: aa_before M at start 1) or 'other'; q = (decoys + 1) / max(targets, 1) in percolator_score order (ties:
      decoys first), monotone. Sets the meta values 'stratum' and 'stratum_q_value'; a best hit without percolator_score
      gets only 'stratum_q_value' = 1.
    */
    static void stratumQValues(PeptideIdentificationList& peptide_ids);

    /**
     * @brief rescore_reuse: whether spectrum @p spectrum (its index in the run) of file @p file is drawn for the
     *        training of the models at the sampling fraction @p fraction (rescore_reuse:max_train)
     *
     * A seeded hash-uniform draw per spectrum (all PSMs of a spectrum together), independent of its position: a capped
     * training sample is spread at random over the whole run, not its first spectra. The 5 % of the spectra whose draw
     * is highest are calibration spectra and never drawn for training.
     */
    static bool reuseTrainingDraw(UInt64 seed, Size file, Size spectrum, double fraction);

    /// rescore_reuse: whether spectrum @p spectrum of file @p file is drawn as a calibration spectrum (whose decoys set
    /// the scale of a model; never trained on) at the calibration fraction @p fraction: from the 5 % of the spectra
    /// whose draw is highest, so never a training spectrum (reuseTrainingDraw()) at any fraction
    static bool reuseCalibrationDraw(UInt64 seed, Size file, Size spectrum, double fraction);

    /**
     * @brief Comprehensive search result including modification analysis
     *
     * This structure contains all outputs from an open search including:
     * - Standard protein and peptide identifications
     * - Delta mass statistics table (histogram of mass shifts)
     * - PTM statistics table (mapped modifications with residue analysis)
     * - Per-run identification statistics for the end-of-search report
     */
    struct SearchResult
    {
      ExitCodes exit_code = ExitCodes::EXECUTION_OK;
      std::vector<ProteinIdentification> protein_ids;
      PeptideIdentificationList peptide_ids;
      OpenSearchModificationAnalysis::OpenSearchAnalysisResult modification_analysis;
      bool is_open_search = false;
      RunStatistics stats;
      /// Outcome of the Percolator rescoring of this run (parameter 'rescore')
      PercolatorRescoring percolator;
      PeptideIdentificationList pre_fdr_peptide_ids; ///< the PSMs before rescoring and FDR:PSM; only filled with setKeepPreFdrPsms(true)
      /// The PSMs whose q-values pass FDR:protein_inference_PSM but not FDR:PSM (targets and decoys, with the q-value
      /// as main score): the protein inference and the picked-protein FDR use them with @c peptide_ids, but they are
      /// not reported (see applyCompleteSetProteinFDR()). The multi-file searches fill it with FDR:protein > 0 and an
      /// FDR:PSM filter below FDR:protein_inference_PSM, and mergeFileResults() moves it out; the single-file
      /// searchWithModificationAnalysis() overloads use it for their protein FDR and return it empty.
      PeptideIdentificationList inference_only_peptide_ids;
    };

    /**
     * @brief Multi-file search result bundle.
     *
     * Returned by the file-list searchWithModificationAnalysis() overloads. Holds
     * one SearchResult per input file (in @p per_file, in input order) and a
     * single @p aggregate result whose peptide_ids are the concatenation of all
     * per-file PSMs and whose modification_analysis is computed once on the
     * pooled set of PSMs.
     *
     * Special cases for @p aggregate:
     *  - When the input list contains exactly one file, @p aggregate is left
     *    almost-empty (only @c is_open_search and @c exit_code are set) — the
     *    single-file pooled aggregate would just duplicate @c per_file[0] and
     *    re-run modification analysis on the same PSMs. Callers should use
     *    @c per_file[0] for the result in this case.
     *  - When every per-file run failed, @p aggregate.exit_code is set to the
     *    first non-OK per-file exit code (so callers can inspect it without
     *    walking the @p per_file vector).
     *  - When the caller passed @c build_pooled_aggregate = false, the pooled
     *    PSM copy is not retained: @p aggregate is left almost-empty (only
     *    @c is_open_search and @c exit_code), exactly as in the single-file
     *    case. In OPEN search the pooling still happens internally because the
     *    aggregate modification analysis needs it, so
     *    @c aggregate.modification_analysis is populated as usual and only
     *    @c aggregate.protein_ids / @c aggregate.peptide_ids are released
     *    afterwards. In closed search nothing is pooled at all.
     *  - With 'rescore', a file that Percolator cannot rescore on its own
     *    (e.g. fewer than 100 PSMs, or its own model fails Percolator's sanity
     *    check) gets the scores of a model trained on the
     *    files it rescored on their own, or if there are none, all files are
     *    rescored together (see rescoreFilesTogether_()). Only if that fails, a
     *    file with a rejected model keeps Percolator's single-feature scores,
     *    the others their search engine scores, and the
     *    runs report different search engines (Percolator / ProSE): the pooled
     *    copies of the runs then all get ProSE's engine, so that
     *    IDMergerAlgorithm merges them (see mergeFileResults() for the
     *    scores); the runs of @p per_file stay as they are.
     *
     * The aggregate's @c protein_ids template is taken from the first
     * successful per-file result (search parameters are identical across files
     * by construction), with the primary MS run path overwritten to list every
     * input file. Its PSMs carry the meta value 'id_merge_index', the input
     * position of their file (see poolSearchedFiles_()).
     */
    struct MultiFileSearchResult
    {
      std::vector<SearchResult> per_file;
      SearchResult aggregate;

      /// Effective decoy marker resolved from the shared database, for a
      /// caller-side merged-PSM protein-FDR step (e.g. the ProSE TOPP tool's
      /// -out_merged path). Empty when the search was target-only (decoys=ignore).
      std::string decoy_string;
      /// Position of @c decoy_string (true = prefix, false = suffix).
      bool decoy_is_prefix = true;
      /// True when the searched databases contained decoys (FDR possible).
      bool have_decoys = false;

      /// Configuration / database / fragment-index facts shared across all input
      /// files (the index is built once and reused), for the end-of-search report.
      SharedSearchStats shared;
      /// Whether all inputs shared one PSM and peptide FDR competition, including automatic pooling.
      bool pooled_psm_fdr = false;
    };

    /// The pooled evaluation of a multi-file search (the ProSE tool's -out_merged).
    struct MergedResult
    {
      std::vector<ProteinIdentification> protein_ids; ///< one pooled run; empty if no file succeeded
      /// PSMs of all files; meta value 'id_merge_index' = input position of the file
      PeptideIdentificationList peptide_ids;
      /// picked-protein FDR applied and its filter at FDR:protein (and, with remove_decoys, the decoys removed)
      bool protein_fdr_applied = false;
      /// With rescoring: per input (index as 'id_merge_index') and peptide (unmodified sequence), the input's own
      /// 'peptide q-value', which splitMergedPsms() gives the PSMs back (the pooled PSMs have the one across the inputs)
      std::vector<std::unordered_map<std::string, double>> file_peptide_q_values;
    };

    /**
     * @brief Prepared per-database state shared across multiple spectrum files.
     *
     * Holds the (decoy-augmented) protein database and the built FragmentIndex
     * so that searching N spectrum files against the same FASTA pays the index
     * build cost only once. Construct via prepareContext() and pass to the
     * context-taking search() overload.
     */
    struct SearchContext
    {
      std::vector<FASTAFile::FASTAEntry> db;
      FragmentIndex fragment_index;

      /// When true, the context-taking search() overload will release
      /// `fragment_index` (via clear()) after scoreSpectraAgainstIndex_
      /// returns, reclaiming its heap footprint before the PeptideIndexing
      /// Aho-Corasick pass — which is otherwise the RSS high-water mark
      /// on large databases. Set by single-use callers (e.g. the
      /// internal search(spectra, fasta_db, ...) wrapper that creates
      /// a throw-away ctx). Default false preserves the reuse contract
      /// for callers that built ctx via prepareContext() and want to
      /// run multiple search() calls against it.
      bool release_fragment_index_after_scoring = false;

      /// Effective decoy marker carried by `db` (auto-detected for external
      /// decoys, or the configured prefix for internally generated ones).
      /// Empty when the search is target-only. Feeds PeptideIndexing and the
      /// protein-level FDR so they recognise the same decoys that were searched.
      std::string decoy_string;
      /// Position of `decoy_string` (true = prefix, false = suffix).
      bool decoy_is_prefix = true;
      /// True when `db` contains decoy entries (generated or external), i.e.
      /// target-decoy FDR is possible.
      bool have_decoys = false;
      /// True when `fragment_index` also holds c and z+1 ions for electron-activated
      /// spectra (ions:by_activation); only those spectra are matched against them. See
      /// prepareContext(). search() does not add them to a context: for such spectra and
      /// a context without these ions, it builds a temporary index for the call.
      bool electron_ions = false;
      /// True when `db` was built with peptide:clip_nterm_methionine and its decoys were taken from the input database
      /// and start with M far less often than its targets (e.g. reversed proteins). Every search of the context then runs
      /// without rescoring:terminal_features and rescoring:stratum_q_values, which would tell targets from such decoys.
      bool decoys_lack_initial_met = false;
    };

    /**
     * @brief Search spectra in a spectrum file (mzML or Bruker .d) against a protein database using an FI-backed workflow.
     *
     * Populates protein and peptide identifications, including search meta data, PSM hits,
     * and search engine annotations. Parameters are taken from this instance (DefaultParamHandler).
     *
     * @param[in] in_spectra Input path to the spectra file (mzML or Bruker .d) containing MS/MS spectra to search.
     *                    An mzML file may also be a remote location (http://, https://, ftp:// or s3://, see
     *                    FileHandler::isRemote()): it is streamed, and logged and stored (e.g. as primary MS run
     *                    path) by its name without credentials and query (FileHandler::displayName()).
     * @param[in] in_db   Input path to the protein sequence database in FASTA format.
     * @param[out] prot_ids Output container receiving search meta data and protein-level information.
     * @param[out] pep_ids  Output container receiving spectrum-level peptide identifications (PSMs).
     *
     * @return ExitCodes indicating success (EXECUTION_OK) or the encountered error condition.
     *
     * Side effects:
     *  - Updates ProgressLogger during processing.
     *  - Assigns identifiers and sets search engine name/version in prot_ids/pep_ids.
     *
     * Errors:
     *  - May signal invalid parameters via ILLEGAL_PARAMETERS exit code.
     *  - May propagate OpenMS exceptions (e.g., I/O or parse errors) from underlying components.
     */
    ExitCodes search(const std::string& in_spectra,
      const std::string& in_db,
      std::vector<ProteinIdentification>& prot_ids,
      PeptideIdentificationList& pep_ids) const;

    /**
     * @brief Finalize protein-level FDR on a COMPLETE protein set (a single input file,
     * or a merged cross-file aggregate).
     *
     * Runs protein inference (BasicProteinInferenceAlgorithm, see inferProteins()), picked-protein FDR
     * (Savitski et al. 2015), threshold filtering at @p protein_fdr, then removes decoys
     * and repairs indistinguishable-protein / protein-group / peptide-evidence references
     * so the result stores as schema-valid, decoy-free idXML.
     *
     * The inference and the picked-protein FDR use the reported PSMs (@p peptide_ids, e.g. those that pass FDR:PSM)
     * together with @p inference_only_psms (e.g. those up to FDR:protein_inference_PSM), as ProteomicsLFQ infers
     * proteins on PSMs of a looser cutoff before it filters them at its PSM FDR: more decoy proteins for the picked
     * FDR, and the score of a protein is the best PEP of its PSMs (the raw search engine score without a PEP, see
     * inferProteins()). The proteins and the indistinguishable groups are filtered at @p protein_fdr, each by its own
     * q-value (the picked FDR of the groups counts a group once, however many targets it holds, so a group can be
     * above the cutoff while its proteins are not), and only the proteins of the groups that pass stay. The reported
     * PSMs stay as they are, but for the decoys that the finalization removes and the PSMs all of whose proteins the
     * filter removed (as ProteomicsLFQ removes them: no reported PSM is left without a protein); the proteins and
     * groups that none of them references afterwards (the decoys, and the proteins only @p inference_only_psms
     * support) are removed.
     *
     * Shared by the file-based single-file search() above, mergeFileResults() and the ProSE TOPP tool's
     * single-file finalization, so the exact IDFilter sequence and ordering live in one
     * place (they previously existed as copies that could drift).
     *
     * Precondition: @p protein_ids is non-empty and the set is statistically complete —
     * picked-protein FDR does not compose across runs. The caller gates on "decoys in the searched
     * database" and "FDR requested".
     *
     * The q-values are estimated as (decoys + 1) / targets (see FalseDiscoveryRate), also if no decoy protein is left
     * after the inference (with a warning): each of T target proteins then has the q-value 1 / T. So no protein passes
     * @p protein_fdr with fewer than 1 / @p protein_fdr target protein groups (e.g. 100 at 1 %): the result is then
     * empty, without PSMs too, and a warning tells the number needed.
     *
     * With @p remove_decoys false the decoys are kept, as mergeFileResults() keeps them: the picked-protein FDR keeps
     * the decoy proteins, with q-values, the filter at @p protein_fdr applies to them as to the targets, the decoy PSMs
     * stay, and only the references to the proteins the filter removed go.
     *
     * @param[in,out] protein_ids Protein identifications (operates on protein_ids[0]).
     * @param[in,out] peptide_ids The reported PSMs; only the best hit of each is kept, decoy PSMs are removed
     *                            (unless @p remove_decoys is false), and so are the PSMs whose proteins all fail the
     *                            protein FDR.
     * @param[in] decoy_string Accession marker identifying decoy proteins.
     * @param[in] decoy_is_prefix Whether @p decoy_string is a prefix (true) or suffix (false).
     * @param[in] protein_fdr Picked-protein q-value threshold (expected > 0).
     * @param[in] remove_decoys Remove the decoy PSMs and proteins (the finalization, as in the ProSE tool).
     * @param[in] inference_only_psms PSMs that the inference and the picked-protein FDR use as well, but that are not
     *                                reported (SearchResult::inference_only_peptide_ids); their identifiers are ignored.
     *                                No default, so that a caller cannot drop the searches' inference-only PSMs
     *                                unnoticed: pass the search result's (empty with FDR:PSM 0 or FDR:protein_inference_PSM
     *                                at or below FDR:PSM), or an empty list for PSMs without them.
     * @return Whether the picked-protein FDR was applied: false if it was skipped (an empty @p decoy_string, or no
     *         protein left after the inference).
     */
    static bool applyCompleteSetProteinFDR(std::vector<ProteinIdentification>& protein_ids,
                                           PeptideIdentificationList& peptide_ids,
                                           const std::string& decoy_string,
                                           bool decoy_is_prefix,
                                           double protein_fdr,
                                           bool remove_decoys,
                                           const PeptideIdentificationList& inference_only_psms);

    /**
     * @brief The protein inference of the protein FDR (applyCompleteSetProteinFDR()) and of mergeFileResults().
     *
     * Runs BasicProteinInferenceAlgorithm on the best hits of @p peptide_ids and @p inference_only_psms (copies that
     * hold what the inference reads; the PSMs themselves stay unchanged) for the run protein_ids[0], with the
     * algorithm's 'score_type': "PEP" if every PSM carries a posterior error probability (after Percolator rescoring
     * the main score is the q-value, and the PEP is the meta value MS:1001493), so that a protein scores with the best
     * PEP of its PSMs (as a posterior probability, 1 - PEP), as in ProteomicsLFQ. Otherwise "RAW", ProSE's score
     * 'ln(hyperscore)' if every PSM carries it (as main score, or as a meta value after rescoring or FDR:PSM; e.g. a
     * pooled set of which Percolator rescored only some files), else another raw search engine score that all PSMs
     * carry, or the main score if they carry none.
     *
     * @param[in,out] protein_ids Protein identifications; protein_ids[0] gets the scores and the indistinguishable
     *                            groups, and loses the proteins without PSMs and the decoy proteins that only
     *                            'target+decoy' PSMs support (evidence for the targets only). As the PSMs stay
     *                            unchanged, they can still reference such a decoy: remove these references before the
     *                            result is stored (IDFilter::removeDanglingProteinReferences()).
     * @param[in] peptide_ids PSMs of the run.
     * @param[in] inference_only_psms Further PSMs of the run (their identifiers are ignored).
     * @return The 'score_type' used: "PEP", "RAW" or "" (the main score).
     */
    static std::string inferProteins(std::vector<ProteinIdentification>& protein_ids,
                                     const PeptideIdentificationList& peptide_ids,
                                     const PeptideIdentificationList& inference_only_psms = PeptideIdentificationList());

    /**
     * @brief Removes the proteins that no PSM references, and them from the protein groups.
     *
     * Keeps the protein hits of each run of @p protein_ids whose accession a peptide evidence of a hit of a PSM of the
     * run (by identifier) in @p peptide_ids or @p also_referencing names (IDFilter::removeUnreferencedProteins() for one list), and
     * updates the indistinguishable groups and the protein groups of each run (IDFilter::updateProteinGroups()). The
     * protein FDR does this after its filters (applyCompleteSetProteinFDR()); a search leaves the proteins of a run as
     * PeptideIndexing produced them (those of all hits, also of the PSMs that FDR:PSM removed).
     */
    static void removeUnreportedProteins(std::vector<ProteinIdentification>& protein_ids,
                                         const PeptideIdentificationList& peptide_ids,
                                         const PeptideIdentificationList& also_referencing = PeptideIdentificationList());

    /**
     * @brief Removes the repeated entries of a protein database, which searching would report twice (e.g. a FASTA file
     * concatenated twice, or contaminants added twice).
     *
     * An entry whose accession (FASTA identifier) an entry before it has, with the same sequence, is removed (the first
     * one stays, with its description); the number removed is logged as a warning that names @p source.
     *
     * @param[in,out] db The database, in file order.
     * @param[in] source The database file (or another name of the database) for the messages.
     * @return The number of entries removed.
     * @throws Exception::ParseError if two entries of one accession have different sequences: they cannot both be
     *         reported under it, and which one is meant is unknown. The message names the accession and @p source.
     */
    static Size removeDuplicateProteins(std::vector<FASTAFile::FASTAEntry>& db, const std::string& source);

    /**
     * @brief Annotate PSM q-values by target-decoy competition of the best hit of each spectrum, as FDR:PSM does.
     *
     * The q-values are (D + 1) / T (D decoys and T targets scoring at least as well), as Percolator's with
     * target-decoy competition, so a file has the same estimate whether Percolator rescored it or not. The best hit of
     * each spectrum is kept, decoys included, and its score replaced by the q-value; no filtering.
     * With FDR:PSM_groups = 'scored_charges' and multiply charged fragments scored (scoring:fragment_charges), PSMs
     * whose best hits were scored with different numbers of fragment charges compete separately, because HyperScore
     * grows with the number of theoretical ions. With one group, or a group without target or decoy hits, all PSMs
     * compete together.
     *
     * @param[in,out] peptide_ids PSMs with target_decoy annotations (PeptideIndexing).
     */
    void annotatePsmQValues(PeptideIdentificationList& peptide_ids) const;

    /**
     * @brief Peptide-level q-values of Percolator-rescored PSMs, of one run or pooled from several: meta value
     * 'peptide q-value' (Constants::UserParam::PEPTIDE_Q_VALUE) of the first hit of each identification.
     *
     * FalseDiscoveryRate::applyBasicPeptideLevel() over all identifications in @p peptide_ids, with their Percolator
     * PEP (meta value 'percolator_pep') as the score: a peptide is an unmodified sequence, its best PSM (lowest PEP)
     * competes with its label (meta value 'target_decoy'; 'target+decoy' counts as target), and the q-value of a
     * peptide is the lowest (decoy peptides + 1) / target peptides among the PEP thresholds that accept it
     * (FalseDiscoveryRate's 'conservative' estimate; PEPs equal within 1e-12 are accepted together). The PEPs only rank
     * the peptides; the q-values come from the target-decoy competition. The searches use it for each run (its own
     * peptides) and for the pooled PSMs of several runs (mergeFileResults()), so the two have the same definition.
     *
     * The PSMs are ranked by PEP, not by the SVM score: the PEPs of different runs are on one scale, posterior
     * probabilities of each run's model, which the SVM scores of the runs' models are not. Each run's PEPs of target and
     * decoy PSMs come from the same function of its scores, so the decoy peptides above a threshold still estimate the
     * false target peptides above it. A per-run peptide list at an FDR does not pool: true peptides recur across the
     * runs, false ones rarely do, so the union of the runs' lists has a higher FDR than each list.
     *
     * Only the first hit of each identification is ranked, as the PSM of its spectrum (ProSE keeps only the best hit
     * per spectrum after the rescoring); it gets the q-value of its peptide, the other hits lose a 'peptide q-value' they
     * had. A PEP that is not a number ranks last. The main scores stay.
     *
     * @param[in,out] peptide_ids The PSMs, targets and decoys (e.g. the pooled PSMs of several runs, before decoys are
     *                            removed).
     * @param[out] target_peptides_1pct If not null: the number of target peptides (unmodified sequences) at q <= 0.01.
     * @return false (and no hit keeps a 'peptide q-value') if a first hit has no 'percolator_pep' or no target/decoy
     *         annotation, e.g. a PSM of a run that Percolator did not rescore.
     */
    static bool annotatePeptideQValues(PeptideIdentificationList& peptide_ids, Size* target_peptides_1pct = nullptr);

    /**
     * @brief Rescore the PSMs of one search run in-process with Percolator, as the parameter 'rescore' does in every search.
     *
     * Trains Percolator (Percolator::rescorePSMs) on the standard PIN feature set
     * (PercolatorInfile::getStandardFeatureSet) plus the search engine features of the run (the
     * search parameters' 'extra_features', or 'score' without them), with train_best_positive,
     * target-decoy competition (post_processing_tdc), the PSMs for training up to @p max_train_psms (subset_max_train)
     * and nonparametric PEPs, as the percolator executable. Percolator q-values become the main
     * score (score type "q-value"; the SVM score and PEP are kept as meta values), only the best
     * hit per spectrum is kept (with the q-value of its peptide among the run's peptides, 'peptide q-value', see
     * annotatePeptideQValues(); not with rescore_method 'reset'), and the runs are marked as post-processed by
     * Percolator (search
     * engine "Percolator", version "3.09-vendored", meta value 'percolator' and the
     * "Percolator:*" search parameter meta values PercolatorAdapter writes).
     *
     * The searches of this class call it for every run when the parameter 'rescore' is on (the
     * default), before their PSM-level FDR, which then filters on the rescored PSMs' q-values.
     * Call it directly only to rescore PSMs of a search with 'rescore'
     * off, whose FDR filtering must then be off too (FDR:PSM and FDR:protein 0), so that
     * Percolator gets all target and decoy PSMs.
     *
     * The PSMs are not rescored, and stay unchanged, with fewer than 100 PSMs, without decoy PSMs
     * or if Percolator fails; @c skipped_reason of the result then says why. Nothing is logged
     * about the skip, so that the caller can report it with its context (e.g. the input file).
     *
     * @param[in,out] protein_ids The runs of the search; the first one gives the enzyme and the
     *                            search engine features. Marked as post-processed by Percolator if
     *                            the PSMs were rescored.
     * @param[in,out] peptide_ids Target and decoy PSMs of the run (with 'target_decoy' annotations
     *                            and peptide evidences, as from PeptideIndexing).
     * @param[in] threads Threads Percolator may use (values above 9 use 9, values <= 0 use 3); never
     *                    more than OpenMP allows. Cross-validation trains 9 models at a time (3 folds x
     *                    3 Cneg values), so more than 9 do not help. The results do not depend on it.
     * @param[in] max_train_psms The most PSMs Percolator trains on (its subset_max_train; 0: all, the default); all are
     *                           scored. The searches pass 'percolator:max_train_psms'.
     *
     * @return Whether the PSMs were rescored, and if not, why.
     */
    static PercolatorRescoring rescoreWithPercolator(std::vector<ProteinIdentification>& protein_ids,
                                                     PeptideIdentificationList& peptide_ids,
                                                     int threads,
                                                     Size max_train_psms = 0);

    /**
     * @brief The name of @p enzyme as PercolatorInfile computes the enzN/enzC/enzInt features of a .pin
     *
     * PercolatorInfile knows only Percolator's lower-case enzyme names and treats every other name as
     * "every site is enzymatic". This maps OpenMS's names (e.g. Trypsin/P to trypsinp, PepsinA to pepsin)
     * and returns "no_enzyme" for an enzyme Percolator does not know. rescoreWithPercolator() and the
     * ProSE tool's -out_pin use it.
     */
    static std::string pinEnzymeName(const std::string& enzyme);

    /**
     * @brief The enzyme argument of PercolatorInfile (store(), the in-process rescoring) for the enzN/enzC/enzInt features
     * of the search's @p enzyme: its Percolator name (pinEnzymeName(); a ProteaseDB enzyme without one keeps its name,
     * so that PercolatorInfile uses its cleavage rule) with "+termini" (@p fixed_enzyme_termini: protein termini and the
     * position after an initial Met are cleavage sites) or "+keep_termini" (the features of ProSE int15, the default).
     */
    static std::string pinFeatureEnzyme(const std::string& enzyme, bool fixed_enzyme_termini);

    /**
     * @brief The MS2 spectra of a spectrum file as the searches of this class read them.
     *
     * Sorted by RT, their peaks by m/z. An mzML file is read in chunks that the OpenMP threads of
     * this thread (at most 16) parse in parallel, in one pass over the file; other files (Bruker .d,
     * Thermo .raw), or an mzML file whose layout the chunks do not support (e.g. compressed), with
     * FileHandler::loadExperiment(). For a second look at the spectra of a search, e.g. those of its
     * PSMs (ProSE's -qpx_extended). A remote mzML file (http://, https://, ftp:// or s3://, see
     * FileHandler::isRemote()) is streamed by MzMLFile.
     *
     * @param[in] filename The spectrum file (mzML, mzPeak, Bruker .d or Thermo .raw), or the remote location of an mzML file
     * @param[in] keep If set, only the spectra it accepts are kept, so that the result holds only
     *                 those in memory. It is called on several threads at once.
     * @return The spectra
     * @throws Exception::BaseException as FileHandler::loadExperiment() if the file cannot be read
     */
    static PeakMap loadSpectra(const std::string& filename, const std::function<bool(const MSSpectrum&)>& keep = {});

    /**
     * @brief Apply the PSM-level FDR to PSMs that were rescored separately, e.g. with rescoreWithPercolator() on the
     * result of a search with 'rescore' and the FDR filters off.
     *
     * For PSMs that rescoreWithPercolator() rescored (@p rescored), the scores are Percolator
     * q-values already. Otherwise they get q-values by annotatePsmQValues() first (FDR:PSM_groups
     * of this instance), provided the run has decoy proteins
     * (protein hits with 'target_decoy' "decoy"). The PSMs are then filtered at @p psm_fdr
     * (IDFilter::filterHitsByScore); target and decoy PSMs are filtered alike, decoys are not removed
     * (that is the protein FDR's finalization, see applyCompleteSetProteinFDR()).
     *
     * The searches of this class do not call it: their own PSM-level FDR (after the rescoring with 'rescore') takes
     * the decoys of the searched database, so that a run without a decoy PSM is filtered too, with q-values 1/T.
     * Here the run's protein hits are all that tells whether the search had decoys.
     *
     * @param[in] protein_ids The runs of the search; the first one tells whether there are decoys.
     * @param[in,out] peptide_ids PSMs of the run, rescored by rescoreWithPercolator() or with their
     *                            search engine scores.
     * @param[in] rescored Whether rescoreWithPercolator() rescored @p peptide_ids (its @c applied).
     * @param[in] psm_fdr PSM q-value threshold.
     * @param[out] inference_only_psms If given, receives the PSMs that the filter removes but whose q-values pass
     *                                 FDR:protein_inference_PSM of this instance, for the protein inference
     *                                 (SearchResult::inference_only_peptide_ids); left empty if nothing was filtered.
     *
     * @return False if nothing was filtered: @p psm_fdr <= 0, no runs or no PSMs, or PSMs that were
     *         not rescored without decoy proteins to estimate the FDR with.
     */
    bool applyDeferredPsmFDR(const std::vector<ProteinIdentification>& protein_ids,
                             PeptideIdentificationList& peptide_ids,
                             bool rescored,
                             double psm_fdr,
                             PeptideIdentificationList* inference_only_psms = nullptr) const;

    /**
     * @brief Search with comprehensive results including modification analysis tables
     *
     * This method performs a peptide database search and additionally returns
     * structured modification analysis results for open search mode. This is the
     * recommended method for modification discovery workflows.
     *
     * The method automatically:
     * - Detects open search mode based on precursor tolerance
     * - Computes delta mass statistics
     * - Maps delta masses to known modifications
     * - Generates PTM statistics with residue localization
     * - Writes TSV output files if output_base_name is provided
     * - Applies FDR:protein as search() does, after the modification analysis
     *
     * @param[in] in_spectra Input path to the spectra file (mzML or Bruker .d) containing MS/MS spectra
     * @param[in] in_db Input path to the protein sequence database in FASTA format
     * @param[in] output_base_name Optional base name for output files (TSV tables)
     * @return SearchResult containing identifications and modification analysis
     *
     * Example usage:
     * @code
     * ProSEAlgorithm algo;
     * Param p = algo.getParameters();
     * p.setValue("precursor:mass_tolerance_lower", 500.0);  // Open search
     * p.setValue("precursor:mass_tolerance_upper", 500.0);
     * p.setValue("precursor:mass_tolerance_unit", "Da");
     * algo.setParameters(p);
     *
     * auto result = algo.searchWithModificationAnalysis("spectra.mzML", "database.fasta", "output");
     * if (result.exit_code == ExitCodes::EXECUTION_OK && result.is_open_search)
     * {
     *   // Access PTM statistics
     *   for (const auto& ptm : result.modification_analysis.ptm_stats.entries)
     *   {
     *     std::cout << ptm.name << ": " << ptm.count << " PSMs" << std::endl;
     *   }
     *
     *   // Access delta mass statistics
     *   for (const auto& dm : result.modification_analysis.delta_mass_stats.entries)
     *   {
     *     std::cout << dm.delta_mass << " Da: " << dm.count << " PSMs" << std::endl;
     *   }
     * }
     * @endcode
     */
    SearchResult searchWithModificationAnalysis(const std::string& in_spectra,
                                                const std::string& in_db,
                                                const std::string& output_base_name = "") const;

    /**
     * @brief In-memory search: search spectra against a protein database without file I/O.
     *
     * Same as the file-based search() but takes pre-loaded spectra and FASTA entries directly.
     * Spectra are preprocessed in-place (filtered, deisotoped, normalized). With calibration:recalibrate, the
     * precursor m/z and the peaks of the MS2 spectra also come back corrected by the measured m/z errors (the observed
     * precursor m/z kept as meta value 'observed_precursor_mz' of the precursor).
     *
     * @param[in,out] spectra  MS/MS spectra to search (preprocessed in-place; with calibration:recalibrate, m/z corrected).
     * @param[in] fasta_db  Protein sequence database as FASTA entries.
     * @param[out] prot_ids  Output protein-level identifications.
     * @param[out] pep_ids   Output spectrum-level peptide identifications (PSMs).
     * @return ExitCodes indicating success or error.
     *
     * Internally this is a thin wrapper around prepareContext() + the
     * context-taking search() overload, so the FragmentIndex is rebuilt on every
     * call. For repeated searches against the same database, prefer calling
     * prepareContext() once and reusing the resulting SearchContext.
     */
    ExitCodes search(PeakMap& spectra,
                     const std::vector<FASTAFile::FASTAEntry>& fasta_db,
                     std::vector<ProteinIdentification>& prot_ids,
                     PeptideIdentificationList& pep_ids) const;

    /**
     * @brief Build a SearchContext (decoy-augmented database + FragmentIndex) for reuse.
     *
     * Performs the database preparation and FragmentIndex construction steps so
     * that subsequent calls to search(spectra, ctx, ...) can reuse the same
     * index across many spectrum files. If decoy generation is enabled
     * (parameter "decoys"), decoys are generated and shuffled into the
     * returned context's db member exactly once here.
     *
     * @param[in] fasta_db Protein sequence database as FASTA entries.
     * @return Prepared SearchContext containing the (possibly decoy-augmented)
     *         database and the built FragmentIndex.
     *
     * Thread-safety: concurrent search() calls reading the same SearchContext are
     * safe (per FragmentIndex query thread-safety contract) as long as
     * calibration:enabled is off. A successful calibration sets the calibrated
     * tolerances as query parameters of the context's FragmentIndex until the call
     * returns, so calibrated searches must not share a context concurrently.
     * Do not call prepareContext() concurrently on the same algorithm instance.
     */
    SearchContext prepareContext(const std::vector<FASTAFile::FASTAEntry>& fasta_db) const;

    /**
     * @brief Build a SearchContext whose FragmentIndex also holds c and z+1 ions.
     *
     * As prepareContext(fasta_db). With @p electron_ions, the index also holds c and z+1
     * ions, which ions:by_activation scores for electron-activated spectra (ETD, ECD, EThcD,
     * ETciD). Only those spectra are matched against them, so other spectra get the same
     * candidates as from prepareContext(fasta_db). Use it when the spectra to search contain
     * such spectra: search() otherwise builds a temporary index with these ions for each call.
     *
     * @param[in] fasta_db Protein sequence database as FASTA entries.
     * @param[in] electron_ions Also index c and z+1 ions.
     * @return Prepared SearchContext.
     */
    SearchContext prepareContext(const std::vector<FASTAFile::FASTAEntry>& fasta_db, bool electron_ions) const;

    /**
     * @brief In-memory search using a pre-built SearchContext.
     *
     * Searches @p spectra against the database and FragmentIndex held in @p ctx.
     * The fragment index build cost (decoy generation, peptide/fragment
     * generation, sorting, bucketing) is paid by prepareContext() and is not
     * repeated here, making this overload the right choice when searching many
     * spectrum files against the same database.
     *
     * @param[in,out] spectra MS/MS spectra to search (preprocessed in-place; with calibration:recalibrate, m/z
     *            corrected, as by the overload without a context).
     * @param[in,out] ctx Pre-built SearchContext from prepareContext(). Taken
     *            by non-const reference because the underlying FragmentIndex
     *            query API is non-const, even though the index content is not
     *            modified during the search; the @c db member is also handed
     *            non-const to the downstream PeptideIndexing step (which
     *            requires a non-const reference).
     * @param[out] prot_ids Output protein-level identifications.
     * @param[out] pep_ids  Output spectrum-level peptide identifications (PSMs).
     * @return ExitCodes indicating success or error.
     */
    ExitCodes search(PeakMap& spectra,
                     SearchContext& ctx,
                     std::vector<ProteinIdentification>& prot_ids,
                     PeptideIdentificationList& pep_ids) const;

    /**
     * @brief In-memory search with modification analysis: no file I/O required.
     *
     * Same as the file-based searchWithModificationAnalysis() but takes pre-loaded data.
     *
     * @param[in,out] spectra  MS/MS spectra (preprocessed in-place; with calibration:recalibrate, m/z corrected).
     * @param[in] fasta_db  Protein sequence database as FASTA entries.
     * @param[in] output_base_name  Optional base name for TSV output files.
     * @return SearchResult containing identifications and modification analysis.
     */
    SearchResult searchWithModificationAnalysis(PeakMap& spectra,
                                                const std::vector<FASTAFile::FASTAEntry>& fasta_db,
                                                const std::string& output_base_name = "") const;

    /**
     * @brief Multi-file search with modification analysis (in-memory FASTA).
     *
     * Builds a single SearchContext (decoy generation + FragmentIndex) from
     * @p fasta_db and reuses it across all input spectrum files. Each input
     * file produces its own SearchResult including a per-file modification
     * analysis (TSV written if a non-empty per-file base name is provided). An
     * additional aggregate SearchResult is computed by pooling all per-file
     * peptide identifications and running modification analysis once on the
     * pooled set (see @p build_pooled_aggregate to skip retaining that second
     * copy of every PSM).
     *
     * Progress: the search of each input file is a progress step of its own,
     * labelled "Searching &lt;file name&gt; (i of n)..." (i from 1, in input order).
     * Consumers identify the per-file step by this label. Every start of a
     * per-file step is balanced by its end, also if the search of the file
     * fails or throws; the steps nested in it are not exception-safe (one that
     * an exception leaves stays open). The steps of the search of the file
     * (index build, filtering, scoring, ...) nest one level below it (depth 0
     * for the per-file step, depth 1 inside), but this nesting holds only with
     * one OpenMP thread: with more, the background reading of the next mzML
     * file shares the static step depth of the ProgressLogger, and the depths
     * reported are not reliable. Chunk-major searches (database:chunk_size > 0
     * with a database of more proteins, decoys included, than the chunk size)
     * emit no per-file step.
     *
     * @param[in] in_spectra_files Spectrum file paths (mzML or Bruker .d). An mzML file may also be a remote
     *            location (http://, https://, ftp:// or s3://, see FileHandler::isRemote()): it is streamed, and
     *            logged and stored (e.g. as primary MS run path) by its name without credentials and query
     *            (FileHandler::displayName()).
     * @param[in] fasta_db Protein sequence database as FASTA entries.
     * @param[in] output_base_names Optional per-file base names for
     *            modification-analysis TSV outputs. Must be empty or have the
     *            same length as @p in_spectra_files. Empty entries skip TSV
     *            writing for that file.
     * @param[in] aggregate_base_name Optional base name for the aggregate
     *            modification-analysis TSV output. Empty disables aggregate
     *            TSV writing (the aggregate analysis is still computed).
     * @param[in] build_pooled_aggregate Whether the pooled PSM set is retained
     *            in @p aggregate. Pooling copies every per-file PSM a second
     *            time, so callers that never read @c aggregate.peptide_ids
     *            should pass false. With false, @c aggregate.protein_ids and
     *            @c aggregate.peptide_ids come back empty (only
     *            @c is_open_search and @c exit_code are set); the aggregate
     *            modification analysis is unaffected — in open search the
     *            pooled set is still built internally, analyzed, and then
     *            released. Default true (unchanged behavior).
     * @return MultiFileSearchResult bundling per-file results and aggregate.
     *
     * Errors:
     *  - Throws Exception::InvalidParameter if @p output_base_names is
     *    non-empty and its size differs from @p in_spectra_files.
     */
    MultiFileSearchResult searchWithModificationAnalysis(
        const std::vector<std::string>& in_spectra_files,
        const std::vector<FASTAFile::FASTAEntry>& fasta_db,
        const std::vector<std::string>& output_base_names = {},
        const std::string& aggregate_base_name = "",
        bool build_pooled_aggregate = true) const;

    /**
     * @brief Multi-file search with modification analysis (FASTA file path).
     *
     * Convenience overload that loads the FASTA database from @p in_db and
     * delegates to the in-memory multi-file overload. The database file path
     * is recorded in each per-file ProteinIdentification's SearchParameters
     * (and on the aggregate result).
     *
     * @p build_pooled_aggregate is forwarded unchanged; see the in-memory
     * overload for its exact effect on @c aggregate.
     *
     * @see searchWithModificationAnalysis(const std::vector<std::string>&, const std::vector<FASTAFile::FASTAEntry>&, const std::vector<std::string>&, const std::string&, bool) const
     */
    MultiFileSearchResult searchWithModificationAnalysis(
        const std::vector<std::string>& in_spectra_files,
        const std::string& in_db,
        const std::vector<std::string>& output_base_names = {},
        const std::string& aggregate_base_name = "",
        bool build_pooled_aggregate = true) const;

    /**
     * @brief Pools result (moving its PSMs out), infers proteins across files, applies FDR:protein of this instance
     * with picked-protein FDR if decoy proteins were identified and then, by default, removes the decoys.
     *
     * The evaluation of the ProSE tool's -out_merged, for the result of a multi-file
     * searchWithModificationAnalysis() with the parameters of this instance:
     *  - Pooling: the pooled aggregate of the search (@c build_pooled_aggregate) is taken as it is. Without one (e.g.
     *    @c build_pooled_aggregate false, or a search of a single file, which builds none), the runs of the files that
     *    were searched (exit code EXECUTION_OK) are merged with IDMergerAlgorithm: the PSMs of the files are moved,
     *    their runs are copied and stay with the files. 'id_merge_index' is the input position of a PSM's file (its
     *    index in @p in_spectra_files, see poolSearchedFiles_()). The pooled run
     *    lists @p in_spectra_files as its primary MS run paths and gets the current date. If the calibration gave the
     *    files different mass tolerances, the pooled run reports the tolerances of this instance and lists those of
     *    each input (INPUT_PRECURSOR_TOLERANCES, INPUT_FRAGMENT_TOLERANCES).
     *  - Cross-file protein inference (inferProteins(): a protein scores with the best PEP of its PSMs, or the best
     *    search engine score without PEPs) on the best hit of each pooled PSM.
     *  - Percolator ('rescore') rescored only some files with PSMs (which the multi-file search avoids, unless the model
     *    of the other files or of all files fails too; a warning names the others): each PSM keeps the q-value of its file (Percolator's, or
     *    target-decoy q-values of ProSE's score), on which FDR:PSM filtered it, but the proteins are scored by
     *    ProSE's score 'ln(hyperscore)' of all PSMs, as only the rescored ones have a PEP (on the inference's copies
     *    of the PSMs: the PSMs keep their scores). The pooled run reports ProSE's search engine. So that all PSMs of
     *    the pooled run have one main score type, the PSMs of a file that was not rescored and has no q-values yet
     *    (FDR:PSM 0) get the target-decoy q-values of ProSE's score of their file (annotatePsmQValues(); unfiltered),
     *    as with FDR:PSM > 0.
     *  - Peptide-level q-values across the files (Percolator rescoring of every file that has PSMs, not rescore_method
     *    'reset'): annotatePeptideQValues() on the pooled PSMs (those that passed FDR:PSM in their file; all with
     *    FDR:PSM 0), before the protein FDR removes decoys, replaces each file's own 'peptide q-value' (the same
     *    function on the file's PSMs before FDR:PSM), which the result keeps per file and peptide
     *    (@c file_peptide_q_values, for splitMergedPsms()). Otherwise, the pooled PSMs keep no 'peptide q-value' (a
     *    per-file value is no FDR of the pooled peptides), with a warning.
     *  - With FDR:protein > 0 and decoys in the searched database: applyCompleteSetProteinFDR(), whose inference also
     *    uses the PSMs of the files between FDR:PSM and FDR:protein_inference_PSM
     *    (@c per_file[i].inference_only_peptide_ids, which are moved out), with picked-protein FDR (Savitski et al.
     *    2015) and the filter at FDR:protein (also if the inference identified no decoy protein, see there). The
     *    finalization then removes the decoys, the proteins without a pooled PSM and the
     *    references to removed proteins. With @p remove_decoys false the picked-protein FDR keeps the decoy proteins
     *    in the run, with q-values (FalseDiscoveryRate's add_decoy_proteins; the q-values of the targets are the
     *    same), and the filter applies to them as to the targets; the decoy PSMs and the decoy proteins that pass are
     *    kept, and only the references to the proteins the filter removed go (peptide evidences, indistinguishable
     *    proteins and protein groups), so that the result can still be stored, e.g. as idXML. Without the protein
     *    FDR the result keeps the targets and decoys, but for the decoy proteins that only 'target+decoy' PSMs
     *    reference and these references (see inferProteins(); the files' own runs keep these proteins).
     *
     * @param[in,out] result The search result. Its pooled aggregate's identifications are moved into the returned
     *                       result; without an aggregate, the PSMs of the files that were searched are, while the runs
     *                       of the files (@c per_file[i].protein_ids: search parameters, meta values such as
     *                       PeptDeepRescoring::NCE_META_VALUE, primary MS run paths) stay as they are. The statistics,
     *                       exit codes, Percolator outcomes and modification analyses stay, too. Unchanged if
     *                       Exception::IllegalArgument is thrown. If the evaluation fails after the PSMs were moved out
     *                       (an exception, which is passed on), the files get them back, in their order, as far as the
     *                       evaluation changed them (at most only the best hit of each, and q-values as above; each file's
     *                       own 'peptide q-value' again); their PSMs between FDR:PSM and FDR:protein_inference_PSM are gone.
     * @param[in] in_spectra_files The input files of the search, in its order: one per entry of @c result.per_file.
     *                             They are stored as primary MS run paths as given: for a remote location, pass its
     *                             FileHandler::displayName().
     * @param[in] remove_decoys Whether the finalization of the protein FDR removes the decoy PSMs and proteins (default,
     *                          as in the ProSE tool's -out_merged). False keeps those that pass, e.g. to show them;
     *                          @c protein_fdr_applied of the result still tells whether the FDR was applied. No effect
     *                          without the protein FDR.
     * @return The pooled run and PSMs; empty if no file was searched.
     *
     * @throws Exception::IllegalArgument if @p in_spectra_files has not one entry per file of @p result.
     */
    MergedResult mergeFileResults(MultiFileSearchResult& result, const StringList& in_spectra_files,
                                  bool remove_decoys = true) const;

    /**
     * @brief Makes the PSMs of each file of a multi-file search its part of the pooled result (mergeFileResults()), so
     * that per-file outputs agree with the pooled one.
     *
     * The pooled finalization of the protein FDR removes PSMs that the files still have: the PSMs all of whose proteins
     * fail the protein FDR and, with its remove_decoys, the decoy PSMs; it also drops the peptide evidences of the
     * proteins that failed. This moves the PSMs of @p merged (merged.peptide_ids, empty afterwards) into the files of
     * @p result by their 'id_merge_index' (the input position of their file, which is removed), in their order, as the
     * PSMs of the runs of the files (their identifiers). Their 'peptide q-value' becomes the file's own again
     * (merged.file_peptide_q_values; none without), not the one across the files that the pooled result has. The
     * proteins of each file become the proteins of the pooled
     * run (merged.protein_ids) that its PSMs reference, with their pooled scores (e.g. the q-values of the protein FDR,
     * with the pooled run's score type and inference engine) and the pooled indistinguishable groups and protein groups
     * of these proteins (with their pooled scores), so that each file's outputs state why its proteins are there.
     * Without a pooled run, the file keeps the proteins its PSMs reference (removeUnreportedProteins()). A file
     * without a PSM in @p merged gets none. Store the pooled PSMs (e.g. as idXML) before.
     *
     * @param[in,out] merged The pooled result of @p result. Its PSMs are moved out.
     * @param[in,out] result The multi-file search that @p merged pools. The files that were searched (exit code
     *                       EXECUTION_OK) get their PSMs from @p merged; the statistics stay (see updateFinalStats()).
     * @throws Exception::IllegalArgument (and nothing changed) if a PSM of @p merged has no 'id_merge_index' of a file of
     *         @p result that was searched.
     */
    static void splitMergedPsms(MergedResult& merged, MultiFileSearchResult& result);

    /// The prefix under which the caller's user sets the parameters of this instance (e.g. 'Search:' in the ProSE tool):
    /// the messages of parameters it refuses name them with it (e.g. Search:precursor:min_charge). Set it before
    /// setParameters(). Default: none.
    void setParameterNamePrefix(const std::string& prefix) { parameter_name_prefix_ = prefix; }

    /// With @p keep = true, the multi-file searchWithModificationAnalysis() overloads also return the PSMs of each
    /// file before the rescoring ('rescore') and FDR:PSM, in SearchResult::pre_fdr_peptide_ids (e.g. for a
    /// Percolator .pin): the search engine scores, every reported hit and the decoys. Default: false (no copy).
    void setKeepPreFdrPsms(bool keep)
    {
      keep_pre_fdr_psms_ = keep;
      if (!keep) { pre_fdr_peptide_ids_ = PeptideIdentificationList(); }
    }

    /// The consumer of the files' results (setFileResultConsumer()): file index, result. Must only read the result.
    using FileResultConsumer = std::function<void(Size, const SearchResult&)>;

    /**
     * @brief Lets the multi-file searchWithModificationAnalysis() overloads hand each file's result to @p consumer as
     * soon as it is final, e.g. to write it while the next file is searched.
     *
     * Called for every file but the last whose search succeeded, right after its search, unless the search changes
     * the results of the files later: the rescoring is deferred (rescore_reuse 'joint' or 'static', for the files of
     * the training), Percolator could not rescore the file on its own or rejected the model learned on it (with 'rescore', see rescoreFilesTogether_()), or
     * the database is chunked. (The pooled aggregate is built from copies, after the consumers.) The results lack what the file-path
     * overload sets after the search (SearchParameters::db of the first ProteinIdentification). The consumer runs on a
     * helper thread with two of the OpenMP threads of the searching thread (one if it has fewer than 8), which the search takes
     * back after the consumer returned, where it starts its next phase; the next file's search goes on meanwhile. Only
     * one consumer runs at a time, and the search waits for the last one before it returns. If the searching thread
     * has fewer threads than the machine has cores (then a read in the background takes threads from it, see
     * BackgroundSpectra in the .cpp) or only one, the consumer runs on the searching thread itself, before the next
     * file. Exceptions of the consumer are ignored: it handles its errors itself. An empty function (default) turns
     * this off.
     */
    void setFileResultConsumer(FileResultConsumer consumer)
    {
      file_result_consumer_ = std::move(consumer);
    }

  protected:
    void updateMembers_() override;

    /// Slimmer structure as storing all scored candidates in PeptideHit objects takes too much space
    struct AnnotatedHit_
    {
      AASequence sequence;
      /*
      std::string_view sequence;
      SignedSize peptide_mod_index; ///< enumeration index of the non-RNA peptide modification
      */
      // Layout: doubles first, then floats, then int, then uint16_t — minimizes padding (40 bytes excluding AASequence)
      double score = 0; ///< main score
      double delta_mass = 0.0; ///< mass difference for open search (Da)
      float prefix_fraction = 0; ///< fraction of annotated prefix ions (a/b/c)
      float suffix_fraction = 0; ///< fraction of annotated suffix ions (x/y/z)
      float mean_error = 0.0f; ///< mean absolute fragment mass error
      int isotope_error = 0; ///< isotope offset used for this PSM
      uint16_t applied_charge = 0; ///< precursor charge used for this PSM
      uint16_t matched_prefix_ions = 0; ///< number of matched prefix ions (a/b/c)
      uint16_t matched_suffix_ions = 0; ///< number of matched suffix ions (x/y/z)
      UInt32 index_peptide = 0; ///< Index in getPeptides() only for unpartitioned mapping. A merged hit has a transient shortlist position.

      /// The order of AASequence::operator<, with modifications compared by full id instead of by address: by length, then
      /// the N-terminal modification, then per residue its one-letter code and its modification, then the C-terminal one.
      /// No modification comes first, so of two positional isomers the one modified later is first, as on develop.
      /// Returns -1, 0 or 1.
      static int compareSequences(const AASequence& a, const AASequence& b)
      {
        if (a.size() != b.size()) return a.size() < b.size() ? -1 : 1;
        const auto mod = [](const ResidueModification* x, const ResidueModification* y)
        {
          if (x == y) return 0;
          if (x == nullptr) return -1;
          if (y == nullptr) return 1;
          const int c = x->getFullId().compare(y->getFullId());
          return c < 0 ? -1 : c > 0 ? 1 : 0;
        };
        if (const int c = mod(a.getNTerminalModification(), b.getNTerminalModification())) return c;
        for (Size i = 0; i < a.size(); ++i)
        {
          const int letter = a[i].getOneLetterCode().compare(b[i].getOneLetterCode());
          if (letter != 0) return letter < 0 ? -1 : 1;
          if (const int c = mod(a[i].getModification(), b[i].getModification())) return c;
        }
        return mod(a.getCTerminalModification(), b.getCTerminalModification());
      }

      static bool hasBetterScore(const AnnotatedHit_& a, const AnnotatedHit_& b)
      {
        if (a.score != b.score) return a.score > b.score;
        if (const int c = compareSequences(a.sequence, b.sequence)) return c < 0;
        if (a.applied_charge != b.applied_charge) return a.applied_charge < b.applied_charge;
        return a.isotope_error < b.isotope_error;
      }
    };

    /**
     * @brief Running summary of the *complete* candidate pool of one spectrum.
     *
     * scoreSpectraAgainstIndex_() prunes each spectrum to max(searchTopHits_(), 2)
     * candidates as soon as it has scored them, so by the time postProcessHits_()
     * runs the surviving hits are no longer a sample of the search space: with the
     * default report:top_hits=1 only two candidates remain, and derived features
     * such as `ln_num_candidates` or `hyperscore_zscore` would degenerate into a
     * binary flag and a rescaled delta score respectively.
     *
     * add() is therefore called for every candidate the moment it is scored --
     * before pruning and before zero-scoring candidates are dropped -- so the
     * summary reflects the full pool. Instances accumulate across chunks in the
     * chunked search paths, where each chunk contributes its own candidates for
     * the same spectrum. With peptide:deduplicate enabled for a fragment index,
     * repeated peptidoform/charge/isotope hypotheses in later chunks are skipped
     * before add(). Fragment-index searches apply the global cap once, after merging
     * the per-chunk shortlists. Peptide-mass mode retains per-chunk scoring.
     *
     * The mean, SD and count describe every scored candidate. `best` and
     * `second_best` only count the candidates that can be reported (those with
     * fragment:min_matched_ions): a candidate that the minimum drops must not
     * lend the reported best hit its margin (delta score) or its z-score.
     * `second_best` is the best score of another *peptide*: the best peptide with
     * I instead of L (or the reverse) has the same mass and the same fragments, so
     * it always scores the same and says nothing about how well the hit stands out.
     */
    struct OPENMS_DLLAPI CandidatePoolStats_ // exported: the class test calls zScore() (MSVC links nothing of a nested struct without it)
    {
      double sum = 0.0;         ///< sum of all candidate scores
      double sumsq = 0.0;       ///< sum of squared candidate scores
      double best = 0.0;        ///< best reportable candidate score (HyperScore is non-negative, so 0 doubles as "none seen")
      double second_best = 0.0; ///< best reportable score of a peptide other than that of `best` (see peptideKey())
      UInt64 best_peptide = 0;  ///< peptideKey() of the candidate with the best score; 0 = none seen
      Size count = 0;           ///< number of candidates scored
      /// Bounded global shortlist for chunked fragment indexes. No pointers into expired partitions.
      std::vector<FragmentIndex::RankedPeptide> shortlist;
      /// Only the nonspecific peptide-mass path scores realized prefixes before merging.
      /// Empty in non-chunked searches; full keys resolve hash collisions by equality.
      std::unordered_set<std::string> seen_candidates;
      /// OpenMP thread number that last scored this spectrum (its hits are freed on that thread: see search())
      int scoring_thread = 0;

      /**
       * @brief Identifies a peptide by its modified sequence with I and J read as L, which have the same mass.
       *
       * Other peptides with the same fragments get different keys: the same modification on the N-terminus or on the
       * first residue (or on the C-terminus or the last residue), and Deamidated (N) and D, or Deamidated (Q) and E.
       *
       * A 64-bit hash of that sequence, so that the summary of a spectrum stays small.
       */
      static UInt64 peptideKey(const AASequence& peptide);

      /**
       * @brief Fold one freshly scored candidate into the summary.
       *
       * @param[in] score The score of the candidate
       * @param[in] peptide The candidate. It competes with the best one only if it is another peptide (peptideKey())
       * @param[in] reportable False for a candidate that cannot be reported (fewer than fragment:min_matched_ions): it
       *                       counts in the pool's mean, SD and count, not in best and runner-up
       */
      void add(double score, const AASequence& peptide, bool reportable = true)
      {
        // (a candidate that scores at most as the runner-up changes neither: no key needed)
        if (reportable && score > second_best)
        {
          const UInt64 key = peptideKey(peptide);
          if (score > best)
          {
            if (key != best_peptide) { second_best = best; }
            best = score;
            best_peptide = key;
          }
          else if (key != best_peptide) { second_best = score; }
        }
        sum += score;
        sumsq += score * score;
        ++count;
      }

      /// Best minus runner-up over the full pool: the delta score of the best hit.
      double deltaScore() const { return best - second_best; }

      /// The delta score of a hit below the best one: its own score minus that of the best other peptide. For the best
      /// peptide itself (its I/L twin) that is the runner-up, for all others `best` (<= 0, as Sage's delta_best).
      double deltaScore(double score, const AASequence& peptide) const
      {
        return score - (peptideKey(peptide) == best_peptide ? second_best : best);
      }

      /**
       * @brief How much of an outlier the best score is within its own candidate pool.
       *
       * Standard score of `best` against the mean and (population) SD of all
       * `count` candidates -- a lightweight significance proxy, since HyperScore
       * (unlike e.g. MS-GF+'s SpecEValue) has no closed-form e-value.
       *
       * Standardising against the whole pool rather than against the `count - 1`
       * non-best candidates keeps the statistic bounded: by Samuelson's inequality
       * a pool member cannot deviate from its own mean by more than sqrt(count - 1)
       * SDs, so the feature tops out at sqrt(scoring:max_candidates_per_spectrum - 1)
       * (7 at the default cap of 50). The leave-one-out form has no such bound --
       * with two candidates the SD of the single remaining score is 0 by
       * construction, and the ratio diverges. That mattered in practice: on a
       * 70k-PSM Orbitrap run the leave-one-out form produced values up to 6.5e+07,
       * which is enough to dominate Percolator's feature standardisation.
       *
       * Returns 0 when fewer than two candidates were scored, and when every
       * candidate scored the same -- in both cases the best candidate does not
       * stand out from the pool.
       */
      double zScore() const { return zScore(best); }

      /**
       * @brief The standard score of @p score (a candidate of this pool) against the same pool statistics as zScore().
       *
       * zScore(best) is zScore(). A hit below the best one gets the z-score of its own score (postProcessHits_()),
       * which is bounded in the same way (Samuelson's inequality holds for every pool member). 0 in the same cases
       * as zScore().
       */
      double zScore(double score) const;
    };

    /**
      @brief MS2 deisotoping rule of preprocessSpectra_().

      Filled from the parameters fragment:deisotope_* by updateMembers_(), whose defaults are the Sage-like rule
      (min_peaks = 2, charge_cap_precursor: charges up to the precursor charge, at most 3, and sum_intensity). The member
      defaults are the behaviour before these parameters existed (envelopes of at least three peaks, charges 1-3 in every
      spectrum, the monoisotopic peak keeps its own intensity); the preprocessSpectra_() overload without settings uses them.
    */
    struct DeisotopingSettings_
    {
      unsigned int min_peaks{3};          ///< fragment:deisotope_min_peaks
      bool charge_cap_precursor{false};   ///< fragment:deisotope_charge_cap = precursor
      bool sum_intensity{false};          ///< fragment:deisotope_sum_intensity
    };

    /**
      @brief The charges the deisotoper gave the peaks (calibration:recalibrate curve), per spectrum and peak

      A deisotoped peak of charge z > 1 is moved to the m/z of its singly charged ion, but a 'curve' model gives the error
      at the m/z it was measured at: with these charges applyRecalibration_() corrects the peaks in place instead of
      deisotoping the corrected peaks as measured again. @p searched is aligned with the searched peaks, @p deisotoped
      with the peaks after deisotoping, before the window and top-N filters (the fragment-evidence copies and the ion
      priors of all peaks). An empty list: every peak as measured (z <= 1).
    */
    struct PeakCharges_
    {
      std::vector<std::vector<std::uint8_t>> searched, deisotoped;
    };

    /**
      @brief filter, deisotope, decharge spectra

      @p deisotoping sets the envelope rule of the deisotoper (see DeisotopingSettings_).

      With @p ion_evidence, a compact copy of every spectrum's peaks is kept for the self-trained ion priors
      (annotate:self_trained_ion_priors): the peaks after deisotoping, before the window and top-N filters, or, with
      @p ion_evidence_scored_peaks, the peaks that are scored. The lists are indexed like @p exp after its sort by RT.

      With @p query_spectra, a copy of each spectrum after zero-intensity removal and m/z sorting, before
      deisotoping and local filtering, is kept for candidate retrieval (fragment:query_spectrum=raw); with
      @p evidence_spectra, a copy after deisotoping, before window/top-N filtering (annotate:local_fragment_evidence).
      Both are aligned with @p exp after its sort by RT.
    */
    static void preprocessSpectra_(PeakMap& exp,
                                   double fragment_mass_tolerance,
                                   bool fragment_mass_tolerance_unit_ppm,
                                   bool deisotope_requested,
                                   Size peaks_keep_n,
                                   Int peaks_window_top,
                                   const std::string& window_type,
                                   const DeisotopingSettings_& deisotoping,
                                   FragmentIonLikelihoodModel::PeakLists* ion_evidence = nullptr,
                                   bool ion_evidence_scored_peaks = false,
                                   PeakMap* evidence_spectra = nullptr,
                                   PeakMap* query_spectra = nullptr,
                                   PeakCharges_* charges = nullptr);

    /// preprocessSpectra_() with the DeisotopingSettings_ defaults (the behaviour before its parameters existed)
    static void preprocessSpectra_(PeakMap& exp,
                                   double fragment_mass_tolerance,
                                   bool fragment_mass_tolerance_unit_ppm,
                                   bool deisotope_requested,
                                   Size peaks_keep_n,
                                   Int peaks_window_top,
                                   const std::string& window_type = "auto");

    /**
     * @brief Learn per-run fragment ion likelihoods from confident PSMs and annotate every hit with them.
     *
     * Implements annotate:self_trained_ion_priors. The spectra are split into two folds by the parity of their
     * scan_index. Each fold trains its own FragmentIonLikelihoodModel on its rank-one target hits at target-decoy
     * competition q <= annotate:ion_prior_train_fdr of the native score, computed within the fold, with their
     * reversed sequences matched against the same spectra as noise. Every hit is then scored by the model of the
     * other fold (cross-fitting), so neither a PSM's own spectrum nor its label, nor any other label of its fold,
     * enters the model that scores it; targets and decoys are scored alike. Both folds need
     * annotate:ion_prior_min_psms training PSMs (a fold without a decoy hit has the estimate (0 + 1) / T); otherwise
     * all features of the file are 0 and a warning is logged. This run-level gate is the one place where the labels
     * of a fold reach its own features: at the boundary, a single label (in either fold) decides whether both folds
     * get their cross-fitted features or all zeros. The gate treats targets and decoys alike, but it is not formally
     * independent of the labels. Adds the feature names to the search parameters' extra_features and records the
     * settings that determine the features (annotate:ion_prior_*) and the training set (ion_prior:*). Native scores
     * and the retained candidates are unchanged. Call after PeptideIndexing (target/decoy labels) and before FDR
     * (which overwrites the native scores). Does nothing when the ion priors are off, which includes target-only
     * searches (decoys=ignore).
     *
     * @param[in] spectra Preprocessed spectra, indexed by the scan_index meta value of the PSMs (precursor
     *            activation selects the ion series).
     * @param[in] evidence Peak lists of the same spectra from preprocessSpectra_.
     * @param[in,out] protein_ids Search parameters of protein_ids[0] receive the feature names and training facts.
     * @param[in,out] peptide_ids Every hit receives the meta values of annotate:ion_prior_features (ion_prior_llr,
     *                ion_prior_explained, ion_prior_topk_observed).
     */
    void annotateIonPriors_(const PeakMap& spectra,
                            const FragmentIonLikelihoodModel::PeakLists& evidence,
                            std::vector<ProteinIdentification>& protein_ids,
                            PeptideIdentificationList& peptide_ids) const;

    /// Reversed sequence keeping the C-terminal residue and every residue's modification: the noise hypothesis of a confident PSM
    static AASequence reversedNoiseSequence_(const AASequence& sequence);

    /// Keep the strongest peaks in each non-overlapping 100 Da window, including a short final window.
    static void filterLocalPeaks_(MSSpectrum& spectrum, Size peaks_per_window);

    /// How decoys are obtained/recognised for a search (parameter "decoys").
    enum class DecoyMode_
    {
      AUTO,     ///< ensure decoys: use those already present, otherwise generate
      GENERATE, ///< always (re)generate decoys from the targets (strip existing first)
      IGNORE    ///< search targets only; remove any decoys present in the database
    };

    /**
     * @brief Resolved decoy handling for one concrete input database.
     *
     * Produced by resolveDecoyStrategy_() and consumed by
     * buildDecoyAugmentedDB_() and the downstream PeptideIndexing / FDR steps,
     * so the same decoys that are searched are also the ones scored.
     */
    struct DecoyStrategy_
    {
      bool generate{false};       ///< reverse target proteins to synthesise decoys
      bool strip_existing{false}; ///< drop pre-existing decoy entries before searching
      bool have_decoys{false};    ///< searched DB will contain decoys (FDR possible)
      std::string decoy_string;   ///< effective marker for PeptideIndexing + protein FDR
      bool is_prefix{true};       ///< position of decoy_string
      std::string strip_string;   ///< marker of pre-existing decoys to strip
      bool strip_is_prefix{true}; ///< position of strip_string
    };

    /**
     * @brief Decide how to obtain/recognise decoys for @p db.
     *
     * Detects pre-existing decoys via the common-marker heuristic
     * (OpenMS::DecoyHelper), falling back to the configured decoy_prefix for
     * custom markers, then maps the "decoys" mode (auto/generate/ignore) onto a
     * concrete DecoyStrategy_.
     */
    DecoyStrategy_ resolveDecoyStrategy_(
        const std::vector<FASTAFile::FASTAEntry>& db) const;

    /**
     * @brief ProSE parameters made safe to hand to a FragmentIndex.
     *
     * FragmentIndex declares its own (unused) boolean "decoys" flag with
     * restrictions {true,false}. ProSE's "decoys" parameter is the richer
     * auto/generate/ignore enum and manages decoys at the database level, so
     * forwarding it verbatim would trip FragmentIndex's validation. This returns
     * getParameters() with "decoys" overridden to "false".
     *
     * @param[in] electron_ions Also index c and z+1 ions, for electron-activated spectra
     *            (ions:by_activation).
     */
    Param fragmentIndexParameters_(bool electron_ions = false) const;

    /// Theoretical spectrum generators for the configured ion series and for electron-activated
    /// spectra (ions:by_activation); defined in the source file
    struct SpectrumGenerators_;

    /// An m/z error model of calibration:recalibrate (defined below)
    struct MzRecalibration_;

    /// Generators for scoring, annotation and calibration, configured from the ions:* parameters
    SpectrumGenerators_ spectrumGenerators_() const;

    /// Local fragment evidence of one candidate (annotate:local_fragment_evidence).
    struct LocalFragmentEvidence_
    {
      double chance_match_surprise = 0.0;
      double mass_competition_evidence = 0.0;
    };

    /// Peak counts per Da in a fixed +/-50 m/z window around each peak of a sorted spectrum.
    static std::vector<double> localPeakDensities_(const MSSpectrum& spectrum);

    /**
     * @brief Compute local fragment-match evidence on the spectrum before window/top-N peak filtering.
     *
     * Matches each intact theoretical ion to its nearest experimental peak. Surprise is
     * sum(max(0, -log(2 * tolerance_Da * local_density))). Competition evidence is
     * sum(1 / (1 + alternative_assignments + local_density)). Alternative hypotheses
     * include all configured intact ions and generic H2O/NH3 losses, divided by the
     * fragment charge. Losses only discount ambiguous matches; they are not scored as
     * additional matches and do not require sequence-specific loss eligibility.
     *
     * @param[in] spectrum Sorted experimental spectrum after zero-intensity removal and
     *                    optional deisotoping, before window/top-N peak filtering.
     * @param[in] theoretical Sorted intact ions, with the TSG's aligned integer charge array.
     * @param[in] densities Result of localPeakDensities_(spectrum), reused for all candidates.
     * @param[in] tolerance Positive, finite matching tolerance.
     * @param[in] ppm Whether tolerance is given in ppm rather than Da.
     * @return Two additive annotations; zero without matches. Neither is a calibrated PSM p-value.
     */
    static LocalFragmentEvidence_ localFragmentEvidence_(const MSSpectrum& spectrum,
                                                        const MSSpectrum& theoretical,
                                                        const std::vector<double>& densities,
                                                        double tolerance, bool ppm);

    /// localFragmentEvidence_() restricted to the ions of @p theoretical with charge <= @p max_charge, with a
    /// caller-owned buffer for the sorted alternative assignments (reused across candidates).
    static LocalFragmentEvidence_ localFragmentEvidence_(const MSSpectrum& spectrum,
                                                        const MSSpectrum& theoretical,
                                                        int max_charge,
                                                        const std::vector<double>& densities,
                                                        double tolerance, bool ppm,
                                                        std::vector<double>& alternatives);

    /// localFragmentEvidence_() with the charges of the peaks of @p theoretical given (@p charges, one per peak)
    static LocalFragmentEvidence_ localFragmentEvidence_(const MSSpectrum& spectrum,
                                                        const MSSpectrum& theoretical,
                                                        const std::vector<Int>& charges,
                                                        int max_charge,
                                                        const std::vector<double>& densities,
                                                        double tolerance, bool ppm,
                                                        std::vector<double>& alternatives);

    /// True if the precursor of @p spectrum was activated by electrons (ETD, ECD, EThcD or ETciD)
    static bool isElectronActivated_(const MSSpectrum& spectrum);

    /// Number of spectra that ions:by_activation also scores with c and z+1 ions (0 if it is off)
    Size countElectronActivated_(const PeakMap& spectra) const;

    /**
     * @brief Build the searched database according to @p strategy.
     *
     * Optionally strips pre-existing decoys and/or generates fresh decoys by
     * reversing the target proteins. Produces FASTA entries only — does not
     * construct a FragmentIndex.
     */
    std::vector<FASTAFile::FASTAEntry> buildDecoyAugmentedDB_(
        const std::vector<FASTAFile::FASTAEntry>& fasta_db,
        const DecoyStrategy_& strategy) const;

    /// As above, but takes the entries of @p fasta_db over instead of copying them
    std::vector<FASTAFile::FASTAEntry> buildDecoyAugmentedDB_(
        std::vector<FASTAFile::FASTAEntry>&& fasta_db,
        const DecoyStrategy_& strategy) const;

    /// Sets the effective rescoring:terminal_features and rescoring:stratum_q_values for a database: as requested, or
    /// both off, with a warning, if its decoys rarely start with M (@p decoys_lack_initial_met)
    void setNtermOptions_(bool decoys_lack_initial_met) const;

    /// The multi-file searchWithModificationAnalysis() overloads: searches @p fasta_db_given, or, with @p in_db set,
    /// the database read from *in_db (while the first spectrum file is read in the background), whose entries the
    /// search then takes over instead of copying them.
    MultiFileSearchResult searchWithModificationAnalysis_(
        const std::vector<std::string>& in_spectra_files,
        const std::vector<FASTAFile::FASTAEntry>& fasta_db_given,
        const std::string* in_db,
        const std::vector<std::string>& output_base_names,
        const std::string& aggregate_base_name,
        bool build_pooled_aggregate) const;

    /// prepareContext(fasta_db, electron_ions) that takes the entries of @p fasta_db over instead of copying them.
    /// With @p searched_spectra, the index holds only the peptides these spectra can reach (see FragmentIndex::build):
    /// the context then serves only one search of these spectra, without calibration.
    /// decoy_parity_report: logs the candidate counts of @p ctx's fragment index per label and subclass (no-op otherwise)
    void reportDecoyParity_(const SearchContext& ctx) const;
    SearchContext prepareContext_(std::vector<FASTAFile::FASTAEntry>&& fasta_db, bool electron_ions,
                                  const std::function<const PeakMap*(Size)>& searched_spectra = {}) const;

    /// Whether a single-use context may index only the peptides the searched spectra can reach: not with chimeric search,
    /// whose co-isolated precursors the index restriction does not know, and not with calibration:recalibrate linear,
    /// whose line in m/z may move a precursor further than any window, nor with another recalibration in Da: an offset
    /// of the precursor m/z moves the precursor mass by charge times as much, further than the window of the calibration
    /// pass. With calibration, the restriction covers the windows of the calibration pass and the shift of
    /// calibration:recalibrate offset in ppm (see buildFragmentIndex_()).
    bool restrictIndexToSpectra_() const
    {
      return !chimeric_enabled_
             && !(calibration_enabled_
                  && (calibration_recalibrate_ == "linear" || (calibration_recalibrate_ != "none" && precursor_mass_tolerance_unit_ == "Da")));
    }

    /// Sets @p params on the fragment index of @p ctx and builds it from ctx.db; with @p searched_spectra and calibration,
    /// restricted to the peptides in the precursor windows of the calibration pass (calibrationPassWindow_())
    void buildFragmentIndex_(SearchContext& ctx, const Param& params, const std::function<const PeakMap*(Size)>& searched_spectra) const;

    /// The window the calibration pass searches with, from the @p configured one (ppm or Da)
    static double calibrationPassWindow_(double configured, bool ppm);

    /// The measured mass error |offset| + 4 sigma: the range that holds practically all correct matches
    static double measuredError_(double offset, double sigma);

    /// The share of @p errors that their measured error covers (median and 1.4826 * MAD of @p errors): within median
    /// +/- 4 sigma (precursor), or |error| <= measuredError_() (@p fragment). 0 for no errors.
    static double measuredCoverage_(const std::vector<double>& errors, bool fragment);

    /// Whether co-isolated precursors are searched (chimeric:enabled, which database:chunk_size > 0 does not support).
    /// The file-based searches then also read the survey scans.
    bool chimericSearch_() const { return chimeric_enabled_ && database_chunk_size_ == 0; }

    /// The PSM of a precursor co-isolated with the selected one (chimeric:enabled), until its residual spectrum is built
    struct CoIsolatedPSM_
    {
      Size parent = 0;             ///< index of its spectrum in the searched spectra
      Precursor precursor;         ///< the co-isolated precursor: that of the spectrum with its m/z and charge
      std::vector<UInt32> removed; ///< the peaks of the spectrum that its residual spectrum leaves out (ascending)
    };

    /**
     * @brief Search the precursors co-isolated with the selected one in what the spectrum's other PSMs leave of it
     * (chimeric:enabled), after the andes chimeric cascade.
     *
     * Runs one round per co-isolated precursor rank: round k searches the k-th co-isolated precursor (meta values of
     * CoIsolationDetector::annotate()) of every spectrum with at least one hit, at its m/z and charge, against the
     * spectrum without the peaks claimed so far. The best hit of the spectrum claims its peaks first, and the best hit
     * of each co-isolated precursor (its winner) claims its peaks before the next round: every peak within the
     * fragment tolerance of one of its theoretical ions. Hits with the best hit's peptide are left out. A co-isolated
     * precursor is dropped when its winner repeats a PSM of the spectrum (the peptide and charge of a hit of the
     * spectrum or of an earlier winner). The residual spectra are scored in batches and not kept.
     *
     * @param[in] spectra The searched spectra
     * @param[in] annotated_hits The hits of each spectrum of @p spectra
     * @param[in] fi The fragment index of the search
     * @param[in] db The searched database
     * @param[in] generators Theoretical spectrum generators of the search
     * @param[in] fragment_tol Fragment mass tolerance
     * @param[in] fragment_tol_ppm Whether @p fragment_tol is in ppm (else Da)
     * @param[in] open_search_mode Whether the search is an open search
     * @param[out] psms The co-isolated PSMs, in spectrum order and, within a spectrum, in detection order
     * @param[out] hits The hits of each of @p psms (at most chimeric:top_hits and report:top_hits), the winner first
     * @param[out] pool_stats The candidate-pool statistics of each of @p psms
     */
    void searchCoIsolated_(const PeakMap& spectra,
                           const std::vector<std::vector<AnnotatedHit_>>& annotated_hits,
                           FragmentIndex& fi,
                           const std::vector<FASTAFile::FASTAEntry>& db,
                           const SpectrumGenerators_& generators,
                           double fragment_tol,
                           bool fragment_tol_ppm,
                           bool open_search_mode,
                           std::vector<CoIsolatedPSM_>& psms,
                           std::vector<std::vector<AnnotatedHit_>>& hits,
                           std::vector<CandidatePoolStats_>& pool_stats) const;

    /// The residual spectrum of a co-isolated PSM: @p spectrum without the peaks @p removed (ascending indices), with
    /// @p precursor as its precursor and without the meta values of CoIsolationDetector::annotate()
    static MSSpectrum residualSpectrum_(const MSSpectrum& spectrum, const std::vector<UInt32>& removed, const Precursor& precursor);

    /**
     * @brief Build a strided protein sample for chunked calibration.
     *
     * Sample size is tied to database_chunk_size_ so the calibration FI never
     * exceeds the user's declared memory budget. Crucial for immunopeptidomics
     * (non-specific digestion) where a fixed-size 5000-protein sample would
     * generate tens of GB of fragment index. Strided rather than first-N so
     * small chunk_size values don't starve the calibration pool (#9182).
     *
     * Note: very small chunk_size may still produce a calibration pool below
     * calibration_min_psms_; calibration then no-ops silently (follow-up
     * issue: pool PSMs across first-K chunks of the main search loop).
     */
    std::vector<FASTAFile::FASTAEntry> buildCalibrationSample_(
        const std::vector<FASTAFile::FASTAEntry>& full_db) const;

    /**
     * @brief Chunked database search implementation.
     *
     * Splits full_db into chunks of database_chunk_size_ proteins, builds a
     * FragmentIndex per chunk, scores all spectra against each chunk, and
     * accumulates hits before a single post-processing pass. full_db is the
     * already-resolved database (decoys generated/stripped per @p strategy);
     * @p strategy carries the effective decoy marker for PeptideIndexing and
     * FDR. Taken by non-const reference because PeptideIndexing::run() mutates it.
     *
     * @return EXECUTION_OK on success; INPUT_FILE_EMPTY / UNEXPECTED_RESULT /
     *         UNKNOWN_ERROR on PeptideIndexing failure.
     */
    ExitCodes searchChunked_(
        PeakMap& spectra,
        std::vector<FASTAFile::FASTAEntry>& full_db,
        const DecoyStrategy_& strategy,
        std::vector<ProteinIdentification>& protein_ids,
        PeptideIdentificationList& peptide_ids) const;

    struct ScanRoute_
    {
      std::vector<SignedSize> order;
      std::vector<uint8_t> final_visit;
      bool scheduled = false;
    };

    /**
     * @brief Score all spectra against one FragmentIndex.
     *
     * Shared by the non-chunked and chunked search paths. Appends per-scan
     * AnnotatedHit_ entries to annotated_hits and prunes each spectrum to
     * max(searchTopHits_(), 2) candidates to bound memory. Expects a pre-built
     * FragmentIndex whose parameters already reflect any calibrated tolerances
     * the caller wants to apply.
     *
     * @param[in] spectra Preprocessed MS2 spectra to score.
     * @param[in] fi Pre-built FragmentIndex to query for candidates.
     * @param[in] db Database the FragmentIndex was built from, used to reconstruct candidate sequences.
     * @param[in] generators Generators for the theoretical spectrum of each candidate, chosen per spectrum.
     * @param[in] effective_fragment_tol Fragment mass tolerance to score with (calibrated, if calibration ran).
     * @param[in] fragment_mass_tolerance_unit_ppm Whether @p effective_fragment_tol is in ppm rather than Da.
     * @param[in] open_search_mode Whether to record the precursor delta mass on each hit.
     * @param[in,out] annotated_hits Per-spectrum candidate hits, one entry per spectrum.
     * @param[in,out] pool_stats Per-spectrum summary of the full (unpruned) candidate
     *                pool, one entry per spectrum. Accumulated rather than overwritten,
     *                so chunked callers can pass the same vector for every chunk.
     * @param[in] progress_label Label shown by the progress logger for this scoring pass.
     * @param[in] query_spectra Optional spectra for candidate retrieval, aligned with @p spectra
     *                          (fragment:query_spectrum=raw); scoring always uses @p spectra.
     * @param[in] full_db Complete database for chunked searches. Fragment candidates are merged
     *                     across chunks and scored after the last chunk. Null for a single index.
     * @pre For protein partitions, pass contiguous slices of full_db in ascending order, starting at
     *      offset zero. Reuse the same pool_stats across calls. Only the last slice triggers scoring.
     * @param[in] route Mass partitions instead use the full database at offset zero and mark
     *                  the last visit of each scan individually. Each scan occurs at most once per call.
     * @param[in] offset Zero-based index of the first protein of @p db in @p full_db.
     */
    void scoreSpectraAgainstIndex_(
        const PeakMap& spectra,
        FragmentIndex& fi,
        const std::vector<FASTAFile::FASTAEntry>& db,
        const SpectrumGenerators_& generators,
        double effective_fragment_tol,
        bool fragment_mass_tolerance_unit_ppm,
        bool open_search_mode,
        std::vector<std::vector<AnnotatedHit_>>& annotated_hits,
        std::vector<CandidatePoolStats_>& pool_stats,
        const std::string& progress_label,
        const PeakMap* query_spectra = nullptr,
        const std::vector<FASTAFile::FASTAEntry>* full_db = nullptr,
        Size offset = 0, const ScanRoute_* route = nullptr) const;

    /**
     * @brief The order in which scoreSpectraAgainstIndex_() scores the spectra: the scan indices sorted by the neutral
     *        precursor mass of the first precursor (of @p query_spectra if given; an unknown charge counts as 1), ties
     *        by scan index; spectra without a finite mass at the end in scan order.
     */
    static std::vector<SignedSize> scoringOrder_(const PeakMap& spectra, const PeakMap* query_spectra);

    /**
     * @brief Filter and annotate search results.
     *
     * Trims per-spectrum candidate hits to the top N and converts them into
     * PeptideIdentification objects, adding requested PSM annotations and
     * populating protein-level search metadata.
     *
     * @param[in] exp Input MS experiment providing spectra/metadata for annotation.
     * @param[in,out] annotated_hits Per-spectrum candidate hits (trimmed to @p top_hits in-place).
     * @param[in] pool_stats Per-spectrum summary of the full candidate pool as collected
     *            by scoreSpectraAgainstIndex_(), used for the pool-derived PSM features
     *            (delta score, z-score, candidate count). Must match @p annotated_hits in size.
     * @param[out] protein_ids Output container for protein-level identification and search metadata.
     * @param[out] peptide_ids Output container for spectrum-level peptide identifications (PSMs).
     * @param[in] top_hits Number of top-scoring hits to retain per spectrum (searchTopHits_()).
     * @param[in] modifications_fixed Fixed modifications (by name) used during the search.
     * @param[in] modifications_variable Variable modifications (by name) used during the search.
     * @param[in] peptide_missed_cleavages Allowed missed cleavages in digestion.
     * @param[in] precursor_mass_tolerance Precursor mass tolerance value.
     * @param[in] fragment_mass_tolerance Fragment mass tolerance value.
     * @param[in] precursor_mass_tolerance_unit_ppm Precursor tolerance unit ("true"->ppm, "false"->Da).
     * @param[in] fragment_mass_tolerance_unit_ppm Fragment tolerance unit ("true"->ppm, "false"->Da).
     * @param[in] precursor_min_charge Minimum precursor charge considered.
     * @param[in] precursor_max_charge Maximum precursor charge considered.
     * @param[in] enzyme Digestion enzyme name.
     * @param[in] database_name Database file name used for the search (stored in protein_ids).
     * @param[in] evidence_spectra Peak lists retained before local/top-N filtering, aligned with @p exp;
     *                             required when annotate:local_fragment_evidence is enabled, otherwise unused.
     * @param[in] defer_peak_annotations Leave out the fragment annotations (annotate:PSM fragment_annotation): the caller
     *                                   adds them with annotateFragmentPeaks_() to the hits it keeps.
     * @param[in] evidence_parent For the spectra of @p exp after the first evidence_spectra->size() (the residual
     *                            spectra of a chimeric search), the index of the spectrum whose peak list in
     *                            @p evidence_spectra they use; else @p evidence_spectra must be as long as @p exp.
     * @param[in] fragment_recalibration The fragment model calibration:recalibrate subtracted from the peaks of @p exp
     *                                   (CalibrationResult_::appliedFragmentRecalibration()): the fragment annotations
     *                                   report the peaks' m/z as observed. nullptr: the peaks were not corrected, or by a
     *                                   'curve' model (the annotations report the m/z as searched).
     */
    void postProcessHits_(const PeakMap& exp,
      std::vector<std::vector<ProSEAlgorithm::AnnotatedHit_> >& annotated_hits,
      const std::vector<CandidatePoolStats_>& pool_stats,
      std::vector<ProteinIdentification>& protein_ids,
      PeptideIdentificationList& peptide_ids,
      Size top_hits,
      const StringList& modifications_fixed,
      const StringList& modifications_variable,
      Int peptide_missed_cleavages,
      double precursor_mass_tolerance,
      double fragment_mass_tolerance,
      const std::string& precursor_mass_tolerance_unit_ppm,
      const std::string& fragment_mass_tolerance_unit_ppm,
      const Int precursor_min_charge,
      const Int precursor_max_charge,
      const std::string& enzyme,
      const std::string& database_name,
      const PeakMap* evidence_spectra = nullptr,
      const std::vector<Size>* evidence_parent = nullptr,
      bool defer_peak_annotations = false,
      const MzRecalibration_* fragment_recalibration = nullptr) const;

    /**
     * @brief The fragment annotations that postProcessHits_() leaves out with defer_peak_annotations, for the hits of
     * @p peptide_ids (by their "scan_index" in @p exp), computed as postProcessHits_() computes them (with
     * @p fragment_recalibration, of the m/z as observed).
     */
    void annotateFragmentPeaks_(const PeakMap& exp, PeptideIdentificationList& peptide_ids,
                                double fragment_mass_tolerance, const std::string& fragment_mass_tolerance_unit_ppm,
                                const MzRecalibration_* fragment_recalibration = nullptr) const;

    /**
     * @brief Adds PeptDeep-prediction-derived rescoring features to the PSMs.
     *
     * No-op unless both @p peptdeep:ms2_model and @p peptdeep:rt_model are set. Warns
     * and does nothing when OpenMS was built without ONNX support, so an ini file that
     * requests the models still runs (without those features) on such a build.
     */
    void annotatePeptDeepFeatures_(const PeakMap& spectra,
                                   std::vector<ProteinIdentification>& protein_ids,
                                   PeptideIdentificationList& peptide_ids) const;

    bool peptdeep_enable_{false};
    std::string peptdeep_ms2_model_;
    std::string peptdeep_rt_model_;
    std::string peptdeep_instrument_{"QE"};
    double peptdeep_nce_{-1.0};
    std::string peptdeep_rt_model_type_{"b_spline"};
    int peptdeep_batch_size_{500};

    /// Calibration overwrites these with the calibrated magnitudes for the duration of
    /// search(); pure runtime-state mutation that does not affect the logical const-ness
    /// of search(), matching the `mutable` pattern used by last_calibration_result_.
    mutable double precursor_mass_tolerance_lower_{10.0};   ///< positive magnitude (default matches the param)
    mutable double precursor_mass_tolerance_upper_{10.0};   ///< positive magnitude (default matches the param)
    std::string precursor_mass_tolerance_unit_{"ppm"};

    Size precursor_min_charge_;
    Size precursor_max_charge_;

    double fragment_mass_tolerance_;

    std::string fragment_mass_tolerance_unit_;

    /// Resolved MS2 deisotoping request (param fragment:deisotope != "false").
    /// preprocessSpectra_ still gates on Deisotoper::isToleranceSupported() so the
    /// deisotoper is never called out of range (it would throw -> terminate in the
    /// OpenMP region). See OpenMS#9619.
    bool deisotope_requested_{true};
    bool scoring_multiple_charges_{false}; ///< Resolved scoring:fragment_charges: score charges above 1
    int scoring_max_charge_{2};            ///< Upper fragment charge bound (fragment:max_charge)
    bool mass_accuracy_score_{false};      ///< Resolved scoring:method: mass-accuracy weighted HyperScore
    double mass_error_sd_ppm_{7.0};        ///< Width of the mass-accuracy kernel in ppm (scoring:mass_error_sd)
    /// fragment:min_matched_ions: the matched fragment ions a scored candidate needs (all ions of the scoring, in the
    /// peaks left after peak selection, not only the matches of the fragment index; see fragmentIndexParameters_())
    UInt min_matched_ions_{5};

    /// Fragment charges that score a candidate of the given precursor charge; also used by the calibration pass.
    int scoringMaxCharge_(int precursor_charge) const
    {
      return scoring_multiple_charges_ ? std::max(1, std::min(precursor_charge - 1, scoring_max_charge_)) : 1;
    }
    Size peaks_keep_n_{0};     ///< NLargest cap on MS2 peaks before scoring; 0 = resolution-aware auto (peaks:keep_n)
    Int peaks_window_top_{20}; ///< WindowMower peaks-per-100Da before scoring (peaks:window_top)
    std::string peaks_window_type_ {"auto"}; ///< Resolution-aware treatment of the final peak window
    DeisotopingSettings_ deisotoping_;        ///< MS2 deisotoping rule (fragment:deisotope_*)
    bool query_raw_spectrum_{false}; ///< Retrieve candidates with the spectrum before deisotoping and local filtering (fragment:query_spectrum)

    StringList modifications_fixed_;

    StringList modifications_variable_;

    Size modifications_max_variable_mods_per_peptide_;

    std::string enzyme_;

    DecoyMode_ decoy_mode_{DecoyMode_::AUTO};
    std::string decoy_prefix_;
    bool decoy_keep_termini_ = false;   ///< decoy_method 'keep_termini'
    /// Are generated decoys made with 'keep_termini'? It needs a fully specific digestion with a cleaving enzyme (the
    /// candidates are unions of whole segments); otherwise 'reverse' is used.
    bool generatesWithKeepTermini_() const;
    bool decoy_parity_report_ = false;  ///< decoy_parity_report
    // The effective values of the current search: setNtermOptions_() (a const step) re-derives them from the parameters
    // at every database build and every search of a SearchContext, and switches both off when the reused decoys rarely
    // start with M (the Met-share check of buildDecoyAugmentedDB_()); nterm_options_disabled_ records that for the
    // output's search parameters.
    mutable bool terminal_features_ = false;    ///< rescoring:terminal_features (effective)
    mutable bool stratum_q_values_ = false;     ///< rescoring:stratum_q_values (effective)
    mutable bool nterm_options_disabled_ = false; ///< both switched off by setNtermOptions_()
    mutable bool decoys_lack_initial_met_ = false; ///< Met-share check of the last buildDecoyAugmentedDB_() (see SearchContext)

    bool rescore_{true}; ///< rescore: Percolator rescoring of every run before its PSM-level FDR
    PercolatorTraining percolator_training_; ///< rescoring:...: options of Percolator's training
    Param percolator_extra_; ///< rescore_method 'reset': Percolator's RESET parameters (empty: Percolator)
    mutable std::string searched_file_; ///< spectra file of a running search(file, database, ...), named in its warnings; else empty
    mutable std::string reset_run_name_; ///< spectra file of the run being rescored (names its RESET stem table)
    bool pooled_psm_fdr_ = false; ///< FDR:PSM_scope pooled keeps the all-input Percolator q-values
    std::string reuse_mode_{"per_file"}; ///< rescore_reuse:mode
    Size reuse_max_train_{250000};       ///< rescore_reuse:max_train
    Size reuse_static_files_{1};         ///< rescore_reuse:static_files
    double reuse_max_shift_{0.5};        ///< rescore_reuse:max_shift
    Size max_train_psms_{500000}; ///< percolator:max_train_psms (0: no cap)
    double fdr_psm_{0.0};
    bool fdr_psm_by_scored_charges_{true}; ///< FDR:PSM_groups: separate competitions per number of scored fragment charges
    double fdr_protein_{0.0};
    double fdr_protein_inference_psm_{0.1}; ///< FDR:protein_inference_PSM: q-value cutoff of the PSMs of the protein inference

    StringList annotate_psm_;

    bool self_trained_ion_priors_{false};       ///< annotate:self_trained_ion_priors
    FragmentIonLikelihoodModel::ContextSet ion_prior_model_{FragmentIonLikelihoodModel::ContextSet::RICH}; ///< annotate:ion_prior_model
    bool ion_prior_scored_peaks_{false};        ///< annotate:ion_prior_peaks == scored
    int ion_prior_max_fragment_charge_{2};      ///< annotate:ion_prior_max_fragment_charge (capped at precursor charge - 1)
    double ion_prior_train_fdr_{0.01};          ///< annotate:ion_prior_train_fdr: TDC q-value threshold of the training PSMs
    Size ion_prior_min_psms_{100};              ///< annotate:ion_prior_min_psms: training PSMs required per fold
    bool ion_prior_feature_llr_{true};          ///< annotate:ion_prior_features holds ion_prior_llr
    bool ion_prior_feature_explained_{true};    ///< annotate:ion_prior_features holds ion_prior_explained
    bool ion_prior_feature_topk_{false};        ///< annotate:ion_prior_features holds ion_prior_topk_observed

    Size peptide_min_size_;
    Size peptide_max_size_;
    Size peptide_missed_cleavages_;
    EnzymaticDigestion::Specificity peptide_enzyme_specificity_{EnzymaticDigestion::SPEC_FULL};


    Size report_top_hits_;
    /// rescoring:top_hits: the hits per spectrum that the Percolator rescoring gets (0 = report_top_hits_)
    Size rescore_top_hits_{0};
    /// The hits per spectrum that Percolator rescores: rescoring:top_hits, or report:top_hits if that is 0.
    Size rescoreTopHits_() const
    {
      return rescore_top_hits_ > 0 ? rescore_top_hits_ : report_top_hits_;
    }
    /// The hits per spectrum that the search keeps (before the rescoring): without 'rescore' (or with decoys 'ignore',
    /// which leaves Percolator no decoys) report:top_hits; with it the hits Percolator rescores, and with a copy for a
    /// .pin (setKeepPreFdrPsms()) also the reported ones.
    Size searchTopHits_() const
    {
      if (!rescore_ || decoy_mode_ == DecoyMode_::IGNORE) return report_top_hits_;
      return keep_pre_fdr_psms_ ? std::max(report_top_hits_, rescoreTopHits_()) : rescoreTopHits_();
    }
    /// report:isotope_error_convention: the PSMs report isotope_error as observed minus theoretical (true) or with the
    /// sign of the search offset, theoretical minus observed (false)
    bool isotope_error_observed_minus_theoretical_{true};

    bool add_a_ions_{false};
    bool add_b_ions_{true};
    bool add_c_ions_{false};
    bool add_x_ions_{false};
    bool add_y_ions_{true};
    bool add_z_ions_{false};
    bool add_zp1_ions_{false};
    bool ions_by_activation_{true}; ///< add c and z+1 ions for electron-activated spectra
    bool protein_mapping_from_index_{true}; ///< peptide:protein_mapping = index

    Size database_chunk_size_{0};  ///< 0 = disabled; >0 = chunk DB into groups of this many proteins

    bool calibration_enabled_{false};
    double calibration_subset_ratio_{0.1};
    bool chimeric_enabled_{false};       ///< chimeric:enabled: also search the precursors co-isolated with the selected one
    Size calibration_min_psms_{50};
    double calibration_sigma_factor_{4.0};       ///< calibration:sigma_factor (fragment)
    double calibration_precursor_sigma_factor_{0.0}; ///< calibration:precursor_sigma_factor (0: the precursor window is kept)
    double calibration_min_precursor_tol_{0.0};  ///< calibration:min_precursor_tolerance (0: by unit)
    double calibration_min_fragment_tol_{0.0};   ///< calibration:min_fragment_tolerance (0: by unit)
    std::string calibration_recalibrate_{"none"}; ///< calibration:recalibrate: none | offset | linear | curve
    Size calibration_recalibrate_rt_chunks_{1};   ///< calibration:recalibrate_rt_chunks

    /// Meta value of the precursor of a searched spectrum: its m/z as observed, kept by applyRecalibration_() when
    /// calibration:recalibrate corrects the precursor m/z in place; postProcessHits_() reports it as the PSM's m/z
    static constexpr const char* OBSERVED_PRECURSOR_MZ = "observed_precursor_mz";
    /// Meta value of a searched spectrum: the m/z of its co-isolated precursors (CoIsolationDetector::META_MZ) as
    /// observed, kept by applyRecalibration_() when it corrects them; searchCoIsolated_() reports them as OBSERVED_PRECURSOR_MZ
    static constexpr const char* OBSERVED_COISOLATED_MZ = "observed_coisolated_mz";

    /**
     * @brief An m/z error model of a run (calibration:recalibrate), fitted to the calibration PSMs and subtracted
     * from the spectra before the main search.
     *
     * Per retention-time chunk a linear function of m/z of the signed error (observed minus theoretical; the median
     * alone, slope 0, with mode 'offset'), linearly interpolated between the chunks' centres and constant beyond
     * them. The errors are in ppm or in the unit of the tolerance (Da); correct() removes the modelled error from an m/z.
     * With mode 'curve' the fragment model is one cubic polynomial in sqrt(m/z) for the run (a single chunk), constant
     * beyond the m/z range it was fitted on.
     */
    struct OPENMS_DLLAPI MzRecalibration_ // exported: the class test calls its functions (MSVC links nothing of a nested struct without it)
    {
      /// one RT chunk: its centre (the median RT of its points), the model and the number of points it was fitted to;
      /// decoys: the decoys among its points (fit() with decoys); from_neighbours: its points are mostly false matches and
      /// its model is that of its neighbours (the median of all points when every chunk is such a chunk)
      struct Chunk
      {
        double rt;
        double intercept;
        double slope;
        Size points;
        double c2{0.0}, c3{0.0};     ///< 'curve': the quadratic and cubic coefficients (intercept and slope are the first two)
        double s_lo{0.0}, s_hi{0.0}; ///< 'curve' (s_hi > 0): the range of sqrt(m/z) fitted; the curve is constant beyond it
        Size decoys{0};
        bool from_neighbours{false};
        double error(double mz) const
        {
          if (s_hi <= 0.0) return intercept + slope * mz;
          const double t = 2.0 * (std::clamp(std::sqrt(mz), s_lo, s_hi) - s_lo) / (s_hi - s_lo) - 1.0;
          return intercept + t * (slope + t * (c2 + t * c3));
        }
      };
      std::vector<Chunk> chunks; ///< in RT order; empty: no correction
      bool ppm{true};            ///< the error unit: ppm (correction mz - e * mz * 1e-6) or Da (mz - e)
      bool active() const { return !chunks.empty(); }
      bool curve() const { return !chunks.empty() && chunks.front().s_hi > 0.0; } ///< mode 'curve': a cubic in sqrt(m/z)
      double error(double mz, double rt) const;   ///< the modelled error at (mz, rt)
      /// 'curve': how far @p b moved from @p a (one chunk each) where the fragments are, the 95th percentile of the
      /// differences of their errors at the m/z @p mzs (ends of a fitted range with few fragments, where the curves are
      /// held constant, hardly matter); infinity if one is not a curve or @p mzs is empty
      static double curveDistance(const MzRecalibration_& a, const MzRecalibration_& b, const std::vector<double>& mzs);
      double correct(double mz, double rt) const; ///< @p mz without the modelled error
      double uncorrect(double corrected, double rt) const; ///< the inverse of correct(): the m/z it maps to @p corrected
      /**
       * The model at one retention time, for the peaks of a spectrum: the chunk lookup of error(mz, rt) once per
       * spectrum, the same arithmetic per peak (the values of error() and correct(), bit for bit).
       */
      struct OPENMS_DLLAPI AtRT // (exported like its parent: MSVC links nothing of a nested struct without it)
      {
        const Chunk* lo{nullptr}; ///< null: no correction (error 0)
        const Chunk* hi{nullptr}; ///< null: the model of lo alone; else interpolated between lo and hi with weight w
        double w{0.0};
        bool ppm{true};
        double error(double mz) const
        {
          if (lo == nullptr) return 0.0;
          const double e_lo = lo->error(mz);
          if (hi == nullptr) return e_lo;
          return (1.0 - w) * e_lo + w * hi->error(mz);
        }
        double correct(double mz) const
        {
          const double e = error(mz);
          return ppm ? mz - e * 1e-6 * mz : mz - e;
        }
      };
      AtRT at(double rt) const; ///< the model at @p rt (the chunks must not change while the result is used)
      /// "ppm; rt <s>: <intercept> + <slope> mz (<points>); ..." (empty: inactive; 'curve': the four coefficients); a chunk
      /// whose model is that of its neighbours: "(<points>, <decoys> decoys: mostly false matches)"
      std::string toString() const;
      /**
       * Fit the model: the points (error, m/z, RT) are split in RT order into @p n_chunks groups of equal size (fewer
       * when a group would hold less than @p min_points points), each fitted to its points within three robust
       * standard deviations of its median: the median (@p linear false) or the least-squares line in m/z (@p linear;
       * the median when the line cannot be fitted). Deterministic (no RANSAC).
       *
       * With @p decoys (one flag per point: the PSM is a decoy hit) a chunk where more than half of the points are
       * estimated to be false matches (twice its decoys, as many false targets as decoys) is not fitted to its own
       * points, whose median would be that of the false matches (OpenMS/OpenMS#10885): it takes the model of its
       * neighbours (interpolated between the nearest such chunks before and after it at its RT, that of the nearest at
       * the ends; the median of all points, no slope, when every chunk is such a chunk) and is marked from_neighbours.
       *
       * With @p curve and @p ppm the points are all peaks near the fragments, most of them random matches, and a chunk
       * is the cubic in sqrt(m/z) through the modes of the errors of 20 m/z bins, refitted to the points near it (no
       * chunk when it cannot be fitted: the model is then inactive); with @p curve and Da, the line.
       */
      static MzRecalibration_ fit(const std::vector<double>& errors, const std::vector<double>& mzs,
                                  const std::vector<double>& rts, Size n_chunks, Size min_points, bool linear, bool ppm,
                                  const std::vector<char>* decoys = nullptr, bool curve = false);
    };

    /**
     * @brief Result of a calibration pass.
     *
     * Holds the estimated precursor and fragment tolerances computed from
     * confident PSMs during the calibration pass. When @c success is false,
     * the tolerance values are undefined and should not be used.
     * With calibration:recalibrate the shifts and sigmas are those of the residual errors after the models
     * (*_recalibration) are subtracted, i.e. the errors the main search sees; *_raw_* hold the errors as measured.
     */
    struct CalibrationResult_
    {
      double precursor_shift{0};     ///< median of the signed precursor errors of the calibration PSMs (the mass offset)
      double precursor_sigma{0};     ///< their robust standard deviation, 1.4826 * MAD
      double precursor_raw_shift{0}; ///< offset and spread of the precursor errors as measured (= precursor_shift / precursor_sigma without recalibration)
      double precursor_raw_sigma{0};
      double fragment_raw_shift{0};  ///< the same of the fragment errors
      double fragment_raw_sigma{0};
      MzRecalibration_ precursor_recalibration; ///< the models subtracted from the spectra (calibration:recalibrate; inactive otherwise)
      MzRecalibration_ fragment_recalibration;
      bool recalibrated() const { return precursor_recalibration.active() || fragment_recalibration.active(); }
      /// the fragment model whose error the fragment annotations add back to report the peaks' m/z as observed (nullptr:
      /// they report the m/z as searched). Not a 'curve' model: it corrected a charge-reduced peak at the m/z it was
      /// measured at, which uncorrect() of the searched m/z does not know
      const MzRecalibration_* appliedFragmentRecalibration() const
      {
        return success && fragment_recalibration.active() && !fragment_recalibration.curve() ? &fragment_recalibration : nullptr;
      }
      double precursor_spread{0};    ///< the larger side of the window before the caps, max(cal_lower, cal_upper) (diagnostic)
      double cal_lower{0};           ///< calibrated lower magnitude (valid iff !extreme_bias && success)
      double cal_upper{0};           ///< calibrated upper magnitude (valid iff !extreme_bias && success)
      double fragment_tolerance{0};  ///< estimated fragment tolerance (same unit as configured)
      double fragment_shift{0};      ///< median of the signed errors of the matched fragment peaks (covered by the window, not corrected)
      double fragment_sigma{0};      ///< their robust standard deviation, 1.4826 * MAD
      double precursor_coverage{0};  ///< share of the calibration PSMs inside the precursor window median +/- k sigma
      double fragment_coverage{0};   ///< share of the matched fragment peaks inside the fragment tolerance
      Size psms{0};                  ///< calibration PSMs the windows were estimated from
      /// share of the calibration PSMs whose precursor error (as measured, before a recalibration) lies within offset +/- 4 sigma
      double precursor_measured_coverage{0};
      /// share of the matched fragment peaks whose error (as measured) lies within |offset| + 4 sigma
      double fragment_measured_coverage{0};
      /// whether the measured precursor error describes the run: it covers at least 98 % of the calibration PSMs
      bool precursor_measurement_trusted{false};
      /// whether the measured fragment error describes the run: from calibration:min_psms peaks or more, covering at least 95 % of them
      bool fragment_measurement_trusted{false};
      Size fragment_peaks{0};        ///< matched fragment peaks the fragment window was estimated from
      bool extreme_bias{false};      ///< zero spread of the precursor errors: the precursor window is kept (test observability)
      bool success{false};           ///< true if enough PSMs were found for reliable estimation
    };

    /// Most recent calibration result (valid after any search that invoked runCalibrationPass_).
    /// Stored for test observability and diagnostics. Marked `mutable` because it is pure
    /// diagnostic/telemetry state that doesn't affect the logical const-ness of search().
    mutable CalibrationResult_ last_calibration_result_;

    /// Per-run statistics of the most recent search(spectra, ctx, ...) call.
    /// Bridges the const search() (which returns ExitCodes, not a SearchResult)
    /// to its callers, which copy this into SearchResult::stats. Reset at the
    /// start of each search() call. `mutable` for the same reason as above:
    /// pure diagnostic state, orthogonal to logical const-ness.
    mutable RunStatistics last_run_stats_;

    /// Percolator rescoring outcome of the most recent search(spectra, ctx, ...) call, bridged to
    /// SearchResult::percolator as last_run_stats_ is to SearchResult::stats.
    mutable PercolatorRescoring last_percolator_;
    bool keep_pre_fdr_psms_ = false; ///< see setKeepPreFdrPsms()
    FileResultConsumer file_result_consumer_; ///< see setFileResultConsumer()
    std::string parameter_name_prefix_; ///< see setParameterNamePrefix()
    /// Helper: @p name as the user sets the parameter (setParameterNamePrefix()), for messages
    std::string paramName_(const std::string& name) const { return parameter_name_prefix_ + name; }
    /// Set by the multi-file searches with 'rescore' while their files are searched: the PSMs of each file before the
    /// rescoring are kept (SearchResult::pre_fdr_peptide_ids) for rescoreFilesTogether_()
    mutable bool pool_rescoring_ = false;
    /// Whether a search keeps the PSMs of each file before the rescoring (SearchResult::pre_fdr_peptide_ids)
    bool keepPreRescoringPsms_() const { return keep_pre_fdr_psms_ || pool_rescoring_; }
    /// With pool_rescoring_: the input files of the multi-file search (for the share of the transfer model's training
    /// PSMs that a file rescored on its own keeps, transferQuota_())
    mutable Size pool_files_ = 0;
    /// The PSMs of a file rescored on its own that the model for the files too small for one of their own may train on
    /// (rescoreFilesTogether_()): percolator:max_train_psms / pool_files_ (no limit with max_train_psms 0)
    Size transferQuota_() const;
    /**
      @brief The spectra (positions in @p ids) of a seeded random sample of whole spectra with at most @p max_psms PSMs,
      counting at most @p hits_per_spectrum hits of a spectrum; in ascending order. A spectrum's place in the draw depends
      only on the spectrum (its reference, retention time and precursor m/z), so the sample of a list is also the sample of
      any of its sublists that contain it (the copy of a file reduced to it after the rescoring, see applyPsmFDR_()), and
      it is the same on every platform. Spectra without hits are left out.
    */
    static std::vector<Size> transferSample_(const PeptideIdentificationList& ids, Size max_psms, Size hits_per_spectrum);
    /// The PSMs of the most recent search(spectra, ctx, ...) before FDR:PSM (only with keep_pre_fdr_psms_), bridged to
    /// the caller like last_run_stats_.
    mutable PeptideIdentificationList pre_fdr_peptide_ids_;
    /// The hits that the most recent rescoring dropped (all but the best per spectrum), destroyed by a helper thread
    /// meanwhile (see applyPsmFDR_()); the holder joins it when it goes (at the next rescoring of this object, or with
    /// the last copy of this object that shares it).
    mutable std::shared_ptr<void> released_hits_;
    /// Called by search() where it no longer needs the fragment index (the multi-file search starts the next file then)
    mutable std::function<void()> front_done_;

    /// rescore_reuse: how the PSMs of a run are scored instead of training Percolator on them (defined in the .cpp file)
    struct ReuseScoring_;
    /// rescore_reuse: the two cross-fitted models (defined in the .cpp file)
    struct ReuseModel_;
    /// rescore_reuse: a run that trains models: its index in the search (the random halves depend on it) and its PSMs
    struct ReuseRun_
    {
      Size file_index;
      const std::vector<ProteinIdentification>* protein_ids;
      PeptideIdentificationList* peptide_ids;
    };

    /// rescoreWithPercolator(); with @p dropped, the hits it drops are moved there (as memory allows) instead of
    /// destroyed; @p training: the options of Percolator's training (parameters 'rescoring:...' and 'rescore_solver');
    /// @p extra: further Percolator parameters (rescore_method 'reset': the RESET parameters). With @p reuse, the PSMs
    /// are scored as it says instead of by a model trained on them.
    static PercolatorRescoring rescoreWithPercolator_(std::vector<ProteinIdentification>& protein_ids,
                                                      PeptideIdentificationList& peptide_ids,
                                                      int threads,
                                                      std::vector<std::vector<PeptideHit>>* dropped,
                                                      const PercolatorTraining& training,
                                                      const Param& extra,
                                                      const ReuseScoring_* reuse = nullptr);

    /// rescore_reuse: trains the two cross-fitted models on PSMs of @p runs (see the parameter); throws if Percolator cannot
    /// train them
    std::shared_ptr<const ReuseModel_> trainReuseModel_(const std::vector<ReuseRun_>& runs, int threads) const;

    /// rescore_reuse: rescores the PSMs of a run (file @p file_index of the search) with @p model, as rescoreWithPercolator_();
    /// with @p check_shift, a run whose PSMs (targets and decoys, labels unused) differ from the training PSMs by more than reuse_max_shift_ is rescored by
    /// Percolator trained on it instead
    PercolatorRescoring rescoreWithReuseModel_(std::vector<ProteinIdentification>& protein_ids,
                                               PeptideIdentificationList& peptide_ids,
                                               Size file_index,
                                               const ReuseModel_& model,
                                               bool check_shift,
                                               int threads,
                                               std::vector<std::vector<PeptideHit>>* dropped) const;

    /// FDR:PSM on the PSMs of a run after its rescoring (see applyPsmFDR_()); the proteins of the run stay as the search
    /// produced them. A rescored run records
    /// rescoring:top_hits (if not 0) as 'Percolator:top_hits', a run that was not rescored keeps report:top_hits hits per
    /// spectrum. @p inference_only_psms (if not null) receives the PSMs between FDR:PSM and FDR:protein_inference_PSM.
    void applyRescoredPsmFDR_(std::vector<ProteinIdentification>& protein_ids,
                              PeptideIdentificationList& peptide_ids,
                              bool has_decoys,
                              RunStatistics& stats,
                              bool rescored,
                              PeptideIdentificationList* inference_only_psms) const;

    /// rescore_reuse joint/static: trains the models on the files of @p deferred (indices into @p mfres.per_file, searched
    /// with reuse_defer_), then rescores them and applies FDR:PSM
    void finishDeferredRescoring_(MultiFileSearchResult& mfres, const std::vector<Size>& deferred) const;

    /// rescore_reuse: the models of a multi-file search ('static': trained on its first files; null otherwise)
    mutable std::shared_ptr<const ReuseModel_> reuse_model_;
    /// rescore_reuse: the current search defers its rescoring and FDR:PSM to finishDeferredRescoring_()
    mutable bool reuse_defer_ = false;
    /// rescore_reuse: the index of the file of the current search in a multi-file search (0 otherwise)
    mutable Size reuse_file_index_ = 0;
    /// The PSMs of the most recent search(spectra, ctx, ...) that pass FDR:protein_inference_PSM but not FDR:PSM (only
    /// with FDR:protein, see SearchResult::inference_only_peptide_ids), bridged to the caller like last_run_stats_.
    mutable PeptideIdentificationList inference_only_peptide_ids_;

    /// Scalar tolerance passed to OpenSearchModificationAnalysis on the most recent
    /// search() call. Stored for test observability: because the calibration writeback
    /// restores the tolerance members on exit (to avoid per-file state leaks in the
    /// multi-file wrapper), tests that want to verify "the mod analyzer received the
    /// calibrated value, not the user-configured one" can't just read the members
    /// post-search — they need to see what was actually passed to the analyzer.
    /// Default -1.0 (sentinel: no search has run yet).
    mutable double last_mod_match_tolerance_used_{-1.0};

    /// Scalar tolerance passed to OpenSearchModificationAnalysis under asymmetric bounds.
    /// Uses the tighter of the two positive magnitudes — semantically correct for
    /// UniMod Δmass matching precision. OpenSearchModificationAnalysis internally clamps
    /// this at MAX_MOD_MAPPING_TOL_ = 0.02 Da; see spec §7 for rationale.
    ///
    /// Zero on one side is a legal one-sided window (e.g., [0, 500] Da = "search only
    /// positive mass shifts"). In that case std::min() would collapse to 0, passing
    /// a useless zero tolerance into the mod analyzer — masked in ppm mode by the
    /// internal clamp, but genuinely broken in Da mode. Fall back to the non-zero
    /// side so the mod-matching precision reflects the configured tolerance.
    double computeModMatchTolerance_() const
    {
      if (precursor_mass_tolerance_lower_ <= 0.0) return precursor_mass_tolerance_upper_;
      if (precursor_mass_tolerance_upper_ <= 0.0) return precursor_mass_tolerance_lower_;
      return std::min(precursor_mass_tolerance_lower_, precursor_mass_tolerance_upper_);
    }

    /**
     * @brief Run a fast calibration pass on a subset of spectra to estimate mass accuracy.
     *
     * Scores a TIC-ranked subset of spectra against the fragment index,
     * collects precursor and fragment mass errors from high-confidence PSMs,
     * and returns calibrated tolerances using median + 3*MAD estimation.
     *
     * @param[in] spectra  Preprocessed MS/MS spectra (subset is selected internally by TIC).
     * @param[in,out] fragment_index  Pre-built fragment index for candidate lookup.
     * @param[in] db  Protein database (for sequence reconstruction of candidates).
     * @param[in] query_spectra Optional spectra for candidate retrieval, aligned with @p spectra.
     * @param[in] decoy_string The decoy marker of the accessions of @p db (empty: no decoys); the decoy hits among the
     *            calibration PSMs mark the RT chunks of the precursor model where most of them are false matches
     *            (MzRecalibration_::fit()).
     * @param[in] decoy_is_prefix Whether @p decoy_string is a prefix (else a suffix) of the accessions.
     * @param[in] charges calibration:recalibrate curve: the charges of the searched peaks (preprocessSpectra_()), with
     *            which the passes after the first score corrected copies of the spectra of the subset (one per thread;
     *            the spectra stay as measured); without them, one pass.
     * @return CalibrationResult_ with estimated tolerances, or success=false if insufficient PSMs.
     */
    CalibrationResult_ runCalibrationPass_(PeakMap& spectra,
                                           FragmentIndex& fragment_index,
                                           const std::vector<FASTAFile::FASTAEntry>& db,
                                           const PeakMap* query_spectra = nullptr,
                                           const std::string& decoy_string = std::string(),
                                           bool decoy_is_prefix = true,
                                           const PeakCharges_* charges = nullptr) const;

    /**
     * @brief calibration:recalibrate: subtract the error models of @p cal from the MS2 spectra, in place.
     *
     * The precursor m/z and the peaks of @p spectra and of the candidate-retrieval and fragment-evidence copies
     * (where given) are corrected; the observed precursor m/z is kept as meta value OBSERVED_PRECURSOR_MZ of the
     * precursor of @p spectra, which postProcessHits_() reports as the PSM's m/z. The m/z of the co-isolated
     * precursors (CoIsolationDetector::META_MZ) are corrected by the precursor model too, the observed ones kept as
     * OBSERVED_COISOLATED_MZ. The fragment annotations undo the fragment model (MzRecalibration_::uncorrect()).
     * Nothing happens without a successful calibration or without active models.
     *
     * 'curve' with @p query_spectra (the peaks as measured): the curve holds at the measured m/z, not at that of a
     * charge-reduced peak. With the @p charges of the peaks (preprocessSpectra_()), each peak of @p spectra and of the
     * copies is corrected at the m/z it was measured at, in place, and @p ion_evidence is taken again from the corrected
     * peaks; @p charges is then cleared. Without them, @p spectra and the copies, @p ion_evidence included, are made
     * again from the corrected peaks as measured (preprocessSpectra_()).
     */
    void applyRecalibration_(const CalibrationResult_& cal, PeakMap& spectra, PeakMap* query_spectra,
                             PeakMap* evidence_spectra, FragmentIonLikelihoodModel::PeakLists* ion_evidence = nullptr,
                             PeakCharges_* charges = nullptr) const;

    /// Record a successful calibration @p cal in the search parameters of @p protein_ids[0] ('calibration:*'): the measured
    /// errors (offset, sigma, |offset| + 4 sigma), and with calibration:recalibrate the mode, the models and the residual errors
    void recordRecalibration_(const CalibrationResult_& cal, std::vector<ProteinIdentification>& protein_ids) const;

    /**
     * @brief The protein occurrences of the sequences of a search's hits (peptide:protein_mapping = index).
     *
     * buildProteinMapping_() collects them while the fragment index exists, applyProteinMapping_() writes what
     * PeptideIndexing::run() writes. PeptideIndexing (without mismatches and I/L equivalence; missed cleavages
     * ignored; the initial methionine and the residue after it may be cleaved off) maps an unmodified hit
     * sequence S to every (protein, position) at which S occurs, where up to aaa_max ambiguous residues (B, J, Z, X)
     * of the protein may stand for residues of S, and isValidProduct() accepts the span. These are:
     *  1. the spans of the digest of the index with the residues S (FragmentIndex::getProteinOccurrences(), which
     *     includes the occurrences removed by peptide:deduplicate): they lie at enzymatic cleavage sites, have the
     *     missed cleavages, length and mass of S and no ambiguous residue;
     *  2. spans at position 1 or 2 of a protein that starts with M, which isValidProduct() takes as N-terminal;
     *  3. spans over 1 to aaa_max ambiguous residues, each one standing for a residue that AhoCorasickAmbiguous
     *     matches it with.
     * The spans of 2. and 3. are checked with isValidProduct(). Configurations, databases and hits for which this
     * does not reproduce PeptideIndexing exactly leave a reason (fallback_reason); then PeptideIndexing runs.
     */
    struct ProteinMapping_
    {
      /// Number of hash tables that sequences are spread over (by their hash), so that they are filled in parallel
      static constexpr Size SHARDS = 64;
      /// The unmodified hit sequences (views into the database), one entry each
      std::vector<std::string_view> sequences;
      /// Per entry: its occurrences {protein index, position}, ascending (PeptideIndexing's evidence order)
      std::vector<std::vector<std::pair<UInt32, UInt32>>> occurrences;
      /// Sequence -> entry, in SHARDS hash tables
      std::vector<std::unordered_map<std::string_view, Size>> entries;
      /// Why PeptideIndexing has to run instead; empty if the mapping applies
      std::string fallback_reason;

      /// The entry of @p sequence, or sequences.size() if there is none
      Size find(std::string_view sequence) const
      {
        if (entries.empty()) return sequences.size();
        const auto& table = entries[std::hash<std::string_view>{}(sequence) % SHARDS];
        const auto entry = table.find(sequence);
        return entry == table.end() ? sequences.size() : entry->second;
      }
    };

    /**
     * @brief Collects the protein occurrences of the sequences of the index peptides @p candidates.
     *
     * @param[in] index The searched fragment index (built from @p db); must still hold its peptides
     * @param[in] db The searched database
     * @param[in] candidates Indices into FragmentIndex::getPeptides(): the candidates of the hits (in any order,
     *            repeats allowed)
     * @param[in] indexer_parameters The parameters PeptideIndexing would run with
     */
    static ProteinMapping_ buildProteinMapping_(const FragmentIndex& index,
                                                const std::vector<FASTAFile::FASTAEntry>& db,
                                                std::vector<UInt32> candidates,
                                                const Param& indexer_parameters);

    /**
     * @brief Writes what PeptideIndexing::run(@p db, @p protein_ids, @p peptide_ids) with @p indexer_parameters
     * writes: the evidences, target_decoy and protein_references of every hit, the protein hits and the
     * PeptideIndexer:* search parameters.
     *
     * @return false, with @p fallback_reason set and nothing changed, if @p mapping cannot reproduce PeptideIndexing
     *         for these identifications (e.g. a hit whose sequence it does not hold); then PeptideIndexing has to run.
     */
    static bool applyProteinMapping_(const ProteinMapping_& mapping,
                                     const std::vector<FASTAFile::FASTAEntry>& db,
                                     const Param& indexer_parameters,
                                     std::vector<ProteinIdentification>& protein_ids,
                                     PeptideIdentificationList& peptide_ids,
                                     std::string& fallback_reason);

    /// Helper: does @p accession carry the decoy @p marker at the given position?
    /// Empty marker → false. Pure std::string (no String dependency).
    static bool accessionHasDecoyMarker_(const std::string& accession,
                                         const std::string& marker, bool is_prefix);

    /// Helper of removeUnreportedProteins() with PSMs besides the reported ones: keeps the protein hits of each run of
    /// @p protein_ids that a PSM of the run (by identifier) in @p peptide_ids or @p also_referencing references, as
    /// IDFilter::removeUnreferencedProteins() does for one list (the protein groups are not updated)
    static void removeProteinsReferencedByNeither_(std::vector<ProteinIdentification>& protein_ids,
                                                   const PeptideIdentificationList& peptide_ids,
                                                   const PeptideIdentificationList& also_referencing);

    /// ProSE's own PSM score (HyperScore, in log space): the main score of its PSMs, and after Percolator rescoring or
    /// FDR:PSM a meta value of this name (or with the suffix "_score", as FalseDiscoveryRate keeps it)
    static constexpr const char* SEARCH_ENGINE_SCORE = "ln(hyperscore)";

    /// Helper: makes SEARCH_ENGINE_SCORE the main score of every PSM of @p ids (IDScoreSwitcherAlgorithm; the former
    /// main score stays a meta value), if every PSM with hits has it (as main score or as meta value). Returns whether it
    /// did; otherwise @p ids is unchanged. For a set of PSMs of which Percolator rescored only some (see
    /// mergeFileResults()).
    static bool useSearchEngineScore_(PeptideIdentificationList& ids);

    /// Helper: the entries of @p db whose accession carries the decoy @p marker (accessionHasDecoyMarker_())
    static Size countDecoyEntries_(const std::vector<FASTAFile::FASTAEntry>& db, const std::string& marker, bool is_prefix);

    /// Helper: pool the runs of the files of @p per_file that were searched (exit code EXECUTION_OK) with
    /// IDMergerAlgorithm into one run (@p protein_ids, one entry) that lists @p in_spectra_files as primary MS run
    /// paths, and their PSMs (@p peptide_ids). Copies the identifications, or with @p move_psms moves the PSMs out of
    /// @p per_file (leaving them empty) and copies the runs, which stay with the files. 'id_merge_index' of a PSM is
    /// the input position of its file (its index in @p per_file and @p in_spectra_files, per occurrence: the same file
    /// given twice has two), also when other files failed. Shared by the multi-file search's pooled aggregate and
    /// mergeFileResults().
    ///
    /// IDMergerAlgorithm merges only runs with the same mass tolerances, and the calibration may have narrowed them
    /// differently for each file. If the tolerances of the pooled files differ, the copies of their runs that are
    /// pooled get @p configured_precursor_tolerance and @p configured_fragment_tolerance (the widest of the files for
    /// one that is negative), and the pooled run lists the tolerances of each input as INPUT_PRECURSOR_TOLERANCES and
    /// INPUT_FRAGMENT_TOLERANCES. The runs of the files keep theirs. If they do not differ, nothing is changed.
    static void poolSearchedFiles_(std::vector<SearchResult>& per_file, bool move_psms, const StringList& in_spectra_files,
                                   std::vector<ProteinIdentification>& protein_ids, PeptideIdentificationList& peptide_ids,
                                   double configured_precursor_tolerance = -1.0, double configured_fragment_tolerance = -1.0);

    /// Helper: whether the file of @p pf was searched (exit code EXECUTION_OK, with a run)
    static bool searched_(const SearchResult& pf);

    /// Helper: the file of @p per_file that a pooled PSM @p id comes from ('id_merge_index', see poolSearchedFiles_()),
    /// or -1 if it has none of a file that was searched
    static int searchedFileOf_(const PeptideIdentification& id, const std::vector<SearchResult>& per_file);

    /// Helper: moves the PSMs of @p pooled (empty afterwards) to their files of @p per_file (searchedFileOf_(); others are
    /// dropped), without 'id_merge_index', in their order, as PSMs of the files' runs (their identifiers), appended to
    /// the files' PSMs. With @p file_peptide_q_values (filePeptideQValues_()), their 'peptide q-value' becomes their
    /// file's own again (none if their file had none for their peptide); without, it stays.
    static void returnPooledPsms_(PeptideIdentificationList& pooled, std::vector<SearchResult>& per_file,
                                  const std::vector<std::unordered_map<std::string, double>>* file_peptide_q_values);

    /// Helper: the 'peptide q-value' of the pooled PSMs @p pooled per file ('id_merge_index', below @p files) and
    /// peptide (unmodified sequence): each file's own, one per peptide of the file (annotatePeptideQValues())
    static std::vector<std::unordered_map<std::string, double>> filePeptideQValues_(const PeptideIdentificationList& pooled,
                                                                                    Size files);

    /// Helper: capture statistics that must be read BEFORE FDR filtering, namely
    /// target/decoy PSM counts (via the "target_decoy" meta set by PeptideIndexing;
    /// "target+decoy" counts as target, matching OpenMS FDR semantics) and the
    /// HyperScore distribution (FDR overwrites each hit's score with its q-value).
    /// Fills stats.target_psms, stats.decoy_psms, stats.hyperscore_* and
    /// stats.score_stats_valid.
    static void capturePreFdrStats_(const PeptideIdentificationList& peptide_ids,
                                    RunStatistics& stats);

    /// Helper: maximum top-hit score among retained PSMs. After PSM-FDR the score
    /// is the q-value, so this is the achieved FDR of the filtered set
    /// (-1.0 if empty).
    static double maxRetainedScore_(const PeptideIdentificationList& peptide_ids);

    /// Helper: keeps the first @p n hits of each spectrum (the top n of the search engine score, in the order of
    /// postProcessHits_()); changes nothing if no spectrum has more.
    static void keepTopHits_(PeptideIdentificationList& peptide_ids, Size n);

    /// Helper: removes the decoy hits that are the I/L twin (CandidatePoolStats_::peptideKey()) of a target hit of the
    /// same spectrum, before the rescoring. The spectrum cannot tell the two apart, so such a decoy says as little about
    /// false matches as one with the sequence of a target ('target+decoy', which counts as target); but Percolator gives
    /// a tie to the decoy. Expects the target/decoy labels.
    /// Returns the removed hits of each spectrum with their positions, for restoreDecoyTwins_().
    static std::vector<std::vector<std::pair<Size, PeptideHit>>> dropDecoyTwins_(PeptideIdentificationList& peptide_ids);

    /// Helper: puts the hits that dropDecoyTwins_() removed back to where they were
    static void restoreDecoyTwins_(PeptideIdentificationList& peptide_ids, std::vector<std::vector<std::pair<Size, PeptideHit>>>& twins);

    /// Helper: the positions of the hits that dropDecoyTwins_() removes from @p hits, in ascending order
    static std::vector<Size> decoyTwins_(const std::vector<PeptideHit>& hits);

    /// Helper: sorts the hits of @p pid by their (new) score and puts Percolator's best hit first among those tied with
    /// the first: one with Percolator scores, a scored one before one Percolator did not score (SVM score -100, q-value
    /// and PEP 1, e.g. the loser of target-decoy competition), then the highest SVM score. The indices are those of
    /// MS:1001492, MS:1001491 and MS:1001493 in the meta registry (looked up once by the caller: that takes a lock).
    static void bestRescoredHitFirst_(PeptideIdentification& pid, UInt svm_index, UInt q_index, UInt pep_index);

    /// Helper: the PSM-level FDR of one search run, the last step of every search path. With
    /// 'rescore' on, rescores the PSMs with Percolator first (rescoreWithPercolator()). Then applies
    /// FDR:PSM to Percolator's q-values, or to target-decoy q-values of the search engine scores
    /// (annotatePsmQValues(); if @p has_decoys, also without a decoy PSM). The proteins of the run stay as
    /// PeptideIndexing produced them (the protein FDR reduces them to those of the reported PSMs,
    /// applyCompleteSetProteinFDR()). Fills the FDR fields of @p stats. If @p pre_fdr_psms is given, it
    /// receives the PSMs before the rescoring and FDR:PSM (see setKeepPreFdrPsms()), with report:top_hits hits per
    /// spectrum; Percolator rescores rescoring:top_hits hits per spectrum (see searchTopHits_()); @p inference_only_psms
    /// receives the PSMs between FDR:PSM and FDR:protein_inference_PSM (with FDR:protein only, see
    /// SearchResult::inference_only_peptide_ids; cleared otherwise).
    /// @return The outcome of the rescoring (not applied, no reason with 'rescore' off).
    PercolatorRescoring applyPsmFDR_(std::vector<ProteinIdentification>& protein_ids,
                                     PeptideIdentificationList& peptide_ids,
                                     bool has_decoys,
                                     RunStatistics& stats,
                                     PeptideIdentificationList* pre_fdr_psms = nullptr,
                                     PeptideIdentificationList* inference_only_psms = nullptr) const;

    /// Helper: marks @p protein_ids as post-processed by Percolator (with parameters @p pp and the options @p training),
    /// as PercolatorAdapter does; with @p perc (its last training: capped-training details, RESET) and @p reuse
    /// (rescore_reuse), what they did
    static void markRescoredByPercolator_(std::vector<ProteinIdentification>& protein_ids, const Param& pp,
                                          const PercolatorTraining& training, const Percolator* perc = nullptr,
                                          const ReuseScoring_* reuse = nullptr);

    /// Helper: whether a PSM of @p ids has a hit
    static bool hasPSMs_(const PeptideIdentificationList& ids);

    /// Helper: target-decoy q-values of the PSMs of @p peptide_ids by their main scores, competing all together
    /// (decoys kept): the +1-corrected (D + 1) / T at every score, as Percolator estimates its q-values without pi0.
    /// Without a decoy PSM that is 1/T for each of the T PSMs.
    static void tdcQValues_(PeptideIdentificationList& peptide_ids);

    /// Helper: the number of target PSMs and the lowest PSM q-value (-1 without a PSM) of @p peptide_ids, whose main
    /// scores are q-values, in @p stats, before FDR:PSM filters.
    static void recordPsmFdrInput_(const PeptideIdentificationList& peptide_ids, RunStatistics& stats);

    /// Helper: a warning if FDR:PSM was applied and the lowest q-value of @p stats is above it, so that no PSM passes.
    void warnIfNoPsmPasses_(const RunStatistics& stats) const;

    /// The pre-FDR copy may replace the final PSMs. Retry rejected models only for ordinary per-file
    /// Percolator, also where 'joint'/'static' fall back to it (chunked or open search): an empty
    /// PercolatorRescoring::model. Models of a reuse mode and RESET keep their selected scoring procedure; so does a
    /// file that a reuse mode deliberately trains on itself ('trained on the file (...)', e.g. a 'static' file beyond
    /// rescore_reuse:max_shift: a model of the other files is what that check keeps it from).
    bool needsFallbackRescoring_(const PercolatorRescoring& result) const
    {
      return !result.applied || (result.used_default_direction && result.model.empty() && !percolator_extra_.exists("algorithm"));
    }

    /**
      @brief The end of a multi-file search with 'rescore' (with pool_rescoring_), for the files with PSMs that Percolator
      could not rescore on their own (e.g. fewer than 100 PSMs, or no decoy PSM) or whose individual model failed the sanity check.

      Files for which needsFallbackRescoring_() is false keep their results. If there are some, a Percolator model is
      trained (Percolator::trainPSMs()) on their PSMs before the rescoring (SearchResult::pre_fdr_peptide_ids), at most
      at most 'percolator:max_train_psms' / (the input files) of each (transferQuota_(), transferSample_(): reproducible
      random spectra; a file rescored on its own keeps only these after its rescoring, unless setKeepPreFdrPsms()), and
      scores the other files (Percolator::scorePSMs()): on the scale of its training PSMs (the
      score a PSM would get among them, their PEP at that score). If Percolator rescored no file on its own, the PSMs of
      all files are rescored together, with one cross-validated model (rescoreWithPercolator(), with the cap).
      Back in its file, each PSM gets the q-value of target-decoy competition of the file's PSMs on the model's SVM
      score, (D + 1) / T as Percolator's own (tdcQValues_(); FDR per run), on which FDR:PSM filters (and FDR:protein_inference_PSM collects); the runs are
      marked as rescored by Percolator, and @c percolator.warning of each such file says how it was rescored. If that
      fails (e.g. fewer than 100 PSMs in all), the files keep their previous scores, including any single-feature fallback (see mergeFileResults()). In
      any case the copies are released (unless setKeepPreFdrPsms()); the proteins of each file stay as the search
      produced them. The statistics of a rescored file (updateFinalStats(), its tolerance estimates) are those of its
      new PSMs, and in an open search so is its modification analysis: anew, with the tolerance and output file of
      @p mod_analysis_of_file (per file; the file's own analysis, see SearchResult::modification_analysis).
    */
    void rescoreFilesTogether_(MultiFileSearchResult& mfres, const std::vector<std::string>& in_spectra_files,
                               const std::vector<std::pair<double, std::string>>& mod_analysis_of_file) const;

    /// Helper: copies of the PSMs of @p peptide_ids whose q-values (main scores) are above @p psm_fdr and at most
    /// FDR:protein_inference_PSM, appended to @p inference_only_psms (nothing if that cutoff is not above @p psm_fdr).
    void collectInferenceOnlyPsms_(const PeptideIdentificationList& peptide_ids, double psm_fdr,
                                   PeptideIdentificationList& inference_only_psms) const;

    /// Helper: fill a RunStatistics with identification counts, distributions and
    /// per-run tolerance estimation for one searched file (post-FDR). Silent;
    /// rendering is done separately (ProSE TOPP tool or renderRunSummary()).
    /// Fields filled at other points (target/decoy counts, achieved FDR, timing)
    /// are left untouched.
    void collectRunStatistics_(const PeakMap& spectra,
                               const std::vector<ProteinIdentification>& protein_ids,
                               const PeptideIdentificationList& peptide_ids,
                               RunStatistics& stats) const;

    /// Helper: the tolerance estimates of @p stats (prec_err_*, frag_err_*, as collectRunStatistics_()) anew from
    /// @p peptide_ids, e.g. after rescoreFilesTogether_() replaced a file's PSMs; without enough PSMs, none.
    void refreshToleranceEstimates_(RunStatistics& stats, const PeptideIdentificationList& peptide_ids) const;

    /// The MS2 spectra of a spectrum file, those recorded as profile spectra and those that are not searched
    /// because their precursor charge lies outside of precursor:min_charge..max_charge (FragmentIndex::precursorCharges())
    struct SpectraCounts_
    {
      Size ms2 = 0;
      Size profile = 0;
      Size charge_out_of_range = 0;
    };

    /// Helper: the SpectraCounts_ of @p spectra
    SpectraCounts_ countSpectra_(const PeakMap& spectra) const;

    /// Helper: preprocessSpectra_() with the settings of the search, after warning about @p spectra (of @p input;
    /// empty: not named) that cannot be searched as intended: no MS2 spectra (e.g. an MS1-only file), MS2 spectra
    /// recorded as profile spectra, MS2 spectra whose precursor charge lies outside of the charge range (not searched).
    /// @p ion_evidence is filled with annotate:self_trained_ion_priors only, @p charges with calibration:recalibrate
    /// curve and @p query_spectra only (else cleared).
    void preprocessSearchedSpectra_(PeakMap& spectra, const std::string& input,
                                    FragmentIonLikelihoodModel::PeakLists& ion_evidence,
                                    PeakMap* evidence_spectra, PeakMap* query_spectra,
                                    PeakCharges_* charges = nullptr) const;

  public:
    /// Recompute result-level statistics (matched count, unique peptide/protein
    /// counts, charge & missed-cleavage histograms, target/decoy counts and
    /// achieved PSM FDR) from a FINAL, post-processed PSM list. Use this when the
    /// identifications are mutated AFTER search() returns — e.g. the ProSE TOPP
    /// tool's Percolator rescoring + deferred FDR — so the report reflects what
    /// the user actually receives. Does NOT touch @c ms2_spectra, the HyperScore
    /// distribution (captured pre-FDR during the search) or any timing field.
    /// @p fdr_applied records whether a PSM-level FDR filter was applied; when
    /// true @c achieved_psm_fdr is set to the maximum retained q-value.
    static void updateFinalStats(RunStatistics& stats,
                                 const PeptideIdentificationList& peptide_ids,
                                 const std::string& enzyme,
                                 bool fdr_applied);

    /// Free the protein and peptide identifications of @p result with the OpenMP threads (destroyed one after the
    /// other, the hits of a file take tens of ms at the end of a run). Leaves them empty; the statistics are kept.
    static void releaseInParallel(SearchResult& result);

    /**
     * @brief The total time of a run, by part: "total <s>s | search of the file(s) <s>s | outputs <s>s
     *        (of which -qpx_extended <s>s)", from @p sh's seconds_total, seconds_output and seconds_qpx_extended
     *        (the last part only if positive). The end of the report of renderRunSummary(), and of ProSE's report of
     *        several files.
     */
    static std::string renderTotalTime(const SharedSearchStats& sh);

    /// Render a human-readable single-run summary block (configuration recap,
    /// database/index stats, identification results, tolerance estimate, timing
    /// and — for open searches — modification discovery) to @p os.
    /// @p shared carries the configuration/db/index context (built once).
    static void renderRunSummary(const RunStatistics& stats,
                                 const SharedSearchStats& shared,
                                 const OpenSearchModificationAnalysis::OpenSearchAnalysisResult& mod_analysis,
                                 bool is_open_search,
                                 std::ostream& os);

    /// Render the modification-discovery section (top PTMs, unknown delta masses)
    /// to @p os. Shared by the per-file and aggregate report blocks.
    static void renderModificationSummary(const OpenSearchModificationAnalysis::OpenSearchAnalysisResult& mod_analysis,
                                          std::ostream& os);

    /// Serialize the complete end-of-search report to a machine-readable YAML string:
    /// shared configuration/database/index facts, per-file identification statistics,
    /// the output-file @p manifest (label -> written paths) and failed/total file counts.
    /// Hand-rolled (no YAML library dependency); every string scalar is double-quoted so
    /// values containing ':' (e.g. Windows paths) or other YAML metacharacters round-trip
    /// safely, and non-finite numbers are emitted as null.
    static std::string renderRunSummaryYaml(
        const MultiFileSearchResult& mfres,
        const std::vector<std::pair<std::string, std::vector<std::string>>>& manifest,
        Size files_failed,
        Size files_total);

  private:

    /// Helper function to determine if open search should be used based on tolerance
    bool isOpenSearchMode_() const
    {
      return FragmentIndex::isOpenSearchMode(precursor_mass_tolerance_lower_,
                                             precursor_mass_tolerance_upper_,
                                             precursor_mass_tolerance_unit_ == "ppm");
    }
};

} // namespace
