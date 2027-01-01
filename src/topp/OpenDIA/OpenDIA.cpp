// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#include <workflow/Workflow.h>
#include <workflow/CrossRunRT.h>
#include <workflow/RunPool.h>
#include <workflow/RunLog.h>
#include <workflow/FeatureSpill.h>
#include <scoring/Scorer.h>
#include <workflow/FastaWorkflow.h>
#include <library/openswath/OpenSwathFormats.h>
#include <library/preparation/Preparation.h>
#include <library/preparation/PredictionStore.h>
#include <results/Annotations.h>
#include <results/QpxExport.h>
#include <results/ReportExport.h>
#include <ipf/Report.h>

#include <OpenMS/APPLICATIONS/TOPPBase.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/CONCEPT/VersionInfo.h>
#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/FORMAT/ParamXMLFile.h>
#include <OpenMS/SYSTEM/File.h>
#include <OpenMS/SYSTEM/PathUtils.h>
#include <OpenMS/SYSTEM/SysInfo.h>

#include <algorithm>
#include <charconv>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <future>
#include <iostream>
#include <iomanip>
#include <iterator>
#include <map>
#include <memory>
#include <mutex>
#include <optional>
#include <set>
#include <sstream>
#include <string_view>
#include <thread>

using namespace OpenMS;

namespace
{
  namespace Preparation = OpenMS::OpenDIA::Preparation;
}

/**
  @page TOPP_OpenDIA OpenDIA
  @brief Open-source end-to-end analysis of DIA data: raw spectra to precursors, peptides and proteins.

  OpenDIA analyzes one or more DIA runs against either an empirical library or a fixed in-silico library built from
  a FASTA file. The workflow is identification-free: it does not require external identifications for calibration,
  candidate selection or scoring, and target and decoy records are processed symmetrically.

  <h3>Workflow</h3>

  For each input run, OpenDIA performs the following steps:
  <ol>
    <li><b>Read the run and library.</b> Input spectra are read from supported DIA formats, and the library is loaded
        from PQP, OpenSWATH TSV or OpenDIA Parquet. With @p -fasta, one fixed target-decoy library is prepared once and reused for
        every input run.</li>
    <li><b>Calibrate the coordinates.</b> Identification-free calibration uses a panel of target-decoy pairs (with @p -fasta: the pairs with the
        best survey evidence) to
        estimate the retention-time mapping, fragment and precursor m/z offsets and tolerances, ion-mobility mapping when available,
        and peak-boundary limits. If that panel fails, a spectrum-centric search of the run chooses a new panel
        (@p -calibration:panel search uses it first, if the search pool is larger than the panel). The fitted values are written to a per-run calibration Parquet sidecar.</li>
    <li><b>Survey the run.</b> A calibrated spectrum-centric search of every target-decoy pair of the library, then a
        fragment and MS1 search around the best spectrum of each pair, scored by a survey model trained on this run
        only. The pair winners at a fixed q <= 0.01 (independent of @p -report:q) train a sequence-composition RT
        correction and a narrower RT window. Use @p -calibration:no_rt_refine to keep the calibration RT map. The pair
        winners at q <= 0.2 are the claimants of the claim competition. The survey uses the spectrum cache of the run.</li>
    <li><b>Search candidate peaks.</b> The calibrated library is searched in the DIA data. Native-scan chromatograms
        are used to find candidate peaks, retaining the strongest candidate windows for each precursor and its decoy.
        Candidate selection is performed using the calibrated m/z and mobility coordinates and the refined RT. With the
        default @p -extraction:max_peaks (0), each precursor then keeps at most its 16 best windows by a pre-score that
        is fitted per run and pass on the claimants of the claim competition; without a valid fit, all windows are kept. This is
        the only full search of the run before the cross-run pass.</li>
    <li><b>Collect scoring evidence.</b> A second spectrum pass extracts fragment traces, apex b/y-ion evidence,
        fragment-grid evidence, precursor evidence and shared-signal interference features for each candidate window.</li>
    <li><b>Score and estimate q-values.</b> A cross-fitted scorer is trained from calibration and decoy evidence,
        followed by sibling and hard-negative rescoring. The final precursor winner is selected within each target-decoy
        pair, and pooled paired target-decoy competition provides run-level q-values.</li>
    <li><b>Align runs (two or more runs).</b> After every run is analysed, run-to-run RT maps are fitted on the
        precursors confident (run q <= 0.01) in both runs. A precursor (target or decoy) confident in another run is
        searched again in this run around its mapped apex RT, together with the pairs confident in this run and the
        calibration anchors, in a window sized from the runs and the number of runs
        that identified it. A pair member without a mapped apex of its own is searched in its partner's window. Search,
        evidence extraction and scoring are then repeated for each run that has a fitted map and precursors to transfer;
        the other runs keep their result, as does a run whose new search cannot be scored. A
        transferred target is accepted at a fixed q <= 0.01, independent of @p -report:q. Use
        @p -calibration:no_cross_run_rt to skip this pass.</li>
    <li><b>Infer peptides and proteins.</b> Precursor winners are mapped to modified peptide sequences and supplied
        proteins. Peptide and protein-group statistics are calculated in run-specific, experiment-wide and global
        contexts, subject to their configured q-value thresholds. A peptide shared between protein groups counts for
        only one of them (razor assignment). The protein score is the sum of the positive log-odds
        log10((1 - PEP) / PEP) of the group's peptides; a group without a peptide of run PEP below 0.5 has its largest
        peptide log-odds.</li>
  </ol>

  Across runs, a precursor's global q-value is based on its best run score. Target and decoy classes remain separate
  throughout inference, and the final reports retain the evidence needed to inspect candidate scores, q-values and
  quantities.

  <h3>Inputs</h3>

  Provide one or more DIA files through @p -in and exactly one library source:
  <ul>
    <li>@p -lib: an empirical PQP, OpenSWATH TSV or OpenDIA Parquet library containing target and decoy assays.</li>
    <li>@p -fasta: a FASTA file from which OpenDIA digests peptides, creates paired pseudo-reversed decoys and predicts
        RT, ion mobility and fragment intensities. This mode requires an OpenMS build with ONNX support. The survey
        prefilter retains a fixed number of target-decoy pairs before the final fragment prediction.</li>
  </ul>
  The same library is used for all runs in one invocation. Library and prediction caches can be supplied through
  @p -fasta_library:library_cache and @p -library:decoy_cache so that repeated analyses do not repeat expensive preparation.
  With @p -fasta, the PeptDeep RT, CCS and MS2 predictions also go to a prediction store that all runs and studies share
  (@p -fasta_library:prediction_store; default: the directory in @c $OPENDIA_PREDICTION_STORE, else the user cache
  directory; @c none: no store), and only the inputs that are not in the store are predicted.

  <h3>Outputs</h3>

  The output directory contains the canonical QPX evidence dataset under `qpx/`, the cross-run reports `precursors`,
  `precursor_matrix`, `peptides`, `peptide_matrix`, `protein_groups` and `protein_group_matrix` (TSV, Parquet or both,
  see @p -report:output_format), and `parameters.ini` with the effective settings. OpenDIA writes no per-run precursor
  table. The long `precursors` report has one row per run winner of a precursor. Each run has a `<run>.calibration.parquet` sidecar.
  With @p -ipf:enable, the `peptidoforms` and `peptidoform_matrix` reports are written as well. `failed_runs.tsv` has one
  line per run that was skipped (only the header when every run was analysed).
  With cross-run RT enabled, temporary feature matrices and candidate windows use an `opendia_feature_spill/`
  subdirectory under @p -extraction:spectrum_cache_dir or @p -out_dir. Allow about 1.5 feature matrix sizes per run in
  free disk space.
  The QPX Parquet views preserve final-scored candidate features, scores, q-values, quantities and provenance. Windows
  that the final scorer did not keep are omitted from the canonical feature view but remain in the linked diagnostic
  candidate views. The high-level reports apply @p -report:q, @p -report:peptide_q and @p -report:protein_q, while the
  underlying candidate evidence remains available for downstream inspection. Optional
  @p -report:peakmaps_out writes measured peak maps to `<run>.xipm`, and @p -report:features_out writes
  `<run>.features.tsv` with every scored window and its scorer features.

  <h3>Logging and command-line documentation</h3>

  At the default @p -debug 0, OpenDIA reports high-level library, calibration, search, scoring, run-summary and overall
  result statistics. Higher debug levels add stage details and scorer diagnostics. The complete command-line and INI
  documentation is generated below.

  <B>The command line parameters of this tool are:</B>
  @verbinclude TOPP_OpenDIA.cli
  <B>INI file documentation of this tool:</B>
  @htmlinclude TOPP_OpenDIA.html
*/
class TOPPOpenDIA final : public TOPPBase
{
public:
  TOPPOpenDIA() : TOPPBase("OpenDIA", "Open-source end-to-end analysis of DIA data: raw spectra to precursors, peptides and proteins.", {}, false) {}

protected:
  void registerOptionsAndFlags_() override
  {
    registerTOPPSubsection_("library", "Empirical library, scoring-library and decoy options");
    registerTOPPSubsection_("fasta_library", "In-silico FASTA library preparation options");
    registerTOPPSubsection_("calibration", "Calibration and retention-time refinement options");
    registerTOPPSubsection_("extraction", "Candidate extraction and spectrum-cache options");
    registerTOPPSubsection_("scoring", "Scoring and rescoring options");
    registerTOPPSubsection_("report", "Reporting and optional evidence-export options");
    registerTOPPSubsection_("ipf", "Inference of peptidoforms (site localization of modifications)");

    registerInputFileList_("in", "<files>", {}, "DIA runs (Thermo raw, mzML, ...)");
    registerInputFile_("lib", "<file>", "", "Library (PQP, OpenSWATH TSV or OpenDIA .parquet) with decoys named DECOY_<target TRAML_ID> (search fragments, "
                       "up to 6 per precursor). A PQP is converted once to <stem>.opendia.parquet next to it, a TSV to <file>.opendia.parquet "
                       "(in out_dir if the directory of the TSV is not writable). Later runs read the Parquet copy while the source keeps its "
                       "size and modification time. Gene annotations are read from a PQP only. "
                       "Either -lib or -fasta", false);
    setValidFormats_("lib", {"pqp", "tsv", "parquet"});
    registerInputFile_("fasta", "<file>", "", "Instead of -lib: build one fixed library from this FASTA for all runs. "
                       "In silico digestion with one pseudo-reversed decoy per target peptidoform, PeptDeep RT (and CCS), a "
                       "two-stage survey of every run (a calibrated spectrum-centric search of every pair on its predicted fragments, then "
                       "all survey fragments and the MS1 isotopes around the best spectrum of the top 2 x -fasta_library:prefilter_pairs "
                       "pairs) that keeps the "
                       "-fasta_library:prefilter_pairs best target-decoy pairs (by the larger learned survey score of target and decoy, "
                       "so both are treated alike, pooled over charge siblings plus "
                       "0.5 x the protein's top-3 mean), then the -fasta_library:fragments best PeptDeep fragments for the kept pairs. Cached in -fasta_library:library_cache. Needs a "
                       "WITH_ONNX build", false);
    setValidFormats_("fasta", {"fasta"});
    registerStringOption_("fasta_library:enzyme", "<name>", "Trypsin/P", "Digestion enzyme (OpenMS enzyme name)", false);
    registerIntOption_("fasta_library:missed_cleavages", "<n>", 1, "Maximum missed cleavages", false);
    setMinInt_("fasta_library:missed_cleavages", 0);
    registerIntOption_("fasta_library:min_length", "<n>", 7, "Minimum peptide length", false);
    setMinInt_("fasta_library:min_length", 4);
    registerIntOption_("fasta_library:max_length", "<n>", 30, "Maximum peptide length", false);
    setMinInt_("fasta_library:max_length", 4);
    registerIntOption_("fasta_library:min_charge", "<z>", 2, "Minimum precursor charge", false);
    setMinInt_("fasta_library:min_charge", 1);
    registerIntOption_("fasta_library:max_charge", "<z>", 4, "Maximum precursor charge", false);
    setMinInt_("fasta_library:max_charge", 1);
    registerDoubleOption_("fasta_library:min_mz", "<m/z>", 400.0, "Minimum precursor m/z", false);
    registerDoubleOption_("fasta_library:max_mz", "<m/z>", 1200.0, "Maximum precursor m/z", false);
    registerStringList_("fasta_library:fixed_mods", "<mods>", {"Carbamidomethyl (C)"}, "Fixed modifications (UniMod names, residue modifications only)", false);
    registerStringList_("fasta_library:variable_mods", "<mods>", {"Oxidation (M)"}, "Variable modifications (UniMod names, residue "
                        "modifications only: a terminal modification leaves no pseudo-reversed decoy)", false);
    registerIntOption_("fasta_library:max_variable_mods", "<n>", 1, "Maximum variable modifications per peptide", false);
    setMinInt_("fasta_library:max_variable_mods", 0);
    registerIntOption_("fasta_library:fragments", "<n>", 12, "Predicted fragments per precursor in the library (b/y, ordinal >= 3); "
                       "the search uses the top 6, scoring the top 12; at least 5 are required for calibration", false);
    setMinInt_("fasta_library:fragments", 5);
    setMaxInt_("fasta_library:fragments", 99);
    registerDoubleOption_("fasta_library:fragment_min_mz", "<m/z>", 200.0, "Minimum fragment m/z", false);
    registerDoubleOption_("fasta_library:fragment_max_mz", "<m/z>", 1800.0, "Maximum fragment m/z", false);
    registerIntOption_("fasta_library:prefilter_pairs", "<n>", 1600000, "Target-decoy pairs kept by the survey prefilter and predicted "
                       "(0 = no prefilter, every candidate pair is predicted; default K = 1.6M fixed validated compromise)", false);
    setMinInt_("fasta_library:prefilter_pairs", 0);
    registerIntOption_("fasta_library:survey_runs", "<n>", static_cast<int>(OpenDIA::SURVEY_RUNS_DEFAULT),
                       "Runs searched by the survey prefilter (0 = every run). The runs come in a fixed pseudo-random order "
                       "of their file names; a run that cannot be surveyed is replaced by the next.", false);
    setMinInt_("fasta_library:survey_runs", 0);
    registerStringOption_("fasta_library:instrument", "<name>", "auto", "PeptDeep instrument (auto: timsTOF for Bruker .d and .d.zip runs, SciexTOF for "
                          ".wiff, QE otherwise)", false);
    setValidStrings_("fasta_library:instrument", {"auto", "QE", "Lumos", "timsTOF", "SciexTOF", "ThermoTOF"});
    registerDoubleOption_("fasta_library:nce", "<nce>", 30.0, "PeptDeep normalized collision energy", false);
    registerStringOption_("fasta_library:library_im", "<mode>", "auto", "Predict precursor 1/K0 from PeptDeep CCS (auto: for .d runs)", false);
    setValidStrings_("fasta_library:library_im", {"auto", "on", "off"});
    registerStringOption_("fasta_library:library_cache", "<dir>", "", "Directory of the cached libraries (default: out_dir). A library "
                          "built earlier with the same FASTA, settings, runs, models and OpenMS revision is reused", false);
    registerStringOption_("fasta_library:model_dir", "<dir>", "", "Directory with peptdeep_{rt,ms2,ccs}_dynamic.onnx; empty uses the "
                          "installed models", false, true);
    registerStringOption_("fasta_library:prediction_store", "<dir>", "", "Store of PeptDeep predictions shared by runs and "
                          "experiments: only missing predictions are made. Empty: $OPENDIA_PREDICTION_STORE, else the user cache "
                          "directory; 'none': no store", false, true);
    registerFlag_("fasta_library:survey_only", "Advanced: stop after the survey and write <fasta stem>.survey.<key hash>.tsv "
                  "(the log gives the full path)", true);
    registerFlag_("fasta_library:survey_features", "Advanced: also write <fasta stem>.survey.features.<key hash>.tsv (best survey candidate per "
                  "precursor and run)", true);
    registerInputFile_("library:scoring_lib", "<file>", "", "Optional library (PQP or OpenDIA .parquet) with up to 12 scoring fragments per precursor "
                       "(same precursor IDs); default: the search fragments", false);
    setValidFormats_("library:scoring_lib", {"pqp", "parquet"});
    registerOutputDir_("out_dir", "<dir>", "", "Output directory");
    registerIntOption_("parallel_runs", "<n>", 0,
                       "Runs analysed at the same time, each with an equal share of -threads. 0: automatic. The automatic "
                       "number uses the cores of the job (at most -threads, about " + std::to_string(OpenDIA::RunPool::THREADS_PER_RUN) +
                       " threads per run) and its memory. If the cores allow only one run at a time, the runs go in input order. "
                       "Otherwise the largest run runs first and alone, and its measured peak sets how many runs fit in the "
                       "available memory (see -memory_limit). The spectrum cache needs room for one cache per concurrent run. "
                       "The results do not depend on this number.", false);
    setMinInt_("parallel_runs", 0);
    registerDoubleOption_("memory_limit", "<GB>", 0.0,
                          "Memory for the whole process (GB), for the automatic -parallel_runs. 0: automatic (the smallest of "
                          "the cgroup memory limit of the job, SLURM's memory request and the free system memory). Set it if a "
                          "container hides the limit of the job (the log names the source of the limit).", false);
    setMinFloat_("memory_limit", 0.0);
    registerDoubleOption_("report:q", "<q>", 0.01, "Run and global peak-group q-value cut for quantification matrices", false);
    setMinFloat_("report:q", 0.0);
    setMaxFloat_("report:q", 1.0);
    registerDoubleOption_("report:peptide_q", "<q>", 0.01, "Selected-context and global peptide q-value cut for the peptide matrix", false);
    setMinFloat_("report:peptide_q", 0.0);
    setMaxFloat_("report:peptide_q", 1.0);
    registerDoubleOption_("report:protein_q", "<q>", 0.01, "Selected-context and global protein q-value cut for the protein matrix", false);
    setMinFloat_("report:protein_q", 0.0);
    setMaxFloat_("report:protein_q", 1.0);
    registerStringOption_("report:inference_context", "<context>", "run-specific", "Peptide/protein reporting context, combined with their global q-value cuts; all contexts are exported", false);
    setValidStrings_("report:inference_context", {"run-specific", "experiment-wide", "global"});
    registerStringOption_("report:output_format", "<format>", "tsv", "High-level tables and matrix format (canonical QPX is always Parquet)", false);
    setValidStrings_("report:output_format", {"tsv", "parquet", "both"});
    registerFlag_("report:peakmaps_out", "Also export measured MS1/MS2 peak maps as <run>.xipm (additional spectrum replay)");
    registerDoubleOption_("report:peakmaps_q", "<q>", 0.01, "Run q-value cut for optional XIPM peak maps", false);
    setMinFloat_("report:peakmaps_q", 0.0);
    setMaxFloat_("report:peakmaps_q", 1.0);
    registerDoubleOption_("report:peakmaps_rt_padding", "<seconds>", 15.0, "RT padding on each side of the winning peak for optional XIPM export", false);
    setMinFloat_("report:peakmaps_rt_padding", 0.0);
    registerFlag_("report:peakmaps_decoys", "Include decoys passing report:peakmaps_q in optional XIPM export");
    registerFlag_("report:features_out", "Also write <run>.features.tsv with every scored window and its features");
    registerFlag_("ipf:enable", "Infer the site of the inferable modifications (IPF, Rosenberger et al. 2017) after scoring; writes "
                  "the peptidoforms and peptidoform_matrix tables (format of report:output_format). Hypotheses and site-determining ions are computed at analysis time, "
                  "not stored in the library");
    registerStringList_("ipf:modifications", "<mods>", {"Phospho (STY)"}, "Advanced: inferable modifications as 'Name (RESIDUES)'", false, true);
    registerIntOption_("ipf:max_alternatives", "<n>", 64, "Advanced: isomer classes with more placements are not inferred", false, true);
    setMinInt_("ipf:max_alternatives", 1);
    setMaxInt_("ipf:max_alternatives", 64);
    registerFlag_("ipf:no_neutral_losses", "Advanced: no neutral-loss site-determining ions", true);
    registerDoubleOption_("ipf:max_peakgroup_pep", "<pep>", 0.7, "Advanced: only precursors with a peak-group PEP at or below this are inferred", false, true);
    setMinFloat_("ipf:max_peakgroup_pep", 0.0);
    setMaxFloat_("ipf:max_peakgroup_pep", 1.0);
    registerDoubleOption_("ipf:max_ion_pep", "<pep>", 0.6, "Advanced: site-determining ions with a larger PEP are not evidence", false, true);
    setMinFloat_("ipf:max_ion_pep", 0.0);
    setMaxFloat_("ipf:max_ion_pep", 1.0);
    registerFlag_("ipf:no_propagate", "Advanced: no cross-run transfer of ion evidence between aligned windows", true);
    registerDoubleOption_("ipf:transfer_pep", "<pep>", 0.5, "Advanced: aligned windows of other runs with a peak-group PEP at or below this add their ion evidence", false, true);
    setMinFloat_("ipf:transfer_pep", 0.0);
    setMaxFloat_("ipf:transfer_pep", 1.0);
    registerFlag_("ipf:keep_native", "Advanced: after the cross-run step, keep the within-run ion PEP when it is smaller than the combined PEP (more identifications, higher false localization rate)", true);
    registerDoubleOption_("ipf:max_report_pep", "<pep>", 0.4, "Advanced: peptidoforms table rows with a peptidoform PEP at or below this", false, true);
    setMinFloat_("ipf:max_report_pep", 0.0);
    setMaxFloat_("ipf:max_report_pep", 1.0);
    registerDoubleOption_("ipf:align_tolerance", "<library RT>", 0.0, "Advanced: cross-run alignment tolerance in library RT units (0 = estimated)", false, true);
    setMinFloat_("ipf:align_tolerance", 0.0);
    registerStringOption_("ipf:decoy_residues", "<residues>", "", "Advanced: residues that also get placements of each inferable "
                          "modification, as decoy hypotheses for a false localization rate check (e.g. A)", false, true);
    registerIntOption_("scoring:seed", "<n>", 0, "Scorer seed", false);
    setMinInt_("scoring:seed", 0);
    registerFlag_("calibration:im_array_as_vssc", "Interpret a spectrum ion-mobility array whose unit is not CCS as 1/K0");
    registerStringOption_("calibration:panel", "<mode>", "library", "Advanced: first calibration panel: 'library' (target-decoy pairs "
                          "at an even library RT stride; a spectrum search panel if it fails) or 'search' (the pairs with the best "
                          "spectrum-centric fragment search scores of the run, when the search pool is larger than the panel; the library "
                          "panel if it fails)", false, true);
    setValidStrings_("calibration:panel", {"library", "search"});
    registerIntOption_("extraction:max_peaks", "<n>", 0, "Advanced: candidate peaks kept per precursor by the search, best fragment co-elution first "
                       "(0: 10 in the run survey, 28 in the full search). A user-set peak count turns window pruning off", false, true);
    setMinInt_("extraction:max_peaks", 0);
    registerDoubleOption_("extraction:valley_fraction", "<fraction>", 0.5, "Advanced: in the search, two maxima stay separate candidate peaks only if the valley "
                          "between them is at most this fraction of the lower one (1 keeps every smoothed maximum)", false, true);
    setMinFloat_("extraction:valley_fraction", 0.0);
    setMaxFloat_("extraction:valley_fraction", 1.0);
    registerDoubleOption_("extraction:im_tolerance_scale", "<factor>", 0.6, "Advanced: multiply the calibrated 1/K0 half width used for search and extraction "
                          "(default 0.6; 1 = as calibrated)", false, true);
    setMinFloat_("extraction:im_tolerance_scale", 0.05);
    setMaxFloat_("extraction:im_tolerance_scale", 4.0);
    registerDoubleOption_("scoring:trace_tolerance_ppm", "<ppm>", 10.0, "Advanced: fragment m/z half width of the 6-fragment trace tensor in ppm "
                          "(default 10; +18 % IDs at 1 % true FDP on the r ~ 7 HeLa entrapment)", false, true);
    setMinFloat_("scoring:trace_tolerance_ppm", 0.0);
    registerIntOption_("scoring:gbm_rounds", "<n>", 3, "Advanced, experimental: hard-negative GBM rescore rounds (fixed, not "
                       "chosen by the target count; a degenerate round stops early)", false, true);
    setMinInt_("scoring:gbm_rounds", 1);
    registerDoubleOption_("scoring:gbm_positive_q", "<q>", 0.01, "Advanced, experimental: GBM positives are target winners at this q (paired competition inside each fold; the q of a fold is at least 1 / its targets, so q 0.01 needs about 100 confident targets per fold). The seed positives of the sibling rescoring use the same q", false, true);
    setMinFloat_("scoring:gbm_positive_q", 0.0001);
    setMaxFloat_("scoring:gbm_positive_q", 1.0);
    registerIntOption_("scoring:trace_tensor_gb", "<GiB>", 64, "Advanced: hard cap on the 6-fragment trace tensor in GiB (about 6.1 KiB per candidate window with ion mobility); "
                       "raise it for very large libraries, memory permitting", false, true);
    setMinInt_("scoring:trace_tensor_gb", 1);
    registerFlag_("calibration:no_rt_refine", "Advanced: skip the per-run RT refinement: by default a ridge RT correction on sequence composition is fitted from the run survey's target IDs at a fixed q <= 0.01 (independent of -report:q), and the full search uses the corrected RTs and a narrower RT window. With this flag the full search uses the calibration RT map", true);
    registerFlag_("calibration:no_cross_run_rt", "Advanced: skip the cross-run RT pass: by default, with two or more runs, each run can be "
                  "searched, extracted and scored once more after all runs. A precursor (target or decoy) confident (run q <= 0.01) in "
                  "another run is searched around its apex RT there, mapped to this run by run-to-run RT maps, in a narrow window "
                  "fitted from the runs. A run is searched again only if a map to it could be fitted (enough precursors confident in "
                  "both runs) and it has precursors to transfer (not confident in this run); otherwise it keeps its earlier result. "
                  "A transferred target is accepted at a fixed q <= 0.01 (independent of -report:q) (about 1.3-1.6x run time)", true);
    registerIntOption_("calibration:rt_refine_min_ids", "<n>", 500, "Advanced: skip the RT refinement with fewer training IDs", false, true);
    setMinInt_("calibration:rt_refine_min_ids", 1);
    registerFlag_("extraction:no_spectrum_cache", "Advanced: read the run file on every pass instead of caching its MS1/MS2 spectra once in a temporary "
                  "directory (outputs are identical either way; the cache needs about 12 bytes per peak of free disk space)", true);
    registerStringOption_("extraction:spectrum_cache_dir", "<dir>", "", "Advanced: parent directory of the temporary spectrum cache (default: out_dir); "
                          "a fast local disk is best. The cache is removed after each run, unless a later stage reads the same run again "
                          "(FASTA survey to run stage, first pass to cross-run pass) and the disk has room to keep it. Cross-run feature "
                          "matrices and candidate windows also use an opendia_feature_spill subdirectory and need about 1.5 matrix sizes per "
                          "run in free disk space", false, true);
    registerIntOption_("extraction:groups", "<n>", 0, "Advanced: with the spectrum cache, extract features in this many precursor m/z groups, "
                       "each replaying only the spectra that can isolate its precursors (outputs are identical; fewer windows are held at "
                       "once). 0 = auto (4 per group in flight, see extraction:parallel)", false, true);
    setMinInt_("extraction:groups", 0);
    registerIntOption_("extraction:parallel", "<n>", 0, "Advanced: extraction groups run concurrently, sharing -threads (0 = auto, threads / 2)", false, true);
    setMinInt_("extraction:parallel", 0);
    registerStringOption_("library:decoys", "<mode>", "library",
                          "library: use the library's decoys. predict: replace them by pseudo-reversed decoys predicted like the "
                          "targets (own RT, ion mobility and fragment intensities, PeptDeep; fragment-charge cap per precursor charge "
                          "derived from the library's target transitions), written to "
                          "<decoy_cache>/<lib stem>.predicted_decoys.<key hash>.pqp. Needs a WITH_ONNX build; for predicted libraries", false);
    setValidStrings_("library:decoys", {"library", "predict"});
    registerStringOption_("library:decoy_model_dir", "<dir>", "",
                          "decoys predict: directory with peptdeep_{rt,ms2,ccs}_dynamic.onnx; empty uses the installed models", false, true);
    registerStringOption_("library:decoy_cache", "<dir>", "",
                          "decoys predict: directory of the predicted library (default: out_dir). A library predicted earlier from the "
                          "same input library, models and OpenMS revision is reused instead of predicted again, so a study pays the "
                          "prediction once even when every run is a separate call", false, true);
  }

  static std::string stem_(const std::string& path)
  {
    return File::stemName(path);
  }

  static void number_(std::string& row, double v)
  {
    char buffer[32];
    const auto r = std::to_chars(buffer, buffer + sizeof(buffer), v);
    row.append(1, '\t').append(buffer, r.ptr);
  }

  static std::string withoutMemory_(std::string line)
  {
    const auto memory = line.find(" rss_mb=");
    if (memory != std::string::npos) line.erase(memory);
    return line;
  }

  /// Lines of the log at debug level 0: the main steps and the warnings.
  static bool isHighLevel_(const std::string& line)
  {
    if (line.empty()) return true;
    if (line.starts_with("FASTA survey library: predicted")) return false;
    if (line.starts_with("FASTA final library:") && line.find(" pairs predicted") != std::string::npos) return false;
    static constexpr std::string_view PREFIXES[] = {
      "WARNING:", "Reading library", "Library: precursors", "Library: cannot", "Decoy prediction:", "Predicting decoys",
      "FASTA:", "FASTA library:", "FASTA candidates:", "FASTA RT:", "FASTA 1/K0:", "FASTA survey library:", "FASTA final library:",
      "Survey only:", "Parallel runs:", "Run ", "Calibration fit:", "Search:", "Scoring:", "Peak maps:", "IPF", "Cross-run RT",
      "QPX and reports:", "Overall:"};
    return std::any_of(std::begin(PREFIXES), std::end(PREFIXES), [&](std::string_view prefix) { return line.starts_with(prefix); });
  }

  void logInfo_(const std::string& line)
  {
    // TOPPBase owns -debug: level 0 keeps only the concise lifecycle summary, while level 10 retains every
    // diagnostic suffix.
    if (debug_level_ == 0 && !isHighLevel_(line)) return;
    writeLogInfo_(debug_level_ >= 10 ? line : withoutMemory_(line));
  }

  /// -library:decoys predict: drop the library's decoys and give every target a pseudo-reversed decoy predicted like a target
  /// (library/preparation, settings estimated from the library). Returns the path of the target/decoy PQP it writes to
  /// @p cache_dir. The library is predicted once per input: the key holds the absolute input path, the SHA-1 of the input
  /// library, the model directory, the fragment-charge cap policy and the OpenMS revision. The file name is \<stem\>.predicted_decoys.\<FNV-1a of the key\>.pqp,
  /// so two libraries with the same file name in different directories do not collide. A library with a matching .key is
  /// reused. The library and its key are written to unique temporary names (process ID and clock tick) and renamed, so a
  /// concurrent or interrupted call never leaves a partial library or key under the final name.
  /// The PQP reader/writer is the format boundary (library/openswath). Sequence generation and inference use OpenDIA-owned records.
  std::string predictDecoys_(const std::string& lib, const std::string& cache_dir)
  {
    const std::string stem = stem_(lib);
    std::error_code path_error;
    std::filesystem::path absolute = std::filesystem::weakly_canonical(to_path(lib), path_error);
    if (path_error) absolute = std::filesystem::absolute(to_path(lib));
    const std::string key = "lib=" + from_path_generic(absolute) + "\nlib_sha1=" + FileHandler::computeFileHash(lib) + "\nmodel_dir=" +
                            getStringOption_("library:decoy_model_dir") + "\nfrag_charge_cap=" +
                            std::string(Preparation::DECOY_FRAGMENT_CHARGE_CAP_KEY) + "\nopenms=" + VersionInfo::getVersion() + " " +
                            VersionInfo::getRevision() + "\n";
    const std::string out = cache_dir + "/" + stem + ".predicted_decoys." + std::to_string(OpenDIA::CrossFitScorer::fnv1a(key)) + ".pqp";
    const std::string key_file = out + ".key";
    {
      std::ifstream in(to_path(key_file), std::ios::binary);
      const std::string cached((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
      if (cached == key && std::filesystem::is_regular_file(to_path(out)))
      {
        logInfo_("Decoy prediction: reusing " + out + " (same input library, models and OpenMS revision)");
        return out;
      }
    }
    std::filesystem::create_directories(to_path(cache_dir));
    // Unique temporary suffix (same scheme as the Parquet library writer): process ID and clock tick.
    const std::string tag = "." + std::to_string(SysInfo::getProcessId()) + "." +
                            std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()) + ".tmp";
    const std::string targets_pqp = out + ".targets" + tag + ".pqp";
    const std::string partial = out + tag + ".pqp";
    const std::string partial_key = key_file + tag;
    // The key file is not removed here. Its name holds the key hash, so an existing key belongs to these inputs. A
    // concurrent writer for the same entry then never removes the key of a library that another call has published.
    // Remove the temporaries also when prediction throws (e.g. too few annotated targets).
    struct Cleanup
    {
      std::vector<std::string> paths;
      ~Cleanup()
      {
        std::error_code ignored;
        for (const auto& p : paths) std::filesystem::remove(to_path(p), ignored);
      }
    } cleanup{{targets_pqp, partial, partial_key}};
    // The written library has canonical precursor IDs (the output's precursor_id refers to it); sequence, charge and
    // proteins are those of the input.
    auto targets = OpenDIA::readLibraryTargets(lib, targets_pqp);
    logInfo_("Predicting decoys for " + std::to_string(targets.target_precursors) + " target precursors (" +
             std::to_string(targets.decoys_dropped) + " library decoys dropped)");
    Preparation::PredictionOptions options;
    options.model_directory = getStringOption_("library:decoy_model_dir");
    options.threads = std::max(1, getIntOption_("threads"));
    options.log_type = log_type_;
    OpenDIA::writePQPAssays(Preparation::predictDecoys(std::move(targets.assays), options), partial);
    std::filesystem::rename(to_path(partial), to_path(out));
    {
      std::ofstream key_out(to_path(partial_key), std::ios::binary);
      key_out << key;
      key_out.close();
      if (!key_out) throw Exception::FileNotWritable(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, partial_key);
    }
    std::filesystem::rename(to_path(partial_key), to_path(key_file));
    // Check the final names after the renames. The library is published before its key, so a reader that finds the key
    // also finds a complete library. A concurrent writer for the same entry renames an equal library and key, so only a
    // missing library or a different key is an error.
    std::ifstream check(to_path(key_file), std::ios::binary);
    const std::string written((std::istreambuf_iterator<char>(check)), std::istreambuf_iterator<char>());
    if (!std::filesystem::is_regular_file(to_path(out)) || (check.is_open() && written != key))
    {
      throw Exception::FileNotWritable(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, out);
    }
    return out;
  }

  ExitCodes main_(int, const char**) override
  {
    const std::vector<std::string> inputs = getStringList_("in");
    const std::string out_dir = getOutputDirOption("out_dir");
    const double q_cut = getDoubleOption_("report:q");
    if (inputs.empty())
    {
      writeLogError_("No input runs.");
      return ILLEGAL_PARAMETERS;
    }
    for (const auto value : {q_cut, getDoubleOption_("report:peptide_q"), getDoubleOption_("report:protein_q"), getDoubleOption_("report:peakmaps_q")})
    {
      if (!std::isfinite(value) || value < 0.0 || value > 1.0)
      {
        writeLogError_("Output q-value cuts must be finite and in [0, 1].");
        return ILLEGAL_PARAMETERS;
      }
    }
    if (!std::isfinite(getDoubleOption_("report:peakmaps_rt_padding")))
    {
      writeLogError_("Peak-map RT padding must be finite.");
      return ILLEGAL_PARAMETERS;
    }
    std::filesystem::create_directories(to_path(out_dir));
    std::map<std::string, int> stems;
    for (const auto& in : inputs)
    {
      if (++stems[stem_(in)] > 1)
      {
        writeLogError_("Two input runs share the file name " + stem_(in) + "; outputs would collide.");
        return ILLEGAL_PARAMETERS;
      }
    }
    // Reject run names that collide with report matrix metadata columns before any analysis starts.
    try
    {
      OpenDIA::validateReportRunNames(inputs);
    }
    catch (const std::invalid_argument& error)
    {
      writeLogError_(error.what());
      return ILLEGAL_PARAMETERS;
    }

    OpenDIA::RunOptions options;
    options.threads = std::max(1, getIntOption_("threads"));
    options.seed = static_cast<std::uint64_t>(getIntOption_("scoring:seed"));
    options.im_array_as_vssc = getFlag_("calibration:im_array_as_vssc");
    options.panel_search_first = getStringOption_("calibration:panel") == "search";
    options.max_peaks = static_cast<std::size_t>(getIntOption_("extraction:max_peaks"));
    options.search_valley_fraction = getDoubleOption_("extraction:valley_fraction");
    options.im_tolerance_scale = getDoubleOption_("extraction:im_tolerance_scale");
    options.trace_tolerance_ppm = getDoubleOption_("scoring:trace_tolerance_ppm");
    options.gbm_rounds = getIntOption_("scoring:gbm_rounds");
    options.gbm_positive_q = getDoubleOption_("scoring:gbm_positive_q");
    if (!(options.search_valley_fraction > 0.0))
    {
      writeLogError_("-extraction:valley_fraction must be in (0, 1].");
      return ILLEGAL_PARAMETERS;
    }
    if (!(options.trace_tolerance_ppm > 0.0))
    {
      writeLogError_("-scoring:trace_tolerance_ppm must be positive.");
      return ILLEGAL_PARAMETERS;
    }
    options.trace_tensor_gb = static_cast<std::size_t>(getIntOption_("scoring:trace_tensor_gb"));
    options.rt_refine = !getFlag_("calibration:no_rt_refine");
    options.ipf.enabled = getFlag_("ipf:enable");
    options.ipf.peptidoforms.modifications = getStringList_("ipf:modifications");
    options.ipf.peptidoforms.max_alternatives = static_cast<std::size_t>(getIntOption_("ipf:max_alternatives"));
    options.ipf.peptidoforms.neutral_losses = !getFlag_("ipf:no_neutral_losses");
    options.ipf.peptidoforms.decoy_residues = getStringOption_("ipf:decoy_residues");
    options.ipf.max_peakgroup_pep = getDoubleOption_("ipf:max_peakgroup_pep");
    options.ipf.max_ion_pep = getDoubleOption_("ipf:max_ion_pep");
    options.ipf.propagate = !getFlag_("ipf:no_propagate");
    options.ipf.transfer_pep = getDoubleOption_("ipf:transfer_pep");
    options.ipf.align_tolerance = getDoubleOption_("ipf:align_tolerance");
    options.ipf.max_report_pep = getDoubleOption_("ipf:max_report_pep");
    options.ipf.keep_native = getFlag_("ipf:keep_native");
    options.ipf.grid_half_width_s = options.grid_half_width_s;
    if (options.ipf.enabled)
    {
      for (const double v : {options.ipf.max_peakgroup_pep, options.ipf.max_ion_pep, options.ipf.transfer_pep, options.ipf.align_tolerance,
                             options.ipf.max_report_pep})
        if (!std::isfinite(v))
        {
          writeLogError_("-ipf: PEP thresholds and -ipf:align_tolerance must be finite.");
          return ILLEGAL_PARAMETERS;
        }
      // Columns of the peptidoform matrix besides the run columns.
      for (const auto& in : inputs)
        if (stem_(in) == "peptidoform" || stem_(in) == "charge" || stem_(in) == "global_q")
        {
          writeLogError_("The run name " + stem_(in) + " is a column of the peptidoform matrix. Rename the input file.");
          return ILLEGAL_PARAMETERS;
        }
      try
      {
        OpenDIA::IPF::PeptidoformEnumerator check(options.ipf.peptidoforms);
      }
      catch (const Exception::BaseException& e)
      {
        writeLogError_(std::string("-ipf:modifications: ") + e.what());
        return ILLEGAL_PARAMETERS;
      }
    }
    options.rt_refine_min_ids = static_cast<std::size_t>(getIntOption_("calibration:rt_refine_min_ids"));
    options.cross_run_rt = !getFlag_("calibration:no_cross_run_rt");
    options.calibration.panel_targets = 40000;
    if (!getFlag_("extraction:no_spectrum_cache"))
    {
      const std::string cache_dir = getStringOption_("extraction:spectrum_cache_dir");
      options.spectrum_cache_dir = cache_dir.empty() ? out_dir : cache_dir;
      // A stage that reads a run again (run stage after the FASTA survey, cross-run pass) replays its kept cache. The
      // disk keeps room for the caches of the runs at the same time.
      const int parallel = getIntOption_("parallel_runs") > 0 ? getIntOption_("parallel_runs")
                                                              : std::max(1, options.threads / OpenDIA::RunPool::THREADS_PER_RUN);
      options.cache_store = std::make_shared<OpenDIA::SpectrumCacheStore>(
        static_cast<std::size_t>(std::max<std::size_t>(1, std::min<std::size_t>(static_cast<std::size_t>(parallel), inputs.size()))));
    }
    options.extraction_groups = static_cast<std::size_t>(getIntOption_("extraction:groups"));
    options.extraction_parallel = static_cast<std::size_t>(getIntOption_("extraction:parallel"));

    std::string lib_path = getStringOption_("lib");
    std::string scoring_path = getStringOption_("library:scoring_lib");
    const std::string fasta = getStringOption_("fasta");
    if (lib_path.empty() == fasta.empty())
    {
      writeLogError_("Give either -lib or -fasta.");
      return ILLEGAL_PARAMETERS;
    }
    if (fasta.empty() && getFlag_("fasta_library:survey_only"))
    {
      writeLogError_("-fasta_library:survey_only needs -fasta. The survey runs only on a FASTA library.");
      return ILLEGAL_PARAMETERS;
    }
    const auto log_line = [this](const std::string& line) { logInfo_(line); };
    std::string tsv_source;
    if (FileHandler::getTypeByFileName(lib_path) == FileTypes::TSV && getStringOption_("library:decoys") != "predict")
    {
      // An OpenSWATH TSV is read into a Parquet copy, which is the library from then on (the PQP copy contract).
      tsv_source = lib_path;
      lib_path = OpenDIA::tsvParquetLibrary(lib_path, out_dir, log_line);
    }
    OpenDIA::FastaLibraryOptions fasta_options;
    OpenDIA::FastaLibraryPaths fasta_paths;
    if (!fasta.empty())
    {
      if (!scoring_path.empty() || getStringOption_("library:decoys") != "library")
      {
        writeLogError_("-fasta builds its own decoys and scoring fragments: -library:scoring_lib and -library:decoys predict do not apply.");
        return ILLEGAL_PARAMETERS;
      }
      OpenDIA::FastaLibraryOptions fo;
      fo.fasta = fasta;
      const std::string cache = getStringOption_("fasta_library:library_cache");
      fo.cache_dir = cache.empty() ? out_dir : cache;
      auto& c = fo.candidates;
      c.enzyme = getStringOption_("fasta_library:enzyme");
      c.missed_cleavages = getIntOption_("fasta_library:missed_cleavages");
      c.min_length = getIntOption_("fasta_library:min_length");
      c.max_length = getIntOption_("fasta_library:max_length");
      c.min_charge = getIntOption_("fasta_library:min_charge");
      c.max_charge = getIntOption_("fasta_library:max_charge");
      c.min_mz = getDoubleOption_("fasta_library:min_mz");
      c.max_mz = getDoubleOption_("fasta_library:max_mz");
      const StringList fixed = getStringList_("fasta_library:fixed_mods"), variable = getStringList_("fasta_library:variable_mods");
      c.fixed_mods.assign(fixed.begin(), fixed.end());
      c.variable_mods.assign(variable.begin(), variable.end());
      c.max_variable_mods = getIntOption_("fasta_library:max_variable_mods");
      // Instrument and mobility from the run type: all runs must agree.
      // Bruker by the name rule of the spectrum reader (FileHandler): a .d directory (also with a trailing separator) or
      // a .d.zip archive.
      const auto kind = [](const std::string& run)
      {
        std::string name = run;
        while (!name.empty() && (name.back() == '/' || name.back() == '\\')) name.pop_back();
        if (FileHandler::getTypeByFileName(name) == FileTypes::BRUKER_TDF) return std::string("timsTOF");
        std::string e = from_path(to_path(name).extension());
        std::transform(e.begin(), e.end(), e.begin(), [](unsigned char x) { return static_cast<char>(std::tolower(x)); });
        return e == ".wiff" || e == ".wiff2" ? std::string("SciexTOF") : std::string("QE");
      };
      std::set<std::string> kinds;
      for (const auto& in : inputs) kinds.insert(kind(in));
      auto& p = fo.prediction;
      p.model_directory = getStringOption_("fasta_library:model_dir");
      p.store = OpenDIA::PredStore::root(getStringOption_("fasta_library:prediction_store"));
      p.instrument = getStringOption_("fasta_library:instrument");
      if (p.instrument == "auto")
      {
        if (kinds.size() != 1)
        {
          writeLogError_("-fasta_library:instrument auto needs runs of one kind (.d, .wiff or other); set -fasta_library:instrument.");
          return ILLEGAL_PARAMETERS;
        }
        p.instrument = *kinds.begin();
      }
      p.nce = static_cast<float>(getDoubleOption_("fasta_library:nce"));
      const std::string im = getStringOption_("fasta_library:library_im");
      p.predict_im = im == "on" || (im == "auto" && kinds.size() == 1 && *kinds.begin() == "timsTOF");
      p.threads = options.threads;
      fo.fragments.count = static_cast<std::size_t>(getIntOption_("fasta_library:fragments"));
      fo.fragments.min_mz = getDoubleOption_("fasta_library:fragment_min_mz");
      fo.fragments.max_mz = getDoubleOption_("fasta_library:fragment_max_mz");
      fo.prefilter_pairs = static_cast<std::size_t>(getIntOption_("fasta_library:prefilter_pairs"));
      fo.survey_runs = static_cast<std::size_t>(getIntOption_("fasta_library:survey_runs"));
      fo.panel_pairs = options.calibration.panel_targets;
      fo.survey_only = getFlag_("fasta_library:survey_only");
      fo.survey_features = getFlag_("fasta_library:survey_features");
      if (fo.survey_features && fo.prefilter_pairs == 0 && !fo.survey_only)
      {
        logInfo_("WARNING: -fasta_library:prefilter_pairs 0 runs no survey. -fasta_library:survey_features has no effect.");
      }
      logInfo_("FASTA library: " + fasta + " instrument=" + p.instrument + " nce=" + std::to_string(p.nce) + " im=" +
               (p.predict_im ? "on" : "off") + " prefilter_pairs=" + std::to_string(fo.prefilter_pairs));
      const auto library_start = std::chrono::steady_clock::now();
      const auto paths = OpenDIA::buildFastaLibrary(fo, inputs, options, log_line);
      logInfo_("FASTA library: total seconds=" +
               std::to_string(std::chrono::duration<double>(std::chrono::steady_clock::now() - library_start).count()));
      if (fo.survey_only)
      {
        logInfo_("Survey only: " + paths.survey);
        return EXECUTION_OK;
      }
      lib_path = paths.search;
      scoring_path = paths.library;
      fasta_options = fo;
      fasta_paths = paths;
    }
    if (getStringOption_("library:decoys") == "predict")
    {
      if (!scoring_path.empty())
      {
        writeLogError_("-library:decoys predict does not support -library:scoring_lib (its decoys would not match the predicted ones).");
        return ILLEGAL_PARAMETERS;
      }
      if (OpenDIA::isParquetLibrary(lib_path))
      {
        writeLogError_("-library:decoys predict needs a PQP or OpenSWATH TSV -lib (the prediction format boundary uses the PQP reader/writer).");
        return ILLEGAL_PARAMETERS;
      }
      const std::string cache = getStringOption_("library:decoy_cache");
      lib_path = predictDecoys_(lib_path, cache.empty() ? out_dir : cache);
    }
    logInfo_("Reading library " + lib_path);
    OpenDIA::AnalysisLibrary library = [&] {
      // A TSV copy whose data cannot be read (a damaged page under a valid footer) is written again from the TSV, as the
      // PQP path does for its copy.
      try
      {
        return OpenDIA::AnalysisLibrary::read(lib_path, scoring_path, log_line);
      }
      catch (const std::exception& e)
      {
        if (tsv_source.empty()) throw;
        logInfo_("Library: cannot read " + lib_path + " (" + e.what() + "); reading " + tsv_source + " again");
        lib_path = OpenDIA::tsvParquetLibrary(tsv_source, out_dir, log_line, true);
        return OpenDIA::AnalysisLibrary::read(lib_path, scoring_path, log_line);
      }
    }();
    if (!fasta.empty())
    {
      // As in the survey: only the panel pairs (the leading precursors of the FASTA library) calibrate.
      const std::size_t panel = OpenDIA::Preparation::surveyPanelPrecursors(lib_path);
      std::erase_if(library.calibration_pairs, [&](const auto& pair) { return pair.first >= panel; });
      logInfo_("FASTA library: calibration pairs=" + std::to_string(library.calibration_pairs.size()));
    }
    std::size_t library_rss = 0;
    SysInfo::getProcessMemoryConsumption(library_rss);
    logInfo_("Library: precursors=" + std::to_string(library.precursors.size()) + " pairs=" + std::to_string(library.pairs) +
             " rss_mb=" + std::to_string(library_rss / 1024));

    const auto genes = OpenDIA::readGeneAnnotations(lib_path);
    const OpenDIA::ReportingOptions reporting{q_cut, getDoubleOption_("report:peptide_q"), getDoubleOption_("report:protein_q"), getStringOption_("report:inference_context")};
    const std::string qpx_dir = out_dir + "/qpx";
    std::filesystem::create_directories(to_path(qpx_dir));
    ParamXMLFile().store(out_dir + "/parameters.ini", getParam_());

    // The survey keyed the library to the runs. Stop if a run changed since then (size and mtime only).
    if (!fasta.empty()) OpenDIA::checkFastaRuns(fasta_options, inputs, fasta_paths);

    std::vector<OpenDIA::RunResult> results;
    std::vector<double> run_seconds;
    std::vector<std::string> analyzed;
    const std::size_t run_count = inputs.size();
    const auto file_name = [&](std::size_t r) { return from_path(to_path(inputs[r]).filename()); };
    // Several runs can be analysed at the same time (OpenDIA::RunPool). Thus each run has its own result slot and its
    // own options copy, the options are read here once, and every log line goes through one mutex. A run that runs
    // alone logs directly. A run beside others logs one line when it starts, and its whole block when it ends.
    std::vector<std::optional<OpenDIA::RunResult>> slots(run_count);
    std::vector<double> slot_seconds(run_count, 0.0);
    // Feature matrices of the runs that wait for the cross-run pass (by input index).
    std::vector<OpenDIA::FeatureSpill> feature_spills(run_count);
    std::vector<OpenDIA::WindowSpill> window_spills(run_count);
    const std::string spill_dir = options.spectrum_cache_dir.empty() ? out_dir : options.spectrum_cache_dir;
    const std::string feature_spill_dir = spill_dir + "/opendia_feature_spill";
    const bool peakmaps_out = getFlag_("report:peakmaps_out");
    const bool features_out = getFlag_("report:features_out");
    options.peakmaps_q = getDoubleOption_("report:peakmaps_q");
    options.peakmaps_rt_padding_s = getDoubleOption_("report:peakmaps_rt_padding");
    options.peakmaps_include_decoys = getFlag_("report:peakmaps_decoys");
    // With two or more runs the cross-run RT pass gives the final result of every run. Its outputs (and peak maps) are
    // written after that pass.
    const bool cross_pass = options.cross_run_rt && run_count >= 2;
    std::mutex log_mutex;
    // A captured line is replayed at the level it was logged at. The -debug 0 filter (logInfo_) applies to info lines
    // only; warnings and errors were visible before the capture and stay visible.
    const auto logLines = [&](const std::vector<OpenDIA::RunLogLine>& lines)
    {
      std::lock_guard<std::mutex> lock(log_mutex);
      for (const auto& line : lines)
      {
        switch (line.level)
        {
          case OpenDIA::RunLogLine::Level::WARN: writeLogWarn_(line.text); break;
          case OpenDIA::RunLogLine::Level::ERROR: writeLogError_(line.text); break;
          case OpenDIA::RunLogLine::Level::DEBUG: writeDebug_(line.text, 1); break;
          case OpenDIA::RunLogLine::Level::INFO: logInfo_(line.text); break;
        }
      }
    };
    const auto logLine = [&](const std::string& line) { logLines({{OpenDIA::RunLogLine::Level::INFO, line}}); };
    std::mutex capture_mutex;
    std::shared_ptr<OpenDIA::RunLogCapture> capture;
    OpenDIA::OrderedRunBlocks ordered_blocks;
    const auto acquire_capture = [&]()
    {
      std::lock_guard<std::mutex> lock(capture_mutex);
      if (!capture) capture = std::make_shared<OpenDIA::RunLogCapture>(std::cout, std::cerr);
      return capture;
    };
    std::vector<std::uint64_t> sizes;
    for (const auto& in : inputs) sizes.push_back(OpenDIA::RunPool::inputSize(in));
    OpenDIA::RunPool::Options pool;
    pool.threads = options.threads;
    pool.parallel_runs = getIntOption_("parallel_runs");
    pool.memory_limit_gb = getDoubleOption_("memory_limit");
    // The memory of one run, measured in the first passes: the cross-run pass sizes its pool from it when its peak lets
    // several runs share the memory, so none of its runs is measured alone (on the benchmark sets its peak is below that
    // of the first passes).
    OpenDIA::RunPool::Options::Measurement run_memory;
    pool.measurement = &run_memory;
    using Say = std::function<void(const std::string&)>;
    // Per-run outputs of a final result: optional features and the candidate evidence.
    const auto writeRun = [&](const std::string& name, OpenDIA::RunResult& result, double seconds, int threads, const Say& say)
    {
      const std::string features_path = out_dir + "/" + name + ".features.tsv";
      if (features_out && !writeFeatures_(features_path, library, result))
      {
        throw Exception::UnableToCreateFile(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, features_path);
      }
      const auto evidence_start = std::chrono::steady_clock::now();
      OpenDIA::writeCandidateEvidence(qpx_dir, library, result);
      say("Candidate evidence: windows=" + std::to_string(result.windows.size()) + " seconds=" +
          std::to_string(std::chrono::duration<double>(std::chrono::steady_clock::now() - evidence_start).count()));
      say("Run complete: " + name + " windows=" + std::to_string(result.windows.size()) + " seconds=" + std::to_string(seconds) +
          " threads=" + std::to_string(threads));
      // Candidate diagnostics have been persisted. Retain only windows consumed by reporting. The search RTs and anchors
      // only serve a later pass of this run: free them.
      std::vector<float>().swap(result.features);
      std::vector<double>().swap(result.rt_correction);
      std::vector<std::pair<std::string, double>>().swap(result.anchors);
      // The IPF indices into the windows change with the windows (the peptidoform report reads the peaks through them).
      OpenDIA::compactWindows(result);
      OpenDIA::compactWindows(result.superseded);
    };
    // One job of a run pool (the first passes, then the cross-run pass): the log block of the job (see above) around
    // @p work(r, threads, say), which returns the job's seconds. @p title(r) heads the block.
    const auto pooled = [&](const std::function<std::string(std::size_t)>& title,
                            const std::function<double(std::size_t, int, const Say&)>& work)
    {
      return [&, title, work](std::size_t r, int threads, bool alone)
      {
        const std::string header = title(r);
        // With other runs at the same time, the log lines of this run (its own and those of libOpenMS on this thread)
        // form a block that is printed whole, in the order in which the runs started.
        const std::size_t sequence = alone ? 0 : ordered_blocks.start();
        std::vector<OpenDIA::RunLogLine> block{{OpenDIA::RunLogLine::Level::INFO, ""}, {OpenDIA::RunLogLine::Level::INFO, header}};
        std::shared_ptr<OpenDIA::RunLogCapture> capture_scope;
        std::unique_ptr<OpenDIA::RunLogCaptureScope> run_log_scope;
        if (!alone)
        {
          capture_scope = acquire_capture();
          run_log_scope = std::make_unique<OpenDIA::RunLogCaptureScope>(block);
        }
        const Say say = [&](const std::string& line)
        {
          if (alone) logLine(line);
          else block.push_back({OpenDIA::RunLogLine::Level::INFO, line});
        };
        // Progress lines (started, finished, failed) are printed now, once, not in the block.
        const auto liveLine = [&](const std::string& line)
        {
          const OpenDIA::SuspendRunLogCapture live;
          logLine(line);
        };
        // Ends the capture first: the block (and the blocks it releases) are printed through the console sinks.
        const auto publish = [&]()
        {
          if (alone) return;
          run_log_scope.reset();
          ordered_blocks.finish(sequence, std::move(block), logLines);
        };
        if (alone)
        {
          // A blank line separates the library steps and each run.
          logLines(block);
        }
        else
        {
          liveLine(header + " started (threads=" + std::to_string(threads) + ")");
        }
        try
        {
          const double seconds = work(r, threads, say);
          if (!alone) liveLine(header + " finished (seconds=" + std::to_string(seconds) + ")");
        }
        catch (const OpenDIA::RunDataError& e)
        {
          if (!alone)
          {
            say("Run failed: " + std::string(e.what()));
            liveLine(header + " failed");
          }
          publish();
          throw;
        }
        catch (...)
        {
          // The job stops. Print what the run logged, but a failure to print must not replace the original error.
          try
          {
            publish();
          }
          catch (...)
          {
          }
          throw;
        }
        publish();
      };
    };
    // A run whose data cannot support the analysis (OpenDIA::RunDataError, for example too few calibration anchors) is
    // skipped. Every other error stops the job.
    //
    // The first raw read of a run writes its spectrum cache. That read keeps few cores busy (timsTOF: 145 s per run with
    // 3.2 of 16 cores busy). After the extraction of a run, its peak memory is over. Then a thread of its own writes the
    // cache of the next run in the start order that did not start, while the run scores. The next run then replays the
    // cache, as a later stage of a run does (same spectra, same order, same results).
    const bool prefetch = options.cache_store && !options.spectrum_cache_dir.empty() && run_count >= 2;
    std::vector<std::size_t> start_order;
    pool.start_order = prefetch ? &start_order : nullptr;
    std::mutex prefetch_mutex;
    std::vector<char> run_started(run_count, 0);
    std::size_t prefetch_next = 0;  // the next position in start_order to examine
    std::vector<std::thread> prefetches;
    const auto joinPrefetches = [&prefetches]()
    {
      for (auto& thread : prefetches)
        if (thread.joinable()) thread.join();
      prefetches.clear();
    };
    // If the pool stops with an error, the threads end before their data.
    struct JoinAtExit
    {
      std::function<void()> join;
      ~JoinAtExit() { join(); }
    } join_at_exit{joinPrefetches};
    const auto prefetchNext = [&](int threads, std::uint64_t cache_bytes)
    {
      std::lock_guard<std::mutex> lock(prefetch_mutex);
      while (prefetch_next < start_order.size() && run_started[start_order[prefetch_next]]) ++prefetch_next;
      if (prefetch_next == start_order.size()) return;
      const std::string path = inputs[start_order[prefetch_next++]];
      const auto store = options.cache_store;
      // All copies come before reserve(): a failed copy then leaves no reservation that no thread fulfils.
      const std::string dir = options.spectrum_cache_dir;
      // The cache of the current run estimates the next one. Without room for it, the next run writes its own cache
      // when it starts, so the prefetch cannot take the space of a required output.
      if (!store->roomForAnother(dir, cache_bytes)) return;
      if (!store->reserve(path)) return;
      try
      {
        prefetches.emplace_back([store, path, dir, threads]() { store->fulfil(path, OpenDIA::RunAnalysis::cacheRun(path, dir, threads)); });
      }
      catch (...)
      {
        // No thread: the run reads the raw file.
        store->fulfil(path, nullptr);
      }
    };
    const auto failures = OpenDIA::RunPool::run(sizes, pool, pooled(
      [&](std::size_t r) { return "Run " + std::to_string(r + 1) + "/" + std::to_string(run_count) + ": " + file_name(r); },
      [&](std::size_t r, int threads, const Say& say)
      {
        if (prefetch)
        {
          // From now on no thread starts a cache of this run: the run writes its own, or waits for the one in progress.
          std::lock_guard<std::mutex> lock(prefetch_mutex);
          run_started[r] = 1;
        }
        const std::string name = stem_(inputs[r]);
        OpenDIA::RunOptions run_options = options;
        run_options.threads = threads;
        if (prefetch) run_options.after_extraction = [&prefetchNext, threads](std::uint64_t cache_bytes) { prefetchNext(threads, cache_bytes); };
        run_options.peakmaps_path = peakmaps_out && !cross_pass ? out_dir + "/" + name + ".xipm" : "";
        // The final steps (IPF, peak maps) run on the final result: after the cross-run RT pass when there is one.
        run_options.ipf.enabled = options.ipf.enabled && !cross_pass;
        run_options.peakmaps_run_id = r;
        run_options.keep_cache = cross_pass;
        const auto run_start = std::chrono::steady_clock::now();
        OpenDIA::RunAnalysis analysis(library, run_options, say);
        OpenDIA::RunResult result = analysis.run(inputs[r]);
        const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - run_start).count();
        OpenDIA::writeCalibrationParquet(result.calibration_result, result.calibration_json, file_name(r),
                                         out_dir + "/" + name + ".calibration.parquet");
        result.calibration_result = {};  // The rows are written: free them.
        // The cross-run RT pass replaces this result. A run without centres keeps it, so its features are kept until then.
        if (!cross_pass) writeRun(name, result, seconds, threads, say);
        // Until then they wait on disk, so that the memory of this run (which the pool sets aside for every waiting run)
        // does not hold them.
        else
        {
          // result.superseded is empty here: only the cross-run pass fills it.
          if (window_spills[r].write(spill_dir, name, result.windows, ".windows"))
          {
            // No change to the IPF indices: read() restores every window at its earlier position before the cross-run
            // pass, and nothing reads the IPF indices before that.
            OpenDIA::compactWindows(result.windows);
            say("Windows: " + std::to_string(window_spills[r].bytes()) + " bytes written");
          }
          else
            say("Windows: kept in memory (" + window_spills[r].reason() + ")");
          if (feature_spills[r].write(spill_dir, name, result.features))
          {
            std::ostringstream size;
            size << std::fixed << std::setprecision(1) << feature_spills[r].bytes() / 1e9;
            say("Feature matrix: " + size.str() + " GB written to " + feature_spills[r].path());
          }
          else
            say("Feature matrix: kept in memory (" + feature_spills[r].reason() + ")");
        }
        slots[r] = std::move(result);
        slot_seconds[r] = seconds;
        return seconds;
      }), logLine);
    // Every run that started took its cache, so all the threads ended.
    joinPrefetches();
    pool.start_order = nullptr;
    capture.reset(); // The console sinks are back for the cross-run steps.
    // The cross-run steps get the analysed runs in input order, whatever order they ran in.
    std::vector<std::size_t> analyzed_index;
    for (std::size_t r = 0; r < run_count; ++r)
    {
      if (!slots[r]) continue;
      analyzed.push_back(inputs[r]);
      analyzed_index.push_back(r);
      run_seconds.push_back(slot_seconds[r]);
      results.push_back(std::move(*slots[r]));
    }
    slots.clear();
    {
      // failed_runs.tsv: one line per skipped run (header only when every run was analyzed), for workflow managers.
      std::ofstream failed_tsv(to_path(out_dir + "/failed_runs.tsv"));
      failed_tsv << "run\tfile\treason\n";
      for (const auto& failure : failures)
      {
        std::string reason = failure.reason;
        std::replace_if(reason.begin(), reason.end(), [](char c) { return c == '\t' || c == '\n' || c == '\r'; }, ' ');
        failed_tsv << failure.run + 1 << '\t' << inputs[failure.run] << '\t' << reason << '\n';
        writeLogWarn_("WARNING: run " + file_name(failure.run) + " failed and is not in the reports: " + failure.reason);
      }
      failed_tsv.close();
      if (!failed_tsv) throw Exception::UnableToCreateFile(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, out_dir + "/failed_runs.tsv");
    }

    if (results.empty())
    {
      writeLogError_("No run could be analyzed. See the warnings above.");
      return UNKNOWN_ERROR;
    }
    if (cross_pass)
    {
      // Cross-run RT pass: every centre comes from the earlier results of all runs, so all are computed before any run
      // is searched again. With one analysed run there is no other run: its result is kept. The runs of this pass run
      // in a run pool as the first passes did.
      std::vector<const OpenDIA::RunResult*> view;
      for (const auto& result : results) view.push_back(&result);
      const auto align_start = std::chrono::steady_clock::now();
      const OpenDIA::CrossRunAligner aligner(library, view);
      logInfo_("");
      logInfo_("Cross-run RT: runs=" + std::to_string(results.size()) + " hits_s=" +
               std::to_string(std::chrono::duration<double>(std::chrono::steady_clock::now() - align_start).count()));
      std::vector<std::uint64_t> cross_sizes;
      for (const std::size_t r : analyzed_index) cross_sizes.push_back(sizes[r]);
      // A cross-run result replaces the earlier result of its run: it keeps no memory beyond what is already held.
      run_memory.kept_kb = 0.0;
      std::uintmax_t largest_spill = 0, largest_windows = 0;
      for (const auto& spill : feature_spills) largest_spill = std::max(largest_spill, spill.bytes());
      // Windows that stayed in memory are already outside the available memory: count only those on disk.
      for (const auto& spill : window_spills)
        if (spill.spilled()) largest_windows = std::max(largest_windows, spill.bytes());
      // Cross-run holds the read-back old matrix and windows, and builds the merged matrix while the new matrix exists.
      const double per_run = 2.0 * static_cast<double>(largest_spill) + static_cast<double>(largest_windows);
      run_memory.transient_kb += per_run / 1024.0;
      {
        std::ostringstream adjustment;
        adjustment << std::fixed << std::setprecision(1) << per_run / 1e9;
        logInfo_("Cross-run memory: + " + adjustment.str() + " GB per run for the feature matrices and the windows");
      }
      const auto cross_header = [&](std::size_t k)
      { return "Cross-run RT pass " + std::to_string(k + 1) + "/" + std::to_string(results.size()) + ": " +
               file_name(analyzed_index[k]); };
      const auto cross_failures = OpenDIA::RunPool::run(cross_sizes, pool, pooled(
        cross_header,
        [&](std::size_t k, int threads, const Say& say)
        {
          const std::string name = stem_(analyzed[k]);
          const auto start = std::chrono::steady_clock::now();
          const OpenDIA::CrossRunRT cross = aligner.forRun(k);
          std::string bins;
          for (std::size_t b = 0; b < cross.bins.size(); ++b)
          {
            const auto& bin = cross.bins[b];
            bins += " bin" + std::to_string(OpenDIA::CrossRunRT::BIN_LOW[b]) + "=" + std::to_string(bin.residuals) + "/" +
                    std::to_string(bin.p50_s) + "/" + std::to_string(bin.quantile_s) + "/" + std::to_string(bin.window_s) +
                    (bin.pooled ? "p" : "");
          }
          say(cross_header(k) + " sources=" + std::to_string(cross.sources) +
              " rejected=" + std::to_string(cross.rejected) + " min_rho=" + std::to_string(cross.min_correlation) +
              " targets=" + std::to_string(cross.targets) + " decoys=" + std::to_string(cross.decoys) + " partners=" +
              std::to_string(cross.partners) + " map_mad_s=" + std::to_string(cross.map_mad_s) + " residual_points=" +
              std::to_string(cross.residual_points) + " residual_p50_s=" + std::to_string(cross.residual_p50_s) +
              " residual_q_s=" + std::to_string(cross.residual_quantile_s) + " fwhm_s=" + std::to_string(cross.fwhm_s) +
              " align_s=" + std::to_string(std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count()) +
              " bins(n/p50/q/window)=" + bins);
          OpenDIA::RunOptions run_options = options;
          run_options.threads = threads;
          run_options.peakmaps_path = peakmaps_out ? out_dir + "/" + name + ".xipm" : "";
          run_options.peakmaps_run_id = analyzed_index[k];
          OpenDIA::RunAnalysis analysis(library, run_options, say);
          window_spills[analyzed_index[k]].read(results[k].windows);
          feature_spills[analyzed_index[k]].read(results[k].features);
          if (!analysis.crossRunPass(analyzed[k], results[k], cross))
            say("Cross-run RT pass " + std::to_string(k + 1) + ": skipped, the earlier result is kept");
          const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
          run_seconds[k] += seconds;
          writeRun(name, results[k], run_seconds[k], threads, say);
          return seconds;
        }), logLine);
      capture.reset();
      if (!cross_failures.empty())
      {
        // crossRunPass keeps the earlier result when its data fail (RunDataError), so a run cannot get here with an
        // incomplete result. Stop rather than report one.
        writeLogError_("Cross-run RT pass failed for " + file_name(analyzed_index[cross_failures.front().run]) +
                       ": " + cross_failures.front().reason);
        return UNKNOWN_ERROR;
      }
    }
    const auto since = [](std::chrono::steady_clock::time_point start)
    { return std::to_string(std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count()); };
    logInfo_("");
    const auto reporting_start = std::chrono::steady_clock::now();
    const auto quantification = OpenDIA::quantify(library, results, reporting);
    for (const auto& warning : quantification.inference_warnings)
      logInfo_("WARNING: entity inference unavailable: " + warning);
    const auto& global_q = quantification.global_precursor_q;
    const std::string quantify_seconds = since(reporting_start);
    const auto qpx_start = std::chrono::steady_clock::now();
    // The QPX dataset and the reports write different files from the same results, so they are written at the same
    // time. Each keeps its own row order. The QPX thread gets the thread share of this thread.
    const int share = SysInfo::ompThreadsOfThisThread();
    auto qpx_future = std::async(std::launch::async, [&, share]
    {
      SysInfo::setOmpThreadsOfThisThread(share);
      OpenDIA::writeQpxDataset(qpx_dir, library, results, quantification, genes, reporting);
      return since(qpx_start);
    });
    const auto reports_start = std::chrono::steady_clock::now();
    OpenDIA::writeReports(out_dir, library, results, quantification, genes, reporting, getStringOption_("report:output_format"));
    if (options.ipf.enabled)
      OpenDIA::IPF::writePeptidoforms(out_dir, library, results, options.ipf, q_cut, getStringOption_("report:output_format"), log_line);
    const std::string reports_seconds = since(reports_start);
    const std::string qpx_seconds = qpx_future.get();
    logInfo_("QPX and reports: seconds=" + since(reporting_start) + " quantify_s=" + quantify_seconds + " qpx_s=" + qpx_seconds +
             " reports_s=" + reports_seconds);

    // Only a kept window of a paired target competes. Absent and discarded precursors keep q = 1 without a competition,
    // so they are excluded before the q cut (with -report:q 1 they would otherwise count).
    const auto competes = [&](const OpenDIA::RunWindow& window)
    {
      return window.precursor < library.precursors.size() && window.score > OpenDIA::CrossFitScorer::NOT_KEPT &&
             !library.precursors[window.precursor].decoy && !library.precursors[window.precursor].unpaired;
    };
    std::vector<bool> competed(library.precursors.size(), false);
    for (const auto& result : results)
      for (const auto& window : result.windows)
        if (competes(window)) competed[window.precursor] = true;
    auto countRunPrecursors = [&](std::size_t run, const OpenDIA::RunResult& result)
    {
      std::vector<bool> seen(library.precursors.size(), false);
      std::size_t count = 0;
      for (const auto& window : result.windows)
      {
        if (!competes(window) || seen[window.precursor] || quantification.runQ(run, window.precursor, window.q_value) > q_cut ||
            (window.precursor >= global_q.size() || global_q[window.precursor] > q_cut)) continue;
        seen[window.precursor] = true;
        ++count;
      }
      return count;
    };
    // Per run: the reports' pass flag (selected inference context and global q-value). Overall: the global q-value.
    const auto countEntities = [&](const std::vector<OpenDIA::QuantifiedEntity>& entities, std::size_t run, double cut, bool global)
    {
      std::size_t count = 0;
      for (const auto& entity : entities)
      {
        if (entity.decoy) continue;
        bool pass = global && entity.global_q_value <= cut;
        if (!global)
        {
          for (const auto& entity_run : entity.runs)
          {
            if (entity_run.run == run && OpenDIA::entityRunPasses(entity, entity_run, cut, reporting))
            {
              pass = true;
              break;
            }
          }
        }
        if (pass) ++count;
      }
      return count;
    };
    logInfo_("");
    logInfo_("Run summaries:");
    double run_total_seconds = 0.0;
    for (std::size_t r = 0; r < results.size(); ++r)
    {
      run_total_seconds += run_seconds[r];
      logInfo_("Run " + file_name(analyzed_index[r]) + " precursors=" + std::to_string(countRunPrecursors(r, results[r])) +
               " peptides=" + std::to_string(countEntities(quantification.peptides, r, reporting.peptide_fdr, false)) +
               " proteins=" + std::to_string(countEntities(quantification.protein_groups, r, reporting.protein_fdr, false)) +
               " seconds=" + std::to_string(run_seconds[r]));
    }
    std::size_t global_targets = 0;
    for (std::uint32_t p = 0; p < library.precursors.size(); ++p)
      if (competed[p] && p < global_q.size() && global_q[p] <= q_cut) ++global_targets;
    logInfo_("");
    logInfo_("Overall: precursors=" + std::to_string(global_targets) + " peptides=" +
             std::to_string(countEntities(quantification.peptides, 0, reporting.peptide_fdr, true)) + " proteins=" +
             std::to_string(countEntities(quantification.protein_groups, 0, reporting.protein_fdr, true)) + " run_seconds=" +
             std::to_string(run_total_seconds));
    if (!failures.empty())
    {
      std::string names;
      for (const auto& failure : failures) names += (names.empty() ? "" : ", ") + file_name(failure.run);
      writeLogWarn_("WARNING: " + std::to_string(failures.size()) + " of " + std::to_string(inputs.size()) +
                    " runs failed and are not in the reports (failed_runs.tsv): " + names);
    }
    std::error_code feature_spill_ec;
    std::filesystem::remove(to_path(feature_spill_dir), feature_spill_ec);
    return EXECUTION_OK;
  }

  /// Every scored window with its features (candidate_row = search feature table row).
  static bool writeFeatures_(const std::string& path, const OpenDIA::AnalysisLibrary& library, const OpenDIA::RunResult& result)
  {
    std::ofstream out(to_path(path));
    out << "candidate_row\tprecursor_id\tis_decoy\tfold\trt_apex";
    for (const auto& n : result.feature_names) out << '\t' << n;
    out << "\tscore\tq_value\tnetwork_score\tnetwork_q_value\n";
    const std::size_t d = result.feature_names.size();
    for (std::size_t i = 0; i < result.windows.size(); ++i)
    {
      const auto& w = result.windows[i];
      const auto& p = library.precursors[w.precursor];
      std::string row = std::to_string(w.candidate) + '\t' + std::string(p.id) + '\t' + (p.decoy ? "1" : "0") + '\t' + std::to_string(p.fold);
      number_(row, w.peak.rt_apex);
      for (std::size_t k = 0; k < d; ++k) number_(row, result.features[i * d + k]);
      number_(row, w.score);
      number_(row, w.q_value);
      number_(row, w.network_score);
      number_(row, w.network_q_value);
      out << row << '\n';
    }
    out.close();
    return static_cast<bool>(out);
  }

};

int main(int argc, const char** argv)
{
  TOPPOpenDIA tool;
  return tool.main(argc, argv);
}
