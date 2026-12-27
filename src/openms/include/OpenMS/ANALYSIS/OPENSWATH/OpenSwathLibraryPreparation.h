// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/CONCEPT/ProgressLogger.h>
#include <OpenMS/FORMAT/FileTypes.h>
#include <OpenMS/DATASTRUCTURES/Param.h>
#include <OpenMS/KERNEL/StandardTypes.h>
#include <OpenMS/config.h>

#include <string>
#include <utility>
#include <vector>

namespace OpenMS
{
  /**
    @brief Shared spectral-library preparation helper for OpenSWATH-family workflows.

    This helper centralizes the file-format-aware spectral library preparation
    steps that historically lived directly inside TOPP front-ends:

      - prepared-library normalization to PQP
      - assay generation / preparation
      - decoy generation
      - empirical-library preparation for full DIA workflows

    The implementation mirrors the existing TOPP behavior, including the
    lightweight TSV/PQP/OSWPQ path where possible and the heavy TraML path when
    required.

    @ingroup TargetedQuantitation
  */
  class OPENMS_DLLAPI OpenSwathLibraryPreparation
  {
  public:
    struct OPENMS_DLLAPI LibraryStats
    {
      Size protein_count = 0;
      Size compound_count = 0;
      Size transition_count = 0;
      Size decoy_transition_count = 0;
      Size identifying_transition_count = 0;

      bool hasDecoys() const
      {
        return decoy_transition_count > 0;
      }

      bool hasIdentifyingTransitions() const
      {
        return identifying_transition_count > 0;
      }
    };

    struct OPENMS_DLLAPI AssayGeneratorParameters
    {
      Int min_transitions = 6;
      Int max_transitions = 6;
      std::vector<std::string> allowed_fragment_types{"b", "y"};
      std::vector<size_t> allowed_fragment_charges{1, 2, 3, 4};
      bool enable_detection_specific_losses = false;
      bool enable_detection_unspecific_losses = false;

      double precursor_mz_threshold = 0.025;
      double precursor_lower_mz_limit = 400.0;
      double precursor_upper_mz_limit = 1200.0;
      double product_mz_threshold = 0.025;
      double product_lower_mz_limit = 350.0;
      double product_upper_mz_limit = 2000.0;
      std::vector<std::pair<double, double>> swathes;

      bool enable_ipf = false;
      size_t max_num_alternative_localizations = 10000;
      bool enable_identification_ms2_precursors = true;
      bool enable_identification_specific_losses = true;
      bool enable_identification_unspecific_losses = false;
      bool enable_swath_specifity = false;
      bool disable_decoy_transitions = false;
      int ipf_decoy_seed = 1;
      bool test_mode = false;
      std::string unimod_file;
      bool reuse_existing_modifications_db = false;
    };

    struct OPENMS_DLLAPI PredictedLibraryParameters
    {
      std::string enzyme;
      Size missed_cleavages{};
      Size min_peptide_length{};
      Size max_peptide_length{};
      std::vector<Int> precursor_charges;
      std::vector<std::string> fixed_modifications;
      std::vector<std::string> variable_modifications;
      Size max_variable_modifications{};
      bool clip_nterm_methionine{};
      Size prediction_batch_size{};
      Int inference_threads{};
      double nce{};
      Int instrument_index{};
      bool predict_ccs{};
      std::string rt_model_path;
      std::string ccs_model_path;
      std::string ms2_model_path;
    };

    struct OPENMS_DLLAPI DecoyGeneratorParameters
    {
      std::string method = "shuffle";
      std::string decoy_tag = "DECOY_";
      double min_decoy_fraction = 0.8;
      double aim_decoy_fraction = 1.0;
      Int shuffle_max_attempts = 30;
      double shuffle_sequence_identity_threshold = 0.5;
      double shift_precursor_mz_shift = 0.0;
      double shift_product_mz_shift = 20.0;
      double product_mz_threshold = 0.025;
      std::vector<std::string> allowed_fragment_types{"b", "y"};
      std::vector<size_t> allowed_fragment_charges{1, 2, 3, 4};
      bool enable_detection_specific_losses = false;
      bool enable_detection_unspecific_losses = false;
      bool switch_kr = true;
      bool separate = false;
      /// Shuffle RNG seed: 1 gives reproducible decoys, -1 uses the current time.
      Int shuffle_seed = 1;

      /**
        @brief Give each decoy its own PeptDeep prediction instead of its target's assay.

        Without it, a decoy keeps its target's fragment annotations and library intensities
        (only the m/z values move to the decoy sequence) and its target's RT and ion mobility.
        With it, the decoy sequence is predicted like a target: RT, ion mobility (when the
        targets carry one) and MS2, and its own most intense b/y fragments are kept, as many
        as its target has, inside the targets' fragment m/z range. Decoys then match
        background signal at the targets' rate (entrapment-calibrated in RESULT_DECOYGEN).

        Requires an OpenMS build with WITH_ONNX; ignored by the "shift" method.
      */
      bool predict_decoys = false;
      /// Collision energy for decoy prediction; < 0 estimates it from the target library.
      double predict_nce = -1.0;
      /// PeptDeep instrument name for decoy prediction; empty estimates it from the target library.
      std::string predict_instrument;
      /// Directory holding peptdeep_{rt,ms2,ccs}_dynamic.onnx; empty uses the installed models.
      std::string predict_model_directory;
      /// Threads of the decoy predictor.
      Int predict_threads = 4;
      /**
        @brief Keep a predicted decoy that has fewer usable fragments than its target.

        By default such a decoy is dropped, so its target competes without one (8.4 % of a 442k-precursor timsTOF
        library). With this set it keeps all of its usable fragments instead (at least one), as DIALibGen does
        for its own decoys. A decoy with no usable fragment is still dropped.
      */
      bool predict_keep_short = false;
    };

    OpenSwathLibraryPreparation();

    void setLogType(ProgressLogger::LogType log_type);

    ProgressLogger::LogType getLogType() const;

    /// Ensure the requested Unimod source is loaded before modified sequences are parsed.
    void ensureUnimodLoaded(const AssayGeneratorParameters& parameters) const;

    /// Normalize a prepared library into internal PQP format.
    LibraryStats normalizeLibraryToPQP(const std::string& input_file,
                                       FileTypes::Type input_type,
                                       const std::string& output_pqp,
                                       const Param& reader_parameters = Param()) const;

    /// Run assay generation / preparation and write the requested output format.
    LibraryStats prepareAssays(const std::string& input_file,
                               FileTypes::Type input_type,
                               const std::string& output_file,
                               FileTypes::Type output_type,
                               const AssayGeneratorParameters& parameters,
                               const Param& reader_parameters = Param()) const;

    /// Run decoy generation and write the requested output format.
    LibraryStats generateDecoys(const std::string& input_file,
                                FileTypes::Type input_type,
                                const std::string& output_file,
                                FileTypes::Type output_type,
                                const DecoyGeneratorParameters& parameters,
                                const Param& reader_parameters = Param()) const;

    /**
     * @brief Prepare an empirical library by running assay generation and decoy generation into a final PQP.
     *
     * @param[in] input_file Input transition library file.
     * @param[in] input_type File type of the input transition library.
     * @param[in] output_pqp Output path for the prepared target/decoy PQP library.
     * @param[in] assay_parameters Assay-generation parameters applied before decoy generation.
     * @param[in] decoy_parameters Decoy-generation parameters used for the prepared assays.
     * @param[in] reader_parameters Optional parameters passed to the transition-library reader.
     * @param[in] scratch_directory Optional directory for the temporary assay-preparation file. The
     *        intermediate gets a unique per-invocation file name, so concurrent callers can share this
     *        directory without sharing or overwriting the same intermediate. No subdirectory is created,
     *        which keeps paths short on Windows. The file is removed on both success and failure. When
     *        empty, a fresh system temporary directory is used.
     */
    LibraryStats prepareEmpiricalLibraryToPQP(const std::string& input_file,
                                              FileTypes::Type input_type,
                                              const std::string& output_pqp,
                                              const AssayGeneratorParameters& assay_parameters,
                                              const DecoyGeneratorParameters& decoy_parameters,
                                              const Param& reader_parameters = Param(),
                                              const std::string& scratch_directory = "") const;

    /**
     * @brief Build a prepared target/decoy PQP directly from FASTA using native PeptDeep prediction.
     *
     * FASTA entries whose identifier starts with @p decoy_parameters.decoy_tag, or carries a
     * decoy affix detected by DecoyHelper::findDecoyString, are skipped.
     *
     * Prediction batches are spilled to disk; global UIS/decoy generation still materializes the library.
     * @param[in] input_fasta FASTA file to digest and predict.
     * @param[in] output_pqp Prepared target/decoy library.
     * @param[in] assay_parameters Assay filtering and UIS settings.
     * @param[in] decoy_parameters Decoy generation settings.
     * @param[in] prediction_parameters Digestion and prediction settings (charges must be unique).
     * @param[in] scratch_directory Directory for temporary prediction batches; empty uses the system
     * temporary directory. Scratch files are removed on success and failure.
     *
     * The method remains available in non-ONNX builds but throws Exception::Precondition when called.
     */
    LibraryStats preparePredictedLibraryToPQP(
      const std::string& input_fasta,
      const std::string& output_pqp,
      const AssayGeneratorParameters& assay_parameters,
      const DecoyGeneratorParameters& decoy_parameters,
      const PredictedLibraryParameters& prediction_parameters,
      const std::string& scratch_directory = "") const;

  private:
    ProgressLogger::LogType log_type_ = ProgressLogger::CMD;
  };
} // namespace OpenMS
