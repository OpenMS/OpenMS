// Copyright (c) 2002-present, OpenMS Team -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Satyam Yadav $
// --------------------------------------------------------------------------

#pragma once

#include <string>
#include <vector>
#include <cstdint>
#include <OpenMS/config.h>
#include <OpenMS/ML/ONNX/ONNXPredictorBase.h>
#include <OpenMS/KERNEL/MSSpectrum.h>
#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/CHEMISTRY/EmpiricalFormula.h>

namespace OpenMS {

/// @brief Inference engine for PeptDeep MS2 Fragment Intensity prediction.
///
/// This class parses and tokenizes raw peptide string sequences into structural integer arrays
/// and evaluates them through the ONNX Runtime backend to predict fragment intensities.
class OPENMS_DLLAPI PeptDeepMS2Inference {
public:
    /// @brief Constructor initializes the ONNX session with the specified model graph.
    /// @param[in] model_path Absolute or relative path to the PeptDeep MS2 ONNX model file.
    /// @param[in] threads The model runs (of at most @p batch_size peptides of one length each) that run at once, each on one thread (default 4);
    ///        predictSpectra() decodes as many peptides at once.
    /// @param[in] batch_size Maximum number of peptides to process in a single ONNX run (default 500).
    /// @throws Exception::BaseException if the model file cannot be found or loaded by the runtime.
    explicit PeptDeepMS2Inference(const std::string& model_path, int threads = 4, size_t batch_size = 500);

    /// @brief Destructor
    ~PeptDeepMS2Inference();

    /// @brief Predicts MS2 fragment intensities for a batch of peptide sequences.
    /// @param[in] peptides A vector of peptide strings. Supports OpenMS AASequence modification notation (e.g., "PEPTIDEK", "M(Oxidation)PEP").
    /// @param[in] charges A vector of precursor charge states (must match peptides size).
    /// @param[in] nces A vector of normalized collision energies (must match peptides size).
    /// @param[in] instrument_indices One peptdeep instrument index per peptide. Derive these with
    ///        ML::instrumentIndex() rather than writing literals: the encoding is positional and
    ///        belongs to peptdeep (ML::ALPHAPEPTDEEP_INSTRUMENTS), where 0 is QE and 1 is Lumos.
    ///        Indices outside [0, ML::PEPTDEEP_MAX_INSTRUMENT_NUM) are rejected, because the
    ///        model's OneHot would otherwise answer them with an all-off row.
    /// @return A vector of flattened fragment intensity arrays, one for each peptide.
    ///         Each cleavage position contains eight contiguous AlphaPeptDeep channels in this order:
    ///         [b_z1, b_z2, y_z1, y_z2, b_modloss_z1, b_modloss_z2, y_modloss_z1, y_modloss_z2].
    ///         All channels are returned as the model predicts them: for a precursor of charge 1, the charge 2 channels
    ///         are not ions of the precursor (peptdeep masks them, as predictSpectra() does); see maxFragmentCharge().
    /// @throws Exception::IllegalArgument if peptides is empty, size constraints fail, a sequence is chemically invalid,
    ///         or the model predicts fewer than (length - 1) cleavage positions for a peptide (too long for the model).
    /// @throws Exception::InvalidValue if the model's output does not have this layout: float32, rank 3, a batch
    ///         dimension of the batch's peptides and ION_CHANNELS channels. (A model with another layout is refused
    ///         rather than decoded onto the wrong ions.)
    std::vector<std::vector<float>> predictMS2(
        const std::vector<std::string>& peptides,
        const std::vector<float>& charges,
        const std::vector<float>& nces,
        const std::vector<int64_t>& instrument_indices);

    /**
      @brief Predicts annotated MS2 spectra: the b and y ions of each peptide with their predicted intensities

      Runs predictMS2() and decodes each prediction with toSpectrum() (in parallel, with the constructor's threads).

      @param[in] peptides, charges, nces, instrument_indices As in predictMS2() (one each per peptide), except that the
             charges are integers here.
      @param[in] min_intensity, modloss As in toSpectrum().
      @return One spectrum per peptide, in input order.
      @throws Exception::IllegalArgument as predictMS2(), or if a precursor charge is not positive.
      @throws Exception::InvalidValue as predictMS2().
    */
    std::vector<MSSpectrum> predictSpectra(
        const std::vector<std::string>& peptides,
        const std::vector<int>& charges,
        const std::vector<float>& nces,
        const std::vector<int64_t>& instrument_indices,
        double min_intensity = 0.01,
        bool modloss = false);

    /**
      @brief The annotated MS2 spectrum of a prediction of predictMS2()

      A centroided MS2 spectrum annotated the way TheoreticalSpectrumGenerator annotates its spectra, so that it can be
      used in its place (e.g. with SpectrumAlignment): peaks sorted by m/z, a string data array "IonNames" ("b2+",
      "y6++", ...), an integer data array "Charges", and a precursor with the peptide's m/z and charge. The spectrum's
      name is the peptide with its charge ("PEPTIDEK/2"). The m/z and names are TheoreticalSpectrumGenerator's.

      Its peaks are the b and y ions of charge 1 and, for precursors of charge 2 or more, 2 (peptdeep masks fragment
      charges above the precursor charge), with their predicted intensity relative to the most intense of them (1.0);
      those at or below @p min_intensity are left out. With the defaults these are the predicted ions ProSE exports.

      With @p modloss, the modification neutral losses of the model's modloss channels are added: a fragment containing
      a modification of ML::ALPHAPEPTDEEP_MOD_LOSSES (Phospho on S or T) gets a peak at its m/z minus that loss (H3PO4),
      named like TheoreticalSpectrumGenerator's loss peaks ("y7-H3O4P1+"), and the intensities are relative to the most
      intense of all these peaks. peptdeep itself masks the modloss channels by default (mask_modloss), as do ProSE and
      PeptDeepRescoring, hence the default.

      Use this to decode predictions made once with predictMS2() (e.g. in batches); predictSpectra() is predictMS2()
      followed by this.

      @param[in] peptide The peptide that was predicted.
      @param[in] charge Its precursor charge (positive).
      @param[in] prediction Its prediction by predictMS2(): ION_CHANNELS values per cleavage position.
      @param[in] min_intensity Leave out the fragments at or below this relative intensity (default 0.01; 0 keeps all
             fragments predicted above zero).
      @param[in] modloss Add the modification neutral-loss fragments (default: off, as in peptdeep).
      @throws Exception::IllegalArgument if @p charge is not positive.
      @throws Exception::InvalidValue if @p prediction does not have ION_CHANNELS * (length - 1) values.
    */
    static MSSpectrum toSpectrum(const AASequence& peptide, int charge, const std::vector<float>& prediction,
                                 double min_intensity = 0.01, bool modloss = false);

    /// The values per cleavage position of a prediction of predictMS2(), in this order (Channel)
    static constexpr size_t ION_CHANNELS = 8;
    /// The channels of a cleavage position: [b_z1, b_z2, y_z1, y_z2, b_modloss_z1, b_modloss_z2, y_modloss_z1, y_modloss_z2]
    enum Channel : size_t { B_Z1 = 0, B_Z2 = 1, Y_Z1 = 2, Y_Z2 = 3, B_MODLOSS_Z1 = 4, B_MODLOSS_Z2 = 5, Y_MODLOSS_Z1 = 6, Y_MODLOSS_Z2 = 7 };
    /// The modloss channel of an ion is its channel plus this (e.g. B_Z2 + MODLOSS_OFFSET == B_MODLOSS_Z2)
    static constexpr size_t MODLOSS_OFFSET = B_MODLOSS_Z1 - B_Z1;
    /// ionIndex() of an ion the prediction does not have
    static constexpr size_t NO_ION = static_cast<size_t>(-1);

    /**
      @brief The index into a prediction of predictMS2() of the b or y ion of a peptide

      Cleavage position @c pos (0-based) carries b(pos + 1) and y(length - 1 - pos), with @p channels values each.

      @param[in] length The peptide's length (residues)
      @param[in] type 'b' or 'y'
      @param[in] ordinal The ion's ordinal, 1 to @p length - 1
      @param[in] charge 1 or 2
      @param[in] channels The values per cleavage position (ION_CHANNELS, unless a model has another layout)
      @return The index, NO_ION for another ion type, ordinal or charge
    */
    static size_t ionIndex(size_t length, char type, size_t ordinal, int charge, size_t channels = ION_CHANNELS);

    /**
      @brief The highest fragment charge of a precursor of charge @p precursor_charge that a prediction holds

      The model predicts fragments of charge 1 and 2 for every precursor, but peptdeep masks those of a higher
      charge than the precursor's: a precursor of charge 1 has only fragments of charge 1. Every decoder of a
      prediction takes the fragment charges 1 to this (toSpectrum(), PeptDeepRescoring, PeptDeepLibraryPredictor);
      which of these ions it keeps (e.g. those predicted at 0) is its own choice.

      @return 2 for precursors of charge 2 or more, otherwise 1
    */
    static int maxFragmentCharge(int precursor_charge) { return precursor_charge > 1 ? 2 : 1; }

private:
    /// The modloss (ML::ALPHAPEPTDEEP_MOD_LOSSES) of each b (@p n_terminal) or y ion of @p peptide, by ordinal; nullptr for none
    static std::vector<const EmpiricalFormula*> modLosses_(const AASequence& peptide, bool n_terminal);

    ONNXPredictorBase model_;
    size_t batch_size_;
    int threads_; ///< the constructor's threads: model runs at once, and peptides predictSpectra() decodes at once
};

} // namespace OpenMS