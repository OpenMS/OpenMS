// Copyright (c) 2002-present, OpenMS Team -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Satyam Yadav $
// --------------------------------------------------------------------------

#include <OpenMS/ML/PEPTDEEP/PeptDeepMS2Inference.h>
#include "PeptDeepModelRuns.h"
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/ML/PEPTDEEP/PeptDeepInput.h>
#include <OpenMS/ML/PEPTDEEP/PeptDeepUtils.h>
#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/CHEMISTRY/ResidueModification.h>
#include <OpenMS/CHEMISTRY/TheoreticalSpectrumGenerator.h>
#include <OpenMS/CONCEPT/Types.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/METADATA/Precursor.h>
#include <onnxruntime_cxx_api.h>
#include <array>
#include <exception>
#include <stdexcept>
#include <algorithm>
#include <string>

namespace {
    constexpr float MAX_PREDICTED_INTENSITY = 10.0f; // Cap artifactual spikes from the ONNX model
    constexpr float MIN_INTENSITY_THRESHOLD = 1e-4f; // Floor near-zero noise after normalization
}

namespace OpenMS {

PeptDeepMS2Inference::PeptDeepMS2Inference(const std::string& model_path, int threads, size_t batch_size)
    : model_(model_path, threads), batch_size_(batch_size), threads_(std::max(1, threads))
{
  if (batch_size_ == 0)
  {
    throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Batch size cannot be zero.");
  }
}

PeptDeepMS2Inference::~PeptDeepMS2Inference() = default;

std::vector<std::vector<float>> PeptDeepMS2Inference::predictMS2(
    const std::vector<std::string>& peptides,
    const std::vector<float>& charges,
    const std::vector<float>& nces,
    const std::vector<int64_t>& instrument_indices)
{
    if (peptides.empty()) {
        throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Peptide batch cannot be empty.");
    }
    if (charges.size() != peptides.size() || nces.size() != peptides.size() || instrument_indices.size() != peptides.size()) {
        throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Input vectors must have the same size.");
    }
    ML::validateInstrumentIndices(instrument_indices);

    // The peptides in groups of one length, and the model runs of batches of at most batch_size_ of them, side by side
    ML::Internal::PreparedPeptides prepared = ML::Internal::preparePeptides(model_, peptides);
    const ML::Internal::ModelRuns runs(model_, {ML::Internal::InputKind::AA_INDICES, ML::Internal::InputKind::MOD_X,
                                               ML::Internal::InputKind::CHARGES, ML::Internal::InputKind::NCES,
                                               ML::Internal::InputKind::INSTRUMENTS});
    std::vector<std::vector<float>> predictions(prepared.peptides.size());
    model_.forEachBatch(prepared.groups, batch_size_, [&](const size_t* indices, size_t n)
    {
        std::vector<OpenMS::AASequence> chunk_peptides;
        std::vector<float> chunk_charges, chunk_nces;
        std::vector<int64_t> chunk_instruments;
        chunk_peptides.reserve(n);
        chunk_charges.reserve(n);
        chunk_nces.reserve(n);
        chunk_instruments.reserve(n);
        for (size_t j = 0; j < n; ++j) {
            const size_t original_idx = indices[j];
            chunk_peptides.push_back(prepared.peptides[original_idx]);
            chunk_charges.push_back(charges[original_idx]);
            chunk_nces.push_back(nces[original_idx]);
            chunk_instruments.push_back(instrument_indices[original_idx]);
        }

        ML::PeptDeepInputBatch batch = ML::PeptDeepInputBuilder::buildProductMetaBatch(
            chunk_peptides, chunk_charges, chunk_nces, chunk_instruments, prepared.config);
        const int64_t batch_size_cast = static_cast<int64_t>(batch.batch_size);
        auto output_tensors = runs.run(batch);

        // Output Processing and MS2 Base Peak Normalization
        float* floatarr = ML::Internal::floatOutput(output_tensors.front());
        auto out_shape = output_tensors.front().GetTensorTypeAndShapeInfo().GetShape();

        if (out_shape.size() != 3)
        {
          throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Expected MS2 output tensor to have a rank of 3.", std::to_string(out_shape.size()));
        }

        if (out_shape[0] != batch_size_cast)
        {
          throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "ONNX MS2 output batch dimension mismatch.", std::to_string(out_shape[0]));
        }

        int64_t actual_rows = out_shape[1];
        int64_t num_ions = out_shape.back();
        int64_t elements_per_batch = actual_rows * num_ions;

        // The predictions are decoded with the layout of PeptDeep's MS2 model (ION_CHANNELS channels per cleavage
        // position, see Channel), by predictSpectra() and pyOpenMS alike. A model (model_path) with another layout
        // would have its values attached to the wrong ions, silently, so it is refused here.
        if (num_ions != static_cast<int64_t>(ION_CHANNELS))
        {
          throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
            "The MS2 model predicts " + std::to_string(num_ions) + " values per cleavage position, but PeptDeepMS2Inference "
            "decodes the " + std::to_string(ION_CHANNELS) + " channels of PeptDeep's MS2 model "
            "[b_z1, b_z2, y_z1, y_z2, b_modloss_z1, b_modloss_z2, y_modloss_z1, y_modloss_z2].", std::to_string(num_ions));
        }

        for (size_t j = 0; j < n; ++j) {
            const OpenMS::AASequence& current_seq = chunk_peptides[j];

            size_t parsed_size = current_seq.size();
            if (parsed_size < 1) {
                throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Parsed peptide sequence cannot be empty.");
            }

            int64_t valid_fragments = static_cast<int64_t>(parsed_size) - 1;
            // too few rows would leave the last cleavage positions without a prediction (a shorter result). This
            // depends on the peptide (a model with a fixed number of rows predicts the shorter ones), so it is an
            // IllegalArgument, as a peptide too long for the input is, not an InvalidValue (unusable for any peptide):
            // callers such as ProSE keep the predictions of the other peptides.
            if (actual_rows < valid_fragments)
            {
              throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                "The MS2 model predicts " + std::to_string(actual_rows) + " cleavage positions for a peptide of " +
                std::to_string(parsed_size) + " residues, which has " + std::to_string(valid_fragments) +
                ": the peptide is too long for this model.");
            }

            int64_t start_row = (actual_rows > valid_fragments) ? (actual_rows - valid_fragments) / 2 : 0;

            std::vector<float> intensities;
            intensities.reserve(valid_fragments * num_ions);

            float apex = 0.0f;
            float* batch_floatarr = floatarr + (j * elements_per_batch);

            for (int64_t i = 0; i < valid_fragments; ++i) {
                int64_t row_idx = start_row + i;
                if (row_idx >= actual_rows) break;

                for (int64_t k_ion = 0; k_ion < num_ions; ++k_ion) {
                    float val = batch_floatarr[(row_idx * num_ions) + k_ion];

                    if (val > MAX_PREDICTED_INTENSITY) {
                        val = 0.0f;
                    }
                    intensities.push_back(val < 0.0f ? 0.0f : val);

                    if (val > apex) apex = val;
                }
            }

            if (apex <= 0.0f) apex = 1.0f;
            for (float& val : intensities) {
                val /= apex;
                if (val < MIN_INTENSITY_THRESHOLD) val = 0.0f;
            }

            predictions[indices[j]] = std::move(intensities);
        }
    });

    return predictions;
}

std::vector<MSSpectrum> PeptDeepMS2Inference::predictSpectra(
    const std::vector<std::string>& peptides,
    const std::vector<int>& charges,
    const std::vector<float>& nces,
    const std::vector<int64_t>& instrument_indices,
    double min_intensity,
    bool modloss)
{
    for (const int charge : charges)
    {
        if (charge < 1)
        {
            throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                "Precursor charge " + std::to_string(charge) + " is not positive.");
        }
    }
    const std::vector<float> float_charges(charges.begin(), charges.end());
    const std::vector<std::vector<float>> predictions = predictMS2(peptides, float_charges, nces, instrument_indices);

    // decode the peptides side by side, with as many threads as the model runs (the constructor's threads)
    std::vector<MSSpectrum> spectra(peptides.size());
    std::exception_ptr failure; // exceptions must not leave the parallel region
#pragma omp parallel for schedule(dynamic, 64) num_threads(threads_)
    for (SignedSize i = 0; i < static_cast<SignedSize>(peptides.size()); ++i)
    {
        try
        {
            spectra[i] = toSpectrum(AASequence::fromString(peptides[i]), charges[i], predictions[i], min_intensity, modloss);
        }
        catch (...)
        {
#pragma omp critical (PeptDeepMS2Inference_predictSpectra)
            { if (!failure) { failure = std::current_exception(); } }
        }
    }
    if (failure) { std::rethrow_exception(failure); }
    return spectra;
}

MSSpectrum PeptDeepMS2Inference::toSpectrum(const AASequence& peptide, int charge, const std::vector<float>& prediction,
                                            double min_intensity, bool modloss)
{
    if (charge < 1)
    {
        throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
            "Precursor charge " + std::to_string(charge) + " is not positive.");
    }
    const Size length = peptide.size();
    // a one-residue peptide has no cleavage position: predictMS2() predicts nothing for it, and its spectrum
    // has no fragment peaks (the precursor only), rather than failing the batch of predictSpectra()
    const bool no_cleavage = length == 1 && prediction.empty();
    if (!no_cleavage && (length < 2 || prediction.size() != ION_CHANNELS * (length - 1)))
    {
        throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
            "A prediction of PeptDeep's MS2 model for a peptide of " + std::to_string(length) + " residues has " +
            std::to_string(ION_CHANNELS) + " values per cleavage position (" + std::to_string(ION_CHANNELS * (length > 0 ? length - 1 : 0)) +
            "), as predictMS2() returns it.", std::to_string(prediction.size()));
    }

    // The b and y ions, with m/z and names as TheoreticalSpectrumGenerator makes them (the values ProSE exports): of
    // charge 1 and, for precursors of charge 2 or more, 2 (peptdeep masks fragment charges above the precursor's). One
    // generator per thread: its masses are summed residue by residue, once per peptide.
    thread_local const TheoreticalSpectrumGenerator generator = []() {
        TheoreticalSpectrumGenerator g;
        Param param = g.getParameters();
        param.setValue("add_b_ions", "true");
        param.setValue("add_y_ions", "true");
        param.setValue("add_first_prefix_ion", "true");
        param.setValue("add_metainfo", "true");
        g.setParameters(param);
        return g;
    }();
    const int max_charge = maxFragmentCharge(charge);
    PeakSpectrum theoretical;
    generator.getSpectrum(theoretical, peptide, 1, max_charge);
    const auto& names = theoretical.getStringDataArrays().at(0);
    const auto& ion_charges = theoretical.getIntegerDataArrays().at(0);

    // the modloss of each b and y ion (by ordinal), or none
    const std::vector<const EmpiricalFormula*> b_losses = modloss ? modLosses_(peptide, true) : std::vector<const EmpiricalFormula*>();
    const std::vector<const EmpiricalFormula*> y_losses = modloss ? modLosses_(peptide, false) : std::vector<const EmpiricalFormula*>();

    struct Fragment { double mz; float value; std::string name; int charge; };
    std::vector<Fragment> fragments;
    fragments.reserve(theoretical.size() * (modloss ? 2 : 1));
    for (Size t = 0; t < theoretical.size(); ++t)
    {
        const std::string& name = names[t]; // "b3+", "y12++"
        const char type = name.empty() ? '\0' : name[0];
        if (type != 'b' && type != 'y') { continue; }
        Size ordinal = 0, digits_end = 1;
        for (; digits_end < name.size() && name[digits_end] >= '0' && name[digits_end] <= '9'; ++digits_end)
        {
            ordinal = ordinal * 10 + static_cast<Size>(name[digits_end] - '0');
        }
        if (digits_end != name.size() - static_cast<Size>(ion_charges[t])) { continue; } // not a plain b or y ion
        const Size index = ionIndex(length, type, ordinal, ion_charges[t]);
        if (index == NO_ION) { continue; }

        const double mz = theoretical[t].getMZ();
        fragments.push_back({mz, prediction[index], name, ion_charges[t]});
        // the same ion minus its modification's neutral loss; peptdeep emits none for a fragment without one
        const EmpiricalFormula* loss = modloss ? (type == 'b' ? b_losses : y_losses)[ordinal] : nullptr;
        if (loss != nullptr)
        {
            fragments.push_back({mz - loss->getMonoWeight() / ion_charges[t], prediction[index + MODLOSS_OFFSET],
                                 name.substr(0, digits_end) + "-" + loss->toString() + name.substr(digits_end), ion_charges[t]});
        }
    }

    // relative to the most intense emitted fragment (predictMS2() normalises over all channels, including those not
    // emitted); those at or below min_intensity are left out (as ProSE does, with 0.01)
    float apex = 0.0f;
    for (const Fragment& fragment : fragments) { apex = std::max(apex, fragment.value); }
    std::vector<Fragment> kept;
    kept.reserve(fragments.size());
    if (apex > 0.0f)
    {
        for (Fragment& fragment : fragments)
        {
            const double relative = static_cast<double>(fragment.value) / apex;
            if (!(relative > min_intensity)) { continue; }
            fragment.value = static_cast<float>(relative);
            kept.push_back(std::move(fragment));
        }
    }
    // the generator's peaks are sorted; the loss peaks have to be put in place
    if (modloss) { std::stable_sort(kept.begin(), kept.end(), [](const Fragment& a, const Fragment& b) { return a.mz < b.mz; }); }

    MSSpectrum spectrum;
    spectrum.reserve(kept.size());
    MSSpectrum::StringDataArray ion_names;
    ion_names.setName(Constants::UserParam::IonNames);
    MSSpectrum::IntegerDataArray fragment_charges;
    fragment_charges.setName("Charges");
    for (Fragment& fragment : kept)
    {
        spectrum.emplace_back(fragment.mz, fragment.value);
        ion_names.push_back(std::move(fragment.name));
        fragment_charges.push_back(fragment.charge);
    }
    spectrum.getStringDataArrays().push_back(std::move(ion_names));
    spectrum.getIntegerDataArrays().push_back(std::move(fragment_charges));
    spectrum.setMSLevel(2);
    spectrum.setType(MSSpectrum::SpectrumSettings::SpectrumType::CENTROID);
    spectrum.setName(peptide.toString() + "/" + std::to_string(charge));

    Precursor precursor;
    precursor.setCharge(charge);
    precursor.setMZ(peptide.getMZ(charge, Residue::Full));
    spectrum.getPrecursors().push_back(precursor);
    return spectrum;
}

std::vector<const EmpiricalFormula*> PeptDeepMS2Inference::modLosses_(const AASequence& peptide, bool n_terminal)
{
    // the losses of ML::ALPHAPEPTDEEP_MOD_LOSSES, parsed once
    static const std::vector<EmpiricalFormula> formulas = []() {
        std::vector<EmpiricalFormula> parsed;
        for (const ML::PeptDeepModLoss& entry : ML::ALPHAPEPTDEEP_MOD_LOSSES) { parsed.emplace_back(std::string(entry.loss_formula)); }
        return parsed;
    }();

    // the entry of ML::ALPHAPEPTDEEP_MOD_LOSSES each residue carries, if any
    const size_t length = peptide.size();
    std::vector<int> entry_of(length, -1);
    for (size_t r = 0; r < length; ++r)
    {
        if (!peptide[r].isModified()) { continue; }
        const std::string accession = peptide[r].getModification()->getUniModAccession();
        const char residue = peptide[r].getOneLetterCode()[0];
        for (size_t e = 0; e < ML::ALPHAPEPTDEEP_MOD_LOSSES.size(); ++e)
        {
            if (ML::ALPHAPEPTDEEP_MOD_LOSSES[e].unimod_accession == accession && ML::ALPHAPEPTDEEP_MOD_LOSSES[e].residue == residue)
            {
                entry_of[r] = static_cast<int>(e);
            }
        }
    }

    // a fragment's loss is that of its most important such modification (alphabase's
    // calc_modloss_mass_with_importance): grow the fragment from its terminus, residue by residue
    std::vector<const EmpiricalFormula*> losses(length + 1, nullptr); // by ordinal; [0] and [length] unused
    double best_importance = 0.0;
    const EmpiricalFormula* best = nullptr;
    for (size_t ordinal = 1; ordinal < length; ++ordinal)
    {
        const size_t r = n_terminal ? ordinal - 1 : length - ordinal; // the residue the fragment gains
        if (entry_of[r] >= 0 && ML::ALPHAPEPTDEEP_MOD_LOSSES[entry_of[r]].importance >= best_importance)
        {
            best_importance = ML::ALPHAPEPTDEEP_MOD_LOSSES[entry_of[r]].importance;
            best = &formulas[entry_of[r]];
        }
        losses[ordinal] = best;
    }
    return losses;
}

size_t PeptDeepMS2Inference::ionIndex(size_t length, char type, size_t ordinal, int charge, size_t channels)
{
    if (length < 2 || ordinal < 1 || ordinal >= length || (charge != 1 && charge != 2) || channels < Y_Z2 + 1) {
        return NO_ION;
    }
    // cleavage position pos carries b(pos + 1) and y(length - 1 - pos): the model emits the fragments N- to C-terminal
    if (type == 'b') { return (ordinal - 1) * channels + (charge == 1 ? B_Z1 : B_Z2); }
    if (type == 'y') { return (length - 1 - ordinal) * channels + (charge == 1 ? Y_Z1 : Y_Z2); }
    return NO_ION;
}

} // namespace OpenMS