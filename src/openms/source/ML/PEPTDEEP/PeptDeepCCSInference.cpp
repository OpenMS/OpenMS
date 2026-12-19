// Copyright (c) 2002-present, OpenMS Team -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Satyam Yadav, Justin Sing $
// --------------------------------------------------------------------------

#include <OpenMS/ML/PEPTDEEP/PeptDeepCCSInference.h>
#include "PeptDeepModelRuns.h"
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/ML/PEPTDEEP/PeptDeepInput.h>
#include <OpenMS/ML/PEPTDEEP/PeptDeepUtils.h>
#include <OpenMS/CHEMISTRY/AASequence.h>

#include <onnxruntime_cxx_api.h>

#include <map>
#include <string>
#include <utility>

namespace OpenMS
{
  PeptDeepCCSInference::PeptDeepCCSInference(const std::string& model_path, int threads, size_t batch_size)
    : model_(model_path, threads), batch_size_(batch_size)
  {
    if (batch_size_ == 0)
    {
      throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Batch size cannot be zero.");
    }
  }

  PeptDeepCCSInference::~PeptDeepCCSInference() = default;

  std::vector<float> PeptDeepCCSInference::predictCCS(
    const std::vector<std::string>& peptides,
    const std::vector<float>& charges)
  {
    if (peptides.empty())
    {
      throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Peptide batch cannot be empty.");
    }
    if (charges.size() != peptides.size())
    {
      throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Peptide and charge input vectors must have the same size.");
    }

    // The peptides in groups of one length, and the model runs of batches of at most batch_size_ of them, side by side
    ML::Internal::PreparedPeptides prepared = ML::Internal::preparePeptides(model_, peptides);
    const ML::Internal::ModelRuns runs(model_, {ML::Internal::InputKind::AA_INDICES, ML::Internal::InputKind::MOD_X,
                                               ML::Internal::InputKind::CHARGES});
    std::vector<float> predictions(prepared.peptides.size(), 0.0f);
    model_.forEachBatch(prepared.groups, batch_size_, [&](const size_t* indices, size_t n)
    {
      const std::vector<size_t> rows = runs.rows(indices, n, batch_size_);
      std::vector<OpenMS::AASequence> chunk_peptides;
      std::vector<float> chunk_charges;
      chunk_peptides.reserve(rows.size());
      chunk_charges.reserve(rows.size());
      for (const size_t i : rows)
      {
        chunk_peptides.push_back(prepared.peptides[i]);
        chunk_charges.push_back(charges[i]);
      }

      ML::PeptDeepInputBatch batch = ML::PeptDeepInputBuilder::buildPrecursorBatch(chunk_peptides, chunk_charges, prepared.config);
      auto output_tensors = runs.run(batch);

      const float* output = ML::Internal::scalarOutputs(output_tensors.front(), rows.size());

      for (size_t j = 0; j < n; ++j)
      {
        predictions[indices[j]] = output[j];
      }
    });

    return predictions;
  }
} // namespace OpenMS