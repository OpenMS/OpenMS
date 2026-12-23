// Copyright (c) 2002-present, OpenMS Team -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Satyam Yadav, Justin Sing $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/config.h>
#include <OpenMS/ML/ONNX/ONNXPredictorBase.h>

#include <string>
#include <vector>

namespace OpenMS
{
  /// @brief Inference engine for PeptDeep collisional cross section prediction.
  class OPENMS_DLLAPI PeptDeepCCSInference
  {
  public:
    /// @brief Constructor initializes the ONNX session with the specified model graph.
    /// @param[in] model_path Absolute or relative path to the PeptDeep CCS ONNX model file.
    /// @param[in] threads The model runs (of at most @p batch_size peptides of one length each) that run at once, each on one thread (default 4).
    /// @param[in] batch_size Maximum number of peptides to process in a single ONNX run (default 500).
    explicit PeptDeepCCSInference(const std::string& model_path, int threads = 4, size_t batch_size = 500);

    /// @brief Destructor
    ~PeptDeepCCSInference();

    /// @brief Predicts CCS values for a batch of peptide sequences.
    /// @param[in] peptides A vector of peptide strings. Supports OpenMS AASequence modification notation (e.g., "PEPTIDEK", "M(Oxidation)PEP").
    /// @param[in] charges A vector of precursor charge states. Must match peptides size.
    /// @return A vector of predicted CCS values (in Å²) corresponding to the input peptides; IMTypes::ccsToOneOverK0()
    ///         converts them to reduced inverse ion mobility (1/K0).
    /// @throws Exception::IllegalArgument if peptides is empty, size constraints fail, or a sequence is chemically invalid.
    /// @throws Exception::InvalidValue if the model's output is not one float32 value per peptide.
    std::vector<float> predictCCS(
      const std::vector<std::string>& peptides,
      const std::vector<float>& charges);

  private:
    ONNXPredictorBase model_;
    size_t batch_size_;
  };
} // namespace OpenMS