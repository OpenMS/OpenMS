// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------

#pragma once

// PRIVATE OpenMS-internal header of the PeptDeep predictors (source/ML/PEPTDEEP only): like ONNXEnvironment.h, not
// installed, so that the ONNX Runtime types do not leak into the public API.

#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/ML/ONNX/ONNXPredictorBase.h>
#include <OpenMS/ML/PEPTDEEP/PeptDeepInput.h>
#include <OpenMS/ML/PEPTDEEP/PeptDeepUtils.h>
#include <onnxruntime_cxx_api.h>

#include <algorithm>
#include <map>
#include <string>
#include <vector>

namespace OpenMS::ML::Internal
{
  /// The peptides of a prediction, parsed, and their groups: the peptides of one model run each have one length
  struct PreparedPeptides
  {
    std::vector<AASequence> peptides;
    PeptDeepInputConfig config;
    /// Indices into @p peptides: of equal encoded length (sequence and terminal tokens) for a model with a dynamic
    /// sequence length, in order of length; all in one group for a model with a fixed one
    std::vector<std::vector<size_t>> groups;
  };

  /// Validates and parses @p peptides for @p model (whose first input's shape tells a fixed sequence length) and
  /// groups them by length
  inline PreparedPeptides preparePeptides(const ONNXPredictorBase& model, const std::vector<std::string>& peptides)
  {
    PreparedPeptides prepared;
    prepared.peptides.reserve(peptides.size());
    for (const std::string& peptide : peptides)
    {
      validatePeptide(peptide);
      prepared.peptides.push_back(AASequence::fromString(peptide));
    }
    const std::vector<int64_t> input_shape = model.getInputShape(0);
    if (input_shape.size() >= 2 && input_shape[1] > 0)
    {
      prepared.config.fixed_sequence_length = static_cast<size_t>(input_shape[1]);
    }
    if (prepared.config.fixed_sequence_length > 0)
    {
      prepared.groups.emplace_back(prepared.peptides.size());
      for (size_t i = 0; i < prepared.peptides.size(); ++i) { prepared.groups.back()[i] = i; }
    }
    else
    {
      std::map<size_t, std::vector<size_t>> by_encoded_length;
      for (size_t i = 0; i < prepared.peptides.size(); ++i) { by_encoded_length[prepared.peptides[i].size() + 2].push_back(i); }
      for (auto& [length, indices] : by_encoded_length) { prepared.groups.push_back(std::move(indices)); }
    }
    return prepared;
  }

  /// The inputs of a PeptDeep model, by name
  /**
    @brief The float32 values of the model output @p output, after checking that they are float32

    A model given by path may have the expected output shape but another element type (e.g. float16);
    GetTensorMutableData<float>() does not check that, so its values would be misread.
    @throws Exception::InvalidValue for another element type
  */
  inline float* floatOutput(Ort::Value& output)
  {
    const ONNXTensorElementDataType type = output.GetTensorTypeAndShapeInfo().GetElementType();
    if (type != ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT)
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
        "The model's output has ONNX element type " + std::to_string(static_cast<int>(type)) +
        ", but the PeptDeep predictors read float32 (type " + std::to_string(static_cast<int>(ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT)) + ").",
        std::to_string(static_cast<int>(type)));
    }
    return output.GetTensorMutableData<float>();
  }

  /**
    @brief The values of a scalar predictor's output (RT, CCS): one float32 per peptide of the batch

    @throws Exception::InvalidValue unless @p output is float32 of shape [n] or [n, 1] -- a model with another output
    (e.g. a constant, or several values per peptide) would otherwise be read past its end or attach one peptide's values
    to the next
  */
  inline const float* scalarOutputs(Ort::Value& output, size_t n)
  {
    const float* values = floatOutput(output);
    const std::vector<int64_t> shape = output.GetTensorTypeAndShapeInfo().GetShape();
    const bool per_peptide = (shape.size() == 1 || (shape.size() == 2 && shape[1] == 1)) && shape[0] == static_cast<int64_t>(n);
    if (!per_peptide)
    {
      std::string dims;
      for (const int64_t d : shape) { dims += (dims.empty() ? "" : ", ") + std::to_string(d); }
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
        "The model's output has shape [" + dims + "] for a batch of " + std::to_string(n) +
        " peptides; a PeptDeep RT or CCS model predicts one value per peptide (shape [" + std::to_string(n) + "] or [" +
        std::to_string(n) + ", 1]).", "[" + dims + "]");
    }
    return values;
  }

  enum class InputKind { AA_INDICES, MOD_X, CHARGES, NCES, INSTRUMENTS };

  /**
    @brief The runs of a model on batches of peptides: its inputs resolved once (by name; an input the predictor does
    not support is an error), then tensors of a PeptDeepInputBatch per run

    run() may be called concurrently (ONNXPredictorBase::forEachBatch()).
  */
  class ModelRuns
  {
  public:
    /// @throws Exception::IllegalArgument if @p model has an input that is not of @p supported
    ModelRuns(ONNXPredictorBase& model, const std::vector<InputKind>& supported) :
      model_(model),
      input_names_(model.getInputNames()),
      output_name_(model.session().GetOutputNameAllocated(0, allocator_))
    {
      static const std::vector<std::pair<std::string, InputKind>> names = {
        {"aa_indices", InputKind::AA_INDICES}, {"input_sequences", InputKind::AA_INDICES}, {"mod_x", InputKind::MOD_X},
        {"charges", InputKind::CHARGES}, {"charge", InputKind::CHARGES}, {"nces", InputKind::NCES}, {"nce", InputKind::NCES},
        {"instrument_indices", InputKind::INSTRUMENTS}, {"instrument", InputKind::INSTRUMENTS}};
      for (const std::string& name : input_names_)
      {
        const auto found = std::find_if(names.begin(), names.end(), [&name](const auto& n) { return n.first == name; });
        if (found == names.end() || std::find(supported.begin(), supported.end(), found->second) == supported.end())
        {
          throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Unknown ONNX input: " + name);
        }
        kinds_.push_back(found->second);
        input_name_ptrs_.push_back(name.c_str());
      }
      for (size_t i = 0; i < input_names_.size(); ++i)
      {
        const std::vector<int64_t> shape = model.getInputShape(i);
        if (!shape.empty() && shape[0] > 0) { dynamic_batch_ = false; }
      }
    }

    /**
      @brief The rows of the model run for the peptides @p indices (@p n of them, at most @p batch_size)

      ONNX Runtime takes another kernel for a run of one row: an RT or CCS prediction of a peptide alone differs in the
      last bits from the same peptide in a run of two or more. So a single peptide runs as two copies of itself, if the
      model accepts any batch size (no fixed batch dimension) and @p batch_size allows two rows. The caller keeps the
      predictions of the first @p n rows. Then a prediction does not depend on the other peptides of its batch.
    */
    std::vector<size_t> rows(const size_t* indices, size_t n, size_t batch_size) const
    {
      std::vector<size_t> r(indices, indices + n);
      if (n == 1 && batch_size >= 2 && dynamic_batch_) { r.push_back(indices[0]); }
      return r;
    }

    /// Runs the model on @p batch (its buffers are the input tensors' memory); returns the output tensors
    std::vector<Ort::Value> run(PeptDeepInputBatch& batch) const
    {
      const int64_t n = static_cast<int64_t>(batch.batch_size);
      const int64_t length = static_cast<int64_t>(batch.sequence_length);
      const Ort::MemoryInfo& memory = model_.memoryInfo();
      std::vector<Ort::Value> inputs;
      inputs.reserve(kinds_.size());
      for (const InputKind kind : kinds_)
      {
        switch (kind)
        {
          case InputKind::AA_INDICES:
          {
            const int64_t shape[] = {n, length};
            inputs.push_back(Ort::Value::CreateTensor<int64_t>(memory, batch.aa_indices.data(), batch.aa_indices.size(), shape, 2));
            break;
          }
          case InputKind::MOD_X:
          {
            const int64_t shape[] = {n, length, static_cast<int64_t>(PEPTDEEP_MOD_ELEMENTS)};
            inputs.push_back(Ort::Value::CreateTensor<float>(memory, batch.mod_x.data(), batch.mod_x.size(), shape, 3));
            break;
          }
          case InputKind::CHARGES:
          {
            const int64_t shape[] = {n, 1};
            inputs.push_back(Ort::Value::CreateTensor<float>(memory, batch.charges.data(), batch.charges.size(), shape, 2));
            break;
          }
          case InputKind::NCES:
          {
            const int64_t shape[] = {n, 1};
            inputs.push_back(Ort::Value::CreateTensor<float>(memory, batch.nces.data(), batch.nces.size(), shape, 2));
            break;
          }
          case InputKind::INSTRUMENTS:
          {
            const int64_t shape[] = {n};
            inputs.push_back(Ort::Value::CreateTensor<int64_t>(memory, batch.instrument_indices.data(), batch.instrument_indices.size(), shape, 1));
            break;
          }
        }
      }
      const char* output_names[] = {output_name_.get()};
      return model_.session().Run(Ort::RunOptions{nullptr}, input_name_ptrs_.data(), inputs.data(), inputs.size(), output_names, 1);
    }

  private:
    ONNXPredictorBase& model_;
    std::vector<std::string> input_names_;
    std::vector<const char*> input_name_ptrs_;
    std::vector<InputKind> kinds_;
    bool dynamic_batch_ = true; ///< no input has a fixed batch dimension
    Ort::AllocatorWithDefaultOptions allocator_;
    Ort::AllocatedStringPtr output_name_;
  };
} // namespace OpenMS::ML::Internal
