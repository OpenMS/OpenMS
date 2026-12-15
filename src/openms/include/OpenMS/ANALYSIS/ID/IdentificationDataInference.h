// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------
#pragma once

#include <OpenMS/DATASTRUCTURES/Param.h>
#include <OpenMS/METADATA/ID/IdentificationData.h>
#include <set>

namespace OpenMS
{
/**
  @brief Protein inference over explicitly selected owning runs without editing their search evidence.

  The bridge materializes temporary peptide values, normalizes explicitly declared PEP/PP
  scores to posterior probabilities and calls BasicProteinInferenceAlgorithm once across
  all selected runs. Protein/group results and run-level input provenance are retained.
  The original matches and their search evidence remain unchanged. Repeated peptidoforms
  must map to the same proteins (sequence evidence) across inputs; conflicting mappings
  are rejected. Proteins are identified by database path and accession, so input runs that
  name different versions of a database are rejected as well (a database without a version
  agrees with any). This is an in-memory algorithm.
  @ingroup Analysis_ID
*/
class OPENMS_DLLAPI IdentificationDataInference
{
public:
  enum class ProbabilityType
  {
    POSTERIOR_ERROR_PROBABILITY,
    POSTERIOR_PROBABILITY
  };
  struct OPENMS_DLLAPI Input
  {
    std::string run_uuid;
    IdentificationData::ScoreId score;
    ProbabilityType probability = ProbabilityType::POSTERIOR_ERROR_PROBABILITY;
  };
  /// Returns a result; the caller decides whether to attach or replace existing inference.
  static IdentificationData::InferenceResult
  infer(const IdentificationData& data, const std::vector<Input>& inputs, const std::string& identifier, const Param& parameters);
  static IdentificationData::InferenceResult infer(const IdentificationData& data, const std::vector<Input>& inputs, const std::string& identifier);
  /// Keep selected qualified proteins and drop any group that loses a member.
  static void retainProteins(IdentificationData::InferenceResult& result, const std::set<IdentificationData::QualifiedAccession>& retained);
};
} // namespace OpenMS
