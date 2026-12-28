// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------
#pragma once

#include <library/preparation/Assay.h>
#include <OpenMS/CONCEPT/ProgressLogger.h>
#include <map>

namespace OpenMS::OpenDIA::Preparation
{
  struct PredictionOptions
  {
    std::string model_directory;
    int threads{4};
    ProgressLogger::LogType log_type{ProgressLogger::NONE};
  };

  /// Cache-key token for the predicted-decoy fragment-charge cap policy; bump whenever the rule changes.
  inline constexpr const char* DECOY_FRAGMENT_CHARGE_CAP_KEY = "target_by_1pct_v1";

  /// Derive the per-precursor-charge fragment-charge cap from annotated detecting target b/y transitions
  /// with supported charges (1..min(2, max(1, z))). A charge c is allowed when at least 1% of that
  /// precursor charge's counted transitions have charge >= c. Precursor charges with no counted
  /// transitions are omitted so callers fall back via decoyFragmentChargeCap().
  std::map<int, int> libraryFragmentChargeCaps(const Assays& targets);

  /// Resolve the predicted-decoy fragment-charge cap for @p precursor_charge, falling back to
  /// OpenDIA's FASTA rule max(1, min(2, z - 1)) when @p caps has no entry for that charge.
  int decoyFragmentChargeCap(const std::map<int, int>& caps, int precursor_charge);

  /**
    @brief Add pseudo-reversed, independently predicted decoys to a target library.

    Estimates instrument and collision energy from target intensities and maps predicted RT and mobility
    to the target library's scale. Retains the historical annotation exclusions, stable fragment ordering,
    short-assay policy and 80% compound/protein coverage requirement. Decoy fragment charges are limited per precursor
    charge to those of the targets (libraryFragmentChargeCaps(), decoyFragmentChargeCap()).
    No file I/O or analysis state is owned here. Requires WITH_ONNX. Targets are passed by value so callers can transfer their storage with std::move.
  */
  Assays predictDecoys(Assays targets, const PredictionOptions& options = {});
}
