// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#pragma once

#include <stdexcept>

namespace OpenMS::OpenDIA
{
  /**
    @brief The data of one run cannot support the analysis: for example too few calibration anchors or too few
    scoring rows.

    A multi-run job skips such a run and records it (analyzeEach). Every other error (an unreadable input, bad options,
    a library that no run can calibrate, a program error) stops the job.
  */
  class RunDataError : public std::runtime_error
  {
  public:
    using std::runtime_error::runtime_error;
  };
}
