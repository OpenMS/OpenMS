// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#pragma once

#include <exception>

namespace OpenMS::OpenDIA
{
  /**
    @brief Keeps the first exception of an OpenMP loop.

    An exception must not leave an iteration of a parallel loop. Call capture() in the catch block of the iteration, and
    rethrow() after the loop.
  */
  class ParallelError
  {
  public:
    /// Store the exception that is being handled, unless an earlier one is stored. Only valid in a catch block.
    void capture()
    {
#pragma omp critical(OpenDIA_ParallelError)
      if (!error_) error_ = std::current_exception();
    }

    /// Rethrow the stored exception, if any.
    void rethrow() const
    {
      if (error_) std::rethrow_exception(error_);
    }

  private:
    std::exception_ptr error_;
  };
}
