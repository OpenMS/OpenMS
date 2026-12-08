// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#pragma once

#include <ipf/Evidence.h>

#include <cstddef>
#include <string>
#include <unordered_map>
#include <vector>

namespace OpenMS::OpenDIA::IPF
{
  /**
    @brief Posteriors of one window from its ion PEPs: only ions with PEP <= @p max_ion_pep are evidence (as PyProphet
    IPF, an unobserved ion is not evidence against its hypotheses).
  */
  std::vector<float> windowPosteriors(float peakgroup_pep, const IsomerClass& cls, const std::vector<float>& ion_pep, double max_ion_pep);

  struct CrossRunSummary
  {
    double tolerance = 0.0;        ///< Library-RT tolerance used (0 = no transfer).
    std::size_t tolerance_pairs = 0;  ///< Confident windows that measured it.
    std::size_t links = 0;         ///< Linked window pairs (each counted once).
    std::size_t windows_with_transfer = 0;
    std::size_t transferred_ions = 0;  ///< Ions whose PEP was lowered by transfer.
  };

  /**
    @brief STRIDE-style cross-run evidence transfer. Fills WindowInference::posterior_xrun of every window.

    Windows of one isomer class (same key) in different runs are linked when their library-RT apexes differ by at most
    the tolerance, and the link is unambiguous: the other run has exactly one window of the class within the tolerance,
    and that window has exactly one window of the class within the tolerance in this run. The tolerance is
    Options::align_tolerance when positive, else the 99th percentile of the absolute library-RT deviation from the class
    median of confident windows (peak-group PEP <= 0.01) of classes seen in at least two runs (at least 20 such values;
    else no transfer).

    The evidence of a window is its own ion PEPs; an ion of a linked window with PEP <= Options::transfer_pep replaces
    a larger own PEP. The posteriors are computed again (windowPosteriors()). The peak-group PEP stays the window's own.

    @param[in,out] runs Per run its inference (class keys index @p classes).
    @param[in] classes Isomer class per key (PeptidoformEnumerator::build()).
  */
  CrossRunSummary transferAcrossRuns(std::vector<RunInference*>& runs, const std::unordered_map<std::string, IsomerClass>& classes,
                                     const Options& options);
}
