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
    @brief Posteriors of one window from its ion PEPs: only ions with PEP <= @p max_ion_pep and below 1 (1 = not
    measured) are evidence (as PyProphet IPF, an unobserved ion is not evidence against its hypotheses).
  */
  std::vector<float> windowPosteriors(float peakgroup_pep, const IsomerClass& cls, const std::vector<float>& ion_pep, double max_ion_pep);

  /// Number of ions that windowPosteriors() uses as evidence.
  std::uint32_t evidenceCount(const std::vector<float>& ion_pep, double max_ion_pep);

  struct CrossRunSummary
  {
    double tolerance = 0.0;        ///< Library-RT tolerance used (0 = no transfer).
    std::size_t tolerance_pairs = 0;  ///< Confident windows that measured it.
    std::size_t links = 0;         ///< Linked window pairs (each counted once).
    std::size_t windows_with_transfer = 0;  ///< Windows whose evidence set has another run's window.
    std::size_t transferred_ions = 0;  ///< Ions at or below max_ion_pep after, but not before, the cross-run step.
    std::size_t fit_site = 0, fit_null = 0;  ///< Values of the experiment-level PEP fit.
  };

  /**
    @brief STRIDE-style cross-run evidence transfer. Fills WindowInference::posterior_xrun of every window.

    Windows of one isomer class (same key) in different runs are linked when their library-RT apexes differ by at most
    the tolerance, and the link is unambiguous: the other run has exactly one window of the class within the tolerance,
    and that window has exactly one window of the class within the tolerance in this run. The tolerance is
    Options::align_tolerance when positive, else the 99th percentile of the absolute library-RT deviation from the class
    median of confident windows (peak-group PEP <= 0.01) of classes seen in at least two runs (at least 20 such values;
    else no transfer). The automatic tolerance is a distance from the class median, and a link needs the distance
    between two windows. With two runs a deviation is half the distance between the runs, so pairs further apart than
    about the 99th percentile of half that distance do not link. Library RT is the apex mapped back through each run's own
    calibration, so a constant run-to-run offset is not part of the distance. Set Options::align_tolerance to link wider.

    Evidence set of a window: itself (if its ions were measured) and its linked measured windows with a peak-group PEP
    <= Options::transfer_pep. Per site-determining ion and per class null ion, the z-scores of the set
    (WindowInference::site_z, null_z) are combined by Stouffer's method (sum / sqrt(count)). One experiment-level fit
    (posteriorErrorProbabilities() of all combined site z against all combined null z, on at most 2 million values of
    each, evenly spaced in sorted order) gives the ion PEPs, and the posteriors are computed again
    (windowPosteriors()); the peak-group PEP stays the window's own. Windows without an evidence set keep their
    within-run posteriors. With Options::propagate off there are no links: the evidence set is the window itself and
    the same experiment-level fit applies (on U2OS the per-run fit was unstable: 1178 to 7893 windows with a
    posterior >= 0.99 per run).

    Why: the null ions get the same combination as the site ions, so interference that repeats across runs is part of
    the null. On 20 U2OS runs, taking the smallest ion PEP over aligned runs (STRIDE) gave a false localization rate of
    2.2 % at a nominal 1 %, and adding log likelihood ratios over runs (independent runs) gave 11.6 %; within runs it
    was 0.7 %.

    @param[in,out] runs Per run its inference (class keys index @p classes).
    @param[in] classes Isomer class per key (PeptidoformEnumerator::build()).
    @param[in] options IPF options (propagate, align_tolerance, transfer_pep, max_ion_pep, keep_native).
  */
  CrossRunSummary transferAcrossRuns(std::vector<RunInference*>& runs, const std::unordered_map<std::string, IsomerClass>& classes,
                                     const Options& options);
}
