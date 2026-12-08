// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#pragma once

#include <ipf/Evidence.h>
#include <io/PeakMapExport.h>
#include <workflow/Workflow.h>

#include <functional>
#include <string>

namespace OpenMS::OpenDIA::IPF
{
  /**
    @brief The inference of peptidoforms of one run, after its final scoring pass.

    1. Peak-group PEP of each target precursor's best window: its score against the best-window scores of the decoys
       (posteriorErrorProbabilities()).
    2. Gate: target precursors with an inferable isomer class and a peak-group PEP <= Options::max_peakgroup_pep. Per
       class, windows whose apex lies inside the boundaries of a better-scored window of the same class are dropped
       (alternative library placements of one peak).
    3. One replay of the MS2 spectra (IonGridCollector) extracts, per kept window, the detection fragments, the
       site-determining ions and null ions: ions of the decoy partner's class that no hypothesis of the target class
       produces (at most as many as site-determining ions, at least 8).
    4. Ion features (ionFeatures() on the sampled bins), the cross-fitted ion model (site ions against null ions,
       folds by class key) and the ion PEPs against the null ions.
    5. Per window the posteriors of its hypotheses and of h0 (posteriors()).

    @param[in] say Log callback (one summary line).
  */
  RunInference inferRun(const AnalysisLibrary& library, const RunResult& result, const PeptidoformEnumerator& enumerator,
                        const Options& options, const SpectrumReplay& replay, const std::function<void(const std::string&)>& say);

  /// Library RT whose calibrated run RT is @p run_rt (bisection on the monotone map over [@p lo, @p hi]).
  double libraryRT(const RTMap& map, double run_rt, double lo, double hi);
}
