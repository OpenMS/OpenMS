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
  /// True when the inclusive ppm extraction intervals for two ion centres overlap.
  bool extractionIntervalsOverlap(double a, double b, double ppm);

  /**
    @brief The inference of peptidoforms of one run, after its final scoring pass.

    1. Peak-group PEP of each target precursor's best window: its score against the best-window scores of the decoys
       (posteriorErrorProbabilities()). Transfers of the cross-run RT pass (RunResult::transferred) and their decoy
       partners get a fit of their own (they were scored in that pass). A transfer whose decoy partner scores at least as
       high is not inferred.
    2. Gate: target precursors with an inferable isomer class and a peak-group PEP <= Options::max_peakgroup_pep. Per
       class, windows whose apex lies inside the boundaries of a better-scored window of the same class are dropped
       (alternative library placements of one peak).
    3. One replay of the MS2 spectra (IonGridCollector) extracts, per kept window, the detection fragments, the
       site-determining ions and the class null ions (PeptidoformEnumerator::classNullIons(): ions of the pseudo-reversed
       target sequence that no hypothesis of the class produces; the library decoy is not used). At most
       max(8, number of site-determining ions) are requested; fewer can remain after the exclusion.
    4. Ion features (ionFeatures() on the sampled bins), the cross-fitted ion model (site ions against null ions,
       folds by class key) and the ion PEPs against the null ions. An ion that is also a detection fragment (the library
       placement's own site ions) is scored against the detection profile and median area without that fragment.
    5. Per window the posteriors of its hypotheses and of h0 (posteriors()).

    @param[in] library The analysis library (precursors, sequences, decoy partners)
    @param[in] result The run's final scoring pass (windows, calibration, RunResult::transferred)
    @param[in] enumerator Isomer classes and their ions
    @param[in] options IPF options
    @param[in] replay Replays the run's MS2 spectra into a consumer
    @param[in] say Log callback (one summary line).
  */
  RunInference inferRun(const AnalysisLibrary& library, const RunResult& result, const PeptidoformEnumerator& enumerator,
                        const Options& options, const SpectrumReplay& replay, const std::function<void(const std::string&)>& say);

  /**
    @brief Step 1 of inferRun(): per precursor the peak-group PEP of its best window (NaN: a decoy, no window, or not inferred).

    Native windows: target best-window scores against decoy best-window scores. Transfers of the cross-run RT pass
    (RunResult::transferred) and their decoy partners: a separate fit (the pass has its own scorer and its own TDC). A
    transfer whose decoy partner's best window scores at least as high gets NaN (rejected; as applyTransferQ, a tie goes
    to the decoy), so it is not inferred and cannot donate ion evidence.
    @param[in] library The analysis library (decoy partners)
    @param[in] result The run's windows and RunResult::transferred
    @param[out] rejected_transfers If not null, the number of rejected transfers.
  */
  std::vector<double> peakGroupPEPs(const AnalysisLibrary& library, const RunResult& result, std::size_t* rejected_transfers = nullptr);

  /// Library RT whose calibrated run RT is @p run_rt (bisection on the monotone map over [@p lo, @p hi]).
  double libraryRT(const RTMap& map, double run_rt, double lo, double hi);
}
