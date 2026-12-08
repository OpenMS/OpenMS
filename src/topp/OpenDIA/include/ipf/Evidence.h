// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#pragma once

#include <ipf/Peptidoforms.h>

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

/**
  Settings and per-run results of the inference of peptidoforms. Kept free of workflow types so that RunResult can hold
  the results. Storage is per inferred window only: the class key, one PEP per site-determining ion and the posteriors.
  Hypothesis sequences and ion m/z are not stored; PeptidoformEnumerator::build() gives them again from the key's
  precursor.
*/
namespace OpenMS::OpenDIA::IPF
{
  struct Options
  {
    bool enabled = false;
    PeptidoformOptions peptidoforms;
    /// Only windows with a peak-group PEP at or below this are inferred (others are not reported).
    double max_peakgroup_pep = 0.7;
    /// Ions with a larger PEP are not evidence (for or against) in the hypothesis posteriors (PyProphet IPF default).
    double max_ion_pep = 0.6;
    double grid_half_width_s = 15.0;  ///< At least; wider peaks get 0.75 x their width (and at least both apex-to-boundary distances).
    double extraction_ppm = 0.0;      ///< 0 = the run's calibrated fragment tolerance (10 ppm without one).
    std::size_t folds = 3;            ///< Cross-fit folds of the ion model (by isomer class).
    double l2 = 1.0;                  ///< Ridge weight of the ion model.
    /// Cross-run evidence transfer (STRIDE): ions of aligned windows of other runs add to a window's evidence.
    bool propagate = true;
    /// Only aligned windows with a peak-group PEP at or below this share their ion evidence.
    double transfer_pep = 0.5;
    /// After the cross-run step an ion keeps its within-run PEP when that is smaller. Off: on U2OS this added
    /// sparse peptidoforms and raised the decoy-site FLR (0.29% to 0.50%) with no completeness gain.
    bool keep_native = false;
    /// Reported rows: peptidoforms with a PEP at or below this (PyProphet export default 0.4: one row per window at most).
    double max_report_pep = 0.4;
    double align_tolerance = 0.0;     ///< Library-RT units; 0 = auto (99th percentile of the across-run deviation).
    /// Treat a mobility array whose unit is not CCS as 1/K0 (RunOptions::im_array_as_vssc, set by the workflow).
    bool im_array_as_vssc = false;
  };

  /// One inferred window of a run.
  struct WindowInference
  {
    std::uint32_t precursor = 0;    ///< Library precursor (the scored one).
    std::uint32_t window = 0;       ///< RunResult::windows index.
    std::uint32_t isomer_class = 0; ///< Index in RunInference::class_keys.
    float peakgroup_pep = 1.0f;
    float rt_apex = 0.0f;           ///< Run RT (s).
    float library_rt = 0.0f;        ///< Apex mapped back to library RT (cross-run alignment).
    std::vector<float> ion_pep;     ///< Per class ion (IsomerClass::ions order); 1 = no evidence.
    bool measured = false;          ///< The ions were extracted and scored (false: too few sampled bins, or no ions).
    /// z-scores of the site-determining ions and of the class null ions (PeptidoformEnumerator::classNullIons()) against
    /// the run's null ion scores; empty when not measured.
    std::vector<float> site_z, null_z;
    std::vector<float> posterior;   ///< Hypotheses 0..H-1, then h0 (within-run evidence).
    std::vector<float> posterior_xrun; ///< After cross-run transfer (empty when not computed).
    std::uint32_t ions_used_xrun = 0;  ///< Ions that are evidence in posterior_xrun (set with it).
  };

  struct RunInference
  {
    std::vector<std::string> class_keys;      ///< Distinct isomer class keys of this run.
    std::vector<std::uint32_t> class_precursor; ///< Per class, a library precursor that builds it.
    std::vector<WindowInference> windows;
    std::size_t target_ions = 0, null_ions = 0;
  };
}
