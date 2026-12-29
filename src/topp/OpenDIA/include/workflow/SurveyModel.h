// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------
#pragma once

#include <extraction/Search.h>
#include <workflow/Workflow.h>

#include <cstddef>
#include <cstdint>
#include <functional>
#include <string>
#include <vector>

/// The learned FASTA survey statistic: a logistic score of the stage-2 survey evidence of each precursor.
namespace OpenMS::OpenDIA::SurveyModel
{
  /// Number of stage2Features() values.
  constexpr std::size_t STAGE2_FEATURES = 15;

  /// Evidence of one survey peak against the library intensities (search slots are ascending m/z).
  struct PeakEvidence
  {
    std::size_t fragments = 0;  ///< Library fragments compared (at most 12).
    double cos_apex = 0.0, cos_area = 0.0;  ///< Cosine of the square roots of the library and the apex (area) intensities.
    int top1_apex = 0, top3_apex = 0;  ///< The most intense (3 most intense) library fragments with an apex signal.
  };
  PeakEvidence peakEvidence(const AnalysisLibrary& lib, std::uint32_t pi, const SearchCandidate& c);

  /**
    The STAGE2_FEATURES survey features of library precursor @p pi in one run: co-elution, support share, matched scans,
    apex RT error / @p rt_tolerance_s, FWHM, peaks in window, cos_apex, cos_area, top-3 and top-1 apex, 1/K0 error,
    MS1 M0 area, MS1 M0 apex, MS1 correlation, cosine of M0..M2 with the isotope shape of @p pair_mass.
    @p s1: the best stage-1 peak, @p s2: the stage-2 peak nearest its apex.
  */
  std::vector<float> stage2Features(const AnalysisLibrary& lib, std::uint32_t pi, const SearchPeak& s1, const SearchCandidate& s2,
                                    double rt_tolerance_s, double pair_mass);

  /// Neutral mass of the target precursor of each of the @p pairs pairs, 0 without one. @p pair_of: pair of each library precursor.
  std::vector<double> pairMasses(const AnalysisLibrary& lib, const std::vector<std::size_t>& pair_of, std::size_t pairs);

  /// Logistic regression by Newton steps (L2 @p l2 on the slopes): b[0] intercept, b[1..d] slopes. @p x is n x d (row
  /// major), @p y is 0 or 1. The result does not depend on the thread count.
  std::vector<double> fitLogistic(const std::vector<double>& x, const std::vector<double>& y, std::size_t d, double l2 = 1e-3, int steps = 25);

  /// Pair q-values of the pair competition: winner max(target, decoy), the target wins only above the decoy. q is the
  /// running decoy / target ratio of the winners by decreasing score, made monotone.
  std::vector<double> pairQ(const std::vector<double>& target, const std::vector<double>& decoy);

  /**
    Learned survey statistic. Rows (one per run and precursor with a stage-2 peak, @p precursor the library index) of
    STAGE2_FEATURES features in @p x. @p s1 is the stage-1 score of each row. 2 rounds starting from the stage-1
    score: positives are targets at pair q <= 1 % (their best row), negatives decoys (best row, at most
    max(3 x positives, 200,000), fixed seed), 3 folds by pair, each fold scored by the model of the other two.
    Returns the best probability per precursor (0 without rows). A round in which a fold has no positives or no negatives
    is skipped and ends the learning: the scores of the round before (stage 1 before the first round) are kept.
    @p row_score: if not null, gets the final score of each row.
  */
  std::vector<double> learnedSurvey(const AnalysisLibrary& lib, const std::vector<std::size_t>& pair_of, std::size_t pairs,
                                    const std::vector<std::uint32_t>& precursor, const std::vector<float>& x, const std::vector<float>& s1,
                                    const std::function<void(const std::string&)>& say, std::vector<double>* row_score = nullptr);
}
