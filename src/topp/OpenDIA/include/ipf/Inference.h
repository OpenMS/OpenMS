// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

/**
  Statistics of the inference of peptidoforms (IPF, Rosenberger et al. 2017): ion evidence features from extracted
  profiles, the cross-fitted ion model, ion PEPs, the Bayesian hierarchical model and the peptidoform error rates.
  Pure functions: no I/O, no library, deterministic for equal inputs.
*/
namespace OpenMS::OpenDIA::IPF
{
  /// Number of RT bins of an ion or detection profile (the FragmentGrid grid).
  constexpr std::size_t PROFILE_BINS = 32;
  using Profile = std::array<float, PROFILE_BINS>;

  /// Features of one ion at one window, in this order (ionFeatureNames()).
  constexpr std::size_t ION_FEATURES = 8;
  using IonFeatures = std::array<float, ION_FEATURES>;

  /// "coelution", "shape", "apex_shift", "log_area", "area_ratio", "sn", "ppm", "points".
  const std::array<const char*, ION_FEATURES>& ionFeatureNames();

  /**
    @brief Evidence features of one ion profile against the window's detection profile.

    Bins [@p begin, @p end) are inside the peak boundaries (0 <= begin < end <= PROFILE_BINS).
    - coelution: Pearson correlation of ion and detection inside the boundaries (0 if either is constant)
    - shape: largest Pearson correlation over lags -2..2 bins, computed on the overlap of the boundary range
    - apex_shift: |argmax ion - argmax detection| inside the boundaries, in bins (PROFILE_BINS if the ion has no signal)
    - log_area: log10(ion area inside + 1)
    - area_ratio: log10((ion area inside + 1) / (@p detection_fragment_area + 1)), where the caller gives the median
      area of the detection fragments inside the boundaries
    - sn: log10((ion area inside / bins inside + 1) / (ion mean outside + 1)); outside = all other bins (mean 0 if none)
    - ppm: |@p ppm_weighted_sum / @p ppm_weight| (0 if the weight is 0)
    - points: bins inside with intensity > 0
    Non-finite inputs are treated as 0.
  */
  IonFeatures ionFeatures(const Profile& ion, const Profile& detection, std::size_t begin, std::size_t end,
                          double detection_fragment_area, double ppm_weighted_sum, double ppm_weight,
                          std::size_t bins = PROFILE_BINS);

  /**
    @brief Cross-fitted L2-regularized logistic regression of ion labels on standardized features.

    Rows with fold f are scored by the model trained on the training rows of all other folds (folds 0..folds-1).
    Training rows: @p train[i] true. Labels: 1 target ion, 0 null ion. Features are standardized with the mean and
    standard deviation of the training rows of the model (sd 0 -> the feature is ignored). Optimizer: Newton (IRLS)
    with @p l2 on the weights (not the intercept), at most 50 iterations, stop when the largest step is below 1e-8.
    A fold model without both labels among its training rows gives score 0 to its rows.

    @param[in] features Row-major rows x ION_FEATURES.
    @param[in] labels Per row 1 or 0.
    @param[in] train Per row whether the row trains.
    @param[in] fold Per row its fold (< folds).
    @param[in] folds Number of folds (>= 2).
    @param[in] l2 Ridge weight (>= 0).
    @return Per row the linear score (log odds) of the model that did not train on its fold.
    @throws Exception::InvalidParameter On inconsistent sizes, folds < 2 or a fold index >= folds.
  */
  std::vector<double> crossFitIonScores(const std::vector<float>& features, const std::vector<std::uint8_t>& labels,
                                        const std::vector<bool>& train, const std::vector<std::uint8_t>& fold,
                                        std::size_t folds, double l2 = 1.0);

  /**
    @brief PEP of each score against a null sample: OpenMS Math::MultipleTesting pEmp(scores, null), bootstrap pi0
    over lambda 0.10..0.45 step 0.05 (as EntityInference), probit lfdr (adj 1.5, eps 1e-8, truncated, monotone).

    @param[in] scores Scores to get a PEP (target ions).
    @param[in] null Null scores (null ions).
    @return Per score its PEP in [0, 1]. Empty @p scores -> empty. Without null scores or when pi0 cannot be estimated
            every PEP is 1 (no evidence).
  */
  std::vector<double> posteriorErrorProbabilities(const std::vector<double>& scores, const std::vector<double>& null);

  /// One ion's evidence for the Bayesian hierarchical model.
  struct IonEvidence
  {
    std::uint64_t support = 0;  ///< Bit h set if hypothesis h produces the ion.
    double pep = 1.0;           ///< Ion PEP.
  };

  /**
    @brief Posterior probabilities of the hypotheses of one window (IPF Bayesian hierarchical model).

    Priors: P(h0) = @p peakgroup_pep, P(h) = (1 - @p peakgroup_pep) / @p hypotheses.
    Per ion j with PEP p (clipped to [1e-6, 1 - 1e-6]): P(T_j | h) = 1 - p if bit h of the support is set, else p;
    P(T_j | h0) = p. Computed in log space with log-sum-exp.

    @param[in] peakgroup_pep Peak-group PEP in [0, 1] (clipped to [1e-6, 1 - 1e-6]).
    @param[in] hypotheses Number of hypotheses H (1..64).
    @param[in] ions The ion evidence.
    @return H + 1 posteriors: hypotheses 0..H-1, then h0. They sum to 1.
    @throws Exception::InvalidParameter If H is 0 or above 64.
  */
  std::vector<double> posteriors(double peakgroup_pep, std::size_t hypotheses, const std::vector<IonEvidence>& ions);

  /**
    @brief Model-based q-values from PEPs (PyProphet IPF): sort by PEP (ties: input order), q = running mean of the
    sorted PEPs, then made monotone from the end (q_i = min(q_i, q_{i+1})). Returned in input order.
  */
  std::vector<double> qValuesFromPEP(const std::vector<double>& pep);

  /**
    @brief Site probabilities: for each residue position present in @p sites of any hypothesis, the sum of the
    posteriors of the hypotheses that modify it, divided by the sum of the hypothesis posteriors (0 if that is 0).

    @param[in] post Output of posteriors() (H + 1 values).
    @param[in] sites Per hypothesis the modified residue positions (0-based).
    @return (position, probability), sorted by position.
  */
  std::vector<std::pair<std::uint16_t, double>> siteProbabilities(const std::vector<double>& post,
                                                                  const std::vector<std::vector<std::uint16_t>>& sites);
}
