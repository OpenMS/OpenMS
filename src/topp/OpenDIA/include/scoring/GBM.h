// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#pragma once

#include <scoring/Scorer.h>

#include <cstddef>
#include <cstdint>
#include <functional>
#include <string>
#include <vector>

namespace OpenMS::OpenDIA
{
  /**
    @brief Deterministic histogram gradient boosting for binary logistic loss.

    Features are quantile binned per feature on the training rows (up to max_bins bins, uint8 codes). Trees grow
    leaf-wise up to max_leaf_nodes leaves; a split needs min_samples_leaf rows on each side. Split gain and leaf values
    use gradient and hessian sums with l2 regularisation (sums guarded by a small epsilon). The initial score is the
    weighted log-odds. Boosting stops early when the weighted validation logloss has not improved for `patience`
    rounds (all fitted trees are kept, as in sklearn). Histograms are built in parallel over features; every reduction
    has a fixed order, so the model does not depend on the thread count.
  */
  class HistGBM
  {
  public:
    struct Options
    {
      int max_iter = 300;
      double learning_rate = 0.05;
      int max_leaf_nodes = 31;
      int max_bins = 255;
      std::size_t min_samples_leaf = 20;
      double l2 = 0.0;
      int patience = 10;
      double tolerance = 1e-7;
      int threads = 1;
    };

    struct Node
    {
      int feature = -1;     ///< -1 for a leaf.
      float threshold = 0;  ///< Go left if x < threshold (NaN goes right).
      int left = -1, right = -1;
      double value = 0.0;   ///< Leaf output (shrinkage applied).
    };

    double init = 0.0;

    /// The fitted trees. Only fit() changes them, so the compact copy that predict() uses always agrees with them.
    const std::vector<std::vector<Node>>& trees() const { return trees_; }

    /**
      @brief Fit on rows `train` of the row-major matrix `x` (n x d); rows `valid` drive early stopping (may be empty).
      @param[in] x Row-major feature matrix (n x d).
      @param[in] d Number of features (columns) of `x`.
      @param[in] train Row indices used for training.
      @param[in] valid Row indices used for early stopping (may be empty).
      @param[in] label 1 positive, 0 negative, indexed like `x` rows.
      @param[in] weight Sample weight, indexed like `x` rows.
      @param[in] options Boosting settings.
    */
    void fit(const float* x, std::size_t d, const std::vector<std::uint32_t>& train, const std::vector<std::uint32_t>& valid,
             const std::vector<std::uint8_t>& label, const std::vector<double>& weight, const Options& options);

    /**
      @brief Fit as above with class weights: a row with label 1 has weight `positive_weight`, a row with label 0 has
      weight `negative_weight`. The model is the same as from fit() with a weight vector that holds these values. Several
      models can thus train at the same time on one shared label vector (no per-model weight vector).
    */
    void fit(const float* x, std::size_t d, const std::vector<std::uint32_t>& train, const std::vector<std::uint32_t>& valid,
             const std::vector<std::uint8_t>& label, double positive_weight, double negative_weight, const Options& options);

    /// Raw margin (log-odds) of one row.
    double predict(const float* row) const;

  private:
    std::vector<std::vector<Node>> trees_;
    struct CompactNode
    {
      std::uint8_t feature = 0;
      std::uint8_t split_code = 255;
      std::uint16_t left = 0;
    };
    /// Per feature: the distinct thresholds of the splits on it, then NaN up to 2^k - 1 entries.
    std::vector<std::vector<float>> predict_thresholds_;
    std::vector<std::uint8_t> predict_features_;  ///< The features with splits.
    std::vector<std::uint8_t> predict_steps_;     ///< Per feature with splits: the first step of its search (2^(k-1)).
    std::vector<CompactNode> predict_nodes_;
    std::vector<std::uint32_t> predict_bases_;
    std::vector<std::uint8_t> predict_depths_;
    std::vector<double> predict_values_;

    /// The body of both fit() overloads. weight(r) gives the weight of row r.
    template <class Weight>
    void fitWith_(const float* x, std::size_t d, const std::vector<std::uint32_t>& train, const std::vector<std::uint32_t>& valid,
                  const std::vector<std::uint8_t>& label, const Weight& weight, const Options& options);

    void clearPredictCache();
    /// Builds the compact copy of the trees for d features. Leaves it empty if the trees do not fit the compact nodes.
    void rebuildPredictCache(std::size_t d);
  };

  /**
    @brief The negative rows of one gbmRescore round.

    Each fold has its own GBM, so scores of different folds are not on one scale. The selection is thus inside each
    fold: the top `hard_fraction` (at least one) of the fold's decoy winners by @p score. The result holds every decoy
    row of the selected precursors, in row order. With `hard_fraction` <= 0 the result is all decoy winners.
    @param[in] input Windows (fold, decoy flag and precursor per row).
    @param[in] winners Best row of each precursor (CrossFitScorer::Competition::winners), in row order.
    @param[in] score Current score per row.
    @param[in] hard_fraction Fraction of the decoy winners of each fold to select.
    @param[out] precursors If not null, the number of selected decoy precursors.
  */
  std::vector<std::uint32_t> hardNegatives(const CrossFitScorer::Input& input, const std::vector<std::uint32_t>& winners,
                                           const std::vector<float>& score, double hard_fraction, std::size_t* precursors = nullptr);

  /// A fold with target winners and no target at the q-value cut (foldsWithoutPassingTargets).
  struct FoldWithoutPassingTargets
  {
    std::uint8_t fold = 0;
    bool competed = false; ///< false: the fold has no decoy winner. No q-value is estimated; its q_value stays 1.
    std::size_t target_pair_winners = 0; ///< T_f: the fold's targets in `ranked` (0 if the fold does not compete).
  };

  /**
    @brief The folds that have paired target winners and no target at q <= @p q.

    In a per-fold competition (CrossFitScorer::perFoldCompetition) q = (D + 1) / T, so every q of a fold is at least
    1 / T_f (T_f: the target pair winners of the fold). The bound is reached only when all T_f targets rank above the
    first decoy. Thus a fold with fewer than 1 / @p q target pair winners cannot report a target at q <= @p q. A fold
    with more can still have none, if its targets do not separate from its decoys. A fold without decoy winners does
    not compete (`competed` false): no q-value is estimated for its targets, and their q_value stays 1.
    @param[in] input Windows (fold, decoy and unpaired flags per row).
    @param[in] competition The per-fold competition.
    @param[in] q The q-value cut.
    @return The folds, ascending.
  */
  std::vector<FoldWithoutPassingTargets> foldsWithoutPassingTargets(const CrossFitScorer::Input& input,
                                                                    const CrossFitScorer::Competition& competition, double q);

  /**
    @brief Hard-negative GBM rescoring of CrossFitScorer windows.

    `rounds` rounds (default 5) form one chain. Round k: positives are the target winners at q <= `positive_q`
    (default 0.01) of the paired competition inside each fold (CrossFitScorer::perFoldCompetition) under round k - 1,
    negatives all rows of the top `hard_fraction` decoy precursors of each fold ranked by their winner score
    (hardNegatives). Per fold a HistGBM is trained on the other folds (negatives subsampled to at most 1.5 M, positive
    weight n_neg / n_pos, validation rows by pair_hash % 100 < 10) and scores its fold by the raw margin.

    The number of rounds is fixed in advance (`rounds`). No round is chosen by its target count: such a choice would
    select on the statistic that gives the reported q-values. Only a degenerate round stops the chain at the round
    before: no positives or negatives, or a fold whose model has no split, no training rows, or one score for every
    held-out row. A fold that had targets at q <= positive_q before a round and has none after it (a held-out failure
    of its model) keeps its scores of the round before. The other folds go on. The models are
    cross-fitted (a fold's model never trains on that fold's rows), but the chain is not
    nested: from round 2 on, the labels of the other folds come from models that trained on this fold's rows. Thus a
    fold's model depends on its own decoys through the other folds' labels.

    Finally each precursor keeps its best window. The score is the per-fold decoy tail value of
    CrossFitScorer::tailCompetition (comparable across folds). The q-value comes from perFoldCompetition (inside each
    fold). Thus a row can have a larger score and a larger q-value than a row of another fold: order windows of one
    precursor (one fold) by score, and threshold on q. Only score and q_value are filled.

    The per-fold q has a floor: every q of a fold is at least 1 / T_f (T_f: the target pair winners of the fold). Thus
    a fold needs at least 100 target winners before its own targets can reach q <= 0.01. Each fold has its own floor:
    targets of a large fold can pass while a small fold has none. A warning is logged for each fold that has target
    winners but no target at q <= 0.01 (foldsWithoutPassingTargets).
  */
  CrossFitScorer::Result gbmRescore(const CrossFitScorer::Input& input, const std::vector<float>& score, double hard_fraction,
                                    std::uint64_t seed, int threads, const std::function<void(const std::string&)>& log = {},
                                    int rounds = 3, double positive_q = 0.01);
}
