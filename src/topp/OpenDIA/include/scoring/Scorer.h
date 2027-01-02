// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#pragma once

#include <cstddef>
#include <cstdint>
#include <functional>
#include <string>
#include <vector>

namespace OpenMS::OpenDIA
{
  /**
    @brief Small network whose output is scored by a decoy-whitened linear readout.

    For a standardised feature vector z (dimension d) the embedding is h = [z, tanh(W2 relu(W1 z + b1) + b2)] with
    `hidden` and `embed` units. For positive rows P and negative rows N the readout is
    w = (S_N + lambda I)^-1 (mu_P - mu_N), with S_N the sample covariance of the negatives, and its objective
    obj = (mu_P - mu_N)' w is the squared Mahalanobis separation in decoy units. Training maximises obj.
    Weights and biases start uniform in +-1/sqrt(fan_in).
  */
  class WhitenedNetwork
  {
  public:
    WhitenedNetwork(std::size_t dimension, std::size_t hidden, std::size_t embed, std::uint64_t seed);

    std::size_t dimension() const { return dimension_; }
    /// Embedding size d + embed.
    std::size_t outputs() const { return dimension_ + embed_; }
    std::size_t hidden() const { return hidden_; }
    std::size_t embedded() const { return embed_; }
    std::vector<double>& parameters() { return parameters_; }
    const std::vector<double>& parameters() const { return parameters_; }

    /// h of one row (outputs() values).
    void embed(const float* z, double* h) const;

    /// Weights in input-major order for row-wise evaluation (see embed(const Transposed&, ...)); stale once
    /// parameters() change.
    struct Transposed
    {
      std::vector<double> w1; ///< [dimension x hidden]
      std::vector<double> w2; ///< [hidden x embed]
    };
    Transposed transposed() const;

    /**
      @brief h of one row from transposed weights; bit-identical to embed(z, h).
      @param[in] t Transposed weights from transposed().
      @param[in] z Input row (dimension() values).
      @param[out] h Embedding (outputs() values).
      @param[out] act Post-ReLU hidden activations (hidden values; scratch if not needed).
      @param[out] u Pre-tanh embedding sums (embed values; scratch).
    */
    void embed(const Transposed& t, const float* z, double* h, double* act, double* u) const;

    /**
      @brief Readout objective of a batch and, optionally, its gradient with respect to parameters().
      @param[in] positive Feature rows of the positives (at least 1).
      @param[in] negative Feature rows of the negatives (at least 2).
      @param[in] lambda Ridge added to the negative covariance (> 0).
      @param[out] gradient If not null, d obj / d parameters (resized).
      @param[in] threads Worker threads; the result does not depend on it.
    */
    double objective(const std::vector<const float*>& positive, const std::vector<const float*>& negative, double lambda,
                     std::vector<double>* gradient, int threads) const;

    /**
      @brief Readout from embeddings: w = (S_N + lambda I)^-1 (mu_P - mu_N).
      @param[in] positive Row-major positive embeddings (k values per row).
      @param[in] negative Row-major negative embeddings (at least 2 rows).
      @param[in] k Embedding size.
      @param[in] lambda Ridge (> 0).
      @param[out] objective (mu_P - mu_N)' w.
      @param[in] threads Worker threads; the result does not depend on it.
      @return w.
    */
    static std::vector<double> readout(const std::vector<double>& positive, const std::vector<double>& negative, std::size_t k,
                                       double lambda, double& objective, int threads = 1);

  private:
    std::size_t dimension_, hidden_, embed_;
    std::vector<double> parameters_; ///< W1 [hidden x d], b1, W2 [embed x hidden], b2.
  };

  /**
    @brief Cross-fitted, self-trained scorer for candidate windows with pooled paired target-decoy q-values.

    Rows are candidate windows (peaks) of precursors. Each precursor and its target-decoy pair belong to one fold. For
    each fold k a model is trained on the other folds only and scores fold k:

    1. Features are standardised by the mean and SD of the training folds.
    2. Round 0 trains on the seed rows (e.g. anchor windows as positives, decoy windows as negatives).
    3. Rounds 1 and 2 relabel: the training folds are scored by the previous model, precursor winners compete in the
       pooled paired TDC, target winners at q <= self_q[r] are the positives and all decoy precursor winners the negatives.
       Round 1 also keeps the seed positives of the training folds, so a weak round-0 model cannot empty its positives.
       Further rounds at the last self_q follow while the previous model finds more positives than it was trained on, by
       more than the last self_q share of them (at most max_extra_rounds).
    4. Each fit uses Adam on minibatches of batch_positive + batch_negative rows for at most max_epochs epochs of
       steps_per_epoch steps, and keeps the parameters with the best readout objective on a validation share of the
       rows (selected by a hash of the row's group, so pairs or families stay together; patience `patience` epochs).
       The final readout is computed on the non-validation rows, and the score is h' w.

    Then, per precursor, only the window with the largest linear part z' w_z of its fold's model is kept (the W rule;
    others get NOT_KEPT). Scores are calibrated per fold to decoy tail units: s' = -log S_k(s), with S_k the decoy winner
    survival (interpolated, (count + 1) / (n + 1)) up to the top 1 % decoy score t_k, and an exponential tail above it
    whose scale is the mean excess of those decoys. Last, the pooled paired TDC gives q-values.

    No labels other than target / decoy are used. Results depend on the seed but not on the thread count.
  */
  class CrossFitScorer
  {
  public:
    static constexpr float NOT_KEPT = -1e30f;

    struct Options
    {
      std::uint64_t seed = 0;
      int threads = 1;
      std::size_t hidden = 64;
      std::size_t embed = 16;
      double lambda = 1e-2;
      std::size_t batch_positive = 256;
      std::size_t batch_negative = 1024;
      // Limits that let the fits come closer to convergence. With 30 epochs and patience 5, the sibling-feature fits of
      // low-load runs often stopped at the epoch limit, and the result then depended strongly on the seed. A fit stops
      // after 10 epochs without improvement of the validation objective, or at 200 epochs. Neither stop guarantees
      // convergence. Patience 10 instead of 20 gave -0.1 to +0.9 % precursors at entrapment FDP 1 % (PXD046444
      // Exploris and Astral, PXD049412 low FAIMS, 6 runs each).
      int max_epochs = 200;
      int steps_per_epoch = 100;
      int patience = 10;
      double learning_rate = 1e-3;
      unsigned validation_percent = 15; ///< Rows whose group hash % 100 is below this validate.
      std::vector<double> self_q = {0.15, 0.05}; ///< One self-training round per entry.
      /// Up to this many further rounds at the last self_q, each only while the previous model found more positives than
      /// its own training round used, by more than the last self_q share of them (the expected false positives).
      /// A weak run (few seed anchors) can still gain after the self_q rounds.
      std::size_t max_extra_rounds = 8;
    };

    struct Seed
    {
      std::uint32_t row = 0;
      bool positive = false;
      std::uint64_t group_hash = 0; ///< Validation split key (e.g. of the peptide family).
    };

    struct Input
    {
      std::size_t dimension = 0;
      std::vector<float> features;            ///< rows x dimension, row-major.
      std::vector<std::uint32_t> precursor;   ///< Dense precursor index per row.
      std::vector<std::uint32_t> pair;        ///< Pair index per row; a target and its decoy precursor share it.
      std::vector<std::uint8_t> decoy;        ///< 1 for decoy rows.
      std::vector<std::uint8_t> fold;         ///< Fold per row; one per pair.
      std::vector<std::uint64_t> pair_hash;   ///< Validation split key per row (same within a pair).
      /// Optional (empty = all paired): 1 for target rows whose library has no decoy partner. These rows never enter
      /// the paired competition, so they keep q = 1 and cannot win a pair without an opponent.
      std::vector<std::uint8_t> unpaired;
      std::vector<Seed> seeds;                ///< Round-0 training rows (any fold; each fold's model uses the others).
      std::size_t rows() const { return precursor.size(); }
    };

    struct Result
    {
      std::vector<float> score;     ///< Calibrated score of each precursor's kept window, NOT_KEPT otherwise.
      std::vector<float> raw_score; ///< h' w of the row's fold model.
      std::vector<float> linear;    ///< z' w_z of the row's fold model.
      std::vector<double> q_value;  ///< Pooled paired TDC q of competing precursor winners, 1 otherwise.
      std::vector<std::string> log;
    };

    /**
      @brief Train, score and compute q-values.
      @throws std::invalid_argument On inconsistent input (sizes, folds within a pair, a fold without decoys).
    */
    static Result run(const Input& input, const Options& options, const std::function<void(const std::string&)>& log = {});

    /// Pooled paired TDC result over a subset of rows.
    struct Competition
    {
      std::vector<std::uint32_t> winners;   ///< Best row of each precursor present in the subset.
      std::vector<std::uint32_t> ranked;    ///< The better member of each pair, by standardised score, descending.
      std::vector<double> q;                ///< q per entry of `ranked`.
    };

    /**
      @brief Pooled paired target-decoy competition.

      Rows of @p rows at NOT_KEPT (score <= -1e29) or NaN are not eligible. Precursor winners are the highest-scoring
      eligible row of each precursor (ties: lower row). Scores of winners are
      standardised per fold by the median and 1.4826 MAD of that fold's decoy winners. The better winner of each pair
      competes (ties: the decoy). Winners flagged in Input::unpaired do not compete. Over all folds together
      q = min(1, (D + 1) / T) with a reverse cumulative minimum.
      @throws std::invalid_argument If a fold has no decoy winners or a zero decoy spread.
    */
    static Competition pooledPairedTDC(const Input& input, const std::vector<float>& score, const std::vector<std::uint32_t>& rows);

    /**
      @brief Per-fold decoy-tail calibration of the kept windows (rows at NOT_KEPT stay there).
      @throws std::invalid_argument If a fold has fewer than 10 decoy winners.
    */
    static std::vector<float> calibrateTail(const Input& input, const std::vector<float>& score);

    /**
      @brief Paired competition on the per-fold decoy tail scale, without median/MAD standardisation.

      Precursor winners are taken from the eligible rows as in pooledPairedTDC. Each winner's score is mapped per fold
      as in calibrateTail (decoy winner survival, exponential tail above the top 1 %). The better winner of each pair
      competes on this value (ties: the decoy), q = min(1, (D + 1) / T) with a reverse cumulative minimum. Ties of many
      decoy scores (for example tree-model scores) do not stop the competition. If @p calibrated is given, it gets the
      mapped value of each winner and NOT_KEPT for other rows. A fold without decoy winners has no tail: its winners get
      NOT_KEPT and do not compete (as in perFoldCompetition).
      @throws RunDataError If a fold has 1 to 9 decoy winners.
    */
    static Competition tailCompetition(const Input& input, const std::vector<float>& score, std::vector<float>* calibrated = nullptr);

    /**
      @brief Paired competition inside each fold on the raw score. Folds are not compared.

      Precursor winners are taken from the eligible rows as in pooledPairedTDC. The better winner of each pair competes
      (ties: the decoy). Pairs never span folds. Per fold, q = min(1, (D + 1) / T) over that fold's pair winners by
      score, with a reverse cumulative minimum. `ranked` holds the folds one after the other, each by score.
      Winners flagged in Input::unpaired do not compete. A fold without decoy winners does not compete (its pairs keep
      no q), the same folds as tailCompetition calibrates.
    */
    static Competition perFoldCompetition(const Input& input, const std::vector<float>& score);

    /// FNV-1a 64 of a string (the validation split hash).
    static std::uint64_t fnv1a(const std::string& s);
  };
}
