// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#include <scoring/GBM.h>

#include <OpenMS/CONCEPT/LogStream.h>
#include <common/Random.h>
#include <workflow/RunDataError.h>

#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <cmath>
#include <exception>
#include <iterator>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <thread>
#include <cassert>

namespace OpenMS::OpenDIA
{
  namespace
  {
    constexpr double EPS = 1e-12;
    constexpr double MIN_HESSIAN = 1e-3;

    struct Bin
    {
      double g = 0.0, h = 0.0;
      std::uint32_t n = 0;
    };

    struct Split
    {
      double gain = 0.0;
      int feature = -1;
      int bin = -1;
    };

    struct Leaf
    {
      std::size_t begin = 0, end = 0;  ///< Segment of the row index array.
      int node = 0;                    ///< Node id in the tree.
      double g = 0.0, h = 0.0;
      std::vector<Bin> hist;           ///< d x 256.
      Split split;
    };

    double score(double g, double h, double l2) { return g * g / (h + l2 + EPS); }

    std::uint8_t valueCode(const std::vector<float>& thresholds, float value)
    {
      if (std::isnan(value)) return 255;
      const auto code = std::upper_bound(thresholds.begin(), thresholds.end(), value) - thresholds.begin();
      assert(code <= 254);
      return static_cast<std::uint8_t>(code);
    }
  }

  void HistGBM::clearPredictCache()
  {
    predict_thresholds_.clear();
    predict_features_.clear();
    predict_steps_.clear();
    predict_nodes_.clear();
    predict_bases_.clear();
    predict_depths_.clear();
    predict_values_.clear();
  }

  void HistGBM::rebuildPredictCache(std::size_t d)
  {
    clearPredictCache();
    // A compact node stores its feature in uint8, so a model with more than 256 features has no compact copy.
    if (d > 256) return;
    predict_thresholds_.resize(d);
    predict_bases_.reserve(trees_.size());
    predict_depths_.reserve(trees_.size());
    // The code of a value counts only the thresholds of the splits on its feature. A small model has few of them, so
    // a row needs fewer search steps. For a split on threshold T at rank r: x < T if and only if code(x) <= r.
    for (const auto& tree : trees_)
      for (const auto& node : tree)
        if (node.feature >= 0) predict_thresholds_[static_cast<std::size_t>(node.feature)].push_back(node.threshold);
    for (auto& t : predict_thresholds_)
    {
      std::sort(t.begin(), t.end());
      t.erase(std::unique(t.begin(), t.end()), t.end());
    }
    // B = 8 trees in lockstep (HistGBM::predict) was faster than 16 in a measurement (2M rows, 300 trees, 51 features).
    // It is not a model parameter.
    for (const auto& tree : trees_)
    {
      // A compact node stores its left child in uint16 and a tree stores its depth in uint8. A larger tree (not with
      // the default 31 leaves) leaves the cache empty: predict() then walks the trees.
      if (tree.size() > std::numeric_limits<std::uint16_t>::max() + std::size_t{1})
      {
        clearPredictCache();
        return;
      }
      predict_bases_.push_back(static_cast<std::uint32_t>(predict_nodes_.size()));
      std::vector<int> depth(tree.size(), 0);
      int max_depth = 0;
      for (std::size_t k = 0; k < tree.size(); ++k)
      {
        const auto& node = tree[k];
        CompactNode compact;
        if (node.feature >= 0)
        {
          compact.feature = static_cast<std::uint8_t>(node.feature);
          const auto& thresholds = predict_thresholds_[static_cast<std::size_t>(node.feature)];
          const auto code = std::lower_bound(thresholds.begin(), thresholds.end(), node.threshold) - thresholds.begin();
          assert(code <= 254);
          compact.split_code = static_cast<std::uint8_t>(code);
          compact.left = static_cast<std::uint16_t>(node.left);
          depth[static_cast<std::size_t>(node.left)] = depth[k] + 1;
          depth[static_cast<std::size_t>(node.right)] = depth[k] + 1;
          max_depth = std::max(max_depth, depth[k] + 1);
        }
        else
        {
          compact.left = static_cast<std::uint16_t>(k);
        }
        predict_nodes_.push_back(compact);
        predict_values_.push_back(node.feature >= 0 ? 0.0 : node.value);
      }
      if (max_depth > std::numeric_limits<std::uint8_t>::max())
      {
        clearPredictCache();
        return;
      }
      predict_depths_.push_back(static_cast<std::uint8_t>(max_depth));
    }
    // NaN after the last threshold, up to 2^k - 1 entries: NaN <= x is false for every x, so the search in predict()
    // takes k steps and needs no bounds check. A feature without splits needs no code.
    for (std::size_t j = 0; j < predict_thresholds_.size(); ++j)
    {
      auto& t = predict_thresholds_[j];
      if (t.empty()) continue;
      const std::size_t size = std::bit_ceil(t.size() + 1);
      t.resize(size - 1, std::numeric_limits<float>::quiet_NaN());
      predict_features_.push_back(static_cast<std::uint8_t>(j));
      predict_steps_.push_back(static_cast<std::uint8_t>(size / 2));
    }
  }

  void HistGBM::fit(const float* x, std::size_t d, const std::vector<std::uint32_t>& train, const std::vector<std::uint32_t>& valid,
                    const std::vector<std::uint8_t>& label, const std::vector<double>& weight, const Options& o)
  {
    fitWith_(x, d, train, valid, label, [&weight](std::uint32_t r) { return weight[r]; }, o);
  }

  void HistGBM::fit(const float* x, std::size_t d, const std::vector<std::uint32_t>& train, const std::vector<std::uint32_t>& valid,
                    const std::vector<std::uint8_t>& label, double positive_weight, double negative_weight, const Options& o)
  {
    fitWith_(x, d, train, valid, label, [&label, positive_weight, negative_weight](std::uint32_t r) { return label[r] ? positive_weight : negative_weight; }, o);
  }

  template <class Weight>
  void HistGBM::fitWith_(const float* x, std::size_t d, const std::vector<std::uint32_t>& train, const std::vector<std::uint32_t>& valid,
                         const std::vector<std::uint8_t>& label, const Weight& weight, const Options& o)
  {
    clearPredictCache();
    trees_.clear();
    const std::size_t nt = train.size();
    if (nt == 0) throw RunDataError("HistGBM::fit: no training rows.");
    const int max_bins = std::clamp(o.max_bins, 2, 255);
    const int threads = std::max(1, o.threads);

    // Quantile thresholds per feature on (a deterministic stride sample of) the training rows. A value's bin is the
    // number of thresholds <= it; NaN takes the top bin. Left of split bin b means x < threshold[b].
    std::vector<std::vector<float>> thresholds(d);
    const std::size_t stride = std::max<std::size_t>(1, nt / 200000);
#pragma omp parallel for num_threads(threads) schedule(dynamic)
    for (std::ptrdiff_t jj = 0; jj < static_cast<std::ptrdiff_t>(d); ++jj)
    {
      const std::size_t j = static_cast<std::size_t>(jj);
      std::vector<float> v;
      for (std::size_t i = 0; i < nt; i += stride)
      {
        const float val = x[static_cast<std::size_t>(train[i]) * d + j];
        if (!std::isnan(val)) v.push_back(val);
      }
      std::sort(v.begin(), v.end());
      std::vector<float> distinct;
      for (float val : v)
        if (distinct.empty() || val != distinct.back()) distinct.push_back(val);
      auto& t = thresholds[j];
      const std::size_t nv = max_bins - 1;  // value bins; the last one is shared with NaN
      if (distinct.size() <= nv)
      {
        for (std::size_t k = 1; k < distinct.size(); ++k) t.push_back(0.5f * distinct[k - 1] + 0.5f * distinct[k]);
      }
      else
      {
        for (std::size_t k = 1; k < nv; ++k)
        {
          const std::size_t p = std::max<std::size_t>(1, k * v.size() / nv);
          if (v[p - 1] == v[p]) continue;
          const float th = 0.5f * v[p - 1] + 0.5f * v[p];
          if (t.empty() || th > t.back()) t.push_back(th);
        }
      }
    }
    // max_bins is clamped to 255, so each feature has at most 254 thresholds and codes fit in uint8.
    std::vector<std::uint8_t> bins(nt * d);
#pragma omp parallel for num_threads(threads) schedule(static)
    for (std::ptrdiff_t jj = 0; jj < static_cast<std::ptrdiff_t>(d); ++jj)
    {
      const std::size_t j = static_cast<std::size_t>(jj);
      const auto& t = thresholds[j];
      for (std::size_t i = 0; i < nt; ++i)
      {
        const float val = x[static_cast<std::size_t>(train[i]) * d + j];
        bins[j * nt + i] = static_cast<std::uint8_t>(std::isnan(val) ? t.size() : std::upper_bound(t.begin(), t.end(), val) - t.begin());
      }
    }
    std::vector<std::uint8_t> valid_codes(valid.size() * d);
#pragma omp parallel for num_threads(threads) schedule(static)
    for (std::ptrdiff_t jj = 0; jj < static_cast<std::ptrdiff_t>(d); ++jj)
    {
      const std::size_t j = static_cast<std::size_t>(jj);
      const auto& t = thresholds[j];
      for (std::size_t i = 0; i < valid.size(); ++i)
        valid_codes[i * d + j] = valueCode(t, x[static_cast<std::size_t>(valid[i]) * d + j]);
    }

    // Init: weighted log-odds.
    double wp = 0.0, wn = 0.0;
    for (std::uint32_t r : train) (label[r] ? wp : wn) += weight(r);
    init = std::log(std::max(wp, EPS) / std::max(wn, EPS));
    std::vector<double> raw(nt, init), g(nt), h(nt), raw_valid(valid.size(), init), loss_valid(valid.size());
    std::vector<std::vector<std::uint8_t>> validation_split_codes;
    std::vector<std::uint32_t> idx(nt), tmp(nt);
    std::vector<double> tmp_g(nt), tmp_h(nt);

    const auto validLoss = [&, threads]()
    {
#pragma omp parallel for num_threads(threads) schedule(static)
      for (std::ptrdiff_t i = 0; i < static_cast<std::ptrdiff_t>(valid.size()); ++i)
      {
        const std::uint32_t r = valid[i];
        const double z = raw_valid[i];
        // log(1 + exp(-y' z)) with y' in {-1, 1}
        const double m = label[r] ? -z : z;
        loss_valid[i] = weight(r) * (m > 0 ? m + std::log1p(std::exp(-m)) : std::log1p(std::exp(m)));
      }
      double s = 0.0;
      for (double l : loss_valid) s += l;
      return s;
    };
    double best_loss = valid.empty() ? 0.0 : validLoss();
    int since_best = 0;

    const auto buildHist = [&, threads](Leaf& leaf)
    {
      leaf.hist.assign(d * 256, Bin());
#pragma omp parallel for num_threads(threads) schedule(dynamic)
      for (std::ptrdiff_t jj = 0; jj < static_cast<std::ptrdiff_t>(d); ++jj)
      {
        const std::size_t j = static_cast<std::size_t>(jj);
        Bin* hb = leaf.hist.data() + j * 256;
        const std::uint8_t* col = bins.data() + j * nt;
        for (std::size_t k = leaf.begin; k < leaf.end; ++k)
        {
          const std::uint32_t i = idx[k];
          Bin& b = hb[col[i]];
          b.g += g[k];
          b.h += h[k];
          ++b.n;
        }
      }
    };
    const auto findSplit = [&, threads](Leaf& leaf)
    {
      std::vector<Split> per(d);
      const std::size_t count = leaf.end - leaf.begin;
      const double parent = score(leaf.g, leaf.h, o.l2);
#pragma omp parallel for num_threads(threads) schedule(static)
      for (std::ptrdiff_t jj = 0; jj < static_cast<std::ptrdiff_t>(d); ++jj)
      {
        const std::size_t j = static_cast<std::size_t>(jj);
        const Bin* hb = leaf.hist.data() + j * 256;
        const int nb = static_cast<int>(thresholds[j].size()) + 1;
        double gl = 0.0, hl = 0.0;
        std::size_t nl = 0;
        for (int b = 0; b + 1 < nb; ++b)
        {
          gl += hb[b].g;
          hl += hb[b].h;
          nl += hb[b].n;
          const std::size_t nr = count - nl;
          if (nl < o.min_samples_leaf) continue;
          if (nr < o.min_samples_leaf) break;
          const double hr = leaf.h - hl;
          if (hl < MIN_HESSIAN || hr < MIN_HESSIAN) continue;
          const double gain = score(gl, hl, o.l2) + score(leaf.g - gl, hr, o.l2) - parent;
          if (gain > per[j].gain) per[j] = {gain, static_cast<int>(j), b};
        }
      }
      leaf.split = Split();
      for (const auto& s : per)
        if (s.feature >= 0 && s.gain > leaf.split.gain) leaf.split = s;
    };

    for (int it = 0; it < o.max_iter; ++it)
    {
      std::iota(idx.begin(), idx.end(), 0u);
#pragma omp parallel for num_threads(threads) schedule(static)
      for (std::ptrdiff_t ii = 0; ii < static_cast<std::ptrdiff_t>(nt); ++ii)
      {
        const std::size_t i = static_cast<std::size_t>(ii);
        const std::uint32_t r = train[idx[i]];
        const double p = 1.0 / (1.0 + std::exp(-raw[idx[i]]));
        g[i] = weight(r) * (p - (label[r] ? 1.0 : 0.0));
        h[i] = weight(r) * std::max(p * (1.0 - p), 1e-16);
      }
      std::vector<Node> tree(1);
      std::vector<std::uint8_t> split_codes(1, 255);
      std::vector<Leaf> leaves(1);
      leaves[0].begin = 0;
      leaves[0].end = nt;
      for (std::size_t i = 0; i < nt; ++i)
      {
        leaves[0].g += g[i];
        leaves[0].h += h[i];
      }
      buildHist(leaves[0]);
      findSplit(leaves[0]);
      while (static_cast<int>(leaves.size()) < o.max_leaf_nodes)
      {
        int pick = -1;
        for (std::size_t l = 0; l < leaves.size(); ++l)
          if (leaves[l].split.feature >= 0 && (pick < 0 || leaves[l].split.gain > leaves[pick].split.gain)) pick = static_cast<int>(l);
        if (pick < 0) break;
        Leaf parent = std::move(leaves[pick]);
        const int j = parent.split.feature, sb = parent.split.bin;
        const std::uint8_t* col = bins.data() + static_cast<std::size_t>(j) * nt;
        const std::size_t count = parent.end - parent.begin;
        std::size_t nl = 0, nr = 0;
        if (threads == 1)
        {
          for (std::size_t k = parent.begin; k < parent.end; ++k)
          {
            if (col[idx[k]] <= sb) ++nl;
            else ++nr;
          }
          std::size_t left = parent.begin, right = parent.begin + nl;
          for (std::size_t k = parent.begin; k < parent.end; ++k)
          {
            if (col[idx[k]] <= sb)
            {
              tmp[left] = idx[k];
              tmp_g[left] = g[k];
              tmp_h[left] = h[k];
              ++left;
            }
            else
            {
              tmp[right] = idx[k];
              tmp_g[right] = g[k];
              tmp_h[right] = h[k];
              ++right;
            }
          }
        }
        else
        {
          const std::size_t chunks = std::min<std::size_t>(static_cast<std::size_t>(threads), count);
          std::vector<std::size_t> left_count(chunks), right_count(chunks), left_offset(chunks), right_offset(chunks);
#pragma omp parallel for num_threads(threads) schedule(static)
          for (std::ptrdiff_t cc = 0; cc < static_cast<std::ptrdiff_t>(chunks); ++cc)
          {
            const std::size_t c = static_cast<std::size_t>(cc);
            const std::size_t begin = parent.begin + count * c / chunks;
            const std::size_t end = parent.begin + count * (c + 1) / chunks;
            for (std::size_t k = begin; k < end; ++k)
              (col[idx[k]] <= sb ? left_count[c] : right_count[c])++;
          }
          for (std::size_t c = 0; c < chunks; ++c)
          {
            nl += left_count[c];
            nr += right_count[c];
          }
          std::size_t left_prefix = 0, right_prefix = 0;
          for (std::size_t c = 0; c < chunks; ++c)
          {
            left_offset[c] = parent.begin + left_prefix;
            right_offset[c] = parent.begin + nl + right_prefix;
            left_prefix += left_count[c];
            right_prefix += right_count[c];
          }
#pragma omp parallel for num_threads(threads) schedule(static)
          for (std::ptrdiff_t cc = 0; cc < static_cast<std::ptrdiff_t>(chunks); ++cc)
          {
            const std::size_t c = static_cast<std::size_t>(cc);
            std::size_t left = left_offset[c], right = right_offset[c];
            const std::size_t begin = parent.begin + count * c / chunks;
            const std::size_t end = parent.begin + count * (c + 1) / chunks;
            for (std::size_t k = begin; k < end; ++k)
            {
              if (col[idx[k]] <= sb)
              {
                tmp[left] = idx[k];
                tmp_g[left] = g[k];
                tmp_h[left] = h[k];
                ++left;
              }
              else
              {
                tmp[right] = idx[k];
                tmp_g[right] = g[k];
                tmp_h[right] = h[k];
                ++right;
              }
            }
          }
        }
        if (threads == 1)
        {
          std::copy_n(tmp.begin() + parent.begin, count, idx.begin() + parent.begin);
          std::copy_n(tmp_g.begin() + parent.begin, count, g.begin() + parent.begin);
          std::copy_n(tmp_h.begin() + parent.begin, count, h.begin() + parent.begin);
        }
        else
        {
          const std::size_t chunks = std::min<std::size_t>(static_cast<std::size_t>(threads), count);
#pragma omp parallel for num_threads(threads) schedule(static)
          for (std::ptrdiff_t cc = 0; cc < static_cast<std::ptrdiff_t>(chunks); ++cc)
          {
            const std::size_t c = static_cast<std::size_t>(cc);
            const std::size_t begin = parent.begin + count * c / chunks;
            const std::size_t end = parent.begin + count * (c + 1) / chunks;
            std::copy(tmp.begin() + begin, tmp.begin() + end, idx.begin() + begin);
            std::copy(tmp_g.begin() + begin, tmp_g.begin() + end, g.begin() + begin);
            std::copy(tmp_h.begin() + begin, tmp_h.begin() + end, h.begin() + begin);
          }
        }
        Leaf left, right;
        left.begin = parent.begin;
        left.end = right.begin = parent.begin + nl;
        right.end = parent.end;
        for (int b = 0; b <= sb; ++b)
        {
          left.g += parent.hist[static_cast<std::size_t>(j) * 256 + b].g;
          left.h += parent.hist[static_cast<std::size_t>(j) * 256 + b].h;
        }
        right.g = parent.g - left.g;
        right.h = parent.h - left.h;
        Leaf& small = nl <= nr ? left : right;
        Leaf& large = nl <= nr ? right : left;
        buildHist(small);
        large.hist = std::move(parent.hist);
#pragma omp parallel for num_threads(threads) schedule(static)
        for (std::ptrdiff_t kk = 0; kk < static_cast<std::ptrdiff_t>(large.hist.size()); ++kk)
        {
          const std::size_t k = static_cast<std::size_t>(kk);
          large.hist[k].g -= small.hist[k].g;
          large.hist[k].h -= small.hist[k].h;
          large.hist[k].n -= small.hist[k].n;
        }
        Node& node = tree[parent.node];
        node.feature = j;
        node.threshold = thresholds[j][sb];
        node.left = static_cast<int>(tree.size());
        node.right = node.left + 1;
        split_codes[parent.node] = static_cast<std::uint8_t>(sb);
        left.node = node.left;
        right.node = node.right;
        tree.emplace_back();
        tree.emplace_back();
        split_codes.resize(tree.size(), 255);
        findSplit(left);
        findSplit(right);
        leaves[pick] = std::move(left);
        leaves.insert(leaves.begin() + pick + 1, std::move(right));
      }
#pragma omp parallel for num_threads(threads) schedule(static)
      for (std::ptrdiff_t ll = 0; ll < static_cast<std::ptrdiff_t>(leaves.size()); ++ll)
      {
        auto& leaf = leaves[static_cast<std::size_t>(ll)];
        const double v = -o.learning_rate * leaf.g / (leaf.h + o.l2 + EPS);
        tree[leaf.node].value = v;
        for (std::size_t k = leaf.begin; k < leaf.end; ++k) raw[idx[k]] += v;
      }
      trees_.push_back(std::move(tree));
      validation_split_codes.push_back(std::move(split_codes));
      if (leaves.size() == 1) break;  // nothing left to split
      if (!valid.empty())
      {
        const auto& t = trees_.back();
#pragma omp parallel for num_threads(threads) schedule(static)
        for (std::ptrdiff_t i = 0; i < static_cast<std::ptrdiff_t>(valid.size()); ++i)
        {
          const std::uint8_t* row = valid_codes.data() + static_cast<std::size_t>(i) * d;
          int k = 0;
          const auto& split_codes = validation_split_codes.back();
          while (t[k].feature >= 0)
          {
            const std::size_t feature = static_cast<std::size_t>(t[k].feature);
            k = row[feature] > split_codes[static_cast<std::size_t>(k)] ? t[k].right : t[k].left;
          }
          raw_valid[i] += t[k].value;
        }
        const double loss = validLoss();
        if (loss < best_loss - o.tolerance * std::max(1.0, std::abs(best_loss)))
        {
          best_loss = loss;
          since_best = 0;
        }
        else if (++since_best >= o.patience) break;
      }
    }
    // If the copy fails (for example std::bad_alloc), predict() must not read a part of it.
    try
    {
      rebuildPredictCache(d);
    }
    catch (...)
    {
      clearPredictCache();
      throw;
    }
  }

  double HistGBM::predict(const float* row) const
  {
    if (!predict_bases_.empty())
    {
      std::array<std::uint8_t, 256> codes{};
      // Code = number of split thresholds <= x (as std::upper_bound), NaN = 255. Binary search without branches over
      // the padded thresholds of each feature that has splits.
      for (std::size_t u = 0; u < predict_features_.size(); ++u)
      {
        const std::size_t j = predict_features_[u];
        const float* t = predict_thresholds_[j].data();
        const float v = row[j];
        std::size_t p = 0;
        for (std::size_t step = predict_steps_[u]; step; step >>= 1) p += (t[p + step - 1] <= v) ? step : 0;
        codes[j] = std::isnan(v) ? 255 : static_cast<std::uint8_t>(p);
      }
      double z = init;
      constexpr std::size_t B = 8;
      const CompactNode* nodes = predict_nodes_.data();
      const std::uint32_t* bases = predict_bases_.data();
      const std::uint8_t* depths = predict_depths_.data();
      const double* values = predict_values_.data();
      std::size_t t0 = 0;
      for (; t0 + B <= predict_bases_.size(); t0 += B)
      {
        std::uint32_t k[B] = {};
        int max_depth = 0;
        for (std::size_t b = 0; b < B; ++b) max_depth = std::max(max_depth, static_cast<int>(depths[t0 + b]));
        for (int s = 0; s < max_depth; ++s)
          for (std::size_t b = 0; b < B; ++b)
          {
            const auto& node = nodes[bases[t0 + b] + k[b]];
            k[b] = node.left + (codes[node.feature] > node.split_code);
          }
        for (std::size_t b = 0; b < B; ++b) z += values[bases[t0 + b] + k[b]];
      }
      for (; t0 < predict_bases_.size(); ++t0)
      {
        std::uint32_t k = 0;
        for (int s = 0; s < depths[t0]; ++s)
        {
          const auto& node = nodes[bases[t0] + k];
          k = node.left + (codes[node.feature] > node.split_code);
        }
        z += values[bases[t0] + k];
      }
      return z;
    }
    double z = init;
    for (const auto& t : trees_)
    {
      int k = 0;
      while (t[k].feature >= 0) k = row[t[k].feature] < t[k].threshold ? t[k].left : t[k].right;
      z += t[k].value;
    }
    return z;
  }

  std::vector<std::uint32_t> hardNegatives(const CrossFitScorer::Input& in, const std::vector<std::uint32_t>& winners,
                                           const std::vector<float>& s, double hard_fraction, std::size_t* precursors)
  {
    std::uint8_t n_folds = 0;
    std::vector<std::vector<std::uint32_t>> dw;  // decoy winners per fold
    for (std::uint32_t w : winners)
    {
      if (!in.decoy[w]) continue;
      if (in.fold[w] >= n_folds)
      {
        n_folds = in.fold[w] + 1;
        dw.resize(n_folds);
      }
      dw[in.fold[w]].push_back(w);
    }
    std::vector<std::uint32_t> neg;
    std::size_t hard_precursors = 0;
    if (hard_fraction > 0.0)
    {
      std::uint32_t n_precursors = 0;
      for (std::uint32_t p : in.precursor) n_precursors = std::max(n_precursors, p + 1);
      std::vector<std::uint8_t> hard(n_precursors, 0);
      for (auto& fold : dw)
      {
        if (fold.empty()) continue;
        std::sort(fold.begin(), fold.end(), [&](std::uint32_t a, std::uint32_t b) { return s[a] != s[b] ? s[a] > s[b] : a < b; });
        const std::size_t take = std::min(fold.size(), std::max<std::size_t>(1, static_cast<std::size_t>(std::ceil(hard_fraction * fold.size()))));
        for (std::size_t i = 0; i < take; ++i) hard[in.precursor[fold[i]]] = 1;
        hard_precursors += take;
      }
      for (std::uint32_t r = 0; r < in.rows(); ++r)
        if (in.decoy[r] && hard[in.precursor[r]]) neg.push_back(r);
    }
    else
    {
      for (std::uint32_t w : winners)
        if (in.decoy[w]) neg.push_back(w);
      hard_precursors = neg.size();
    }
    if (precursors) *precursors = hard_precursors;
    return neg;
  }

  CrossFitScorer::Result gbmRescore(const CrossFitScorer::Input& in, const std::vector<float>& score, double hard_fraction,
                                    std::uint64_t seed, int threads, const std::function<void(const std::string&)>& log,
                                    int rounds, double positive_q)
  {
    const std::size_t n = in.rows(), d = in.dimension;
    if (score.size() != n || in.features.size() != n * d) throw std::invalid_argument("gbmRescore: inconsistent input sizes.");
    if (rounds < 1 || !(positive_q > 0.0) || positive_q > 1.0) throw std::invalid_argument("gbmRescore: rounds must be >= 1 and positive_q in (0, 1].");
    threads = std::max(1, threads);
    constexpr std::size_t MAX_NEG = 1500000;
    std::uint8_t n_folds = 0;
    for (std::uint8_t f : in.fold) n_folds = std::max<std::uint8_t>(n_folds, f + 1);

    std::vector<float> s = score, next(n);
    std::vector<std::uint8_t> label(n, 0);
    HistGBM::Options go;
    go.threads = threads;
    // Every competition is inside one fold (CrossFitScorer::perFoldCompetition): each fold has its own GBM, so scores of
    // different folds are not on one scale. The rounds form one chain: round k trains on the competition of round k - 1.
    // The number of rounds is fixed in advance. No round is chosen by its target count: a choice on the targets at
    // q <= positive_q would select on the statistic that gives the reported q-values. Only a degenerate round (no
    // positives or negatives, or a fold whose held-out scores are all equal) stops the chain at the round before. A
    // fold that loses all its targets at q <= positive_q in a round keeps its scores of the round before.
    const auto compete = [&](const std::vector<float>& sc) { return CrossFitScorer::perFoldCompetition(in, sc); };
    const auto foldTargets = [&](const CrossFitScorer::Competition& c)
    {
      std::vector<std::size_t> t(n_folds, 0);
      for (std::size_t i = 0; i < c.ranked.size(); ++i)
        if (c.q[i] <= positive_q && !in.decoy[c.ranked[i]]) ++t[in.fold[c.ranked[i]]];
      return t;
    };
    const auto joined = [](const std::vector<std::size_t>& t)
    {
      std::string text;
      for (std::size_t g = 0; g < t.size(); ++g) text += (g ? "/" : "") + std::to_string(t[g]);
      return text;
    };
    CrossFitScorer::Competition comp = compete(s);
    if (log) log("GBM rescore: start targets per fold " + joined(foldTargets(comp)));
    int done = 0;
    for (int round = 1; round <= rounds; ++round)
    {
      std::vector<std::uint32_t> pos, neg;
      for (std::size_t i = 0; i < comp.ranked.size(); ++i)
        if (comp.q[i] <= positive_q && !in.decoy[comp.ranked[i]]) pos.push_back(comp.ranked[i]);
      std::size_t hard_precursors = 0;
      neg = hardNegatives(in, comp.winners, s, hard_fraction, &hard_precursors);
      std::sort(pos.begin(), pos.end());
      std::string line = "GBM rescore r" + std::to_string(round) + ": pos " + std::to_string(pos.size()) + " neg " +
                         std::to_string(neg.size()) + " (hard precursors " + std::to_string(hard_precursors) + ") trees ";
      if (pos.empty() || neg.empty())
      {
        if (log) log(line + "none (no positives or negatives), stop");
        break;
      }
      std::string constant;  // the folds whose model gives one score to the whole fold, and why
      // The training rows of each fold. A row trains the models of the other folds, and its label (target or decoy) is
      // the same for all of them. Its weight differs per fold (wpos), so each fold has class weights instead of one
      // shared weight vector.
      struct FoldFit
      {
        std::vector<std::uint32_t> tr, va;
        double wpos = 1.0;
        std::size_t positives = 0, negatives = 0;
        HistGBM model;
      };
      std::vector<FoldFit> fits(n_folds);
      for (std::uint8_t f = 0; f < n_folds; ++f)
      {
        std::vector<std::uint32_t> fp, fn;
        for (std::uint32_t r : pos)
          if (in.fold[r] != f) fp.push_back(r);
        for (std::uint32_t r : neg)
          if (in.fold[r] != f) fn.push_back(r);
        if (fn.size() > MAX_NEG)
        {
          std::uint64_t state = seed + 1000 * round + f;
          for (std::size_t k = 0; k < MAX_NEG; ++k) std::swap(fn[k], fn[k + splitmix64(state) % (fn.size() - k)]);
          fn.resize(MAX_NEG);
          std::sort(fn.begin(), fn.end());
        }
        FoldFit& ff = fits[f];
        ff.wpos = fp.empty() ? 1.0 : static_cast<double>(fn.size()) / static_cast<double>(fp.size());
        ff.positives = fp.size();
        ff.negatives = fn.size();
        std::vector<std::uint32_t> rows;
        rows.reserve(fp.size() + fn.size());
        std::merge(fp.begin(), fp.end(), fn.begin(), fn.end(), std::back_inserter(rows));
        for (std::uint32_t r : rows)
        {
          label[r] = !in.decoy[r];
          (in.pair_hash[r] % 100 < 10 ? ff.va : ff.tr).push_back(r);
        }
      }
      // The folds train at the same time, each on an equal share of the threads. A model does not depend on the thread
      // count (see HistGBM), so every fold gets the model that it gets alone. The first error in fold order is thrown.
      {
        const int fold_workers = std::max(1, std::min<int>(n_folds, threads));
        std::vector<std::exception_ptr> fold_errors(n_folds);
        std::atomic<int> next_fold{0};
        const auto work = [&](int share)
        {
          HistGBM::Options fo = go;
          fo.threads = share;
          for (int k; (k = next_fold.fetch_add(1)) < n_folds;)
          {
            FoldFit& ff = fits[static_cast<std::size_t>(k)];
            if (ff.positives == 0 || ff.negatives == 0 || ff.tr.empty()) continue;
            try
            {
              ff.model.fit(in.features.data(), d, ff.tr, ff.va, label, ff.wpos, 1.0, fo);
            }
            catch (...)
            {
              fold_errors[static_cast<std::size_t>(k)] = std::current_exception();
            }
          }
        };
        // If a worker fails to start, the started workers finish their folds and are joined before the error propagates.
        std::vector<std::thread> workers;
        try
        {
          for (int w = 1; w < fold_workers; ++w)
            workers.emplace_back(work, threads / fold_workers + (w < threads % fold_workers ? 1 : 0));
        }
        catch (...)
        {
          next_fold = n_folds;
          for (auto& t : workers) t.join();
          throw;
        }
        work(threads / fold_workers + (0 < threads % fold_workers ? 1 : 0));
        for (auto& t : workers) t.join();
        for (const auto& error : fold_errors)
          if (error) std::rethrow_exception(error);
      }
      // Each row gets the score of its fold's model (one pass over the rows for all folds).
#pragma omp parallel for num_threads(threads) schedule(static)
      for (std::ptrdiff_t r = 0; r < static_cast<std::ptrdiff_t>(n); ++r)
        next[r] = static_cast<float>(fits[in.fold[r]].model.predict(in.features.data() + static_cast<std::size_t>(r) * d));
      for (std::uint8_t f = 0; f < n_folds; ++f)
      {
        const HistGBM& model = fits[f].model;
        const bool trained = fits[f].positives != 0 && fits[f].negatives != 0 && !fits[f].tr.empty();
        const bool splits = std::any_of(model.trees().begin(), model.trees().end(), [](const auto& t)
                                        { return std::any_of(t.begin(), t.end(), [](const auto& node) { return node.feature >= 0; }); });
        if (!trained)
          constant += " fold " + std::to_string(f) + " (no training rows: pos " + std::to_string(fits[f].positives) + " neg " +
                      std::to_string(fits[f].negatives) + ")";
        else if (!splits)
          constant += " fold " + std::to_string(f) + " (no split)";
        line += (f ? "/" : "") + std::to_string(model.trees().size());
        // Also a model with splits can give every held-out row of the fold one score (degenerate features).
        if (splits)
        {
          float lo = std::numeric_limits<float>::infinity(), hi = -lo;
          bool rows_in_fold = false;
          for (std::size_t r = 0; r < n; ++r)
          {
            if (in.fold[r] != f) continue;
            rows_in_fold = true;
            lo = std::min(lo, next[r]);
            hi = std::max(hi, next[r]);
          }
          if (rows_in_fold && !(hi > lo)) constant += " fold " + std::to_string(f) + " (one held-out score)";
        }
      }
      if (!constant.empty())
      {
        // The competition in such a fold would have no order. The round is discarded for every fold, and the chain stops.
        if (log) log(line + ", constant model in" + constant + ": discarded, stop");
        break;
      }
      CrossFitScorer::Competition next_comp = compete(next);
      // A fold that had targets at q <= positive_q before the round and has none after it lost its order (a held-out
      // failure of its model): that fold keeps its scores of the round before, the other folds go on. The competition
      // is inside each fold, so the kept fold's competition is the one of the round before.
      std::vector<std::uint8_t> lost(n_folds, 0);
      std::string lost_text;
      const auto before = foldsWithoutPassingTargets(in, comp, positive_q);
      for (const auto& f : foldsWithoutPassingTargets(in, next_comp, positive_q))
        if (f.competed && std::none_of(before.begin(), before.end(), [&](const auto& b) { return b.fold == f.fold; }))
        {
          lost[f.fold] = 1;
          lost_text += " " + std::to_string(f.fold);
        }
      if (!lost_text.empty())
      {
        for (std::size_t r = 0; r < n; ++r)
          if (lost[in.fold[r]]) next[r] = s[r];
        next_comp = compete(next);
        line += ", no targets at q <= " + std::to_string(positive_q) + " in fold" + lost_text + " (scores of the round before kept)";
      }
      s.swap(next);
      comp = std::move(next_comp);
      done = round;
      if (log) log(line + ", targets per fold " + joined(foldTargets(comp)));
    }
    if (log) log("GBM rescore: score of round " + std::to_string(done) + " of " + std::to_string(rounds));

    CrossFitScorer::Result res;
    res.q_value.assign(n, 1.0);
    // Only the best window of each precursor (ties: lower row) gets a score. It is on the per-fold decoy tail scale
    // (comparable across folds, for later steps). The q-value comes from the competition inside each fold.
    CrossFitScorer::tailCompetition(in, s, &res.score);
    for (std::size_t i = 0; i < comp.ranked.size(); ++i) res.q_value[comp.ranked[i]] = comp.q[i];
    for (const auto& f : foldsWithoutPassingTargets(in, comp, 0.01))
    {
      const std::string fold = "Warning: GBM fold " + std::to_string(f.fold);
      if (!f.competed)
        OPENMS_LOG_WARN << fold << " has target winners but no decoy winner. No q-value is estimated for its targets: their "
                        << "q-value stays 1." << std::endl;
      else if (f.target_pair_winners < 100)
        OPENMS_LOG_WARN << fold << " has " << f.target_pair_winners << " target pair winners and none at q <= 0.01. The "
                        << "q-value of a fold is at least 1 / (its target pair winners), so a fold needs at least 100." << std::endl;
      else
        OPENMS_LOG_WARN << fold << " has " << f.target_pair_winners << " target pair winners but none at q <= 0.01: its "
                        << "targets do not separate from its decoys." << std::endl;
    }
    return res;
  }

  std::vector<FoldWithoutPassingTargets> foldsWithoutPassingTargets(const CrossFitScorer::Input& in,
                                                                    const CrossFitScorer::Competition& comp, double q)
  {
    std::vector<std::uint8_t> has_target, competed, passes;
    std::vector<std::size_t> pair_targets;
    const auto grow = [&](std::size_t f)
    {
      if (f >= has_target.size())
      {
        has_target.resize(f + 1, 0);
        competed.resize(f + 1, 0);
        passes.resize(f + 1, 0);
        pair_targets.resize(f + 1, 0);
      }
    };
    // Target winners per fold, from all precursor winners: a fold without decoy winners is not in `ranked`.
    for (std::uint32_t r : comp.winners)
    {
      if (in.decoy[r] || (!in.unpaired.empty() && in.unpaired[r])) continue;
      grow(in.fold[r]);
      has_target[in.fold[r]] = 1;
    }
    for (std::size_t i = 0; i < comp.ranked.size(); ++i)
    {
      const std::uint32_t r = comp.ranked[i];
      grow(in.fold[r]);
      competed[in.fold[r]] = 1;
      if (in.decoy[r]) continue;
      ++pair_targets[in.fold[r]];
      if (comp.q[i] <= q) passes[in.fold[r]] = 1;
    }
    std::vector<FoldWithoutPassingTargets> out;
    for (std::size_t f = 0; f < has_target.size(); ++f)
      if (has_target[f] && !passes[f]) out.push_back({static_cast<std::uint8_t>(f), competed[f] != 0, pair_targets[f]});
    return out;
  }

}
