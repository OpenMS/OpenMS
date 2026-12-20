// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#include <scoring/Scorer.h>
#include <workflow/RunDataError.h>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <exception>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <thread>
#include <unordered_set>

namespace OpenMS::OpenDIA
{
// Hot scorer kernels get an AVX2 clone next to the baseline (GCC function multiversioning, chosen at load time). Only
// independent elements share a vector; every sum keeps its order and -ffp-contract=off forbids FMA, so both clones
// give bit-identical results (OpenDIAScorer_test checks the kernels against plain loops).
#if defined(__GNUC__) && !defined(__clang__) && defined(__x86_64__) && defined(__linux__)
#define OPENDIA_SIMD_CLONES __attribute__((target_clones("avx2", "default")))
#else
#define OPENDIA_SIMD_CLONES
#endif
  namespace
  {
    /// splitmix64: deterministic on every platform (std distributions are not).
    class Random
    {
    public:
      explicit Random(std::uint64_t seed) : state_(seed) {}
      std::uint64_t next()
      {
        std::uint64_t z = (state_ += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
      }
      /// Uniform in [0, n) without modulo bias.
      std::uint64_t below(std::uint64_t n)
      {
        const std::uint64_t limit = std::numeric_limits<std::uint64_t>::max() - std::numeric_limits<std::uint64_t>::max() % n;
        std::uint64_t x;
        do { x = next(); } while (x >= limit);
        return x % n;
      }
      double uniform() { return static_cast<double>(next() >> 11) * 0x1.0p-53; }

    private:
      std::uint64_t state_;
    };

    /// Draws k distinct entries (or k with replacement if the pool is smaller) by a partial Fisher-Yates shuffle of the
    /// pool in place; the pool stays a permutation, so every draw is uniform.
    void draw(std::vector<std::uint32_t>& pool, std::size_t k, Random& rng, std::vector<std::uint32_t>& out)
    {
      out.resize(k);
      const std::size_t n = pool.size();
      if (n < k)
      {
        for (std::size_t i = 0; i < k; ++i) out[i] = pool[rng.below(n)];
        return;
      }
      for (std::size_t i = 0; i < k; ++i)
      {
        std::swap(pool[i], pool[i + rng.below(n - i)]);
        out[i] = pool[i];
      }
    }

    /// Cholesky solve of the SPD system A x = b (A k x k row-major, overwritten).
    std::vector<double> solveSPD(std::vector<double>& a, std::vector<double> b, std::size_t k)
    {
      for (std::size_t j = 0; j < k; ++j)
      {
        double d = a[j * k + j];
        for (std::size_t p = 0; p < j; ++p) d -= a[j * k + p] * a[j * k + p];
        if (!(d > 0.0)) throw RunDataError("WhitenedNetwork: the decoy covariance is not positive definite.");
        d = std::sqrt(d);
        a[j * k + j] = d;
        for (std::size_t i = j + 1; i < k; ++i)
        {
          double s = a[i * k + j];
          for (std::size_t p = 0; p < j; ++p) s -= a[i * k + p] * a[j * k + p];
          a[i * k + j] = s / d;
        }
      }
      for (std::size_t i = 0; i < k; ++i)
      {
        for (std::size_t p = 0; p < i; ++p) b[i] -= a[i * k + p] * b[p];
        b[i] /= a[i * k + i];
      }
      for (std::size_t i = k; i-- > 0;)
      {
        for (std::size_t p = i + 1; p < k; ++p) b[i] -= a[p * k + i] * b[p];
        b[i] /= a[i * k + i];
      }
      return b;
    }

    double median(std::vector<double> v)
    {
      const std::size_t n = v.size(), h = n / 2;
      std::nth_element(v.begin(), v.begin() + h, v.end());
      const double upper = v[h];
      if (n % 2) return upper;
      return 0.5 * (upper + *std::max_element(v.begin(), v.begin() + h));
    }

    constexpr std::size_t CHUNK = 32; ///< Rows per gradient chunk; chunks are summed in order (thread independence).
  }

  // ---------------------------------------------------------------------------------------------------------------
  // WhitenedNetwork

  WhitenedNetwork::WhitenedNetwork(std::size_t dimension, std::size_t hidden, std::size_t embed, std::uint64_t seed) :
    dimension_(dimension), hidden_(hidden), embed_(embed)
  {
    if (dimension == 0 || hidden == 0 || embed == 0) throw std::invalid_argument("WhitenedNetwork: sizes must be positive.");
    parameters_.resize(hidden * dimension + hidden + embed * hidden + embed);
    Random rng(seed);
    const double b1 = 1.0 / std::sqrt(static_cast<double>(dimension)), b2 = 1.0 / std::sqrt(static_cast<double>(hidden));
    std::size_t p = 0;
    for (std::size_t i = 0; i < hidden * dimension + hidden; ++i) parameters_[p++] = (2.0 * rng.uniform() - 1.0) * b1;
    for (std::size_t i = 0; i < embed * hidden + embed; ++i) parameters_[p++] = (2.0 * rng.uniform() - 1.0) * b2;
  }

  void WhitenedNetwork::embed(const float* z, double* h) const
  {
    const double* w1 = parameters_.data();
    const double* c1 = w1 + hidden_ * dimension_;
    const double* w2 = c1 + hidden_;
    const double* c2 = w2 + embed_ * hidden_;
    double a[256];
    std::vector<double> big;
    double* act = a;
    if (hidden_ > 256)
    {
      big.resize(hidden_);
      act = big.data();
    }
    for (std::size_t j = 0; j < hidden_; ++j)
    {
      double s = c1[j];
      for (std::size_t i = 0; i < dimension_; ++i) s += w1[j * dimension_ + i] * z[i];
      act[j] = s > 0.0 ? s : 0.0;
    }
    for (std::size_t i = 0; i < dimension_; ++i) h[i] = z[i];
    for (std::size_t e = 0; e < embed_; ++e)
    {
      double s = c2[e];
      for (std::size_t j = 0; j < hidden_; ++j) s += w2[e * hidden_ + j] * act[j];
      h[dimension_ + e] = std::tanh(s);
    }
  }

  WhitenedNetwork::Transposed WhitenedNetwork::transposed() const
  {
    const double* w1 = parameters_.data();
    const double* w2 = w1 + hidden_ * dimension_ + hidden_;
    Transposed t;
    t.w1.resize(dimension_ * hidden_);
    t.w2.resize(hidden_ * embed_);
    for (std::size_t j = 0; j < hidden_; ++j)
      for (std::size_t i = 0; i < dimension_; ++i) t.w1[i * hidden_ + j] = w1[j * dimension_ + i];
    for (std::size_t e = 0; e < embed_; ++e)
      for (std::size_t j = 0; j < hidden_; ++j) t.w2[j * embed_ + e] = w2[e * hidden_ + j];
    return t;
  }

  namespace
  {
    /// Accumulate independent units in register-sized blocks. Every unit still sees its inputs in order.
    /// Both default widths (64 and 16) use full blocks. Other widths may need a scalar tail.
    template <typename T>
    OPENDIA_SIMD_CLONES void denseLayer(const T* in, std::size_t n, const double* weights, const double* bias,
                                        std::size_t width, double* out)
    {
      constexpr std::size_t BLOCK = 16;
      std::size_t start = 0;
      for (; start + BLOCK <= width; start += BLOCK)
      {
        double sums[BLOCK];
        std::copy_n(bias + start, BLOCK, sums);
        for (std::size_t i = 0; i < n; ++i)
        {
          const double x = in[i];
          const double* col = weights + i * width + start;
          for (std::size_t j = 0; j < BLOCK; ++j) sums[j] += col[j] * x;
        }
        std::copy_n(sums, BLOCK, out + start);
      }
      for (std::size_t j = start; j < width; ++j)
      {
        double sum = bias[j];
        for (std::size_t i = 0; i < n; ++i) sum += weights[i * width + j] * in[i];
        out[j] = sum;
      }
    }

    // Two full rows share each weight. The caller checks that width is a multiple of 16.
    // Keep the original input order for each sum (including across the positive/negative boundary).
    template <typename T>
    OPENDIA_SIMD_CLONES void densePair(const T* in1, const T* in2, std::size_t n, const double* weights,
                                      const double* bias, std::size_t width, double* out1, double* out2)
    {
      constexpr std::size_t BLOCK = 16;
      for (std::size_t start = 0; start < width; start += BLOCK)
      {
        double a[BLOCK], b[BLOCK];
        std::copy_n(bias + start, BLOCK, a);
        std::copy_n(a, BLOCK, b);
        for (std::size_t i = 0; i < n; ++i)
        {
          const double x = in1[i], y = in2[i];
          const double* col = weights + i * width + start;
          for (std::size_t j = 0; j < BLOCK; ++j)
          {
            a[j] += col[j] * x;
            b[j] += col[j] * y;
          }
        }
        std::copy_n(a, BLOCK, out1 + start);
        std::copy_n(b, BLOCK, out2 + start);
      }
    }
  }

  OPENDIA_SIMD_CLONES void WhitenedNetwork::embed(const Transposed& t, const float* z, double* h, double* act, double* u) const
  {
    const double* c1 = parameters_.data() + hidden_ * dimension_;
    const double* c2 = c1 + hidden_ + embed_ * hidden_;
    denseLayer(z, dimension_, t.w1.data(), c1, hidden_, act);
    for (std::size_t j = 0; j < hidden_; ++j) act[j] = act[j] > 0.0 ? act[j] : 0.0;
    for (std::size_t i = 0; i < dimension_; ++i) h[i] = z[i];
    denseLayer(act, hidden_, t.w2.data(), c2, embed_, u);
    for (std::size_t e = 0; e < embed_; ++e) h[dimension_ + e] = std::tanh(u[e]);
  }

  OPENDIA_SIMD_CLONES std::vector<double> WhitenedNetwork::readout(const std::vector<double>& positive, const std::vector<double>& negative, std::size_t k,
                                               double lambda, double& objective, int threads)
  {
    const std::size_t np = positive.size() / k, nn = negative.size() / k;
    if (np < 1 || nn < 2) throw RunDataError("WhitenedNetwork::readout: needs >= 1 positive and >= 2 negative rows.");
    std::vector<double> mp(k, 0.0), mn(k, 0.0);
    for (std::size_t r = 0; r < np; ++r)
      for (std::size_t i = 0; i < k; ++i) mp[i] += positive[r * k + i];
    for (std::size_t r = 0; r < nn; ++r)
      for (std::size_t i = 0; i < k; ++i) mn[i] += negative[r * k + i];
    for (std::size_t i = 0; i < k; ++i)
    {
      mp[i] /= static_cast<double>(np);
      mn[i] /= static_cast<double>(nn);
    }
    std::vector<double> s(k * k, 0.0);
    // Each entry s_ij (j <= i) accumulates c_r[i] c_r[j] over the rows r in ascending order, as a serial loop would;
    // rows are centred in blocks shared by all threads and the entries are split across threads, so the result does
    // not depend on the thread count.
    constexpr std::size_t BLOCK = 256;
    std::vector<double> c(std::min(BLOCK, nn) * k);
#pragma omp parallel num_threads(threads) if (threads > 1 && nn * k * k >= (std::size_t{1} << 20))
    for (std::size_t r0 = 0; r0 < nn; r0 += BLOCK)
    {
      const std::size_t rb = std::min(BLOCK, nn - r0);
#pragma omp for schedule(static)
      for (std::ptrdiff_t r = 0; r < static_cast<std::ptrdiff_t>(rb); ++r)
        for (std::size_t i = 0; i < k; ++i) c[r * k + i] = negative[(r0 + r) * k + i] - mn[i];
#pragma omp for schedule(static, 1)
      for (std::ptrdiff_t i = 0; i < static_cast<std::ptrdiff_t>(k); ++i)
      {
        // Row i of s stays in cache and the inner loop runs over contiguous j (vectorises); each entry s_ij still
        // accumulates c_r[i] c_r[j] over r in ascending order, so the sums are the same as the former r-inner loop.
        double* const si = s.data() + static_cast<std::size_t>(i) * k;
        const std::size_t len = static_cast<std::size_t>(i) + 1;
        for (std::size_t r = 0; r < rb; ++r)
        {
          const double* const cr = c.data() + r * k;
          const double ci = cr[i];
          for (std::size_t j = 0; j < len; ++j) si[j] += ci * cr[j];
        }
      }
    }
    for (std::size_t i = 0; i < k; ++i)
    {
      for (std::size_t j = 0; j <= i; ++j)
      {
        s[i * k + j] /= static_cast<double>(nn - 1);
        s[j * k + i] = s[i * k + j];
      }
      s[i * k + i] += lambda;
    }
    std::vector<double> dmu(k);
    for (std::size_t i = 0; i < k; ++i) dmu[i] = mp[i] - mn[i];
    auto w = solveSPD(s, dmu, k);
    objective = 0.0;
    for (std::size_t i = 0; i < k; ++i) objective += dmu[i] * w[i];
    return w;
  }

  OPENDIA_SIMD_CLONES double WhitenedNetwork::objective(const std::vector<const float*>& positive, const std::vector<const float*>& negative, double lambda,
                                    std::vector<double>* gradient, int threads) const
  {
    const std::size_t k = outputs(), np = positive.size(), nn = negative.size(), n = np + nn;
    // Write directly to the two readout matrices. Training reuses them for the gradient and validation needs
    // no second copy of the embeddings either.
    std::vector<double> hp(np * k), hn(nn * k), act(gradient ? n * hidden_ : 0);
    const auto embedding = [&](std::size_t r) { return r < np ? hp.data() + r * k : hn.data() + (r - np) * k; };
    const double* w2 = parameters_.data() + hidden_ * dimension_ + hidden_;
    const auto row = [&](std::size_t r) { return r < np ? positive[r] : negative[r - np]; };
    const Transposed t = transposed();

#pragma omp parallel num_threads(threads)
    {
      std::vector<double> scratch(2 * (hidden_ + embed_));
      const double* c1 = w2 - hidden_;
      const double* c2 = w2 + embed_ * hidden_;
#pragma omp for schedule(static)
      for (std::ptrdiff_t r = 0; r < static_cast<std::ptrdiff_t>(n); r += 2)
      {
        double* a = gradient ? act.data() + r * hidden_ : scratch.data();
        double* u = scratch.data() + 2 * hidden_;
        if (hidden_ % 16 != 0 || embed_ % 16 != 0 || static_cast<std::size_t>(r + 1) == n)
        {
          embed(t, row(r), embedding(r), a, u);
          if (static_cast<std::size_t>(r + 1) < n) embed(t, row(r + 1), embedding(r + 1), a + hidden_, u);
          continue;
        }
        densePair(row(r), row(r + 1), dimension_, t.w1.data(), c1, hidden_, a, a + hidden_);
        for (std::size_t j = 0; j < 2 * hidden_; ++j) a[j] = a[j] > 0.0 ? a[j] : 0.0;
        densePair(a, a + hidden_, hidden_, t.w2.data(), c2, embed_, u, u + embed_);
        for (std::size_t l = 0; l < 2; ++l)
        {
          double* h = embedding(r + l);
          std::copy_n(row(r + l), dimension_, h);
          for (std::size_t j = 0; j < embed_; ++j) h[dimension_ + j] = std::tanh(u[l * embed_ + j]);
        }
      }
    }

    // Readout on the batch.
    double obj = 0.0;
    const auto w = readout(hp, hn, k, lambda, obj, threads);
    if (!gradient) return obj;

    // d obj / d h: positives 2 w / P; negatives -2 w / N - 2 w (w' c_j) / (N - 1), c_j the centred negative.
    std::vector<double> mn(k, 0.0);
    for (std::size_t r = 0; r < nn; ++r)
      for (std::size_t i = 0; i < k; ++i) mn[i] += hn[r * k + i];
    for (auto& v : mn) v /= static_cast<double>(nn);
    std::vector<double> coef(n);
    for (std::size_t r = 0; r < np; ++r) coef[r] = 2.0 / static_cast<double>(np);
    for (std::size_t r = 0; r < nn; ++r)
    {
      double wc = 0.0;
      for (std::size_t i = 0; i < k; ++i) wc += w[i] * (hn[r * k + i] - mn[i]);
      coef[np + r] = -2.0 / static_cast<double>(nn) - 2.0 * wc / static_cast<double>(nn - 1);
    }

    // Back-propagate per chunk of rows into its own buffer, then sum the chunks in order.
    const std::size_t chunks = (n + CHUNK - 1) / CHUNK, size = parameters_.size();
    // A single worker can reduce each chunk immediately, in the same order as the parallel reduction.
    // Reuse its buffer across chunks instead of allocating one full parameter vector per chunk.
    const bool serial = threads == 1;
    std::vector<double> partial((serial ? 1 : chunks) * size, 0.0);
    gradient->assign(size, 0.0);
#pragma omp parallel for num_threads(threads) schedule(static)
    for (std::ptrdiff_t ch = 0; ch < static_cast<std::ptrdiff_t>(chunks); ++ch)
    {
      double* g = partial.data() + (serial ? 0 : ch * size);
      if (serial) std::fill_n(g, size, 0.0);
      double* g_w1 = g;
      double* g_c1 = g_w1 + hidden_ * dimension_;
      double* g_w2 = g_c1 + hidden_;
      double* g_c2 = g_w2 + embed_ * hidden_;
      // Small networks use only the local array. Larger user-selected widths retain the dynamic path.
      double local[64];
      std::vector<double> storage;
      if (hidden_ > 64) storage.resize(hidden_);
      double* const ga = hidden_ <= 64 ? local : storage.data();
      for (std::size_t r = ch * CHUNK; r < std::min(n, (ch + 1) * CHUNK); ++r)
      {
        const double* hr = embedding(r);
        const double* a = act.data() + r * hidden_;
        std::fill_n(ga, hidden_, 0.0);
        // Element-wise in j (each element keeps its order over e and r); restrict lets the compiler vectorise.
        double* __restrict const gap = ga;
        const double* __restrict const ap = a;
        for (std::size_t e = 0; e < embed_; ++e)
        {
          const double t = hr[dimension_ + e];
          const double ge = coef[r] * w[dimension_ + e] * (1.0 - t * t);
          g_c2[e] += ge;
          if (ge == 0.0) continue;
          double* __restrict const gw = g_w2 + e * hidden_;
          const double* __restrict const we = w2 + e * hidden_;
          for (std::size_t j = 0; j < hidden_; ++j)
          {
            gw[j] += ge * ap[j];
            gap[j] += we[j] * ge;
          }
        }
        for (std::size_t j = 0; j < hidden_; ++j)
        {
          if (!(a[j] > 0.0)) continue;
          g_c1[j] += ga[j];
          double* __restrict const gw = g_w1 + j * dimension_;
          const double gj = ga[j];
          for (std::size_t i = 0; i < dimension_; ++i) gw[i] += gj * hr[i];  // The embedding starts with the input row.
        }
      }
      if (serial)
        for (std::size_t p = 0; p < size; ++p) (*gradient)[p] += g[p];
    }
    if (serial) return obj;
    for (std::size_t ch = 0; ch < chunks; ++ch)
      for (std::size_t p = 0; p < size; ++p) (*gradient)[p] += partial[ch * size + p];
    return obj;
  }

  // ---------------------------------------------------------------------------------------------------------------
  // CrossFitScorer

  std::uint64_t CrossFitScorer::fnv1a(const std::string& s)
  {
    std::uint64_t h = 0xcbf29ce484222325ULL;
    for (unsigned char b : s) h = (h ^ b) * 0x100000001b3ULL;
    return h;
  }

  namespace
  {
    constexpr std::uint32_t NO_ROW = std::numeric_limits<std::uint32_t>::max();

    /// The winner of each precursor among @p rows (all rows if null) with an eligible score (not NOT_KEPT or NaN):
    /// the highest score, ties to the lower row. Sorted by row.
    std::vector<std::uint32_t> precursorWinners(const CrossFitScorer::Input& in, const std::vector<float>& s,
                                                const std::vector<std::uint32_t>* rows = nullptr)
    {
      std::uint32_t np = 0;
      for (std::uint32_t p : in.precursor) np = std::max(np, p + 1);
      std::vector<std::uint32_t> best(np, NO_ROW);
      const auto visit = [&](std::uint32_t r)
      {
        if (!(s[r] > -1e29f)) return;
        auto& b = best[in.precursor[r]];
        if (b == NO_ROW || s[r] > s[b] || (s[r] == s[b] && r < b)) b = r;
      };
      if (rows)
        for (std::uint32_t r : *rows) visit(r);
      else
        for (std::uint32_t r = 0; r < in.rows(); ++r) visit(r);
      std::vector<std::uint32_t> winners;
      for (std::uint32_t b : best)
        if (b != NO_ROW) winners.push_back(b);
      std::sort(winners.begin(), winners.end());
      return winners;
    }

    /// Per-fold decoy tail map: the decoy winner survival as -log((m - i + 1) / (m + 1)), linear between unique decoy
    /// scores up to the top 1 % (at least 10), an exponential tail above with the mean excess as scale, and a linear
    /// extension below the lowest decoy.
    struct TailMap
    {
      double threshold = 0.0, beta = 1e-9, y_threshold = 0.0, slope = 0.0;
      std::vector<double> xs, ys;

      /// @throws RunDataError If @p decoys has 1 to 9 values (@p who names the caller). Requires >= 1 value.
      TailMap(std::vector<double> decoys, const char* who)
      {
        const std::size_t m = decoys.size();
        if (m < 10) throw RunDataError(std::string(who) + ": a fold has fewer than 10 decoy winners.");
        std::sort(decoys.begin(), decoys.end());
        const std::size_t top = std::max<std::size_t>(m / 100, 10);
        threshold = decoys[m - top];
        double excess = 0.0;
        for (std::size_t i = m - top; i < m; ++i) excess += decoys[i] - threshold;
        beta = std::max(excess / static_cast<double>(top), 1e-9);
        const auto neg_log_survival = [&](std::size_t i) { return -std::log(static_cast<double>(m - i + 1) / static_cast<double>(m + 1)); };
        // Knots: unique decoy scores up to the threshold, each with the survival of its first (lowest) index.
        for (std::size_t i = 0; i <= m - top; ++i)
        {
          if (!xs.empty() && decoys[i] == xs.back()) continue;
          xs.push_back(decoys[i]);
          ys.push_back(neg_log_survival(i));
        }
        y_threshold = neg_log_survival(m - top);
        slope = xs.size() > 1 ? (ys[1] - ys[0]) / std::max(xs[1] - xs[0], 1e-12) : 0.0;
      }

      double operator()(double v) const
      {
        if (v > threshold) return y_threshold + (v - threshold) / beta;
        if (v < xs.front()) return xs.size() > 1 ? ys[0] + (v - xs[0]) * slope : ys[0];
        const std::size_t j = static_cast<std::size_t>(std::upper_bound(xs.begin(), xs.end(), v) - xs.begin());
        if (j >= xs.size()) return ys.back();
        return ys[j - 1] + (ys[j] - ys[j - 1]) * (v - xs[j - 1]) / (xs[j] - xs[j - 1]);
      }
    };
  }

  CrossFitScorer::Competition CrossFitScorer::pooledPairedTDC(const Input& input, const std::vector<float>& score,
                                                              const std::vector<std::uint32_t>& rows)
  {
    // Eligibility (as calibrateTail): rows at NOT_KEPT (or NaN) never compete. They keep the default q-value of 1.
    constexpr std::uint32_t NONE = NO_ROW;
    Competition out;
    out.winners = precursorWinners(input, score, &rows);
    std::uint32_t n_pairs = 0;
    for (std::uint32_t r : out.winners) n_pairs = std::max(n_pairs, input.pair[r] + 1);

    // Per-fold standardisation by the decoy winners' median and 1.4826 MAD.
    std::uint8_t n_folds = 0;
    for (std::uint32_t r : out.winners) n_folds = std::max<std::uint8_t>(n_folds, input.fold[r] + 1);
    std::vector<double> centre(n_folds, 0.0), spread(n_folds, 0.0);
    std::vector<bool> present(n_folds, false);
    for (std::uint8_t f = 0; f < n_folds; ++f)
    {
      std::vector<double> d;
      for (std::uint32_t r : out.winners)
      {
        if (input.fold[r] != f) continue;
        present[f] = true;
        if (input.decoy[r]) d.push_back(score[r]);
      }
      if (!present[f]) continue;
      if (d.empty()) throw RunDataError("pooledPairedTDC: a fold has no decoy winners.");
      centre[f] = median(d);
      for (auto& v : d) v = std::abs(v - centre[f]);
      spread[f] = 1.4826 * median(d);
      if (!(spread[f] > 0.0)) throw RunDataError("pooledPairedTDC: a fold has zero decoy spread.");
    }
    const auto standard = [&](std::uint32_t r) { return (score[r] - centre[input.fold[r]]) / spread[input.fold[r]]; };

    // Best member of each pair (ties to the decoy).
    std::vector<std::uint32_t> pair_best(n_pairs, NONE);
    for (std::uint32_t r : out.winners)
    {
      // A target without a library decoy has no opponent and would win its pair automatically.
      if (!input.unpaired.empty() && input.unpaired[r]) continue;
      auto& b = pair_best[input.pair[r]];
      if (b == NONE) { b = r; continue; }
      const double sr = standard(r), sb = standard(b);
      if (sr > sb || (sr == sb && input.decoy[r] && !input.decoy[b])) b = r;
    }
    std::vector<std::pair<double, std::uint32_t>> ranked;
    for (std::uint32_t b : pair_best)
      if (b != NONE) ranked.emplace_back(standard(b), b);
    std::sort(ranked.begin(), ranked.end(), [&](const auto& x, const auto& y)
    {
      if (x.first != y.first) return x.first > y.first;
      if (input.decoy[x.second] != input.decoy[y.second]) return input.decoy[x.second] > input.decoy[y.second];
      return x.second < y.second;
    });
    out.ranked.resize(ranked.size());
    out.q.resize(ranked.size());
    double targets = 0.0, decoys = 0.0;
    for (std::size_t i = 0; i < ranked.size(); ++i)
    {
      out.ranked[i] = ranked[i].second;
      if (input.decoy[ranked[i].second]) decoys += 1.0;
      else targets += 1.0;
      out.q[i] = std::min(1.0, (decoys + 1.0) / std::max(targets, 1.0));
    }
    for (std::size_t i = out.q.size(); i-- > 1;) out.q[i - 1] = std::min(out.q[i - 1], out.q[i]);
    return out;
  }

  std::vector<float> CrossFitScorer::calibrateTail(const Input& input, const std::vector<float>& score)
  {
    const std::size_t n = input.rows();
    std::vector<std::uint32_t> kept;
    for (std::uint32_t r = 0; r < n; ++r)
      if (score[r] > -1e29f) kept.push_back(r);
    const auto winners = pooledPairedTDC(input, score, kept).winners;
    std::vector<float> out(n, NOT_KEPT);
    std::uint8_t n_folds = 0;
    for (std::uint32_t r : kept) n_folds = std::max<std::uint8_t>(n_folds, input.fold[r] + 1);
    for (std::uint8_t f = 0; f < n_folds; ++f)
    {
      std::vector<double> d;
      for (std::uint32_t r : winners)
        if (input.fold[r] == f && input.decoy[r]) d.push_back(score[r]);
      if (d.empty()) continue;
      const TailMap map(std::move(d), "calibrateTail");
      for (std::uint32_t r : kept)
        if (input.fold[r] == f) out[r] = static_cast<float>(map(score[r]));
    }
    return out;
  }

  CrossFitScorer::Competition CrossFitScorer::perFoldCompetition(const Input& in, const std::vector<float>& s)
  {
    constexpr std::uint32_t NONE = std::numeric_limits<std::uint32_t>::max();
    Competition comp;
    std::uint32_t n_pairs = 0;
    for (std::uint32_t p : in.pair) n_pairs = std::max(n_pairs, p + 1);
    std::vector<std::uint32_t> pair_best(n_pairs, NONE);
    comp.winners = precursorWinners(in, s);
    for (std::uint32_t r : comp.winners)
    {
      if (!in.unpaired.empty() && in.unpaired[r]) continue;
      auto& b = pair_best[in.pair[r]];
      if (b == NONE || s[r] > s[b] || (s[r] == s[b] && in.decoy[r] && !in.decoy[b])) b = r;
    }
    std::uint8_t n_folds = 0;
    for (std::uint32_t r : comp.winners) n_folds = std::max<std::uint8_t>(n_folds, in.fold[r] + 1);
    // A fold without decoy winners has no decoy evidence, and tailCompetition cannot calibrate it. Its pairs do not
    // compete, so the q-values, the round selection of gbmRescore and the calibrated score agree on the folds.
    std::vector<std::uint8_t> has_decoy(n_folds, 0);
    for (std::uint32_t r : comp.winners)
      if (in.decoy[r]) has_decoy[in.fold[r]] = 1;
    std::vector<std::vector<std::uint32_t>> by_fold(n_folds);
    for (std::uint32_t b : pair_best)
      if (b != NONE && has_decoy[in.fold[b]]) by_fold[in.fold[b]].push_back(b);
    for (auto& v : by_fold)
    {
      std::sort(v.begin(), v.end(), [&](std::uint32_t a, std::uint32_t b)
      {
        if (s[a] != s[b]) return s[a] > s[b];
        if (in.decoy[a] != in.decoy[b]) return in.decoy[a] > in.decoy[b];
        return a < b;
      });
      std::vector<double> q(v.size());
      double decoys = 0.0, targets = 0.0;
      for (std::size_t i = 0; i < v.size(); ++i)
      {
        (in.decoy[v[i]] ? decoys : targets) += 1.0;
        q[i] = std::min(1.0, (decoys + 1.0) / std::max(targets, 1.0));
      }
      for (std::size_t i = q.size(); i-- > 1;) q[i - 1] = std::min(q[i - 1], q[i]);
      comp.ranked.insert(comp.ranked.end(), v.begin(), v.end());
      comp.q.insert(comp.q.end(), q.begin(), q.end());
    }
    return comp;
  }

  CrossFitScorer::Competition CrossFitScorer::tailCompetition(const Input& in, const std::vector<float>& s, std::vector<float>* calibrated)
  {
    constexpr std::uint32_t NONE = std::numeric_limits<std::uint32_t>::max();
    const std::size_t n = in.rows();
    Competition comp;
    comp.winners = precursorWinners(in, s);
    std::vector<float> c(n, NOT_KEPT);
    std::uint8_t n_folds = 0;
    for (std::uint32_t r : comp.winners) n_folds = std::max<std::uint8_t>(n_folds, in.fold[r] + 1);
    for (std::uint8_t f = 0; f < n_folds; ++f)
    {
      std::vector<double> d;
      for (std::uint32_t r : comp.winners)
        if (in.fold[r] == f && in.decoy[r]) d.push_back(s[r]);
      // A fold without decoy winners has no tail to calibrate on. Its winners keep NOT_KEPT, as in calibrateTail.
      if (d.empty()) continue;
      const TailMap map(std::move(d), "tailCompetition");
      for (std::uint32_t r : comp.winners)
        if (in.fold[r] == f) c[r] = static_cast<float>(map(s[r]));
    }
    std::uint32_t n_pairs = 0;
    for (std::uint32_t r : comp.winners) n_pairs = std::max(n_pairs, in.pair[r] + 1);
    std::vector<std::uint32_t> pair_best(n_pairs, NONE);
    for (std::uint32_t r : comp.winners)
    {
      if (!in.unpaired.empty() && in.unpaired[r]) continue;
      if (!(c[r] > -1e29f)) continue;  // fold without decoy winners: not calibrated, does not compete
      auto& b = pair_best[in.pair[r]];
      if (b == NONE) { b = r; continue; }
      if (c[r] > c[b] || (c[r] == c[b] && in.decoy[r] && !in.decoy[b])) b = r;
    }
    std::vector<std::pair<double, std::uint32_t>> ranked;
    for (std::uint32_t b : pair_best)
      if (b != NONE) ranked.emplace_back(c[b], b);
    std::sort(ranked.begin(), ranked.end(), [&](const auto& x, const auto& y)
    {
      if (x.first != y.first) return x.first > y.first;
      if (in.decoy[x.second] != in.decoy[y.second]) return in.decoy[x.second] > in.decoy[y.second];
      return x.second < y.second;
    });
    comp.ranked.resize(ranked.size());
    comp.q.resize(ranked.size());
    double decoys = 0.0, targets = 0.0;
    for (std::size_t i = 0; i < ranked.size(); ++i)
    {
      comp.ranked[i] = ranked[i].second;
      if (in.decoy[ranked[i].second]) decoys += 1.0;
      else targets += 1.0;
      comp.q[i] = std::min(1.0, (decoys + 1.0) / std::max(targets, 1.0));
    }
    for (std::size_t i = comp.q.size(); i-- > 1;) comp.q[i - 1] = std::min(comp.q[i - 1], comp.q[i]);
    if (calibrated) *calibrated = std::move(c);
    return comp;
  }

  namespace
  {
    struct Fit
    {
      WhitenedNetwork net;
      std::vector<double> w;
      int epochs = 0;
      double criterion = 0.0;
    };

    /// The fold statistics are fitted on all its training windows. Only the rows used to fit a model need
    /// persistent standardised values. Scoring other windows needs one row of scratch space per thread.
    struct StandardizedRows
    {
      const std::vector<float>& features;
      const std::vector<double>& mu;
      const std::vector<double>& sd;

      void get(std::size_t r, float* z) const
      {
        const float* x = features.data() + r * mu.size();
        for (std::size_t j = 0; j < mu.size(); ++j) z[j] = static_cast<float>((x[j] - mu[j]) / sd[j]);
      }
    };

    /// Adam on -objective with early stopping on the validation objective; final readout on the training rows.
    Fit fit(const StandardizedRows& source, const std::vector<std::uint32_t>& rows, const std::vector<std::uint8_t>& label,
            const std::vector<bool>& valid, std::uint64_t seed, const CrossFitScorer::Options& o)
    {
      // Index the compact table in selection order, including repeated seeds. The shuffles therefore draw
      // exactly the same examples in the same order as with the original window indices.
      std::vector<std::uint32_t> tp, tn, vp, vn;
      for (std::size_t i = 0; i < rows.size(); ++i)
      {
        auto& target = valid[i] ? (label[i] ? vp : vn) : (label[i] ? tp : tn);
        target.push_back(static_cast<std::uint32_t>(i));
      }
      if (tp.empty() || tn.size() < 2 || vp.empty() || vn.size() < 2)
      {
        throw RunDataError("CrossFitScorer: too few training or validation rows (" + std::to_string(tp.size()) + "/" +
                           std::to_string(tn.size()) + "/" + std::to_string(vp.size()) + "/" + std::to_string(vn.size()) + ").");
      }
      const std::size_t d = source.mu.size();
      std::vector<float> z(rows.size() * d);
#pragma omp parallel for num_threads(o.threads) schedule(static)
      for (std::ptrdiff_t i = 0; i < static_cast<std::ptrdiff_t>(rows.size()); ++i)
      {
        source.get(rows[i], z.data() + i * d);
      }
      Random rng(seed * 0x9e3779b97f4a7c15ULL + 1);
      Fit f{WhitenedNetwork(d, o.hidden, o.embed, rng.next()), {}, 0, 0.0};
      const std::size_t size = f.net.parameters().size(), k = f.net.outputs();
      std::vector<double> m(size, 0.0), v(size, 0.0), g, best_state;
      const double b1 = 0.9, b2 = 0.999, eps = 1e-8;
      double best = -std::numeric_limits<double>::infinity();
      int stale = 0;
      long step = 0;
      std::vector<std::uint32_t> bp, bn;
      std::vector<const float*> pp, pn;
      const auto pointers = [&](const std::vector<std::uint32_t>& r, std::vector<const float*>& out)
      {
        out.resize(r.size());
        for (std::size_t i = 0; i < r.size(); ++i) out[i] = z.data() + static_cast<std::size_t>(r[i]) * d;
      };
      std::vector<const float*> vpp, vnp;
      pointers(vp, vpp);
      pointers(vn, vnp);
      for (int epoch = 0; epoch < o.max_epochs; ++epoch)
      {
        for (int s = 0; s < o.steps_per_epoch; ++s)
        {
          draw(tp, o.batch_positive, rng, bp);
          draw(tn, o.batch_negative, rng, bn);
          pointers(bp, pp);
          pointers(bn, pn);
          f.net.objective(pp, pn, o.lambda, &g, o.threads);
          ++step;
          const double c1 = 1.0 - std::pow(b1, static_cast<double>(step)), c2 = 1.0 - std::pow(b2, static_cast<double>(step));
          auto& p = f.net.parameters();
          for (std::size_t i = 0; i < size; ++i)
          {
            const double gi = -g[i]; // loss = -objective
            m[i] = b1 * m[i] + (1.0 - b1) * gi;
            v[i] = b2 * v[i] + (1.0 - b2) * gi * gi;
            p[i] -= o.learning_rate * (m[i] / c1) / (std::sqrt(v[i] / c2) + eps);
          }
        }
        f.epochs = epoch + 1;
        const double crit = f.net.objective(vpp, vnp, o.lambda, nullptr, o.threads);
        if (crit > best + 1e-4)
        {
          best = crit;
          stale = 0;
          best_state = f.net.parameters();
        }
        else if (++stale >= o.patience) break;
      }
      f.net.parameters() = best_state;
      f.criterion = best;
      // Final readout on the training rows.
      std::vector<double> hp(tp.size() * k), hn(tn.size() * k);
      const auto t = f.net.transposed();
      const std::size_t hid = f.net.hidden();
#pragma omp parallel num_threads(o.threads)
      {
        std::vector<double> s(hid + f.net.embedded());
#pragma omp for schedule(static)
        for (std::ptrdiff_t i = 0; i < static_cast<std::ptrdiff_t>(tp.size()); ++i)
          f.net.embed(t, z.data() + static_cast<std::size_t>(tp[i]) * d, hp.data() + i * k, s.data(), s.data() + hid);
#pragma omp for schedule(static)
        for (std::ptrdiff_t i = 0; i < static_cast<std::ptrdiff_t>(tn.size()); ++i)
          f.net.embed(t, z.data() + static_cast<std::size_t>(tn[i]) * d, hn.data() + i * k, s.data(), s.data() + hid);
      }
      double obj = 0.0;
      f.w = WhitenedNetwork::readout(hp, hn, k, o.lambda, obj, o.threads);
      return f;
    }

    /// Full and linear scores of the given rows.
    void scoreRows(const Fit& f, const StandardizedRows& source, const std::vector<std::uint32_t>& rows,
                   std::vector<float>& full, std::vector<float>* linear, int threads)
    {
      const std::size_t d = source.mu.size(), k = f.net.outputs();
      const auto t = f.net.transposed();
      const std::size_t hid = f.net.hidden();
#pragma omp parallel num_threads(threads)
      {
        std::vector<float> z(d);
        std::vector<double> h(k), scratch(hid + f.net.embedded());
#pragma omp for schedule(static)
        for (std::ptrdiff_t i = 0; i < static_cast<std::ptrdiff_t>(rows.size()); ++i)
        {
          const std::uint32_t r = rows[i];
          source.get(r, z.data());
          f.net.embed(t, z.data(), h.data(), scratch.data(), scratch.data() + hid);
          double lin = 0.0, s = 0.0;
          for (std::size_t j = 0; j < d; ++j) lin += h[j] * f.w[j];
          s = lin;
          for (std::size_t j = d; j < k; ++j) s += h[j] * f.w[j];
          full[r] = static_cast<float>(s);
          if (linear) (*linear)[r] = static_cast<float>(lin);
        }
      }
    }
  }

  CrossFitScorer::Result CrossFitScorer::run(const Input& in, const Options& o, const std::function<void(const std::string&)>& log)
  {
    const std::size_t n = in.rows(), d = in.dimension;
    if (d == 0 || in.features.size() != n * d || in.pair.size() != n || in.decoy.size() != n || in.fold.size() != n ||
        in.pair_hash.size() != n || (!in.unpaired.empty() && in.unpaired.size() != n))
    {
      throw std::invalid_argument("CrossFitScorer: inconsistent input sizes.");
    }
    if (o.threads < 1) throw std::invalid_argument("CrossFitScorer: threads must be >= 1.");
    std::uint8_t n_folds = 0;
    for (std::uint8_t f : in.fold) n_folds = std::max<std::uint8_t>(n_folds, f + 1);
    if (n_folds < 2) throw std::invalid_argument("CrossFitScorer: needs at least 2 folds.");
    {
      std::vector<int> pair_fold(*std::max_element(in.pair.begin(), in.pair.end()) + 1, -1);
      for (std::size_t r = 0; r < n; ++r)
      {
        int& f = pair_fold[in.pair[r]];
        if (f >= 0 && f != in.fold[r]) throw std::invalid_argument("CrossFitScorer: a pair spans two folds.");
        f = in.fold[r];
      }
    }
    for (const auto& s : in.seeds)
      if (s.row >= n) throw std::invalid_argument("CrossFitScorer: seed row out of range.");

    Result res;
    const auto say = [&](const std::string& line)
    {
      res.log.push_back(line);
      if (log) log(line);
    };
    std::vector<float> raw(n, 0.0f), linear(n, 0.0f);
    // Folds are independent: each standardises by its own training rows, draws from its own seed and
    // writes raw/linear only for its own test rows. They run concurrently, each on an equal share of the threads; every
    // fold computes the same values as when run alone (all kernels are thread-count invariant), and the log lines are
    // emitted in fold order afterwards.
    const int fold_workers = std::min<int>(n_folds, o.threads);
    std::vector<std::string> fold_lines(n_folds);
    std::vector<std::exception_ptr> fold_errors(n_folds);
    const auto runFold = [&](std::uint8_t k, int threads)
    {
      CrossFitScorer::Options fo = o;
      fo.threads = threads;
      std::vector<float> round_score(n, 0.0f);
      std::vector<std::uint32_t> train, test;
      for (std::uint32_t r = 0; r < n; ++r) (in.fold[r] == k ? test : train).push_back(r);
      // Standardise by the training folds (population SD; constant columns keep SD 1).
      std::vector<double> mu(d, 0.0), sd(d, 0.0);
      for (std::uint32_t r : train)
        for (std::size_t j = 0; j < d; ++j) mu[j] += in.features[r * d + j];
      for (auto& v : mu) v /= static_cast<double>(train.size());
      for (std::uint32_t r : train)
        for (std::size_t j = 0; j < d; ++j)
        {
          const double x = in.features[r * d + j] - mu[j];
          sd[j] += x * x;
        }
      for (auto& v : sd)
      {
        v = std::sqrt(v / static_cast<double>(train.size()));
        if (v == 0.0) v = 1.0;
      }
      const StandardizedRows source{in.features, mu, sd};

      // Round 0: seed rows of the training folds.
      std::vector<std::uint32_t> rows;
      std::vector<std::uint8_t> label;
      std::vector<bool> valid;
      for (const auto& s : in.seeds)
      {
        if (in.fold[s.row] == k) continue;
        rows.push_back(s.row);
        label.push_back(s.positive);
        valid.push_back(s.group_hash % 100 < o.validation_percent);
      }
      Fit model = fit(source, rows, label, valid, o.seed + 100 + k, fo);
      std::string line = "fold " + std::to_string(k) + ": r0 " + std::to_string(rows.size()) + " " + std::to_string(model.epochs) +
                         " ep crit " + std::to_string(model.criterion);
      std::size_t last_positives = 0;
      for (std::size_t r = 0, rounds = o.self_q.empty() ? 0 : o.self_q.size() + o.max_extra_rounds; r < rounds; ++r)
      {
        // Rounds after self_q repeat its last q while they find more positives than the previous round trained on, by more
        // than the q share of the positives (a gain inside the expected false positives is noise).
        const double q_max = o.self_q[std::min(r, o.self_q.size() - 1)];
        scoreRows(model, source, train, round_score, nullptr, threads);
        const auto comp = pooledPairedTDC(in, round_score, train);
        rows.clear();
        label.clear();
        valid.clear();
        std::size_t positives = 0;
        for (std::size_t i = 0; i < comp.ranked.size(); ++i)
        {
          if (comp.q[i] <= q_max && !in.decoy[comp.ranked[i]])
          {
            rows.push_back(comp.ranked[i]);
            ++positives;
          }
        }
        if (r >= o.self_q.size() &&
            static_cast<double>(positives) <= static_cast<double>(last_positives) + q_max * static_cast<double>(positives))
        {
          line += " | r" + std::to_string(r + 1) + " pos " + std::to_string(positives) + ": converged";
          break;
        }
        // The first round also keeps the seed positives of the training folds. A weak round-0 model (few seeds, a sparse
        // feature it over-weights) can rank almost no target at q <= self_q[0] in its training folds; its positives alone
        // would then teach the next model little or nothing, and that fold collapses.
        if (r == 0)
        {
          std::unordered_set<std::uint32_t> have(rows.begin(), rows.end());
          for (const auto& s : in.seeds)
            if (s.positive && in.fold[s.row] != k && have.insert(s.row).second) { rows.push_back(s.row); ++positives; }
        }
        for (std::uint32_t w : comp.winners)
          if (in.decoy[w]) rows.push_back(w);
        last_positives = positives;
        label.assign(rows.size(), 0);
        std::fill(label.begin(), label.begin() + positives, 1);
        for (std::uint32_t row : rows) valid.push_back(in.pair_hash[row] % 100 < o.validation_percent);
        // A round with no training or validation positives (a weak run) has nothing to learn from: the fold keeps its
        // current model and stops self-training, so the run reports what that model finds instead of failing.
        try
        {
          model = fit(source, rows, label, valid, o.seed + 200 + 10 * k + r + 1, fo);
        }
        catch (const RunDataError& error)
        {
          line += " | r" + std::to_string(r + 1) + " pos " + std::to_string(positives) + ": keeps r" + std::to_string(r) + " (" + error.what() + ")";
          break;
        }
        line += " | r" + std::to_string(r + 1) + " pos " + std::to_string(positives) + " neg " + std::to_string(rows.size() - positives) +
                " " + std::to_string(model.epochs) + " ep crit " + std::to_string(model.criterion);
      }
      scoreRows(model, source, test, raw, &linear, threads);
      fold_lines[k] = std::move(line);
    };
    {
      std::vector<std::thread> workers;
      std::atomic<int> next_fold{0};
      for (int w = 0; w < fold_workers; ++w)
      {
        // Threads split as evenly as possible; a worker keeps its share for every fold it takes.
        const int share = o.threads / fold_workers + (w < o.threads % fold_workers ? 1 : 0);
        workers.emplace_back([&, share]()
        {
          for (int k; (k = next_fold.fetch_add(1)) < n_folds;)
          {
            try
            {
              runFold(static_cast<std::uint8_t>(k), share);
            }
            catch (...)
            {
              fold_errors[k] = std::current_exception();
            }
          }
        });
      }
      for (auto& t : workers) t.join();
    }
    // A data error skips the run, every other error stops the analysis: a fatal error in any fold is rethrown before
    // a data error of a lower fold, so a RunDataError cannot hide it.
    std::exception_ptr data_error;
    for (const auto& error : fold_errors)
    {
      if (!error) continue;
      try
      {
        std::rethrow_exception(error);
      }
      catch (const RunDataError&)
      {
        if (!data_error) data_error = error;
      }
    }
    if (data_error) std::rethrow_exception(data_error);
    for (std::uint8_t k = 0; k < n_folds; ++k) say(fold_lines[k]);

    // W rule: per precursor the window with the largest linear part (ties: lower row) keeps its full score.
    std::uint32_t n_precursors = 0;
    for (std::uint32_t p : in.precursor) n_precursors = std::max(n_precursors, p + 1);
    constexpr std::uint32_t NONE = std::numeric_limits<std::uint32_t>::max();
    std::vector<std::uint32_t> keep(n_precursors, NONE);
    for (std::uint32_t r = 0; r < n; ++r)
    {
      auto& b = keep[in.precursor[r]];
      if (b == NONE || linear[r] > linear[b]) b = r;
    }
    std::vector<float> kept(n, NOT_KEPT);
    for (std::uint32_t b : keep)
      if (b != NONE) kept[b] = raw[b];

    res.score = calibrateTail(in, kept);
    res.raw_score = std::move(raw);
    res.linear = std::move(linear);
    res.q_value.assign(n, 1.0);
    std::vector<std::uint32_t> all(n);
    std::iota(all.begin(), all.end(), 0u);
    const auto comp = pooledPairedTDC(in, res.score, all);
    for (std::size_t i = 0; i < comp.ranked.size(); ++i) res.q_value[comp.ranked[i]] = comp.q[i];
    return res;
  }
}
