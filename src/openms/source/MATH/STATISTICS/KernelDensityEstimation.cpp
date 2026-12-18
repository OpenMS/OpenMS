// --------------------------------------------------------------------------
//                   OpenMS -- Open-Source Mass Spectrometry
// --------------------------------------------------------------------------
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#include <algorithm>
#include <bit>
#include <cmath>
#include <complex>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <unsupported/Eigen/FFT>

#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CONCEPT/Macros.h>
#include <OpenMS/MATH/MISC/CubicSpline2d.h>
#include <OpenMS/MATH/STATISTICS/KernelDensityEstimation.h>
#include <OpenMS/MATH/StatisticFunctions.h>

namespace OpenMS
{
  namespace Math
  {

    // Fast linear binning matching statsmodels' endpoint rules (internal helper)
    static std::vector<double> fast_linbin(const std::vector<double>& x, double a, double b, std::size_t M)
    {
      // linear binning with inclusive a, inclusive b into M bins (np.linspace(a,b,M))
      std::vector<double> bins(M, 0.0);
      if (x.empty() || !(b > a)) return bins;
      const double delta = (b - a) / static_cast<double>(M - 1); // linspace with M points has M-1 intervals
      for (double v : x)
      {
        if (!std::isfinite(v)) continue;
        if (v < a || v > b) continue;
        double pos = (v - a) / delta;
        std::size_t left = static_cast<std::size_t>(std::floor(pos));
        if (left >= M - 1)
        {
          bins[M - 1] += 1.0;
          continue;
        }
        double frac = pos - static_cast<double>(left);
        bins[left] += 1.0 - frac;
        bins[left + 1] += frac;
      }
      return bins;
    }

    double KernelDensityEstimation::bwNrd0(const std::vector<double>& x)
    {
      // filter finite
      std::vector<double> xf;
      xf.reserve(x.size());
      for (double v : x) if (std::isfinite(v)) xf.push_back(v);
      const std::size_t n = xf.size();
      if (n < 2) return 0.0;

      // sample standard deviation (ddof=1)
      const double sd = Math::sd(xf.begin(), xf.end());

      // compute percentiles using existing Math::quantile (Type 7, numpy-like linear interpolation)
      std::sort(xf.begin(), xf.end());
      double q25 = Math::quantile(xf.begin(), xf.end(), 0.25);
      double q75 = Math::quantile(xf.begin(), xf.end(), 0.75);
      double iqr = q75 - q25;

      double lo = std::min(sd, iqr / 1.34);
      // Match PyProphet's `lo or hi or abs(x[0]) or 1` fallback chain so that
      // fully degenerate inputs (e.g. all transformed p-values equal to zero)
      // still receive a strictly positive bandwidth instead of collapsing the
      // downstream KDE grid to a zero-width interval.
      if (!(lo > 0.0))
      {
        lo = (sd > 0.0) ? sd : std::abs(xf[0]); // xf has >= 2 elements here
      }
      if (!(lo > 0.0))
      {
        lo = 1.0;
      }

      double bw = 0.9 * lo * std::pow(static_cast<double>(n), -0.2); // Silverman variant used by statsmodels/pyprophet
      return bw;
    }

    std::vector<double> KernelDensityEstimation::linBin(const std::vector<double>& x,
                                                        double xmin,
                                                        double xmax,
                                                        std::size_t nbins,
                                                        const std::vector<double>* weights)
    {
      if (nbins == 0) throw std::invalid_argument("linBin: nbins must be > 0");
      std::vector<double> bins(nbins, 0.0);
      if (x.empty()) return bins;
      if (!(xmax > xmin)) throw std::invalid_argument("linBin: xmax must be > xmin");

      const double width = (xmax - xmin) / static_cast<double>(nbins);
      if (!(width > 0.0)) return bins;

      const bool use_weights = (weights != nullptr && weights->size() == x.size());

      for (std::size_t i = 0; i < x.size(); ++i)
      {
        double v = x[i];
        if (!std::isfinite(v)) continue;
        if (v < xmin || v > xmax) continue; // ignore outside range; include xmax in last bin
        std::size_t idx = static_cast<std::size_t>(std::floor((v - xmin) / width));
        if (idx >= nbins) idx = nbins - 1; // edge case when v == xmax
        bins[idx] += use_weights ? (*weights)[i] : 1.0;
      }

      return bins;
    }

    std::vector<double> KernelDensityEstimation::linBin(const std::vector<double>& x,
                                                        double xmin,
                                                        double xmax,
                                                        std::size_t nbins)
    {
      return KernelDensityEstimation::linBin(x, xmin, xmax, nbins, nullptr);
    }

    std::vector<double> KernelDensityEstimation::forRt(const std::vector<double>& X, std::size_t M)
    {
      if (M == 0) M = X.size();
      if (M == 0) return std::vector<double>();

      if (!std::has_single_bit(M)) throw std::invalid_argument("forRt: M must be a power of two");
      if (M == 1) return {X.empty() || !std::isfinite(X[0]) ? 0.0 : X[0]};

      // Eigen's real transform supplies the unique half-spectrum for every grid size.
      std::vector<double> input(M, 0.0);
      for (std::size_t i = 0; i < std::min(M, X.size()); ++i)
      {
        if (std::isfinite(X[i])) input[i] = X[i];
      }
      Eigen::FFT<double> fft;
      fft.SetFlag(Eigen::FFT<double>::HalfSpectrum);
      std::vector<std::complex<double>> spectrum;
      fft.fwd(spectrum, input);
      const std::size_t half = M / 2;
      std::vector<double> out(M, 0.0);
      // Munro packing omits the zero imaginary DC and Nyquist components.
      for (std::size_t k = 0; k <= half; ++k) out[k] = spectrum[k].real();
      for (std::size_t k = 1; k < half; ++k) out[half + k] = spectrum[k].imag();

      return out;
    }

    std::vector<double> KernelDensityEstimation::revRt(const std::vector<double>& Xp, std::size_t M)
    {
      if (M == 0) M = Xp.size();
      if (M == 0) return std::vector<double>();

      if (!std::has_single_bit(M)) throw std::invalid_argument("revRt: M must be a power of two");
      if (Xp.size() < M) throw std::invalid_argument("revRt: input length must be at least M");
      if (M == 1) return {Xp[0]};

      const std::size_t half = M / 2;
      const std::size_t ny = half + 1;
      std::vector<std::complex<double>> spectrum(ny);
      for (std::size_t k = 0; k < ny; ++k)
      {
        spectrum[k] = {Xp[k], k > 0 && k < half ? Xp[half + k] : 0.0};
      }
      Eigen::FFT<double> fft;
      fft.SetFlag(Eigen::FFT<double>::HalfSpectrum);
      std::vector<double> out;
      // Eigen's default inverse includes 1/M, matching the public round-trip contract.
      fft.inv(out, spectrum, static_cast<Eigen::Index>(M));
      return out;
    }

    std::vector<double> KernelDensityEstimation::silvermanKernelFFT(double bw, std::size_t M, double RANGE)
    {
      if (M == 0) return std::vector<double>();
      const std::size_t half = M / 2;
      const double FAC1 = 2.0 * std::pow(OpenMS::Constants::PI * bw / RANGE, 2);
      // Munro-packed length M: [FAC[0..half], FAC[1..half-1]]
      std::vector<double> out(M, 0.0);
      for (std::size_t k = 0; k <= half; ++k)
      {
        const double j = static_cast<double>(k);
        const double jfac = j * j * FAC1;
        double BC = 1.0 - (j * (OpenMS::Constants::PI / static_cast<double>(M))) * (j * (OpenMS::Constants::PI / static_cast<double>(M))) / 3.0;
        if (!(BC > 0.0)) BC = std::numeric_limits<double>::min();
        out[k] = std::exp(-jfac) / BC;
        // mirror FAC[1..half-1]
        if (k > 0 && k < half) out[half + k] = out[k];
      }
      return out;
    }

    std::pair<std::vector<double>, std::vector<double>> KernelDensityEstimation::gridKdeFFT(const std::vector<double>& x,
                                                                                            double bw,
                                                                                            std::size_t gridsize,
                                                                                            double cut)
    {
      const std::size_t n = x.size();

      if (std::any_of(x.begin(), x.end(), [](double v) { return !std::isfinite(v); }))
      {
        throw std::invalid_argument("gridKdeFFT: input values must be finite");
      }

      // A zero (or negative) bandwidth collapses the grid around a single point to zero
      // width, and the spline built on that grid in kdeFFTEval() then reads out of bounds.
      if (!(bw > 0.0) || !std::isfinite(bw)) throw std::invalid_argument("gridKdeFFT: bandwidth must be positive and finite");

      // M = 2^ceil(log2(max(gridsize, n, 512)))
      std::size_t target = std::max<std::size_t>(gridsize, std::max<std::size_t>(n, 512));
      std::size_t M = std::bit_ceil(target);

      // compute a,b
      double a = 0.0, b = 0.0;
      if (n > 0)
      {
        auto mm = std::minmax_element(x.begin(), x.end());
        a = *mm.first - cut * bw;
        b = *mm.second + cut * bw;
      }
      else
      {
        a = -cut * bw;
        b = cut * bw;
      }
      if (!std::isfinite(b - a))
      {
        throw std::invalid_argument("gridKdeFFT: grid bounds and width must be finite");
      }
      if (!(b > a))
      {
        throw std::invalid_argument("gridKdeFFT: grid has zero width, check bw and cut");
      }
      // build grid (M points linspace a..b)
      std::vector<double> grid(M);
      double delta = (b - a) / static_cast<double>(M - 1);
      for (std::size_t i = 0; i < M; ++i) grid[i] = a + static_cast<double>(i) * delta;

      double RANGE = b - a;

      // linear binning normalized by (delta * n)
      std::vector<double> binned = fast_linbin(x, a, b, M);
      if (n > 0)
      {
        for (double &v : binned) v /= (delta * static_cast<double>(n));
      }

      // FFT-based convolution using Silverman's algorithm (see gridKdeFFT() documentation)
      std::vector<double> Y = KernelDensityEstimation::forRt(binned, M);

      // multiply by Silverman kernel FFT (both have length M)
      const std::vector<double> K = KernelDensityEstimation::silvermanKernelFFT(bw, M, RANGE);
      OPENMS_PRECONDITION(K.size() == Y.size(), "gridKdeFFT: internal size mismatch")
      for (std::size_t i = 0; i < M; ++i) Y[i] *= K[i];

      // inverse
      std::vector<double> dens = KernelDensityEstimation::revRt(Y, M);

      // renormalize to enforce integral 1
      const double sum = std::accumulate(dens.begin(), dens.end(), 0.0);
      if (sum > 0.0 && delta > 0.0)
      {
        double scale = 1.0 / (sum * delta);
        for (double &v : dens) v *= scale;
      }

      return {std::move(dens), std::move(grid)};
    }

    std::vector<double> KernelDensityEstimation::kdeFFTEval(const std::vector<double>& x,
                                                            double bw,
                                                            std::size_t gridsize,
                                                            double cut)
    {
      if (x.empty())
      {
        return {};
      }

      // build grid density
      const auto [dens, grid] = KernelDensityEstimation::gridKdeFFT(x, bw, gridsize, cut);

      // build cubic spline (CubicSpline2d expects sorted x)
      OpenMS::CubicSpline2d spline(grid, dens);

      std::vector<double> out;
      out.reserve(x.size());
      for (double xi : x)
      {
        double val = spline.eval(xi);
        // Clamp negative densities to zero (can occur from extrapolation outside grid range)
        out.push_back(val < 0.0 ? 0.0 : val);
      }
      return out;
    }

  } // namespace Math
} // namespace OpenMS
