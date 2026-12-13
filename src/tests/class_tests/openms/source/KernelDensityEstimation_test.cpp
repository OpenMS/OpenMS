// --------------------------------------------------------------------------
//                   OpenMS -- Open-Source Mass Spectrometry
// --------------------------------------------------------------------------
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/test_config.h>

#include <OpenMS/MATH/STATISTICS/KernelDensityEstimation.h>
#include <cmath>
#include <algorithm>
#include <fstream>
#include <sstream>
#include <map>
#include <limits>
#include <stdexcept>

using namespace OpenMS;
using namespace OpenMS::Math;

START_TEST(KernelDensityEstimation, "$Id$")

TOLERANCE_ABSOLUTE(1e-6)
TOLERANCE_RELATIVE(1.0 + 1e-6)

/////////////////////////////////////////////////////////////
// bwNrd0 Tests
/////////////////////////////////////////////////////////////

START_SECTION(double bwNrd0(const std::vector<double>&))
{
  // Test with simple uniform data
  std::vector<double> uniform_data;
  for (int i = 0; i < 100; ++i) uniform_data.push_back(static_cast<double>(i));
  double bw = KernelDensityEstimation::bwNrd0(uniform_data);
  TEST_EQUAL(bw > 0.0, true)
  
  // Test with normal-like data (mean=0, sd~1)
  std::vector<double> normal_data = {-2.0, -1.5, -1.0, -0.5, 0.0, 0.5, 1.0, 1.5, 2.0};
  bw = KernelDensityEstimation::bwNrd0(normal_data);
  TEST_EQUAL(bw > 0.0, true)
  // For n=9, bw should be roughly: 0.9 * 1.0 * 9^(-0.2) ≈ 0.583
  // Just verify it's in a reasonable range
  TEST_EQUAL(bw > 0.3 && bw < 1.0, true)
  
  // Test with constant values (zero variance)
  {
    std::vector<double> constant_data(10, 5.0);
    bw = KernelDensityEstimation::bwNrd0(constant_data);
    TEST_EQUAL(bw > 0.0, true) // should return a fallback value
    // Fallback uses IQR/1.34 which can vary
    TEST_EQUAL(bw > 0.0, true)
  }

  // Degenerate data exactly at zero must still receive a positive fallback
  // bandwidth. 
  {
    std::vector<double> zero_constant_data(10, 0.0);
    bw = KernelDensityEstimation::bwNrd0(zero_constant_data);
    TEST_REAL_SIMILAR(bw, 0.9 * std::pow(10.0, -0.2))
  }
  
  // Test with insufficient data
  std::vector<double> single_point = {1.0};
  bw = KernelDensityEstimation::bwNrd0(single_point);
  TEST_REAL_SIMILAR(bw, 0.0)
  
  // Test with NaN and Inf values (should be filtered)
  std::vector<double> with_nan = {1.0, 2.0, std::numeric_limits<double>::quiet_NaN(), 3.0, 
                                   std::numeric_limits<double>::infinity(), 4.0};
  bw = KernelDensityEstimation::bwNrd0(with_nan);
  TEST_EQUAL(bw > 0.0, true)
  
  // Test empty vector
  std::vector<double> empty;
  bw = KernelDensityEstimation::bwNrd0(empty);
  TEST_REAL_SIMILAR(bw, 0.0)
}
END_SECTION

/////////////////////////////////////////////////////////////
// linBin Tests
/////////////////////////////////////////////////////////////

START_SECTION(std::vector<double> linBin(const std::vector<double>&, double, double, std::size_t, const std::vector<double>*))
{
  // Test basic linear binning
  std::vector<double> data = {0.0, 0.5, 1.0};
  auto bins = KernelDensityEstimation::linBin(data, 0.0, 1.0, 3, nullptr);
  TEST_EQUAL(bins.size(), 3)
  // Expected: first bin gets count from 0.0 and part of 0.5
  // middle bin gets parts from 0.5
  // last bin gets count from 1.0
  TEST_EQUAL(bins[0] > 0.0, true)
  TEST_EQUAL(bins[1] > 0.0, true)
  TEST_EQUAL(bins[2] > 0.0, true)
  
  // Total should sum to number of points
  double sum = 0.0;
  for (double v : bins) sum += v;
  TEST_REAL_SIMILAR(sum, 3.0)
  
  // Test with weights
  std::vector<double> weights = {1.0, 2.0, 3.0};
  bins = KernelDensityEstimation::linBin(data, 0.0, 1.0, 3, &weights);
  TEST_EQUAL(bins.size(), 3)
  sum = 0.0;
  for (double v : bins) sum += v;
  TEST_REAL_SIMILAR(sum, 6.0) // sum of weights
  
  // Test out-of-range values are ignored
  std::vector<double> out_of_range = {-1.0, 0.5, 2.0};
  bins = KernelDensityEstimation::linBin(out_of_range, 0.0, 1.0, 5, nullptr);
  sum = 0.0;
  for (double v : bins) sum += v;
  TEST_REAL_SIMILAR(sum, 1.0) // only 0.5 is in range
  
  // Test empty data
  std::vector<double> empty;
  bins = KernelDensityEstimation::linBin(empty, 0.0, 1.0, 5, nullptr);
  TEST_EQUAL(bins.size(), 5)
  sum = 0.0;
  for (double v : bins) sum += v;
  TEST_REAL_SIMILAR(sum, 0.0)
}
END_SECTION

/////////////////////////////////////////////////////////////
// forRt and revRt Tests (FFT forward/inverse)
/////////////////////////////////////////////////////////////

START_SECTION(std::vector<double> forRt(const std::vector<double>&, std::size_t))
{
  // Test forward FFT on simple signal
  std::vector<double> signal = {1.0, 2.0, 3.0, 4.0};
  auto fft_result = KernelDensityEstimation::forRt(signal, 4);
  TEST_EQUAL(fft_result.size(), 4)
  
  // The forward transform is unscaled, so DC is the sum rather than the mean.
  TEST_EQUAL(fft_result[0] > 0.0, true) // DC component should be positive
  
  // Test with zero padding (M > signal.size())
  fft_result = KernelDensityEstimation::forRt(signal, 8);
  TEST_EQUAL(fft_result.size(), 8)
  
  // Test with constant signal (all frequency components should be zero except DC)
  std::vector<double> constant(8, 5.0);
  fft_result = KernelDensityEstimation::forRt(constant, 8);
  TEST_EQUAL(fft_result[0] > 0.0, true) // DC component positive
  // Other real components should be ~0
  for (std::size_t i = 1; i <= 4; ++i)
  {
    TEST_REAL_SIMILAR(fft_result[i], 0.0)
  }
}
END_SECTION

START_SECTION(std::vector<double> revRt(const std::vector<double>&, std::size_t))
{
  // Test round-trip: signal -> FFT -> IFFT should recover signal
  std::vector<double> signal = {1.0, 2.0, 3.0, 4.0, 3.0, 2.0, 1.0, 0.0};
  auto fft_result = KernelDensityEstimation::forRt(signal, 8);
  auto reconstructed = KernelDensityEstimation::revRt(fft_result, 8);
  
  TEST_EQUAL(reconstructed.size(), signal.size())
  for (std::size_t i = 0; i < signal.size(); ++i)
  {
    TEST_REAL_SIMILAR(reconstructed[i], signal[i])
  }
  
  // Test with smaller signal
  std::vector<double> small = {1.0, -1.0, 1.0, -1.0};
  fft_result = KernelDensityEstimation::forRt(small, 4);
  reconstructed = KernelDensityEstimation::revRt(fft_result, 4);
  for (std::size_t i = 0; i < small.size(); ++i)
  {
    TEST_REAL_SIMILAR(reconstructed[i], small[i])
  }
}
END_SECTION

/////////////////////////////////////////////////////////////
// Check the same analytic spectrum at small and large transform sizes.
/////////////////////////////////////////////////////////////

START_SECTION((FFT boundary and large-grid analytic round trips))
{
  for (const std::size_t size : {std::size_t{8}, std::size_t{512}, std::size_t{65536}, std::size_t{131072}, std::size_t{524288}})
  {
    std::vector<double> signal(size);
    for (std::size_t i = 0; i < size; ++i)
    {
      const double phase = 2.0 * Constants::PI * 3.0 * static_cast<double>(i) / static_cast<double>(size);
      signal[i] = 2.0 + std::cos(phase) + 0.5 * std::sin(phase);
    }
    const auto spectrum = KernelDensityEstimation::forRt(signal);
    TEST_EQUAL(spectrum.size(), size)
    // Check amplitude and imaginary sign independently of the inverse transform.
    TEST_REAL_SIMILAR(spectrum[0], 2.0 * size)
    TEST_REAL_SIMILAR(spectrum[3], 0.5 * size)
    TEST_REAL_SIMILAR(spectrum[size / 2 + 3], -0.25 * size)
    std::vector<double> analytic_spectrum(size, 0.0);
    analytic_spectrum[0] = 2.0 * size;
    analytic_spectrum[3] = 0.5 * size;
    analytic_spectrum[size / 2 + 3] = -0.25 * size;
    const auto analytic_recovered = KernelDensityEstimation::revRt(analytic_spectrum);
    const auto recovered = KernelDensityEstimation::revRt(spectrum);
    TEST_EQUAL(recovered.size(), size)
    TEST_EQUAL(analytic_recovered.size(), size)
    double max_error = 0.0;
    double max_inverse_error = 0.0;
    for (std::size_t i = 0; i < size; ++i)
    {
      max_error = std::max(max_error, std::abs(recovered[i] - signal[i]));
      max_inverse_error = std::max(max_inverse_error, std::abs(analytic_recovered[i] - signal[i]));
    }
    TEST_TRUE(max_error < 1e-9)
    TEST_TRUE(max_inverse_error < 1e-9)
  }
}
END_SECTION

START_SECTION((FFT empty, singleton, padding, truncation and invalid-length semantics))
{
  TEST_TRUE(KernelDensityEstimation::forRt({}).empty())
  TEST_TRUE(KernelDensityEstimation::revRt({}).empty())
  TEST_TRUE(KernelDensityEstimation::forRt({7.0}) == std::vector<double>{7.0})
  TEST_TRUE(KernelDensityEstimation::revRt({7.0}) == std::vector<double>{7.0})
  TEST_TRUE(KernelDensityEstimation::forRt({}, 1) == std::vector<double>{0.0})
  TEST_TRUE(KernelDensityEstimation::forRt({std::numeric_limits<double>::quiet_NaN()}) == std::vector<double>{0.0})
  TEST_EXCEPTION(std::invalid_argument, KernelDensityEstimation::revRt({}, 1))
  for (const std::size_t size : {std::size_t{3}, std::size_t{6}, std::size_t{65537}})
  {
    TEST_EXCEPTION(std::invalid_argument, KernelDensityEstimation::forRt({}, size))
    TEST_EXCEPTION(std::invalid_argument, KernelDensityEstimation::revRt(std::vector<double>(size), size))
  }
  TEST_EXCEPTION(std::invalid_argument, KernelDensityEstimation::forRt(std::vector<double>(3)))
  TEST_EXCEPTION(std::invalid_argument, KernelDensityEstimation::revRt(std::vector<double>(3)))
  TEST_EXCEPTION(std::invalid_argument, KernelDensityEstimation::revRt({1.0}, 2))

  const std::vector<double> dirty{2.0, std::numeric_limits<double>::quiet_NaN(),
    std::numeric_limits<double>::infinity(), -3.0, 99.0};
  const auto packed = KernelDensityEstimation::forRt(dirty, 4);
  auto recovered = KernelDensityEstimation::revRt(packed);
  const std::vector<double> sanitized{2.0, 0.0, 0.0, -3.0};
  for (std::size_t i = 0; i < sanitized.size(); ++i)
  {
    TEST_REAL_SIMILAR(recovered[i], sanitized[i])
  }
  auto extended = packed;
  extended.push_back(99.0);
  TEST_TRUE(KernelDensityEstimation::revRt(extended, 4) == recovered)
  recovered = KernelDensityEstimation::revRt(KernelDensityEstimation::forRt({2.0, -3.0}, 4));
  const std::vector<double> padded{2.0, -3.0, 0.0, 0.0};
  for (std::size_t i = 0; i < padded.size(); ++i)
  {
    TEST_REAL_SIMILAR(recovered[i], padded[i])
  }
  // The smallest nontrivial transform has DC and Nyquist, but no imaginary slots.
  const auto pair_packed = KernelDensityEstimation::forRt({2.0, -3.0});
  TEST_REAL_SIMILAR(pair_packed[0], -1.0)
  TEST_REAL_SIMILAR(pair_packed[1], 5.0)
  const auto pair_recovered = KernelDensityEstimation::revRt(pair_packed);
  TEST_REAL_SIMILAR(pair_recovered[0], 2.0)
  TEST_REAL_SIMILAR(pair_recovered[1], -3.0)
}
END_SECTION

START_SECTION((KDE sample count above FFT template limit))
{
  // The sample count, not just an explicit gridsize, must select a large FFT.
  const std::vector<double> samples(265290, 0.0);
  const auto result = KernelDensityEstimation::gridKdeFFT(samples, 1.0, 512, 6.0);
  TEST_EQUAL(result.first.size(), 524288)
  TEST_EQUAL(result.second.size(), 524288)
  const double delta = result.second[1] - result.second[0];
  double integral = 0.0;
  double max_error = 0.0;
  bool finite = true;
  bool positive = true;
  for (std::size_t i = 0; i < result.first.size(); ++i)
  {
    const double density = result.first[i];
    const double position = result.second[i];
    const double expected = std::exp(-0.5 * position * position) / std::sqrt(2.0 * Constants::PI);
    finite = finite && std::isfinite(density);
    positive = positive && density > 0.0;
    integral += density * delta;
    max_error = std::max(max_error, std::abs(density - expected));
  }
  TEST_TRUE(finite)
  TEST_TRUE(positive)
  TEST_REAL_SIMILAR(integral, 1.0)
  TEST_TRUE(max_error < 1e-5)
}
END_SECTION

/////////////////////////////////////////////////////////////
// silvermanKernelFFT Tests
/////////////////////////////////////////////////////////////

START_SECTION(std::vector<double> silvermanKernelFFT(double, std::size_t, double))
{
  // Test basic kernel generation
  double bw = 1.0;
  std::size_t M = 8;
  double range = 10.0;
  
  auto kernel_fft = KernelDensityEstimation::silvermanKernelFFT(bw, M, range);
  TEST_EQUAL(kernel_fft.size(), M)
  
  // DC component (first element) should be 1.0 (normalized kernel integrates to 1)
  TEST_REAL_SIMILAR(kernel_fft[0], 1.0)
  
  // Higher frequencies should decay (Gaussian in frequency domain)
  // First few real components should be < 1.0
  for (std::size_t i = 1; i <= M/2; ++i)
  {
    TEST_EQUAL(kernel_fft[i] <= 1.0, true)
  }
  
  // Test with different bandwidth
  kernel_fft = KernelDensityEstimation::silvermanKernelFFT(0.5, M, range);
  TEST_EQUAL(kernel_fft.size(), M)
  TEST_REAL_SIMILAR(kernel_fft[0], 1.0)
  
  // Test with larger grid
  kernel_fft = KernelDensityEstimation::silvermanKernelFFT(1.0, 64, range);
  TEST_EQUAL(kernel_fft.size(), 64)
}
END_SECTION

/////////////////////////////////////////////////////////////
// gridKdeFFT Tests
/////////////////////////////////////////////////////////////

START_SECTION((gridKdeFFT))
{
  // Test with simple uniform data
  std::vector<double> data;
  for (int i = 0; i < 20; ++i) data.push_back(static_cast<double>(i));
  
  double bw = 1.0;
  std::size_t gridsize = 64;
  auto result = KernelDensityEstimation::gridKdeFFT(data, bw, gridsize, 3.0);
  
  // Note: gridsize is rounded up to power of 2 (64->64, but implementation may use 512)
  TEST_EQUAL(result.first.size(), result.second.size())  // sizes match
  TEST_EQUAL(result.first.size() >= gridsize, true) // at least requested size
  
  // Grid should be sorted
  for (std::size_t i = 1; i < result.second.size(); ++i)
  {
    TEST_EQUAL(result.second[i] > result.second[i-1], true)
  }
  
  // Density values should be non-negative
  for (double v : result.first)
  {
    TEST_EQUAL(v >= 0.0, true)
  }
  
  // Density should integrate to approximately 1.0
  double grid_spacing = (result.second.back() - result.second.front()) / static_cast<double>(result.first.size() - 1);
  double integral = 0.0;
  for (double v : result.first) integral += v * grid_spacing;
  TEST_EQUAL(integral > 0.5 && integral < 2.0, true) // reasonable integration
  
  // Test with single point (should give Gaussian-like shape)
  std::vector<double> single = {0.0};
  result = KernelDensityEstimation::gridKdeFFT(single, 1.0, 32, 3.0);
  TEST_EQUAL(result.first.size() >= 32, true)
  TEST_EQUAL(result.second.size() >= 32, true)
  
  // Peak should be near the data point
  auto max_it = std::max_element(result.first.begin(), result.first.end());
  std::size_t max_idx = std::distance(result.first.begin(), max_it);
  TEST_EQUAL(std::abs(result.second[max_idx]) < 1.0, true) // peak near 0
  
  // Test with two separated peaks
  std::vector<double> bimodal = {-5.0, -4.9, -5.1, 5.0, 4.9, 5.1};
  result = KernelDensityEstimation::gridKdeFFT(bimodal, 0.5, 128, 3.0);
  // Should see two peaks in density
  // (checking for bimodality is complex, so just verify basic properties)
  TEST_EQUAL(result.first.size() >= 128, true)
  
  // Test empty data
  std::vector<double> empty;
  result = KernelDensityEstimation::gridKdeFFT(empty, 1.0, 32, 3.0);
  TEST_EQUAL(result.first.size() >= 32, true)

  const double inf = std::numeric_limits<double>::infinity();
  for (double value : {inf, -inf, std::numeric_limits<double>::quiet_NaN()})
  {
    TEST_EXCEPTION_WITH_MESSAGE(std::invalid_argument, KernelDensityEstimation::gridKdeFFT({0.0, value, 1.0}, 1.0),
                                "gridKdeFFT: input values must be finite")
  }
  TEST_EXCEPTION_WITH_MESSAGE(std::invalid_argument, KernelDensityEstimation::gridKdeFFT(data, 1.0, 64, inf),
                              "gridKdeFFT: grid bounds and width must be finite")
  TEST_EXCEPTION_WITH_MESSAGE(std::invalid_argument, KernelDensityEstimation::gridKdeFFT(single, 1.0, 64, 0.0),
                              "gridKdeFFT: grid has zero width, check bw and cut")
}
END_SECTION

/////////////////////////////////////////////////////////////
// kdeFFTEval Tests
/////////////////////////////////////////////////////////////

START_SECTION((kdeFFTEval))
{
  // Test basic evaluation at data points
  std::vector<double> data = {0.0, 1.0, 2.0, 3.0, 4.0};
  double bw = 1.0;
  
  auto densities = KernelDensityEstimation::kdeFFTEval(data, bw, 64, 3.0);
  TEST_EQUAL(densities.size(), data.size())
  
  // All density values should be positive and finite
  for (double v : densities)
  {
    TEST_EQUAL(v > 0.0, true)
    TEST_EQUAL(std::isfinite(v), true)
  }
  
  // Density should be higher in dense regions
  // For uniform data, densities should be similar
  double mean_density = 0.0;
  for (double v : densities) mean_density += v;
  mean_density /= static_cast<double>(densities.size());
  
  for (double v : densities)
  {
    // Check density is within 50% of mean
    TEST_EQUAL(v > mean_density * 0.5 && v < mean_density * 1.5, true)
  }
  
  // Test with clustered data
  std::vector<double> clustered;
  for (int i = 0; i < 50; ++i) clustered.push_back(0.0 + i * 0.01); // cluster around 0
  for (int i = 0; i < 50; ++i) clustered.push_back(10.0 + i * 0.01); // cluster around 10
  
  densities = KernelDensityEstimation::kdeFFTEval(clustered, 0.5, 128, 3.0);
  TEST_EQUAL(densities.size(), clustered.size())
  
  // Points in first cluster should have similar high density
  double cluster1_mean = 0.0;
  for (std::size_t i = 0; i < 50; ++i) cluster1_mean += densities[i];
  cluster1_mean /= 50.0;
  
  // Points in second cluster should have similar high density
  double cluster2_mean = 0.0;
  for (std::size_t i = 50; i < 100; ++i) cluster2_mean += densities[i];
  cluster2_mean /= 50.0;
  
  // Both clusters should have positive densities
  TEST_EQUAL(cluster1_mean > 0.0, true)
  TEST_EQUAL(cluster2_mean > 0.0, true)
  
  // Test with single point
  std::vector<double> single = {5.0};
  densities = KernelDensityEstimation::kdeFFTEval(single, 1.0, 64, 3.0);
  TEST_EQUAL(densities.size(), 1)
  TEST_EQUAL(densities[0] > 0.0, true)
  
  // Test with identical points (density should be very high)
  std::vector<double> identical(10, 3.0);
  densities = KernelDensityEstimation::kdeFFTEval(identical, 0.5, 64, 3.0);
  TEST_EQUAL(densities.size(), 10)
  for (double v : densities)
  {
    TEST_EQUAL(v > 0.0, true)
    TEST_REAL_SIMILAR(v, densities[0]) // all should be same
  }
  
  // Test empty data
  std::vector<double> empty;
  densities = KernelDensityEstimation::kdeFFTEval(empty, 1.0, 64, 3.0);
  TEST_EQUAL(densities.size(), 0)
  TEST_TRUE(KernelDensityEstimation::kdeFFTEval(empty, KernelDensityEstimation::bwNrd0(empty)).empty())

  // A zero or negative bandwidth, or a zero-width grid around a single point, is rejected
  // instead of reading out of bounds in the spline (issue #11203).
  TEST_EXCEPTION(std::invalid_argument, KernelDensityEstimation::kdeFFTEval(single, 0.0, 64, 3.0))
  TEST_EXCEPTION(std::invalid_argument, KernelDensityEstimation::kdeFFTEval(data, -1.0, 64, 3.0))
  TEST_EXCEPTION(std::invalid_argument, KernelDensityEstimation::kdeFFTEval(single, std::numeric_limits<double>::quiet_NaN(), 64, 3.0))
  TEST_EXCEPTION(std::invalid_argument, KernelDensityEstimation::kdeFFTEval(single, 1.0, 64, 0.0))
  TEST_EXCEPTION(std::invalid_argument, KernelDensityEstimation::gridKdeFFT(single, 0.0, 64, 3.0))
}
END_SECTION

/////////////////////////////////////////////////////////////
// Integration Test: End-to-End KDE Pipeline
/////////////////////////////////////////////////////////////

START_SECTION((Integration test: Full KDE pipeline))
{
  // Generate test data: mixture of two Gaussians
  std::vector<double> data;
  // Component 1: N(0, 1)
  std::vector<double> comp1 = {-2.0, -1.5, -1.0, -0.5, 0.0, 0.5, 1.0};
  // Component 2: N(5, 0.5)
  std::vector<double> comp2 = {4.0, 4.5, 5.0, 5.5, 6.0};
  
  data.insert(data.end(), comp1.begin(), comp1.end());
  data.insert(data.end(), comp2.begin(), comp2.end());
  
  // Step 1: Automatic bandwidth selection
  double bw = KernelDensityEstimation::bwNrd0(data);
  TEST_EQUAL(bw > 0.0, true)
  
  // Step 2: Grid-based KDE
  auto grid_result = KernelDensityEstimation::gridKdeFFT(data, bw, 256, 3.0);
  TEST_EQUAL(grid_result.first.size() >= 256, true)
  TEST_EQUAL(grid_result.second.size() >= 256, true)
  
  // Step 3: Evaluate at data points
  auto point_densities = KernelDensityEstimation::kdeFFTEval(data, bw, 256, 3.0);
  TEST_EQUAL(point_densities.size(), data.size())
  
  // All densities should be positive
  for (double v : point_densities)
  {
    TEST_EQUAL(v > 0.0, true)
    TEST_EQUAL(std::isfinite(v), true)
  }
  
  // Points near mode should have higher density than tails
  // (This is a weak test but checks basic sanity)
  double max_density = *std::max_element(point_densities.begin(), point_densities.end());
  double min_density = *std::min_element(point_densities.begin(), point_densities.end());
  TEST_EQUAL(max_density > min_density, true)
}
END_SECTION

START_SECTION("kde reference (statsmodels) regression")
{
  // Load CSV reference data
  const std::string path = OPENMS_GET_TEST_DATA_PATH("kde_reference_data.csv");
  std::ifstream in(path.c_str());
  TEST_EQUAL(bool(in), true)

  std::string header;
  std::getline(in, header);
  
  struct Row {
    std::string dataset;
    std::size_t data_index;
    double x_value;
    double bandwidth;
    double density;
  };
  
  std::map<std::string, std::vector<Row>> datasets_by_name;
  std::string line;
  
  while (std::getline(in, line))
  {
    if (line.empty()) continue;
    
    std::vector<std::string> parts;
    std::stringstream ss(line);
    std::string item;
    while (std::getline(ss, item, ','))
    {
      if (!item.empty() && item.front() == '"' && item.back() == '"')
        item = StringUtils::substr(item, 1, item.size()-2);
      parts.push_back(item);
    }
    
    if (parts.size() < 5) continue;
    
    Row r;
    r.dataset = parts[0];
    r.data_index = std::stoul(parts[1]);
    r.x_value = std::stod(parts[2]);
    r.bandwidth = std::stod(parts[3]);
    r.density = std::stod(parts[4]);
    
    datasets_by_name[r.dataset].push_back(r);
  }

  TEST_EQUAL(datasets_by_name.empty(), false)

  // Tolerances for quasi-equivalence with statsmodels reference
  // Using Silverman's rule explicitly (same algorithm as OpenMS bwNrd0)
  const double bw_rel_tol = 0.05; // Allow 5% relative error in bandwidth (implementation differences)
  const double dens_rel_tol = 0.05; // Allow 5% relative error in density (FFT/spline/rounding)
  const double dens_abs_tol = 0.005; // Allow 0.005 absolute error in density
  std::size_t total_tests = 0;

  // Test each dataset
  for (auto& [dataset_name, rows] : datasets_by_name)
  {
    // Extract data points and reference results
    std::vector<double> data_points;
    std::vector<double> ref_densities;
    double ref_bw = 0.0;
    
    for (const auto& r : rows)
    {
      data_points.push_back(r.x_value);
      ref_densities.push_back(r.density);
      ref_bw = r.bandwidth; // Same for all rows in dataset
    }
    
    // Compute our bandwidth from the original data points
    double our_bw = KernelDensityEstimation::bwNrd0(data_points);
    TEST_EQUAL(our_bw > 0.0, true)
    
    // Bandwidth should be close to statsmodels (allowing for quantile computation differences)
    double bw_rel_error = (ref_bw > 1e-10) ? std::fabs(our_bw - ref_bw) / ref_bw : std::fabs(our_bw - ref_bw);
    TEST_EQUAL(bw_rel_error <= bw_rel_tol, true)
    
    // Evaluate KDE at data points using our computed bandwidth
    auto our_densities = KernelDensityEstimation::kdeFFTEval(data_points, our_bw);
    TEST_EQUAL(our_densities.size(), ref_densities.size())
    
    // Check quasi-equivalence of density values
    for (std::size_t i = 0; i < ref_densities.size(); ++i)
    {
      // Use relative tolerance for density comparison
      double ref = ref_densities[i];
      double our = our_densities[i];
      double rel_error = (ref > 1e-10) ? std::fabs(our - ref) / std::abs(ref) : std::fabs(our - ref);
      
      // Density matches if within 25% relative error OR 0.05 absolute error
      TEST_EQUAL(rel_error <= dens_rel_tol || std::fabs(our - ref) <= dens_abs_tol, true)
      total_tests++;
    }
  }

}
END_SECTION

START_SECTION("kde density vs scipy.stats.gaussian_kde reference")
{
  // Cross-check kdeFFTEval against scipy.stats.gaussian_kde (issue #9460 §7, L291). The companion
  // statsmodels section above pins the bandwidth rule + FFT KDE; this pins the density values against
  // a second, independent reference (scipy). Reference computed offline with a *fixed* bandwidth so the
  // comparison isolates the density evaluation from the bandwidth rule:
  //   import numpy as np; from scipy.stats import gaussian_kde
  //   data = [0,1,2,3,4,5,6,7,8,9,2.5,3.5,3.0,4.5]; sd = np.std(data, ddof=1)
  //   bw = 1.2298580108  # R nrd0 bandwidth for this data
  //   kde = gaussian_kde(data, bw_method=bw/sd); dens = kde(data)
  // scipy evaluates an exact Gaussian sum while OpenMS uses an FFT grid, so a modest tolerance is used.
  std::vector<double> data = {0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 2.5, 3.5, 3.0, 4.5};
  const double bw = 1.2298580108;
  std::vector<double> scipy_density = {
    0.05184986, 0.08447517, 0.12205155, 0.14815310, 0.14174787, 0.11287841, 0.08684046,
    0.07360770, 0.06438698, 0.04732923, 0.13832075, 0.14919717, 0.14815310, 0.12843312};

  // the fixed bandwidth is the nrd0 bandwidth OpenMS computes for this data (ties it to the rule)
  double our_bw = KernelDensityEstimation::bwNrd0(data);
  TEST_EQUAL(std::fabs(our_bw - bw) / bw <= 0.05, true)

  auto our_density = KernelDensityEstimation::kdeFFTEval(data, bw);
  TEST_EQUAL(our_density.size(), scipy_density.size())
  for (std::size_t i = 0; i < scipy_density.size(); ++i)
  {
    double rel = std::fabs(our_density[i] - scipy_density[i]) / std::fabs(scipy_density[i]);
    TEST_EQUAL(rel <= 0.10 || std::fabs(our_density[i] - scipy_density[i]) <= 0.01, true)
  }
}
END_SECTION

END_TEST
