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
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/test_config.h>

#include <OpenMS/MATH/STATISTICS/MultipleTesting.h>
#include <OpenMS/MATH/STATISTICS/KernelDensityEstimation.h>
#include <OpenMS/MATH/MISC/CubicSpline2d.h>
#include <fstream>
#include <sstream>
#include <string>
#include <algorithm>
#include <cmath>
#include <limits>

using namespace OpenMS;
using namespace OpenMS::Math;

START_TEST(MultipleTesting, "$Id$")

// loosen tolerances to match the reference comparison used in pyprophet (4 decimal places)
TOLERANCE_ABSOLUTE(1e-4)
TOLERANCE_RELATIVE(1.0 + 1e-4)

START_SECTION(template<class T> std::vector<double> computeModelFDR(const std::vector<T>&))
{
  std::vector<double> data = {0.1, 0.2, 0.3};
  auto f = computeModelFDR<double>(data);
  TEST_EQUAL(f.size(), data.size())
  TEST_REAL_SIMILAR(f[0], 0.1)
  TEST_REAL_SIMILAR(f[1], 0.15)
  TEST_REAL_SIMILAR(f[2], 0.2)

  // The case above is already sorted, unique and NaN-free. The deterministic model-FDR
  // (IPF q-value) path also has to (a) restore the q-values to the original input order,
  // (b) give tied PEPs a single shared q-value via the 'max' rank, and (c) propagate NaN.
  // Reference values were verified with an independent reimplementation of the algorithm
  // (stable argsort -> max-rank -> cumsum -> cumsum[rank-1]/rank, mapped back to input order).

  // (a) unsorted input: the smallest PEP gets the smallest q, written to its ORIGINAL slot
  auto u = computeModelFDR<double>(std::vector<double>{0.3, 0.1, 0.2});
  TEST_EQUAL(u.size(), 3)
  TEST_REAL_SIMILAR(u[0], 0.2)   // PEP 0.3 (largest)
  TEST_REAL_SIMILAR(u[1], 0.1)   // PEP 0.1 (smallest)
  TEST_REAL_SIMILAR(u[2], 0.15)  // PEP 0.2

  // (b) ties: tied PEPs share one q-value (= cumulative-sum-at-the-last-tie / max-rank = 0.5/3)
  auto t = computeModelFDR<double>(std::vector<double>{0.1, 0.2, 0.2, 0.3});
  TEST_EQUAL(t.size(), 4)
  TEST_REAL_SIMILAR(t[0], 0.1)
  TEST_REAL_SIMILAR(t[1], 1.0 / 6.0)
  TEST_REAL_SIMILAR(t[2], 1.0 / 6.0)
  TEST_REAL_SIMILAR(t[3], 0.2)

  // unsorted + ties combined
  auto ut = computeModelFDR<double>(std::vector<double>{0.3, 0.2, 0.2, 0.1});
  TEST_EQUAL(ut.size(), 4)
  TEST_REAL_SIMILAR(ut[0], 0.2)
  TEST_REAL_SIMILAR(ut[1], 1.0 / 6.0)
  TEST_REAL_SIMILAR(ut[2], 1.0 / 6.0)
  TEST_REAL_SIMILAR(ut[3], 0.1)

  // (c) any NaN in the input -> all-NaN output (propagate)
  const double NaN = std::numeric_limits<double>::quiet_NaN();
  auto nanres = computeModelFDR<double>(std::vector<double>{0.1, NaN, 0.2});
  TEST_EQUAL(nanres.size(), 3)
  for (double x : nanres) { TEST_EQUAL(std::isnan(x), true) }

  // empty input -> empty output
  TEST_EQUAL(computeModelFDR<double>(std::vector<double>{}).size(), 0)
}
END_SECTION

START_SECTION("pNorm: pyprophet reference vector")
{
  std::vector<double> stat = {0, 1, 3, 2, 0.1, 0.5, 0.6, 0.3, 0.5, 0.6, 0.2, 0.5};
  std::vector<double> stat0 = {0.4, 0.2, 0.5, 1, 0.5, 0.7, 0.2, 0.4};
  auto out = pNorm(stat, stat0);
  std::vector<double> expected = {9.674763e-01, 2.621760e-02, 0.0, 5.201675e-09, 9.287418e-01, 4.811347e-01, 3.351438e-01, 7.610205e-01, 4.811347e-01, 3.351438e-01, 8.617105e-01, 4.811347e-01};
  TEST_EQUAL(out.size(), expected.size())
  for (std::size_t i = 0; i < out.size(); ++i) TEST_REAL_SIMILAR(out[i], expected[i]);
}
END_SECTION

START_SECTION("lfdr CSV reference (pyprophet) regression")
{
  // load CSV
  const std::string path = OPENMS_GET_TEST_DATA_PATH("test_lfdr_ref_data.csv");
  std::ifstream in(path.c_str());
  TEST_EQUAL(bool(in), true)

  std::string header;
  std::getline(in, header);
  struct Row { double p; double lfdr_default; double lfdr_monotone_false; double lfdr_transf_logit; double lfdr_eps; };
  std::vector<Row> rows;
  std::string line;
  while (std::getline(in, line))
  {
    if (line.empty()) continue;
    std::vector<std::string> parts;
    std::stringstream ss(line);
    std::string item;
    while (std::getline(ss, item, ','))
    {
      // strip optional quotes
      if (!item.empty() && item.front() == '"' && item.back() == '"') item = StringUtils::substr(item, 1, item.size()-2);
      parts.push_back(item);
    }
    if (parts.size() < 5) continue;
    Row r;
    r.p = std::stod(parts[0]);
    r.lfdr_default = std::stod(parts[1]);
    r.lfdr_monotone_false = std::stod(parts[2]);
    r.lfdr_transf_logit = std::stod(parts[3]);
    r.lfdr_eps = std::stod(parts[4]);
    rows.push_back(r);
  }

  TEST_EQUAL(rows.empty(), false)

  // sort by p ascending
  std::sort(rows.begin(), rows.end(), [](const Row &a, const Row &b){ return a.p < b.p; });

  std::vector<double> pvec, ref_default, ref_monotone_false, ref_logit, ref_eps;
  pvec.reserve(rows.size()); ref_default.reserve(rows.size()); ref_monotone_false.reserve(rows.size()); ref_logit.reserve(rows.size()); ref_eps.reserve(rows.size());
  for (auto &r : rows) { pvec.push_back(r.p); ref_default.push_back(r.lfdr_default); ref_monotone_false.push_back(r.lfdr_monotone_false); ref_logit.push_back(r.lfdr_transf_logit); ref_eps.push_back(r.lfdr_eps); }

  const double pi0 = 0.669926026474838;
  auto out_def = lfdr(pvec, pi0);
  auto out_monofalse = lfdr(pvec, pi0, true, false);
  auto out_logit = lfdr(pvec, pi0, true, true, "logit");
  auto out_eps = lfdr(pvec, pi0, true, true, "probit", 1.5, std::pow(10.0, -2));

  TEST_EQUAL(out_def.size(), ref_default.size())
  TEST_EQUAL(out_monofalse.size(), ref_monotone_false.size())
  TEST_EQUAL(out_logit.size(), ref_logit.size())
  TEST_EQUAL(out_eps.size(), ref_eps.size())

  const double tol = 1e-2; // match python test decimal=2
  for (std::size_t i = 0; i < ref_default.size(); ++i)
  {
    TEST_EQUAL(std::fabs(out_def[i] - ref_default[i]) <= tol, true);
    TEST_EQUAL(std::fabs(out_monofalse[i] - ref_monotone_false[i]) <= tol, true);
    TEST_EQUAL(std::fabs(out_logit[i] - ref_logit[i]) <= tol, true);
    TEST_EQUAL(std::fabs(out_eps[i] - ref_eps[i]) <= tol, true);
  }
}
END_SECTION

START_SECTION("pemp: pyprophet reference vector")
{
  std::vector<double> stat = {0, 1, 3, 2, 0.1, 0.5, 0.6, 0.3, 0.5, 0.6, 0.2, 0.5};
  std::vector<double> stat0 = {0.4, 0.2, 0.5, 1, 0.5, 0.7, 0.2, 0.4};
  auto out = pEmp<double>(stat, stat0);
  std::vector<double> expected = {1.0, 0.125, 0.125, 0.125, 1.0, 0.25, 0.25, 0.75, 0.25, 0.25, 0.75, 0.25};
  TEST_EQUAL(out.size(), expected.size())
  for (std::size_t i = 0; i < out.size(); ++i) TEST_REAL_SIMILAR(out[i], expected[i]);
}
END_SECTION

START_SECTION("lfdr basic checks (probit & logit)")
{
  std::vector<double> p = {0.001, 0.01, 0.05, 0.2, 0.8, 0.95};
  double pi0 = 0.8;

  auto out_probit = lfdr(p, pi0, true, true, "probit", 1.5, 1e-8, 256, 3.0);
  TEST_EQUAL(out_probit.size(), p.size())
  // values in [0,1] and finite
  for (std::size_t i = 0; i < out_probit.size(); ++i)
  {
    TEST_EQUAL(std::isfinite(out_probit[i]), true);
    TEST_EQUAL(out_probit[i] >= 0.0, true);
    TEST_EQUAL(out_probit[i] <= 1.0, true);
  }
  // monotonic non-decreasing in p
  std::vector<std::size_t> idx(p.size()); for (std::size_t i = 0; i < p.size(); ++i) idx[i] = i;
  std::stable_sort(idx.begin(), idx.end(), [&](std::size_t a, std::size_t b){ return p[a] < p[b]; });
  for (std::size_t i = 1; i < idx.size(); ++i) TEST_EQUAL(out_probit[idx[i]] >= out_probit[idx[i-1]], true);

  auto out_logit = lfdr(p, pi0, true, true, "logit", 1.5, 1e-8, 256, 3.0);
  TEST_EQUAL(out_logit.size(), p.size())
  for (double v : out_logit) { TEST_EQUAL(std::isfinite(v), true); TEST_EQUAL(v >= 0.0, true); TEST_EQUAL(v <= 1.0, true); }
}
END_SECTION

START_SECTION("bw_nrd0: pyprophet reference value")
{
  std::vector<double> stat = {0, 1, 3, 2, 0.1, 0.5, 0.6, 0.3, 0.5, 0.6, 0.2, 0.5};
  double bw = KernelDensityEstimation::bwNrd0(stat);
  TEST_REAL_SIMILAR(bw, 0.1736562)
}
END_SECTION

START_SECTION("forrt/revrt roundtrip small")
{
  std::vector<double> x = {0.0, 1.0, 2.0, 3.0};
  auto Xp = KernelDensityEstimation::forRt(x, x.size());
  auto xr = KernelDensityEstimation::revRt(Xp, x.size());
  TEST_EQUAL(xr.size(), x.size())
  for (std::size_t i = 0; i < x.size(); ++i)
  {
    TEST_REAL_SIMILAR(xr[i], x[i]);
  }
}
END_SECTION

START_SECTION("pi0est: pyprophet reference checks")
{
  // load CSV used by pyprophet tests
  const std::string path = OPENMS_GET_TEST_DATA_PATH("test_lfdr_ref_data.csv");
  std::ifstream in(path.c_str());
  TEST_EQUAL(bool(in), true)
  std::string header;
  std::getline(in, header);
  std::vector<double> pvec;
  std::string line;
  while (std::getline(in, line))
  {
    if (line.empty()) continue;
    std::vector<std::string> parts;
    std::stringstream ss(line);
    std::string item;
    while (std::getline(ss, item, ','))
    {
      if (!item.empty() && item.front() == '"' && item.back() == '"') item = StringUtils::substr(item, 1, item.size()-2);
      parts.push_back(item);
    }
    if (parts.empty()) continue;
    pvec.push_back(std::stod(parts[0]));
  }
  // sort ascending
  std::sort(pvec.begin(), pvec.end());

  // expected values from pyprophet tests
  auto res1 = pi0Est(pvec, std::vector<double>{0.4});
  TEST_REAL_SIMILAR(res1.pi0, 0.697161)

  auto res2 = pi0Est(pvec);
  TEST_REAL_SIMILAR(res2.pi0, 0.6685638)

  // lambda grid 0.4..0.95 step 0.05 with smooth_log_pi0=true
  // This matches PyProphet's test: pi0Est(stat['p'], lambda_=np.arange(0.4,1.0,0.05), smooth_log_pi0=True)
  std::vector<double> lambda_v;
  for (double l = 0.4; l < 1.0 - 1e-12; l += 0.05) lambda_v.push_back(l);
  auto res3 = pi0Est(pvec, lambda_v, "smoother", 3, true);  // smooth_log_pi0=true
  TEST_REAL_SIMILAR(res3.pi0, 0.6658949)
}
END_SECTION

START_SECTION(double bwNrd0(const std::vector<double>&))
{
  std::vector<double> x = {0.0, 1.0, 2.0, 3.0, 4.0};
  double bw = KernelDensityEstimation::bwNrd0(x);
  // Expected value matching numpy.percentile + statsmodels/pyprophet convention (0.9 factor)
  TEST_REAL_SIMILAR(bw, 0.9735846228506357)
}
END_SECTION

START_SECTION(std::vector<double> linBin(const std::vector<double>&, double, double, std::size_t, const std::vector<double>*))
{
  std::vector<double> x = {0.1, 0.4, 0.9};
  auto bins = KernelDensityEstimation::linBin(x, 0.0, 1.0, 5, nullptr);
  TEST_EQUAL(bins.size(), 5)
  // width = 0.2 -> indices: 0,2,4
  TEST_REAL_SIMILAR(bins[0], 1.0)
  TEST_REAL_SIMILAR(bins[1], 0.0)
  TEST_REAL_SIMILAR(bins[2], 1.0)
  TEST_REAL_SIMILAR(bins[3], 0.0)
  TEST_REAL_SIMILAR(bins[4], 1.0)

  std::vector<double> w = {2.0, 3.0, 5.0};
  auto bins_w = KernelDensityEstimation::linBin(x, 0.0, 1.0, 5, &w);
  TEST_REAL_SIMILAR(bins_w[0], 2.0)
  TEST_REAL_SIMILAR(bins_w[2], 3.0)
  TEST_REAL_SIMILAR(bins_w[4], 5.0)
}
END_SECTION

START_SECTION(std::vector<double> pNorm(const std::vector<double>&, const std::vector<double>&))
{
  std::vector<double> stat0 = {0.0, 1.0}; // mu=0.5, sample sd = sqrt(0.5)
  std::vector<double> stat = {0.5, 1.5, -0.5, std::numeric_limits<double>::quiet_NaN()};

  auto out = pNorm(stat, stat0);
  TEST_EQUAL(out.size(), stat.size());

  // compute expected values
  double mu = 0.5;
  double var = 0.5; // (0-0.5)^2 + (1-0.5)^2 = 0.5, ddof=1 => /1 = 0.5
  double sigma = std::sqrt(var);
  const double sqrt2 = std::sqrt(2.0);

  // first value equals mu -> tail = 0.5
  double z0 = (stat[0] - mu) / sigma;
  double expected0 = 1.0 - 0.5 * (1.0 + std::erf(z0 / sqrt2));
  TEST_REAL_SIMILAR(out[0], expected0);

  double z1 = (stat[1] - mu) / sigma;
  double expected1 = 1.0 - 0.5 * (1.0 + std::erf(z1 / sqrt2));
  TEST_REAL_SIMILAR(out[1], expected1);

  double z2 = (stat[2] - mu) / sigma;
  double expected2 = 1.0 - 0.5 * (1.0 + std::erf(z2 / sqrt2));
  TEST_REAL_SIMILAR(out[2], expected2);

  // NaN propagated
  TEST_EQUAL(std::isnan(out[3]), true);
}
END_SECTION

START_SECTION(template<class T> std::vector<double> pEmp(const std::vector<T>&, const std::vector<T>&))
{
  std::vector<double> stat = {0.9, 0.8};
  std::vector<double> stat0 = {0.1, 0.2};
  auto p = pEmp<double>(stat, stat0);
  TEST_EQUAL(p.size(), stat.size())
  TEST_REAL_SIMILAR(p[0], 0.5)
  TEST_REAL_SIMILAR(p[1], 0.5)
}
END_SECTION

START_SECTION("edge cases: ties, single lambda, integral PEPs, NaN and ties in lfdr")
{
  // pEmp with ties within stat and between stat and stat0 (stable descending argsort, 'average' ranks)
  auto pe = pEmp<double>(std::vector<double>{3.0, 1.0, 2.0, 2.0}, std::vector<double>{2.5, 0.5, 2.0});
  TEST_EQUAL(pe.size(), 4)
  TEST_REAL_SIMILAR(pe[0], 1.0 / 3.0) // clamped to 1/m0
  TEST_REAL_SIMILAR(pe[1], 2.0 / 3.0)
  TEST_REAL_SIMILAR(pe[2], 1.0 / 3.0)
  TEST_REAL_SIMILAR(pe[3], 1.0 / 3.0)

  // computeModelFDR for an integral type (no NaN check) with ties
  auto fi = computeModelFDR<int>(std::vector<int>{2, 1, 2});
  TEST_EQUAL(fi.size(), 3)
  TEST_REAL_SIMILAR(fi[0], 5.0 / 3.0)
  TEST_REAL_SIMILAR(fi[1], 1.0)
  TEST_REAL_SIMILAR(fi[2], 5.0 / 3.0)

  // pi0Est with a single lambda: no smoothing, pi0_lambda holds the clamped estimate
  auto single = MultipleTesting::pi0Est(std::vector<double>{0.1, 0.2, 0.6, 0.9}, std::vector<double>{0.2});
  TEST_REAL_SIMILAR(single.pi0, 0.9375)
  TEST_EQUAL(single.pi0_lambda.size(), 1)
  TEST_REAL_SIMILAR(single.pi0_lambda[0], 0.9375)
  TEST_FALSE(single.pi0_smooth)
  auto single_clamped = MultipleTesting::pi0Est(std::vector<double>{0.1, 0.6, 0.7, 0.9}, std::vector<double>{0.5});
  TEST_EQUAL(single_clamped.pi0, 1.0)
  TEST_EQUAL(single_clamped.pi0_lambda[0], 1.0)

  // lfdr with tied p-values and a NaN: NaN stays at its slot, ties get equal values,
  // and with monotone = true lfdr is non-decreasing in p
  const double NaN = std::numeric_limits<double>::quiet_NaN();
  const std::vector<double> pv = {0.5, 0.01, NaN, 0.5, 0.02, 0.9, 0.01, 0.3, 0.05, 0.7, 0.001, 0.2};
  for (auto transf : {MultipleTesting::LfdrTransform::Probit, MultipleTesting::LfdrTransform::Logit})
  {
    auto lf = MultipleTesting::lfdr(pv, 0.8, true, true, transf);
    TEST_EQUAL(lf.size(), pv.size())
    TEST_TRUE(std::isnan(lf[2]))
    TEST_EQUAL(lf[0], lf[3])
    TEST_EQUAL(lf[1], lf[6])
    std::vector<std::size_t> idx;
    for (std::size_t i = 0; i < pv.size(); ++i) if (i != 2) idx.push_back(i);
    std::stable_sort(idx.begin(), idx.end(), [&](std::size_t a, std::size_t b) { return pv[a] < pv[b]; });
    for (std::size_t k = 1; k < idx.size(); ++k) { TEST_TRUE(lf[idx[k - 1]] <= lf[idx[k]]) }
  }
}
END_SECTION

START_SECTION(std::vector<double> qValue(const std::vector<double>&, double, bool))
{
  std::vector<double> p = {0.01, 0.02, 0.03};
  double pi0 = 1.0;
  auto q = qValue(p, pi0, false);
  TEST_EQUAL(q.size(), p.size())
  TEST_REAL_SIMILAR(q[0], 0.03)
  TEST_REAL_SIMILAR(q[1], 0.03)
  TEST_REAL_SIMILAR(q[2], 0.03)
}
END_SECTION

START_SECTION(Pi0Result pi0Est(const std::vector<double>&, const std::vector<double>&))
{
  std::vector<double> p = {0.9, 0.8, 0.85, 0.95};
  // Choose lambda grid such that all p >= lambda -> estimator becomes clipped to 1
  std::vector<double> lambda = {0.5, 0.6};
  auto res = pi0Est(p, lambda);
  TEST_EQUAL(res.pi0, 1.0)
}
END_SECTION

START_SECTION("bootstrap pi0: default R qvalue quantile and PyProphet np.percentile(pi0, 0.1) option")
{
  // Default: nearest-rank 10 % quantile (R qvalue::pi0est) selects 0.5.
  // Option: pinned PyProphet 4344e2b pi0est(p, np.arange(0.1, 0.5, 0.05), pi0_method="bootstrap")
  // uses np.percentile(pi0, 0.1) and selects 0.47619.
  const std::vector<double> p = {0.236068, 0.013156, 0.623059, 0.105245, 0.000733, 0.355202, 0.034722, 0.84196,
                                 0.177794, 0.005865, 0.508884, 0.072203, 4.1e-05,  0.277775, 0.019795, 0.701514,
                                 0.129999, 0.001935, 0.409586, 0.046921, 0.937491, 0.212507, 0.009908, 0.577626};
  const std::vector<double> lambda = {0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45};
  auto res = pi0Est(p, lambda, "bootstrap");
  TEST_REAL_SIMILAR(res.pi0, 0.5)
  auto res_default = MultipleTesting::pi0Est(p, lambda, MultipleTesting::Pi0Method::Bootstrap);
  TEST_REAL_SIMILAR(res_default.pi0, 0.5)
  auto res_pyprophet = MultipleTesting::pi0Est(p, lambda, MultipleTesting::Pi0Method::Bootstrap, 3, false, 0.001, true);
  TEST_REAL_SIMILAR(res_pyprophet.pi0, 0.4761904761904762)
  TEST_EXCEPTION(std::invalid_argument, MultipleTesting::pi0Est(p, lambda, MultipleTesting::Pi0Method::Bootstrap, 3, false, 1.5))
}
END_SECTION

START_SECTION("R reference qvalue CSV matches C++ implementation")
{
  // load CSV
  const std::string path = OPENMS_GET_TEST_DATA_PATH("test_qvalue_ref_data.csv");
  std::ifstream in(path.c_str());
  TEST_EQUAL(bool(in), true)

  std::string header;
  std::getline(in, header);
  // read rows
  struct Row { double p; double qd; double qpfdr; };
  std::vector<Row> rows;
  std::string line;
  while (std::getline(in, line))
  {
    if (line.empty()) continue;
    // simple CSV split by comma, remove optional quotes
    std::vector<std::string> parts;
    std::stringstream ss(line);
    std::string item;
    while (std::getline(ss, item, ','))
    {
      // strip quotes
      if (!item.empty() && item.front() == '"' && item.back() == '"') item = StringUtils::substr(item, 1, item.size()-2);
      parts.push_back(item);
    }
    if (parts.size() < 3) continue;
    Row r;
    r.p = std::stod(parts[0]);
    r.qd = std::stod(parts[1]);
    r.qpfdr = std::stod(parts[2]);
    rows.push_back(r);
  }

  TEST_EQUAL(rows.empty(), false)

  // sort by p ascending to match pyprophet behavior
  std::sort(rows.begin(), rows.end(), [](const Row &a, const Row &b){ return a.p < b.p; });

  std::vector<double> pvec, qd_ref, qpfdr_ref;
  pvec.reserve(rows.size()); qd_ref.reserve(rows.size()); qpfdr_ref.reserve(rows.size());
  for (auto &r : rows) { pvec.push_back(r.p); qd_ref.push_back(r.qd); qpfdr_ref.push_back(r.qpfdr); }

  const double pi0 = 0.669926026474838;
  auto q_def = qValue(pvec, pi0, false);
  auto q_pf = qValue(pvec, pi0, true);

  TEST_EQUAL(q_def.size(), qd_ref.size())
  TEST_EQUAL(q_pf.size(), qpfdr_ref.size())

  for (std::size_t i = 0; i < q_def.size(); ++i)
  {
    TEST_REAL_SIMILAR(q_def[i], qd_ref[i]);
    TEST_REAL_SIMILAR(q_pf[i], qpfdr_ref[i]);
  }
}
END_SECTION

START_SECTION("silvermanKernelFFT properties")
{
  // basic sanity checks
  std::size_t M = 8;
  double bw = 1.0;
  double RANGE = 10.0;
  auto K = KernelDensityEstimation::silvermanKernelFFT(bw, M, RANGE);
  TEST_EQUAL(K.size(), M)
  // K[0] should equal 1 (exp(0)/BC with BC==1)
  TEST_REAL_SIMILAR(K[0], 1.0)
  // positive and decreasing for first half
  std::size_t half = M / 2;
  for (std::size_t k = 0; k <= half; ++k)
  {
    TEST_EQUAL(std::isfinite(K[k]), true)
    TEST_EQUAL(K[k] > 0.0, true)
    if (k > 0) TEST_EQUAL(K[k] <= K[k-1], true);
  }
  // symmetry in Munro-packed layout: K[1..half-1] mirrored at K[half+1..]
  for (std::size_t k = 1; k < half; ++k)
  {
    TEST_REAL_SIMILAR(K[k], K[half + k]);
  }
}
END_SECTION

START_SECTION("gridKdeFFT basic integration and sizes")
{
  std::vector<double> x = {0.0, 1.0, 2.0};
  double bw = KernelDensityEstimation::bwNrd0(x);
  auto res = KernelDensityEstimation::gridKdeFFT(x, bw, 64, 3.0);
  auto dens = res.first;
  auto grid = res.second;
  TEST_EQUAL(dens.size(), grid.size())
  TEST_EQUAL(dens.empty(), false)
  // integral should be ~1.0
  double delta = grid.size() > 1 ? (grid[1] - grid[0]) : 1.0;
  double sum = 0.0;
  for (double v : dens) { TEST_EQUAL(std::isfinite(v), true); TEST_EQUAL(v >= 0.0, true); sum += v; }
  TEST_REAL_SIMILAR(sum * delta, 1.0)
}
END_SECTION

START_SECTION("kdeFFTEval matches spline-interpolated grid density at sample points")
{
  std::vector<double> x = {0.0, 1.0, 2.0};
  double bw = KernelDensityEstimation::bwNrd0(x);
  auto res = KernelDensityEstimation::gridKdeFFT(x, bw, 64, 3.0);
  auto dens = res.first;
  auto grid = res.second;

  // expected values: spline(grid, dens) evaluated at original sample points x
  OpenMS::CubicSpline2d spline(grid, dens);
  std::vector<double> expected;
  for (double xi : x) expected.push_back(spline.eval(xi));

  // evaluate KDE at sample points using kdeFFTEval (x used as both data and query)
  auto y = KernelDensityEstimation::kdeFFTEval(x, bw, 64, 3.0);
  TEST_EQUAL(y.size(), expected.size())
  for (std::size_t i = 0; i < expected.size(); ++i) TEST_REAL_SIMILAR(y[i], expected[i]);
}
END_SECTION

START_SECTION("lfdr rejects invalid adjustments before density estimation")
{
  for (auto transf : {MultipleTesting::LfdrTransform::Probit, MultipleTesting::LfdrTransform::Logit})
  {
    for (double adj : {0.0, -1.0, std::numeric_limits<double>::quiet_NaN()})
    {
      TEST_EXCEPTION_WITH_MESSAGE(std::invalid_argument, MultipleTesting::lfdr({0.3, 0.7}, 1.0, true, true, transf, adj),
                                  "lfdr: adj must be positive")
    }
  }
}
END_SECTION

START_SECTION("lfdr reports non-finite logit values when eps is zero")
{
  TEST_EXCEPTION_WITH_MESSAGE(std::invalid_argument,
                              MultipleTesting::lfdr({0.0, 0.5}, 1.0, true, true, MultipleTesting::LfdrTransform::Logit, 1.5, 0.0),
                              "gridKdeFFT: input values must be finite")
}
END_SECTION

START_SECTION("lfdr with fewer than two finite p-values (issue #11203)")
{
  // Used to segfault: one finite value gives a zero bandwidth and a zero-width KDE grid.
  const double NaN = std::numeric_limits<double>::quiet_NaN();
  for (auto transf : {MultipleTesting::LfdrTransform::Probit, MultipleTesting::LfdrTransform::Logit})
  {
    TEST_EXCEPTION(std::invalid_argument, MultipleTesting::lfdr(std::vector<double>{0.3}, 1.0, true, true, transf))
    TEST_EXCEPTION(std::invalid_argument, MultipleTesting::lfdr(std::vector<double>{0.3, NaN}, 1.0, true, true, transf))

    // no finite value at all keeps returning all-NaN, as before
    std::vector<double> all_nan = MultipleTesting::lfdr(std::vector<double>{NaN, NaN}, 1.0, true, true, transf);
    TEST_EQUAL(all_nan.size(), 2)
    TEST_EQUAL(std::isnan(all_nan[0]) && std::isnan(all_nan[1]), true)

    // two finite values are enough
    std::vector<double> two = MultipleTesting::lfdr(std::vector<double>{0.3, 0.7, NaN}, 1.0, true, true, transf);
    TEST_EQUAL(two.size(), 3)
    TEST_EQUAL(std::isfinite(two[0]) && std::isfinite(two[1]), true)
    TEST_EQUAL(std::isnan(two[2]), true)
  }
}
END_SECTION

END_TEST
