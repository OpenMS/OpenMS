// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/MATH/STATISTICS/MultipleTesting.h>

#include <vector>

/// PyProphet's error statistics with its default settings (error_statistics and stats.py), as OpenDIA uses them.
namespace OpenMS::OpenDIA::PyProphet
{
  /// pi0 of the empirical p-values @p p (bootstrap method). It can be 0, for example if all scores are tied.
  inline double pi0(const std::vector<double>& p)
  {
    // np.arange(0.1, 0.5, 0.05), whose binary64 values are not the decimal literals (e.g. 0.15000000000000002).
    // Empirical p-values are often exactly k/n, so p >= lambda at the boundary needs these exact values.
    static const std::vector<double> lambda{0.1, 0.15000000000000002, 0.20000000000000004, 0.25000000000000006,
                                            0.30000000000000004, 0.3500000000000001, 0.40000000000000013, 0.45000000000000007};
    // stats.py takes np.percentile(pi0, 0.1) as the bootstrap reference: the 0.1th percentile, linearly interpolated
    // (OpenMS defaults to R's 10 % quantile).
    return Math::MultipleTesting::pi0Est(p, lambda, Math::MultipleTesting::Pi0Method::Bootstrap, 3, false, 0.001, true).pi0;
  }

  /// Local FDR (probit, adj 1.5, eps 1e-8) of the empirical p-values @p p.
  inline std::vector<double> localFDR(const std::vector<double>& p, double pi0)
  {
    return Math::MultipleTesting::lfdr(p, pi0, true, true, Math::MultipleTesting::LfdrTransform::Probit, 1.5, 1e-8);
  }
}
