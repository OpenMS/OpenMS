// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Andreas Bertsch $
// --------------------------------------------------------------------------
//

#include <OpenMS/MATH/STATISTICS/GammaDistributionFitter.h>

#include <boost/math/special_functions/digamma.hpp>
#include <unsupported/Eigen/NonLinearOptimization>

#include <cmath>

namespace OpenMS::Math
{

    GammaDistributionFitter::GammaDistributionFitter() :
      init_param_(1.0, 5.0)
    {
    }

    GammaDistributionFitter::~GammaDistributionFitter()
    = default;

    void GammaDistributionFitter::setInitialParameters(const GammaDistributionFitResult& param)
    {
      init_param_ = param;
    }

    namespace // anonymous namespace to prevent name clashes (cf. GumbelDistributionFitter)
    {
      struct GammaFunctor
      {
        int inputs() const { return m_inputs; }
        int values() const { return m_values; }

        GammaFunctor(unsigned dimensions, const std::vector<DPosition<2> >* data) :
          m_inputs(dimensions),
          m_values(static_cast<int>(data->size())),
          m_data(data)
        {
        }

        int operator()(const Eigen::VectorXd& x, Eigen::VectorXd& fvec) const
        {
          const double b = x(0);
          const double p = x(1);

          // gamma distribution is only defined for positive parameter values
          if (b > 0.0 && p > 0.0)
          {
            // loop-invariant prefix of b^p / Gamma(p) * x^(p-1) * exp(-b*x), evaluated in the same order as before
            const double norm = std::pow(b, p) / std::tgamma(p);
            for (int i = 0; i < m_values; ++i)
            {
              const double the_x = (*m_data)[i].getX();
              fvec(i) = norm * std::pow(the_x, p - 1) * std::exp(-b * the_x) - (*m_data)[i].getY();
            }
          }
          else
          {
            for (int i = 0; i < m_values; ++i)
            {
              fvec(i) = -(*m_data)[i].getY();
            }
          }
          return 0;
        }

        // compute Jacobian matrix for the different parameters
        int df(const Eigen::VectorXd& x, Eigen::MatrixXd& J) const
        {
          const double b = x(0);
          const double p = x(1);

          // gamma distribution is only defined for positive parameter values
          if (!(b > 0.0 && p > 0.0))
          {
            J.setZero();
            return 0;
          }

          // loop-invariant terms (the formulas below are kept unchanged to keep results bit-identical)
          const double gamma_p = std::tgamma(p);
          const double gamma_p_sq = std::pow(gamma_p, 2);
          const double b_pow_p = std::pow(b, p);
          const double b_pow_p1 = std::pow(b, p - 1);
          const double log_b = std::log(b);
          const double digamma_p = boost::math::digamma(p);

          for (int i = 0; i < m_values; ++i)
          {
            const double the_x = (*m_data)[i].getX();
            const double x_pow_p1 = std::pow(the_x, p - 1);
            const double exp_bx = std::exp(-b * the_x);

            // partial deviation regarding b
            J(i, 0) = x_pow_p1 * exp_bx / gamma_p * (p * b_pow_p1 - the_x * b_pow_p);

            // partial deviation regarding p
            const double factor = exp_bx * x_pow_p1 * b_pow_p / gamma_p_sq;
            const double argument = (log_b + std::log(the_x)) * gamma_p - gamma_p * digamma_p;
            J(i, 1) = factor * argument;
          }
          return 0;
        }

        const int m_inputs, m_values;
        const std::vector<DPosition<2> >* m_data;
      };
    }

    GammaDistributionFitter::GammaDistributionFitResult GammaDistributionFitter::fit(const std::vector<DPosition<2> >& input) const
    {
      Eigen::VectorXd x_init(2);
      x_init << init_param_.b, init_param_.p;
      GammaFunctor functor(2, &input);
      Eigen::LevenbergMarquardt<GammaFunctor> lmSolver(functor);
      Eigen::LevenbergMarquardtSpace::Status status = lmSolver.minimize(x_init);

      //the states are poorly documented. after checking the source, we believe that
      //all states except NotStarted, Running and ImproperInputParameters are good
      //termination states.
      if (status <= Eigen::LevenbergMarquardtSpace::ImproperInputParameters)
      {
        throw Exception::UnableToFit(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "UnableToFit-GammaDistributionFitter", "Could not fit the gamma distribution to the data");
      }

      return GammaDistributionFitResult(x_init(0), x_init(1));
    }

} // namespace OpenMS //namespace Math
