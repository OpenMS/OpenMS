// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: David Wojnar $
// --------------------------------------------------------------------------
//


#include <unsupported/Eigen/NonLinearOptimization>

#include <OpenMS/MATH/STATISTICS/GumbelDistributionFitter.h>

using namespace std;

namespace OpenMS::Math
{

    double GumbelDistributionFitter::GumbelDistributionFitResult::log_eval_no_normalize(const double x) const
    {
      // -log b is a constant again
      double diff = (x - a)/b;
      return -log(b) - diff - exp(- diff);
    }

    GumbelDistributionFitter::GumbelDistributionFitter() :
      init_param_(0.25, 0.1)
    {
    }

    GumbelDistributionFitter::~GumbelDistributionFitter() = default;

    void GumbelDistributionFitter::setInitialParameters(const GumbelDistributionFitResult & param)
    {
      init_param_ = param;
    }

    namespace // anonymous namespace to prevent name clashes with GumbelMaxLikelihoodFitter
    {
      struct GumbelDistributionFunctor
      {
        int inputs() const { return m_inputs; }
        int values() const { return m_values; }

        GumbelDistributionFunctor(unsigned dimensions, const std::vector<DPosition<2> >* data)
        : m_inputs(dimensions), 
          m_values(static_cast<int>(data->size())), 
          m_data(data) 
        {
        }

        int operator()(const Eigen::VectorXd &x, Eigen::VectorXd &fvec) const
        {
          double a = x(0); //location
          double b = x(1); //scale

          for (int i = 0; i < m_values; ++i)
          {
            const DPosition<2>& point = (*m_data)[i];
            double z = exp((a - point.getX()) / b);
            fvec(i) = (z * exp(-1 * z)) / b - point.getY();
          }
          return 0;
        }
        // compute Jacobian matrix for the different parameters
        int df(const Eigen::VectorXd &x, Eigen::MatrixXd &J) const
        {
          double a = x(0);
          double b = x(1);
          const double b2 = pow(b, 2); // loop-invariant
          for (int i = 0; i < m_values; ++i)
          {
            double the_x = (*m_data)[i].getX();
            double z = exp((a - the_x) / b);
            double exp_neg_z = exp(-1 * z);
            double f = z * exp_neg_z;
            double part_dev_a = (f - pow(z, 2) * exp_neg_z) / b2;
            J(i,0) = part_dev_a;
            double dev_z =  ((the_x - a) / b2);
            double cum = f * dev_z;
            double part_dev_b = ((cum - z * cum) * b - f) / b2;
            J(i,1) = part_dev_b;
          }
          return 0;
        }

        const int m_inputs, m_values;
        const std::vector<DPosition<2> >* m_data;
      };
    }

    GumbelDistributionFitter::GumbelDistributionFitResult GumbelDistributionFitter::fit(vector<DPosition<2> > & input) const
    {

      Eigen::VectorXd x_init (2);
      x_init(0) = init_param_.a;
      x_init(1) = init_param_.b;
      GumbelDistributionFunctor functor (2, &input);
      Eigen::LevenbergMarquardt<GumbelDistributionFunctor> lmSolver (functor);
      Eigen::LevenbergMarquardtSpace::Status status = lmSolver.minimize(x_init);

      //the states are poorly documented. after checking the source, we believe that
      //all states except NotStarted, Running and ImproperInputParameters are good
      //termination states.
      if (status <= Eigen::LevenbergMarquardtSpace::ImproperInputParameters)
      {
        throw Exception::UnableToFit(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "UnableToFit-GumbelDistributionFitter", "Could not fit the gumbel distribution to the data");
      }

      return {x_init(0), x_init(1)};
    }

} // namespace OpenMS   //namespace Math
