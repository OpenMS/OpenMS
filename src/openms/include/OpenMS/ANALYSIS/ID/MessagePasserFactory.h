// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Julianus Pfeuffer $
// $Authors: Julianus Pfeuffer $
// --------------------------------------------------------------------------

#pragma once

#include <array>
#include <cmath>
#include <Evergreen/evergreen.hpp>

namespace OpenMS
{
  namespace Internal
{
  /// Produces MessagePassers (nodes in a factor graph = bayesian network) for use with Evergreen library,
  /// based on a parameterization of the Protein-Peptide Bayesian network.
  /// Those MessagePassers can be tables or convolution trees. Labels are used to associate the variables they are
  /// working on. They can be integers (for speed) or strings (for readability/debug)
  template <typename Label>
  class MessagePasserFactory {
  private:
    /// the model parameters
    double alpha_, beta_, gamma_, p_, pepPrior_;

    /// log2(1 - alpha_) and log2(1 - beta_), cached for notConditionalGivenSum
    double log2_not_alpha_, log2_not_beta_;

    /// to fill the noisy-OR table for a peptide given parent proteins
    /// TODO pre-compute for like a hundred parent proteins
    /// TODO introduce special case for alpha or beta = 1. The log formula does not work otherwise.
    inline double notConditionalGivenSum(unsigned long summ, double detectability = 1.0) const {
      // use log for better precision; standard way would be std::pow((1.0 - alpha_), summ) * (1.0 - beta_)
      const double log2_not_emission = detectability == 1.0 ? log2_not_alpha_ : std::log2(1.0 - alpha_ * detectability);
      return std::pow(2., log2_not_beta_ + summ * log2_not_emission);
    }

  public:
    /// @name The model's probabilities, as used in the factors below (also for exact inference by enumeration)
    /// @{
    /// Unnormalized weights of a protein being absent and present: (1 - @p prior, @p prior * @p missing_weight), where
    /// @p missing_weight is the probability of not observing its unobserved peptides if it is present (1: not modelled)
    std::array<double, 2> proteinWeights(double prior, double missing_weight = 1.0) const;
    /// P(peptide @p present | @p n parent proteins present): the noisy-OR of the sum evidence factor
    /// (divided by @p n for n > 0 if @p regularize, as in the regularizing factor), with the emission probability
    /// alpha scaled by the peptide's @p detectability
    double peptideGivenSum(unsigned long n, bool present, bool regularize = false, double detectability = 1.0) const;
    /// Entry of the peptide evidence factor for evidence probability @p prob
    double peptideEvidence(double prob, bool present) const;
    /// The marginalization p-norm
    double pNorm() const { return p_; }
    /// @}

    /// Protein Factor initialized with model prior
    evergreen::TableDependency<Label> createProteinFactor(Label id) const;
    /// Protein Factor initialized with user prior, and the probability @p missing_weight of not observing the
    /// protein's unobserved peptides if it is present (see proteinWeights())
    evergreen::TableDependency<Label> createProteinFactor(Label id, double prior, double missing_weight = 1.0) const;

    /// Peptide Factor initialized with:
    /// @param[in] id ID for the LabeledPMF
    /// @param[in] prob peptide evidence probability
    evergreen::TableDependency<Label> createPeptideEvidenceFactor(Label id, double prob) const;

    /// Conditional probability table of peptide given number of parent proteins, based on model params.
    /// Additionally regularizes on the amount of parent proteins.
    /// @param[in] nr_parents (maximum) number of parent proteins
    /// @param[in] id ID for the LabeledPMF
    /// @param[in] pep_id ID for the LabeledPMF
    /// @param[in] detectability scales the emission probability alpha of this peptide (1: alpha)
    evergreen::TableDependency<Label> createRegularizingSumEvidenceFactor(size_t nr_parents, Label id, Label pep_id, double detectability = 1.0) const;

    /// Conditional probability table of peptide given number of parent proteins, based on model params.
    /// @param[in] nr_parents (maximum) number of parent proteins
    /// @param[in] id ID for the LabeledPMF
    /// @param[in] pep_id ID for the LabeledPMF
    /// @param[in] detectability scales the emission probability alpha of this peptide (1: alpha)
    evergreen::TableDependency<Label> createSumEvidenceFactor(size_t nr_parents, Label id, Label pep_id, double detectability = 1.0) const;

    /// To sum up distributions for the number of parent proteins of a peptide with convolution trees
    evergreen::AdditiveDependency<Label> createPeptideProbabilisticAdderFactor(const std::vector<Label> & parentProteinIDs, Label nId) const;

    /**
     * @brief Constructor
     * @param[in] alpha Peptide emission probability
     * @param[in] beta Spurious peptide emission probability
     * @param[in] gamma Protein prior
     * @param[in] p Marginalization norm
     * @param[in] pep_prior Peptide prior (defines at which evidence probability, additional evidence is beneficial)
     */
    MessagePasserFactory(double alpha, double beta, double gamma, double p, double pep_prior);
  };

  //IMPLEMENTATIONS:

  template <typename Label>
  MessagePasserFactory<Label>::MessagePasserFactory(double alpha, double beta, double gamma, double p, double pep_prior) :
    alpha_(alpha), beta_(beta), gamma_(gamma), p_(p), pepPrior_(pep_prior),
    log2_not_alpha_(log2(1. - alpha)), log2_not_beta_(log2(1. - beta))
  {
    assert(0. <= alpha && alpha <= 1.);
    assert(0. <= beta && beta <= 1.);
    assert(0. <= gamma && gamma <= 1.);
    //Note: smaller than 1 might be possible but is untested right now.
    assert(p >= 1.);
    assert(0. < pep_prior && pep_prior < 1.);
  }

  template <typename Label>
  std::array<double, 2> MessagePasserFactory<Label>::proteinWeights(double prior, double missing_weight) const {
    return {1.0 - prior, prior * missing_weight};
  }

  template <typename Label>
  double MessagePasserFactory<Label>::peptideGivenSum(unsigned long n, bool present, bool regularize, double detectability) const {
    if (regularize && n == 0) return present ? beta_ : 1.0 - beta_;
    const double absent = notConditionalGivenSum(n, detectability);
    const double value = present ? 1.0 - absent : absent;
    return regularize ? value / static_cast<double>(n) : value;
  }

  template <typename Label>
  double MessagePasserFactory<Label>::peptideEvidence(double prob, bool present) const {
    return present ? prob * pepPrior_ : (1 - prob) * (1 - pepPrior_);
  }

  template <typename Label>
  evergreen::TableDependency<Label> MessagePasserFactory<Label>::createProteinFactor(Label id) const {
    return createProteinFactor(id, gamma_);
  }

  template <typename Label>
  evergreen::TableDependency<Label> MessagePasserFactory<Label>::createProteinFactor(Label id, double prior, double missing_weight) const {
    std::array<double, 2> w = proteinWeights(prior, missing_weight);
    if (missing_weight != 1.0) // normalize (without missing peptides, the table is exactly the prior)
    {
      const double sum = w[0] + w[1];
      w[0] /= sum;
      w[1] /= sum;
    }
    double table[] = {w[0], w[1]};
    evergreen::LabeledPMF<Label> lpmf({id}, evergreen::PMF({0L}, evergreen::Tensor<double>::from_array(table)));
    return evergreen::TableDependency<Label>(lpmf,p_);
  }

  template <typename Label>
  evergreen::TableDependency<Label> MessagePasserFactory<Label>::createPeptideEvidenceFactor(Label id, double prob) const {
    double table[] = {peptideEvidence(prob, false), peptideEvidence(prob, true)};
    evergreen::LabeledPMF<Label> lpmf({id}, evergreen::PMF({0L}, evergreen::Tensor<double>::from_array(table)));
    return evergreen::TableDependency<Label>(lpmf,p_);
  }

  template <typename Label>
  evergreen::TableDependency<Label> MessagePasserFactory<Label>::createSumEvidenceFactor(size_t nrParents, Label nId, Label pepId, double detectability) const {
    evergreen::Tensor<double> table({static_cast<unsigned long>(nrParents + 1) , 2});
    for (unsigned long i=0; i <= nrParents; ++i) {
      unsigned long indexArr[2] = {i,0ul};
      table[indexArr] = peptideGivenSum(i, false, false, detectability);
      unsigned long indexArr2[2] = {i,1ul};
      table[indexArr2] = peptideGivenSum(i, true, false, detectability);
    }
    evergreen::LabeledPMF<Label> lpmf({nId, pepId}, evergreen::PMF({0L,0L}, table));
    return evergreen::TableDependency<Label>(lpmf,p_);
  }

  template <typename Label>
  evergreen::TableDependency<Label> MessagePasserFactory<Label>::createRegularizingSumEvidenceFactor(size_t nrParents, Label nId, Label pepId, double detectability) const {
    evergreen::Tensor<double> table({static_cast<unsigned long>(nrParents + 1) , 2});
    for (unsigned long i=0; i <= nrParents; ++i) {
      unsigned long indexArr[2] = {i,0ul};
      table[indexArr] = peptideGivenSum(i, false, true, detectability);
      unsigned long indexArr2[2] = {i,1ul};
      table[indexArr2] = peptideGivenSum(i, true, true, detectability);
    }
    evergreen::LabeledPMF<Label> lpmf({nId, pepId}, evergreen::PMF({0L,0L}, table));
    return evergreen::TableDependency<Label>(lpmf,p_);
  }

  template <typename Label>
  evergreen::AdditiveDependency<Label> MessagePasserFactory<Label>::createPeptideProbabilisticAdderFactor(const std::vector<Label> & parentProteinIDs, Label nId) const {
    std::vector<std::vector<Label>> parents;
    parents.reserve(parentProteinIDs.size());
    for (const Label& l : parentProteinIDs)
    {
      parents.push_back({l});
    }
    return evergreen::AdditiveDependency<Label>(parents, {nId}, p_);
  }
  } // namespace Internal
} // namespace OpenMS
