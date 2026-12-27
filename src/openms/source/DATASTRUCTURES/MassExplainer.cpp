// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow $
// $Authors: Chris Bielow $
// --------------------------------------------------------------------------

#include <OpenMS/DATASTRUCTURES/MassExplainer.h>

#include <OpenMS/CHEMISTRY/EmpiricalFormula.h>
#include <OpenMS/CONCEPT/LogStream.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <utility>

namespace OpenMS
{

  MassExplainer::MassExplainer() :
    MassExplainer(AdductsType())
  {
  }

  MassExplainer::MassExplainer(AdductsType adduct_base) :
    adduct_base_(std::move(adduct_base)),
    q_min_(1),
    q_max_(5),
    max_span_(3),
    max_neutrals_(0)
  {
    init_(true);
  }

  MassExplainer::MassExplainer(Int q_min, Int q_max, Int max_span, double thresh_logp) :
    MassExplainer(AdductsType(), q_min, q_max, max_span, thresh_logp, 0)
  {
  }

  MassExplainer::MassExplainer(AdductsType adduct_base, Int q_min, Int q_max, Int max_span, double thresh_logp, Size max_neutrals) :
    adduct_base_(std::move(adduct_base)),
    q_min_(q_min),
    q_max_(q_max),
    max_span_(max_span),
    thresh_p_(thresh_logp),
    max_neutrals_(max_neutrals)
  {
    init_(false);
  }

  /// check consistency of input
  /// @param[in] init_thresh_p set default threshold (set to "false" to keep current value)
  void MassExplainer::init_(bool init_thresh_p)
  {
    if (init_thresh_p)
    {
      // every compound with log_p_<thresh_p_ will be discarded
      // we allow at most two Na+
      thresh_p_ = log(0.15) * 2 + log(0.7) * (q_max_ - 2);
    }

    // check consistency of members
    if (q_max_ < q_min_)
    {
      std::swap(q_min_, q_max_);
      std::cerr << __FILE__ << ": Warning! \"q_max < q_min\" needed fixing!\n";
    }

    if (max_span_ > (q_max_ - q_min_ + 1))
    {
      max_span_ = q_max_ - q_min_ + 1;
      std::cerr << __FILE__ << ": Warning! \"max_span_ > (q_max - q_min + 1)\" needed fixing!\n";
    }

    if (adduct_base_.empty())
    {
      //default adducts are: H+, Na+, K+, NH4+
      // do NOT use "+" in empirical formula, as every + will add a proton weight!

      adduct_base_.push_back(createAdduct_("H", 1, 0.7));
      adduct_base_.push_back(createAdduct_("Na", 1, 0.1));
      adduct_base_.push_back(createAdduct_("NH4", 1, 0.1));
      adduct_base_.push_back(createAdduct_("K", 1, 0.1));

    }
  }

  MassExplainer& MassExplainer::operator=(const MassExplainer&) = default;

  MassExplainer::~MassExplainer() = default;

  //@}


  /// fill map with possible mass-differences along with their explanation
  void MassExplainer::compute(bool include_identity)
  {
    // differentiate between neutral and charged adducts
    AdductsType adduct_neutral, adduct_charged;
    for (const Adduct& adduct : adduct_base_)
    {
      (adduct.getCharge() == 0 ? adduct_neutral : adduct_charged).push_back(adduct);
    }

    // the number of positive (and of negative) adduct charges of a compomer is bounded by q_max_
    for (const Adduct& charged : adduct_charged)
    {
      // all amounts of this adduct with at most q_max_ charges
      // (each might not be a valid compomer, e.g. due to net_charge excess,
      //  but combined with other adducts it might become feasible again)
      std::vector<Adduct> new_adducts;
      for (Int i = 1; std::abs(i * charged.getCharge()) <= q_max_; ++i)
      {
        Adduct a(charged);
        a.setAmount(i);
        new_adducts.push_back(a);
      }

      // combine all new adducts with existing compomers
      const Size idx_last = explanations_.size();
      for (Size ci = 0; ci < idx_last; ++ci)
      {
        for (const Adduct& new_adduct : new_adducts)
        {
          Compomer cmpl(explanations_[ci]);
          cmpl.add(new_adduct, Compomer::LEFT);
          explanations_.push_back(cmpl);

          Compomer cmpr(explanations_[ci]);
          cmpr.add(new_adduct, Compomer::RIGHT);
          explanations_.push_back(cmpr);
        }
      }
      // finally add new adducts as compomers on their own
      for (const Adduct& new_adduct : new_adducts)
      {
        Compomer cmpl;
        cmpl.add(new_adduct, Compomer::LEFT);
        explanations_.push_back(cmpl);

        Compomer cmpr;
        cmpr.add(new_adduct, Compomer::RIGHT);
        explanations_.push_back(cmpr);
      }

      OPENMS_LOG_DEBUG << "valid explanations: " << explanations_.size() << " after " << charged.getFormula() << std::endl;
    }

    // keep only valid compomers (std::remove_if preserves their relative order)
    explanations_.erase(std::remove_if(explanations_.begin(), explanations_.end(),
                                       [this](const Compomer& cmp) { return !compomerValid_(cmp); }),
                        explanations_.end());

    // Add same-adduct compomers (same adduct type on both LEFT and RIGHT sides
    // with potentially different amounts). These are needed for multimer detection:
    //   Ai_LEFT / Aj_RIGHT covers pairs like [nM+iA]^(i*z) <-> [mM+jA]^(j*z).
    // The original identity case (i==j, net_charge=0) handles same-charge multimers
    // e.g. [M+H]+ <-> [2M+H]+. The i!=j cases handle charge-changing multimers
    // e.g. [M+H]+ <-> [2M+2H]2+ (needs H1_LEFT / H2_RIGHT).
    // Gated by include_identity to avoid changing behavior for non-multimer workflows.
    // Placed before the neutral adduct loop so these also combine with neutral modifications.
    if (include_identity)
    {
      for (const auto& adduct : adduct_charged)
      {
        Int max_amount = q_max_ / std::abs(adduct.getCharge());
        for (Int i = 1; i <= max_amount; ++i)
        {
          for (Int j = 1; j <= max_amount; ++j)
          {
            Compomer cmpi;
            Adduct left_a(adduct);
            left_a.setAmount(i);
            Adduct right_a(adduct);
            right_a.setAmount(j);
            cmpi.add(left_a, Compomer::LEFT);
            cmpi.add(right_a, Compomer::RIGHT);
            if (compomerValid_(cmpi))
            {
              explanations_.push_back(cmpi);
            }
          }
        }
      }
    }

    // add neutral adducts
    const Size size_of_explanations = explanations_.size();
    for (const Adduct& neutral : adduct_neutral)
    {
      OPENMS_LOG_DEBUG << "Adding neutral: " << neutral << "\n";
      for (Int n = 1; n <= static_cast<SignedSize>(max_neutrals_); ++n)
      {
        const Adduct neutral_n = neutral * n;

        // neutral itself:
        Compomer cmpr;
        cmpr.add(neutral_n, Compomer::RIGHT);
        explanations_.push_back(cmpr);

        Compomer cmpl;
        cmpl.add(neutral_n, Compomer::LEFT);
        explanations_.push_back(cmpl);

        // neutral in combination with others
        for (Size i = 0; i < size_of_explanations; ++i)
        {
          Compomer cmp_right(explanations_[i]);
          cmp_right.add(neutral_n, Compomer::RIGHT);
          explanations_.push_back(cmp_right);

          Compomer cmp_left(explanations_[i]);
          cmp_left.add(neutral_n, Compomer::LEFT);
          explanations_.push_back(cmp_left);
        }
      }
    }

    // sort according to (in-order) net-charge, mass, probability
    std::sort(explanations_.begin(), explanations_.end());

    // set Ids of compomers, which allows to uniquely identify them (for later lookup)
    for (Size i = 0; i < explanations_.size(); ++i)
    {
      explanations_[i].setID(i);
    }

    OPENMS_LOG_DEBUG << "MassExplainer table size: " << explanations_.size() << "\n";
  }

  //@name Accessors
  //@{

  /// Sets the set of possible adducts
  void MassExplainer::setAdductBase(AdductsType adduct_base)
  {
    adduct_base_ = std::move(adduct_base);
  }

  /// Returns the set of adducts
  MassExplainer::AdductsType MassExplainer::getAdductBase() const
  {
    return adduct_base_;
  }

  /// return a compomer by its Id (useful after a query() ).
  const Compomer& MassExplainer::getCompomerById(Size id) const
  {
    return explanations_[id];
  }

  //@}


  /// search the mass database for explanations
  /// @param[in] net_charge       net charge of compomer
  /// @param[in] mass_to_explain  mass in Da that needs explanation
  /// @param[in] mass_delta       allowed deviation from exact mass
  /// @param[in] thresh_log_p     minimal log probability required
  /// @param[in] firstExplanation begin range with candidates according to net_charge and mass
  /// @param[in] lastExplanation  end range
  SignedSize MassExplainer::query(const Int net_charge,
                                  const float mass_to_explain,
                                  const float mass_delta,
                                  const float thresh_log_p,
                                  std::vector<Compomer>::const_iterator& firstExplanation,
                                  std::vector<Compomer>::const_iterator& lastExplanation) const
  {
    Compomer cmp_low(net_charge, static_cast<double>(mass_to_explain) - fabs(mass_delta), 1);
    firstExplanation = lower_bound(explanations_.begin(), explanations_.end(), cmp_low);

    Compomer cmp_high(net_charge, static_cast<double>(mass_to_explain) + fabs(mass_delta), static_cast<double>(thresh_log_p));
    lastExplanation  = lower_bound(explanations_.begin(), explanations_.end(), cmp_high);

    return std::distance(firstExplanation, lastExplanation);
  }

  SignedSize MassExplainer::queryMultimer(const Int net_charge,
                                          const double m1,
                                          const double m2,
                                          const Int n1,
                                          const Int n2,
                                          const double tolerance,
                                          const float thresh_log_p,
                                          std::vector<CompomerIterator>& hits) const
  {
    hits.clear();

    // Find the net_charge group using binary search on the sorted explanations_
    Compomer cmp_low(net_charge, -std::numeric_limits<double>::max(), 1);
    auto group_begin = std::lower_bound(explanations_.begin(), explanations_.end(), cmp_low);

    Compomer cmp_high(net_charge + 1, -std::numeric_limits<double>::max(), 1);
    auto group_end = std::lower_bound(group_begin, explanations_.end(), cmp_high);

    // The observed value: n2*m1 - n1*m2
    double observed = static_cast<double>(n2) * m1 - static_cast<double>(n1) * m2;

    // Linear scan within net_charge group
    for (auto it = group_begin; it != group_end; ++it)
    {
      if (it->getLogP() < thresh_log_p)
      {
        continue;
      }

      // Compute expected: n2*left_mass - n1*right_mass
      double left_mass = it->getSideMass(Compomer::LEFT);
      double right_mass = it->getSideMass(Compomer::RIGHT);
      double expected = static_cast<double>(n2) * left_mass - static_cast<double>(n1) * right_mass;

      if (fabs(observed - expected) <= tolerance)
      {
        hits.push_back(it);
      }
    }

    return static_cast<SignedSize>(hits.size());
  }

  ///check if the generated compomer is valid judged by its probability, charges etc
  bool MassExplainer::compomerValid_(const Compomer& cmp) const
  {
    // probability ok?
    if (cmp.getLogP() < thresh_p_)
    {
      return false;
    }
    // limit the net charge by the maximal span of co-features
    if (abs(cmp.getNetCharge()) >= max_span_)
    {
      return false;
    }
    if (cmp.getNegativeCharges() > q_max_)
    {
      return false;
    }
    if (cmp.getPositiveCharges() > q_max_)
    {
      return false;
    }
    return true;
  }

  /// create a proper adduct from formula and charge and probability
  Adduct MassExplainer::createAdduct_(const std::string& formula, const Int charge, const double p) const
  {

    EmpiricalFormula ef(formula);
    OPENMS_LOG_DEBUG << "createAdduct_: " << formula << " " << charge << "\n";
    //effectively subtract charge electron masses: (-H plus one Proton)*charge
    ef -= EmpiricalFormula("H" + StringUtils::toStr(charge)); // subtracts x hydrogen
    ef.setCharge(charge); // adds x protons

    return Adduct(charge, 1, ef.getMonoWeight(), formula, log(p), 0);
  }

}
