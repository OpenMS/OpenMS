// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow $
// $Authors: Clemens Groepl, Andreas Bertsch, Chris Bielow $
// --------------------------------------------------------------------------

#include <OpenMS/CHEMISTRY/ISOTOPEDISTRIBUTION/CoarseIsotopePatternGenerator.h>

#include <OpenMS/CHEMISTRY/ISOTOPEDISTRIBUTION/IsotopeDistribution.h>
#include <OpenMS/CHEMISTRY/ElementDB.h>
#include <OpenMS/CHEMISTRY/EmpiricalFormula.h>
#include <OpenMS/CHEMISTRY/Element.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/CONCEPT/Constants.h>

#include <atomic>
#include <cmath>
#include <algorithm>
#include <limits>

using namespace std;

namespace OpenMS
{
  namespace
  {
    using Container = IsotopeDistribution::ContainerType;

    /// Convolves two gapless distributions whose masses are integer (atomic numbers) and keeps the first @p r_max entries.
    /// Loops backwards because then the small products tend to come first, for better numerics.
    Container convolveGapless(const Container& left, const Container& right, Container::size_type r_max)
    {
      if (left.empty() || right.empty())
      {
        return {};
      }

      // pre-fill result with masses
      Container result(r_max);
      for (Container::size_type i = 0; i != r_max; ++i)
      {
        result[i] = Peak1D(left[0].getMZ() + right[0].getMZ() + i, 0);
      }

      // fill result with probabilities
      for (SignedSize i = left.size() - 1; i >= 0; --i)
      {
        for (SignedSize j = min<SignedSize>(r_max - i, right.size()) - 1; j >= 0; --j)
        {
          Peak1D& peak = result[i + j];
          peak.setIntensity(peak.getIntensity() + left[i].getIntensity() * right[j].getIntensity());
        }
      }
      return result;
    }
  }

  CoarseIsotopePatternGenerator::CoarseIsotopePatternGenerator(const Size max_isotope, const bool round_masses) :
    IsotopePatternGenerator(),
    max_isotope_(max_isotope),
    round_masses_(round_masses)
  {
  }

  CoarseIsotopePatternGenerator::~CoarseIsotopePatternGenerator() = default;


  void CoarseIsotopePatternGenerator::setMaxIsotope(const Size& max_isotope)
  {
    max_isotope_ = max_isotope;
  }

  Size CoarseIsotopePatternGenerator::getMaxIsotope() const
  {
    return max_isotope_;
  }

  void CoarseIsotopePatternGenerator::setRoundMasses(const bool round_masses)
  {
    round_masses_ = round_masses;
  }

  bool CoarseIsotopePatternGenerator::getRoundMasses() const
  {
    return round_masses_;
  }

  void CoarseIsotopePatternGenerator::setIsotopeOverride(const Element* element, const IsotopeDistribution& isotopes)
  {
    isotope_overrides_[element] = isotopes;
  }

  void CoarseIsotopePatternGenerator::clearIsotopeOverrides()
  {
    isotope_overrides_.clear();
  }

  const std::map<const Element*, IsotopeDistribution>& CoarseIsotopePatternGenerator::getIsotopeOverrides() const
  {
    return isotope_overrides_;
  }

  IsotopeDistribution CoarseIsotopePatternGenerator::run(const EmpiricalFormula& formula) const
  {
    if (formula.getCharge() < 0)
    {
      throw Exception::Precondition(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                    "CoarseIsotopePatternGenerator does not support negative charges (formula: " + formula.toString() + ").");
    }

    if (formula.getCharge() != 0)
    {
      // DEPRECATED (OpenMS 3.x): a non-zero charge implicitly adds 'charge'-many H atoms to shift the pattern.
      // This will change in OpenMS 4.0, where the charge is ignored and the neutral pattern is returned.
      // run() is const and may be called from parallel regions, so the warn-once flag must be atomic.
      static std::atomic<bool> warned_once{false};
      if (!warned_once.exchange(true))
      {
        OPENMS_LOG_WARN << "Warning: CoarseIsotopePatternGenerator::run() was called with a non-zero charge ("
                        << formula.getCharge() << "). The generator currently adds 'charge'-many hydrogen atoms to "
                        << "shift the isotope pattern. This is deprecated and will change in OpenMS 4.0, where the "
                        << "charge will be ignored and the neutral pattern returned. To keep the current behavior, make "
                        << "the adduct explicit via EmpiricalFormula::addChargeAdduct(charge) and run() on the resulting "
                        << "(neutral) formula. To obtain the neutral pattern now, set the charge to 0. "
                        << "(This warning is shown once.)" << std::endl;
      }
    }

    // Use a caller-supplied isotope distribution for an element if one was registered
    // via setIsotopeOverride(), otherwise fall back to the element's natural distribution
    // from the (immutable) ElementDB. This keeps labeled-pattern computations local and
    // thread-safe instead of mutating the shared global element.
    auto isotopesOf = [this](const Element* element) -> const IsotopeDistribution&
    {
      auto it = isotope_overrides_.find(element);
      return it != isotope_overrides_.end() ? it->second : element->getIsotopeDistribution();
    };

    IsotopeDistribution result;

    for (const auto& [element, count] : formula)
    {
      result.set(convolve(result.getContainer(), convolvePow_(isotopesOf(element).getContainer(), count)));
    }

    // charged adducts are assumed to be H+, but are not part of the actual formula, yet are used in EmpiricalFormula::getMonoWeight();
    // (for charge 0 this would be a convolution with the neutral element {(0, 1.0)}, which leaves the result unchanged)
    if (formula.getCharge() != 0)
    {
      const IsotopeDistribution& proton_charge = isotopesOf(ElementDB::getInstance()->getElement("H"));
      result.set(convolve(result.getContainer(), convolvePow_(proton_charge.getContainer(), formula.getCharge())));
    }

    // replace atomic numbers with masses.
    result.set(correctMass_(result.getContainer(), formula.getLightestIsotopeWeight()));

    result.renormalize();

    return result;
  }

  IsotopeDistribution CoarseIsotopePatternGenerator::estimateFromPeptideWeight(double average_weight)
  {
    // Element counts are from Senko's Averagine model
    return estimateFromWeightAndComp(average_weight, 4.9384, 7.7583, 1.3577, 1.4773, 0.0417, 0);
  }

  IsotopeDistribution CoarseIsotopePatternGenerator::estimateFromPeptideMonoWeight(double mono_weight)
  {
    // Element counts are from Senko's Averagine model
    return estimateFromMonoWeightAndComp(mono_weight, 4.9384, 7.7583, 1.3577, 1.4773, 0.0417, 0);
  }



  IsotopeDistribution CoarseIsotopePatternGenerator::estimateFromPeptideWeightAndS(double average_weight, UInt S)
  {
    // Element counts are from Senko's Averagine model, excluding sulfur.
    return estimateFromWeightAndCompAndS(average_weight, S, 4.9384, 7.7583, 1.3577, 1.4773, 0);
  }

  IsotopeDistribution CoarseIsotopePatternGenerator::estimateFromRNAWeight(double average_weight)
  {
    return estimateFromWeightAndComp(average_weight, 9.75, 12.25, 3.75, 7, 0, 1);
  }

  IsotopeDistribution CoarseIsotopePatternGenerator::estimateFromRNAMonoWeight(double mono_weight)
  {
    return estimateFromMonoWeightAndComp(mono_weight, 9.75, 12.25, 3.75, 7, 0, 1);
  }


  IsotopeDistribution CoarseIsotopePatternGenerator::estimateFromDNAWeight(double average_weight)
  {
    return estimateFromWeightAndComp(average_weight, 9.75, 12.25, 3.75, 6, 0, 1);
  }

  IsotopeDistribution CoarseIsotopePatternGenerator::estimateFromWeightAndComp(double average_weight, double C, double H, double N, double O, double S, double P)
  {
    EmpiricalFormula ef;
    ef.estimateFromWeightAndComp(average_weight, C, H, N, O, S, P);
    return ef.getIsotopeDistribution(*this);
  }

  IsotopeDistribution CoarseIsotopePatternGenerator::estimateFromMonoWeightAndComp(double mono_weight, double C, double H, double N, double O, double S, double P)
  {
    EmpiricalFormula ef;
    ef.estimateFromMonoWeightAndComp(mono_weight, C, H, N, O, S, P);
    return ef.getIsotopeDistribution(*this);
  }

  IsotopeDistribution CoarseIsotopePatternGenerator::estimateFromWeightAndCompAndS(double average_weight, UInt S, double C, double H, double N, double O, double P)
  {
    EmpiricalFormula ef;
    ef.estimateFromWeightAndCompAndS(average_weight, S, C, H, N, O, P);
    return ef.getIsotopeDistribution(*this);
  }

  IsotopeDistribution CoarseIsotopePatternGenerator::estimateForFragmentFromPeptideWeight(double average_weight_precursor, double average_weight_fragment, const std::set<UInt>& precursor_isotopes)
  {
    // Element counts are from Senko's Averagine model
    return estimateForFragmentFromWeightAndComp(average_weight_precursor, average_weight_fragment, precursor_isotopes, 4.9384, 7.7583, 1.3577, 1.4773, 0.0417, 0);
  }

  IsotopeDistribution CoarseIsotopePatternGenerator::estimateForFragmentFromPeptideWeightAndS(double average_weight_precursor, UInt S_precursor, double average_weight_fragment, UInt S_fragment, const std::set<UInt>& precursor_isotopes) const
  {
    UInt max_depth = *std::max_element(precursor_isotopes.begin(), precursor_isotopes.end())+1;

    double average_weight_comp_fragment = average_weight_precursor - average_weight_fragment;
    UInt S_comp_fragment = S_precursor - S_fragment;

    // We need the solver to return atomic numbers to be compatible with calcFragmentIsotopeDist.
    // Copying *this keeps any per-element isotope overrides (e.g. isotope labeling).
    CoarseIsotopePatternGenerator solver(*this);
    solver.setMaxIsotope(max_depth);
    solver.setRoundMasses(false);

    EmpiricalFormula ef_fragment;
    ef_fragment.estimateFromWeightAndCompAndS(average_weight_fragment, S_fragment, 4.9384, 7.7583, 1.3577, 1.4773, 0);

    IsotopeDistribution id_fragment(ef_fragment.getIsotopeDistribution(solver));
    IsotopeDistribution id_comp_fragment(solver.estimateFromPeptideWeightAndS(average_weight_comp_fragment, S_comp_fragment));

    return calcFragmentIsotopeDist(id_fragment, id_comp_fragment, precursor_isotopes, ef_fragment.getLightestIsotopeWeight());
  }

  // static
  IsotopeDistribution CoarseIsotopePatternGenerator::approximateFromPeptideWeight(double mass, UInt num_peaks, UInt charge)
  {
    IsotopeDistribution result;
    result.resize(num_peaks);

    // lambda * mass. Lambda is the parameter for Poisson distribution. Value (1/1800) taken from Bellew et al
    double factor = mass / 1800.0;

    // for k=0, non-normalized value is always 1
    result[0] = Peak1D(mass, 1.0f);

    float curr_intensity = 1.0f;
    for (UInt k = 1; k < num_peaks; ++k) // result[0] is always 1 anyway
    {
      curr_intensity *= factor / k; // represents (m * lambda)^k / k!

      // at some point, curr_intensity will become too small for float (which is the intensity type of Peak1D)
      result[k] = Peak1D(mass + (k * OpenMS::Constants::NEUTRON_MASS_U / charge),
                         std::isnan(curr_intensity) ? 0.0f : curr_intensity);
    }

    result.renormalize();

    return result;
  }

  std::vector<double> CoarseIsotopePatternGenerator::approximateIntensities(double mass, UInt num_peaks)
  {
    std::vector<double> result(num_peaks, 1.0);

    // lambda * mass. Lambda is the parameter of Poisson distribution. Value (1/1800) taken from Bellew et al
    double factor = mass / 1800.0;
    double curr_intensity = 1.0;
    double sum = 1.0; // result[0] is always factor^0/1 = 1, which is the reason why we start the loop at 1

    for (UInt k = 1; k < num_peaks; ++k)
    {
      curr_intensity *= factor / k; // represents (m * lambda)^k / k!

      // at some point, curr_intensity will become too small for float (which is the intensity type of Peak1D)
      result[k] = std::isnan(curr_intensity) ? 0.0 : curr_intensity;
      sum += result[k];
    }

    // normalize
    for (double& intensity : result)
    {
      intensity /= sum;
    }

    return result;
  }

  IsotopeDistribution CoarseIsotopePatternGenerator::estimateForFragmentFromRNAWeight(double average_weight_precursor, double average_weight_fragment, const std::set<UInt>& precursor_isotopes)
  {
    return estimateForFragmentFromWeightAndComp(average_weight_precursor, average_weight_fragment, precursor_isotopes, 9.75, 12.25, 3.75, 7, 0, 1);
  }

  IsotopeDistribution CoarseIsotopePatternGenerator::estimateForFragmentFromDNAWeight(double average_weight_precursor, double average_weight_fragment, const std::set<UInt>& precursor_isotopes)
  {
    return estimateForFragmentFromWeightAndComp(average_weight_precursor, average_weight_fragment, precursor_isotopes, 9.75, 12.25, 3.75, 6, 0, 1);
  }

  IsotopeDistribution CoarseIsotopePatternGenerator::estimateForFragmentFromWeightAndComp(double average_weight_precursor, double average_weight_fragment, const std::set<UInt>& precursor_isotopes, double C, double H, double N, double O, double S, double P) const
  {
    UInt max_depth = *std::max_element(precursor_isotopes.begin(), precursor_isotopes.end()) + 1;

    // We need the solver to return atomic numbers to be compatible with calcFragmentIsotopeDist.
    // Copying *this keeps any per-element isotope overrides (e.g. isotope labeling).
    CoarseIsotopePatternGenerator solver(*this);
    solver.setMaxIsotope(max_depth);
    solver.setRoundMasses(false);

    EmpiricalFormula ef_fragment;
    ef_fragment.estimateFromWeightAndComp(average_weight_fragment, C, H, N, O, S, P);
    IsotopeDistribution id_fragment = ef_fragment.getIsotopeDistribution(solver);

    EmpiricalFormula ef_comp_frag;
    ef_comp_frag.estimateFromWeightAndComp(average_weight_precursor-average_weight_fragment, C, H, N, O, S, P);
    IsotopeDistribution id_comp_fragment = ef_comp_frag.getIsotopeDistribution(solver);

    return calcFragmentIsotopeDist(id_fragment, id_comp_fragment, precursor_isotopes, ef_fragment.getLightestIsotopeWeight());
  }

  IsotopeDistribution CoarseIsotopePatternGenerator::calcFragmentIsotopeDist(const IsotopeDistribution& fragment_isotope_dist, const IsotopeDistribution& comp_fragment_isotope_dist, const std::set<UInt>& precursor_isotopes, const double fragment_lightest_iso_mass) const
  {
    IsotopeDistribution result = calcFragmentIsotopeDist_(fragment_isotope_dist.getContainer(), comp_fragment_isotope_dist.getContainer(), precursor_isotopes);

    // replace atomic numbers with masses.
    result.set(correctMass_(result.getContainer(), fragment_lightest_iso_mass));

    return result;
  }

  IsotopeDistribution::ContainerType CoarseIsotopePatternGenerator::convolve(const IsotopeDistribution::ContainerType& left, const IsotopeDistribution::ContainerType& right) const
  {
    if (left.empty() || right.empty())
    {
      return {};
    }

    // ensure the isotope cluster has no gaps
    // (e.g. from Bromine there is only Bromine-79 & Bromine-81, so we need to insert Bromine-80 with zero probability)
    const Container left_l = fillGaps_(left);
    const Container right_l = fillGaps_(right);

    Container::size_type r_max = left_l.size() + right_l.size() - 1;
    if (max_isotope_ != 0)
    {
      r_max = std::min<Container::size_type>(r_max, max_isotope_);
    }
    return convolveGapless(left_l, right_l, r_max);
  }

  IsotopeDistribution::ContainerType CoarseIsotopePatternGenerator::convolvePow_(const IsotopeDistribution::ContainerType& input, Size n) const
  {
    if (input.empty())
    {
      return {};
    }
    // TODO: use FFT convolve?
    if (n == 1)
    {
      return input;
    }

    Size log2n = 0;
    // modification by Chris to prevent infinite loop when n > 2^63
    if (n > (Size(1) << (std::numeric_limits<Size>::digits - 1)))
    {
      log2n = std::numeric_limits<Size>::digits;
    }
    else
    {
      // find binary logarithm of n
      for (; (Size(1) << log2n) < n; ++log2n)
      {
      }
    }

    IsotopeDistribution::ContainerType input_l = fillGaps_(input);

    // get started
    Container result;
    if (n & 1)
    {
      result = input_l;
    }
    else
    {
      result.emplace_back(0, 1.0);
    }


    // to avoid taking unnecessary squares, we check the loop condition
    // somewhere in the middle
    IsotopeDistribution::ContainerType convolution_power = convolveSquare_(input_l);
    for (Size i = 1;; ++i)
    {
      if (n & (Size(1) << i))
      {
        // both operands are already gapless with integer masses, so convolve() would only copy them in fillGaps_()
        Container::size_type r_max = result.size() + convolution_power.size() - 1;
        if (max_isotope_ != 0)
        {
          r_max = std::min<Container::size_type>(r_max, max_isotope_);
        }
        result = convolveGapless(result, convolution_power, r_max);
      }
      // check the loop condition
      if (i >= log2n)
      {
        break;
      }
      // prepare next round
      convolution_power = convolveSquare_(convolution_power);
    }
    return result;
  }

  IsotopeDistribution::ContainerType CoarseIsotopePatternGenerator::convolveSquare_(const IsotopeDistribution::ContainerType& input) const
  {
    Container::size_type r_max = 2 * input.size() - 1;
    // note: squares are capped at max_isotope_ + 1 entries (one more than convolve())
    if (max_isotope_ != 0 && max_isotope_ + 1 < r_max)
    {
      r_max = max_isotope_ + 1;
    }
    return convolveGapless(input, input, r_max);
  }

  IsotopeDistribution CoarseIsotopePatternGenerator::calcFragmentIsotopeDist_(const IsotopeDistribution::ContainerType& fragment_isotope_dist, const IsotopeDistribution::ContainerType& comp_fragment_isotope_dist, const std::set<UInt>& precursor_isotopes) const
  {

    IsotopeDistribution result;

    if (fragment_isotope_dist.empty() || comp_fragment_isotope_dist.empty())
    {
      result.clear();
      return result;
    }

    Container::size_type r_max = fragment_isotope_dist.size();
    if (max_isotope_ != 0)
    {
      r_max = std::min<Container::size_type>(r_max, max_isotope_);
    }

    // pre-fill result with masses
    result.resize(r_max);
    for (IsotopeDistribution::ContainerType::size_type i = 0; i != r_max; ++i)
    {
      result[i] = Peak1D(fragment_isotope_dist[0].getMZ() + i, 0);
    }

    // Example: Let the Precursor formula be C2, and assume precursors M0, M+1, and M+2 were isolated.
    // Let the fragment formula be C1, and therefore the complementary fragment formula is also C1
    //
    // let fi = fragment formula's isotope, pi = precursor formula's isotope, ci = complementary fragment formula's isotope
    // let P(fi=x) be the probability of the formula existing as isotope x in precursor form (i.e. random sample from the universe)
    //
    // We want to calculate the probability the fragment will be isotope x given that we isolated precursors M0,M+1,M+2
    //
    // P(fi=0|pi=0 or pi=1 or pi=2) = P(fi=0) * P(pi=0 or pi=1 or pi=2|fi=0) / P(pi=0 or pi=1 or pi=2)  // Bayes' theorem
    //        = P(fi=0) * (P(pi=0|fi=0) + P(pi=1|fi=0) + P(pi=2|fi=0)) / (P(pi=0) + P(pi=1) + P(pi=2))  // mutually exclusive events
    //        = P(fi=0) * (P(ci=0) + P(ci=1) + P(ci=2)) / (P(pi=0) + P(pi=1) + P(pi=2))                 // The only way pi=x|fi=y, is if ci=x-y
    //        = P(fi=0) * (P(ci=0) + P(ci=1) + P(ci=2))                                                 // ignore normalization for now
    //          ^this is the form we're calculating in the code, which is technically P(fi=0 and (pi=0 or pi=1 or pi=2)) because we didn't normalize
    //        = 0.9893 * (0.9893 + 0.0107 + 0)
    //          Note: In this example, P(ci=2)=0 because the complementary fragment is just C and cannot exist with 2 extra neutrons
    //
    // P(fi=1|pi=0 or pi=1 or pi=2) = P(fi=1) * P(pi=0 or pi=1 or pi=2|fi=1) / P(pi=0 or pi=1 or pi=2)
    //        = P(fi=1) * (P(pi=0|fi=1) + P(pi=1|fi=1) + P(pi=2|fi=1)) / (P(pi=0) + P(pi=1) + P(pi=2))
    //        = P(fi=1) * (P(ci=-1) + P(ci=0) + P(ci=1)) / (P(pi=0) + P(pi=1) + P(pi=2))
    //          Note: P(ci<0)=0
    //        = P(fi=1) * (P(ci=0) + P(ci=1))
    //          ^this is the form we're calculating in the code
    //        = 0.0107 * (0.9893 + 0.0107)
    //
    // P(fi=2|pi=0 or pi=1 or pi=2) = P(fi=2) * P(pi=0 or pi=1 or pi=2|fi=2) / P(pi=0 or pi=1 or pi=2)
    //        = P(fi=2) * (P(pi=0|fi=2) + P(pi=1|fi=2) + P(pi=2|fi=2)) / (P(pi=0) + P(pi=1) + P(pi=2))
    //        = P(fi=2) * (P(ci=-2) + P(ci=-1) + P(ci=0)) / (P(pi=0) + P(pi=1) + P(pi=2))
    //        = P(fi=2) * P(ci=0)
    //          ^this is the form we're calculating in the code
    //        = 0 * (0.9893)
    //          Note: In this example, P(fi=2)=0 because the fragment is just C and cannot exist with 2 extra neutrons.
    //
    // normalization is needed to get true conditional probabilities if desired.
    //
    // result holds r_max entries: max_isotope_ may have truncated it below the length of the input
    for (IsotopeDistribution::ContainerType::size_type i = 0; i < r_max; ++i)
    {
      for (UInt precursor_isotope : precursor_isotopes)
      {
        if (precursor_isotope >= i && (precursor_isotope - i) < comp_fragment_isotope_dist.size())
        {
          result[i].setIntensity(result[i].getIntensity() + comp_fragment_isotope_dist[precursor_isotope - i].getIntensity());
        }
      }
      result[i].setIntensity(result[i].getIntensity() * fragment_isotope_dist[i].getIntensity());
    }
    return result;

  }

  IsotopeDistribution::ContainerType CoarseIsotopePatternGenerator::fillGaps_(const IsotopeDistribution::ContainerType& id) const
  {
    if (id.empty()) return id;
    const Size mass = round(id.front().getMZ());
    const Size massend = round(id.back().getMZ());
    Container id_gapless(massend - mass + 1);
    for (Size k = 0; k < id_gapless.size(); ++k)
    {
      id_gapless[k].setMZ(mass + k);
    }

    for (const auto& peak : id)
    {
      Size to_set = round(peak.getMZ());
      id_gapless[to_set-mass].setIntensity(peak.getIntensity());
    }

    return id_gapless;
  }

  IsotopeDistribution::ContainerType CoarseIsotopePatternGenerator::correctMass_(const IsotopeDistribution::ContainerType& input, const double lighest_iso_weight) const
  {
    IsotopeDistribution::ContainerType result(input.size());

    for (Size i = 0; i < input.size(); ++i)
    {
      // We assume that a coarse isotopic peak is mostly composed of carbon-13's
      // and therefore use the mass difference between carbon-13 and carbon-12
      // to determine the expected mass of a coarse isotopic peak.
      double mass = lighest_iso_weight + (i * Constants::C13C12_MASSDIFF_U);
      if (round_masses_)
      {
        mass = round(mass);
      }

      result[i] = Peak1D(mass, input[i].getIntensity() );
    }

    return result;
  }
}
