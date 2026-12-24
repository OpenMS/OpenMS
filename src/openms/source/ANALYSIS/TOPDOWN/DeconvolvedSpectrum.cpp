// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Kyowon Jeong, Jihyung Kim $
// $Authors: Kyowon Jeong, Jihyung Kim $
// --------------------------------------------------------------------------

#include <OpenMS/ANALYSIS/TOPDOWN/DeconvolvedSpectrum.h>
#include <algorithm>
#include <exception>

#include <unordered_set>

namespace OpenMS
{
  DeconvolvedSpectrum::DeconvolvedSpectrum(const int scan_number) : scan_number_(scan_number)
  {
  }

  bool DeconvolvedSpectrum::operator<(const DeconvolvedSpectrum& a) const
  {
    return this->scan_number_ < a.scan_number_;
  }

  bool DeconvolvedSpectrum::operator>(const DeconvolvedSpectrum& a) const
  {
    return this->scan_number_ > a.scan_number_;
  }

  bool DeconvolvedSpectrum::operator==(const DeconvolvedSpectrum& a) const
  {
    return this->scan_number_ == a.scan_number_;
  }

  MSSpectrum DeconvolvedSpectrum::toSpectrum(const int to_charge, double tol, bool retain_undeconvolved)
  {
    auto out_spec = MSSpectrum(spec_);
    out_spec.clear(false);

    // An empty (e.g. default-constructed) DeconvolvedSpectrum has no peak groups; return a header-only
    // spectrum instead of dereferencing peak_groups_[0] below (out-of-bounds access).
    if (peak_groups_.empty())
    {
      return out_spec;
    }

    double charge_mass_offset = (double)abs(to_charge) * FLASHHelperClasses::getChargeMass(to_charge >= 0);
    std::unordered_set<double> deconvolved_mzs;
    std::stringstream val {};

    val << "tol=" << std::to_string(tol) << ";massoffset=" << std::to_string(charge_mass_offset) << ";chargemass=" << std::to_string(FLASHHelperClasses::getChargeMass(peak_groups_[0].isPositive()));
    if (!precursor_peak_group_.empty())
    {
      val << ";precursorscan=" << precursor_scan_number_ << ";precursormass=" << std::to_string(precursor_peak_group_.getMonoMass())
          << ";precursorQscore=" << std::to_string(precursor_peak_group_.getQscore2D())  << ";precursorSNR=" << std::to_string(precursor_peak_group_.getChargeSNR(precursor_peak_.getCharge()))
          << ";precursorQscore1D=" << std::to_string(precursor_peak_group_.getQscore());
    }
    else
    {
      val << ";precursorscan=0;precursormass=0;precursorQscore=0;precursorSNR=0";
    }
    if (decoy_precursor_mass_ > 0)
    {
      val << ";decoyprecursormass=" << std::to_string(decoy_precursor_mass_) << ";decoyprecursorweight=" << std::to_string(decoy_precursor_weight_)
          << ";decoyprecursorQscore=" << std::to_string(decoy_precursor_qscore_) << ";decoyprecursorQscore1D=" << std::to_string(decoy_precursor_qscore1d_);
    }

    val << ";peaks=";
    out_spec.reserve(size());
    for (auto& pg : *this)
    {
      if (pg.empty() || pg.getTargetDecoyType() != PeakGroup::TargetDecoyType::target)
      {
        continue;
      }

      out_spec.emplace_back(pg.getMonoMass() + charge_mass_offset, pg.getIntensity());
      auto [z1, z2] = pg.getAbsChargeRange();
      int min_iso = -1, max_iso = 0;

      for (auto& p : pg)
      {
        min_iso = min_iso < 0 ? p.isotopeIndex : std::min(min_iso, p.isotopeIndex);
        max_iso = std::max(max_iso, p.isotopeIndex);
      }
      val << z1 << ":" << z2 << "," << min_iso << ":" << max_iso << ";";

      if (retain_undeconvolved)
      {
        for (auto& p : pg)
        {
          deconvolved_mzs.insert(p.mz);
        }
      }
    }

    val << "cos=";
    for (auto& pg : *this)
    {
      if (pg.empty() || pg.getTargetDecoyType() != PeakGroup::TargetDecoyType::target)
      {
        continue;
      }
      val << pg.getIsotopeCosine() << ",";
    }

    val << ";snr=";
    for (auto& pg : *this)
    {
      if (pg.empty() || pg.getTargetDecoyType() != PeakGroup::TargetDecoyType::target)
      {
        continue;
      }
      val << pg.getSNR() << ",";
    }

    val << ";qscore=";
    for (auto& pg : *this)
    {
      if (pg.empty() || pg.getTargetDecoyType() != PeakGroup::TargetDecoyType::target)
      {
        continue;
      }
      val << pg.getQscore2D() << ",";
    }

    val << ";qvalue=";
    for (auto& pg : *this)
    {
      if (pg.empty() || pg.getTargetDecoyType() != PeakGroup::TargetDecoyType::target)
      {
        continue;
      }
      val << pg.getQvalue() << ",";
    }
    out_spec.setMetaValue("DeconvMassInfo", val.str());

    if (retain_undeconvolved)
    {
      for (const auto& p : spec_)
      {
        if (deconvolved_mzs.contains(p.getMZ())) // if p is deconvolved
        {
          continue;
        }
        out_spec.emplace_back(p.getMZ() + charge_mass_offset - FLASHHelperClasses::getChargeMass(to_charge >= 0), p.getIntensity());
      }
    }
    out_spec.sortByPosition();
    if (!precursor_peak_group_.empty())
    {
      Precursor precursor(precursor_peak_);
      precursor.setCharge(to_charge);
      precursor.setMZ(precursor_peak_group_.getMonoMass() + charge_mass_offset);
      precursor.setIntensity(precursor_peak_group_.getIntensity());

      out_spec.getPrecursors().clear();
      out_spec.getPrecursors().emplace_back(precursor);
    }
    return out_spec;
  }

  const MSSpectrum& DeconvolvedSpectrum::getOriginalSpectrum() const
  {
    return spec_;
  }

  const PeakGroup& DeconvolvedSpectrum::getPrecursorPeakGroup() const
  {
    return precursor_peak_group_;
  }

  int DeconvolvedSpectrum::getPrecursorCharge() const
  {
    return precursor_peak_.getCharge();
  }

  double DeconvolvedSpectrum::getCurrentMaxMass(const double max_mass) const
  {
    if (spec_.getMSLevel() == 1 || precursor_peak_group_.empty())
    {
      return max_mass;
    }
    // with the window bounds, the heaviest mass in the isolation window (see getCurrentMaxAbsCharge)
    const double precursor_mass = precursor_peak_group_.useWindowBounds()
                                    ? std::max(precursor_peak_group_.getMonoMass(), precursor_peak_group_.getWindowMaxMass())
                                    : precursor_peak_group_.getMonoMass();
    return std::min(max_mass, precursor_mass);
  }

  double DeconvolvedSpectrum::getCurrentMinMass(const double min_mass) const
  {
    if (spec_.getMSLevel() == 1)
    {
      return min_mass;
    }
    return 50.0;
  }

  int DeconvolvedSpectrum::getCurrentMaxAbsCharge(const int max_abs_charge) const
  {
    if (spec_.getMSLevel() == 1 || precursor_peak_group_.empty())
    {
      return max_abs_charge;
    }
    // A fragment ion carries at most the charge of the isolated precursor ion: its mass over the isolation m/z (precursor_peak_). The
    // charge state of the precursor mass with the best SNR in MS1 (the rep charge) is often lower: on Eclip_1480, 42% of the spectra
    // whose proteoforms TopPIC found and FLASHTnT did not were isolated above that charge, and the fragments in between were never
    // deconvolved.
    const int iso_z = abs(precursor_peak_.getCharge());
    int bound = iso_z > 0 ? iso_z : abs(precursor_peak_group_.getRepAbsCharge());
    // with the window bounds (the pass that chooses the precursor among the masses of the isolation window by the fragments), any
    // of those masses may be the fragmented one
    if (precursor_peak_group_.useWindowBounds()) bound = std::max(bound, precursor_peak_group_.getWindowMaxCharge());
    return std::min(max_abs_charge, bound);
  }

  const Precursor& DeconvolvedSpectrum::getPrecursor() const
  {
    return precursor_peak_;
  }

  const Precursor& DeconvolvedSpectrum::getDeconvolvedPrecursor() const
  {
    return deconvolved_precursor_peak_;
  }


  int DeconvolvedSpectrum::getScanNumber() const
  {
    return scan_number_;
  }

  int DeconvolvedSpectrum::getPrecursorScanNumber() const
  {
    return precursor_scan_number_;
  }

  const Precursor::ActivationMethod& DeconvolvedSpectrum::getActivationMethod() const
  {
    return activation_method_;
  }

  void DeconvolvedSpectrum::setPrecursor(const Precursor& precursor)
  {
    precursor_peak_ = precursor;
  }

  void DeconvolvedSpectrum::setDeconvolvedPrecursor(const Precursor& precursor)
  {
    deconvolved_precursor_peak_ = precursor;
  }

  void DeconvolvedSpectrum::setPrecursorMassIntensityMap(const std::vector<std::tuple<double, double>>& map)
  {
    precursor_mass_intensity_map_ = map;
  }


  void DeconvolvedSpectrum::setActivationMethod(const Precursor::ActivationMethod& method)
  {
    activation_method_ = method;
  }

  void DeconvolvedSpectrum::setPrecursorPeakGroup(const PeakGroup& pg)
  {
    precursor_peak_group_ = pg;
  }

  void DeconvolvedSpectrum::setOriginalSpectrum(const MSSpectrum& spec)
  {
    auto filter_str = spec.getMetaValue("filter string").toString();
    Size pos = filter_str.find("cv=");

    double cv = 1e5; // none: a spectrum without a CV does not keep that of the spectrum set before
    if (pos != std::string::npos)
    {
      Size end = filter_str.find(" ", pos);
      if (end == std::string::npos) end = filter_str.length() - 1;
      try
      {
        cv = std::stod(filter_str.substr(pos + 3, end - pos));
      }
      catch (const std::exception&)
      {
        // "cv=" without a number: the CV is unknown, the spectrum is used all the same
      }
    }
    cv_ = cv;
    spec_ = spec;
  }

  double DeconvolvedSpectrum::getCV() const
  {
    return cv_;
  }

  void DeconvolvedSpectrum::setPrecursorScanNumber(const int scan_number)
  {
    precursor_scan_number_ = scan_number;
  }

  std::vector<PeakGroup>::const_iterator DeconvolvedSpectrum::begin() const noexcept
  {
    return peak_groups_.begin();
  }

  std::vector<PeakGroup>::const_iterator DeconvolvedSpectrum::end() const noexcept
  {
    return peak_groups_.end();
  }

  std::vector<PeakGroup>::iterator DeconvolvedSpectrum::begin() noexcept
  {
    return peak_groups_.begin();
  }

  std::vector<PeakGroup>::iterator DeconvolvedSpectrum::end() noexcept
  {
    return peak_groups_.end();
  }

  const PeakGroup& DeconvolvedSpectrum::operator[](const Size i) const
  {
    return peak_groups_[i];
  }

  PeakGroup& DeconvolvedSpectrum::operator[](const Size i)
  {
    return peak_groups_[i];
  }

  void DeconvolvedSpectrum::push_back(const PeakGroup& pg)
  {
    peak_groups_.push_back(pg);
  }

  void DeconvolvedSpectrum::push_back(PeakGroup&& pg)
  {
    peak_groups_.push_back(std::move(pg));
  }

  void DeconvolvedSpectrum::swapPeakGroups(std::vector<PeakGroup>& x)
  {
    peak_groups_.swap(x);
  }

  void DeconvolvedSpectrum::emplace_back(const PeakGroup& pg)
  {
    peak_groups_.emplace_back(pg);
  }

  void DeconvolvedSpectrum::pop_back()
  {
    peak_groups_.pop_back();
  }

  PeakGroup& DeconvolvedSpectrum::back()
  {
    return peak_groups_.back();
  }

  Size DeconvolvedSpectrum::size() const noexcept
  {
    return peak_groups_.size();
  }

  void DeconvolvedSpectrum::clear()
  {
    std::vector<PeakGroup>().swap(peak_groups_);
  }

  void DeconvolvedSpectrum::reserve(Size n)
  {
    peak_groups_.reserve(n);
  }

  bool DeconvolvedSpectrum::empty() const
  {
    return peak_groups_.empty();
  }

  bool DeconvolvedSpectrum::isDecoy() const
  {
    if (empty())
      return false;
    //if (peak_groups_[0].getTargetDecoyType() != PeakGroup::TargetDecoyType::target)
    //  return true;
    if (!precursor_peak_group_.empty() && precursor_peak_group_.getTargetDecoyType() != PeakGroup::TargetDecoyType::target)
      return true;
    return false;
  }

  const FLASHHelperClasses::IsobaricQuantities DeconvolvedSpectrum::getQuantities() const
  {
    return quantities_;
  }

  void DeconvolvedSpectrum::setQuantities(const FLASHHelperClasses::IsobaricQuantities& quantities)
  {
    quantities_ = quantities;
  }

  void DeconvolvedSpectrum::setPeakGroups(const std::vector<PeakGroup>& x)
  {
    std::vector<PeakGroup>().swap(peak_groups_);
    peak_groups_ = x;
  }

  void DeconvolvedSpectrum::setPeakGroups(std::vector<PeakGroup>&& x)
  {
    peak_groups_ = std::move(x);
  }

  void DeconvolvedSpectrum::sort()
  {
    std::sort(peak_groups_.begin(), peak_groups_.end());
  }

  void DeconvolvedSpectrum::sortByQscore2D()
  {
    std::sort(peak_groups_.begin(), peak_groups_.end(), [](const PeakGroup& p1, const PeakGroup& p2) { return p1.getQscore2D() > p2.getQscore2D(); });
  }

  void DeconvolvedSpectrum::sortByQscore()
  {
    std::sort(peak_groups_.begin(), peak_groups_.end(), [](const PeakGroup& p1, const PeakGroup& p2) { return p1.getQscore() > p2.getQscore(); });
  }

  void DeconvolvedSpectrum::sortByQScoreAllCharges()
  {
    std::sort(peak_groups_.begin(), peak_groups_.end(), [](const PeakGroup& p1, const PeakGroup& p2) { return p1.getBestQScore() > p2.getBestQScore(); });
  }

  void DeconvolvedSpectrum::sortByIntensity()
  {
    std::sort(peak_groups_.begin(), peak_groups_.end(), [](const PeakGroup& p1, const PeakGroup& p2) { return p1.getMaxChargeIntensity() > p2.getMaxChargeIntensity(); });
  }

} // namespace OpenMS
