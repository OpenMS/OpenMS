// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/INTERFACES/IMSDataConsumer.h>
#include <OpenMS/KERNEL/MSSpectrum.h>

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace OpenMS::OpenDIA
{
  /**
    @brief Stream MS2 spectra once and extract, for a set of windows, a 32-bin RT profile of every requested ion m/z.

    Used by the inference of peptidoforms after the final scoring pass: only the scored windows that pass its gate are
    extracted, and only their detection fragments, site-determining ions and null ions. Nothing is stored for other
    precursors.

    For a window and an MS2 spectrum that isolates the window's precursor m/z, with RT in [apex - half, apex + half],
    the intensity of every point within ppm of an ion m/z goes to bin floor((rt - apex + half) / (2 half) x BINS)
    (clamped to the last bin). The bin is also marked as sampled. Points with RT in [rt_start, rt_end] add
    ppm error x intensity and intensity to the ion's ppm sums. Spectra must arrive in RT order (else std::runtime_error).
  */
  class IonGridCollector final : public Interfaces::IMSDataConsumer
  {
  public:
    static constexpr std::size_t BINS = 32;
    using Profile = std::array<float, BINS>;

    struct Window
    {
      double precursor_mz = 0.0;
      double apex = 0.0, half = 15.0;        ///< Grid centre and half width (s, > 0).
      double rt_start = 0.0, rt_end = 0.0;   ///< Peak boundaries (ppm sums only).
      double im = 0.0;                       ///< Calibrated 1/K0 (0 = no mobility filter).
      std::uint32_t ion_begin = 0, ion_end = 0;  ///< Range in the ion m/z list (sorted ascending inside the range).
    };

    /**
      @param[in] windows Windows to extract.
      @param[in] ion_mz Calibrated ion m/z values, one range per window.
      @param[in] ppm Extraction half width in ppm (> 0).
      @param[in] im_half_width Half width in 1/K0 for windows with im > 0 (0 = pooled).
      @throws std::invalid_argument On inconsistent ranges or settings.
    */
    IonGridCollector(std::vector<Window> windows, std::vector<double> ion_mz, double ppm, double im_half_width = 0.0);

    void consumeSpectrum(MSSpectrum& spectrum) override;
    void consumeChromatogram(MSChromatogram&) override {}
    void setExpectedSize(std::size_t, std::size_t) override {}
    void setExperimentalSettings(const ExperimentalSettings&) override {}
    /// Treat a mobility array whose unit is not CCS as 1/K0 (as the other collectors).
    void setImArrayAsVssc(bool on) { im_array_as_vssc_ = on; }

    const std::vector<Window>& windows() const { return windows_; }
    /// Profile of ion @p ion (index in the ion m/z list).
    const Profile& profile(std::size_t ion) const { return profiles_[ion]; }
    /// Calibrated m/z of ion @p ion (index in the ion m/z list).
    double mz(std::size_t ion) const { return mz_[ion]; }
    /// Intensity-weighted ppm error sum and the intensity sum of the ion inside the boundaries.
    double ppmSum(std::size_t ion) const { return ppm_sum_[ion]; }
    double ppmWeight(std::size_t ion) const { return ppm_weight_[ion]; }
    /// Bit b set if a spectrum isolating the window's precursor fell in bin b.
    std::uint32_t sampled(std::size_t window) const { return sampled_[window]; }
    /// Bin of @p rt in window @p window (clamped to 0..BINS-1).
    std::size_t bin(std::size_t window, double rt) const;

  private:
    std::vector<Window> windows_;
    std::vector<double> mz_;
    std::vector<Profile> profiles_;
    std::vector<double> ppm_sum_, ppm_weight_;
    std::vector<std::uint32_t> sampled_;
    std::vector<std::uint32_t> by_start_;  ///< Windows by apex - half.
    std::vector<std::uint32_t> active_;
    std::size_t next_ = 0;
    double ppm_, im_half_;
    bool im_array_as_vssc_ = false;
    double last_rt_;
  };
}
