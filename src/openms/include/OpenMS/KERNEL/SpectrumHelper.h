// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg$
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/MATH/StatisticFunctions.h>
#include <OpenMS/METADATA/DataArrays.h>
#include <OpenMS/KERNEL/MSSpectrum.h>
#include <OpenMS/CONCEPT/LogStream.h>

#include <type_traits>

namespace OpenMS
{
  /**
    @brief Helper functions for MSSpectrum and MSChromatogram.

    @ingroup Kernel
  */

  /// Returns an iterator to the first data array with the given name. 
  /// The end iterator is returned in case no data array with given name exists.
  template <class DataArrayT>
  typename DataArrayT::iterator getDataArrayByName(DataArrayT& a, const std::string& name)
  {
    return std::find_if(a.begin(), a.end(), [&name](const auto& da) { return da.getName() == name; });
  }
  
  template <class DataArrayT>
  typename DataArrayT::const_iterator getDataArrayByName(const DataArrayT& a, const std::string& name)
  {
    return std::find_if(a.begin(), a.end(), [&name](const auto& da) { return da.getName() == name; });
  }

  /// remove all peaks EXCEPT in the given range
  template <typename PeakContainerT>
  void removePeaks(
    PeakContainerT& p,
    const double pos_start,
    const double pos_end,
    const bool ignore_data_arrays = false
  )
  {
    const auto it_start = p.PosBegin(pos_start);
    const auto it_end = p.PosEnd(pos_end);
    const Size hops_left = std::distance(p.begin(), it_start);
    if (!ignore_data_arrays)
    {
      const Size n_elems = std::distance(it_start, it_end);
      // trim all data arrays that run parallel to the peaks (must happen before the peaks are erased)
      auto trim = [&](auto& arrays)
      {
        for (auto& da : arrays)
        {
          if (da.size() == p.size())
          {
            da.erase(da.begin() + hops_left + n_elems, da.end());
            da.erase(da.begin(), da.begin() + hops_left);
          }
        }
      };
      trim(p.getStringDataArrays());
      trim(p.getFloatDataArrays());
      trim(p.getIntegerDataArrays());
    }
    // erase the tail first, so the head can be addressed by its (unchanged) offset
    p.erase(it_end, p.end());
    p.erase(p.begin(), p.begin() + hops_left);
  }

  template <typename PeakContainerT>
  void subtractMinimumIntensity(PeakContainerT& p)
  {
    if (p.empty()) return;

    // compare via getIntensity() only, so any peak type with getIntensity()/setIntensity() works (no nested IntensityLess required)
    const double rebase = -std::min_element(p.begin(), p.end(),
      [](const auto& a, const auto& b) { return a.getIntensity() < b.getIntensity(); })->getIntensity();
    for (auto& peak : p)
    {
      peak.setIntensity(peak.getIntensity() + rebase);
    }
    // Note: data arrays are not updated
  }
  
  /**
   * @brief Possible methods for merging peak intensities.
   * 
   * @see makePeakPositionUnique() 
   **/
  enum class IntensityAveragingMethod : int { MEDIAN, MEAN, SUM, MIN, MAX };
  
  /**
   * @brief Make peak positions unique.
   * 
   * A peak container may contain multiple peaks with the same position, i.e. either
   * an MSSpectrum containing peaks with the same m/z position, or an MSChromatogram
   * containing peaks with identical RT position. One scenario where this might happen
   * is when multiple spectra are merged to a single one.
   * 
   * The method combines peaks with the same position to a single one with the
   * intensity determined by method m.
   *
   * The meta data of @p p is kept. Its data arrays are removed (with a warning).
   * If one of them was the ion mobility array of a spectrum (or the spectrum is marked as
   * IMFormat::IM_PEAK), its IM format and IM peak type are reset to UNKNOWN, so that
   * IMTypes::determineIMFormat() infers the format from the remaining data (e.g. the drift time).
   * The ranges are recomputed from the merged peaks; an empty container gets empty ranges.
   *
   * @param[in] p The peak container to be manipulated.
   * @param[in] m The method for determining peak intensity from peaks with same position (median, mean, sum, min, max).
   **/
  template <typename PeakContainerT>
  void makePeakPositionUnique(PeakContainerT& p, const IntensityAveragingMethod m = IntensityAveragingMethod::MEDIAN)
  {
    if (!p.getFloatDataArrays().empty() || !p.getStringDataArrays().empty() || !p.getIntegerDataArrays().empty())
    {
      OPENMS_LOG_WARN << "Warning: data arrays are being ignored in the method SpectrumHelper::makePeakPositionUnique().\n";
    }

    if (p.empty())
    {
      p.clearRanges();
      return;
    }

    p.sortByPosition();
    
    double current_position = p.begin()->getPos();
    PeakContainerT p_new;
    p_new.copyMetaDataFrom(p);
    if constexpr (std::is_same_v<PeakContainerT, MSSpectrum>)
    {
      if (p.containsIMData() || p.getIMFormat() == IMFormat::IM_PEAK)
      {
        p_new.setIMFormat(IMFormat::UNKNOWN);
        p_new.setIMPeakType(IMPeakType::UNKNOWN);
      }
    }
    std::vector<double> intensities_at_same_position;
    // add a peak at current_position with the merged intensities to the new peak container
    auto add_merged_peak = [&]()
    {
      const auto b = intensities_at_same_position.begin();
      const auto e = intensities_at_same_position.end();
      double intensity_new(0);
      switch (m)
      {
        case IntensityAveragingMethod::MEDIAN: intensity_new = Math::median(b, e); break;
        case IntensityAveragingMethod::MEAN: intensity_new = Math::mean(b, e); break;
        case IntensityAveragingMethod::SUM: intensity_new = Math::sum(b, e); break;
        case IntensityAveragingMethod::MIN: intensity_new = *std::min_element(b, e); break;
        case IntensityAveragingMethod::MAX: intensity_new = *std::max_element(b, e); break;
      }
      p_new.emplace_back(current_position, intensity_new);
    };
    for (const auto& peak : p)
    {
      if (peak.getPos() > current_position)
      {
        add_merged_peak();
        current_position = peak.getPos();
        intensities_at_same_position.clear();
      }
      intensities_at_same_position.push_back(peak.getIntensity());
    }
    add_merged_peak(); // the very last peak

    p = std::move(p_new);
    p.updateRanges();
  }

  /**
   * @brief Copies only the meta data contained in the input spectrum to the output spectrum.
   * 
   * @note Actual data is not copied.
   *
   * @param[in] input The input spectrum.
   * @param[out] output The output spectrum (will be cleared and will contain all metadata of the input spectrum).
   * @param[in] clear_spectrum Whether the output spectrum should be cleared first (all raw data and data arrays will be deleted)
   **/
  OPENMS_DLLAPI void copySpectrumMeta(const MSSpectrum & input, MSSpectrum & output, bool clear_spectrum = true);
  
} // namespace OpenMS

