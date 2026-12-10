// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow $
// $Authors: Chris Bielow $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/METADATA/SpectrumSettings.h>

#include <limits>
#include <numeric>
#include <vector>

namespace OpenMS
{
/**
  @brief Estimates if the data of a spectrum is raw data or peak data

   @ingroup Kernel
 */
  class OPENMS_DLLAPI PeakTypeEstimator
  {
public:
    /**
        @brief Estimates the peak type of the peaks in the iterator range based on intensity characteristics of up to five maxima

        We estimate profile vs. centroided by looking at highest five peaks in the spectrum.
        If at least two neighbouring sampling points to either side of a local maximum are found within 1 Th,
        the peak is considered a profile peak. The intensities need to decline on both shoulders.

        All sampling points successfully assigned as shoulder points are not considered for searching the next highest peak
        (except local minima at the end of a shoulder, which can be used for shoulders from left and right).

        If 5 peaks or 50% of total spectral intensity has been looked at, we compare the number of peaks hithero classified
        as centroided (C) vs profile (P).
        If P / (C+P) > 0.75, the spectrum is considered profile; centroided otherwise.

        @note if there are less than 5 peaks in the iterator range SpectrumSettings::SpectrumType::UNKNOWN is returned
       */
    template <typename PeakConstIterator>
    static SpectrumSettings::SpectrumType estimateType(const PeakConstIterator& begin, const PeakConstIterator& end)
    {
      typedef typename PeakConstIterator::value_type PeakT;
      // abort if there are less than 5 peak in the iterator range
      if (end - begin < 5)
      {
        return SpectrumSettings::SpectrumType::UNKNOWN;
      }

      const int max_peaks = 5; // maximal number of peaks we are looking at
      int profile_evidence = 0; // number of peaks found to be profile
      int centroid_evidence = 0; // number of peaks found to be centroided

      // copy data, since we need to modify
      std::vector<PeakT> data(begin, end);
      // total intensity of spectrum
      double total_int = std::accumulate(begin, end, 0.0, [](double int_, const PeakT& p) { return int_ + p.getIntensity(); } );
      double explained_int = 0;
      // get the 5 highest peaks
      for (int i = 0; i < max_peaks; ++i)
      {
        // stop if we explained +50% of all intensity
        // (due to danger of interpreting noise - usually wrongly classified as centroided data)
        if (explained_int > 0.5 * total_int) break;

        double int_max = 0;
        Size idx = std::numeric_limits<Size>::max();
        // find highest peak position
        for (Size j = 0; j < data.size(); ++j)
        {
          if (data[j].getIntensity() > int_max)
          {
            int_max = data[j].getIntensity();
            idx = j;
          }
        }
        // no more peaks
        if (idx == std::numeric_limits<Size>::max()) break;

        // check left and right peak shoulders and count number of sample points
        auto it_max = data.begin() + idx; // non-const, since we need to modify the peaks
        auto it = it_max;
        double int_last = int_max;
        while (it != data.begin()
               && it->getIntensity() <= int_last        // at most 100% of last sample point
               && it->getIntensity() > 0
               && (it->getIntensity() / int_last) > 0.1 // at least 10% of last sample point
               && it->getMZ() + 1 > it_max->getMZ())    // at most 1 Th away
        {
          int_last = it->getIntensity();
          explained_int += int_last;
          it->setIntensity(0); // remove peak from future consideration
          --it;
        }
        // if the current point is rising again, restore the intensity of the
        // previous 'sink' point (because it could belong to a neighbour peak)
        // e.g. imagine intensities: 1-2-3-2-1-2-4-2-1. We do not want to destroy the middle '1'
        if (it->getIntensity() > int_last) (it+1)->setIntensity(int_last);

        bool break_left = false;
        if (it_max - it < 2+1)  // 'it' does not fulfill the conditions, i.e. does not count
        { // fewer than two sampling points on left shoulder
          break_left = true;
          // do not end loop here.. we still need to clean up the right side
        }
        it_max->setIntensity(int_max); // restore center intensity
        explained_int -= int_max;
        it = it_max;
        int_last = int_max;
        while (it != data.end()
               && it->getIntensity() <= int_last        // at most 100% of last sample point
               && it->getIntensity() > 0
               && (it->getIntensity() / int_last) > 0.1 // at least 10% of last sample point
               && it->getMZ() - 1 < it_max->getMZ())    // at most 1 Th away
        {
          int_last = it->getIntensity();
          explained_int += int_last;
          it->setIntensity(0); // remove peak from future consideration
          ++it;
        }
        // if the current point is rising again, restore the intensity of the
        // previous 'sink' point (because it could belong to a neighbour peak)
        // e.g. imagine intensities: 1-2-4-2-1-2-3-2-1. We do not want to destroy the middle '1'
        // (note: the sequence is not identical to the one of the left shoulder)
        if (it != data.end() && it->getIntensity() > int_last) (it-1)->setIntensity(int_last);

        if (break_left || it - it_max < 2+1)  // 'it' does not fulfill the conditions, i.e. does not count
        { // fewer than two sampling points on right shoulder
          ++centroid_evidence;
          continue;
        }
        // peak has at least two sampling points on either side within 1 Th
        ++profile_evidence;

      }

      float evidence_ratio = profile_evidence / float(profile_evidence + centroid_evidence);
      // more than 75% of the inspected peaks are profile
      return evidence_ratio > 0.75 ? SpectrumSettings::SpectrumType::PROFILE : SpectrumSettings::SpectrumType::CENTROID;
    }

    // Note: an earlier approach compared the first and third quartile of inter-peak m/z distances (profile data has
    // unimodal spacing around the sampling interval, centroided data multimodal spacing). It was dropped because it does not
    // work reliably across instrument classes, resolutions and m/z ranges (e.g. nearly-empty spectra, high m/z).
    // See the git history of this file if you want to revisit it.
  };

} // namespace OpenMS
