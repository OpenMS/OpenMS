// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Hannes Roest $
// $Authors: Eva Lange $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/CONCEPT/Types.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/INTERFACES/DataStructures.h>
#include <OpenMS/MATH/MathFunctions.h>

#include <cmath>
#include <vector>

#include <iostream>

namespace OpenMS
{
  /**
    @brief This class represents a Gaussian lowpass-filter which works on uniform as well as on non-uniform profile data.

    Gaussian filters are important in many signal processing,
    image processing, and communication applications. These filters are characterized by narrow bandwidths,
    sharp cutoffs, and low passband ripple. A key feature of Gaussian filters is that the Fourier transform of a
    Gaussian is also a Gaussian, so the filter has the same response shape in both the time and frequency domains.
    The coefficients \f$ \emph{coeffs} \f$ of the Gaussian-window with length \f$ \emph{frameSize} \f$ are calculated
    from the gaussian distribution
    \f[ \emph{coeff}(x) = \frac{1}{\sigma \sqrt{2\pi}} e^{\frac{-x^2}{2\sigma^2}} \f]
    where \f$ x=[-\frac{frameSize}{2},...,\frac{frameSize}{2}] \f$ represents the window area and \f$ \sigma \f$
    is the standard derivation.

    @note The wider the kernel width the smoother the signal (the more detail information get lost!).
          Use a gaussian filter kernel which has approximately the same width as your mass peaks,
          whereas the gaussian peak width corresponds approximately to 8*sigma.

    @note The data must be sorted according to ascending m/z!

    @note Near the first and the last data point the window is cut off at the data and the remaining kernel area is
          normalized to one. The first and the last data point contribute to all points within the window.
          Data points without a neighbor inside the window get an intensity of zero.

    @ingroup SignalProcessing
  */

// #define DEBUG_FILTERING

  class OPENMS_DLLAPI GaussFilterAlgorithm 
  {
public:
    /// Constructor
    GaussFilterAlgorithm();

    /// Destructor
    virtual ~GaussFilterAlgorithm();

    /**
      @brief Smoothes an Spectrum containing profile data.
    */
    bool filter(OpenMS::Interfaces::SpectrumPtr spectrum)
    {
      // create new arrays for mz / intensity data and set their size
      OpenMS::Interfaces::BinaryDataArrayPtr intensity_array(new OpenMS::Interfaces::BinaryDataArray);
      OpenMS::Interfaces::BinaryDataArrayPtr mz_array(new OpenMS::Interfaces::BinaryDataArray);
      mz_array->data.resize(spectrum->getMZArray()->data.size());
      intensity_array->data.resize(spectrum->getMZArray()->data.size());

      // apply the filter
      bool ret_val = filter(
          spectrum->getMZArray()->data.begin(), 
          spectrum->getMZArray()->data.end(),
          spectrum->getIntensityArray()->data.begin(),
          mz_array->data.begin(), intensity_array->data.begin()
          );
      // set the data of the spectrum to the new mz / int arrays
      spectrum->setMZArray(mz_array);
      spectrum->setIntensityArray(intensity_array);
      return ret_val;
    }

    /**
      @brief Smoothes an Chromatogram containing profile data.
    */
    bool filter(OpenMS::Interfaces::ChromatogramPtr chromatogram)
    {
      // create new arrays for rt / intensity data and set their size
      OpenMS::Interfaces::BinaryDataArrayPtr intensity_array(new OpenMS::Interfaces::BinaryDataArray);
      OpenMS::Interfaces::BinaryDataArrayPtr rt_array(new OpenMS::Interfaces::BinaryDataArray);
      rt_array->data.resize(chromatogram->getTimeArray()->data.size());
      intensity_array->data.resize(chromatogram->getTimeArray()->data.size());

      // apply the filter
      bool ret_val = filter(
          chromatogram->getTimeArray()->data.begin(), 
          chromatogram->getTimeArray()->data.end(),
          chromatogram->getIntensityArray()->data.begin(),
          rt_array->data.begin(), intensity_array->data.begin()
          );
      // set the data of the chromatogram to the new rt / int arrays
      chromatogram->setTimeArray(rt_array);
      chromatogram->setIntensityArray(intensity_array);
      return ret_val;
    }

    /**
      @brief Smoothes two data arrays.

      Convolutes the filter and the profile data and writes the results into the output iterators mz_out and int_out. 
    */
    template <typename ConstIterT, typename IterT>
    bool filter(
        ConstIterT mz_in_start,
        ConstIterT mz_in_end,
        ConstIterT int_in_start,
        IterT mz_out,
        IterT int_out)
    {
      bool found_signal = false;

      ConstIterT mz_it = mz_in_start;
      ConstIterT int_it = int_in_start;
      for (; mz_it != mz_in_end; mz_it++, int_it++)
      {
        // if ppm tolerance is used, calculate a reasonable width value for this m/z
        if (use_ppm_tolerance_)
        {
          initialize(Math::ppmToMass(ppm_tolerance_, *mz_it), spacing_, ppm_tolerance_, use_ppm_tolerance_);
        }

        double new_int = integrate_(mz_it, int_it, mz_in_start, mz_in_end);
        
        // store new intensity and m/z into output iterator
        *mz_out = *mz_it;
        *int_out = new_int;
        ++mz_out;
        ++int_out;

        if (fabs(new_int) > 0) found_signal = true;
      }
      return found_signal;
    }

    void initialize(double gaussian_width, double spacing, double ppm_tolerance, bool use_ppm_tolerance);

protected:

    ///Coefficients
    std::vector<double> coeffs_;
    /// The standard derivation  \f$ \sigma \f$.
    double sigma_;
    /// The spacing of the pre-tabulated kernel coefficients
    double spacing_;

    // tolerance in ppm
    bool use_ppm_tolerance_;
    double ppm_tolerance_;

    /// Computes the convolution over complete observed segments inside the Gaussian cutoff.
    template <typename InputPeakIterator>
    double integrate_(InputPeakIterator x, InputPeakIterator y, InputPeakIterator first, InputPeakIterator last)
    {
      double weighted_signal = 0.0;
      double normalization = 0.0;
      const Size count = coeffs_.size();
      const double radius = count * spacing_;
      const double start_pos = *x - radius;
      const double end_pos = *x + radius;

      const auto kernel_weight = [&](double distance, double table_position)
      {
        Size left = static_cast<Size>(table_position);
        // Division can round onto a knot whose stored position is above distance.
        if (left > 0 && left * spacing_ > distance)
        {
          --left;
        }

        if (left + 1 == count)
        {
          return coeffs_[left];
        }
        const double fraction = std::fabs(left * spacing_ - distance) / spacing_;
        return (1 - fraction) * coeffs_[left] + fraction * coeffs_[left + 1];
      };

      auto add_interval = [&](InputPeakIterator inner_x, InputPeakIterator inner_y,
                              InputPeakIterator outer_x, InputPeakIterator outer_y)
      {
        const double outer_distance = std::fabs(*x - *outer_x);
        const double table_position = outer_distance / spacing_;
        if (!(outer_distance < radius && table_position < count))
        {
          return false;
        }
        const double outer_weight = kernel_weight(outer_distance, table_position);
        const double inner_distance = std::fabs(*x - *inner_x);
        const double inner_weight = kernel_weight(inner_distance, inner_distance / spacing_);
        const double half_width = std::fabs(*inner_x - *outer_x) / 2.0;
        normalization += half_width * (inner_weight + outer_weight);
        weighted_signal += half_width * (*inner_y * inner_weight + *outer_y * outer_weight);
        return true;
      };

      // The iterator bounds include measured acquisition endpoints. The separate
      // coordinate checks keep the Gaussian cutoff strict.
      auto sample = x;
      auto intensity = y;
      while (sample != first && *(sample - 1) > start_pos)
      {
        if (!add_interval(sample, intensity, sample - 1, intensity - 1))
        {
          break;
        }
        --sample;
        --intensity;
      }

      sample = x;
      intensity = y;
      while (sample != last - 1 && *(sample + 1) < end_pos)
      {
        if (!add_interval(sample, intensity, sample + 1, intensity + 1))
        {
          break;
        }
        ++sample;
        ++intensity;
      }

      return weighted_signal > 0.0 ? weighted_signal / normalization : 0.0;
    }

  };

} // namespace OpenMS
