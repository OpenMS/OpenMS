// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Patrick Boschmann $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/CONCEPT/Types.h>
#include <OpenMS/IMAGING/MSImagingTypes.h>
#include <OpenMS/IMAGING/SpectrumCursor.h>
#include <OpenMS/KERNEL/MSSpectrum.h>
#include <OpenMS/METADATA/ExperimentalSettings.h>

#include <memory>
#include <span>
#include <vector>

namespace OpenMS
{
  /**
    @brief What a file format provides to the on-disc imaging experiment; not an experiment.

    A reader is a data provider for one file: it reports the number of spectra, the coordinate
    records, the pixel size and the settings, and hands out cursor backends. It builds no
    geometry and knows nothing about regions or access by position. A new format implements the
    five pure virtual members; the protected getSpectrum_() and sumWindows_() have default bodies.

    A reader is immutable: an implementation has no public non-const member, and the options of
    its format are fixed at construction. Several threads may call a reader at once, each with
    its own cursor backend. Users pass a reader to OnDiscMSImagingExperiment and work with that.
  */
  class OPENMS_DLLAPI IMSImagingReader
  {
  public:
    virtual ~IMSImagingReader() = default;

    /// @brief Number of spectra.
    /// @return The number of spectra.
    virtual Size getNrSpectra() const = 0;

    /**
      @brief One record per spectrum that has a file coordinate, in strictly ascending spectrum index; decodes nothing.

      The list can be shorter than getNrSpectra(). A spectrum that a load option emptied has its
      record with @p filtered set.
      @return The coordinate records.
    */
    virtual std::vector<CoordinateRecord> getCoordinates() const = 0;

    /// @brief The pixel size per axis with its unit; -1 and "unknown" when the file states none.
    /// @return The pixel size.
    virtual PixelSize getPixelSize() const = 0;

    /// @brief The experimental settings of the file; valid while the reader lives.
    /// @return Const reference to the settings.
    virtual const ExperimentalSettings& getExperimentalSettings() const = 0;

    /**
      @brief A new cursor backend that delivers at least @p content.

      The backend borrows the reader: it must not outlive it. Its read() takes an index that the
      caller has checked against getNrSpectra().
      @param[in] content What the caller needs; the backend may skip decoding the rest.
      @return The backend.
    */
    virtual std::unique_ptr<SpectrumCursor::Backend> makeCursorBackend(SpectrumContent content) const = 0;

    /**
      @brief An owned copy of spectrum @p k, with every array.

      Checks @p k, then calls getSpectrum_().
      @param[in] k Spectrum index.
      @return The spectrum.
      @throws Exception::IndexOverflow if @p k is not below getNrSpectra().
      @throws Exception::NullPointer if the default getSpectrum_() gets no backend from makeCursorBackend().
    */
    MSSpectrum getSpectrum(SpectrumIndex k) const;

    /**
      @brief For each listed spectrum and each window, assigns the summed intensity inside the closed window to one output cell.

      The same contract as IMSImagingExperiment::sumWindows(). A data-access primitive that
      OnDiscMSImagingExperiment calls. Checks its arguments, returns at once for an empty window
      list, then calls sumWindows_().

      @param[in]  spectra The spectra to read.
      @param[in]  rows    The output row of each spectrum.
      @param[in]  windows The windows.
      @param[out] out     The output, one block of n_rows = out.size() / windows.size() values per window.
      @throws Exception::InvalidParameter if @p spectra and @p rows differ in length, a spectrum index is
              not below getNrSpectra(), a window has a non-finite m/z bound or lo > hi on an axis,
              @p out.size() is not a multiple of @p windows.size(), a row is not below n_rows or is
              listed twice; or if a window bounds the mobility and a spectrum has peaks but no mobility array,
              or a mobility array whose length differs from its number of peaks.
      @throws Exception::NullPointer if the default sumWindows_() gets no backend from makeCursorBackend().
    */
    void sumWindows(std::span<const SpectrumIndex> spectra, std::span<const Size> rows, std::span<const PeakWindow> windows,
                    std::span<double> out) const;

  protected:
    IMSImagingReader() = default;
    IMSImagingReader(const IMSImagingReader&) = default;
    IMSImagingReader(IMSImagingReader&&) = default;
    IMSImagingReader& operator=(const IMSImagingReader&) = default;
    IMSImagingReader& operator=(IMSImagingReader&&) = default;

    /**
      @brief The body of getSpectrum(); @p k has been checked.

      The default reads through a temporary backend from makeCursorBackend() with SpectrumContent::Full.
      @throws Exception::NullPointer if makeCursorBackend() returns no backend (default body).
    */
    virtual MSSpectrum getSpectrum_(SpectrumIndex k) const;

    /**
      @brief The body of sumWindows(); the arguments have been checked and @p windows is not empty.

      The default calls Internal::sumWindowsDefault() with a backend from makeCursorBackend() for
      Internal::contentForWindows(). An override must return bitwise the same values and throw where
      the default throws.
      @throws Exception::NullPointer if makeCursorBackend() returns no backend (default body).
    */
    virtual void sumWindows_(std::span<const SpectrumIndex> spectra, std::span<const Size> rows, std::span<const PeakWindow> windows,
                             std::span<double> out) const;
  };
} // namespace OpenMS
