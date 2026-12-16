// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Patrick Boschmann $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/CONCEPT/Types.h>
#include <OpenMS/IMAGING/MSImagingGeometry.h>
#include <OpenMS/IMAGING/MSImagingRegion.h>
#include <OpenMS/IMAGING/MSImagingTypes.h>
#include <OpenMS/IMAGING/SpectrumCursor.h>
#include <OpenMS/KERNEL/MSSpectrum.h>
#include <OpenMS/METADATA/ExperimentalSettings.h>

#include <memory>
#include <optional>
#include <span>
#include <vector>

namespace OpenMS
{
  /**
    @brief The interface of an imaging experiment: spectra and a geometry.

    Users program against this interface; MSImagingExperiment implements it in memory and
    OnDiscMSImagingExperiment on disc.
    The public getSpectrum() overloads, openCursor(), spectra(), getSpectrumIndices() and
    sumWindows() are written once here; an implementation overrides the protected members and
    the remaining virtuals.

    One precondition holds for the whole interface: every spectrum index in the geometry is
    below getNrSpectra(). The non-virtual members and the free functions throw
    Exception::InvalidValue if they meet a geometry index that is out of range, which means this
    precondition is broken. An index the caller passes is a different case:
    getSpectrum(SpectrumIndex) and a cursor's read() throw Exception::IndexOverflow for it, and
    sumWindows() throws Exception::InvalidParameter.
  */
  class OPENMS_DLLAPI IMSImagingExperiment
  {
  public:
    virtual ~IMSImagingExperiment() = default;

    /// @brief Number of spectra.
    /// @return The number of spectra.
    virtual Size getNrSpectra() const = 0;

    /**
      @brief One record per spectrum that has a file coordinate, in ascending spectrum index; decodes nothing.

      The list can be shorter than getNrSpectra().
      @return The coordinate records.
    */
    virtual std::vector<CoordinateRecord> getCoordinates() const = 0;

    /// @brief The geometry; valid while the experiment lives and is not modified.
    /// @return Const reference to the geometry.
    virtual const MSImagingGeometry& getGeometry() const = 0;

    /// @brief The experimental settings; valid while the experiment lives and is not modified.
    /// @return Const reference to the settings.
    virtual const ExperimentalSettings& getExperimentalSettings() const = 0;

    /**
      @brief An owned copy of spectrum @p k.
      @param[in] k Spectrum index.
      @return The spectrum.
      @throws Exception::IndexOverflow if @p k is not below getNrSpectra().
    */
    MSSpectrum getSpectrum(SpectrumIndex k) const;

    /**
      @brief A copy of the spectrum acquired at a raster cell.
      @param[in] pixel Raster cell.
      @return The spectrum, or nothing where nothing was acquired.
      @throws Exception::IndexOverflow if @p pixel is outside the raster.
      @throws Exception::InvalidValue if the geometry index of the cell is not below getNrSpectra().
    */
    std::optional<MSSpectrum> getSpectrum(PixelCoord pixel) const;

    /**
      @brief Opens a cursor; one per thread.

      An in-memory cursor must not outlive its experiment, and any write to the experiment
      invalidates it. Cannot be called on a temporary experiment.
      @param[in] content What the caller needs; a backend may skip decoding the rest.
      @return The cursor.
      @throws Exception::NullPointer if the implementation returns no backend.
    */
    [[nodiscard]] SpectrumCursor openCursor(SpectrumContent content = SpectrumContent::Full) const&;
    SpectrumCursor openCursor(SpectrumContent content = SpectrumContent::Full) const&& = delete;

    /**
      @brief The streaming pass: a single-pass range of (index, spectrum) in ascending index, owning one cursor.

      Cannot be called on a temporary experiment: with an in-memory experiment the range would read
      a destroyed object.
      @param[in] content What the caller needs; a backend may skip decoding the rest.
      @return The range.
    */
    SpectrumRange spectra(SpectrumContent content = SpectrumContent::Full) const&;
    SpectrumRange spectra(SpectrumContent content = SpectrumContent::Full) const&& = delete;

    /**
      @brief The spectrum indices of the pixels inside a region, in the geometry's pixel order (ascending spectrum index).

      A region partly outside the raster is clipped; a region without an acquired pixel gives an empty list.
      @param[in] region The region.
      @return The spectrum indices.
      @throws Exception::InvalidValue if the region carries a raster stamp that differs from the geometry's,
              or if a geometry index is not below getNrSpectra().
    */
    std::vector<SpectrumIndex> getSpectrumIndices(const MSImagingRegion& region) const;

    /**
      @brief For each listed spectrum and each window, assigns the summed intensity inside the closed window to one output cell.

      @p rows[i] is the output row of @p spectra[i]. @p out holds one block per window, of length
      n_rows = out.size() / windows.size(); the value of window @p j for row @p r is at
      out[j * n_rows + r]. Rows that are not listed are left untouched. Intensities are added in
      ascending m/z order in double precision; the spectra must be sorted by m/z, and an unsorted
      spectrum gives a wrong sum without an error. A bounded mobility range selects the peaks whose
      value in the spectrum's mobility array lies inside it; a spectrum without peaks contributes
      zero. Returns at once for an empty window list, after the checks that do not need n_rows.

      The argument checks run before any read; the checks of the mobility arrays run while the spectra
      are read. Whenever the call throws (a check, a read of the backend, or an override of
      sumWindows_()), the contents of @p out are unspecified.

      @param[in]  spectra The spectra to read.
      @param[in]  rows    The output row of each spectrum.
      @param[in]  windows The windows.
      @param[out] out     The output.
      @throws Exception::InvalidParameter if @p spectra and @p rows differ in length, a spectrum index is
              not below getNrSpectra(), a window has a non-finite m/z bound or lo > hi on an axis,
              @p out.size() is not a multiple of @p windows.size(), a row is not below n_rows or is
              listed twice; or if a window bounds the mobility and a spectrum has peaks but no mobility array,
              or a mobility array whose length differs from its number of peaks.
    */
    void sumWindows(std::span<const SpectrumIndex> spectra, std::span<const Size> rows, std::span<const PeakWindow> windows,
                    std::span<double> out) const;

  protected:
    IMSImagingExperiment() = default;
    IMSImagingExperiment(const IMSImagingExperiment&) = default;
    IMSImagingExperiment(IMSImagingExperiment&&) = default;
    IMSImagingExperiment& operator=(const IMSImagingExperiment&) = default;
    IMSImagingExperiment& operator=(IMSImagingExperiment&&) = default;

    /// @brief A copy of spectrum @p k; @p k has been checked.
    virtual MSSpectrum getSpectrum_(SpectrumIndex k) const = 0;

    /// @brief A new cursor backend that delivers at least @p content.
    virtual std::unique_ptr<SpectrumCursor::Backend> makeCursorBackend_(SpectrumContent content) const = 0;

    /**
      @brief The body of sumWindows(); the arguments have been checked and @p windows is not empty.

      The default calls Internal::sumWindowsDefault() with a backend from makeCursorBackend_() for
      Internal::contentForWindows(). An override must return bitwise the same values and throw where
      the default throws.
    */
    virtual void sumWindows_(std::span<const SpectrumIndex> spectra, std::span<const Size> rows, std::span<const PeakWindow> windows,
                             std::span<double> out) const;
  };

  /**
    @brief Checks an imaging experiment: every spectrum index of the geometry is in range, and the file
           coordinate of every pixel equals the coordinate record of its spectrum.

    Decodes nothing. A pixel whose spectrum has no coordinate record is skipped.
    @param[in] experiment The experiment.
    @throws Exception::InvalidValue on the first index out of range or coordinate mismatch.
    @throws Exception::ConversionError, Exception::InvalidValue where getCoordinates() of @p experiment
            throws them (in memory: a coordinate key that is not an integer, or one outside the range of Int).
  */
  OPENMS_DLLAPI void validate(const IMSImagingExperiment& experiment);
} // namespace OpenMS
