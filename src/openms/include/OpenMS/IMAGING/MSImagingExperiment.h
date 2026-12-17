// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg, Patrick Boschmann $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CONCEPT/Types.h>
#include <OpenMS/IMAGING/IMSImagingExperiment.h>
#include <OpenMS/IMAGING/IonImage.h>
#include <OpenMS/IMAGING/MSImagingGeometry.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/KERNEL/MSSpectrum.h>

#include <memory>
#include <span>
#include <type_traits>
#include <vector>

namespace OpenMS
{
namespace Internal
{
  struct ImagingBindingAccess; // defined in the Python binding (bind_experiment.cpp), the only code that reaches the geometry pointer
}

/**
  @brief In-memory model for a 2D imaging mass spectrometry dataset.

  Owns an MSExperiment (spectra) and an MSImagingGeometry (pixel grid +
  pixel -> spectrum index mapping), and implements IMSImagingExperiment over them.
  Every spectrum index of the geometry is below the number of spectra: the
  constructor and the setters check it. The mutable getMSExperiment() is the
  documented way around the checks; after a change through it, validate() checks
  the experiment.

  Ion images and sumWindows() need every spectrum sorted by m/z; an unsorted spectrum gives wrong
  sums without an error. setSpectrum() and transformSpectra() store each spectrum sorted. The
  constructors from an MSExperiment, operator=(MSExperiment), setMSExperiment(), fromExperiment()
  and edits through getMSExperiment() keep the peak order they are given: sort each spectrum with
  MSSpectrum::sortByPosition() first.

  A 3D / serial-section experiment is modeled as a collection of
  MSImagingExperiment objects, one per section.

  Acquisition time: spectra are pixels, not chromatographic scans, so their RT is -1.
  A pixel's acquisition (scan start) time, if known, is the spectrum MetaValue
  @p scan_start_time in seconds. ImzMLFile and BrukerTimsImagingFile load it
  this way; ImzMLFile::store and MzMLFile::store write it as @c scan start time
  (see ImzMLSpectrumRules::scanStartTime).

  Coordinates: ImzMLFile and BrukerTimsImagingFile write each spectrum's file
  coordinates as the spectrum MetaValues @p coordinate_x, @p coordinate_y and
  @p coordinate_z. A Bruker spectrum whose frame has no MaldiFrameInfo row gets no
  coordinate keys and no pixel. The key names are defined in MSImagingKeys.h (namespace MSImagingKeys).
*/
class OPENMS_DLLAPI MSImagingExperiment final : public IMSImagingExperiment
{
public:
  /// @brief An empty experiment with an empty 0 x 0 geometry.
  MSImagingExperiment();

  MSImagingExperiment(const MSImagingExperiment&) = default;
  MSImagingExperiment& operator=(const MSImagingExperiment&) = default;

  /// @brief Move constructor; @p other is left with an empty 0 x 0 geometry.
  MSImagingExperiment(MSImagingExperiment&& other) noexcept(std::is_nothrow_move_constructible_v<MSExperiment>);

  /// @brief Move assignment; @p other is left with an empty 0 x 0 geometry.
  MSImagingExperiment& operator=(MSImagingExperiment&& other) noexcept(std::is_nothrow_move_assignable_v<MSExperiment>);

  ~MSImagingExperiment() override = default;

  /**
    @brief Constructs an MSImagingExperiment wrapping @p exp, with the geometry built from its coordinate keys.

    The geometry is built with MSImagingGeometry::fromCoordinates() from getCoordinates(); the
    pixel size from the meta values @p imzml:pixel_size_x, @p imzml:pixel_size_y and
    @p imzml:pixel_size_unit of @p exp, and unknown without them. An experiment without
    coordinate keys has an empty 0 x 0 geometry. The peaks keep their order; extraction needs them
    sorted by m/z (see the class description), for example with @p exp.sortSpectra(true), which may
    reorder the spectra by retention time before the geometry is built from their keys.
    @param[in] exp MSExperiment to take ownership of (moved in).
    @throws Exception::InvalidValue if MSImagingGeometry::fromCoordinates() rejects the coordinates, or a
            coordinate key of a spectrum is outside the range of Int.
    @throws Exception::ConversionError if a coordinate key of a spectrum is not an integer.
  */
  explicit MSImagingExperiment(MSExperiment exp);

  /**
    @brief Constructs an MSImagingExperiment from spectra and a geometry together.

    A loader replaces both at once with
    @c exp = MSImagingExperiment(std::move(spectra), std::move(geometry)),
    which cannot leave a half-replaced object.

    Both arguments are consumed also when the constructor throws: objects the caller
    passed with std::move are left moved-from.

    The peaks keep their order; extraction needs them sorted by m/z (see the class description).

    @param[in] exp      MSExperiment to take ownership of (moved in).
    @param[in] geometry Geometry of @p exp (moved in).
    @throws Exception::InvalidValue if a spectrum index of @p geometry is not below the number of spectra of @p exp.
  */
  MSImagingExperiment(MSExperiment exp, MSImagingGeometry geometry);

  /**
    @brief Replaces the owned MSExperiment and rebuilds the geometry from its coordinate keys, as the constructor from an MSExperiment does.

    The peaks keep their order; extraction needs them sorted by m/z (see the class description).
    @param[in] exp MSExperiment to take ownership of (moved in).
    @return Reference to *this.
    @throws Exception::InvalidValue if MSImagingGeometry::fromCoordinates() rejects the coordinates, or a
            coordinate key of a spectrum is outside the range of Int; *this is unchanged then.
    @throws Exception::ConversionError if a coordinate key of a spectrum is not an integer; *this is unchanged then.
  */
  MSImagingExperiment& operator=(MSExperiment exp);

  /**
    @brief Mutable access to the owned MSExperiment: the documented way around the checks.

    Reordering spectra through it pairs pixels with other spectra, so pixel access and ion images
    are wrong until the original order is restored or the geometry is replaced to match. Removing or inserting spectra before others
    shifts the pairing as a reorder does, and removing spectra can leave a geometry index at or above the number of
    spectra (appending spectra does neither). validate() checks both; it detects a reorder only for spectra
    that carry a coordinate record. Any change invalidates open cursors. Spectra edited through it
    must stay sorted by m/z (see the class description); validate() does not check this.
    @return Reference to the owned experiment.
  */
  MSExperiment& getMSExperiment();

  /// @brief Read access to the owned MSExperiment.
  /// @return Const reference to the owned experiment.
  const MSExperiment& getMSExperiment() const;

  /**
    @brief Replaces the owned MSExperiment and keeps the geometry.

    The peaks keep their order; extraction needs them sorted by m/z (see the class description).
    @param[in] exp New experiment (moved in).
    @throws Exception::InvalidValue if a spectrum index of the geometry is not below the number of spectra of @p exp; *this is unchanged then.
  */
  void setMSExperiment(MSExperiment exp);

  /// @brief The geometry; valid until setGeometry() or an assignment replaces it.
  /// @return Const reference to the owned geometry.
  const MSImagingGeometry& getGeometry() const override;

  /**
    @brief Replaces the owned geometry.
    @param[in] geom New geometry (moved in).
    @throws Exception::InvalidValue if a spectrum index of @p geom is not below the number of spectra; *this is unchanged then.
  */
  void setGeometry(MSImagingGeometry geom);

  /// @brief Number of spectra in the underlying experiment.
  /// @return Spectrum count.
  Size getNrSpectra() const override;

  /**
    @brief One record per spectrum that has the coordinate keys @p coordinate_x and @p coordinate_y, in ascending spectrum index.

    A missing @p coordinate_z counts as 1; @p filtered is set for a spectrum that carries the meta
    value @p filtered_by_load_option. The keys are read as 64-bit integers.
    @return The coordinate records.
    @throws Exception::InvalidValue if a coordinate key is outside the range of Int; the message names the spectrum and the key.
    @throws Exception::ConversionError if a coordinate key of a spectrum is not an integer.
  */
  std::vector<CoordinateRecord> getCoordinates() const override;

  /// @brief The settings of the wrapped MSExperiment.
  /// @return Const reference to the settings.
  const ExperimentalSettings& getExperimentalSettings() const override;

  /**
    @brief Changes spectra in place: calls @p fn(SpectrumIndex, MSSpectrum&) once per listed index, in list order.

    After each call the spectrum is sorted by m/z with MSSpectrum::sortByPosition(), which keeps its
    data arrays aligned with the peaks. Every listed index is checked before the first call, so nothing
    is changed when one is out of range. If @p fn or the sort throws for a spectrum, the spectra listed
    before it stay changed and sorted, that spectrum keeps what @p fn did to it (unsorted if the sort
    threw), and the spectra listed after it are unchanged. The number and order of spectra cannot change.
    Invalidates open cursors.
    @param[in] indices The spectra to change.
    @param[in] fn      Called as fn(SpectrumIndex, MSSpectrum&).
    @throws Exception::IndexOverflow if a listed index is not below getNrSpectra().
    @throws Exception::Precondition if @p fn leaves a spectrum unsorted with a non-empty data array of another length than its peaks.
  */
  template <typename Fn>
  void transformSpectra(std::span<const SpectrumIndex> indices, Fn&& fn)
  {
    const Size n = experiment_.getNrSpectra();
    for (const SpectrumIndex k : indices)
    {
      if (k.value() >= n)
      {
        throw Exception::IndexOverflow(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, static_cast<SignedSize>(k.value()), n);
      }
    }
    for (const SpectrumIndex k : indices)
    {
      fn(k, experiment_[k.value()]);
      experiment_[k.value()].sortByPosition();
    }
  }

  /**
    @brief Replaces the spectrum acquired at a raster cell, and writes the cell's file coordinates onto it.

    If the new spectrum has peaks, the MetaValue @p filtered_by_load_option is removed from it, as
    setSpectrum(SpectrumIndex, MSSpectrum) does.
    The spectrum is stored sorted by m/z (MSSpectrum::sortByPosition(), data arrays kept aligned).
    @param[in] pixel    Raster cell.
    @param[in] spectrum The new spectrum (moved in).
    @throws Exception::IndexOverflow if @p pixel is outside the raster.
    @throws Exception::InvalidValue if the cell has no pixel, or if its geometry index is not below getNrSpectra().
    @throws Exception::Precondition if @p spectrum is unsorted and has a non-empty data array of another length than its peaks;
            *this is unchanged then.
  */
  void setSpectrum(PixelCoord pixel, MSSpectrum spectrum);

  /**
    @brief Replaces spectrum @p k, and writes its pixel's file coordinates onto it if it has a pixel.

    If @p k has no pixel and the replaced spectrum has @p coordinate_x and @p coordinate_y, these and its
    @p coordinate_z (1 if it has none) are written onto the new spectrum, so that it keeps the position;
    otherwise the new spectrum keeps the keys it brings. The geometry is not changed: the spectrum still has no pixel.
    If the new spectrum has peaks, the MetaValue @p filtered_by_load_option is removed from it, so that
    ImzMLFile::store writes it; a new spectrum without peaks keeps the MetaValue if it brings it. Peaks added
    in place (transformSpectra(), getMSExperiment()) keep the MetaValue, and ImzMLFile::store leaves such a
    spectrum out: a setter is the way to fill a spectrum that a load option emptied.
    The spectrum is stored sorted by m/z (MSSpectrum::sortByPosition(), data arrays kept aligned).
    @param[in] k        Spectrum index.
    @param[in] spectrum The new spectrum (moved in).
    @throws Exception::IndexOverflow if @p k is not below getNrSpectra().
    @throws Exception::Precondition if @p spectrum is unsorted and has a non-empty data array of another length than its peaks;
            *this is unchanged then.
  */
  void setSpectrum(SpectrumIndex k, MSSpectrum spectrum);

  /**
    @brief Copies the experimental settings and every spectrum of an experiment into memory; the spectrum indices and the geometry are kept.

    The peaks keep the order the source delivers; extraction needs them sorted by m/z (see the class description).
    @param[in] experiment The source.
    @return The copy.
    @throws Exception::InvalidValue if a geometry index is not below the number of spectra.
  */
  static MSImagingExperiment fromExperiment(const IMSImagingExperiment& experiment);

  /**
    @brief Copies the experimental settings and the spectra of a region of an experiment into memory.

    Spectrum @p i of the copy is the source spectrum at entry @p i of
    @p experiment.getSpectrumIndices(@p region). The geometry keeps the source's raster and pixel
    size and the pixels inside the region, so a region stamped on the source applies to the copy.
    The peaks keep the order the source delivers, as in fromExperiment(const IMSImagingExperiment&).
    @param[in] experiment The source.
    @param[in] region     The region.
    @return The copy.
    @throws Exception::InvalidValue if the region's raster stamp differs from the source's raster, or if
            a geometry index is not below the number of spectra.
  */
  static MSImagingExperiment fromExperiment(const IMSImagingExperiment& experiment, const MSImagingRegion& region);

  /**
    @brief Extracts an ion image by summing peak intensities inside
           [mz - dm, mz + dm], with dm = (tolerance_ppm / 1e6) * mz.

    Calls the free function extractIonImage() with PeakWindow::fromPpm(). The spectra must be
    sorted by m/z; an unsorted spectrum gives a wrong sum without an error. Cells without a pixel
    are 0.0 and not set in the mask; pixels with a spectrum but no peaks in the window are set in
    the mask with intensity 0.

    @param[in] mz             m/z center of the extraction window (>= 0).
    @param[in] tolerance_ppm  Half-window width in ppm (>= 0).
    @return Image of the same dimensions as the geometry.
    @throws Exception::InvalidValue if @p mz or @p tolerance_ppm is
            negative or non-finite, or if any pixel references a missing
            spectrum_index.
  */
  IonImage extractIonImage(double mz, double tolerance_ppm) const;

  /**
    @brief Calls the free function validate(const IMSImagingExperiment&).
    @throws Exception::InvalidValue on a geometry index out of range, a coordinate mismatch, or a coordinate key outside the range of Int.
    @throws Exception::ConversionError if a coordinate key of a spectrum is not an integer.
  */
  void validate() const;

protected:
  MSSpectrum getSpectrum_(SpectrumIndex k) const override;
  std::unique_ptr<SpectrumCursor::Backend> makeCursorBackend_(SpectrumContent content) const override;
  void sumWindows_(std::span<const SpectrumIndex> spectra, std::span<const Size> rows, std::span<const PeakWindow> windows,
                   std::span<double> out) const override;

private:
  friend struct Internal::ImagingBindingAccess;

  /// @brief A share of the geometry, for the Python binding.
  std::shared_ptr<const MSImagingGeometry> getGeometryPtr_() const;

  MSExperiment experiment_;
  std::shared_ptr<const MSImagingGeometry> geometry_; ///< never null
};

} // namespace OpenMS
