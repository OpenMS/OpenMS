// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Patrick Boschmann $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/CONCEPT/Types.h>
#include <OpenMS/IMAGING/IMSImagingExperiment.h>
#include <OpenMS/IMAGING/IMSImagingReader.h>
#include <OpenMS/IMAGING/MSImagingGeometry.h>

#include <memory>
#include <span>
#include <vector>

namespace OpenMS
{
namespace Internal
{
  struct ImagingBindingAccess; // defined in the Python binding (bind_experiment.cpp), the only code that reaches the geometry pointer
}

/**
  @brief An imaging experiment whose spectra are read from disc through a reader.

  Constructed from a reader (IMSImagingReader) and nothing else; FileHandler::openImagingExperiment()
  builds one from a path. The geometry is built once, at construction, with
  MSImagingGeometry::fromCoordinates() from the coordinate records and the pixel size that the
  reader reports. Spectra, settings and window sums are taken from the reader.

  Ion images and window sums need every spectrum sorted by m/z (see MSImagingExperiment). The
  experiment returns the spectra as the reader decodes them: ImzMLImagingReader sorts them unless
  its options switch this off (PeakFileOptions::setSortSpectraByMZ(false)); BrukerTimsImagingReader
  always sorts them.

  The class is immutable: copies share the reader and the geometry, and getGeometry() returns
  the same object for the lifetime of the experiment and its copies. Several threads may use one
  experiment at once, each with its own cursor. A cursor holds a share of the reader, so it stays
  valid after the experiment it came from is destroyed.

  One reader may be given to several experiments.
*/
class OPENMS_DLLAPI OnDiscMSImagingExperiment final : public IMSImagingExperiment
{
public:
  /**
    @brief Builds the experiment and its geometry from @p reader.
    @param[in] reader The reader; the experiment and its cursors keep it alive.
    @throws Exception::NullPointer if @p reader is null.
    @throws Exception::InvalidValue if a coordinate record of @p reader has a spectrum index that is not below
            its getNrSpectra(), or if MSImagingGeometry::fromCoordinates() rejects the records (not in strictly
            ascending spectrum index).
  */
  explicit OnDiscMSImagingExperiment(std::shared_ptr<const IMSImagingReader> reader);

  /// @brief Copy constructor; the copy shares the reader and the geometry.
  OnDiscMSImagingExperiment(const OnDiscMSImagingExperiment&) = default;

  /// Not assignable: the geometry of an on-disc experiment never changes.
  OnDiscMSImagingExperiment& operator=(const OnDiscMSImagingExperiment&) = delete;

  ~OnDiscMSImagingExperiment() override = default;

  /// @brief Number of spectra of the reader.
  /// @return The number of spectra.
  Size getNrSpectra() const override;

  /// @brief The coordinate records of the reader, from which the geometry was built.
  /// @return The coordinate records.
  std::vector<CoordinateRecord> getCoordinates() const override;

  /// @brief The geometry; the same object for the lifetime of the experiment and its copies.
  /// @return Const reference to the geometry.
  const MSImagingGeometry& getGeometry() const override;

  /// @brief The experimental settings of the reader; valid while the experiment lives.
  /// @return Const reference to the settings.
  const ExperimentalSettings& getExperimentalSettings() const override;

protected:
  MSSpectrum getSpectrum_(SpectrumIndex k) const override;
  std::unique_ptr<SpectrumCursor::Backend> makeCursorBackend_(SpectrumContent content) const override;
  /// Passed through to the reader's sumWindows(), so that a reader's own implementation is used.
  void sumWindows_(std::span<const SpectrumIndex> spectra, std::span<const Size> rows, std::span<const PeakWindow> windows,
                   std::span<double> out) const override;

private:
  friend struct Internal::ImagingBindingAccess;

  /// @brief A share of the geometry, for the Python binding.
  std::shared_ptr<const MSImagingGeometry> getGeometryPtr_() const;

  std::shared_ptr<const IMSImagingReader> reader_;    ///< never null
  std::shared_ptr<const MSImagingGeometry> geometry_; ///< never null
};

} // namespace OpenMS
