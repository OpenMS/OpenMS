// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Patrick Boschmann $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/CONCEPT/Types.h>
#include <OpenMS/FORMAT/OPTIONS/PeakFileOptions.h>
#include <OpenMS/IMAGING/IMSImagingReader.h>

#include <memory>
#include <string>
#include <vector>

namespace OpenMS
{
  /**
    @brief The imzML reader: reads the spectra of an imzML file from its @c .ibd, one spectrum per read.

    Construction parses the XML once and keeps the per-spectrum @c .ibd index, the metadata of
    every spectrum (without peaks) and the experimental settings with the file-level @c imzml:
    meta values; no peaks are held. Together with the geometry that OnDiscMSImagingExperiment builds
    from it, this takes about 1.2 to 2.1 kB of memory per spectrum, measured on five public imzML
    files of 972 to 168,750 spectra (the largest: 357 MB, 23 s to open, which parses the 720 MB XML).
    Pass the reader to OnDiscMSImagingExperiment, or open a file with
    FileHandler::openImagingExperiment().

    Options are fixed at construction and applied as ImzMLFile::load() applies them:
    - A spectrum that the MS-level, retention-time or precursor filter rejects keeps its index
      (stable-index rule): it is returned without peaks and data arrays, with all of its stored
      metadata and the meta value @c filtered_by_load_option, and is never read from the @c .ibd.
      Its coordinate record has @p filtered set.
    - With getSortSpectraByMZ() a decoded spectrum is sorted by m/z if it is not sorted. Without it
      (PeakFileOptions::setSortSpectraByMZ(false)) the peaks keep the file's order; ion images and
      window sums need every spectrum sorted by m/z and give wrong sums without an error otherwise
      (see MSImagingExperiment).
    - With getMetadataOnly(), or without getFillData(), every spectrum is returned with its stored
      metadata and empty arrays, and nothing is read from the @c .ibd.
    - The m/z, intensity and ion mobility ranges are not applied.

    A cursor backend opens its own handle on the @c .ibd at its first read that needs the file and
    closes it when it is destroyed, so several threads with one cursor each read at once.
    The @c .ibd must not be replaced or changed while a reader exists: its UUID is checked only at
    construction, and every backend opens the file again.
    A SpectrumContent value with the IonMobility bit and no bit other than Peaks reads the ion mobility
    arrays only; Peaks alone, or a value with no bit set, reads no auxiliary array; Full and every other
    value read every auxiliary array.
    With a content value that leaves out the ion mobility arrays, a spectrum keeps the ion mobility peak
    type of the file (MSSpectrum::getIMPeakType()): the type describes the file, not the delivered arrays.

    Compressed external arrays are not supported: a read of such a spectrum throws Exception::ParseError.
    An m/z or intensity array without @c IMS:1000101 "external data" is outside the imzML format: construction
    throws Exception::ParseError for it under every option (see ImzMLFile).
  */
  class OPENMS_DLLAPI ImzMLImagingReader final : public IMSImagingReader
  {
  public:
    /**
      @brief Parses an imzML file into a reader.

      The @c .ibd must exist under every option, also with a metadata-only option. Its UUID is
      checked against the XML; a mismatch gives a warning and the reader is constructed.
      @param[in] path     Path to the @c .imzML file.
      @param[in] options  Options of the load (see class description).
      @param[in] ibd_path Path to the @c .ibd; inferred from @p path when empty.
      @throws Exception::FileNotFound if the @c .imzML or the @c .ibd cannot be opened.
      @throws Exception::ParseError if the XML is malformed, if a pixel coordinate is above the range of Int, or if
              an m/z or intensity array lacks @c IMS:1000101 "external data".
    */
    explicit ImzMLImagingReader(const std::string& path, const PeakFileOptions& options = PeakFileOptions(), const std::string& ibd_path = "");

    ImzMLImagingReader(const ImzMLImagingReader&) = delete;
    ImzMLImagingReader& operator=(const ImzMLImagingReader&) = delete;
    ~ImzMLImagingReader() override;

    /// @brief Number of spectra in the file, filtered ones included.
    /// @return The number of spectra.
    Size getNrSpectra() const override;

    /// @brief One record per spectrum, in file order, with @p filtered set for a spectrum that the options filter.
    /// @return The coordinate records.
    std::vector<CoordinateRecord> getCoordinates() const override;

    /// @brief The pixel size of the file (IMS:1000046, IMS:1000047); -1 and "unknown" when the file states none.
    /// @return The pixel size.
    PixelSize getPixelSize() const override;

    /// @brief The experimental settings of the file, with the file-level @c imzml: meta values.
    /// @return Const reference to the settings.
    const ExperimentalSettings& getExperimentalSettings() const override;

    /**
      @brief A new cursor backend; it borrows the reader.
      @param[in] content What the caller needs (see class description).
      @return The backend. Its read() throws Exception::FileNotFound if the @c .ibd cannot be opened, and
              Exception::ParseError if an array to read is compressed or cannot be read.
    */
    std::unique_ptr<SpectrumCursor::Backend> makeCursorBackend(SpectrumContent content) const override;

  private:
    struct Impl;
    std::unique_ptr<const Impl> impl_; ///< never null
  };
} // namespace OpenMS
