// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Aditya Sarna, Patrick Boschmann $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/CONCEPT/ProgressLogger.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/FORMAT/HANDLERS/ImzMLHandlerHelper.h>
#include <OpenMS/FORMAT/OPTIONS/PeakFileOptions.h>
#include <OpenMS/FORMAT/XMLFile.h>
#include <OpenMS/INTERFACES/IMSDataConsumer.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/OpenMSConfig.h>

#include <iosfwd>
#include <string>
#include <vector>

namespace OpenMS
{

  class MSImagingExperiment;

  /**
    @brief File adapter for imzML 1.1.0 mass spectrometry imaging data.

    imzML extends mzML with a companion binary file and IMS ontology terms.
    Data are split across two files on disk:

    - @c .imzML — XML metadata (mzML 1.1.0 schema + IMS CV terms)
    - @c .ibd   — external m/z, intensity, and optional auxiliary arrays
      (e.g. PSI-MS @c MS:1003006 ion mobility → @c FloatDataArray)

    After load, spectra that carry per-peak ion mobility expose it via
    @p MSSpectrum::containsIMData() / @p getFloatDataArrays() — the same
    contract used by mzML ion-mobility data and by viewers. Aux arrays must
    match the peak count; mismatched lengths are skipped with a warning, as are
    aux arrays without a supported binary data type.

    The @c .ibd path is derived from the @c .imzML path (same basename,
    extension replaced with @c .ibd, case-insensitive). An m/z or intensity array without
    @c IMS:1000101 "external data" (in the array or in its referenceable parameter group) is
    outside the imzML format: every load path, metadata only included, throws
    @p Exception::ParseError for it, also when its @c binary element is empty, when it
    carries @c .ibd offset and length, and when the options filter its spectrum.

    Parsing reuses @p MzMLHandler via @p Internal::ImzMLHandler, which
    decodes IMS-specific terms and reads peak data from the @c .ibd file.

    @b Loading modes
    - In-memory: @p load(filename, MSImagingExperiment&) decodes the spectra,
      derives @p MSImagingGeometry directly from the parsed per-spectrum coordinate
      index with @p MSImagingGeometry::fromCoordinates, and provides zero-based (x, y)
      random access in RAM. Every spectrum of the file is kept, so the spectrum index is
      the position in the file: a spectrum that an MS-level, retention-time or precursor
      filter of the options rejects is kept without peaks and data arrays, with its other
      metadata and the MetaValue @p filtered_by_load_option, and owns no pixel. Use
      @p MSImagingExperiment::getMSExperiment() for the flat spectra.
    - Streaming: @p load(filename, IMSDataConsumer&) forwards decoded spectra to
      the consumer without retaining them in @p ImzMLFile. Delivery is batched
      after the @c spectrumList XML section is parsed (same as @p MzMLHandler),
      not on a per-startElement basis. Spectra that the options filter are not delivered.
    - Index only: @p loadSpectraIndex() builds a byte-offset index for
      @p Internal::ImzMLSpectrumDecoder together with every spectrum's metadata (without peaks;
      data arrays empty, with their metadata), so decoded spectra carry the same metadata
      as in-memory ones.
    - Metadata only (@p PeakFileOptions::setMetadataOnly, or @p setFillData(false)): every
      spectrum is returned with its metadata and pixel coordinates but without peaks; its
      data arrays are empty and keep their metadata. The @c .ibd must exist as on every
      other path, and its UUID is checked. (For mzML, metadata-only skips the spectra
      entirely; an imaging dataset needs them for its geometry.)

    @b Retention time
    imzML spectra are pixels, not chromatographic scans. A @c scan start time
    (@c MS:1000016) is kept, in seconds, as the spectrum MetaValue
    @p scan_start_time (not set when the file has none or a negative placeholder
    such as -1), and RT is set to -1 on
    every load path (in-memory, streaming, metadata-only and index-only). @p store() writes
    @c scan start time from RT when the caller set it (>= 0), otherwise from a numeric
    @p scan_start_time, and omits it when neither exists; an RT range in the store
    options filters on that same value and, as on load, keeps spectra without a time.
    @p MzMLFile::store writes the same value as @c scan start time, so the time survives an
    export to mzML (see @p ImzMLSpectrumRules::scanStartTime).

    @b Imaging metadata on @p MSExperiment
    After @p load(), dataset fields are stored as MetaValues, e.g.
    @p imzml:imaging_mode, @p imzml:ibd_path, @p imzml:uuid, checksums,
    @p imzml:max_count_x/y/z, pixel sizes, scan geometry, polarity, and array
    data types when present in the file.
    Per-spectrum pixel coordinates use @p coordinate_x, @p coordinate_y, @p coordinate_z.

    @b IBD integrity check
    Every load path verifies that the first 16 bytes of the companion @c .ibd match
    the UUID declared via @c IMS:1000080 in the @c .imzML XML.  A mismatch (or a missing
    / unparsable UUID in the XML) is reported as a @b warning rather than a hard error,
    so that legacy and non-conformant datasets still load.  Callers that require strict
    conformance should inspect the warning log.

    @ingroup FileIO

    @see MzMLFile, MSImagingExperiment, ImzMLMeta, ImzMLSpectrumIndex
  */
  class OPENMS_DLLAPI ImzMLFile :
    public Internal::XMLFile,
    public ProgressLogger
  {
  public:

    /** @name Constructors and destructor */
    //@{
    /// Default constructor
    ImzMLFile();
    /// Destructor
    ~ImzMLFile() override = default;
    //@}

    /** @name Options */
    //@{
    /// Mutable access to the options for loading/storing
    PeakFileOptions& getOptions();
    /// Non-mutable access to the options for loading/storing
    const PeakFileOptions& getOptions() const;
    /// Set options for loading/storing
    void setOptions(const PeakFileOptions& options);
    //@}

    /** @name Load */
    //@{
    /**
      @brief Load an imzML file into an MSImagingExperiment for in-memory random access.

      Performs a full load and builds @p MSImagingGeometry with
      @p MSImagingGeometry::fromCoordinates from the parsed per-spectrum coordinates and
      the pixel size of the file. The lowest z plane present is mapped, with a warning
      when the file has several; pixel (0, 0) is the minimum x and y in that plane; the
      raster is the bounding box of the coordinates, whatever the declared
      @c max count of pixels, so a coordinate outside the declared grid or below 1 is a
      pixel as well. A second spectrum at an occupied coordinate is left out of the
      geometry with a warning. The raster is built from all spectra, whatever the options.

      Every spectrum of the file is kept, at its position in the file. A spectrum that an
      MS-level, retention-time or precursor filter of the options rejects (see
      @p ImzMLSpectrumRules::isFiltered) comes without peaks and data arrays, with its other
      metadata and the MetaValue @p filtered_by_load_option, and owns no pixel; its
      coordinate keys stay. A spectrum userParam of that name in the file is ignored. The
      m/z, intensity and ion mobility ranges of the options are not applied to the peaks,
      which are read from the @c .ibd. With a retention-time range, chromatogram peaks are
      not trimmed (the range is switched off in the handler so that every spectrum is
      parsed), while the streaming load still trims them.

      The peaks of every spectrum are sorted by m/z unless the options switch this off
      (PeakFileOptions::setSortSpectraByMZ(false)); then they keep the file's order, and an
      ion image of an unsorted spectrum has a wrong sum without an error unless it is sorted
      first (MSSpectrum::sortByPosition()).

      Use @p MSImagingExperiment::getSpectrum(PixelCoord) to fetch spectra by pixel
      without re-reading the @c .ibd file.

      @param[in] filename Path to the @c .imzML file.
      @param[out] exp       Target imaging experiment (replaced on success).

      @throws Exception::FileNotFound if the @c .imzML or @c .ibd cannot be opened.
      @throws Exception::ParseError   if the XML is malformed, if a pixel coordinate is
              above the largest 32-bit signed integer, or if an m/z or intensity array lacks
              @c IMS:1000101 "external data".
    */
    void load(const std::string& filename, MSImagingExperiment& exp);

    /**
      @brief Stream-load an imzML file into a consumer.

      Decoded spectra are passed to @p consumer.consumeSpectrum() after the
      @c spectrumList section has been parsed (batched delivery via
      @p MzMLHandler). Peak data are not retained in @p ImzMLFile itself.

      @param[in] filename Path to the @c .imzML file.
      @param[in] consumer Receiver for spectra and experimental settings.

      @throws Exception::FileNotFound if the @c .imzML or @c .ibd cannot be opened.
      @throws Exception::ParseError   if the XML is malformed, if a pixel coordinate is
              above the largest 32-bit signed integer, or if an m/z or intensity array lacks
              @c IMS:1000101 "external data".
    */
    void load(const std::string& filename, Interfaces::IMSDataConsumer& consumer);

    /**
      @brief Parse the XML into a per-spectrum @c .ibd index and the spectrum metadata,
      without loading peaks.

      Populates @p meta, @p index and @p spectra for use with @p Internal::ImzMLSpectrumDecoder.
      @p spectra receives one spectrum per index entry, in the same order, with all
      metadata the in-memory @p load() gives it (native ID, MS level, polarity, scan and
      instrument settings, MetaValues incl. @p coordinate_x/y/z and @p scan_start_time)
      but no peaks. Its data arrays are present but empty, keeping their metadata (they
      receive the .ibd values in @p Internal::ImzMLSpectrumDecoder::decode()). @p spectra also
      receives the dataset-level ExperimentalSettings and @p imzml:* MetaValues. Opens the
      companion @c .ibd and records its path in @p meta.ibd_file_path.

      @param[in] filename Path to the @c .imzML file.
      @param[out] meta     Dataset-level imaging metadata.
      @param[out] index    Per-spectrum index entries (offsets into @c .ibd).
      @param[out] spectra  Spectrum metadata without peaks (replaced).
      @param[in] ibd_path  Optional explicit path to the companion @c .ibd; inferred from
                           @p filename when empty.
      @param[in] keep_filtered If true, @p index and @p spectra hold every spectrum of the file
                           whatever the filters of the options; the metadata of a spectrum that
                           they filter has no data arrays and carries @p filtered_by_load_option.
                           If false, filtered spectra are left out.

      @throws Exception::FileNotFound if the @c .imzML or @c .ibd cannot be opened.
      @throws Exception::ParseError   if the XML is malformed, if a pixel coordinate is
              above the largest 32-bit signed integer, or if an m/z or intensity array lacks
              @c IMS:1000101 "external data".
    */
    void loadSpectraIndex(const std::string& filename,
                          ImzMLMeta& meta,
                          std::vector<ImzMLSpectrumIndex>& index,
                          MSExperiment& spectra,
                          const std::string& ibd_path = "",
                          bool keep_filtered = false);
    //@}

    /** @name Validation and storage */
    //@{
    /**
      @brief Validate an imzML file against the mzML 1.1.0 XML schema.

      @param[in] filename Path to the @c .imzML file.
      @param[out] os       Stream receiving validation messages.
      @return @c true if the file passes schema validation.
    */
    bool isValid(const std::string& filename, std::ostream& os);

    /**
      @brief Store an experiment as imzML (XML + companion .ibd).

      Writes external binary arrays (float32 or float64 via @p PeakFileOptions) with a
      16-byte UUID header in the @c .ibd file linked to IMS:1000080 in the XML. Continuous mode is selected when
      @p imzml:imaging_mode is @c continuous or all spectra share an identical
      m/z axis; otherwise processed mode is used.

      Each spectrum must carry @p coordinate_x and @p coordinate_y MetaValues. They are written
      as they are, as imzML file coordinates, which start at 1. Spectra from a Bruker load carry
      the raw @c XIndexPos and @c YIndexPos of the file, which are written unchanged. The
      declared grid (@p imzml:max_count_x/y) is raised on each axis to the largest coordinate
      written; a declared grid that is already larger is kept. No z grid is written to the
      file: a load takes @p imzml:max_count_z from the largest @p position z. Dataset imaging metadata
      (@p imzml:scan_pattern, @p imzml:polarity, grid dimensions, etc.) and per-spectrum RT/MS level are
      written when present. @p PeakFileOptions control binary precision and
      optional spectrum/peak filtering during export. A spectrum that carries
      @p filtered_by_load_option (a spectrum that a load option emptied) is not written.

      Spectra sharing a pixel coordinate are written out as-is with a warning, matching
      what @p load accepts for the same dataset.

      @param[in] filename Path to the output @c .imzML file.
      @param[in] exp      Experiment with spectra and optional imzML MetaValues.

      @throws Exception::MissingInformation if no spectrum is left to write or a spectrum lacks coordinate_x/y.
      @throws Exception::InvalidValue if pixel coordinates are invalid, e.g. a coordinate below 1
              (raw Bruker @c XIndexPos and @c YIndexPos that start at 0).
      @throws Exception::ConversionError if a coordinate_x/y/z MetaValue is not of integer type,
              e.g. the double 1.0 or a string.
      @throws Exception::InvalidParameter if continuous export is requested but spectra are incompatible.
      @throws Exception::UnableToCreateFile if output files cannot be written.
      @throws Exception::ParseError if binary array serialization fails.
    */
    void store(const std::string& filename, const MSExperiment& exp) const;

    /**
      @brief Store an MSImagingExperiment as imzML, taking pixel coordinates and pixel
             size from its MSImagingGeometry (the source of truth).

      Unlike the @p MSExperiment overload, this does not require @p coordinate_x/y MetaValues on
      the spectra that own a pixel: each spectrum that owns a pixel gets
      @p geometry.toFile(pixel) as its coordinates. Other spectra keep their coordinate keys.
      Spectra that carry @p filtered_by_load_option are not written, as in the @p MSExperiment
      overload. MSImagingExperiment::setSpectrum with a spectrum that has peaks removes that MetaValue
      (by index it also keeps the coordinate keys of a spectrum without a pixel), so that the spectrum
      is written at its position; peaks added in place (MSImagingExperiment::transformSpectra(),
      MSImagingExperiment::getMSExperiment()) keep the MetaValue, and such a spectrum is not written.
      imzML coordinates start at 1: if the smallest coordinate of an axis over all
      written spectra is below 1, every coordinate of that axis is shifted by the same amount
      so that the smallest becomes 1 (a written spectrum with coordinate_x/y and without
      coordinate_z has z = 1, as in the @p MSExperiment overload).
      So a file whose coordinates all start at 1 or above is written back unchanged, and data
      with a coordinate of 0 or below on an axis (e.g. raw Bruker @c XIndexPos and
      @c YIndexPos that start at 0, and z of a Bruker run without a @c ZIndexPos column,
      which is 0) is written shifted on that axis.
      Dataset-level imzML metadata already present on
      the wrapped experiment (scan geometry, ...) is preserved; the imaging mode and the binary
      data types are chosen as in the @p MSExperiment overload;
      pixel size is taken from the geometry. The declared grid (@p imzml:max_count_x/y) is
      first set to the width and height of the geometry and then raised on each axis to the
      largest coordinate written, as in the @p MSExperiment overload. It can therefore be larger
      than the geometry, e.g. for a geometry built from file coordinates that start above 1.

      @param[in] filename Path to the output @c .imzML file.
      @param[in] exp      Imaging experiment to store.

      @throws Exception::InvalidValue if a geometry pixel references a spectrum index outside
              the experiment, or if pixel coordinates are invalid; also, before any file is
              written, if a coordinate to be written (after the shift of an axis that starts
              below 1) is above INT_MAX, the largest coordinate imzML export supports.
      @throws Exception::ConversionError if a spectrum that owns no pixel of the geometry carries a
              coordinate_x/y/z MetaValue that is not of integer type, e.g. the double 1.0 or a string
              (the spectra that own a pixel get their coordinates from the geometry).
      @throws Exception::MissingInformation if no spectrum is left to write: every spectrum carries @p filtered_by_load_option
              or is excluded by the store options.
      @throws Exception::UnableToCreateFile if output files cannot be written.
    */
    void store(const std::string& filename, const MSImagingExperiment& exp) const;
    //@}

  private:

    void loadImpl_(const std::string& filename,
                   Interfaces::IMSDataConsumer* consumer,
                   MSExperiment& meta_exp,
                   ImzMLMeta* out_meta,
                   std::vector<ImzMLSpectrumIndex>* out_index,
                   bool index_only,
                   const std::string& ibd_path_override = "",
                   bool keep_filtered = false);

    static std::string inferIbdPath_(const std::string& imzml_path);

    PeakFileOptions options_;
  };

} // namespace OpenMS
