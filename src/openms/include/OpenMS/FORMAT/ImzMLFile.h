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
  class MSImagingGeometry;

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
    extension replaced with @c .ibd, case-insensitive).

    Parsing reuses @p MzMLHandler via @p Internal::ImzMLHandler, which
    decodes IMS-specific terms and reads peak data from the @c .ibd file.

    @b Loading modes
    - In-memory: @p load(filename, MSImagingExperiment&) decodes the spectra,
      derives @p MSImagingGeometry directly from the parsed per-spectrum coordinate
      index, and provides zero-based (x, y) random access in RAM (imzML file
      coordinates are 1-based). Use @p MSImagingExperiment::getMSExperiment()
      for the flat spectra.
    - Streaming: @p load(filename, IMSDataConsumer&) forwards decoded spectra to
      the consumer without retaining them in @p ImzMLFile. Delivery is batched
      after the @c spectrumList XML section is parsed (same as @p MzMLHandler),
      not on a per-startElement basis.
    - Index only: @p loadSpectraIndex() builds a byte-offset index for
      @p OnDiscImzMLExperiment together with every spectrum's metadata (without peaks;
      data arrays empty, with their metadata), so on-disc spectra carry the same metadata
      as in-memory ones.
    - Metadata only (@p PeakFileOptions::setMetadataOnly, or @p setFillData(false)): every
      spectrum is returned with its metadata and pixel coordinates but without peaks; its
      data arrays are empty and keep their metadata. The @c .ibd is not opened, so it need not exist (and its UUID is not
      checked). (For mzML, metadata-only skips the spectra entirely; an imaging dataset
      needs them for its geometry.)

    @b Retention time
    imzML spectra are pixels, not chromatographic scans. A @c scan start time
    (@c MS:1000016) is kept, in seconds, as the spectrum MetaValue
    @p scan_start_time (not set when the file has none or a negative placeholder
    such as -1), and RT is set to -1 on
    every load path (in-memory, streaming, metadata-only and on-disc). @p store() writes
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

    @see MzMLFile, OnDiscImzMLExperiment, MSImagingExperiment, ImzMLMeta, ImzMLSpectrumIndex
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

      Performs a full load and derives @p MSImagingGeometry directly from the
      parsed per-spectrum coordinate index — the same path used by
      @p loadSpectraIndex and @p OnDiscImzMLExperiment. Coordinates are converted
      from imzML's 1-based convention to zero-based pixel indices; only spectra
      with z = 1 are indexed (2-D datasets). Out-of-grid or &lt; 1 coordinates
      are skipped with a warning, and so are duplicate coordinates (only the first
      spectrum per pixel enters the geometry).

      Use @p MSImagingExperiment::getSpectrum(x, y) to fetch spectra by pixel
      without re-reading the @c .ibd file.

      @param[in] filename Path to the @c .imzML file.
      @param[out] exp       Target imaging experiment (replaced on success).

      @throws Exception::FileNotFound if the @c .imzML or @c .ibd cannot be opened.
      @throws Exception::ParseError   if the XML is malformed.
    */
    void load(const std::string& filename, MSImagingExperiment& exp);

    /**
      @brief Build @p MSImagingGeometry from a loaded imzML @p MSExperiment.

      Reads dataset dimensions from @p imzml:max_count_x/y MetaValues when
      present and registers each spectrum that carries @p coordinate_x/y (and
      @p coordinate_z = 1). Coordinates are converted from imzML's 1-based convention
      to zero-based geometry indices. Out-of-grid or &lt; 1 coordinates are
      warned and skipped. Duplicate coordinates are likewise warned and dropped
      from the geometry (only the first spectrum per pixel is mapped; every
      spectrum stays reachable by index), matching what the loaders accept for
      the same dataset.

      Prefer the index-based overload when a spectrum index is available (used
      by the loaders). This MetaValue-based path is for experiments already
      loaded into an @p MSExperiment (e.g. via @p FileHandler).

      @param[in] exp  Experiment previously loaded from imzML (e.g. via @p load or @p FileHandler).
      @param[out] geom Geometry to populate (cleared first).
    */
    static void buildImagingGeometry(const MSExperiment& exp, MSImagingGeometry& geom);

    /**
      @brief Build @p MSImagingGeometry directly from a parsed imzML spectrum index.

      This is the source-of-truth path used by the loaders: it derives the pixel grid
      straight from the per-spectrum coordinates captured during parsing (no reliance on
      @p coordinate_x/y MetaValues), mirroring how BrukerTimsImagingFile populates its geometry.
      Each index entry's 1-based (x, y) with z = 1 is registered as a zero-based pixel bound
      to that spectrum; dimensions and pixel size come from @p meta. Out-of-grid or < 1
      coordinates are warned and skipped.

      @param[in]  index Per-spectrum index entries (e.g. from @p loadSpectraIndex or the loader).
      @param[in]  meta  Dataset metadata (grid dimensions, pixel size).
      @param[out] geom  Geometry to populate (cleared first). Duplicate pixel coordinates are
                        warned about; only the first spectrum per pixel enters the geometry, and
                        all spectra stay reachable by linear index.
    */
    static void buildImagingGeometry(const std::vector<ImzMLSpectrumIndex>& index,
                                     const ImzMLMeta& meta,
                                     MSImagingGeometry& geom);

    /**
      @brief Stream-load an imzML file into a consumer.

      Decoded spectra are passed to @p consumer.consumeSpectrum() after the
      @c spectrumList section has been parsed (batched delivery via
      @p MzMLHandler). Peak data are not retained in @p ImzMLFile itself.

      @param[in] filename Path to the @c .imzML file.
      @param[in] consumer Receiver for spectra and experimental settings.

      @throws Exception::FileNotFound if the @c .imzML or @c .ibd cannot be opened.
      @throws Exception::ParseError   if the XML is malformed.
    */
    void load(const std::string& filename, Interfaces::IMSDataConsumer& consumer);

    /**
      @brief Parse the XML into a per-spectrum @c .ibd index and the spectrum metadata,
      without loading peaks.

      Populates @p meta, @p index and @p spectra for use with @p OnDiscImzMLExperiment.
      @p spectra receives one spectrum per index entry, in the same order, with all
      metadata the in-memory @p load() gives it (native ID, MS level, polarity, scan and
      instrument settings, MetaValues incl. @p coordinate_x/y/z and @p scan_start_time)
      but no peaks. Its data arrays are present but empty, keeping their metadata (they
      receive the .ibd values in @p OnDiscImzMLExperiment::getSpectrum()). @p spectra also
      receives the dataset-level ExperimentalSettings and @p imzml:* MetaValues. Opens the
      companion @c .ibd and records its path in @p meta.ibd_file_path.

      @param[in] filename Path to the @c .imzML file.
      @param[out] meta     Dataset-level imaging metadata.
      @param[out] index    Per-spectrum index entries (offsets into @c .ibd).
      @param[out] spectra  Spectrum metadata without peaks (replaced).
      @param[in] ibd_path  Optional explicit path to the companion @c .ibd; inferred from
                           @p filename when empty.

      @throws Exception::FileNotFound if the @c .imzML or @c .ibd cannot be opened.
      @throws Exception::ParseError   if the XML is malformed.
    */
    void loadSpectraIndex(const std::string& filename,
                          ImzMLMeta& meta,
                          std::vector<ImzMLSpectrumIndex>& index,
                          MSExperiment& spectra,
                          const std::string& ibd_path = "");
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
      optional spectrum/peak filtering during export.

      Spectra sharing a pixel coordinate are written out as-is with a warning, matching
      what @p load accepts for the same dataset.

      @param[in] filename Path to the output @c .imzML file.
      @param[in] exp      Experiment with spectra and optional imzML MetaValues.

      @throws Exception::MissingInformation if @p exp has no spectra or lacks coordinate_x/y.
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
      @brief Store an MSImagingExperiment as imzML, taking pixel coordinates and grid
             dimensions from its MSImagingGeometry (the source of truth).

      Unlike the @p MSExperiment overload, this does not require @p coordinate_x/y MetaValues on
      the spectra: the spatial information is read from @p exp.getGeometry(), so any
      MSImagingExperiment can be written — including ones built without those MetaValues
      (e.g. an experiment built by hand, whose spectra carry no coordinate keys).
      Dataset-level imzML metadata already present on
      the wrapped experiment (imaging mode, data types, scan geometry, ...) is preserved;
      grid dimensions and pixel size are taken from the geometry.

      @param[in] filename Path to the output @c .imzML file.
      @param[in] exp      Imaging experiment to store.

      @throws Exception::InvalidValue if a geometry pixel references a spectrum index outside
              the experiment, or if pixel coordinates are invalid.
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
                   const std::string& ibd_path_override = "");

    static std::string inferIbdPath_(const std::string& imzml_path);

    PeakFileOptions options_;
  };

} // namespace OpenMS
