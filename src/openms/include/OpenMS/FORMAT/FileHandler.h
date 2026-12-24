// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Marc Sturm $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/KERNEL/StandardTypes.h>

#include <OpenMS/config.h>
#include <OpenMS/FORMAT/FileTypes.h>
#include <OpenMS/CONCEPT/ProgressLogger.h>
#include <OpenMS/FORMAT/OPTIONS/PeakFileOptions.h>
#include <OpenMS/FORMAT/OPTIONS/FeatureFileOptions.h>

// Forward declarations instead of full includes — all these types appear only
// as references/pointers in method signatures, so full definitions are not needed.
namespace OpenMS
{
  class TransformationDescription;
  class PeakFileOptions;
  class MSSpectrum;
  class MSExperiment;
  class MSImagingExperiment;
  class OnDiscMSImagingExperiment;
  class FeatureMap;
  class ConsensusMap;
  class TargetedExperiment;
  class ProteinIdentification;
  class PeptideIdentificationList;
  class IdentificationData;
  namespace Interfaces
  {
    class IMSDataConsumer;
  }

  /**
    @brief Facilitates file handling by file type recognition.

    This class provides file type recognition from the file name and
    from the file content.

    It also offer a common interface to load MSExperiment data
    and allows querying for supported file types.

    @see FileTypes

    @ingroup FileIO
  */
  class OPENMS_DLLAPI FileHandler
  {
public:
    /**
      @brief Tries to determine the file type (by name or content)

      First tries to determine the type from the file name.
      If this fails, the type is determined from the file content.

      The type of a remote location (see isRemote()) is determined from its name (see displayName()) only:
      its content is not read.

      @param[in] filename the name of the file to check

      @return A FileTypes::Type corresponding to the extension, or FileTypes::UNKNOWN if not determinable

      @exception Exception::FileNotFound is thrown if the file is not present
    */
    static FileTypes::Type getType(const std::string& filename);

    /**
      @brief Whether @p filename is a remote location (starts with "http://", "https://", "ftp://" or "s3://") and not a local file

      The readers that stream remote data (e.g. MzMLFile::load()) take such a location in place of a file name.
      The functions of File (e.g. File::exists()) do not know it.

      @param[in] filename A file name or URL
    */
    static bool isRemote(const std::string& filename);

    /**
      @brief The name to show and to store for @p filename: a URL without its user info, query and fragment

      These parts of a remote location can hold credentials (e.g. s3://key:secret\@bucket/run.mzML or the signature
      of a presigned URL) and are not part of the name of the file (e.g. s3://bucket/run.mzML?region=eu-central-1),
      so log messages, output files and names derived from the input (File::basename()) should use this name.
      A local file name is returned unchanged.

      @param[in] filename A file name or URL
    */
    static std::string displayName(const std::string& filename);

    /**
      @brief Why an OpenMS SQLite file (.oms) can no longer be read or written, and how to convert it with OpenMS 3.6

      The message of the errors that FileHandler and the TOPP tools give for such files.
    */
    static std::string unsupportedOMSMessage();

    /**
      @brief @p text with every URL in it shown as by displayName(): without user info, query and fragment

      For messages that can hold remote locations as the user gave them, e.g. an echo of the command line or of
      parameter values. A URL ends at whitespace, a quote or an angle bracket.

      @param[in] text A message that may contain URLs
    */
    static std::string displayText(const std::string& text);


    /**
      @brief Try to get the file type from the filename

      @param[in] filename the name of the file to check

      @return A FileTypes::Type corresponding to the extension, or FileTypes::UNKNOWN if not determinable

      @exception Exception::FileNotFound is thrown if the file is not present
    */
    static FileTypes::Type getTypeByFileName(const std::string& filename);


    /**
       @brief Check if @p filename has the extension @p type

       If the extension is not known (e.g. '.tmp') this is also allowed.
       However, if the extension is another one (neither @p type nor unknown), false is returned.

       @param[in] filename The filename to check
       @param[in] type The expected file type
    */
    static bool hasValidExtension(const std::string& filename, const FileTypes::Type type);


    /**
      @brief If filename contains an extension, it will be removed (including the '.'). Special extensions, known to OpenMS, e.g. '.mzML.gz' will be recognized as well.

      E.g. 'experiment.featureXML' becomes 'experiment' and 'c:\\files\\data.mzML.gz' becomes 'c:\\files\\data'
      If the extension is unknown, the everything in the basename of the file after the last '.' is removed. E.g. 'future.newEnding' becomes 'future'
      If the filename does not contain '.', but the path (if any) does, nothing is removed, e.g. '/my.dotted.dir/filename' is returned unchanged.

      @param[in] filename the name to strip

      @return the stripped filename

    */
    static std::string stripExtension(const std::string& filename);


    /**
      @brief Tries to find and remove a known file extension, and append the new one.

      Internally calls 'stripExtension()' and adds the new suffix to the result.
      E.g. 'experiment.featureXML'+ FileTypes::TRANSFORMATIONXML  becomes 'experiment.trafoXML' and 'c:\\files\\data.mzML.gz' + FileTypes::FEATUREXML becomes 'c:\\files\\data.featureXML'
      If the existing extension is unknown, the everything after the last '.' is removed, e.g. 'exp.tmp' + FileTypes::IDXML becomes 'exp.idXML'

      @param[in] filename the original @p filename
      @param[in] new_type the @p FileTypes::Types to use to set the new extension

      @return the updated string

    */
    static std::string swapExtension(const std::string& filename, const FileTypes::Type new_type);

    
    /**
      @brief Useful function for TOPP tools which have an 'out_type' parameter and want to know what
             output format to write.
             This function makes sure that the type derived from @p output_filename and @p requested_type are consistent, i.e.
             are either identical or one of them is UNKNOWN. Upon conflict, an error message is printed and the UNKNOWN type is returned.

      @param[in] output_filename A full filename (with none, absolute or relative paths) whose type is
                             determined using FileHandler::getTypeByFileName() internally
      @param[in] requested_type A type as string, usually obtained from '-out_type', e.g. "FASTA" (case insensitive).
                            The string can be empty (yields UNKNOWN for this type)
      @return A consistent file type or UNKNOWN upon conflict
    */
    static FileTypes::Type getConsistentOutputfileType(const std::string& output_filename, const std::string& requested_type);


    /**
      @brief Determines the file type of a file by parsing the first few lines

      @param[in] filename The file to check

      @exception Exception::FileNotFound is thrown if the file is not present
    */
    static FileTypes::Type getTypeByContent(const std::string& filename);

    /// @brief Returns if the file type is supported in this build of the library
    static bool isSupported(FileTypes::Type type);

    /// @brief Mutable access to the options for loading/storing
    PeakFileOptions& getOptions();

    /// @brief Non-mutable access to the options for loading/storing
    const PeakFileOptions& getOptions() const;

    /// @brief Mutable access to the feature file options for loading/storing
    FeatureFileOptions& getFeatOptions();

    /// @brief Non-mutable access to the feature file options for loading/storing
    const FeatureFileOptions& getFeatOptions() const;

    /// @brief set options for loading/storing
    void setOptions(const PeakFileOptions&);

    /// @brief set feature file options for loading/storing
    void setFeatOptions(const FeatureFileOptions&);

    /**
      @brief Loads a file into an MSExperiment

      @param[out] filename The file name of the file to load.
      @param[in] exp The experiment to load the data into.
      @param[in] allowed_types A vector of supported filetypes. If the vector is empty, load from any type that we have a handler for. Otherwise @p getType() is called internally to check the type
      @param[in] log Progress logging mode
      @param[in] rewrite_source_file Set's the SourceFile name and path to the current file. Note that this looses the link to the primary MS run the file originated from.
      @param[out] compute_hash If source files are rewritten, this flag triggers a recomputation of hash values. A SHA1 string gets stored in the checksum member of SourceFile.

      @note Thermo .raw files (OpenMS built with WITH_THERMO_RAW) are read with Thermo's peak picking, like FileConverter does by default, so profile scans are returned centroided. Use ThermoRawFile directly to keep the scans as they were acquired.
      As for mzML, SRM scans (triple quadrupoles) are converted to chromatograms.
      The MS level, RT range, precursor m/z range, metadata-only, fill-data and skip-chromatograms options are passed to the reader, so skipped scans are not decoded
      (fill-data off loads spectra without peaks, like metadata-only). The SourceFile carries no SHA-1 checksum unless @p rewrite_source_file and @p compute_hash are set.
      Bruker .d directories and .d.zip archives (OpenMS built with WITH_OPENTIMS): the MS levels and the RT and ion mobility ranges are passed to the reader,
      which selects the spectra by their RT (a DDA MS2 spectrum is built from all of its frames) and skips the DDA precursors isolated outside the ion
      mobility range, so the frames they exclude are not decoded; all options are then applied to the loaded spectra.
      SCIEX .wiff files (TripleTOF SWATH; OpenMS built with WITH_SCIEX_WIFF; the .wiff.scan must lie next to the .wiff) are read
      by SciexWiffFile, always centroided by OpenMS (see SciexWiffFile); metadata-only (or fill-data off) is passed to the
      reader (SciexWiffFile::setMetadataOnly()), so no peaks are decoded, and all PeakFileOptions are applied to the loaded spectra.
      The ion mobility range (PeakFileOptions::setIMRange()) is applied to the data of every format here; the format readers themselves ignore it.

      @exception Exception::FileNotFound is thrown if the file could not be opened
      @exception Exception::ParseError is thrown if an error occurs during parsing
    */
    void loadExperiment(const std::string& filename, PeakMap& exp, const std::vector<FileTypes::Type> allowed_types = std::vector<FileTypes::Type>(),
                        ProgressLogger::LogType log = ProgressLogger::NONE, const bool rewrite_source_file = false,
                        const bool compute_hash = false);

    /**
      @brief Streams a file into a consumer, spectrum by spectrum, without holding the whole experiment in memory

      The consumer receives IMSDataConsumer::setExpectedSize() and IMSDataConsumer::setExperimentalSettings()
      first, then the spectra and chromatograms. Supported are mzML (MzMLFile::transform), mzXML
      (MzXMLFile::transform), Thermo .raw (ThermoRawFile::transform, OpenMS built with WITH_THERMO_RAW) and
      Bruker timsTOF .d directories and .d.zip archives (BrukerTimsFile::transform, OpenMS built with WITH_OPENTIMS)
      and SCIEX .wiff files (SciexWiffFile::transform, OpenMS built with WITH_SCIEX_WIFF; metadata-only or fill-data off
      is passed to the reader, which then decodes no peaks, all options are applied to each spectrum on its way to the
      consumer, and the number of spectra passed to IMSDataConsumer::setExpectedSize() ignores the selection).
      The PeakFileOptions are applied as by loadExperiment(); .raw files are read centroided and with the
      scan-level options passed to the reader, as by loadExperiment(). For .d data the reader skips the frames
      the options exclude, as for loadExperiment(), and every spectrum is then filtered on its way to the
      consumer. Bruker MALDI imaging data is rejected, as by loadExperiment(). Unlike loadExperiment(), mzML and .raw
      spectra that hold chromatogram data (SRM) are not converted to chromatograms. For mzML and mzXML the sizes passed
      to IMSDataConsumer::setExpectedSize() come from the file and ignore the selection; for .raw they are the
      numbers of selected spectra and chromatograms. For .d data the number of spectra is an upper bound: it is
      counted before any peak is read (see BrukerTimsFile::transform()), and the spectra the options exclude
      are not subtracted. Some Bruker configurations are loaded completely before the first spectrum is passed
      on (see BrukerTimsFile::transform()); the default configuration used here is not one of them.

      @param[in] filename The file to read
      @param[in] consumer Receives the data (not owned)
      @param[in] allowed_types Supported file types; if empty, any streamable type
      @param[in] log Progress logging mode
      @param[in] rewrite_source_file Set the SourceFile name and path to @p filename (as loadExperiment())
      @param[in] compute_hash If source files are rewritten, store the SHA-1 of @p filename in the SourceFile

      @exception Exception::NullPointer is thrown if @p consumer is null
      @exception Exception::FileNotFound is thrown if the file could not be opened
      @exception Exception::ParseError is thrown if an error occurs during parsing or the type is not in @p allowed_types
      @exception Exception::InvalidFileType is thrown if the file type cannot be streamed
    */
    void transformExperiment(const std::string& filename, Interfaces::IMSDataConsumer* consumer,
                             const std::vector<FileTypes::Type> allowed_types = std::vector<FileTypes::Type>(),
                             ProgressLogger::LogType log = ProgressLogger::NONE, const bool rewrite_source_file = false,
                             const bool compute_hash = false);

    /**
      @brief Loads a mass spectrometry imaging file into an MSImagingExperiment

      Imaging data is always loaded into an MSImagingExperiment.
      Supported here are imzML (via ImzMLFile) and Bruker
      timsTOF MALDI imaging .d folders and .d.zip archives (via BrukerTimsImagingFile, OpenMS built with WITH_OPENTIMS).
      For imzML, ImzMLFile::load() describes the sort option of the options of this handler.

      @param[in] filename The file name of the file to load.
      @param[out] exp The imaging experiment to load the data into; replaced (not appended).
      @param[in] allowed_types A vector of supported filetypes. If the vector is empty, load from any imaging type that we have a handler for.
      @param[in] log Progress logging mode

      @exception Exception::FileNotFound is thrown if @p filename does not exist
      @exception Exception::InvalidFileType is thrown if the file is not an imaging format
      @exception Exception::ParseError is thrown if the type is not in @p allowed_types
      @exception Exception::InvalidValue is thrown for a .d folder that is not MALDI imaging
    */
    void loadImagingExperiment(const std::string& filename,
                               MSImagingExperiment& exp,
                               const std::vector<FileTypes::Type> allowed_types = std::vector<FileTypes::Type>(),
                               ProgressLogger::LogType log = ProgressLogger::NONE);

    /**
      @brief Opens a mass spectrometry imaging file on disc

      Detects the type and builds the reader of the format: an ImzMLImagingReader with the handler's
      PeakFileOptions for imzML; for a Bruker timsTOF imaging .d directory or '.d.zip' archive (in a build with
      opentims) a BrukerTimsImagingReader with the default BrukerTimsImagingFile::Config, without the handler's
      PeakFileOptions, as loadImagingExperiment() reads it. The spectra stay on disc and are read through cursors; see
      OnDiscMSImagingExperiment. To load a file into memory, use loadImagingExperiment(). A '.d.zip' archive is unpacked
      completely when it is opened; the archive of a run that is not MALDI imaging is rejected before that (see
      BrukerTimsImagingReader).
      For imzML, ImzMLImagingReader describes the sort option of the options of this handler.
      This header only declares OnDiscMSImagingExperiment: a caller includes
      @c OpenMS/IMAGING/OnDiscMSImagingExperiment.h to call this function.

      @param[in] filename The file name of the file to open.
      @return The on-disc imaging experiment.

      @exception Exception::InvalidFileType is thrown if the type is not imzML or (in a build with opentims) Bruker .d
      @exception Exception::FileNotFound is thrown if @p filename does not exist, or if the imzML file or its @c .ibd
                 cannot be opened
      @exception Exception::FileNotReadable is thrown if the Bruker data cannot be opened
      @exception Exception::InvalidValue is thrown for a .d folder that is not MALDI imaging
      @exception Exception::ParseError is thrown if an error occurs during parsing, or if an m/z or intensity array of an
                 imzML file lacks @c IMS:1000101 "external data"
    */
    OnDiscMSImagingExperiment openImagingExperiment(const std::string& filename) const;

    /**
      @brief Stores an MSExperiment to a file

      The file type to store the data in is determined by the file name. Supported formats for storing are mzML, mzXML, mzData and DTA2D. If the file format cannot be determined from the file name, the mzML format is used.

      @note For mzPeak, each SRM chromatogram point is stored as an SRM spectrum with native ID
      <tt>OpenMS_SRM_v1=trace:point:originalID</tt>. The first two fields are unsigned decimal
      indices. The remainder is the original chromatogram ID, which may contain colons or be empty.
      loadExperiment() uses these IDs to keep traces with equal precursor and product m/z separate.
      Untagged SRM spectra retain the usual grouping by precursor and product m/z. Direct
      MzPeakFile loading exposes the individual spectra.

      @param[in] filename The name of the file to store the data in.
      @param[out] exp The experiment to store.
      @param[in] allowed_types A vector of supported filetypes. If empty we try to guess based on the filename. If that fails we throw UnableToCreateFile. If there is only one allowed type, check whether it agrees with the filename, and throw UnableToCreateFile if they disagree.
      @param[in] log Progress logging mode

      @exception Exception::UnableToCreateFile is thrown if the file could not be written
    */
    void storeExperiment(const std::string& filename, const PeakMap& exp, const std::vector<FileTypes::Type> allowed_types = {}, ProgressLogger::LogType log = ProgressLogger::NONE);

        /**
      @brief Loads a single MSSpectrum from a file

      @param[in] filename The file name of the file to load.
      @param[out] spec The spectrum to load the data into.
      @param[in] allowed_types A vector of supported filetypes. If the vector is empty, load from any type that we have a handler for. Otherwise @p getType() is called internally to check the type

      @exception Exception::FileNotFound is thrown if the file could not be opened
      @exception Exception::ParseError is thrown if an error occurs during parsing
    */
    void loadSpectrum(const std::string& filename, MSSpectrum& spec, const std::vector<FileTypes::Type> allowed_types = {});

        /**
      @brief Stores a single MSSpectrum to a file

      @param[in] filename The file name of the file to store.
      @param[in] spec The spectrum to store the data from.
      @param[in] allowed_types A vector of supported filetypes. If the vector is empty, load from any type that we have a handler for. Otherwise @p getType() is called internally to check the type

      @exception Exception::UnableToCreateFile is thrown if the file could not be written
    */
    void storeSpectrum(const std::string& filename, MSSpectrum& spec, const std::vector<FileTypes::Type> allowed_types = {});

    /**
      @brief Loads a file into a FeatureMap

      @param[in] filename the file name of the file to load.
      @param[out] map The FeatureMap to load the data into.
      @param[in] allowed_types A vector of supported filetypes. If the vector is empty, load from any type that we have a handler for. Otherwise @p getType() is called internally to check the type
      @param[in] log Progress logging mode
      
      @exception Exception::FileNotFound is thrown if the file could not be opened
      @exception Exception::ParseError is thrown if an error occurs during parsing
    */
    void loadFeatures(const std::string& filename, FeatureMap& map, const std::vector<FileTypes::Type> allowed_types = {}, ProgressLogger::LogType log = ProgressLogger::NONE);

    /**
      @brief Store a FeatureMap

      @param[in] filename the file name of the file to write.
      @param[out] map The FeatureMap to store.
      @param[in] allowed_types Restricts the set of file formats this call may write.
        - Empty: infer the format from the filename extension; if that fails, throw InvalidFileType.
        - Size 1: if the filename's type is UNKNOWN (e.g. TOPPAS intermediate ".unknown" files),
          fall back to this single type. Otherwise the filename type must equal it, or InvalidFileType
          is thrown.
        - Size >1: the filename type must be one of these; UNKNOWN filenames CANNOT be disambiguated
          and will throw InvalidFileType. TOPP tools writing through TOPPAS pipelines must therefore
          pass a single concrete type here (typically derived from the input file type or an
          out_type parameter), not the full list of formats they support.
      @param[in] log Progress logging mode

      @exception Exception::UnableToCreateFile is thrown if the file could not be written
      @exception Exception::InvalidFileType is thrown if the file type cannot be determined or is not allowed
    */
    void storeFeatures(const std::string& filename, const FeatureMap& map, const std::vector<FileTypes::Type> allowed_types = {}, ProgressLogger::LogType log = ProgressLogger::NONE);

    /**
      @brief Loads a file into a ConsensusMap

      @param[in] filename the file name of the file to load.
      @param[in] map The ConsensusMap to load the data into.
      @param[in] allowed_types A vector of supported filetypes. If the vector is empty, load from any type that we have a handler for. Otherwise @p getType() is called internally to check the type
      @param[in] log Progress logging mode

      @exception Exception::FileNotFound is thrown if the file could not be opened
      @exception Exception::ParseError is thrown if an error occurs during parsing
    */
    void loadConsensusFeatures(const std::string& filename, ConsensusMap& map, const std::vector<FileTypes::Type> allowed_types = {}, ProgressLogger::LogType log = ProgressLogger::NONE);

    /**
      @brief Store a ConsensusFeatureMap

      @param[in] filename the file name of the file to write.
      @param[out] map The ConsensusMap to store.
      @param[in] allowed_types Restricts the set of file formats this call may write.
        - Empty: infer the format from the filename extension; if that fails, throw InvalidFileType.
        - Size 1: if the filename's type is UNKNOWN (e.g. TOPPAS intermediate ".unknown" files),
          fall back to this single type. Otherwise the filename type must equal it, or InvalidFileType
          is thrown.
        - Size >1: the filename type must be one of these; UNKNOWN filenames CANNOT be disambiguated
          and will throw InvalidFileType. TOPP tools writing through TOPPAS pipelines must therefore
          pass a single concrete type here (typically derived from the input file type or an
          out_type parameter), not the full list of formats they support.
      @param[in] log Progress logging mode

      @exception Exception::UnableToCreateFile is thrown if the file could not be written
      @exception Exception::InvalidFileType is thrown if the file type cannot be determined or is not allowed
    */
    void storeConsensusFeatures(const std::string& filename, const ConsensusMap& map, const std::vector<FileTypes::Type> allowed_types = {}, ProgressLogger::LogType log = ProgressLogger::NONE);

    /**
      @brief Loads an identification file into a proteinIdentifications and peptideIdentifications

      Native bundles (IDPARQUET) are exported with IdentificationDataAdapter::toLegacy(); the four-table
      .idparquet layout of OpenMS 3.6 is not supported.
      @param[in] filename the file name of the file to load.
      @param[in] additional_proteins The proteinIdentification vector to load the data into.
      @param[in] additional_peptides The peptideIdentification vector to load the data into.
      @param[in] allowed_types A vector of supported filetypes. If the vector is empty, load from any type that we have a handler for. Otherwise @p getType() is called internally to check the type
      @param[in] log Progress logging mode      

      @exception Exception::FileNotFound is thrown if the file could not be opened
      @exception Exception::ParseError is thrown if an error occurs during parsing
    */
    void loadIdentifications(const std::string& filename, std::vector<ProteinIdentification>& additional_proteins, PeptideIdentificationList& additional_peptides, const std::vector<FileTypes::Type> allowed_types = {}, ProgressLogger::LogType log = ProgressLogger::NONE);

    /**
      @brief Load owning identifications, dispatching native bundles by their manifest.

      Established identification formats are imported with IdentificationDataConverter::importIDs() (also RNA and compound idXML).
      The destination is replaced only after successful loading and conversion.
      @param[in] filename Input file or native directory.
      @param[out] data Owning identification collection.
      @param[in] allowed_types Optional allowed file types; native bundles use IDPARQUET.
      @param[in] log Progress logging mode.
    */
    void loadIdentifications(const std::string& filename, IdentificationData& data, const std::vector<FileTypes::Type> allowed_types = {}, ProgressLogger::LogType log = ProgressLogger::NONE);

    /**
      @brief Stores proteins and peptides into an Identification File

      IDPARQUET imports the identifications with IdentificationDataConverter::importIDs() (peptides with IdentificationDataAdapter::fromLegacy(),
      which keeps their values and order; also RNA and compound idXML) and writes a native bundle like the IdentificationData overload.
      @param[in] filename the file name of the file to write to.
      @param[in] additional_proteins The proteinIdentification vector to load the data from.
      @param[in] additional_peptides The peptideIdentification vector to load the data from.
      @param[in] allowed_types Restricts the set of file formats this call may write.
        - Empty: infer the format from the filename extension; if that fails, throw InvalidFileType.
        - Size 1: if the filename's type is UNKNOWN (e.g. TOPPAS intermediate ".unknown" files),
          fall back to this single type. Otherwise the filename type must equal it, or InvalidFileType
          is thrown.
        - Size >1: the filename type must be one of these; UNKNOWN filenames CANNOT be disambiguated
          and will throw InvalidFileType. TOPP tools writing through TOPPAS pipelines must therefore
          pass a single concrete type here (typically derived from the input file type or an
          out_type parameter), not the full list of formats they support.
      @param[in] log Progress logging mode

      @exception Exception::UnableToCreateFile is thrown if the file could not be written
      @exception Exception::InvalidFileType is thrown if the file type cannot be determined or is not allowed
    */
    void storeIdentifications(const std::string& filename, const std::vector<ProteinIdentification>& additional_proteins, const PeptideIdentificationList& additional_peptides, const std::vector<FileTypes::Type> allowed_types = {}, ProgressLogger::LogType log = ProgressLogger::NONE);

    /**
      @brief Write owning identifications to a native bundle or a strict legacy projection.

      IDPARQUET writes the native format directly and replaces a native bundle that already exists
      at @p filename (any other existing path is rejected). Other formats require representable
      peptide/protein values.
      @param[in] filename Output file or native directory.
      @param[in] data Owning identification collection.
      @param[in] allowed_types Optional allowed types, with the same extension fallback as the legacy overload.
      @param[in] log Progress logging mode.
    */
    void storeIdentifications(const std::string& filename, const IdentificationData& data, const std::vector<FileTypes::Type> allowed_types = {}, ProgressLogger::LogType log = ProgressLogger::NONE);

    /**
      @brief Load transitions of a spectral library

      @param[in] filename the file name of the file to read.
      @param[out] library The TargetedExperiment to load.
      @param[in] allowed_types A vector of supported filetypes. If the vector is empty, load from any type that we have a handler for. Otherwise @p getType() is called internally to check the type
      @param[in] log Progress logging mode
      
      @exception Exception::FileNotFound is thrown if the file could not be opened
      @exception Exception::ParseError is thrown if an error occurs during parsing
    */
    void loadTransitions(const std::string& filename, TargetedExperiment& library, const std::vector<FileTypes::Type> allowed_types = {}, ProgressLogger::LogType log = ProgressLogger::NONE);

    /**
      @brief Store transitions of a spectral library

      @param[out] filename the file name of the file to write.
      @param[out] library The TargetedExperiment to store.
      @param[in] allowed_types A vector of supported filetypes. If empty we try to guess based on the filename. If that fails we throw UnableToCreateFile. If there is only one allowed type, check whether it agrees with the filename, and throw UnableToCreateFile if they disagree.
      @param[in] log Progress logging mode

      @exception Exception::UnableToCreateFile is thrown if the file could not be written
    */
    void storeTransitions(const std::string& filename, const TargetedExperiment& library, const std::vector<FileTypes::Type> allowed_types = {}, ProgressLogger::LogType log = ProgressLogger::NONE);

        /**
      @brief Loads a file into Transformations

      @param[in] filename the file name of the file to load.
      @param[out] map The Transformations to load the data into.
      @param[in] fit_model Call fitModel() on the @p map before returning?
      @param[in] allowed_types A vector of supported filetypes. If the vector is empty, load from any type that we have a handler for. Otherwise @p getType() is called internally to check the type

      @exception Exception::FileNotFound is thrown if the file could not be opened
      @exception Exception::ParseError is thrown if an error occurs during parsing
    */

    void loadTransformations(const std::string& filename, TransformationDescription& map, bool fit_model=true, const std::vector<FileTypes::Type> allowed_types = {});

    /**
      @brief Store Transformations

      @param[out] filename the file name of the file to write.
      @param[in] map The Transformations to store.
      @param[in] allowed_types A vector of supported filetypes. If empty we try to guess based on the filename. If that fails we throw UnableToCreateFile. If there is only one allowed type, check whether it agrees with the filename, and throw UnableToCreateFile if they disagree.

      @exception Exception::UnableToCreateFile is thrown if the file could not be written
    */
    void storeTransformations(const std::string& filename, const TransformationDescription& map, const std::vector<FileTypes::Type> allowed_types = {});

    /**
      @brief Store QC info

      @brief Stores QC data in mzQC file with JSON format
      @param[in] input_file mzML input file name
      @param[in] filename mzQC output file name
      @param[in] exp MSExperiment to extract QC data from, prior sortSpectra() and updateRanges() required
      @param[in] feature_map FeatureMap from feature file (featureXML)
      @param[in] prot_ids protein identifications from ID file (idXML)
      @param[in] pep_ids protein identifications from ID file (idXML)
      @param[in] contact_name name of the person creating the mzQC file
      @param[in] contact_address contact address (mail/e-mail or phone) of the person creating the mzQC file
      @param[in] description description and comments about the mzQC file contents
      @param[in] label unique and informative label for the run
      @param[in] allowed_types A vector of supported filetypes. If empty we try to guess based on the filename. If that fails we throw UnableToCreateFile. If there is only one allowed type, check whether it agrees with the filename, and throw UnableToCreateFile if they disagree.

      @exception Exception::UnableToCreateFile is thrown if the file could not be written
    */
    void storeQC(const std::string& input_file,
               const std::string& filename,
               const MSExperiment& exp,
               const FeatureMap& feature_map,
               std::vector<ProteinIdentification>& prot_ids,
               PeptideIdentificationList& pep_ids,
               const std::string& contact_name = "",
               const std::string& contact_address = "",
               const std::string& description = "",
               const std::string& label = "label",
               const std::vector<FileTypes::Type> allowed_types = {});

    /**
      @brief Computes a SHA-1 hash value for the content of the given file.

      @return The SHA-1 hash of the given file.
    */
    static std::string computeFileHash(const std::string& filename);

private:
    /**
      @brief Applies the current PeakFileOptions filters to an already-loaded experiment.

      Used by the vendor-format paths. Bruker .d: loadExperiment() has the reader skip the
      MS levels, retention times and DDA precursors the options exclude, so that this data
      is not decoded; the filters here make the result exact (the reader's ranges are
      inclusive). Thermo .raw: the scan-level filters are passed to ThermoRawFile, only the
      per-peak filters are applied here. SCIEX .wiff: the reader only takes metadata-only (no
      peaks decoded), all filters are applied here. Filters MS level, RT range, precursor m/z range,
      ion mobility range, per-peak m/z and intensity ranges, and strips peak data when
      metadata-only is requested or fill-data is off. transformExperiment() applies the same
      filters to each spectrum. Calls updateRanges() at the end.
    */
    void applyPostLoadOptions_(MSExperiment& exp) const;

    PeakFileOptions options_;
    FeatureFileOptions f_options_;
  };

} //namespace
