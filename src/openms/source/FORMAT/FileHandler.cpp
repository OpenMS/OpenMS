// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Marc Sturm $
// --------------------------------------------------------------------------

#include "Sha1Helpers.h"
#include <OpenMS/FORMAT/DATAACCESS/HTTPInputSource.h>
#include <OpenMS/FORMAT/DATAACCESS/S3InputSource.h>
#include <OpenMS/SYSTEM/File.h>
#include <OpenMS/ANALYSIS/MAPMATCHING/TransformationDescription.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/FORMAT/Bzip2Ifstream.h>
#include <OpenMS/FORMAT/ConsensusMapArrowIO.h>
#include <OpenMS/FORMAT/ConsensusXMLFile.h>
#include <OpenMS/FORMAT/DTA2DFile.h>
#include <OpenMS/FORMAT/DTAFile.h>
#include <OpenMS/FORMAT/EDTAFile.h>
#include <OpenMS/FORMAT/FeatureMapArrowIO.h>
#include <OpenMS/FORMAT/FeatureXMLFile.h>
#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/FORMAT/FileNameUtils.h>
#include <OpenMS/FORMAT/GzipIfstream.h>
#include <OpenMS/FORMAT/IdXMLFile.h>
#include <OpenMS/FORMAT/IdentificationDataFile.h>
#include <OpenMS/FORMAT/ImzMLFile.h>
#include <OpenMS/FORMAT/ImzMLImagingReader.h>
#include <OpenMS/FORMAT/KroenikFile.h>
#include <OpenMS/FORMAT/MS2File.h>
#include <OpenMS/FORMAT/MSPFile.h>
#include <OpenMS/FORMAT/MSPGenericFile.h>
#include <OpenMS/FORMAT/MascotGenericFile.h>
#include <OpenMS/FORMAT/MsInspectFile.h>
#include <OpenMS/FORMAT/MzDataFile.h>
#include <OpenMS/FORMAT/MzIdentMLFile.h>
#include <OpenMS/FORMAT/MzMLFile.h>
#include <OpenMS/FORMAT/MzPeakFile.h>
#include <OpenMS/FORMAT/MzQCFile.h>
#include <OpenMS/FORMAT/MzXMLFile.h>
#include <OpenMS/FORMAT/OMSSAXMLFile.h>
#include <OpenMS/FORMAT/ProteinIdentificationArrowIO.h>
#include <OpenMS/FORMAT/ProtXMLFile.h>
#include <OpenMS/FORMAT/SpecArrayFile.h>
#include <OpenMS/FORMAT/SqMassFile.h>
#include <OpenMS/FORMAT/TraMLFile.h>
#include <OpenMS/FORMAT/TransformationXMLFile.h>
#include <OpenMS/FORMAT/XMassFile.h>
#include <OpenMS/FORMAT/XQuestResultXMLFile.h>
#include <OpenMS/INTERFACES/IMSDataConsumer.h>
#include <OpenMS/FORMAT/ZipIfstream.h>
#include <OpenMS/IONMOBILITY/IMTypes.h>
#include <OpenMS/KERNEL/ChromatogramTools.h>
#include <OpenMS/KERNEL/ConsensusMap.h>
#include <OpenMS/IMAGING/MSImagingExperiment.h>
#include <OpenMS/IMAGING/OnDiscMSImagingExperiment.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/METADATA/ID/IdentificationData.h>
#include <OpenMS/METADATA/ID/IdentificationDataAdapter.h>
#include <OpenMS/METADATA/ID/IdentificationDataConverter.h>
#include <OpenMS/METADATA/PeptideIdentification.h>
#include <OpenMS/METADATA/PeptideIdentificationList.h>
#include <OpenMS/METADATA/ProteinIdentification.h>
#include <OpenMS/SYSTEM/PathUtils.h>

#ifdef WITH_OPENTIMS
#include <OpenMS/FORMAT/BrukerTimsFile.h>
#include <OpenMS/FORMAT/BrukerTimsImagingFile.h>
#include <OpenMS/FORMAT/BrukerTimsImagingReader.h>
#endif

#ifdef WITH_THERMO_RAW
#include <OpenMS/FORMAT/ThermoRawFile.h>
#endif

#ifdef WITH_SCIEX_WIFF
#include <OpenMS/FORMAT/SciexWiffFile.h>
#endif

#include <OpenMS/SYSTEM/SysInfo.h>

#include <algorithm>
#include <charconv>
#include <map>
#include <set>
#include <string_view>
#include <tuple>
#include <cstdint>
#include <functional>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace std;

namespace OpenMS
{

  namespace
  {
    /// The OpenMS SQLite format was removed; point users to the last release that converts it.
    [[noreturn]] void unsupportedOMS_(const std::string& filename)
    {
      throw Exception::InvalidFileType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, FileHandler::unsupportedOMSMessage());
    }

    /// The four-table .idparquet layout of OpenMS 3.6 was dropped without an importer; point users to the release that reads it.
    [[noreturn]] void unsupportedLegacyBundle_(const std::string& filename)
    {
      throw Exception::InvalidFileType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename,
        "Not a native identification bundle (no manifest.json). The four-table .idparquet layout of OpenMS 3.6 "
        "(psms, proteins, protein_groups, search_params) is no longer supported; convert such bundles to idXML "
        "with IDFileConverter of OpenMS 3.6.");
    }

    /// The identifications of a native bundle for code that works on peptide identifications. What those cannot hold is not
    /// dropped silently: it is an error that lists every loss.
    IdentificationDataAdapter::LegacyResult legacyIdentifications_(const std::string& filename, const IdentificationData& data, const std::string& advice)
    {
      IdentificationDataAdapter::LegacyResult result;
      result.losses = IdentificationDataConverter::exportIDs(data, result.proteins, result.peptides, IdentificationDataAdapter::LossPolicy::ALLOW);
      if (result.losses.empty()) return result;
      std::string message = "'" + filename + "': peptide identifications cannot hold everything the identification data has:";
      for (const auto& loss : result.losses) message += "\n- " + loss;
      throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, message + "\n" + advice);
    }

    /// Native bundle options with the threads of the caller (a tool's -threads), as the XML formats use them;
    /// one thread inside a parallel region.
    IdentificationDataFile::Options nativeOptions_()
    {
      IdentificationDataFile::Options options;
#ifdef _OPENMP
      if (! omp_in_parallel()) options.threads = static_cast<Size>(std::max(1, SysInfo::ompThreadsOfThisThread()));
#endif
      return options;
    }
  }

  namespace
  {
    // mzPeak has no writer for precursor/product chromatogram metadata yet. Keep the
    // transition identity on the SRM scans we synthesize, even after sorting by RT.
    // The final field is opaque and can itself contain colons or be empty.
    constexpr std::string_view mzPeakSRMPrefix = "OpenMS_SRM_v1=";

    bool parseMzPeakSRMId(std::string_view id, Size& trace, std::string_view& native_id)
    {
      if (!id.starts_with(mzPeakSRMPrefix)) return false;
      id.remove_prefix(mzPeakSRMPrefix.size());
      Size point{};
      for (Size* number : {&trace, &point})
      {
        const auto end = id.data() + id.size();
        const auto [ptr, error] = std::from_chars(id.data(), end, *number);
        if (error != std::errc{} || ptr == end || *ptr != ':') return false;
        id.remove_prefix(ptr - id.data() + 1);
      }
      native_id = id;
      return true;
    }

    void restoreMzPeakSRMTraces(PeakMap& exp)
    {
      // Only decode our single-point scans. Ordinary SRM spectra still use
      // ChromatogramTools, including multi-product and metadata-only spectra.
      // Keep the mass pair in the key as well, in case files with overlapping trace numbers were combined.
      std::map<std::tuple<Size, std::string, double, double>, MSChromatogram> traces;
      std::erase_if(exp.getSpectra(), [&](const MSSpectrum& scan)
      {
        if (scan.getInstrumentSettings().getScanMode() != InstrumentSettings::ScanMode::SRM ||
            scan.size() != 1 || scan.getPrecursors().size() != 1) return false;
        Size number;
        std::string_view id;
        if (!parseMzPeakSRMId(scan.getNativeID(), number, id)) return false;

        auto& trace = traces[{number, std::string(id), scan.getPrecursors().front().getMZ(), scan.front().getMZ()}];
        if (trace.empty())
        {
          trace.setNativeID(std::string(id));
          trace.setChromatogramType(ChromatogramSettings::ChromatogramType::SELECTED_REACTION_MONITORING_CHROMATOGRAM);
          trace.setPrecursor(scan.getPrecursors().front());
          trace.getProduct().setMZ(scan.front().getMZ());
          trace.setInstrumentSettings(scan.getInstrumentSettings());
          trace.setAcquisitionInfo(scan.getAcquisitionInfo());
          trace.setSourceFile(scan.getSourceFile());
        }
        trace.emplace_back(scan.getRT(), scan.front().getIntensity());
        return true;
      });
      for (auto& entry : traces) exp.addChromatogram(std::move(entry.second));
    }

    /// Keep only the peaks inside the m/z and intensity ranges of @p options.
    void filterPeaks(const PeakFileOptions& options, MSSpectrum& spectrum)
    {
      if (! options.hasMZRange() && ! options.hasIntensityRange()) { return; }
      const bool filter_mz = options.hasMZRange();
      const bool filter_int = options.hasIntensityRange();
      const auto& mz_range = options.getMZRange();
      const auto& int_range = options.getIntensityRange();
      std::vector<Size> kept;
      kept.reserve(spectrum.size());
      for (Size i = 0; i < spectrum.size(); ++i)
      {
        const Peak1D& p = spectrum[i];
        if (filter_mz && ! mz_range.encloses(DPosition<1>(p.getMZ()))) { continue; }
        if (filter_int && ! int_range.encloses(DPosition<1>(p.getIntensity()))) { continue; }
        kept.push_back(i);
      }
      // select() keeps the data arrays aligned with the peaks (erase() would not).
      if (kept.size() != spectrum.size()) { spectrum.select(kept); }
    }

    /// Whether @p spectrum passes the spectrum-level filters of @p options: MS level, RT range and,
    /// for MSn spectra with a precursor, precursor m/z range.
    bool selectSpectrum(const PeakFileOptions& options, const MSSpectrum& spectrum)
    {
      if (options.hasMSLevels() && ! options.containsMSLevel(spectrum.getMSLevel())) { return false; }
      if (options.hasRTRange() && ! options.getRTRange().encloses(DPosition<1>(spectrum.getRT()))) { return false; }
      if (options.hasPrecursorMZRange() && spectrum.getMSLevel() > 1 && ! spectrum.getPrecursors().empty())
      {
        return options.getPrecursorMZRange().encloses(DPosition<1>(spectrum.getPrecursors()[0].getMZ()));
      }
      return true;
    }

    /// Whether @p options read the spectra of the MS level of @p spectrum without peaks (SRM spectra keep theirs: they
    /// become chromatograms)
    bool skipsPeaks(const PeakFileOptions& options, const MSSpectrum& spectrum)
    {
      return options.hasSkipPeaksMSLevels() && options.containsSkipPeaksMSLevel(spectrum.getMSLevel())
             && spectrum.getInstrumentSettings().getScanMode() != InstrumentSettings::ScanMode::SRM;
    }

    /// Remove the peaks and data arrays of @p spectrum, keep its other metadata, and give the peaks' memory back
    /// (clear(false) keeps the capacity, so a loaded experiment would still hold every skipped spectrum's peaks). The
    /// sampled noise arrays, which MzMLHandler and ThermoRawScanReader store as meta values, are data arrays too: they
    /// are removed as well, as a reader that skips the peaks does not read them either.
    void dropPeaks(MSSpectrum& spectrum)
    {
      spectrum.clear(false);
      spectrum.shrink_to_fit();
      for (const char* noise : {"sampled noise m/z array", "sampled noise intensity array", "sampled noise baseline array"})
      {
        spectrum.removeMetaValue(noise);
      }
    }

    /// Apply the peak-level filters of @p options to @p spectrum: the m/z and intensity ranges, and
    /// metadata-only, fill-data off or a skipped MS level, which leave the spectrum without peaks.
    void applyPeakOptions(const PeakFileOptions& options, MSSpectrum& spectrum)
    {
      filterPeaks(options, spectrum);
      if (options.getMetadataOnly() || ! options.getFillData() || skipsPeaks(options, spectrum))
      {
        dropPeaks(spectrum);
      }
    }

    /// Apply the ion mobility range of @p options (if any) to @p spectrum: remove the peaks outside it from a spectrum with an
    /// ion mobility per peak. Returns false for a spectrum with a single ion mobility outside it.
    bool applyIMRange(const PeakFileOptions& options, MSSpectrum& spectrum)
    {
      if (! options.hasIMRange()) { return true; }
      const auto& im_range = options.getIMRange();
      if (spectrum.containsIMData())
      {
        const auto& im = spectrum.getFloatDataArrays()[spectrum.getIMData().first];
        std::vector<Size> kept;
        kept.reserve(spectrum.size());
        for (Size i = 0; i < spectrum.size() && i < im.size(); ++i)
        {
          if (im_range.encloses(DPosition<1>(im[i]))) { kept.push_back(i); }
        }
        if (kept.size() != spectrum.size()) { spectrum.select(kept); }
        return true;
      }
      if (spectrum.getDriftTime() != IMTypes::DRIFTTIME_NOT_SET) { return im_range.encloses(DPosition<1>(spectrum.getDriftTime())); }
      return true; // no ion mobility
    }

    /// Apply all PeakFileOptions to @p spectrum. Returns false if the spectrum is excluded.
    bool applyOptions(const PeakFileOptions& options, MSSpectrum& spectrum)
    {
      if (! selectSpectrum(options, spectrum) || ! applyIMRange(options, spectrum)) { return false; }
      applyPeakOptions(options, spectrum);
      return true;
    }

    /// Keep the spectra of @p exp for which @p filter (which may change them) returns true.
    void filterSpectra(MSExperiment& exp, const std::function<bool(MSSpectrum&)>& filter)
    {
      auto& spectra = exp.getSpectra();
      Size kept = 0;
      for (Size i = 0; i < spectra.size(); ++i)
      {
        if (! filter(spectra[i])) { continue; }
        if (kept != i) { spectra[kept] = std::move(spectra[i]); }
        ++kept;
      }
      spectra.erase(spectra.begin() + kept, spectra.end());
    }

    /// Point the (first) source file of @p settings to @p filename.
    void rewriteSourceFile(ExperimentalSettings& settings, const std::string& filename, FileTypes::Type type, bool compute_hash)
    {
      SourceFile src_file;
      if (settings.getSourceFiles().empty()) // copy settings like native ID format
      {
        OPENMS_LOG_WARN << "No source file annotated." << endl;
      }
      else
      {
        if (settings.getSourceFiles().size() > 1)
        {
          OPENMS_LOG_WARN << "Expecting a single source file in mzML. Found " << settings.getSourceFiles().size() << " will take only first one for rewriting." << endl;
        }
        src_file = settings.getSourceFiles()[0];
      }

      // Normalize directory paths: strip trailing slashes for basename and URI
      std::string normalized_name = filename;
      while (StringUtils::hasSuffix(normalized_name, "/") || StringUtils::hasSuffix(normalized_name, "\\"))
        normalized_name = StringUtils::prefix(normalized_name, normalized_name.size() - 1);
      src_file.setNameOfFile(File::basename(normalized_name));
      src_file.setPathToFile(File::toFileURI(File::path(normalized_name)));
      // this is more complicated since the data formats allowed by mzML are very verbose.
      // this is prone to changing CV's... our writer will fall back to a default if the name given here is invalid.
      // BRUKER_TDF covers TDF and TSF data: BrukerTimsFile sets the exact format, which is kept
      if (type != FileTypes::BRUKER_TDF || src_file.getFileType().empty())
      {
        src_file.setFileType(FileTypes::typeToMZML(type));
      }

      // (a directory, e.g. an mzPeak run as a directory, has no content to hash: computeFileHash() would give the
      // SHA-1 of no bytes)
      if (compute_hash && type != FileTypes::BRUKER_TDF && !File::isDirectory(filename))
      {
        src_file.setChecksum(FileHandler::computeFileHash(filename), SourceFile::ChecksumType::SHA1);
      }
      else if (File::isDirectory(filename) || type == FileTypes::MZPEAK)
      {
        // nor does it keep a checksum the reader took from its contents: mzPeak records the SHA-1 of its original source
        // file (e.g. the .raw), which is not that of the file renamed here
        src_file.setChecksum("", SourceFile::ChecksumType::UNKNOWN_CHECKSUM);
      }

      settings.getSourceFiles().clear();
      settings.getSourceFiles().push_back(src_file);
    }

#ifdef WITH_THERMO_RAW
    /// ThermoRawFile options for FileHandler: centroided, no checksum, scan-level PeakFileOptions pushed down.
    ThermoRawFile::Options thermoRawOptions(const PeakFileOptions& options, ThermoRawFile::Options raw_options)
    {
      // Apply Thermo's peak picking, as FileConverter and ThermoRawFileParser do by default:
      // the tools that read .raw expect centroided spectra. ThermoRawFile itself keeps the
      // acquired profile scans unless Options::centroid is set.
      raw_options.centroid = true;
      // The SHA-1 reads the whole file again; the source file checksum is set by FileHandler if requested.
      raw_options.checksum = false;
      // Push the scan-level PeakFileOptions down, so skipped scans and peaks are never decoded.
      if (options.hasMSLevels()) { raw_options.ms_levels = options.getMSLevels(); }
      if (options.hasRTRange())
      {
        raw_options.rt_min = options.getRTRange().minPosition()[0];
        raw_options.rt_max = options.getRTRange().maxPosition()[0];
      }
      if (options.hasPrecursorMZRange())
      {
        raw_options.precursor_mz_min = options.getPrecursorMZRange().minPosition()[0];
        raw_options.precursor_mz_max = options.getPrecursorMZRange().maxPosition()[0];
      }
      raw_options.metadata_only = options.getMetadataOnly() || ! options.getFillData();
      raw_options.skip_chromatograms = options.getSkipChromatograms();
      // The sampled noise is read only on request: it is not needed by most tools (FORMAT_DEFAULT does not read it).
      raw_options.noise_data = options.getSampledNoise() == PeakFileOptions::SampledNoise::LOAD;
      return raw_options;
    }
#endif

#ifdef WITH_OPENTIMS
    /// MALDI imaging .d is, like imzML, not readable as a flat MSExperiment (AUTO export mode would otherwise misread it as DDA).
    void rejectBrukerImaging(const std::string& filename)
    {
      if (BrukerTimsImagingFile::isImagingDataset(filename))
      {
        throw Exception::InvalidFileType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename,
                                         "Bruker MALDI imaging .d is a mass spectrometry imaging format; load it via "
                                         "FileHandler::loadImagingExperiment into an MSImagingExperiment");
      }
    }

    /// BrukerTimsFile configuration for FileHandler: the MS levels and the RT and ion mobility ranges of the PeakFileOptions
    /// are passed to the reader, so that the frames they exclude are not decoded. The caller applies all options to the
    /// spectra afterwards.
    BrukerTimsFile::Config brukerConfig(const PeakFileOptions& options, const std::string& filename)
    {
      // The reader emits MS levels 1 and 2 only: every frame that is not MS1 (any MsMsType but 0) gives MS2 spectra.
      // Asking for MS3 or higher alone therefore decodes nothing.
      BrukerTimsFile::Config config;
      if (options.hasMSLevels())
      {
        config.load_ms1 = options.containsMSLevel(1);
        config.load_ms2 = options.containsMSLevel(2);
      }
      // The reader selects the spectra by their RT (not the frames, which would cut the DDA MS2 spectra built from
      // frames on both sides of a range end), and skips the DDA precursors isolated outside the ion mobility range.
      // Both of its ranges are inclusive; the exact (half-open) ones are applied afterwards.
      if (options.hasRTRange())
      {
        config.rt_min_sec = options.getRTRange().minPosition()[0];
        config.rt_max_sec = options.getRTRange().maxPosition()[0];
        config.rt_selects_spectra = true;
      }
      // TSF data has no ion mobility, and the reader rejects the range for it; its spectra pass the range applied
      // afterwards, as those of other data without ion mobility do
      if (options.hasIMRange() && BrukerTimsFile::detectFormat(filename) != BrukerTimsFile::DataFormat::TSF)
      {
        config.im_min = options.getIMRange().minPosition()[0];
        config.im_max = options.getIMRange().maxPosition()[0];
      }
      return config;
    }
#endif

    /// Forwards to another consumer, rewriting the source file and filtering the spectra on the way.
    class ForwardingConsumer : public Interfaces::IMSDataConsumer
    {
    public:
      /// @p filter: applied to each spectrum (may change it); a spectrum for which it returns false is not forwarded.
      /// Empty: none. After it, the spectra of the MS levels @p options reads without peaks lose their peaks (a no-op
      /// for a reader that skipped them).
      ForwardingConsumer(Interfaces::IMSDataConsumer* next, std::function<void(ExperimentalSettings&)> settings,
                         std::function<bool(MSSpectrum&)> filter, const PeakFileOptions& options) :
        next_(next), settings_(std::move(settings)), filter_(std::move(filter)), options_(options)
      {
      }
      void setExperimentalSettings(const ExperimentalSettings& settings) override
      {
        if (! settings_) { next_->setExperimentalSettings(settings); return; }
        ExperimentalSettings copy(settings);
        settings_(copy);
        next_->setExperimentalSettings(copy);
      }
      void setExpectedSize(Size spectra, Size chromatograms) override { next_->setExpectedSize(spectra, chromatograms); }
      void consumeSpectrum(SpectrumType& spectrum) override
      {
        if (filter_ && ! filter_(spectrum)) { return; }
        if (skipsPeaks(options_, spectrum)) { dropPeaks(spectrum); }
        next_->consumeSpectrum(spectrum);
      }
      void consumeChromatogram(ChromatogramType& chromatogram) override { next_->consumeChromatogram(chromatogram); }

    private:
      Interfaces::IMSDataConsumer* next_;
      std::function<void(ExperimentalSettings&)> settings_;
      std::function<bool(MSSpectrum&)> filter_;
      const PeakFileOptions& options_;
    };
  } // namespace

  std::string allowedToString_(vector<FileTypes::Type> types)
  {
    std::string aStrings;
    for (auto i : types)
    {
      if (i != FileTypes::SIZE_OF_TYPE)
      {
        aStrings +=  ", " + FileTypes::typeToName(i);
      }
    }
    return aStrings;
  }

  bool FileHandler::isRemote(const std::string& filename)
  {
    return HTTPInputSource::isURL(filename) || S3InputSource::isS3URI(filename);
  }

  std::string FileHandler::unsupportedOMSMessage()
  {
    return "The OpenMS SQLite format (.oms) is no longer supported. Convert existing files with OpenMS 3.6: "
           "identifications with IDFileConverter (e.g. to idXML); feature and consensus maps, which no OpenMS 3.6 tool "
           "reads from .oms, with the OpenMS 3.6 library (OMSFile::load, IdentificationDataConverter::exportFeatureIDs or "
           "exportConsensusIDs, then FeatureXMLFile or ConsensusXMLFile::store; see the migration notes of the "
           "identification data documentation). Use idparquet, featureparquet or consensusparquet to store "
           "identification data natively.";
  }

  std::string FileHandler::displayName(const std::string& filename)
  {
    return HTTPInputSource::redactURL(filename);
  }

  std::string FileHandler::displayText(const std::string& text)
  {
    return HTTPInputSource::redactURLs(text);
  }

  FileTypes::Type FileHandler::getType(const std::string& filename)
  {
    // A remote location is no file to look into: its type is that of its name, without the query (which may contain
    // dots and slashes, e.g. ?endpoint_override=localhost:9000)
    if (isRemote(filename))
    {
      return getTypeByFileName(displayName(filename));
    }

    // Strip trailing directory separators (important for directory-based formats
    // like .d where shell tab-completion appends '/')
    std::string normalized = filename;
    while (StringUtils::hasSuffix(normalized, "/") || StringUtils::hasSuffix(normalized, "\\"))
    {
      normalized = StringUtils::prefix(normalized, normalized.size() - 1);
    }

    FileTypes::Type type = getTypeByFileName(normalized);

    // Directory-based formats: validate marker files before returning.
    // Must happen before getTypeByContent() which would fail on directories.
#ifdef WITH_OPENTIMS
    if (type == FileTypes::BRUKER_TDF)
    {
      // A Bruker .d directory, or a ZIP archive that holds one according to its list of entries: TDF and TSF data,
      // which BrukerTimsFile reads, and BAF data, for which it says that it cannot read it, which tells more than an
      // unknown file type. An archive whose entries cannot be listed is taken by its name; the reader reports what
      // is wrong with it.
      return BrukerTimsFile::detectFormat(normalized) != BrukerTimsFile::DataFormat::NONE ? FileTypes::BRUKER_TDF
                                                                                          : FileTypes::UNKNOWN;
    }
#else
    if (type == FileTypes::BRUKER_TDF)
    {
      return FileTypes::UNKNOWN; // .d format requires WITH_OPENTIMS
    }
#endif

    if (type == FileTypes::WIFF)
    {
      // The content of a .wiff is looked into below, so a missing file is reported as such (as getTypeByContent()
      // does for other files), not taken for an unknown type
      if (!File::exists(normalized))
      {
        throw Exception::FileNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, normalized);
      }
#ifdef WITH_SCIEX_WIFF
      // A SCIEX .wiff is a Compound File Binary (OLE2) container: anything else named .wiff is unknown. The companion
      // .wiff.scan is looked for by the reader, which reports it if it is missing.
      return SciexWiffFile::isWiff(normalized) ? FileTypes::WIFF : FileTypes::UNKNOWN;
#else
      return FileTypes::UNKNOWN; // .wiff requires WITH_SCIEX_WIFF
#endif
    }

    if (type == FileTypes::MZPEAK)
    {
      // An mzPeak run: a ZIP archive, or a directory with the index file. Anything else named .mzpeak is unknown.
      return MzPeakFile::isMzPeak(normalized) ? FileTypes::MZPEAK : FileTypes::UNKNOWN;
    }

    // Note: .raw is always recognized as FileTypes::RAW, even without WITH_THERMO_RAW.
    // The in-process reader (loadExperiment below) is #ifdef WITH_THERMO_RAW guarded,
    // but FileConverter can still convert .raw via the external ThermoRawFileParser
    // (mono) path, which is available on all platforms. Callers that try to load a
    // .raw in-process without WITH_THERMO_RAW get a clear "type is not supported"
    // ParseError from loadExperiment's default case.

    // A native identification bundle is a directory with a manifest, whatever its name.
    if (type == FileTypes::UNKNOWN && File::isDirectory(normalized))
    {
      try
      {
        if (IdentificationDataFile::isNativeFile(normalized)) return FileTypes::IDPARQUET;
      }
      catch (const Exception::BaseException&)
      {
        // a malformed manifest: not recognized, like any other unknown directory
      }
    }

    if (type == FileTypes::UNKNOWN)
    {
      type = getTypeByContent(normalized);
    }
    return type;
  }

  FileTypes::Type FileHandler::getTypeByFileName(const std::string& filename)
  {
    return FileNameUtils::getTypeByFileName(filename);
  }

  bool FileHandler::hasValidExtension(const std::string& filename, const FileTypes::Type type)
  {
    return FileNameUtils::hasValidExtension(filename, type);
  }

  std::string FileHandler::stripExtension(const std::string& filename)
  {
    return FileNameUtils::stripExtension(filename);
  }

  std::string FileHandler::swapExtension(const std::string& filename, const FileTypes::Type new_type)
  {
    return FileNameUtils::swapExtension(filename, new_type);
  }

  bool FileHandler::isSupported(FileTypes::Type type)
  {
    if (type == FileTypes::UNKNOWN || type == FileTypes::SIZE_OF_TYPE)
    {
      return false;
    }
    else
    {
      return true;
    }
  }

  FileTypes::Type FileHandler::getConsistentOutputfileType(const std::string& output_filename, const std::string& requested_type)
  {
    FileTypes::Type t_file = getTypeByFileName(output_filename);
    FileTypes::Type t_req = FileTypes::nameToType(requested_type);
    // both UNKNOWN
    if (t_file == FileTypes::Type::UNKNOWN && t_req == FileTypes::Type::UNKNOWN) 
    {
      OPENMS_LOG_ERROR << "Type of '" << output_filename << "' and requested output type '" << requested_type << "' are both unknown." << std::endl;
      return FileTypes::Type::UNKNOWN;
    }
    // or inconsistent (while both are known)
    if ((t_file != t_req) && (t_file != FileTypes::Type::UNKNOWN) + (t_req != FileTypes::Type::UNKNOWN) == 2)
    {
      OPENMS_LOG_ERROR << "Type of '" << output_filename << "' and requested output type '" << requested_type << "' are inconsistent." << std::endl;
      return FileTypes::Type::UNKNOWN;
    }

    if (t_file != FileTypes::Type::UNKNOWN)
    {
      return t_file;
    }
    else
    {
      return t_req;
    }
  }

  FileTypes::Type FileHandler::getTypeByContent(const std::string& filename)
  {
    std::string first_line;
    std::string two_five;
    std::string all_simple;

    // only the first five lines will be set for compressed files
    // so far, compression is only supported for XML files
    vector<std::string> complete_file;
    bool is_uncompressed = false;
    std::string decompressed_preview;

    // test whether the file is compressed (bzip2, gzip, or zip)
    ifstream compressed_file(to_path(filename));
    char bz[4] = {};
    compressed_file.read(bz, 4);
    char g1 = 0x1f;
    char g2 = 0;
    g2 |= 1 << 7;
    g2 |= 1 << 3;
    g2 |= 1 << 1;
    g2 |= 1 << 0;
    compressed_file.close();
    if (bz[0] == 'B' && bz[1] == 'Z') // bzip2
    {
      Bzip2Ifstream bzip2_file(filename.c_str());

      // read in 8192 bytes (keep last byte for zero to end string)
      char buffer[8192];
      size_t bytes_read = bzip2_file.read(buffer, 8192 - 1);
      buffer[bytes_read] = '\0';

      // get first five lines
      std::string buffer_str(buffer);
      decompressed_preview = buffer_str;
      vector<std::string> split;
      StringUtils::split(buffer_str, '\n', split);
      split.resize(5);

      first_line = split[0];
      two_five = split[1] + ' ' + split[2] + ' ' + split[3] + ' ' + split[4];
      all_simple = first_line + ' ' + two_five;
      complete_file = split;
    }
    else if (bz[0] == g1 && bz[1] == g2) // gzip
    {
      GzipIfstream gzip_file(filename.c_str());

      // read in 8192 bytes (keep last byte for zero to end string)
      char buffer[8192];
      size_t bytes_read = gzip_file.read(buffer, 8192 - 1);
      buffer[bytes_read] = '\0';

      // get first five lines
      std::string buffer_str(buffer);
      decompressed_preview = buffer_str;
      vector<std::string> split;
      StringUtils::split(buffer_str, '\n', split);
      split.resize(5);

      first_line = split[0];
      two_five = split[1] + ' ' + split[2] + ' ' + split[3] + ' ' + split[4];
      all_simple = first_line + ' ' + two_five;
      complete_file = split;
    }
    else if (bz[0] == 'P' && bz[1] == 'K' && bz[2] == 0x03 && bz[3] == 0x04) // ZIP local file header
    {
      ZipIfstream zip_file(filename.c_str());

      // read in 8192 bytes (keep last byte for zero to end string)
      char buffer[8192];
      size_t bytes_read = zip_file.read(buffer, 8192 - 1);
      buffer[bytes_read] = '\0';

      // get first five lines
      std::string buffer_str(buffer);
      decompressed_preview = buffer_str;
      vector<std::string> split;
      StringUtils::split(buffer_str, '\n', split);
      split.resize(5);

      first_line = split[0];
      two_five = split[1] + ' ' + split[2] + ' ' + split[3] + ' ' + split[4];
      all_simple = first_line + ' ' + two_five;
      complete_file = split;
    }
    else // uncompressed
    {
      is_uncompressed = true;
      //load first 5 lines
      TextFile file(filename, true, 5);
      TextFile::ConstIterator file_it = file.begin();

      // file could be empty
      if (file_it == file.end())
      {
        two_five = " ";
        all_simple = " ";
        first_line = " ";
      }
      else
      {
        // concat elements 2 to 5
        two_five = "";
        ++file_it;
        for (int i = 1; i < 5; ++i)
        {
          if (file_it != file.end())
          {
            two_five += *file_it;
            ++file_it;
          }
          else
          {
            two_five += "";
          }
          two_five += " ";
        }

        // remove trailing space
        two_five = StringUtils::chop(two_five, 1);
        StringUtils::substitute(two_five, '\t', ' ');
        all_simple = *(file.begin()) + ' ' + two_five;
        first_line = *(file.begin());
      }

      complete_file.insert(complete_file.end(), file.begin(), file.end());
    }
    //std::cerr << "\n Line1:\n" << first_line << "\nLine2-5:\n" << two_five << "\nall:\n" << all_simple << "\n\n";


    //mzXML (all lines)
    if (StringUtils::hasSubstring(all_simple, "<mzXML"))
    {
      return FileTypes::MZXML;
    }
    //mzData (all lines)
    if (StringUtils::hasSubstring(all_simple, "<mzData"))
    { 
      return FileTypes::MZDATA;
    }
    //imzML / mzML (all lines) — imzML uses mzML root + IMS ontology
    if (StringUtils::hasSubstring(all_simple, "<mzML"))
    {
      auto isImzMLContent = [](const std::string& text) -> bool
      {
        return StringUtils::hasSubstring(text, "Imaging MS Ontology")
               || StringUtils::hasSubstring(text, "IMS:1000050")
               || StringUtils::hasSubstring(text, "IMS:1000030")
               || StringUtils::hasSubstring(text, "IMS:1000080");
      };
      if (isImzMLContent(all_simple))
      {
        return FileTypes::IMZML;
      }
      if (!decompressed_preview.empty() && isImzMLContent(decompressed_preview))
      {
        return FileTypes::IMZML;
      }
      if (!decompressed_preview.empty())
      {
        vector<std::string> preview_lines;
        StringUtils::split(decompressed_preview, '\n', preview_lines);
        for (const std::string& line : preview_lines)
        {
          if (isImzMLContent(line))
          {
            return FileTypes::IMZML;
          }
        }
      }
      if (is_uncompressed)
      {
        // IMS metadata can appear well after the root element (cvList, scanSettings, …)
        TextFile header(filename, true, 512);
        for (TextFile::ConstIterator it = header.begin(); it != header.end(); ++it)
        {
          if (isImzMLContent(*it))
          {
            return FileTypes::IMZML;
          }
        }
      }
      return FileTypes::MZML;
    }
    //"analysisXML" aka. mzid (all lines)
    if (StringUtils::hasSubstring(all_simple, "<MzIdentML"))
    {
      return FileTypes::MZIDENTML;
    }
    //pepXML (all lines)
    if (StringUtils::hasSubstring(all_simple, "xmlns=\"http://regis-web.systemsbiology.net/pepXML\""))
    {
      return FileTypes::PEPXML;
    }
    //protXML (all lines)
    if (StringUtils::hasSubstring(all_simple, "xmlns=\"http://regis-web.systemsbiology.net/protXML\""))
    {
      return FileTypes::PROTXML;
    }
    //feature map (all lines)
    if (StringUtils::hasSubstring(all_simple, "<featureMap"))
    {
      return FileTypes::FEATUREXML;
    }
    //idXML (all lines)
    if (StringUtils::hasSubstring(all_simple, "<IdXML"))
    {
      return FileTypes::IDXML;
    }
    //consensusXML (all lines)
    if (StringUtils::hasSubstring(all_simple, "<consensusXML"))
    {
      return FileTypes::CONSENSUSXML;
    }
    //TOPPAS (all lines)
    if (StringUtils::hasSubstring(all_simple, "<PARAMETERS") && StringUtils::hasSubstring(all_simple, "<NODE name=\"info\"") && StringUtils::hasSubstring(all_simple, "<ITEM name=\"num_vertices\""))
    {
      return FileTypes::TOPPAS;
    }
    //INI (all lines) (must be AFTER TOPPAS) - as this is less restrictive
    if (StringUtils::hasSubstring(all_simple, "<PARAMETERS"))
    {
      return FileTypes::INI;
    }
    //TrafoXML (all lines)
    if (StringUtils::hasSubstring(all_simple, "<TrafoXML"))
    {
      return FileTypes::TRANSFORMATIONXML;
    }
    //GelML (all lines)
    if (StringUtils::hasSubstring(all_simple, "<GelML"))
    {
      return FileTypes::GELML;
    }
    //traML (all lines)
    if (StringUtils::hasSubstring(all_simple, "<TraML"))
    {
      return FileTypes::TRAML;
    }
    //OMSSAXML file
    if (StringUtils::hasSubstring(all_simple, "<MSResponse"))
    {
      return FileTypes::OMSSAXML;
    }
    //MASCOTXML file
    if (StringUtils::hasSubstring(all_simple, "<mascot_search_results"))
    {
      return FileTypes::MASCOTXML;
    }
    if (StringUtils::hasPrefix(all_simple, "{"))
    {
      return FileTypes::JSON;
    }
    //FASTA file
    // .. check this fairly early on, because other file formats might be less specific
    {
      Size i = 0;
      Size bigger_than = 0;
      while (i < complete_file.size())
      {
        StringUtils::trim(complete_file[i]);
        if (StringUtils::hasPrefix(complete_file[i], ">"))
        {
          ++bigger_than;
          ++i;
        }
        else if (StringUtils::hasPrefix(complete_file[i], "#"))
        {
          ++i;
        }
        else
        {
          break;
        }
      }
      if (bigger_than > 0)
      {
        return FileTypes::FASTA;
      }
    }

    // PNG file (to be really correct, the first eight bytes of the file would
    // have to be checked; see e.g. the Wikipedia article)
    if (StringUtils::substr(first_line, 1, 3) == "PNG")
    {
      return FileTypes::PNG;
    }
    //MSP (all lines)
    for (Size i = 0; i != complete_file.size(); ++i)
    {
      if (StringUtils::hasPrefix(complete_file[i], "Name: ") && StringUtils::hasSubstring(complete_file[i], "/"))
      {
        return FileTypes::MSP;
      }
      if (StringUtils::hasPrefix(complete_file[i], "Num peaks: "))
      {
        return FileTypes::MSP;
      }
    }

    //tokenize lines 2-5
    vector<std::string> parts;
    StringUtils::split(two_five, ' ', parts);

    //DTA
    if (parts.size() == 8)
    {
      bool conversion_error = false;
      try
      {
        for (Size i = 0; i < 8; ++i)
        {
          StringUtils::toFloat(parts[i]);
        }
      }
      catch ( Exception::ConversionError& )
      {
        conversion_error = true;
      }
      if (!conversion_error)
      {
        return FileTypes::DTA;
      }
    }

    //DTA2D
    if (parts.size() == 12)
    {
      bool conversion_error = false;
      try
      {
        for (Size i = 0; i < 12; ++i)
        {
          StringUtils::toFloat(parts[i]);
        }
      }
      catch ( Exception::ConversionError& )
      {
        conversion_error = true;
      }
      if (!conversion_error)
      {
        return FileTypes::DTA2D;
      }
    }

    // MGF (Mascot Generic Format)
    if (StringUtils::hasSubstring(two_five, "BEGIN IONS"))
    {
      return FileTypes::MGF;
    }
    else
    {
      for (Size i = 0; i != complete_file.size(); ++i)
      {
        if (StringUtils::trim(complete_file[i]) == "FORMAT=Mascot generic" || StringUtils::trim(complete_file[i]) == "BEGIN IONS")
        {
          return FileTypes::MGF;
        }
      }
    }

    // MS2 file format
    if (StringUtils::hasSubstring(all_simple, "CreationDate"))
    {
      if (!all_simple.empty() && all_simple[0] == 'H')
      {
        return FileTypes::MS2;
      }
    }

    // mzTab file format
    for (Size i = 0; i != complete_file.size(); ++i) {
        if (StringUtils::hasSubstring(complete_file[i], "MTD\tmzTab-version")) {
            return FileTypes::MZTAB;
        }
    }

    // msInspect file (.tsv)
    for (Size i = 0; i != complete_file.size(); ++i)
    {
      if (StringUtils::hasSubstring(complete_file[i], "scan\ttime\tmz\taccurateMZ\tmass\tintensity\tcharge\tchargeStates\tkl\tbackground\tmedian\tpeaks\tscanFirst\tscanLast\tscanCount\ttotalIntensity\tsumSquaresDist\tdescription"))
      {
        return FileTypes::TSV;
      }
    }

    // specArray file (.pepList)
    if (StringUtils::hasSubstring(first_line, "       m/z\t     rt(min)\t       snr\t      charge\t   intensity"))
    {
      return FileTypes::PEPLIST;
    }

    // hardkloer file (.hardkloer)
    /**
      NOT IMPLEMENTED YET
      if (StringUtils::hasSubstring(first_line, "File	First Scan	Last Scan	Num of Scans	Charge	Monoisotopic Mass	Base Isotope Peak	Best Intensity	Summed Intensity	First RTime	Last RTime	Best RTime	Best Correlation	Modifications"))
    {
        return FileTypes::HARDKLOER;
    }
    **/

    // kroenik file (.kroenik)
    if (StringUtils::hasSubstring(first_line, "File\tFirst Scan\tLast Scan\tNum of Scans\tCharge\tMonoisotopic Mass\tBase Isotope Peak\tBest Intensity\tSummed Intensity\tFirst RTime\tLast RTime\tBest RTime\tBest Correlation\tModifications"))
    {
      return FileTypes::KROENIK;
    }

    // Percolator tab-delimited output (PSM level, .psms)
    if (StringUtils::hasPrefix(first_line, "PSMId\tscore\tq-value\tposterior_error_prob\tpeptide\tproteinIds"))
    {
      return FileTypes::PSMS;
    }

    // bedRMod file format
    if (first_line.find("fileformat=bedRMod") != std::string::npos)
    {
      return FileTypes::BEDRMOD;
    }

    // EDTA file
    // hard to tell... so we don't even try...

    return FileTypes::UNKNOWN;
  }

  PeakFileOptions& FileHandler::getOptions()
  {
    return options_;
  }

  const PeakFileOptions& FileHandler::getOptions() const
  {
    return options_;
  }

  void FileHandler::setOptions(const PeakFileOptions& options)
  {
    options_ = options;
  }

  FeatureFileOptions& FileHandler::getFeatOptions()
  {
    return f_options_;
  }

  const FeatureFileOptions& FileHandler::getFeatOptions() const
  {
    return f_options_;
  }

  void FileHandler::setFeatOptions(const FeatureFileOptions& f_options)
  {
    f_options_ = f_options;
  }

  std::string FileHandler::computeFileHash(const std::string& filename)
  {
    return Internal::sha1FileHex(filename);
  }

  void FileHandler::loadSpectrum(const std::string& filename, MSSpectrum& spec, const std::vector<FileTypes::Type> allowed_types)
  {
    // determine file type
    FileTypes::Type type = getType(filename);
    // If we have a restricted set of file types check that we match them
    if (!allowed_types.empty())
    {    
      if (!FileTypeList(allowed_types).contains(type))
      {
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, "type: " + FileTypes::typeToName(type) + " is not allowed for loading a spectrum. Allowed types are: " + allowedToString_(allowed_types));
      }
    }
    switch (type)
    {
      case FileTypes::DTA: 
      {
        DTAFile().load(filename, spec);
      }
      break;

      case FileTypes::XMASS: 
      {
        XMassFile().load(filename, spec);
      }
      break;

      default: 
      {
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, "type: " + FileTypes::typeToName(type) +" is not supported for loading a spectrum");
      }
    }
  }

  void FileHandler::storeSpectrum(const std::string& filename, MSSpectrum& spec, const std::vector<FileTypes::Type> allowed_types)
  {
    auto type = getTypeByFileName(filename);
    if (type == FileTypes::Type::UNKNOWN && (allowed_types.size() == 1))
    { // filename is unspecific, but allowed_types is unambiguous (i.e. they do not contradict)
      type = allowed_types[0];
    }
    // If we have a restricted set of file types check that we match them
    if (!allowed_types.empty())
    {
      if (!FileTypeList(allowed_types).contains(type))
      {
        throw Exception::InvalidFileType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, "type: " + FileTypes::typeToName(type) + " is not allowed for storing an spectrum. Allowed types are: " + allowedToString_(allowed_types));
      }
    }
    switch (type)
    {
      case FileTypes::DTA: 
      {
        DTAFile().store(filename, spec);
      }
      break;

      case FileTypes::XMASS: 
      {
        XMassFile().store(filename, spec);
      }
      break;
      
      default: 
      {
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, "type is not supported for loading experiments");
      }
    }
  }

  void FileHandler::loadExperiment(const std::string& filename, PeakMap& exp, const std::vector<FileTypes::Type> allowed_types, ProgressLogger::LogType log, const bool rewrite_source_file,
                                   const bool compute_hash)
  {
    // setting the flag for hash recomputation only works if source file entries are rewritten
    OPENMS_PRECONDITION(rewrite_source_file || !compute_hash, "Can't compute hash if no SourceFile written");

    // determine file type
    FileTypes::Type type = getType(filename);
    // If we have a restricted set of file types check that we match them
    if (!allowed_types.empty())
    {
      if (!FileTypeList(allowed_types).contains(type))
      {
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, "type: " + FileTypes::typeToName(type) + " is not allowed for loading an experiment. Allowed types are: " + allowedToString_(allowed_types));
      }
    }

    // load right file
    switch (type)
    {
      case FileTypes::DTA: 
      {
        exp.reset();
        exp.resize(1);
        DTAFile().load(filename, exp[0]);
      }
      break;

      case FileTypes::DTA2D: 
      {
        DTA2DFile f;
        f.getOptions() = options_;
        f.setLogType(log);
        f.load(filename, exp);
      }
      break;

      case FileTypes::MZXML: 
      {
        MzXMLFile f;
        f.getOptions() = options_;
        f.setLogType(log);
        f.load(filename, exp);
      }
      break;

      case FileTypes::MZDATA: 
      {
        MzDataFile f;
        f.getOptions() = options_;
        f.setLogType(log);
        f.load(filename, exp);
      }
      break;

      case FileTypes::MZML: 
      {
        MzMLFile f;
        f.getOptions() = options_;
        // With an ion mobility range, the peaks of the skipped MS levels are removed after it (it needs their per-peak
        // mobilities), not skipped by the reader
        if (options_.hasIMRange()) { f.getOptions().setSkipPeaksMSLevels({}); }
        f.setLogType(log);
        f.load(filename, exp);
        // The ion mobility range applies to the spectra, so also to the SRM spectra before they become chromatograms
        if (options_.hasIMRange())
        {
          filterSpectra(exp, [this](MSSpectrum& s) { if (! applyIMRange(options_, s)) { return false; } if (skipsPeaks(options_, s)) { dropPeaks(s); } return true; });
        }
        // SRM scans become chromatograms; the ranges MzMLFile cached still include the removed scans, so refresh them
        const Size spectra = exp.size();
        ChromatogramTools().convertSpectraToChromatograms<PeakMap>(exp, true);
        if (exp.size() != spectra) { exp.updateRanges(); } // (SRM scans without a precursor are removed without a chromatogram)
      }
      break;

      case FileTypes::IMZML:
      {
        // imzML is a mass spectrometry imaging format; it is not loadable into a flat
        // MSExperiment. Use loadImagingExperiment() to load it into an MSImagingExperiment.
        throw Exception::InvalidFileType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename,
          "imzML is a mass spectrometry imaging format; load it via FileHandler::loadImagingExperiment into an MSImagingExperiment");
      }

      case FileTypes::MGF:
      {
        MascotGenericFile f;
        f.setLogType(log);
        f.load(filename, exp);
      }
      break;

      case FileTypes::MS2: 
      {
        MS2File f;
        f.setLogType(log);
        f.load(filename, exp);
      }
      break;

      case FileTypes::SQMASS: 
      {
        SqMassFile().load(filename, exp);
      }
      break;

      case FileTypes::MZPEAK:
      {
        // The reader applies the scan-level options before it decodes the peaks, and the peak-level ones to each spectrum
        MzPeakFile f;
        f.getOptions() = options_;
        f.setLogType(log);
        f.load(filename, exp);
        // as for mzML: SRM scans become chromatograms, and the ranges the reader computed are refreshed
        const Size spectra = exp.size();
        restoreMzPeakSRMTraces(exp);
        ChromatogramTools().convertSpectraToChromatograms<PeakMap>(exp, true);
        if (exp.size() != spectra) { exp.updateRanges(); } // (SRM scans without a precursor are removed without a chromatogram)
      }
      break;

      case FileTypes::XMASS: 
      {
        exp.reset();
        exp.resize(1);
        XMassFile().load(filename, exp[0]);
        XMassFile().importExperimentalSettings(filename, exp);
      }
      break;

      case FileTypes::MSP:
      {
        MSPGenericFile().load(filename, exp);
      }
      break;

#ifdef WITH_OPENTIMS
      case FileTypes::BRUKER_TDF:
      {
        rejectBrukerImaging(filename);

        // BrukerTimsFile unpacks a .d.zip archive itself.
        BrukerTimsFile f;
        f.setLogType(log);
        // Do not decode what the PeakFileOptions exclude anyway
        f.load(filename, exp, brukerConfig(options_, filename));

        // Apply the remaining PeakFileOptions filters (and the exact RT range, which is inclusive in the reader).
        applyPostLoadOptions_(exp);
      }
      break;
#endif

#ifdef WITH_THERMO_RAW
      case FileTypes::RAW:
      {
        ThermoRawFile f;
        f.setLogType(log);
        f.setOptions(thermoRawOptions(options_, f.getOptions()));
        f.load(filename, exp);

        // Only the peak-level filters (m/z, intensity, ion mobility, skipped MS levels) are left to apply post-load.
        if (options_.hasMZRange() || options_.hasIntensityRange() || options_.hasIMRange() || options_.hasSkipPeaksMSLevels()) { applyPostLoadOptions_(exp); }
        // SRM scans (triple quadrupoles) become chromatograms, as for mzML
        const Size spectra = exp.size();
        ChromatogramTools().convertSpectraToChromatograms<PeakMap>(exp, true);
        if (exp.size() != spectra) { exp.updateRanges(); } // (SRM scans without a precursor are removed without a chromatogram)
      }
      break;
#endif

#ifdef WITH_SCIEX_WIFF
      case FileTypes::WIFF:
      {
        // SciexWiffFile reads the .wiff and its .wiff.scan companion (always centroided). Metadata-only (or fill-data
        // off) is passed to the reader, which then decodes no peaks; all other PeakFileOptions (MS levels, RT,
        // precursor m/z, m/z, intensity) are applied after loading.
        SciexWiffFile f;
        f.setLogType(log);
        f.setMetadataOnly(options_.getMetadataOnly() || !options_.getFillData());
        f.load(filename, exp);
        applyPostLoadOptions_(exp);
      }
      break;
#endif

      default:
      {
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, "type is not supported for loading experiments");
      }
    }
    // The ion mobility range, which the readers of the other formats ignore (applyPostLoadOptions_() applies it with the rest;
    // for mzML it is applied above, before the SRM spectra are converted to chromatograms)
    if (options_.hasIMRange() && type != FileTypes::BRUKER_TDF && type != FileTypes::RAW && type != FileTypes::MZPEAK
        && type != FileTypes::WIFF)
    {
      if (type != FileTypes::MZML) { filterSpectra(exp, [this](MSSpectrum& s) { return applyIMRange(options_, s); }); }
      exp.updateRanges();
    }
    // The MS levels read without peaks, which the readers of most formats ignore (a no-op where the reader skipped them)
    if (options_.hasSkipPeaksMSLevels())
    {
      for (MSSpectrum& s : exp.getSpectra())
      {
        if (skipsPeaks(options_, s)) { dropPeaks(s); }
      }
      exp.updateRanges();
    }
    if (rewrite_source_file) { rewriteSourceFile(exp, filename, type, compute_hash); }
  }

  void FileHandler::transformExperiment(const std::string& filename, Interfaces::IMSDataConsumer* consumer, const std::vector<FileTypes::Type> allowed_types,
                                        ProgressLogger::LogType log, const bool rewrite_source_file, const bool compute_hash)
  {
    OPENMS_PRECONDITION(rewrite_source_file || !compute_hash, "Can't compute hash if no SourceFile written");
    if (consumer == nullptr) { throw Exception::NullPointer(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION); }

    const FileTypes::Type type = getType(filename);
    if (!allowed_types.empty() && !FileTypeList(allowed_types).contains(type))
    {
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, "type: " + FileTypes::typeToName(type) + " is not allowed for transforming an experiment. Allowed types are: " + allowedToString_(allowed_types));
    }
    // one snapshot for the reader, the forwarding consumer and the filters: a consumer may change this handler's options
    // while it reads (they apply from the next call on)
    const PeakFileOptions options = options_;
    std::function<void(ExperimentalSettings&)> settings;
    if (rewrite_source_file)
    {
      settings = [&filename, type, compute_hash](ExperimentalSettings& s) { rewriteSourceFile(s, filename, type, compute_hash); };
    }
    // The ion mobility range, which the mzML and mzXML readers ignore (as for loadExperiment())
    std::function<bool(MSSpectrum&)> im_filter;
    if (options.hasIMRange()) { im_filter = [&options](MSSpectrum& s) { return applyIMRange(options, s); }; }

    switch (type)
    {
      case FileTypes::MZML:
      {
        ForwardingConsumer forward(consumer, settings, im_filter, options);
        MzMLFile f;
        f.getOptions() = options;
        // (with an ion mobility range, the forwarding consumer removes the peaks of the skipped MS levels after it)
        if (options.hasIMRange()) { f.getOptions().setSkipPeaksMSLevels({}); }
        f.setLogType(log);
        f.transform(filename, &forward);
      }
      break;

      case FileTypes::MZXML:
      {
        ForwardingConsumer forward(consumer, settings, im_filter, options);
        MzXMLFile f;
        f.getOptions() = options;
        f.setLogType(log);
        f.transform(filename, &forward);
      }
      break;

#ifdef WITH_THERMO_RAW
      case FileTypes::RAW:
      {
        // The reader applies the scan-level options; the peak-level ones are applied per spectrum.
        std::function<bool(MSSpectrum&)> peak_filter;
        if (options.hasMZRange() || options.hasIntensityRange() || options.hasIMRange() || options.hasSkipPeaksMSLevels())
        {
          peak_filter = [&options](MSSpectrum& s) { if (! applyIMRange(options, s)) { return false; } applyPeakOptions(options, s); return true; };
        }
        ForwardingConsumer forward(consumer, settings, peak_filter, options);
        ThermoRawFile f;
        f.setLogType(log);
        f.setOptions(thermoRawOptions(options, f.getOptions()));
        f.transform(filename, &forward);
      }
      break;
#endif

#ifdef WITH_OPENTIMS
      case FileTypes::BRUKER_TDF:
      {
        rejectBrukerImaging(filename);

        // The reader skips the frames the options exclude; all options are then applied to each spectrum, as
        // loadExperiment() applies them to the loaded experiment.
        ForwardingConsumer forward(consumer, settings, [&options](MSSpectrum& s) { return applyOptions(options, s); }, options);
        BrukerTimsFile f;
        f.setLogType(log);
        f.transform(filename, &forward, brukerConfig(options, filename));
      }
      break;
#endif

#ifdef WITH_SCIEX_WIFF
      case FileTypes::WIFF:
      {
        // Metadata-only (or fill-data off) is passed to the reader, which then decodes no peaks; all options are
        // applied to each spectrum, as loadExperiment() applies them to the loaded experiment.
        ForwardingConsumer forward(consumer, settings, [&options](MSSpectrum& s) { return applyOptions(options, s); }, options);
        SciexWiffFile f;
        f.setLogType(log);
        f.setMetadataOnly(options.getMetadataOnly() || !options.getFillData());
        f.transform(filename, &forward);
      }
      break;
#endif

      case FileTypes::MZPEAK:
      {
        // The reader applies all options itself (the scan-level ones before the peaks are decoded)
        ForwardingConsumer forward(consumer, settings, {}, options);
        MzPeakFile f;
        f.getOptions() = options;
        f.setLogType(log);
        f.transform(filename, &forward);
      }
      break;

      default:
      {
        throw Exception::InvalidFileType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename,
                                         "type " + FileTypes::typeToName(type) + " cannot be streamed; use loadExperiment");
      }
    }
  }

  void FileHandler::loadImagingExperiment(const std::string& filename,
                                          MSImagingExperiment& exp,
                                          const std::vector<FileTypes::Type> allowed_types,
                                          ProgressLogger::LogType log)
  {
    // a missing path would otherwise be reported as a file of unknown type; a path that cannot be looked at goes on
    std::error_code ec;
    if (!std::filesystem::exists(to_path(filename), ec) && !ec)
    {
      throw Exception::FileNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename);
    }
    FileTypes::Type type = getType(filename);
    if (!allowed_types.empty() && !FileTypeList(allowed_types).contains(type))
    {
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename,
                                  "type: " + FileTypes::typeToName(type)
                                    + " is not allowed for loading an imaging experiment. Allowed types are: " + allowedToString_(allowed_types));
    }

    switch (type)
    {
      case FileTypes::IMZML:
      {
        ImzMLFile f;
        f.getOptions() = options_;
        f.setLogType(log);
        f.load(filename, exp);
      }
      break;

#ifdef WITH_OPENTIMS
      case FileTypes::BRUKER_TDF:
      {
        // Throws InvalidValue if the .d folder is not MALDI imaging.(MaldiApplicationType = "Imaging" in Metadata)
        // PeakFileOptions are not applied: filtering spectra post-load would invalidate the pixel geometry.
        BrukerTimsImagingFile f;
        f.setLogType(log);
        f.load(filename, exp);
      }
      break;
#endif

      default:
      {
        throw Exception::InvalidFileType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename,
                                         "type " + FileTypes::typeToName(type) + " is not a mass spectrometry imaging format; use loadExperiment");
      }
    }
  }

  OnDiscMSImagingExperiment FileHandler::openImagingExperiment(const std::string& filename) const
  {
    // a missing path would otherwise be reported as a file of unknown type; a path that cannot be looked at goes on
    std::error_code ec;
    if (!std::filesystem::exists(to_path(filename), ec) && !ec)
    {
      throw Exception::FileNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename);
    }
    const FileTypes::Type type = getType(filename);
    if (type == FileTypes::IMZML)
    {
      return OnDiscMSImagingExperiment(std::make_shared<const ImzMLImagingReader>(filename, options_));
    }
#ifdef WITH_OPENTIMS
    if (type == FileTypes::BRUKER_TDF)
    {
      // the default Config; the handler's PeakFileOptions are not applied, as in loadImagingExperiment()
      return OnDiscMSImagingExperiment(std::make_shared<const BrukerTimsImagingReader>(filename));
    }
    throw Exception::InvalidFileType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename,
                                     "type " + FileTypes::typeToName(type) + " cannot be opened on disc; only imzML and Bruker timsTOF imaging data can");
#else
    throw Exception::InvalidFileType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename,
                                     "type " + FileTypes::typeToName(type) + " cannot be opened on disc; only imzML can "
                                     "(Bruker timsTOF data needs an OpenMS built with opentims, WITH_OPENTIMS)");
#endif
  }

  void FileHandler::applyPostLoadOptions_(MSExperiment& exp) const
  {
    // The same filters as transformExperiment() applies to each spectrum, so loading and streaming give the same spectra.
    // The peak filters keep the per-peak data arrays (e.g. the ion mobility of Bruker .d frames) aligned with the peaks.
    filterSpectra(exp, [this](MSSpectrum& s) { return applyOptions(options_, s); });
    exp.updateRanges();
  }

  void FileHandler::storeExperiment(const std::string& filename, const PeakMap& exp, const std::vector<FileTypes::Type> allowed_types, ProgressLogger::LogType log)
  {
    auto type = getTypeByFileName(filename);
    if (type == FileTypes::Type::UNKNOWN && (allowed_types.size() == 1))
    { // filename is unspecific, but allowed_types is unambiguous (i.e. they do not contradict)
      type = allowed_types[0];
    }
    // If we have a restricted set of file types check that we match them
    if (!allowed_types.empty())
    {
      if (!FileTypeList(allowed_types).contains(type))
      {
        throw Exception::InvalidFileType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, "type: " + FileTypes::typeToName(type) + " is not allowed for storing an experiment. Allowed types are: " + allowedToString_(allowed_types));
      }
    }

    // load right file
    switch (type)
    {
      case FileTypes::DTA: 
      {
        DTAFile().store(filename, exp[0]);
      }
      break;

      case FileTypes::DTA2D: 
      {
        DTA2DFile f;
        f.getOptions() = options_;
        f.setLogType(log);
        f.store(filename, exp);
      }
      break;

      case FileTypes::MGF: 
      {
        MascotGenericFile f;
        f.setLogType(log);
        f.store(filename, exp);
      }
      break;

      case FileTypes::MSP: 
      {
        MSPGenericFile f;
        // TODO add support for parameters
        f.store(filename, exp);
      }
      break;

      case FileTypes::MZXML: 
      {
        MzXMLFile f;
        f.getOptions() = options_;
        f.setLogType(log);
        if (!exp.getChromatograms().empty())
        {
          PeakMap exp2 = exp;
          ChromatogramTools().convertChromatogramsToSpectra<PeakMap>(exp2);
          f.store(filename, exp2);
        }
        else
        {
          f.store(filename, exp);
        }
      }
      break;

      case FileTypes::MZPEAK:
      {
        MzPeakFile f;
        f.getOptions() = options_;
        f.setLogType(log);
        // The mzPeak writer has no chromatograms yet. SRM chromatograms (e.g. the SRM spectra that loadExperiment()
        // turned into chromatograms) are written as SRM spectra again, as for mzXML and mzData, so that loading
        // rebuilds them; other chromatograms (TIC, ...) stay chromatograms, which the writer reports as not written.
        const auto is_srm = [](const MSChromatogram& c)
        { return c.getChromatogramType() == ChromatogramSettings::ChromatogramType::SELECTED_REACTION_MONITORING_CHROMATOGRAM; };
        if (std::any_of(exp.getChromatograms().begin(), exp.getChromatograms().end(), is_srm))
        {
          PeakMap exp2 = exp;
          // Reserve trace numbers already present in native IDs (e.g. spectra
          // loaded directly with MzPeakFile), without renaming existing scans.
          std::set<Size> reserved;
          for (const auto& scan : exp)
          {
            Size number;
            std::string_view id;
            if (parseMzPeakSRMId(scan.getNativeID(), number, id)) reserved.insert(number);
          }

          Size number = 0;
          std::vector<MSChromatogram> other;
          for (MSChromatogram& c : exp2.getChromatograms())
          {
            if (!is_srm(c))
            {
              other.push_back(std::move(c));
              continue;
            }

            while (reserved.contains(number)) ++number;
            const auto prefix = std::string(mzPeakSRMPrefix) + std::to_string(number++) + ":";
            const auto id = c.getNativeID();
            PeakMap srm;
            srm.addChromatogram(std::move(c));
            ChromatogramTools().convertChromatogramsToSpectra<PeakMap>(srm);
            Size point = 0;
            for (auto& scan : srm)
            {
              scan.setNativeID(prefix + std::to_string(point++) + ":" + id);
              exp2.addSpectrum(std::move(scan));
            }
          }
          exp2.setChromatograms(std::move(other));
          exp2.sortSpectra(false); // by RT (stable: the order of spectra with equal RT is kept)
          f.store(filename, exp2);
        }
        else
        {
          f.store(filename, exp);
        }
      }
      break;

      case FileTypes::SQMASS: 
      {
        SqMassFile f;
        // f.setConfig()
        f.store(filename, exp);
      }
      break;

      case FileTypes::MZDATA: 
      {
        MzDataFile f;
        f.getOptions() = options_;
        f.setLogType(log);
        if (!exp.getChromatograms().empty())
        {
          PeakMap exp2 = exp;
          ChromatogramTools().convertChromatogramsToSpectra<PeakMap>(exp2);
          f.store(filename, exp2);
        }
        else
        {
          f.store(filename, exp);
        }
      }
      break;

      case FileTypes::MZML: 
      {
        MzMLFile f;
        f.getOptions() = options_;
        f.setLogType(log);
        f.store(filename, exp);
      }
      break;

      case FileTypes::IMZML:
      {
        // imzML is a mass spectrometry imaging format; FileHandler does not store it from a
        // flat MSExperiment. Use ImzMLFile::store with an MSImagingExperiment (geometry-driven),
        // or ImzMLFile::store(MSExperiment) directly if the spectra already carry coordinate_x/y.
        throw Exception::InvalidFileType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename,
          "imzML is a mass spectrometry imaging format; store it via ImzMLFile from an MSImagingExperiment");
      }

      default:
      {
        throw Exception::InvalidFileType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, "type: " + FileTypes::typeToName(type) + " is not supported for storing experiments");
      }
    }
  }

  void FileHandler::loadFeatures(const std::string& filename, FeatureMap& map, const std::vector<FileTypes::Type> allowed_types, ProgressLogger::LogType log)
  {
    // determine file type
    FileTypes::Type type = getType(filename);
    if (!allowed_types.empty())
    {
      if (!FileTypeList(allowed_types).contains(type))
      {
        throw Exception::InvalidFileType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, "type: " + FileTypes::typeToName(type) + " is not allowed for loading features. Allowed types are: " + allowedToString_(allowed_types));
      }
    }

    // load right file
    switch (type)
    {
      case FileTypes::FEATUREXML: 
      {
        FeatureXMLFile f;
        f.setLogType(log);
        f.getOptions() = f_options_;
        f.load(filename, map);
      }
      break;

      case FileTypes::TSV: 
      {
        MsInspectFile().load(filename, map);
      }
      break;

      case FileTypes::PEPLIST: 
      {
        SpecArrayFile().load(filename, map);
      }
      break;

      case FileTypes::KROENIK: 
      {
        KroenikFile().load(filename, map);
      }
      break;

      case FileTypes::OMS:
        unsupportedOMS_(filename);

      case FileTypes::FEATUREPARQUET:
      {
        if (!FeatureMapArrowIO::importFromParquet(filename, map))
        {
          throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename,
                                      "FeatureMapArrowIO::importFromParquet failed");
        }
      }
      break;

      default:
      {
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename,"type: " + FileTypes::typeToName(type) + " is not supported for loading features");
      }
    }
  }

  void FileHandler::storeFeatures(const std::string& filename, const FeatureMap& map, const std::vector<FileTypes::Type> allowed_types, ProgressLogger::LogType log)
  {
    auto type = getTypeByFileName(filename);
    if (type == FileTypes::Type::UNKNOWN && (allowed_types.size() == 1))
    { // filename is unspecific, but allowed_types is unambiguous (i.e. they do not contradict)
      type = allowed_types[0];
    }

    // If we have a restricted set of file types check that we match them
    if (!allowed_types.empty())
    {
      if (!FileTypeList(allowed_types).contains(type))
      {
        throw Exception::InvalidFileType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, "type: " + FileTypes::typeToName(type) + " is not allowed for storing features. Allowed types are: " + allowedToString_(allowed_types));
      }
    }

    //store right file
    switch (type)
    {
      case FileTypes::FEATUREXML:
      {
        FeatureXMLFile f;
        f.setLogType(log);
        f.getOptions() = f_options_;
        f.store(filename, map);
      }
      break;

      case FileTypes::EDTA:
      {
        EDTAFile f;
        f.store(filename, map);
      }
      break;

      case FileTypes::TSV:
      {
        MsInspectFile().store(filename, map);
      }
      break;

      case FileTypes::OMS:
        unsupportedOMS_(filename);

      case FileTypes::PEPLIST:
      {
        SpecArrayFile().store(filename, map);
      }
      break;

      case FileTypes::KROENIK:
      {
        KroenikFile().store(filename, map);
      }
      break;

      case FileTypes::FEATUREPARQUET:
      {
        if (!FeatureMapArrowIO::exportToParquet(map, filename))
        {
          throw Exception::UnableToCreateFile(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename,
                                              "FeatureMapArrowIO::exportToParquet failed");
        }
      }
      break;

      default:
      {
          throw Exception::InvalidFileType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, "type: " + FileTypes::typeToName(type) + " is not supported for storing features");
      }
    }
  }

  void FileHandler::loadConsensusFeatures(const std::string& filename, ConsensusMap& map, const std::vector<FileTypes::Type> allowed_types, ProgressLogger::LogType log)
  {

    //determine file type
    FileTypes::Type type = getType(filename);

    if (!allowed_types.empty())
    {
      if (!FileTypeList(allowed_types).contains(type))
      {
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, "type: " + FileTypes::typeToName(type) + " is not allowed for loading consensus features, Allowed types are: " + allowedToString_(allowed_types));
      }
    }

    switch (type)
    {
      case FileTypes::CONSENSUSXML:
      {
        ConsensusXMLFile f;
        f.getOptions() = options_;
        f.setLogType(log);
        f.load(filename, map);
      }
      break;

      case FileTypes::EDTA:
      {
        EDTAFile f;
        f.load(filename, map);
      }
      break;

      case FileTypes::OMS:
        unsupportedOMS_(filename);

      case FileTypes::CONSENSUSPARQUET:
      {
        if (!ConsensusMapArrowIO::importFromParquet(filename, map))
        {
          throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename,
                                      "ConsensusMapArrowIO::importFromParquet failed");
        }
      }
      break;

      default:
      {
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, "type: " + FileTypes::typeToName(type) + " is not  supported for loading consensus features");
      }
    }
  }

  void FileHandler::storeConsensusFeatures(const std::string& filename, const ConsensusMap& map,  const std::vector<FileTypes::Type> allowed_types, ProgressLogger::LogType log)
  {
    auto type = getTypeByFileName(filename);
    if (type == FileTypes::Type::UNKNOWN && (allowed_types.size() == 1))
    { // filename is unspecific, but allowed_types is unambiguous (i.e. they do not contradict)
      type = allowed_types[0];
    }
    // If we have a restricted set of file types check that we match them
    if (!allowed_types.empty())
    {
      if (!FileTypeList(allowed_types).contains(type))
      {
        throw Exception::InvalidFileType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, "type: " + FileTypes::typeToName(type) + " is not allowed for storing an Consensus Features. Allowed types are: " + allowedToString_(allowed_types));
      }
    }
    switch (type)
    {
      case FileTypes::CONSENSUSXML:
      {
        ConsensusXMLFile f;
        f.setLogType(log);
        f.store(filename, map);
      }
      break;

      case FileTypes::EDTA:
      {
        EDTAFile f;
        f.store(filename, map);
      }
      break;

      case FileTypes::OMS:
        unsupportedOMS_(filename);

      case FileTypes::CONSENSUSPARQUET:
      {
        if (!ConsensusMapArrowIO::exportToParquet(map, filename))
        {
          throw Exception::UnableToCreateFile(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename,
                                              "ConsensusMapArrowIO::exportToParquet failed");
        }
      }
      break;

      default:
      {
        throw Exception::InvalidFileType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, "type: " + FileTypes::typeToName(type) + " is not supported for storing consensus features");
      }
    }
  }

  void FileHandler::loadIdentifications(const std::string& filename, std::vector<ProteinIdentification>& additional_proteins, PeptideIdentificationList& additional_peptides, const std::vector<FileTypes::Type> allowed_types, ProgressLogger::LogType log)
  {
    
    //determine file type
    const bool native = IdentificationDataFile::isNativeFile(filename);
    FileTypes::Type type = native ? FileTypes::IDPARQUET : getType(filename);
    if (!allowed_types.empty())
    {
      if (!FileTypeList(allowed_types).contains(type))
      {
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, "type: " + FileTypes::typeToName(type) + " is not allowed for loading identifications, Allowed types are: " + allowedToString_(allowed_types));
      }
    }

    switch (type)
    {
      case FileTypes::IDXML:
      {
        IdXMLFile f;
        f.setLogType(log);
        f.load(filename, additional_proteins, additional_peptides);
      }
      break;

      case FileTypes::MZIDENTML:
      {
        MzIdentMLFile f;
        f.setLogType(log);
        f.load(filename, additional_proteins, additional_peptides);
      }
      break;

      case FileTypes::OMS:
        unsupportedOMS_(filename);

      case FileTypes::XQUESTXML:
      {
      XQuestResultXMLFile f;
      f.setLogType(log);
      f.load(filename, additional_peptides, additional_proteins);
      }
      break;


      case FileTypes::OMSSAXML:
      {
        // like the other loaders, replace the content: the loaded peptide identifications reference this one run
        additional_proteins.assign(1, ProteinIdentification());
        OMSSAXMLFile().load(filename, additional_proteins[0],
                            additional_peptides, true, true);
      }
      break;
      
      /*case FileTypes::MASCOTXML:
      {
        OPENMS_LOG_ERROR << "File " << filename << " Loading Identifications is not yet supported for MASCOTXML files" << endl;
        return false;
      }*/

      case FileTypes::PROTXML:
      {
        additional_proteins.push_back(ProteinIdentification());
        additional_peptides.push_back(PeptideIdentification());
        ProtXMLFile().load(filename, additional_proteins.back(), additional_peptides.back());
      }
      break;

      case FileTypes::IDPARQUET:
      {
        if (!native) unsupportedLegacyBundle_(filename);
        IdentificationData data;
        IdentificationDataFile::load(filename, data, nativeOptions_());
        auto converted = legacyIdentifications_(filename, data,
          "To use the bundle without this information, convert it with IDFileConverter (e.g. to idXML) and its flag 'allow_loss'.");
        additional_proteins = std::move(converted.proteins);
        additional_peptides = std::move(converted.peptides);
        // Like the other legacy loaders (e.g. IdXMLFile), give every protein run a fresh identifier, so the runs of
        // two loads of the same bundle (or of bundles split from one run) do not collide when they are merged.
        const auto renamed = ProteinIdentificationArrowIO::synthesizeRunIdentifiers(additional_proteins);
        ProteinIdentificationArrowIO::applyRunIdentifierRename(renamed, additional_peptides);
      }
      break;

      default:
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, "type: " + FileTypes::typeToName(type) + " is not supported for loading identifications");
    }   
  }

  void FileHandler::loadIdentifications(const std::string& filename, IdentificationData& data, const std::vector<FileTypes::Type> allowed_types, ProgressLogger::LogType log)
  {
    if (IdentificationDataFile::isNativeFile(filename))
    {
      if (!allowed_types.empty() && !FileTypeList(allowed_types).contains(FileTypes::IDPARQUET))
      {
        throw Exception::InvalidFileType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, "Native identification bundles require IDPARQUET");
      }
      IdentificationDataFile::load(filename, data, nativeOptions_());
      return;
    }
    if (getTypeByFileName(filename) == FileTypes::OMS) unsupportedOMS_(filename);
    std::vector<ProteinIdentification> proteins;
    PeptideIdentificationList peptides;
    loadIdentifications(filename, proteins, peptides, allowed_types, log);
    // The converter also reads oligonucleotide and compound identifications (idXML 'molecule_type' and 'label').
    IdentificationData converted;
    IdentificationDataConverter::importIDs(converted, proteins, peptides);
    data.swap(converted);
  }

  void FileHandler::storeIdentifications(const std::string& filename, const IdentificationData& data, const std::vector<FileTypes::Type> allowed_types, ProgressLogger::LogType log)
  {
    auto type = getTypeByFileName(filename);
    if (type == FileTypes::UNKNOWN && allowed_types.size() == 1)
    {
      type = allowed_types.front();
    }
    if (!allowed_types.empty() && !FileTypeList(allowed_types).contains(type))
    {
      throw Exception::InvalidFileType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, "Identification output type is not allowed");
    }
    if (type == FileTypes::IDPARQUET)
    {
      // Like every other output format, a tool rerun replaces its previous native bundle.
      auto options = nativeOptions_();
      options.replace_existing = true;
      IdentificationDataFile::store(filename, data, options);
      return;
    }
    if (type == FileTypes::OMS) unsupportedOMS_(filename);
    const auto converted = legacyIdentifications_(filename, data, "Write '.idparquet' to keep it.");
    storeIdentifications(filename, converted.proteins, converted.peptides, allowed_types, log);
  }

  void FileHandler::storeIdentifications(const std::string& filename, const std::vector<ProteinIdentification>& additional_proteins, const PeptideIdentificationList& additional_peptides, const std::vector<FileTypes::Type> allowed_types, ProgressLogger::LogType log)
  {
    auto type = getTypeByFileName(filename);
    if (type == FileTypes::Type::UNKNOWN && (allowed_types.size() == 1))
    { // filename is unspecific, but allowed_types is unambiguous (i.e. they do not contradict)
      type = allowed_types[0];
    }
    // If we have a restricted set of file types check that we match them
    if (!allowed_types.empty())
    {
      if (!FileTypeList(allowed_types).contains(type))
      {
        throw Exception::InvalidFileType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, "type: " + FileTypes::typeToName(type) + " is not allowed for storing identifications. Allowed types are: " + allowedToString_(allowed_types));
      }
    }

    switch (type)
    {
      case FileTypes::IDXML:
      {
        IdXMLFile f;
        f.setLogType(log);
        f.store(filename, additional_proteins, additional_peptides);
      }
      break;

      case FileTypes::MZIDENTML:
      {
        MzIdentMLFile f;
        f.setLogType(log);
        f.store(filename, additional_proteins, additional_peptides);
      }
      break;

      case FileTypes::OMS:
        unsupportedOMS_(filename);

      case FileTypes::XQUESTXML:
      {
      XQuestResultXMLFile f;
      f.setLogType(log);
      f.store(filename, additional_proteins, additional_peptides);
      }
      break;

      case FileTypes::IDPARQUET:
      {
        // .idparquet is the native format only: the identifications are imported (which keeps every value and
        // their order, see IdentificationDataAdapter; oligonucleotides and compounds as IdentificationDataConverter
        // reads them) and written as a native bundle.
        IdentificationData converted;
        IdentificationDataConverter::importIDs(converted, additional_proteins, additional_peptides);
        storeIdentifications(filename, converted, {FileTypes::IDPARQUET}, log);
      }
      break;

      default:
      {
        throw Exception::InvalidFileType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, "type: " + FileTypes::typeToName(type) + " is not supported for storing Identifications");
      }
    }
  }

  void FileHandler::loadTransitions(const std::string& filename,TargetedExperiment& library, const std::vector<FileTypes::Type> allowed_types, ProgressLogger::LogType log)
  {
    //determine file type
    FileTypes::Type type = getType(filename);
    if (!allowed_types.empty())
    {
      if (!FileTypeList(allowed_types).contains(type))
      {
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, "type: " + FileTypes::typeToName(type) + " is not allowed for loading transitions, Allowed types are: " + allowedToString_(allowed_types));
      }
    }

    switch (type)
    {
      case FileTypes::TRAML:
      {
        TraMLFile f;
        f.setLogType(log);
        f.load(filename, library);
      }
      break;

      default:
      {
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename,"type: " + FileTypes::typeToName(type) + " is not supported for loading transitions");
      }
    }
  }

  void FileHandler::storeTransitions(const std::string& filename, const TargetedExperiment& library, const std::vector<FileTypes::Type> allowed_types, ProgressLogger::LogType log)
  {
    auto type = getTypeByFileName(filename);
    if (type == FileTypes::Type::UNKNOWN && (allowed_types.size() == 1))
    { // filename is unspecific, but allowed_types is unambiguous (i.e. they do not contradict)
      type = allowed_types[0];
    }
    // If we have a restricted set of file types check that we match them
    if (!allowed_types.empty())
    {
      if (!FileTypeList(allowed_types).contains(type))
      {
        throw Exception::InvalidFileType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, "type: " + FileTypes::typeToName(type) + " is not allowed for storing transitions. Allowed types are: " + allowedToString_(allowed_types));
      }
    }
    switch (type)
    {
      case FileTypes::TRAML:
      {
        TraMLFile f;
        f.setLogType(log);
        f.store(filename, library);
      }
      break;

      default:
      {
        throw Exception::InvalidFileType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, "type: " + FileTypes::typeToName(type) + " is not supported for storing transitions"); 
      }
    }
  }

  void FileHandler::loadTransformations(const std::string& filename, TransformationDescription& map, bool fit_model, const std::vector<FileTypes::Type> allowed_types)
  {
    //determine file type
    FileTypes::Type type = getType(filename);
    if (!allowed_types.empty())
    {
      if (!FileTypeList(allowed_types).contains(type))
      {
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, "type: " + FileTypes::typeToName(type) + " is not allowed for loading transformations, Allowed types are: " + allowedToString_(allowed_types));
      }
    }
    switch (type)
    {
      case FileTypes::TRANSFORMATIONXML:
      {
        TransformationXMLFile().load(filename, map, fit_model);
      }
      break;
      
      default:
      {
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename,"type: " + FileTypes::typeToName(type) + " is not supported for loading transformations");
      }
    }
  }

  void FileHandler::storeTransformations(const std::string& filename, const TransformationDescription& map,  const std::vector<FileTypes::Type> allowed_types)
  {
    auto type = getTypeByFileName(filename);
    if (type == FileTypes::Type::UNKNOWN && (allowed_types.size() == 1))
    { // filename is unspecific, but allowed_types is unambiguous (i.e. they do not contradict)
      type = allowed_types[0];
    }
    // If we have a restricted set of file types check that we match them
    if (!allowed_types.empty())
    {
      if (!FileTypeList(allowed_types).contains(type))
      {
        throw Exception::InvalidFileType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, "type: " + FileTypes::typeToName(type) + " is not allowed for storing transformations. Allowed types are: " + allowedToString_(allowed_types));
      }
    }
    
    switch (type)
    {
      case FileTypes::TRANSFORMATIONXML:
      {
        TransformationXMLFile().store(filename, map);
      }
      break;

      default:
      {
        throw Exception::InvalidFileType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, "type: " + FileTypes::typeToName(type) + " is not supported for storing transformations");
      }
    }
  }

  void FileHandler::storeQC(const std::string& input_file,
               const std::string& filename,
               const MSExperiment& exp,
               const FeatureMap& feature_map,
               std::vector<ProteinIdentification>& prot_ids,
               PeptideIdentificationList& pep_ids,
               const std::string& contact_name,
               const std::string& contact_address,
               const std::string& description,
               const std::string& label,
               const std::vector<FileTypes::Type> allowed_types
             )
  {
    auto type = getTypeByFileName(filename);
    if (type == FileTypes::Type::UNKNOWN && (allowed_types.size() == 1))
    { // filename is unspecific, but allowed_types is unambiguous (i.e. they do not contradict)
      type = allowed_types[0];
    }
    // If we have a restricted set of file types check that we match them
    if (!allowed_types.empty())
    {
      if (!FileTypeList(allowed_types).contains(type))
      {
        throw Exception::InvalidFileType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, "type: " + FileTypes::typeToName(type) + " is not allowed for storing QC data. Allowed types are: " + allowedToString_(allowed_types));
      }
    }

    switch (type)
    {
      case FileTypes::MZQC:
      {
      MzQCFile().store(input_file, filename, exp, contact_name, contact_address,
                     description, label, feature_map, prot_ids, pep_ids);
      }
      break;
      
      default:
      {
        throw Exception::InvalidFileType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, "type: " + FileTypes::typeToName(type) + " is not supported for storing QC data");
      }
    }
  }

} // namespace OpenMS
