// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause AND Apache-2.0
// Contains code ported from andes (https://github.com/bigbio/andes, Copyright 2026 The andes authors),
// licensed under the Apache License 2.0; see cmake/third_party_licenses/andes. Modified for OpenMS.
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------

#include <OpenMS/FORMAT/SciexWiffFile.h>

#ifdef WITH_SCIEX_WIFF

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/CONCEPT/VersionInfo.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/FORMAT/CompoundFileReader.h>
#include <OpenMS/FORMAT/HANDLERS/SciexWiffDecoder.h>
#include <OpenMS/INTERFACES/IMSDataConsumer.h>
#include <OpenMS/KERNEL/MSSpectrum.h>
#include <OpenMS/METADATA/DataProcessing.h>
#include <OpenMS/METADATA/ExperimentalSettings.h>
#include <OpenMS/METADATA/MassAnalyzer.h>
#include <OpenMS/METADATA/Precursor.h>
#include <OpenMS/METADATA/ScanWindow.h>
#include <OpenMS/METADATA/SourceFile.h>
#include <OpenMS/SYSTEM/File.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <functional>
#include <memory>

// Port of andes crates/input/src/sciex/reader.rs (https://github.com/bigbio/andes, PR 627, Apache-2.0):
// opening the paired files, checking the scan layout, reading and centroiding one block per scan, and the
// spectrum metadata. The chunked MS1 linking of andes is not needed: all spectra are emitted in file order.

namespace OpenMS
{
  using Internal::SciexWiffDecoder;

  namespace
  {
    /// Starts a progress display and ends it when leaving the scope, also when an exception is thrown
    class ProgressScope
    {
    public:
      ProgressScope(const ProgressLogger& logger, SignedSize begin, SignedSize end, const std::string& label) :
        logger_(logger)
      {
        logger_.startProgress(begin, end, label);
      }
      ~ProgressScope() { logger_.endProgress(); }
      ProgressScope(const ProgressScope&) = delete;
      ProgressScope& operator=(const ProgressScope&) = delete;

    private:
      const ProgressLogger& logger_;
    };

    /// An opened run: the .wiff metadata and the .wiff.scan file
    struct OpenedRun
    {
      std::string wiff_path;
      std::string scan_path;
      SciexWiffDecoder::Metadata meta;
      std::ifstream scan;
      std::uint64_t scan_file_len = 0;
    };

    /// andes SciexReader::open: reads the .wiff metadata, opens the .wiff.scan file and checks its layout
    void openRun(const std::string& wiff_path, OpenedRun& run)
    {
      run.wiff_path = wiff_path;
      run.scan_path = SciexWiffFile::scanFilePath(wiff_path);
      if (!File::exists(wiff_path))
      {
        throw Exception::FileNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, wiff_path);
      }
      {
        Internal::CompoundFileReader cfb(wiff_path);
        try
        {
          run.meta = SciexWiffDecoder::loadMetadata(cfb);
        }
        catch (const Exception::ParseError& e)
        {
          throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, wiff_path,
                                      std::string("parse SCIEX .wiff: ") + e.getMessage());
        }
      }
      if (run.meta.tdc_bin_defaulted)
      {
        OPENMS_LOG_WARN << wiff_path << " has no TDCInfo stream; its m/z uses the "
                        << StringUtils::toStr(SciexWiffDecoder::DEFAULT_TDC_BIN_NS)
                        << " ns TDC bin of the TripleTOF 6600 and may be wrong for other instruments. Convert the run "
                           "to mzML if its identifications or mass errors look off" << std::endl;
      }

      if (!File::exists(run.scan_path))
      {
        throw Exception::FileNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, run.scan_path,
                                      "The spectra of a SCIEX .wiff file are stored in the paired .wiff.scan file next to it");
      }
      run.scan.open(run.scan_path, std::ios::binary);
      if (!run.scan)
      {
        throw Exception::FileNotReadable(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, run.scan_path);
      }
      run.scan.seekg(0, std::ios::end);
      const std::streamoff len = run.scan.tellg();
      if (len < 0)
      {
        throw Exception::FileNotReadable(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, run.scan_path);
      }
      run.scan_file_len = static_cast<std::uint64_t>(len);
      try
      {
        SciexWiffDecoder::checkScanLayout(run.meta.idx, SciexWiffDecoder::SCAN_FILE_HEADER_BYTES, run.scan_file_len);
      }
      catch (const Exception::ParseError& e)
      {
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, run.scan_path,
                                    std::string("parse SCIEX .wiff: ") + e.getMessage());
      }
    }

    /// Run-level settings: source file, instrument (TOF), and the data processing shared by all spectra
    void fillSettings(const OpenedRun& run, ExperimentalSettings& settings, DataProcessingPtr& processing)
    {
      SourceFile source;
      source.setNameOfFile(File::basename(run.wiff_path));
      source.setPathToFile(File::path(run.wiff_path));
      source.setFileType("ABI WIFF format");
      source.setNativeIDType("WIFF nativeID format");
      source.setNativeIDTypeAccession("MS:1000770");
      settings.getSourceFiles().push_back(source);

      MassAnalyzer analyzer;
      analyzer.setType(MassAnalyzer::AnalyzerType::TOF);
      settings.getInstrument().getMassAnalyzers().push_back(analyzer);

      processing = std::make_shared<DataProcessing>();
      processing->getSoftware().setName("OpenMS SCIEX WIFF reader");
      processing->getSoftware().setVersion(VersionInfo::getVersion());
      processing->getProcessingActions().insert(DataProcessing::ProcessingAction::FORMAT_CONVERSION);
      processing->getProcessingActions().insert(DataProcessing::ProcessingAction::PEAK_PICKING);
    }

    /// Working buffers of readAndCentroidBlock(), reused for every scan of a run to avoid allocations per scan
    struct ScanBuffers
    {
      std::vector<std::uint8_t> block;                    ///< raw bytes of the block
      std::vector<SciexWiffDecoder::RawTofPoint> points;  ///< decoded profile samples
      std::vector<SciexWiffDecoder::Centroid> centroids;  ///< centroids of the block
      SciexWiffDecoder::CentroidScratch centroid_scratch; ///< working buffers of the centroider
    };

    /// andes read_and_centroid_block: reads the block of 0-based scan @p scan_idx and centroids it into @p buf.centroids
    void readAndCentroidBlock(OpenedRun& run, std::size_t scan_idx, ScanBuffers& buf)
    {
      buf.centroids.clear();
      const SciexWiffDecoder::IdxRecord& rec = run.meta.idx[scan_idx];
      if (rec.scan_size == 0) return;
      // checkScanLayout() guarantees that the block lies inside the file
      const std::uint64_t start = SciexWiffDecoder::SCAN_FILE_HEADER_BYTES + rec.scan_offset; // offset is a uint32: no overflow
      const std::uint64_t len = rec.scan_size;
      auto blockError = [&](const std::string& what)
      {
        return Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, run.scan_path,
                                     "read .wiff.scan block " + std::to_string(scan_idx + 1) + ": the " + std::to_string(len) +
                                     "-byte block at byte " + std::to_string(start) + " " + what);
      };
      buf.block.resize(static_cast<std::size_t>(len));
      run.scan.clear();
      run.scan.seekg(static_cast<std::streamoff>(start));
      run.scan.read(reinterpret_cast<char*>(buf.block.data()), static_cast<std::streamsize>(len));
      if (!run.scan || run.scan.gcount() != static_cast<std::streamsize>(len))
      {
        throw blockError("could not be read");
      }
      // Not in andes, which reads the block from 4 bytes later (48 + offset) and stops at the ff ff ff ff marker of the
      // next block: a block starts with its marker, so a block without one is not where the scan index says
      if (!std::all_of(buf.block.begin(), buf.block.begin() + SciexWiffDecoder::SCAN_BLOCK_MARKER_BYTES, [](std::uint8_t x) { return x == 0xff; }))
      {
        throw blockError("does not start with the ff ff ff ff block marker; the scan index does not match the file");
      }
      const std::span<const std::uint8_t> body = std::span<const std::uint8_t>(buf.block).subspan(SciexWiffDecoder::SCAN_BLOCK_MARKER_BYTES);
      // Not in andes, which emits the samples decoded before an incomplete token or a tick overflow as the spectrum
      switch (SciexWiffDecoder::decodeScanBlock(body, buf.points))
      {
        case SciexWiffDecoder::ScanBlockEnd::TRUNCATED_TOKEN:
          throw blockError("ends inside a token; the scan block is incomplete");
        case SciexWiffDecoder::ScanBlockEnd::TICK_LIMIT:
          throw blockError("has samples past the uint32 tick range; the scan block is corrupt");
        case SciexWiffDecoder::ScanBlockEnd::PADDING:
        case SciexWiffDecoder::ScanBlockEnd::END_OF_BLOCK:
          break;
      }
      SciexWiffDecoder::centroidTofPoints(buf.points, run.meta.calForScan(scan_idx), buf.centroids, buf.centroid_scratch);
    }

    /// andes build_spectrum: the spectrum of 0-based scan @p scan_idx (without peaks if @p metadata_only)
    MSSpectrum buildSpectrum(OpenedRun& run, std::size_t scan_idx, const DataProcessingPtr& processing, bool metadata_only,
                             ScanBuffers& buf)
    {
      const SciexWiffDecoder::IdxRecord& rec = run.meta.idx[scan_idx];
      const SciexWiffDecoder::ScanExperiment se = run.meta.scanExperiment(scan_idx);
      const SciexWiffDecoder::ExperimentMeta& exp = se.meta;

      MSSpectrum spec;
      spec.setNativeID("sample=1 period=1 cycle=" + std::to_string(se.cycle) + " experiment=" + std::to_string(se.experiment));
      spec.setRT(rec.rt_ms / 1000.0);
      spec.setMSLevel(static_cast<UInt>(exp.ms_level));
      // TIC of the scan as recorded by the acquisition software in the Idx stream (MS:1000285)
      if (std::isfinite(rec.tic)) spec.setMetaValue("total ion current", rec.tic);
      spec.setType(SpectrumSettings::SpectrumType::CENTROID);
      spec.getDataProcessing().push_back(processing);
      spec.getInstrumentSettings().setScanMode(exp.ms_level == 1 ? InstrumentSettings::ScanMode::MS1SPECTRUM
                                                                 : InstrumentSettings::ScanMode::MSNSPECTRUM);
      if (exp.scan_window)
      {
        ScanWindow window;
        window.begin = exp.scan_window->first;
        window.end = exp.scan_window->second;
        spec.getInstrumentSettings().getScanWindows().push_back(window);
      }
      if (exp.ms_level >= 2)
      {
        Precursor precursor;
        precursor.setMZ(exp.isolation_target_mz.value_or(0.0));
        if (exp.isolation_lower_offset) precursor.setIsolationWindowLowerOffset(*exp.isolation_lower_offset);
        if (exp.isolation_upper_offset) precursor.setIsolationWindowUpperOffset(*exp.isolation_upper_offset);
        // TripleTOF instruments are QqTOFs: fragmentation happens in the q2 collision cell, i.e. beam-type CID.
        // OpenMS writes ActivationMethod::HCD as MS:1000422 "beam-type collision-induced dissociation", which is
        // the term msconvert's ABI reader writes for these instruments; ActivationMethod::CID (MS:1000133) is
        // commonly read as trap-type CID. (andes uses its generic CID, but picks its fragment model from the
        // instrument type, which OpenMS tools do not have.)
        precursor.setActivationMethods({Precursor::ActivationMethod::HCD});
        if (exp.collision_energy) precursor.setMetaValue("collision energy", *exp.collision_energy);
        spec.getPrecursors().push_back(precursor);
      }

      if (metadata_only) return spec;
      readAndCentroidBlock(run, scan_idx, buf);
      spec.reserve(buf.centroids.size());
      for (const auto& [mz, intensity] : buf.centroids)
      {
        spec.emplace_back(mz, intensity);
      }
      return spec;
    }

    /// Opens @p wiff_path and hands the settings and then every spectrum to the callbacks
    void readRun(const std::string& wiff_path, bool metadata_only, const ProgressLogger& logger,
                 const std::function<void(std::size_t, const ExperimentalSettings&)>& on_settings,
                 const std::function<void(MSSpectrum&)>& on_spectrum)
    {
      OpenedRun run;
      openRun(wiff_path, run);
      ExperimentalSettings settings;
      DataProcessingPtr processing;
      fillSettings(run, settings, processing);
      const std::size_t n = run.meta.idx.size();
      on_settings(n, settings);

      ScanBuffers buf;
      // ended also if a block fails to decode or the consumer throws
      const ProgressScope progress(logger, 0, static_cast<SignedSize>(n), "reading SCIEX .wiff");
      for (std::size_t scan_idx = 0; scan_idx < n; ++scan_idx)
      {
        MSSpectrum spec = buildSpectrum(run, scan_idx, processing, metadata_only, buf);
        on_spectrum(spec);
        logger.setProgress(static_cast<SignedSize>(scan_idx + 1));
      }
    }
  } // namespace

  SciexWiffFile::SciexWiffFile() = default;

  SciexWiffFile::~SciexWiffFile() = default;

  void SciexWiffFile::load(const std::string& wiff_path, MSExperiment& exp)
  {
    MSExperiment result;
    readRun(wiff_path, metadata_only_, *this,
            [&result](std::size_t n, const ExperimentalSettings& settings)
            {
              result.getExperimentalSettings() = settings;
              result.reserveSpaceSpectra(n);
            },
            [&result](MSSpectrum& spec) { result.addSpectrum(std::move(spec)); });
    result.updateRanges();
    exp = std::move(result);
  }

  void SciexWiffFile::transform(const std::string& wiff_path, Interfaces::IMSDataConsumer* consumer)
  {
    if (consumer == nullptr)
    {
      throw Exception::NullPointer(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION);
    }
    readRun(wiff_path, metadata_only_, *this,
            [consumer](std::size_t n, const ExperimentalSettings& settings)
            {
              consumer->setExpectedSize(n, 0);
              consumer->setExperimentalSettings(settings);
            },
            [consumer](MSSpectrum& spec) { consumer->consumeSpectrum(spec); });
  }

  bool SciexWiffFile::isWiff(const std::string& path) noexcept
  {
    try
    {
      static const std::string ext = ".wiff";
      if (path.size() <= ext.size()) return false;
      for (std::size_t k = 0; k < ext.size(); ++k)
      {
        char c = path[path.size() - ext.size() + k];
        if (c >= 'A' && c <= 'Z') c = static_cast<char>(c - 'A' + 'a');
        if (c != ext[k]) return false;
      }
      return Internal::CompoundFileReader::hasSignature(path);
    }
    catch (...)
    {
      return false;
    }
  }

  std::string SciexWiffFile::scanFilePath(const std::string& wiff_path)
  {
    return wiff_path + ".scan";
  }

  void SciexWiffFile::setMetadataOnly(bool metadata_only)
  {
    metadata_only_ = metadata_only;
  }

  bool SciexWiffFile::getMetadataOnly() const
  {
    return metadata_only_;
  }

} // namespace OpenMS

#endif // WITH_SCIEX_WIFF
