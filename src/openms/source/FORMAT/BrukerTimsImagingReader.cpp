// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Patrick Boschmann $
// --------------------------------------------------------------------------

#include <OpenMS/config.h>

#ifdef WITH_OPENTIMS

#include <OpenMS/FORMAT/BrukerTimsImagingReader.h>

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/FORMAT/BrukerTimsFrameIO.h>
#include <OpenMS/IMAGING/MSImagingKeys.h>
#include <OpenMS/SYSTEM/File.h>
#include <OpenMS/SYSTEM/PathUtils.h>

#include <filesystem>
#include <optional>
#include <unordered_map>

namespace OpenMS
{

using Internal::BrukerFrameSource;

namespace
{
  /**
    Throws Exception::InvalidParameter for every option of the rejected list (class description of BrukerTimsImagingReader)
    that is not at its default. Every field of BrukerTimsFile::Config and BrukerTimsImagingFile::Config is in one of the
    three lists of the class description: a new field must be added to one of them, and here if it is rejected.
  */
  void rejectOptions(const BrukerTimsFile::Config& config)
  {
    const BrukerTimsFile::Config defaults;
    std::string names;
    const auto check = [&names](bool set, const char* name) { if (set) names += (names.empty() ? "" : ", ") + std::string(name); };
    check(config.calibrate != defaults.calibrate, "calibrate");
    check(config.calibration_tolerance != defaults.calibration_tolerance, "calibration_tolerance");
    check(config.rt_selects_spectra != defaults.rt_selects_spectra, "rt_selects_spectra");
    check(config.ms1_centroid_algo != defaults.ms1_centroid_algo, "ms1_centroid_algo");
    check(config.ms2_centroid_algo != defaults.ms2_centroid_algo, "ms2_centroid_algo");
    check(config.ms1_centroid_mz_ppm != defaults.ms1_centroid_mz_ppm, "ms1_centroid_mz_ppm");
    check(config.ms1_centroid_im_pct != defaults.ms1_centroid_im_pct, "ms1_centroid_im_pct");
    check(config.ms1_centroid_max_peaks != defaults.ms1_centroid_max_peaks, "ms1_centroid_max_peaks");
    check(config.ms2_centroid_mz_ppm != defaults.ms2_centroid_mz_ppm, "ms2_centroid_mz_ppm");
    check(config.centroid_valley_factor != defaults.centroid_valley_factor, "centroid_valley_factor");
    check(config.ms1_centroid_min_hill_length != defaults.ms1_centroid_min_hill_length, "ms1_centroid_min_hill_length");
    check(config.ms2_centroid_min_hill_length != defaults.ms2_centroid_min_hill_length, "ms2_centroid_min_hill_length");
    check(config.centroid_max_scan_gap != defaults.centroid_max_scan_gap, "centroid_max_scan_gap");
    check(config.dia_ms2_centroid != defaults.dia_ms2_centroid, "dia_ms2_centroid");
    check(config.expose_hill_bounds != defaults.expose_hill_bounds, "expose_hill_bounds");
    check(config.isotopic_prefilter != defaults.isotopic_prefilter, "isotopic_prefilter");
    check(config.isotopic_prefilter_tol_ppm != defaults.isotopic_prefilter_tol_ppm, "isotopic_prefilter_tol_ppm");
    check(config.ms1_n_neighbors != defaults.ms1_n_neighbors, "ms1_n_neighbors");
    check(config.dia_ms2_n_neighbors != defaults.dia_ms2_n_neighbors, "dia_ms2_n_neighbors");
    check(config.ms1_max_rt_distance_sec != defaults.ms1_max_rt_distance_sec, "ms1_max_rt_distance_sec");
    check(config.ms1_min_support != defaults.ms1_min_support, "ms1_min_support");
    check(config.dia_ms2_min_support != defaults.dia_ms2_min_support, "dia_ms2_min_support");
    if (names.empty()) return;
    throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
      "BrukerTimsImagingReader does not apply these BrukerTimsFile options: " + names + ". Leave them at their defaults, "
      "or load the data with BrukerTimsImagingFile");
  }
} // namespace

/// The state of a reader; immutable after construction and read by several threads at once.
struct BrukerTimsImagingReader::Impl
{
  Impl(const std::string& path, const BrukerTimsImagingFile::Config& config) :
    source(check(path, config), innerConfig(config), [&](const std::string& d_path) { checkUnpacked(path, d_path, config); }),
    coords(source.frameCount())
  {
    // read from source.dPath(), the directory a '.d.zip' archive was unpacked into, so that these reads extract nothing
    // (with strict_imaging_only, check() extracted the analysis database once before the unpacking)
    const std::vector<BrukerTimsImagingFile::MaldiPixel> rows = BrukerTimsImagingFile::readMaldiFrameInfo(source.dPath());
    pixel_size = BrukerTimsImagingFile::readPixelSize(source.dPath());
    std::unordered_map<Int, Size> frame_to_index;
    frame_to_index.reserve(source.frameCount());
    for (Size k = 0; k < source.frameCount(); ++k)
    {
      frame_to_index[source.frame(k).id] = k;
    }
    // as BrukerTimsImagingFile::load(): one record per row whose frame exists, in frame order
    records.reserve(rows.size());
    Size missing = 0;
    for (const BrukerTimsImagingFile::MaldiPixel& row : rows)
    {
      const auto it = frame_to_index.find(row.frame_id);
      if (it == frame_to_index.end())
      {
        ++missing;
        continue;
      }
      const FileCoord coord {row.x, row.y, row.z};
      coords[it->second] = coord;
      records.push_back({coord, SpectrumIndex(it->second), !source.frame(it->second).in_range});
    }
    if (missing > 0)
    {
      OPENMS_LOG_WARN << "BrukerTimsImagingReader: left out " << missing
                      << " MaldiFrameInfo row(s) whose frame is not in the Frames table." << std::endl;
    }
  }

  /// Whether @p path is a '.d.zip' archive (as BrukerTimsFile::unpack_() decides)
  static bool isArchive(const std::string& path)
  {
    return ! File::isDirectory(path) && StringUtils::hasSuffix(StringUtils::toLowered(path), ".zip");
  }

  /**
    The checks of BrukerTimsImagingFile::load() on the directory @p d_path that the '.d.zip' archive @p path was unpacked
    into, which the source runs before it opens the data: no analysis database of the detected format, and with
    @p strict_imaging_only a run that is not MALDI imaging, with the errors and texts of load().
  */
  static void checkUnpacked(const std::string& path, const std::string& d_path, const BrukerTimsImagingFile::Config& config)
  {
    if (! File::exists(d_path + (BrukerTimsFile::detectFormat(d_path) == BrukerTimsFile::DataFormat::TSF ? "/analysis.tsf" : "/analysis.tdf")))
    {
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, path,
                                  "ZIP archive does not contain a .d directory with analysis.tdf or analysis.tsf");
    }
    if (config.strict_imaging_only && ! BrukerTimsImagingFile::isImagingDataset(d_path))
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                    "Not a MALDI imaging dataset (MaldiApplicationType != 'Imaging')", path);
    }
  }

  /**
    The checks of BrukerTimsImagingFile::load() before it reads frames, in its order, and the rejected options; returns
    @p path. For a '.d.zip' archive, the list of entries is read once here, and BAF data and a list that cannot be read
    are reported as load() reports them, and with @p strict_imaging_only its analysis database is extracted to reject a run
    that is not MALDI imaging; the source unpacks the archive and runs checkUnpacked() before it opens the data.
  */
  static const std::string& check(const std::string& path, const BrukerTimsImagingFile::Config& config)
  {
    std::error_code ec; // a path that cannot be looked at is not readable either
    if (! std::filesystem::exists(to_path(path), ec))
    {
      throw Exception::FileNotReadable(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, path);
    }
    const bool archive = isArchive(path);
    if (archive)
    {
      const BrukerTimsFile::DataFormat format = BrukerTimsFile::detectFormat(path);
      if (format == BrukerTimsFile::DataFormat::BAF) BrukerTimsFile::checkDataFormat(path); // throws
      if (format == BrukerTimsFile::DataFormat::UNREADABLE_ARCHIVE)
      {
        // the error and text of load() for an archive whose list of entries cannot be read
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, path,
                                    "ZIP archive does not contain a .d directory with analysis.tdf or analysis.tsf");
      }
    }
    else
    {
      BrukerTimsFile::checkDataFormat(path);
    }
    rejectOptions(config.inner_config);
    if (config.strict_imaging_only && archive)
    {
      // before the source unpacks the whole archive. A database that SQLite cannot read is rejected as by load(); one that
      // is missing or cannot be extracted is left to the source and checkUnpacked(), which report it
      std::string application_type = "Imaging";
      try
      {
        application_type = BrukerTimsImagingFile::readGlobalMetadataValue(path, "MaldiApplicationType");
      }
      catch (const Exception::IllegalArgument&) { application_type.clear(); } // thrown here only for an SQLite error (SqliteConnector.cpp)
      catch (...) {}
      if (application_type != "Imaging")
      {
        throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                      "Not a MALDI imaging dataset (MaldiApplicationType != 'Imaging')", path);
      }
    }
    if (config.strict_imaging_only && ! archive && ! BrukerTimsImagingFile::isImagingDataset(path))
    {
      // no analysis database at all; a file that cannot be looked at may hold a database
      if (! std::filesystem::exists(to_path(path + "/analysis.tdf"), ec) && ! ec
          && ! std::filesystem::exists(to_path(path + "/analysis.tsf"), ec) && ! ec)
      {
        throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                      "No analysis.tdf or analysis.tsf in the path, so it is not Bruker timsTOF data", path);
      }
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                    "Not a MALDI imaging dataset (MaldiApplicationType != 'Imaging')", path);
    }
    return path;
  }

  /// The inner configuration with the values that BrukerTimsImagingFile::load() forces
  static BrukerTimsFile::Config innerConfig(const BrukerTimsImagingFile::Config& config)
  {
    BrukerTimsFile::Config inner = config.inner_config;
    inner.export_mode = BrukerTimsFile::Config::ExportMode::FRAME;
    inner.load_ms1 = true;
    inner.load_ms2 = true;
    return inner;
  }

  const BrukerFrameSource source;
  PixelSize pixel_size;                         ///< set in the constructor, read only afterwards
  std::vector<std::optional<FileCoord>> coords; ///< per frame: its MaldiFrameInfo position; filled in the constructor
  std::vector<CoordinateRecord> records;        ///< filled in the constructor, read only afterwards
};

namespace
{
  /// Reads frame @p i of @p source into @p out with @p state, and sets the metadata of BrukerTimsImagingFile::load()
  void readSpectrum(const BrukerFrameSource& source, const std::vector<std::optional<FileCoord>>& coords, Size i, bool with_mobility,
                    BrukerFrameSource::State& state, MSSpectrum& out)
  {
    source.read(i, with_mobility, state, out);
    // as BrukerTimsImagingFile::load(): the frame time is the acquisition time of the pixel, not a retention time
    const BrukerFrameSource::FrameInfo& frame = source.frame(i);
    out.setRT(-1.0);
    if (frame.time >= 0.0) out.setMetaValue(MSImagingKeys::SCAN_START_TIME, frame.time);
    if (coords[i])
    {
      out.setMetaValue(MSImagingKeys::COORDINATE_X, coords[i]->x);
      out.setMetaValue(MSImagingKeys::COORDINATE_Y, coords[i]->y);
      out.setMetaValue(MSImagingKeys::COORDINATE_Z, coords[i]->z);
    }
    if (! frame.in_range) out.setMetaValue(MSImagingKeys::FILTERED_BY_LOAD_OPTION, true);
  }

  /// A cursor backend: one state of the frame source (decompression context and buffers, or a stream on analysis.tsf_bin)
  /// and one spectrum buffer.
  class BrukerBackend final : public SpectrumCursor::Backend
  {
  public:
    BrukerBackend(const BrukerFrameSource& source, const std::vector<std::optional<FileCoord>>& coords, bool with_mobility) :
      source_(source), coords_(coords), with_mobility_(with_mobility), state_(source.makeState())
    {
    }

    const MSSpectrum& read(SpectrumIndex k) override
    {
      readSpectrum(source_, coords_, k.value(), with_mobility_, *state_, spectrum_);
      return spectrum_;
    }

  private:
    const BrukerFrameSource& source_;
    const std::vector<std::optional<FileCoord>>& coords_;
    const bool with_mobility_;
    const std::shared_ptr<BrukerFrameSource::State> state_;
    MSSpectrum spectrum_;
  };
} // namespace

BrukerTimsImagingReader::BrukerTimsImagingReader(const std::string& path, const BrukerTimsImagingFile::Config& config) :
  impl_(std::make_unique<const Impl>(path, config))
{
}

BrukerTimsImagingReader::~BrukerTimsImagingReader() = default;

Size BrukerTimsImagingReader::getNrSpectra() const
{
  return impl_->source.frameCount();
}

std::vector<CoordinateRecord> BrukerTimsImagingReader::getCoordinates() const
{
  return impl_->records;
}

PixelSize BrukerTimsImagingReader::getPixelSize() const
{
  return impl_->pixel_size;
}

const ExperimentalSettings& BrukerTimsImagingReader::getExperimentalSettings() const
{
  return impl_->source.settings();
}

MSSpectrum BrukerTimsImagingReader::getSpectrum_(SpectrumIndex k) const
{
  // the spectrum of a Full backend's read() (the default of IMSImagingReader), read into the result: no backend to copy from
  MSSpectrum spectrum;
  readSpectrum(impl_->source, impl_->coords, k.value(), true, *impl_->source.makeState(), spectrum);
  return spectrum;
}

std::unique_ptr<SpectrumCursor::Backend> BrukerTimsImagingReader::makeCursorBackend(SpectrumContent content) const
{
  const bool with_mobility = (content & SpectrumContent::IonMobility) == SpectrumContent::IonMobility;
  return std::make_unique<BrukerBackend>(impl_->source, impl_->coords, with_mobility);
}

} // namespace OpenMS

#endif // WITH_OPENTIMS
