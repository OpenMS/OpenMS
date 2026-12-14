// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Aditya Sarna, Patrick Boschmann $
// --------------------------------------------------------------------------

#include <OpenMS/FORMAT/ImzMLFile.h>

#include <OpenMS/FORMAT/HANDLERS/ImzMLHandler.h>
#include <OpenMS/FORMAT/HANDLERS/ImzMLWriter.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/FORMAT/HANDLERS/ImzMLHandlerHelper.h>
#include <OpenMS/FORMAT/HANDLERS/XMLHandler.h>
#include <OpenMS/IMAGING/MSImagingExperiment.h>
#include <OpenMS/IMAGING/MSImagingGeometry.h>
#include <OpenMS/IMAGING/MSImagingKeys.h>
#include <OpenMS/SYSTEM/PathUtils.h>


#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <memory>
#include <optional>
#include <vector>

namespace OpenMS
{

namespace
{
  // Parse an imzML UUID string (with or without dashes) into 16 raw bytes.
  // Returns false if the string is not exactly 32 hex digits. Mirrors the
  // writer's ImzMLWriter::uuidStringToBytes_ so reader and writer agree on the
  // byte order written to / read from the .ibd header.
  bool uuidStringToBytes_(const std::string& uuid, unsigned char out[16])
  {
    std::string hex = uuid;
    // Strip the separators imzML UUIDs may carry: dashes and (some writers) { } braces.
    hex.erase(std::remove_if(hex.begin(), hex.end(),
                             [](char c) { return c == '-' || c == '{' || c == '}'; }),
              hex.end());
    if (hex.size() != 32) { return false; }
    for (int i = 0; i < 16; ++i)
    {
      const std::string byte_str = hex.substr(static_cast<std::string::size_type>(i) * 2, 2);
      char* end = nullptr;
      const unsigned long value = std::strtoul(byte_str.c_str(), &end, 16);
      if (end != byte_str.c_str() + byte_str.size() || value > 255) { return false; }
      out[i] = static_cast<unsigned char>(value);
    }
    return true;
  }

  std::string bytesToHex_(const unsigned char* bytes, size_t n)
  {
    static const char* digits = "0123456789abcdef";
    std::string s;
    s.reserve(n * 2);
    for (size_t i = 0; i < n; ++i)
    {
      s.push_back(digits[bytes[i] >> 4]);
      s.push_back(digits[bytes[i] & 0x0F]);
    }
    return s;
  }

  // imzML integrity check: the .ibd must begin with the 16-byte UUID declared in
  // the .imzML XML (IMS:1000080). A mismatch means the .imzML and .ibd do not
  // belong together (or the .ibd is truncated/corrupt) — reject loudly instead of
  // silently decoding garbage offsets. If the XML carries no (or an unparsable)
  // UUID we can only warn, since some non-conformant writers omit it.
  // Advisory imzML integrity check: the .ibd should begin with the 16-byte UUID declared
  // in the .imzML XML (IMS:1000080). A mismatch usually means the .imzML and .ibd do not
  // belong together. This is reported as a loud WARNING rather than a hard error so that
  // legacy / non-conformant datasets (e.g. an .ibd that stores array data from offset 0
  // with no UUID prefix) still load; callers who require strict conformance can inspect
  // the warning log.
  void verifyIbdUuid_(const std::string& ibd_path, const std::string& xml_uuid, const std::string& imzml_path)
  {
    unsigned char expected[16];
    if (xml_uuid.empty() || !uuidStringToBytes_(xml_uuid, expected))
    {
      OPENMS_LOG_WARN << "imzML: missing or invalid universally unique identifier "
                         "(IMS:1000080) in '" << imzml_path
                      << "'; cannot verify the companion .ibd UUID header." << std::endl;
      return;
    }
    std::FILE* f = PathUtils::fopen(ibd_path, "rb");
    if (f == nullptr)
    {
      OPENMS_LOG_WARN << "imzML: cannot open companion .ibd '" << ibd_path
                      << "' to verify its UUID header." << std::endl;
      return;
    }
    unsigned char actual[16];
    const size_t n = std::fread(actual, 1, sizeof(actual), f);
    std::fclose(f);
    if (n != sizeof(actual))
    {
      OPENMS_LOG_WARN << "imzML: companion .ibd '" << ibd_path
                      << "' is shorter than the 16-byte UUID header; skipping UUID verification."
                      << std::endl;
      return;
    }
    if (std::memcmp(expected, actual, sizeof(actual)) != 0)
    {
      OPENMS_LOG_WARN << "imzML: .ibd UUID header (" << bytesToHex_(actual, sizeof(actual))
                      << ") does not match the universally unique identifier declared in '"
                      << imzml_path << "' (" << bytesToHex_(expected, sizeof(expected))
                      << "); the .imzML and .ibd may not belong together." << std::endl;
      return;
    }
  }

  void attachImzMLMeta_(MSExperiment& exp, const ImzMLMeta& meta)
  {
    exp.setMetaValue("imzml:imaging_mode", meta.imaging_mode);
    exp.setMetaValue("imzml:ibd_path", meta.ibd_file_path);
    exp.setMetaValue("imzml:max_count_x", static_cast<UInt>(meta.max_count_x));
    exp.setMetaValue("imzml:max_count_y", static_cast<UInt>(meta.max_count_y));
    exp.setMetaValue("imzml:max_count_z", static_cast<UInt>(meta.max_count_z));
    if (meta.pixel_size_x > 0)
    {
      exp.setMetaValue("imzml:pixel_size_x", meta.pixel_size_x);
    }
    if (meta.pixel_size_y > 0)
    {
      exp.setMetaValue("imzml:pixel_size_y", meta.pixel_size_y);
    }
    if (meta.pixel_size_x > 0 || meta.pixel_size_y > 0)
    {
      exp.setMetaValue("imzml:pixel_size_unit", meta.pixel_size_unit);
    }
    if (meta.max_dim_x > 0)
    {
      exp.setMetaValue("imzml:max_dim_x", meta.max_dim_x);
    }
    if (meta.max_dim_y > 0)
    {
      exp.setMetaValue("imzml:max_dim_y", meta.max_dim_y);
    }
    if (!meta.uuid.empty())
    {
      exp.setMetaValue("imzml:uuid", meta.uuid);
    }
    if (!meta.ibd_sha1.empty())
    {
      exp.setMetaValue("imzml:ibd_sha1", meta.ibd_sha1);
    }
    if (!meta.ibd_md5.empty())
    {
      exp.setMetaValue("imzml:ibd_md5", meta.ibd_md5);
    }
    if (!meta.mz_data_type.empty())
    {
      exp.setMetaValue("imzml:mz_data_type", meta.mz_data_type);
    }
    if (!meta.int_data_type.empty())
    {
      exp.setMetaValue("imzml:int_data_type", meta.int_data_type);
    }
    if (!meta.scan_pattern.empty())
    {
      exp.setMetaValue("imzml:scan_pattern", meta.scan_pattern);
    }
    if (!meta.scan_direction.empty())
    {
      exp.setMetaValue("imzml:scan_direction", meta.scan_direction);
    }
    if (!meta.line_scan_direction.empty())
    {
      exp.setMetaValue("imzml:line_scan_direction", meta.line_scan_direction);
    }
    if (!meta.polarity.empty())
    {
      exp.setMetaValue("imzml:polarity", meta.polarity);
    }
  }

} // namespace

ImzMLFile::ImzMLFile() :
  Internal::XMLFile("/SCHEMAS/mzML_1_10.xsd", "1.1.0")
{
}

PeakFileOptions& ImzMLFile::getOptions()             { return options_; }
const PeakFileOptions& ImzMLFile::getOptions() const { return options_; }
void ImzMLFile::setOptions(const PeakFileOptions& o) { options_ = o; }

void ImzMLFile::load(const std::string& filename, MSImagingExperiment& exp)
{
  // imzML is a mass spectrometry imaging format, so MSImagingExperiment is the
  // canonical in-memory target (cf. BrukerTimsImagingFile). Decode the spectra into a
  // plain MSExperiment, derive the pixel geometry, and hand both to the imaging model.
  // Callers that only need the flat spectra can use exp.getMSExperiment() afterwards.
  MSExperiment ms_exp;
  ms_exp.reset();
  ImzMLMeta meta;
  std::vector<ImzMLSpectrumIndex> index;
  // keep_filtered: every spectrum of the file is kept, so the spectrum index is the position
  // in the file; a spectrum the options filter is empty and carries filtered_by_load_option
  loadImpl_(filename, nullptr, ms_exp, &meta, &index, false, "", true);

  // Build the geometry directly from the parsed per-spectrum index (the source of truth),
  // not by reading coordinate_x/y MetaValues back off the spectra. index[i] corresponds to
  // spectrum i in ms_exp (both driven by the same delivery order).
  std::vector<CoordinateRecord> records;
  records.reserve(index.size());
  for (Size i = 0; i < index.size(); ++i)
  {
    const ImzMLSpectrumIndex& e = index[i];
    // the handler rejects a coordinate above INT_MAX, so the casts keep the value
    records.push_back({FileCoord{static_cast<Int>(e.x), static_cast<Int>(e.y), static_cast<Int>(e.z)},
                       SpectrumIndex(i),
                       ms_exp[i].metaValueExists(MSImagingKeys::FILTERED_BY_LOAD_OPTION)});
  }
  if (!records.empty()
      && std::all_of(records.begin(), records.end(), [](const CoordinateRecord& r) { return r.filtered; }))
  {
    OPENMS_LOG_WARN << "imzML: the load options emptied all " << records.size() << " spectra of '" << filename
                    << "', so the imaging experiment has no pixels." << std::endl;
  }
  MSImagingGeometry geometry = MSImagingGeometry::fromCoordinates(
    records, BuildOptions{PixelSize{meta.pixel_size_x, meta.pixel_size_y, meta.pixel_size_unit}});

  exp = MSImagingExperiment(std::move(ms_exp), std::move(geometry));
}

void ImzMLFile::load(const std::string& filename, Interfaces::IMSDataConsumer& consumer)
{
  MSExperiment meta_only;
  loadImpl_(filename, &consumer, meta_only, nullptr, nullptr, false);
}

void ImzMLFile::loadSpectraIndex(const std::string& filename, ImzMLMeta& meta, std::vector<ImzMLSpectrumIndex>& index,
                                 MSExperiment& spectra, const std::string& ibd_path, bool keep_filtered)
{
  spectra.reset();
  loadImpl_(filename, nullptr, spectra, &meta, &index, true, ibd_path, keep_filtered);
}

bool ImzMLFile::isValid(const std::string& filename, std::ostream& os)
{
  return Internal::XMLFile::isValid(filename, os);
}

void ImzMLFile::store(const std::string& filename, const MSExperiment& exp) const
{
  Internal::ImzMLWriter::store(filename, exp, options_, const_cast<ImzMLFile&>(*this));
}

void ImzMLFile::store(const std::string& filename, const MSImagingExperiment& exp) const
{
  // Geometry-driven store: the MSImagingGeometry is the source of truth for pixel
  // coordinates and pixel size, so this works for any MSImagingExperiment — including
  // ones built without coordinate_x/y MetaValues (e.g. an experiment built by hand, whose spectra
  // carry no coordinate keys). We synthesize
  // those MetaValues from the geometry onto a copy of the experiment and reuse the writer.
  const MSImagingGeometry& geom = exp.getGeometry();
  MSExperiment out = exp.getMSExperiment();

  for (const MSImagingGeometry::Pixel& px : geom.getPixels())
  {
    if (px.spectrum_index.value() >= out.getNrSpectra())
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
        "imaging geometry references a spectrum index outside the experiment",
        OpenMS::StringConversions::toString(px.spectrum_index.value()));
    }
    MSSpectrum& s = out[px.spectrum_index.value()];
    const FileCoord c = geom.toFile(PixelCoord{px.x, px.y}); // the file coordinate the pixel was loaded from
    s.setMetaValue(MSImagingKeys::COORDINATE_X, c.x);
    s.setMetaValue(MSImagingKeys::COORDINATE_Y, c.y);
    s.setMetaValue(MSImagingKeys::COORDINATE_Z, c.z);
  }

  // A spectrum emptied by a load option is not written (it has no peaks, and today's loader
  // would have removed it). After the coordinates: the geometry addresses spectra by their
  // index before this erase.
  std::vector<MSSpectrum>& spectra = out.getSpectra();
  spectra.erase(std::remove_if(spectra.begin(), spectra.end(),
                               [](const MSSpectrum& s) { return s.metaValueExists(MSImagingKeys::FILTERED_BY_LOAD_OPTION); }),
                spectra.end());
  // the spectra that the store options exclude are not written: they take no part in the shift
  // and the range check below (the writer applies the same options again, which changes nothing)
  Internal::ImzMLWriter::applyStoreOptions(out, options_);
  // the writer writes a spectrum with coordinate_x/y and without coordinate_z on plane 1
  for (MSSpectrum& s : spectra)
  {
    if (s.metaValueExists(MSImagingKeys::COORDINATE_X) && s.metaValueExists(MSImagingKeys::COORDINATE_Y)
        && !s.metaValueExists(MSImagingKeys::COORDINATE_Z))
    {
      s.setMetaValue(MSImagingKeys::COORDINATE_Z, 1);
    }
  }

  // imzML coordinates start at 1 and the writer rejects smaller ones: per axis, if the smallest
  // coordinate of the written spectra is below 1 (e.g. Bruker data with zero-based positions),
  // shift every coordinate of that axis so that the smallest becomes 1. The writer takes
  // coordinates from 1 to INT_MAX: every axis, shifted or not, is checked against INT_MAX before
  // anything is written. A coordinate MetaValue is an Int64 (a spectrum without a pixel keeps its
  // own); a non-integer one throws ConversionError here.
  for (const char* key : {MSImagingKeys::COORDINATE_X, MSImagingKeys::COORDINATE_Y, MSImagingKeys::COORDINATE_Z})
  {
    std::optional<Int64> min_coord;
    Int64 max_coord = 0;
    for (const MSSpectrum& s : spectra)
    {
      if (s.metaValueExists(key))
      {
        const Int64 v = static_cast<Int64>(s.getMetaValue(key));
        max_coord = min_coord ? std::max(max_coord, v) : v;
        min_coord = min_coord ? std::min(*min_coord, v) : v;
      }
    }
    if (!min_coord)
    {
      continue;
    }
    // In UInt64 the shift 1 - min_coord and the extent max_coord - min_coord cannot overflow. The written
    // coordinates run from 1 to extent + 1 on a shifted axis, up to max_coord on another one.
    const bool shifted = *min_coord < 1;
    const UInt64 shift = shifted ? UInt64{1} - static_cast<UInt64>(*min_coord) : 0;
    const UInt64 extent = static_cast<UInt64>(max_coord) - static_cast<UInt64>(*min_coord);
    if (shifted ? extent >= static_cast<UInt64>(std::numeric_limits<Int>::max())
                : max_coord > std::numeric_limits<Int>::max())
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
        std::string("imzML export: ") + key + (shifted ? " shifted to start at 1" : "")
          + " exceeds the largest imzML coordinate " + StringConversions::toString(std::numeric_limits<Int>::max()),
        "smallest " + StringConversions::toString(*min_coord) + ", largest " + StringConversions::toString(max_coord)
          + (shifted ? ", shift " + StringConversions::toString(shift) : ""));
    }
    if (shifted)
    {
      for (MSSpectrum& s : spectra)
      {
        if (s.metaValueExists(key))
        {
          // v - min_coord is at most extent, below INT_MAX: neither the difference nor the cast overflows
          s.setMetaValue(key, static_cast<Int>(static_cast<Int64>(s.getMetaValue(key)) - *min_coord + 1));
        }
      }
    }
  }

  // the copied experiment may carry pixel size MetaValues of a previous load; only the geometry counts
  for (const char* key : {"imzml:pixel_size_x", "imzml:pixel_size_y", "imzml:pixel_size_unit",
                          "imzml:max_dim_x", "imzml:max_dim_y"})
  {
    out.removeMetaValue(key);
  }
  if (geom.getWidth() > 0)  { out.setMetaValue("imzml:max_count_x", static_cast<UInt>(geom.getWidth())); }
  if (geom.getHeight() > 0) { out.setMetaValue("imzml:max_count_y", static_cast<UInt>(geom.getHeight())); }
  if (geom.getPixelSizeX() > 0) { out.setMetaValue("imzml:pixel_size_x", geom.getPixelSizeX()); }
  if (geom.getPixelSizeY() > 0) { out.setMetaValue("imzml:pixel_size_y", geom.getPixelSizeY()); }
  if (geom.getPixelSizeX() > 0 || geom.getPixelSizeY() > 0)
  {
    out.setMetaValue("imzml:pixel_size_unit", geom.getPixelSizeUnit());
  }

  store(filename, out);
}

void ImzMLFile::loadImpl_(const std::string& filename,
                          Interfaces::IMSDataConsumer* consumer,
                          MSExperiment& meta_exp,
                          ImzMLMeta* out_meta,
                          std::vector<ImzMLSpectrumIndex>* out_index,
                          bool index_only,
                          const std::string& ibd_path_override,
                          bool keep_filtered)
{

  PeakMap& peak_map = static_cast<PeakMap&>(meta_exp);
  ProgressLogger logger;
  logger.setLogType(getLogType());

  Internal::ImzMLHandler handler(peak_map, filename, logger);

  PeakFileOptions handler_opts = options_;
  // Metadata only: MzMLHandler would stop at <spectrumList>, but an imaging dataset needs
  // every spectrum's metadata and coordinates. Parse them all, without peaks or .ibd reads.
  // The early stop is switched off on every path, so loadSpectraIndex() cannot return empty.
  // setFillData(false) asks for no peaks as well (as for MzMLFile and FileHandler).
  const bool metadata_only = !index_only && (options_.getMetadataOnly() || !options_.getFillData());
  handler_opts.setMetadataOnly(false);
  // MzMLHandler's fill step runs on every path. It reads no peak data: the inline <binary> of an
  // external array is an empty placeholder (peaks come from the .ibd, see connectDecodeConsumer),
  // and without .ibd decoding ImzMLHandler also drops inline payloads.
  // It copies the binaryDataArray MetaValues and creates the (empty) aux arrays, so all paths
  // return the same metadata.
  handler_opts.setFillData(true);
  if (keep_filtered)
  {
    // Stable-index rule: parse every spectrum. The consumer decides per spectrum with the
    // caller's options_ (ImzMLSpectrumRules::isFiltered) and delivers a filtered one empty.
    handler_opts.clearMSLevels();
    handler_opts.setRTRange(DRange<1>()); // an empty range clears the flag
    handler_opts.clearPrecursorMZRange();
  }
  handler.setOptions(handler_opts);

  // Spectra go into meta_exp for an in-memory load and for index-only (the spectrum metadata
  // that loadSpectraIndex() returns); a streaming load hands them only to the consumer.
  const bool append_to_map = consumer == nullptr;

  handler.connectDecodeConsumer(consumer, append_to_map, !index_only && !metadata_only,
                                keep_filtered ? &options_ : nullptr);

  // Honor a caller-supplied .ibd path (e.g. ImzMLSpectrumDecoder::open(imzml, options, ibd_override))
  // so the index load AND the UUID integrity check target the file we will actually read from,
  // not an inferred sibling that may be missing or stale.
  // The .ibd is required on every path, also for metadata only: an imzML without it is malformed.
  const std::string ibd_path = ibd_path_override.empty() ? inferIbdPath_(filename) : ibd_path_override;
  handler.openIBD(ibd_path);
  handler.getImzMLMeta().ibd_file_path = ibd_path;

  try
  {
    // imzML historically used namespace-aware parsing, unlike generic XML readers.
    parse_(filename, &handler, true);
  }
  catch (const Exception::BaseException&)
  {
    throw;
  }
  catch (const std::exception& e)
  {
    throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, e.what());
  }

  // The XML UUID (IMS:1000080) is only known after parsing; verify it against the
  // 16-byte header of the companion .ibd now. Covers every read path: the in-memory
  // loads, metadata only and ImzMLSpectrumDecoder (its open() routes through
  // loadSpectraIndex() -> loadImpl_()).
  verifyIbdUuid_(ibd_path, handler.getImzMLMeta().uuid, filename);

  // IMS:1000046: without an explicit pixel size y, pixel size x also describes y
  ImzMLMeta& meta = handler.getImzMLMeta();
  if (meta.pixel_size_x > 0 && !handler.hasPixelSizeY())
  {
    meta.pixel_size_y = meta.pixel_size_x;
  }

  if (out_meta)
  {
    *out_meta = handler.getImzMLMeta();
  }
  if (out_index)
  {
    *out_index = handler.getIndex();
  }

  attachImzMLMeta_(meta_exp, handler.getImzMLMeta());
}

std::string ImzMLFile::inferIbdPath_(const std::string& imzml_path)
{
  std::string p = imzml_path;
  std::string lower = p;
  StringUtils::toLower(lower);

  if (StringUtils::hasSuffix(lower, ".imzml"))
    return p.substr(0, p.size() - 6) + ".ibd";

  return p + ".ibd";
}

} // namespace OpenMS
