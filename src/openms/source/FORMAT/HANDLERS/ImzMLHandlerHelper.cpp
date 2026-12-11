// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Aditya Sarna $
// --------------------------------------------------------------------------

#include <OpenMS/FORMAT/HANDLERS/ImzMLHandlerHelper.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/CONCEPT/Types.h>
#include <OpenMS/FORMAT/OPTIONS/PeakFileOptions.h>
#include <OpenMS/IMAGING/MSImagingKeys.h>
#include <OpenMS/IONMOBILITY/IMTypes.h>
#include <OpenMS/KERNEL/MSSpectrum.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <string_view>
#include <utility>

#ifndef OPENMS_IS_BIG_ENDIAN
#if defined(OPENMS_BIG_ENDIAN)
#define OPENMS_IS_BIG_ENDIAN 1
#else
#define OPENMS_IS_BIG_ENDIAN 0
#endif
#endif

namespace OpenMS
{

namespace
{
  void throwReadError_(const std::string& ibd_path, const std::string& detail)
  {
    throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, ibd_path, detail);
  }

  /// Guard against malformed imzML metadata requesting huge vector allocations.
  static constexpr uint64_t MAX_IBD_ARRAY_ELEMENTS = 100'000'000ULL;

  void validateCount_(const uint64_t count, const std::string& ibd_path, const char* context)
  {
    if (count > MAX_IBD_ARRAY_ELEMENTS)
    {
      throwReadError_(ibd_path,
                      std::string(context) + ": element count " + OpenMS::StringConversions::toString(count) + " exceeds limit of "
                      + OpenMS::StringConversions::toString(MAX_IBD_ARRAY_ELEMENTS));
    }
    if (count > static_cast<uint64_t>(std::numeric_limits<Size>::max()))
    {
      throwReadError_(ibd_path, std::string(context) + ": element count exceeds platform limit");
    }
  }

  void seekIbd_(FILE* ibd, const uint64_t offset, const std::string& ibd_path, const char* context)
  {
#ifdef WIN32
    if (offset > static_cast<uint64_t>(std::numeric_limits<int64_t>::max()))
    {
      throwReadError_(ibd_path,
                      std::string(context) + ": byte offset " + OpenMS::StringConversions::toString(offset) + " exceeds platform seek limit");
    }
    if (_fseeki64(ibd, static_cast<int64_t>(offset), SEEK_SET) != 0)
#else
    if (offset > static_cast<uint64_t>(std::numeric_limits<off_t>::max()))
    {
      throwReadError_(ibd_path,
                      std::string(context) + ": byte offset " + OpenMS::StringConversions::toString(offset) + " exceeds platform seek limit");
    }
    if (fseeko(ibd, static_cast<off_t>(offset), SEEK_SET) != 0)
#endif
    {
      throwReadError_(ibd_path, std::string(context) + ": failed to seek in .ibd");
    }
  }

  inline uint32_t swapU32_(const uint32_t v)
  {
    return ((v & 0x000000ffU) << 24) | ((v & 0x0000ff00U) << 8) | ((v & 0x00ff0000U) >> 8)
           | ((v & 0xff000000U) >> 24);
  }

  inline uint64_t swapU64_(const uint64_t v)
  {
    return ((v >> 56) & 0x00000000000000FFULL) | ((v >> 40) & 0x000000000000FF00ULL)
           | ((v >> 24) & 0x0000000000FF0000ULL) | ((v >> 8) & 0x00000000FF000000ULL)
           | ((v << 8) & 0x000000FF00000000ULL) | ((v << 24) & 0x0000FF0000000000ULL)
           | ((v << 40) & 0x00FF000000000000ULL) | ((v << 56) & 0xFF00000000000000ULL);
  }

  /// imzML .ibd arrays are little-endian (imzML 1.1.0); byte-swap on big-endian hosts.
  template<typename T>
  void decodeLittleEndian_([[maybe_unused]] T* data, [[maybe_unused]] const Size count)
  {
#if OPENMS_IS_BIG_ENDIAN
    if constexpr (sizeof(T) == 4)
    {
      auto* raw = reinterpret_cast<uint32_t*>(data);
      for (Size i = 0; i < count; ++i)
      {
        raw[i] = swapU32_(raw[i]);
      }
    }
    else if constexpr (sizeof(T) == 8)
    {
      auto* raw = reinterpret_cast<uint64_t*>(data);
      for (Size i = 0; i < count; ++i)
      {
        raw[i] = swapU64_(raw[i]);
      }
    }
#endif
  }
} // namespace

void ImzMLBinaryIO::readMzArray(FILE* ibd,
                                const uint64_t offset,
                                const uint64_t count,
                                const ImzMLSpectrumIndex::DataType dt,
                                std::vector<double>& out,
                                const std::string& ibd_path)
{
  out.clear();
  if (!ibd || count == 0)
  {
    return;
  }

  validateCount_(count, ibd_path, "m/z array");

  seekIbd_(ibd, offset, ibd_path, "m/z array");

  out.resize(count);

  switch (dt)
  {
    case ImzMLSpectrumIndex::DataType::FLOAT32:
    {
      std::vector<float> tmp(count);
      if (fread(tmp.data(), 4, count, ibd) != count)
      {
        throwReadError_(ibd_path, "failed to read float32 m/z array from .ibd");
      }
      decodeLittleEndian_(tmp.data(), count);
      for (Size i = 0; i < count; ++i)
      {
        out[i] = tmp[i];
      }
      break;
    }
    case ImzMLSpectrumIndex::DataType::FLOAT64:
      if (fread(out.data(), 8, count, ibd) != count)
      {
        throwReadError_(ibd_path, "failed to read float64 m/z array from .ibd");
      }
      decodeLittleEndian_(out.data(), count);
      break;
    case ImzMLSpectrumIndex::DataType::INT32:
    {
      std::vector<int32_t> tmp(count);
      if (fread(tmp.data(), 4, count, ibd) != count)
      {
        throwReadError_(ibd_path, "failed to read int32 m/z array from .ibd");
      }
      decodeLittleEndian_(tmp.data(), count);
      for (Size i = 0; i < count; ++i)
      {
        out[i] = tmp[i];
      }
      break;
    }
    case ImzMLSpectrumIndex::DataType::INT64:
    {
      std::vector<int64_t> tmp(count);
      if (fread(tmp.data(), 8, count, ibd) != count)
      {
        throwReadError_(ibd_path, "failed to read int64 m/z array from .ibd");
      }
      decodeLittleEndian_(tmp.data(), count);
      for (Size i = 0; i < count; ++i)
      {
        out[i] = static_cast<double>(tmp[i]);
      }
      break;
    }
    default:
      throwReadError_(ibd_path, "unsupported m/z array data type in .ibd");
  }
}

namespace
{
  /// Shared float-typed .ibd array reader. @p context names the array in error messages.
  void readFloatVector_(FILE* ibd,
                        const uint64_t offset,
                        const uint64_t count,
                        const ImzMLSpectrumIndex::DataType dt,
                        std::vector<float>& out,
                        const std::string& ibd_path,
                        const std::string& context)
  {
    out.clear();
    if (!ibd || count == 0)
    {
      return;
    }

    validateCount_(count, ibd_path, context.c_str());

    seekIbd_(ibd, offset, ibd_path, context.c_str());

    out.resize(count);

    switch (dt)
    {
      case ImzMLSpectrumIndex::DataType::FLOAT32:
        if (fread(out.data(), 4, count, ibd) != count)
        {
          throwReadError_(ibd_path, "failed to read float32 " + context + " from .ibd");
        }
        decodeLittleEndian_(out.data(), count);
        break;
      case ImzMLSpectrumIndex::DataType::FLOAT64:
      {
        std::vector<double> tmp(count);
        if (fread(tmp.data(), 8, count, ibd) != count)
        {
          throwReadError_(ibd_path, "failed to read float64 " + context + " from .ibd");
        }
        decodeLittleEndian_(tmp.data(), count);
        for (Size i = 0; i < count; ++i)
        {
          out[i] = static_cast<float>(tmp[i]);
        }
        break;
      }
      case ImzMLSpectrumIndex::DataType::INT32:
      {
        std::vector<int32_t> tmp(count);
        if (fread(tmp.data(), 4, count, ibd) != count)
        {
          throwReadError_(ibd_path, "failed to read int32 " + context + " from .ibd");
        }
        decodeLittleEndian_(tmp.data(), count);
        for (Size i = 0; i < count; ++i)
        {
          out[i] = static_cast<float>(tmp[i]);
        }
        break;
      }
      case ImzMLSpectrumIndex::DataType::INT64:
      {
        std::vector<int64_t> tmp(count);
        if (fread(tmp.data(), 8, count, ibd) != count)
        {
          throwReadError_(ibd_path, "failed to read int64 " + context + " from .ibd");
        }
        decodeLittleEndian_(tmp.data(), count);
        for (Size i = 0; i < count; ++i)
        {
          out[i] = static_cast<float>(tmp[i]);
        }
        break;
      }
      default:
        throwReadError_(ibd_path, "unsupported " + context + " data type in .ibd");
    }
  }
} // namespace

void ImzMLBinaryIO::readIntArray(FILE* ibd,
                                 const uint64_t offset,
                                 const uint64_t count,
                                 const ImzMLSpectrumIndex::DataType dt,
                                 std::vector<float>& out,
                                 const std::string& ibd_path)
{
  readFloatVector_(ibd, offset, count, dt, out, ibd_path, "intensity array");
}

void ImzMLBinaryIO::readAuxArray(FILE* ibd,
                                 const uint64_t offset,
                                 const uint64_t count,
                                 const ImzMLSpectrumIndex::DataType dt,
                                 std::vector<float>& out,
                                 const std::string& ibd_path,
                                 const std::string& array_name)
{
  readFloatVector_(ibd, offset, count, dt, out, ibd_path,
                   array_name.empty() ? std::string("auxiliary array") : array_name);
}

void ImzMLBinaryIO::writeFloat32Array(FILE* ibd,
                                      const float* data,
                                      const uint64_t count,
                                      const std::string& ibd_path)
{
  if (!ibd)
  {
    throwReadError_(ibd_path, "invalid .ibd handle (null FILE*) in float32 writer");
  }
  if (count == 0)
  {
    return;
  }
  validateCount_(count, ibd_path, "float32 array write");
#if OPENMS_IS_BIG_ENDIAN
  std::vector<float> le_data(static_cast<size_t>(count));
  std::memcpy(le_data.data(), data, static_cast<size_t>(count) * sizeof(float));
  decodeLittleEndian_(le_data.data(), static_cast<Size>(count));
  if (fwrite(le_data.data(), 4, static_cast<size_t>(count), ibd) != static_cast<size_t>(count))
  {
    throwReadError_(ibd_path, "failed to write float32 array to .ibd");
  }
#else
  if (fwrite(data, 4, static_cast<size_t>(count), ibd) != static_cast<size_t>(count))
  {
    throwReadError_(ibd_path, "failed to write float32 array to .ibd");
  }
#endif
}

void ImzMLBinaryIO::writeMzAsFloat32(FILE* ibd,
                                     const std::vector<double>& mz,
                                     const std::string& ibd_path)
{
  if (mz.empty())
  {
    return;
  }
  std::vector<float> tmp(mz.size());
  for (Size i = 0; i < mz.size(); ++i)
  {
    tmp[i] = static_cast<float>(mz[i]);
  }
  writeFloat32Array(ibd, tmp.data(), tmp.size(), ibd_path);
}

void ImzMLBinaryIO::writeFloat64Array(FILE* ibd,
                                      const double* data,
                                      const uint64_t count,
                                      const std::string& ibd_path)
{
  if (!ibd)
  {
    throwReadError_(ibd_path, "invalid .ibd handle (null FILE*) in float64 writer");
  }
  if (count == 0)
  {
    return;
  }
  validateCount_(count, ibd_path, "float64 array write");
#if OPENMS_IS_BIG_ENDIAN
  std::vector<double> le_data(static_cast<size_t>(count));
  std::memcpy(le_data.data(), data, static_cast<size_t>(count) * sizeof(double));
  decodeLittleEndian_(le_data.data(), static_cast<Size>(count));
  if (fwrite(le_data.data(), 8, static_cast<size_t>(count), ibd) != static_cast<size_t>(count))
  {
    throwReadError_(ibd_path, "failed to write float64 array to .ibd");
  }
#else
  if (fwrite(data, 8, static_cast<size_t>(count), ibd) != static_cast<size_t>(count))
  {
    throwReadError_(ibd_path, "failed to write float64 array to .ibd");
  }
#endif
}

void ImzMLBinaryIO::writeMzAsFloat64(FILE* ibd,
                                     const std::vector<double>& mz,
                                     const std::string& ibd_path)
{
  if (mz.empty())
  {
    return;
  }
  writeFloat64Array(ibd, mz.data(), mz.size(), ibd_path);
}

double ImzMLSpectrumRules::scanStartTime(const MSSpectrum& s)
{
  if (s.getRT() >= 0.0) // a caller-set RT wins; also skips the MetaValue lookup for non-imaging spectra
  {
    return s.getRT();
  }
  const DataValue& v = s.getMetaValue(MSImagingKeys::SCAN_START_TIME); // DataValue::EMPTY if not set
  if (v.valueType() == DataValue::DOUBLE_VALUE || v.valueType() == DataValue::INT_VALUE)
  {
    const double t = static_cast<double>(v);
    if (std::isfinite(t) && t >= 0.0)
    {
      return t;
    }
  }
  return s.getRT();
}

bool ImzMLSpectrumRules::isFiltered(const PeakFileOptions& options, const MSSpectrum& spectrum)
{
  if (options.hasMSLevels() && !options.containsMSLevel(spectrum.getMSLevel()))
  {
    return true;
  }
  if (options.hasRTRange())
  {
    const double t = scanStartTime(spectrum);
    if (t >= 0.0 && !options.getRTRange().encloses(DPosition<1>(t)))
    {
      return true;
    }
  }
  if (options.hasPrecursorMZRange())
  {
    for (const Precursor& p : spectrum.getPrecursors())
    {
      // MzMLHandler tests the selected ion only where it differs from the isolation window
      // target, which it then keeps as this MetaValue; a target of 0 means none was given
      const bool tested = options.getPrecursorMZSelectedIon() ? p.metaValueExists("isolation window target m/z")
                                                               : p.getMZ() != 0.0;
      if (tested && !options.getPrecursorMZRange().encloses(DPosition<1>(p.getMZ())))
      {
        return true;
      }
    }
  }
  return false;
}

bool ImzMLSpectrumRules::isLoadableAuxArray(const std::string& name, uint64_t length,
                                            ImzMLSpectrumIndex::DataType type, uint64_t n_peaks,
                                            bool warn, uint32_t x, uint32_t y, uint32_t z)
{
  std::string reason;
  if (name.empty())
  {
    reason = "no MS:1000513 / MS:1000786 identity";
  }
  else if (length == 0)
  {
    return false; // nothing to read
  }
  else if (length != n_peaks)
  {
    reason = "length " + StringConversions::toString(length) + " != peak count " + StringConversions::toString(n_peaks)
             + " (viewers require equal length for ion mobility)";
  }
  else if (type == ImzMLSpectrumIndex::DataType::UNKNOWN)
  { // no MS:1000521/1000523/1000519/1000522 on this array: skip it rather than abort,
    // as for the other bad aux arrays
    reason = "missing or unsupported binary data type";
  }
  else
  {
    return true;
  }
  if (warn)
  {
    OPENMS_LOG_WARN << "Skipping auxiliary array '" << name << "' at pixel (" << x << "," << y << "," << z
                    << "): " << reason << "\n";
  }
  return false;
}

void ImzMLSpectrumRules::attachAuxArray(MSSpectrum& s, const std::string& name, const std::string& unit_accession,
                                        const std::vector<float>& values)
{
  auto& float_arrays = s.getFloatDataArrays();
  auto it = std::find_if(float_arrays.begin(), float_arrays.end(),
                         [&name](const auto& a) { return a.empty() && a.getName() == name; });
  if (it == float_arrays.end())
  {
    it = float_arrays.emplace(float_arrays.end());
    it->setName(name);
    if (!unit_accession.empty())
    {
      it->setMetaValue("unit_accession", unit_accession);
    }
  }
  it->assign(values.begin(), values.end());
}

void ImzMLSpectrumRules::pruneEmptyDataArrays(MSSpectrum& s)
{
  auto prune = [](auto& arrays) {
    arrays.erase(std::remove_if(arrays.begin(), arrays.end(),
                                [](const auto& a) { return a.empty(); }),
                 arrays.end());
  };
  prune(s.getFloatDataArrays());
  prune(s.getIntegerDataArrays());
  prune(s.getStringDataArrays());
}

void ImzMLSpectrumRules::applyIMPeakType(MSSpectrum& s, bool has_im_array)
{
  if (!has_im_array)
  {
    s.setIMPeakType(IMPeakType::UNKNOWN);
  }
  else if (s.getIMPeakType() == IMPeakType::UNKNOWN)
  {
    s.setIMPeakType(IMPeakType::IM_PROFILE);
  }
}

std::optional<int> lengthUnitExponent(const std::string& unit_accession)
{
  // UO length units with their SI exponent (power of ten relative to meter)
  static constexpr std::array<std::pair<std::string_view, int>, 7> units{{
    {"UO:0000008",   0}, // meter
    {"UO:0000015",  -2}, // centimeter
    {"UO:0000016",  -3}, // millimeter
    {"UO:0000017",  -6}, // micrometer
    {"UO:0000018",  -9}, // nanometer
    {"UO:0000019", -10}, // angstrom
    {"UO:0000020", -12}, // picometer
  }};
  for (const auto& [acc, exp] : units)
  {
    if (acc == unit_accession) return exp;
  }
  return std::nullopt;
}

} // namespace OpenMS
