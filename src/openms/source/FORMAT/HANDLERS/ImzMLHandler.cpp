// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Aditya Sarna $
// --------------------------------------------------------------------------

#include <OpenMS/FORMAT/HANDLERS/ImzMLHandler.h>
#include <OpenMS/FORMAT/DATAACCESS/HTTPInputSource.h>
#include <OpenMS/INTERFACES/IMSDataConsumer.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/IMAGING/MSImagingKeys.h>
#include <OpenMS/IONMOBILITY/IMDataArrayUtils.h>
#include <OpenMS/IONMOBILITY/IMTypes.h>
#include <OpenMS/KERNEL/MSSpectrum.h>
#include <OpenMS/SYSTEM/PathUtils.h>


#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <utility>

namespace OpenMS
{
namespace Internal
{

namespace
{
  [[noreturn]] void throwImsParseError_(const std::string& file, const std::string& acc, const std::string& val, const std::string& reason)
  {
    throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, file,
                                "Invalid IMS CV value for " + acc + " ('" + val + "'): " + reason);
  }

  uint32_t parseImsUInt32_(const std::string& file, const std::string& acc, const std::string& val)
  {
    if (val.empty())
    {
      throwImsParseError_(file, acc, val, "empty value");
    }
    try
    {
      size_t pos = 0;
      const unsigned long long v = std::stoull(val, &pos);
      if (pos != val.size())
      {
        throwImsParseError_(file, acc, val, "trailing characters");
      }
      if (v > std::numeric_limits<uint32_t>::max())
      {
        throwImsParseError_(file, acc, val, "out of range for uint32");
      }
      return static_cast<uint32_t>(v);
    }
    catch (const Exception::ParseError&)
    {
      throw;
    }
    catch (...)
    {
      throwImsParseError_(file, acc, val, "not a valid unsigned integer");
    }
  }

  uint64_t parseImsUInt64_(const std::string& file, const std::string& acc, const std::string& val)
  {
    if (val.empty())
    {
      throwImsParseError_(file, acc, val, "empty value");
    }
    if (val.find('-') != std::string::npos)
    {
      // std::stoull silently wraps a negative value to a huge unsigned number (no range
      // ceiling exists for uint64, unlike parseImsUInt32_), so reject it explicitly.
      throwImsParseError_(file, acc, val, "negative value not allowed");
    }
    try
    {
      size_t pos = 0;
      const unsigned long long v = std::stoull(val, &pos);
      if (pos != val.size())
      {
        throwImsParseError_(file, acc, val, "trailing characters");
      }
      return v;
    }
    catch (const Exception::ParseError&)
    {
      throw;
    }
    catch (...)
    {
      throwImsParseError_(file, acc, val, "not a valid unsigned integer");
    }
  }

  double parseImsDouble_(const std::string& file, const std::string& acc, const std::string& val)
  {
    if (val.empty())
    {
      throwImsParseError_(file, acc, val, "empty value");
    }
    try
    {
      // StringUtils::toDouble is locale-independent (std::stod honours LC_NUMERIC) and rejects
      // trailing characters
      return StringUtils::toDouble(val);
    }
    catch (const Exception::ConversionError&)
    {
      throwImsParseError_(file, acc, val, "not a valid floating-point number");
    }
  }

  [[noreturn]] void throwCompressedExternalError_(const std::string& ibd_path, const std::string& what)
  {
    throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, ibd_path,
      "Compressed external " + what + " are not supported "
      "(need uncompressed MS:1000576). Re-export without compression.");
  }

} // namespace

// ===========================================================================
// ImzMLInterceptConsumer — internal consumer wired between MzMLHandler and
// the user's IMSDataConsumer (or PeakMap collector).
//
// MzMLHandler fires consumeSpectrum() for every finalised spectrum.  This
// consumer attaches the IMS pixel coordinates and decodes the binary arrays
// from the companion .ibd file using the offsets captured by ImzMLHandler.
// ===========================================================================
class ImzMLInterceptConsumer final : public Interfaces::IMSDataConsumer
{
public:
  ImzMLInterceptConsumer(ImzMLHandler&                handler,
                         Interfaces::IMSDataConsumer* downstream)
    : handler_(handler), downstream_(downstream)
  {}

  void setExpectedSize(size_t n_spectra, size_t n_chromatograms) override
  {
    if (downstream_) downstream_->setExpectedSize(n_spectra, n_chromatograms);
  }

  void setExperimentalSettings(const ExperimentalSettings& es) override
  {
    if (downstream_) downstream_->setExperimentalSettings(es);
  }

  void consumeSpectrum(MSSpectrum& s) override
  {
    // MzMLHandler batches delivery — consumeSpectrum fires after the entire
    // <spectrumList> is parsed, so live cur_x_/y_/z_ in handler_ are 0.
    // Use the per-spectrum snapshot stored at endElement("spectrum").
    const int idx = spec_idx_++;
    const ImzMLHandler::SpecIMS* ims = nullptr;
    if (idx < static_cast<int>(handler_.spec_ims_.size()))
      ims = &handler_.spec_ims_[idx];

    // Annotate pixel coordinates as MetaValues
    if (ims)
    {
      // parsed as unsigned 32-bit: a value above INT_MAX would wrap to a negative Int. Checked here, the one
      // place the in-memory, streaming and index-only loads (and so ImzMLSpectrumDecoder) all pass
      for (const uint32_t c : {ims->x, ims->y, ims->z})
      {
        if (c > static_cast<uint32_t>(std::numeric_limits<Int>::max()))
        {
          throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, handler_.file_,
            "pixel coordinate " + StringConversions::toString(c) + " of spectrum " + StringConversions::toString(idx)
            + " (" + StringConversions::toString(ims->x) + "," + StringConversions::toString(ims->y) + ","
            + StringConversions::toString(ims->z) + ") exceeds the largest supported coordinate "
            + StringConversions::toString(std::numeric_limits<Int>::max()));
        }
      }
      s.setMetaValue(MSImagingKeys::COORDINATE_X, static_cast<Int>(ims->x));
      s.setMetaValue(MSImagingKeys::COORDINATE_Y, static_cast<Int>(ims->y));
      s.setMetaValue(MSImagingKeys::COORDINATE_Z, static_cast<Int>(ims->z));

      // An imzML "scan start time" (MS:1000016) is the acquisition time of a pixel, not a
      // chromatographic retention time: keep it (in seconds, as MzMLHandler converted it) as
      // the MetaValue scan_start_time and leave RT unset (-1), as for files without it.
      // Only a parsed MS:1000016 counts (an RT from the "elution time" fallback does not). It is
      // relative to the start of the run, so a negative value is a placeholder for "unknown".
      // A spectrum userParam of that name in the file is removed: the key holds only a parsed MS:1000016.
      s.removeMetaValue(MSImagingKeys::SCAN_START_TIME);
      if (ims->has_scan_start_time && s.getRT() >= 0.0)
      {
        s.setMetaValue(MSImagingKeys::SCAN_START_TIME, s.getRT());
      }
      s.setRT(-1.0);

      // The one place where a spectrum-dropping option decides, for the in-memory load and the
      // index-only load of ImzMLSpectrumDecoder (stable-index rule): with the filters off in the
      // handler's options, every spectrum is parsed. A filtered one is delivered without peaks and
      // data arrays, with its other metadata, and nothing is read from the .ibd for it.
      // The key marks a spectrum that this load emptied: a spectrum userParam of that name in the file is removed.
      s.removeMetaValue(MSImagingKeys::FILTERED_BY_LOAD_OPTION);
      const bool filtered = handler_.keep_filtered_options_ != nullptr
                            && ImzMLSpectrumRules::isFiltered(*handler_.keep_filtered_options_, s);
      if (filtered)
      {
        s.clear(false);
        s.setMetaValue(MSImagingKeys::FILTERED_BY_LOAD_OPTION, true);
      }

      // Update dataset-level bounding box
      if (ims->x > handler_.meta_.max_count_x) handler_.meta_.max_count_x = ims->x;
      if (ims->y > handler_.meta_.max_count_y) handler_.meta_.max_count_y = ims->y;
      if (ims->z > handler_.meta_.max_count_z) handler_.meta_.max_count_z = ims->z;

      // Decode binary arrays from .ibd when either array is external (onEndElement rejects an m/z or intensity array without IMS:1000101).
      if (!filtered && handler_.ibd_ && handler_.decode_ibd_ && (ims->mz_meta.is_ext || ims->int_meta.is_ext))
      {
        std::vector<double> mz_vec;
        std::vector<float>  int_vec;
        const std::string& ibd_path = handler_.meta_.ibd_file_path;
        if (ims->mz_meta.compressed || ims->int_meta.compressed)
        {
          throwCompressedExternalError_(ibd_path, "m/z or intensity arrays");
        }
        if (ims->mz_meta.is_ext)
        {
          ImzMLBinaryIO::readMzArray(handler_.ibd_, ims->mz_meta.offset, ims->mz_meta.count,
                                     ims->mz_meta.dt, mz_vec, ibd_path);
        }
        else
        {
          mz_vec.resize(s.size());
          for (Size i = 0; i < s.size(); ++i)
          {
            mz_vec[i] = s[i].getMZ();
          }
        }
        if (ims->int_meta.is_ext)
        {
          ImzMLBinaryIO::readIntArray(handler_.ibd_, ims->int_meta.offset, ims->int_meta.count,
                                      ims->int_meta.dt, int_vec, ibd_path);
        }
        else
        {
          int_vec.resize(s.size());
          for (Size i = 0; i < s.size(); ++i)
          {
            int_vec[i] = s[i].getIntensity();
          }
        }

        if (mz_vec.size() != int_vec.size())
        {
          throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, ibd_path,
            "m/z and intensity array length mismatch at pixel (" + StringConversions::toString(ims->x) + "," + StringConversions::toString(ims->y) + "," + StringConversions::toString(ims->z)
            + "): mz=" + StringConversions::toString(mz_vec.size()) + " intensity=" + StringConversions::toString(int_vec.size()));
        }

        s.resize(mz_vec.size());
        for (Size i = 0; i < s.size(); ++i)
        {
          s[i].setMZ(mz_vec[i]);
          s[i].setIntensity(int_vec[i]);
        }
      }

      // Record first-seen data types at dataset level (also when the .ibd is not decoded:
      // index-only (the decoder) and metadata-only loads report the same ImzMLMeta)
      if (ims->mz_meta.is_ext || ims->int_meta.is_ext)
      {
        if (handler_.meta_.mz_data_type.empty())
          handler_.meta_.mz_data_type  = dtStr_(ims->mz_meta.dt);
        if (handler_.meta_.int_data_type.empty())
          handler_.meta_.int_data_type = dtStr_(ims->int_meta.dt);
      }

      // Fill auxiliary arrays (ion mobility, …) from the .ibd. MzMLHandler has already
      // created an empty FloatDataArray (or IntegerDataArray) per auxiliary binaryDataArray.
      // Check declared length before reading so a single bad IMS:1000103 cannot abort the load.
      if (!filtered && handler_.ibd_ && handler_.decode_ibd_ && !ims->aux_meta.empty())
      {
        const std::string& ibd_path = handler_.meta_.ibd_file_path;
        for (const auto& aux : ims->aux_meta)
        {
          if (aux.compressed)
          {
            throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, ibd_path,
              "Compressed external auxiliary array '" + aux.name
              + "' is not supported (IMS:1000104 encoded length="
              + StringConversions::toString(aux.encoded_bytes) + "). "
              "Re-export without compression.");
          }
          if (!ImzMLSpectrumRules::isLoadableAuxArray(aux.name, aux.count, aux.dt, s.size(), true, ims->x, ims->y, ims->z))
          {
            continue;
          }
          std::vector<float> values; // exactly aux.count values (readAuxArray throws otherwise)
          ImzMLBinaryIO::readAuxArray(handler_.ibd_, aux.offset, aux.count, aux.dt, values, ibd_path, aux.name);
          ImzMLSpectrumRules::attachAuxArray(s, aux.name, aux.unit_accession, values);
        }
      }

      if (!filtered && (ims->mz_meta.is_ext || ims->int_meta.is_ext) && !ims->inline_aux_names.empty())
      {
        for (const std::string& name : ims->inline_aux_names)
        {
          OPENMS_LOG_WARN << "Skipping inline auxiliary array '" << name
                          << "' at pixel (" << ims->x << "," << ims->y << "," << ims->z
                          << "): peak data is stored in the .ibd, so inline aux payloads are not decoded\n";
        }
      }

      // MzMLHandler pre-creates empty named arrays for every aux binaryDataArray. After the
      // .ibd fill, drop leftovers (zero-length, length mismatch, integer-typed, inline) so
      // containsIMData() matches ImzMLSpectrumDecoder. Without .ibd decoding (index-only,
      // metadata-only) keep them, empty, so no array metadata is lost; ImzMLSpectrumDecoder
      // fills and prunes them.
      if (handler_.decode_ibd_)
      {
        ImzMLSpectrumRules::pruneEmptyDataArrays(s);
      }

      // MzMLHandler::populateSpectraWithData_() runs before this late .ibd aux fill:
      // it defaults UNKNOWN → IM_PROFILE from a still-empty named IM array, which we
      // may have just pruned. Sync the peak type with the arrays that actually remain.
      // Without .ibd decoding (index-only, metadata-only) no aux array is read: use the IM
      // arrays a decode would load, so the type equals the in-memory load.
      // ImzMLSpectrumDecoder keeps the type stored here. A filtered spectrum has no data
      // arrays on every path, so it has no IM array either.
      bool has_im_array = false;
      if (handler_.decode_ibd_ || filtered)
      {
        has_im_array = s.containsIMData();
      }
      else
      {
        // A compressed array is never read (a decode throws), so it gives no IM type.
        has_im_array = std::any_of(ims->aux_meta.begin(), ims->aux_meta.end(), [this, ims](const ImzMLHandler::ArrayMeta& aux) {
          return !aux.compressed && ImzMLSpectrumRules::isLoadableAuxArray(aux.name, aux.count, aux.dt, ims->mz_meta.count)
                 && isIMArrayName_(aux.name);
        });
      }
      ImzMLSpectrumRules::applyIMPeakType(s, has_im_array);

      // MzMLHandler sorted before consumeSpectrum(), which is a no-op for external
      // arrays (peaks are overwritten from the .ibd). Re-sort here so MZBegin/MZEnd
      // ion-image lookup matches the mzML path.
      if (handler_.getOptions().getSortSpectraByMZ() && !s.isSorted())
      {
        s.sortByPosition();
      }

      // Build full spectrum index entry (includes aux so ImzMLSpectrumDecoder can decode IM lazily).
      ImzMLSpectrumIndex entry;
      entry.index      = idx;
      entry.x          = ims->x;
      entry.y          = ims->y;
      entry.z          = ims->z;
      entry.mz_offset  = ims->mz_meta.offset;
      entry.mz_length  = ims->mz_meta.count;
      entry.mz_type    = ims->mz_meta.dt;
      entry.mz_compressed = ims->mz_meta.compressed;
      entry.int_offset = ims->int_meta.offset;
      entry.int_length = ims->int_meta.count;
      entry.int_type   = ims->int_meta.dt;
      entry.int_compressed = ims->int_meta.compressed;
      entry.aux.reserve(ims->aux_meta.size());
      for (const auto& aux : ims->aux_meta)
      {
        if (aux.name.empty())
        {
          continue;
        }
        ImzMLSpectrumIndex::AuxArray a;
        a.name = aux.name;
        a.accession = aux.accession;
        a.unit_accession = aux.unit_accession;
        a.offset = aux.offset;
        a.length = aux.count;
        a.encoded_bytes = aux.encoded_bytes;
        a.type = aux.dt;
        a.compressed = aux.compressed;
        entry.aux.push_back(std::move(a));
      }
      handler_.index_.push_back(entry);
    }

    if (downstream_) downstream_->consumeSpectrum(s);
  }

  void consumeChromatogram(MSChromatogram& c) override
  {
    if (downstream_) downstream_->consumeChromatogram(c);
  }

private:
  ImzMLHandler&                handler_;
  Interfaces::IMSDataConsumer* downstream_;
  int                          spec_idx_  {0};
  /// Whether an array name is an ion mobility array (as for containsIMData()), per distinct name
  std::unordered_map<std::string, bool> im_array_names_;

  bool isIMArrayName_(const std::string& name)
  {
    auto it = im_array_names_.find(name);
    if (it == im_array_names_.end())
    {
      DataArrays::FloatDataArray named;
      named.setName(name);
      DriftTimeUnit unit;
      it = im_array_names_.emplace(name, IMDataArrayUtils::getIMUnit(named, unit)).first;
    }
    return it->second;
  }

  static std::string dtStr_(ImzMLSpectrumIndex::DataType dt)
  {
    switch (dt)
    {
      case ImzMLSpectrumIndex::DataType::FLOAT32: return "float32";
      case ImzMLSpectrumIndex::DataType::FLOAT64: return "float64";
      case ImzMLSpectrumIndex::DataType::INT32:   return "int32";
      case ImzMLSpectrumIndex::DataType::INT64:   return "int64";
      default:                                    return "unknown";
    }
  }
};

// ===========================================================================
// ImzMLHandler — constructor / destructor
// ===========================================================================

ImzMLHandler::ImzMLHandler(PeakMap&              exp,
                            const std::string&    filename,
                            const ProgressLogger& logger)
  : MzMLHandler(exp, filename, "1.1.0", logger)
{}

ImzMLHandler::~ImzMLHandler()
{
  decode_bridge_.reset();
  if (ibd_) { fclose(ibd_); ibd_ = nullptr; }
}

void ImzMLHandler::connectDecodeConsumer(Interfaces::IMSDataConsumer* downstream,
                                         bool append_spectra_to_map,
                                         bool decode_ibd,
                                         const PeakFileOptions* keep_filtered_options)
{
  decode_ibd_ = decode_ibd;
  keep_filtered_options_ = keep_filtered_options;
  decode_bridge_ = std::make_unique<ImzMLInterceptConsumer>(*this, downstream);
  setMSDataConsumer(decode_bridge_.get());
  PeakFileOptions opt = getOptions();
  opt.setAlwaysAppendData(append_spectra_to_map);
  setOptions(opt);
}

void ImzMLHandler::openIBD(const std::string& ibd_path)
{
  FILE* new_ibd = PathUtils::fopen(ibd_path, "rb");
  if (!new_ibd)
  {
    throw Exception::FileNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, ibd_path);
  }
  if (ibd_)
  {
    fclose(ibd_);
  }
  ibd_ = new_ibd;
}

// ===========================================================================
// XML event callbacks
// ===========================================================================

void ImzMLHandler::onStartElement(const char16_t* qname, const XMLAttributes& attrs)
{
  const std::string tag = sm_.convert(qname);

  // --- Track IMS parsing state BEFORE handing off to MzMLHandler base ---

  if (tag == "spectrum")
  {
    in_spectrum_ = true;
    cur_x_ = cur_y_ = 0;
    cur_z_ = 1;
    cur_x_seen_ = false;
    cur_y_seen_ = false;
    cur_mz_meta_.reset();
    cur_int_meta_.reset();
    cur_aux_metas_.clear();
    cur_inline_aux_names_.clear();
  }
  if (tag == "scan"            && in_spectrum_) in_scan_ = true;
  if (tag == "binaryDataArray" && in_spectrum_)
  {
    in_bda_ = true;
    cur_array_.reset();
  }

  if (tag == "referenceableParamGroup")
  {
    in_ref_group_ = true;
    std::string id_om;
    optionalAttributeAsString_(id_om, attrs, "id");
    cur_ref_id_ = id_om;
    ref_groups_[cur_ref_id_]; // ensure key exists
  }
  if (tag == "referenceableParamGroupRef")
  {
    std::string ref_id_om;
    optionalAttributeAsString_(ref_id_om, attrs, "ref");
    applyRefGroup_(ref_id_om);
  }

  // Intercept <cvParam> before MzMLHandler: capture IMS:* terms
  if (tag == "cvParam")
  {
    std::string acc_om, name_om, val_om, unit_om;
    optionalAttributeAsString_(acc_om, attrs, "accession");
    optionalAttributeAsString_(name_om, attrs, "name");
    optionalAttributeAsString_(val_om, attrs, "value");
    optionalAttributeAsString_(unit_om, attrs, "unitAccession");

    if (in_ref_group_)
      ref_groups_[cur_ref_id_].push_back(CvEntry{acc_om, name_om, val_om, unit_om});
    else
      handleIMSCvParam_(acc_om, name_om, val_om, unit_om);
    // Fall through: MzMLHandler still processes MS:* terms below
  }

  MzMLHandler::onStartElement(qname, attrs);
}

void ImzMLHandler::onEndElement(const char16_t* qname)
{
  const std::string tag = sm_.convert(qname);

  if (tag == "binaryDataArray" && in_spectrum_)
  {
    // imzML stores the m/z and intensity arrays in the .ibd (IMS:1000101 external data). An m/z or intensity
    // array without that term is rejected, whatever its <binary> holds, also in a spectrum that the options filter.
    if ((cur_array_.is_mz || cur_array_.is_int) && !cur_array_.is_ext)
    {
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, HTTPInputSource::redactURL(file_),
        "imzML spectrum '" + spec_.getNativeID() + "' at pixel (" + StringConversions::toString(cur_x_) + ","
        + StringConversions::toString(cur_y_) + "," + StringConversions::toString(cur_z_) + ") has an "
        + (cur_array_.is_mz ? "m/z" : "intensity") + " array without IMS:1000101 (external data); imzML requires the m/z "
        "and intensity arrays in the .ibd");
    }
    if      (cur_array_.is_mz)  cur_mz_meta_  = cur_array_;
    else if (cur_array_.is_int) cur_int_meta_ = cur_array_;
    // Auxiliary external array (ion mobility, SNR, …). MzMLHandler creates a
    // correspondingly named — but empty — FloatDataArray from the same CV term;
    // ImzMLInterceptConsumer fills it from the .ibd.
    else if (cur_array_.is_ext) cur_aux_metas_.push_back(cur_array_);
    else
    {
      cur_inline_aux_names_.push_back(cur_array_.name.empty() ? cur_array_.accession : cur_array_.name);
    }

    // For external (.ibd) arrays the inline <binary> is an empty placeholder, but the
    // base MzMLHandler captured this array's expected length from defaultArrayLength
    // (BinaryData::size). MzMLHandlerHelper::decodeBase64Arrays() — run inside
    // MzMLHandler::populateSpectraWithData_()'s `#pragma omp parallel for` — compares
    // that length against the 0 decoded values and logs a per-array warning. Those
    // concurrent writes to the non-thread-safe LogStream corrupt the heap on Windows
    // (non-deterministic 0xC0000374). Zero the captured length so the empty inline
    // array decodes cleanly and silently; the real peaks come from the .ibd later.
    if (cur_array_.is_ext && !bin_data_.empty())
    {
      bin_data_.back().size = 0;
    }

    cur_array_.reset();
    in_bda_ = false;
  }
  if (tag == "scan")     in_scan_ = false;
  if (tag == "spectrum")
  {
    if (!cur_x_seen_ || !cur_y_seen_)
    {
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, HTTPInputSource::redactURL(file_),
                                  "imzML spectrum missing required IMS pixel coordinate (x and/or y)");
    }
    // Snapshot per-spectrum IMS state NOW — before cur_* are reset.
    // MzMLHandler delivers spectra to consumeSpectrum() after the entire
    // spectrumList is parsed, so live cur_* fields would all be 0 by then.
    //
    // Only snapshot spectra that MzMLHandler will actually deliver. skip_spectrum_
    // (protected base member, set during this spectrum's content parsing when it
    // is filtered out via PeakFileOptions) holds this spectrum's final decision
    // here — it is the same value MzMLHandler::endElement() uses below to decide
    // whether to collect/deliver the spectrum, and is only reset for the *next*
    // spectrum inside that base call. ImzMLInterceptConsumer::consumeSpectrum()
    // re-associates delivered spectra with spec_ims_ by a running counter, so an
    // unconditional push would desync coordinates and .ibd offsets as soon as any
    // spectrum is skipped.
    if (!skip_spectrum_)
    {
      SpecIMS snap;
      snap.x        = cur_x_;
      snap.y        = cur_y_;
      snap.z        = cur_z_;
      snap.mz_meta  = cur_mz_meta_;
      snap.int_meta = cur_int_meta_;
      // MzMLHandler resets rt_set_ in its endElement below, after this snapshot
      snap.has_scan_start_time = rt_set_;
      // Safe to move: both vectors are cleared unconditionally below, and nothing
      // between here and that reset reads them. Saves a per-spectrum copy of the
      // aux name/accession/unit strings on datasets with a pixel per spectrum.
      snap.aux_meta = std::move(cur_aux_metas_);
      snap.inline_aux_names = std::move(cur_inline_aux_names_);
      spec_ims_.push_back(std::move(snap));
    }

    // imzML peak data lives in the companion .ibd, so the inline <binary> arrays are
    // empty placeholders while the spectrum still declares defaultArrayLength = N (the
    // external element count). Left untouched, MzMLHandler::populateSpectraWithData_()
    // would see the 0-vs-N size mismatch and, for *every* spectrum, emit "array has
    // size 0 but should have size N" / "Fixing faulty defaultArrayLength" warnings —
    // from inside its `#pragma omp parallel for`. The shared LogStreamBuf is not
    // thread-safe (one streambuf, a static line buffer, an incomplete_line_ string and
    // a message cache), so those concurrent log writes corrupt the heap (observed as a
    // non-deterministic 0xC0000374 abort in the Windows pyOpenMS wheel tests). Zeroing
    // the length here — before MzMLHandler::endElement() snapshots it for the batch —
    // makes the base treat the spectrum as having no inline peaks: no mismatch, no
    // warning, no wasted populate work. ImzMLInterceptConsumer fills the peaks from the
    // .ibd afterwards using the external offsets/counts, which are independent of this.
    if (cur_mz_meta_.is_ext || cur_int_meta_.is_ext)
    {
      default_array_length_ = 0;
    }
    // Without .ibd decoding (index-only, metadata-only) no peaks are loaded, inline ones neither:
    // drop the inline payloads so MzMLHandler still creates the arrays with their metadata, empty.
    // Zero the declared length as well, as for external arrays above: a length mismatch is
    // logged inside MzMLHandler's parallel decode, which is not thread-safe.
    if (!decode_ibd_)
    {
      for (auto& bd : bin_data_)
      {
        bd.base64.clear();
        bd.size = 0;
      }
      default_array_length_ = 0;
    }
    in_spectrum_ = false;
  }
  if (tag == "referenceableParamGroup")
  {
    in_ref_group_ = false;
    cur_ref_id_.clear();
  }

  MzMLHandler::onEndElement(qname);

  if (tag == "spectrum")
  {
    cur_x_ = cur_y_ = 0;
    cur_z_ = 1;
    cur_mz_meta_.reset();
    cur_int_meta_.reset();
    cur_aux_metas_.clear();
    cur_inline_aux_names_.clear();
  }
}

// ===========================================================================
// IMS CV dispatch
// ===========================================================================

void ImzMLHandler::handleIMSCvParam_(const std::string& acc, const std::string& /*name*/, const std::string& val,
                                     const std::string& unit_accession)
{
  // Pixel coordinates (inside <scan> inside <spectrum>)
  if (in_scan_ && in_spectrum_)
  {
    if (acc == "IMS:1000050") { cur_x_ = parseImsUInt32_(file_, acc, val); cur_x_seen_ = true; return; }
    if (acc == "IMS:1000051") { cur_y_ = parseImsUInt32_(file_, acc, val); cur_y_seen_ = true; return; }
    if (acc == "IMS:1000052") { cur_z_ = parseImsUInt32_(file_, acc, val); return; }
  }

  // Inside a binaryDataArray
  if (in_bda_)
  {
    using DT = ImzMLSpectrumIndex::DataType;
    if (acc == "MS:1000521") { cur_array_.dt = DT::FLOAT32; return; }
    if (acc == "MS:1000523") { cur_array_.dt = DT::FLOAT64; return; }
    if (acc == "MS:1000519") { cur_array_.dt = DT::INT32;   return; }
    if (acc == "MS:1000522") { cur_array_.dt = DT::INT64;   return; }
    if (acc == "MS:1000514") { cur_array_.is_mz  = true;    return; }
    if (acc == "MS:1000515") { cur_array_.is_int = true;    return; }
    if (acc == "IMS:1000101"){ cur_array_.is_ext = true;    return; }
    if (acc == "IMS:1000102") { cur_array_.offset = parseImsUInt64_(file_, acc, val); return; }
    if (acc == "IMS:1000103") { cur_array_.count  = parseImsUInt64_(file_, acc, val); return; }
    if (acc == "IMS:1000104") { cur_array_.encoded_bytes = parseImsUInt64_(file_, acc, val); return; }
    if (acc == "MS:1000576") { cur_array_.compressed = false; return; }  // no compression
    // Any other child of MS:1000572 (zlib, numpress, numpress+zlib, …) is compressed.
    if (cv_.exists(acc) && cv_.isChildOf(acc, "MS:1000572"))
    {
      cur_array_.compressed = true;
      return;
    }
    // Array identity: only MS:1000786 / children of MS:1000513 (PSI binary data array).
    // Match MzMLHandler naming so FloatDataArray lookup uses the ontology name, not XML @name.
    if (acc == "MS:1000786")
    {
      cur_array_.accession = acc;
      if (!val.empty())
      {
        cur_array_.name = val;
      }
      if (!unit_accession.empty())
      {
        cur_array_.unit_accession = unit_accession;
      }
      return;
    }
    if (cv_.exists(acc) && cv_.isChildOf(acc, "MS:1000513"))
    {
      cur_array_.accession = acc;
      cur_array_.name = cv_.getTerm(acc).name;
      if (!unit_accession.empty())
      {
        cur_array_.unit_accession = unit_accession;
      }
      return;
    }
    // Ignore other cvParams here (units, etc.) so they cannot overwrite the array name.
    return;
  }

  // Dataset-level imaging metadata
  if (acc == "IMS:1000042") { meta_.max_count_x = parseImsUInt32_(file_, acc, val); return; }
  if (acc == "IMS:1000043") { meta_.max_count_y = parseImsUInt32_(file_, acc, val); return; }
  if (acc == "IMS:1000030") { meta_.imaging_mode        = "continuous";  return; }
  if (acc == "IMS:1000031") { meta_.imaging_mode        = "processed";   return; }
  if (acc == "IMS:1000091") { meta_.ibd_sha1            = val;           return; }
  if (acc == "IMS:1000090") { meta_.ibd_md5             = val;           return; }
  if (acc == "IMS:1000046" || acc == "IMS:1000047")
  {
    const bool is_x = (acc == "IMS:1000046");
    if (!is_x) { pixel_size_y_given_ = true; }
    // IMS:1000046/47 only require a UO length unit; files without one are taken as micrometer
    const std::string unit_acc = unit_accession.empty() ? "UO:0000017" : unit_accession;
    const std::optional<int> exponent = lengthUnitExponent(unit_acc);
    if (!exponent)
    {
      OPENMS_LOG_WARN << "imzML: unit '" << unit_accession << "' of " << acc
                      << " is not a supported length unit; pixel size left unknown." << std::endl;
      return;
    }
    double& size = is_x ? meta_.pixel_size_x : meta_.pixel_size_y;
    size = parseImsDouble_(file_, acc, val);
    if ((is_x ? meta_.pixel_size_y : meta_.pixel_size_x) > 0)
    {
      // the other axis was read first: convert this value into its unit
      size *= std::pow(10.0, *exponent - *lengthUnitExponent(cv_.getTermByName(meta_.pixel_size_unit).id));
    }
    else
    {
      meta_.pixel_size_unit = cv_.getTerm(unit_acc).name;
    }
    return;
  }
  if (acc == "IMS:1000080") { if (!val.empty()) meta_.uuid = val;        return; }
  if (acc == "IMS:1000044") { meta_.max_dim_x     = parseImsDouble_(file_, acc, val); return; }
  if (acc == "IMS:1000045") { meta_.max_dim_y     = parseImsDouble_(file_, acc, val); return; }
  if (acc == "MS:1000129")  { meta_.polarity            = "negative";    return; }
  if (acc == "MS:1000130")  { meta_.polarity            = "positive";    return; }
  if (acc == "IMS:1000401") { meta_.scan_pattern        = "top down";    return; }
  if (acc == "IMS:1000402") { meta_.scan_pattern        = "bottom up";   return; }
  if (acc == "IMS:1000413") { meta_.scan_direction      = "flyback";     return; }
  if (acc == "IMS:1000412") { meta_.scan_direction      = "meander";     return; }
  if (acc == "IMS:1000480") { meta_.scan_direction      = "horizontal";  return; }
  if (acc == "IMS:1000481") { meta_.scan_direction      = "vertical";    return; }
  if (acc == "IMS:1000491") { meta_.line_scan_direction = "left-right";  return; }
  if (acc == "IMS:1000492") { meta_.line_scan_direction = "right-left";  return; }
}

void ImzMLHandler::applyRefGroup_(const std::string& id)
{
  auto it = ref_groups_.find(id);
  if (it == ref_groups_.end()) return;
  for (const auto& cv : it->second)
    handleIMSCvParam_(cv.accession, cv.name, cv.value, cv.unit_accession);
}

} // namespace Internal
} // namespace OpenMS
