// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Aditya Sarna, Patrick Boschmann $
// --------------------------------------------------------------------------

#include <OpenMS/FORMAT/HANDLERS/ImzMLSpectrumDecoder.h>

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/FORMAT/ImzMLFile.h>
#include <OpenMS/IMAGING/MSImagingKeys.h>
#include <OpenMS/IONMOBILITY/IMDataArrayUtils.h>
#include <OpenMS/IONMOBILITY/IMTypes.h>
#include <OpenMS/SYSTEM/PathUtils.h>

namespace OpenMS
{
namespace Internal
{

ImzMLSpectrumDecoder ImzMLSpectrumDecoder::open(const std::string& imzml_path, const PeakFileOptions& options,
                                                const std::string& ibd_path_override)
{
  ImzMLSpectrumDecoder d;
  ImzMLFile f;
  f.setLogType(ProgressLogger::NONE);
  f.setOptions(options);
  // keep_filtered: the index holds every spectrum; opens the .ibd and checks its UUID
  f.loadSpectraIndex(imzml_path, d.meta_, d.index_, d.spectra_, ibd_path_override, true);
  // the override, or the path inferred from imzml_path; made absolute here, so that a later change of the
  // working directory does not change the file that a read opens
  d.meta_.ibd_file_path = from_path_generic(std::filesystem::absolute(to_path(d.meta_.ibd_file_path)));
  d.ibd_path_ = d.meta_.ibd_file_path;

  for (Size i = 0; i < d.index_.size(); ++i)
  {
    const ImzMLSpectrumIndex& e = d.index_[i];
    // decode() never reads the arrays of a filtered spectrum, so nothing is reported for it
    const bool filtered = d.spectra_[i].metaValueExists(MSImagingKeys::FILTERED_BY_LOAD_OPTION);
    for (const ImzMLSpectrumIndex::AuxArray& aux : e.aux)
    {
      // decode() runs in several threads and does not log: report a skipped array here, once;
      // nothing is reported for a compressed array: decode() throws when the requested arrays include it
      if (!filtered && !aux.compressed)
      {
        ImzMLSpectrumRules::isLoadableAuxArray(aux.name, aux.length, aux.type, e.mz_length, true, e.x, e.y, e.z);
      }
      // the expression of ImzMLHandler for an ion mobility array name (as containsIMData())
      DataArrays::FloatDataArray named;
      named.setName(aux.name);
      DriftTimeUnit unit;
      if (IMDataArrayUtils::getIMUnit(named, unit))
      {
        d.mobility_array_names_.insert(aux.name);
      }
    }
  }
  return d;
}

Size ImzMLSpectrumDecoder::size() const
{
  return index_.size();
}

const ImzMLMeta& ImzMLSpectrumDecoder::getMeta() const
{
  return meta_;
}

const std::vector<ImzMLSpectrumIndex>& ImzMLSpectrumDecoder::getIndex() const
{
  return index_;
}

const MSSpectrum& ImzMLSpectrumDecoder::getSpectrumMetadata(Size i) const
{
  if (i >= index_.size())
  {
    throw Exception::IndexOverflow(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                   static_cast<SignedSize>(i), static_cast<SignedSize>(index_.size()));
  }
  return spectra_[i];
}

const ExperimentalSettings& ImzMLSpectrumDecoder::getExperimentalSettings() const
{
  return spectra_.getExperimentalSettings();
}

const std::string& ImzMLSpectrumDecoder::getIbdPath() const
{
  return ibd_path_;
}

// Decode m/z and intensity into 's'. Deliberately does not sort: callers attach
// auxiliary arrays first and sort afterwards, so FloatDataArrays stay aligned
// with peak order.
void ImzMLSpectrumDecoder::decodePeaksInto_(FILE* ibd, const ImzMLSpectrumIndex& e, MSSpectrum& s) const
{
  if (e.mz_compressed || e.int_compressed)
  {
    throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, ibd_path_,
      "Compressed external m/z or intensity arrays are not supported "
      "(need uncompressed MS:1000576). Re-export without compression.");
  }

  std::vector<double> mz_vec = readMz_(ibd, e);
  std::vector<float> int_vec = readInt_(ibd, e);

  if (mz_vec.size() != int_vec.size())
  {
    throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, ibd_path_,
                                "m/z and intensity array length mismatch at pixel ("
                                  + StringConversions::toString(e.x) + "," + StringConversions::toString(e.y) + "," + StringConversions::toString(e.z) + "): mz=" + StringConversions::toString(mz_vec.size())
                                  + " intensity=" + StringConversions::toString(int_vec.size()));
  }

  const std::size_t n = mz_vec.size();
  if (n == 0 && (e.mz_length > 0 || e.int_length > 0))
  {
    throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, ibd_path_,
                                "failed to decode spectrum peaks from .ibd");
  }
  s.resize(n);
  for (std::size_t k = 0; k < n; ++k)
  {
    s[k].setMZ(mz_vec[k]);
    s[k].setIntensity(int_vec[k]);
  }
}

MSSpectrum ImzMLSpectrumDecoder::decode(FILE* ibd, Size i, Arrays arrays) const
{
  MSSpectrum s = getSpectrumMetadata(i); // metadata incl. coordinate_x/y/z and empty data arrays; peaks and values follow
  // stable-index rule: a filtered spectrum is never read from the .ibd
  if (s.metaValueExists(MSImagingKeys::FILTERED_BY_LOAD_OPTION))
  {
    return s;
  }
  const ImzMLSpectrumIndex& e = index_[i];

  decodePeaksInto_(ibd, e, s);
  const std::size_t n = s.size();

  // Attach auxiliary external arrays (ion mobility, …) before any sortByPosition
  // so FloatDataArrays stay aligned with peak order.
  for (const ImzMLSpectrumIndex::AuxArray& aux : e.aux)
  {
    if (arrays == Arrays::PeaksOnly
        || (arrays == Arrays::PeaksAndMobility && mobility_array_names_.count(aux.name) == 0))
    {
      continue;
    }
    if (aux.compressed)
    {
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, ibd_path_,
        "Compressed external auxiliary array '" + aux.name
        + "' is not supported (IMS:1000104 encoded length="
        + StringConversions::toString(aux.encoded_bytes) + ")");
    }
    // no warning: several threads decode at once and the logger is not thread-safe (open() warned)
    if (!ImzMLSpectrumRules::isLoadableAuxArray(aux.name, aux.length, aux.type, n, false, e.x, e.y, e.z))
    {
      continue;
    }
    std::vector<float> values; // exactly aux.length values (readAuxArray throws otherwise)
    ImzMLBinaryIO::readAuxArray(ibd, aux.offset, aux.length, aux.type, values, ibd_path_, aux.name);
    ImzMLSpectrumRules::attachAuxArray(s, aux.name, aux.unit_accession, values);
  }
  // Same as ImzMLInterceptConsumer: drop the arrays no .ibd values went into.
  ImzMLSpectrumRules::pruneEmptyDataArrays(s);

  return s;
}

std::vector<double> ImzMLSpectrumDecoder::readMz_(FILE* ibd, const ImzMLSpectrumIndex& e) const
{
  std::vector<double> out;
  if (!e.mz_length)
  {
    return out;
  }
  ImzMLBinaryIO::readMzArray(ibd, e.mz_offset, e.mz_length, e.mz_type, out, ibd_path_);
  return out;
}

std::vector<float> ImzMLSpectrumDecoder::readInt_(FILE* ibd, const ImzMLSpectrumIndex& e) const
{
  std::vector<float> out;
  if (!e.int_length)
  {
    return out;
  }
  ImzMLBinaryIO::readIntArray(ibd, e.int_offset, e.int_length, e.int_type, out, ibd_path_);
  return out;
}

} // namespace Internal
} // namespace OpenMS
