// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Patrick Boschmann $
// --------------------------------------------------------------------------

#include <OpenMS/FORMAT/ImzMLImagingReader.h>

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/FORMAT/HANDLERS/ImzMLSpectrumDecoder.h>
#include <OpenMS/IMAGING/MSImagingKeys.h>
#include <OpenMS/SYSTEM/PathUtils.h>

#include <algorithm>
#include <cstdio>

namespace OpenMS
{

using Internal::ImzMLSpectrumDecoder;

/// The state of a reader; immutable after construction and read by several threads at once.
struct ImzMLImagingReader::Impl
{
  Impl(const std::string& path, const PeakFileOptions& opts, const std::string& ibd_path) :
    decoder(ImzMLSpectrumDecoder::open(path, opts, ibd_path)),
    // as ImzMLFile::load(): setFillData(false) asks for no peaks as well
    metadata_only(opts.getMetadataOnly() || ! opts.getFillData()),
    sort_by_mz(opts.getSortSpectraByMZ())
  {
    // as ImzMLFile::load(MSImagingExperiment&): one record per index entry, in file order
    const std::vector<ImzMLSpectrumIndex>& index = decoder.getIndex();
    records.reserve(index.size());
    for (Size i = 0; i < index.size(); ++i)
    {
      const ImzMLSpectrumIndex& e = index[i];
      // the handler rejects a coordinate above INT_MAX while parsing (ImzMLHandler.cpp), so the casts keep the value
      records.push_back({FileCoord {static_cast<Int>(e.x), static_cast<Int>(e.y), static_cast<Int>(e.z)}, SpectrumIndex(i),
                         decoder.getSpectrumMetadata(i).metaValueExists(MSImagingKeys::FILTERED_BY_LOAD_OPTION)});
    }
    // the warning of ImzMLFile::load(MSImagingExperiment&)
    if (! records.empty()
        && std::all_of(records.begin(), records.end(), [](const CoordinateRecord& r) { return r.filtered; }))
    {
      OPENMS_LOG_WARN << "imzML: the load options emptied all " << records.size() << " spectra of '" << path
                      << "', so the imaging experiment has no pixels." << std::endl;
    }
  }

  const ImzMLSpectrumDecoder decoder;
  const bool metadata_only;
  const bool sort_by_mz;
  std::vector<CoordinateRecord> records; ///< filled in the constructor, read only afterwards
};

namespace
{
  /// The arrays of the decoder that deliver at least @p content.
  ImzMLSpectrumDecoder::Arrays arraysFor(SpectrumContent content)
  {
    const unsigned bits = static_cast<unsigned>(content);
    const unsigned known = static_cast<unsigned>(SpectrumContent::Peaks | SpectrumContent::IonMobility);
    if ((bits & ~known) != 0) return ImzMLSpectrumDecoder::Arrays::All; // Full, or a bit this reader does not know
    if ((bits & static_cast<unsigned>(SpectrumContent::IonMobility)) != 0) return ImzMLSpectrumDecoder::Arrays::PeaksAndMobility;
    return ImzMLSpectrumDecoder::Arrays::PeaksOnly;
  }

  /// A cursor backend: its own handle on the .ibd, opened at the first read that needs it, and one spectrum buffer.
  class ImzMLBackend final : public SpectrumCursor::Backend
  {
  public:
    ImzMLBackend(const ImzMLSpectrumDecoder& decoder, bool metadata_only, bool sort_by_mz, ImzMLSpectrumDecoder::Arrays arrays) :
      decoder_(decoder), metadata_only_(metadata_only), sort_by_mz_(sort_by_mz), arrays_(arrays)
    {
    }

    ~ImzMLBackend() override
    {
      if (ibd_ != nullptr) std::fclose(ibd_);
    }

    const MSSpectrum& read(SpectrumIndex k) override
    {
      const Size i = k.value();
      const MSSpectrum& metadata = decoder_.getSpectrumMetadata(i);
      // a metadata-only option, or a spectrum the options filter (stable-index rule): the stored metadata, no .ibd read
      if (metadata_only_ || metadata.metaValueExists(MSImagingKeys::FILTERED_BY_LOAD_OPTION))
      {
        spectrum_ = metadata;
        return spectrum_;
      }
      if (ibd_ == nullptr)
      {
        ibd_ = PathUtils::fopen(decoder_.getIbdPath(), "rb");
        if (ibd_ == nullptr)
        {
          throw Exception::FileNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, decoder_.getIbdPath());
        }
      }
      MSSpectrum s = decoder_.decode(ibd_, i, arrays_);
      // as the loader (ImzMLHandler); sortByPosition() keeps the data arrays aligned with the peaks
      if (sort_by_mz_ && ! s.isSorted()) s.sortByPosition();
      spectrum_ = std::move(s);
      return spectrum_;
    }

  private:
    const ImzMLSpectrumDecoder& decoder_;
    const bool metadata_only_;
    const bool sort_by_mz_;
    const ImzMLSpectrumDecoder::Arrays arrays_;
    std::FILE* ibd_ = nullptr;
    MSSpectrum spectrum_;
  };
} // namespace

ImzMLImagingReader::ImzMLImagingReader(const std::string& path, const PeakFileOptions& options, const std::string& ibd_path) :
  impl_(std::make_unique<const Impl>(path, options, ibd_path))
{
}

ImzMLImagingReader::~ImzMLImagingReader() = default;

Size ImzMLImagingReader::getNrSpectra() const
{
  return impl_->decoder.size();
}

std::vector<CoordinateRecord> ImzMLImagingReader::getCoordinates() const
{
  return impl_->records;
}

PixelSize ImzMLImagingReader::getPixelSize() const
{
  const ImzMLMeta& meta = impl_->decoder.getMeta();
  return PixelSize {meta.pixel_size_x, meta.pixel_size_y, meta.pixel_size_unit};
}

const ExperimentalSettings& ImzMLImagingReader::getExperimentalSettings() const
{
  return impl_->decoder.getExperimentalSettings();
}

std::unique_ptr<SpectrumCursor::Backend> ImzMLImagingReader::makeCursorBackend(SpectrumContent content) const
{
  return std::make_unique<ImzMLBackend>(impl_->decoder, impl_->metadata_only, impl_->sort_by_mz, arraysFor(content));
}

} // namespace OpenMS
