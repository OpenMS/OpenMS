// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Aditya Sarna, Patrick Boschmann $
// --------------------------------------------------------------------------

#include <OpenMS/KERNEL/OnDiscImzMLExperiment.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/FORMAT/ImzMLFile.h>
#include <OpenMS/FORMAT/HANDLERS/ImzMLHandlerHelper.h>
#include <OpenMS/IMAGING/MSImagingGeometry.h>
#include <OpenMS/IMAGING/IonImage.h>
#include <OpenMS/IMAGING/IonImageExtraction.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/SYSTEM/PathUtils.h>

#include <cmath>
#include <cstdio>
#include <numeric>
#include <utility>

namespace OpenMS
{

struct OnDiscImzMLExperiment::Impl
{
  FILE* ibd_ {nullptr};
  ImzMLMeta meta_;
  std::vector<ImzMLSpectrumIndex> index_;
  // Per-spectrum metadata (no peaks) and dataset settings from the same parse as index_;
  // spectra_[i] belongs to index_[i]. decodeSpectrum() starts from a copy of it. Empty when
  // opened with skip_metadata.
  MSExperiment spectra_;

  // Standard 2D imaging geometry (pixel grid + (x,y)->spectrum index), shared with
  // the in-memory path. Built eagerly in open(): it is an in-memory O(n) pass over
  // the already-parsed index (no .ibd reads), negligible next to the XML parse open()
  // already performs — only peak decoding is worth deferring. Building it at open()
  // also surfaces a structurally broken coordinate grid (duplicate / <1 coords) there;
  // both are always warned about, never thrown.
  MSImagingGeometry geometry_;

  bool is_open_ {false};
  bool skip_metadata_ {false}; // open(..., skip_metadata): spectra_ stays empty
  std::string ibd_path_;

  ~Impl()
  {
    if (ibd_)
    {
      fclose(ibd_);
      ibd_ = nullptr;
    }
  }

  // Populate geometry_ directly from the parsed index via the single shared builder in
  // ImzMLFile, so the on-disc and in-memory paths cannot diverge.
  void buildGeometry_()
  {
    ImzMLFile::buildImagingGeometry(index_, meta_, geometry_);
  }

  // Decode m/z and intensity into 's'. Deliberately does not sort: callers attach
  // auxiliary arrays first and sort afterwards, so FloatDataArrays stay aligned
  // with peak order.
  void decodePeaksInto_(const ImzMLSpectrumIndex& e, MSSpectrum& s) const
  {
    if (e.mz_compressed || e.int_compressed)
    {
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, ibd_path_,
        "Compressed external m/z or intensity arrays are not supported "
        "(need uncompressed MS:1000576). Re-export without compression.");
    }

    std::vector<double> mz_vec = readMz_(e);
    std::vector<float> int_vec = readInt_(e);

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

  MSSpectrum decodeSpectrum(std::size_t i) const
  {
    const ImzMLSpectrumIndex& e = index_[i];
    MSSpectrum s;
    if (skip_metadata_)
    {
      s.setMetaValue("imzml:x", static_cast<Int>(e.x));
      s.setMetaValue("imzml:y", static_cast<Int>(e.y));
      s.setMetaValue("imzml:z", static_cast<Int>(e.z));
    }
    else
    {
      s = spectra_[i]; // metadata incl. imzml:x/y/z and empty data arrays; peaks and values follow
    }

    decodePeaksInto_(e, s);
    const std::size_t n = s.size();

    // Attach auxiliary external arrays (ion mobility, …) before sortByPosition
    // so FloatDataArrays stay aligned with peak order.
    for (const ImzMLSpectrumIndex::AuxArray& aux : e.aux)
    {
      if (aux.compressed)
      {
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, ibd_path_,
          "Compressed external auxiliary array '" + aux.name
          + "' is not supported (IMS:1000104 encoded length="
          + StringConversions::toString(aux.encoded_bytes) + ")");
      }
      if (!ImzMLSpectrumRules::isLoadableAuxArray(aux.name, aux.length, aux.type, n, true, e.x, e.y, e.z))
      {
        continue;
      }
      std::vector<float> values; // exactly aux.length values (readAuxArray throws otherwise)
      ImzMLBinaryIO::readAuxArray(ibd_, aux.offset, aux.length, aux.type, values, ibd_path_, aux.name);
      ImzMLSpectrumRules::attachAuxArray(s, aux.name, aux.unit_accession, values);
    }
    // Same as ImzMLInterceptConsumer: drop the arrays no .ibd values went into.
    ImzMLSpectrumRules::pruneEmptyDataArrays(s);

    // Same rule as ImzMLInterceptConsumer after its .ibd fill (the parsed type comes with
    // the spectrum metadata). Without metadata (skip_metadata) the declared type is unknown,
    // so the IM peak type stays UNKNOWN rather than a guess.
    if (!skip_metadata_)
    {
      ImzMLSpectrumRules::applyIMPeakType(s, s.containsIMData());
    }

    s.sortByPosition();
    return s;
  }

  // Ion image extraction only sums intensities inside an m/z window (via
  // MZBegin/MZEnd), so skip the auxiliary array reads and the pixel MetaValues
  // that decodeSpectrum() has to produce.
  MSSpectrum decodePeaks(std::size_t i) const
  {
    MSSpectrum s;
    decodePeaksInto_(index_[i], s);
    s.sortByPosition();
    return s;
  }

  std::vector<double> readMz_(const ImzMLSpectrumIndex& e) const
  {
    std::vector<double> out;
    if (!e.mz_length)
    {
      return out;
    }
    ImzMLBinaryIO::readMzArray(ibd_, e.mz_offset, e.mz_length, e.mz_type, out, ibd_path_);
    return out;
  }

  std::vector<float> readInt_(const ImzMLSpectrumIndex& e) const
  {
    std::vector<float> out;
    if (!e.int_length)
    {
      return out;
    }
    ImzMLBinaryIO::readIntArray(ibd_, e.int_offset, e.int_length, e.int_type, out, ibd_path_);
    return out;
  }
};

OnDiscImzMLExperiment::OnDiscImzMLExperiment()
  : pimpl_(std::make_unique<Impl>())
{
}

OnDiscImzMLExperiment::~OnDiscImzMLExperiment() = default;

OnDiscImzMLExperiment::OnDiscImzMLExperiment(OnDiscImzMLExperiment&& other)
  : pimpl_(std::move(other.pimpl_))
{
  other.pimpl_ = std::make_unique<Impl>();
}

OnDiscImzMLExperiment& OnDiscImzMLExperiment::operator=(OnDiscImzMLExperiment&& other)
{
  if (this != &other)
  {
    close();
    pimpl_ = std::move(other.pimpl_);
    other.pimpl_ = std::make_unique<Impl>();
  }
  return *this;
}

void OnDiscImzMLExperiment::open(const std::string& imzml_path, const std::string& ibd_path_override, bool skip_metadata)
{
  // Reset in place rather than replacing pimpl_, so a getGeometry() reference (e.g. pyOpenMS
  // geometry_view()) stays valid across open()/close() on the same object (moving the object does not keep it).
  close();

  try
  {
    ImzMLFile f;
    f.setLogType(ProgressLogger::NONE);
    if (skip_metadata)
    { // parsed with the index, then released at the end of this scope
      MSExperiment discarded;
      f.loadSpectraIndex(imzml_path, pimpl_->meta_, pimpl_->index_, discarded, ibd_path_override);
    }
    else
    {
      f.loadSpectraIndex(imzml_path, pimpl_->meta_, pimpl_->index_, pimpl_->spectra_, ibd_path_override);
    }

    // Build the 2D imaging geometry up front (in-memory pass over the index, no .ibd
    // reads). Coordinate-grid problems surface here; only peak decode stays lazy.
    pimpl_->buildGeometry_();

    pimpl_->ibd_path_ = ibd_path_override.empty() ? pimpl_->meta_.ibd_file_path : ibd_path_override;
    if (pimpl_->ibd_path_.empty())
    {
      std::string lower = imzml_path;
      StringUtils::toLower(lower);
      pimpl_->ibd_path_ = StringUtils::hasSuffix(lower, ".imzml")
                            ? imzml_path.substr(0, imzml_path.size() - 6) + ".ibd"
                            : imzml_path + ".ibd";
    }

    pimpl_->ibd_ = PathUtils::fopen(pimpl_->ibd_path_, "rb");
    if (!pimpl_->ibd_)
      throw Exception::FileNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, pimpl_->ibd_path_);

    pimpl_->skip_metadata_ = skip_metadata;
    pimpl_->is_open_ = true;
  }
  catch (...)
  { // a failed open leaves the object closed and empty, not half-loaded
    close();
    throw;
  }
}

void OnDiscImzMLExperiment::close() noexcept
{
  if (pimpl_->ibd_)
  {
    fclose(pimpl_->ibd_);
    pimpl_->ibd_ = nullptr;
  }
  pimpl_->is_open_ = false;
  // Release everything open() built (fresh containers free the capacity, which clear() keeps), so no
  // getter describes a dataset that is no longer open.
  pimpl_->geometry_ = MSImagingGeometry(); // assigned in place: getGeometry() references stay valid
  pimpl_->spectra_ = MSExperiment();
  std::vector<ImzMLSpectrumIndex>().swap(pimpl_->index_);
  pimpl_->meta_ = ImzMLMeta();
  pimpl_->ibd_path_.clear();
  pimpl_->skip_metadata_ = false;
}

bool OnDiscImzMLExperiment::isOpen() const noexcept
{
  return pimpl_->is_open_;
}

std::size_t OnDiscImzMLExperiment::getNrSpectra() const noexcept
{
  return pimpl_->index_.size();
}

const ImzMLSpectrumIndex& OnDiscImzMLExperiment::getIndex(std::size_t i) const
{
  if (i >= pimpl_->index_.size())
    throw Exception::IndexOverflow(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                   static_cast<SignedSize>(i),
                                   static_cast<SignedSize>(pimpl_->index_.size()));
  return pimpl_->index_[i];
}

MSSpectrum OnDiscImzMLExperiment::getSpectrum(std::size_t i) const
{
  if (i >= pimpl_->index_.size())
    throw Exception::IndexOverflow(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                   static_cast<SignedSize>(i),
                                   static_cast<SignedSize>(pimpl_->index_.size()));
  if (!pimpl_->ibd_)
    throw Exception::FileNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, pimpl_->ibd_path_);
  return pimpl_->decodeSpectrum(i);
}

MSSpectrum OnDiscImzMLExperiment::getSpectrumAtCoord(uint32_t x, uint32_t y, uint32_t z) const
{
  if (!pimpl_->ibd_)
    throw Exception::FileNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, pimpl_->ibd_path_);

  // imzML coordinates are 1-based; the shared MSImagingGeometry is 0-based and models
  // only the z == 1 plane. Convert and look up there.
  if (z == 1 && x >= 1 && y >= 1)
  {
    const MSImagingGeometry& geom = pimpl_->geometry_; // built during open()
    if (geom.hasPixel(x - 1, y - 1))
    {
      return getSpectrum(geom.getSpectrumIndex(x - 1, y - 1));
    }
  }
  throw Exception::ElementNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                   "(" + StringConversions::toString(x) + "," + StringConversions::toString(y) + "," + StringConversions::toString(z) + ")");
}

IonImage OnDiscImzMLExperiment::extractIonImage(double mz, double tolerance_ppm) const
{
  if (!pimpl_->ibd_)
    throw Exception::FileNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, pimpl_->ibd_path_);

  std::vector<Size> all(pimpl_->geometry_.getNumberOfPixels());
  std::iota(all.begin(), all.end(), Size(0));
  return Internal::extractIonImage(pimpl_->geometry_, mz, tolerance_ppm, all, pimpl_->index_.size(),
                                   [this](Size i) -> MSSpectrum { return pimpl_->decodePeaks(i); });
}

IonImage OnDiscImzMLExperiment::extractIonImage(double mz, double tolerance_ppm, Size region_id) const
{
  if (!pimpl_->ibd_)
    throw Exception::FileNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, pimpl_->ibd_path_);

  // getRegionPixels throws Exception::ElementNotFound for an unknown region_id.
  const std::vector<Size> region = pimpl_->geometry_.getRegionPixels(region_id);
  return Internal::extractIonImage(pimpl_->geometry_, mz, tolerance_ppm, region, pimpl_->index_.size(),
                                   [this](Size i) -> MSSpectrum { return pimpl_->decodePeaks(i); });
}

const MSImagingGeometry& OnDiscImzMLExperiment::getGeometry() const
{
  return pimpl_->geometry_;
}

MSImagingGeometry& OnDiscImzMLExperiment::getGeometry()
{
  return pimpl_->geometry_;
}

const ImzMLMeta& OnDiscImzMLExperiment::getImzMLMeta() const noexcept
{
  return pimpl_->meta_;
}

const ExperimentalSettings& OnDiscImzMLExperiment::getExperimentalSettings() const
{
  return pimpl_->spectra_.getExperimentalSettings();
}

uint32_t OnDiscImzMLExperiment::gridWidth() const noexcept
{
  return pimpl_->meta_.max_count_x;
}

uint32_t OnDiscImzMLExperiment::gridHeight() const noexcept
{
  return pimpl_->meta_.max_count_y;
}

} // namespace OpenMS
