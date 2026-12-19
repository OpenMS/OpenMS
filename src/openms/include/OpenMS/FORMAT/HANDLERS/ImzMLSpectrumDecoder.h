// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Aditya Sarna, Patrick Boschmann $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/CONCEPT/Types.h>
#include <OpenMS/FORMAT/HANDLERS/ImzMLHandlerHelper.h>
#include <OpenMS/FORMAT/OPTIONS/PeakFileOptions.h>
#include <OpenMS/KERNEL/MSExperiment.h>

#include <cstdio>
#include <string>
#include <unordered_set>
#include <vector>

namespace OpenMS
{
namespace Internal
{
  /**
    @brief Decodes single spectra of an imzML file from its @c .ibd, by spectrum index.

    open() parses the XML once into the per-spectrum @c .ibd index, the metadata of every
    spectrum (without peaks) and the experimental settings. decode() then reads one spectrum
    from the @c .ibd. The decoder has no file handle of its own: the caller passes one to
    decode(), so several threads can decode at once with one handle each. It builds no
    geometry.

    The index holds every spectrum of the file whatever the options; the stored metadata of a
    spectrum that an MS-level, retention-time or precursor filter of the options rejects
    carries @c filtered_by_load_option and has no data arrays.
  */
  class OPENMS_DLLAPI ImzMLSpectrumDecoder
  {
  public:
    /// Which arrays decode() reads besides the peaks.
    enum class Arrays
    {
      PeaksOnly,        ///< no auxiliary array
      PeaksAndMobility, ///< the ion mobility arrays
      All               ///< every loadable auxiliary array
    };

    /**
      @brief Parses an imzML file into a decoder.

      Opens the @c .ibd and checks its UUID against the XML in every case, also for a
      metadata-only option; a mismatch is a warning, as for ImzMLFile::load(). For each spectrum
      that the options do not filter, a warning names every uncompressed auxiliary array whose
      length is not 0 and differs from the peak count, or whose data type is missing or unsupported;
      decode() skips such an array. The warning comes once, here, whatever @p arrays a later
      decode() uses. A compressed auxiliary array gets no warning: decode() throws when @p arrays
      includes it.

      @param[in] imzml_path        Path to the @c .imzML file.
      @param[in] options           Options of the parse; they decide which spectra are filtered.
      @param[in] ibd_path_override Path to the @c .ibd; inferred from @p imzml_path when empty.
      @return The decoder.
      @throws Exception::FileNotFound if the @c .imzML or the @c .ibd cannot be opened.
      @throws Exception::ParseError if the XML is malformed, or if an m/z or intensity array lacks
              @c IMS:1000101 "external data" (see ImzMLFile), also for a metadata-only option.
    */
    static ImzMLSpectrumDecoder open(const std::string& imzml_path, const PeakFileOptions& options,
                                     const std::string& ibd_path_override = "");

    /// @brief Number of spectra in the file.
    Size size() const;

    /// @brief Dataset-level imaging metadata.
    const ImzMLMeta& getMeta() const;

    /// @brief Per-spectrum @c .ibd index, one entry per spectrum.
    const std::vector<ImzMLSpectrumIndex>& getIndex() const;

    /**
      @brief The metadata of spectrum @p i, without peaks; its data arrays are empty.
      @throws Exception::IndexOverflow if @p i is not below size().
    */
    const MSSpectrum& getSpectrumMetadata(Size i) const;

    /// @brief Experimental settings of the file, with the @c imzml: MetaValues.
    const ExperimentalSettings& getExperimentalSettings() const;

    /// @brief The resolved path of the @c .ibd.
    const std::string& getIbdPath() const;

    /**
      @brief Reads spectrum @p i from the @c .ibd.

      Returns the spectrum with its metadata and the selected arrays, unsorted. Its IM peak
      type is the one stored at parse time for every @p arrays. A spectrum that the options
      filter is returned as stored, empty, without reading the @c .ibd.

      @param[in] ibd    An open handle of getIbdPath(), used by this call only.
      @param[in] i      Spectrum index.
      @param[in] arrays Which auxiliary arrays to read.
      @return The spectrum.
      @throws Exception::IndexOverflow if @p i is not below size().
      @throws Exception::ParseError if an array to read is compressed or cannot be read.
    */
    MSSpectrum decode(FILE* ibd, Size i, Arrays arrays = Arrays::All) const;

  private:
    ImzMLSpectrumDecoder() = default;

    void decodePeaksInto_(FILE* ibd, const ImzMLSpectrumIndex& e, MSSpectrum& s) const;
    std::vector<double> readMz_(FILE* ibd, const ImzMLSpectrumIndex& e) const;
    std::vector<float> readInt_(FILE* ibd, const ImzMLSpectrumIndex& e) const;

    ImzMLMeta meta_;
    std::vector<ImzMLSpectrumIndex> index_;
    /// Per-spectrum metadata (no peaks) and dataset settings from the same parse as index_;
    /// spectra_[i] belongs to index_[i]. decode() starts from a copy of it.
    MSExperiment spectra_;
    std::string ibd_path_;
    /// Names of the auxiliary arrays of the index that are ion mobility arrays, set in open().
    std::unordered_set<std::string> mobility_array_names_;
  };

} // namespace Internal
} // namespace OpenMS
