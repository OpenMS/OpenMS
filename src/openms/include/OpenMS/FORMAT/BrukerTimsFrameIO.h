// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Patrick Boschmann $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/config.h>

#ifdef WITH_OPENTIMS

#include <OpenMS/CONCEPT/Types.h>
#include <OpenMS/FORMAT/BrukerTimsFile.h>

#include <functional>
#include <memory>
#include <string>

namespace OpenMS
{
  class ExperimentalSettings;
  class MSSpectrum;

  namespace Internal
  {
    /**
      @brief Frame-by-frame access to the Bruker TDF or TSF data of a .d directory or '.d.zip' archive; internal, for
      BrukerTimsImagingReader.

      Construction opens the data once (a '.d.zip' archive is unpacked into a temporary directory that the object owns
      until it is destroyed), reads the experimental settings and the table of all frames in frame-id order, and decides
      for each frame whether it is inside the frame and retention-time ranges of the configuration, by the rule of the
      loader of its format (BrukerTimsFile::load()). read() then reads one frame into a spectrum, with state that the
      caller owns, one per cursor; several threads may call read() at the same time, each with its own State.

      A read of TDF data uses the const frame decode of opentims, and read() takes no lock. When the converters are
      those of the Bruker SDK, each of their calls into the SDK holds opentims' process-wide bruker_api_mutex(), since the
      SDK cannot be called by several threads at once; the same holds for the loaders of BrukerTimsFile.

      Neither copyable nor movable.
    */
    class OPENMS_DLLAPI BrukerFrameSource
    {
    public:
      /// One frame of the frame table
      struct FrameInfo
      {
        Int id = 0;       ///< Frames.Id
        double time = 0;  ///< Frames.Time (s)
        int ms_level = 1; ///< 1 for MsMsType 0, else 2
        bool in_range = true; ///< inside the frame and retention-time ranges of the configuration
      };

      /// The per-cursor state of read(): decompression context and buffers (TDF), or a stream on analysis.tsf_bin and
      /// scratch buffers (TSF). Defined in the source file.
      struct State;

      /**
        @brief Opens the data in @p path with @p config.

        The data is opened and the settings are filled as BrukerTimsFile::load() does with @p config, which also decides
        about the options that do not apply to TSF data (it throws Exception::InvalidParameter for them). The ranges of
        @p config select frames: a frame outside them is reported with @p in_range false. Every other option is used as
        BrukerTimsFile::load() uses it in export mode FRAME, or not at all (the caller decides which options it accepts).
        SQLite and other standard exceptions leave as Exception::ParseError, as from BrukerTimsFile::load().

        @param[in] path   The .d directory or '.d.zip' archive.
        @param[in] config The configuration.
        @param[in] check_unpacked For a '.d.zip' archive, if set: called with the directory it was unpacked into, before
                                  the data is opened; an OpenMS exception it throws passes through unchanged.
        @throws Exception::ParseError if a frame id is negative or above INT_MAX, and as BrukerTimsFile::load()
        @throws Exception::FileNotReadable as BrukerTimsFile::load()
        @throws Exception::InvalidParameter as BrukerTimsFile::load()
      */
      BrukerFrameSource(const std::string& path, const BrukerTimsFile::Config& config,
                        const std::function<void(const std::string& d_path)>& check_unpacked = {});

      ~BrukerFrameSource();

      BrukerFrameSource(const BrukerFrameSource&) = delete;
      BrukerFrameSource& operator=(const BrukerFrameSource&) = delete;
      BrukerFrameSource(BrukerFrameSource&&) = delete;
      BrukerFrameSource& operator=(BrukerFrameSource&&) = delete;

      /// @brief Number of frames (rows of the Frames table).
      /// @return The number of frames.
      Size frameCount() const;

      /// @brief Frame @p k in frame-id order; @p k is below frameCount().
      /// @param[in] k Position in the frame table.
      /// @return The frame.
      const FrameInfo& frame(Size k) const;

      /// @brief The absolute .d directory the data is read from: for a '.d.zip' archive the directory it was unpacked
      /// into, which exists while the object lives.
      /// @return Const reference to the path; valid while the object lives.
      const std::string& dPath() const;

      /// @brief The experimental settings, as BrukerTimsFile::load() fills them, with the calibration meta values.
      /// @return Const reference to the settings; valid while the object lives.
      const ExperimentalSettings& settings() const;

      /// @brief A new state for read(); one per cursor.
      /// @return The state.
      std::shared_ptr<State> makeState() const;

      /**
        @brief Reads frame @p k into @p out.

        A frame that is not in range gets RT, MS level, spectrum type CENTROID and native ID only. A frame in range gets
        also the drift-time unit (TDF), polarity, scan window, spot name ("maldi_spot_id") and, for a TSF MS/MS frame,
        the precursor, as the loaders set them, and its peaks: for TDF in m/z order with, if @p with_mobility, the 1/K0
        array (IM peak type IM_PROFILE in either case); for TSF the line spectrum. With an ion-mobility range in the
        configuration, the 1/K0 of the peaks are computed whatever @p with_mobility says, the peaks outside the range
        are removed, and then the array is removed if @p with_mobility is false. The spectrum is sorted by m/z.

        @param[in]     k             Position in the frame table, below frameCount().
        @param[in]     with_mobility Deliver the 1/K0 array of TDF data.
        @param[in,out] state         The caller's state, from makeState() of this object.
        @param[out]    out           The spectrum; replaced.
        @throws Exception::ParseError if the frame data cannot be read or decoded
        @throws Exception::FileNotReadable if analysis.tsf_bin cannot be opened (TSF)
      */
      void read(Size k, bool with_mobility, State& state, MSSpectrum& out) const;

    private:
      struct Impl;
      std::unique_ptr<Impl> impl_; ///< never null
    };
  } // namespace Internal
} // namespace OpenMS

#endif // WITH_OPENTIMS
