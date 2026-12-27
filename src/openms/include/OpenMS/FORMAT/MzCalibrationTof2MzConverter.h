// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause

#pragma once

#include <OpenMS/config.h>

#ifdef WITH_OPENTIMS

#include <OpenMS/OpenMSConfig.h>
#include <opentims++/tof2mz_converter.h>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace OpenMS
{

  /**
   * @brief Per-frame TOF index -> m/z converter using the Bruker MzCalibration table.
   *
   * opentims' OpenSourceTof2MzConverter interpolates linearly in sqrt(m/z) between
   * MzAcqRangeLower/Upper and ignores the calibration stored in analysis.tdf. This
   * converter applies the stored calibration instead, with the per-frame temperature
   * correction. The formula follows rustims (rustdf/src/data/calibration.rs, MIT
   * licence), reimplemented here:
   *
   *   tc = 1 + (dC1 * (T1 - Frames.T1) + dC2 * (T2 - Frames.T2)) / 1e6
   *   b  = sqrt(1e12 / (C1 * tc)),  c2 = C2 / tc
   *   t  = tof_index * DigitizerTimebase + DigitizerDelay
   *   solve t = C0 + b*s + c2*s^2 + c3*s^3 for s,  m/z = s^2 - c4
   *
   * T1, T2, dC1, dC2 and C0..C4 come from the MzCalibration row of the frame,
   * Frames.T1 and Frames.T2 from the frame itself.
   *
   * - ModelType 1: c3 = C3 and c4 = C4. Matches the Bruker SDK to better than
   *   1e-4 ppm on the data checked (27 runs, 2017-2026).
   * - ModelType 2: the C3/C4 columns repeat C0/C2 and are ignored (c3 = c4 = 0).
   *   In addition, a polynomial in m/z is subtracted inside the calibrant range:
   *
   *     m/z = m - sum_{k=0}^{n-1} C(8+k) * m^k   for C5 <= m <= C6 (m: m/z from above)
   *
   *   C5/C6 are the lower/upper limit of the calibrant range, C7 the number n of
   *   coefficients, and C8..C(7+n) the n coefficients, of m^0 first (n = 7, in C8..C14,
   *   in analysis.tdf; up to 11, in C8..C18, in the calibration states of
   *   calibration.sqlite). This is the high precision calibration
   *   (HPC) correction as implemented for Bruker flex data by readBrukerFlexData
   *   (R/hpc-functions.R, GPL-3; HPC principle: Gobom et al., Anal. Chem. 74 (2002)
   *   3915-3923), with the column mapping used by mzPeakConverter
   *   (src/bruker_native.rs, MIT licence); reimplemented here. Inside the calibrant
   *   range the result matches the Bruker SDK; within about 4 m/z units outside its
   *   limits, m/z can deviate by up to a few ppm (max 1.3-7.8 ppm on the four runs
   *   checked).
   *
   * Thread safety: immutable after construction. convert() and inverse_convert()
   * are safe for concurrent calls.
   */
  class OPENMS_DLLAPI MzCalibrationTof2MzConverter : public Tof2MzConverter
  {
  public:
    /// ModelType 2 correction: polynomial in m/z subtracted inside [low, high] (columns C5 to C(7+n), n = C7)
    struct Correction
    {
      double low = 0.0;  ///< C5: lower limit of the calibrant range
      double high = 0.0; ///< C6: upper limit of the calibrant range
      std::vector<double> coefficients; ///< the n = C7 coefficients in C8..C(7+n), of m^0 first (empty = no correction)
    };

    /// One row of the MzCalibration table.
    struct Calibration
    {
      int model_type = 0;
      double digitizer_timebase = 0.0;
      double digitizer_delay = 0.0;
      double t1 = 0.0; ///< reference temperature 1
      double t2 = 0.0; ///< reference temperature 2
      double dc1 = 0.0; ///< temperature coefficient for T1 (ppm per degree)
      double dc2 = 0.0; ///< temperature coefficient for T2 (ppm per degree)
      double c0 = 0.0, c1 = 0.0, c2 = 0.0, c3 = 0.0, c4 = 0.0;
      Correction correction; ///< ModelType 2 only
    };

    /// Calibration of one frame after the temperature correction.
    struct FrameModel
    {
      double timebase = 0.0;
      double delay = 0.0;
      double c0 = 0.0;
      double b = 0.0;  ///< sqrt(1e12 / (C1 * tc))
      double c2 = 0.0; ///< C2 / tc
      double c3 = 0.0;
      double c4 = 0.0;
      Correction correction; ///< ModelType 2 only
    };

    /// Applies the temperature correction for a frame with temperatures @p frame_t1 and @p frame_t2.
    static FrameModel makeFrameModel(const Calibration& cal, double frame_t1, double frame_t2);

    /// @param[in] frame_models  Model for each frame, indexed by frame_id (1-based; index 0 unused). Must not be empty.
    /// @param[in] description   Description returned by description(); empty means a default string is used.
    explicit MzCalibrationTof2MzConverter(std::vector<FrameModel> frame_models, std::string description = "");

    void convert(uint32_t frame_id, double* mzs, const double* tofs, uint32_t size) override;
    void convert(uint32_t frame_id, double* mzs, const uint32_t* tofs, uint32_t size) override;
    void inverse_convert(uint32_t frame_id, uint32_t* tofs, const double* mzs, uint32_t size) override;

    /// Returns e.g. "MzCalibrationTof2MzConverter (MzCalibration ModelType 1, per-frame temperature correction)"
    std::string description() override;

    /// TOF index -> m/z for one frame model
    static double tofToMz(const FrameModel& m, double tof_index);

    /// m/z -> TOF index (rounded) for one frame model
    static uint32_t mzToTof(const FrameModel& m, double mz);

  private:
    std::vector<FrameModel> frame_models_; ///< indexed by frame_id (1-based)
    std::string description_;

    /// Model for a frame. frame_id 0 or an unknown frame_id uses the first frame (the latter with a warning).
    const FrameModel& getModel(uint32_t frame_id) const;
  };

  /// Try to create a MzCalibrationTof2MzConverter from the MzCalibration and Frames tables of
  /// the given .d directory: of its analysis.tdf (TDF data), or of its analysis.tsf if it has no
  /// analysis.tdf (TSF data, timsTOF without ion mobility, which has the same tables). The model gives
  /// the Bruker SDK's m/z for TSF line spectra as well (checked on three runs: MALDI spot, MALDI
  /// imaging, LC-MS). Returns nullptr (and logs why) if the tables or columns are missing,
  /// a frame references an unknown or unsupported (not ModelType 1 or 2) calibration, or the
  /// coefficients are unusable. Frames without temperatures use the reference temperatures.
  /// ModelType 2 calibrations without usable correction columns (C5 and C6, the calibrant range; C7, the number n of
  /// coefficients; and the n coefficients in C8..C(7+n)) use the base curve only (a warning is logged).
  ///
  /// With @p calibration_state > 0, the model of each frame comes from that calibration state of the
  /// calibration.sqlite of the .d directory instead (see BrukerTimsFile::Config::calibration_state): the
  /// frame's FrameMzCalibration row (ModelType 1 or 2, C0..C4 and the correction terms) with the digitizer
  /// timebase and delay of its MzCalibration row, without temperature correction. Returns nullptr (and logs a
  /// warning why) if any frame cannot be modelled from it (also if the state's own digitizer timebase and delay,
  /// DigitizerConstants, differ from those of a frame's MzCalibration row), or if calibration.sqlite-wal is not empty
  /// (calibrationSqliteWalNotEmpty()). What happens then is up to the caller: BrukerTimsFile uses the acquisition
  /// calibration for the default calibration_state -1 and throws for an explicitly requested state.
  OPENMS_DLLAPI std::unique_ptr<Tof2MzConverter> tryCreateMzCalibrationConverter(
    const std::string& tims_dir_path, uint32_t calibration_state = 0);

  /// SQLite URI that opens calibration.sqlite of the .d directory @p tims_dir_path read-only without writing to the
  /// directory (immutable=1): the file is in WAL mode, and SQLite would create calibration.sqlite-wal and -shm next to
  /// it on any other open, or fail on read-only storage. Open it with SQLite::OPEN_READONLY | SQLite::OPEN_URI.
  /// Changes held in a calibration.sqlite-wal are not seen.
  OPENMS_DLLAPI std::string calibrationSqliteUri(const std::string& tims_dir_path);

  /// Whether calibration.sqlite-wal of the .d directory @p tims_dir_path holds changes that are not merged into
  /// calibration.sqlite (the file exists and is not empty). They cannot be read without writing to the directory, and
  /// could hold a newer calibration state or newer rows of one: callers then do not use the states.
  OPENMS_DLLAPI bool calibrationSqliteWalNotEmpty(const std::string& tims_dir_path);

} // namespace OpenMS

#endif // WITH_OPENTIMS
