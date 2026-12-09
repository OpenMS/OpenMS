// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause

#include <OpenMS/config.h>

#ifdef WITH_OPENTIMS

#include <OpenMS/FORMAT/RationalScan2ImConverter.h>
#include <OpenMS/FORMAT/MzCalibrationTof2MzConverter.h>
#include <OpenMS/CONCEPT/LogStream.h>

#include <SQLiteCpp/SQLiteCpp.h>
#include <algorithm>
#include <cmath>
#include <optional>
#include <sstream>

namespace OpenMS
{

  RationalScan2ImConverter::RationalScan2ImConverter(
    std::unordered_map<uint32_t, Coefficients> calibrations,
    std::vector<uint32_t> frame_to_cal)
    : calibrations_(std::move(calibrations)),
      frame_to_cal_(std::move(frame_to_cal))
  {
  }

  const RationalScan2ImConverter::Coefficients&
  RationalScan2ImConverter::getCalibration(uint32_t frame_id) const
  {
    // frame_to_cal_ is 1-based (index 0 unused)
    if (frame_id > 0 && frame_id < frame_to_cal_.size())
    {
      auto it = calibrations_.find(frame_to_cal_[frame_id]);
      if (it != calibrations_.end())
      {
        return it->second;
      }
    }
    // Fallback: use first calibration entry (should not happen in valid data)
    if (frame_id != 0)
    {
      OPENMS_LOG_WARN << "RationalScan2ImConverter: frame_id " << frame_id
                      << " out of range, using first calibration" << std::endl;
    }
    return calibrations_.begin()->second;
  }

  double RationalScan2ImConverter::applyFormula(const Coefficients& c, double scan)
  {
    // V = c2 + ((c3 - c2) / c1) * (scan - c4 - c0)
    double V = c.c2 + ((c.c3 - c.c2) / c.c1) * (scan - c.c4 - c.c0);
    if (V == 0.0) V = 1e-10; // guard against division by zero (physically unreachable)
    // 1/K0 = 1 / (c6 + c7 / |V|)  (V is negative in neg mode but 1/K0 is reported positive)
    double denom = c.c6 + c.c7 / std::abs(V);
    if (denom == 0.0) denom = 1e-10; // guard
    return 1.0 / denom;
  }

  double RationalScan2ImConverter::invertFormula(const Coefficients& c, double inv_k0)
  {
    // |V| = c7 / (1/inv_k0 - c6), V = sign(c2) * |V|, apply the sign from c2 to match polarity
    // scan = c0 + c4 + (c1 / (c3 - c2)) * (V - c2)
    double recip = 1.0 / inv_k0;
    double inner_denom = recip - c.c6;
    if (inner_denom == 0.0) inner_denom = 1e-10; // guard
    double V = std::copysign(c.c7 / inner_denom, c.c2);
    double slope_denom = c.c3 - c.c2;
    if (slope_denom == 0.0) slope_denom = 1e-10; // guard
    return c.c0 + c.c4 + (c.c1 / slope_denom) * (V - c.c2);
  }

  void RationalScan2ImConverter::convert(uint32_t frame_id,
    double* inv_ion_mobilities, const double* scans, uint32_t size)
  {
    const auto& c = getCalibration(frame_id);
    for (uint32_t i = 0; i < size; ++i)
    {
      inv_ion_mobilities[i] = applyFormula(c, scans[i]);
    }
  }

  void RationalScan2ImConverter::convert(uint32_t frame_id,
    double* inv_ion_mobilities, const uint32_t* scans, uint32_t size)
  {
    const auto& c = getCalibration(frame_id);
    for (uint32_t i = 0; i < size; ++i)
    {
      inv_ion_mobilities[i] = applyFormula(c, static_cast<double>(scans[i]));
    }
  }

  void RationalScan2ImConverter::inverse_convert(uint32_t frame_id,
    uint32_t* scans, const double* inv_ion_mobilities, uint32_t size)
  {
    const auto& c = getCalibration(frame_id);
    for (uint32_t i = 0; i < size; ++i)
    {
      double val = invertFormula(c, inv_ion_mobilities[i]);
      scans[i] = val > 0.0 ? static_cast<uint32_t>(val + 0.5) : 0;
    }
  }

  std::string RationalScan2ImConverter::description() const
  {
    return "RationalScan2ImConverter (" + std::to_string(calibrations_.size())
           + " calibration segment" + (calibrations_.size() != 1 ? "s" : "") + ")";
  }

  // =========================================================================
  // Factory function: try to build a RationalScan2ImConverter from SQLite
  // =========================================================================

  std::unique_ptr<Scan2InvIonMobilityConverter> tryCreateRationalConverter(
    const std::string& tims_dir_path, uint32_t calibration_state)
  {
    std::string tdf_path = tims_dir_path + "/analysis.tdf";
    // the TimsCalibration rows of a calibration state in calibration.sqlite, or those of analysis.tdf
    const std::string state_label = "TIMS 1/K0 calibration: calibration state " + std::to_string(calibration_state)
                                    + " of calibration.sqlite";
    // with a state, the caller decides what happens instead (BrukerTimsFile: the acquisition calibration, or an error for
    // an explicitly requested state)
    const std::string fallback = calibration_state != 0 ? "the state is not used for 1/K0" : "falling back to linear converter";
    const auto state_not_usable = [&state_label](const std::string& reason)
    {
      OPENMS_LOG_WARN << state_label << " is not usable for 1/K0 (" << reason << ")" << std::endl;
    };

    if (calibration_state != 0 && calibrationSqliteWalNotEmpty(tims_dir_path))
    {
      state_not_usable("calibration.sqlite-wal holds unmerged changes");
      return nullptr;
    }
    try
    {
      SQLite::Database db(tdf_path, SQLite::OPEN_READONLY);
      std::optional<SQLite::Database> cal_db;
      if (calibration_state != 0)
      {
        cal_db.emplace(calibrationSqliteUri(tims_dir_path), SQLite::OPEN_READONLY | SQLite::OPEN_URI);
      }

      // 1. Read TimsCalibration table
      std::unordered_map<uint32_t, RationalScan2ImConverter::Coefficients> calibrations;
      std::unordered_map<uint32_t, std::string> unusable; // state rows that cannot be used (id -> reason): fail only if used
      {
        SQLite::Statement q(cal_db ? *cal_db : db,
          std::string("SELECT Id, ModelType, C0, C1, C2, C3, C4, C5, C6, C7, C8, C9 FROM TimsCalibration")
          + (cal_db ? " WHERE CalibrationState = ?" : ""));
        if (cal_db) q.bind(1, static_cast<int64_t>(calibration_state));

        while (q.executeStep())
        {
          uint32_t id = static_cast<uint32_t>(q.getColumn(0).getInt());
          int model_type = q.getColumn(1).getInt();

          if (model_type != 2 && cal_db)
          {
            unusable[id] = "ModelType " + std::to_string(model_type) + " is not supported (only 2)";
            continue;
          }
          if (model_type != 2)
          {
            OPENMS_LOG_WARN << (cal_db ? state_label + ": " : std::string()) << "TimsCalibration ModelType=" << model_type
                            << " unsupported (only ModelType=2 implemented), " << fallback << std::endl;
            return nullptr;
          }

          RationalScan2ImConverter::Coefficients c;
          c.c0 = q.getColumn(2).getDouble();
          c.c1 = q.getColumn(3).getDouble();
          c.c2 = q.getColumn(4).getDouble();
          c.c3 = q.getColumn(5).getDouble();
          c.c4 = q.getColumn(6).getDouble();
          c.c5 = q.getColumn(7).getDouble();
          c.c6 = q.getColumn(8).getDouble();
          c.c7 = q.getColumn(9).getDouble();
          c.c8 = q.getColumn(10).getDouble();
          c.c9 = q.getColumn(11).getDouble();

          if (cal_db)
          {
            // the coefficients the model uses (C5, C8, C9 are not): NULL or non-finite, or a 1/K0 that does not depend on
            // the scan (C1 = 0 or C3 = C2: no voltage ramp; C7 = 0)
            bool missing = false;
            for (int col : {2, 3, 4, 5, 6, 8, 9})
            {
              missing = missing || q.getColumn(col).isNull() || !std::isfinite(q.getColumn(col).getDouble());
            }
            if (missing)
            {
              unusable[id] = "NULL or non-finite coefficients";
              continue;
            }
            if (c.c1 == 0.0 || c.c3 == c.c2 || c.c7 == 0.0)
            {
              unusable[id] = "degenerate coefficients (C1 = 0, C3 = C2 or C7 = 0)";
              continue;
            }
          }
          calibrations[id] = c;
        }
      }

      if (calibrations.empty())
      {
        if (cal_db)
        {
          if (unusable.empty())
          {
            state_not_usable("no TimsCalibration rows");
          }
          else
          {
            const auto first = std::min_element(unusable.begin(), unusable.end(),
                                                [](const auto& a, const auto& b) { return a.first < b.first; });
            state_not_usable("no usable TimsCalibration rows; Id=" + std::to_string(first->first) + ": " + first->second);
          }
        }
        else
        {
          OPENMS_LOG_DEBUG << "TimsCalibration table empty, "
                           << "falling back to linear converter" << std::endl;
        }
        return nullptr;
      }

      // the calibration of each frame in the state
      std::unordered_map<uint32_t, uint32_t> state_frame_to_cal;
      if (cal_db)
      {
        SQLite::Statement q(*cal_db, "SELECT FrameId, TimsCalibrationId FROM TimsCalibrationMapping WHERE CalibrationState = ?");
        q.bind(1, static_cast<int64_t>(calibration_state));
        while (q.executeStep())
        {
          state_frame_to_cal[static_cast<uint32_t>(q.getColumn(0).getInt())] = static_cast<uint32_t>(q.getColumn(1).getInt());
        }
      }

      // 2. Read frame-to-calibration mapping from Frames table, or the TimsCalibrationMapping of the state
      //    (separate try/catch: column may not exist in old TDF versions)
      std::vector<uint32_t> frame_to_cal;
      try
      {
        SQLite::Statement q(db, cal_db ? "SELECT Id FROM Frames ORDER BY Id" : "SELECT Id, TimsCalibration FROM Frames ORDER BY Id");
        while (q.executeStep())
        {
          uint32_t frame_id = static_cast<uint32_t>(q.getColumn(0).getInt());
          uint32_t cal_id = 0;
          if (cal_db)
          {
            const auto mapped = state_frame_to_cal.find(frame_id);
            if (mapped == state_frame_to_cal.end())
            {
              state_not_usable("frame " + std::to_string(frame_id) + " has no TimsCalibration");
              return nullptr;
            }
            cal_id = mapped->second;
          }
          else if (q.getColumn(1).isNull())
          {
            OPENMS_LOG_WARN << "Frame " << frame_id
                            << " has NULL TimsCalibration FK, "
                            << "falling back to linear converter" << std::endl;
            return nullptr;
          }
          else
          {
            cal_id = static_cast<uint32_t>(q.getColumn(1).getInt());
          }

          // Ensure vector is large enough (frame IDs are 1-based)
          if (frame_to_cal.size() <= frame_id)
          {
            frame_to_cal.resize(frame_id + 1, 0);
          }
          frame_to_cal[frame_id] = cal_id;

          // Verify calibration ID exists
          if (!calibrations.contains(cal_id) && unusable.contains(cal_id))
          {
            state_not_usable("frame " + std::to_string(frame_id) + " uses TimsCalibration Id=" + std::to_string(cal_id)
                             + ": " + unusable.at(cal_id));
            return nullptr;
          }
          if (!calibrations.contains(cal_id))
          {
            OPENMS_LOG_WARN << (cal_db ? state_label + ": " : std::string()) << "Frame " << frame_id
                            << " references unknown TimsCalibration Id=" << cal_id
                            << ", " << fallback << std::endl;
            return nullptr;
          }
        }
      }
      catch (const SQLite::Exception& e)
      {
        if (cal_db)
        {
          state_not_usable(e.what());
          return nullptr;
        }
        // TimsCalibration column does not exist in Frames table (old TDF format)
        OPENMS_LOG_DEBUG << "Frames table has no TimsCalibration column, "
                         << "falling back to linear converter" << std::endl;
        return nullptr;
      }

      if (frame_to_cal.size() <= 1) // only index 0 (unused)
      {
        if (cal_db)
        {
          state_not_usable("no frames");
          return nullptr;
        }
        OPENMS_LOG_DEBUG << "No frames found, falling back to linear converter"
                         << std::endl;
        return nullptr;
      }

      const std::string segments = std::to_string(calibrations.size()) + " segment" + (calibrations.size() != 1 ? "s" : "")
                                   + " for " + std::to_string(frame_to_cal.size() - 1) + " frames)";
      if (cal_db)
      {
        // a calibration state of calibration.sqlite: shown like the m/z state (MzCalibrationTof2MzConverter)
        OPENMS_LOG_INFO << state_label << " (rational model, " << segments << std::endl;
      }
      else
      {
        // The usual case: show it only with -debug. The linear fallback is logged as a warning.
        OPENMS_LOG_DEBUG << "TIMS calibration: rational (TimsCalibration table, " << segments << std::endl;
      }

      return std::make_unique<RationalScan2ImConverter>(
        std::move(calibrations), std::move(frame_to_cal));
    }
    catch (const SQLite::Exception& e)
    {
      if (calibration_state != 0)
      {
        state_not_usable(e.what()); // e.g. a table is missing
        return nullptr;
      }
      // TimsCalibration table does not exist
      OPENMS_LOG_DEBUG << "TimsCalibration table not found in " << tdf_path
                       << ", falling back to linear converter" << std::endl;
      return nullptr;
    }
  }

} // namespace OpenMS

#endif // WITH_OPENTIMS
