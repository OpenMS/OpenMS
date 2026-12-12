// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause

#include <OpenMS/config.h>

#ifdef WITH_OPENTIMS

#include <OpenMS/FORMAT/MzCalibrationTof2MzConverter.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/SYSTEM/File.h>
#include <OpenMS/SYSTEM/PathUtils.h>

#include <SQLiteCpp/SQLiteCpp.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <iomanip>
#include <optional>
#include <set>
#include <sstream>
#include <unordered_map>

namespace OpenMS
{

  namespace
  {
    /// Correction polynomial at @p m, ignoring the calibrant range
    double polynomial(const MzCalibrationTof2MzConverter::Correction& c, double m)
    {
      double value = 0.0;
      for (auto k = c.coefficients.rbegin(); k != c.coefficients.rend(); ++k)
      {
        value = value * m + *k;
      }
      return value;
    }

    /// ModelType 2 correction at base-curve m/z @p m: polynomial inside [low, high], 0 outside
    double correctionAt(const MzCalibrationTof2MzConverter::Correction& c, double m)
    {
      if (c.coefficients.empty() || m < c.low || m > c.high) return 0.0;
      return polynomial(c, m);
    }

    /// The ModelType 2 correction of the current row of @p q, which selects all columns of the table: C5 and C6 (the
    /// limits of the calibrant range), C7 (the number n of coefficients) and the n coefficients in C8..C(7+n). The
    /// tables have as many C columns as their rows need (up to C14 for n = 7). Returns false if the row has no usable
    /// correction: a NULL or non-finite value, an empty range, n < 1, or a table without the columns up to C(7+n).
    bool readCorrection(SQLite::Statement& q, MzCalibrationTof2MzConverter::Correction& correction)
    {
      try
      {
        const auto column = [&q](int k) { return q.getColumn(q.getColumnIndex(("C" + std::to_string(k)).c_str())); };
        if (column(5).isNull() || column(6).isNull() || column(7).isNull()) return false;
        MzCalibrationTof2MzConverter::Correction c;
        c.low = column(5).getDouble();
        c.high = column(6).getDouble();
        const int n = column(7).getInt();
        if (!(std::isfinite(c.low) && std::isfinite(c.high) && c.low < c.high && n >= 1)) return false;
        for (int k = 0; k < n; ++k)
        {
          const auto value = column(8 + k);
          if (value.isNull() || !std::isfinite(value.getDouble())) return false;
          c.coefficients.push_back(value.getDouble());
        }
        correction = std::move(c);
        return true;
      }
      catch (const SQLite::Exception&)
      {
        return false; // the table has no such column
      }
    }
  }

  MzCalibrationTof2MzConverter::FrameModel MzCalibrationTof2MzConverter::makeFrameModel(
    const Calibration& cal, double frame_t1, double frame_t2)
  {
    const double tc = 1.0 + (cal.dc1 * (cal.t1 - frame_t1) + cal.dc2 * (cal.t2 - frame_t2)) / 1.0e6;
    FrameModel m;
    m.timebase = cal.digitizer_timebase;
    m.delay = cal.digitizer_delay;
    m.c0 = cal.c0;
    m.b = std::sqrt(1.0e12 / (cal.c1 * tc));
    m.c2 = cal.c2 / tc;
    // In ModelType 2 the C3/C4 columns repeat C0/C2; they are no cubic term or mass offset there
    if (cal.model_type == 1)
    {
      m.c3 = cal.c3;
      m.c4 = cal.c4;
    }
    else if (cal.model_type == 2)
    {
      m.correction = cal.correction;
    }
    return m;
  }

  MzCalibrationTof2MzConverter::MzCalibrationTof2MzConverter(
    std::vector<FrameModel> frame_models, std::string description)
    : frame_models_(std::move(frame_models)),
      description_(std::move(description))
  {
  }

  const MzCalibrationTof2MzConverter::FrameModel&
  MzCalibrationTof2MzConverter::getModel(uint32_t frame_id) const
  {
    // frame_models_ is 1-based (index 0 is a copy of the first frame); b == 0 marks a frame_id gap
    if (frame_id < frame_models_.size() && frame_models_[frame_id].b != 0.0)
    {
      return frame_models_[frame_id];
    }
    OPENMS_LOG_WARN << "MzCalibrationTof2MzConverter: frame_id " << frame_id
                    << " out of range, using first frame" << std::endl;
    return frame_models_[frame_models_.size() > 1 ? 1 : 0];
  }

  double MzCalibrationTof2MzConverter::tofToMz(const FrameModel& m, double tof_index)
  {
    const double t = tof_index * m.timebase + m.delay;
    // Linear-in-sqrt(m/z) estimate; exact when c2 = c3 = 0
    double s = (t - m.c0) / m.b;
    if (m.c3 != 0.0)
    {
      // cubic: Newton iterations from the linear estimate
      for (int i = 0; i < 8; ++i)
      {
        const double f = m.c0 + s * (m.b + s * (m.c2 + s * m.c3)) - t;
        const double df = m.b + s * (2.0 * m.c2 + 3.0 * m.c3 * s);
        if (df == 0.0) break;
        const double step = f / df;
        s -= step;
        if (std::abs(step) < 1e-12) break;
      }
    }
    else if (m.c2 != 0.0)
    {
      // quadratic c2*s^2 + b*s + (c0 - t) = 0; this form of the root avoids cancellation for small c2
      const double disc = m.b * m.b - 4.0 * m.c2 * (m.c0 - t);
      if (disc >= 0.0)
      {
        const double q = -0.5 * (m.b + std::sqrt(disc));
        s = (m.c0 - t) / q;
      }
    }
    const double mz = s * s - m.c4;
    return mz - correctionAt(m.correction, mz);
  }

  uint32_t MzCalibrationTof2MzConverter::mzToTof(const FrameModel& m, double mz)
  {
    // Undo the ModelType 2 correction: the base m/z is either mz itself (outside the calibrant range)
    // or the solution of base - polynomial(base) = mz inside it. The correction is a few mDa and changes
    // by far less than 1 per m/z unit, so the fixed-point iteration converges fast. Near the range limits
    // mz and base can lie on different sides of a limit, so the range is checked on the solved base.
    double base = mz;
    if (!m.correction.coefficients.empty())
    {
      double inside = mz;
      for (int i = 0; i < 4; ++i)
      {
        inside = mz + polynomial(m.correction, inside);
      }
      if (inside >= m.correction.low && inside <= m.correction.high)
      {
        base = inside;
      }
    }
    const double s = std::sqrt(std::max(base + m.c4, 0.0));
    const double t = m.c0 + s * (m.b + s * (m.c2 + s * m.c3));
    const double tof = (t - m.delay) / m.timebase;
    return tof > 0.0 ? static_cast<uint32_t>(tof + 0.5) : 0;
  }

  void MzCalibrationTof2MzConverter::convert(uint32_t frame_id,
    double* mzs, const double* tofs, uint32_t size)
  {
    const auto& m = getModel(frame_id);
    for (uint32_t i = 0; i < size; ++i)
    {
      mzs[i] = tofToMz(m, tofs[i]);
    }
  }

  void MzCalibrationTof2MzConverter::convert(uint32_t frame_id,
    double* mzs, const uint32_t* tofs, uint32_t size)
  {
    const auto& m = getModel(frame_id);
    for (uint32_t i = 0; i < size; ++i)
    {
      mzs[i] = tofToMz(m, static_cast<double>(tofs[i]));
    }
  }

  void MzCalibrationTof2MzConverter::inverse_convert(uint32_t frame_id,
    uint32_t* tofs, const double* mzs, uint32_t size)
  {
    const auto& m = getModel(frame_id);
    for (uint32_t i = 0; i < size; ++i)
    {
      tofs[i] = mzToTof(m, mzs[i]);
    }
  }

  std::string MzCalibrationTof2MzConverter::description()
  {
    return description_.empty() ? std::string("MzCalibrationTof2MzConverter") : description_;
  }

  // =========================================================================
  // Factory function: try to build a MzCalibrationTof2MzConverter from SQLite
  // =========================================================================

  std::string calibrationSqliteUri(const std::string& tims_dir_path)
  {
    // UTF-8 throughout (paths in OpenMS and SQLite URIs are UTF-8; std::filesystem would use the ANSI code page on Windows)
    const std::u8string utf8 = (std::filesystem::absolute(to_path(tims_dir_path)) / "calibration.sqlite").generic_u8string();
    const std::string path(utf8.begin(), utf8.end());
    // file:///C:/... on Windows, file:///home/... elsewhere; '?', '#' and '%' in the path are percent-encoded
    std::string uri = path.empty() || path[0] != '/' ? "file:///" : "file://";
    for (const char c : path)
    {
      if (c == '?' || c == '#' || c == '%')
      {
        char encoded[4];
        std::snprintf(encoded, sizeof(encoded), "%%%02X", static_cast<unsigned char>(c));
        uri += encoded;
      }
      else
      {
        uri += c;
      }
    }
    return uri + "?immutable=1";
  }

  bool calibrationSqliteWalNotEmpty(const std::string& tims_dir_path)
  {
    std::error_code ec;
    const auto size = std::filesystem::file_size(to_path(tims_dir_path) / "calibration.sqlite-wal", ec);
    return !ec && size > 0;
  }

  namespace
  {
    /// TDF and TSF data have the same MzCalibration table and Frames columns. TDF takes precedence, as in
    /// BrukerTimsFile::detectFormat() (keep the two in sync; this library function does not depend on BrukerTimsFile)
    bool isTSF(const std::string& tims_dir_path)
    {
      return !File::exists(tims_dir_path + "/analysis.tdf") && !File::exists(tims_dir_path + "/analysis.tdf_bin")
             && File::exists(tims_dir_path + "/analysis.tsf");
    }

    /// Model 0 (for frame_id 0) is that of the first frame
    void setModelOfFrame0(std::vector<MzCalibrationTof2MzConverter::FrameModel>& frame_models)
    {
      const auto first = std::find_if(frame_models.begin() + 1, frame_models.end(),
                                      [](const auto& m) { return m.b != 0.0; });
      if (first != frame_models.end() && frame_models[0].b == 0.0)
      {
        frame_models[0] = *first;
      }
    }

    /// The m/z converter of calibration state @p state (see tryCreateMzCalibrationConverter())
    std::unique_ptr<Tof2MzConverter> createFromCalibrationState(const std::string& tims_dir_path, uint32_t state)
    {
      using Calibration = MzCalibrationTof2MzConverter::Calibration;
      const bool tsf = isTSF(tims_dir_path);
      const std::string label = std::string(tsf ? "TSF m/z calibration: " : "TIMS m/z calibration: ")
                                + "calibration state " + std::to_string(state) + " of calibration.sqlite";
      const auto not_usable = [&label](const std::string& reason) -> std::unique_ptr<Tof2MzConverter>
      {
        OPENMS_LOG_WARN << label << " is not usable for m/z (" << reason << ")" << std::endl; // the caller decides what instead
        return nullptr;
      };
      if (calibrationSqliteWalNotEmpty(tims_dir_path))
      {
        return not_usable("calibration.sqlite-wal holds unmerged changes");
      }
      try
      {
        // 1. Digitizer timebase and delay of the MzCalibration rows. calibration.sqlite also stores them per state
        //    (DigitizerConstants), which the Bruker SDK reads: a state whose values differ is not used (step 3). In every
        //    run checked they are equal, and some states have no DigitizerConstants row (then the acquisition values).
        SQLite::Database db(tims_dir_path + (tsf ? "/analysis.tsf" : "/analysis.tdf"), SQLite::OPEN_READONLY);
        std::unordered_map<uint32_t, std::pair<double, double>> digitizer;
        {
          SQLite::Statement q(db, "SELECT Id, DigitizerTimebase, DigitizerDelay FROM MzCalibration");
          while (q.executeStep())
          {
            if (q.getColumn(1).isNull() || q.getColumn(2).isNull() || !(q.getColumn(1).getDouble() > 0.0)) continue;
            digitizer[static_cast<uint32_t>(q.getColumn(0).getInt())] = {q.getColumn(1).getDouble(), q.getColumn(2).getDouble()};
          }
        }

        // 2. The frame calibrations of the state, and which frame uses which. Rows that no frame uses are not checked.
        SQLite::Database cal_db(calibrationSqliteUri(tims_dir_path), SQLite::OPEN_READONLY | SQLite::OPEN_URI);
        std::optional<std::pair<double, double>> state_digitizer; // DigitizerTimebase, DigitizerDelay of the state
        if (cal_db.tableExists("DigitizerConstants"))
        {
          SQLite::Statement q(cal_db, "SELECT DigitizerTimebase, DigitizerDelay FROM DigitizerConstants WHERE CalibrationState = ?");
          q.bind(1, static_cast<int64_t>(state));
          if (q.executeStep() && !q.getColumn(0).isNull() && !q.getColumn(1).isNull())
          {
            state_digitizer = std::make_pair(q.getColumn(0).getDouble(), q.getColumn(1).getDouble());
          }
        }
        std::unordered_map<uint32_t, Calibration> calibrations;
        std::unordered_map<uint32_t, std::string> unusable; // calibration id -> reason
        {
          SQLite::Statement q(cal_db, "SELECT * FROM FrameMzCalibration WHERE CalibrationState = ?");
          q.bind(1, static_cast<int64_t>(state));
          while (q.executeStep())
          {
            const uint32_t id = static_cast<uint32_t>(q.getColumn("Id").getInt());
            const int model_type = q.getColumn("ModelType").getInt();
            if (model_type != 1 && model_type != 2)
            {
              unusable[id] = "ModelType " + std::to_string(model_type) + " is not supported (only 1 and 2)";
              continue;
            }
            if (q.getColumn("C0").isNull() || q.getColumn("C1").isNull() || q.getColumn("C2").isNull())
            {
              unusable[id] = "NULL coefficients";
              continue;
            }
            Calibration c; // no temperature correction: dC1 = dC2 = 0
            c.model_type = model_type;
            c.c0 = q.getColumn("C0").getDouble();
            c.c1 = q.getColumn("C1").getDouble();
            c.c2 = q.getColumn("C2").getDouble();
            if (model_type == 1)
            {
              c.c3 = q.getColumn("C3").isNull() ? 0.0 : q.getColumn("C3").getDouble();
              c.c4 = q.getColumn("C4").isNull() ? 0.0 : q.getColumn("C4").getDouble();
            }
            if (!std::isfinite(c.c0) || !std::isfinite(c.c1) || !std::isfinite(c.c2) || !std::isfinite(c.c3) || !std::isfinite(c.c4))
            {
              unusable[id] = "non-finite coefficients";
              continue;
            }
            if (!(c.c1 > 0.0))
            {
              unusable[id] = "C1 must be positive";
              continue;
            }
            if (model_type == 2 && !readCorrection(q, c.correction))
            {
              unusable[id] = "no usable correction columns (C5 and C6, the calibrant range; C7 = n; the n coefficients in C8..C(7+n))";
              continue;
            }
            calibrations[id] = c;
          }
        }
        std::unordered_map<uint32_t, uint32_t> frame_to_calibration;
        {
          SQLite::Statement q(cal_db, "SELECT FrameId, FrameMzCalibrationId FROM FrameMzCalibrationMapping "
                                      "WHERE CalibrationState = ?");
          q.bind(1, static_cast<int64_t>(state));
          while (q.executeStep())
          {
            frame_to_calibration[static_cast<uint32_t>(q.getColumn(0).getInt())] = static_cast<uint32_t>(q.getColumn(1).getInt());
          }
        }

        // 3. One model per frame
        std::vector<MzCalibrationTof2MzConverter::FrameModel> frame_models;
        std::set<int> model_types;
        size_t n_frames = 0;
        SQLite::Statement q(db, "SELECT Id, MzCalibration FROM Frames ORDER BY Id");
        while (q.executeStep())
        {
          const uint32_t frame_id = static_cast<uint32_t>(q.getColumn(0).getInt());
          const auto dig = q.getColumn(1).isNull() ? digitizer.end() : digitizer.find(static_cast<uint32_t>(q.getColumn(1).getInt()));
          if (dig == digitizer.end())
          {
            return not_usable("frame " + std::to_string(frame_id) + " has no MzCalibration row with a digitizer timebase and delay");
          }
          const auto mapped = frame_to_calibration.find(frame_id);
          if (mapped == frame_to_calibration.end())
          {
            return not_usable("frame " + std::to_string(frame_id) + " has no FrameMzCalibration");
          }
          const auto it = calibrations.find(mapped->second);
          if (it == calibrations.end())
          {
            const auto bad = unusable.find(mapped->second);
            return not_usable("frame " + std::to_string(frame_id) + " uses FrameMzCalibration Id=" + std::to_string(mapped->second)
                              + ": " + (bad != unusable.end() ? bad->second : std::string("unknown Id")));
          }
          // equal up to rounding: both tables hold the same digitizer settings in every run checked
          const auto differs = [](double a, double b) { return std::abs(a - b) > 1e-9 * std::max(std::abs(a), std::abs(b)); };
          if (state_digitizer && (differs(state_digitizer->first, dig->second.first) || differs(state_digitizer->second, dig->second.second)))
          {
            std::ostringstream reason;
            reason << std::setprecision(17) << "its digitizer timebase and delay (DigitizerConstants: " << state_digitizer->first
                   << " ns, " << state_digitizer->second << " ns) differ from those of frame " << frame_id
                   << "'s MzCalibration row (" << dig->second.first << " ns, " << dig->second.second << " ns)";
            return not_usable(reason.str());
          }
          Calibration cal = it->second;
          cal.digitizer_timebase = dig->second.first;
          cal.digitizer_delay = dig->second.second;
          if (frame_models.size() <= frame_id)
          {
            frame_models.resize(frame_id + 1);
          }
          frame_models[frame_id] = MzCalibrationTof2MzConverter::makeFrameModel(cal, 0.0, 0.0); // dC1 = dC2 = 0: tc = 1
          model_types.insert(cal.model_type);
          ++n_frames;
        }
        if (n_frames == 0)
        {
          return not_usable("no frames");
        }
        setModelOfFrame0(frame_models);

        std::string types;
        for (int t : model_types)
        {
          types += (types.empty() ? "" : "/") + std::to_string(t);
        }
        OPENMS_LOG_INFO << label << " (FrameMzCalibration ModelType " << types << ", " << n_frames << " frames)" << std::endl;
        return std::make_unique<MzCalibrationTof2MzConverter>(std::move(frame_models),
          "MzCalibrationTof2MzConverter (calibration state " + std::to_string(state) + ", FrameMzCalibration ModelType " + types + ")");
      }
      catch (const SQLite::Exception& e)
      {
        return not_usable(e.what()); // e.g. a table or column is missing
      }
    }
  }

  std::unique_ptr<Tof2MzConverter> tryCreateMzCalibrationConverter(
    const std::string& tims_dir_path, uint32_t calibration_state)
  {
    if (calibration_state != 0)
    {
      return createFromCalibrationState(tims_dir_path, calibration_state);
    }
    const bool tsf = isTSF(tims_dir_path);
    const std::string db_path = tims_dir_path + (tsf ? "/analysis.tsf" : "/analysis.tdf");
    using Calibration = MzCalibrationTof2MzConverter::Calibration;

    try
    {
      SQLite::Database db(db_path, SQLite::OPEN_READONLY);

      // 1. Read the MzCalibration table. Rows that no frame uses may be unsupported or
      //    incomplete (older files carry such rows); only rows used by a frame are checked.
      std::unordered_map<uint32_t, Calibration> calibrations;
      std::unordered_map<uint32_t, std::string> unusable; // calibration id -> reason
      {
        SQLite::Statement q(db,
          "SELECT Id, ModelType, DigitizerTimebase, DigitizerDelay, T1, T2, dC1, dC2, "
          "C0, C1, C2, C3, C4 FROM MzCalibration");
        while (q.executeStep())
        {
          const uint32_t id = static_cast<uint32_t>(q.getColumn(0).getInt());
          const int model_type = q.getColumn(1).getInt();
          if (model_type != 1 && model_type != 2)
          {
            unusable[id] = "ModelType " + std::to_string(model_type) + " is not supported (only 1 and 2)";
            continue;
          }
          bool has_null = false;
          for (int col = 2; col <= 10; ++col) // DigitizerTimebase .. C2
          {
            has_null = has_null || q.getColumn(col).isNull();
          }
          if (has_null)
          {
            unusable[id] = "NULL coefficients";
            continue;
          }
          Calibration c;
          c.model_type = model_type;
          c.digitizer_timebase = q.getColumn(2).getDouble();
          c.digitizer_delay = q.getColumn(3).getDouble();
          c.t1 = q.getColumn(4).getDouble();
          c.t2 = q.getColumn(5).getDouble();
          c.dc1 = q.getColumn(6).getDouble();
          c.dc2 = q.getColumn(7).getDouble();
          c.c0 = q.getColumn(8).getDouble();
          c.c1 = q.getColumn(9).getDouble();
          c.c2 = q.getColumn(10).getDouble();
          c.c3 = q.getColumn(11).isNull() ? 0.0 : q.getColumn(11).getDouble();
          c.c4 = q.getColumn(12).isNull() ? 0.0 : q.getColumn(12).getDouble();
          if (!(c.c1 > 0.0) || !(c.digitizer_timebase > 0.0))
          {
            unusable[id] = "C1 and DigitizerTimebase must be positive";
            continue;
          }
          calibrations[id] = c;
        }
      }

      // ModelType 2: correction polynomial in C5 to C(7+n), n = C7 (these columns only exist in files with ModelType 2)
      size_t n_without_correction = 0;
      for (auto& [id, cal] : calibrations)
      {
        if (cal.model_type != 2) continue;
        SQLite::Statement q(db, "SELECT * FROM MzCalibration WHERE Id = ?");
        q.bind(1, static_cast<int64_t>(id));
        if (q.executeStep() && !readCorrection(q, cal.correction))
        {
          ++n_without_correction;
        }
      }

      // 2. One model per frame, with the frame's temperatures
      std::vector<MzCalibrationTof2MzConverter::FrameModel> frame_models;
      std::set<int> model_types;
      size_t n_frames = 0;
      size_t n_without_temperature = 0;
      {
        SQLite::Statement q(db, "SELECT Id, MzCalibration, T1, T2 FROM Frames ORDER BY Id");
        while (q.executeStep())
        {
          const uint32_t frame_id = static_cast<uint32_t>(q.getColumn(0).getInt());
          if (q.getColumn(1).isNull())
          {
            OPENMS_LOG_WARN << "Frame " << frame_id << " has no MzCalibration, "
                            << "falling back to the linear m/z converter" << std::endl;
            return nullptr;
          }
          const uint32_t cal_id = static_cast<uint32_t>(q.getColumn(1).getInt());
          auto it = calibrations.find(cal_id);
          if (it == calibrations.end())
          {
            auto bad = unusable.find(cal_id);
            OPENMS_LOG_WARN << "Frame " << frame_id << " uses MzCalibration Id=" << cal_id << " ("
                            << (bad != unusable.end() ? bad->second : std::string("unknown Id"))
                            << "), falling back to the linear m/z converter" << std::endl;
            return nullptr;
          }
          const Calibration& cal = it->second;
          double frame_t1 = cal.t1;
          double frame_t2 = cal.t2;
          if (q.getColumn(2).isNull() || q.getColumn(3).isNull())
          {
            ++n_without_temperature;
          }
          else
          {
            frame_t1 = q.getColumn(2).getDouble();
            frame_t2 = q.getColumn(3).getDouble();
          }
          if (frame_models.size() <= frame_id)
          {
            frame_models.resize(frame_id + 1);
          }
          frame_models[frame_id] = MzCalibrationTof2MzConverter::makeFrameModel(cal, frame_t1, frame_t2);
          model_types.insert(cal.model_type);
          ++n_frames;
        }
      }

      if (n_frames == 0)
      {
        OPENMS_LOG_DEBUG << "No frames found, falling back to the linear m/z converter" << std::endl;
        return nullptr;
      }
      // index 0 is used for frame_id 0: same model as the first frame
      setModelOfFrame0(frame_models);

      if (n_without_temperature > 0)
      {
        OPENMS_LOG_WARN << n_without_temperature << " frame(s) have no T1/T2; their m/z uses the "
                        << "reference temperatures of the MzCalibration table" << std::endl;
      }

      std::string types;
      for (int t : model_types)
      {
        types += (types.empty() ? "" : "/") + std::to_string(t);
      }
      std::string description = "MzCalibrationTof2MzConverter (MzCalibration ModelType " + types
                                + ", per-frame temperature correction)";
      const char* label = tsf ? "TSF m/z calibration: " : "TIMS m/z calibration: ";
      // The usual case: show it only with -debug. Fallbacks and missing data are logged as warnings.
      OPENMS_LOG_DEBUG << label << "MzCalibration table (ModelType " << types << ", "
                       << n_frames << " frames, per-frame temperature correction)" << std::endl;
      if (n_without_correction > 0 && model_types.count(2))
      {
        OPENMS_LOG_WARN << label << n_without_correction << " ModelType 2 calibration(s) "
                        << "without usable correction columns (C5 and C6, the calibrant range; C7 = n; the n coefficients in C8..C(7+n)); m/z uses the base curve only, which "
                        << "can deviate from the Bruker SDK by a few ppm" << std::endl;
      }

      return std::make_unique<MzCalibrationTof2MzConverter>(std::move(frame_models), std::move(description));
    }
    catch (const SQLite::Exception& e)
    {
      // MzCalibration table or the Frames T1/T2/MzCalibration columns do not exist
      OPENMS_LOG_DEBUG << "MzCalibration not usable in " << db_path << " (" << e.what()
                       << "), falling back to the linear m/z converter" << std::endl;
      return nullptr;
    }
  }

} // namespace OpenMS

#endif // WITH_OPENTIMS
