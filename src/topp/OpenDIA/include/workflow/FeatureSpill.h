// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
#pragma once

#include <workflow/Workflow.h>

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/SYSTEM/PathUtils.h>

#include <chrono>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <string>
#include <type_traits>
#include <vector>

namespace OpenMS::OpenDIA
{
  /// Temporarily stores scored windows while a run waits for the cross-run pass.
  class WindowSpill
  {
  public:
    WindowSpill() = default;
    WindowSpill(const WindowSpill&) = delete;
    WindowSpill& operator=(const WindowSpill&) = delete;
    ~WindowSpill() { remove_(); }

    /// Writes the windows to disk. The caller keeps @p windows and can then drop rows that it does not need until read().
    bool write(const std::string& dir, const std::string& name, const std::vector<RunWindow>& windows, const std::string& suffix)
    {
      reason_.clear();
      if (windows.empty())
      {
        count_ = 0;
        bytes_ = 0;
        return true;
      }
      const std::uintmax_t bytes = windows.size() * sizeof(RunWindow);
      bytes_ = bytes;
      std::error_code ec;
      const auto space = std::filesystem::space(to_path(dir), ec);
      if (ec) { reason_ = "directory unavailable"; return false; }
      if (space.available < 2 * bytes) { reason_ = "insufficient disk space"; return false; }
      const auto directory = to_path(dir) / "opendia_feature_spill";
      std::filesystem::create_directories(directory, ec);
      if (ec) { reason_ = "cannot create spill directory"; return false; }
      path_ = directory / ("opendia_windows_" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()) + "_" + name + suffix + ".bin");
      std::ofstream out(path_, std::ios::binary | std::ios::trunc);
      out.write(reinterpret_cast<const char*>(windows.data()), static_cast<std::streamsize>(bytes));
      out.close();
      if (!out)
      {
        reason_ = "write failed";
        remove_();
        return false;
      }
      count_ = windows.size();
      return true;
    }

    void read(std::vector<RunWindow>& windows)
    {
      if (path_.empty()) return;
      windows.resize(count_);
      std::ifstream in(path_, std::ios::binary);
      in.read(reinterpret_cast<char*>(windows.data()), static_cast<std::streamsize>(bytes_));
      if (!in || in.gcount() != static_cast<std::streamsize>(bytes_))
        throw Exception::FileNotReadable(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, from_path(path_));
      in.close();
      remove_();
    }

    std::uintmax_t bytes() const { return bytes_; }
    const std::string& reason() const { return reason_; }

  private:
    void remove_()
    {
      if (path_.empty()) return;
      const auto path = path_;
      std::error_code ec;
      const bool removed = std::filesystem::remove(path, ec);
      if (removed || !ec || ec == std::errc::no_such_file_or_directory)
      {
        path_.clear();
        std::error_code dir_ec;
        std::filesystem::remove(path.parent_path(), dir_ec);
      }
    }
    std::filesystem::path path_;
    std::string reason_;
    std::size_t count_ = 0;
    std::uintmax_t bytes_ = 0;
  };

  static_assert(std::is_trivially_copyable_v<RunWindow>);
  /// Temporarily stores a feature matrix on disk while a run waits for the cross-run pass.
  class FeatureSpill
  {
  public:
    FeatureSpill() = default;
    FeatureSpill(const FeatureSpill&) = delete;
    FeatureSpill& operator=(const FeatureSpill&) = delete;
    ~FeatureSpill() { remove_(); }

    /// Writes features when the directory has at least twice their size free. Keeps them in memory on failure.
    bool write(const std::string& dir, const std::string& name, std::vector<float>& features)
    {
      reason_.clear();
      if (features.empty()) { reason_ = "empty matrix"; return false; }
      const std::uintmax_t bytes = features.size() * sizeof(float);
      bytes_ = bytes;
      std::error_code ec;
      const auto space = std::filesystem::space(to_path(dir), ec);
      if (ec) { reason_ = "directory unavailable"; return false; }
      if (space.available < 2 * bytes) { reason_ = "insufficient disk space"; return false; }
      const auto directory = to_path(dir) / "opendia_feature_spill";
      std::filesystem::create_directories(directory, ec);
      if (ec) { reason_ = "cannot create spill directory"; return false; }
      path_ = directory / ("opendia_features_" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()) + "_" + name + ".bin");
      std::ofstream out(path_, std::ios::binary | std::ios::trunc);
      out.write(reinterpret_cast<const char*>(features.data()), static_cast<std::streamsize>(bytes));
      out.close();
      if (!out)
      {
        reason_ = "write failed";
        remove_();
        return false;
      }
      count_ = features.size();
      bytes_ = bytes;
      std::vector<float>().swap(features);
      return true;
    }

    /// Reads the matrix back and removes its temporary file.
    void read(std::vector<float>& features)
    {
      if (path_.empty()) return;
      features.resize(count_);
      std::ifstream in(path_, std::ios::binary);
      in.read(reinterpret_cast<char*>(features.data()), static_cast<std::streamsize>(bytes_));
      if (!in || in.gcount() != static_cast<std::streamsize>(bytes_))
        throw Exception::FileNotReadable(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, from_path(path_));
      in.close();
      remove_();
    }

    /// Returns the size of the last matrix, including one whose write was refused and stayed in memory.
    std::uintmax_t bytes() const { return bytes_; }
    std::string path() const { return from_path(path_); }
    /// Returns the reason the last write kept the matrix in memory.
    const std::string& reason() const { return reason_; }

  private:
    void remove_()
    {
      if (path_.empty()) return;
      const std::filesystem::path path(path_);
      std::error_code ec;
      const bool removed = std::filesystem::remove(path, ec);
      if (removed || !ec || ec == std::errc::no_such_file_or_directory)
      {
        path_.clear();
        std::error_code dir_ec;
        std::filesystem::remove(path.parent_path(), dir_ec);
      }
    }
    std::filesystem::path path_;
    std::string reason_;
    std::size_t count_ = 0;
    std::uintmax_t bytes_ = 0;
  };
}
