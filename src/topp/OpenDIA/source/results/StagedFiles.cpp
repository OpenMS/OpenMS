// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#include <results/StagedFiles.h>

#include <atomic>
#include <chrono>
#include <system_error>

namespace OpenMS::OpenDIA
{
  namespace fs = std::filesystem;

  StagedFiles::~StagedFiles()
  {
    std::error_code error;
    for (const auto& [temporary, destination] : staged_) fs::remove(temporary, error);
  }

  fs::path StagedFiles::temporaryFor(const fs::path& destination)
  {
    static std::atomic<unsigned long long> serial{0};
    auto temporary = destination;
    temporary += ".partial." + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()) + "." + std::to_string(serial++);
    return temporary;
  }

  void StagedFiles::publish()
  {
    std::vector<std::pair<fs::path, fs::path>> backups; // (destination, previous)
    std::vector<fs::path> published;
    try
    {
      for (const auto& [temporary, destination] : staged_)
      {
        if (fs::exists(destination))
        {
          // Only an earlier output file is moved aside. Any other entry (for example a directory) is an error.
          if (!fs::is_regular_file(destination))
            throw fs::filesystem_error(name_ + " destination is not a regular file", destination, std::make_error_code(std::errc::file_exists));
          auto previous = temporary;
          previous += ".previous";
          fs::rename(destination, previous);
          backups.emplace_back(destination, previous);
        }
        fs::rename(temporary, destination);
        published.push_back(destination);
      }
    }
    catch (...)
    {
      // Drop the new files, then move the old ones back.
      std::error_code error;
      for (const auto& destination : published) fs::remove(destination, error);
      for (auto it = backups.rbegin(); it != backups.rend(); ++it) fs::rename(it->second, it->first, error);
      throw;
    }
    staged_.clear();
    std::error_code error;
    for (const auto& backup : backups) fs::remove(backup.second, error);
  }
}
