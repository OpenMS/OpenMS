// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#pragma once

#include <filesystem>
#include <string>
#include <utility>
#include <vector>

namespace OpenMS::OpenDIA
{
  /**
    @brief Output files that are published together.

    Each file is written to a temporary next to its destination. publish() moves existing destinations aside and renames
    all temporaries. If a rename fails, it restores the previous files, so a failed rerun leaves the previous output. The
    switch is a sequence of renames: it is not atomic for concurrent readers. The destructor removes every staged
    temporary that was not published.
  */
  class StagedFiles
  {
  public:
    /// @param[in] name What the files are, for the error message ("<name> destination is not a regular file").
    explicit StagedFiles(std::string name) : name_(std::move(name)) {}
    StagedFiles(const StagedFiles&) = delete;
    StagedFiles& operator=(const StagedFiles&) = delete;
    ~StagedFiles();

    /// A new unique temporary name for @p destination, in the same directory.
    static std::filesystem::path temporaryFor(const std::filesystem::path& destination);
    /// From now on @p temporary belongs to this object.
    void stage(const std::filesystem::path& temporary, const std::filesystem::path& destination)
    { staged_.emplace_back(temporary, destination); }
    /// @throws std::filesystem::filesystem_error if a rename fails or a destination exists and is not a regular file.
    void publish();

  private:
    std::string name_;
    std::vector<std::pair<std::filesystem::path, std::filesystem::path>> staged_; ///< (temporary, destination)
  };
}
