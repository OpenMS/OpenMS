// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
#include "TestHelpers.h"

#include <workflow/FeatureSpill.h>

#include <algorithm>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace
{
  using OpenMS::OpenDIA::Test::require;
}

int main()
{
  const auto root = std::filesystem::temp_directory_path() / "opendia_feature_spill_test";
  std::error_code ec;
  std::filesystem::remove_all(root, ec);
  std::filesystem::create_directories(root, ec);

  try
  {
    const std::vector<float> expected{1.0F, 2.5F, -3.0F};
    std::vector<float> values = expected;
    std::filesystem::path path;
    {
      OpenMS::OpenDIA::FeatureSpill spill;
      const bool written = spill.write(root.string(), "values", values);
      require(written, "write should succeed");
      require(values.empty(), "write should release the matrix");
      path = OpenMS::to_path(spill.path());
      require(std::filesystem::exists(path), "spill file should exist");
      spill.read(values);
      require(values == expected, "read should restore the matrix");
      require(!std::filesystem::exists(path), "read should remove the spill file");
    }

    {
      OpenMS::OpenDIA::RunWindow kept;
      kept.precursor = 3;
      kept.candidate = 7;
      kept.score = 0.5F;
      OpenMS::OpenDIA::RunWindow discarded;
      discarded.precursor = 4;
      discarded.candidate = 8;
      std::vector<OpenMS::OpenDIA::RunWindow> windows{kept, discarded};
      const auto original = windows;
      std::vector<OpenMS::OpenDIA::RunWindow> superseded;
      OpenMS::OpenDIA::WindowSpill windows_spill;
      OpenMS::OpenDIA::WindowSpill superseded_spill;
      // The same vector is spilled and then compacted, as in OpenDIA.cpp: the kept row must stay in memory.
      require(windows_spill.write(root.string(), "windows", windows, ".windows"), "window spill should succeed");
      require(windows.size() == original.size(), "window spill should keep the caller's rows");
      require(superseded_spill.write(root.string(), "superseded", superseded, ".superseded"), "empty superseded spill should succeed");
      windows.erase(std::remove_if(windows.begin(), windows.end(), [](const auto& window)
      { return window.score <= OpenMS::OpenDIA::CrossFitScorer::NOT_KEPT; }), windows.end());
      windows.shrink_to_fit();
      require(windows.size() == 1 && windows.front().precursor == 3, "compaction should retain the kept window");
      windows_spill.read(windows);
      superseded_spill.read(superseded);
      require(windows.size() == original.size(), "window spill should restore every row");
      require(std::memcmp(windows.data(), original.data(), original.size() * sizeof(original.front())) == 0, "window spill bytes should match");
      require(superseded.empty(), "empty superseded spill should restore empty");
    }
    values = expected;
    {
      OpenMS::OpenDIA::FeatureSpill spill;
      const bool written = spill.write(root.string(), "destructor", values);
      require(written, "destructor write should succeed");
      path = OpenMS::to_path(spill.path());
      require(std::filesystem::exists(path), "destructor spill file should exist");
    }
    require(!std::filesystem::exists(path), "destruction should remove the spill file");

    values = expected;
    OpenMS::OpenDIA::FeatureSpill missing;
    const bool missing_written = missing.write((root / "missing").string(), "missing", values);
    require(!missing_written, "missing directory should refuse the write");
    require(values == expected, "missing directory should keep the matrix");

    const auto blocker = root / "blocker";
    std::ofstream(blocker.string()) << "file";
    values = expected;
    OpenMS::OpenDIA::FeatureSpill blocked;
    const bool blocked_written = blocked.write(root.string() + "/blocker", "blocked", values);
    require(!blocked_written, "file path should refuse the write");
    require(blocked.reason() == "cannot create spill directory", "file path should report directory creation failure");
    require(values == expected, "failed directory creation should keep the matrix");
  }
  catch (const std::exception& error)
  {
    std::cerr << "OpenDIAFeatureSpill_test failed: " << error.what() << '\n';
    std::filesystem::remove_all(root, ec);
    return 1;
  }

  std::filesystem::remove_all(root, ec);
  return 0;
}
