// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
#include "TestHelpers.h"

#include <workflow/FeatureSpill.h>

#include <algorithm>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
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
      require(windows_spill.spilled(), "written windows should be on disk");
      require(windows.size() == original.size(), "window spill should keep the caller's rows");
      require(superseded_spill.write(root.string(), "superseded", superseded, ".superseded"), "empty superseded spill should succeed");
      require(!superseded_spill.spilled(), "an empty vector should not go to disk");
      OpenMS::OpenDIA::compactWindows(windows);
      require(windows.size() == 1 && windows.front().precursor == 3, "compaction should retain the kept window");
      windows_spill.read(windows);
      require(!windows_spill.spilled(), "read windows should no longer be on disk");
      superseded_spill.read(superseded);
      require(windows.size() == original.size(), "window spill should restore every row");
      require(std::memcmp(windows.data(), original.data(), original.size() * sizeof(original.front())) == 0, "window spill bytes should match");
      require(superseded.empty(), "empty superseded spill should restore empty");
    }
    {
      // Final compaction with IPF: each inferred window must still point to its own peak.
      OpenMS::OpenDIA::RunResult result;
      const float scores[] = {OpenMS::OpenDIA::CrossFitScorer::NOT_KEPT, 2.0F, OpenMS::OpenDIA::CrossFitScorer::NOT_KEPT,
                              std::numeric_limits<float>::quiet_NaN(), 5.0F};
      for (std::uint32_t i = 0; i < 5; ++i)
      {
        OpenMS::OpenDIA::RunWindow window;
        window.precursor = 10 + i;
        window.score = scores[i];
        window.peak.rt_apex = 100.0 + i;
        result.windows.push_back(window);
      }
      // Window 2 has no kept score but IPF uses it: it must stay.
      for (std::uint32_t w : {4U, 1U, 2U})
      {
        OpenMS::OpenDIA::IPF::WindowInference inferred;
        inferred.window = w;
        inferred.precursor = 10 + w;
        result.ipf.windows.push_back(inferred);
      }
      OpenMS::OpenDIA::compactWindows(result);
      require(result.windows.size() == 3, "final compaction should keep the kept windows and the IPF windows");
      for (const auto& inferred : result.ipf.windows)
      {
        require(inferred.window < result.windows.size(), "IPF index should be inside the windows");
        const auto& window = result.windows[inferred.window];
        require(window.precursor == inferred.precursor, "IPF index should point to its own window");
        require(window.peak.rt_apex == 100.0 + (inferred.precursor - 10), "IPF index should point to its own peak");
      }
      OpenMS::OpenDIA::RunResult no_ipf;
      no_ipf.windows = result.windows;
      no_ipf.windows.push_back(OpenMS::OpenDIA::RunWindow());
      OpenMS::OpenDIA::compactWindows(no_ipf);
      require(no_ipf.windows.size() == 2, "without IPF only the kept windows should stay");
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
