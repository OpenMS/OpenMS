// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#include "TestHelpers.h"

#include <results/StagedFiles.h>

#include <exception>
#include <filesystem>
#include <fstream>
#include <iterator>

using OpenMS::OpenDIA::StagedFiles;
using OpenMS::OpenDIA::Test::require;
namespace fs = std::filesystem;

namespace
{
  void write(const fs::path& path, const std::string& text) { std::ofstream(path, std::ios::binary) << text; }

  std::string read(const fs::path& path)
  {
    std::ifstream in(path, std::ios::binary);
    return {std::istreambuf_iterator<char>(in), {}};
  }

  std::size_t entries(const fs::path& directory)
  {
    return static_cast<std::size_t>(std::distance(fs::directory_iterator(directory), fs::directory_iterator()));
  }

  /// Writes @p text to a new temporary of @p destination and stages it.
  void stage(StagedFiles& files, const fs::path& destination, const std::string& text)
  {
    const auto temporary = StagedFiles::temporaryFor(destination);
    require(temporary.parent_path() == destination.parent_path(), "temporary next to its destination");
    write(temporary, text);
    files.stage(temporary, destination);
  }
}

int main(int argc, char** argv)
{
  try
  {
    require(argc == 2, "scratch directory");
    const fs::path root = argv[1];
    fs::remove_all(root);
    fs::create_directories(root);
    const auto a = root / "a.tsv", b = root / "b.tsv", c = root / "c.tsv";
    require(StagedFiles::temporaryFor(a) != StagedFiles::temporaryFor(a), "unique temporaries");

    // Nothing is visible before publish(), and an unpublished set leaves nothing behind.
    {
      StagedFiles files("Test");
      stage(files, a, "lost");
      require(!fs::exists(a) && entries(root) == 1, "not visible before publish()");
    }
    require(entries(root) == 0, "the destructor removes unpublished temporaries");

    // One old file (a) and one new file (b).
    write(a, "old a");
    {
      StagedFiles files("Test");
      stage(files, a, "new a");
      stage(files, b, "new b");
      files.publish();
    }
    require(read(a) == "new a" && read(b) == "new b" && entries(root) == 2, "published, no temporary or backup stays");

    // A failure after two files were published: a and b get their old content back, c did not exist and is not created.
    const auto blocked = root / "blocked.tsv";
    fs::create_directories(blocked / "content");
    bool failed = false;
    try
    {
      StagedFiles files("Test");
      stage(files, a, "newer a");
      stage(files, c, "newer c");
      stage(files, b, "newer b");
      stage(files, blocked, "never");
      files.publish();
    }
    catch (const fs::filesystem_error& error)
    {
      failed = std::string(error.what()).find("Test destination is not a regular file") != std::string::npos;
    }
    require(failed, "a directory as destination is an error that names the files");
    require(read(a) == "new a" && read(b) == "new b", "the previous files are restored");
    require(!fs::exists(c) && fs::is_directory(blocked / "content") && entries(root) == 3, "no new file, temporary or backup stays");

    fs::remove_all(root);
    return 0;
  }
  catch (const std::exception& error)
  {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
