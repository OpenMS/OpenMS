// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow $
// $Authors: Chris Bielow $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

#include <OpenMS/SYSTEM/PathUtils.h>

using namespace OpenMS;

namespace
{
  // Read a filesystem::path back as UTF-8 bytes. u8string() is UTF-8 on every
  // platform (unlike string(), which is lossy on the Windows ANSI code page),
  // so it is the correct cross-platform way to assert a byte-exact round-trip.
  std::string asUtf8(const std::filesystem::path& p)
  {
    const std::u8string u8 = p.u8string();
    return std::string(reinterpret_cast<const char*>(u8.data()), u8.size());
  }
}

START_TEST(PathUtils, "$Id$")

START_SECTION(std::filesystem::path to_path(const std::string& s))
{
  // ASCII: identical on all platforms
  TEST_EQUAL(to_path("ASCII_only.txt").string(), "ASCII_only.txt")

  // UTF-8 encoded 'ä' (U+00E4 → 0xC3 0xA4): valid UTF-8, works on all platforms
  const std::string utf8_ae{'\xC3', '\xA4'};
  std::filesystem::path p_utf8 = to_path(utf8_ae + ".mzML");
  TEST_FALSE(p_utf8.empty())
  TEST_EQUAL(asUtf8(p_utf8), utf8_ae + ".mzML")

  // Round-trip invariant for valid UTF-8: to_path() -> u8string() must reproduce
  // the original bytes on every platform. All file I/O now flows through to_path()
  // after the Qt removal, so these guard the non-ASCII path handling end to end.

  // CJK (Japanese "日本語")
  const std::string cjk{'\xE6', '\x97', '\xA5', '\xE6', '\x9C', '\xAC', '\xE8', '\xAA', '\x9E'};
  const std::string cjk_file = cjk + ".mzML";
  std::filesystem::path p_cjk = to_path(cjk_file);
  TEST_FALSE(p_cjk.empty())
  TEST_EQUAL(asUtf8(p_cjk), cjk_file)

  // Embedded spaces and parentheses
  const std::string spaced = "my data file (run 1).mzML";
  std::filesystem::path p_spaced = to_path(spaced);
  TEST_FALSE(p_spaced.empty())
  TEST_EQUAL(asUtf8(p_spaced), spaced)

  // Long name (well beyond the historical Windows MAX_PATH of 260): constructing
  // the path object must not truncate or throw (the 260 limit applies to filesystem
  // operations, not to the path object itself).
  const std::string longname = std::string(300, 'a') + ".mzML";
  std::filesystem::path p_long = to_path(longname);
  TEST_FALSE(p_long.empty())
  TEST_EQUAL(asUtf8(p_long), longname)
  TEST_EQUAL(asUtf8(p_long).size(), longname.size())

  // Mixed CJK + Latin-1 diacritics with a space ("测试 äö")
  const std::string mixed{'\xE6', '\xB5', '\x8B', '\xE8', '\xAF', '\x95', ' ', '\xC3', '\xA4', '\xC3', '\xB6'};
  const std::string mixed_file = mixed + ".featureXML";
  std::filesystem::path p_mixed = to_path(mixed_file);
  TEST_FALSE(p_mixed.empty())
  TEST_EQUAL(asUtf8(p_mixed), mixed_file)

#ifdef _WIN32
  // Windows-1252 encoded 'ä' (0xE4) — previously crashed with std::system_error
  // because the lone byte 0xE4 is not valid UTF-8. The fixed to_path() must fall
  // back to the ANSI code page and succeed.
  const std::string ansi_ae{'\xE4'};
  bool threw = false;
  std::filesystem::path p_ansi;
  try
  {
    p_ansi = to_path(ansi_ae + ".mzML");
  }
  catch (...)
  {
    threw = true;
  }
  TEST_FALSE(threw)
  TEST_FALSE(p_ansi.empty())
  // Verify the wide representation contains 'ä' (U+00E4)
  TEST_TRUE(p_ansi.wstring().find(L'\xE4') != std::wstring::npos)

  // UNC network-share path (\\server\share\file.mzML): pure-ASCII, valid UTF-8, must construct without
  // throwing; the server/share components and backslash separators survive into the wide representation.
  bool unc_threw = false;
  std::filesystem::path p_unc;
  try
  {
    p_unc = to_path("\\\\server\\share\\data.mzML");
  }
  catch (...)
  {
    unc_threw = true;
  }
  TEST_FALSE(unc_threw)
  TEST_FALSE(p_unc.empty())
  TEST_TRUE(p_unc.wstring().find(L"server") != std::wstring::npos)
  TEST_TRUE(p_unc.wstring().find(L"share") != std::wstring::npos)

  // UNC path carrying an ANSI-code-page (Windows-1252) filename byte 0xE4: the lone 0xE4 is not valid
  // UTF-8, so to_path() must take the ANSI fallback (no throw) and still decode 'ä' (U+00E4).
  bool unc_ansi_threw = false;
  std::filesystem::path p_unc_ansi;
  const std::string unc_ansi = std::string("\\\\server\\share\\") + '\xE4' + ".mzML";
  try
  {
    p_unc_ansi = to_path(unc_ansi);
  }
  catch (...)
  {
    unc_ansi_threw = true;
  }
  TEST_FALSE(unc_ansi_threw)
  TEST_FALSE(p_unc_ansi.empty())
  TEST_TRUE(p_unc_ansi.wstring().find(L'\xE4') != std::wstring::npos)
#endif
}
END_SECTION

START_SECTION(std::FILE* PathUtils::fopen(const std::filesystem::path& file, const char* mode))
{
  // write through the path overload, read back through the std::string and the C string overload
  // (all calls happen outside the comparison macros, which only compare their results)
  std::string tmp;
  NEW_TMP_FILE(tmp);
  const std::string utf8_ae{'\xC3', '\xA4'};
  const std::string name = tmp + "_" + utf8_ae + ".txt"; // a non-ASCII name: _wfopen on Windows
  const std::string text = "path overload";

  std::FILE* out = PathUtils::fopen(to_path(name), "wb");
  const bool opened = out != nullptr;
  TEST_EQUAL(opened, true)
  if (opened)
  {
    const int put = std::fputs(text.c_str(), out);
    const int closed = std::fclose(out);
    TEST_EQUAL(put >= 0, true)
    TEST_EQUAL(closed, 0)
  }

  std::FILE* in_string = PathUtils::fopen(name, "rb");
  std::FILE* in_c_string = PathUtils::fopen(name.c_str(), "rb");
  for (std::FILE* in : {in_string, in_c_string})
  {
    const bool readable = in != nullptr;
    TEST_EQUAL(readable, true)
    if (readable)
    {
      char buf[32] = {};
      const std::size_t n = std::fread(buf, 1, sizeof(buf) - 1, in);
      std::fclose(in);
      TEST_EQUAL(n, text.size())
      TEST_STRING_EQUAL(buf, text)
    }
  }

  std::FILE* exclusive = PathUtils::fopen(to_path(name), "wbx"); // the file exists
  const bool exclusive_failed = exclusive == nullptr;
  if (exclusive != nullptr) std::fclose(exclusive);
  TEST_EQUAL(exclusive_failed, true)

  std::FILE* missing = PathUtils::fopen(to_path(name + ".missing"), "rb");
  const bool missing_failed = missing == nullptr;
  if (missing != nullptr) std::fclose(missing);
  TEST_EQUAL(missing_failed, true)

  std::error_code ec;
  std::filesystem::remove(to_path(name), ec);
}
END_SECTION

END_TEST
