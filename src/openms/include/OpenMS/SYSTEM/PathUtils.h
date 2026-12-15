// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow $
// $Authors: Chris Bielow $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/OpenMSConfig.h>

#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <optional>
#include <string>

namespace OpenMS
{
  namespace PathUtils
  {
    /**
      @brief Return the basename using either slash style on every platform.
      @param[in] file Path to inspect without filesystem access or normalization.
      @return The part after the last slash, or the entire string without a slash.
    */
    inline std::string basename(const std::string& file)
    {
      // Preserve File::basename's unsigned npos + 1 wraparound to zero.
      return file.substr(file.find_last_of("\\/") + 1);
    }
  }

#ifdef _WIN32
  namespace Internal
  {
    /// Windows only, used by to_path(): the path for a file name that is not valid UTF-8, read in
    /// the ANSI code page of the system. That is the code page in which programs without a UTF-8
    /// application manifest read and write narrow strings (e.g. Windows-1252), also where UTF-8 is
    /// the code page of this process. Bytes that the code page does not define are replaced; the
    /// function does not throw because of them.
    OPENMS_DLLAPI std::filesystem::path pathFromSystemCodePage(const std::string& s);
  }
#endif

  /// Convert a UTF-8 std::string to std::filesystem::path safely on all platforms.
  /// On Windows, std::filesystem::path(std::string) uses the current code page, not UTF-8,
  /// so we explicitly construct from u8string. If the bytes are not valid UTF-8 (e.g., a
  /// file name read from a text file that was saved in the ANSI code page), they are read in
  /// the ANSI code page of the system (see Internal::pathFromSystemCodePage()).
  /// Guard on the compiler's _WIN32, not OPENMS_WINDOWSPLATFORM: this header pulls
  /// in nothing that defines the latter, so keying an inline function on it would
  /// select the wrong branch in TUs that haven't seen <OpenMS/config.h> (an ODR
  /// violation).
  inline std::filesystem::path to_path(const std::string& s)
  {
#ifdef _WIN32
    try
    {
      return std::filesystem::path(std::u8string(reinterpret_cast<const char8_t*>(s.data()), s.size()));
    }
    catch (const std::system_error&)
    {
      // Not valid UTF-8. std::filesystem::path(s) would use the code page of the process, which is
      // UTF-8 as well in programs with the UTF-8 application manifest, and throw again.
      return Internal::pathFromSystemCodePage(s);
    }
#else
    return std::filesystem::path(std::u8string(reinterpret_cast<const char8_t*>(s.data()), s.size()));
#endif
  }

  /// Convert a std::filesystem::path to a UTF-8 std::string (the inverse of to_path()).
  /// Use this instead of path::string(), which on Windows converts to the current ANSI code page
  /// and loses (or throws on) characters that the code page cannot represent.
  inline std::string from_path(const std::filesystem::path& p)
  {
    const std::u8string s = p.u8string();
    return std::string(reinterpret_cast<const char*>(s.data()), s.size());
  }

  /// Like from_path(), but with '/' as the directory separator on every platform
  /// (the UTF-8 counterpart of path::generic_string()).
  inline std::string from_path_generic(const std::filesystem::path& p)
  {
    const std::u8string s = p.generic_u8string();
    return std::string(reinterpret_cast<const char*>(s.data()), s.size());
  }

  namespace PathUtils
  {
    /**
      @brief std::fopen() for a std::filesystem::path (e.g. from to_path()).

      On Windows the file is opened via its UTF-16 name (_wfopen), so every character works, and so
      does a path in the extended-length form (`\\?\C:\...`), which may be longer than MAX_PATH.
      Elsewhere it is std::fopen() of the native (UTF-8) name.

      @param[in] file The path to open
      @param[in] mode The std::fopen() mode string (ASCII)
      @return The opened stream, or nullptr on failure (errno is set)
    */
    inline std::FILE* fopen(const std::filesystem::path& file, const char* mode)
    {
#ifdef _WIN32
      const std::string mode_narrow(mode);
      const std::wstring mode_wide(mode_narrow.begin(), mode_narrow.end()); // mode strings are ASCII
      return ::_wfopen(file.c_str(), mode_wide.c_str());
#else
      return std::fopen(file.c_str(), mode);
#endif
    }

    /**
      @brief std::fopen() for a UTF-8 encoded file name.

      On Windows, std::fopen() interprets the name in the ANSI code page, so a file whose name
      holds characters outside that code page cannot be opened. This opens the file via the
      UTF-16 name (_wfopen) instead. Elsewhere it is std::fopen().

      @param[in] file UTF-8 encoded file name (or, on Windows, a name in the ANSI code page; see to_path())
      @param[in] mode The std::fopen() mode string (ASCII)
      @return The opened stream, or nullptr on failure (errno is set)
    */
    inline std::FILE* fopen(const std::string& file, const char* mode)
    {
      return fopen(to_path(file), mode);
    }

    /**
      @brief std::fopen() for a UTF-8 encoded C string: the same as the std::string overload.

      Without it, a C string would match the std::string and the std::filesystem::path overload
      equally well (an ambiguous call).
    */
    inline std::FILE* fopen(const char* file, const char* mode)
    {
      return fopen(std::string(file), mode);
    }

    /**
      @brief Read an environment variable as UTF-8.

      On Windows, std::getenv() returns the value in the ANSI code page (characters outside it are
      replaced by '?'), which breaks e.g. a user profile or temp directory with non-ASCII characters.
      This reads the UTF-16 value (_wgetenv) and converts it to UTF-8. Elsewhere it is std::getenv().

      @param[in] name Name of the variable (ASCII)
      @return The value, or std::nullopt if the variable is not set
    */
    inline std::optional<std::string> getEnv(const std::string& name)
    {
#ifdef _WIN32
      const std::wstring name_wide(name.begin(), name.end()); // variable names are ASCII
      const wchar_t* value = ::_wgetenv(name_wide.c_str());
      if (value == nullptr)
      {
        return std::nullopt;
      }
      return from_path(std::filesystem::path(std::wstring(value)));
#else
      const char* value = std::getenv(name.c_str());
      if (value == nullptr)
      {
        return std::nullopt;
      }
      return std::string(value);
#endif
    }

    /**
      @brief A file name as a program expects it that reads file names in the code page of the system, not as UTF-8.

      For file names that OpenMS writes into a file which another program reads, e.g. the parameter
      file of a search engine. File names on the command line of another program do not need this:
      ExternalProcess passes them as UTF-16.

      On Windows, programs read narrow strings in the ANSI code page of the system, unless they opt in
      to UTF-8. If that code page has all characters of @p file, the name is returned in that code
      page. Otherwise @p file is returned unchanged: a name with other characters can only be handed
      over as UTF-8. On other platforms file names are UTF-8, and @p file is returned unchanged.

      @param[in] file UTF-8 encoded file name
      @return @p file in the ANSI code page of the system (on Windows, if it has all characters), else @p file
    */
    OPENMS_DLLAPI std::string forExternalProgram(const std::string& file);
  } // namespace PathUtils
} // namespace OpenMS
