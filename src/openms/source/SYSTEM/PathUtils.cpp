// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow $
// $Authors: Chris Bielow $
// --------------------------------------------------------------------------

#include <OpenMS/SYSTEM/PathUtils.h>

#ifdef _WIN32
#  ifndef NOMINMAX
#    define NOMINMAX
#  endif
#  include <windows.h>

#  include <algorithm>
#  include <climits>
#  include <cwchar>
#endif

namespace OpenMS
{
#ifdef _WIN32
  namespace
  {
    /// Looks up the ANSI code page of the system (see systemCodePage())
    UINT lookupSystemCodePage()
    {
      const UINT active = GetACP();
      if (active != CP_UTF8)
      {
        return active;
      }
      // UTF-8 is the code page of this process (application manifest) or of the whole system (a
      // Windows setting). The registry holds the system's code page, which GetACP() returns in
      // programs without the manifest.
      wchar_t value[16] = {};
      DWORD size = sizeof(value) - sizeof(wchar_t); // in bytes; keeps the terminating zero
      if (RegGetValueW(HKEY_LOCAL_MACHINE, L"SYSTEM\\CurrentControlSet\\Control\\Nls\\CodePage", L"ACP",
                       RRF_RT_REG_SZ, nullptr, value, &size) == ERROR_SUCCESS)
      {
        const unsigned long code_page = std::wcstoul(value, nullptr, 10);
        if (code_page != 0 && code_page <= 65535 && IsValidCodePage(static_cast<UINT>(code_page)))
        {
          return static_cast<UINT>(code_page);
        }
      }
      return CP_UTF8;
    }

    /// The ANSI code page of the system: the one in which programs without a UTF-8 application
    /// manifest read and write narrow strings (e.g. 1252). CP_UTF8 if that is UTF-8 as well.
    UINT systemCodePage()
    {
      static const UINT code_page = lookupSystemCodePage();
      return code_page;
    }

    /// UTF-16 string for @p s in @p code_page; empty if the conversion fails
    std::wstring toWide(const std::string& s, UINT code_page, DWORD flags)
    {
      if (s.empty() || s.size() > static_cast<std::size_t>(INT_MAX))
      {
        return {};
      }
      const int size = MultiByteToWideChar(code_page, flags, s.data(), static_cast<int>(s.size()), nullptr, 0);
      if (size <= 0)
      {
        return {};
      }
      std::wstring wide(static_cast<std::size_t>(size), L'\0');
      if (MultiByteToWideChar(code_page, flags, s.data(), static_cast<int>(s.size()), wide.data(), size) != size)
      {
        return {};
      }
      return wide;
    }
  } // namespace

  namespace Internal
  {
    std::filesystem::path pathFromSystemCodePage(const std::string& s)
    {
      // without MB_ERR_INVALID_CHARS: bytes that the code page does not define are replaced
      std::wstring wide = toWide(s, systemCodePage(), 0);
      if (wide.empty() && !s.empty())
      {
        // should not happen; keep the bytes (as ISO-8859-1), so that the name is at least recognizable in a message
        wide.reserve(s.size());
        for (const unsigned char c : s)
        {
          wide.push_back(static_cast<wchar_t>(c));
        }
      }
      return std::filesystem::path(std::move(wide));
    }
  } // namespace Internal
#endif

  namespace PathUtils
  {
    std::string forExternalProgram(const std::string& file)
    {
#ifdef _WIN32
      if (std::all_of(file.begin(), file.end(), [](unsigned char c) { return c < 0x80; }))
      {
        return file; // the same in every code page
      }
      const UINT code_page = systemCodePage();
      if (code_page == CP_UTF8)
      {
        return file; // programs read narrow strings as UTF-8 on this system
      }
      const std::wstring wide = toWide(file, CP_UTF8, MB_ERR_INVALID_CHARS);
      if (wide.empty())
      {
        return file; // not UTF-8, e.g. in the system's code page already
      }
      // WC_NO_BEST_FIT_CHARS: no similar looking replacement characters, they would name another file
      BOOL used_default = FALSE;
      const int size = WideCharToMultiByte(code_page, WC_NO_BEST_FIT_CHARS, wide.data(), static_cast<int>(wide.size()),
                                           nullptr, 0, nullptr, &used_default);
      if (size <= 0 || used_default)
      {
        return file; // the code page lacks a character
      }
      std::string result(static_cast<std::size_t>(size), '\0');
      used_default = FALSE;
      if (WideCharToMultiByte(code_page, WC_NO_BEST_FIT_CHARS, wide.data(), static_cast<int>(wide.size()),
                              result.data(), size, nullptr, &used_default) != size
          || used_default)
      {
        return file;
      }
      return result;
#else
      return file;
#endif
    }
  } // namespace PathUtils
} // namespace OpenMS
