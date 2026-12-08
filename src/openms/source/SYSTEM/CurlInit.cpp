// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------

#include <OpenMS/SYSTEM/CurlInit.h>

#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/SYSTEM/PathUtils.h>

#include <curl/curl.h>

#include <cstdlib>
#include <filesystem>
#include <system_error>

namespace OpenMS
{
  void CurlInit::ensure()
  {
    static CurlInit instance;
    (void)instance;
  }

  CurlInit::CurlInit()
  {
    curl_global_init(CURL_GLOBAL_DEFAULT);
  }

  CurlInit::~CurlInit()
  {
    curl_global_cleanup();
  }

  const std::vector<std::string>& CurlInit::commonCAFiles()
  {
    static const std::vector<std::string> files = {
      "/etc/ssl/certs/ca-certificates.crt",                // Debian, Ubuntu, Arch, Gentoo
      "/etc/pki/tls/certs/ca-bundle.crt",                  // Fedora, RHEL, AlmaLinux, Rocky
      "/etc/ssl/ca-bundle.pem",                            // openSUSE, SLES
      "/etc/pki/ca-trust/extracted/pem/tls-ca-bundle.pem", // RHEL, CentOS
      "/etc/ssl/cert.pem"                                  // Alpine, macOS, FreeBSD
    };
    return files;
  }

  CurlInit::CALocations CurlInit::chooseCALocations(const std::string& builtin_file, const std::string& builtin_directory,
                                                     const std::string& env_file, const std::string& env_directory,
                                                     const std::vector<std::string>& candidate_files,
                                                     const std::function<bool(const std::string&)>& is_file,
                                                     const std::function<bool(const std::string&)>& is_directory)
  {
    // libcurl loads the bundle first and fails only if nothing was loaded before: a missing directory next to an
    // existing bundle is skipped, a missing bundle is not
    const bool builtin_usable = builtin_file.empty() ? (builtin_directory.empty() || is_directory(builtin_directory))
                                                     : is_file(builtin_file);
    CALocations locations;
    if (builtin_usable)
    {
      return locations;
    }
    locations.use_builtin = false;
    if (!env_file.empty() && is_file(env_file))
    {
      locations.file = env_file;
    }
    // SSL_CERT_DIR may list several directories, as OpenSSL's CA directory lookup (and so CURLOPT_CAPATH) does: keep the
    // existing ones
#ifdef _WIN32
    const char separator = ';';
#else
    const char separator = ':';
#endif
    std::string::size_type begin = 0;
    while (begin <= env_directory.size())
    {
      std::string::size_type end = env_directory.find(separator, begin);
      if (end == std::string::npos)
      {
        end = env_directory.size();
      }
      const std::string directory = env_directory.substr(begin, end - begin);
      if (!directory.empty() && is_directory(directory))
      {
        locations.directory += (locations.directory.empty() ? "" : std::string(1, separator)) + directory;
      }
      begin = end + 1;
    }
    // A bundle also next to SSL_CERT_DIR, as OpenSSL keeps its default bundle then: clients that can only be given a bundle
    // and a directory, not told to drop the built-in bundle (e.g. the AWS SDK through Arrow), need one to replace it
    if (locations.file.empty())
    {
      for (const std::string& candidate : candidate_files)
      {
        if (is_file(candidate))
        {
          locations.file = candidate;
          break;
        }
      }
    }
    return locations; // both empty: OpenSSL's default locations (CURL_CA_FALLBACK)
  }

  const CurlInit::CALocations& CurlInit::caLocations()
  {
#if LIBCURL_VERSION_NUM >= 0x075400 // 7.84.0: CURLINFO_CAINFO and CURLINFO_CAPATH
    static const CALocations locations = []
    {
      ensure();
      std::string builtin_file, builtin_directory;
      if (CURL* probe = curl_easy_init())
      {
        char* file = nullptr;
        char* directory = nullptr;
        if (curl_easy_getinfo(probe, CURLINFO_CAINFO, &file) == CURLE_OK && file != nullptr)
        {
          builtin_file = file;
        }
        if (curl_easy_getinfo(probe, CURLINFO_CAPATH, &directory) == CURLE_OK && directory != nullptr)
        {
          builtin_directory = directory;
        }
        curl_easy_cleanup(probe);
      }
      const auto env_file = PathUtils::getEnv("SSL_CERT_FILE");
      const auto env_directory = PathUtils::getEnv("SSL_CERT_DIR");
      const CALocations chosen = chooseCALocations(
        builtin_file, builtin_directory, env_file.value_or(""), env_directory.value_or(""),
        commonCAFiles(),
        [](const std::string& path) { std::error_code ec; return std::filesystem::is_regular_file(to_path(path), ec); },
        [](const std::string& path) { std::error_code ec; return std::filesystem::is_directory(to_path(path), ec); });
      if (!chosen.use_builtin)
      {
        OPENMS_LOG_DEBUG << "libcurl's built-in CA certificates ('" << builtin_file << "', '" << builtin_directory
                         << "') do not exist here; using CA bundle '" << chosen.file << "' and CA directory '"
                         << chosen.directory << "' (empty: OpenSSL's default locations)" << std::endl;
      }
      return chosen;
    }();
#else
    static const CALocations locations; // the built-in locations are kept
#endif
    return locations;
  }

  void CurlInit::setUpCACertificates(void* easy_handle)
  {
    if (easy_handle == nullptr)
    {
      return;
    }
    const CALocations& locations = caLocations();
    if (locations.use_builtin)
    {
      return;
    }
    CURL* easy = static_cast<CURL*>(easy_handle);
    const char* file = locations.file.empty() ? nullptr : locations.file.c_str();
    const char* directory = locations.directory.empty() ? nullptr : locations.directory.c_str();
    curl_easy_setopt(easy, CURLOPT_CAINFO, file);
    curl_easy_setopt(easy, CURLOPT_CAPATH, directory);
    // an HTTPS proxy (e.g. from https_proxy) is verified with its own CA options, whose default is the same bundle
    curl_easy_setopt(easy, CURLOPT_PROXY_CAINFO, file);
    curl_easy_setopt(easy, CURLOPT_PROXY_CAPATH, directory);
  }
}
