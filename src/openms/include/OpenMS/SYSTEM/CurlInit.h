// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/config.h>

#include <functional>
#include <string>
#include <vector>

namespace OpenMS
{
  /// Thread-safe RAII guard for curl_global_init / curl_global_cleanup.
  /// Call CurlInit::ensure() before using any curl API.
  class CurlInit
  {
  public:
    OPENMS_DLLAPI static void ensure();

    /// Where libcurl takes the CA certificates for verifying TLS peers from (see chooseCALocations())
    struct CALocations
    {
      /// Keep libcurl's built-in CA bundle and CA directory: no option is set
      bool use_builtin = true;
      /// Otherwise the CA bundle for CURLOPT_CAINFO; empty: the option is cleared
      std::string file;
      /// Otherwise the CA directory for CURLOPT_CAPATH; empty: the option is cleared
      std::string directory;
    };

    /**
      @brief Points a new libcurl easy handle at CA certificates that exist on this system

      The CA bundle (and CA directory) libcurl uses by default is the one its build found on the build machine. A libcurl
      built on one Linux distribution and used on another, as in the pyOpenMS wheels (built on AlmaLinux, whose bundle
      is /etc/pki/tls/certs/ca-bundle.crt), then looks for a file that does not exist, and every HTTPS transfer fails with
      CURLE_SSL_CACERT_BADFILE. In that case only, this sets CURLOPT_CAINFO and CURLOPT_CAPATH of @p easy_handle as
      chooseCALocations() decides. Where libcurl's built-in locations exist, or it has none (e.g. Schannel on Windows),
      the handle is left as it is. The CA options for an HTTPS proxy (CURLOPT_PROXY_CAINFO, CURLOPT_PROXY_CAPATH) are set
      the same way, as libcurl's default for them is the same built-in bundle.

      The choice (caLocations()) is made once per process. Call this for every new handle, before its transfer starts.

      @param[in,out] easy_handle The libcurl easy handle (a CURL*, passed as void* to keep curl.h out of this header); nullptr is
             ignored
    */
    OPENMS_DLLAPI static void setUpCACertificates(void* easy_handle);

    /**
      @brief The CA certificates setUpCACertificates() gives libcurl handles in this process

      Made once, from libcurl's built-in locations, SSL_CERT_FILE, SSL_CERT_DIR and commonCAFiles() (see
      chooseCALocations()). Also for libcurl handles that OpenMS does not make itself, e.g. those of the AWS SDK behind
      S3InputSource. With a libcurl older than 7.84, which cannot report its built-in locations, they are kept.
    */
    OPENMS_DLLAPI static const CALocations& caLocations();

    /**
      @brief Decides where libcurl takes the CA certificates from (the logic of setUpCACertificates())

      libcurl fails a TLS transfer if its CA bundle cannot be loaded, or, without a bundle, its CA directory. So libcurl's
      built-in locations are kept if the built-in bundle exists, or there is no built-in bundle and the built-in directory
      exists or is not set either. Otherwise, in this order:
      - as CA bundle @p env_file (SSL_CERT_FILE) if it exists, else the first existing file of @p candidate_files (also
        with a CA directory, as OpenSSL keeps its default bundle next to SSL_CERT_DIR);
      - as CA directory the existing directories of the list @p env_directory (SSL_CERT_DIR, separated by ':', on
        Windows ';');
      - with neither: libcurl then uses OpenSSL's default locations (where it was built with CURL_CA_FALLBACK, as
        vcpkg's curl[openssl] is), which also read SSL_CERT_FILE and SSL_CERT_DIR.

      @param[in] builtin_file libcurl's built-in CA bundle (CURLINFO_CAINFO), empty if none
      @param[in] builtin_directory libcurl's built-in CA directory (CURLINFO_CAPATH), empty if none
      @param[in] env_file The value of SSL_CERT_FILE, empty if unset
      @param[in] env_directory The value of SSL_CERT_DIR, empty if unset
      @param[in] candidate_files The CA bundles to try, in order (see commonCAFiles())
      @param[in] is_file Whether a path is an existing file
      @param[in] is_directory Whether a path is an existing directory
    */
    OPENMS_DLLAPI static CALocations chooseCALocations(const std::string& builtin_file, const std::string& builtin_directory,
                                                       const std::string& env_file, const std::string& env_directory,
                                                       const std::vector<std::string>& candidate_files,
                                                       const std::function<bool(const std::string&)>& is_file,
                                                       const std::function<bool(const std::string&)>& is_directory);

    /// The CA bundle files of common systems, in the order setUpCACertificates() tries them
    OPENMS_DLLAPI static const std::vector<std::string>& commonCAFiles();

  private:
    CurlInit();
    ~CurlInit();
    CurlInit(const CurlInit&) = delete;
    CurlInit& operator=(const CurlInit&) = delete;
  };
}
