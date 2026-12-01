// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

///////////////////////////
#include <OpenMS/SYSTEM/CurlInit.h>
///////////////////////////

#include <set>

using namespace OpenMS;
using namespace std;

START_TEST(CurlInit, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

START_SECTION(static void ensure())
{
  CurlInit::ensure();
  CurlInit::ensure(); // idempotent
  NOT_TESTABLE
}
END_SECTION

START_SECTION(static const std::vector<std::string>& commonCAFiles())
{
  const vector<string>& files = CurlInit::commonCAFiles();
  TEST_EQUAL(files.empty(), false)
  TEST_STRING_EQUAL(files.front(), "/etc/ssl/certs/ca-certificates.crt")
  TEST_EQUAL(&files == &CurlInit::commonCAFiles(), true)
}
END_SECTION

START_SECTION((static CALocations chooseCALocations(const std::string& builtin_file, const std::string& builtin_directory, const std::string& env_file, const std::string& env_directory, const std::vector<std::string>& candidate_files, const std::function<bool(const std::string&)>& is_file, const std::function<bool(const std::string&)>& is_directory)))
{
  // a simulated file system
  set<string> files, directories;
  auto is_file = [&files](const string& path) { return files.count(path) > 0; };
  auto is_directory = [&directories](const string& path) { return directories.count(path) > 0; };
  const string alma = "/etc/pki/tls/certs/ca-bundle.crt";
  const string debian = "/etc/ssl/certs/ca-certificates.crt";
  const vector<string> candidates = {debian, alma, "/etc/ssl/cert.pem"};

  // the built-in bundle exists (wheel on AlmaLinux): keep it, even with a missing built-in directory
  files = {alma, debian};
  CurlInit::CALocations l = CurlInit::chooseCALocations(alma, "/missing/dir", "", "", candidates, is_file, is_directory);
  TEST_EQUAL(l.use_builtin, true)
  TEST_STRING_EQUAL(l.file, "")
  TEST_STRING_EQUAL(l.directory, "")

  // SSL_CERT_FILE does not replace an existing built-in bundle
  l = CurlInit::chooseCALocations(alma, "", debian, "", candidates, is_file, is_directory);
  TEST_EQUAL(l.use_builtin, true)

  // no built-in locations (e.g. Schannel), or only an existing built-in directory: keep libcurl's defaults
  files.clear();
  directories = {"/etc/ssl/certs"};
  TEST_EQUAL(CurlInit::chooseCALocations("", "", "", "", candidates, is_file, is_directory).use_builtin, true)
  TEST_EQUAL(CurlInit::chooseCALocations("", "/etc/ssl/certs", "", "", candidates, is_file, is_directory).use_builtin, true)

  // only a built-in directory, and it is missing
  l = CurlInit::chooseCALocations("", "/missing/dir", "", "", candidates, is_file, is_directory);
  TEST_EQUAL(l.use_builtin, false)

  // the Linux wheel (AlmaLinux bundle built in) on Debian/Ubuntu: the first existing candidate
  files = {debian, "/etc/ssl/cert.pem"};
  l = CurlInit::chooseCALocations(alma, "", "", "", candidates, is_file, is_directory);
  TEST_EQUAL(l.use_builtin, false)
  TEST_STRING_EQUAL(l.file, debian)
  TEST_STRING_EQUAL(l.directory, "")

  // ... but SSL_CERT_FILE and SSL_CERT_DIR come first, each if it exists
  files.insert("/opt/corp/ca.pem");
  directories.insert("/opt/corp/certs");
  l = CurlInit::chooseCALocations(alma, "", "/opt/corp/ca.pem", "/opt/corp/certs", candidates, is_file, is_directory);
  TEST_EQUAL(l.use_builtin, false)
  TEST_STRING_EQUAL(l.file, "/opt/corp/ca.pem")
  TEST_STRING_EQUAL(l.directory, "/opt/corp/certs")
  // SSL_CERT_DIR alone: a bundle is still chosen (OpenSSL keeps its default bundle; the AWS SDK needs one)
  l = CurlInit::chooseCALocations(alma, "", "", "/opt/corp/certs", candidates, is_file, is_directory);
  TEST_STRING_EQUAL(l.file, debian)
  TEST_STRING_EQUAL(l.directory, "/opt/corp/certs")
  // a missing SSL_CERT_FILE is skipped
  l = CurlInit::chooseCALocations(alma, "", "/missing/ca.pem", "", candidates, is_file, is_directory);
  TEST_STRING_EQUAL(l.file, debian)
#ifndef OPENMS_WINDOWSPLATFORM
  // SSL_CERT_DIR is a list: its existing directories are kept, missing ones dropped
  directories.insert("/etc/ssl/certs");
  l = CurlInit::chooseCALocations(alma, "", "", "/opt/corp/certs:/missing/dir:/etc/ssl/certs", candidates, is_file, is_directory);
  TEST_STRING_EQUAL(l.file, debian)
  TEST_STRING_EQUAL(l.directory, "/opt/corp/certs:/etc/ssl/certs")
  l = CurlInit::chooseCALocations(alma, "", "", "/missing/dir:", candidates, is_file, is_directory);
  TEST_STRING_EQUAL(l.directory, "")
  TEST_STRING_EQUAL(l.file, debian)
#endif

  // nothing exists: clear both options, so that libcurl falls back to OpenSSL's default locations
  files.clear();
  directories.clear();
  l = CurlInit::chooseCALocations(alma, "", "", "", candidates, is_file, is_directory);
  TEST_EQUAL(l.use_builtin, false)
  TEST_STRING_EQUAL(l.file, "")
  TEST_STRING_EQUAL(l.directory, "")
}
END_SECTION

START_SECTION(static void setUpCACertificates(void* easy_handle))
{
  CurlInit::setUpCACertificates(nullptr); // ignored
  NOT_TESTABLE // the handles are set up by NetworkGetRequest, HTTPInputSource and MascotRemoteQuery
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
END_TEST
