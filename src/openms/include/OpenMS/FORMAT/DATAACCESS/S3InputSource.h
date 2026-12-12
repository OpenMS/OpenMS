// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Julianus Pfeuffer, Timo Sachsenberg $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/CONCEPT/Types.h>
#include <OpenMS/config.h>

#include <memory>
#include <string>

namespace OpenMS
{
  class InputStream; // internal (OpenMS/FORMAT/InputStream.h is not installed), see makeStream()
  /**
    @brief Source for reading XML files from Amazon S3 (s3://bucket/key), with Arrow's S3 filesystem.

    The object is streamed to the parser; gzip and bzip2 compressed objects (recognized by their magic bytes) are
    decompressed on the fly.

    Credentials, region and endpoint are those of Arrow's S3 filesystem: the AWS default credential chain
    (e.g. the environment variables AWS_ACCESS_KEY_ID, AWS_SECRET_ACCESS_KEY and AWS_DEFAULT_REGION, ~/.aws) and the
    query parameters of the URI, e.g. s3://bucket/key?region=eu-central-1, or
    s3://bucket/key?endpoint_override=localhost:9000&scheme=http for an S3-compatible server.

    Where supported, @c tls_ca_file_path and @c tls_ca_dir_path in the URI override the corresponding TLS trust locations.
    On Windows and macOS, Arrow 24 may ignore either option, so supplying a path may not change which CAs are trusted.
    Outside isolated pyOpenMS wheels, unspecified locations use Arrow's global or default settings.

    Needs Arrow with S3 support (as in OpenMS' vcpkg build, arrow[s3]); see isAvailable().

    @ingroup Format
  */
  class OPENMS_DLLAPI S3InputSource
  {
public:
    /**
      @brief Opens the S3 object @p uri.

      @param[in] uri An S3 URI (s3://bucket/key, optionally with query parameters, see above)

      @throws Exception::IllegalArgument if @p uri is no S3 URI or OpenMS has no S3 support (see isAvailable())
      @throws Exception::FileNotFound if the object cannot be opened (e.g. it does not exist, or access is denied)
    */
    explicit S3InputSource(const std::string& uri);

    ~S3InputSource();

    /**
      @brief A stream of the (decompressed) content of the object, for the parser.

      Read errors of the stream throw Exception::IOException; corrupt compressed data throws Exception::ParseError.

      For OpenMS' own readers only: InputStream is an internal type, whose header is not installed. Code outside OpenMS
      reads S3 objects through the file classes, e.g. MzMLFile::load("s3://bucket/run.mzML", exp).

      @throws Exception::IOException if the object cannot be read
    */
    std::unique_ptr<InputStream> makeStream() const;

    /// Whether @p uri is an S3 URI (starts with "s3://")
    static bool isS3URI(const std::string& uri);

    /// Whether OpenMS can read S3 URIs: it was built with an Arrow library that has S3 support
    static bool isAvailable();

    /**
      @brief The size of the S3 object @p uri, in bytes.

      @throws Exception::IllegalArgument, Exception::FileNotFound as the constructor
    */
    static Int64 objectSize(const std::string& uri);

    /**
      @brief The bytes [@p offset, @p offset + @p length) of the S3 object @p uri (fewer at its end).

      @throws Exception::IllegalArgument, Exception::FileNotFound as the constructor
      @throws Exception::IOException if the bytes cannot be read
    */
    static std::string readRange(const std::string& uri, Int64 offset, Int64 length);

    /**
      @brief Shuts down Arrow's S3 APIs if OpenMS initialized them.

      Call it at the end of a program, after its last S3 access. It does nothing
      if the runtime was initialized by another library or already shut down.
      When several libraries use the same shared Arrow runtime, this shuts down
      S3 for all of them if OpenMS initialized it. Do not call it while another
      consumer of that runtime still needs S3.

      On Linux and macOS, OpenMS calls it at exit as well. On Windows it cannot: the exit handlers of OpenMS.dll run after
      Windows has ended the other threads of the process, and the shutdown of the AWS SDK waits for its threads forever.
      On Windows, TOPP tools call it when TOPPBase::main() ends (if S3 was set up while the tool ran, not before, by
      its caller), and pyOpenMS calls it at Python's exit (on every platform); other programs that open S3 URIs on Windows should call it before they exit, or Arrow warns at exit
      that S3 was not finalized.
    */
    static void finalize();

    /// Whether OpenMS has set up Arrow's S3 APIs (for an S3 URI it opened) and finalize() has not shut them down since
    static bool isInitialized();

    S3InputSource(const S3InputSource&) = delete;
    S3InputSource& operator=(const S3InputSource&) = delete;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_; ///< The opened object (Arrow types stay out of this header)
  };

} // namespace OpenMS
