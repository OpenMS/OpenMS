// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/config.h>

#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace OpenMS
{
  namespace Internal
  {
    /**
      @brief Read-only reader for Microsoft Compound File Binary (CFB / OLE2 structured storage) files,
             MS-CFB major version 3 (512 B sectors) and 4 (4096 B sectors).

      CFB is the container format of, e.g., SCIEX .wiff files. This class implements the subset of
      the [MS-CFB] specification that is needed to locate a stream by its path and read all of it:
      header, DIFAT (the 109 header entries plus DIFAT sector chains), FAT, MiniFAT, the mini stream
      (stream cutoff 4096 bytes) and the directory. It was written from the public [MS-CFB] specification
      and depends on nothing but the C++ standard library.

      Behaviour:
      - The file is read on demand through a binary std::ifstream. Only the FAT, the MiniFAT, the directory
        and (lazily, on first use) the mini stream are kept in memory, so large files are supported.
      - Paths are '/'-separated, e.g. "/SampleSubtree/Sample1/Idx"; the leading '/' is optional and
        empty components are ignored. Names are compared case-insensitively. MS-CFB prescribes simple
        Unicode upper-casing of UTF-16 code units; this implementation upper-cases ASCII letters
        (a-z) only and compares every other character exactly, which covers all names used by known
        writers of .wiff files.
      - The directory tree is enumerated completely when the file is opened; the red-black ordering of
        sibling trees is not relied upon (real-world writers violate it). On duplicate names (which are
        invalid) the first one found wins, and listStreams() lists only that one. Used directory entries with an
        empty name are ignored.
      - All structures are validated: version / sector size combination, byte order mark, mini sector size,
        mini stream cutoff (only 4096 is accepted), sector chains (no FREESECT/FATSECT/DIFSECT inside a chain,
        no cycles, no early end; the MiniFAT chain must hold the number of sectors declared in the header),
        directory links (in range, no cycles or shared nodes), and every read is
        bounds-checked against the file size. Every sector of a chain must start inside the file (and every mini
        sector inside the mini stream), so a chain can never be longer than the file. Malformed files raise
        Exception::ParseError; a forged size field or sector chain never leads to a read outside the file or
        to an allocation much larger than the file.
      - In version 3 files, the upper 32 bits of a stream size are ignored (older writers leave garbage there).
      - A final sector that is truncated in the file is accepted for stream data as long as the bytes that are
        actually needed are present. Sectors holding FAT, DIFAT, MiniFAT or directory data must be complete.
      - A cycle or shared node in the directory tree makes the whole file unreadable (Exception::ParseError
        at construction), which is stricter than some other CFB readers that only fail for affected streams.
      - The full paths of all entries are kept in memory. Storages may be nested at most 64 deep, and the total
        length of all entry paths may not exceed 16 times the file size plus 1 MiB (Exception::ParseError at
        construction otherwise), so a crafted deep directory cannot make the index much larger than the file.

      All reading functions are const and serialized internally, so a single instance may be shared
      between threads. A moved-from instance may only be destroyed or assigned to.

      @ingroup FileIO
    */
    class OPENMS_DLLAPI CompoundFileReader
    {
    public:
      /**
        @brief Opens @p path and parses header, DIFAT, FAT, MiniFAT and directory.

        @param[in] path The compound file to open

        @exception Exception::FileNotFound if the file does not exist
        @exception Exception::FileNotReadable if the file exists but cannot be opened
        @exception Exception::ParseError if the file is not a valid compound file
      */
      explicit CompoundFileReader(const std::string& path);

      /// Destructor (closes the file)
      ~CompoundFileReader();

      /// Move constructor
      CompoundFileReader(CompoundFileReader&&) noexcept;

      /// Move assignment
      CompoundFileReader& operator=(CompoundFileReader&&) noexcept;

      /// Not copyable
      CompoundFileReader(const CompoundFileReader&) = delete;

      /// Not copyable
      CompoundFileReader& operator=(const CompoundFileReader&) = delete;

      /// Returns true if the file @p path starts with the 8-byte CFB signature D0 CF 11 E0 A1 B1 1A E1. Never throws.
      static bool hasSignature(const std::string& path) noexcept;

      /// Returns true if a stream (not a storage) exists at @p path (e.g. "/SampleSubtree/Sample1/Idx"; leading '/' optional, case-insensitive)
      bool hasStream(const std::string& path) const;

      /**
        @brief Returns the whole contents of the stream at @p path.

        @exception Exception::ElementNotFound if there is no stream at @p path
        @exception Exception::ParseError if the stream data are corrupt
      */
      std::vector<std::uint8_t> readStream(const std::string& path) const;

      /**
        @brief Returns the whole contents of the stream at @p path, or std::nullopt if there is no such stream.

        @exception Exception::ParseError if the stream exists but its data are corrupt
      */
      std::optional<std::vector<std::uint8_t>> tryReadStream(const std::string& path) const;

      /// Returns the paths of all streams (e.g. "/a/b", original case), sorted; intended for diagnostics
      std::vector<std::string> listStreams() const;

    private:
      class Impl;
      std::unique_ptr<Impl> impl_; ///< pimpl: keeps file handle and parsing state out of the header
    };
  } // namespace Internal
} // namespace OpenMS
