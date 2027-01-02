// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
// 
// --------------------------------------------------------------------------
// $Maintainer: Hannes Roest $
// $Authors: Hannes Roest $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/KERNEL/StandardTypes.h>
#include <OpenMS/FORMAT/OPTIONS/PeakFileOptions.h>

namespace OpenMS
{
  class OnDiscMSExperiment;
  typedef OpenMS::OnDiscMSExperiment OnDiscPeakMap;

  /**
    @brief A class to load an indexedmzML file.

    Providing the same interface as the other classes such as MzMLFile,
    MzXMLFile etc. to load and store a file. Reading a file from disk will load
    the file into a OnDiscMSExperiment while the class can write to disk both,
    a MSExperiment and a OnDiscMSExperiment.

  */
  class OPENMS_DLLAPI IndexedMzMLFileLoader
  {
    public:

    /// Constructor
    IndexedMzMLFileLoader();

    /// Destructor
    ~IndexedMzMLFileLoader();

    /// Mutable access to the options for loading/storing
    PeakFileOptions& getOptions();

    /// Non-mutable access to the options for loading/storing
    const PeakFileOptions& getOptions() const;

    /// set options for loading/storing
    void setOptions(const PeakFileOptions &);

    /**
      @brief Load a file

      Tries to parse the file, success needs to be checked with the return value.

      @note The return value only distinguishes a successfully parsed indexed mzML
      from a file that exists but is @b not a valid/indexed mzML (in which case @c false
      is returned and @p exp is left empty/invalid). It does @b not signal every error:
      a missing or unreadable file still throws Exception::FileNotFound /
      Exception::FileNotReadable / Exception::IOException, and a corrupt
      @c indexListOffset throws Exception::ConversionError (both raised while reading the
      index footer, before any value is returned). This differs from the sibling file
      classes (MzMLFile, MzDataFile, MzXMLFile) whose load() returns @c void and reports
      all failures via exceptions.

      @param[in] filename Filename determines where the file is located
      @param[out] exp Object which will contain the data after the call

      @return Indicates whether parsing was successful (if it is false, the file exists but
              most likely was not an mzML or not indexed); the return value must be checked.

      @throws Exception::FileNotFound if @p filename does not exist.
      @throws Exception::FileNotReadable if @p filename cannot be read.
      @throws Exception::ConversionError if the index footer (indexListOffset) is corrupt.
    */
    bool load(const std::string& filename, OnDiscPeakMap& exp);

    /**
      @brief Store a file from an on-disc data-structure

      @param[in] filename Filename determines where the file will be stored 
      @param[out] exp MS data to be stored

      @throws Exception::UnableToCreateFile if the file could not be written completely.
    */
    void store(const std::string& filename, OnDiscPeakMap& exp);

    /**
      @brief Store a file from an in-memory data-structure

      @param[in] filename Filename determines where the file will be stored 
      @param[out] exp MS data to be stored
    */
    void store(const std::string& filename, PeakMap& exp);

private:

    /// Options for storing
    PeakFileOptions options_;

  };
}


