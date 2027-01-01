// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/DATASTRUCTURES/DefaultParamHandler.h>
#include <OpenMS/METADATA/PeptideIdentification.h>
#include <OpenMS/METADATA/PeptideIdentificationList.h>
#include <OpenMS/KERNEL/StandardTypes.h>
#include <OpenMS/METADATA/AnnotatedMSRun.h>

#include <vector>

namespace OpenMS
{
  class AnnotatedMSRun;
  /**
      @brief File adapter for MSP files (NIST spectra library)

      An entry of the 'Mods=' comment (position, residue, name) does not say whether a modification of the first or last
      residue is a terminal one. load() reads it as a terminal modification if ModificationsDB has one of this name for
      this terminus and residue and the terminus is not modified yet, otherwise as a modification of the residue.
      The exception is Carbamidomethyl at an unmodified cysteine, which is read as a modification of the residue.

      @htmlinclude OpenMS_MSPFile.parameters

      @ingroup FileIO
  */
  class OPENMS_DLLAPI MSPFile :
    public DefaultParamHandler
  {
public:

    /** Constructors and destructors
    */
    //@{
    ///Default constructor
    MSPFile();

    /// Copy constructor
    MSPFile(const MSPFile & rhs);

    ///Destructor
    ~MSPFile() override;
    //@}

    /// assignment operator
    MSPFile & operator=(const MSPFile & rhs);

    /**
        @brief Loads a map from a MSPFile file.

        @param[in] exp PeakMap which contains the spectra after reading
        @param[in] filename the filename of the experiment
        @param[out] ids output parameter which contains the peptide identifications from the spectra annotations

        @throw FileNotFound is thrown if the file could not be found
        @throw ParseError is thrown if the given file could not be parsed
        @throw ElementNotFound is thrown if a annotated modification cannot be found in ModificationsDB (PSI-MOD definitions)
    */
    void load(const std::string & filename, PeptideIdentificationList & ids, PeakMap & exp);

    /**
        @brief Loads a map from a MSPFile file.

        @param[in] filename the filename of the experiment
        @param[out] annot_exp annotated experiment with spectra and ids

        @throw FileNotFound is thrown if the file could not be found
        @throw ParseError is thrown if the given file could not be parsed
        @throw ElementNotFound is thrown if a annotated modification cannot be found in ModificationsDB (PSI-MOD definitions)
    */
    void load(const std::string & filename, AnnotatedMSRun & annot_exp);

    /**
        @brief Stores a map in a MSPFile file.

        @throw UnableToCreateFile is thrown if the given file could not be created
    */
    void store(const std::string & filename, const AnnotatedMSRun & exp) const;

protected:

    /// reads the header information and stores it as metainfo in the spectrum
    void parseHeader_(const std::string & header, PeakSpectrum & spec);
  };

} // namespace OpenMS

