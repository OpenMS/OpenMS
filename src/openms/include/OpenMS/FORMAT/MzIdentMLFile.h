// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Mathias Walzer $
// $Authors: Andreas Bertsch, Mathias Walzer $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/FORMAT/XMLFile.h>
#include <OpenMS/CONCEPT/ProgressLogger.h>
#include <OpenMS/DATASTRUCTURES/StringListUtils.h>
#include <OpenMS/METADATA/ProteinIdentification.h>
#include <OpenMS/METADATA/PeptideIdentification.h>
#include <OpenMS/METADATA/PeptideIdentificationList.h>

#include <vector>

namespace OpenMS
{
  /**
      @brief File adapter for MzIdentML files

      This file adapter exposes the internal MzIdentML processing capabilities to the library. The file
      adapter interface is kept the same as idXML file adapter for downward capability reasons.
      Files are read with the SAX2 interface of libxml2 (Internal::MzIdentMLSAXHandler, one
      SpectrumIdentificationResult at a time) and written with Internal::MzIdentMLHandler.

      @note due to the limited capabilities of idXML/PeptideIdentification/ProteinIdentification not all
        MzIdentML features can be supported. Development for these structures will be discontinued, a new
        interface with appropriate structures will be provided.
      @note If a critical error occurs due to the missing functionality, Exception::NotImplemented is thrown.

      @note All PSM will be read into PeptideIdentification, even the passThreshold=false, threshold will be
        read into ProteinIdentification (i.e. one id run), considered at writing also will only be the
        threshold set in ProteinIdentification
      @note All PSM will be read into PeptideIdentification, even the passThreshold=false

      <b>Protein groups</b> (protein inference results) are stored in the @c ProteinDetectionList, following the
      protein grouping guidelines of mzIdentML 1.2:
      - Each indistinguishable protein group (ProteinIdentification::getIndistinguishableProteins()) becomes a
        @c ProteinAmbiguityGroup of "leading protein"s, with the group score and whether it passes the threshold.
        Groups of decoy proteins do not pass. After protein inference without grouping, each protein is a group of its own.
      - General protein groups (ProteinIdentification::getProteinGroups()) become "cluster identifier"s of the groups
        they consist of.
      - Only one identification run may have protein inference results (mzIdentML allows only one
        @c ProteinDetectionList); otherwise no protein groups are written.
      - Each protein references the top-ranked PSMs that support it; proteins without PSMs are not written.
      - A cutoff on group scores recorded by IDFilter (@p score:proteingroup) or FalseDiscoveryRate (@p FDR:protein with
        @p proteingroup) becomes the threshold of the @c ProteinDetectionProtocol, if the run has indistinguishable
        groups (it does not apply to the protein scores of one group per protein).

      When reading, the protein groups of a @c ProteinDetectionList are added to the identification run that they
      were inferred from. Files without "leading protein" annotations (e.g. mzIdentML 1.1) are supported: there, the
      proteins of an ambiguity group with the same, largest set of peptides become an indistinguishable group.
      The threshold of the @c ProteinDetectionProtocol is read back as the cutoff on group scores
      (Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD).
      See Internal::MzIdentMLProteinDetection for details of the mapping.

      @ingroup FileIO
  */
  class OPENMS_DLLAPI MzIdentMLFile :
    public Internal::XMLFile,
    public ProgressLogger
  {
public:
    ///Default constructor
    MzIdentMLFile();
    ///Destructor
    ~MzIdentMLFile() override;

    /**
        @brief Loads the identifications from a MzIdentML file.

        @exception Exception::FileNotFound is thrown if the file could not be opened
        @exception Exception::ParseError is thrown if an error occurs during parsing
    */
    void load(const std::string& filename, std::vector<ProteinIdentification>& poid, PeptideIdentificationList& peid);

    /**
        @brief Stores the identifications in a MzIdentML file.

        @exception Exception::UnableToCreateFile is thrown if the file could not be created
    */
    void store(const std::string& filename, const std::vector<ProteinIdentification>& poid, const PeptideIdentificationList& peid) const;

    /**
        @brief Checks if a file is valid with respect to the mapping file and the controlled vocabulary.

        For files of mzIdentML version 1.2 and later, the protein grouping rules of mzIdentML 1.2
        (share/OpenMS/MAPPING/mzIdentML-1.2-mapping.xml) are checked as well.

        @param[in] filename File name of the file to be checked.
        @param[out] errors Errors during the validation are returned in this output parameter.
        @param[out] warnings Warnings during the validation are returned in this output parameter.

        @exception Exception::FileNotFound is thrown if the file could not be opened
    */
    bool isSemanticallyValid(const std::string& filename, StringList& errors, StringList& warnings);

    /**
        @brief Checks if a file validates against the mzIdentML schema that matches its declared version.

        Unlike the base-class @ref Internal::XMLFile::isValid (which always validates against the schema
        the file adapter was constructed with), this overload first detects the mzIdentML version declared
        in @p filename and validates against the corresponding schema (1.1.0, 1.2.0 or 1.3.0). This keeps
        older, still-valid mzIdentML files from being reported as invalid just because OpenMS now writes
        1.3.0. The schema version actually used is returned via @p used_version.

        @param[in]     filename     File name of the file to be checked.
        @param[in,out] os           Error-message sink for validation errors.
        @param[out]    used_version Receives the schema version the file was validated against.

        @exception Exception::FileNotFound is thrown if the file could not be opened
    */
    bool isValid(const std::string& filename, std::ostream& os, std::string& used_version);

    /**
        @brief Detect the mzIdentML version declared in @p filename (e.g. "1.1.0").

        Reads the @c version attribute, or else the namespace, of the root element. Falls back to the
        adapter's default version (1.3.0) if no version can be determined or no matching schema exists.
    */
    std::string detectVersion(const std::string& filename) const;

private:

  };

} // namespace OpenMS

