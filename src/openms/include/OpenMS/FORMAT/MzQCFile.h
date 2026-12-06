// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Axel Walter $
// $Authors: Axel Walter $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/FORMAT/MzQC.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/METADATA/PeptideIdentificationList.h>
#include <vector>

namespace OpenMS
{
  class FeatureMap;
  
  /**
      @brief File adapter for mzQC files used to load and store mzQC files

      load() reads an mzQC 1.0 file (https://hupo-psi.github.io/mzQC/) into an MzQC object, store(const std::string&, const MzQC&)
      writes one. The store() overload that takes an experiment computes a fixed set of metrics (legacy QC: accessions)
      from it, as QCCalculator does.

      @ingroup FileIO
  */
  class OPENMS_DLLAPI MzQCFile
  {
  public:
    // Default constructor
    MzQCFile() = default;

    /**
      @brief Loads an mzQC file

      The file is checked against the rules of the mzQC 1.0.0 JSON schema (required members, member types, arrays with at
      least one element, no unknown members where the schema forbids them, the version and accession patterns; uri of
      analysisSoftware is optional, as in the specification and HUPO-PSI/mzQC#316). Whether a value is a table or a
      matrix is defined by its CV term, which is not looked up: an object of arrays or an array of arrays is read as
      table or matrix when its columns or rows have equal length and one type each, and kept as JSON text otherwise.
      Accessions are not looked up in a vocabulary, so PSI-MS (MS:) and legacy (QC:) terms are both read. Rules that need
      the vocabularies (e.g. that a value matches its term's type), the uniqueness rules and the rule that a table has one
      unit per column are not checked; the format of URIs and of the creation date is not checked either (JSON Schema
      draft-07 treats formats as annotations).

      Each JSON value is converted as described for MzQC::ValueType; the bare tokens NaN, Infinity and -Infinity, which
      the specification recommends for non-finite numbers, are read as such. Of a CV parameter, only accession, name,
      description and value are kept (plus unit, version and uri where the schema defines them); further members, which
      the schema allows, are not. Numbers beyond the range of a double (e.g. 1e400) are rejected by the JSON parser.

      @param[in] filename The mzQC file
      @param[out] mzqc The content of the file (replaces the previous content; unchanged if an exception is thrown)

      @throws Exception::FileNotFound if the file does not exist
      @throws Exception::FileNotReadable if the file cannot be read
      @throws Exception::ParseError if the file is not JSON (the message starts with "Invalid JSON" and gives the JSON
              parser's diagnostic) or is not valid mzQC, including a major version other than 1 (the message starts with
              "Invalid mzQC file" and gives the location as a JSON pointer, e.g. /mzQC/runQualities/0/metadata/label)
    */
    void load(const std::string& filename, MzQC& mzqc) const;

    /**
      @brief Stores an MzQC object as mzQC file

      Writes @p mzqc as JSON (indented by two spaces), checked by the same rules as load(), so that every file written
      can be read back. The file is written under a temporary name in the same directory and renamed when complete, so
      an existing file is replaced only by a complete one. Members that are empty and optional (description, contact, units, file properties, ...) are left
      out. An empty creation date is replaced by the current time (UTC). Non-finite numbers are written as NaN, Infinity
      and -Infinity.

      @param[in] filename The mzQC file to write
      @param[in] mzqc The data to write

      @throws Exception::InvalidParameter if @p mzqc violates the mzQC rules (e.g. no run or set quality, a quality
              without metrics, an accession that is not of the form PREFIX:ID, a value that does not match its value type,
              table columns or matrix rows of different length, matrix rows of different list types) or holds a string that is not valid UTF-8; nothing is written in this case
      @throws Exception::UnableToCreateFile if the file cannot be written
    */
    void store(const std::string& filename, const MzQC& mzqc) const;

    /**
      @brief Stores QC data in mzQC file with JSON format
      @param[in] input_file mzML input file name
      @param[out] output_file mzQC output file name
      @param[in] exp MSExperiment to extract QC data from, prior sortSpectra() and updateRanges() required
      @param[in] contact_name name of the person creating the mzQC file
      @param[in] contact_address contact address (mail/e-mail or phone) of the person creating the mzQC file
      @param[in] description description and comments about the mzQC file contents
      @param[in] label unique and informative label for the run
      @param[in] feature_map FeatureMap from feature file (featureXML)
      @param[in] prot_ids protein identifications from ID file (idXML)
      @param[in] pep_ids protein identifications from ID file (idXML)
    */
    void store(const std::string& input_file,
               const std::string& output_file,
               const MSExperiment& exp,
               const std::string& contact_name,
               const std::string& contact_address,
               const std::string& description,
               const std::string& label,
               const FeatureMap& feature_map,
               std::vector<ProteinIdentification>& prot_ids,
               PeptideIdentificationList& pep_ids) const;
  };
}