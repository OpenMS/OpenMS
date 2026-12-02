// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Oliver Kohlbacher $
// $Authors: Oliver Kohlbacher $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/DATASTRUCTURES/DataValue.h>

#include <string>
#include <utility>
#include <vector>

namespace OpenMS
{
  /**
    @brief Data model of an mzQC file (HUPO-PSI mzQC 1.0.0)

    mzQC is the PSI format for quality control metrics of mass spectrometry runs (https://hupo-psi.github.io/mzQC/).
    This class mirrors the JSON document: an mzQC file holds the metrics of single runs (@ref run_qualities), of sets of
    runs (@ref set_qualities) or both, and lists the controlled vocabularies its terms come from. Every quality holds
    metadata (a label, the input files, the analysis software) and a list of quality metrics. A metric is a CV term
    with an optional value and unit.

    The members are named after the JSON members (in snake_case) and are public, so a file read by MzQCFile::load()
    can be inspected and a document can be built and written with MzQCFile::store().

    Metric values come in the shapes the mzQC specification defines (see ValueType): a single value, an n-tuple, a
    table or a matrix. Strings and numbers are held as DataValue (integers as INT_VALUE or INT_LIST, other numbers as
    DOUBLE_VALUE or DOUBLE_LIST, so a column of charges stays integral). Lists with an integer beyond the 32 bit range of
    IntList, and single integers beyond 64 bit, are held as doubles (exact up to 2^53). NaN and (-)Infinity, which the
    specification recommends to write as the bare JavaScript tokens, are held as non-finite doubles. Booleans, which
    DataValue cannot hold, are kept as JSON text (ValueType::OTHER).

    Accessions are kept as written: PSI-MS terms (@em MS:) and the legacy terms of the former QC vocabulary (@em QC:),
    which older files and OpenMS' QCCalculator use, are both accepted. The two are not interchangeable: the PSI-MS
    terms that replaced the QC terms do not always carry the same number.

    @see MzQCFile

    @ingroup FileIO
  */
  class OPENMS_DLLAPI MzQC
  {
  public:
    /// Shape of the value of a CV parameter or quality metric (the mzQC value types)
    enum class ValueType
    {
      NONE,         ///< no value
      SINGLE_VALUE, ///< a string or a number, in @p value (STRING_VALUE, INT_VALUE or DOUBLE_VALUE)
      N_TUPLE,      ///< an array of strings or of numbers, in @p value (STRING_LIST, INT_LIST or DOUBLE_LIST)
      TABLE,        ///< an object of columns of equal length, in @p table (one list per column, in file order); other objects are OTHER
      MATRIX,       ///< an array of rows of equal length and one value type, in @p matrix (one list per row); other arrays of arrays are OTHER
      OTHER         ///< any other JSON value, as JSON text in @p json: a boolean (DataValue has no boolean type), null, nested objects, arrays of mixed types
    };

    /**
      @brief A term from a controlled vocabulary with an optional value (mzQC "cvParameter")

      Which member holds the value depends on @p value_type; the other value members stay empty.
    */
    struct OPENMS_DLLAPI CVParameter
    {
      std::string accession;   ///< accession, e.g. "MS:4000059"
      std::string name;        ///< name of the term
      std::string description; ///< definition of the term (optional, may be empty)

      ValueType value_type = ValueType::NONE;                ///< shape of the value
      DataValue value;                                       ///< SINGLE_VALUE or N_TUPLE
      std::vector<std::pair<std::string, DataValue>> table;  ///< TABLE: (column key, column values) in file order
      std::vector<DataValue> matrix;                         ///< MATRIX: one list per row
      std::string json;                                      ///< OTHER: the value as JSON text

      /**
        @brief Sets a single value or an n-tuple and clears the other value members

        @param[in] v The value: a string or number gives a SINGLE_VALUE, a list an N_TUPLE and an empty DataValue NONE
      */
      void setValue(const DataValue& v);

      /**
        @brief Returns the column @p key of a table value

        @param[in] key The column key, usually the accession of the column's term (e.g. "MS:1000041")

        @throws Exception::ElementNotFound if the value is not a table or has no such column
      */
      const DataValue& getColumn(const std::string& key) const;

      /**
        @brief Equality of all members

        Unlike DataValue::operator==, doubles are compared exactly and NaN equals NaN, so that a document with
        non-finite values equals itself. A stored and reloaded copy is equal where the file keeps the value type; it
        does not keep it for an empty list (always read as DOUBLE_LIST) and for numbers that load() holds as double (see
        above).
      */
      bool operator==(const CVParameter& rhs) const;
    };

    /// A quality metric: a CV parameter with optional units (one per column for a table)
    struct OPENMS_DLLAPI QualityMetric : CVParameter
    {
      std::vector<CVParameter> units; ///< unit(s) of the value; empty if none is given

      bool operator==(const QualityMetric& rhs) const = default;
    };

    /// Software that generated the metrics: a CV parameter with version (required by mzQC) and URI (optional)
    struct OPENMS_DLLAPI AnalysisSoftware : CVParameter
    {
      std::string version; ///< version of the software
      std::string uri;     ///< URI of the software or its documentation (optional, may be empty)

      bool operator==(const AnalysisSoftware& rhs) const = default;
    };

    /// A file the metrics were computed from
    struct OPENMS_DLLAPI InputFile
    {
      std::string name;                         ///< base file name, unique within the file
      std::string location;                     ///< location (a URI)
      CVParameter file_format;                  ///< format of the file, e.g. MS:1000584 "mzML format"
      std::vector<CVParameter> file_properties; ///< further properties, e.g. the instrument model or a checksum

      bool operator==(const InputFile& rhs) const = default;
    };

    /// Metadata of a run or set quality
    struct OPENMS_DLLAPI Metadata
    {
      std::string label;                               ///< unique name of the run or set
      std::vector<InputFile> input_files;              ///< files the metrics were computed from (at least one)
      std::vector<AnalysisSoftware> analysis_software; ///< software that computed them (at least one)
      std::vector<CVParameter> cv_parameters;          ///< further metadata (optional)

      bool operator==(const Metadata& rhs) const = default;
    };

    /// The metrics of one run (runQuality) or of a set of runs (setQuality)
    struct OPENMS_DLLAPI Quality
    {
      Metadata metadata;                          ///< what the metrics describe and how they were computed
      std::vector<QualityMetric> quality_metrics; ///< the metrics (at least one)

      /// Is there a metric with accession @p accession?
      bool hasMetric(const std::string& accession) const;

      /**
        @brief Returns the (first) metric with accession @p accession

        @throws Exception::ElementNotFound if there is none
      */
      const QualityMetric& getMetric(const std::string& accession) const;

      bool operator==(const Quality& rhs) const = default;
    };

    /// A controlled vocabulary the terms of the file come from
    struct OPENMS_DLLAPI ControlledVocabulary
    {
      std::string name;    ///< full name, e.g. "Proteomics Standards Initiative Mass Spectrometry Ontology"
      std::string uri;     ///< URI of the vocabulary
      std::string version; ///< version (optional, may be empty)

      bool operator==(const ControlledVocabulary& rhs) const = default;
    };

    std::string version = "1.0.0";   ///< version of the mzQC format
    std::string creation_date;       ///< creation date as written (ISO 8601); MzQCFile::store() uses the current time if empty
    std::string contact_name;        ///< contact person (optional)
    std::string contact_address;     ///< contact address (optional)
    std::string description;         ///< description of the contents (optional)
    std::vector<Quality> run_qualities;  ///< metrics of single runs
    std::vector<Quality> set_qualities;  ///< metrics of sets of runs
    std::vector<ControlledVocabulary> controlled_vocabularies; ///< vocabularies of the terms used (at least one)

    bool operator==(const MzQC& rhs) const = default;
  };
} // namespace OpenMS
