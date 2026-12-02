// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Oliver Kohlbacher $
// $Authors: Oliver Kohlbacher $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

///////////////////////////
#include <OpenMS/FORMAT/MzMLFile.h>
#include <OpenMS/FORMAT/MzQC.h>
#include <OpenMS/FORMAT/MzQCFile.h>
#include <OpenMS/KERNEL/FeatureMap.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/METADATA/PeptideIdentificationList.h>
#include <OpenMS/METADATA/ProteinIdentification.h>
#include <OpenMS/SYSTEM/File.h>

#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>
///////////////////////////

using namespace OpenMS;
using namespace std;

// Test data: see src/tests/class_tests/openms/data/README.MzQCFile.txt (sources and licences).

// Writes @p text to @p filename and returns the message of the ParseError that load() throws ("" if none)
std::string loadError(const std::string& filename, const std::string& text)
{
  {
    std::ofstream os(filename, std::ios::binary);
    os << text;
  }
  try
  {
    MzQC mzqc;
    MzQCFile().load(filename, mzqc);
  }
  catch (const Exception::ParseError& e)
  {
    return e.what();
  }
  return "";
}

// The message load() gives for a problem at @p where ("<JSON pointer>: <reason>") in @p filename
std::string parseMessage(const std::string& where, const std::string& filename)
{
  return "Invalid mzQC file: " + where + " in: " + filename;
}

// Returns the message of the InvalidParameter that store() throws ("" if none)
std::string storeError(const std::string& filename, const MzQC& mzqc)
{
  try
  {
    MzQCFile().store(filename, mzqc);
  }
  catch (const Exception::InvalidParameter& e)
  {
    return e.what();
  }
  return "";
}

// A minimal valid mzQC document; @p runs replaces the runQualities member (with its name)
std::string minimalMzQC(const std::string& runs =
                          R"("runQualities": [{"metadata": {"label": "r", )"
                          R"("inputFiles": [{"name": "r.mzML", "location": "file:///r.mzML", "fileFormat": {"accession": "MS:1000584", "name": "mzML format"}}], )"
                          R"("analysisSoftware": [{"accession": "MS:1003399", "name": "quality control software", "version": "1", "uri": "https://www.openms.de"}]}, )"
                          R"("qualityMetrics": [{"accession": "MS:4000059", "name": "number of MS1 spectra", "value": 1}]}], )")
{
  return R"({"mzQC": {"version": "1.0.0", "creationDate": "2026-12-02T10:00:00Z", )" + runs
         + R"("controlledVocabularies": [{"name": "PSI-MS", "uri": "https://example.org/psi-ms.obo"}]}})";
}

// Replaces the first occurrence of @p from in @p text by @p to (throws if there is none, which fails the test)
std::string replaced(std::string text, const std::string& from, const std::string& to)
{
  const Size pos = text.find(from);
  if (pos == std::string::npos) throw std::runtime_error("test setup: '" + from + "' not found");
  return text.replace(pos, from.size(), to);
}

START_TEST(MzQCFile, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

MzQCFile* ptr = nullptr;
START_SECTION(MzQCFile())
{
  ptr = new MzQCFile();
  TEST_NOT_EQUAL(ptr, nullptr)
}
END_SECTION

START_SECTION(~MzQCFile())
{
  delete ptr;
}
END_SECTION

START_SECTION(void load(const std::string& filename, MzQC& mzqc) const)
{
  // official example: a single run
  MzQC mzqc;
  MzQCFile().load(OPENMS_GET_TEST_DATA_PATH("MzQCFile_intro_run.mzQC"), mzqc);
  TEST_EQUAL(mzqc.version, "1.0.0")
  TEST_EQUAL(mzqc.creation_date, "2020-12-01T11:56:34Z")
  TEST_EQUAL(mzqc.contact_name, "Mathias Walzer")
  TEST_EQUAL(mzqc.description, "A simple mzQC file containing information for a single mass spectrometry run.")
  TEST_EQUAL(mzqc.run_qualities.size(), 1)
  TEST_EQUAL(mzqc.set_qualities.size(), 0)
  TEST_EQUAL(mzqc.controlled_vocabularies.size(), 2)
  TEST_EQUAL(mzqc.controlled_vocabularies[1].name, "Unit Ontology")
  TEST_EQUAL(mzqc.controlled_vocabularies[1].version, "v2023-05-23")
  {
    const MzQC::Quality& run = mzqc.run_qualities[0];
    TEST_EQUAL(run.metadata.label, "mzqc_intro_run")
    TEST_EQUAL(run.metadata.input_files.size(), 1)
    const MzQC::InputFile& file = run.metadata.input_files[0];
    TEST_EQUAL(file.name, "CPTAC_CompRef_00_iTRAQ_01_2Feb12_Cougar_11-10-09.mzML")
    TEST_EQUAL(file.location.substr(0, 6), "ftp://")
    TEST_EQUAL(file.file_format.accession, "MS:1000584")
    TEST_EQUAL(file.file_format.name, "mzML format")
    TEST_EQUAL(file.file_properties.size(), 3)
    TEST_EQUAL(file.file_properties[2].accession, "MS:1000031")
    TEST_EQUAL(file.file_properties[2].value.toString(), "LTQ Orbitrap Velos")
    TEST_EQUAL(run.metadata.analysis_software.size(), 2)
    TEST_EQUAL(run.metadata.analysis_software[0].accession, "MS:1001058")
    TEST_EQUAL(run.metadata.analysis_software[0].description, "The quality estimation was done manually.")
    TEST_EQUAL(run.metadata.analysis_software[0].version, "0")
    TEST_EQUAL(run.metadata.analysis_software[0].uri, "https://dx.doi.org/10.1021/pr201071t")
    TEST_EQUAL(run.quality_metrics.size(), 5)
    const MzQC::QualityMetric& ms1 = run.getMetric("MS:4000059");
    TEST_EQUAL(ms1.name, "number of MS1 spectra")
    TEST_TRUE(ms1.value_type == MzQC::ValueType::SINGLE_VALUE)
    TEST_EQUAL(ms1.value.valueType(), DataValue::INT_VALUE)
    TEST_EQUAL(static_cast<int>(ms1.value), 5074)
    TEST_EQUAL(ms1.units.size(), 1)
    TEST_EQUAL(ms1.units[0].accession, "UO:0000189")
    TEST_EQUAL(ms1.units[0].name, "count unit")
    const MzQC::QualityMetric& mz_range = run.getMetric("MS:4000069");
    TEST_TRUE(mz_range.value_type == MzQC::ValueType::N_TUPLE)
    TEST_EQUAL(mz_range.value.valueType(), DataValue::DOUBLE_LIST)
    TEST_EQUAL(mz_range.value.toDoubleList().size(), 2)
    TEST_EQUAL(mz_range.value.toDoubleList()[0], 300.1573)
    TEST_EQUAL(mz_range.value.toDoubleList()[1], 1778.8639)
    TEST_EQUAL(mz_range.units[0].accession, "MS:1000040")
  }

  // official example: sets of runs, with a table
  MzQCFile().load(OPENMS_GET_TEST_DATA_PATH("MzQCFile_intro_set.mzQC"), mzqc);
  TEST_EQUAL(mzqc.run_qualities.size(), 0)
  TEST_EQUAL(mzqc.set_qualities.size(), 3)
  TEST_EQUAL(mzqc.set_qualities[0].metadata.label, "healthy")
  TEST_EQUAL(mzqc.set_qualities[1].metadata.label, "diseased")
  TEST_EQUAL(mzqc.set_qualities[2].metadata.label, "all")
  TEST_EQUAL(mzqc.set_qualities[0].metadata.input_files.size(), 3)
  TEST_EQUAL(mzqc.set_qualities[2].metadata.input_files.size(), 7)
  TEST_EQUAL(static_cast<double>(mzqc.set_qualities[1].getMetric("MS:4000177").value), 0.31)
  {
    const MzQC::QualityMetric& pca = mzqc.set_qualities[2].getMetric("MS:4000090");
    TEST_TRUE(pca.value_type == MzQC::ValueType::TABLE)
    TEST_EQUAL(pca.table.size(), 6)
    TEST_EQUAL(pca.table[0].first, "MS:4000086") // columns in file order
    TEST_EQUAL(pca.table[5].first, "MS:4000085")
    TEST_EQUAL(pca.getColumn("MS:4000086").valueType(), DataValue::STRING_LIST)
    TEST_EQUAL(pca.getColumn("MS:4000086").toStringList()[1], "diseased")
    TEST_EQUAL(pca.getColumn("MS:4000081").toDoubleList()[0], 47.2)
    TEST_EQUAL(pca.getColumn("MS:4000081").toDoubleList()[1], -30.2)
    TEST_TRUE(pca.units.empty())
  }

  // a file written by FASTag 1.17.0 (PSI-MS accessions, tables with integer and double columns)
  MzQCFile().load(OPENMS_GET_TEST_DATA_PATH("MzQCFile_FASTag.mzQC"), mzqc);
  TEST_EQUAL(mzqc.creation_date, "2025-12-02T00:00:00Z")
  TEST_EQUAL(mzqc.controlled_vocabularies.size(), 1)
  TEST_EQUAL(mzqc.controlled_vocabularies[0].version, "4.2.18")
  {
    const MzQC::Quality& run = mzqc.run_qualities[0];
    TEST_EQUAL(run.metadata.label, "Ecoli_MS2_small")
    TEST_EQUAL(run.metadata.input_files[0].location, "file:///data/Ecoli_MS2_small.mzML")
    TEST_EQUAL(run.metadata.input_files[0].file_properties.size(), 3)
    TEST_TRUE(run.metadata.input_files[0].file_properties[2].value_type == MzQC::ValueType::NONE) // centroid spectrum
    const MzQC::AnalysisSoftware& fastag = run.metadata.analysis_software[0];
    TEST_EQUAL(fastag.accession, "MS:1003399")
    TEST_EQUAL(fastag.value.toString(), "FASTag")
    TEST_EQUAL(fastag.version, "1.17.0")
    TEST_EQUAL(fastag.uri, "https://github.com/okohlbacher/FASTag")
    TEST_EQUAL(run.quality_metrics.size(), 30)
    TEST_EQUAL(static_cast<int>(run.getMetric("MS:4000060").value), 139)
    const MzQC::QualityMetric& charges = run.getMetric("MS:4000063");
    TEST_TRUE(charges.value_type == MzQC::ValueType::TABLE)
    TEST_EQUAL(charges.getColumn("MS:1000041").valueType(), DataValue::INT_LIST)
    TEST_EQUAL(charges.getColumn("MS:1000041").toIntList()[3], 4)
    TEST_EQUAL(charges.getColumn("UO:0000191").valueType(), DataValue::DOUBLE_LIST) // 0 and doubles
    TEST_EQUAL(charges.getColumn("UO:0000191").toDoubleList()[1], 0.697841726618705)
    TEST_EQUAL(run.getMetric("MS:4000064").getColumn("UO:0000191").valueType(), DataValue::INT_LIST) // only integers
    TEST_EQUAL(run.getMetric("MS:4000212").getColumn("MS:1000285").toDoubleList().size(), 139)
    TEST_EQUAL(run.getMetric("MS:4000062").value.toIntList()[2], 372)
    TEST_EQUAL(run.getMetric("MS:4000114").value.toDoubleList().size(), 0) // empty n-tuple
    TEST_EQUAL(run.getMetric("MS:4000224").units[0].accession, "MS:1000040")
  }

  // all value shapes, non-finite numbers, a legacy QC accession, a run and a set quality
  MzQCFile().load(OPENMS_GET_TEST_DATA_PATH("MzQCFile_values.mzQC"), mzqc);
  TEST_EQUAL(mzqc.contact_address, "https://www.openms.de")
  TEST_EQUAL(mzqc.run_qualities.size(), 1)
  TEST_EQUAL(mzqc.set_qualities.size(), 1)
  TEST_EQUAL(mzqc.set_qualities[0].metadata.input_files.size(), 2)
  TEST_EQUAL(mzqc.controlled_vocabularies[1].version, "")
  {
    const MzQC::Quality& run = mzqc.run_qualities[0];
    TEST_EQUAL(run.metadata.cv_parameters.size(), 1)
    TEST_EQUAL(run.metadata.cv_parameters[0].value.toString(), "SN1234")
    TEST_EQUAL(run.getMetric("MS:4000067").units.size(), 1) // a unit given as array
    TEST_EQUAL(static_cast<double>(run.getMetric("MS:4000067").value), 49.6445)
    TEST_EQUAL(run.getMetric("MS:1000031").value.valueType(), DataValue::STRING_VALUE)
    TEST_EQUAL(run.getMetric("MS:1003169").value.toStringList()[2], "C")

    const MzQC::QualityMetric& table = run.getMetric("MS:4000063");
    TEST_EQUAL(table.table.size(), 3)
    TEST_EQUAL(table.getColumn("MS:1003169").valueType(), DataValue::STRING_LIST)
    TEST_EQUAL(table.units.size(), 3)
    TEST_EQUAL(table.units[1].accession, "UO:0000191")

    const MzQC::QualityMetric& matrix = run.getMetric("MS:4000007");
    TEST_TRUE(matrix.value_type == MzQC::ValueType::MATRIX)
    TEST_EQUAL(matrix.matrix.size(), 2)
    TEST_EQUAL(matrix.matrix[0].valueType(), DataValue::DOUBLE_LIST) // one type for all rows: 6.5 makes them double
    TEST_EQUAL(matrix.matrix[1].toDoubleList()[2], 6.5)

    TEST_TRUE(std::isnan(static_cast<double>(run.getMetric("MS:4000127").value)))
    TEST_EQUAL(static_cast<double>(run.getMetric("MS:4000128").value), -std::numeric_limits<double>::infinity())
    const DoubleList quantiles = run.getMetric("MS:4000126").value.toDoubleList();
    TEST_EQUAL(quantiles.size(), 4)
    TEST_TRUE(std::isnan(quantiles[1]))
    TEST_EQUAL(quantiles[2], std::numeric_limits<double>::infinity())
    TEST_EQUAL(quantiles[3], -std::numeric_limits<double>::infinity())
    TEST_TRUE(std::isnan(run.getMetric("MS:4000006").getColumn("UO:0000191").toDoubleList()[0]))

    // values that are no single value, n-tuple, table or matrix are kept as JSON text
    TEST_TRUE(run.getMetric("MS:4000003").value_type == MzQC::ValueType::OTHER)
    TEST_EQUAL(run.getMetric("MS:4000003").json, "true")
    TEST_EQUAL(run.getMetric("MS:4000004").json, R"([1,"NaN",2.5])") // a quoted "NaN" stays a string
    TEST_EQUAL(run.getMetric("MS:4000005").json, R"({"a":{"b":1}})")
    TEST_EQUAL(run.getMetric("MS:4000008").json, "null")
    TEST_TRUE(run.getMetric("MS:4000003").value.isEmpty())

    // integers beyond 64 bit (single value) and beyond 32 bit (lists) are held as double
    TEST_EQUAL(run.getMetric("MS:4000009").value.valueType(), DataValue::DOUBLE_VALUE)
    TEST_EQUAL(run.getMetric("MS:4000010").value.valueType(), DataValue::DOUBLE_LIST)
    TEST_EQUAL(run.getMetric("MS:4000010").value.toDoubleList()[1], 4294967296.0)

    TEST_EQUAL(static_cast<int>(run.getMetric("QC:4000257").value), 812) // legacy accession
    TEST_TRUE(run.getMetric("MS:4000012").value_type == MzQC::ValueType::NONE)
  }

  // malformed files
  std::string file = OPENMS_GET_TEST_DATA_PATH("MzQCFile_missing_label.mzQC");
  TEST_EXCEPTION_WITH_MESSAGE(Exception::ParseError, MzQCFile().load(file, mzqc),
                              parseMessage("/mzQC/runQualities/0/metadata: missing required member 'label'", file))
  file = OPENMS_GET_TEST_DATA_PATH("MzQCFile_wrong_type.mzQC");
  TEST_EXCEPTION_WITH_MESSAGE(Exception::ParseError, MzQCFile().load(file, mzqc),
                              parseMessage("/mzQC/runQualities/0/qualityMetrics: expected an array, found object", file))
  {
    // columns of different length: valid mzQC unless the term is a table (not looked up), kept as JSON text
    MzQC ragged;
    MzQCFile().load(OPENMS_GET_TEST_DATA_PATH("MzQCFile_ragged_table.mzQC"), ragged);
    TEST_TRUE(ragged.run_qualities[0].quality_metrics[0].value_type == MzQC::ValueType::OTHER)
    TEST_EQUAL(ragged.run_qualities[0].quality_metrics[0].json, R"({"MS:1000041":[1,2,3],"UO:0000191":[0.5,0.5]})")
  }
  file = OPENMS_GET_TEST_DATA_PATH("MzQCFile_invalid_json.mzQC");
  TEST_EXCEPTION(Exception::ParseError, MzQCFile().load(file, mzqc))
  TEST_EXCEPTION(Exception::FileNotFound, MzQCFile().load("this_file_does_not_exist.mzQC", mzqc))
  TEST_EXCEPTION(Exception::FileNotReadable, MzQCFile().load(File::path(file), mzqc)) // a directory
  // the previous content is kept when loading fails
  TEST_EQUAL(mzqc.run_qualities[0].metadata.label, "run_1")
}
END_SECTION

START_SECTION([EXTRA] load: checks against the mzQC 1.0.0 schema)
{
  std::string tmp;
  NEW_TMP_FILE(tmp)
  const std::string valid = minimalMzQC();
  TEST_EQUAL(loadError(tmp, valid), "")
  const std::string metric = "/mzQC/runQualities/0/qualityMetrics/0";

  // required members, member types and arrays with at least one element
  TEST_EQUAL(loadError(tmp, replaced(valid, R"("version": "1.0.0", )", "")), parseMessage("/mzQC: missing required member 'version'", tmp))
  TEST_EQUAL(loadError(tmp, replaced(valid, R"("2026-12-02T10:00:00Z")", "20261202")), parseMessage("/mzQC/creationDate: expected a string, found number", tmp))
  TEST_EQUAL(loadError(tmp, minimalMzQC("")), parseMessage("/mzQC: missing required member 'runQualities' or 'setQualities' (one of them is required)", tmp))
  TEST_EQUAL(loadError(tmp, minimalMzQC(R"("setQualities": [], )")), parseMessage("/mzQC/setQualities: empty array (at least one element is required)", tmp))
  TEST_EQUAL(loadError(tmp, replaced(valid, R"({"accession": "MS:4000059", "name": "number of MS1 spectra", "value": 1})", "")),
             parseMessage("/mzQC/runQualities/0/qualityMetrics: empty array (at least one element is required)", tmp))
  TEST_EQUAL(loadError(tmp, replaced(valid, R"("name": "number of MS1 spectra", )", "")), parseMessage(metric + ": missing required member 'name'", tmp))
  TEST_EQUAL(loadError(tmp, replaced(valid, R"("version": "1", )", "")),
             parseMessage("/mzQC/runQualities/0/metadata/analysisSoftware/0: missing required member 'version'", tmp))
  // uri of analysisSoftware is optional (mzQC 1.0.0 specification, section 6.13; HUPO-PSI/mzQC#316)
  TEST_EQUAL(loadError(tmp, replaced(valid, R"(, "uri": "https://www.openms.de")", "")), "")
  TEST_EQUAL(loadError(tmp, replaced(valid, R"(, "fileFormat": {"accession": "MS:1000584", "name": "mzML format"})", "")),
             parseMessage("/mzQC/runQualities/0/metadata/inputFiles/0: missing required member 'fileFormat'", tmp))
  TEST_EQUAL(loadError(tmp, replaced(valid, R"("location": "file:///r.mzML")", R"("location": ["file:///r.mzML"])")),
             parseMessage("/mzQC/runQualities/0/metadata/inputFiles/0/location: expected a string, found array", tmp))
  TEST_EQUAL(loadError(tmp, replaced(valid, R"("name": "PSI-MS", )", "")), parseMessage("/mzQC/controlledVocabularies/0: missing required member 'name'", tmp))
  TEST_EQUAL(loadError(tmp, replaced(valid, R"("value": 1})", R"("value": 1, "unit": 5})")), parseMessage(metric + "/unit: expected an object or an array, found number", tmp))
  TEST_EQUAL(loadError(tmp, replaced(valid, R"("value": 1})", R"("value": 1, "unit": []})")), parseMessage(metric + "/unit: empty array (at least one element is required)", tmp))
  TEST_EQUAL(loadError(tmp, replaced(valid, R"("value": 1})", R"("value": 1, "unit": {"name": "count unit"}})")),
             parseMessage(metric + "/unit: missing required member 'accession'", tmp))
  TEST_EQUAL(loadError(tmp, "[]"), parseMessage("/: expected an object, found array", tmp))

  // no unknown members where the schema forbids them; cvParameters may have more members
  TEST_EQUAL(loadError(tmp, replaced(valid, R"({"mzQC": )", R"({"mzqc": {}, "mzQC": )")),
             parseMessage("/mzqc: unknown member (the mzQC 1.0.0 schema does not allow it here)", tmp))
  TEST_EQUAL(loadError(tmp, replaced(valid, R"("runQualities")", R"("runQuality")")),
             parseMessage("/mzQC/runQuality: unknown member (the mzQC 1.0.0 schema does not allow it here)", tmp))
  TEST_EQUAL(loadError(tmp, replaced(valid, R"("name": "r.mzML", )", R"("name": "r.mzML", "size": 1, )")),
             parseMessage("/mzQC/runQualities/0/metadata/inputFiles/0/size: unknown member (the mzQC 1.0.0 schema does not allow it here)", tmp))
  TEST_EQUAL(loadError(tmp, replaced(valid, R"("value": 1})", R"("value": 1, "comment": "x"})")), "")

  // version and accession patterns
  TEST_EQUAL(loadError(tmp, replaced(valid, R"("1.0.0")", R"("1.0")")), parseMessage("/mzQC/version: '1.0' is not a version of the form MAJOR.MINOR.PATCH", tmp))
  TEST_EQUAL(loadError(tmp, replaced(valid, R"("1.0.0")", R"("2.0.0")")), parseMessage("/mzQC/version: mzQC version 2.0.0 is not supported (only 1.x.x)", tmp))
  TEST_EQUAL(loadError(tmp, replaced(valid, R"("1.0.0")", R"("1.1.0")")), "")
  TEST_EQUAL(loadError(tmp, replaced(valid, R"("1.0.0")", R"("01.0.0")")), "") // the pattern allows leading zeros
  TEST_EQUAL(loadError(tmp, replaced(valid, "MS:4000059", "MS4000059")),
             parseMessage(metric + "/accession: 'MS4000059' is not an accession of the form PREFIX:ID (e.g. MS:4000059)", tmp))
  TEST_EQUAL(loadError(tmp, replaced(valid, "MS:4000059", "ms:4000059")),
             parseMessage(metric + "/accession: 'ms:4000059' is not an accession of the form PREFIX:ID (e.g. MS:4000059)", tmp))
  TEST_EQUAL(loadError(tmp, replaced(valid, "MS:4000059", "QC:4000059")), "") // legacy accession

  // shapes of values: a value is a table or matrix only if its term is one; an object of arrays or an array of
  // arrays of different lengths is valid mzQC and is kept as JSON text (pmultiqc writes such values, e.g. per-run
  // mass error boxes)
  for (const std::string ragged : {R"({"run_A": [2.5, 1.6, 2.1], "run_B": [2.8, 2.0]})", R"([[1, 2], [3]])", R"([[1], ["a", "b"]])", R"({"a/b": [1], "c": [2, "x"]})"})
  {
    TEST_EQUAL(loadError(tmp, replaced(valid, R"("value": 1})", R"("value": )" + ragged + "}")), "")
    MzQC mzqc;
    MzQCFile().load(tmp, mzqc);
    TEST_TRUE(mzqc.run_qualities[0].quality_metrics[0].value_type == MzQC::ValueType::OTHER)
  }

  // JSON pointer escapes in member names
  TEST_EQUAL(loadError(tmp, replaced(valid, R"("name": "r.mzML", )", R"("name": "r.mzML", "a/b~": 1, )")),
             parseMessage("/mzQC/runQualities/0/metadata/inputFiles/0/a~1b~0: unknown member (the mzQC 1.0.0 schema does not allow it here)", tmp))

  // bare non-finite tokens are numbers, not strings; a string like the internal marker stays a string
  TEST_EQUAL(loadError(tmp, replaced(valid, R"("label": "r")", R"("label": NaN)")),
             parseMessage("/mzQC/runQualities/0/metadata/label: expected a string, found number (NaN or Infinity)", tmp))
  {
    std::ofstream os(tmp, std::ios::binary);
    os << replaced(valid, R"("value": 1)", R"("value": ["\u0001NaN", "Infinity"])");
  }
  MzQC strings;
  MzQCFile().load(tmp, strings);
  TEST_EQUAL(strings.run_qualities[0].quality_metrics[0].value.valueType(), DataValue::STRING_LIST)

  // other values
  {
    // duplicate member names: the JSON parser keeps the last value, so there is one column
    std::ofstream os(tmp, std::ios::binary);
    os << replaced(valid, R"("value": 1)", R"("value": {"a": [1], "a": [2]})");
  }
  MzQC duplicate;
  MzQCFile().load(tmp, duplicate);
  TEST_EQUAL(duplicate.run_qualities[0].quality_metrics[0].table.size(), 1)
  TEST_EQUAL(duplicate.run_qualities[0].quality_metrics[0].getColumn("a").toIntList()[0], 2)
  {
    std::ofstream os(tmp, std::ios::binary);
    os << replaced(valid, R"("value": 1)", R"("value": 3000000000)");
  }
  MzQC big;
  MzQCFile().load(tmp, big);
  TEST_EQUAL(big.run_qualities[0].quality_metrics[0].value.valueType(), DataValue::INT_VALUE) // a single integer is 64 bit
  TEST_EQUAL(static_cast<long long>(big.run_qualities[0].quality_metrics[0].value), 3000000000LL)

  // invalid JSON, including a bare token as member name
  TEST_EQUAL(loadError(tmp, replaced(valid, R"("value": 1)", R"("value": 1,)")).substr(0, 14), "Invalid JSON: ")
  TEST_EQUAL(loadError(tmp, replaced(valid, R"("value": 1)", R"("value": 1, NaN : 2)")).substr(0, 14), "Invalid JSON: ")
  TEST_EQUAL(loadError(tmp, "").substr(0, 14), "Invalid JSON: ")
}
END_SECTION

START_SECTION(void store(const std::string& filename, const MzQC& mzqc) const)
{
  // round trips: load, store, load gives the same data
  for (const std::string name : {"MzQCFile_intro_run.mzQC", "MzQCFile_intro_set.mzQC", "MzQCFile_FASTag.mzQC", "MzQCFile_values.mzQC"})
  {
    MzQC original;
    MzQC reloaded;
    MzQCFile().load(OPENMS_GET_TEST_DATA_PATH(name), original);
    std::string tmp;
    NEW_TMP_FILE(tmp)
    MzQCFile().store(tmp, original);
    MzQCFile().load(tmp, reloaded);
    TEST_TRUE(original == original) // also with NaN values
    TEST_TRUE(original == reloaded)
    if (name == "MzQCFile_values.mzQC")
    {
      const MzQC::Quality& run = reloaded.run_qualities[0];
      TEST_TRUE(std::isnan(static_cast<double>(run.getMetric("MS:4000127").value)))
      TEST_EQUAL(static_cast<double>(run.getMetric("MS:4000128").value), -std::numeric_limits<double>::infinity())
      TEST_EQUAL(run.getMetric("MS:4000126").value.toDoubleList()[3], -std::numeric_limits<double>::infinity())
      TEST_EQUAL(run.getMetric("MS:4000006").getColumn("UO:0000191").toDoubleList()[1], std::numeric_limits<double>::infinity())
    }
    // the numbers are written exactly
    if (name == "MzQCFile_FASTag.mzQC")
    {
      TEST_EQUAL(reloaded.run_qualities[0].getMetric("MS:4000063").getColumn("UO:0000191").toDoubleList()[1], 0.697841726618705)
      TEST_EQUAL(static_cast<double>(reloaded.run_qualities[0].getMetric("MS:4000173").value), 2.366906474820144)
    }
  }

  // the bare tokens for non-finite numbers are written as such
  {
    MzQC mzqc;
    MzQCFile().load(OPENMS_GET_TEST_DATA_PATH("MzQCFile_values.mzQC"), mzqc);
    std::string tmp;
    NEW_TMP_FILE(tmp)
    MzQCFile().store(tmp, mzqc);
    std::ifstream is(tmp);
    std::stringstream text;
    text << is.rdbuf();
    TEST_NOT_EQUAL(text.str().find(R"("value": NaN)"), std::string::npos)
    TEST_NOT_EQUAL(text.str().find(R"("value": -Infinity)"), std::string::npos)
    TEST_NOT_EQUAL(text.str().find(R"("NaN")"), std::string::npos) // the quoted string stays quoted
    TEST_EQUAL(text.str().find("u0001"), std::string::npos)
  }

  // a document built from scratch
  MzQC mzqc;
  MzQC::Quality run;
  run.metadata.label = "run_1";
  MzQC::InputFile file;
  file.name = "run_1.mzML";
  file.location = "file:///data/run_1.mzML";
  file.file_format.accession = "MS:1000584";
  file.file_format.name = "mzML format";
  run.metadata.input_files.push_back(file);
  MzQC::AnalysisSoftware software;
  software.accession = "MS:1003399";
  software.name = "quality control software";
  software.setValue(DataValue("OpenMS"));
  software.version = "3.6.0";
  software.uri = "https://www.openms.de";
  run.metadata.analysis_software.push_back(software);
  MzQC::QualityMetric metric;
  metric.accession = "MS:4000059";
  metric.name = "number of MS1 spectra";
  metric.setValue(DataValue(5074));
  MzQC::CVParameter count_unit;
  count_unit.accession = "UO:0000189";
  count_unit.name = "count unit";
  metric.units.push_back(count_unit);
  run.quality_metrics.push_back(metric);
  MzQC::QualityMetric charges;
  charges.accession = "MS:4000063";
  charges.name = "MS2 known precursor charges fractions";
  charges.value_type = MzQC::ValueType::TABLE;
  charges.table.emplace_back("MS:1000041", DataValue(IntList{1, 2, 3}));
  charges.table.emplace_back("UO:0000191", DataValue(DoubleList{0.0, 0.75, 0.25}));
  run.quality_metrics.push_back(charges);
  MzQC::QualityMetric matrix;
  matrix.accession = "MS:4000007";
  matrix.name = "matrix";
  matrix.value_type = MzQC::ValueType::MATRIX;
  matrix.matrix = {DataValue(IntList{1, 2}), DataValue(IntList{3, 4})};
  run.quality_metrics.push_back(matrix);
  MzQC::QualityMetric flag;
  flag.accession = "MS:4000003";
  flag.name = "single value";
  flag.value_type = MzQC::ValueType::OTHER;
  flag.json = "false";
  run.quality_metrics.push_back(flag);
  mzqc.run_qualities.push_back(run);
  MzQC::ControlledVocabulary cv;
  cv.name = "Proteomics Standards Initiative Mass Spectrometry Ontology";
  cv.uri = "https://github.com/HUPO-PSI/psi-ms-CV/releases/download/v4.2.18/psi-ms.obo";
  mzqc.controlled_vocabularies.push_back(cv);

  std::string tmp;
  NEW_TMP_FILE(tmp)
  MzQCFile().store(tmp, mzqc);
  MzQC reloaded;
  MzQCFile().load(tmp, reloaded);
  TEST_EQUAL(reloaded.creation_date.size(), 20) // the current time, e.g. 2026-12-02T10:00:00Z
  TEST_EQUAL(reloaded.creation_date.back(), 'Z')
  reloaded.creation_date.clear();
  TEST_TRUE(reloaded == mzqc)

  // invalid data is not written
  std::string invalid_file;
  NEW_TMP_FILE(invalid_file)
  File::remove(invalid_file); // left over from an earlier run
  TEST_EQUAL(storeError(invalid_file, MzQC()),
             "Invalid mzQC data for '" + invalid_file + "': /mzQC/controlledVocabularies: empty array (at least one element is required)")
  TEST_FALSE(File::exists(invalid_file))
  MzQC no_runs = mzqc;
  no_runs.run_qualities.clear();
  TEST_EQUAL(storeError(invalid_file, no_runs),
             "Invalid mzQC data for '" + invalid_file + "': /mzQC: missing required member 'runQualities' or 'setQualities' (one of them is required)")
  MzQC invalid = mzqc;
  invalid.run_qualities[0].quality_metrics.clear();
  TEST_EQUAL(storeError(invalid_file, invalid),
             "Invalid mzQC data for '" + invalid_file + "': /mzQC/runQualities/0/qualityMetrics: empty array (at least one element is required)")
  invalid = mzqc;
  invalid.run_qualities[0].metadata.analysis_software[0].uri.clear(); // optional: not written
  TEST_EQUAL(storeError(tmp, invalid), "")
  {
    std::ifstream is(tmp);
    std::stringstream text;
    text << is.rdbuf();
    TEST_EQUAL(text.str().find(R"("uri": "")"), std::string::npos)
    TEST_EQUAL(text.str().find("https://www.openms.de"), std::string::npos)
  }
  invalid = mzqc;
  invalid.run_qualities[0].quality_metrics[0].accession = "4000059";
  TEST_EQUAL(storeError(invalid_file, invalid), "Invalid mzQC data for '" + invalid_file
                                                  + "': /mzQC/runQualities/0/qualityMetrics/0/accession: '4000059' is not an accession of the form PREFIX:ID (e.g. MS:4000059)")
  invalid = mzqc;
  invalid.version = "1.0";
  TEST_NOT_EQUAL(storeError(invalid_file, invalid), "")
  invalid = mzqc;
  invalid.run_qualities[0].quality_metrics[0].value_type = MzQC::ValueType::NONE; // value without its type
  TEST_EQUAL(storeError(invalid_file, invalid), "Invalid mzQC data for '" + invalid_file
                                                  + "': /mzQC/runQualities/0/qualityMetrics/0: MS:4000059: 'value' is set, but value_type is not SINGLE_VALUE or N_TUPLE (see setValue())")
  invalid = mzqc;
  invalid.run_qualities[0].quality_metrics[0].value_type = MzQC::ValueType::N_TUPLE; // a single value as n-tuple
  TEST_NOT_EQUAL(storeError(invalid_file, invalid), "")
  invalid = mzqc;
  invalid.run_qualities[0].quality_metrics[0].value = DataValue(IntList{1, 2}); // an n-tuple as single value
  TEST_NOT_EQUAL(storeError(invalid_file, invalid), "")
  invalid = mzqc;
  invalid.run_qualities[0].quality_metrics[1].table.clear();
  TEST_NOT_EQUAL(storeError(invalid_file, invalid), "")
  invalid = mzqc;
  invalid.run_qualities[0].quality_metrics[1].table[1].second = DataValue(DoubleList{0.5}); // columns of different length
  TEST_NOT_EQUAL(storeError(invalid_file, invalid), "")
  invalid = mzqc;
  invalid.run_qualities[0].quality_metrics[3].json = "{";
  TEST_NOT_EQUAL(storeError(invalid_file, invalid), "")
  TEST_FALSE(File::exists(invalid_file))
}
END_SECTION

START_SECTION([EXTRA] strings like the internal marker for NaN stay strings)
{
  // a minimal document whose values are given as JSON text
  auto document = [](const std::string& label, const std::string& value) {
    return replaced(replaced(minimalMzQC(), R"("label": "r")", R"("label": )" + label), R"("value": 1)", R"("value": )" + value);
  };
  std::string tmp;
  NEW_TMP_FILE(tmp)
  {
    std::ofstream os(tmp, std::ios::binary);
    os << document(R"("\u0001\u0002mzQC:NaN")", R"({"\u0001\u0002mzQC:NaN": ["\u0001\u0002mzQC:Infinity", "x"], "b": [NaN, 1.5]})");
  }
  MzQC mzqc;
  MzQCFile().load(tmp, mzqc);
  const std::string mark_nan = std::string("\x01\x02") + "mzQC:NaN";
  const std::string mark_inf = std::string("\x01\x02") + "mzQC:Infinity";
  TEST_EQUAL(mzqc.run_qualities[0].metadata.label, mark_nan)
  const MzQC::QualityMetric& table = mzqc.run_qualities[0].quality_metrics[0];
  TEST_TRUE(table.value_type == MzQC::ValueType::TABLE)
  TEST_EQUAL(table.getColumn(mark_nan).valueType(), DataValue::STRING_LIST)
  TEST_EQUAL(table.getColumn(mark_nan).toStringList()[0], mark_inf)
  TEST_TRUE(std::isnan(table.getColumn("b").toDoubleList()[0])) // a bare NaN is still a number

  // ... and are written as strings
  std::string out;
  NEW_TMP_FILE(out)
  MzQCFile().store(out, mzqc);
  MzQC reloaded;
  MzQCFile().load(out, reloaded);
  TEST_TRUE(reloaded == mzqc)
}
END_SECTION

START_SECTION([EXTRA] store: a matrix needs rows of one list type)
{
  MzQC mzqc;
  MzQCFile().load(OPENMS_GET_TEST_DATA_PATH("MzQCFile_values.mzQC"), mzqc);
  MzQC::QualityMetric& matrix = mzqc.run_qualities[0].quality_metrics[9];
  TEST_EQUAL(matrix.accession, "MS:4000007")
  std::string tmp;
  NEW_TMP_FILE(tmp)
  matrix.matrix = {DataValue(IntList{1}), DataValue(StringList{"x"})};
  TEST_EQUAL(storeError(tmp, mzqc),
             "Invalid mzQC data for '" + tmp + "': /mzQC/runQualities/0/qualityMetrics/9/value/1: MS:4000007: all matrix rows need the same list type (row 0 is IntList, this row StringList)")
  matrix.matrix = {DataValue(IntList{1}), DataValue(DoubleList{1.5})}; // would be read back as two DoubleList rows
  TEST_NOT_EQUAL(storeError(tmp, mzqc), "")
  matrix.matrix = {DataValue(IntList{1}), DataValue(IntList{2})};
  TEST_EQUAL(storeError(tmp, mzqc), "")

  // store() rejects a TABLE or MATRIX of different lengths: it would read back as OTHER
  matrix.matrix = {DataValue(IntList{1, 2}), DataValue(IntList{3})};
  TEST_EQUAL(storeError(tmp, mzqc),
             "Invalid mzQC data for '" + tmp + "': /mzQC/runQualities/0/qualityMetrics/9/value/1: MS:4000007: matrix rows differ in length (1 values, row 0 has 2)")
  matrix.matrix = {DataValue(IntList{1}), DataValue(IntList{2})};
  MzQC::QualityMetric& table = mzqc.run_qualities[0].quality_metrics[7];
  TEST_EQUAL(table.accession, "MS:4000063")
  table.table = {{"MS:1000894", DataValue(DoubleList{1.0, 2.0})}, {"MS:1000285", DataValue(DoubleList{3.0})}};
  TEST_EQUAL(storeError(tmp, mzqc), "Invalid mzQC data for '" + tmp
                                      + "': /mzQC/runQualities/0/qualityMetrics/7/value/MS:1000285: MS:4000063: table columns differ in length (1 values, 'MS:1000894' has 2)")
}
END_SECTION

START_SECTION([EXTRA] store: invalid UTF-8 is rejected and not replaced)
{
  MzQC mzqc;
  MzQCFile().load(OPENMS_GET_TEST_DATA_PATH("MzQCFile_FASTag.mzQC"), mzqc);
  // two columns that "replace" would both write as U+FFFD
  MzQC::QualityMetric& table = mzqc.run_qualities[0].quality_metrics[2];
  TEST_EQUAL(table.accession, "MS:4000063")
  table.table[0].first = "\xFF";
  table.table[1].first = "\xEF\xBF\xBD";
  std::string tmp;
  NEW_TMP_FILE(tmp)
  File::remove(tmp);
  const std::string error = storeError(tmp, mzqc);
  TEST_EQUAL(error.substr(0, error.find(':')), "Invalid mzQC data for '" + tmp + "'")
  TEST_NOT_EQUAL(error.find("UTF-8"), std::string::npos)
  TEST_FALSE(File::exists(tmp))
}
END_SECTION

START_SECTION([EXTRA] store: an existing file is replaced only by a complete file)
{
  MzQC mzqc;
  MzQCFile().load(OPENMS_GET_TEST_DATA_PATH("MzQCFile_intro_run.mzQC"), mzqc);
  std::string tmp;
  NEW_TMP_FILE(tmp)
  MzQCFile().store(tmp, mzqc);
  MzQC invalid = mzqc;
  invalid.controlled_vocabularies.clear();
  TEST_NOT_EQUAL(storeError(tmp, invalid), "")
  MzQC reloaded;
  MzQCFile().load(tmp, reloaded); // the previous file is intact
  TEST_TRUE(reloaded == mzqc)
  // no temporary files are left next to the destination
  Size leftovers = 0;
  for (const auto& entry : std::filesystem::directory_iterator(std::filesystem::absolute(tmp).parent_path()))
  {
    if (entry.path().filename().string().rfind(std::filesystem::path(tmp).filename().string() + ".", 0) == 0) ++leftovers;
  }
  TEST_EQUAL(leftovers, 0)
  TEST_EXCEPTION(Exception::UnableToCreateFile, MzQCFile().store("/this/directory/does/not/exist/x.mzQC", mzqc))
}
END_SECTION

START_SECTION([EXTRA] load and store take linear time)
{
  // long runs of white space (read) and many NaN values (write) once took quadratic time
  std::string tmp;
  NEW_TMP_FILE(tmp)
  {
    std::ofstream os(tmp, std::ios::binary);
    os << replaced(minimalMzQC(), R"("value": 1)", R"("value": )" + std::string(500000, ' ') + "1");
  }
  MzQC mzqc;
  auto start = std::chrono::steady_clock::now();
  MzQCFile().load(tmp, mzqc);
  TEST_EQUAL(std::chrono::steady_clock::now() - start < std::chrono::seconds(10), true)

  mzqc.run_qualities[0].quality_metrics[0].setValue(DataValue(DoubleList(200000, std::numeric_limits<double>::quiet_NaN())));
  start = std::chrono::steady_clock::now();
  MzQCFile().store(tmp, mzqc);
  TEST_EQUAL(std::chrono::steady_clock::now() - start < std::chrono::seconds(10), true)
  MzQC reloaded;
  MzQCFile().load(tmp, reloaded);
  TEST_EQUAL(reloaded.run_qualities[0].quality_metrics[0].value.toDoubleList().size(), 200000)
  TEST_TRUE(reloaded == mzqc)

  // objects with many members (QC reports have per-peptide or per-spectrum objects with 10^5 members): a value
  // object of 200,000 members (kept as JSON text) and a table of 200,000 columns
  for (const bool table : {false, true})
  {
    std::string value = "{";
    for (Size i = 0; i < 200000; ++i) value += (i ? ", \"k" : "\"k") + std::to_string(i) + (table ? "\": [1]" : "\": 1");
    value += "}";
    {
      std::ofstream os(tmp, std::ios::binary);
      os << replaced(minimalMzQC(), R"("value": 1)", R"("value": )" + value);
    }
    start = std::chrono::steady_clock::now();
    MzQCFile().load(tmp, mzqc);
    TEST_EQUAL(std::chrono::steady_clock::now() - start < std::chrono::seconds(10), true)
    const MzQC::QualityMetric& big = mzqc.run_qualities[0].quality_metrics[0];
    TEST_TRUE(big.value_type == (table ? MzQC::ValueType::TABLE : MzQC::ValueType::OTHER))
    if (table)
    {
      TEST_EQUAL(big.table.size(), 200000)
      TEST_EQUAL(big.table[199999].first, "k199999") // member order kept
    }
    start = std::chrono::steady_clock::now();
    MzQCFile().store(tmp, mzqc);
    TEST_EQUAL(std::chrono::steady_clock::now() - start < std::chrono::seconds(10), true)
    MzQCFile().load(tmp, reloaded);
    TEST_TRUE(reloaded == mzqc)
  }
}
END_SECTION

START_SECTION([EXTRA] load a file written by the legacy store())
{
  // QCCalculator's metrics: legacy QC accessions, a TIC table keyed by column names, a location that is a path
  PeakMap exp;
  MzMLFile().load(OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML"), exp);
  exp.sortSpectra();
  exp.updateRanges();
  FeatureMap features;
  std::vector<ProteinIdentification> proteins;
  PeptideIdentificationList peptides;
  std::string tmp;
  NEW_TMP_FILE(tmp)
  MzQCFile().store(OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML"), tmp, exp, "name", "address", "description", "label", features, proteins, peptides);
  MzQC mzqc;
  MzQCFile().load(tmp, mzqc);
  TEST_EQUAL(mzqc.contact_name, "name")
  TEST_EQUAL(mzqc.run_qualities.size(), 1)
  const MzQC::Quality& run = mzqc.run_qualities[0];
  TEST_EQUAL(run.metadata.label, "label")
  TEST_EQUAL(run.metadata.input_files[0].name, "MzMLFile_1.mzML")
  TEST_EQUAL(run.metadata.analysis_software[0].name, "QCCalculator")
  TEST_TRUE(run.hasMetric("QC:4000059"))
  TEST_TRUE(run.hasMetric("QC:4000135"))
  TEST_EQUAL(run.getMetric("QC:4000138").value.valueType(), DataValue::INT_LIST)
  if (run.hasMetric("QC:4000067"))
  {
    const MzQC::QualityMetric& tic = run.getMetric("QC:4000067");
    TEST_TRUE(tic.value_type == MzQC::ValueType::TABLE)
    TEST_EQUAL(tic.getColumn("Retention time").toDoubleList().size(), tic.getColumn("Relative intensity").toDoubleList().size())
  }
  TEST_EQUAL(mzqc.controlled_vocabularies.size(), 2)
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
END_TEST
