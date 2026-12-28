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
#include <OpenMS/FORMAT/ArrowIOHelpers.h>
#include <OpenMS/FORMAT/ArrowSchemaRegistry.h>
///////////////////////////

#include <OpenMS/DATASTRUCTURES/DataValue.h>
#include <OpenMS/KERNEL/ConsensusMap.h>
#include <OpenMS/SYSTEM/File.h>

#include <arrow/api.h>
#include <arrow/io/api.h>
#include <arrow/util/key_value_metadata.h>
#include <parquet/arrow/reader.h>

#include <algorithm>
#include <fstream>
#include <limits>
#include <set>

using namespace OpenMS;
using namespace std;

START_TEST(ArrowIOHelpers, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

START_SECTION((std::string generateUuidV4()))
{
  std::string u = ArrowIOHelpers::generateUuidV4();

  // canonical 8-4-4-4-12 form with hyphens
  TEST_EQUAL(u.size(), 36)
  TEST_EQUAL(u[8], '-')
  TEST_EQUAL(u[13], '-')
  TEST_EQUAL(u[18], '-')
  TEST_EQUAL(u[23], '-')

  // version nibble must be '4' (UUID v4)
  TEST_EQUAL(u[14], '4')

  // variant nibble encodes the 10xx bits -> one of 8, 9, a, b
  const char var = u[19];
  TEST_EQUAL(var == '8' || var == '9' || var == 'a' || var == 'b' ||
             var == 'A' || var == 'B', true)

  // every non-hyphen character is a hex digit
  bool all_hex = true;
  for (size_t i = 0; i < u.size(); ++i)
  {
    if (i == 8 || i == 13 || i == 18 || i == 23) continue;
    const char c = u[i];
    const bool hex = (c >= '0' && c <= '9') || (c >= 'a' && c <= 'f') || (c >= 'A' && c <= 'F');
    if (!hex) { all_hex = false; break; }
  }
  TEST_EQUAL(all_hex, true)

  // uniqueness across many draws (122 random bits -> collisions negligible)
  std::set<std::string> seen;
  for (int i = 0; i < 1000; ++i) seen.insert(ArrowIOHelpers::generateUuidV4());
  TEST_EQUAL(seen.size(), 1000)
}
END_SECTION

START_SECTION([EXTRA] typed value accessors getColumn and isNull)
{
  // Build a 2-row table: row 0 carries a value, row 1 is null in every column.
  std::shared_ptr<arrow::Array> s_arr, d_arr, f_arr, i32_arr, i64_arr, b_arr;
  {
    arrow::StringBuilder b;
    TEST_EQUAL(b.Append("hello").ok(), true)
    TEST_EQUAL(b.AppendNull().ok(), true)
    TEST_EQUAL(b.Finish(&s_arr).ok(), true)
  }
  {
    arrow::DoubleBuilder b;
    TEST_EQUAL(b.Append(2.5).ok(), true)
    TEST_EQUAL(b.AppendNull().ok(), true)
    TEST_EQUAL(b.Finish(&d_arr).ok(), true)
  }
  {
    arrow::FloatBuilder b;
    TEST_EQUAL(b.Append(1.25f).ok(), true)
    TEST_EQUAL(b.AppendNull().ok(), true)
    TEST_EQUAL(b.Finish(&f_arr).ok(), true)
  }
  {
    arrow::Int32Builder b;
    TEST_EQUAL(b.Append(42).ok(), true)
    TEST_EQUAL(b.AppendNull().ok(), true)
    TEST_EQUAL(b.Finish(&i32_arr).ok(), true)
  }
  {
    arrow::Int64Builder b;
    TEST_EQUAL(b.Append(static_cast<int64_t>(9000000000LL)).ok(), true)
    TEST_EQUAL(b.AppendNull().ok(), true)
    TEST_EQUAL(b.Finish(&i64_arr).ok(), true)
  }
  {
    arrow::BooleanBuilder b;
    TEST_EQUAL(b.Append(true).ok(), true)
    TEST_EQUAL(b.AppendNull().ok(), true)
    TEST_EQUAL(b.Finish(&b_arr).ok(), true)
  }

  // row 0: values are read back
  TEST_EQUAL(ArrowIOHelpers::getStringValue(s_arr, 0), "hello")
  TEST_REAL_SIMILAR(ArrowIOHelpers::getDoubleValue(d_arr, 0), 2.5)
  TEST_REAL_SIMILAR(ArrowIOHelpers::getFloatValue(f_arr, 0), 1.25f)
  TEST_EQUAL(ArrowIOHelpers::getInt32Value(i32_arr, 0), 42)
  TEST_EQUAL(ArrowIOHelpers::getInt64Value(i64_arr, 0), static_cast<int64_t>(9000000000LL))
  TEST_EQUAL(ArrowIOHelpers::getBoolValue(b_arr, 0), true)

  // row 1: null -> default value / empty string; isNull reports true
  TEST_EQUAL(ArrowIOHelpers::getStringValue(s_arr, 1), "")
  TEST_REAL_SIMILAR(ArrowIOHelpers::getDoubleValue(d_arr, 1, -1.0), -1.0)
  TEST_EQUAL(ArrowIOHelpers::getInt64Value(i64_arr, 1, -7), static_cast<int64_t>(-7))
  TEST_EQUAL(ArrowIOHelpers::getBoolValue(b_arr, 1, true), true)  // default returned
  TEST_EQUAL(ArrowIOHelpers::isNull(s_arr, 1), true)
  TEST_EQUAL(ArrowIOHelpers::isNull(s_arr, 0), false)

  // a null array pointer is treated as null everywhere
  std::shared_ptr<arrow::Array> none;
  TEST_EQUAL(ArrowIOHelpers::isNull(none, 0), true)
  TEST_EQUAL(ArrowIOHelpers::getStringValue(none, 0), "")
  TEST_EQUAL(ArrowIOHelpers::getInt32Value(none, 0, 99), 99)

  // getColumn retrieves a column by name; a missing column (required=false) -> null
  auto schema = arrow::schema({arrow::field("str", arrow::utf8()),
                               arrow::field("i64", arrow::int64())});
  auto table = arrow::Table::Make(schema, {s_arr, i64_arr});

  auto col_str = ArrowIOHelpers::getColumn(table, "str");
  TEST_EQUAL(col_str != nullptr, true)
  TEST_EQUAL(ArrowIOHelpers::getStringValue(col_str, 0), "hello")

  auto col_i64 = ArrowIOHelpers::getColumn(table, "i64");
  TEST_EQUAL(col_i64 != nullptr, true)
  TEST_EQUAL(ArrowIOHelpers::getInt64Value(col_i64, 0), static_cast<int64_t>(9000000000LL))

  auto missing = ArrowIOHelpers::getColumn(table, "does_not_exist", false);
  TEST_EQUAL(missing == nullptr, true)
}
END_SECTION

START_SECTION((std::shared_ptr<const arrow::KeyValueMetadata> qpxFileMetadata(const std::string&, const ParquetWriteConfig&, const std::map<std::string, std::string>&)))
{
  // Default config is ZSTD -> the full documented key set is present.
  auto md = ArrowIOHelpers::qpxFileMetadata("pg_file");
  TEST_NOT_EQUAL(md, nullptr)

  auto value_of = [&md](const std::string& key) -> std::string
  {
    auto r = md->Get(key);
    return r.ok() ? r.ValueOrDie() : std::string();
  };

  TEST_STRING_EQUAL(value_of("qpx_version"), "1.1")
  TEST_STRING_EQUAL(value_of("file_type"), "pg_file")
  TEST_STRING_EQUAL(value_of("creator"), "OpenMS")
  TEST_STRING_EQUAL(value_of("compression_format"), "zstd")
  // software_provider carries the version; creator stays the bare org/tool name
  TEST_TRUE(StringUtils::hasPrefix(value_of("software_provider"), "OpenMS "))
  TEST_EQUAL(value_of("uuid").size(), 36)
  TEST_TRUE(!value_of("creation_date").empty())

  // Each call is a distinct file identity — reusing one call per file is the caller's job.
  auto md2 = ArrowIOHelpers::qpxFileMetadata("pg_file");
  TEST_NOT_EQUAL(md2, nullptr)
  TEST_NOT_EQUAL(value_of("uuid"), md2->Get("uuid").ValueOrDie())

  // Extra keys are appended verbatim.
  auto md3 = ArrowIOHelpers::qpxFileMetadata("psm_file", ParquetWriteConfig{}, {{"scan_format", "index"}});
  TEST_NOT_EQUAL(md3, nullptr)
  TEST_STRING_EQUAL(md3->Get("scan_format").ValueOrDie(), "index")

  // An extra identity_composite replaces its value in place: one entry per key.
  auto md4 = ArrowIOHelpers::qpxFileMetadata("feature_file", ParquetWriteConfig{}, {{"identity_composite", "run_file_name,cv_params"}});
  TEST_NOT_EQUAL(md4, nullptr)
  TEST_STRING_EQUAL(md4->Get("identity_composite").ValueOrDie(), "run_file_name,cv_params")
  TEST_EQUAL(std::count(md4->keys().begin(), md4->keys().end(), std::string("identity_composite")), 1)
  TEST_STRING_EQUAL(md4->Get("primary_key").ValueOrDie(), "feature_id")

  // The keys of the config (qpx_metadata) are added too; the exporter's own (extra) win for a key both have.
  {
    ParquetWriteConfig keyed;
    keyed.qpx_metadata = {{"intensity_quantity", "reporter_signal_to_noise"}, {"scan_format", "scan"}};
    auto md5 = ArrowIOHelpers::qpxFileMetadata("feature_file", keyed, {{"scan_format", "index"}});
    TEST_NOT_EQUAL(md5, nullptr)
    TEST_STRING_EQUAL(md5->Get("intensity_quantity").ValueOrDie(), "reporter_signal_to_noise")
    TEST_STRING_EQUAL(md5->Get("scan_format").ValueOrDie(), "index")
    TEST_EQUAL(std::count(md5->keys().begin(), md5->keys().end(), std::string("scan_format")), 1)
    TEST_STRING_EQUAL(md5->Get("file_type").ValueOrDie(), "feature_file")
    // a generated key of the config is checked as one of extra
    keyed.qpx_metadata = {{"file_type", "pg_file"}};
    TEST_EQUAL(ArrowIOHelpers::qpxFileMetadata("feature_file", keyed), nullptr)
  }

  // Another generated key cannot change: the file_type of another view is an error, the same value is not.
  TEST_EQUAL(ArrowIOHelpers::qpxFileMetadata("feature_file", ParquetWriteConfig{}, {{"file_type", "run_file"}}), nullptr)
  TEST_NOT_EQUAL(ArrowIOHelpers::qpxFileMetadata("feature_file", ParquetWriteConfig{}, {{"file_type", "feature_file"}}), nullptr)

  // compression_format vocabulary is zstd|snappy|gzip|lzo|none.
  ParquetWriteConfig cfg;
  cfg.compression = ParquetWriteConfig::Compression::SNAPPY;
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxFileMetadata("psm_file", cfg)->Get("compression_format").ValueOrDie(), "snappy")
  cfg.compression = ParquetWriteConfig::Compression::GZIP;
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxFileMetadata("psm_file", cfg)->Get("compression_format").ValueOrDie(), "gzip")
  cfg.compression = ParquetWriteConfig::Compression::NONE;
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxFileMetadata("psm_file", cfg)->Get("compression_format").ValueOrDie(), "none")

  // LZ4 has no QPX token: refuse rather than emit an out-of-vocabulary value.
  cfg.compression = ParquetWriteConfig::Compression::LZ4;
  TEST_EQUAL(ArrowIOHelpers::qpxFileMetadata("psm_file", cfg), nullptr)
}
END_SECTION

START_SECTION((bool qpxWarnOnRunNameCollisions(const std::string&, const std::vector<std::string>&)))
{
  // Warn-only, matching the PSM exporter: same-named files in different directories are a
  // legitimate layout, so an ambiguous key is reported rather than refused.
  TEST_TRUE(ArrowIOHelpers::qpxWarnOnRunNameCollisions("t", {"/a/run1.mzML", "/a/run2.mzML"}))
  TEST_TRUE(ArrowIOHelpers::qpxWarnOnRunNameCollisions("t", {"/a/run1.mzML", "/a/run1.mzML"}))  // one run, twice
  TEST_TRUE(ArrowIOHelpers::qpxWarnOnRunNameCollisions("t", {}))
  TEST_TRUE(ArrowIOHelpers::qpxWarnOnRunNameCollisions("t", {"", "/a/run1.mzML"}))

  // Distinct paths collapsing onto one run_file_name: reported (false), not fatal.
  TEST_FALSE(ArrowIOHelpers::qpxWarnOnRunNameCollisions("t", {"/frac_a/run1.mzML", "/frac_b/run1.mzML"}))
  TEST_FALSE(ArrowIOHelpers::qpxWarnOnRunNameCollisions("t", {"/a/run1.mzML", "/a/run1.raw"}))
}
END_SECTION

START_SECTION((std::string qpxIntensityLabel(const std::string&, const std::string&)))
{
  // Label-free: ProteomicsLFQ stamps "label-free" on every header; an unset label is the same.
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxIntensityLabel("label-free", ""), "LFQ")
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxIntensityLabel("", ""), "LFQ")

  // Isobaric: IsobaricChannelExtractor builds the label as "<methodname>_<channelname>".
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxIntensityLabel("tmt6plex_126", "126"), "TMT126")
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxIntensityLabel("tmt10plex_126", "126"), "TMT126")
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxIntensityLabel("tmt10plex_127N", "127N"), "TMT127N")
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxIntensityLabel("tmt11plex_131C", "131C"), "TMT131C")
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxIntensityLabel("tmt16plex_134N", "134N"), "TMT134N")
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxIntensityLabel("tmt18plex_135N", "135N"), "TMT135N")
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxIntensityLabel("itraq4plex_114", "114"), "ITRAQ114")
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxIntensityLabel("itraq8plex_121", "121"), "ITRAQ121")

  // Older and synthetic maps may encode the complete identity only in the label.
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxIntensityLabel("tmt6plex_126", ""), "TMT126")
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxIntensityLabel("itraq4plex_114", ""), "ITRAQ114")

  // TMT10-plex channel 10 is "131" in OpenMS' naming. qpx's own converter map is
  // 11-plex-indexed and calls the 10th channel "TMT131N"; OpenMS' name is authoritative.
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxIntensityLabel("tmt10plex_131", "131"), "TMT131")
  // ... and 11-plex really does have both 131N and 131C.
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxIntensityLabel("tmt11plex_131N", "131N"), "TMT131N")

  // Scalar SILAC normalization uses the modification's mass class. Whole-map normalization below
  // additionally sees the plex role, which matters for an Arg6 two-plex.
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxIntensityLabel("no_label", ""), "SILAC light")
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxIntensityLabel("Arg6", ""), "SILAC medium")
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxIntensityLabel("Lys8Arg10", ""), "SILAC heavy")
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxIntensityLabel("Dimethyl4", ""), "DIMETHYL4")

  // An unstandardized multiplex token cannot be written into a QPX join key.
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxIntensityLabel("label 0", ""), "")

  // A channel whose method cannot be identified must NOT be guessed — it is a join key.
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxIntensityLabel("mystery_126", "126"), "")
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxIntensityLabel("no_separator", "126"), "")
}
END_SECTION

START_SECTION((std::map<std::uint64_t, std::string> qpxIntensityLabels(const ConsensusMap&)))
{
  ConsensusMap two_plex;
  two_plex.setExperimentType("labeled_MS1");
  ConsensusMap::ColumnHeader light;
  light.filename = "silac.mzML";
  light.label = "no_label";
  light.setMetaValue("channel_id", 0);
  ConsensusMap::ColumnHeader arg6;
  arg6.filename = "silac.mzML";
  arg6.label = "Arg6";
  arg6.setMetaValue("channel_id", 1);
  two_plex.setColumnHeaders({{0, light}, {1, arg6}});

  auto labels = ArrowIOHelpers::qpxIntensityLabels(two_plex);
  TEST_STRING_EQUAL(labels.at(0), "SILAC light")
  // Arg6 is medium by mass class, but it is the non-light (heavy-role) channel of a two-plex.
  TEST_STRING_EQUAL(labels.at(1), "SILAC heavy")

  ConsensusMap three_plex;
  three_plex.setExperimentType("labeled_MS1");
  ConsensusMap::ColumnHeader heavy;
  heavy.filename = "silac3.mzML";
  heavy.label = "Lys8Arg10";
  heavy.setMetaValue("channel_id", 2);
  ConsensusMap::ColumnHeader medium;
  medium.filename = "silac3.mzML";
  medium.label = "Lys4Arg6";
  medium.setMetaValue("channel_id", 1);
  light.filename = "silac3.mzML";
  three_plex.setColumnHeaders({{3, heavy}, {7, light}, {9, medium}});

  labels = ArrowIOHelpers::qpxIntensityLabels(three_plex);
  TEST_STRING_EQUAL(labels.at(3), "SILAC heavy")
  TEST_STRING_EQUAL(labels.at(7), "SILAC light")
  TEST_STRING_EQUAL(labels.at(9), "SILAC medium")

  ConsensusMap unsupported;
  unsupported.setExperimentType("labeled_MS1");
  heavy.filename = "unsupported_silac.mzML";
  unsupported.setColumnHeaders({{0, heavy}});
  labels = ArrowIOHelpers::qpxIntensityLabels(unsupported);
  TEST_STRING_EQUAL(labels.at(0), "")

  ConsensusMap unknown_role;
  unknown_role.setExperimentType("labeled_MS1");
  light.filename = "unknown_role.mzML";
  ConsensusMap::ColumnHeader unknown = heavy;
  unknown.filename = "unknown_role.mzML";
  unknown.label = "SILAC mystery";
  unknown_role.setColumnHeaders({{0, light}, {1, unknown}});
  labels = ArrowIOHelpers::qpxIntensityLabels(unknown_role);
  TEST_STRING_EQUAL(labels.at(0), "")
  TEST_STRING_EQUAL(labels.at(1), "")

  // A two-plex needs exactly one light channel.
  ConsensusMap no_light;
  no_light.setExperimentType("labeled_MS1");
  medium.filename = "no_light.mzML";
  heavy.filename = "no_light.mzML";
  no_light.setColumnHeaders({{0, medium}, {1, heavy}});
  labels = ArrowIOHelpers::qpxIntensityLabels(no_light);
  TEST_STRING_EQUAL(labels.at(0), "")
  TEST_STRING_EQUAL(labels.at(1), "")

  // A three-plex needs one channel per role.
  ConsensusMap duplicate_role;
  duplicate_role.setExperimentType("labeled_MS1");
  light.filename = "duplicate_role.mzML";
  medium.filename = "duplicate_role.mzML";
  ConsensusMap::ColumnHeader medium_again = medium;
  duplicate_role.setColumnHeaders({{0, light}, {1, medium}, {2, medium_again}});
  labels = ArrowIOHelpers::qpxIntensityLabels(duplicate_role);
  TEST_STRING_EQUAL(labels.at(0), "")
  TEST_STRING_EQUAL(labels.at(1), "")
  TEST_STRING_EQUAL(labels.at(2), "")

  ConsensusMap label_free;
  label_free.setExperimentType("label-free");
  ConsensusMap::ColumnHeader lfq;
  lfq.filename = "lfq.mzML";
  lfq.label = "label-free";
  label_free.setColumnHeaders({{0, lfq}});
  labels = ArrowIOHelpers::qpxIntensityLabels(label_free);
  TEST_STRING_EQUAL(labels.at(0), "LFQ")

  // Ordinary words containing "lys" must not route the whole source through SILAC validation.
  ConsensusMap ordinary_labels;
  ordinary_labels.setExperimentType("label-free");
  lfq.filename = "ordinary.mzML";
  ConsensusMap::ColumnHeader lysate = lfq;
  lysate.label = "Lysate_A";
  ConsensusMap::ColumnHeader catalyst = lfq;
  catalyst.label = "catalyst";
  ordinary_labels.setColumnHeaders({{0, lfq}, {1, lysate}, {2, catalyst}});
  labels = ArrowIOHelpers::qpxIntensityLabels(ordinary_labels);
  TEST_STRING_EQUAL(labels.at(0), "LFQ")
  TEST_STRING_EQUAL(labels.at(1), "")
  TEST_STRING_EQUAL(labels.at(2), "")
}
END_SECTION

START_SECTION((bool qpxIsCanonicalIntensityLabel(const std::string&)))
{
  TEST_TRUE(ArrowIOHelpers::qpxIsCanonicalIntensityLabel("LFQ"))
  TEST_TRUE(ArrowIOHelpers::qpxIsCanonicalIntensityLabel("SILAC light"))
  TEST_TRUE(ArrowIOHelpers::qpxIsCanonicalIntensityLabel("SILAC medium"))
  TEST_TRUE(ArrowIOHelpers::qpxIsCanonicalIntensityLabel("SILAC heavy"))
  TEST_TRUE(ArrowIOHelpers::qpxIsCanonicalIntensityLabel("TMT131"))
  TEST_TRUE(ArrowIOHelpers::qpxIsCanonicalIntensityLabel("TMT131N"))
  TEST_TRUE(ArrowIOHelpers::qpxIsCanonicalIntensityLabel("ITRAQ121"))
  TEST_TRUE(ArrowIOHelpers::qpxIsCanonicalIntensityLabel("DIMETHYL8"))

  TEST_FALSE(ArrowIOHelpers::qpxIsCanonicalIntensityLabel("Arg10"))
  TEST_FALSE(ArrowIOHelpers::qpxIsCanonicalIntensityLabel("silac heavy"))
  TEST_FALSE(ArrowIOHelpers::qpxIsCanonicalIntensityLabel("TMT999"))
}
END_SECTION

START_SECTION((std::string qpxRunFileName(const std::string&)))
{
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxRunFileName("/data/proj/S1_Frontal_1.mzML"), "S1_Frontal_1")
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxRunFileName("S1_Frontal_1.mzML"), "S1_Frontal_1")
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxRunFileName("/data/run.raw"), "run")
  // Bruker .d directories reduce like any other path
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxRunFileName("/data/run.d"), "run")
  // Already in QPX form -> unchanged
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxRunFileName("BSA1_F1"), "BSA1_F1")
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxRunFileName(""), "")
}
END_SECTION

START_SECTION((std::vector<Int32> qpxScanComponents(const std::string& spectrum_reference)))
{
  using Components = std::vector<Int32>;
  const auto is = [](const std::string& native_id, const Components& expected) { return ArrowIOHelpers::qpxScanComponents(native_id) == expected; };
  // the examples of the QPX specification
  TEST_TRUE(is("controllerType=0 controllerNumber=1 scan=43920", {43920}))
  TEST_TRUE(is("controllerType=5 controllerNumber=1 scan=7", {5, 1, 7}))
  TEST_TRUE(is("frame=120 scan=475", {120, 475}))
  TEST_TRUE(is("frame=120 scan=475 precursor=3", {120, 475, 3}))
  TEST_TRUE(is("frame=120 windowGroup=2 scan=475", {120, 2, 475}))
  TEST_TRUE(is("merged=0 frame=120 scanStart=4 scanEnd=8", {0, 120, 4, 8}))
  TEST_TRUE(is("function=10 process=1 scan=345", {10, 1, 345}))
  TEST_TRUE(is("sample=1 period=1 cycle=2740 experiment=10", {1, 1, 2740, 10}))
  // one number
  TEST_TRUE(is("scan=42", {42}))
  TEST_TRUE(is("index=7", {7}))
  TEST_TRUE(is("frame=59", {59}))
  TEST_TRUE(is("4711", {4711}))
  // no number
  TEST_TRUE(is("", {}))
  TEST_TRUE(is("some_opaque_identifier", {}))
}
END_SECTION

START_SECTION((std::string qpxScanFormat(const std::string&)))
{
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxScanFormat("controllerType=0 controllerNumber=1 scan=1234"), "scan")
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxScanFormat("scan=42"), "scan")
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxScanFormat("scanId=42"), "scan")
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxScanFormat("spectrum=7"), "scan")
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxScanFormat("index=7"), "index")
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxScanFormat("frame=120 scan=475"), "nativeId")
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxScanFormat("merged=0 frame=120 scanStart=4 scanEnd=8"), "nativeId")
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxScanFormat("function=10 process=1 scan=345"), "nativeId")
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxScanFormat("controllerType=5 controllerNumber=1 scan=7"), "nativeId")
  // Not a recognized native ID -> no evidence either way
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxScanFormat("some_opaque_identifier"), "")
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxScanFormat(""), "")
}
END_SECTION

START_SECTION((std::string qpxScanFormat(const std::vector<std::string>&)))
{
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxScanFormat(std::vector<std::string>{"scan=1", "scan=2"}), "scan")
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxScanFormat(std::vector<std::string>{"index=1", "index=2"}), "index")

  // Unrecognized entries carry no evidence and must not veto a consistent set.
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxScanFormat(std::vector<std::string>{"opaque", "scan=2", ""}), "scan")

  // Genuinely mixed conventions: neither token describes the file, so omit rather than guess.
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxScanFormat(std::vector<std::string>{"scan=1", "index=2"}), "")

  TEST_STRING_EQUAL(ArrowIOHelpers::qpxScanFormat(std::vector<std::string>{}), "")
  TEST_STRING_EQUAL(ArrowIOHelpers::qpxScanFormat(std::vector<std::string>{"opaque", "also_opaque"}), "")
}
END_SECTION

START_SECTION((bool writeTableToParquet(const std::shared_ptr<arrow::Table>&, const std::string&, const ParquetWriteConfig&)))
{
  arrow::Int32Builder builder;
  TEST_TRUE(builder.Append(1).ok())
  std::shared_ptr<arrow::Array> values;
  TEST_TRUE(builder.Finish(&values).ok())
  const auto schema = arrow::schema({arrow::field("value", arrow::int32())});
  const auto table = arrow::Table::Make(schema, {values});

  std::string good_file;
  NEW_TMP_FILE(good_file)
  TEST_TRUE(ArrowIOHelpers::writeTableToParquet(table, good_file, ParquetWriteConfig{}))
  TEST_TRUE(File::exists(good_file))

  // A write that fails after the file has been opened must not leave the file behind.
  // FileOutputStream::Open creates and truncates it, and the Parquet writer has already put its
  // magic bytes there, so what survives is a headerless fragment that reports as corrupt rather
  // than as the smaller table it looks like. A row group size of 0 is refused by Parquet for a
  // non-empty table, which reaches that failure deterministically on every platform.
  ParquetWriteConfig no_row_group;
  no_row_group.row_group_size = 0;
  std::string failed_file;
  NEW_TMP_FILE(failed_file)
  TEST_FALSE(ArrowIOHelpers::writeTableToParquet(table, failed_file, no_row_group))
  TEST_FALSE(File::exists(failed_file))
}
END_SECTION

START_SECTION([EXTRA] ParquetTableStream - append and close; a failed or unfinished file is removed)
{
  using ArrowIOHelpers::ParquetTableStream;
  // the int32 values [first, first + n) in a column named @p name
  const auto values = [](int first, int n, const std::string& name)
  {
    arrow::Int32Builder builder;
    for (int v = first; v < first + n; ++v)
    {
      if (!builder.Append(v).ok()) return std::shared_ptr<arrow::Table>();
    }
    std::shared_ptr<arrow::Array> array;
    if (!builder.Finish(&array).ok()) return std::shared_ptr<arrow::Table>();
    return arrow::Table::Make(arrow::schema({arrow::field(name, arrow::int32())}), {array});
  };
  const auto open = [](const std::string& file)
  {
    auto input = arrow::io::ReadableFile::Open(file).ValueOrDie();
    return parquet::arrow::OpenFile(input, arrow::default_memory_pool()).ValueOrDie();
  };
  // the number of rows of each row group of @p file
  const auto row_groups = [&open](const std::string& file)
  {
    std::vector<int64_t> rows;
    auto reader = open(file);
    const auto metadata = reader->parquet_reader()->metadata();
    for (int g = 0; g < metadata->num_row_groups(); ++g) rows.push_back(metadata->RowGroup(g)->num_rows());
    return rows;
  };

  ParquetWriteConfig config;
  config.row_group_size = 4;
  const auto footer = arrow::key_value_metadata({"producer"}, {"ParquetTableStream_test"});

  // two tables of 6 and 5 rows: the row groups of the concatenation (4, 4, 3; a group continued across the tables),
  // the rows in order, the footer of the constructor and the keys of close()
  std::string file;
  NEW_TMP_FILE(file)
  {
    ParquetTableStream stream(file, config, footer);
    TEST_TRUE(stream.append(values(0, 6, "value")))
    TEST_TRUE(stream.append(values(6, 5, "value"), 2))
    TEST_EQUAL(stream.rows(), 11)
    TEST_FALSE(stream.closed())
    TEST_TRUE(stream.close({{"scan_format", "scan"}}))
    TEST_TRUE(stream.closed())
    TEST_FALSE(stream.failed())
    TEST_STRING_EQUAL(stream.filename(), file)
  }
  TEST_TRUE(File::exists(file))
  std::string concatenated;
  NEW_TMP_FILE(concatenated)
  TEST_TRUE(ArrowIOHelpers::writeTableToParquet(values(0, 11, "value"), concatenated, config))
  TEST_TRUE(row_groups(file) == row_groups(concatenated))
  TEST_TRUE(row_groups(file) == (std::vector<int64_t>{4, 4, 3}))
  {
    auto reader = open(file);
    const auto read = reader->ReadTable();
    TEST_TRUE(read.ok())
    TEST_TRUE(read.ok() && (*read)->Equals(*values(0, 11, "value")))
    std::shared_ptr<arrow::Schema> schema;
    TEST_TRUE(reader->GetSchema(&schema).ok())
    TEST_TRUE(schema->metadata() != nullptr)
    TEST_STRING_EQUAL(schema->metadata()->Get("producer").ValueOr(""), "ParquetTableStream_test")
    TEST_STRING_EQUAL(schema->metadata()->Get("scan_format").ValueOr(""), "scan")
    const auto file_metadata = reader->parquet_reader()->metadata()->key_value_metadata();
    TEST_TRUE(file_metadata != nullptr)
    TEST_STRING_EQUAL(file_metadata->Get("scan_format").ValueOr(""), "scan")
  }

  // a table of another schema: refused, the file removed, the stream failed for good
  std::string mismatch;
  NEW_TMP_FILE(mismatch)
  {
    ParquetTableStream stream(mismatch, config, footer);
    TEST_TRUE(stream.append(values(0, 6, "value")))
    TEST_TRUE(File::exists(mismatch))
    TEST_FALSE(stream.append(values(6, 5, "other")))
    TEST_TRUE(stream.failed())
    TEST_FALSE(File::exists(mismatch))
    TEST_FALSE(stream.append(values(6, 5, "value")))
    TEST_FALSE(stream.close())
    TEST_FALSE(File::exists(mismatch))
  }

  // an unfinished stream: its destructor removes the file
  std::string unfinished;
  NEW_TMP_FILE(unfinished)
  {
    ParquetTableStream stream(unfinished, config, footer);
    TEST_TRUE(stream.append(values(0, 6, "value")))
    TEST_TRUE(File::exists(unfinished))
  }
  TEST_FALSE(File::exists(unfinished))

  // abandon(): the file removed; without an append(), close() writes nothing
  std::string abandoned;
  NEW_TMP_FILE(abandoned)
  {
    ParquetTableStream stream(abandoned, config, footer);
    TEST_TRUE(stream.append(values(0, 6, "value")))
    stream.abandon();
    TEST_TRUE(stream.failed())
    TEST_FALSE(File::exists(abandoned))
  }
  std::string empty;
  NEW_TMP_FILE(empty)
  {
    ParquetTableStream stream(empty, config, footer);
    stream.close();
    TEST_EQUAL(stream.rows(), 0)
  }
  TEST_FALSE(File::exists(empty))

  // a table without rows: a typed file without rows
  std::string typed;
  NEW_TMP_FILE(typed)
  {
    ParquetTableStream stream(typed, config, footer);
    TEST_TRUE(stream.append(values(0, 0, "value")))
    TEST_TRUE(stream.close())
  }
  TEST_TRUE(File::exists(typed))
  {
    auto reader = open(typed);
    const auto read = reader->ReadTable();
    TEST_TRUE(read.ok() && (*read)->num_rows() == 0 && (*read)->schema()->GetFieldIndex("value") == 0)
  }

  // endRowGroup(): the next append starts a new row group
  std::string ended;
  NEW_TMP_FILE(ended)
  {
    ParquetTableStream stream(ended, config, footer);
    TEST_TRUE(stream.append(values(0, 3, "value")))
    stream.endRowGroup();
    TEST_TRUE(stream.append(values(3, 3, "value")))
    TEST_TRUE(stream.close())
  }
  TEST_TRUE(row_groups(ended) == (std::vector<int64_t>{3, 3}))

  // config.validated: a QPX footer whose table the validation would refuse (no QPX columns) is written as it is
  std::string unchecked;
  NEW_TMP_FILE(unchecked)
  {
    ParquetWriteConfig validated = config;
    validated.validated = true;
    ParquetTableStream stream(unchecked, validated, ArrowIOHelpers::qpxFileMetadata("feature_file"));
    TEST_TRUE(stream.append(values(0, 3, "value")))
    TEST_TRUE(stream.close())
  }
  TEST_TRUE(File::exists(unchecked))
  std::string checked;
  NEW_TMP_FILE(checked)
  {
    ParquetTableStream stream(checked, config, ArrowIOHelpers::qpxFileMetadata("feature_file"));
    TEST_FALSE(stream.append(values(0, 3, "value")))
  }
  TEST_FALSE(File::exists(checked))
}
END_SECTION

START_SECTION((std::shared_ptr<arrow::Table> withColumns(const std::shared_ptr<arrow::Table>&, const std::vector<ParquetColumn>&)))
{
  using Column = ArrowIOHelpers::ParquetColumn;
  // a table of two rows with schema metadata
  arrow::Int64Builder id_builder;
  TEST_TRUE(id_builder.AppendValues(std::vector<int64_t>{7, -3}).ok())
  std::shared_ptr<arrow::Array> ids;
  TEST_TRUE(id_builder.Finish(&ids).ok())
  arrow::StringBuilder name_builder;
  TEST_TRUE(name_builder.AppendValues(std::vector<std::string>{"x", "y"}).ok())
  std::shared_ptr<arrow::Array> names;
  TEST_TRUE(name_builder.Finish(&names).ok())
  auto table = arrow::Table::Make(arrow::schema({arrow::field("id", arrow::int64()), arrow::field("name", arrow::utf8())},
                                                arrow::key_value_metadata({"file_type"}, {"psm_file"})), {ids, names});

  Column name; // replaces the column 'name', in its place
  name.name = "name";
  name.type = Column::Type::UTF8;
  name.utf8_values = {"a", ""};
  name.null_rows = {false, true};
  Column small;
  small.name = "small";
  small.type = Column::Type::INT16;
  small.int64_values = {-2, 0};
  small.null_rows = {false, true};
  Column mz;
  mz.name = "mz";
  mz.type = Column::Type::FLOAT_LIST;
  mz.float_lists = {{1.5f, 2.5f}, {}};
  mz.null_rows = {false, true};
  Column ion;
  ion.name = "ion";
  ion.type = Column::Type::UTF8_LIST;
  ion.utf8_lists = {{"b2+"}, {"y1+", "y2++"}};
  Column scores;
  scores.name = "additional_scores";
  scores.type = Column::Type::SCORE_LIST;
  scores.score_lists = {{{"global_qvalue", 0.01, false}, {"delta_mass", 2.0, std::nullopt}}, {}};
  Column mappings;
  mappings.name = "protein_mappings";
  mappings.type = Column::Type::STRUCT_LIST;
  mappings.struct_fields = {{"accession", Column::Type::UTF8, false}, {"start", Column::Type::INT32}, {"end", Column::Type::INT32},
                            {"aa_before", Column::Type::UTF8}, {"aa_after", Column::Type::UTF8}};
  using Value = Column::StructValue;
  mappings.struct_lists = {{{"P1", 5, 11, "K", "-"}}, {{"P2", Value(), Value(), Value(), Value()}}};

  auto out = ArrowIOHelpers::withColumns(table, {name, small, mz, ion, scores, mappings});
  TEST_TRUE(out != nullptr)
  TEST_EQUAL(out->num_rows(), 2)
  TEST_EQUAL(out->num_columns(), 7)
  std::string order;
  for (const auto& f : out->schema()->fields()) { order += f->name() + ","; }
  TEST_STRING_EQUAL(order, "id,name,small,mz,ion,additional_scores,protein_mappings,")
  TEST_TRUE(out->schema()->metadata() != nullptr)
  TEST_STRING_EQUAL(out->schema()->metadata()->Get("file_type").ValueOrDie(), "psm_file")
  TEST_TRUE(out->schema()->field(2)->type()->Equals(arrow::int16()))
  TEST_TRUE(out->schema()->field(5)->type()->Equals(QPXPSMSchema::additionalScoresType()))

  auto name_out = std::static_pointer_cast<arrow::StringArray>(out->column(1)->chunk(0));
  TEST_STRING_EQUAL(name_out->GetString(0), "a")
  TEST_TRUE(name_out->IsNull(1))
  auto small_out = std::static_pointer_cast<arrow::Int16Array>(out->column(2)->chunk(0));
  TEST_EQUAL(small_out->Value(0), -2)
  TEST_TRUE(small_out->IsNull(1))
  auto mz_out = std::static_pointer_cast<arrow::ListArray>(out->column(3)->chunk(0));
  TEST_EQUAL(mz_out->value_length(0), 2)
  TEST_REAL_SIMILAR(std::static_pointer_cast<arrow::FloatArray>(mz_out->values())->Value(1), 2.5)
  TEST_TRUE(mz_out->IsNull(1))
  auto ion_out = std::static_pointer_cast<arrow::ListArray>(out->column(4)->chunk(0));
  TEST_EQUAL(ion_out->value_length(1), 2)
  TEST_STRING_EQUAL(std::static_pointer_cast<arrow::StringArray>(ion_out->values())->GetString(2), "y2++")
  auto scores_out = std::static_pointer_cast<arrow::ListArray>(out->column(5)->chunk(0));
  TEST_EQUAL(scores_out->value_length(0), 2)
  TEST_EQUAL(scores_out->value_length(1), 0)
  auto score_entries = std::static_pointer_cast<arrow::StructArray>(scores_out->values());
  TEST_STRING_EQUAL(std::static_pointer_cast<arrow::StringArray>(score_entries->field(0))->GetString(1), "delta_mass")
  TEST_REAL_SIMILAR(std::static_pointer_cast<arrow::DoubleArray>(score_entries->field(1))->Value(0), 0.01)
  TEST_EQUAL(std::static_pointer_cast<arrow::BooleanArray>(score_entries->field(2))->Value(0), false)
  TEST_TRUE(score_entries->field(2)->IsNull(1))
  auto mappings_out = std::static_pointer_cast<arrow::ListArray>(out->column(6)->chunk(0));
  auto mapping_entries = std::static_pointer_cast<arrow::StructArray>(mappings_out->values());
  TEST_STRING_EQUAL(std::static_pointer_cast<arrow::StringArray>(mapping_entries->GetFieldByName("accession"))->GetString(1), "P2")
  TEST_EQUAL(std::static_pointer_cast<arrow::Int32Array>(mapping_entries->GetFieldByName("end"))->Value(0), 11)
  TEST_TRUE(mapping_entries->GetFieldByName("start")->IsNull(1))
  TEST_STRING_EQUAL(std::static_pointer_cast<arrow::StringArray>(mapping_entries->GetFieldByName("aa_after"))->GetString(0), "-")

  // written and read back
  std::string file;
  NEW_TMP_FILE(file)
  TEST_TRUE(ArrowIOHelpers::writeTableToParquet(out, file))
  auto input = arrow::io::ReadableFile::Open(file).ValueOrDie();
  auto reader = parquet::arrow::OpenFile(input, arrow::default_memory_pool()).ValueOrDie();
  std::shared_ptr<arrow::Table> read;
  TEST_TRUE(reader->ReadTable(&read).ok())
  TEST_EQUAL(read->num_rows(), 2)
  TEST_EQUAL(read->num_columns(), 7)
  // a column of plain_columns is written without a dictionary, the others with one
  auto hasDictionary = [](const std::string& f, int leaf)
  {
    auto in = arrow::io::ReadableFile::Open(f).ValueOrDie();
    auto r = parquet::arrow::OpenFile(in, arrow::default_memory_pool()).ValueOrDie();
    return r->parquet_reader()->metadata()->RowGroup(0)->ColumnChunk(leaf)->has_dictionary_page();
  };
  // (leaves: id, name, small, mz.list.element, ion.list.element, additional_scores...name, ...value, ...)
  // a floating-point leaf never has a dictionary (mostly distinct values), the others have one
  TEST_FALSE(hasDictionary(file, 3))
  TEST_FALSE(hasDictionary(file, 6))
  TEST_TRUE(hasDictionary(file, 4))
  TEST_TRUE(hasDictionary(file, 5))
  ParquetWriteConfig plain;
  plain.plain_columns = {"ion", "not_a_column"};
  std::string plain_file;
  NEW_TMP_FILE(plain_file)
  TEST_TRUE(ArrowIOHelpers::writeTableToParquet(out, plain_file, plain))
  TEST_FALSE(hasDictionary(plain_file, 4))
  TEST_TRUE(hasDictionary(plain_file, 1))

  // a column of another number of rows
  Column short_name;
  short_name.name = "name";
  short_name.type = Column::Type::UTF8;
  short_name.utf8_values = {"a"};
  TEST_EXCEPTION(Exception::IllegalArgument, ArrowIOHelpers::withColumns(table, {short_name}))

  // an int16 column refuses values outside its range rather than wrapping them
  Column wide;
  wide.name = "small";
  wide.type = Column::Type::INT16;
  wide.int64_values = {1, 40000};
  TEST_TRUE(ArrowIOHelpers::withColumns(table, {wide}) == nullptr)
  wide.int64_values = {1, -32768};
  TEST_TRUE(ArrowIOHelpers::withColumns(table, {wide}) != nullptr)
}
END_SECTION

START_SECTION((std::shared_ptr<arrow::Table> tableOfColumns(const std::vector<ParquetColumn>& columns, Size rows)))
{
  using Column = ArrowIOHelpers::ParquetColumn;
  using Value = Column::StructValue;
  Column id;
  id.name = "id";
  id.type = Column::Type::UTF8;
  id.nullable = false;
  id.utf8_values = {"a", "b"};
  Column count;
  count.name = "count";
  count.type = Column::Type::INT32;
  count.int64_values = {3, 0};
  count.null_rows = {false, true};
  Column flag;
  flag.name = "flag";
  flag.type = Column::Type::BOOL;
  flag.int64_values = {1, 0};
  Column number;
  number.name = "number";
  number.type = Column::Type::DOUBLE;
  number.double_values = {0.5, 1.5};
  // a list of structs with a nested list of structs (as QPX's additional_terms) and a double field
  Column terms;
  terms.name = "terms";
  terms.type = Column::Type::STRUCT_LIST;
  terms.struct_fields = {{"accession", Column::Type::UTF8, false}, {"score", Column::Type::DOUBLE},
                         {"properties", Column::Type::STRUCT_LIST, true, {{"key", Column::Type::UTF8, false}, {"value", Column::Type::UTF8}}}};
  terms.struct_lists = {{{"MS:1", 2.5, std::vector<Column::StructEntry>{{"k", "v"}, {"k2", Value()}}}, {"MS:2", Value(), Value()}}, {}};
  terms.null_rows = {false, true};

  // float32 (from doubles), list<int32>, a float32 struct field
  Column time;
  time.name = "time";
  time.type = Column::Type::FLOAT;
  time.double_values = {1.25, 2.5};
  Column scan;
  scan.name = "scan";
  scan.type = Column::Type::INT32_LIST;
  scan.int32_lists = {{1, 2075}, {}};
  Column ions;
  ions.name = "ions";
  ions.type = Column::Type::STRUCT_LIST;
  ions.struct_fields = {{"mz", Column::Type::FLOAT, false}, {"charge", Column::Type::INT32}};
  ions.struct_lists = {{{547.25, 2}}, {{100.5, Value()}}};

  auto table = ArrowIOHelpers::tableOfColumns({id, count, flag, number, terms, time, scan, ions}, 2);
  TEST_TRUE(table != nullptr)
  TEST_EQUAL(table->num_rows(), 2)
  TEST_EQUAL(table->num_columns(), 8)
  TEST_TRUE(table->schema()->field(5)->type()->Equals(arrow::float32()))
  TEST_REAL_SIMILAR(std::static_pointer_cast<arrow::FloatArray>(table->column(5)->chunk(0))->Value(1), 2.5)
  auto scan_out = std::static_pointer_cast<arrow::ListArray>(table->column(6)->chunk(0));
  TEST_TRUE(scan_out->type()->Equals(arrow::list(arrow::int32())))
  TEST_EQUAL(std::static_pointer_cast<arrow::Int32Array>(scan_out->values())->Value(1), 2075)
  TEST_EQUAL(scan_out->value_length(1), 0)
  auto ion_entries = std::static_pointer_cast<arrow::StructArray>(std::static_pointer_cast<arrow::ListArray>(table->column(7)->chunk(0))->values());
  TEST_TRUE(ion_entries->type()->field(0)->type()->Equals(arrow::float32()))
  TEST_REAL_SIMILAR(std::static_pointer_cast<arrow::FloatArray>(ion_entries->GetFieldByName("mz"))->Value(0), 547.25)
  TEST_TRUE(ion_entries->GetFieldByName("charge")->IsNull(1))
  TEST_FALSE(table->schema()->field(0)->nullable())
  TEST_TRUE(table->schema()->field(1)->type()->Equals(arrow::int32()))
  TEST_TRUE(table->schema()->field(2)->type()->Equals(arrow::boolean()))
  TEST_TRUE(table->schema()->field(3)->type()->Equals(arrow::float64()))
  auto count_out = std::static_pointer_cast<arrow::Int32Array>(table->column(1)->chunk(0));
  TEST_EQUAL(count_out->Value(0), 3)
  TEST_TRUE(count_out->IsNull(1))
  auto terms_out = std::static_pointer_cast<arrow::ListArray>(table->column(4)->chunk(0));
  TEST_EQUAL(terms_out->value_length(0), 2)
  TEST_TRUE(terms_out->IsNull(1))
  auto entries = std::static_pointer_cast<arrow::StructArray>(terms_out->values());
  TEST_STRING_EQUAL(std::static_pointer_cast<arrow::StringArray>(entries->GetFieldByName("accession"))->GetString(1), "MS:2")
  TEST_REAL_SIMILAR(std::static_pointer_cast<arrow::DoubleArray>(entries->GetFieldByName("score"))->Value(0), 2.5)
  TEST_TRUE(entries->GetFieldByName("score")->IsNull(1))
  auto properties = std::static_pointer_cast<arrow::ListArray>(entries->GetFieldByName("properties"));
  TEST_EQUAL(properties->value_length(0), 2)
  TEST_TRUE(properties->IsNull(1))
  auto pairs = std::static_pointer_cast<arrow::StructArray>(properties->values());
  TEST_STRING_EQUAL(std::static_pointer_cast<arrow::StringArray>(pairs->GetFieldByName("key"))->GetString(1), "k2")
  TEST_TRUE(pairs->GetFieldByName("value")->IsNull(1))

  // errors: a null in a non-null column or field, a value of another type, another number of values
  Column null_id = id;
  null_id.null_rows = {false, true};
  TEST_TRUE(ArrowIOHelpers::tableOfColumns({null_id}, 2) == nullptr)
  Column bad = terms;
  bad.struct_lists = {{{Value(), Value(), Value()}}, {}};
  TEST_TRUE(ArrowIOHelpers::tableOfColumns({bad}, 2) == nullptr)
  bad.struct_lists = {{{3, Value(), Value()}}, {}};
  TEST_TRUE(ArrowIOHelpers::tableOfColumns({bad}, 2) == nullptr)
  bad.struct_lists = {{{"MS:1"}}, {}};
  TEST_TRUE(ArrowIOHelpers::tableOfColumns({bad}, 2) == nullptr)
  TEST_EXCEPTION(Exception::IllegalArgument, ArrowIOHelpers::tableOfColumns({id}, 3))
}
END_SECTION

START_SECTION([EXTRA] tableOfColumns - int8 and list of int64 and binary columns built on threads)
{
  using Column = ArrowIOHelpers::ParquetColumn;
  Column small;
  small.name = "small";
  small.type = Column::Type::INT8;
  small.int64_values = {-3, 127};
  Column ids;
  ids.name = "ids";
  ids.type = Column::Type::INT64_LIST;
  ids.int64_lists = {{9000000000LL, 1}, {}};
  ids.null_rows = {false, true};
  Column blob;
  blob.name = "blob";
  blob.type = Column::Type::BINARY;
  blob.utf8_values = {std::string("\0\1\2", 3), ""};
  const auto table = ArrowIOHelpers::tableOfColumns({small, ids, blob}, 2, 4);
  TEST_TRUE(table != nullptr)
  TEST_TRUE(table->schema()->field(0)->type()->Equals(arrow::int8()))
  TEST_TRUE(table->schema()->field(1)->type()->Equals(arrow::list(arrow::int64())))
  TEST_TRUE(table->schema()->field(2)->type()->Equals(arrow::binary()))
  TEST_EQUAL(std::static_pointer_cast<arrow::Int8Array>(table->column(0)->chunk(0))->Value(0), -3)
  auto ids_out = std::static_pointer_cast<arrow::ListArray>(table->column(1)->chunk(0));
  TEST_EQUAL(std::static_pointer_cast<arrow::Int64Array>(ids_out->values())->Value(0), 9000000000LL)
  TEST_TRUE(ids_out->IsNull(1))
  TEST_EQUAL(std::static_pointer_cast<arrow::BinaryArray>(table->column(2)->chunk(0))->GetView(0).size(), 3)
  // int8 is range-checked
  small.int64_values = {128, 0};
  TEST_TRUE(ArrowIOHelpers::tableOfColumns({small}, 2, 4) == nullptr)
  // A UTF8 value must be valid UTF-8 (a BINARY value can hold any bytes).
  Column text;
  text.name = "text";
  text.type = Column::Type::UTF8;
  text.utf8_values = {"ok", std::string("\xff\xfe")};
  TEST_TRUE(ArrowIOHelpers::tableOfColumns({text}, 2, 4) == nullptr)
  Column texts;
  texts.name = "texts";
  texts.type = Column::Type::UTF8_LIST;
  texts.utf8_lists = {{"ok"}, {std::string("\xc3")}};
  TEST_TRUE(ArrowIOHelpers::tableOfColumns({texts}, 2, 4) == nullptr)
  blob.utf8_values = {std::string("\xff\xfe"), ""};
  TEST_TRUE(ArrowIOHelpers::tableOfColumns({blob}, 2, 4) != nullptr)
}
END_SECTION

START_SECTION((std::shared_ptr<arrow::Table> tableOfColumns(const std::shared_ptr<arrow::Schema>& schema, const std::vector<ParquetColumn>& columns, Size rows, int threads)))
{
  using Column = ArrowIOHelpers::ParquetColumn;
  const auto schema = arrow::schema({arrow::field("id", arrow::int64(), false), arrow::field("rt", arrow::float32(), false),
                                     arrow::field("note", arrow::utf8()), arrow::field("scores", arrow::list(arrow::float64()))});
  Column id;
  id.name = "id";
  id.type = Column::Type::INT64;
  id.nullable = false;
  id.int64_values = {1, 2};
  Column rt; // nullable here, unlike the field of the schema
  rt.name = "rt";
  rt.type = Column::Type::FLOAT;
  rt.double_values = {1.5, 0.0};
  rt.null_rows = {false, true};
  Column extra;
  extra.name = "extra";
  extra.type = Column::Type::UTF8;
  extra.utf8_values = {"a", "b"};
  // the fields of the schema in its order (a field without column: null), then the other columns
  const auto table = ArrowIOHelpers::tableOfColumns(schema, {extra, rt, id}, 2, 2);
  TEST_TRUE(table != nullptr)
  TEST_EQUAL(table->num_columns(), 5)
  TEST_STRING_EQUAL(table->field(0)->name(), "id")
  TEST_STRING_EQUAL(table->field(1)->name(), "rt")
  TEST_TRUE(table->field(1)->nullable())
  TEST_TRUE(table->column(1)->chunk(0)->IsNull(1))
  TEST_TRUE(table->field(3)->type()->Equals(arrow::list(arrow::float64())))
  TEST_EQUAL(table->column(2)->null_count(), 2)
  TEST_EQUAL(table->column(3)->null_count(), 2)
  TEST_STRING_EQUAL(table->field(4)->name(), "extra")
  TEST_TRUE(table->schema()->metadata() == nullptr)
  // a non-nullable field without column, a column twice, a null schema
  TEST_EXCEPTION(Exception::IllegalArgument, ArrowIOHelpers::tableOfColumns(schema, {rt}, 2))
  TEST_EXCEPTION(Exception::IllegalArgument, ArrowIOHelpers::tableOfColumns(schema, {id, id, rt}, 2))
  TEST_EXCEPTION(Exception::IllegalArgument, ArrowIOHelpers::tableOfColumns(nullptr, {id}, 2))
  // a column of another type than its field (double for float32, int32 for int64)
  Column rt_double = rt;
  rt_double.type = Column::Type::DOUBLE;
  TEST_EXCEPTION(Exception::IllegalArgument, ArrowIOHelpers::tableOfColumns(schema, {id, rt_double}, 2))
  Column id_int32 = id;
  id_int32.type = Column::Type::INT32;
  TEST_EXCEPTION(Exception::IllegalArgument, ArrowIOHelpers::tableOfColumns(schema, {id_int32, rt}, 2))
  // a nested field may differ in nullability only: list<struct<label: utf8 not null, intensity: float32>>
  const auto with_list = arrow::schema({arrow::field("intensities", arrow::list(arrow::struct_(
    {arrow::field("label", arrow::utf8(), false), arrow::field("intensity", arrow::float32(), false)})))});
  Column intensities;
  intensities.name = "intensities";
  intensities.type = Column::Type::STRUCT_LIST;
  intensities.struct_fields = {{"label", Column::Type::UTF8, false}, {"intensity", Column::Type::FLOAT, true}};
  intensities.struct_lists = {{{"LFQ", Column::StructValue()}}, {}};
  TEST_TRUE(ArrowIOHelpers::tableOfColumns(with_list, {intensities}, 2) != nullptr)
  Column renamed = intensities; // a struct field of another name
  renamed.struct_fields[1].name = "area";
  TEST_EXCEPTION(Exception::IllegalArgument, ArrowIOHelpers::tableOfColumns(with_list, {renamed}, 2))

  // a null struct whose field is non-nullable (as QPX's peptide_counts): written to Parquet
  const auto with_struct = arrow::schema({arrow::field("id", arrow::int64(), false),
                                          arrow::field("counts", arrow::struct_({arrow::field("n", arrow::int32(), false)}))});
  const auto struct_table = ArrowIOHelpers::tableOfColumns(with_struct, {id}, 2);
  TEST_TRUE(struct_table != nullptr)
  TEST_EQUAL(struct_table->column(1)->null_count(), 2)
  std::string struct_file;
  NEW_TMP_FILE(struct_file)
  TEST_TRUE(ArrowIOHelpers::writeTableToParquet(struct_table, struct_file))
}
END_SECTION

START_SECTION((std::shared_ptr<const arrow::KeyValueMetadata> keyValueMetadata(const std::vector<std::pair<std::string, std::string>>& keys)))
{
  const auto metadata = ArrowIOHelpers::keyValueMetadata({{"b", "2"}, {"a", "1"}});
  TEST_EQUAL(metadata->size(), 2)
  TEST_STRING_EQUAL(metadata->key(0), "b")
  TEST_STRING_EQUAL(metadata->value(1), "1")
}
END_SECTION

START_SECTION([EXTRA] ParquetColumnReader - the columns of a file written with tableOfColumns and ParquetTableStream)
{
  using Column = ArrowIOHelpers::ParquetColumn;
  using ArrowIOHelpers::ParquetColumnReader;
  const auto column = [](const std::string& name, Column::Type type)
  {
    Column c;
    c.name = name;
    c.type = type;
    return c;
  };
  // rows 3i, 3i + 1, 3i + 2 of two tables, a row group each
  const auto rows = [&](int first)
  {
    auto i8 = column("i8", Column::Type::INT8);
    auto i16 = column("i16", Column::Type::INT16);
    auto i32 = column("i32", Column::Type::INT32);
    auto i64 = column("i64", Column::Type::INT64);
    auto flag = column("flag", Column::Type::BOOL);
    auto f32 = column("f32", Column::Type::FLOAT);
    auto f64 = column("f64", Column::Type::DOUBLE);
    auto text = column("text", Column::Type::UTF8);
    auto blob = column("blob", Column::Type::BINARY);
    auto texts = column("texts", Column::Type::UTF8_LIST);
    auto other = column("other", Column::Type::INT32_LIST);
    for (int r = first; r < first + 3; ++r)
    {
      i8.int64_values.push_back(-r);
      i16.int64_values.push_back(1000 + r);
      i32.int64_values.push_back(100000 + r);
      i64.int64_values.push_back(9000000000LL + r);
      flag.int64_values.push_back(r % 2);
      f32.double_values.push_back(r + 0.5);
      f64.double_values.push_back(r + 0.25);
      text.utf8_values.push_back("t" + std::to_string(r));
      blob.utf8_values.push_back(std::string("\0x", 2));
      texts.utf8_lists.push_back(std::vector<std::string>(static_cast<size_t>(r % 3), "p" + std::to_string(r)));
      other.int32_lists.push_back({r});
    }
    // the middle row of each table is null in the nullable columns
    for (Column* c : {&i16, &f64, &text, &texts}) c->null_rows = {false, true, false};
    return ArrowIOHelpers::tableOfColumns({i8, i16, i32, i64, flag, f32, f64, text, blob, texts, other}, 3);
  };
  std::string file;
  NEW_TMP_FILE(file)
  {
    ParquetWriteConfig config;
    config.row_group_size = 3;
    ArrowIOHelpers::ParquetTableStream stream(file, config, ArrowIOHelpers::keyValueMetadata({{"producer", "test"}}));
    TEST_TRUE(stream.append(rows(0)))
    TEST_TRUE(stream.append(rows(3)))
    TEST_TRUE(stream.close())
  }
  ParquetColumnReader reader(file);
  TEST_EQUAL(reader.rowGroups(), 2)
  TEST_EQUAL(reader.rows(), 6)
  TEST_STRING_EQUAL(reader.metadata().at("producer"), "test")
  const auto& fields = reader.fields();
  TEST_EQUAL(fields.size(), 11)
  TEST_TRUE(fields[0].type == Column::Type::INT8)
  TEST_TRUE(fields[9].type == Column::Type::UTF8_LIST)
  TEST_FALSE(fields[10].type.has_value()) // list<int32>: not read
  TEST_EQUAL(*reader.fieldIndex("text"), 7)
  TEST_FALSE(reader.fieldIndex("missing").has_value())

  const auto values = reader.readRowGroup(1, {7, 0, 1, 2, 3, 4, 5, 6, 8, 9, 7});
  TEST_EQUAL(values.size(), 11)
  TEST_STRING_EQUAL(values[0].name, "text")
  TEST_STRING_EQUAL(std::string(values[0].string(0)), "t3")
  TEST_TRUE(values[0].isNull(1))
  TEST_EQUAL(values[0].string(1).size(), 0)
  TEST_STRING_EQUAL(std::string(values[0].string(2)), "t5")
  TEST_STRING_EQUAL(std::string(values[10].string(2)), "t5") // a column requested twice
  TEST_EQUAL(values[1].int64_values[2], -5)
  TEST_TRUE(values[2].isNull(1))
  TEST_EQUAL(values[2].int64_values[1], 0)
  TEST_EQUAL(values[2].int64_values[2], 1005)
  TEST_EQUAL(values[3].int64_values[0], 100003)
  TEST_EQUAL(values[4].int64_values[1], 9000000004LL)
  TEST_EQUAL(values[5].int64_values[0], 1)
  TEST_FALSE(values[5].isNull(0))
  TEST_REAL_SIMILAR(values[6].double_values[2], 5.5)
  TEST_TRUE(values[7].isNull(1))
  TEST_REAL_SIMILAR(values[7].double_values[0], 3.25)
  TEST_EQUAL(values[8].string(0).size(), 2)
  TEST_EQUAL(values[8].string(0)[0], '\0')
  // list rows 3 (no element), 4 (null), 5 (two elements)
  const auto& lists = values[9];
  TEST_TRUE(lists.list_offsets == (std::vector<Int64>{0, 0, 0, 2}))
  TEST_TRUE(lists.isNull(1))
  TEST_STRING_EQUAL(std::string(lists.string(1)), "p5")

  // errors: a missing file, a file that is not Parquet, a column or row group out of range, a type not read
  TEST_EXCEPTION(Exception::FileNotFound, ParquetColumnReader{file + ".missing"})
  std::string text_file;
  NEW_TMP_FILE(text_file)
  {
    std::ofstream out(text_file);
    out << "not a Parquet file";
  }
  TEST_EXCEPTION(Exception::FileNotReadable, ParquetColumnReader{text_file})
  TEST_EXCEPTION(Exception::IndexOverflow, reader.readRowGroup(2, {0}))
  TEST_EXCEPTION(Exception::IndexOverflow, reader.readRowGroup(0, {11}))
  TEST_EXCEPTION(Exception::IllegalArgument, reader.readRowGroup(0, {10}))

  // the same row group in batches of 2 rows: the rows of readRowGroup(1, ...) in two batches
  std::vector<Size> batch_sizes;
  std::vector<std::string> batch_texts;
  std::vector<Int64> batch_i8;
  reader.readRowGroup(1, {7, 0, 7}, 2, [&](std::vector<ArrowIOHelpers::ParquetColumnValues>& batch)
  {
    TEST_EQUAL(batch.size(), 3)
    batch_sizes.push_back(batch[1].int64_values.size());
    for (Size r = 0; r < batch[1].int64_values.size(); ++r)
    {
      batch_texts.push_back(batch[0].isNull(r) ? "null" : std::string(batch[0].string(r)));
      batch_i8.push_back(batch[1].int64_values[r]);
    }
    TEST_TRUE(batch[2].string_offsets == batch[0].string_offsets)
  });
  TEST_TRUE(batch_sizes == (std::vector<Size>{2, 1}))
  TEST_TRUE(batch_texts == (std::vector<std::string>{"t3", "null", "t5"}))
  TEST_TRUE(batch_i8 == (std::vector<Int64>{-3, -4, -5}))
  const auto ignore = [](std::vector<ArrowIOHelpers::ParquetColumnValues>&) {};
  TEST_EXCEPTION(Exception::IllegalArgument, reader.readRowGroup(0, {0}, 0, ignore))
  TEST_EXCEPTION(Exception::IndexOverflow, reader.readRowGroup(2, {0}, 2, ignore))
  TEST_EXCEPTION(Exception::IllegalArgument, reader.readRowGroup(0, {10}, 2, ignore))

  // A batch size larger than int64_t holds reads the group in one batch.
  Size max_batches = 0;
  reader.readRowGroup(1, {0}, std::numeric_limits<Size>::max(), [&](std::vector<ArrowIOHelpers::ParquetColumnValues>& batch)
  {
    ++max_batches;
    TEST_EQUAL(batch[0].int64_values.size(), 3)
  });
  TEST_EQUAL(max_batches, 1)

  // No columns: one call per batch of at most batch_rows rows (3 rows: 2 + 1, or 1 + 1 + 1), each without values.
  for (const auto& [rows_per_batch, calls] : std::vector<std::pair<Size, Size>>{{2, 2}, {1, 3}})
  {
    Size empty_batches = 0;
    reader.readRowGroup(1, {}, rows_per_batch, [&](std::vector<ArrowIOHelpers::ParquetColumnValues>& batch)
    {
      ++empty_batches;
      TEST_EQUAL(batch.size(), 0)
    });
    TEST_EQUAL(empty_batches, calls)
  }

  // In a batch: a whole row group read is accepted, a batched read of the same reader is not.
  bool nested_rejected = false;
  reader.readRowGroup(1, {0}, 2, [&](std::vector<ArrowIOHelpers::ParquetColumnValues>&)
  {
    TEST_EQUAL(reader.readRowGroup(0, {0}).size(), 1)
    try { reader.readRowGroup(0, {0}, 1, ignore); }
    catch (const Exception::IllegalArgument&) { nested_rejected = true; }
  });
  TEST_TRUE(nested_rejected)
  // After the batched read, the next one is accepted again.
  reader.readRowGroup(0, {0}, 1, ignore);
}
END_SECTION

START_SECTION((std::string metaValueString(const DataValue& value)))
{
  // doubles in their shortest form that reads back as the same double
  TEST_STRING_EQUAL(ArrowIOHelpers::metaValueString(DataValue(-3.6414734172058556)), "-3.6414734172058556")
  TEST_STRING_EQUAL(ArrowIOHelpers::metaValueString(DataValue(0.30000000000000004)), "0.30000000000000004")
  TEST_STRING_EQUAL(ArrowIOHelpers::metaValueString(DataValue(0.5)), "0.5")
  TEST_STRING_EQUAL(ArrowIOHelpers::metaValueString(DataValue(1e-300)), "1e-300")
  TEST_STRING_EQUAL(ArrowIOHelpers::metaValueString(DataValue(std::numeric_limits<double>::quiet_NaN())), "NaN")
  TEST_STRING_EQUAL(ArrowIOHelpers::metaValueString(DataValue(-std::numeric_limits<double>::infinity())), "-inf")
  for (double d : {-3.6414734172058556, 0.30000000000000004, 7.3296492739417545, 0.012345678901234567, 1234.5678901234567, 2.5e20})
  {
    TEST_EQUAL(StringUtils::toDouble(ArrowIOHelpers::metaValueString(DataValue(d))) == d, true)
  }
  // lists in the format of DataValue::toString()
  TEST_STRING_EQUAL(ArrowIOHelpers::metaValueString(DataValue(DoubleList{0.30000000000000004, -1.0, 2.5})), "[0.30000000000000004, -1, 2.5]")
  TEST_STRING_EQUAL(ArrowIOHelpers::metaValueString(DataValue(DoubleList{})), "[]")
  // everything else as DataValue::toString()
  for (const DataValue& v : {DataValue(42), DataValue("text"), DataValue(IntList{1, 2}), DataValue(StringList{"a", "b"})})
  {
    TEST_STRING_EQUAL(ArrowIOHelpers::metaValueString(v), v.toString())
  }
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
END_TEST
