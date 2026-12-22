// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Clemens Groepl, Marc Sturm $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/DATASTRUCTURES/DataValue.h>
#include <OpenMS/TestFileValidation.h>
#include <OpenMS/test_config.h>

///////////////////////////
#include <OpenMS/FORMAT/ConsensusXMLFile.h>
#include <OpenMS/METADATA/ID/IdentificationDataConverter.h>
#include <OpenMS/SYSTEM/File.h>
#include <OpenMS/METADATA/PeptideEvidence.h>
#include <OpenMS/METADATA/ProteinHit.h>
#include <OpenMS/SYSTEM/SystemSettings.h>
#include <iterator>
///////////////////////////

#include <OpenMS/KERNEL/StandardTypes.h>
#include <OpenMS/KERNEL/ConsensusMap.h>
#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/FORMAT/TextFile.h>
#include <OpenMS/METADATA/ProteinIdentification.h>
#include <OpenMS/KERNEL/MSExperiment.h>

#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/CHEMISTRY/EmpiricalFormula.h>
#include <OpenMS/CHEMISTRY/ModificationsDB.h>
#include <OpenMS/CHEMISTRY/ResidueModification.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/DATASTRUCTURES/DateTime.h>
#include <OpenMS/METADATA/ID/IdentificationData.h>
#include <fstream>
#include <sstream>
#include <OpenMS/KERNEL/FeatureHandle.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>

using namespace OpenMS;
using namespace std;


DRange<1> makeRange(double a, double b)
{
  DPosition<1> pa(a), pb(b);
  return DRange<1>(pa, pb);
}

namespace
{
  // registers a tool-defined modification; ModificationsDB is process-wide, so every section uses its own name
  const ResidueModification* defineMod4b(const std::string& id, char origin, const std::string& formula)
  {
    ResidueModification d;
    d.setId(id);
    d.setOrigin(origin);
    d.setTermSpecificity(ResidueModification::ANYWHERE);
    d.setFullId();
    d.setDiffFormula(EmpiricalFormula(formula));
    d.setDiffMonoMass(EmpiricalFormula(formula).getMonoWeight());
    return ModificationsDB::getInstance()->registerDefinition(d);
  }

  // a definition record for a name that is NOT registered in this process
  std::string freshRecord4b(const std::string& id, char origin, const std::string& formula)
  {
    ResidueModification d;
    d.setId(id);
    d.setOrigin(origin);
    d.setTermSpecificity(ResidueModification::ANYWHERE);
    d.setFullId();
    d.setDiffFormula(EmpiricalFormula(formula));
    d.setDiffMonoMass(EmpiricalFormula(formula).getMonoWeight());
    return d.toDefinitionString();
  }

  std::string slurp4b(const std::string& path)
  {
    std::ifstream in(path);
    std::stringstream ss;
    ss << in.rdbuf();
    return ss.str();
  }

  // UTF-8 text from a u8"" literal (keeps this source ASCII-only)
  std::string utf8NonAscii(const char8_t* s)
  {
    return std::string(reinterpret_cast<const char*>(s));
  }

  bool fileContains4b(const std::string& path, const std::string& needle)
  {
    return slurp4b(path).find(needle) != std::string::npos;
  }

  // first occurrence only; returns false when @p from is absent
  bool replaceInFile4b(const std::string& path, const std::string& from, const std::string& to)
  {
    std::string s = slurp4b(path);
    const std::size_t pos = s.find(from);
    if (pos == std::string::npos) return false;
    s.replace(pos, from.size(), to);
    std::ofstream out(path);
    out << s;
    return true;
  }
}

START_TEST(ConsensusXMLFile, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

ConsensusXMLFile * ptr = nullptr;
ConsensusXMLFile* nullPointer = nullptr;
START_SECTION((ConsensusXMLFile()))
ptr = new ConsensusXMLFile();
TEST_NOT_EQUAL(ptr, nullPointer)
END_SECTION

START_SECTION((~ConsensusXMLFile()))
delete ptr;
END_SECTION

TOLERANCE_ABSOLUTE(0.01)

START_SECTION(const PeakFileOptions& getOptions() const)
ConsensusXMLFile file;
TEST_EQUAL(file.getOptions().hasMSLevels(), false)
END_SECTION

START_SECTION(PeakFileOptions& getOptions())
ConsensusXMLFile file;
file.getOptions().addMSLevel(1);
TEST_EQUAL(file.getOptions().hasMSLevels(), true);
END_SECTION

START_SECTION((void load(const std::string &filename, ConsensusMap & map)))
ConsensusMap map;
ConsensusXMLFile file;
file.load(OPENMS_GET_TEST_DATA_PATH("ConsensusXMLFile_1.consensusXML"), map);

//test DocumentIdentifier addition
TEST_STRING_EQUAL(map.getLoadedFilePath(), OPENMS_GET_TEST_DATA_PATH("ConsensusXMLFile_1.consensusXML"));
TEST_STRING_EQUAL(FileTypes::typeToName(map.getLoadedFileType()), "consensusXML");

//meta data
TEST_EQUAL(map.getIdentifier(), "lsid")
TEST_EQUAL(map.getExperimentType() == "label-free", true)
TEST_EQUAL(map.getMetaValue("name1") == DataValue("value1"), true)
TEST_EQUAL(map.getMetaValue("name2") == DataValue(2), true)
//file descriptions
TEST_EQUAL(map.getColumnHeaders()[0].filename == "data/MapAlignmentFeatureMap1.xml", true)
TEST_EQUAL(map.getColumnHeaders()[0].label, "label")
TEST_EQUAL(map.getColumnHeaders()[0].size, 144)
TEST_EQUAL(map.getColumnHeaders()[0].getMetaValue("name3") == DataValue("value3"), true)
TEST_EQUAL(map.getColumnHeaders()[0].getMetaValue("name4") == DataValue(4), true)
TEST_STRING_EQUAL(map.getColumnHeaders()[1].filename, "data/MapAlignmentFeatureMap2.xml")
TEST_EQUAL(map.getColumnHeaders()[1].label, "")
TEST_EQUAL(map.getColumnHeaders()[1].size, 0)
TEST_EQUAL(map.getColumnHeaders()[1].getMetaValue("name5") == DataValue("value5"), true)
TEST_EQUAL(map.getColumnHeaders()[1].getMetaValue("name6") == DataValue(6.0), true)
//data processing
TEST_EQUAL(map.getDataProcessing().size(), 2)
TEST_STRING_EQUAL(map.getDataProcessing()[0].getSoftware().getName(), "Software1")
TEST_STRING_EQUAL(map.getDataProcessing()[0].getSoftware().getVersion(), "0.91a")
TEST_EQUAL(map.getDataProcessing()[0].getProcessingActions().size(), 1)
TEST_EQUAL(map.getDataProcessing()[0].getProcessingActions().count(DataProcessing::DEISOTOPING), 1)
TEST_STRING_EQUAL(map.getDataProcessing()[0].getMetaValue("name"), "dataProcessing")
TEST_STRING_EQUAL(map.getDataProcessing()[1].getSoftware().getName(), "Software2")
TEST_STRING_EQUAL(map.getDataProcessing()[1].getSoftware().getVersion(), "0.92a")
TEST_EQUAL(map.getDataProcessing()[1].getProcessingActions().size(), 2)
TEST_EQUAL(map.getDataProcessing()[1].getProcessingActions().count(DataProcessing::SMOOTHING), 1)
TEST_EQUAL(map.getDataProcessing()[1].getProcessingActions().count(DataProcessing::BASELINE_REDUCTION), 1)
//protein identifications
// the identifications (loaded as identification data) as peptide and protein identifications
const MapPeptideIdentifications ids = IdentificationDataConverter::exportMapIdentifications(map);
TEST_EQUAL(ids.proteins.size(), 2)
TEST_EQUAL(ids.proteins[0].getHits().size(), 2)
TEST_EQUAL(ids.proteins[0].getHits()[0].getSequence(), "ABCDEFG")
TEST_EQUAL(ids.proteins[0].getHits()[1].getSequence(), "HIJKLMN")
TEST_EQUAL(ids.proteins[1].getHits().size(), 1)
TEST_EQUAL(ids.proteins[1].getHits()[0].getSequence(), "OPQREST")
//peptide identifications
TEST_EQUAL(ids.at({0}).size(), 2)
TEST_EQUAL(ids.at({0})[0].getHits().size(), 1)
TEST_EQUAL(ids.at({0})[0].getHits()[0].getSequence(), AASequence::fromString("A"))
TEST_EQUAL(ids.at({0})[1].getHits().size(), 2)
TEST_EQUAL(ids.at({0})[1].getHits()[0].getSequence(), AASequence::fromString("C"))
TEST_EQUAL(ids.at({0})[1].getHits()[1].getSequence(), AASequence::fromString("D"))
TEST_EQUAL(ids.at({1}).size(), 1)
TEST_EQUAL(ids.at({1})[0].getHits().size(), 1)
TEST_EQUAL(ids.at({1})[0].getHits()[0].getSequence(),AASequence::fromString( "E"))
//unassigned peptide identifications
TEST_EQUAL(ids.unassigned.size(), 2)
TEST_EQUAL(ids.unassigned[0].getHits().size(), 1)
TEST_EQUAL(ids.unassigned[0].getHits()[0].getSequence(), AASequence::fromString("F"))
TEST_EQUAL(ids.unassigned[1].getHits().size(), 2)
TEST_EQUAL(ids.unassigned[1].getHits()[0].getSequence(), AASequence::fromString("G"))
TEST_EQUAL(ids.unassigned[1].getHits()[1].getSequence(), AASequence::fromString("H"))

//features
TEST_EQUAL(map.size(), 6)
ConsensusFeature cons_feature = map[0];
TEST_REAL_SIMILAR(cons_feature.getRT(), 1273.27)
TEST_REAL_SIMILAR(cons_feature.getMZ(), 904.47)
TEST_REAL_SIMILAR(cons_feature.getIntensity(), 3.12539e+07)
TEST_REAL_SIMILAR(cons_feature.getPositionRange().minPosition()[0], 1273.27)
TEST_REAL_SIMILAR(cons_feature.getPositionRange().maxPosition()[0], 1273.27)
TEST_REAL_SIMILAR(cons_feature.getPositionRange().minPosition()[1], 904.47)
TEST_REAL_SIMILAR(cons_feature.getPositionRange().maxPosition()[1], 904.47)
TEST_REAL_SIMILAR(cons_feature.getIntensityRange().minPosition()[0], 3.12539e+07)
TEST_REAL_SIMILAR(cons_feature.getIntensityRange().maxPosition()[0], 3.12539e+07)
TEST_REAL_SIMILAR(cons_feature.getQuality(), 1.1)
TEST_EQUAL(cons_feature.getMetaValue("peptide_id") == DataValue("RefSeq:NC_1234"), true)
ConsensusFeature::HandleSetType::const_iterator it = cons_feature.begin();
TEST_REAL_SIMILAR(it->getIntensity(), 3.12539e+07)

cons_feature = map[5];
TEST_REAL_SIMILAR(cons_feature.getRT(), 1194.82)
TEST_REAL_SIMILAR(cons_feature.getMZ(), 777.101)
TEST_REAL_SIMILAR(cons_feature.getIntensity(), 1.78215e+07)
TEST_REAL_SIMILAR(cons_feature.getPositionRange().minPosition()[0], 1194.82)
TEST_REAL_SIMILAR(cons_feature.getPositionRange().maxPosition()[0], 1194.82)
TEST_REAL_SIMILAR(cons_feature.getPositionRange().minPosition()[1], 777.101)
TEST_REAL_SIMILAR(cons_feature.getPositionRange().maxPosition()[1], 777.101)
TEST_REAL_SIMILAR(cons_feature.getIntensityRange().minPosition()[0], 1.78215e+07)
TEST_REAL_SIMILAR(cons_feature.getIntensityRange().maxPosition()[0], 1.78215e+07)
TEST_REAL_SIMILAR(cons_feature.getQuality(), 0.0)
it = cons_feature.begin();
TEST_REAL_SIMILAR(it->getIntensity(), 1.78215e+07)
++ it;
TEST_REAL_SIMILAR(it->getIntensity(), 1.78215e+07)

// test meta values:
TEST_EQUAL(map[0].getMetaValue("myIntList") == ListUtils::create<Int>("1,10,12"), true);
TEST_EQUAL(map[0].getMetaValue("myDoubleList") == ListUtils::create<double>("1.111,10.999,12.45"), true);
std::cout << "list: " << map[0].getMetaValue("myStringList") << "\n";
TEST_EQUAL(map[0].getMetaValue("myStringList") == ListUtils::create<std::string>("myABC1,Stuff,12"), true);
TEST_EQUAL(map[4].getMetaValue("myDoubleList") == ListUtils::create<double>("6.442"), true);

//PeakFileOptions tests

file.getOptions().setRTRange(makeRange(815, 818));
file.load(OPENMS_GET_TEST_DATA_PATH("ConsensusXMLFile_2_options.consensusXML"), map);
TEST_EQUAL(map.size(), 1)
TEST_REAL_SIMILAR(map[0].getRT(), 817.266)

file.getOptions() = PeakFileOptions();
file.getOptions().setMZRange(makeRange(944, 945));
file.load(OPENMS_GET_TEST_DATA_PATH("ConsensusXMLFile_2_options.consensusXML"), map);
TEST_EQUAL(map.size(), 1)
TEST_REAL_SIMILAR(map[0].getMZ(), 944.96)

file.getOptions() = PeakFileOptions();
file.getOptions().setIntensityRange(makeRange(15000, 24000));
file.load(OPENMS_GET_TEST_DATA_PATH("ConsensusXMLFile_2_options.consensusXML"), map);
TEST_EQUAL(map.size(), 1)
TEST_REAL_SIMILAR(map[0].getIntensity(), 23000.238)

END_SECTION

START_SECTION((void store(const std::string &filename, const ConsensusMap &consensus_map)))
  std::string tmp_filename;
  NEW_TMP_FILE(tmp_filename);

  ConsensusMap map;
  ConsensusXMLFile f;

  f.load(OPENMS_GET_TEST_DATA_PATH("ConsensusXMLFile_1.consensusXML"), map);

  // protein runs with the same identifier cannot be the identifications of a map
  {
    ConsensusMap duplicate = map;
    MapPeptideIdentifications ids = IdentificationDataConverter::exportMapIdentifications(map);
    ids.proteins.push_back(ids.proteins[0]);
    TEST_EXCEPTION(Exception::InvalidParameter, IdentificationDataConverter::importMapIdentifications(duplicate, ids))
  }

  f.store(tmp_filename, map);
  WHITELIST("?xml-stylesheet")
  TEST_FILE_SIMILAR(OPENMS_GET_TEST_DATA_PATH("ConsensusXMLFile_1.consensusXML"), tmp_filename)


END_SECTION

START_SECTION([EXTRA](bool isValid(const std::string &filename)))
  ConsensusXMLFile f;
  TEST_EQUAL(f.isValid(OPENMS_GET_TEST_DATA_PATH("ConsensusXMLFile_1.consensusXML"), std::cerr), true);
  TEST_EQUAL(f.isValid(OPENMS_GET_TEST_DATA_PATH("ConsensusXMLFile_2_options.consensusXML"), std::cerr), true);

  //test if written empty file
  // - this is invalid, so it is not tested :)

  //test if written full file is valid
  ConsensusMap m;
  std::string tmp_filename;
  NEW_TMP_FILE(tmp_filename);
  f.load(OPENMS_GET_TEST_DATA_PATH("ConsensusXMLFile_1.consensusXML"), m);
  f.store(tmp_filename, m);
  TEST_EQUAL(f.isValid(tmp_filename, std::cerr), true);
END_SECTION

START_SECTION([EXTRA] Compressed file writing - gzip round-trip)
  ConsensusXMLFile f;
  ConsensusMap map;
  f.load(OPENMS_GET_TEST_DATA_PATH("ConsensusXMLFile_1.consensusXML"), map);

  // Store as gzip-compressed file
  std::string tmp_gz;
  NEW_TMP_FILE(tmp_gz);
  tmp_gz += ".gz";
  f.store(tmp_gz, map);

  // Load back from compressed file
  ConsensusMap map_gz;
  f.load(tmp_gz, map_gz);

  // Verify round-trip integrity
  TEST_EQUAL(map_gz.size(), map.size())
  TEST_EQUAL(map_gz.getColumnHeaders().size(), map.getColumnHeaders().size())
END_SECTION

START_SECTION([EXTRA] Compressed file writing - bzip2 round-trip)
  ConsensusXMLFile f;
  ConsensusMap map;
  f.load(OPENMS_GET_TEST_DATA_PATH("ConsensusXMLFile_1.consensusXML"), map);

  // Store as bzip2-compressed file
  std::string tmp_bz2;
  NEW_TMP_FILE(tmp_bz2);
  tmp_bz2 += ".bz2";
  f.store(tmp_bz2, map);

  // Load back from compressed file
  ConsensusMap map_bz2;
  f.load(tmp_bz2, map_bz2);

  // Verify round-trip integrity
  TEST_EQUAL(map_bz2.size(), map.size())
  TEST_EQUAL(map_bz2.getColumnHeaders().size(), map.getColumnHeaders().size())
END_SECTION

START_SECTION([EXTRA] Protein group quantities round-trip)
{
  ConsensusXMLFile f;
  ConsensusMap map;
  f.load(OPENMS_GET_TEST_DATA_PATH("ConsensusXMLFile_1.consensusXML"), map);

  // attach quantities the way PeptideAndProteinQuant::annotateQuantificationsToProteins() does (to the protein run
  // of the identifications, edited as peptide and protein identifications)
  MapPeptideIdentifications ids = IdentificationDataConverter::exportMapIdentifications(map);
  ProteinIdentification& prot = ids.proteins[0];
  ProteinIdentification::ProteinGroup group;
  for (const ProteinHit& hit : prot.getHits()) { group.accessions.push_back(hit.getAccession()); }
  TEST_NOT_EQUAL(group.accessions.size(), 0)
  group.probability = 0.75;

  group.getFloatDataArrays().resize(4);
  group.getStringDataArrays().resize(2);
  group.getIntegerDataArrays().resize(4);
  group.getFloatDataArrays()[0].setName("psm_count");
  group.getFloatDataArrays()[1].setName("distinct_peptides");
  group.getFloatDataArrays()[2].setName("file_channel_level_abundance");
  group.getFloatDataArrays()[2].assign({10.0f, 20.0f, 30.0f, 40.0f});
  group.getFloatDataArrays()[3].setName("fraction_group_level_abundance");
  group.getFloatDataArrays()[3].assign({1.5f, 2.5f});
  group.getStringDataArrays()[0].setName("file_channel_level_filename");
  group.getStringDataArrays()[0].assign({"fileA", "fileA", "fileB", "fileB"});
  group.getStringDataArrays()[1].setName("file_level_filename");
  group.getIntegerDataArrays()[0].setName("file_channel_level_channel");
  group.getIntegerDataArrays()[0].assign({1, 2, 1, 2});
  group.getIntegerDataArrays()[1].setName("file_level_psm_count");
  group.getIntegerDataArrays()[2].setName("fraction_group_level_fraction_group");
  group.getIntegerDataArrays()[2].assign({1, 2});
  group.getIntegerDataArrays()[3].setName("fraction_group_level_label");
  group.getIntegerDataArrays()[3].assign({1, 1});

  prot.insertIndistinguishableProteins(group);
  IdentificationDataConverter::importMapIdentifications(map, ids);

  std::string tmp_filename;
  NEW_TMP_FILE(tmp_filename);
  f.store(tmp_filename, map);

  ConsensusMap loaded;
  f.load(tmp_filename, loaded);
  const MapPeptideIdentifications loaded_ids = IdentificationDataConverter::exportMapIdentifications(loaded);

  TEST_EQUAL(loaded_ids.proteins[0].getIndistinguishableProteins().size(), 1)
  const ProteinIdentification::ProteinGroup& rt = loaded_ids.proteins[0].getIndistinguishableProteins()[0];

  // The assay-only layout is restored without inventing a legacy sample array.
  TEST_EQUAL(rt.getFloatDataArrays().size(), 4)
  TEST_EQUAL(rt.getStringDataArrays().size(), 2)
  TEST_EQUAL(rt.getIntegerDataArrays().size(), 4)
  TEST_EQUAL(rt.getFloatDataArrays()[2].getName(), "file_channel_level_abundance")
  TEST_EQUAL(rt.getFloatDataArrays()[3].getName(), "fraction_group_level_abundance")
  TEST_EQUAL(rt.getStringDataArrays()[0].getName(), "file_channel_level_filename")
  TEST_EQUAL(rt.getIntegerDataArrays()[0].getName(), "file_channel_level_channel")

  TEST_EQUAL(rt.getFloatDataArrays()[2].size(), 4)
  TEST_REAL_SIMILAR(rt.getFloatDataArrays()[2][0], 10.0)
  TEST_REAL_SIMILAR(rt.getFloatDataArrays()[2][3], 40.0)
  TEST_EQUAL(rt.getFloatDataArrays()[3].size(), 2)
  TEST_REAL_SIMILAR(rt.getFloatDataArrays()[3][0], 1.5)
  TEST_REAL_SIMILAR(rt.getFloatDataArrays()[3][1], 2.5)
  TEST_EQUAL(rt.getStringDataArrays()[0].size(), 4)
  TEST_EQUAL(rt.getStringDataArrays()[0][0], "fileA")
  TEST_EQUAL(rt.getStringDataArrays()[0][3], "fileB")
  TEST_EQUAL(rt.getIntegerDataArrays()[0].size(), 4)
  TEST_EQUAL(rt.getIntegerDataArrays()[0][0], 1)
  TEST_EQUAL(rt.getIntegerDataArrays()[0][3], 2)

  // All-zero count arrays are not written and no longer borrow a length from sample abundances.
  TEST_TRUE(rt.getFloatDataArrays()[0].empty())
  TEST_TRUE(rt.getFloatDataArrays()[1].empty())

  // no leftovers of the encoding on the ProteinIdentification
  std::vector<std::string> keys;
  loaded_ids.proteins[0].getKeys(keys);
  for (const std::string& key : keys)
  {
    TEST_FALSE(StringUtils::hasSubstring(key, "_abundances"))
    TEST_FALSE(StringUtils::hasSubstring(key, "_quantified_proteins"))
  }

  // and the file is still schema-valid
  TEST_TRUE(f.isValid(tmp_filename, std::cerr))

  // storing again must be stable
  std::string tmp_filename2;
  NEW_TMP_FILE(tmp_filename2);
  f.store(tmp_filename2, loaded);
  ConsensusMap loaded2;
  f.load(tmp_filename2, loaded2);
  TEST_TRUE(IdentificationDataConverter::exportMapIdentifications(loaded2).proteins[0].getIndistinguishableProteins()[0] == rt)
}
END_SECTION

START_SECTION([EXTRA] Quantities whose owner no longer matches the group are discarded)
{
  // Each quantified group records which proteins its quantities were computed for, so that a tool
  // which filters or renumbers groups without knowing about the quantity params cannot cause them to
  // be silently adopted by a different protein.
  //
  // The recorded value must be ACCESSIONS. The obvious alternative - the "PH_<n>" references the group
  // itself is stored with - does not work: those are positional indices into the protein hit list,
  // reassigned on every store, so dropping a leading hit shifts the PH_ numbers and the group indices
  // by the same amount and a stale entry still compares equal.
  ConsensusXMLFile f;
  ConsensusMap map;
  f.load(OPENMS_GET_TEST_DATA_PATH("ConsensusXMLFile_1.consensusXML"), map);

  MapPeptideIdentifications ids = IdentificationDataConverter::exportMapIdentifications(map);
  ProteinIdentification& prot = ids.proteins[0];
  TEST_EQUAL(prot.getHits().size(), 2)
  const std::string quantified_accession = prot.getHits()[0].getAccession();

  ProteinIdentification::ProteinGroup g;
  g.accessions.push_back(quantified_accession);
  g.probability = 0.9;
  g.getFloatDataArrays().resize(1);
  g.getFloatDataArrays()[0].setName("abundances");
  g.getFloatDataArrays()[0].assign({11.0f, 22.0f});
  prot.insertIndistinguishableProteins(g);
  IdentificationDataConverter::importMapIdentifications(map, ids);

  std::string tmp_filename;
  NEW_TMP_FILE(tmp_filename);
  f.store(tmp_filename, map);

  // the ownership record holds the accession, not a positional PH_ reference
  TextFile stored;
  stored.load(tmp_filename);
  std::string guard_line;
  for (const std::string& line : stored)
  {
    if (StringUtils::hasSubstring(line, "_quantified_proteins")) { guard_line = line; }
  }
  TEST_EQUAL(guard_line.empty(), false)
  TEST_EQUAL(StringUtils::hasSubstring(guard_line, quantified_accession), true)
  TEST_EQUAL(StringUtils::hasSubstring(guard_line, "PH_"), false)

  // rewrite it to name a different protein, as a renumbering would effectively do
  TextFile rewritten;
  for (const std::string& line : stored)
  {
    std::string out = line;
    if (StringUtils::hasSubstring(out, "_quantified_proteins"))
    {
      StringUtils::substitute(out, quantified_accession, "SOME_OTHER_PROTEIN");
    }
    rewritten.addLine(out);
  }
  std::string tampered;
  NEW_TMP_FILE(tampered);
  rewritten.store(tampered);

  ConsensusMap loaded;
  f.load(tampered, loaded);
  const MapPeptideIdentifications loaded_ids = IdentificationDataConverter::exportMapIdentifications(loaded);
  const auto& groups = loaded_ids.proteins[0].getIndistinguishableProteins();
  TEST_EQUAL(groups.size(), 1)
  TEST_EQUAL(groups[0].accessions[0], quantified_accession)

  // the quantities belong to a different protein now, so they must be dropped, not handed over
  bool has_abundances = false;
  for (const auto& fda : groups[0].getFloatDataArrays())
  {
    if (fda.getName() == "abundances" && !fda.empty()) { has_abundances = true; }
  }
  TEST_EQUAL(has_abundances, false)

  // and nothing of the discarded block may linger as a stray UserParam
  std::vector<std::string> keys;
  loaded_ids.proteins[0].getKeys(keys);
  for (const std::string& key : keys)
  {
    TEST_EQUAL(StringUtils::hasSubstring(key, "indistinguishable_proteins_0_"), false)
  }
}
END_SECTION

START_SECTION([EXTRA] Identifications with different scores are rejected with the name of the file)
{
  // the searches of two engine versions, whose scores cannot be compared
  std::string filename;
  NEW_TMP_FILE(filename);
  {
    std::ofstream out(filename);
    out << R"(<?xml version="1.0" encoding="ISO-8859-1"?>
<consensusXML version="1.7">
)";
    for (const char* version : {"1", "2"})
    {
      out << "<IdentificationRun id=\"PI_" << version << "\" date=\"2020-01-0" << version
          << "T00:00:00\" search_engine=\"Comet\" search_engine_version=\"" << version << R"(">
  <SearchParameters db="x.fasta" db_version="" taxonomy="" mass_type="monoisotopic" charges="" enzyme="trypsin" missed_cleavages="0" precursor_peak_tolerance="5" precursor_peak_tolerance_ppm="true" peak_mass_tolerance="0" peak_mass_tolerance_ppm="false"/>
  <ProteinIdentification score_type="" higher_score_better="true" significance_threshold="0"/>
</IdentificationRun>
)";
    }
    for (const char* version : {"1", "2"})
    {
      out << "<UnassignedPeptideIdentification identification_run_ref=\"PI_" << version << R"(" score_type="xcorr" higher_score_better="true" significance_threshold="0" MZ="500" RT="100">
  <PeptideHit score="3" sequence="PEPTIDEK" charge="2"/>
</UnassignedPeptideIdentification>
)";
    }
    out << R"(<mapList count="1"><map id="0" name="a.mzML" label="" size="1"/></mapList>
<consensusElementList>
  <consensusElement id="e_1" quality="0">
    <centroid rt="100" mz="500" it="1"/>
    <groupedElementList><element map="0" id="2" rt="100" mz="500" it="1"/></groupedElementList>
  </consensusElement>
</consensusElementList>
</consensusXML>
)";
  }
  ConsensusMap map;
  std::string reason;
  try { ConsensusXMLFile().load(filename, map); }
  catch (const Exception::IncompatibleScores& e) { reason = e.getReason(); }
  TEST_TRUE(StringUtils::hasPrefix(reason, "'" + filename + "' has identifications with different scores."))
  TEST_TRUE(StringUtils::hasSubstring(reason, "from Comet 1)"))
  TEST_TRUE(StringUtils::hasSubstring(reason, "from Comet 2)"))
}
END_SECTION

START_SECTION([EXTRA] Legacy all-zero sample abundances keep their length across a round-trip)
{
  // Preserve the shape of old consensusXML annotations even though sample abundances no longer
  // identify a quantified group. This compatibility path must not invent assay arrays.
  ConsensusXMLFile f;
  ConsensusMap map;
  f.load(OPENMS_GET_TEST_DATA_PATH("ConsensusXMLFile_1.consensusXML"), map);

  MapPeptideIdentifications ids = IdentificationDataConverter::exportMapIdentifications(map);
  ProteinIdentification& prot = ids.proteins[0];
  ProteinIdentification::ProteinGroup group;
  for (const ProteinHit& hit : prot.getHits()) { group.accessions.push_back(hit.getAccession()); }
  group.probability = 0.5;
  group.getFloatDataArrays().resize(4);
  group.getStringDataArrays().resize(2);
  group.getIntegerDataArrays().resize(2);
  group.getFloatDataArrays()[0].setName("abundances");
  group.getFloatDataArrays()[0].assign(3, 0.0f); // quantified everywhere as zero
  group.getFloatDataArrays()[1].setName("psm_count");
  group.getFloatDataArrays()[1].resize(3);
  group.getFloatDataArrays()[2].setName("distinct_peptides");
  group.getFloatDataArrays()[2].resize(3);
  group.getFloatDataArrays()[3].setName("file_channel_level_abundance");
  group.getFloatDataArrays()[3].assign(3, 0.0f);
  group.getStringDataArrays()[0].setName("file_channel_level_filename");
  group.getStringDataArrays()[0].assign({"fA", "fB", "fC"});
  group.getStringDataArrays()[1].setName("file_level_filename");
  group.getIntegerDataArrays()[0].setName("file_channel_level_channel");
  group.getIntegerDataArrays()[0].assign({1, 1, 1});
  group.getIntegerDataArrays()[1].setName("file_level_psm_count");
  prot.insertIndistinguishableProteins(group);
  IdentificationDataConverter::importMapIdentifications(map, ids);

  std::string tmp_filename;
  NEW_TMP_FILE(tmp_filename);
  f.store(tmp_filename, map);
  ConsensusMap loaded;
  f.load(tmp_filename, loaded);
  const MapPeptideIdentifications loaded_ids = IdentificationDataConverter::exportMapIdentifications(loaded);

  const ProteinIdentification::ProteinGroup& rt = loaded_ids.proteins[0].getIndistinguishableProteins().back();
  TEST_EQUAL(rt.getFloatDataArrays()[0].getName(), "abundances")
  TEST_EQUAL(rt.getFloatDataArrays()[0].size(), 3)
  TEST_EQUAL(rt.getFloatDataArrays()[1].size(), 3)
  TEST_EQUAL(rt.getFloatDataArrays()[2].size(), 3)
  TEST_EQUAL(rt.getFloatDataArrays()[3].size(), 3)
  TEST_REAL_SIMILAR(rt.getFloatDataArrays()[0][0], 0.0)
}
END_SECTION

START_SECTION([EXTRA] Protein groups without quantities are written unchanged)
{
  // Groups that carry no data arrays - everything outside ProteomicsLFQ/IsobaricWorkflow - must not
  // gain any output, otherwise every reference file with protein groups would change.
  ConsensusXMLFile f;
  ConsensusMap map;
  f.load(OPENMS_GET_TEST_DATA_PATH("ConsensusXMLFile_1.consensusXML"), map);

  MapPeptideIdentifications ids = IdentificationDataConverter::exportMapIdentifications(map);
  ProteinIdentification& prot = ids.proteins[0];
  ProteinIdentification::ProteinGroup group;
  for (const ProteinHit& hit : prot.getHits()) { group.accessions.push_back(hit.getAccession()); }
  group.probability = 0.5;
  prot.insertIndistinguishableProteins(group);
  IdentificationDataConverter::importMapIdentifications(map, ids);

  std::string tmp_filename;
  NEW_TMP_FILE(tmp_filename);
  f.store(tmp_filename, map);

  // nothing beyond the plain "indistinguishable_proteins_0" entry may be emitted for this group
  // (the fixture carries unrelated list-typed UserParams, so only the group prefix can be checked)
  TextFile stored;
  stored.load(tmp_filename);
  Size quant_lines = 0;
  for (const std::string& line : stored)
  {
    if (StringUtils::hasSubstring(line, "indistinguishable_proteins_0_")) { ++quant_lines; }
  }
  TEST_EQUAL(quant_lines, 0)

  ConsensusMap loaded;
  f.load(tmp_filename, loaded);
  const MapPeptideIdentifications loaded_ids = IdentificationDataConverter::exportMapIdentifications(loaded);
  TEST_EQUAL(loaded_ids.proteins[0].getIndistinguishableProteins().size(), 1)
  TEST_EQUAL(loaded_ids.proteins[0].getIndistinguishableProteins()[0].getFloatDataArrays().empty(), true)
}
END_SECTION

START_SECTION([EXTRA] store/load - tool-defined modifications on assigned and unassigned identifications travel with their definitions)
{
  TEST_TRUE(defineMod4b("TestCXML:Assigned", 'K', "C2H2O") != nullptr)
  TEST_TRUE(defineMod4b("TestCXML:Unassigned", 'R', "CH2") != nullptr)
  ConsensusMap map;
  map.ensureUniqueId();
  map.getColumnHeaders()[0].filename = "file0.mzML";
  map.getColumnHeaders()[0].size = 1;
  MapPeptideIdentifications ids;
  ProteinIdentification prot;
  prot.setIdentifier("run4b");
  prot.setDateTime(DateTime::now());
  ids.proteins.push_back(prot);

  ConsensusFeature f;
  f.setRT(100.0);
  f.setMZ(500.0);
  f.setIntensity(1000.0);
  f.ensureUniqueId();
  f.insert(FeatureHandle(0, f));
  PeptideIdentification pa;
  pa.setIdentifier("run4b");
  pa.setScoreType("score"); // identification data needs the name of a score
  PeptideHit ha;
  ha.setSequence(AASequence::fromString("PEPK(TestCXML:Assigned)IDE"));
  pa.insertHit(ha);
  ids.features[{0}].push_back(pa);
  map.push_back(f);

  PeptideIdentification pu;
  pu.setIdentifier("run4b");
  pu.setScoreType("score"); // identification data needs the name of a score
  PeptideHit hu;
  hu.setSequence(AASequence::fromString("PEPR(TestCXML:Unassigned)IDE"));
  pu.insertHit(hu);
  ids.unassigned.push_back(pu);
  IdentificationDataConverter::importMapIdentifications(map, ids);

  std::string tmp_filename;
  NEW_TMP_FILE(tmp_filename)
  ConsensusXMLFile().store(tmp_filename, map);
  TEST_TRUE(fileContains4b(tmp_filename, "name=\"modification_definitions\""))
  TEST_TRUE(fileContains4b(tmp_filename, "1|TestCXML:Assigned|TestCXML:Assigned (K)|"))
  TEST_TRUE(fileContains4b(tmp_filename, "1|TestCXML:Unassigned|TestCXML:Unassigned (R)|"))

  ConsensusMap in;
  ConsensusXMLFile().load(tmp_filename, in);
  TEST_EQUAL(in.size(), 1)
  const MapPeptideIdentifications in_ids = IdentificationDataConverter::exportMapIdentifications(in);
  TEST_EQUAL(in_ids.unassigned.size(), 1)
  if (in.size() == 1 && !in_ids.at({0}).empty() && !in_ids.at({0})[0].getHits().empty())
  {
    TEST_EQUAL(in_ids.at({0})[0].getHits()[0].getSequence().toString(), "PEPK(TestCXML:Assigned)IDE")
  }
  if (in_ids.unassigned.size() == 1 && !in_ids.unassigned[0].getHits().empty())
  {
    TEST_EQUAL(in_ids.unassigned[0].getHits()[0].getSequence().toString(), "PEPR(TestCXML:Unassigned)IDE")
  }
}
END_SECTION

START_SECTION([EXTRA] load - definitions are registered before the sequences are parsed)
{
  const ModificationsDB* db = ModificationsDB::getInstance();
  TEST_FALSE(db->hasDefinedModification("TestCXML:Fresh"))
  ConsensusMap map;
  map.ensureUniqueId();
  map.getColumnHeaders()[0].filename = "file0.mzML";
  map.getColumnHeaders()[0].size = 1;
  ProteinIdentification prot;
  prot.setIdentifier("run4b_fresh");
  prot.setDateTime(DateTime::now());
  ProteinIdentification::SearchParameters sp;
  // the definition under a stand-in name: giving the map its identifications registers the definitions
  sp.setMetaValue(Constants::UserParam::MODIFICATION_DEFINITIONS, freshRecord4b("TestCXML:Stand", 'K', "C2H2O"));
  prot.setSearchParameters(sp);
  MapPeptideIdentifications ids;
  ids.proteins.push_back(prot);
  ConsensusFeature f;
  f.setRT(100.0);
  f.setMZ(500.0);
  f.setIntensity(1000.0);
  f.ensureUniqueId();
  f.insert(FeatureHandle(0, f));
  PeptideIdentification pep;
  pep.setIdentifier("run4b_fresh");
  pep.setScoreType("score"); // identification data needs the name of a score
  PeptideHit hit;
  hit.setSequence(AASequence::fromString("PEPTKIDE"));
  pep.insertHit(hit);
  ids.features[{0}].push_back(pep);
  map.push_back(f);
  IdentificationDataConverter::importMapIdentifications(map, ids);

  std::string tmp_filename;
  NEW_TMP_FILE(tmp_filename)
  ConsensusXMLFile().store(tmp_filename, map);
  TEST_FALSE(db->hasDefinedModification("TestCXML:Fresh")) // storing registers nothing
  // a definition and a hit using the not-yet-registered name, as a file from another process would carry them
  TEST_TRUE(replaceInFile4b(tmp_filename, "TestCXML:Stand", "TestCXML:Fresh"))
  while (replaceInFile4b(tmp_filename, "TestCXML:Stand", "TestCXML:Fresh")) {}
  TEST_TRUE(replaceInFile4b(tmp_filename, "sequence=\"PEPTKIDE\"", "sequence=\"PEPTK(TestCXML:Fresh)IDE\""))

  ConsensusMap in;
  ConsensusXMLFile().load(tmp_filename, in);
  TEST_TRUE(db->hasDefinedModification("TestCXML:Fresh"))
  const MapPeptideIdentifications in_ids = IdentificationDataConverter::exportMapIdentifications(in);
  if (in.size() == 1 && !in_ids.at({0}).empty() && !in_ids.at({0})[0].getHits().empty())
  {
    TEST_EQUAL(in_ids.at({0})[0].getHits()[0].getSequence().toString(), "PEPTK(TestCXML:Fresh)IDE")
  }
}
END_SECTION

START_SECTION([EXTRA] store/load - every peptide identification needs its protein identification run)
{
  const std::string message = "Peptide identification has no matching protein run: 'other'. Every peptide identification "
                              "needs the protein identification run (search run) with its identifier, which may have no protein hits.";
  ConsensusMap map;
  ProteinIdentification run; // no protein hits, e.g. a de novo or peptidomics search
  run.setIdentifier("search");
  run.setDateTime(DateTime::now());
  MapPeptideIdentifications ids;
  ids.proteins = {run};
  ConsensusFeature feature;
  feature.setRT(100.0);
  feature.setMZ(500.0);
  feature.insert(FeatureHandle(0, Peak2D({100.0, 500.0}, 1000.0f), 1));
  map.getColumnHeaders()[0].filename = "file.mzML";
  PeptideIdentification peptide;
  peptide.setIdentifier("search");
  peptide.setScoreType("score"); // identification data needs the name of a score
  PeptideHit hit;
  hit.setSequence(AASequence::fromString("PEPTIDE"));
  peptide.insertHit(hit);
  ids.features[{0}].push_back(peptide);
  map.push_back(feature);
  ids.unassigned.push_back(peptide);
  map.ensureUniqueId();
  map[0].setUniqueId(1);
  IdentificationDataConverter::importMapIdentifications(map, ids);

  // not omitted: the map cannot have them
  for (int assigned = 0; assigned < 2; ++assigned)
  {
    ConsensusMap bad = map;
    auto bad_ids = ids;
    (assigned ? bad_ids.features[{0}] : bad_ids.unassigned)[0].setIdentifier("other");
    TEST_EXCEPTION_WITH_MESSAGE(Exception::InvalidParameter, IdentificationDataConverter::importMapIdentifications(bad, bad_ids), message)
  }

  // a protein that is no protein hit of the run cannot be referenced (it was written as "PH_0", i.e. another protein)
  {
    ConsensusMap bad = map;
    auto bad_ids = ids;
    bad_ids.unassigned[0].getHits()[0].addPeptideEvidence(PeptideEvidence("PROT_X", 0, 6, '-', '-'));
    IdentificationDataConverter::importMapIdentifications(bad, bad_ids);
    std::string bad_file;
    NEW_TMP_FILE_EXT(bad_file, ".consensusXML")
    TEST_EXCEPTION(Exception::ElementNotFound, ConsensusXMLFile().store(bad_file, bad))
    TEST_FALSE(File::exists(bad_file))
  }

  // a file whose peptide identification references an unknown identification run cannot be loaded
  std::string file;
  NEW_TMP_FILE_EXT(file, ".consensusXML")
  ConsensusXMLFile().store(file, map);
  ConsensusMap in;
  ConsensusXMLFile().load(file, in);
  const MapPeptideIdentifications in_ids = IdentificationDataConverter::exportMapIdentifications(in);
  TEST_EQUAL(in_ids.unassigned.size(), 1)
  TEST_EQUAL(in_ids.unassigned[0].getIdentifier(), in_ids.proteins[0].getIdentifier())
  std::string content;
  {
    std::ifstream is(file);
    content.assign(std::istreambuf_iterator<char>(is), std::istreambuf_iterator<char>());
  }
  const std::string ref = "identification_run_ref=\"PI_0\"";
  const Size pos = content.rfind(ref); // the unassigned peptide identification
  TEST_NOT_EQUAL(pos, std::string::npos)
  content.replace(pos, ref.size(), "identification_run_ref=\"PI_7\"");
  // (not a NEW_TMP_FILE: it does not validate against the schema, which is the point)
  const std::string dangling = SystemSettings::getTempDirectory() + "/" + File::getUniqueName() + ".consensusXML";
  {
    std::ofstream os(dangling);
    os << content;
  }
  TEST_EXCEPTION(Exception::ParseError, ConsensusXMLFile().load(dangling, in))
  File::remove(dangling);

  // a peptide hit may only reference the protein hits of its run (a reference to another run's protein, as written
  // for unknown accessions by former versions, cannot be loaded)
  {
    ConsensusMap two_runs = map;
    auto two_runs_ids = ids;
    ProteinIdentification other;
    other.setIdentifier("other");
    other.setDateTime(DateTime::now());
    other.insertHit(ProteinHit(0.0, 1, "PROT_B", ""));
    two_runs_ids.proteins[0].insertHit(ProteinHit(0.0, 1, "PROT_A", ""));
    two_runs_ids.proteins.push_back(other);
    two_runs_ids.unassigned[0].getHits()[0].addPeptideEvidence(PeptideEvidence("PROT_A", 0, 6, '-', '-'));
    IdentificationDataConverter::importMapIdentifications(two_runs, two_runs_ids);
    std::string two_runs_file;
    NEW_TMP_FILE_EXT(two_runs_file, ".consensusXML")
    ConsensusXMLFile().store(two_runs_file, two_runs);
    ConsensusMap two_runs_in;
    ConsensusXMLFile().load(two_runs_file, two_runs_in);
    const MapPeptideIdentifications two_runs_in_ids = IdentificationDataConverter::exportMapIdentifications(two_runs_in);
    TEST_EQUAL(two_runs_in_ids.unassigned[0].getHits()[0].getPeptideEvidences()[0].getProteinAccession(), "PROT_A")
    std::string text;
    {
      std::ifstream is(two_runs_file);
      text.assign(std::istreambuf_iterator<char>(is), std::istreambuf_iterator<char>());
    }
    const Size ref_pos = text.find("protein_refs=\"PH_0\""); // PROT_A of the first run
    TEST_NOT_EQUAL(ref_pos, std::string::npos)
    text.replace(ref_pos, std::string("protein_refs=\"PH_0\"").size(), "protein_refs=\"PH_1\""); // PROT_B of the other run
    const std::string cross_run = SystemSettings::getTempDirectory() + "/" + File::getUniqueName() + ".consensusXML";
    {
      std::ofstream os(cross_run);
      os << text;
    }
    TEST_EXCEPTION(Exception::ParseError, ConsensusXMLFile().load(cross_run, two_runs_in))
    File::remove(cross_run);
  }

  // the protein hits of runs "A" and "A_B" are distinct, also for accessions "B_C" and "C" (both pairs were looked
  // up as "A_B_C" when writing, so a peptide hit referenced the protein of the other run)
  {
    ConsensusMap runs = map;
    auto runs_ids = ids;
    runs_ids.unassigned.clear();
    for (const auto& [identifier, accession] : std::vector<std::pair<std::string, std::string>>{{"A", "B_C"}, {"A_B", "C"}})
    {
      ProteinIdentification protein_run;
      protein_run.setIdentifier(identifier);
      protein_run.setDateTime(DateTime::now());
      protein_run.insertHit(ProteinHit(0.0, 1, accession, ""));
      runs_ids.proteins.push_back(protein_run);
      PeptideIdentification run_peptide = peptide;
      run_peptide.setIdentifier(identifier);
      run_peptide.getHits()[0].addPeptideEvidence(PeptideEvidence(accession, 0, 6, '-', '-'));
      runs_ids.unassigned.push_back(run_peptide);
    }
    IdentificationDataConverter::importMapIdentifications(runs, runs_ids);
    std::string runs_file;
    NEW_TMP_FILE_EXT(runs_file, ".consensusXML")
    ConsensusXMLFile().store(runs_file, runs);
    ConsensusMap runs_in;
    ConsensusXMLFile().load(runs_file, runs_in);
    const MapPeptideIdentifications runs_in_ids = IdentificationDataConverter::exportMapIdentifications(runs_in);
    ABORT_IF(runs_in_ids.unassigned.size() != 2 || runs_in_ids.proteins.size() != 3)
    for (Size i = 0; i < 2; ++i) // (run identifiers are made unique on load)
    {
      const PeptideIdentification& run_peptide = runs_in_ids.unassigned[i];
      const ProteinIdentification& protein_run = runs_in_ids.proteins[i + 1];
      TEST_EQUAL(run_peptide.getIdentifier(), protein_run.getIdentifier())
      TEST_EQUAL(run_peptide.getHits()[0].getPeptideEvidences()[0].getProteinAccession(), protein_run.getHits()[0].getAccession())
    }
    TEST_EQUAL(runs_in_ids.proteins[1].getHits()[0].getAccession(), "B_C")
    TEST_EQUAL(runs_in_ids.proteins[2].getHits()[0].getAccession(), "C")
  }
}
END_SECTION

START_SECTION([EXTRA] store/load - non-ASCII text is written as character references and read back unchanged)
{
  // the document declares encoding="ISO-8859-1", so UTF-8 text must not be written as raw bytes
  const std::string na = utf8NonAscii(u8"\u8c31 \u00f6\u00e9");
  ConsensusMap map;
  map.setIdentifier("/data/" + na + ".consensusXML");
  map.setMetaValue("map_key", "value " + na + " & <x>");
  map.setMetaValue("list_key", ListUtils::create<std::string>("a " + na + ",b " + na));
  map.getColumnHeaders()[0].filename = "/data/" + na + ".mzML";
  map.getColumnHeaders()[0].label = "label " + na;
  map.getColumnHeaders()[0].size = 1;
  map.getColumnHeaders()[0].setMetaValue("header_key", "sample " + na);
  DataProcessing dp;
  dp.getSoftware().setName("Software " + na);
  dp.getSoftware().setVersion("1.0 " + na);
  dp.setCompletionTime(DateTime::now());
  dp.setMetaValue("dp_key", na);
  map.getDataProcessing().push_back(dp);

  ProteinIdentification prot;
  prot.setIdentifier("run_na");
  prot.setDateTime(DateTime::now());
  prot.setSearchEngine("Engine " + na);
  prot.setSearchEngineVersion("v " + na);
  prot.setScoreType("score " + na);
  ProteinIdentification::SearchParameters sp;
  sp.db = "/db/" + na + ".fasta";
  sp.db_version = "db " + na;
  sp.taxonomy = "tax " + na;
  sp.charges = "+1 " + na;
  sp.setMetaValue("sp_key", na);
  prot.setSearchParameters(sp);
  ProteinHit ph;
  ph.setAccession("ACC_" + na);
  ph.setScore(1.0);
  ph.setMetaValue("hit_key", na);
  prot.insertHit(ph);
  MapPeptideIdentifications ids;
  ids.proteins.push_back(prot);

  ConsensusFeature f;
  f.setRT(100.0);
  f.setMZ(500.0);
  f.setIntensity(1000.0);
  f.ensureUniqueId();
  f.insert(FeatureHandle(0, f));
  f.setMetaValue("feature_key", "text " + na);
  PeptideIdentification pep;
  pep.setIdentifier("run_na");
  pep.setScoreType("pep score " + na);
  pep.setMetaValue("spectrum_reference", "spec=" + na);
  PeptideHit hit;
  hit.setSequence(AASequence::fromString("PEPTIDE"));
  PeptideEvidence pe;
  pe.setProteinAccession("ACC_" + na);
  hit.addPeptideEvidence(pe);
  hit.setMetaValue("pephit_key", na);
  pep.insertHit(hit);
  map.push_back(f);
  ids.features[{0}].push_back(pep);
  IdentificationDataConverter::importMapIdentifications(map, ids);

  std::string tmp_filename;
  NEW_TMP_FILE(tmp_filename)
  ConsensusXMLFile().store(tmp_filename, map);

  const std::string content = slurp4b(tmp_filename);
  bool ascii_only = true;
  for (char c : content)
  {
    if (static_cast<unsigned char>(c) >= 0x80) ascii_only = false;
  }
  TEST_EQUAL(ascii_only, true)
  TEST_EQUAL(content.find("&#") != std::string::npos, true)

  ConsensusMap in;
  ConsensusXMLFile().load(tmp_filename, in);
  TEST_STRING_EQUAL(in.getIdentifier(), "/data/" + na + ".consensusXML")
  TEST_STRING_EQUAL(in.getMetaValue("map_key").toString(), "value " + na + " & <x>")
  TEST_EQUAL(in.getMetaValue("list_key").toStringList() == ListUtils::create<std::string>("a " + na + ",b " + na), true)
  ABORT_IF(in.getColumnHeaders().size() != 1)
  TEST_STRING_EQUAL(in.getColumnHeaders()[0].filename, "/data/" + na + ".mzML")
  TEST_STRING_EQUAL(in.getColumnHeaders()[0].label, "label " + na)
  TEST_STRING_EQUAL(in.getColumnHeaders()[0].getMetaValue("header_key").toString(), "sample " + na)
  ABORT_IF(in.getDataProcessing().size() != 1)
  TEST_STRING_EQUAL(in.getDataProcessing()[0].getSoftware().getName(), "Software " + na)
  TEST_STRING_EQUAL(in.getDataProcessing()[0].getSoftware().getVersion(), "1.0 " + na)
  TEST_STRING_EQUAL(in.getDataProcessing()[0].getMetaValue("dp_key").toString(), na)
  const MapPeptideIdentifications in_ids = IdentificationDataConverter::exportMapIdentifications(in);
  ABORT_IF(in_ids.proteins.size() != 1)
  const ProteinIdentification& prot_in = in_ids.proteins[0];
  TEST_STRING_EQUAL(prot_in.getSearchEngine(), "Engine " + na)
  TEST_STRING_EQUAL(prot_in.getSearchEngineVersion(), "v " + na)
  TEST_STRING_EQUAL(prot_in.getScoreType(), "score " + na)
  TEST_STRING_EQUAL(prot_in.getSearchParameters().db, "/db/" + na + ".fasta")
  TEST_STRING_EQUAL(prot_in.getSearchParameters().db_version, "db " + na)
  TEST_STRING_EQUAL(prot_in.getSearchParameters().taxonomy, "tax " + na)
  TEST_STRING_EQUAL(prot_in.getSearchParameters().charges, "+1 " + na)
  TEST_STRING_EQUAL(prot_in.getSearchParameters().getMetaValue("sp_key").toString(), na)
  ABORT_IF(prot_in.getHits().size() != 1)
  TEST_STRING_EQUAL(prot_in.getHits()[0].getAccession(), "ACC_" + na)
  TEST_STRING_EQUAL(prot_in.getHits()[0].getMetaValue("hit_key").toString(), na)
  ABORT_IF(in.size() != 1)
  TEST_STRING_EQUAL(in[0].getMetaValue("feature_key").toString(), "text " + na)
  ABORT_IF(in_ids.at({0}).size() != 1)
  const PeptideIdentification& pep_in = in_ids.at({0})[0];
  TEST_STRING_EQUAL(pep_in.getScoreType(), "pep score " + na)
  TEST_STRING_EQUAL(pep_in.getMetaValue("spectrum_reference").toString(), "spec=" + na)
  ABORT_IF(pep_in.getHits().size() != 1)
  TEST_STRING_EQUAL(pep_in.getHits()[0].getMetaValue("pephit_key").toString(), na)
  ABORT_IF(pep_in.getHits()[0].getPeptideEvidences().size() != 1)
  TEST_STRING_EQUAL(pep_in.getHits()[0].getPeptideEvidences()[0].getProteinAccession(), "ACC_" + na)
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
/// check the temporary files written above against their XML schema (types without a validator are skipped)
VALIDATE_TMP_FILES

START_SECTION([EXTRA] the identification data of a map is written as peptide and protein identifications)
{
  using ID = IdentificationData;
  ConsensusMap map;
  auto& run = map.getIdentificationData().addRun("search");
  ID::ScoreDefinition pep;
  pep.name = "Posterior Error Probability";
  pep.higher_better = false;
  run.setPrimaryScore(run.addScore(pep));
  ID::Observation observation;
  observation.data_id = "scan=7";
  observation.rt = 12.5;
  observation.mz = 400.25;
  const auto query = run.addIdentification(run.addSource({}), observation);
  ID::MatchData match;
  match.representation = "PEPTIDE";
  match.charge = 2;
  const auto id = run.addMatch(query, match, {0.01});
  ConsensusFeature feature;
  feature.setRT(12.5);
  feature.setMZ(400.25);
  feature.setUniqueId(5);
  feature.addIDQuery({run.getUuid(), query});
  feature.addIDMatch({run.getUuid(), id});
  map.push_back(feature);
  map.setUniqueId(3);
  std::string file;
  NEW_TMP_FILE(file)
  ConsensusXMLFile().store(file, map);
  ConsensusMap loaded;
  ConsensusXMLFile().load(file, loaded);
  const MapPeptideIdentifications loaded_ids = IdentificationDataConverter::exportMapIdentifications(loaded);
  TEST_EQUAL(loaded_ids.proteins.size(), 1)
  ABORT_IF(loaded.size() != 1 || loaded_ids.at({0}).size() != 1)
  const auto& legacy = loaded_ids.at({0})[0];
  TEST_EQUAL(legacy.getScoreType(), "Posterior Error Probability")
  TEST_EQUAL(legacy.getSpectrumReference(), "scan=7")
  ABORT_IF(legacy.getHits().size() != 1)
  TEST_EQUAL(legacy.getHits()[0].getSequence().toString(), "PEPTIDE")
  TEST_REAL_SIMILAR(legacy.getHits()[0].getScore(), 0.01)
  // The map to store is not changed; the loaded map has the identification data (edited, it is written so).
  TEST_EQUAL(map.getIdentificationData().getRuns().size(), 1)
  ABORT_IF(loaded.getIdentificationData().getRuns().size() != 1)
  auto& loaded_run = loaded.getIdentificationData().getRun(loaded.getIdentificationData().getRuns()[0].getIdentifier());
  loaded_run.setScore(loaded_run.getSources()[0].identifications[0].getMatches()[0].getId(), *loaded_run.getPrimaryScore(), 0.5);
  ConsensusXMLFile().store(file, loaded);
  ConsensusMap again;
  ConsensusXMLFile().load(file, again);
  TEST_REAL_SIMILAR(IdentificationDataConverter::exportMapIdentifications(again).at({0})[0].getHits()[0].getScore(), 0.5)
}
END_SECTION

START_SECTION([EXTRA] load - an empty file list ('spectra_data') is not stored)
{
  // older versions wrote one for runs without files
  ConsensusMap map;
  MapPeptideIdentifications ids;
  ProteinIdentification run;
  run.setIdentifier("run");
  ids.proteins = {run};
  IdentificationDataConverter::importMapIdentifications(map, ids);
  std::string file;
  NEW_TMP_FILE_EXT(file, ".consensusXML")
  ConsensusXMLFile().store(file, map);
  TEST_TRUE(replaceInFile4b(file, "</ProteinIdentification>",
                            "<UserParam type=\"stringList\" name=\"spectra_data\" value=\"[]\"/>\n"
                            "<UserParam type=\"stringList\" name=\"spectra_data_raw\" value=\"[]\"/>\n</ProteinIdentification>"))
  ConsensusMap loaded;
  ConsensusXMLFile().load(file, loaded);
  const auto proteins = IdentificationDataConverter::proteinIdentifications(loaded);
  TEST_EQUAL(proteins.size(), 1)
  ABORT_IF(proteins.size() != 1)
  TEST_EQUAL(proteins[0].metaValueExists("spectra_data"), false)
  TEST_EQUAL(proteins[0].metaValueExists("spectra_data_raw"), false)
}
END_SECTION

END_TEST
