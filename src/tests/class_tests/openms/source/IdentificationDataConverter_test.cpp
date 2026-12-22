// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
#include <OpenMS/ANALYSIS/ID/FalseDiscoveryRate.h>
#include <OpenMS/CHEMISTRY/AdductInfo.h>
#include <OpenMS/CHEMISTRY/NASequence.h>
#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/KERNEL/ConsensusMap.h>
#include <OpenMS/KERNEL/FeatureMap.h>
#include <OpenMS/METADATA/ID/IdentificationDataConverter.h>
#include <OpenMS/FORMAT/ConsensusXMLFile.h>
#include <OpenMS/FORMAT/FeatureXMLFile.h>
#include <OpenMS/FORMAT/MzTabFile.h>
#include <OpenMS/FORMAT/TextFile.h>
#include <OpenMS/test_config.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <limits>
#include <map>
using namespace OpenMS;
using ID = IdentificationData;
namespace
{
ID fixture(ID::MoleculeKind kind = ID::MoleculeKind::PEPTIDE)
{
  ID data;
  auto& run = data.addRun("search", kind);
  ID::ScoreDefinition score;
  score.name = "score";
  score.software = "engine";
  run.setPrimaryScore(run.addScore(score));
  ID::RunSettings settings;
  settings.software = "engine";
  run.setSettings(settings);
  ID::Database database;
  database.path = "database";
  const auto database_id = run.addDatabase(database);
  ID::SourceFile source;
  source.path = "input.mzML";
  ID::Observation observation;
  observation.data_id = "scan=42";
  observation.rt = 12;
  observation.mz = 500;
  auto query = run.addIdentification(run.addSource(source), observation);
  ID::MatchData match;
  match.representation = kind == ID::MoleculeKind::OLIGONUCLEOTIDE ? "ACUGp" : "PEPM(Oxidation)K";
  match.encoding = kind == ID::MoleculeKind::OLIGONUCLEOTIDE ? ID::Encoding::NA_SEQUENCE : ID::Encoding::AA_SEQUENCE;
  match.charge = 2;
  match.target_decoy = ID::TargetDecoy::TARGET;
  match.sequence_evidence.push_back({database_id, "parent", 3, 8, 'K', 'R'});
  match.setMetaValue("numbers", IntList {1, 2, 3});
  run.addMatch(query, match, {99.0});
  ID::DatabaseSequence parent;
  parent.database = database_id;
  parent.accession = "parent";
  parent.sequence = "KKKPEPMK";
  parent.target_decoy = ID::TargetDecoy::TARGET;
  run.setDatabaseSequences(std::vector {parent});
  return data;
}
} // namespace
namespace
{
  // the sequences of hits (or matches) of identifications, as one string per identification
  std::vector<std::string> sequences(const PeptideIdentificationList& ids)
  {
    std::vector<std::string> result;
    for (const auto& id : ids)
    {
      std::string sequences = id.getIdentifier() + ":" + std::to_string(id.getRT()) + ":";
      for (const auto& hit : id.getHits())
        sequences += hit.getSequence().toString() + "/" + std::to_string(hit.getScore()) + ",";
      result.push_back(sequences);
    }
    return result;
  }
  std::vector<std::string> sequences(const std::vector<ID::QueryMatches>& entries)
  {
    std::vector<std::string> result;
    for (const auto& entry : entries)
    {
      std::string sequences = entry.run->getIdentifier() + ":" + std::to_string(entry.query->rt.value_or(std::numeric_limits<double>::quiet_NaN())) + ":";
      for (const auto* match : entry.matches)
        sequences += match->representation + "/" + std::to_string(*entry.run->getScore(match->getId(), *entry.run->getPrimaryScore())) + ",";
      result.push_back(sequences);
    }
    return result;
  }
  // every row of the nucleic acid, oligonucleotide and OSM sections of a stored mzTab file has the cells of its
  // section header, and each section has @p expected_rows rows
  void checkRNAColumns(const std::string& filename, Size expected_rows)
  {
    std::map<std::string, Size> widths, row_counts;
    for (const auto& line : TextFile(filename))
    {
      if (line.empty()) continue;
      std::vector<std::string> cells;
      StringUtils::split(line, '\t', cells);
      if (cells[0] == "NUH" || cells[0] == "OLH" || cells[0] == "OSH") widths[cells[0].substr(0, 2)] = cells.size();
      else if (cells[0] == "NUC" || cells[0] == "OLI" || cells[0] == "OSM")
      {
        const auto section = cells[0].substr(0, 2);
        TEST_EQUAL(cells.size(), widths.at(section))
        ++row_counts[section];
      }
    }
    for (const auto* section : {"NU", "OL", "OS"})
    {
      TEST_EQUAL(row_counts[section], expected_rows)
    }
  }
  template<class Map>
  void checkLinks(const Map& legacy)
  {
    Map native = legacy;
    TEST_TRUE(IdentificationDataConverter::moveToIdentificationData(native))
    TEST_TRUE(! IdentificationDataConverter::hasPeptideIdentifications(native))
    TEST_TRUE(! IdentificationDataConverter::moveToIdentificationData(native))
    const auto& data = native.getIdentificationData();
    Size best_matches = 0;
    for (Size i = 0; i < legacy.size(); ++i)
    {
      TEST_TRUE(sequences(legacy[i].getPeptideIdentifications()) == sequences(native[i].getLinkedIdentifications(data)))
      auto sorted = legacy[i];
      sorted.sortPeptideIdentifications();
      const auto best = native[i].getBestLinkedMatch(data);
      const bool has_hit = ! sorted.getPeptideIdentifications().empty() && ! sorted.getPeptideIdentifications()[0].getHits().empty();
      TEST_EQUAL(best.has_value(), has_hit)
      if (! best || ! has_hit) continue;
      ++best_matches;
      TEST_EQUAL(best->matches.size(), 1)
      TEST_EQUAL(best->matches[0]->representation, sorted.getPeptideIdentifications()[0].getHits()[0].getSequence().toString())
      TEST_REAL_SIMILAR(*best->run->getScore(best->matches[0]->getId(), *best->run->getPrimaryScore()), sorted.getPeptideIdentifications()[0].getHits()[0].getScore())
    }
    TEST_TRUE(best_matches > 0)
    TEST_TRUE(! legacy.getUnassignedPeptideIdentifications().empty())
    TEST_TRUE(sequences(legacy.getUnassignedPeptideIdentifications()) == sequences(native.getUnassignedIdentifications()))
  }
} // namespace

START_TEST(IdentificationDataConverter, "$Id$")
START_SECTION((peptide conversion preserves modifications, evidence, scores and typed metadata))
{
  auto data = fixture();
  std::vector<ProteinIdentification> proteins;
  PeptideIdentificationList peptides;
  IdentificationDataConverter::exportIDs(data, proteins, peptides);
  TEST_EQUAL(proteins.size(), 1);
  TEST_EQUAL(peptides.size(), 1);
  const auto& hit = peptides[0].getHits()[0];
  TEST_EQUAL(hit.getSequence().toString(), "PEPM(Oxidation)K");
  TEST_REAL_SIMILAR(hit.getScore(), 99);
  TEST_EQUAL(hit.getPeptideEvidences()[0].getStart(), 3);
  TEST_EQUAL(hit.getMetaValue("numbers"), DataValue(IntList {1, 2, 3}));
  ID imported;
  IdentificationDataConverter::importIDs(imported, proteins, peptides);
  TEST_EQUAL(imported.getRuns().front().getNumberOfMatches(), 1);
  TEST_EQUAL(imported.getRuns().front().getSources()[0].identifications[0].getMatches()[0].representation, "PEPM(Oxidation)K");
}
END_SECTION
START_SECTION((RNA idXML convention and mzTab export retain molecular identity))
{
  auto data = fixture(ID::MoleculeKind::OLIGONUCLEOTIDE);
  std::vector<ProteinIdentification> proteins;
  PeptideIdentificationList peptides;
  IdentificationDataConverter::exportIDs(data, proteins, peptides);
  TEST_EQUAL(peptides[0].getHits()[0].getSequence().empty(), true);
  TEST_EQUAL(peptides[0].getHits()[0].getMetaValue("label"), "ACUGp");
  TEST_EQUAL(peptides[0].getHits()[0].getMetaValue("molecule_type"), "RNA");
  ABORT_IF(proteins.size() != 1 || proteins[0].getHits().size() != 1)
  proteins[0].getHits()[0].setCoverage(50.0);
  ID restored;
  IdentificationDataConverter::importIDs(restored, proteins, peptides);
  TEST_EQUAL(restored.getRuns().front().getMoleculeKind() == ID::MoleculeKind::OLIGONUCLEOTIDE, true);
  TEST_EQUAL(restored.getRuns().front().getSources()[0].identifications[0].getMatches()[0].representation, "ACUGp");
  // a second export loses nothing, and the coverage is the coverage attribute of the protein hit only
  std::vector<ProteinIdentification> proteins2;
  PeptideIdentificationList peptides2;
  TEST_TRUE(IdentificationDataConverter::exportIDs(restored, proteins2, peptides2, IdentificationDataAdapter::LossPolicy::REJECT).empty())
  ABORT_IF(proteins2.size() != 1 || proteins2[0].getHits().size() != 1)
  TEST_REAL_SIMILAR(proteins2[0].getHits()[0].getCoverage(), 50.0)
  TEST_FALSE(proteins2[0].getHits()[0].metaValueExists("coverage"))
  const auto tab = IdentificationDataConverter::exportMzTab(data);
  TEST_EQUAL(tab.getOSMSectionRows().size(), 1);
  TEST_EQUAL(tab.getOSMSectionRows()[0].sequence.get(), "ACUGp");
}
END_SECTION

START_SECTION(([EXTRA] compound idXML in the AccurateMassSearch convention gets its molecule details from the meta values))
{
  ProteinIdentification protein;
  protein.setIdentifier("ams");
  protein.setSearchEngine("AccurateMassSearch");
  std::vector<ProteinIdentification> proteins {protein};
  const auto hit = [](const std::string& label) {
    PeptideHit result;
    result.setScore(0.5);
    result.setCharge(1);
    result.setMetaValue("label", label);
    result.setMetaValue("molecule_type", "compound");
    return result;
  };
  // as OpenMS 3.6 wrote it: a name with commas as several list elements, the formula in another element order
  auto convention = hit("HMDB:1");
  convention.setMetaValue("description", StringList {"1", "2-Propanediol"});
  convention.setMetaValue("chemical_formula", "C3H8O2");
  convention.setMetaValue("adduct", "M+Na;1+");
  // the identification:* values of this version win
  auto own = hit("HMDB:2");
  own.setMetaValue("description", StringList {"old name"});
  own.setMetaValue("identification:name", "new name");
  own.setMetaValue("chemical_formula", "C3H8O2");
  own.setMetaValue("identification:formula", "C6H12O6");
  // a formula or adduct that does not parse, and an adduct of another charge, stay metadata only
  auto invalid = hit("HMDB:3");
  invalid.setMetaValue("description", "single name");
  invalid.setMetaValue("chemical_formula", "no formula");
  invalid.setMetaValue("adduct", "M-H;1-");
  auto unparsed = hit("HMDB:4");
  unparsed.setMetaValue("adduct", "no adduct");
  // AccurateMassSearch's legacy annotation: one hit for all entries of a formula, one name per entry; it names no single
  // compound (both forms of its identifiers)
  auto entries = hit("HMDB:5");
  entries.setMetaValue("identifier", StringList {"HMDB:5", "HMDB:6"});
  entries.setMetaValue("description", StringList {"LysoPC(18:1(9Z))", "LysoPC(18:1(11Z))"});
  entries.setMetaValue("chemical_formula", "C26H52NO7P");
  entries.setMetaValue("adduct", "M+H;1+");
  auto accessions = hit("HMDB:7");
  accessions.setMetaValue("identification:identifier_databases", StringList {"HMDB", "HMDB"});
  accessions.setMetaValue("identification:identifier_accessions", StringList {"HMDB:7", "HMDB:8"});
  accessions.setMetaValue("description", StringList {"first", "second"});
  auto one_entry = hit("HMDB:9");
  one_entry.setMetaValue("identifier", StringList {"HMDB:9"});
  one_entry.setMetaValue("description", StringList {"only"});
  PeptideIdentification identification;
  identification.setIdentifier("ams");
  identification.setScoreType("MassErrorPPMScore");
  identification.setHigherScoreBetter(false);
  identification.setHits({convention, own, invalid, unparsed, entries, accessions, one_entry});
  PeptideIdentificationList peptides;
  peptides.push_back(identification);

  ID data;
  IdentificationDataConverter::importIDs(data, proteins, peptides);
  ABORT_IF(data.getRuns().size() != 1)
  const auto matches = [](const ID& imported) {
    std::map<std::string, ID::Match> result;
    for (const auto& source : imported.getRuns().front().getSources())
      for (const auto& query : source.identifications)
        for (const auto& match : query.getMatches())
          result.emplace(match.representation, match);
    return result;
  };
  const auto imported = matches(data);
  ABORT_IF(imported.size() != 7)
  TEST_TRUE(data.getRuns().front().getMoleculeKind() == ID::MoleculeKind::COMPOUND)
  const auto& first = imported.at("HMDB:1").details.value_or_default();
  TEST_EQUAL(first.name, "1,2-Propanediol")
  TEST_EQUAL(first.formula.value_or(""), "C3H8O2")
  ABORT_IF(! first.adduct)
  TEST_EQUAL(first.adduct->getName(), "M+Na;1+")
  TEST_EQUAL(first.adduct->getEmpiricalFormula().toString(), "Na1")
  TEST_EQUAL(first.adduct->getCharge(), 1)
  TEST_TRUE(imported.at("HMDB:1").getMetaValue("description") == DataValue(StringList {"1", "2-Propanediol"}))
  TEST_EQUAL(imported.at("HMDB:1").getMetaValue("chemical_formula"), "C3H8O2")
  const auto& second = imported.at("HMDB:2").details.value_or_default();
  TEST_EQUAL(second.name, "new name")
  TEST_EQUAL(second.formula.value_or(""), "C6H12O6")
  TEST_FALSE(second.adduct.has_value())
  const auto& third = imported.at("HMDB:3").details.value_or_default();
  TEST_EQUAL(third.name, "single name")
  TEST_FALSE(third.formula.has_value())
  TEST_FALSE(third.adduct.has_value())
  TEST_EQUAL(imported.at("HMDB:3").getMetaValue("adduct"), "M-H;1-")
  TEST_FALSE(imported.at("HMDB:4").details.has_value())
  TEST_EQUAL(imported.at("HMDB:4").getMetaValue("adduct"), "no adduct")
  const auto& several = imported.at("HMDB:5").details.value_or_default();
  TEST_EQUAL(several.name, "")
  TEST_EQUAL(several.formula.value_or(""), "C26H52N1O7P1")
  ABORT_IF(! several.adduct)
  TEST_EQUAL(several.adduct->getName(), "M+H;1+")
  TEST_EQUAL(imported.at("HMDB:7").details.value_or_default().identifiers.size(), 2)
  TEST_EQUAL(imported.at("HMDB:7").details.value_or_default().name, "")
  TEST_EQUAL(imported.at("HMDB:9").details.value_or_default().name, "only")

  // Export writes the details as identification:* values next to the meta values; importing that again changes nothing.
  std::vector<ProteinIdentification> proteins2;
  PeptideIdentificationList peptides2;
  IdentificationDataConverter::exportIDs(data, proteins2, peptides2);
  ID again;
  IdentificationDataConverter::importIDs(again, proteins2, peptides2);
  const auto reimported = matches(again);
  ABORT_IF(reimported.size() != 7)
  for (const auto& [representation, match] : imported)
    TEST_TRUE(reimported.at(representation).details == match.details)
}
END_SECTION
START_SECTION((static std::vector<std::string> exportIDs(const IdentificationData& data, std::vector<ProteinIdentification>& proteins, PeptideIdentificationList& peptides, IdentificationDataAdapter::LossPolicy policy, bool export_ids_wo_scores = false)))
{
  using Policy = IdentificationDataAdapter::LossPolicy;
  // an RNA run that the idXML convention holds completely: nothing is lost
  {
    std::vector<ProteinIdentification> proteins;
    PeptideIdentificationList peptides;
    TEST_TRUE(IdentificationDataConverter::exportIDs(fixture(ID::MoleculeKind::OLIGONUCLEOTIDE), proteins, peptides, Policy::REJECT).empty())
    ABORT_IF(peptides.size() != 1 || peptides[0].getHits().size() != 1)
    TEST_EQUAL(peptides[0].getHits()[0].getMetaValue("label"), "ACUGp")
  }
  // a second score (e.g. a q-value after FDR): its values are meta values, its definition is lost
  for (const auto kind : {ID::MoleculeKind::PEPTIDE, ID::MoleculeKind::OLIGONUCLEOTIDE})
  {
    auto data = fixture(kind);
    auto& run = data.getRun("search");
    ID::ScoreDefinition qvalue;
    qvalue.name = "q-value";
    qvalue.higher_better = false;
    run.setScore(run.getSources()[0].identifications[0].getMatches()[0].getId(), run.addScore(qvalue), 0.01);
    const std::string message = "Legacy export cannot retain complete secondary score definitions: search";
    std::vector<ProteinIdentification> proteins;
    PeptideIdentificationList peptides;
    TEST_EXCEPTION_WITH_MESSAGE(Exception::InvalidParameter, IdentificationDataConverter::exportIDs(data, proteins, peptides, Policy::REJECT), message)
    TEST_TRUE(proteins.empty() && peptides.empty())
    TEST_EQUAL(ListUtils::concatenate(IdentificationDataConverter::exportIDs(data, proteins, peptides, Policy::ALLOW), "|"), message)
    ABORT_IF(peptides.size() != 1 || peptides[0].getHits().size() != 1)
    TEST_REAL_SIMILAR(peptides[0].getHits()[0].getMetaValue("q-value"), 0.01)
  }
  // RNA: a source identifier and database metadata (here of a second database) are not written
  {
    auto data = fixture(ID::MoleculeKind::OLIGONUCLEOTIDE);
    auto& run = data.getRun("search");
    ID::SourceFile source;
    source.identifier = "raw_1";
    source.path = "other.mzML";
    run.addSource(source);
    ID::Database database;
    database.path = "contaminants";
    database.setMetaValue("origin", "cRAP");
    run.addDatabase(database);
    std::vector<ProteinIdentification> proteins;
    PeptideIdentificationList peptides;
    TEST_EXCEPTION(Exception::InvalidParameter, IdentificationDataConverter::exportIDs(data, proteins, peptides, Policy::REJECT))
    TEST_EQUAL(ListUtils::concatenate(IdentificationDataConverter::exportIDs(data, proteins, peptides, Policy::ALLOW), "|"),
               "Legacy export can name only one database per run: search|Legacy export cannot retain database metadata: search|"
               "Legacy export cannot retain source identifiers: search")
    TEST_EQUAL(peptides.size(), 1)
  }
}
END_SECTION
START_SECTION(([EXTRA] RNA mzTab calculated m/z includes the assigned adduct))
{
  auto data = fixture(ID::MoleculeKind::OLIGONUCLEOTIDE);
  auto& run = data.getRun("search");
  const auto& match = run.getSources()[0].identifications[0].getMatches()[0];
  ID::MatchData sodium = match.getData();
  sodium.charge = -2;
  // the adduct of the ion, as NucleicAcidSearchEngine stores "Na:+" for charge -2: [M+Na-3H]2-
  sodium.details.emplace().adduct = AdductInfo("Na:+", EmpiricalFormula("Na") + EmpiricalFormula("H") * -3, -2);
  run.replaceMatch(match.getId(), sodium, run.getScores(match));
  const auto rows = IdentificationDataConverter::exportMzTab(data).getOSMSectionRows();
  TEST_EQUAL(rows.size(), 1);
  TEST_REAL_SIMILAR(rows[0].calc_mass_to_charge.get(),
                    (NASequence::fromString("ACUGp").getMonoWeight(NASequence::Full, -2) + sodium.details->adduct->getMassShift()) / 2);
  // sodium in place of a proton
  TEST_REAL_SIMILAR(rows[0].calc_mass_to_charge.get(), (NASequence::fromString("ACUGp").getMonoWeight(NASequence::Full, -2)
                                                        + EmpiricalFormula("Na").getMonoWeight() - EmpiricalFormula("H").getMonoWeight()) / 2);
}
END_SECTION
START_SECTION(([EXTRA] caller-selected observation and match metadata use generic optional columns))
{
  auto data = fixture(ID::MoleculeKind::OLIGONUCLEOTIDE);
  auto& run = data.getRun("search");
  const auto& query = run.getSources()[0].identifications[0];
  ID::Observation observation = query.getObservation();
  observation.setMetaValue("precursor_percentage", 25.0);
  observation.setMetaValue("shared_value", "observation");
  observation.setMetaValue("unselected", "not exported");
  run.replaceObservation(query.getId(), observation);
  const auto& match = query.getMatches()[0];
  ID::MatchData data_with_meta = match.getData();
  data_with_meta.charge = -2;
  data_with_meta.setMetaValue("isotope_offset", 1);
  data_with_meta.setMetaValue("shared_value", "match");
  data_with_meta.details.emplace().adduct = AdductInfo("Na:+", EmpiricalFormula("Na") + EmpiricalFormula("H") * -3, -2);
  run.replaceMatch(match.getId(), data_with_meta, run.getScores(match));
  const auto table = IdentificationDataConverter::exportMzTab(data,
    {"precursor_percentage", "shared_value", "missing_key"}, {"isotope_offset", "shared_value"});
  const auto rows = table.getOSMSectionRows();
  TEST_EQUAL(rows.size(), 1)
  ABORT_IF(rows.empty())
  std::map<std::string, MzTabString> columns;
  for (const auto& column : rows[0].opt_) columns.emplace(column.first, column.second);
  TEST_EQUAL(columns.size(), 5)
  TEST_REAL_SIMILAR(StringUtils::toDouble(columns.at("opt_global_precursor_percentage").get()), 25.0)
  TEST_EQUAL(columns.at("opt_global_isotope_offset").get(), "1")
  TEST_EQUAL(columns.at("opt_global_adduct").get(), "Na:+")
  TEST_EQUAL(columns.at("opt_global_shared_value").get(), "match")
  TEST_TRUE(columns.at("opt_global_missing_key").isNull())
  TEST_FALSE(columns.contains("opt_global_unselected"))
  TEST_FALSE(run.getSources()[0].identifications[0].getMatches()[0].metaValueExists("precursor_percentage"))
  // without selected keys, a match has only its adduct column
  const auto plain = IdentificationDataConverter::exportMzTab(data).getOSMSectionRows();
  ABORT_IF(plain.size() != 1)
  TEST_EQUAL(plain[0].opt_.size(), 1)
  TEST_EQUAL(plain[0].opt_[0].first, "opt_global_adduct")
}
END_SECTION
START_SECTION(([EXTRA] sparse RNA scores serialize all declared columns across runs))
{
  // the runs of a dataset share one score schema, and every candidate has the primary score ("score1"); only the
  // second match (in the first run) has "score2"
  ID data;
  const std::vector<std::string> sequences {"AAA", "AAC", "AAU"};
  for (Size r = 0; r < 2; ++r)
  {
    auto& run = data.addRun("search" + std::to_string(r + 1), ID::MoleculeKind::OLIGONUCLEOTIDE);
    ID::ScoreDefinition score1, score2;
    score1.name = "score1";
    score2.name = "score2";
    score2.higher_better = false;
    run.setPrimaryScore(run.addScore(score1));
    run.addScore(score2);
    ID::RunSettings settings;
    settings.software = "engine";
    run.setSettings(settings);
    ID::Database database;
    database.path = "database";
    const auto database_id = run.addDatabase(database);
    ID::SourceFile source;
    source.path = "run" + std::to_string(r + 1) + ".mzML";
    const auto source_id = run.addSource(source);
    std::vector<ID::DatabaseSequence> parents;
    for (Size i = (r == 0 ? 0 : 2); i < (r == 0 ? 2 : 3); ++i)
    {
      ID::Observation observation;
      observation.data_id = "scan=" + std::to_string(i);
      observation.rt = 20;
      observation.mz = 500;
      const auto query = run.addIdentification(source_id, observation);
      ID::MatchData match;
      match.representation = sequences[i];
      match.encoding = ID::Encoding::NA_SEQUENCE;
      match.charge = -2;
      match.target_decoy = ID::TargetDecoy::TARGET;
      match.sequence_evidence.push_back({database_id, "rna" + std::to_string(i), 0, 2, '[', ']'});
      run.addMatch(query, match, {i == 0 ? 1.0 : i == 1 ? 42.0 : 7.0, i == 1 ? std::optional<double> {3.0} : std::nullopt});
      ID::DatabaseSequence parent;
      parent.database = database_id;
      parent.accession = "rna" + std::to_string(i);
      parent.sequence = sequences[i];
      parent.target_decoy = ID::TargetDecoy::TARGET;
      parents.push_back(parent);
    }
    run.setDatabaseSequences(parents);
  }

  const auto table = IdentificationDataConverter::exportMzTab(data);
  std::string filename;
  NEW_TMP_FILE(filename)
  MzTabFile().store(filename, table);
  checkRNAColumns(filename, 3);
  const auto& definitions = table.getMetaData().osm_search_engine_score;
  TEST_EQUAL(definitions.size(), 2)
  const auto& rows = table.getOSMSectionRows();
  TEST_EQUAL(rows.size(), 3)
  ABORT_IF(rows.size() != 3)
  for (Size i = 0; i < rows.size(); ++i)
  {
    const auto& scores = rows[i].search_engine_score;
    TEST_EQUAL(scores.size(), 2)
    for (const auto& [index, definition] : definitions)
    {
      if (definition.getName() == "score1")
      {
        TEST_REAL_SIMILAR(scores.at(index).get(), i == 0 ? 1.0 : i == 1 ? 42.0 : 7.0)
      }
      else if (i == 1)
      {
        TEST_REAL_SIMILAR(scores.at(index).get(), 3.0)
      }
      else
      {
        TEST_TRUE(scores.at(index).isNull())
      }
    }
  }
}
END_SECTION
START_SECTION(([EXTRA] RNA export writes the searched modifications of all runs))
{
  // fixed and variable modifications as NucleicAcidSearchEngine records them in the search settings of each run
  ID data;
  const std::vector<std::pair<std::vector<std::string>, std::vector<std::string>>> searched {
    {{"m5C", "Gm"}, {"m1A"}}, {{"m5C"}, {"m6A", "m1A"}}};
  for (Size r = 0; r < searched.size(); ++r)
  {
    auto& run = data.addRun("search" + std::to_string(r + 1), ID::MoleculeKind::OLIGONUCLEOTIDE);
    ID::ScoreDefinition score;
    score.name = "score";
    run.setPrimaryScore(run.addScore(score));
    ID::RunSettings settings;
    settings.software = "engine";
    settings.search.fixed_modifications = searched[r].first;
    settings.search.variable_modifications = searched[r].second;
    run.setSettings(settings);
    ID::SourceFile source;
    source.path = "run" + std::to_string(r + 1) + ".mzML";
    const auto source_id = run.addSource(source);
    ID::Observation observation;
    observation.data_id = "scan=1";
    observation.rt = 20;
    observation.mz = 500;
    ID::MatchData match;
    match.representation = "AAU";
    match.encoding = ID::Encoding::NA_SEQUENCE;
    match.charge = -2;
    match.target_decoy = ID::TargetDecoy::TARGET;
    run.addMatch(run.addIdentification(source_id, observation), match, {1.0});
  }

  const auto table = IdentificationDataConverter::exportMzTab(data);
  // each modification once, in alphabetical order
  const auto names = [](const std::map<Size, MzTabModificationMetaData>& mods) {
    std::vector<std::string> result;
    for (const auto& [index, mod] : mods)
    {
      TEST_EQUAL(index, result.size() + 1)
      result.push_back(mod.modification.getName());
    }
    return ListUtils::concatenate(result, ",");
  };
  TEST_EQUAL(names(table.getMetaData().fixed_mod), "Gm,m5C")
  TEST_EQUAL(names(table.getMetaData().variable_mod), "m1A,m6A")

  std::string filename;
  NEW_TMP_FILE(filename)
  MzTabFile().store(filename, table);
  std::vector<std::string> lines;
  for (const auto& line : TextFile(filename))
    if (StringUtils::hasPrefix(line, "MTD\tfixed_mod") || StringUtils::hasPrefix(line, "MTD\tvariable_mod")) lines.push_back(line);
  const auto expected = [](const std::string& key, const std::string& name) {
    MzTabParameter parameter;
    parameter.setName(name);
    return "MTD\t" + key + "\t" + parameter.toCellString();
  };
  TEST_EQUAL(lines.size(), 4)
  ABORT_IF(lines.size() != 4)
  TEST_STRING_EQUAL(lines[0], expected("fixed_mod[1]", "Gm"))
  TEST_STRING_EQUAL(lines[1], expected("fixed_mod[2]", "m5C"))
  TEST_STRING_EQUAL(lines[2], expected("variable_mod[1]", "m1A"))
  TEST_STRING_EQUAL(lines[3], expected("variable_mod[2]", "m6A"))
}
END_SECTION
START_SECTION(([EXTRA] tied RNA matches with missing q-values serialize after FDR))
{
  ID data;
  auto& run = data.addRun("search", ID::MoleculeKind::OLIGONUCLEOTIDE);
  ID::ScoreDefinition hyperscore;
  hyperscore.name = "hyperscore";
  run.setPrimaryScore(run.addScore(hyperscore));
  ID::Database database;
  database.path = "database";
  const auto database_id = run.addDatabase(database);
  ID::SourceFile source;
  source.path = "ties.mzML";
  ID::Observation observation;
  observation.data_id = "scan=1";
  observation.rt = 20;
  observation.mz = 500;
  const auto query = run.addIdentification(run.addSource(source), observation);
  std::vector<ID::DatabaseSequence> parents;
  for (const std::string sequence : {"AAC", "ACA"})
  {
    ID::MatchData match;
    match.representation = sequence;
    match.encoding = ID::Encoding::NA_SEQUENCE;
    match.charge = -2;
    match.target_decoy = ID::TargetDecoy::TARGET;
    match.sequence_evidence.push_back({database_id, sequence, 0, 2, '[', ']'});
    run.addMatch(query, match, {42.0});
    ID::DatabaseSequence parent;
    parent.database = database_id;
    parent.accession = sequence;
    parent.sequence = sequence;
    parent.target_decoy = ID::TargetDecoy::TARGET;
    parents.push_back(parent);
  }
  run.setDatabaseSequences(parents);
  FalseDiscoveryRate fdr;
  auto params = fdr.getParameters();
  params.setValue("use_all_hits", "false");
  fdr.setParameters(params);
  const auto qvalue = fdr.applyToObservationMatches(data, hyperscore);
  const auto& scored = data.getRun("search");
  Size scored_matches = 0;
  for (const auto& match : scored.getSources()[0].identifications[0].getMatches())
    scored_matches += scored.getScore(match.getId(), scored.findScore(qvalue)).has_value();
  TEST_EQUAL(scored_matches, 1)

  const auto table = IdentificationDataConverter::exportMzTab(data);
  std::string filename;
  NEW_TMP_FILE(filename)
  MzTabFile().store(filename, table);
  checkRNAColumns(filename, 2);
  Size null_qvalues = 0;
  for (const auto& row : table.getOSMSectionRows())
  {
    TEST_EQUAL(row.search_engine_score.size(), 2)
    for (const auto& [index, definition] : table.getMetaData().osm_search_engine_score)
    {
      const auto& value = row.search_engine_score.at(index);
      if (definition.getName() == "hyperscore")
      {
        TEST_REAL_SIMILAR(value.get(), 42.0)
      }
      else
      {
        TEST_EQUAL(definition.getName(), qvalue.name)
        null_qvalues += value.isNull();
        if (! value.isNull())
        {
          TEST_REAL_SIMILAR(value.get(), 0.0)
        }
      }
    }
  }
  TEST_EQUAL(null_qvalues, 1)
}
END_SECTION
START_SECTION((feature ownership survives copies and reduced - data export including empty queries))
{
  FeatureMap map;
  map.resize(1);
  map[0].getSubordinates().resize(1);
  map.getIdentificationData() = fixture();
  auto& run = map.getIdentificationData().getRun("search");
  const auto& query = run.getSources()[0].identifications[0];
  ID::MatchReference link {run.getUuid(), query.getMatches()[0].getId()};
  map[0].getSubordinates()[0].addIDMatch(link);
  ID::Observation empty;
  empty.data_id = "scan=43";
  auto empty_id = run.addIdentification(run.getSourceId(0), empty);
  map[0].addIDQuery({run.getUuid(), empty_id});
  auto copy = map;
  TEST_EQUAL(copy == map, true);
  TEST_EQUAL(copy.getUnassignedIDMatches().empty(), true);
  TEST_EQUAL(copy[0].getSubordinates()[0].getAnnotationState(copy.getIdentificationData()) == BaseFeature::AnnotationState::FEATURE_ID_SINGLE, true);
  IdentificationDataConverter::exportFeatureIDs(copy, false);
  TEST_EQUAL(copy[0].getPeptideIdentifications().size(), 1);
  TEST_EQUAL(copy[0].getPeptideIdentifications()[0].getHits().empty(), true);
  TEST_EQUAL(copy[0].getSubordinates()[0].getPeptideIdentifications()[0].getHits().size(), 1);
  IdentificationDataConverter::exportFeatureIDs(copy, true);
  TEST_EQUAL(copy.getIdentificationData().empty(), true);
  TEST_EQUAL(copy[0].getIDQueries().empty(), true);
  TEST_EQUAL(copy[0].getSubordinates()[0].getIDMatches().empty(), true);
  IdentificationDataConverter::importFeatureIDs(copy, true);
  TEST_EQUAL(copy[0].getPeptideIdentifications().empty(), true);
  TEST_EQUAL(copy.getIdentificationData().getRuns().front().getNumberOfIdentifications(), 2);
}
END_SECTION
START_SECTION((RNA feature conversion retains subordinate and empty - query associations))
{
  FeatureMap map;
  map.resize(1);
  map[0].getSubordinates().resize(1);
  map.getIdentificationData() = fixture(ID::MoleculeKind::OLIGONUCLEOTIDE);
  auto& run = map.getIdentificationData().getRun("search");
  const auto& query = run.getSources()[0].identifications[0];
  map[0].getSubordinates()[0].addIDMatch({run.getUuid(), query.getMatches()[0].getId()});
  ID::Observation empty;
  empty.data_id = "scan=empty";
  map[0].addIDQuery({run.getUuid(), run.addIdentification(run.getSourceId(0), empty)});
  IdentificationDataConverter::exportFeatureIDs(map, true);
  TEST_EQUAL(map[0].getPeptideIdentifications().size(), 1);
  TEST_EQUAL(map[0].getPeptideIdentifications()[0].getHits().empty(), true);
  TEST_EQUAL(map[0].getSubordinates()[0].getPeptideIdentifications()[0].getHits()[0].getMetaValue("label"), "ACUGp");
  IdentificationDataConverter::importFeatureIDs(map, true);
  TEST_EQUAL(map.getIdentificationData().getRuns().front().getMoleculeKind() == ID::MoleculeKind::OLIGONUCLEOTIDE, true);
  TEST_EQUAL(map[0].getIDQueries().size(), 1);
  TEST_EQUAL(map[0].getSubordinates()[0].getIDMatches().size(), 1);
  TEST_EQUAL(map.getUnassignedIDMatches().empty(), true);
}
END_SECTION
START_SECTION((merging independent identically named runs preserves stable associations))
{
  auto left = fixture();
  auto right = fixture();
  const auto uuid = right.getRuns().front().getUuid();
  left.merge(right);
  TEST_EQUAL(left.getRuns().size(), 2);
  TEST_EQUAL(left.findRunByUuid(uuid)->getIdentifier(), "search#2");
  TEST_EQUAL(left.findRunByUuid(uuid)->getNumberOfMatches(), 1);
  auto copy = left;
  left.merge(copy);
  TEST_EQUAL(left == copy, true);
}
END_SECTION
START_SECTION(([EXTRA] maps: linked and unassigned identifications follow their peptide identifications))
{
  FeatureMap features;
  FeatureXMLFile().load(OPENMS_GET_TEST_DATA_PATH("MQEvidence_3.featureXML"), features);
  checkLinks(features);
  ConsensusMap consensus;
  ConsensusXMLFile().load(OPENMS_GET_TEST_DATA_PATH("ExperimentalDesign_ProteomicsLFQ_1_subset_out.consensusXML"), consensus);
  checkLinks(consensus);

  // read access converts a copy, maps without peptide identifications are used as they are
  std::optional<ConsensusMap> converted;
  const auto& view = IdentificationDataConverter::withIdentificationData(consensus, converted);
  TEST_TRUE(converted.has_value() && &view == &*converted)
  TEST_TRUE(IdentificationDataConverter::hasPeptideIdentifications(consensus))
  TEST_TRUE(! view.getIdentificationData().empty())
  std::optional<ConsensusMap> again;
  TEST_TRUE(&IdentificationDataConverter::withIdentificationData(view, again) == &view && ! again)
  // both models at once are rejected
  ConsensusMap both = *converted;
  both.getUnassignedPeptideIdentifications() = consensus.getUnassignedPeptideIdentifications();
  TEST_EXCEPTION(Exception::InvalidParameter, IdentificationDataConverter::withIdentificationData(both, again))
  TEST_EXCEPTION(Exception::InvalidParameter, IdentificationDataConverter::moveToIdentificationData(both))

  // the reverse, for code that writes peptide identifications: maps without identification data are used as they are
  std::optional<ConsensusMap> legacy;
  TEST_TRUE(&IdentificationDataConverter::withPeptideIdentifications(consensus, legacy) == &consensus && ! legacy)
  const auto& exported = IdentificationDataConverter::withPeptideIdentifications(view, legacy);
  TEST_TRUE(legacy.has_value() && &exported == &*legacy)
  TEST_TRUE(exported.getIdentificationData().empty() && IdentificationDataConverter::hasPeptideIdentifications(exported))
  TEST_EQUAL(exported.getUnassignedPeptideIdentifications().size(), consensus.getUnassignedPeptideIdentifications().size())
  TEST_EXCEPTION_WITH_MESSAGE(Exception::InvalidParameter, IdentificationDataConverter::withPeptideIdentifications(both, legacy),
                              "The map has peptide identifications and identification data; it can hold its identifications in "
                              "one of them only. Convert the identification data into peptide identifications "
                              "(IdentificationDataConverter::exportFeatureIDs() or exportConsensusIDs() with clear_original = true), "
                              "or clear one of the two")
}
END_SECTION

START_SECTION(([EXTRA] a map with peptide identifications and identification data is not imported))
{
  // The map holds matches (e.g. of AccurateMassSearch) and gets peptide identifications (e.g. of IDMapper).
  FeatureMap map;
  map.resize(1);
  map.getIdentificationData() = fixture();
  IdentificationDataConverter::exportFeatureIDs(map, true);
  map.getIdentificationData() = fixture(ID::MoleculeKind::OLIGONUCLEOTIDE);
  const auto original = map;
  TEST_EQUAL(map.getUnassignedPeptideIdentifications().size(), 1)
  TEST_EXCEPTION(Exception::InvalidParameter, IdentificationDataConverter::importFeatureIDs(map))
  TEST_EXCEPTION(Exception::InvalidParameter, IdentificationDataConverter::importFeatureIDs(map, false))
  TEST_TRUE(map == original)
  ConsensusMap consensus;
  consensus.getProteinIdentifications() = map.getProteinIdentifications();
  consensus.getUnassignedPeptideIdentifications() = map.getUnassignedPeptideIdentifications();
  consensus.getIdentificationData() = map.getIdentificationData();
  TEST_EXCEPTION(Exception::InvalidParameter, IdentificationDataConverter::importConsensusIDs(consensus))
  TEST_EQUAL(consensus.getUnassignedPeptideIdentifications().size(), 1)
}
END_SECTION
START_SECTION(([EXTRA] the score type of an RNA run is that of its identifications with hits))
{
  const auto from_legacy = [](const std::vector<ProteinIdentification>& proteins, const PeptideIdentificationList& peptides) {
    ID data;
    IdentificationDataConverter::importIDs(data, proteins, peptides);
    return data;
  };
  std::vector<ProteinIdentification> proteins;
  PeptideIdentificationList scored;
  IdentificationDataConverter::exportIDs(fixture(ID::MoleculeKind::OLIGONUCLEOTIDE), proteins, scored);
  ABORT_IF(scored.size() != 1 || scored[0].getHits().size() != 1)
  // A spectrum without hits comes first, without a score type or with another one.
  for (const std::string score_type : {"", "other"})
  {
    auto empty = scored[0];
    empty.setHits({});
    empty.setSpectrumReference("scan=41");
    empty.setScoreType(score_type);
    empty.setHigherScoreBetter(false);
    const auto data = from_legacy(proteins, {empty, scored[0]});
    TEST_EQUAL(data.getRuns().size(), 1)
    const auto& run = data.getRuns()[0];
    TEST_EQUAL(run.getNumberOfIdentifications(), 2)
    TEST_TRUE(run.getPrimaryScore().has_value())
    ABORT_IF(! run.getPrimaryScore())
    TEST_EQUAL(run.getScoreDefinition(*run.getPrimaryScore()).name, "score")
    TEST_TRUE(run.getScoreDefinition(*run.getPrimaryScore()).higher_better)
    const auto& identifications = run.getSources()[0].identifications;
    TEST_EQUAL(identifications[0].getMatches().size(), 0)
    ABORT_IF(identifications[1].getMatches().size() != 1)
    TEST_REAL_SIMILAR(*run.getScore(identifications[1].getMatches()[0].getId(), *run.getPrimaryScore()), 99.0)
  }
  // Hits with different score types cannot share a run: rejected, not stored without their scores.
  for (const std::string score_type : {"", "other"})
  {
    auto other = scored[0];
    other.setSpectrumReference("scan=43");
    other.setScoreType(score_type);
    TEST_EXCEPTION(Exception::InvalidParameter, from_legacy(proteins, {other, scored[0]}))
    TEST_EXCEPTION(Exception::InvalidParameter, from_legacy(proteins, {scored[0], other}))
  }
  // A run without any hits has no scores.
  auto empty = scored[0];
  empty.setHits({});
  const auto data = from_legacy(proteins, {empty});
  TEST_TRUE(! data.getRuns()[0].getPrimaryScore())
}
END_SECTION
START_SECTION(([EXTRA] a score that is not finite is rejected with the name of its spectrum))
{
  for (const auto kind : {ID::MoleculeKind::PEPTIDE, ID::MoleculeKind::OLIGONUCLEOTIDE})
    for (const double score : {std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity()})
    {
      std::vector<ProteinIdentification> proteins;
      PeptideIdentificationList peptides;
      IdentificationDataConverter::exportIDs(fixture(kind), proteins, peptides);
      ABORT_IF(peptides.size() != 1 || peptides[0].getHits().size() != 1)
      peptides[0].getHits()[0].setScore(score);
      std::string message;
      try
      {
        ID data;
        IdentificationDataConverter::importIDs(data, proteins, peptides);
      }
      catch (const Exception::InvalidParameter& error)
      {
        message = error.what();
      }
      TEST_TRUE(message.find("The score 'score' of a hit is not finite") != std::string::npos)
      TEST_TRUE(message.find("spectrum 'scan=42'") != std::string::npos)
      TEST_TRUE(message.find(kind == ID::MoleculeKind::PEPTIDE ? "PEPM(Oxidation)K" : "ACUGp") != std::string::npos)
    }
}
END_SECTION
START_SECTION((static IdentificationData::DatabaseId importSequences(IdentificationData::Run & run,
                                                                     const IdentificationData::Database& database,
                                                                     const std::vector<FASTAFile::FASTAEntry>& fasta,
                                                                     const std::string& decoy_pattern = "")))
{
  ID data;
  auto& run = data.addRun("RNA", ID::MoleculeKind::OLIGONUCLEOTIDE);
  ID::Database database;
  database.path = "combined.fasta";
  // Two concatenated files list the same entry.
  const std::vector<FASTAFile::FASTAEntry> fasta {{"tRNA", "first", "ACUG"}, {"DECOY_tRNA", "", "GUCA"}, {"tRNA", "second", "ACUG"}};
  const auto id = IdentificationDataConverter::importSequences(run, database, fasta, "DECOY_");
  ABORT_IF(! run.getDatabaseSequences())
  TEST_EQUAL(run.getDatabaseSequences()->size(), 2)
  TEST_EQUAL((*run.getDatabaseSequences())[0].description, "first")
  TEST_TRUE((*run.getDatabaseSequences())[1].target_decoy == ID::TargetDecoy::DECOY)
  // adding the same entries again changes nothing; other entries are added
  TEST_TRUE(IdentificationDataConverter::importSequences(run, database, fasta, "DECOY_") == id)
  TEST_EQUAL(run.getDatabaseSequences()->size(), 2)
  IdentificationDataConverter::importSequences(run, database, {{"rRNA", "", "AAAA"}});
  TEST_EQUAL(run.getDatabaseSequences()->size(), 3)
  // the same identifier with another sequence is an error
  TEST_EXCEPTION_WITH_MESSAGE(Exception::InvalidParameter, IdentificationDataConverter::importSequences(run, database, {{"tRNA", "", "ACUGG"}}),
                              "The FASTA database has entries with the identifier 'tRNA' and different sequences")
  TEST_EQUAL(run.getDatabaseSequences()->size(), 3)
}
END_SECTION
END_TEST
