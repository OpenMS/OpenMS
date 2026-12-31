// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/CHEMISTRY/EmpiricalFormula.h>
#include <OpenMS/FORMAT/ConsensusXMLFile.h>
#include <OpenMS/FORMAT/FeatureXMLFile.h>
#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/FORMAT/MzTabM.h>
#include <OpenMS/KERNEL/ConsensusMap.h>
#include <OpenMS/KERNEL/FeatureMap.h>
#include <OpenMS/METADATA/ID/IdentificationData.h>
#include <OpenMS/METADATA/ID/IdentificationDataAdapter.h>
#include <OpenMS/METADATA/ID/IdentificationDataConverter.h>
#include <OpenMS/test_config.h>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iterator>
#include <map>
#include <set>
#include <sstream>
#include <tuple>

// Migration of OpenMS 3.6 .oms files: identifications that OpenMS 3.6 converted from .oms test files the way the
// migration notes (doc/openms/docs/manual/develop/identification-data.md) tell users to convert theirs
// (IdentificationDataMigration36_*; data/README.IdentificationDataMigration36.txt says how they were made). They must
// load with the current readers and survive a native bundle, and they must agree with the native fixtures that were
// converted from the same .oms files wherever both routes keep a value. Where the routes keep a value differently, the
// checks say so.

using namespace OpenMS;
using ID = IdentificationData;

namespace
{
std::string topp(const std::string& name)
{ return OPENMS_GET_TEST_DATA_PATH("../../../topp/" + name); }

/// A new temporary file name (NEW_TMP_FILE names files by source line, so a helper needs a counter).
std::string temporary(const std::string& extension)
{
  static Size count = 0;
  std::string path;
  NEW_TMP_FILE_EXT(path, "_" + std::to_string(++count) + extension)
  return path;
}

/// The queries of a run, in source and query order.
std::vector<const ID::Identification*> queries(const ID::Run& run)
{
  std::vector<const ID::Identification*> result;
  for (const auto& source : run.getSources())
    for (const auto& query : source.identifications)
      result.push_back(&query);
  return result;
}

/// Store @p data as .idparquet with FileHandler and load it again.
ID throughBundle(const ID& data)
{
  const auto path = temporary(".idparquet");
  FileHandler().storeIdentifications(path, data, {FileTypes::IDPARQUET});
  ID loaded;
  FileHandler().loadIdentifications(path, loaded, {FileTypes::IDPARQUET});
  return loaded;
}

/// Equal up to the precision of the XML formats of OpenMS 3.6, which wrote 15 significant digits.
bool close(double left, double right)
{ return std::fabs(left - right) <= 1e-12 * std::max(std::fabs(left), std::fabs(right)); }

bool close(const std::optional<double>& left, const std::optional<double>& right)
{ return left.has_value() == right.has_value() && (! left || close(*left, *right)); }

bool close(const std::vector<std::optional<double>>& left, const std::vector<std::optional<double>>& right)
{ return std::equal(left.begin(), left.end(), right.begin(), right.end(), [](const auto& a, const auto& b) { return close(a, b); }); }

/// A compound candidate as both routes describe it: database identifier, name, formula, adduct, charge and scores.
struct Compound
{
  std::string identifier, name, formula, adduct;
  Int charge = 0;
  double ppm = 0, dalton = 0;
};

std::string text(const Compound& compound)
{
  std::ostringstream out;
  out.precision(17);
  out << compound.identifier << " | " << compound.name << " | " << compound.formula << " | " << compound.adduct << " | " << compound.charge << " | "
      << compound.ppm << " | " << compound.dalton;
  return out.str();
}

/**
  A candidate of the 3.6 route, in the AccurateMassSearch convention of idXML: the database identifier is the label, and
  the second score is a meta value. Name, formula and adduct are meta values too ("description", "chemical_formula",
  "adduct"), which import turns into molecule details.
*/
Compound migratedCompound(const ID::Run& run, const ID::Match& match)
{
  Compound result;
  result.identifier = match.representation;
  const auto& details = match.details.value_or_default();
  result.name = details.name;
  result.formula = EmpiricalFormula(details.formula.value_or("")).toString();
  result.adduct = details.adduct ? details.adduct->getName() : "";
  result.charge = match.charge;
  result.ppm = *run.getScores(match).at(0);
  result.dalton = static_cast<double>(match.getMetaValue("MassErrorDaScore"));
  return result;
}

/// A candidate of the native fixture: molecule details, the Da error as its second score.
Compound nativeCompound(const ID::Run& run, const ID::Match& match)
{
  Compound result;
  const auto& details = match.details.value_or_default();
  result.identifier = details.identifiers.empty() ? "" : details.identifiers.front().accession;
  result.name = details.name;
  result.formula = EmpiricalFormula(details.formula.value_or("")).toString();
  result.adduct = details.adduct ? details.adduct->getName() : "";
  result.charge = match.charge;
  const auto scores = run.getScores(match);
  result.ppm = *scores.at(0);
  result.dalton = *scores.at(1);
  return result;
}

/// The candidates that the features of a map link, per feature (unique ID), sorted by all but the scores.
std::map<UInt64, std::vector<Compound>> linkedCompounds(const FeatureMap& map, Compound (*describe)(const ID::Run&, const ID::Match&))
{
  std::map<UInt64, std::vector<Compound>> result;
  const auto& data = map.getIdentificationData();
  for (const auto& feature : map)
  {
    auto& compounds = result[feature.getUniqueId()];
    for (const auto& link : feature.getIDMatches())
    {
      const auto& run = *data.findRunByUuid(link.run_uuid);
      compounds.push_back(describe(run, run.getMatch(link.match)));
    }
    std::sort(compounds.begin(), compounds.end(), [](const auto& left, const auto& right) {
      return std::tie(left.identifier, left.adduct, left.name, left.formula, left.charge)
             < std::tie(right.identifier, right.adduct, right.name, right.formula, right.charge);
    });
  }
  return result;
}

/// The number of linked candidates that differ between two maps, and the first difference.
std::pair<Size, std::string> compoundDifferences(const std::map<UInt64, std::vector<Compound>>& left, const std::map<UInt64, std::vector<Compound>>& right)
{
  std::pair<Size, std::string> result;
  for (const auto& [feature, compounds] : left)
  {
    const auto found = right.find(feature);
    const auto& other = found == right.end() ? std::vector<Compound> {} : found->second;
    for (Size i = 0; i < std::max(compounds.size(), other.size()); ++i)
    {
      const bool same = i < compounds.size() && i < other.size() && compounds[i].identifier == other[i].identifier
                        && compounds[i].name == other[i].name && compounds[i].formula == other[i].formula
                        && compounds[i].adduct == other[i].adduct && compounds[i].charge == other[i].charge
                        && close(compounds[i].ppm, other[i].ppm) && close(compounds[i].dalton, other[i].dalton);
      if (same) continue;
      if (! result.first++)
        result.second = "feature " + std::to_string(feature) + ", candidate " + std::to_string(i) + ":\n  < "
                        + (i < compounds.size() ? text(compounds[i]) : "<none>") + "\n  > " + (i < other.size() ? text(other[i]) : "<none>");
    }
  }
  if (left.size() != right.size()) result.second += "\n  features: " + std::to_string(left.size()) + " != " + std::to_string(right.size());
  return result;
}
} // namespace

START_TEST(IdentificationDataMigration, "$Id$")

START_SECTION(([EXTRA] peptide idXML of OpenMS 3.6 (from IDMerger_6_input1.oms) loads and agrees with the native fixture))
{
  ID data;
  FileHandler().loadIdentifications(OPENMS_GET_TEST_DATA_PATH("IdentificationDataMigration36_IDMerger_6_input1.idXML"), data);
  TEST_EQUAL(data.getRuns().size(), 1)
  const auto& run = data.getRuns().front();
  TEST_TRUE(run.getMoleculeKind() == ID::MoleculeKind::PEPTIDE)
  TEST_EQUAL(run.getSettings().software, "OMSSA")
  TEST_EQUAL(run.getSettings().software_version, "2.1.4")
  TEST_EQUAL(run.getNumberOfIdentifications(), 29)
  TEST_EQUAL(run.getNumberOfMatches(), 29)
  TEST_EQUAL(run.getScoreDefinitions().size(), 1)
  TEST_EQUAL(run.getScoreDefinitions().front().name, "q-value")
  TEST_FALSE(run.getScoreDefinitions().front().higher_better)
  TEST_TRUE(run.getPrimaryScore() == run.getScoreId(0))
  TEST_EQUAL(run.getDatabases().size(), 1)
  TEST_EQUAL(run.getDatabases().front().path, "18Protein_SoCe_Tr_detergents_trace_target_decoy.fasta")
  TEST_EQUAL(run.getDatabaseSequences()->size(), 6)
  const auto& first = queries(run).front()->getMatches().front();
  TEST_EQUAL(first.representation, "SHC(Carbamidomethyl)IAEVEK")
  TEST_EQUAL(first.charge, 3)
  TEST_TRUE(first.target_decoy == ID::TargetDecoy::TARGET)
  TEST_TRUE(throughBundle(data) == data)

  // The native fixture was converted from the same .oms file.
  ID native;
  FileHandler().loadIdentifications(topp("IDMerger_6_input1.idparquet"), native);
  TEST_EQUAL(native.getRuns().size(), 1)
  const auto& fixture = native.getRuns().front();
  // 3.6 wrote the charges of the search as idXML lists them; the fixture has another notation of the same charges.
  // The importer of idXML keeps the score type of the protein list in the settings, the fixture in its inference
  // result (below).
  TEST_EQUAL(run.getSettings().search.charges, "1, 2, 3")
  TEST_EQUAL(fixture.getSettings().search.charges, "+1-+3")
  TEST_EQUAL(run.getSettings().getMetaValue("identification:legacy_protein_score_type").toString(), "FDR")
  TEST_EQUAL(run.getSettings().getMetaValue("identification:legacy_protein_higher_score_better").toString(), "false")
  auto settings = run.getSettings();
  settings.search.charges = fixture.getSettings().search.charges;
  settings.removeMetaValue("identification:legacy_protein_score_type");
  settings.removeMetaValue("identification:legacy_protein_higher_score_better");
  TEST_TRUE(settings == fixture.getSettings())
  TEST_TRUE(run.getScoreDefinitions() == fixture.getScoreDefinitions())
  TEST_TRUE(run.getDatabases() == fixture.getDatabases())
  // The proteins, in another order. The .oms file marked them as no decoys; 3.6 wrote that as 'target', the fixture
  // left their state unknown.
  auto sequences = *run.getDatabaseSequences(), fixture_sequences = *fixture.getDatabaseSequences();
  const auto by_accession = [](const auto& left, const auto& right) { return left.accession < right.accession; };
  std::sort(sequences.begin(), sequences.end(), by_accession);
  std::sort(fixture_sequences.begin(), fixture_sequences.end(), by_accession);
  TEST_EQUAL(sequences.size(), fixture_sequences.size())
  for (Size i = 0; i < std::min(sequences.size(), fixture_sequences.size()); ++i)
  {
    TEST_TRUE(sequences[i].target_decoy == ID::TargetDecoy::TARGET)
    TEST_TRUE(fixture_sequences[i].target_decoy == ID::TargetDecoy::UNKNOWN)
    sequences[i].target_decoy = ID::TargetDecoy::UNKNOWN;
    TEST_TRUE(sequences[i] == fixture_sequences[i])
  }
  TEST_EQUAL(run.getSources().size(), fixture.getSources().size())
  TEST_TRUE(run.getSources().front().file == fixture.getSources().front().file)
  const auto migrated_queries = queries(run), fixture_queries = queries(fixture);
  TEST_EQUAL(migrated_queries.size(), fixture_queries.size())
  for (Size i = 0; i < std::min(migrated_queries.size(), fixture_queries.size()); ++i)
  {
    const auto& query = *migrated_queries[i];
    const auto& expected = *fixture_queries[i];
    TEST_TRUE(close(query.rt, expected.rt))
    TEST_TRUE(close(query.mz, expected.mz))
    TEST_TRUE(query.isMetaEmpty() && expected.isMetaEmpty())
    // The .oms file kept the spectrum references 'RT=<rt>_MZ=<mz>' that its converter had made up for idXML without
    // them, and 3.6 wrote them to idXML. The fixture has none.
    TEST_EQUAL(expected.data_id, "")
    TEST_TRUE(query.data_id.starts_with("RT=") && query.data_id.contains("_MZ="))
    TEST_EQUAL(query.getMatches().size(), expected.getMatches().size())
    for (Size j = 0; j < std::min(query.getMatches().size(), expected.getMatches().size()); ++j)
    {
      const auto& match = query.getMatches()[j];
      // The fixture also keeps the target/decoy state of the .oms metadata as a meta value; the importer of idXML
      // keeps it only in target_decoy (export restores the meta value from it).
      ID::MatchData fixture_match = expected.getMatches()[j];
      TEST_EQUAL(fixture_match.getMetaValue("target_decoy").toString(), "target")
      fixture_match.removeMetaValue("target_decoy");
      TEST_TRUE(match.getData() == fixture_match)
      TEST_TRUE(close(run.getScores(match), fixture.getScores(expected.getMatches()[j])))
    }
  }
  // The fixture lists the proteins of the search in a legacy inference result; the importer of idXML keeps none for
  // the protein list of a search engine without protein scores, which export rebuilds from the database sequences.
  TEST_EQUAL(data.getInferenceResults().size(), 0)
  TEST_EQUAL(native.getInferenceResults().size(), 1)
  const auto& listed = native.getInferenceResults().front().proteins;
  TEST_EQUAL(listed.getScoreType(), "FDR")
  TEST_FALSE(listed.isHigherScoreBetter())
  std::vector<std::string> accessions, listed_accessions;
  for (const auto& sequence : sequences)
    accessions.push_back(sequence.accession);
  for (const auto& hit : listed.getHits())
    listed_accessions.push_back(hit.getAccession());
  std::sort(listed_accessions.begin(), listed_accessions.end());
  TEST_TRUE(accessions == listed_accessions)
}
END_SECTION

START_SECTION(([EXTRA] RNA idXML of OpenMS 3.6 (from JSONExporter_RNA.oms) loads as an oligonucleotide run))
{
  ID data;
  FileHandler().loadIdentifications(OPENMS_GET_TEST_DATA_PATH("IdentificationDataMigration36_JSONExporter_RNA.idXML"), data);
  TEST_EQUAL(data.getRuns().size(), 1)
  const auto& run = data.getRuns().front();
  TEST_TRUE(run.getMoleculeKind() == ID::MoleculeKind::OLIGONUCLEOTIDE)
  TEST_EQUAL(run.getSettings().software, "NucleicAcidSearchEngine")
  TEST_EQUAL(run.getNumberOfIdentifications(), 1)
  TEST_EQUAL(run.getNumberOfMatches(), 1)
  TEST_EQUAL(run.getScoreDefinitions().size(), 1)
  TEST_EQUAL(run.getScoreDefinitions().front().name, "hyperscore")
  TEST_TRUE(run.getScoreDefinitions().front().higher_better)
  TEST_TRUE(run.getPrimaryScore() == run.getScoreId(0))
  TEST_EQUAL(run.getDatabaseSequences()->size(), 1)
  TEST_EQUAL(run.getDatabaseSequences()->front().accession, "dme-let-7-5p")
  const auto& query = *queries(run).front();
  TEST_EQUAL(query.data_id, "controllerType=0 controllerNumber=1 scan=88")
  const auto& match = query.getMatches().front();
  TEST_EQUAL(match.representation, "UGAGGUAGUAGGUUGUAUAGU")
  TEST_TRUE(match.encoding == ID::Encoding::NA_SEQUENCE)
  TEST_EQUAL(match.charge, -3)
  TEST_REAL_SIMILAR(*run.getScores(match).front(), 50.529285659036816)
  TEST_REAL_SIMILAR(static_cast<double>(match.getMetaValue("PSM-level q-value")), 0.0)
  TEST_EQUAL(match.sequence_evidence.size(), 1)
  TEST_EQUAL(match.peak_annotations.size(), 24)
  TEST_TRUE(throughBundle(data) == data)
}
END_SECTION

START_SECTION(([EXTRA] protein idXML of OpenMS 3.6 (from JSONExporter_protein.oms) keeps its legacy content))
{
  // The .oms file (synthetic test data) holds two Mascot searches (2.1.0 and 2.1.1), the first with matches of two
  // scores ('MOWSE', higher is better, and 'MOWSE_reversed', lower is better). A dataset has one PSM score schema, so
  // the owning model rejects the file; the legacy reader keeps everything.
  const std::string path = OPENMS_GET_TEST_DATA_PATH("IdentificationDataMigration36_JSONExporter_protein.idXML");
  ID data;
  TEST_EXCEPTION(Exception::InvalidValue, FileHandler().loadIdentifications(path, data))
  TEST_TRUE(data.empty())
  std::vector<ProteinIdentification> proteins;
  PeptideIdentificationList peptides;
  FileHandler().loadIdentifications(path, proteins, peptides);
  TEST_EQUAL(proteins.size(), 2)
  TEST_EQUAL(peptides.size(), 3)
  ABORT_IF(proteins.size() != 2 || peptides.size() != 3)
  TEST_EQUAL(proteins[0].getHits().size(), 2)
  TEST_EQUAL(proteins[0].getProteinGroups().size(), 1)
  TEST_EQUAL(proteins[0].getIndistinguishableProteins().size(), 1)
  TEST_EQUAL(proteins[1].getHits().size(), 1)
  TEST_EQUAL(peptides[0].getHits().size() + peptides[1].getHits().size() + peptides[2].getHits().size(), 5)
  // The second search on its own has one score and imports.
  PeptideIdentificationList second;
  std::copy_if(peptides.begin(), peptides.end(), std::back_inserter(second),
               [&](const auto& query) { return query.getIdentifier() == proteins[1].getIdentifier(); });
  IdentificationDataConverter::importIDs(data, {proteins[1]}, second);
  TEST_EQUAL(data.getRuns().size(), 1)
  const auto& run = data.getRuns().front();
  TEST_EQUAL(run.getSettings().software_version, "2.1.1")
  TEST_EQUAL(run.getNumberOfMatches(), 1)
  TEST_EQUAL(queries(run).front()->getMatches().front().representation, "PEPTIDERRRRR")
  TEST_TRUE(throughBundle(data) == data)
}
END_SECTION

START_SECTION(([EXTRA] compound featureXML of OpenMS 3.6 (from MzTabMFile_input_1.oms) loads and agrees with the native fixture))
{
  FeatureMap map;
  // loading imports the identifications into the identification data of the map
  FeatureXMLFile().load(OPENMS_GET_TEST_DATA_PATH("IdentificationDataMigration36_MzTabMFile_input_1.featureXML"), map);
  TEST_EQUAL(map.size(), 83)
  const auto& data = map.getIdentificationData();
  TEST_EQUAL(data.getRuns().size(), 1)
  const auto& run = data.getRuns().front();
  TEST_TRUE(run.getMoleculeKind() == ID::MoleculeKind::COMPOUND)
  TEST_EQUAL(run.getSettings().software, "AccurateMassSearch")
  TEST_EQUAL(run.getNumberOfIdentifications(), 83)
  TEST_EQUAL(run.getNumberOfMatches(), 312)
  TEST_EQUAL(run.getScoreDefinitions().size(), 1)
  TEST_EQUAL(run.getScoreDefinitions().front().name, "MassErrorPPMScore")
  TEST_FALSE(run.getScoreDefinitions().front().higher_better)
  TEST_TRUE(run.getPrimaryScore() == run.getScoreId(0))
  const auto& first = queries(run).front()->getMatches().front();
  TEST_EQUAL(first.representation, "HMDB:HMDB34366")
  TEST_TRUE(first.encoding == ID::Encoding::DATABASE_ID)
  TEST_EQUAL(first.charge, 1)
  // Name, formula and adduct of the AccurateMassSearch meta values are molecule details (the formula in canonical
  // element order, as AccurateMassSearch stores it); the meta values stay, as in the native fixture.
  TEST_TRUE(first.details.has_value())
  TEST_EQUAL(first.details.value_or_default().name, "()-Valine")
  TEST_EQUAL(first.details.value_or_default().formula.value_or(""), "C5H11N1O2")
  ABORT_IF(! first.details.value_or_default().adduct)
  TEST_EQUAL(first.details->adduct->getName(), "M+H;1+")
  TEST_EQUAL(first.details->adduct->getCharge(), 1)
  TEST_EQUAL(first.details->adduct->getEmpiricalFormula().toString(), "H1")
  TEST_EQUAL(first.getMetaValue("chemical_formula"), "C5H11NO2")
  Size links = 0;
  for (const auto& feature : map)
  {
    links += feature.getIDMatches().size();
  }
  TEST_EQUAL(links, 312)

  const auto path = temporary(".featureparquet");
  FileHandler().storeFeatures(path, map, {FileTypes::FEATUREPARQUET});
  FeatureMap loaded;
  FileHandler().loadFeatures(path, loaded, {FileTypes::FEATUREPARQUET});
  TEST_EQUAL(loaded.size(), map.size())
  bool same_features = loaded.size() == map.size();
  for (Size i = 0; same_features && i < map.size(); ++i)
    same_features = loaded[i] == map[i];
  TEST_TRUE(same_features)
  TEST_TRUE(loaded.getIdentificationData() == data)

  // The native fixture was converted from the same .oms file: the same features, in the same order.
  FeatureMap native;
  FileHandler().loadFeatures(OPENMS_GET_TEST_DATA_PATH("MzTabMFile_input_1.featureparquet"), native, {FileTypes::FEATUREPARQUET});
  TEST_EQUAL(native.size(), map.size())
  for (Size i = 0; i < std::min(native.size(), map.size()); ++i)
  {
    TEST_EQUAL(map[i].getUniqueId(), native[i].getUniqueId())
    TEST_EQUAL(map[i].getRT(), native[i].getRT())
    TEST_EQUAL(map[i].getMZ(), native[i].getMZ())
    TEST_EQUAL(map[i].getIntensity(), native[i].getIntensity())
    TEST_EQUAL(map[i].getCharge(), native[i].getCharge())
    TEST_EQUAL(map[i].getOverallQuality(), native[i].getOverallQuality())
    TEST_EQUAL(map[i].getIDMatches().size(), native[i].getIDMatches().size())
  }
  const auto& fixture = native.getIdentificationData().getRuns().front();
  TEST_EQUAL(fixture.getNumberOfIdentifications(), run.getNumberOfIdentifications())
  TEST_EQUAL(fixture.getNumberOfMatches(), run.getNumberOfMatches())
  TEST_EQUAL(fixture.getScoreDefinitions().front().name, run.getScoreDefinitions().front().name)
  TEST_TRUE(fixture.getDatabases() == run.getDatabases())
  // Every feature links the same candidates with the same values.
  const auto [different, first_difference] = compoundDifferences(linkedCompounds(map, migratedCompound), linkedCompounds(native, nativeCompound));
  TEST_EQUAL(different, 0)
  TEST_EQUAL(first_difference, "")
  // The queries are the features (data_id is the unique ID of the feature), at the same position.
  std::map<std::string, const ID::Identification*> fixture_queries;
  for (const auto* query : queries(fixture))
    fixture_queries[query->data_id] = query;
  for (const auto* query : queries(run))
  {
    const auto found = fixture_queries.find(query->data_id);
    TEST_TRUE(found != fixture_queries.end())
    if (found == fixture_queries.end()) continue;
    TEST_TRUE(close(query->rt, found->second->rt))
    TEST_TRUE(close(query->mz, found->second->mz))
    TEST_EQUAL(query->getMatches().size(), found->second->getMatches().size())
  }
  // mzTab-M reads the molecule details, so both routes report the same names, formulas and adducts.
  const auto evidence = [](const FeatureMap& features) {
    std::multiset<std::tuple<std::string, std::string, std::string, std::string>> result;
    const auto tab = MzTabM::exportFeatureMapToMzTabM(features);
    for (const auto& row : tab.getMSmallMoleculeEvidenceSectionRows())
      result.emplace(row.database_identifier.toCellString(), row.chemical_name.toCellString(), row.chemical_formula.toCellString(),
                     row.adduct.toCellString());
    return result;
  };
  const auto migrated_evidence = evidence(map), native_evidence = evidence(native);
  TEST_EQUAL(migrated_evidence.size(), 312)
  TEST_TRUE(migrated_evidence == native_evidence)
  TEST_EQUAL(std::get<1>(*migrated_evidence.begin()).empty(), false)
}
END_SECTION

START_SECTION(([EXTRA] feature and consensus maps of OpenMS 3.6 without a score type load))
{
  // Many tools of OpenMS 3.6 wrote hits without a score type. They keep their scores, and export restores the empty type.
  FeatureMap map;
  FeatureXMLFile().load(OPENMS_GET_TEST_DATA_PATH("IdentificationDataMigration36_IDMapper_1_output.featureXML"), map);
  ABORT_IF(map.size() != 1 || map.getIdentificationData().getRuns().size() != 1)
  const auto& run = map.getIdentificationData().getRuns().front();
  TEST_TRUE(run.getMoleculeKind() == ID::MoleculeKind::PEPTIDE)
  TEST_EQUAL(run.getScoreDefinitions().size(), 1)
  TEST_EQUAL(run.getScoreDefinitions().front().name, IdentificationDataAdapter::UNNAMED_SCORE)
  TEST_TRUE(run.getScoreDefinitions().front().higher_better)
  TEST_EQUAL(run.getNumberOfMatches(), 10)
  TEST_EQUAL(map[0].getIDMatches().size(), 8)
  const auto ids = IdentificationDataConverter::exportMapIdentifications(map);
  TEST_EQUAL(ids.unassigned.size(), 2)
  ABORT_IF(ids.at({0}).size() != 8)
  std::string sequences;
  for (const auto& peptide : ids.at({0}))
  {
    TEST_EQUAL(peptide.getScoreType(), "")
    TEST_TRUE(peptide.isHigherScoreBetter())
    TEST_REAL_SIMILAR(peptide.getSignificanceThreshold(), 31.8621)
    ABORT_IF(peptide.getHits().size() != 1)
    TEST_REAL_SIMILAR(peptide.getHits()[0].getScore(), 35)
    sequences += peptide.getHits()[0].getSequence().toString();
  }
  TEST_EQUAL(sequences, "AKCDEFHI") // in the order of the file

  ConsensusMap consensus;
  ConsensusXMLFile().load(OPENMS_GET_TEST_DATA_PATH("IdentificationDataMigration36_ProteinQuantifier_input.consensusXML"), consensus);
  TEST_EQUAL(consensus.size(), 4)
  const auto consensus_ids = IdentificationDataConverter::exportMapIdentifications(consensus);
  ABORT_IF(consensus_ids.proteins.size() != 1 || consensus_ids.at({3}).size() != 1)
  TEST_EQUAL(consensus_ids.at({3})[0].getScoreType(), "")
  TEST_REAL_SIMILAR(consensus_ids.at({3})[0].getHits()[0].getScore(), 1)
  // the score type of the proteins is another one
  TEST_EQUAL(consensus_ids.proteins[0].getScoreType(), "Posterior Probability")
  TEST_REAL_SIMILAR(consensus_ids.proteins[0].getHits()[0].getScore(), 0.9097144245)

  // through the XML and the native format; the reader of featureXML names the runs of a file itself
  const auto unnamed = [](PeptideIdentificationList peptides) {
    for (auto& peptide : peptides) peptide.setIdentifier("");
    return peptides;
  };
  const auto xml = temporary(".featureXML");
  FeatureXMLFile().store(xml, map);
  const auto parquet = temporary(".featureparquet");
  FileHandler().storeFeatures(parquet, map, {FileTypes::FEATUREPARQUET});
  for (const auto& path : {xml, parquet})
  {
    FeatureMap loaded;
    FileHandler().loadFeatures(path, loaded, {FileTypes::FEATUREXML, FileTypes::FEATUREPARQUET});
    const auto loaded_ids = IdentificationDataConverter::exportMapIdentifications(loaded);
    TEST_TRUE(unnamed(loaded_ids.at({0})) == unnamed(ids.at({0})))
    TEST_TRUE(unnamed(loaded_ids.unassigned) == unnamed(ids.unassigned))
  }
}
END_SECTION

START_SECTION(([EXTRA] compounds of AccurateMassSearch of OpenMS 3.6 without a molecule type load))
{
  FeatureMap map;
  FeatureXMLFile().load(OPENMS_GET_TEST_DATA_PATH("IdentificationDataMigration36_AccurateMassSearch_2_output.featureXML"), map);
  ABORT_IF(map.size() != 2 || map.getIdentificationData().getRuns().size() != 1)
  const auto& run = map.getIdentificationData().getRuns().front();
  TEST_TRUE(run.getMoleculeKind() == ID::MoleculeKind::COMPOUND)
  TEST_EQUAL(run.getSettings().software, "AccurateMassSearch")
  ABORT_IF(queries(run).empty() || queries(run).front()->getMatches().size() != 1)
  const auto& first = queries(run).front()->getMatches().front();
  TEST_EQUAL(first.representation, "b6db36a2-5130-11e9-8f91-784f43534648")
  TEST_TRUE(first.encoding == ID::Encoding::DATABASE_ID)
  TEST_EQUAL(first.charge, 1)
  TEST_EQUAL(first.details.value_or_default().name, "Lenacil")
  TEST_EQUAL(first.details.value_or_default().formula.value_or(""), "C13H18N2O2")
  TEST_EQUAL(map[0].getIDMatches().size(), 1)

  // once more through the XML format, now with the molecule type
  const auto path = temporary(".featureXML");
  FeatureXMLFile().store(path, map);
  FeatureMap loaded;
  FeatureXMLFile().load(path, loaded);
  ABORT_IF(loaded.size() != map.size())
  ABORT_IF(loaded.getIdentificationData().getRuns().size() != 1)
  TEST_TRUE(loaded.getIdentificationData().getRuns().front().getMoleculeKind() == ID::MoleculeKind::COMPOUND)
  TEST_EQUAL(loaded.getIdentificationData().getRuns().front().getScoreDefinitions().front().name, IdentificationDataAdapter::UNNAMED_SCORE)
  const auto describe = [](const ID::Run& of, const ID::Match& match) {
    const auto& details = match.details.value_or_default();
    Compound result {match.representation, details.name, details.formula.value_or(""), match.getMetaValue("modifications").toString(), match.charge};
    result.ppm = *of.getScores(match).at(0);
    result.dalton = static_cast<double>(match.getMetaValue("mz_error_Da"));
    return result;
  };
  const auto [different, first_difference] = compoundDifferences(linkedCompounds(map, describe), linkedCompounds(loaded, describe));
  TEST_EQUAL(different, 0)
  TEST_EQUAL(first_difference, "")
}
END_SECTION

START_SECTION(([EXTRA] an error in the identifications of a map names the file))
{
  // identification data holds finite scores only
  std::ifstream in(OPENMS_GET_TEST_DATA_PATH("IdentificationDataMigration36_IDMapper_1_output.featureXML"));
  std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
  const std::string hit = "<PeptideHit score=\"35\" sequence=\"K\"";
  const auto position = text.find(hit);
  ABORT_IF(position == std::string::npos)
  text.replace(position, hit.size(), "<PeptideHit score=\"nan\" sequence=\"K\"");
  const auto path = temporary(".featureXML");
  std::ofstream(path) << text;
  FeatureMap map;
  std::string message;
  try
  {
    FeatureXMLFile().load(path, map);
  }
  catch (const Exception::ParseError& e)
  {
    message = e.what();
  }
  TEST_TRUE(message.find(path) != std::string::npos)
  TEST_TRUE(message.find("The identifications cannot be loaded") != std::string::npos)
  TEST_TRUE(message.find("finite scores only") != std::string::npos)
}
END_SECTION

END_TEST
