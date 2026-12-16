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
#include <OpenMS/ANALYSIS/ID/EntrapmentEvaluation.h>
#include <OpenMS/ANALYSIS/ID/FalseDiscoveryRate.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/PROCESSING/ID/IDFilter.h>

#include <cmath>
#include <limits>
#include <unordered_set>
///////////////////////////

#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/METADATA/PeptideEvidence.h>
#include <OpenMS/METADATA/PeptideHit.h>
#include <OpenMS/METADATA/PeptideIdentification.h>
#include <OpenMS/METADATA/ProteinHit.h>
#include <OpenMS/METADATA/ProteinIdentification.h>

using namespace OpenMS;
using namespace std;

namespace
{
  PeptideIdentification makeId(const std::string& seq, double q, const std::vector<std::string>& accessions,
                               bool decoy = false, const std::string& cls = "")
  {
    PeptideHit hit;
    hit.setSequence(AASequence::fromString(seq));
    hit.setScore(q);
    for (const auto& acc : accessions)
    {
      PeptideEvidence pe;
      pe.setProteinAccession(acc);
      hit.addPeptideEvidence(pe);
    }
    hit.setTargetDecoyType(decoy ? PeptideHit::TargetDecoyType::DECOY : PeptideHit::TargetDecoyType::TARGET);
    if (!cls.empty()) hit.setMetaValue("mod_class", cls);
    PeptideIdentification id;
    id.setScoreType("q-value");
    id.setHigherScoreBetter(false);
    id.insertHit(hit);
    return id;
  }
}

START_TEST(EntrapmentEvaluation, "$Id$")

/////////////////////////////////////////////////////////////

START_SECTION((static Kind classify(const PeptideHit& hit, const std::string& entrapment_prefix, const std::string& decoy_string = "", bool decoy_is_prefix = true)))
{
  using K = EntrapmentEvaluation::Kind;
  TEST_EQUAL(EntrapmentEvaluation::classify(makeId("PEPTIDEK", 0, {"P1"}).getHits()[0], "ENTRAP_") == K::TARGET, true)
  TEST_EQUAL(EntrapmentEvaluation::classify(makeId("PEPTIDEK", 0, {"ENTRAP_P1"}).getHits()[0], "ENTRAP_") == K::ENTRAPMENT, true)
  // shared with a target protein: target
  TEST_EQUAL(EntrapmentEvaluation::classify(makeId("PEPTIDEK", 0, {"ENTRAP_P1", "P2"}).getHits()[0], "ENTRAP_") == K::TARGET, true)
  TEST_EQUAL(EntrapmentEvaluation::classify(makeId("PEPTIDEK", 0, {"DECOY_P1"}, true).getHits()[0], "ENTRAP_") == K::DECOY, true)
  // shared with a decoy protein: decoys are in no original target protein, so it stays entrapment (given the decoy string)
  const PeptideHit shared = makeId("PEPTIDEK", 0, {"ENTRAP_P1", "DECOY_ENTRAP_P2"}).getHits()[0];
  TEST_EQUAL(EntrapmentEvaluation::classify(shared, "ENTRAP_") == K::TARGET, true)
  TEST_EQUAL(EntrapmentEvaluation::classify(shared, "ENTRAP_", "DECOY_", true) == K::ENTRAPMENT, true)
  TEST_EQUAL(EntrapmentEvaluation::classify(makeId("PEPTIDEK", 0, {"ENTRAP_P1", "P2_rev"}).getHits()[0], "ENTRAP_", "_rev", false) == K::ENTRAPMENT, true)
  TEST_EQUAL(EntrapmentEvaluation::classify(makeId("PEPTIDEK", 0, {"P1", "DECOY_P2"}).getHits()[0], "ENTRAP_", "DECOY_", true) == K::TARGET, true)
  // only decoy accessions on a hit not annotated as decoy: target, as before
  TEST_EQUAL(EntrapmentEvaluation::classify(makeId("PEPTIDEK", 0, {"DECOY_ENTRAP_P2"}).getHits()[0], "ENTRAP_", "DECOY_", true) == K::TARGET, true)
}
END_SECTION

START_SECTION((static double qValue(const PeptideIdentification& pep_id, const PeptideHit& hit)))
{
  PeptideIdentification id = makeId("PEPTIDEK", 0.02, {"P1"});
  TEST_REAL_SIMILAR(EntrapmentEvaluation::qValue(id, id.getHits()[0]), 0.02)
  id.setScoreType("hyperscore");
  TEST_EXCEPTION(Exception::MissingInformation, EntrapmentEvaluation::qValue(id, id.getHits()[0]))
  PeptideHit h = id.getHits()[0];
  h.setMetaValue("q-value", 0.005);
  TEST_REAL_SIMILAR(EntrapmentEvaluation::qValue(id, h), 0.005)
}
END_SECTION

START_SECTION((static std::map<std::string, Result> evaluate(const PeptideIdentificationList& pep_ids, double q_threshold, const std::string& entrapment_prefix, double te_ratio, Level level = Level::PSM, const std::string& class_meta_value = "", const std::unordered_set<std::string>* target_peptides = nullptr, const PeptidePairs* pairs = nullptr, const std::string& score_meta_value = "", const std::string& decoy_string = "", bool decoy_is_prefix = true)))
{
  using L = EntrapmentEvaluation::Level;
  PeptideIdentificationList ids;
  // 8 target PSMs (7 distinct peptides), 2 entrapment PSMs (2 peptides), 1 decoy, 1 above threshold
  for (const auto& s : {"AAAK", "CCCK", "DDDK", "EEEK", "FFFK", "GGGK", "HHHK"}) ids.push_back(makeId(s, 0.001, {"P1"}, false, "unmod"));
  ids.push_back(makeId("AAAK", 0.002, {"P1"}, false, "unmod"));
  ids.push_back(makeId("KLLLK", 0.005, {"ENTRAP_P9"}, false, "mod"));
  ids.push_back(makeId("KMMMK", 0.009, {"ENTRAP_P9"}, false, "mod"));
  ids.push_back(makeId("NNNK", 0.001, {"DECOY_P1"}, true));
  ids.push_back(makeId("PPPK", 0.5, {"ENTRAP_P2"}));

  auto res = EntrapmentEvaluation::evaluate(ids, 0.01, "ENTRAP_", 1.0, L::PSM, "mod_class");
  const auto& all = res["all"];
  TEST_EQUAL(all.accepted, 10)
  TEST_EQUAL(all.entrapment, 2)
  TEST_REAL_SIMILAR(all.combinedFDP(), 2.0 / 10.0 * 2.0)
  TEST_REAL_SIMILAR(all.lowerBoundFDP(), 2.0 / 10.0)
  TEST_EQUAL(all.paired, false)
  TEST_EQUAL(std::isnan(all.pairedFDP()), true)
  TEST_EQUAL(res["mod"].accepted, 2)
  TEST_REAL_SIMILAR(res["mod"].combinedFDP(), 2.0)
  TEST_EQUAL(res["unmod"].entrapment, 0)
  TEST_EQUAL(res.count("NA"), 0)
  {
    // a hit shared by an entrapment and a decoy protein is entrapment once the decoy string is known
    PeptideIdentificationList shared_ids = ids;
    shared_ids.push_back(makeId("QQQK", 0.003, {"ENTRAP_P3", "DECOY_ENTRAP_P4"}));
    TEST_EQUAL(EntrapmentEvaluation::evaluate(shared_ids, 0.01, "ENTRAP_", 1.0)["all"].entrapment, 2)
    const auto with_decoys = EntrapmentEvaluation::evaluate(shared_ids, 0.01, "ENTRAP_", 1.0, L::PSM, "", nullptr, nullptr, "", "DECOY_", true)["all"];
    TEST_EQUAL(with_decoys.accepted, 11)
    TEST_EQUAL(with_decoys.entrapment, 3)
  }

  // peptide level: AAAK once
  res = EntrapmentEvaluation::evaluate(ids, 0.01, "ENTRAP_", 1.0, L::PEPTIDE, "mod_class");
  TEST_EQUAL(res["all"].accepted, 9)
  TEST_EQUAL(res["all"].entrapment, 2)
  TEST_REAL_SIMILAR(res["all"].combinedFDP(), 2.0 / 9.0 * 2.0)
  TEST_EQUAL(res["unmod"].accepted, 7)
  TEST_EQUAL(res["mod"].accepted, 2)
  TEST_EQUAL(res["all"].paired, false) // no pairs given

  // a class named "all" does not add to the overall result
  PeptideIdentificationList ids_all = ids;
  for (auto& id : ids_all) if (id.getHits()[0].getMetaValue("mod_class") == "mod") id.getHits()[0].setMetaValue("mod_class", "all");
  auto res_all = EntrapmentEvaluation::evaluate(ids_all, 0.01, "ENTRAP_", 1.0, L::PSM, "mod_class");
  TEST_EQUAL(res_all["all"].accepted, 10)
  TEST_EQUAL(res_all["class:all"].accepted, 2)

  // T/E = 3: entrapment hits weigh less
  res = EntrapmentEvaluation::evaluate(ids, 0.01, "ENTRAP_", 3.0);
  TEST_REAL_SIMILAR(res["all"].combinedFDP(), 2.0 / 10.0 * 4.0)
  TEST_EQUAL(res.size(), 1)

  // nothing accepted
  res = EntrapmentEvaluation::evaluate(ids, 0.0, "ENTRAP_", 1.0);
  TEST_EQUAL(res["all"].accepted, 0)
  TEST_REAL_SIMILAR(res["all"].combinedFDP(), 0.0)
  TEST_REAL_SIMILAR(res["all"].lowerBoundFDP(), 0.0)

  // a NaN or negative q-value is never accepted
  ids.push_back(makeId("QQQK", std::numeric_limits<double>::quiet_NaN(), {"P1"}));
  ids.push_back(makeId("RRRK", -0.1, {"P1"}));
  res = EntrapmentEvaluation::evaluate(ids, 0.01, "ENTRAP_", 1.0);
  TEST_EQUAL(res["all"].accepted, 10)
  res = EntrapmentEvaluation::evaluate(ids, 0.01, "ENTRAP_", 1.0, L::PEPTIDE);
  TEST_EQUAL(res["all"].accepted, 9)

  // with the target peptides of the database: KILLK (entrapment) is KLLLK with I = L, which a target protein holds,
  // so it counts as target; KMMMK stays entrapment
  ids.push_back(makeId("KILLK", 0.003, {"ENTRAP_P8"}));
  const std::unordered_set<std::string> target_peptides = {"KLLLK", "AAAK"};
  res = EntrapmentEvaluation::evaluate(ids, 0.01, "ENTRAP_", 1.0, L::PSM, "", &target_peptides);
  TEST_EQUAL(res["all"].accepted, 11)
  TEST_EQUAL(res["all"].entrapment, 1)
  res = EntrapmentEvaluation::evaluate(ids, 0.01, "ENTRAP_", 1.0);
  TEST_EQUAL(res["all"].entrapment, 3)
  // peptide level: KILLK and KLLLK are one peptide (I = L), a target
  res = EntrapmentEvaluation::evaluate(ids, 0.01, "ENTRAP_", 1.0, L::PEPTIDE, "", &target_peptides);
  TEST_EQUAL(res["all"].accepted, 9)
  TEST_EQUAL(res["all"].entrapment, 1)

  // a peptide-level q-value takes precedence at the peptide level
  PeptideIdentificationList ids_pep;
  ids_pep.push_back(makeId("AAAK", 0.001, {"P1"}));
  ids_pep.back().getHits()[0].setMetaValue("peptide q-value", 0.5);
  ids_pep.push_back(makeId("CCCK", 0.001, {"P1"}));
  TEST_EQUAL(EntrapmentEvaluation::evaluate(ids_pep, 0.01, "ENTRAP_", 1.0, L::PSM)["all"].accepted, 2)
  TEST_EQUAL(EntrapmentEvaluation::evaluate(ids_pep, 0.01, "ENTRAP_", 1.0, L::PEPTIDE)["all"].accepted, 1)
}
END_SECTION

START_SECTION(([EXTRA] paired estimate))
{
  using L = EntrapmentEvaluation::Level;
  PeptideIdentificationList ids;
  for (const auto& s : {"AAAK", "CCCK", "DDDK", "EEEK", "FFFK", "GGGK", "HHHK"}) ids.push_back(makeId(s, 0.001, {"P1"}));
  ids.push_back(makeId("WWWK", 0.004, {"P1"}));
  ids.back().getHits()[0].setMetaValue("svm", 2.0);
  ids.push_back(makeId("KLLLK", 0.005, {"ENTRAP_P1"})); // paired target AAAK ranks above: no extra count
  ids.push_back(makeId("KMMMK", 0.009, {"ENTRAP_P1"})); // paired target not identified: N_{E>=s>T}
  ids.push_back(makeId("KWWWK", 0.004, {"ENTRAP_P1"})); // ties with its target WWWK: N_{E>T>=s}
  ids.back().getHits()[0].setMetaValue("svm", 1.0);
  ids.push_back(makeId("KYYYK", 0.003, {"ENTRAP_P1"})); // no pair known: N_{E>T>=s}
  ids.push_back(makeId("KHHHK", 0.02, {"ENTRAP_P1"}));  // not accepted
  ids.push_back(makeId("TTTK", 0.002, {"P1"}));         // paired target of KHHHK

  const EntrapmentEvaluation::PeptidePairs pairs = {{"KLLLK", "AAAK"}, {"KMMMK", "ZZZK"}, {"KWWWK", "WWWK"}, {"KHHHK", "TTTK"}};
  auto res = EntrapmentEvaluation::evaluate(ids, 0.01, "ENTRAP_", 1.0, L::PEPTIDE, "", nullptr, &pairs);
  const auto& r = res["all"];
  TEST_EQUAL(r.paired, true)
  TEST_EQUAL(r.accepted, 13)
  TEST_EQUAL(r.entrapment, 4)
  TEST_EQUAL(r.entrapment_target_not_accepted, 1)
  TEST_EQUAL(r.entrapment_above_target, 2)
  TEST_REAL_SIMILAR(r.pairedFDP(), (4.0 + 1.0 + 2.0 * 2.0) / 13.0)
  TEST_REAL_SIMILAR(r.combinedFDP(), 4.0 / 13.0 * 2.0)
  TEST_REAL_SIMILAR(r.lowerBoundFDP(), 4.0 / 13.0)

  // a score breaks the tie: WWWK (2.0) ranks above KWWWK (1.0)
  res = EntrapmentEvaluation::evaluate(ids, 0.01, "ENTRAP_", 1.0, L::PEPTIDE, "", nullptr, &pairs, "svm");
  TEST_EQUAL(res["all"].entrapment_above_target, 1)
  TEST_REAL_SIMILAR(res["all"].pairedFDP(), (4.0 + 1.0 + 2.0) / 13.0)

  // a target accepted only at a looser threshold does not count as accepted
  res = EntrapmentEvaluation::evaluate(ids, 0.0035, "ENTRAP_", 1.0, L::PEPTIDE, "", nullptr, &pairs);
  TEST_EQUAL(res["all"].entrapment, 1) // KYYYK
  TEST_EQUAL(res["all"].entrapment_above_target, 1)

  // no paired counts at the PSM level
  res = EntrapmentEvaluation::evaluate(ids, 0.01, "ENTRAP_", 1.0, L::PSM, "", nullptr, &pairs);
  TEST_EQUAL(res["all"].paired, false)
}
END_SECTION

START_SECTION((static PeptidePairs pairPeptides(const std::vector<FASTAFile::FASTAEntry>& db, const std::string& entrapment_prefix, const std::string& decoy_string, bool decoy_is_prefix, const std::string& enzyme = "Trypsin", Size missed_cleavages = 2, Size min_length = 7, Size max_length = 40, Size* mismatched = nullptr)))
{
  std::vector<FASTAFile::FASTAEntry> db;
  db.emplace_back("P1", "", "AAAAAAAKCCCCICCK");
  db.emplace_back("ENTRAP_P1", "", "AAAAAAAKCCICCCCK"); // AAAAAAAK cannot change: not paired
  db.emplace_back("P2", "", "DEFGHIMK");
  db.emplace_back("ENTRAP_P2", "", "FEDGMIHK");
  db.emplace_back("ENTRAP_P3", "", "GGGGGGGK");        // no target P3: skipped
  db.emplace_back("P4", "", "GGGGGGGK");
  db.emplace_back("ENTRAP_P4", "", "GGGGGGGGK");       // other length: mismatched
  db.emplace_back("P5", "", "AAAAAAAK");
  db.emplace_back("ENTRAP_P5", "", "CAAAAAAK");        // other composition: mismatched
  db.emplace_back("P6_DECOY", "", "KMIHGFED");         // suffix decoys of a target and its entrapment: skipped
  db.emplace_back("ENTRAP_P6_DECOY", "", "KMHIGFED");
  Size mismatched = 0;
  const auto pairs = EntrapmentEvaluation::pairPeptides(db, "ENTRAP_", "_DECOY", false, "Trypsin", 0, 7, 40, &mismatched);
  TEST_EQUAL(pairs.size(), 2)
  TEST_EQUAL(mismatched, 2)
  TEST_EQUAL(pairs.at("CCLCCCCK"), "CCCCLCCK") // I replaced by L
  TEST_EQUAL(pairs.at("FEDGMLHK"), "DEFGHLMK")
}
END_SECTION

START_SECTION((static double estimateTERatio(const std::vector<FASTAFile::FASTAEntry>& db, const std::string& entrapment_prefix, const std::string& decoy_string, bool decoy_is_prefix, const std::string& enzyme = "Trypsin", Size missed_cleavages = 2, Size min_length = 7, Size max_length = 40)))
{
  std::vector<FASTAFile::FASTAEntry> db;
  db.emplace_back("P1", "", "AAAAAAAKCCCCCCCKDDDDDDDK");
  db.emplace_back("ENTRAP_P1", "", "AAAAAAAKEEEEEEEK"); // AAAAAAAK is shared with the target: not entrapment
  db.emplace_back("DECOY_P1", "", "GGGGGGGKHHHHHHHKIIIIIIIK");
  // targets (0 missed cleavages): 3; entrapment-only: 1
  TEST_REAL_SIMILAR(EntrapmentEvaluation::estimateTERatio(db, "ENTRAP_", "DECOY_", true, "Trypsin", 0, 7, 40), 3.0)
  // suffix decoys, also numbered as DecoyDatabase writes them with shuffle_decoy_ratio > 1
  db[2].identifier = "P1_DECOY";
  db.emplace_back("P1_DECOY_2", "", "MMMMMMMRLLLLLLLK");
  TEST_REAL_SIMILAR(EntrapmentEvaluation::estimateTERatio(db, "ENTRAP_", "_DECOY", false, "Trypsin", 0, 7, 40), 3.0)
  // a suffix followed by something other than "_<n>" is not a decoy: its 2 peptides count as targets
  db.back().identifier = "P1_DECOY_X";
  TEST_REAL_SIMILAR(EntrapmentEvaluation::estimateTERatio(db, "ENTRAP_", "_DECOY", false, "Trypsin", 0, 7, 40), 5.0)
  db.pop_back();
  db[2].identifier = "DECOY_P1";
  // no entrapment: 1
  db.erase(db.begin() + 1);
  TEST_REAL_SIMILAR(EntrapmentEvaluation::estimateTERatio(db, "ENTRAP_", "DECOY_", true, "Trypsin", 0, 7, 40), 1.0)
  // I = L: the entrapment peptide CCCCLCCK equals the target peptide CCCCICCK, EEEEEEEK is entrapment-only
  db[0].sequence = "AAAAAAAKCCCCICCKDDDDDDDK";
  db.emplace_back("ENTRAP_P2", "", "CCCCLCCKEEEEEEEK");
  TEST_REAL_SIMILAR(EntrapmentEvaluation::estimateTERatio(db, "ENTRAP_", "DECOY_", true, "Trypsin", 0, 7, 40), 3.0)
}
END_SECTION

START_SECTION((static std::unordered_set<std::string> targetPeptides(const std::vector<FASTAFile::FASTAEntry>& db, const std::string& entrapment_prefix, const std::string& decoy_string, bool decoy_is_prefix, const std::string& enzyme = "Trypsin", Size missed_cleavages = 2, Size min_length = 7, Size max_length = 40)))
{
  std::vector<FASTAFile::FASTAEntry> db;
  db.emplace_back("P1", "", "AAAAAAAKCCCCICCK");
  db.emplace_back("ENTRAP_P1", "", "EEEEEEEK");
  db.emplace_back("DECOY_P1", "", "GGGGGGGK");
  const auto peptides = EntrapmentEvaluation::targetPeptides(db, "ENTRAP_", "DECOY_", true, "Trypsin", 0, 7, 40);
  TEST_EQUAL(peptides.size(), 2)
  TEST_EQUAL(peptides.contains("AAAAAAAK"), true)
  TEST_EQUAL(peptides.contains("CCCCLCCK"), true) // I replaced by L
  TEST_EQUAL(peptides.contains("EEEEEEEK"), false)
  TEST_EQUAL(peptides.contains("GGGGGGGK"), false)
}
END_SECTION

/////////////////////////////////////////////////////////////
START_SECTION((static double estimateProteinTERatio(const std::vector<FASTAFile::FASTAEntry>& db, const std::string& entrapment_prefix, const std::string& decoy_string, bool decoy_is_prefix)))
{
  std::vector<FASTAFile::FASTAEntry> db = {
    {"P1", "", "PEPTIDEK"}, {"P2", "", "PEPTIDER"}, {"P3", "", "PEPTIDEA"}, {"ENTRAP_P1", "", "PEPTIDEK"},
    {"DECOY_P1", "", "KEDITPEP"}, {"DECOY_ENTRAP_P1", "", "KEDITPEP"}};
  TEST_REAL_SIMILAR(EntrapmentEvaluation::estimateProteinTERatio(db, "ENTRAP_", "DECOY_", true), 3.0)
  db.pop_back();
  db.pop_back();
  db.pop_back();
  // no entrapment proteins
  TEST_REAL_SIMILAR(EntrapmentEvaluation::estimateProteinTERatio(db, "ENTRAP_", "DECOY_", true), 1.0)
}
END_SECTION

START_SECTION((static bool hasProteinQValues(const ProteinIdentification& prot_id)))
{
  ProteinIdentification prot_id;
  prot_id.setScoreType("Posterior Probability");
  ProteinHit hit;
  hit.setAccession("P1");
  prot_id.insertHit(hit);
  TEST_EQUAL(EntrapmentEvaluation::hasProteinQValues(prot_id), false)
  prot_id.getHits()[0].setMetaValue("q-value", 0.01);
  TEST_EQUAL(EntrapmentEvaluation::hasProteinQValues(prot_id), true)
  prot_id.getHits()[0].removeMetaValue("q-value");
  prot_id.setScoreType("q-value");
  TEST_EQUAL(EntrapmentEvaluation::hasProteinQValues(prot_id), true)
}
END_SECTION

START_SECTION((static bool hasProteinGroupQValues(const ProteinIdentification& prot_id)))
{
  // an inference result: posterior probabilities for proteins and groups
  ProteinIdentification run;
  run.setIdentifier("run");
  run.setScoreType("Posterior Probability");
  run.setHigherScoreBetter(true);
  const std::vector<std::pair<std::string, double>> hits {
    {"P1", 0.999}, {"P2", 0.99}, {"P3", 0.9}, {"P4", 0.5}, {"DECOY_P1", 0.4}, {"P5", 0.3}, {"DECOY_P2", 0.1}};
  for (const auto& [acc, p] : hits)
  {
    ProteinHit hit;
    hit.setAccession(acc);
    hit.setScore(p);
    hit.setTargetDecoyType(StringUtils::hasPrefix(acc, "DECOY_") ? ProteinHit::TargetDecoyType::DECOY : ProteinHit::TargetDecoyType::TARGET);
    run.insertHit(hit);
  }
  for (const auto& [acc, p] : hits)
  {
    ProteinIdentification::ProteinGroup g;
    g.accessions = {acc};
    g.probability = p;
    run.getIndistinguishableProteins().push_back(g);
  }
  TEST_EQUAL(EntrapmentEvaluation::hasProteinGroupQValues(run), false)

  // regression: an FDR on the protein hits only makes the protein score type a q-value, but keeps the group
  // posteriors. Read as q-values, they would accept the group with posterior 0.001 and reject the one with 0.999.
  FalseDiscoveryRate fdr;
  ProteinIdentification proteins_only = run;
  fdr.applyBasic(proteins_only, false);
  TEST_EQUAL(proteins_only.getScoreType(), "q-value")
  TEST_EQUAL(EntrapmentEvaluation::hasProteinQValues(proteins_only), true)
  TEST_REAL_SIMILAR(proteins_only.getIndistinguishableProteins()[0].probability, 0.999)
  TEST_EQUAL(EntrapmentEvaluation::hasProteinGroupQValues(proteins_only), false)
  TEST_EXCEPTION(Exception::MissingInformation, EntrapmentEvaluation::evaluateProteins(proteins_only, 0.01, "ENTRAP_", 1.0, EntrapmentEvaluation::ProteinLevel::PROTEIN_GROUP, "DECOY_", true))
  // the protein level is fine
  // (q-values are (D+1)/T: 1/4 for the four targets above the first decoy)
  auto r = EntrapmentEvaluation::evaluateProteins(proteins_only, 0.25, "ENTRAP_", 1.0, EntrapmentEvaluation::ProteinLevel::PROTEIN, "DECOY_", true);
  TEST_EQUAL(r.accepted, 4)

  // with groups, FalseDiscoveryRate records that the group scores are q-values (basic and picked FDR)
  ProteinIdentification with_groups = run;
  fdr.applyBasic(with_groups, true);
  TEST_EQUAL(with_groups.getMetaValue(Constants::UserParam::PROTEIN_GROUP_SCORE_TYPE, "").toString(), "q-value")
  TEST_EQUAL(EntrapmentEvaluation::hasProteinGroupQValues(with_groups), true)
  TEST_REAL_SIMILAR(with_groups.getIndistinguishableProteins()[0].probability, 0.25)
  r = EntrapmentEvaluation::evaluateProteins(with_groups, 0.25, "ENTRAP_", 1.0, EntrapmentEvaluation::ProteinLevel::PROTEIN_GROUP, "DECOY_", true);
  TEST_EQUAL(r.accepted, 4) // the four target groups above the first decoy
  ProteinIdentification picked = run;
  fdr.applyPickedProteinFDR(picked, "DECOY_", true, true);
  TEST_EQUAL(EntrapmentEvaluation::hasProteinGroupQValues(picked), true)

  // rebuilding the groups (e.g. a new inference) forgets the group score type
  IDFilter::removeGroupScoreThreshold(with_groups);
  TEST_EQUAL(EntrapmentEvaluation::hasProteinGroupQValues(with_groups), false)
  // no groups: nothing to evaluate
  picked.getIndistinguishableProteins().clear();
  TEST_EQUAL(EntrapmentEvaluation::hasProteinGroupQValues(picked), false)
}
END_SECTION

START_SECTION((static Result evaluateProteins(const ProteinIdentification& prot_id, double q_threshold, const std::string& entrapment_prefix, double te_ratio, ProteinLevel level = ProteinLevel::PROTEIN, const std::string& decoy_string = "", bool decoy_is_prefix = true)))
{
  // q-values as main score, as FalseDiscoveryRate writes them
  ProteinIdentification prot_id;
  prot_id.setScoreType("q-value");
  prot_id.setHigherScoreBetter(false);
  auto addHit = [&](const std::string& acc, double q, bool decoy = false)
  {
    ProteinHit hit;
    hit.setAccession(acc);
    hit.setScore(q);
    hit.setTargetDecoyType(decoy ? ProteinHit::TargetDecoyType::DECOY : ProteinHit::TargetDecoyType::TARGET);
    prot_id.insertHit(hit);
  };
  addHit("P1", 0.001);
  addHit("P2", 0.001);
  addHit("P3", 0.004);
  addHit("ENTRAP_P1", 0.004);
  addHit("ENTRAP_P2", 0.02);
  addHit("DECOY_P3", 0.004, true);
  addHit("DECOY_P4", 0.004); // decoy by accession only

  auto r = EntrapmentEvaluation::evaluateProteins(prot_id, 0.01, "ENTRAP_", 1.0, EntrapmentEvaluation::ProteinLevel::PROTEIN, "DECOY_", true);
  TEST_EQUAL(r.accepted, 4)
  TEST_EQUAL(r.entrapment, 1)
  TEST_REAL_SIMILAR(r.lowerBoundFDP(), 0.25)
  TEST_REAL_SIMILAR(r.combinedFDP(), 0.5)
  TEST_EQUAL(r.paired, false)
  r = EntrapmentEvaluation::evaluateProteins(prot_id, 0.05, "ENTRAP_", 2.0, EntrapmentEvaluation::ProteinLevel::PROTEIN, "DECOY_", true);
  TEST_EQUAL(r.accepted, 5)
  TEST_EQUAL(r.entrapment, 2)
  TEST_REAL_SIMILAR(r.combinedFDP(), 1.2)
  TEST_REAL_SIMILAR(r.te_ratio, 2.0)

  // groups: entrapment only if all non-decoy members are entrapment
  ProteinIdentification::ProteinGroup g1, g2, g3, g4, g5;
  g1.probability = 0.001; g1.accessions = {"P1", "P2"};
  g2.probability = 0.004; g2.accessions = {"ENTRAP_P1", "P3"};       // mixed: target
  g3.probability = 0.004; g3.accessions = {"ENTRAP_P1", "DECOY_P3"}; // entrapment (decoy member ignored)
  g4.probability = 0.004; g4.accessions = {"DECOY_P3"};              // decoy only: skipped
  g5.probability = 0.02;  g5.accessions = {"ENTRAP_P2"};
  prot_id.getIndistinguishableProteins() = {g1, g2, g3, g4, g5};
  // the protein score type does not say what the group scores are: without the recorded group score type, no groups
  TEST_EXCEPTION(Exception::MissingInformation, EntrapmentEvaluation::evaluateProteins(prot_id, 0.01, "ENTRAP_", 1.0, EntrapmentEvaluation::ProteinLevel::PROTEIN_GROUP, "DECOY_", true))
  prot_id.setMetaValue(Constants::UserParam::PROTEIN_GROUP_SCORE_TYPE, "q-value");
  r = EntrapmentEvaluation::evaluateProteins(prot_id, 0.01, "ENTRAP_", 1.0, EntrapmentEvaluation::ProteinLevel::PROTEIN_GROUP, "DECOY_", true);
  TEST_EQUAL(r.accepted, 3)
  TEST_EQUAL(r.entrapment, 1)
  r = EntrapmentEvaluation::evaluateProteins(prot_id, 0.05, "ENTRAP_", 1.0, EntrapmentEvaluation::ProteinLevel::PROTEIN_GROUP, "DECOY_", true);
  TEST_EQUAL(r.accepted, 4)
  TEST_EQUAL(r.entrapment, 2)

  // q-values as meta values: proteins work, groups have none
  ProteinIdentification pp;
  pp.setScoreType("Posterior Probability");
  ProteinHit h;
  h.setAccession("ENTRAP_P1");
  h.setScore(0.99);
  h.setMetaValue("q-value", 0.001);
  pp.insertHit(h);
  r = EntrapmentEvaluation::evaluateProteins(pp, 0.01, "ENTRAP_", 1.0);
  TEST_EQUAL(r.accepted, 1)
  TEST_EQUAL(r.entrapment, 1)
  TEST_EXCEPTION(Exception::MissingInformation, EntrapmentEvaluation::evaluateProteins(pp, 0.01, "ENTRAP_", 1.0, EntrapmentEvaluation::ProteinLevel::PROTEIN_GROUP))
  pp.getHits()[0].removeMetaValue("q-value");
  TEST_EXCEPTION(Exception::MissingInformation, EntrapmentEvaluation::evaluateProteins(pp, 0.01, "ENTRAP_", 1.0))
}
END_SECTION

END_TEST
