// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Mathias Walzer $
// $Authors: Nico Pfeifer, Mathias Walzer, Hendrik Weisser $
// --------------------------------------------------------------------------

#include <OpenMS/METADATA/ID/IdentificationData.h>
#include <cmath>
#include <memory>
#include <limits>
#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

///////////////////////////

#include <string>

#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/CHEMISTRY/ProteaseDigestion.h>
#include <OpenMS/PROCESSING/ID/IDFilter.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/METADATA/AnnotatedMSRun.h>
#include <OpenMS/METADATA/ID/IdentificationDataAdapter.h>
#include <OpenMS/METADATA/ID/IdentificationDataConverter.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/METADATA/PeptideIdentification.h>
#include <OpenMS/METADATA/PeptideEvidence.h>
#include <OpenMS/METADATA/ProteinIdentification.h>
#include <OpenMS/KERNEL/ConsensusMap.h>
#include <OpenMS/KERNEL/ConsensusFeature.h>
#include <OpenMS/KERNEL/FeatureMap.h>
#include <OpenMS/FORMAT/IdXMLFile.h>
#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/MATH/MathFunctions.h>


///////////////////////////

#ifdef __clang__
  #pragma clang diagnostic push
  #pragma clang diagnostic ignored "-Wshadow"
#endif

// must be defined up here or it won't compile:
struct IsEven
{
  typedef int argument_type;

  bool operator()(int i) const
  {
    return (i % 2 == 0);
  }
} is_even;

namespace
{
  using namespace OpenMS;
  using ID = IdentificationData;

  /**
    A consensus map with identification data: run "search" (q-value scores) with database sequences PROT1-3.
    Feature 0 links both matches of identification 1 (PEPTIDEA/PROT1 0.01, PEPTIDEB/PROT3 0.05), feature 1 the match
    of identification 2 (PEPTIDEA/PROT1 0.02) and identification 5 (no matches); identification 3 (PEPTIDEC/PROT2
    0.03) and 4 (no matches) are unassigned.
  */
  ConsensusMap nativeMap()
  {
    ConsensusMap map;
    auto& run = map.getIdentificationData().addRun("search");
    ID::ScoreDefinition score;
    score.name = "q-value";
    score.higher_better = false;
    run.setPrimaryScore(run.addScore(score));
    ID::Database database;
    database.path = "proteins.fasta";
    const auto db = run.addDatabase(database);
    run.setDatabaseSequences(std::vector<ID::DatabaseSequence> {{db, "PROT1"}, {db, "PROT2"}, {db, "PROT3"}});
    const auto source = run.addSource({});
    std::vector<ID::QueryId> queries;
    for (int i = 0; i < 5; ++i) queries.push_back(run.addIdentification(source, ID::Observation {}));
    const auto add = [&](Size query, const std::string& sequence, const std::string& protein, double value) {
      ID::MatchData match;
      match.representation = sequence;
      match.charge = 2;
      match.sequence_evidence.push_back({db, protein, std::nullopt, std::nullopt, 0, 0});
      return run.addMatch(queries[query], match, {value});
    };
    const auto m1a = add(0, "PEPTIDEA", "PROT1", 0.01);
    const auto m1b = add(0, "PEPTIDEB", "PROT3", 0.05);
    const auto m2 = add(1, "PEPTIDEA", "PROT1", 0.02);
    add(2, "PEPTIDEC", "PROT2", 0.03);
    ConsensusFeature f0, f1;
    f0.setUniqueId(1);
    f0.addIDMatch({run.getUuid(), m1a});
    f0.addIDMatch({run.getUuid(), m1b});
    f1.setUniqueId(2);
    f1.addIDMatch({run.getUuid(), m2});
    f1.addIDQuery({run.getUuid(), queries[4]});
    map.push_back(f0);
    map.push_back(f1);
    return map;
  }

  /// The representations of the matches of a map, in order
  std::vector<std::string> matchSequences(const ConsensusMap& map)
  {
    std::vector<std::string> sequences;
    for (const auto& source : map.getIdentificationData().getRuns()[0].getSources())
      for (const auto& query : source.identifications)
        for (const auto& match : query.getMatches()) sequences.push_back(match.representation);
    return sequences;
  }

  std::vector<std::string> proteinAccessions(const ConsensusMap& map)
  {
    std::vector<std::string> accessions;
    for (const auto& sequence : *map.getIdentificationData().getRuns()[0].getDatabaseSequences()) accessions.push_back(sequence.accession);
    return accessions;
  }

  /**
    Peptide identifications for comparing the filters of identification data with their counterparts: those of
    IDFilter_test5.idXML with RTs, m/z values (of the first hit), charges, target/decoy states, a duplicate hit, meta
    values, a decoy protein and protein groups
  */
  void legacyInput(std::vector<ProteinIdentification>& proteins, PeptideIdentificationList& peptides)
  {
    IdXMLFile().load(OPENMS_GET_TEST_DATA_PATH("IDFilter_test5.idXML"), proteins, peptides);
    for (Size i = 0; i < peptides.size(); ++i)
    {
      auto& hits = peptides[i].getHits();
      for (Size j = 0; j < hits.size(); ++j)
      {
        hits[j].setCharge(Int(1 + (i + j) % 3));
        hits[j].setMetaValue("predicted_RT_p_value", 0.1 * double(i + j));
        hits[j].setMetaValue("target_decoy", (i + j) % 2 == 1 ? "decoy" : "target");
        if (j == 0) hits[j].setMetaValue("protein_references", "unique");
      }
      peptides[i].setRT(100.0 * double(i));
      peptides[i].setMZ(hits[0].getSequence().getMZ(hits[0].getCharge()) * (1.0 + 0.5e-6));
    }
    peptides[2].getHits().push_back(peptides[2].getHits()[0]);
    proteins[0].getHits()[1].setMetaValue("target_decoy", "decoy");
    ProteinIdentification::ProteinGroup group;
    group.accessions = {"Q824A5", "S53854"};
    group.probability = 0.9;
    proteins[0].getIndistinguishableProteins().push_back(group);
    group.accessions = {"AAD30739"};
    group.probability = 0.5;
    proteins[0].getProteinGroups().push_back(group);
  }

  /// Peptide identifications with hits of @p sequences (e.g. a whitelist)
  PeptideIdentificationList withSequences(const std::vector<std::string>& sequences)
  {
    PeptideIdentification peptide;
    for (const auto& sequence : sequences) peptide.insertHit(PeptideHit(0, 0, 2, AASequence::fromString(sequence)));
    PeptideIdentificationList peptides;
    peptides.push_back(peptide);
    return peptides;
  }
} // namespace

START_TEST(IDFilter, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

using namespace OpenMS;
using namespace std;

// load input data
// @TODO: use an example with more than one peptide ID
vector<ProteinIdentification> global_proteins;
PeptideIdentificationList global_peptides;
IdXMLFile().load(OPENMS_GET_TEST_DATA_PATH("IDFilter_test.idXML"),
                 global_proteins, global_peptides);
global_peptides[0].sort(); // makes it easier to compare results

IDFilter* ptr = nullptr;
IDFilter* nullPointer = nullptr;

START_SECTION((IDFilter()))
  ptr = new IDFilter();
  TEST_NOT_EQUAL(ptr, nullPointer);
END_SECTION

START_SECTION((~IDFilter()))
  delete ptr;
END_SECTION

START_SECTION((template <class Container, class Predicate> static void removeMatchingItems(Container& items, const Predicate& pred)))
{
  vector<int> numbers(6);
  for (Size i = 0; i < 6; ++i)
  {
    numbers[i] = i;
  }
  IDFilter::removeMatchingItems(numbers, is_even);
  TEST_EQUAL(numbers.size(), 3);
  TEST_EQUAL(numbers[0], 1);
  TEST_EQUAL(numbers[1], 3);
  TEST_EQUAL(numbers[2], 5);
}
END_SECTION

START_SECTION((template <class Container, class Predicate> static void keepMatchingItems(Container& items, const Predicate& pred)))
{
  vector<int> numbers(6);
  for (Size i = 0; i < 6; ++i)
  {
    numbers[i] = i;
  }
  IDFilter::keepMatchingItems(numbers, is_even);
  TEST_EQUAL(numbers.size(), 3);
  TEST_EQUAL(numbers[0], 0);
  TEST_EQUAL(numbers[1], 2);
  TEST_EQUAL(numbers[2], 4);
}
END_SECTION

START_SECTION((template <class IdentificationType> static Size countHits(const vector<IdentificationType>& ids)))
{
  PeptideIdentificationList peptides(4);
  peptides[0].getHits().resize(1);
  peptides[1].getHits().resize(3);
  // no hits in peptides[2]
  peptides[3].getHits().resize(2);

  TEST_EQUAL(IDFilter::countHits(peptides), 6);
}
END_SECTION

START_SECTION((template <class IdentificationType> static bool getBestHit(const vector<IdentificationType>& identifications, bool assume_sorted, typename IdentificationType::HitType& best_hit)))
{
  PeptideIdentificationList peptides = global_peptides;
  PeptideHit best_hit;
  IDFilter::getBestHit(peptides, true, best_hit);
  TEST_REAL_SIMILAR(best_hit.getScore(), 40);
  TEST_EQUAL(best_hit.getSequence().toString(), "FINFGVNVEVLSRFQTK");

  peptides[0].setHigherScoreBetter(false);
  IDFilter::getBestHit(peptides, false, best_hit);
  TEST_REAL_SIMILAR(best_hit.getScore(), 10);
  TEST_EQUAL(best_hit.getSequence().toString(),
                    "MSLLSNM(Oxidation)ISIVKVGYNAR");
  ProteinHit best_hit2;
  IDFilter::getBestHit(global_proteins, false, best_hit2);
  TEST_REAL_SIMILAR(best_hit2.getScore(), 32.3);
  TEST_EQUAL(best_hit2.getAccession(), "Q824A5");
}
END_SECTION

START_SECTION((static void extractPeptideSequences(const PeptideIdentificationList& peptides, set<std::string>& sequences, bool ignore_mods = false)))
{
  set<std::string> seqs;
  IDFilter::extractPeptideSequences(global_peptides, seqs);
  TEST_EQUAL(seqs.size(), 11);
  vector<std::string> expected = ListUtils::create<std::string>("AITSDFANQAKTVLQNFK,DLEPGTDYEVTVSTLFGR,EGASTDFAALRTFLAEDGK,FINFGVNVEVLSRFQTK,LHASGITVTEIPVTATNFK,MRSLGYVAVISAVATDTDK,MSLLSNM(Oxidation)ISIVKVGYNAR,MSLLSNMISIVKVGYNAR,TGCDTWGQGTLVTVSSASTK,THPYGHAIVAGIERYPSK,TLCHHDATFDNLVWTPK");
  vector<std::string> expected_unmodified = ListUtils::create<std::string>("AITSDFANQAKTVLQNFK,DLEPGTDYEVTVSTLFGR,EGASTDFAALRTFLAEDGK,FINFGVNVEVLSRFQTK,LHASGITVTEIPVTATNFK,MRSLGYVAVISAVATDTDK,MSLLSNMISIVKVGYNAR,MSLLSNMISIVKVGYNAR,TGCDTWGQGTLVTVSSASTK,THPYGHAIVAGIERYPSK,TLCHHDATFDNLVWTPK");
  Size counter = 0;
  for (set<std::string>::iterator it = seqs.begin(); it != seqs.end(); ++it,
         ++counter)
  {
    TEST_EQUAL(*it, expected[counter]);
  }

  seqs.clear();
  IDFilter::extractPeptideSequences(global_peptides, seqs, true);
  TEST_EQUAL(seqs.size(), 10);
  counter = 0;
  for (set<std::string>::iterator it = seqs.begin(); it != seqs.end(); ++it,
         ++counter)
  {
    if (counter == 6) counter++; // skip the modified sequence
    TEST_EQUAL(*it, expected_unmodified[counter]);
  }
}
END_SECTION

START_SECTION((class PeptideDigestionFilter::operator(PeptideHit& hit)))
{
  ProteaseDigestion digestion;
  digestion.setEnzyme("Trypsin");
  
  IDFilter::PeptideDigestionFilter filter(digestion, 0, 1);
  vector<PeptideHit>hits, test_hits;

  
  // No cleavage
  hits.push_back(PeptideHit(0, 0, 0, AASequence::fromString("(MOD:00051)DFPIANGER")));
  hits.push_back(PeptideHit(0, 0, 0, AASequence::fromString("DFPIANGER")));
  hits.push_back(PeptideHit(0, 0, 0, AASequence::fromString("DFPIAN(Deamidated)GER")));

  // 1 - missed cleavage exception K before P
  hits.push_back(PeptideHit(0, 0, 0, AASequence::fromString("DFKPIARN(Deamidated)GER")));
  
  
  // 2 missed cleavages
  hits.push_back(PeptideHit(0, 0, 0, AASequence::fromString("(MOD:00051)DFPKIARNGER")));
  hits.push_back(PeptideHit(0, 0, 0, AASequence::fromString("DFPKIARNGER")));

  test_hits = hits;

  filter.filterPeptideSequences(test_hits);
  
  TEST_EQUAL(test_hits.size(), 4);
  for (UInt i = 0; i < test_hits.size(); i++)
  {
    TEST_EQUAL(test_hits[i].getSequence(), hits[i].getSequence());
  }

  IDFilter::PeptideDigestionFilter filter2(digestion, 0, 2);
  
  test_hits = hits;
  filter2.filterPeptideSequences(test_hits);
  
  TEST_EQUAL(test_hits.size(), hits.size());
  for (UInt i = 0; i < test_hits.size(); i++)
  {
    TEST_EQUAL(test_hits[i].getSequence(), hits[i].getSequence());
  }


  // Removing sequences
  hits.clear();
  hits.push_back(PeptideHit(0, 0, 0, AASequence::fromString("K(Dimethyl)FPIAUGR")));

  test_hits = hits;
  digestion.setEnzyme("Asp-N_ambic");
  
  //Should have exactly zero missed cleavages
  IDFilter::PeptideDigestionFilter filter3(digestion, 0, 0);

  filter3.filterPeptideSequences(test_hits);
  TEST_EQUAL(test_hits.size(), hits.size());
  for (UInt i = 0; i < test_hits.size(); i++)
  {
    TEST_EQUAL(test_hits[i].getSequence(), hits[i].getSequence());
  }

}
END_SECTION


START_SECTION((class DigestionFilter::operator()(const PeptideEvidence& evidence)))
{
  // PeptideEvidence start and end are 0-based and both inclusive. In this BSA N-terminus,
  // WVTFISLLLLFSSAYSR spans residues 2..18 (K1 before, G19 after): a fully tryptic product.
  std::vector<FASTAFile::FASTAEntry> proteins(1, FASTAFile::FASTAEntry("P02769", "", "MKWVTFISLLLLFSSAYSRGVFRR"));
  ProteaseDigestion digestion;
  digestion.setEnzyme("Trypsin");
  IDFilter::DigestionFilter filter(proteins, digestion, true, false);
  TEST_EQUAL(filter(PeptideEvidence("P02769", 2, 18, 'K', 'G')), true)
  // 2..19 (WVTFISLLLLFSSAYSRG) ends after G19, not after K/R: no tryptic product
  TEST_EQUAL(filter(PeptideEvidence("P02769", 2, 19, 'K', 'V')), false)
}
END_SECTION

START_SECTION((static void removeUnreferencedProteins(vector<ProteinIdentification>& proteins, PeptideIdentificationList& peptides)))
{
  vector<ProteinIdentification> proteins;
  PeptideIdentificationList peptides;
  IdXMLFile().load(OPENMS_GET_TEST_DATA_PATH("IDFilter_test4.idXML"),
                   proteins, peptides);
  IDFilter::removeUnreferencedProteins(proteins, peptides);
  vector<ProteinHit>& hits = proteins[0].getHits();

  TEST_EQUAL(hits.size(), 3);
  TEST_EQUAL(hits[0].getAccession(), "Q824A5");
  TEST_EQUAL(hits[1].getAccession(), "S53854");
  TEST_EQUAL(hits[2].getAccession(), "Q872T5");
}
END_SECTION

START_SECTION((static void removeDanglingProteinReferences(PeptideIdentificationList& peptides, const vector<ProteinIdentification>& proteins, bool remove_peptides_without_reference = false)))
{
  vector<ProteinIdentification> proteins = global_proteins;
  PeptideIdentificationList peptides = global_peptides;
  vector<PeptideHit>& peptide_hits = peptides[0].getHits();
  // create a peptide hit that matches to two proteins:
  peptide_hits[3].addPeptideEvidence(peptide_hits[4].getPeptideEvidences()[0]);
  TEST_EQUAL(peptide_hits[3].getPeptideEvidences().size(), 2);
  TEST_EQUAL(peptide_hits[4].getPeptideEvidences().size(), 1);
  proteins[0].getHits().resize(2);

  IDFilter::removeDanglingProteinReferences(peptides, proteins);
  TEST_EQUAL(peptide_hits.size(), 11);
  for (Size i = 0; i < peptide_hits.size(); ++i)
  {
    if ((i == 3) || (i == 4))
    {
      TEST_EQUAL(peptide_hits[i].getPeptideEvidences().size(), 1);
      TEST_EQUAL(peptide_hits[i].getPeptideEvidences()[0].
                        getProteinAccession(), "Q824A5");
    }
    else
    {
      TEST_EQUAL(peptide_hits[i].getPeptideEvidences().size(), 0);
    }
  }

  // remove peptide hits without any reference to an existing proteins:
  IDFilter::removeDanglingProteinReferences(peptides, proteins, true);
  TEST_EQUAL(peptide_hits.size(), 2);
}
END_SECTION

START_SECTION((static void removeDanglingProteinReferences(ConsensusMap& cmap, bool remove_peptides_without_reference = false)))
{
  // Build a ConsensusMap whose run "run1" knows PROT1/PROT2 but NOT the decoys.
  // An assigned PSM references PROT1 + DECOY_PROT1; a second assigned PSM
  // references only DECOY_PROT1; an unassigned PSM references PROT2 + DECOY_PROT2.
  auto make_cmap = []() {
    ConsensusMap cmap;

    ProteinIdentification prot;
    prot.setIdentifier("run1");
    ProteinHit ph1; ph1.setAccession("PROT1");
    ProteinHit ph2; ph2.setAccession("PROT2");
    prot.insertHit(ph1);
    prot.insertHit(ph2);
    MapPeptideIdentifications ids;
    ids.proteins = {prot};

    // assigned PSMs on a consensus feature
    PeptideHit hitA;
    hitA.setSequence(AASequence::fromString("PEPTIDEA"));
    { PeptideEvidence e; e.setProteinAccession("PROT1"); hitA.addPeptideEvidence(e); }
    { PeptideEvidence e; e.setProteinAccession("DECOY_PROT1"); hitA.addPeptideEvidence(e); }
    PeptideHit hitB;
    hitB.setSequence(AASequence::fromString("PEPTIDEB"));
    { PeptideEvidence e; e.setProteinAccession("DECOY_PROT1"); hitB.addPeptideEvidence(e); }
    PeptideIdentification pid;
    pid.setIdentifier("run1");
    pid.setScoreType("q-value");
    pid.setHigherScoreBetter(false);
    pid.setHits({hitA, hitB});

    ConsensusFeature cf;
    cf.setRT(1.0); cf.setMZ(100.0);
    ids.features[{0}].push_back(pid);
    cmap.push_back(cf);

    // unassigned PSM
    PeptideHit hitC;
    hitC.setSequence(AASequence::fromString("PEPTIDEC"));
    { PeptideEvidence e; e.setProteinAccession("PROT2"); hitC.addPeptideEvidence(e); }
    { PeptideEvidence e; e.setProteinAccession("DECOY_PROT2"); hitC.addPeptideEvidence(e); }
    PeptideIdentification upid;
    upid.setIdentifier("run1");
    upid.setScoreType("q-value");
    upid.setHigherScoreBetter(false);
    upid.setHits({hitC});
    ids.unassigned.push_back(upid);
    IdentificationDataConverter::importMapIdentifications(cmap, ids);

    return cmap;
  };

  // (1) keep PSMs, drop the dangling (decoy) evidences only
  {
    ConsensusMap cmap = make_cmap();
    IDFilter::removeDanglingProteinReferences(cmap, false);
    const auto ids = IdentificationDataConverter::exportMapIdentifications(cmap);

    const vector<PeptideHit>& assigned = ids.at({0})[0].getHits();
    TEST_EQUAL(assigned.size(), 2);
    TEST_EQUAL(assigned[0].getPeptideEvidences().size(), 1);
    TEST_STRING_EQUAL(assigned[0].getPeptideEvidences()[0].getProteinAccession(), "PROT1");
    TEST_EQUAL(assigned[1].getPeptideEvidences().size(), 0); // only DECOY_PROT1 -> removed

    // unassigned PSMs are processed too (include_unassigned defaults to true)
    const vector<PeptideHit>& unassigned = ids.unassigned[0].getHits();
    TEST_EQUAL(unassigned.size(), 1);
    TEST_EQUAL(unassigned[0].getPeptideEvidences().size(), 1);
    TEST_STRING_EQUAL(unassigned[0].getPeptideEvidences()[0].getProteinAccession(), "PROT2");
  }

  // (2) remove_peptides_without_reference: the PSM with only dangling refs is dropped
  {
    ConsensusMap cmap = make_cmap();
    IDFilter::removeDanglingProteinReferences(cmap, true);
    const auto ids = IdentificationDataConverter::exportMapIdentifications(cmap);
    const vector<PeptideHit>& assigned = ids.at({0})[0].getHits();
    TEST_EQUAL(assigned.size(), 1); // hitB removed (no surviving evidence)
    TEST_STRING_EQUAL(assigned[0].getPeptideEvidences()[0].getProteinAccession(), "PROT1");
  }
}
END_SECTION

START_SECTION((static void removeDanglingProteinReferences(ConsensusMap& cmap, const ProteinIdentification& ref_run, bool remove_peptides_without_reference = false)))
{
  // Filter ALL peptides against a single reference run that knows only PROT1,
  // so PROT2 (and both decoys) become dangling everywhere -- independent of the
  // per-run ProteinIdentifications stored on the map.
  ConsensusMap cmap;
  ProteinIdentification prot; prot.setIdentifier("run1");
  ProteinHit ph1; ph1.setAccession("PROT1");
  ProteinHit ph2; ph2.setAccession("PROT2");
  prot.insertHit(ph1);
  prot.insertHit(ph2);
  MapPeptideIdentifications ids;
  ids.proteins = {prot};

  PeptideHit hitA;
  hitA.setSequence(AASequence::fromString("PEPTIDEA"));
  { PeptideEvidence e; e.setProteinAccession("PROT1"); hitA.addPeptideEvidence(e); }
  { PeptideEvidence e; e.setProteinAccession("DECOY_PROT1"); hitA.addPeptideEvidence(e); }
  PeptideIdentification pid; pid.setIdentifier("run1"); pid.setScoreType("q-value"); pid.setHits({hitA});
  ConsensusFeature cf; cf.setRT(1.0); cf.setMZ(100.0);
  ids.features[{0}].push_back(pid);
  cmap.push_back(cf);

  PeptideHit hitC;
  hitC.setSequence(AASequence::fromString("PEPTIDEC"));
  { PeptideEvidence e; e.setProteinAccession("PROT2"); hitC.addPeptideEvidence(e); }
  PeptideIdentification upid; upid.setIdentifier("run1"); upid.setScoreType("q-value"); upid.setHits({hitC});
  ids.unassigned.push_back(upid);
  IdentificationDataConverter::importMapIdentifications(cmap, ids);

  ProteinIdentification ref_run;
  ProteinHit only1; only1.setAccession("PROT1");
  ref_run.insertHit(only1);

  IDFilter::removeDanglingProteinReferences(cmap, ref_run, false);
  const auto filtered = IdentificationDataConverter::exportMapIdentifications(cmap);

  // assigned hitA: PROT1 kept, DECOY_PROT1 removed
  const PeptideHit& a = filtered.at({0})[0].getHits()[0];
  TEST_EQUAL(a.getPeptideEvidences().size(), 1);
  TEST_STRING_EQUAL(a.getPeptideEvidences()[0].getProteinAccession(), "PROT1");

  // unassigned hitC: PROT2 is NOT in ref_run -> removed (ref_run overrides per-run)
  const PeptideHit& c = filtered.unassigned[0].getHits()[0];
  TEST_EQUAL(c.getPeptideEvidences().size(), 0);
}
END_SECTION

START_SECTION((bool updateProteinGroups(vector<ProteinIdentification::ProteinGroup>& groups, const vector<ProteinHit>& hits)))
{
  vector<ProteinIdentification::ProteinGroup> groups(2);
  groups[0].accessions.push_back("A");
  groups[0].probability = 0.1;
  groups[1].accessions.push_back("B");
  groups[1].accessions.push_back("C");
  groups[1].probability = 0.2;

  vector<ProteinHit> hits(3);
  hits[0].setAccession("C");
  hits[1].setAccession("B");
  hits[2].setAccession("A");

  vector<ProteinIdentification::ProteinGroup> groups_copy = groups;

  // no protein to remove:
  bool valid = IDFilter::updateProteinGroups(groups_copy, hits);
  TEST_EQUAL(valid, true);
  TEST_EQUAL(groups_copy.size(), 2);
  TEST_TRUE(groups_copy == groups);

  // remove full protein group:
  hits.pop_back();
  valid = IDFilter::updateProteinGroups(groups_copy, hits);
  TEST_EQUAL(valid, true);
  TEST_EQUAL(groups_copy.size(), 1);
  TEST_EQUAL(groups_copy[0].accessions.size(), 2);
  TEST_EQUAL(groups_copy[0].accessions[0], "B");
  TEST_EQUAL(groups_copy[0].accessions[1], "C");
  TEST_EQUAL(groups_copy[0].probability, 0.2);

  // remove part of a protein group:
  hits.pop_back();
  valid = IDFilter::updateProteinGroups(groups_copy, hits);
  TEST_EQUAL(valid, false);
  TEST_EQUAL(groups_copy.size(), 1);
  TEST_EQUAL(groups_copy[0].accessions.size(), 1);
  TEST_EQUAL(groups_copy[0].accessions[0], "C");
  TEST_EQUAL(groups_copy[0].probability, 0.2);
}
END_SECTION

START_SECTION(([EXTRA] updateProteinGroups keeps the quantities attached to a group))
{
  // The data arrays of a protein group hold the quantities PeptideAndProteinQuant attaches to it, and
  // they are indexed by sample resp. by (file, channel) - not by group member. Filtering a protein out
  // of a group therefore does not invalidate them, and rebuilding the group without them silently
  // threw protein abundances away in every tool that filters after quantification (Epifany,
  // ProteinInference, FalseDiscoveryRate, PercolatorAdapter, ProteomicsLFQ).
  vector<ProteinIdentification::ProteinGroup> groups(1);
  groups[0].accessions = {"A", "B"};
  groups[0].probability = 0.9;
  groups[0].getFloatDataArrays().resize(2);
  groups[0].getFloatDataArrays()[0].setName("abundances");
  groups[0].getFloatDataArrays()[0].assign({11.0f, 22.0f, 33.0f});
  groups[0].getFloatDataArrays()[1].setName("file_channel_level_abundance");
  groups[0].getFloatDataArrays()[1].assign({1.0f, 2.0f});
  groups[0].getStringDataArrays().resize(1);
  groups[0].getStringDataArrays()[0].setName("file_channel_level_filename");
  groups[0].getStringDataArrays()[0].assign({"fA", "fB"});
  groups[0].getIntegerDataArrays().resize(1);
  groups[0].getIntegerDataArrays()[0].setName("file_channel_level_channel");
  groups[0].getIntegerDataArrays()[0].assign({1, 2});

  // drop protein "B", so the group survives with one member fewer
  vector<ProteinHit> hits(1);
  hits[0].setAccession("A");

  const bool valid = IDFilter::updateProteinGroups(groups, hits);
  TEST_EQUAL(valid, false); // a protein was removed from the group
  TEST_EQUAL(groups.size(), 1);
  TEST_EQUAL(groups[0].accessions.size(), 1);
  TEST_EQUAL(groups[0].accessions[0], "A");

  // the quantities must have come along, names and values intact
  // (ABORT_IF, not TEST_EQUAL: the assertions are soft, so indexing an empty array below would take
  // the whole test binary down with a segfault instead of reporting which expectation failed)
  ABORT_IF(groups[0].getFloatDataArrays().size() != 2);
  ABORT_IF(groups[0].getStringDataArrays().size() != 1);
  ABORT_IF(groups[0].getIntegerDataArrays().size() != 1);
  TEST_EQUAL(groups[0].getFloatDataArrays().size(), 2);
  TEST_EQUAL(groups[0].getFloatDataArrays()[0].getName(), "abundances");
  TEST_EQUAL(groups[0].getFloatDataArrays()[0].size(), 3);
  TEST_REAL_SIMILAR(groups[0].getFloatDataArrays()[0][0], 11.0);
  TEST_REAL_SIMILAR(groups[0].getFloatDataArrays()[0][2], 33.0);
  TEST_EQUAL(groups[0].getFloatDataArrays()[1].getName(), "file_channel_level_abundance");
  TEST_EQUAL(groups[0].getStringDataArrays()[0][1], "fB");
  TEST_EQUAL(groups[0].getIntegerDataArrays()[0][1], 2);
}
END_SECTION

START_SECTION((template <class IdentificationType> static void removeEmptyIdentifications(vector<IdentificationType>& ids)))
{
  vector<ProteinIdentification> proteins(2);
  proteins[1].getHits().resize(1);
  IDFilter::removeEmptyIdentifications(proteins);
  TEST_EQUAL(proteins.size(), 1);
  TEST_EQUAL(proteins[0].getHits().size(), 1);

  PeptideIdentificationList peptides(2);
  peptides[0].getHits().resize(1);
  IDFilter::removeEmptyIdentifications(peptides);
  TEST_EQUAL(peptides.size(), 1);
  TEST_EQUAL(peptides[0].getHits().size(), 1);
}
END_SECTION

START_SECTION((template <class IdentificationType> static void filterHitsByScore(vector<IdentificationType>& ids, double threshold_score)))
{
  PeptideIdentificationList peptides = global_peptides;
  vector<PeptideHit>& peptide_hits = peptides[0].getHits();
  TEST_EQUAL(peptide_hits.size(), 11);

  IDFilter::filterHitsByScore(peptides, 33);
  TEST_EQUAL(peptide_hits.size(), 5);
  TEST_REAL_SIMILAR(peptide_hits[0].getScore(), 40);
  TEST_EQUAL(peptide_hits[0].getSequence().toString(), 
                    "FINFGVNVEVLSRFQTK");
  TEST_REAL_SIMILAR(peptide_hits[1].getScore(), 40);
  TEST_EQUAL(peptide_hits[1].getSequence().toString(),
                    "MSLLSNMISIVKVGYNAR");
  TEST_REAL_SIMILAR(peptide_hits[2].getScore(), 39);
  TEST_EQUAL(peptide_hits[2].getSequence().toString(),
                    "THPYGHAIVAGIERYPSK");
  TEST_REAL_SIMILAR(peptide_hits[3].getScore(), 34.85);
  TEST_EQUAL(peptide_hits[3].getSequence().toString(),
                    "LHASGITVTEIPVTATNFK");
  TEST_REAL_SIMILAR(peptide_hits[4].getScore(), 33.85);
  TEST_EQUAL(peptide_hits[4].getSequence().toString(),
                    "MRSLGYVAVISAVATDTDK");

  IDFilter::filterHitsByScore(peptides, 41);
  TEST_EQUAL(peptides[0].getScoreType(), "Mascot");
  TEST_EQUAL(peptide_hits.size(), 0);
}
END_SECTION

START_SECTION((template <class IdentificationType> static void filterHitsByScore(vector<IdentificationType>& ids, double threshold_score, IDScoreSwitcherAlgorithm::ScoreType score_type)))
{
  // The documented contract removes hits when the requested score type is absent.

  // Case A: the ID's main score type ("Mascot") IS the requested RAW score type, so this behaves
  // exactly like the 2-arg overload (threshold 33 keeps 5 hits).
  PeptideIdentificationList peptides = global_peptides; // score type "Mascot" (registered as RAW)
  TEST_NOT_EQUAL(peptides[0].getHits().size(), 0);
  IDFilter::filterHitsByScore(peptides.getData(), 33.0, IDScoreSwitcherAlgorithm::ScoreType::RAW);
  TEST_EQUAL(peptides[0].getHits().size(), 5);

  // Case B (the regression this fixes): the requested score type (PEP) is present neither as the
  // main score ("Mascot") nor as any secondary score, so ALL hits of that ID must be removed.
  PeptideIdentificationList missing = global_peptides;
  TEST_NOT_EQUAL(missing[0].getHits().size(), 0);
  IDFilter::filterHitsByScore(missing.getData(), 0.0, IDScoreSwitcherAlgorithm::ScoreType::PEP);
  TEST_EQUAL(missing[0].getHits().size(), 0); // documented contract: hits removed, NOT kept
}
END_SECTION

START_SECTION((template <class IdentificationType> static void keepNBestHits(vector<IdentificationType>& ids, Size n)))
{
  PeptideIdentificationList peptides = global_peptides;
  vector<PeptideHit>& peptide_hits = peptides[0].getHits();

  IDFilter::keepNBestHits(peptides, 3);
  TEST_EQUAL(peptides[0].getScoreType(), "Mascot");

  TEST_EQUAL(peptide_hits.size(), 3);
  TEST_REAL_SIMILAR(peptide_hits[0].getScore(), 40);
  TEST_EQUAL(peptide_hits[0].getSequence().toString(), 
                    "FINFGVNVEVLSRFQTK");
  TEST_REAL_SIMILAR(peptide_hits[1].getScore(), 40);
  TEST_EQUAL(peptide_hits[1].getSequence().toString(),
                    "MSLLSNMISIVKVGYNAR");
  TEST_REAL_SIMILAR(peptide_hits[2].getScore(), 39);
  TEST_EQUAL(peptide_hits[2].getSequence().toString(),
                    "THPYGHAIVAGIERYPSK");
}
END_SECTION

START_SECTION((template <class IdentificationType> static void filterHitsByRank(vector<IdentificationType>& ids, Size min_rank, Size max_rank)))
{
  vector<ProteinIdentification> proteins = global_proteins;
  PeptideIdentificationList peptides = global_peptides;

  IDFilter::filterHitsByRank(peptides, 1, 5);
  TEST_EQUAL(peptides[0].getHits().size(), 6); // two rank 1 hits (same score)

  IDFilter::filterHitsByRank(proteins, 3, 10);
  TEST_EQUAL(proteins[0].getHits().size(), 2);
}
END_SECTION

START_SECTION((template <class IdentificationType> static void removeDecoyHits(vector<IdentificationType>& ids)))
{
  vector<ProteinIdentification> proteins(1);
  proteins[0].getHits().resize(5);
  proteins[0].getHits()[0].setMetaValue("target_decoy", "target");
  proteins[0].getHits()[1].setMetaValue("target_decoy", "decoy");
  // no meta value on hit 2
  proteins[0].getHits()[3].setMetaValue("isDecoy", "true");
  proteins[0].getHits()[4].setMetaValue("isDecoy", "false");
  IDFilter::removeDecoyHits(proteins);
  TEST_EQUAL(proteins[0].getHits().size(), 3);
  TEST_EQUAL(proteins[0].getHits()[0].getMetaValue("target_decoy"),
                    "target");
  TEST_EQUAL(proteins[0].getHits()[1].metaValueExists("target_decoy"), false);
  TEST_EQUAL(proteins[0].getHits()[1].metaValueExists("isDecoy"), false);
  TEST_EQUAL(proteins[0].getHits()[2].getMetaValue("isDecoy"), "false");

  PeptideIdentificationList peptides(1);
  peptides[0].getHits().resize(6);
  peptides[0].getHits()[0].setMetaValue("target_decoy", "target");
  peptides[0].getHits()[1].setMetaValue("target_decoy", "decoy");
  peptides[0].getHits()[2].setMetaValue("target_decoy", "target+decoy");
  // no meta value on hit 3
  peptides[0].getHits()[4].setMetaValue("isDecoy", "true");
  peptides[0].getHits()[5].setMetaValue("isDecoy", "false");
  IDFilter::removeDecoyHits(peptides);
  TEST_EQUAL(peptides[0].getHits().size(), 4);
  TEST_EQUAL(peptides[0].getHits()[0].getMetaValue("target_decoy"),
                    "target");
  TEST_EQUAL(peptides[0].getHits()[1].getMetaValue("target_decoy"),
                    "target+decoy");
  TEST_EQUAL(peptides[0].getHits()[2].metaValueExists("target_decoy"), false);
  TEST_EQUAL(peptides[0].getHits()[2].metaValueExists("isDecoy"), false);
  TEST_EQUAL(peptides[0].getHits()[3].getMetaValue("isDecoy"), "false");
}
END_SECTION

START_SECTION((template <class IdentificationType> static void removeHitsMatchingProteins(vector<IdentificationType>& ids, const set<std::string> accessions)))
{
  set<std::string> accessions;
  accessions.insert("Q824A5");
  accessions.insert("Q872T5");

  vector<ProteinIdentification> proteins = global_proteins;
  IDFilter::removeHitsMatchingProteins(proteins, accessions);

  TEST_EQUAL(proteins[0].getScoreType(), "Mascot");
  TEST_EQUAL(proteins[0].getHits().size(), 2);
  TEST_EQUAL(proteins[0].getHits()[0].getAccession(), "AAD30739");
  TEST_EQUAL(proteins[0].getHits()[1].getAccession(), "S53854");

  PeptideIdentificationList peptides = global_peptides;
  IDFilter::removeHitsMatchingProteins(peptides, accessions);

  TEST_EQUAL(peptides[0].getScoreType(), "Mascot");
  TEST_EQUAL(peptides[0].getHits().size(), 9);
  // check some examples:
  TEST_EQUAL(peptides[0].getHits()[0].getSequence().toString(),
                    "FINFGVNVEVLSRFQTK");
  TEST_EQUAL(peptides[0].getHits()[3].getSequence().toString(),
                    "EGASTDFAALRTFLAEDGK");
  TEST_EQUAL(peptides[0].getHits()[8].getSequence().toString(),
                    "MSLLSNM(Oxidation)ISIVKVGYNAR");
}
END_SECTION

START_SECTION((template <class IdentificationType> static void keepHitsMatchingProteins(vector<IdentificationType>& ids, const set<std::string> accessions)))
{
  set<std::string> accessions;
  accessions.insert("Q824A5");
  accessions.insert("Q872T5");

  vector<ProteinIdentification> proteins = global_proteins;
  IDFilter::keepHitsMatchingProteins(proteins, accessions);

  TEST_EQUAL(proteins[0].getScoreType(), "Mascot");
  TEST_EQUAL(proteins[0].getHits().size(), 2);
  TEST_EQUAL(proteins[0].getHits()[0].getAccession(), "Q824A5");
  TEST_EQUAL(proteins[0].getHits()[1].getAccession(), "Q872T5");

  PeptideIdentificationList peptides = global_peptides;
  IDFilter::keepHitsMatchingProteins(peptides, accessions);

  TEST_EQUAL(peptides[0].getScoreType(), "Mascot");
  TEST_EQUAL(peptides[0].getHits().size(), 2);
  TEST_EQUAL(peptides[0].getHits()[0].getSequence().toString(),
                    "LHASGITVTEIPVTATNFK");
  TEST_EQUAL(peptides[0].getHits()[1].getSequence().toString(),
                    "MRSLGYVAVISAVATDTDK");
}
END_SECTION

START_SECTION((static void keepBestPeptideHits(PeptideIdentificationList& peptides, bool strict = false)))
{
  PeptideIdentificationList peptides = global_peptides;
  vector<PeptideHit>& peptide_hits = peptides[0].getHits();

  // not strict:
  IDFilter::keepBestPeptideHits(peptides);
  TEST_EQUAL(peptides[0].getScoreType(), "Mascot");
  TEST_EQUAL(peptide_hits.size(), 2);
  TEST_REAL_SIMILAR(peptide_hits[0].getScore(), 40);
  TEST_EQUAL(peptide_hits[0].getSequence().toString(),
                    "FINFGVNVEVLSRFQTK");
  TEST_REAL_SIMILAR(peptide_hits[1].getScore(), 40);
  TEST_EQUAL(peptide_hits[1].getSequence().toString(),
                    "MSLLSNMISIVKVGYNAR");

  // strict:
  IDFilter::keepBestPeptideHits(peptides, true);
  TEST_EQUAL(peptides[0].getScoreType(), "Mascot");
  TEST_EQUAL(peptide_hits.size(), 0);
}
END_SECTION

START_SECTION((static void filterPeptidesByLength(PeptideIdentificationList& peptides, Size min_length, Size max_length = UINT_MAX)))
{
  PeptideIdentificationList peptides = global_peptides;
  AASequence eighter = AASequence::fromString("OKTAMERR");
  AASequence niner = AASequence::fromString("NONAMERRR");
  AASequence tener = AASequence::fromString("DECAMERRRR");
  peptides[0].insertHit(PeptideHit(99.99, 1, 2, eighter));
  peptides[0].insertHit(PeptideHit(99.99, 1, 2, niner));
  peptides[0].insertHit(PeptideHit(99.99, 1, 2, tener));
  TEST_EQUAL(peptides[0].getHits().size(), 14);

  PeptideIdentificationList peptides2 = peptides;
  vector<PeptideHit>& peptide_hits = peptides2[0].getHits();
  IDFilter::filterPeptidesByLength(peptides2, 10);
  TEST_EQUAL(peptide_hits.size(), 12)
  for (Size i = 0; i < peptide_hits.size(); ++i)
  {
    TEST_EQUAL(peptide_hits[i].getSequence().size() >= 10, true);
  }

  peptides2 = peptides;
  IDFilter::filterPeptidesByLength(peptides2, 9, 10);
  TEST_EQUAL(peptide_hits.size(), 2);
  for (Size i = 0; i < peptide_hits.size(); ++i)
  {
    TEST_EQUAL(peptide_hits[i].getSequence().size() >= 9, true);
    TEST_EQUAL(peptide_hits[i].getSequence().size() <= 10, true);
  }

  peptides2 = peptides;
  IDFilter::filterPeptidesByLength(peptides2, 9, 8);
  TEST_EQUAL(peptide_hits.size(), 13)
  for (Size i = 0; i < peptide_hits.size(); ++i)
  {
    TEST_EQUAL(peptide_hits[i].getSequence().size() >= 9, true);
  }
}
END_SECTION

START_SECTION((static void filterPeptidesByCharge(PeptideIdentificationList& peptides, Size min_charge, Size max_charge)))
{
  PeptideIdentificationList peptides = global_peptides;
  vector<PeptideHit>& hits = peptides[0].getHits();
  hits[3].setCharge(3);
  hits[4].setCharge(4);
  hits[6].setCharge(3);
  hits[8].setCharge(1);
  hits[10].setCharge(5);

  IDFilter::filterPeptidesByCharge(peptides, 3, 4);
  TEST_EQUAL(hits.size(), 3);
  TEST_EQUAL(hits[0].getCharge(), 3);
  TEST_EQUAL(hits[1].getCharge(), 4);
  TEST_EQUAL(hits[2].getCharge(), 3);
}
END_SECTION

START_SECTION((static void filterPeptidesByRT(PeptideIdentificationList& peptides, double min_rt, double max_rt)))
{
  PeptideIdentificationList peptides(5);
  peptides[1].setRT(1);
  peptides[2].setRT(2);
  peptides[3].setRT(2.5);
  peptides[4].setRT(1.5);

  IDFilter::filterPeptidesByRT(peptides, 1.0, 1.9);
  TEST_EQUAL(peptides.size(), 2);
  TEST_EQUAL(peptides[0].getRT(), 1.0);
  TEST_EQUAL(peptides[1].getRT(), 1.5);
}
END_SECTION

START_SECTION((static void filterPeptidesByMZ(PeptideIdentificationList& peptides, double min_mz, double max_mz)))
{
  PeptideIdentificationList peptides(5);
  peptides[1].setMZ(111.1);
  peptides[2].setMZ(222.2);
  peptides[3].setMZ(225.5);
  peptides[4].setMZ(115.5);

  IDFilter::filterPeptidesByMZ(peptides, 112.0, 223.3);
  TEST_EQUAL(peptides.size(), 2);
  TEST_EQUAL(peptides[0].getMZ(), 222.2);
  TEST_EQUAL(peptides[1].getMZ(), 115.5);
}
END_SECTION

START_SECTION((static void filterPeptidesByMZError(PeptideIdentificationList& peptides, double mass_error, bool unit_ppm)))
{
  PeptideIdentificationList peptides = global_peptides;
  peptides[0].setMZ(1000.0);
  IDFilter::filterPeptidesByMZError(peptides, 1, false); // in Da
  TEST_EQUAL(peptides[0].getHits().size(), 7);
  for (vector<PeptideHit>::iterator it = peptides[0].getHits().begin(); 
       it != peptides[0].getHits().end(); ++it)
  {
    double mz = it->getSequence().getMonoWeight(Residue::Full, 2) / 2.0;
    TEST_EQUAL((mz >= 999.0) && (mz <= 1001.0), true);
  }

  IDFilter::filterPeptidesByMZError(peptides, 100.0, true); // in PPM
  TEST_EQUAL(peptides[0].getHits().size(), 4);
}
END_SECTION

START_SECTION((static void filterPeptidesByRTPredictPValue(PeptideIdentificationList& peptides, const std::string& metavalue_key, double threshold = 0.05)))
{
  vector<ProteinIdentification> proteins;
  PeptideIdentificationList peptides;

  { // RT prediction:
    IdXMLFile().load(OPENMS_GET_TEST_DATA_PATH("IDFilter_test2.idXML"), 
                     proteins, peptides);
    IDFilter::filterPeptidesByRTPredictPValue(peptides, "predicted_RT_p_value",
                                              0.08);
    vector<PeptideHit>& hits = peptides[0].getHits();

    TEST_EQUAL(hits.size(), 4);
    TEST_EQUAL(hits[0].getSequence().toString(), "LHASGITVTEIPVTATNFK");
    TEST_EQUAL(hits[1].getSequence().toString(), "DLEPGTDYEVTVSTLFGR");
    TEST_EQUAL(hits[2].getSequence().toString(), "FINFGVNVEVLSRFQTK");
    TEST_EQUAL(hits[3].getSequence().toString(), "MSLLSNMISIVKVGYNAR");
  }
  { // first dim. RT prediction:
    IdXMLFile().load(OPENMS_GET_TEST_DATA_PATH("IDFilter_test3.idXML"),
                     proteins, peptides);
    IDFilter::filterPeptidesByRTPredictPValue(peptides,
                                              "predicted_RT_p_value_first_dim",
                                              0.08);
    vector<PeptideHit>& hits = peptides[0].getHits();

    TEST_EQUAL(hits.size(), 4);
    TEST_EQUAL(hits[0].getSequence().toString(), "LHASGITVTEIPVTATNFK");
    TEST_EQUAL(hits[1].getSequence().toString(), "DLEPGTDYEVTVSTLFGR");
    TEST_EQUAL(hits[2].getSequence().toString(), "FINFGVNVEVLSRFQTK");
    TEST_EQUAL(hits[3].getSequence().toString(), "MSLLSNMISIVKVGYNAR");
  }
}
END_SECTION

START_SECTION((static void removePeptidesWithMatchingModifications(PeptideIdentificationList& peptides, const set<std::string>& modifications)))
{
  PeptideIdentificationList peptides = global_peptides;
  set<std::string> mods;
  mods.insert("Carbamidomethyl (C)"); // not present in the data
  IDFilter::removePeptidesWithMatchingModifications(peptides, mods);
  TEST_TRUE(peptides == global_peptides); // no changes

  mods.clear(); // filter any mod.
  IDFilter::removePeptidesWithMatchingModifications(peptides, mods);
  TEST_EQUAL(peptides[0].getHits().size(), 10);
  for (vector<PeptideHit>::iterator it = peptides[0].getHits().begin();
       it != peptides[0].getHits().end(); ++it)
  {
    TEST_EQUAL(it->getSequence().isModified(), false);
  }

  peptides = global_peptides;
  mods.insert("Oxidation (M)"); // present in the data
  IDFilter::removePeptidesWithMatchingModifications(peptides, mods);
  TEST_EQUAL(peptides[0].getHits().size(), 10);
  for (vector<PeptideHit>::iterator it = peptides[0].getHits().begin();
       it != peptides[0].getHits().end(); ++it)
  {
    TEST_EQUAL(it->getSequence().isModified(), false);
  }
}
END_SECTION

START_SECTION((static bool hasMatchingModification(const AASequence& seq, const std::set<std::string>& modifications)))
{
  const AASequence unmodified = AASequence::fromString("PEPTIDEMK");
  const AASequence oxidized = AASequence::fromString("PEPTIDEM(Oxidation)K");
  const AASequence acetylated = AASequence::fromString(".(Acetyl)PEPTIDEMK");

  TEST_FALSE(IDFilter::hasMatchingModification(unmodified, {"Oxidation (M)"}))
  TEST_TRUE(IDFilter::hasMatchingModification(oxidized, {"Oxidation (M)"}))
  TEST_TRUE(IDFilter::hasMatchingModification(oxidized, {"Acetyl (N-term)", "Oxidation (M)"}))
  // the same modification with another specificity is a different modification
  TEST_FALSE(IDFilter::hasMatchingModification(oxidized, {"Oxidation (W)"}))
  // terminal modifications
  TEST_TRUE(IDFilter::hasMatchingModification(acetylated, {"Acetyl (N-term)"}))
  TEST_FALSE(IDFilter::hasMatchingModification(acetylated, {"Acetyl (K)"}))
  // an empty set matches nothing, also for a modified sequence
  TEST_FALSE(IDFilter::hasMatchingModification(oxidized, {}))
}
END_SECTION

START_SECTION((static void removePeptidesWithMatchingRegEx(PeptideIdentificationList& peptides, const std::string& regex)))
{
  PeptideIdentificationList peptides = global_peptides;
  std::string re{"[BJXZ]"};

  IDFilter::removePeptidesWithMatchingRegEx(peptides, re);
  TEST_TRUE(peptides == global_peptides); // no changes

  PeptideHit aaa_hit1;
  aaa_hit1.setSequence(AASequence::fromString("BBBBB"));
  PeptideHit aaa_hit2;
  aaa_hit2.setSequence(AASequence::fromString("JJJJJ"));
  PeptideHit aaa_hit3;
  aaa_hit3.setSequence(AASequence::fromString("XXXXX"));
  peptides[0].getHits().push_back(aaa_hit1);
  peptides[0].getHits().push_back(aaa_hit2);
  peptides[0].getHits().push_back(aaa_hit3);

  TEST_EQUAL(peptides == global_peptides, false); // added aaa peptides
  TEST_EQUAL(peptides[0].getHits().size(), 14);

  IDFilter::removePeptidesWithMatchingRegEx(peptides, re);
  /// aaa peptides should now be removed
  TEST_TRUE(peptides == global_peptides);
  TEST_EQUAL(peptides[0].getHits().size(), 11);
}
END_SECTION

START_SECTION((static void keepPeptidesWithMatchingModifications(PeptideIdentificationList& peptides, const set<std::string>& modifications)))
{
  PeptideIdentificationList peptides = global_peptides;
  set<std::string> mods;
  mods.insert("Oxidation (M)");
  IDFilter::keepPeptidesWithMatchingModifications(peptides, mods);
  TEST_EQUAL(peptides[0].getHits().size(), 1);
  TEST_EQUAL(peptides[0].getHits()[0].getSequence().toString(),
                    "MSLLSNM(Oxidation)ISIVKVGYNAR");

  // terminal mods:
  AASequence seq = AASequence::fromString("(Acetyl)PEPTIDER.(Arg-loss)");
  peptides[0].getHits().resize(2);
  peptides[0].getHits()[1].setSequence(seq);
  mods.insert("Acetyl (N-term)");
  IDFilter::keepPeptidesWithMatchingModifications(peptides, mods);
  TEST_EQUAL(peptides[0].getHits().size(), 2);

  mods.clear();
  mods.insert("Arg-loss (C-term R)");
  IDFilter::keepPeptidesWithMatchingModifications(peptides, mods);
  TEST_EQUAL(peptides[0].getHits().size(), 1);

  // mod. not present in the data:
  mods.clear();
  mods.insert("Carbamidomethyl (C)");
  IDFilter::keepPeptidesWithMatchingModifications(peptides, mods);
  TEST_EQUAL(peptides[0].getHits().size(), 0);
}
END_SECTION

START_SECTION((static void removePeptidesWithMatchingSequences(PeptideIdentificationList& peptides, const PeptideIdentificationList& bad_peptides, bool ignore_mods = false)))
{
  PeptideIdentificationList peptides = global_peptides;
  vector<PeptideHit>& peptide_hits = peptides[0].getHits();
  PeptideIdentificationList bad_peptides(1);
  vector<PeptideHit>& bad_hits = bad_peptides[0].getHits();
  bad_hits.resize(8);
  bad_hits[0].setSequence(AASequence::fromString("LHASGITVTEIPVTATNFK"));
  bad_hits[1].setSequence(AASequence::fromString("MRSLGYVAVISAVATDTDK"));
  bad_hits[2].setSequence(AASequence::fromString("EGASTDFAALRTFLAEDGK"));
  bad_hits[3].setSequence(AASequence::fromString("DLEPGTDYEVTVSTLFGR"));
  bad_hits[4].setSequence(AASequence::fromString("FINFGVNVEVLSRFQTK"));
  bad_hits[5].setSequence(AASequence::fromString("MSLLSNMISIVKVGYNAR"));
  bad_hits[6].setSequence(AASequence::fromString("THPYGHAIVAGIERYPSK"));
  bad_hits[7].setSequence(AASequence::fromString("AITSDFANQAKTVLQNFK"));

  // modification-aware filtering:
  IDFilter::removePeptidesWithMatchingSequences(peptides, bad_peptides, false);
  TEST_EQUAL(peptides[0].getScoreType(), "Mascot");
  TEST_EQUAL(peptide_hits.size(), 3);
  TEST_EQUAL(peptide_hits[0].getSequence(),
             AASequence::fromString("TGCDTWGQGTLVTVSSASTK"));
  TEST_REAL_SIMILAR(peptide_hits[0].getScore(), 10.93);
  TEST_EQUAL(peptide_hits[1].getSequence(),
             AASequence::fromString("TLCHHDATFDNLVWTPK"));
  TEST_REAL_SIMILAR(peptide_hits[1].getScore(), 10.37);
  TEST_EQUAL(peptide_hits[2].getSequence(),
             AASequence::fromString("MSLLSNM(Oxidation)ISIVKVGYNAR"));
  TEST_REAL_SIMILAR(peptide_hits[2].getScore(), 10);

  // modification-unaware filtering:
  IDFilter::removePeptidesWithMatchingSequences(peptides, bad_peptides, true);
  TEST_EQUAL(peptides[0].getScoreType(), "Mascot");
  TEST_EQUAL(peptide_hits.size(), 2);
  TEST_EQUAL(peptide_hits[0].getSequence().toString(), 
                    "TGCDTWGQGTLVTVSSASTK");
  TEST_REAL_SIMILAR(peptide_hits[0].getScore(), 10.93);
  TEST_EQUAL(peptide_hits[1].getSequence().toString(), 
                    "TLCHHDATFDNLVWTPK");
  TEST_REAL_SIMILAR(peptide_hits[1].getScore(), 10.37);
}
END_SECTION

START_SECTION((static void keepPeptidesWithMatchingSequences(PeptideIdentificationList& peptides, const PeptideIdentificationList& good_peptides, bool ignore_mods = false)))
{
  PeptideIdentificationList peptides = global_peptides;
  vector<PeptideHit>& peptide_hits = peptides[0].getHits();
  PeptideIdentificationList good_peptides(1);
  vector<PeptideHit>& good_hits = good_peptides[0].getHits();
  good_hits.resize(3);
  good_hits[0].setSequence(AASequence::fromString("TGCDTWGQGTLVTVSSASTK"));
  good_hits[1].setSequence(AASequence::fromString("TLCHHDATFDNLVWTPK"));
  good_hits[2].setSequence(AASequence::fromString("MSLLSNM(Oxidation)ISIVKVGYNAR"));

  // modification-unaware filtering:
  IDFilter::keepPeptidesWithMatchingSequences(peptides, good_peptides, true);
  TEST_EQUAL(peptides[0].getScoreType(), "Mascot");
  TEST_EQUAL(peptide_hits.size(), 4);
  TEST_EQUAL(peptide_hits[0].getSequence().toString(), 
                    "MSLLSNMISIVKVGYNAR");
  TEST_REAL_SIMILAR(peptide_hits[0].getScore(), 40);
  TEST_EQUAL(peptide_hits[1].getSequence().toString(),
                    "TGCDTWGQGTLVTVSSASTK");
  TEST_REAL_SIMILAR(peptide_hits[1].getScore(), 10.93);
  TEST_EQUAL(peptide_hits[2].getSequence().toString(),
                    "TLCHHDATFDNLVWTPK");
  TEST_REAL_SIMILAR(peptide_hits[2].getScore(), 10.37);
  TEST_EQUAL(peptide_hits[3].getSequence().toString(),
                    "MSLLSNM(Oxidation)ISIVKVGYNAR");
  TEST_REAL_SIMILAR(peptide_hits[3].getScore(), 10);

  // modification-aware filtering:
  IDFilter::keepPeptidesWithMatchingSequences(peptides, good_peptides, false);
  TEST_EQUAL(peptides[0].getScoreType(), "Mascot");
  TEST_EQUAL(peptide_hits.size(), 3);
  TEST_EQUAL(peptide_hits[0].getSequence().toString(),
                    "TGCDTWGQGTLVTVSSASTK");
  TEST_REAL_SIMILAR(peptide_hits[0].getScore(), 10.93);
  TEST_EQUAL(peptide_hits[1].getSequence().toString(),
                    "TLCHHDATFDNLVWTPK");
  TEST_REAL_SIMILAR(peptide_hits[1].getScore(), 10.37);
  TEST_EQUAL(peptide_hits[2].getSequence().toString(),
                    "MSLLSNM(Oxidation)ISIVKVGYNAR");
  TEST_REAL_SIMILAR(peptide_hits[2].getScore(), 10);
}
END_SECTION

START_SECTION((static void keepUniquePeptidesPerProtein(PeptideIdentificationList& peptides)))
{
  PeptideIdentificationList peptides(1);
  vector<PeptideHit>& hits = peptides[0].getHits();
  hits.resize(4);
  hits[0].setMetaValue("protein_references", "non-unique");
  hits[1].setMetaValue("protein_references", "unmatched");
  // no meta value for hit 2
  hits[3].setMetaValue("protein_references", "unique");
  IDFilter::keepUniquePeptidesPerProtein(peptides);
  TEST_EQUAL(hits.size(), 1);
  TEST_EQUAL(hits[0].getMetaValue("protein_references"), "unique");
}
END_SECTION

START_SECTION((static void removeDuplicatePeptideHits(PeptideIdentificationList& peptides, bool seq_only)))
{
  PeptideIdentificationList peptides(1, global_peptides[0]);
  vector<PeptideHit>& hits = peptides[0].getHits();
  hits.clear();
  PeptideHit hit;
  hit.setSequence(AASequence::fromString("DFPIANGER"));
  hit.setCharge(1);
  hit.setScore(0.3);
  hits.push_back(hit);
  hit.setCharge(2);
  hits.push_back(hit);
  hit.setScore(0.5);
  hits.push_back(hit);
  hit.setSequence(AASequence::fromString("DFPIANGEK"));
  hits.push_back(hit);
  hits.push_back(hit);
  hits.push_back(hit);
  hit.setCharge(5);
  hits.push_back(hit);
  TEST_EQUAL(hits.size(), 7);

  IDFilter::removeDuplicatePeptideHits(peptides);
  TEST_EQUAL(hits.size(), 5);
  TEST_EQUAL(hits[3].getSequence().toString(), "DFPIANGEK");
  TEST_EQUAL(hits[3].getCharge(), 2);
  TEST_EQUAL(hits[4].getSequence().toString(), "DFPIANGEK");
  TEST_EQUAL(hits[4].getCharge(), 5);

  IDFilter::removeDuplicatePeptideHits(peptides, true);
  TEST_EQUAL(hits.size(), 2);
  TEST_EQUAL(hits[0].getSequence().toString(), "DFPIANGER");
  TEST_EQUAL(hits[0].getScore(), 0.3);
  TEST_EQUAL(hits[1].getSequence().toString(), "DFPIANGEK");
}
END_SECTION

START_SECTION((static void keepNBestSpectra(PeptideIdentificationList& peptides, Size n)))
{
  vector<ProteinIdentification> proteins;
  PeptideIdentificationList peptides;
  IdXMLFile().load(OPENMS_GET_TEST_DATA_PATH("IDFilter_test5.idXML"),
                   proteins, peptides);

  cout << peptides[0].getHits()[0].getSequence().toString() << endl;
  cout << peptides[1].getHits()[0].getSequence().toString() << endl;

  IDFilter::keepNBestSpectra(peptides, 2); // keep best two spectra (those with best hits)

  TEST_EQUAL(peptides.size(), 2);

  vector<PeptideHit> peptide_hits = peptides[0].getHits();
  TEST_EQUAL(peptide_hits.size(), 2);

  peptide_hits = peptides[1].getHits();
  TEST_EQUAL(peptide_hits.size(), 2);

  cout << peptides[0].getHits()[0].getSequence().toString() << endl;
  cout << peptides[1].getHits()[0].getSequence().toString() << endl;
  TEST_REAL_SIMILAR(peptides[0].getHits()[0].getScore(), 1000);
  TEST_REAL_SIMILAR(peptides[1].getHits()[0].getScore(), 40);

  // spectra without hits (e.g. left over by keepBestPerPeptide) rank last, also among each other
  IdXMLFile().load(OPENMS_GET_TEST_DATA_PATH("IDFilter_test5.idXML"),
                   proteins, peptides);
  const Size n_with_hits = peptides.size();
  PeptideIdentificationList with_empty;
  for (const PeptideIdentification& pep : peptides)
  {
    for (Size i = 0; i < 3; ++i)
    {
      PeptideIdentification empty = pep;
      empty.setHits({});
      with_empty.push_back(empty);
    }
    with_empty.push_back(pep);
  }
  IDFilter::keepNBestSpectra(with_empty, n_with_hits);
  TEST_EQUAL(with_empty.size(), n_with_hits);
  for (const PeptideIdentification& pep : with_empty)
  {
    TEST_EQUAL(pep.getHits().empty(), false);
  }
  TEST_REAL_SIMILAR(with_empty[0].getHits()[0].getScore(), 1000);
}
END_SECTION

START_SECTION((static void keepNBestPeptideHits(ConsensusMap& map, Size n)))
{
  auto map = nativeMap();
  IDFilter::keepNBestPeptideHits(map, 1);
  TEST_EQUAL(ListUtils::concatenate(matchSequences(map), ","), "PEPTIDEA,PEPTIDEA,PEPTIDEC")
  // the feature keeps its link to the best match only
  TEST_EQUAL(map[0].getIDMatches().size(), 1)
  TEST_EQUAL(map[0].getLinkedIdentifications(map.getIdentificationData())[0].matches[0]->representation, "PEPTIDEA")
}
END_SECTION

START_SECTION((static void keepNBestPeptideHits(FeatureMap& map, Size n)))
{
  FeatureMap map;
  map.getIdentificationData() = nativeMap().getIdentificationData();
  IDFilter::keepNBestPeptideHits(map, 2);
  TEST_EQUAL(map.getIdentificationData().getRuns()[0].getNumberOfMatches(), 4)
}
END_SECTION

START_SECTION((static void filterHitsByScore(ConsensusMap& map, double threshold_score)))
{
  auto map = nativeMap();
  // q-values: lower is better
  IDFilter::filterHitsByScore(map, 0.02);
  TEST_EQUAL(ListUtils::concatenate(matchSequences(map), ","), "PEPTIDEA,PEPTIDEA")
  // identifications stay, also without matches (the unassigned one of PEPTIDEC)
  TEST_EQUAL(map.getIdentificationData().getRuns()[0].getNumberOfIdentifications(), 5)
  TEST_EQUAL(map[0].getIDMatches().size(), 1)

  // the identifications of the map are filtered as peptide identifications
  auto expected = IdentificationDataConverter::exportMapIdentifications(nativeMap());
  for (auto& [path, peptides] : expected.features) IDFilter::filterHitsByScore(peptides, 0.02);
  IDFilter::filterHitsByScore(expected.unassigned, 0.02);
  const auto actual = IdentificationDataConverter::exportMapIdentifications(map);
  TEST_EQUAL(actual.at({0}) == expected.at({0}), true)
  TEST_EQUAL(actual.at({1}) == expected.at({1}), true)
  TEST_EQUAL(actual.unassigned.size(), expected.unassigned.size())
}
END_SECTION

START_SECTION((static void filterHitsByScore(FeatureMap& map, double threshold_score)))
{
  FeatureMap map;
  map.getIdentificationData() = nativeMap().getIdentificationData();
  IDFilter::filterHitsByScore(map, 0.03);
  TEST_EQUAL(map.getIdentificationData().getRuns()[0].getNumberOfMatches(), 3)
}
END_SECTION

START_SECTION((static void keepUniquePeptidesPerProtein(ConsensusMap& map)))
{
  auto map = nativeMap();
  auto& run = map.getIdentificationData().getRun("search");
  const auto annotate = [&](const std::string& sequence, const std::string& value) {
    std::vector<std::pair<ID::MatchId, ID::MatchData>> edits;
    for (const auto& source : run.getSources())
      for (const auto& query : source.identifications)
        for (const auto& match : query.getMatches())
          if (match.representation == sequence)
          {
            ID::MatchData data = match.getData();
            data.setMetaValue("protein_references", value);
            edits.emplace_back(match.getId(), data);
          }
    for (const auto& [id, data] : edits) run.replaceMatch(id, data);
  };
  annotate("PEPTIDEA", "unique");
  annotate("PEPTIDEB", "non-unique");
  // PEPTIDEC has no annotation and goes as well
  IDFilter::keepUniquePeptidesPerProtein(map);
  TEST_EQUAL(ListUtils::concatenate(matchSequences(map), ","), "PEPTIDEA,PEPTIDEA")
  TEST_EQUAL(map[0].getIDMatches().size(), 1)
}
END_SECTION

START_SECTION((static void removeEmptyIdentifications(ConsensusMap& map)))
{
  auto map = nativeMap();
  IDFilter::removeEmptyIdentifications(map);
  const auto& run = map.getIdentificationData().getRuns()[0];
  TEST_EQUAL(run.getNumberOfIdentifications(), 3)
  // the query link of feature 1 to an identification without matches is gone
  TEST_EQUAL(map[1].getIDQueries().empty(), true)
  TEST_EQUAL(map[1].getLinkedIdentifications(map.getIdentificationData()).size(), 1)
}
END_SECTION

START_SECTION((static void removeEmptyIdentifications(FeatureMap& map)))
{
  FeatureMap map;
  map.getIdentificationData() = nativeMap().getIdentificationData();
  IDFilter::removeEmptyIdentifications(map);
  TEST_EQUAL(map.getIdentificationData().getRuns()[0].getNumberOfIdentifications(), 3)
}
END_SECTION

START_SECTION(([EXTRA] static void removeUnreferencedProteins(ConsensusMap& cmap, bool include_unassigned) with identification data))
{
  // database sequences of a run without an inference result
  auto map = nativeMap();
  IDFilter::removeUnreferencedProteins(map, true);
  TEST_EQUAL(ListUtils::concatenate(proteinAccessions(map), ","), "PROT1,PROT2,PROT3")
  IDFilter::removeUnreferencedProteins(map, false);
  TEST_EQUAL(ListUtils::concatenate(proteinAccessions(map), ","), "PROT1,PROT3")

  // the proteins of the inference result that covers the run
  map = nativeMap();
  ID::InferenceResult inference;
  inference.identifier = "inference";
  for (const auto* accession : {"PROT1", "PROT2", "PROT4"})
  {
    ProteinHit hit;
    hit.setAccession(accession);
    inference.proteins.insertHit(hit);
  }
  const auto& run = map.getIdentificationData().getRuns()[0];
  inference.inputs.push_back({run.getIdentifier(), run.getUuid(), std::nullopt, ""});
  map.getIdentificationData().addInferenceResult(inference);
  IDFilter::removeUnreferencedProteins(map, true);
  const auto& hits = map.getIdentificationData().getInferenceResults()[0].proteins.getHits();
  TEST_EQUAL(hits.size(), 2)
  ABORT_IF(hits.size() != 2)
  TEST_EQUAL(hits[0].getAccession(), "PROT1")
  TEST_EQUAL(hits[1].getAccession(), "PROT2")
  // (the database sequences stay)
  TEST_EQUAL(proteinAccessions(map).size(), 3)

  // dangling references to proteins outside the inference result: PEPTIDEB (PROT3) has none left
  IDFilter::removeDanglingProteinReferences(map, true);
  TEST_EQUAL(ListUtils::concatenate(matchSequences(map), ","), "PEPTIDEA,PEPTIDEA,PEPTIDEC")
  TEST_EQUAL(map[0].getIDMatches().size(), 1)
}
END_SECTION

START_SECTION(([EXTRA] static void removeDanglingProteinReferences(ConsensusMap& cmap, const ProteinIdentification& ref_run, bool remove_peptides_without_reference) with identification data))
{
  auto map = nativeMap();
  ProteinIdentification reference;
  ProteinHit hit;
  hit.setAccession("PROT1");
  reference.insertHit(hit);
  IDFilter::removeDanglingProteinReferences(map, reference, false);
  // matches without remaining references stay
  TEST_EQUAL(map.getIdentificationData().getRuns()[0].getNumberOfMatches(), 4)
  IDFilter::removeDanglingProteinReferences(map, reference, true);
  TEST_EQUAL(ListUtils::concatenate(matchSequences(map), ","), "PEPTIDEA,PEPTIDEA")
}
END_SECTION

START_SECTION(([EXTRA] static std::map<std::string, std::vector<ProteinHit>> extractUnassignedProteins(ConsensusMap& cmap) with identification data))
{
  auto map = nativeMap();
  const auto extracted = IDFilter::extractUnassignedProteins(map);
  TEST_EQUAL(extracted.size(), 1)
  ABORT_IF(extracted.size() != 1)
  TEST_EQUAL(extracted.begin()->first, "search")
  TEST_EQUAL(extracted.begin()->second.size(), 1)
  ABORT_IF(extracted.begin()->second.size() != 1)
  TEST_EQUAL(extracted.begin()->second[0].getAccession(), "PROT2")
  TEST_EQUAL(ListUtils::concatenate(proteinAccessions(map), ","), "PROT1,PROT3")
}
END_SECTION

START_SECTION((static void annotateBestPerPeptidePerRun(ConsensusMap& map, bool ignore_mods, bool ignore_charges, Size nr_best_spectrum)))
{
  auto map = nativeMap();
  IDFilter::annotateBestPerPeptidePerRun(map, false, false, 1);
  std::vector<std::string> annotations;
  for (const auto& query : map.getIdentificationData().getRuns()[0].getSources()[0].identifications)
    for (const auto& match : query.getMatches())
      annotations.push_back(match.representation + ":" + (match.metaValueExists("best_per_peptide") ? match.getMetaValue("best_per_peptide").toString() : "-"));
  // the top match of each identification counts; PEPTIDEB is not the top match of its identification
  TEST_EQUAL(ListUtils::concatenate(annotations, ","), "PEPTIDEA:1,PEPTIDEB:-,PEPTIDEA:0,PEPTIDEC:1")
}
END_SECTION

START_SECTION((static void keepBestPerPeptidePerRun(ConsensusMap& map, bool ignore_mods, bool ignore_charges, Size nr_best_spectrum)))
{
  auto map = nativeMap();
  IDFilter::keepBestPerPeptidePerRun(map, false, false, 1);
  TEST_EQUAL(ListUtils::concatenate(matchSequences(map), ","), "PEPTIDEA,PEPTIDEC")
  // feature 1 links its identification without the match
  TEST_EQUAL(map[1].getIDMatches().empty(), true)
}
END_SECTION

START_SECTION(([EXTRA] keepBestPerPeptidePerRun(), keepBestPerPeptide() and keepNBestSpectra() with an identification that several features link))
{
  const auto reference = [](const ConsensusMap& map, Size query, Size match) {
    const auto& run = map.getIdentificationData().getRuns()[0];
    return IdentificationData::MatchReference {run.getUuid(), run.getSources()[0].identifications[query].getMatches()[match].getId()};
  };
  // both features link the best match of PEPTIDEA: it stays the best one when it is seen again
  auto map = nativeMap();
  const auto best = reference(map, 0, 0);
  map[1].addIDMatch(best);
  for (const bool per_run : {true, false})
  {
    auto filtered = map;
    if (per_run) IDFilter::keepBestPerPeptidePerRun(filtered, false, false, 1);
    else IDFilter::keepBestPerPeptide(filtered, false, false, 1);
    TEST_EQUAL(ListUtils::concatenate(matchSequences(filtered), ","), "PEPTIDEA,PEPTIDEC")
    TEST_EQUAL(filtered[0].getIDMatches().contains(best), true)
    TEST_EQUAL(filtered[1].getIDMatches().contains(best), true)
  }

  // the features link different matches of the best identification: its best match counts, not that of the first feature
  map = nativeMap();
  map[0].getIDMatches() = {reference(map, 0, 1)};
  map[1].addIDMatch(reference(map, 0, 0));
  IDFilter::keepNBestSpectra(map, 1);
  TEST_EQUAL(ListUtils::concatenate(matchSequences(map), ","), "PEPTIDEA,PEPTIDEB")
}
END_SECTION

START_SECTION((static void annotateBestPerPeptidePerRun(FeatureMap& map, bool ignore_mods, bool ignore_charges, Size nr_best_spectrum)))
{
  FeatureMap map;
  map.getIdentificationData() = nativeMap().getIdentificationData();
  // all matches are unassigned here, and all are considered (nr_best_spectrum 0)
  IDFilter::annotateBestPerPeptidePerRun(map, false, false, 0);
  Size best = 0;
  for (const auto& query : map.getIdentificationData().getRuns()[0].getSources()[0].identifications)
    for (const auto& match : query.getMatches()) best += int(match.getMetaValue("best_per_peptide"));
  TEST_EQUAL(best, 3)
}
END_SECTION

START_SECTION((static void keepBestPerPeptidePerRun(FeatureMap& map, bool ignore_mods, bool ignore_charges, Size nr_best_spectrum)))
{
  FeatureMap map;
  map.getIdentificationData() = nativeMap().getIdentificationData();
  IDFilter::keepBestPerPeptidePerRun(map, true, true, 0);
  TEST_EQUAL(map.getIdentificationData().getRuns()[0].getNumberOfMatches(), 3)
}
END_SECTION

START_SECTION(([EXTRA] keepBestPerPeptidePerRun(), keepNBestSpectra() and keepNRandomSpectra() with an identification that a subordinate feature links))
{
  // PEPTIDEA and PEPTIDEB at a feature, the others at its subordinate or unassigned
  FeatureMap map;
  map.getIdentificationData() = nativeMap().getIdentificationData();
  const auto& run = map.getIdentificationData().getRuns()[0];
  const auto& queries = run.getSources()[0].identifications;
  Feature feature, subordinate;
  feature.addIDMatch({run.getUuid(), queries[0].getMatches()[0].getId()});
  feature.addIDMatch({run.getUuid(), queries[0].getMatches()[1].getId()});
  const IdentificationData::MatchReference peptide_c {run.getUuid(), queries[2].getMatches()[0].getId()};
  subordinate.addIDMatch(peptide_c);
  feature.getSubordinates().push_back(subordinate);
  map.push_back(feature);
  const auto linked = [&](const FeatureMap& filtered) {
    return filtered[0].getSubordinates()[0].getIDMatches().contains(peptide_c)
           && filtered[0].getSubordinates()[0].getLinkedIdentifications(filtered.getIdentificationData()).size() == 1;
  };

  auto filtered = map;
  IDFilter::keepBestPerPeptidePerRun(filtered, false, false, 1);
  TEST_TRUE(linked(filtered)) // the best (and only) match of PEPTIDEC
  filtered = map;
  IDFilter::keepNBestSpectra(filtered, 1000);
  TEST_TRUE(linked(filtered))
  TEST_EQUAL(filtered.getIdentificationData().getRuns()[0].getNumberOfIdentifications(), 5)
  filtered = map;
  IDFilter::keepNRandomSpectra(filtered, 1000, 1);
  TEST_TRUE(linked(filtered))
}
END_SECTION

START_SECTION((static void filterObservationMatchesByScore(IdentificationData& data, const IdentificationData::ScoreDefinition& score, double cutoff)))
{
  using ID = IdentificationData;
  // a run whose matches have a primary score and (except one) a value of @p score
  const auto make = [](const ID::ScoreDefinition& score, const std::vector<double>& values) {
    ID data;
    auto& run = data.addRun("search");
    ID::ScoreDefinition raw;
    raw.name = "raw";
    run.setPrimaryScore(run.addScore(raw));
    run.addScore(score);
    const auto source = run.addSource({});
    ID::MatchData match;
    match.representation = "PEPTIDEK";
    for (Size i = 0; i < values.size(); ++i)
    {
      ID::Observation observation;
      observation.data_id = "scan=" + StringUtils::toStr(i);
      run.addMatch(run.addIdentification(source, observation), match, {1.0, values[i]});
    }
    ID::Observation missing;
    missing.data_id = "missing";
    run.addMatch(run.addIdentification(source, missing), match, {1.0, std::nullopt});
    return data;
  };
  // Q-value cutoffs include their boundaries and remove missing values.
  for (const std::string accession : {"MS:1002354", "MS:1001868"})
  {
    for (double cutoff : {0.05, 1.0})
    {
      ID::ScoreDefinition q;
      q.name = "q-value";
      q.accession = accession;
      q.higher_better = false;
      auto data = make(q, {0.0, 0.01, 0.05, 0.1, 1.0});
      IDFilter::filterObservationMatchesByScore(data, q, cutoff);
      const auto& run = data.getRuns().front();
      TEST_EQUAL(run.getNumberOfMatches(), cutoff == 0.05 ? 3 : 5)
      const auto view = run.bindScore(run.findScore(q));
      for (const auto& source : run.getSources())
        for (const auto& query : source.identifications)
          for (const auto& match : query.getMatches())
          {
            const auto value = view(match);
            TEST_TRUE(value && *value >= 0.0 && *value <= cutoff)
          }
    }
  }
}
END_SECTION

START_SECTION(([EXTRA] filterObservationMatchesByScore permits negative scores other than q-values))
{
  using ID = IdentificationData;
  for (const bool higher_better : {false, true})
  {
    ID data;
    auto& run = data.addRun("search");
    ID::ScoreDefinition custom;
    custom.name = "custom score";
    custom.higher_better = higher_better;
    run.setPrimaryScore(run.addScore(custom));
    const auto source = run.addSource({});
    ID::MatchData match;
    match.representation = "PEPTIDEK";
    for (double value : {-2.0, -1.0, 0.0}) run.addMatch(run.addIdentification(source, {}), match, {value});
    IDFilter::filterObservationMatchesByScore(data, custom, -1.0);
    TEST_EQUAL(data.getRuns().front().getNumberOfMatches(), 2)
  }
}
END_SECTION

START_SECTION(([EXTRA] filterObservationMatchesByScore throws on q-values outside [0, 1] without changing the data))
{
  using ID = IdentificationData;
  for (const std::string accession : {"MS:1002354", "MS:1001868"})
  {
    for (const double value : {-1.0, 2.0})
    {
      ID data;
      auto& run = data.addRun("search");
      ID::ScoreDefinition q;
      q.name = "q-value";
      q.accession = accession;
      q.higher_better = false;
      run.setPrimaryScore(run.addScore(q));
      const auto source = run.addSource({});
      ID::MatchData match;
      match.representation = "PEPTIDEK";
      for (double stored : {0.1, value, 0.01}) run.addMatch(run.addIdentification(source, {}), match, {stored});
      const ID before = data;
      TEST_EXCEPTION(Exception::InvalidValue, IDFilter::filterObservationMatchesByScore(data, q, 0.05))
      TEST_TRUE(data == before)
    }
  }
  // the same values are valid for a score that is not a q-value
  ID data;
  auto& run = data.addRun("search");
  ID::ScoreDefinition custom;
  custom.name = "custom score";
  custom.higher_better = false;
  run.setPrimaryScore(run.addScore(custom));
  const auto source = run.addSource({});
  ID::MatchData match;
  match.representation = "PEPTIDEK";
  for (double stored : {-1.0, 2.0, 0.01}) run.addMatch(run.addIdentification(source, {}), match, {stored});
  IDFilter::filterObservationMatchesByScore(data, custom, 0.05);
  TEST_EQUAL(data.getRuns().front().getNumberOfMatches(), 2)
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

START_SECTION(([EXTRA] AnnotatedMSRun: filterHitsByScore, keepNBestHits, keepHitsMatchingProteins on identification data))
{
  using ID = IdentificationData;
  // two MS2 spectra and an MS1 spectrum; the identification of each MS2 spectrum has matches with scores 10, 20, 30
  // that refer to proteins P1, P2 and the absent protein P3; the MS1 spectrum links an identification of P2 (score 5)
  const auto make = []() {
    MSExperiment exp;
    for (UInt level : {2u, 2u, 1u})
    {
      MSSpectrum spectrum;
      spectrum.setMSLevel(level);
      exp.addSpectrum(spectrum);
    }
    AnnotatedMSRun annotated(std::move(exp));
    auto& run = annotated.getIdentificationData().addRun("search");
    ID::ScoreDefinition score;
    score.name = "score";
    run.setPrimaryScore(run.addScore(score));
    ID::Database database;
    database.path = "proteins.fasta";
    const auto db = run.addDatabase(database);
    run.setDatabaseSequences(std::vector<ID::DatabaseSequence> {{db, "P1"}, {db, "P2"}});
    const auto source = run.addSource(ID::SourceFile());
    const auto add = [&](Size spectrum, const std::vector<std::pair<std::string, std::vector<std::string>>>& matches, double first_score) {
      const auto query = run.addIdentification(source, ID::Observation());
      double value = first_score;
      for (const auto& [sequence, accessions] : matches)
      {
        ID::MatchData match;
        match.representation = sequence;
        for (const auto& accession : accessions) match.sequence_evidence.push_back({db, accession, std::nullopt, std::nullopt, 0, 0});
        run.addMatch(query, match, {value});
        value += 10.0;
      }
      annotated.addSpectrumIDQuery(spectrum, {run.getUuid(), query});
    };
    add(0, {{"PEPA", {"P1"}}, {"PEPB", {"P2"}}, {"PEPC", {"P1", "P3"}}}, 10.0);
    add(1, {{"PEPD", {"P2"}}, {"PEPE", {"P2"}}, {"PEPF", {"P3"}}}, 10.0);
    add(2, {{"PEPG", {"P2"}}}, 5.0);
    return annotated;
  };
  const auto representations = [](const AnnotatedMSRun& annotated, Size spectrum) {
    std::vector<std::string> result;
    for (const auto& identification : annotated.getSpectrumIdentifications(spectrum))
    {
      for (const auto* match : identification.matches) result.push_back(match->representation);
    }
    return ListUtils::concatenate(result, ",");
  };
  const auto evidence = [](const AnnotatedMSRun& annotated, const std::string& sequence) {
    for (const auto& source : annotated.getIdentificationData().getRuns()[0].getSources())
    {
      for (const auto& query : source.identifications)
      {
        for (const auto& match : query.getMatches())
        {
          if (match.representation != sequence) continue;
          std::vector<std::string> accessions;
          for (const auto& item : match.sequence_evidence) accessions.push_back(item.accession);
          return ListUtils::concatenate(accessions, ",");
        }
      }
    }
    return std::string("-");
  };
  const auto proteins = [](const AnnotatedMSRun& annotated) {
    std::vector<std::string> accessions;
    for (const auto& sequence : *annotated.getIdentificationData().getRuns()[0].getDatabaseSequences()) accessions.push_back(sequence.accession);
    return ListUtils::concatenate(accessions, ",");
  };

  // matches with a score below 15 go, their identifications stay; evidence of absent proteins goes
  AnnotatedMSRun annotated = make();
  IDFilter::filterHitsByScore(annotated, 15.0, 0.0);
  TEST_EQUAL(representations(annotated, 0), "PEPB,PEPC")
  TEST_EQUAL(representations(annotated, 1), "PEPE,PEPF")
  TEST_EQUAL(annotated.getSpectrumIdentifications(2).size(), 1)
  TEST_EQUAL(representations(annotated, 2), "")
  TEST_EQUAL(evidence(annotated, "PEPC"), "P1")
  TEST_EQUAL(evidence(annotated, "PEPF"), "")
  TEST_EQUAL(proteins(annotated), "P1,P2")

  // the best match of each identification; evidence of absent proteins goes (the matches stay); proteins that no match
  // refers to go
  annotated = make();
  IDFilter::keepNBestHits(annotated, 1);
  TEST_EQUAL(representations(annotated, 0), "PEPC")
  TEST_EQUAL(representations(annotated, 1), "PEPF")
  TEST_EQUAL(representations(annotated, 2), "PEPG")
  TEST_EQUAL(evidence(annotated, "PEPC"), "P1")
  TEST_EQUAL(evidence(annotated, "PEPF"), "")
  TEST_EQUAL(proteins(annotated), "P1,P2")
  annotated.eraseMatches([](const ID::Run&, const ID::Identification&, const ID::Match& match) { return match.representation == "PEPG"; });
  IDFilter::keepNBestHits(annotated, 1);
  TEST_EQUAL(proteins(annotated), "P1")

  // matches of MS2 spectra that refer to none of the proteins go, and identifications left without matches
  annotated = make();
  std::vector<FASTAFile::FASTAEntry> fasta(1);
  fasta[0].identifier = "P1";
  IDFilter::keepHitsMatchingProteins(annotated, fasta);
  TEST_EQUAL(proteins(annotated), "P1")
  TEST_EQUAL(representations(annotated, 0), "PEPA,PEPC")
  TEST_EQUAL(annotated.getSpectrumIDQueries(1).empty(), true)
  TEST_EQUAL(representations(annotated, 2), "PEPG") // MS1
}
END_SECTION


START_SECTION(([EXTRA] filters of identification data: as their counterparts for peptide identifications))
{
  using Native = std::function<void(IdentificationData&)>;
  using Legacy = std::function<void(vector<ProteinIdentification>&, PeptideIdentificationList&)>;
  struct Case
  {
    std::string name;
    Native native;
    Legacy legacy;
    bool any_order = false; ///< the counterpart reorders the peptide identifications
  };
  const std::set<std::string> accessions {"S53854"};
  const std::set<std::string> oxidation {"Oxidation (M)"};
  const std::vector<std::string> sequences {"DLEPGTDYEVTVSTLFGR", "MSLLSNMISIVKVGYNAR"};
  ProteaseDigestion trypsin;
  trypsin.setEnzyme("Trypsin");
  const std::vector<Case> cases {
    {"RT", [](auto& data) { IDFilter::filterPeptidesByRT(data, 100.0, 300.0); },
           [](auto&, auto& peptides) { IDFilter::filterPeptidesByRT(peptides, 100.0, 300.0); }},
    {"m/z", [](auto& data) { IDFilter::filterPeptidesByMZ(data, 900.0, 1000.0); },
            [](auto&, auto& peptides) { IDFilter::filterPeptidesByMZ(peptides, 900.0, 1000.0); }},
    {"duplicates", [](auto& data) { IDFilter::removeDuplicatePeptideHits(data); },
                   [](auto&, auto& peptides) { IDFilter::removeDuplicatePeptideHits(peptides); }},
    {"RT p-value", [](auto& data) { IDFilter::filterPeptidesByRTPredictPValue(data, "predicted_RT_p_value", 0.75); },
                   [](auto&, auto& peptides) { IDFilter::filterPeptidesByRTPredictPValue(peptides, "predicted_RT_p_value", 0.75); }},
    {"whitelist proteins", [&](auto& data) { IDFilter::keepHitsMatchingProteins(data, accessions); },
                           [&](auto& proteins, auto& peptides) {
                             IDFilter::keepHitsMatchingProteins(peptides, accessions);
                             IDFilter::keepHitsMatchingProteins(proteins, accessions);
                           }},
    {"blacklist proteins", [&](auto& data) { IDFilter::removeHitsMatchingProteins(data, accessions); },
                           [&](auto& proteins, auto& peptides) {
                             IDFilter::removeHitsMatchingProteins(peptides, accessions);
                             IDFilter::removeHitsMatchingProteins(proteins, accessions);
                           }},
    {"whitelist peptides", [&](auto& data) { IDFilter::keepPeptidesWithMatchingSequences(data, {sequences.begin(), sequences.end()}, true); },
                           [&](auto&, auto& peptides) { IDFilter::keepPeptidesWithMatchingSequences(peptides, withSequences(sequences), true); }},
    {"blacklist peptides", [&](auto& data) { IDFilter::removePeptidesWithMatchingSequences(data, {sequences.begin(), sequences.end()}, false); },
                           [&](auto&, auto& peptides) { IDFilter::removePeptidesWithMatchingSequences(peptides, withSequences(sequences), false); }},
    {"whitelist modifications", [&](auto& data) { IDFilter::keepPeptidesWithMatchingModifications(data, oxidation); },
                                [&](auto&, auto& peptides) { IDFilter::keepPeptidesWithMatchingModifications(peptides, oxidation); }},
    {"modified", [](auto& data) { IDFilter::keepPeptidesWithMatchingModifications(data, {}); },
                 [](auto&, auto& peptides) { IDFilter::keepPeptidesWithMatchingModifications(peptides, {}); }},
    {"blacklist modifications", [&](auto& data) { IDFilter::removePeptidesWithMatchingModifications(data, oxidation); },
                                [&](auto&, auto& peptides) { IDFilter::removePeptidesWithMatchingModifications(peptides, oxidation); }},
    {"regex", [](auto& data) { IDFilter::removePeptidesWithMatchingRegEx(data, "^MS"); },
              [](auto&, auto& peptides) { IDFilter::removePeptidesWithMatchingRegEx(peptides, "^MS"); }},
    {"best", [](auto& data) {
               IDFilter::sortMatchesByScore(data);
               IDFilter::keepBestPeptideHits(data, false);
             },
             [](auto&, auto& peptides) { IDFilter::keepBestPeptideHits(peptides, false); }},
    {"best (strict)", [](auto& data) {
                        IDFilter::sortMatchesByScore(data);
                        IDFilter::keepBestPeptideHits(data, true);
                      },
                      [](auto&, auto& peptides) { IDFilter::keepBestPeptideHits(peptides, true); }},
    {"length", [](auto& data) { IDFilter::filterPeptidesByLength(data, 18, 18); },
               [](auto&, auto& peptides) { IDFilter::filterPeptidesByLength(peptides, 18, 18); }},
    {"minimum length", [](auto& data) { IDFilter::filterPeptidesByLength(data, 19); },
                       [](auto&, auto& peptides) { IDFilter::filterPeptidesByLength(peptides, 19); }},
    {"charge", [](auto& data) { IDFilter::filterPeptidesByCharge(data, 2, 3); },
               [](auto&, auto& peptides) { IDFilter::filterPeptidesByCharge(peptides, 2, 3); }},
    {"score", [](auto& data) { IDFilter::filterHitsByScore(data, 30.0); },
              [](auto&, auto& peptides) { IDFilter::filterHitsByScore(peptides, 30.0); }},
    {"score type (main score)", [](auto& data) { IDFilter::filterHitsByScore(data, 30.0, IDScoreSwitcherAlgorithm::ScoreType::RAW); },
                                [](auto&, auto& peptides) { IDFilter::filterHitsByScore(peptides.getData(), 30.0, IDScoreSwitcherAlgorithm::ScoreType::RAW); }},
    {"score type (missing)", [](auto& data) { IDFilter::filterHitsByScore(data, 0.05, IDScoreSwitcherAlgorithm::ScoreType::PEP); },
                             [](auto&, auto& peptides) { IDFilter::filterHitsByScore(peptides.getData(), 0.05, IDScoreSwitcherAlgorithm::ScoreType::PEP); }},
    {"N best spectra", [](auto& data) {
                         IDFilter::sortMatchesByScore(data);
                         IDFilter::keepNBestSpectra(data, 3);
                       },
                       [](auto&, auto& peptides) { IDFilter::keepNBestSpectra(peptides, 3); }, true},
    {"N random spectra", [](auto& data) { IDFilter::keepNRandomSpectra(data, 2, 7); },
                         [](auto&, auto& peptides) {
                           // as the IDFilter tool draws peptide identifications with hits
                           std::vector<Size> chosen;
                           for (Size i = 0; i < peptides.size(); ++i)
                           {
                             if (!peptides[i].getHits().empty()) chosen.push_back(i);
                           }
                           Math::RandomShuffler shuffler(7);
                           shuffler.portable_random_shuffle(chosen.begin(), chosen.end());
                           chosen.resize(std::min<Size>(2, chosen.size()));
                           std::sort(chosen.begin(), chosen.end());
                           PeptideIdentificationList kept;
                           for (Size i : chosen) kept.push_back(peptides[i]);
                           peptides = kept;
                         }},
    {"N best hits", [](auto& data) {
                      IDFilter::sortMatchesByScore(data);
                      IDFilter::keepNBestPeptideHits(data, 1);
                    },
                    [](auto&, auto& peptides) { IDFilter::keepNBestHits(peptides, 1); }},
    {"best per peptide", [](auto& data) {
                           IDFilter::sortMatchesByScore(data);
                           IDFilter::keepBestPerPeptide(data, true, true, 1);
                         },
                         [](auto&, auto& peptides) { IDFilter::keepBestPerPeptide(peptides, true, true, 1); }},
    {"best per modified peptide and charge", [](auto& data) {
                                               IDFilter::sortMatchesByScore(data);
                                               IDFilter::keepBestPerPeptide(data, false, false, 0);
                                             },
                                             [](auto&, auto& peptides) { IDFilter::keepBestPerPeptide(peptides, false, false, 0); }},
    {"rank", [](auto& data) {
               IDFilter::sortMatchesByScore(data);
               IDFilter::filterHitsByRank(data, 2, 2);
             },
             [](auto&, auto& peptides) { IDFilter::filterHitsByRank(peptides, 2, 2); }},
    {"m/z error", [](auto& data) { IDFilter::filterPeptidesByMZError(data, 1.0, true); },
                  [](auto&, auto& peptides) { IDFilter::filterPeptidesByMZError(peptides, 1.0, true); }},
    {"decoys", [](auto& data) { IDFilter::removeDecoyHits(data); },
               [](auto& proteins, auto& peptides) {
                 IDFilter::removeDecoyHits(peptides);
                 IDFilter::removeDecoyHits(proteins);
               }},
    {"unique peptides", [](auto& data) { IDFilter::keepUniquePeptidesPerProtein(data); },
                        [](auto&, auto& peptides) { IDFilter::keepUniquePeptidesPerProtein(peptides); }},
    {"unreferenced proteins", [](auto& data) { IDFilter::removeUnreferencedProteins(data); },
                              [](auto& proteins, auto& peptides) { IDFilter::removeUnreferencedProteins(proteins, peptides); }},
    {"dangling references", [&](auto& data) {
                              IDFilter::editProteinRuns(data, [&](auto& proteins) { IDFilter::removeHitsMatchingProteins(proteins, accessions); });
                              IDFilter::removeDanglingProteinReferences(data, true);
                            },
                            [&](auto& proteins, auto& peptides) {
                              IDFilter::removeHitsMatchingProteins(proteins, accessions);
                              IDFilter::removeDanglingProteinReferences(peptides, proteins, true);
                            }},
    {"empty identifications", [](auto& data) {
                                IDFilter::filterHitsByScore(data, 39.0);
                                IDFilter::removeEmptyIdentifications(data);
                              },
                              [](auto&, auto& peptides) {
                                IDFilter::filterHitsByScore(peptides, 39.0);
                                IDFilter::removeEmptyIdentifications(peptides);
                              }},
    {"missed cleavages", [&](auto& data) { IDFilter::PeptideDigestionFilter(trypsin, 0, 0).filterPeptideSequences(data); },
                         [&](auto&, auto& peptides) {
                           IDFilter::PeptideDigestionFilter filter(trypsin, 0, 0);
                           for (auto& peptide : peptides) filter.filterPeptideSequences(peptide.getHits());
                         }},
    {"protein runs", [](auto& data) {
                       IDFilter::editProteinRuns(data, [](auto& proteins) {
                         IDFilter::keepNBestHits(proteins, 2);
                         for (auto& run : proteins)
                         {
                           IDFilter::updateProteinGroups(run.getIndistinguishableProteins(), run.getHits());
                           IDFilter::updateProteinGroups(run.getProteinGroups(), run.getHits());
                         }
                       });
                     },
                     [](auto& proteins, auto&) {
                       IDFilter::keepNBestHits(proteins, 2);
                       for (auto& run : proteins)
                       {
                         IDFilter::updateProteinGroups(run.getIndistinguishableProteins(), run.getHits());
                         IDFilter::updateProteinGroups(run.getProteinGroups(), run.getHits());
                       }
                     }},
  };

  // both are compared as export writes them after importing them
  const auto normalized = [](const vector<ProteinIdentification>& proteins, const PeptideIdentificationList& peptides) {
    return IdentificationDataAdapter::toLegacy(IdentificationDataAdapter::fromLegacy(proteins, peptides));
  };
  const auto byRT = [](PeptideIdentificationList peptides) {
    std::stable_sort(peptides.begin(), peptides.end(), [](const auto& a, const auto& b) { return a.getRT() < b.getRT(); });
    return peptides;
  };
  vector<ProteinIdentification> input_proteins;
  PeptideIdentificationList input_peptides;
  legacyInput(input_proteins, input_peptides);
  const auto unfiltered = normalized(input_proteins, input_peptides);
  for (const auto& test : cases)
  {
    STATUS(test.name)
    auto proteins = input_proteins;
    auto peptides = input_peptides;
    auto data = IdentificationDataAdapter::fromLegacy(proteins, peptides);
    test.native(data);
    test.legacy(proteins, peptides);
    const auto expected = normalized(proteins, peptides);
    const auto actual = IdentificationDataAdapter::toLegacy(data);
    TEST_EQUAL(IDFilter::countHits(actual.peptides), IDFilter::countHits(expected.peptides))
    TEST_EQUAL(IDFilter::countHits(actual.proteins), IDFilter::countHits(expected.proteins))
    TEST_TRUE(test.any_order ? byRT(actual.peptides) == byRT(expected.peptides) : actual.peptides == expected.peptides)
    TEST_TRUE(actual.proteins == expected.proteins)
    // the filter does something
    TEST_FALSE(expected.peptides == unfiltered.peptides && expected.proteins == unfiltered.proteins)
  }
}
END_SECTION

START_SECTION(([EXTRA] static Size removeMatches(ConsensusMap& map, const MatchPredicate& remove) and removeIdentifications()))
{
  // the links of the features stay consistent
  auto map = nativeMap();
  TEST_EQUAL(IDFilter::removeMatches(map, [](const ID::Run&, const ID::Identification&, const ID::Match& match) { return match.representation == "PEPTIDEB"; }), 1)
  TEST_EQUAL(ListUtils::concatenate(matchSequences(map), ","), "PEPTIDEA,PEPTIDEA,PEPTIDEC")
  TEST_EQUAL(map[0].getIDMatches().size(), 1)
  // feature 1 linked identification 5 (without matches), which goes
  TEST_EQUAL(IDFilter::removeIdentifications(map, [](const ID::Run&, const ID::Identification& query) { return query.getMatches().empty(); }), 2)
  TEST_EQUAL(map[1].getIDQueries().empty(), true)
  TEST_EQUAL(map.getIdentificationData().getRuns()[0].getNumberOfIdentifications(), 3)

  // identification data without a map
  auto data = nativeMap().getIdentificationData();
  TEST_EQUAL(IDFilter::removeMatches(data, [](const ID::Run&, const ID::Identification&, const ID::Match& match) { return match.representation == "PEPTIDEA"; }), 2)
  // identification 2 is left without matches, 4 and 5 have none
  TEST_EQUAL(IDFilter::removeIdentifications(data, [](const ID::Run&, const ID::Identification& query) { return query.getMatches().empty(); }), 3)
  TEST_EQUAL(data.getRuns()[0].getNumberOfMatches(), 2)
}
END_SECTION

START_SECTION(([EXTRA] static DataValue legacyMetaValue(const IdentificationData::Run& run, const IdentificationData::Match& match, const std::string& key)))
{
  ID data;
  auto& run = data.addRun("search");
  ID::ScoreDefinition primary, pep;
  primary.name = "q-value";
  primary.higher_better = false;
  pep.name = "Posterior Error Probability";
  pep.higher_better = false;
  run.setPrimaryScore(run.addScore(primary));
  run.addScore(pep);
  const auto query = run.addIdentification(run.addSource({}), ID::Observation {});
  ID::MatchData match_data;
  match_data.representation = "PEPTIDEK";
  match_data.target_decoy = ID::TargetDecoy::DECOY;
  match_data.setMetaValue("protein_references", "unique");
  const auto& match = run.getMatch(run.addMatch(query, match_data, {0.01, 0.2}));
  // the meta values of the peptide hit that export writes (the definition of the supplementary score is not kept)
  IdentificationDataAdapter::ExportOptions options;
  options.loss_policy = IdentificationDataAdapter::LossPolicy::ALLOW;
  const auto hit = IdentificationDataAdapter::toLegacy(data, options).peptides[0].getHits()[0];
  for (const std::string key : {"protein_references", "Posterior Error Probability", "target_decoy"})
  {
    TEST_EQUAL(IDFilter::legacyMetaValue(run, match, key), hit.getMetaValue(key))
  }
  // the primary score is the score of the hit, not a meta value
  TEST_EQUAL(IDFilter::legacyMetaValue(run, match, "q-value").isEmpty(), true)
  TEST_EQUAL(IDFilter::legacyMetaValue(run, match, "missing").isEmpty(), true)
}
END_SECTION

START_SECTION(([EXTRA] static void sortMatchesByScore(IdentificationData& data)))
{
  // q-values: lower is better; equal ones keep their order
  auto data = nativeMap().getIdentificationData();
  auto& run = data.getRun("search");
  const auto query = run.getSources()[0].identifications[0].getId();
  ID::MatchData match;
  match.representation = "PEPTIDED";
  run.addMatch(query, match, {0.001});
  match.representation = "PEPTIDEE";
  run.addMatch(query, match, {0.05});
  IDFilter::sortMatchesByScore(data);
  std::vector<std::string> order;
  for (const auto& item : data.getRuns()[0].getIdentification(query).getMatches()) order.push_back(item.representation);
  TEST_EQUAL(ListUtils::concatenate(order, ","), "PEPTIDED,PEPTIDEA,PEPTIDEB,PEPTIDEE")
}
END_SECTION

START_SECTION(([EXTRA] static void editProteinRuns(IdentificationData& data, const std::function<void(std::vector<ProteinIdentification>&)>& edit)))
{
  // a run without an inference result: its database sequences are the protein hits
  auto data = nativeMap().getIdentificationData();
  IDFilter::editProteinRuns(data, [](vector<ProteinIdentification>& proteins) {
    TEST_EQUAL(proteins.size(), 1)
    auto& hits = proteins[0].getHits();
    TEST_EQUAL(hits.size(), 3)
    std::reverse(hits.begin(), hits.end());
    hits.pop_back();
  });
  std::vector<std::string> accessions;
  for (const auto& sequence : *data.getRuns()[0].getDatabaseSequences()) accessions.push_back(sequence.accession);
  TEST_EQUAL(ListUtils::concatenate(accessions, ","), "PROT3,PROT2")
  // proteins cannot be added
  TEST_EXCEPTION(Exception::InvalidParameter, IDFilter::editProteinRuns(data, [](vector<ProteinIdentification>& proteins) {
    proteins[0].insertHit(ProteinHit(0.0, 1, "PROT4", ""));
  }))
  TEST_EXCEPTION(Exception::InvalidParameter, IDFilter::editProteinRuns(data, [](vector<ProteinIdentification>& proteins) { proteins.emplace_back(); }))

  // an inference result takes its groups and meta values, e.g. the cutoff the groups were filtered with
  ID::InferenceResult inference;
  inference.identifier = "inference";
  inference.proteins.setScoreType("Posterior Probability");
  inference.proteins.setHigherScoreBetter(true);
  for (const auto* accession : {"PROT2", "PROT3"})
  {
    ProteinHit hit;
    hit.setAccession(accession);
    inference.proteins.insertHit(hit);
  }
  for (const auto& [accession, probability] : {std::pair<std::string, double>{"PROT2", 0.999}, {"PROT3", 0.5}})
  {
    ProteinIdentification::ProteinGroup group;
    group.accessions = {accession};
    group.probability = probability;
    inference.proteins.getIndistinguishableProteins().push_back(group);
  }
  const auto& run = data.getRuns()[0];
  inference.inputs.push_back({run.getIdentifier(), run.getUuid(), std::nullopt, ""});
  data.addInferenceResult(inference);
  IDFilter::editProteinRuns(data, [](vector<ProteinIdentification>& proteins) {
    TEST_EQUAL(proteins.size(), 1) // (the run has an inference result now)
    IDFilter::filterGroupsByScore(proteins[0].getIndistinguishableProteins(), 0.99, true);
    IDFilter::recordGroupScoreThreshold(proteins[0], 0.99);
  });
  const auto& edited = data.getInferenceResults()[0].proteins;
  TEST_EQUAL(edited.getIndistinguishableProteins().size(), 1)
  TEST_REAL_SIMILAR(edited.getMetaValue(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD), 0.99)
  TEST_EQUAL(edited.getMetaValue(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD_TYPE), "Posterior Probability")
}
END_SECTION

START_SECTION(([EXTRA] void DigestionFilter::filterPeptideEvidences(IdentificationData& data)))
{
  std::vector<FASTAFile::FASTAEntry> proteins(1, FASTAFile::FASTAEntry("P02769", "", "MKWVTFISLLLLFSSAYSRGVFRR"));
  ProteaseDigestion digestion;
  digestion.setEnzyme("Trypsin");
  IDFilter::DigestionFilter filter(proteins, digestion, true, false);
  ID data;
  auto& run = data.addRun("search");
  ID::ScoreDefinition score;
  score.name = "score";
  run.setPrimaryScore(run.addScore(score));
  ID::Database database;
  database.path = "proteins.fasta";
  const auto db = run.addDatabase(database);
  ID::MatchData match;
  match.representation = "WVTFISLLLLFSSAYSR";
  // a tryptic product (2..18) and none (2..19, see DigestionFilter::operator())
  match.sequence_evidence.push_back({db, "P02769", 2u, 18u, 'K', 'G'});
  match.sequence_evidence.push_back({db, "P02769", 2u, 19u, 'K', 'V'});
  run.addMatch(run.addIdentification(run.addSource({}), ID::Observation {}), match, {1.0});
  filter.filterPeptideEvidences(data);
  const auto& evidence = data.getRuns()[0].getSources()[0].identifications[0].getMatches()[0].sequence_evidence;
  TEST_EQUAL(evidence.size(), 1)
  TEST_EQUAL(*evidence[0].end, 18)
}
END_SECTION

START_SECTION((static void recordGroupScoreThreshold(ProteinIdentification& protein_id, double threshold_score)))
{
  ProteinIdentification run;
  run.setScoreType("q-value");
  run.setHigherScoreBetter(false);
  IDFilter::recordGroupScoreThreshold(run, 0.05);
  TEST_REAL_SIMILAR(double(run.getMetaValue(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD)), 0.05)
  TEST_EQUAL(run.getMetaValue(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD_TYPE).toString(), "q-value")
  // of repeated cutoffs on the same score type (also under another name), the stricter one is kept
  IDFilter::recordGroupScoreThreshold(run, 0.1);
  TEST_REAL_SIMILAR(double(run.getMetaValue(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD)), 0.05)
  run.setScoreType("qvalue");
  IDFilter::recordGroupScoreThreshold(run, 0.1); // the same score type under another name: the stricter 0.05 stays
  TEST_REAL_SIMILAR(double(run.getMetaValue(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD)), 0.05)
  IDFilter::recordGroupScoreThreshold(run, 0.01);
  TEST_REAL_SIMILAR(double(run.getMetaValue(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD)), 0.01)
  TEST_EQUAL(run.getMetaValue(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD_TYPE).toString(), "qvalue")
  // higher-is-better scores
  run.setScoreType("Posterior Probability");
  run.setHigherScoreBetter(true);
  IDFilter::recordGroupScoreThreshold(run, 0.9); // another score type: replaces the cutoff
  TEST_REAL_SIMILAR(double(run.getMetaValue(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD)), 0.9)
  IDFilter::recordGroupScoreThreshold(run, 0.8);
  TEST_REAL_SIMILAR(double(run.getMetaValue(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD)), 0.9)
  // a previous cutoff stored as string is compared by its value; a non-numeric one is replaced
  run.setMetaValue(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD, "0.95");
  IDFilter::recordGroupScoreThreshold(run, 0.8);
  TEST_REAL_SIMILAR(double(run.getMetaValue(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD)), 0.95)
  run.setMetaValue(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD, "unknown");
  IDFilter::recordGroupScoreThreshold(run, 0.8);
  TEST_REAL_SIMILAR(double(run.getMetaValue(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD)), 0.8)
  // after recalculated group scores (keep_stricter = false), an earlier cutoff no longer applies
  IDFilter::recordGroupScoreThreshold(run, 0.7, false);
  TEST_REAL_SIMILAR(double(run.getMetaValue(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD)), 0.7)
}
END_SECTION

START_SECTION((static void removeGroupScoreThreshold(ProteinIdentification& protein_id)))
{
  ProteinIdentification run;
  run.setScoreType("q-value");
  run.setHigherScoreBetter(false);
  IDFilter::recordGroupScoreThreshold(run, 0.05);
  run.setMetaValue("other", 1);
  IDFilter::removeGroupScoreThreshold(run);
  TEST_EQUAL(run.metaValueExists(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD), false)
  TEST_EQUAL(run.metaValueExists(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD_TYPE), false)
  TEST_EQUAL(run.getMetaValue("other"), 1)
  IDFilter::removeGroupScoreThreshold(run); // nothing to remove
  TEST_EQUAL(run.metaValueExists(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD), false)
}
END_SECTION

START_SECTION(([EXTRA] FilterPeptideEvidences copies the filter for each peptide hit))
{
  // stateful filter: every call logs the call count of the filter object it is made on. A fresh copy for each
  // hit sees 0 on the first call of each hit; one object shared across hits would see 2 at the start of the
  // second hit. Only the first call per hit is checked, so further predicate copies inside copy_if don't matter.
  struct LoggingFilter
  {
    int calls = 0;
    std::shared_ptr<std::vector<int>> log = std::make_shared<std::vector<int>>();
    bool operator()(const PeptideEvidence&) { log->push_back(calls++); return true; }
  };
  PeptideEvidence ev_a, ev_b;
  ev_a.setProteinAccession("A");
  ev_b.setProteinAccession("B");
  PeptideHit hit;
  hit.setPeptideEvidences({ev_a, ev_b});
  PeptideIdentification pep;
  pep.setHits({hit, hit});
  PeptideIdentificationList peptides = {pep};

  LoggingFilter filter;
  IDFilter::FilterPeptideEvidences(filter, peptides);
  TEST_EQUAL(filter.calls, 0) // the caller's object is not used
  TEST_EQUAL(filter.log->size(), 4) // each evidence is tested exactly once
  TEST_EQUAL((*filter.log)[0], 0) // first hit starts with fresh filter state
  TEST_EQUAL((*filter.log)[2], 0) // second hit starts with fresh filter state again
  TEST_EQUAL(peptides[0].getHits()[0].getPeptideEvidences().size(), 2)
  TEST_EQUAL(peptides[0].getHits()[1].getPeptideEvidences().size(), 2)
}
END_SECTION

START_SECTION(([EXTRA] removeDuplicatePeptideHits leaves the input intact if comparing hits throws))
{
  PeptideHit valid;
  valid.setSequence(AASequence::fromString("PEPTIDE"));
  PeptideHit bad;
  bad.setSequence(AASequence::fromString("ELVISLIVES"));
  bad.setMetaValue(Constants::UserParam::RANK, "not a rank"); // makes PeptideHit::getRank() throw
  PeptideIdentification pep;
  pep.setHits({valid, bad, bad});
  PeptideIdentificationList peptides = {pep};

  TEST_EXCEPTION(Exception::ConversionError, IDFilter::removeDuplicatePeptideHits(peptides))
  const vector<PeptideHit>& hits = peptides[0].getHits();
  TEST_EQUAL(hits.size(), 3)
  TEST_EQUAL(hits[0].getSequence().toString(), "PEPTIDE")
  TEST_EQUAL(hits[1].getSequence().toString(), "ELVISLIVES")
  TEST_EQUAL(hits[1].getMetaValue(Constants::UserParam::RANK).toString(), "not a rank")
}
END_SECTION

START_SECTION(([EXTRA] HasMatchingAccession on peptide hits ignores empty accessions))
{
  PeptideEvidence ev_empty, ev_a, ev_b;
  ev_a.setProteinAccession("A");
  ev_b.setProteinAccession("B");
  PeptideHit hit;
  hit.setPeptideEvidences({ev_empty, ev_b});

  set<std::string> with_empty = {"", "A"};
  // the evidence with an empty accession must not match the empty string in the set:
  TEST_EQUAL(IDFilter::HasMatchingAccession<PeptideHit>(with_empty)(hit), false)
  set<std::string> with_b = {"B"};
  TEST_EQUAL(IDFilter::HasMatchingAccession<PeptideHit>(with_b)(hit), true)
  hit.setPeptideEvidences({ev_a});
  TEST_EQUAL(IDFilter::HasMatchingAccession<PeptideHit>(with_empty)(hit), true)
  hit.setPeptideEvidences({});
  TEST_EQUAL(IDFilter::HasMatchingAccession<PeptideHit>(with_empty)(hit), false)
}
END_SECTION

START_SECTION(([EXTRA] keepBestPeptideHits keeps all tied best hits (lower score better)))
{
  PeptideIdentification pep;
  pep.setHigherScoreBetter(false);
  vector<PeptideHit> hits;
  for (double score : {0.3, 0.1, 0.2, 0.1, 0.1})
  {
    PeptideHit hit;
    hit.setScore(score);
    hits.push_back(hit);
  }
  pep.setHits(hits);
  PeptideIdentificationList peptides = {pep};
  IDFilter::keepBestPeptideHits(peptides);
  TEST_EQUAL(peptides[0].getHits().size(), 3)
  for (const PeptideHit& hit : peptides[0].getHits())
  {
    TEST_REAL_SIMILAR(hit.getScore(), 0.1)
  }
  // all hits tied:
  pep.setHits({hits[1], hits[3]});
  peptides = {pep};
  IDFilter::keepBestPeptideHits(peptides);
  TEST_EQUAL(peptides[0].getHits().size(), 2)
  // single hit is untouched; empty ID stays empty:
  pep.setHits({hits[0]});
  PeptideIdentification empty_pep;
  peptides = {pep, empty_pep};
  IDFilter::keepBestPeptideHits(peptides);
  TEST_EQUAL(peptides[0].getHits().size(), 1)
  TEST_EQUAL(peptides[1].getHits().size(), 0)
}
END_SECTION

START_SECTION((static void keepNBestHits(AnnotatedMSRun& annotated_data, Size n)))
{
  ProteinIdentification prot;
  prot.setIdentifier("run");
  for (const char* acc : {"P1", "P2", "P3"})
  {
    ProteinHit prot_hit;
    prot_hit.setAccession(acc);
    prot.insertHit(prot_hit);
  }

  auto make_hit = [](double score, const vector<std::string>& accs) {
    vector<PeptideEvidence> evs;
    for (const std::string& acc : accs)
    {
      PeptideEvidence ev;
      ev.setProteinAccession(acc);
      evs.push_back(ev);
    }
    PeptideHit hit;
    hit.setScore(score);
    hit.setSequence(AASequence::fromString("PEPTIDE")); // (a match of identification data needs a sequence)
    hit.setPeptideEvidences(evs);
    return hit;
  };
  PeptideIdentification pep1, pep2, pep3;
  for (PeptideIdentification* pep : {&pep1, &pep2, &pep3})
  {
    pep->setIdentifier("run");
    pep->setScoreType("score"); // (identification data keeps the scores of hits only under a score type)
    pep->setHigherScoreBetter(true);
  }
  pep1.setHits({make_hit(1.0, {"P3"}), make_hit(5.0, {"P1", "DANGLING"}), make_hit(3.0, {"P2"})});
  pep2.setHits({make_hit(2.0, {"DANGLING"})});
  // pep3 has no hits: stays (IDs belong to spectra)

  // the identifications of an AnnotatedMSRun are identification data: import the peptide identifications, link one to
  // each spectrum, and export them again for the checks
  MSExperiment exp;
  exp.resize(3);
  AnnotatedMSRun run(std::move(exp));
  IdentificationDataConverter::importIDs(run.getIdentificationData(), {prot}, PeptideIdentificationList{pep1, pep2, pep3});
  Size spectrum = 0;
  for (const auto& id_run : run.getIdentificationData().getRuns())
  {
    for (const auto& source : id_run.getSources())
    {
      for (const auto& query : source.identifications) run.addSpectrumIDQuery(spectrum++, {id_run.getUuid(), query.getId()});
    }
  }
  TEST_EQUAL(spectrum, 3)
  IDFilter::keepNBestHits(run, 1);

  vector<ProteinIdentification> proteins;
  PeptideIdentificationList peps;
  IdentificationDataConverter::exportIDs(run.getIdentificationData(), proteins, peps);
  TEST_EQUAL(peps.size(), 3)
  // N best hits per spectrum:
  TEST_EQUAL(peps[0].getHits().size(), 1)
  TEST_REAL_SIMILAR(peps[0].getHits()[0].getScore(), 5.0)
  // reference to a kept protein stays, dangling reference is removed:
  TEST_EQUAL(peps[0].getHits()[0].getPeptideEvidences().size(), 1)
  TEST_EQUAL(peps[0].getHits()[0].getPeptideEvidences()[0].getProteinAccession(), "P1")
  // hit with only dangling references loses them, but the hit itself is kept:
  TEST_EQUAL(peps[1].getHits().size(), 1)
  TEST_EQUAL(peps[1].getHits()[0].getPeptideEvidences().empty(), true)
  TEST_EQUAL(peps[2].getHits().empty(), true)
  // protein hits that are no longer referenced are removed:
  ABORT_IF(proteins.size() != 1)
  const vector<ProteinHit>& prot_hits = proteins[0].getHits();
  TEST_EQUAL(prot_hits.size(), 1)
  TEST_EQUAL(prot_hits[0].getAccession(), "P1")
}
END_SECTION

END_TEST

#ifdef __clang__
  #pragma clang diagnostic pop
#endif
