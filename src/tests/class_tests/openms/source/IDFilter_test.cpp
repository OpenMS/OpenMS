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
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/METADATA/PeptideIdentification.h>
#include <OpenMS/METADATA/PeptideEvidence.h>
#include <OpenMS/METADATA/ProteinIdentification.h>
#include <OpenMS/KERNEL/ConsensusMap.h>
#include <OpenMS/KERNEL/ConsensusFeature.h>
#include <OpenMS/FORMAT/IdXMLFile.h>
#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>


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
    cmap.setProteinIdentifications({prot});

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
    pid.setHits({hitA, hitB});

    ConsensusFeature cf;
    cf.setRT(1.0); cf.setMZ(100.0);
    cf.getPeptideIdentifications().push_back(pid);
    cmap.push_back(cf);

    // unassigned PSM
    PeptideHit hitC;
    hitC.setSequence(AASequence::fromString("PEPTIDEC"));
    { PeptideEvidence e; e.setProteinAccession("PROT2"); hitC.addPeptideEvidence(e); }
    { PeptideEvidence e; e.setProteinAccession("DECOY_PROT2"); hitC.addPeptideEvidence(e); }
    PeptideIdentification upid;
    upid.setIdentifier("run1");
    upid.setHits({hitC});
    cmap.getUnassignedPeptideIdentifications().push_back(upid);

    return cmap;
  };

  // (1) keep PSMs, drop the dangling (decoy) evidences only
  {
    ConsensusMap cmap = make_cmap();
    IDFilter::removeDanglingProteinReferences(cmap, false);

    const vector<PeptideHit>& assigned = cmap[0].getPeptideIdentifications()[0].getHits();
    TEST_EQUAL(assigned.size(), 2);
    TEST_EQUAL(assigned[0].getPeptideEvidences().size(), 1);
    TEST_STRING_EQUAL(assigned[0].getPeptideEvidences()[0].getProteinAccession(), "PROT1");
    TEST_EQUAL(assigned[1].getPeptideEvidences().size(), 0); // only DECOY_PROT1 -> removed

    // unassigned PSMs are processed too (include_unassigned defaults to true)
    const vector<PeptideHit>& unassigned = cmap.getUnassignedPeptideIdentifications()[0].getHits();
    TEST_EQUAL(unassigned.size(), 1);
    TEST_EQUAL(unassigned[0].getPeptideEvidences().size(), 1);
    TEST_STRING_EQUAL(unassigned[0].getPeptideEvidences()[0].getProteinAccession(), "PROT2");
  }

  // (2) remove_peptides_without_reference: the PSM with only dangling refs is dropped
  {
    ConsensusMap cmap = make_cmap();
    IDFilter::removeDanglingProteinReferences(cmap, true);
    const vector<PeptideHit>& assigned = cmap[0].getPeptideIdentifications()[0].getHits();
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
  cmap.setProteinIdentifications({prot});

  PeptideHit hitA;
  hitA.setSequence(AASequence::fromString("PEPTIDEA"));
  { PeptideEvidence e; e.setProteinAccession("PROT1"); hitA.addPeptideEvidence(e); }
  { PeptideEvidence e; e.setProteinAccession("DECOY_PROT1"); hitA.addPeptideEvidence(e); }
  PeptideIdentification pid; pid.setIdentifier("run1"); pid.setHits({hitA});
  ConsensusFeature cf; cf.setRT(1.0); cf.setMZ(100.0);
  cf.getPeptideIdentifications().push_back(pid);
  cmap.push_back(cf);

  PeptideHit hitC;
  hitC.setSequence(AASequence::fromString("PEPTIDEC"));
  { PeptideEvidence e; e.setProteinAccession("PROT2"); hitC.addPeptideEvidence(e); }
  PeptideIdentification upid; upid.setIdentifier("run1"); upid.setHits({hitC});
  cmap.getUnassignedPeptideIdentifications().push_back(upid);

  ProteinIdentification ref_run;
  ProteinHit only1; only1.setAccession("PROT1");
  ref_run.insertHit(only1);

  IDFilter::removeDanglingProteinReferences(cmap, ref_run, false);

  // assigned hitA: PROT1 kept, DECOY_PROT1 removed
  const PeptideHit& a = cmap[0].getPeptideIdentifications()[0].getHits()[0];
  TEST_EQUAL(a.getPeptideEvidences().size(), 1);
  TEST_STRING_EQUAL(a.getPeptideEvidences()[0].getProteinAccession(), "PROT1");

  // unassigned hitC: PROT2 is NOT in ref_run -> removed (ref_run overrides per-run)
  const PeptideHit& c = cmap.getUnassignedPeptideIdentifications()[0].getHits()[0];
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

START_SECTION((static void filterObservationMatchesByScore(IdentificationData& id_data, IdentificationData::ScoreTypeRef score_ref, double cutoff)))
{
  // Q-value cutoffs include their boundaries and remove missing scores.
  for (const std::string& accession : {"MS:1002354", "MS:1001868"})
  {
    for (double cutoff : {0.05, 1.0})
    {
      IdentificationData data;
      const auto file = data.registerInputFile(IdentificationData::InputFile("test.mzML"));
      const auto q = data.registerScoreType(IdentificationData::ScoreType(CVTerm(accession, "q-value", "MS"), false));
      const auto other = data.registerScoreType(IdentificationData::ScoreType("unrelated score", false));
      const auto software = data.registerProcessingSoftware(IdentificationData::ProcessingSoftware("q-value recalculation", "1", {q}));
      const auto step = data.registerProcessingStep(IdentificationData::ProcessingStep(software, {file}));
      const auto parent = data.registerParentSequence(IdentificationData::ParentSequence("RNA", IdentificationData::MoleculeType::RNA, "ACGU"));
      IdentificationData::IdentifiedOligo candidate(NASequence::fromString("ACGU"));
      candidate.parent_matches[parent].insert(IdentificationData::ParentMatch(0, 3));
      const auto oligo = data.registerIdentifiedOligo(candidate);
      const std::vector<double> values{0.0, 0.01, 0.05, 0.1, 1.0};
      for (Size i = 0; i < values.size(); ++i)
      {
        const auto observation = data.registerObservation(IdentificationData::Observation(std::to_string(i), file));
        IdentificationData::ObservationMatch match(oligo, observation, -2);
        // Filter using the most recent requested score, ignoring other score types.
        match.addScore(q, 1.0);
        match.addScore(q, values[i], step);
        match.addScore(other, std::numeric_limits<double>::quiet_NaN(), step);
        data.registerObservationMatch(match);
      }
      // A match lacking the requested score must also be removed.
      const auto missing = data.registerObservation(IdentificationData::Observation("missing", file));
      data.registerObservationMatch(IdentificationData::ObservationMatch(oligo, missing, -2));
      IDFilter::filterObservationMatchesByScore(data, q, cutoff);
      TEST_EQUAL(data.getObservationMatches().size(), cutoff == 0.05 ? 3 : 5);
      for (const auto& match : data.getObservationMatches())
      {
        const auto score = match.getScore(q);
        TEST_TRUE(score.second);
        TEST_TRUE(score.first >= 0.0 && score.first <= cutoff);
      }
    }
  }
}
END_SECTION

START_SECTION(([EXTRA] filterObservationMatchesByScore permits negative non-q-value scores))
{
  for (bool higher_better : {false, true})
  {
    IdentificationData data;
    const auto file = data.registerInputFile(IdentificationData::InputFile("test.mzML"));
    const auto score_type = data.registerScoreType(IdentificationData::ScoreType("custom score", higher_better));
    const auto parent = data.registerParentSequence(IdentificationData::ParentSequence("RNA", IdentificationData::MoleculeType::RNA, "ACGU"));
    IdentificationData::IdentifiedOligo candidate(NASequence::fromString("ACGU"));
    candidate.parent_matches[parent].insert(IdentificationData::ParentMatch(0, 3));
    const auto oligo = data.registerIdentifiedOligo(candidate);
    const std::vector<double> values{-2.0, -1.0, 0.0};
    for (Size i = 0; i < values.size(); ++i)
    {
      const auto observation = data.registerObservation(IdentificationData::Observation(std::to_string(i), file));
      IdentificationData::ObservationMatch match(oligo, observation, -2);
      match.addScore(score_type, values[i]);
      data.registerObservationMatch(match);
    }
    IDFilter::filterObservationMatchesByScore(data, score_type, -1.0);
    TEST_EQUAL(data.getObservationMatches().size(), 2);
    for (const auto& match : data.getObservationMatches())
    {
      TEST_FALSE(score_type->isBetterScore(-1.0, match.getScore(score_type).first));
    }
  }
}
END_SECTION

START_SECTION(([EXTRA] filterObservationMatchesByScore throws on invalid stored scores without modifying data))
{
  for (const std::string& accession : {"MS:1002354", "MS:1001868", ""})
  {
    const std::vector<double> invalid_values{-1.0, 2.0, std::numeric_limits<double>::quiet_NaN(),
      std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity()};
    for (double value : invalid_values)
    {
      // Ordinary scores may be negative or greater than one; only non-finite values are invalid.
      if (accession.empty() && std::isfinite(value))
      {
        continue;
      }
      IdentificationData data;
      const auto file = data.registerInputFile(IdentificationData::InputFile("test.mzML"));
      const auto score_type = data.registerScoreType(IdentificationData::ScoreType(CVTerm(accession, "test score", "MS"), false));
      const auto parent = data.registerParentSequence(IdentificationData::ParentSequence("RNA", IdentificationData::MoleculeType::RNA, "ACGU"));
      IdentificationData::IdentifiedOligo candidate(NASequence::fromString("ACGU"));
      candidate.parent_matches[parent].insert(IdentificationData::ParentMatch(0, 3));
      const auto oligo = data.registerIdentifiedOligo(candidate);
      const auto worse = data.registerObservation(IdentificationData::Observation("0_worse", file));
      IdentificationData::ObservationMatch worse_match(oligo, worse, -2);
      worse_match.addScore(score_type, 0.1);
      const auto worse_ref = data.registerObservationMatch(worse_match);
      const auto missing = data.registerObservation(IdentificationData::Observation("1_missing", file));
      const auto missing_ref = data.registerObservationMatch(IdentificationData::ObservationMatch(oligo, missing, -2));
      const auto invalid = data.registerObservation(IdentificationData::Observation("2_invalid", file));
      IdentificationData::ObservationMatch invalid_match(oligo, invalid, -2);
      invalid_match.addScore(score_type, value);
      data.registerObservationMatch(invalid_match);

      TEST_EXCEPTION(Exception::InvalidValue, IDFilter::filterObservationMatchesByScore(data, score_type, 0.05));
      TEST_EQUAL(data.getObservationMatches().size(), 3);
      TEST_EQUAL(data.getObservations().size(), 3);
      TEST_EQUAL(data.getIdentifiedOligos().size(), 1);
      TEST_EQUAL(data.getParentSequences().size(), 1);
      TEST_REAL_SIMILAR(worse_ref->getScore(score_type).first, 0.1);
      TEST_FALSE(missing_ref->getScore(score_type).second);

      // A later valid score must not hide an invalid score from an earlier step.
      const auto software = data.registerProcessingSoftware(IdentificationData::ProcessingSoftware("score recalculation", "1", {score_type}));
      const auto step = data.registerProcessingStep(IdentificationData::ProcessingStep(software, {file}));
      invalid_match.addScore(score_type, 0.01, step);
      const auto invalid_ref = data.registerObservationMatch(invalid_match);
      TEST_REAL_SIMILAR(invalid_ref->getScore(score_type).first, 0.01);
      TEST_EXCEPTION(Exception::InvalidValue, IDFilter::filterObservationMatchesByScore(data, score_type, 0.05));
      TEST_EQUAL(data.getObservationMatches().size(), 3);
      TEST_EQUAL(data.getObservations().size(), 3);
    }
  }
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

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
    hit.setPeptideEvidences(evs);
    return hit;
  };
  PeptideIdentification pep1, pep2, pep3;
  for (PeptideIdentification* pep : {&pep1, &pep2, &pep3})
  {
    pep->setIdentifier("run");
    pep->setHigherScoreBetter(true);
  }
  pep1.setHits({make_hit(1.0, {"P3"}), make_hit(5.0, {"P1", "DANGLING"}), make_hit(3.0, {"P2"})});
  pep2.setHits({make_hit(2.0, {"DANGLING"})});
  // pep3 has no hits: stays (IDs belong to spectra)

  AnnotatedMSRun run;
  run.setProteinIdentifications({prot});
  run.setPeptideIdentifications(PeptideIdentificationList{pep1, pep2, pep3});
  IDFilter::keepNBestHits(run, 1);

  const PeptideIdentificationList& peps = run.getPeptideIdentifications();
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
  const vector<ProteinHit>& prot_hits = run.getProteinIdentifications()[0].getHits();
  TEST_EQUAL(prot_hits.size(), 1)
  TEST_EQUAL(prot_hits[0].getAccession(), "P1")
}
END_SECTION

END_TEST

#ifdef __clang__
  #pragma clang diagnostic pop
#endif
