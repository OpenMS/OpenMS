// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
// 
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg$
// $Authors: Immanuel Luhn$
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

///////////////////////////
#include <OpenMS/ANALYSIS/ID/IDScoreSwitcherAlgorithm.h>
#include <OpenMS/METADATA/PeptideIdentification.h>
#include <OpenMS/METADATA/ProteinIdentification.h>
#include <OpenMS/FORMAT/IdXMLFile.h>
#include <OpenMS/KERNEL/ConsensusMap.h>

#include <vector>
///////////////////////////

using namespace OpenMS;
using namespace std;

START_TEST(IDRipper, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////


///load input data
std::vector< ProteinIdentification > protein_identifications;
PeptideIdentificationList identifications;
std::string document_id;
IdXMLFile().load(OPENMS_GET_TEST_DATA_PATH("IDScoreSwitcherAlgorithm_test_input.idXML"), protein_identifications, identifications, document_id);
PeptideIdentification identification = identifications[0];
ProteinIdentification protein_identification = protein_identifications[0];

IDScoreSwitcherAlgorithm* ptr = nullptr;
IDScoreSwitcherAlgorithm* null_ptr = nullptr;
START_SECTION(IDScoreSwitcherAlgorithm())
{
  ptr = new IDScoreSwitcherAlgorithm();
  TEST_NOT_EQUAL(ptr, null_ptr)
}
END_SECTION

START_SECTION(~IDScoreSwitcherAlgorithm())
{
  delete ptr;
}
END_SECTION

START_SECTION(switchToGeneralScoreType)
{
  IDScoreSwitcherAlgorithm switcher{};
  Size c(0);
  switcher.switchToGeneralScoreType(identifications, IDScoreSwitcherAlgorithm::ScoreType::PEP, c);
  TEST_EQUAL(identifications[0].getScoreType(), "Posterior Error Probability");
}
END_SECTION

START_SECTION(void switchToGeneralScoreType(ConsensusMap& cmap, ScoreType type, Size& counter, bool unassigned_peptides_too = true))
{
  // the first identification has no hits and a PEP as its score type; the others have a q-value and the PEP as a meta value
  const auto qvalue_id = [](double q, double pep)
  {
    PeptideIdentification id;
    id.setScoreType("q-value");
    id.setHigherScoreBetter(false);
    PeptideHit hit;
    hit.setScore(q);
    hit.setMetaValue("Posterior Error Probability_score", pep);
    id.insertHit(hit);
    return id;
  };
  PeptideIdentification hitless;
  hitless.setScoreType("Posterior Error Probability");
  hitless.setHigherScoreBetter(false);

  ConsensusMap cmap;
  ConsensusFeature f1, f2;
  f1.getPeptideIdentifications().push_back(hitless);
  f1.getPeptideIdentifications().push_back(qvalue_id(0.01, 0.02));
  f2.getPeptideIdentifications().push_back(qvalue_id(0.01, 0.3));
  cmap.push_back(f1);
  cmap.push_back(f2);
  cmap.getUnassignedPeptideIdentifications().push_back(qvalue_id(0.01, 0.5));

  IDScoreSwitcherAlgorithm switcher{};
  Size c(0);
  switcher.switchToGeneralScoreType(cmap, IDScoreSwitcherAlgorithm::ScoreType::PEP, c);
  TEST_EQUAL(cmap[0].getPeptideIdentifications()[0].getScoreType(), "Posterior Error Probability")
  TEST_EQUAL(cmap[0].getPeptideIdentifications()[1].getScoreType(), "Posterior Error Probability")
  TEST_REAL_SIMILAR(cmap[0].getPeptideIdentifications()[1].getHits()[0].getScore(), 0.02)
  TEST_EQUAL(cmap[1].getPeptideIdentifications()[0].getScoreType(), "Posterior Error Probability")
  TEST_REAL_SIMILAR(cmap[1].getPeptideIdentifications()[0].getHits()[0].getScore(), 0.3)
  TEST_REAL_SIMILAR(cmap.getUnassignedPeptideIdentifications()[0].getHits()[0].getScore(), 0.5)
  TEST_EQUAL(c, 3)

  // only identifications without hits, with a PEP as the score type: nothing to switch
  ConsensusMap hitless_only;
  ConsensusFeature f3;
  f3.getPeptideIdentifications().push_back(hitless);
  hitless_only.push_back(f3);
  c = 0;
  switcher.switchToGeneralScoreType(hitless_only, IDScoreSwitcherAlgorithm::ScoreType::PEP, c);
  TEST_EQUAL(hitless_only[0].getPeptideIdentifications()[0].getScoreType(), "Posterior Error Probability")
  TEST_EQUAL(c, 0)

  // only identifications without hits, with a q-value as the score type: no PEP to switch to
  hitless_only[0].getPeptideIdentifications()[0].setScoreType("q-value");
  TEST_EXCEPTION(Exception::MissingInformation, switcher.switchToGeneralScoreType(hitless_only, IDScoreSwitcherAlgorithm::ScoreType::PEP, c))

  // identifications with hits, none with a PEP: a later one without hits and with a PEP as the score type does not
  // stand in for them, there is no PEP to switch to
  ConsensusMap no_pep;
  ConsensusFeature f4, f5;
  PeptideIdentification qvalue_only = qvalue_id(0.01, 0.0);
  qvalue_only.getHits()[0].removeMetaValue("Posterior Error Probability_score");
  f4.getPeptideIdentifications().push_back(qvalue_only);
  f5.getPeptideIdentifications().push_back(hitless);
  no_pep.push_back(f4);
  no_pep.push_back(f5);
  TEST_EXCEPTION(Exception::MissingInformation, switcher.switchToGeneralScoreType(no_pep, IDScoreSwitcherAlgorithm::ScoreType::PEP, c))
}
END_SECTION

START_SECTION(findScoreType)
{
  IDScoreSwitcherAlgorithm switcher{};
  
  // Test case 1: When main score is already a PEP score
  PeptideIdentification pep_id_with_pep_main;
  pep_id_with_pep_main.setScoreType("Posterior Error Probability");
  pep_id_with_pep_main.setHigherScoreBetter(false);
  
  PeptideHit hit1;
  hit1.setScore(0.05);
  pep_id_with_pep_main.insertHit(hit1);
  
  IDScoreSwitcherAlgorithm::ScoreSearchResult result1 = switcher.findScoreType(pep_id_with_pep_main, IDScoreSwitcherAlgorithm::ScoreType::PEP);
  TEST_EQUAL(result1.is_main_score_type, true);
  TEST_EQUAL(result1.score_name, "Posterior Error Probability");
  
  // Test case 2: When main score is not PEP but PEP is available in meta values
  PeptideIdentification pep_id_with_pep_meta;
  pep_id_with_pep_meta.setScoreType("XTandem");
  pep_id_with_pep_meta.setHigherScoreBetter(true);
  
  PeptideHit hit2;
  hit2.setScore(100.0);
  hit2.setMetaValue("pep", 0.01);
  hit2.setMetaValue("other_score", 0.5);
  pep_id_with_pep_meta.insertHit(hit2);
  
  auto result2 = switcher.findScoreType(pep_id_with_pep_meta, IDScoreSwitcherAlgorithm::ScoreType::PEP);
  TEST_EQUAL(result2.is_main_score_type, false);
  TEST_EQUAL(result2.score_name, "pep");
  
  // Test case 3: When main score is not PEP and no PEP available in meta values
  PeptideIdentification pep_id_no_pep;
  pep_id_no_pep.setScoreType("Mascot");
  pep_id_no_pep.setHigherScoreBetter(true);
  
  PeptideHit hit3;
  hit3.setScore(50.0);
  hit3.setMetaValue("e_value", 0.001);
  pep_id_no_pep.insertHit(hit3);
  
  auto result3 = switcher.findScoreType(pep_id_no_pep, IDScoreSwitcherAlgorithm::ScoreType::PEP);
  TEST_EQUAL(result3.is_main_score_type, false);
  TEST_EQUAL(result3.score_name.empty(), true);
  
  // Test case 4: Check various PEP score name variants from the enum collection
  PeptideIdentification pep_id_uppercase;
  pep_id_uppercase.setScoreType("Mascot");
  
  PeptideHit hit4;
  hit4.setScore(75.0);
  hit4.setMetaValue("PEP", 0.02);  // Uppercase variant
  pep_id_uppercase.insertHit(hit4);
  
  auto result4 = switcher.findScoreType(pep_id_uppercase, IDScoreSwitcherAlgorithm::ScoreType::PEP);
  TEST_EQUAL(result4.is_main_score_type, false);
  TEST_EQUAL(result4.score_name, "PEP");
  
  // Test case 5: Check _score suffix variant
  PeptideIdentification pep_id_suffix;
  pep_id_suffix.setScoreType("SEQUEST:xcorr");
  
  PeptideHit hit5;
  hit5.setScore(2.5);
  hit5.setMetaValue("pep_score", 0.03);  // With _score suffix
  pep_id_suffix.insertHit(hit5);
  
  auto result5 = switcher.findScoreType(pep_id_suffix, IDScoreSwitcherAlgorithm::ScoreType::PEP);
  TEST_EQUAL(result5.is_main_score_type, false);
  TEST_EQUAL(result5.score_name, "pep_score");
  
  // Test case 6: Test with Q-value score type
  PeptideIdentification qval_id_main;
  qval_id_main.setScoreType("q-value");
  qval_id_main.setHigherScoreBetter(false);
  
  PeptideHit hit6;
  hit6.setScore(0.02);
  qval_id_main.insertHit(hit6);
  
  auto result6 = switcher.findScoreType(qval_id_main, IDScoreSwitcherAlgorithm::ScoreType::QVAL);
  TEST_EQUAL(result6.is_main_score_type, true);
  TEST_EQUAL(result6.score_name, "q-value");
  
  // Test case 7: Test with Q-value in meta values
  PeptideIdentification qval_id_meta;
  qval_id_meta.setScoreType("Mascot");
  qval_id_meta.setHigherScoreBetter(true);
  
  PeptideHit hit7;
  hit7.setScore(60.0);
  hit7.setMetaValue("qvalue", 0.05);
  qval_id_meta.insertHit(hit7);
  
  auto result7 = switcher.findScoreType(qval_id_meta, IDScoreSwitcherAlgorithm::ScoreType::QVAL);
  TEST_EQUAL(result7.is_main_score_type, false);
  TEST_EQUAL(result7.score_name, "qvalue");
  
  // Test case 8: Test with FDR score type
  PeptideIdentification fdr_id_meta;
  fdr_id_meta.setScoreType("XTandem");
  fdr_id_meta.setHigherScoreBetter(true);
  
  PeptideHit hit8;
  hit8.setScore(120.0);
  hit8.setMetaValue("FDR", 0.01);
  fdr_id_meta.insertHit(hit8);
  
  auto result8 = switcher.findScoreType(fdr_id_meta, IDScoreSwitcherAlgorithm::ScoreType::FDR);
  TEST_EQUAL(result8.is_main_score_type, false);
  TEST_EQUAL(result8.score_name, "FDR");
}
END_SECTION



/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
END_TEST
