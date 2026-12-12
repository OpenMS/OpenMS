// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow $
// $Authors: Nico Pfeifer, Chris Bielow $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/DATASTRUCTURES/DataValue.h>
#include <OpenMS/test_config.h>

///////////////////////////

#include <fstream>
#include <string>
#include <unordered_set>
#include <unordered_map>

#include <OpenMS/FORMAT/MascotXMLFile.h>
#include <OpenMS/FORMAT/IdXMLFile.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/METADATA/ProteinIdentification.h>
#include <OpenMS/KERNEL/ConsensusMap.h>
#include <OpenMS/METADATA/ID/IdentificationDataConverter.h>
#include <OpenMS/METADATA/SourceFile.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/DATASTRUCTURES/DateTime.h>
#include <OpenMS/SYSTEM/File.h>

///////////////////////////

START_TEST(ProteinIdentification, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

using namespace OpenMS;
using namespace std;

float protein_significance_threshold = 63.2f;
std::vector<ProteinHit> protein_hits;
ProteinHit protein_hit;
ProteinIdentification protein_identification;
MascotXMLFile xml_file;

protein_hits.push_back(protein_hit);

ProteinIdentification* ptr = nullptr;
ProteinIdentification* nullPointer = nullptr;

START_SECTION((ProteinIdentification()))
	ptr = new ProteinIdentification();
	TEST_NOT_EQUAL(ptr, nullPointer)
END_SECTION


START_SECTION((virtual ~ProteinIdentification()))
	ProteinIdentification hits;
	delete ptr;
END_SECTION

START_SECTION((ProteinIdentification(const ProteinIdentification &source)))
	ProteinIdentification hits;
	hits.setDateTime(DateTime::now());
	hits.setSignificanceThreshold(protein_significance_threshold);
	hits.insertHit(protein_hit);
	hits.setMetaValue("label",17);
	hits.setIdentifier("id");
	hits.setScoreType("score_type");
	hits.setHigherScoreBetter(false);
	hits.setSearchEngine("Mascot");
	hits.setSearchEngineVersion("2.1");
	ProteinIdentification::SearchParameters param;
	param.db = "RefSeq";
	ProteinIdentification::ProteinGroup g;
	g.probability = 0.99;
	g.accessions.push_back("protein0");
	g.accessions.push_back("protein3");
	hits.insertProteinGroup(g);
	hits.insertProteinGroup(g);
	hits.setSearchParameters(param);

	ProteinIdentification hits2(hits);

	TEST_EQUAL(hits.getDateTime() == hits2.getDateTime(), true)
	TEST_EQUAL(hits.getSignificanceThreshold(), hits2.getSignificanceThreshold())
	TEST_EQUAL(hits.getHits().size() == 1, true)
	TEST_EQUAL(hits.getHits()[0].getSequence(),std::string(""))
	TEST_EQUAL(hits.getHits()[0] == protein_hit, true)
	TEST_EQUAL(hits.getProteinGroups().size() == 2, true)
	TEST_EQUAL(hits.getProteinGroups()[0] == g, true)
	TEST_EQUAL(hits.getProteinGroups()[1] == g, true)
	TEST_EQUAL((UInt)hits.getMetaValue("label"), 17)
	TEST_EQUAL(hits.getIdentifier(), "id")
	TEST_EQUAL(hits.getScoreType(), "score_type")
	TEST_EQUAL(hits.isHigherScoreBetter(), false)
	TEST_EQUAL(hits.getSearchEngine(), "Mascot")
	TEST_EQUAL(hits.getSearchEngineVersion(), "2.1")
	TEST_EQUAL(hits.getSearchParameters() == param, true)
END_SECTION


START_SECTION((ProteinIdentification& operator=(const ProteinIdentification& source)))
	ProteinIdentification hits;
	hits.setDateTime(DateTime::now());
	hits.setSignificanceThreshold(protein_significance_threshold);
	hits.insertHit(protein_hit);
	hits.setIdentifier("id");
	hits.setScoreType("score_type");
	hits.setHigherScoreBetter(false);
	hits.setSearchEngine("Mascot");
	hits.setSearchEngineVersion("2.1");
	ProteinIdentification::ProteinGroup g;
	g.probability = 0.99;
	g.accessions.push_back("protein0");
	g.accessions.push_back("protein3");
	hits.insertProteinGroup(g);
	ProteinIdentification::SearchParameters param;
	param.db = "RefSeq";
	hits.setSearchParameters(param);

	ProteinIdentification hits2;
	hits2 = hits;

	TEST_EQUAL(hits.getDateTime() == hits2.getDateTime(), true)
	TEST_EQUAL(hits.getSignificanceThreshold(), hits2.getSignificanceThreshold())
	TEST_EQUAL(hits2.getHits().size() == 1, true)
	TEST_EQUAL(*(hits2.getHits().begin()) == protein_hit, true)
	TEST_EQUAL(hits2.getProteinGroups().size() == 1, true)
	TEST_EQUAL(hits2.getProteinGroups()[0] == g, true)
	TEST_EQUAL(hits2.getIdentifier(), "id")
	TEST_EQUAL(hits2.getScoreType(), "score_type")
	TEST_EQUAL(hits2.isHigherScoreBetter(), false)
	TEST_EQUAL(hits2.getSearchEngine(), "Mascot")
	TEST_EQUAL(hits2.getSearchEngineVersion(), "2.1")
	TEST_EQUAL(hits2.getSearchParameters() == param, true)
END_SECTION


START_SECTION((bool operator==(const ProteinIdentification& rhs) const))
	ProteinIdentification search1;
	ProteinIdentification search2;
	TEST_TRUE(search1 == search2)

	search1.setDateTime(DateTime::now());
	TEST_EQUAL(search1 == search2, false)
	search1 = search2;

	search1.setSignificanceThreshold(protein_significance_threshold);
	TEST_EQUAL(search1 == search2, false)
	search1 = search2;

	search2.setIdentifier("id");
	TEST_EQUAL(search1 == search2, false)
	search1 = search2;

	search2.setScoreType("score_type");
	TEST_EQUAL(search1 == search2, false)
	search1 = search2;

	search2.setHigherScoreBetter(false);
	TEST_EQUAL(search1 == search2, false)
	search1 = search2;

	search2.setSearchEngine("Mascot");
	TEST_EQUAL(search1 == search2, false)
	search1 = search2;

	search2.setSearchEngineVersion("2.1");
	TEST_EQUAL(search1 == search2, false)
	search1 = search2;

	ProteinIdentification::SearchParameters param;
	param.db = "RefSeq";
	search2.setSearchParameters(param);
	TEST_EQUAL(search1 == search2, false)
	search1 = search2;

	ProteinIdentification::ProteinGroup g;
	g.probability = 0.99;
	g.accessions.push_back("protein0");
	g.accessions.push_back("protein3");
	search2.insertProteinGroup(g);
	TEST_EQUAL(search1 == search2, false)
	search1 = search2;

END_SECTION


START_SECTION((bool operator!=(const ProteinIdentification& rhs) const))
	ProteinIdentification search1;
	ProteinIdentification search2;
	TEST_EQUAL(search1 != search2, false)

	search1.setDateTime(DateTime::now());
	TEST_FALSE(search1 == search2)

	//rest does not need to be tested, as it is tested in the operator== test implicitly!
END_SECTION


START_SECTION((const DateTime& getDateTime() const))
	ProteinIdentification hits;
	DateTime date = DateTime::now();
	hits.setDateTime(date);
	const DateTime& date_time = hits.getDateTime();
	TEST_TRUE(date_time == date)
END_SECTION


START_SECTION((double getSignificanceThreshold() const))
	ProteinIdentification hits;
	hits.setSignificanceThreshold(protein_significance_threshold);
	TEST_EQUAL(hits.getSignificanceThreshold(), protein_significance_threshold)
END_SECTION


START_SECTION((const std::vector<ProteinHit>& getHits() const))
	ProteinIdentification hits;
	hits.insertHit(protein_hit);
	TEST_EQUAL(hits.getHits().size() == 1, true)
	TEST_EQUAL(*(hits.getHits().begin()) == protein_hit, true)
END_SECTION


START_SECTION((std::vector<ProteinHit>& getHits()))
	ProteinIdentification hits;
	hits.insertHit(protein_hit);
	TEST_EQUAL(hits.getHits().size() == 1, true)
	TEST_EQUAL(*(hits.getHits().begin()) == protein_hit, true)
END_SECTION


START_SECTION((void insertHit(const ProteinHit& input)))
	ProteinIdentification hits;
	hits.insertHit(protein_hit);
	TEST_EQUAL(hits.getHits().size() == 1, true)
	TEST_EQUAL(*(hits.getHits().begin()) == protein_hit, true)
END_SECTION


START_SECTION((void setDateTime(const DateTime& date)))
	ProteinIdentification hits;
	DateTime date = DateTime::now();
	hits.setDateTime(date);
	TEST_EQUAL(hits.getDateTime() == date, true)
END_SECTION


START_SECTION((void setSignificanceThreshold(double value)))
	ProteinIdentification hits;
	hits.setSignificanceThreshold(protein_significance_threshold);
	TEST_EQUAL(hits.getSignificanceThreshold(), protein_significance_threshold)
END_SECTION


START_SECTION((void setHits(const std::vector<ProteinHit> &hits)))
	ProteinHit hit_1;
	ProteinHit hit_2;
	ProteinHit hit_3;
	vector<ProteinHit> hits;
	ProteinIdentification id;

	hit_1.setScore(23);
	hit_2.setScore(11);
	hit_3.setScore(45);
	hit_1.setAccession("SECONDPROTEIN");
	hit_2.setAccession("THIRDPROTEIN");
	hit_3.setAccession("FIRSTPROTEIN");
	hits.push_back(hit_1);
	hits.push_back(hit_2);
	hits.push_back(hit_3);
	id.setHits(hits);
	TEST_EQUAL(id.getHits()[2].getAccession(), "FIRSTPROTEIN")
	TEST_EQUAL(id.getHits()[0].getAccession(), "SECONDPROTEIN")
	TEST_EQUAL(id.getHits()[1].getAccession(), "THIRDPROTEIN")
END_SECTION


START_SECTION((const std::string& getScoreType() const))
	ProteinIdentification hits;
	TEST_EQUAL(hits.getScoreType(), "")
END_SECTION


START_SECTION((void setScoreType(const std::string& type)))
	ProteinIdentification hits;
	hits.setScoreType("bla");
	TEST_EQUAL(hits.getScoreType(), "bla")
END_SECTION


START_SECTION((bool isHigherScoreBetter() const))
	ProteinIdentification hits;
	TEST_EQUAL(hits.isHigherScoreBetter(), true)
END_SECTION


START_SECTION((void setHigherScoreBetter(bool higher_is_better)))
	ProteinIdentification hits;
	hits.setHigherScoreBetter(false);
	TEST_EQUAL(hits.isHigherScoreBetter(), false)
END_SECTION


START_SECTION((const std::string& getIdentifier() const))
	ProteinIdentification hits;
	TEST_EQUAL(hits.getIdentifier(), "")
END_SECTION


START_SECTION((void setIdentifier(const std::string& id)))
	ProteinIdentification hits;
	hits.setIdentifier("bla");
	TEST_EQUAL(hits.getIdentifier(), "bla")
END_SECTION


START_SECTION((const std::string& getSearchEngine() const))
	ProteinIdentification hits;
	TEST_EQUAL(hits.getSearchEngine(), "")
END_SECTION


START_SECTION((void setSearchEngine(const std::string& search_engine)))
	ProteinIdentification hits;
	hits.setIdentifier("bla");
	TEST_EQUAL(hits.getIdentifier(), "bla")
END_SECTION


START_SECTION((const std::string& getSearchEngineVersion() const))
	ProteinIdentification hits;
	TEST_EQUAL(hits.getSearchEngineVersion(), "")
END_SECTION


START_SECTION((void setSearchEngineVersion(const std::string &search_engine_version)))
	ProteinIdentification hits;
	hits.setSearchEngineVersion("bla");
	TEST_EQUAL(hits.getSearchEngineVersion(), "bla")
END_SECTION

START_SECTION((void setScoreSoftware(const std::string& score_type, const std::string& software, const std::string& version)))
{
  ProteinIdentification run;
  run.setSearchEngine("Comet");
  run.setSearchEngineVersion("2024.01");
  // Without a recorded producer, every score type belongs to the search engine.
  TEST_EQUAL(run.getScoreSoftware("expect").first, "Comet")
  TEST_EQUAL(run.getScoreSoftware("Posterior Error Probability").second, "2024.01")
  run.setScoreSoftware("Posterior Error Probability", "IDPosteriorErrorProbability", "3.7.0");
  TEST_EQUAL(run.getScoreSoftware("Posterior Error Probability").first, "IDPosteriorErrorProbability")
  TEST_EQUAL(run.getScoreSoftware("Posterior Error Probability").second, "3.7.0")
  // Other score types and the search engine itself are unaffected.
  TEST_EQUAL(run.getScoreSoftware("expect").first, "Comet")
  TEST_EQUAL(run.getSearchEngine(), "Comet")
  TEST_EXCEPTION(Exception::InvalidValue, run.setScoreSoftware("", "IDPosteriorErrorProbability", "3.7.0"))
  TEST_EXCEPTION(Exception::InvalidValue, run.setScoreSoftware("q-value", "", "3.7.0"))
  // The record lives in the search parameters, so it is serialized with them.
  TEST_EQUAL(run.getSearchParameters().getMetaValue("ScoreSoftware:Posterior Error Probability").toString(), "IDPosteriorErrorProbability")
}
END_SECTION

START_SECTION((std::pair<std::string, std::string> getScoreSoftware(const std::string& score_type) const))
{
  NOT_TESTABLE // tested above
}
END_SECTION

START_SECTION((void clearScoreSoftware()))
{
  ProteinIdentification run;
  run.setSearchEngine("Percolator");
  auto parameters = run.getSearchParameters();
  parameters.setMetaValue("unrelated", "kept");
  run.setSearchParameters(parameters);
  run.setScoreSoftware("q-value", "FalseDiscoveryRate", "3.7.0");
  run.setScoreSoftware("Posterior Error Probability", "IDPosteriorErrorProbability", "3.7.0");
  run.clearScoreSoftware();
  TEST_EQUAL(run.getScoreSoftware("q-value").first, "Percolator")
  TEST_EQUAL(run.getScoreSoftware("Posterior Error Probability").first, "Percolator")
  TEST_EQUAL(run.getSearchParameters().getMetaValue("unrelated").toString(), "kept")
}
END_SECTION


START_SECTION((const SearchParameters& getSearchParameters() const))
	ProteinIdentification hits;
	TEST_EQUAL(hits.getSearchParameters() == ProteinIdentification::SearchParameters(), true)
END_SECTION


START_SECTION((void setSearchParameters(const SearchParameters& search_parameters)))
	ProteinIdentification hits;
	ProteinIdentification::SearchParameters param;
	param.db = "Mascot";
	hits.setSearchParameters(param);
	TEST_EQUAL(hits.getSearchParameters() == ProteinIdentification::SearchParameters(), false)
END_SECTION


START_SECTION((std::vector<std::pair<std::string, std::string> > getSearchEngineSettingsAsPairs(const std::string& se = "") const))
{
	// Regression (ProteomicsLFQ mzTab export crash): non-string search settings such
	// as an Int missed_cleavages must be stringified, not throw. DataValue's implicit
	// operator std::string() is strict (throws on non-string) since the String class
	// was removed, so this method must convert leniently (StringUtils::toStr).
	ProteinIdentification prot;
	prot.setSearchEngine("ConsensusID"); // merged run: per-engine settings live as meta values
	ProteinIdentification::SearchParameters sp;
	sp.setMetaValue("Comet:missed_cleavages", 2);    // Int    -- used to crash here
	sp.setMetaValue("Comet:fragment_bin_tol", 0.02); // Double
	sp.setMetaValue("Comet:enzyme", "Trypsin");      // String
	prot.setSearchParameters(sp);

	std::string missed, enzyme;
	bool have_tol = false;
	for (const std::pair<std::string, std::string>& kv : prot.getSearchEngineSettingsAsPairs("Comet"))
	{
		if (kv.first == "missed_cleavages") { missed = kv.second; }
		else if (kv.first == "enzyme") { enzyme = kv.second; }
		else if (kv.first == "fragment_bin_tol") { have_tol = true; }
	}
	TEST_EQUAL(missed == "2", true)
	TEST_EQUAL(enzyme == "Trypsin", true)
	TEST_EQUAL(have_tol, true)
}
END_SECTION


START_SECTION((void sort()))
{
	ProteinIdentification id;
	ProteinHit hit;
	hit.setScore(23);
	hit.setAccession("SECONDPROTEIN");
	id.insertHit(hit);
	hit.setScore(45);
	hit.setAccession("FIRSTPROTEIN");
	id.insertHit(hit);
	hit.setScore(7);
	hit.setAccession("THIRDPROTEIN");
	id.insertHit(hit);

	//higher score is better
	id.sort();

	TEST_EQUAL(id.getHits()[0].getAccession(), "FIRSTPROTEIN")
	TEST_EQUAL(id.getHits()[1].getAccession(), "SECONDPROTEIN")
	TEST_EQUAL(id.getHits()[2].getAccession(), "THIRDPROTEIN")
	TEST_EQUAL(id.getHits()[0].getScore(), 45)
	TEST_EQUAL(id.getHits()[1].getScore(), 23)
	TEST_EQUAL(id.getHits()[2].getScore(), 7)

	//lower score is better
	id.setHigherScoreBetter(false);
	id.sort();

	TEST_EQUAL(id.getHits()[0].getAccession(), "THIRDPROTEIN")
	TEST_EQUAL(id.getHits()[1].getAccession(), "SECONDPROTEIN")
	TEST_EQUAL(id.getHits()[2].getAccession(), "FIRSTPROTEIN")
	TEST_EQUAL(id.getHits()[0].getScore(), 7)
	TEST_EQUAL(id.getHits()[1].getScore(), 23)
	TEST_EQUAL(id.getHits()[2].getScore(), 45)
}
{
	ProteinIdentification id;
	ProteinHit hit;
	hit.setScore(45);
	hit.setAccession("SECONDPROTEIN");
	id.insertHit(hit);
	hit.setScore(7);
	hit.setAccession("FOURTHPROTEIN");
	id.insertHit(hit);
	hit.setScore(23);
	hit.setAccession("THIRDPROTEIN");
	id.insertHit(hit);
	hit.setScore(99);
	hit.setAccession("FIRSTPROTEIN");
	id.insertHit(hit);

	ProteinIdentification::ProteinGroup g1, g2;
	g1.probability = 0.99;
	g1.accessions.push_back("FIRSTPROTEIN");
	g1.accessions.push_back("FOURTHPROTEIN");
	id.insertProteinGroup(g1);
	g2.probability = 0.96;
	g2.accessions.push_back("FIRSTPROTEIN");
	g2.accessions.push_back("SECONDPROTEIN");
	g2.accessions.push_back("THIRDPROTEIN");
	id.insertProteinGroup(g2);

	//higher score is better
	id.sort();

	TEST_EQUAL(id.getHits()[0].getAccession(), "FIRSTPROTEIN")
	TEST_EQUAL(id.getHits()[1].getAccession(), "SECONDPROTEIN")
	TEST_EQUAL(id.getHits()[2].getAccession(), "THIRDPROTEIN")
	TEST_EQUAL(id.getHits()[0].getScore(), 99)
	TEST_EQUAL(id.getHits()[1].getScore(), 45)
	TEST_EQUAL(id.getHits()[2].getScore(), 23)

	TEST_EQUAL(id.getProteinGroups().size(), 2);
	TEST_EQUAL(id.getProteinGroups()[0] == g1, true);
	TEST_EQUAL(id.getProteinGroups()[1] == g2, true);
}

END_SECTION


START_SECTION((void sort()))
	ProteinIdentification id;
	ProteinHit hit;
	hit.setScore(23);
	hit.setAccession("SECONDPROTEIN");
	id.insertHit(hit);
	hit.setScore(45);
	hit.setAccession("FIRSTPROTEIN");
	id.insertHit(hit);
	hit.setScore(7);
	hit.setAccession("THIRDPROTEIN");
	id.insertHit(hit);

	id.sort();

	TEST_EQUAL(id.getHits()[0].getAccession(), "FIRSTPROTEIN")
	TEST_EQUAL(id.getHits()[1].getAccession(), "SECONDPROTEIN")
	TEST_EQUAL(id.getHits()[2].getAccession(), "THIRDPROTEIN")
END_SECTION


START_SECTION((Size computeCoverage(const PeptideIdentificationList& pep_ids)))
	ProteinIdentification id;

  // prep hit
  ProteinHit hit;
  hit.setAccession("P1");
  hit.setSequence("MKQSTIALALLPLLFTPVTKARTPEMPVLENRAAQGDITAPGGARRLTGDQTAALRDSLS"
                  "DKPAKNIILLIGDGMGDSEITAARNYAEGAGGFFKGIDALPLTGQYTHYALNKKTGKPDY"
                  "VTDSAASATAWSTGVKTYNGALGVDIHEKDHPTILEMAKAAGLATGNVSTAELQDATPAA");
  id.insertHit(hit);
	hit.setAccession("P2");
  hit.setSequence("PEMPVLENRAAQGDITAPPGGARRLTGDQTAALRDSLS");
  id.insertHit(hit);

  // prep peptides
  PeptideIdentificationList pep_ids;
  PeptideIdentification pid;
  PeptideHit phit(0, 0, 1, AASequence::fromString(""));
  PeptideEvidence pe;
  pe.setProteinAccession("P1");
  pe.setStart(0);
  pe.setEnd(59);
  phit.addPeptideEvidence(pe);
  phit.setSequence(AASequence::fromString("MKQSTIALALLPLLFTPVTKARTPEMPVLENRAAQGDITAPGGARRLTGDQTAALRDSLS"));
  pid.insertHit(phit);
  pe.setStart(60);
  pe.setEnd(119);
  phit.addPeptideEvidence(pe);
  phit.setSequence(AASequence::fromString("DKPAKNIILLIGDGMGDSEITAARNYAEGAGGFFKGIDALPLTGQYTHYALNKKTGKPDY"));
  pid.insertHit(phit);
  pe.setStart(0);
  pe.setEnd(59);
  phit.addPeptideEvidence(pe);
  phit.setSequence(AASequence::fromString("MKQSTIALALLPLLFTPVTKARTPEMPVLENRAAQGDITAPGGARRLTGDQTAALRDSLS")); // should not count
  pid.insertHit(phit);
  pep_ids.push_back(pid);

  PeptideIdentification pid2;
  PeptideHit phit2(0, 0, 1, AASequence::fromString(""));
  pe.setStart(0);
  pe.setEnd(59);
  phit2.addPeptideEvidence(pe);
  phit2.setSequence(AASequence::fromString("MKQSTIALALLPLLFTPVTKARTPEMPVLENRAAQGDITAPGGARRLTGDQTAALRDSLS"));
  pid2.insertHit(phit2); // should not count
  pep_ids.push_back(pid2);

  id.computeCoverage(pep_ids);

  TEST_REAL_SIMILAR(id.getHits()[0].getCoverage(), 200.0 / 3.0);
  TEST_REAL_SIMILAR(id.getHits()[1].getCoverage(), 0.0);

  pe.setStart(120);
  pe.setEnd(179);
  phit2.addPeptideEvidence(pe);
  phit2.setSequence(AASequence::fromString("VTDSAASATAWSTGVKTYNGALGVDIHEKDHPTILEMAKAAGLATGNVSTAELQDATPAA"));
  pid2.insertHit(phit2);
  pep_ids.push_back(pid2);

  id.computeCoverage(pep_ids);

  TEST_REAL_SIMILAR(id.getHits()[0].getCoverage(), 100.0);
  TEST_REAL_SIMILAR(id.getHits()[1].getCoverage(), 0.0);

  pep_ids.clear();
  PeptideIdentification pid3;
  PeptideHit phit3(0, 0, 1, AASequence::fromString(""));
  PeptideEvidence pe2;
  pe2.setProteinAccession("P2");
  pe2.setStart(0);
  pe2.setEnd(18);
  phit3.addPeptideEvidence(pe2);
  phit3.setSequence(AASequence::fromString("PEMPVLENRAAQGDITAPP")); // 1st half
  pid3.insertHit(phit3);
  pe2.setStart(19);
  pe2.setEnd(37);
  phit3.addPeptideEvidence(pe2);
  phit3.setSequence(AASequence::fromString("GGARRLTGDQTAALRDSLS")); // 2nd half
  pid3.insertHit(phit3);
  pe2.setStart(8);
  pe2.setEnd(26);
  phit3.addPeptideEvidence(pe2);
  phit3.setSequence(AASequence::fromString("RAAQGDITAPPGGARRLTG")); // middle half
  pid3.insertHit(phit3);

  pep_ids.push_back(pid3);

  id.computeCoverage(pep_ids);

  TEST_REAL_SIMILAR(id.getHits()[0].getCoverage(), 0.0);
  TEST_REAL_SIMILAR(id.getHits()[1].getCoverage(), 100.0);

END_SECTION


START_SECTION(([ProteinIdentification::ProteinGroup] ProteinGroup()))
  ProteinIdentification::ProteinGroup p;
  TEST_EQUAL(p.probability, 0)
  TEST_EQUAL(p.accessions.size(), 0)
END_SECTION


START_SECTION(([ProteinIdentification::ProteinGroup] bool operator==(const ProteinGroup& rhs) const))
  ProteinIdentification::ProteinGroup p, p_c;

  p.probability = 0.5;
  TEST_NOT_EQUAL(p == p_c, true)

  p.probability = 0.0;
  p.accessions.push_back("bla");
  TEST_NOT_EQUAL(p == p_c, true)

  p_c = p;
  TEST_TRUE(p == p_c)
END_SECTION


START_SECTION(([ProteinIdentification::ProteinGroup] bool operator<(const ProteinGroup& rhs) const))
{
  ProteinIdentification::ProteinGroup p1, p2;

  // both are equal:
  TEST_EQUAL(p1 < p2, false);
  TEST_EQUAL(p2 < p1, false);

  // different probabilities:
  p1.probability = 0.1;
  p2.probability = 0.2;
  TEST_EQUAL(p2 < p1, true); // yes! (see documentation)
  TEST_EQUAL(p1 < p2, false);

  // equal again:
  p2.probability = 0.1;
  p1.accessions.push_back("bla");
  p2.accessions.push_back("bla");
  TEST_EQUAL(p1 < p2, false);
  TEST_EQUAL(p2 < p1, false);

  // different numbers of accessions:
  p2.accessions.push_back("blubb");
  TEST_EQUAL(p1 < p2, true);
  TEST_EQUAL(p2 < p1, false);

  // different accessions:
  p1.accessions.push_back("laber");
  TEST_EQUAL(p1 < p2, false);
  TEST_EQUAL(p2 < p1, true);
}
END_SECTION


START_SECTION(([ProteinIdentification::SearchParameters] SearchParameters()))
  ProteinIdentification::SearchParameters sp;

  TEST_EQUAL(sp.db.size(), 0)
  TEST_EQUAL(sp.db_version.size(), 0)
  TEST_EQUAL(sp.taxonomy.size(), 0)
  TEST_EQUAL(sp.charges.size(), 0)
  TEST_EQUAL(static_cast<int>(sp.mass_type), static_cast<int>(ProteinIdentification::PeakMassType::MONOISOTOPIC))
  TEST_EQUAL(sp.fixed_modifications.size(), 0)
  TEST_EQUAL(sp.variable_modifications.size(), 0)
  TEST_EQUAL(sp.digestion_enzyme.getName(), "unknown_enzyme")
  TEST_EQUAL(sp.missed_cleavages, 0)
  TEST_EQUAL(sp.fragment_mass_tolerance, 0.0)
  TEST_EQUAL(sp.fragment_mass_tolerance_ppm, false)
  TEST_EQUAL(sp.precursor_mass_tolerance, 0.0)
  TEST_EQUAL(sp.precursor_mass_tolerance_ppm, false)

END_SECTION


START_SECTION(([ProteinIdentification::SearchParameters] bool operator==(const SearchParameters& rhs) const))
  ProteinIdentification::SearchParameters sp, sp_n;
  sp_n.charges = "1,2,3";
  TEST_EQUAL(sp == sp_n, false)
END_SECTION


START_SECTION(([ProteinIdentification::SearchParameters] bool operator!=(const SearchParameters& rhs) const))
  ProteinIdentification::SearchParameters sp, sp_n;
  sp_n.charges = "1,2,3";
  TEST_FALSE(sp == sp_n)
END_SECTION


START_SECTION(([ProteinIdentification::SearchParameters] pair<int,int> getChargeRange() const))
{
  ProteinIdentification::SearchParameters sp;
  sp.charges = "1,2,3";
  auto range = sp.getChargeRange();
  TEST_EQUAL(range.first, 1);
  TEST_EQUAL(range.second, 3);
  sp.charges = "+2-+5";
  range = sp.getChargeRange();
  TEST_EQUAL(range.first, 2);
  TEST_EQUAL(range.second, 5);
  sp.charges = "-1,-2,-3";
  range = sp.getChargeRange();
  TEST_EQUAL(range.first, -3);
  TEST_EQUAL(range.second, -1);
  sp.charges = "2";
  range = sp.getChargeRange();
  TEST_EQUAL(range.first, 2);
  TEST_EQUAL(range.second, 2);
}
END_SECTION


START_SECTION((const vector<ProteinGroup>& getProteinGroups() const))
	ProteinIdentification id;
	ProteinIdentification::ProteinGroup g;
	g.probability = 0.99;
	g.accessions.push_back("protein0");
	g.accessions.push_back("protein3");
	id.insertProteinGroup(g);

	TEST_EQUAL(id.getProteinGroups().size(), 1);
	TEST_EQUAL(id.getProteinGroups()[0] == g, true);
END_SECTION


START_SECTION((vector<ProteinGroup>& getProteinGroups()))
	ProteinIdentification id;
	ProteinIdentification::ProteinGroup g;
	g.probability = 0.99;
	g.accessions.push_back("protein0");
	g.accessions.push_back("protein3");
	id.insertProteinGroup(g);

	TEST_EQUAL(id.getProteinGroups().size(), 1);
	TEST_EQUAL(id.getProteinGroups()[0] == g, true);
  TEST_EQUAL(id.getProteinGroups()[0].probability, 0.99);
END_SECTION


START_SECTION((void insertProteinGroup(const ProteinGroup& group)))
  NOT_TESTABLE
	//tested above
END_SECTION


START_SECTION((const vector<ProteinGroup>& getIndistinguishableProteins() const))
	ProteinIdentification id;
	ProteinIdentification::ProteinGroup g;
	g.accessions.push_back("protein0");
	g.accessions.push_back("protein3");
	id.insertIndistinguishableProteins(g);

	TEST_EQUAL(id.getIndistinguishableProteins().size(), 1);
	TEST_EQUAL(id.getIndistinguishableProteins()[0] == g, true);
END_SECTION


START_SECTION((vector<ProteinGroup>& getIndistinguishableProteins()))
	ProteinIdentification id;
	ProteinIdentification::ProteinGroup g;
	g.probability = 0.99;
	g.accessions.push_back("protein0");
	g.accessions.push_back("protein3");
	id.insertIndistinguishableProteins(g);

	TEST_EQUAL(id.getIndistinguishableProteins().size(), 1);
	TEST_EQUAL(id.getIndistinguishableProteins()[0] == g, true);
  id.getIndistinguishableProteins()[0].accessions.push_back("protein1");
	TEST_EQUAL(id.getIndistinguishableProteins()[0].accessions.size(), 3);
END_SECTION


START_SECTION((void insertIndistinguishableProteins(const ProteinGroup& group)))
	NOT_TESTABLE
	//tested above
END_SECTION


START_SECTION((vector<ProteinHit>::iterator findHit(const std::string& accession)))
{
	ProteinIdentification protein;
	ProteinHit hit;
	hit.setAccession("test1");
	protein.insertHit(hit);
	hit.setAccession("test2");
	protein.insertHit(hit);
	TEST_EQUAL(protein.findHit("test1")->getAccession(), "test1");
	TEST_EQUAL(protein.findHit("test2")->getAccession(), "test2");
	TEST_EQUAL(protein.findHit("test3") == protein.getHits().end(), true);
}
END_SECTION

START_SECTION((static StringList getAllNamesOfPeakMassType()))
  StringList names = ProteinIdentification::getAllNamesOfPeakMassType();
  size_t expected_size = static_cast<size_t>(ProteinIdentification::PeakMassType::SIZE_OF_PEAKMASSTYPE);
  size_t mono_idx = static_cast<size_t>(ProteinIdentification::PeakMassType::MONOISOTOPIC);
  size_t avg_idx = static_cast<size_t>(ProteinIdentification::PeakMassType::AVERAGE);
  TEST_EQUAL(names.size(), expected_size);
  TEST_EQUAL(names[mono_idx], "Monoisotopic");
  TEST_EQUAL(names[avg_idx], "Average");
END_SECTION


/////////////////////////////////////////////////////////////
// Hash function tests
/////////////////////////////////////////////////////////////

START_SECTION(([EXTRA] std::hash<ProteinIdentification>))
{
  // Test that equal ProteinIdentifications have equal hashes
  ProteinIdentification pi1;
  pi1.setIdentifier("test_id");
  pi1.setSearchEngine("Mascot");
  pi1.setSearchEngineVersion("2.1");
  pi1.setScoreType("Mascot");
  pi1.setHigherScoreBetter(true);
  pi1.setSignificanceThreshold(0.05);

  ProteinHit hit;
  hit.setAccession("protein1");
  hit.setScore(100.0);
  pi1.insertHit(hit);

  ProteinIdentification::ProteinGroup group;
  group.probability = 0.99;
  group.accessions.push_back("protein1");
  pi1.insertProteinGroup(group);

  ProteinIdentification::SearchParameters params;
  params.db = "SwissProt";
  params.db_version = "2023.1";
  params.charges = "2,3";
  params.missed_cleavages = 2;
  params.fragment_mass_tolerance = 0.5;
  params.precursor_mass_tolerance = 10.0;
  pi1.setSearchParameters(params);

  ProteinIdentification pi2;
  pi2.setIdentifier("test_id");
  pi2.setSearchEngine("Mascot");
  pi2.setSearchEngineVersion("2.1");
  pi2.setScoreType("Mascot");
  pi2.setHigherScoreBetter(true);
  pi2.setSignificanceThreshold(0.05);
  pi2.insertHit(hit);
  pi2.insertProteinGroup(group);
  pi2.setSearchParameters(params);

  // Equal objects must have equal hashes
  std::hash<ProteinIdentification> hasher;
  TEST_EQUAL(hasher(pi1), hasher(pi2))

  // Test that hash changes when content changes
  ProteinIdentification pi3(pi1);
  pi3.setIdentifier("different_id");
  TEST_NOT_EQUAL(hasher(pi1), hasher(pi3))

  // Test use in unordered_set
  std::unordered_set<ProteinIdentification> pi_set;
  pi_set.insert(pi1);
  pi_set.insert(pi2); // Should not add duplicate
  TEST_EQUAL(pi_set.size(), 1)

  pi_set.insert(pi3); // Should add different element
  TEST_EQUAL(pi_set.size(), 2)

  // Test use in unordered_map
  std::unordered_map<ProteinIdentification, std::string> pi_map;
  pi_map[pi1] = "first";
  pi_map[pi2] = "second"; // Should overwrite
  TEST_EQUAL(pi_map.size(), 1)
  TEST_EQUAL(pi_map[pi1], "second")

  pi_map[pi3] = "third";
  TEST_EQUAL(pi_map.size(), 2)
}
END_SECTION


START_SECTION(([EXTRA] std::hash<ProteinIdentification::ProteinGroup>))
{
  ProteinIdentification::ProteinGroup g1;
  g1.probability = 0.95;
  g1.accessions.push_back("protein1");
  g1.accessions.push_back("protein2");

  ProteinIdentification::ProteinGroup g2;
  g2.probability = 0.95;
  g2.accessions.push_back("protein1");
  g2.accessions.push_back("protein2");

  // Equal groups must have equal hashes
  std::hash<ProteinIdentification::ProteinGroup> hasher;
  TEST_EQUAL(hasher(g1), hasher(g2))

  // Test that hash changes when content changes
  ProteinIdentification::ProteinGroup g3;
  g3.probability = 0.80;
  g3.accessions.push_back("protein1");
  g3.accessions.push_back("protein2");
  TEST_NOT_EQUAL(hasher(g1), hasher(g3))

  // Test use in unordered_set
  std::unordered_set<ProteinIdentification::ProteinGroup> group_set;
  group_set.insert(g1);
  group_set.insert(g2); // Should not add duplicate
  TEST_EQUAL(group_set.size(), 1)

  group_set.insert(g3);
  TEST_EQUAL(group_set.size(), 2)
}
END_SECTION


START_SECTION(([EXTRA] std::hash<ProteinIdentification::SearchParameters>))
{
  ProteinIdentification::SearchParameters sp1;
  sp1.db = "SwissProt";
  sp1.db_version = "2023.1";
  sp1.taxonomy = "Homo sapiens";
  sp1.charges = "2,3,4";
  sp1.mass_type = ProteinIdentification::PeakMassType::MONOISOTOPIC;
  sp1.fixed_modifications.push_back("Carbamidomethyl (C)");
  sp1.variable_modifications.push_back("Oxidation (M)");
  sp1.missed_cleavages = 2;
  sp1.fragment_mass_tolerance = 0.5;
  sp1.precursor_mass_tolerance = 10.0;

  ProteinIdentification::SearchParameters sp2;
  sp2.db = "SwissProt";
  sp2.db_version = "2023.1";
  sp2.taxonomy = "Homo sapiens";
  sp2.charges = "2,3,4";
  sp2.mass_type = ProteinIdentification::PeakMassType::MONOISOTOPIC;
  sp2.fixed_modifications.push_back("Carbamidomethyl (C)");
  sp2.variable_modifications.push_back("Oxidation (M)");
  sp2.missed_cleavages = 2;
  sp2.fragment_mass_tolerance = 0.5;
  sp2.precursor_mass_tolerance = 10.0;

  // Equal parameters must have equal hashes
  std::hash<ProteinIdentification::SearchParameters> hasher;
  TEST_EQUAL(hasher(sp1), hasher(sp2))

  // Test that hash changes when content changes
  ProteinIdentification::SearchParameters sp3(sp1);
  sp3.db = "TrEMBL";
  TEST_NOT_EQUAL(hasher(sp1), hasher(sp3))

  // Test use in unordered_set
  std::unordered_set<ProteinIdentification::SearchParameters> sp_set;
  sp_set.insert(sp1);
  sp_set.insert(sp2); // Should not add duplicate
  TEST_EQUAL(sp_set.size(), 1)

  sp_set.insert(sp3);
  TEST_EQUAL(sp_set.size(), 2)
}
END_SECTION


/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////


START_SECTION((get*DataArrayByName throws ElementNotFound for missing name))
{
  ProteinIdentification::ProteinGroup pg;

  // Integer
  ProteinIdentification::ProteinGroup::IntegerDataArray ida;
  ida.setName("int_da");
  pg.getIntegerDataArrays().push_back(ida);
  TEST_EQUAL(pg.getIntegerDataArrayByName("int_da").getName(), "int_da")
  TEST_EXCEPTION(Exception::ElementNotFound, pg.getIntegerDataArrayByName("missing_int"))

  // String
  ProteinIdentification::ProteinGroup::StringDataArray sda;
  sda.setName("str_da");
  pg.getStringDataArrays().push_back(sda);
  TEST_EQUAL(pg.getStringDataArrayByName("str_da").getName(), "str_da")
  TEST_EXCEPTION(Exception::ElementNotFound, pg.getStringDataArrayByName("missing_str"))

  // Float
  ProteinIdentification::ProteinGroup::FloatDataArray fda;
  fda.setName("float_da");
  pg.getFloatDataArrays().push_back(fda);
  TEST_EQUAL(pg.getFloatDataArrayByName("float_da").getName(), "float_da")
  TEST_EXCEPTION(Exception::ElementNotFound, pg.getFloatDataArrayByName("missing_float"))

  // const overloads should throw as well
  const ProteinIdentification::ProteinGroup& cpg = pg;
  TEST_EXCEPTION(Exception::ElementNotFound, cpg.getIntegerDataArrayByName("missing_int"))
  TEST_EXCEPTION(Exception::ElementNotFound, cpg.getStringDataArrayByName("missing_str"))
  TEST_EXCEPTION(Exception::ElementNotFound, cpg.getFloatDataArrayByName("missing_float"))
}
END_SECTION

START_SECTION(([EXTRA] computeCoverage(const ConsensusMap&, bool) and computeModifications(const ConsensusMap&, ...) with identification data))
{
  // A consensus map with an identification on a feature and an unassigned one: as with its peptide identifications
  ProteinIdentification run;
  run.setIdentifier("run");
  ProteinHit protein;
  protein.setAccession("P1");
  protein.setSequence("MKQSTIALALLPLLFTPVTKARTPEMPVLENRAAQGDITAPGGARRLTGDQTAALRDSLS");
  run.insertHit(protein);
  const auto peptide = [](const std::string& sequence, Int start, Int end) {
    PeptideHit hit(1.0, 1, 2, AASequence::fromString(sequence));
    hit.addPeptideEvidence(PeptideEvidence("P1", start, end, PeptideEvidence::UNKNOWN_AA, PeptideEvidence::UNKNOWN_AA));
    PeptideIdentification id;
    id.setIdentifier("run");
    id.setScoreType("score");
    id.insertHit(hit);
    return id;
  };
  MapPeptideIdentifications ids;
  ids.proteins = {run};
  ids.features[{0}].push_back(peptide("M(Oxidation)KQSTIALALLPLLFTPVTK", 0, 19));
  ids.unassigned.push_back(peptide("TPEMPVLENR", 22, 31));
  ConsensusMap native;
  native.resize(1);
  IdentificationDataConverter::importMapIdentifications(native, ids);

  for (bool use_unassigned : {true, false})
  {
    PeptideIdentificationList peptides = ids.features[{0}];
    if (use_unassigned) peptides.push_back(ids.unassigned[0]);
    ProteinIdentification from_legacy = run, from_native = run;
    from_legacy.computeCoverage(peptides);
    from_native.computeCoverage(native, use_unassigned);
    TEST_REAL_SIMILAR(from_native.getHits()[0].getCoverage(), from_legacy.getHits()[0].getCoverage())
    from_legacy.computeModifications(peptides, StringList());
    from_native.computeModifications(native, StringList(), use_unassigned);
    TEST_EQUAL(from_native.getHits()[0].getModifications() == from_legacy.getHits()[0].getModifications(), true)
  }
  ProteinIdentification covered = run;
  covered.computeCoverage(native, true);
  TEST_REAL_SIMILAR(covered.getHits()[0].getCoverage(), 100.0 * 30 / 60)
  covered.computeModifications(native, StringList(), true);
  TEST_EQUAL(covered.getHits()[0].getModifications().size(), 1)
}
END_SECTION

START_SECTION((void setPrimaryMSRunPath(const StringList& s, bool raw = false)))
{
  ProteinIdentification run;
  run.setPrimaryMSRunPath(StringList({"a.mzML", "b.mzML"}));
  StringList files;
  run.getPrimaryMSRunPath(files);
  TEST_EQUAL(files == StringList({"a.mzML", "b.mzML"}), true)
  // an empty list names no files and is not stored
  run.setPrimaryMSRunPath(StringList());
  TEST_EQUAL(run.metaValueExists("spectra_data"), false)
  run.setPrimaryMSRunPath(StringList({"a.raw"}), true);
  run.setPrimaryMSRunPath(StringList(), true);
  TEST_EQUAL(run.metaValueExists("spectra_data_raw"), false)
  ProteinIdentification without_files;
  without_files.setPrimaryMSRunPath(StringList());
  TEST_EQUAL(without_files.metaValueExists("spectra_data"), false)
}
END_SECTION

START_SECTION((void setPrimaryMSRunPath(const StringList& s, MSExperiment& e)))
{
  // The mzML's own recorded primary run (its sourceFile) must be preferred over
  // the caller's fallback list when that run is actually present on disk and
  // names the same file as the fallback.
  std::string tmp;
  NEW_TMP_FILE_EXT(tmp, ".mzML");
  { std::ofstream os(tmp.c_str()); os << "dummy mzML content"; }
  const std::string abs_path = File::absolutePath(tmp);
  const std::string dir = File::path(abs_path);
  const std::string filename = File::basename(abs_path);

  SourceFile sf;
  sf.setPathToFile(File::toFileURI(dir));
  sf.setNameOfFile(filename);
  MSExperiment exp;
  exp.setSourceFiles(std::vector<SourceFile>{sf});

  // the fallback must name the same file as the recorded run for it to be preferred
  ProteinIdentification pi2;
  pi2.setPrimaryMSRunPath(StringList({filename}), exp);
  StringList result;
  pi2.getPrimaryMSRunPath(result);
  TEST_EQUAL(result.size(), 1)
  TEST_EQUAL(result.size() > 0 && result[0] == abs_path, true)

  // if the recorded run does not exist on disk, the fallback is used, as before
  SourceFile missing_sf;
  missing_sf.setPathToFile(File::toFileURI(dir));
  missing_sf.setNameOfFile("does_not_exist.mzML");
  MSExperiment exp_missing;
  exp_missing.setSourceFiles(std::vector<SourceFile>{missing_sf});

  ProteinIdentification pi3;
  pi3.setPrimaryMSRunPath(StringList({"fallback.mzML"}), exp_missing);
  StringList result_missing;
  pi3.getPrimaryMSRunPath(result_missing);
  TEST_EQUAL(result_missing == StringList({"fallback.mzML"}), true)

  // if the recorded run exists but names a different file than the fallback,
  // the fallback is kept -- tools that match runs by name (e.g. IDMapper)
  // must keep seeing the name they already expect, not an unrelated one
  ProteinIdentification pi4;
  pi4.setPrimaryMSRunPath(StringList({"other_name.mzML"}), exp);
  StringList result_other_name;
  pi4.getPrimaryMSRunPath(result_other_name);
  TEST_EQUAL(result_other_name == StringList({"other_name.mzML"}), true)
}
END_SECTION

START_SECTION((void addPrimaryMSRunPath(const StringList& s, bool raw = false)))
{
  ProteinIdentification run;
  run.addPrimaryMSRunPath(StringList());
  TEST_EQUAL(run.metaValueExists("spectra_data"), false)
  run.addPrimaryMSRunPath(StringList({"a.mzML"}));
  run.addPrimaryMSRunPath(StringList());
  run.addPrimaryMSRunPath("b.mzML");
  TEST_EQUAL(run.nrPrimaryMSRunPaths(), 2)
}
END_SECTION

START_SECTION((void removeEmptyPrimaryMSRunPaths()))
{
  ProteinIdentification run;
  run.setMetaValue("spectra_data", StringList());
  run.setMetaValue("spectra_data_raw", StringList());
  run.removeEmptyPrimaryMSRunPaths();
  TEST_EQUAL(run.metaValueExists("spectra_data"), false)
  TEST_EQUAL(run.metaValueExists("spectra_data_raw"), false)
  // lists that name files stay
  run.setPrimaryMSRunPath(StringList({"a.mzML"}));
  run.setPrimaryMSRunPath(StringList({"a.raw"}), true);
  run.removeEmptyPrimaryMSRunPaths();
  TEST_EQUAL(run.nrPrimaryMSRunPaths(), 1)
  TEST_EQUAL(run.nrPrimaryMSRunPaths(true), 1)
}
END_SECTION

END_TEST
