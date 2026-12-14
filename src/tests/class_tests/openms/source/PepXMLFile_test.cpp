// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow, Hendrik Weisser $
// $Authors: Chris Bielow, Hendrik Weisser $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/TestFileValidation.h>
#include <OpenMS/test_config.h>

///////////////////////////
#include <OpenMS/FORMAT/PepXMLFile.h>
#include <OpenMS/FORMAT/IdXMLFile.h> //ONLY used for checking if pepxml transformation produced a reusable id file
///////////////////////////

#include <OpenMS/KERNEL/MSSpectrum.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/CONCEPT/FuzzyStringComparator.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/FORMAT/MzMLFile.h>
#include <OpenMS/DATASTRUCTURES/ListUtilsIO.h>

using namespace OpenMS;
using namespace std;

START_TEST(PepXMLFile, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

PepXMLFile * ptr = nullptr;
PepXMLFile* nullPointer = nullptr;
PepXMLFile file;
START_SECTION(PepXMLFile())
ptr = new PepXMLFile();
TEST_NOT_EQUAL(ptr, nullPointer)
END_SECTION

START_SECTION(~PepXMLFile())
delete ptr;
END_SECTION

START_SECTION(void load(const std::string& filename, std::vector<ProteinIdentification>& proteins, PeptideIdentificationList& peptides) - case-insensitive sample enzyme lookup)
{
  vector<ProteinIdentification> proteins;
  PeptideIdentificationList peptides;
  const std::string filename = OPENMS_GET_TEST_DATA_PATH("PepXMLFile_test_case_insensitive_enzyme.pepXML");
  file.load(filename, proteins, peptides);
  TEST_EQUAL(proteins.size(), 1);
  TEST_EQUAL(proteins[0].getSearchParameters().digestion_enzyme.getName(), "Trypsin");
}
END_SECTION

START_SECTION(void load(const std::string& filename, std::vector<ProteinIdentification>& proteins, PeptideIdentificationList& peptides) - missing optional no_cut)
{
  vector<ProteinIdentification> proteins;
  PeptideIdentificationList peptides;
  const std::string filename = OPENMS_GET_TEST_DATA_PATH("PepXMLFile_test_missing_no_cut.pepXML");
  file.load(filename, proteins, peptides);
  TEST_EQUAL(proteins.size(), 1);
  TEST_FALSE(peptides.empty());
  TEST_EQUAL(proteins[0].getSearchParameters().digestion_enzyme.getName(), "unknown_enzyme");
  TEST_TRUE(proteins[0].getSearchParameters().digestion_enzyme.getRegEx().empty());
}
END_SECTION

START_SECTION(void load(const std::string& filename, std::vector<ProteinIdentification>& proteins, PeptideIdentificationList& peptides) - missing optional no_cut with nonempty cut)
{
  vector<ProteinIdentification> proteins;
  PeptideIdentificationList peptides;
  const std::string filename = OPENMS_GET_TEST_DATA_PATH("PepXMLFile_test_missing_no_cut_nonempty_cut.pepXML");
  file.load(filename, proteins, peptides);
  TEST_EQUAL(proteins.size(), 1);
  TEST_FALSE(peptides.empty());
  TEST_EQUAL(proteins[0].getSearchParameters().digestion_enzyme.getName(), "user-defined,unknown_enzyme,KR,,C");
  TEST_STRING_EQUAL(proteins[0].getSearchParameters().digestion_enzyme.getRegEx(), "(?<=[KRX])"); // see #10569
}
END_SECTION

START_SECTION(void load(const std::string& filename, std::vector<ProteinIdentification>& proteins, PeptideIdentificationList& peptides) - does not carry digestion enzyme into next run)
{
  vector<ProteinIdentification> proteins;
  PeptideIdentificationList peptides;
  const std::string filename = OPENMS_GET_TEST_DATA_PATH("PepXMLFile_test_run_enzyme_reset.pepXML");
  file.load(filename, proteins, peptides);
  TEST_EQUAL(proteins.size(), 2);
  TEST_EQUAL(proteins[0].getSearchParameters().digestion_enzyme.getName(), "user-defined,unknown_enzyme,KR,,C");
  TEST_NOT_EQUAL(proteins[1].getSearchParameters().digestion_enzyme.getName(), "user-defined,unknown_enzyme,KR,,C");
}
END_SECTION

START_SECTION(void load(const std::string& filename, std::vector<ProteinIdentification>& proteins, PeptideIdentificationList& peptides, const std::string& experiment_name, SpectrumMetaDataLookup& lookup))
{
  vector<ProteinIdentification> proteins;
  PeptideIdentificationList peptides;
  std::string pep_file = OPENMS_GET_TEST_DATA_PATH("PepXMLFile_test.pepxml");
  std::string mz_file = OPENMS_GET_TEST_DATA_PATH("PepXMLFile_test.mzML");
  std::string exp_name = "PepXMLFile_test";
  PeakMap experiment;
  MzMLFile().load(mz_file, experiment);
  SpectrumMetaDataLookup lookup;
  lookup.readSpectra(experiment.getSpectra());
  file.load(pep_file, proteins, peptides, exp_name, lookup);
  TEST_EQUAL(peptides.size(), 18);
  TEST_EQUAL(proteins.size(), 2);
  PeptideIdentification first = peptides[0];
  TEST_REAL_SIMILAR(first.getRT(), 1.3653);
  TEST_REAL_SIMILAR(first.getMZ(), 538.605);
  // more checks below
}

END_SECTION

START_SECTION(void load(const std::string& filename, std::vector<ProteinIdentification>& proteins, PeptideIdentificationList& peptides, const std::string& experiment_name = ""))
{
  vector<ProteinIdentification> proteins;
  PeptideIdentificationList peptides;
  // file contains results from two search runs:
  std::string filename = OPENMS_GET_TEST_DATA_PATH("PepXMLFile_test.pepxml");
  std::string exp_name = "PepXMLFile_test";
  file.load(filename, proteins, peptides, exp_name);

  // peptide IDs:
  TEST_EQUAL(peptides.size(), 18);
  PeptideIdentification first = peptides.front(), last = peptides.back();

  bool accu_result = true;   // to avoid spamming TEST_EQUAL's in the "for" loop
  for (Size i = 1; i < 9; ++i) // should be the same for all peptides from the first search run:
  {
    accu_result &= (first.getIdentifier() == peptides[i].getIdentifier());
    accu_result &= (first.getScoreType() == peptides[i].getScoreType());
    accu_result &= (first.isHigherScoreBetter() ==
                    peptides[i].isHigherScoreBetter());
    accu_result &= (first.getSignificanceThreshold() ==
                    peptides[i].getSignificanceThreshold());
  }
  TEST_EQUAL(accu_result, true);

  TEST_REAL_SIMILAR(first.getRT(), 1.3653); // RT of MS2 spectrum
  TEST_REAL_SIMILAR(first.getMZ(), 538.605); // recomputed
  TEST_EQUAL(first.getHits().size(), 1);
  PeptideHit pep_hit = first.getHits()[0];
  TEST_EQUAL(pep_hit.getSequence().toString(), ".(Glu->pyro-Glu)ELNKEMAAEKAKAAAG");
  TEST_EQUAL(pep_hit.getSequence().toUnmodifiedString(), "ELNKEMAAEKAKAAAG");
  TEST_EQUAL(pep_hit.getRank(), 0);

  // no use checking score, because implementation may still change
  TEST_EQUAL(pep_hit.getCharge(), 3);
  vector<PeptideEvidence> pes = pep_hit.getPeptideEvidences();
  TEST_EQUAL(pes.size(), 3);
  TEST_EQUAL(pes[0].getProteinAccession(), "ddb000449223");
  TEST_EQUAL(pes[0].getAABefore(), 'R');
  TEST_EQUAL(pes[0].getAAAfter(), 'E');

  TEST_EQUAL(first.getHits()[0].getSequence().isModified(), true);
  TEST_EQUAL(first.getHits()[0].getSequence().hasNTerminalModification(), true);
  TEST_EQUAL(first.getHits()[0].getSequence().hasCTerminalModification(), false);

  TEST_EQUAL(peptides[1].getHits()[0].getSequence().isModified(), true);
  TEST_EQUAL(peptides[1].getHits()[0].getSequence().hasNTerminalModification(), true);
  TEST_EQUAL(peptides[1].getHits()[0].getSequence().hasCTerminalModification(), false);

  TEST_EQUAL(peptides[5].getHits()[0].getSequence().isModified(), true);
  TEST_EQUAL(peptides[5].getHits()[0].getSequence().hasNTerminalModification(), false);
  TEST_EQUAL(peptides[5].getHits()[0].getSequence().hasCTerminalModification(), false);

  // cursory check of a peptide ID from the second search run:
  pep_hit = last.getHits()[0];
  TEST_EQUAL(pep_hit.getSequence().toString(), "EISPDTTLLDLQNNDISELR");

  // protein ID:
  TEST_EQUAL(proteins.size(), 2);
  TEST_EQUAL(proteins[0].getIdentifier(), first.getIdentifier());
  TEST_EQUAL(proteins[1].getIdentifier(), last.getIdentifier());
  TEST_NOT_EQUAL(proteins[0].getIdentifier(), "");
  TEST_NOT_EQUAL(proteins[1].getIdentifier(), "");
  TEST_NOT_EQUAL(proteins[0].getIdentifier(), proteins[1].getIdentifier());
  TEST_EQUAL(proteins[0].getSearchEngine(), "X! Tandem (k-score)");
  TEST_EQUAL(proteins[1].getSearchEngine(), "SEQUEST");

  vector<ProteinHit> prot_hits = proteins[0].getHits();
  TEST_EQUAL(prot_hits.size(), 20);
  StringList accessions_string;
  for (std::vector<ProteinHit>::iterator it = prot_hits.begin();
       it != prot_hits.end(); ++it)
  {
    accessions_string << it->getAccession();
  }
  // check a sample of the IDs that should be present:
  TEST_EQUAL(ListUtils::contains(accessions_string, "ddb000449223"), true);
  TEST_EQUAL(ListUtils::contains(accessions_string, "ddb000626346"), true);
  TEST_EQUAL(ListUtils::contains(accessions_string, "rev000409159"), true);

  // search parameters:
  ProteinIdentification::SearchParameters params = proteins[0].getSearchParameters();
  TEST_EQUAL(params.db, "./current.fasta");
  TEST_EQUAL(params.mass_type, ProteinIdentification::PeakMassType::MONOISOTOPIC);
  TEST_EQUAL(params.digestion_enzyme.getName(), "Trypsin");

  vector<std::string> fix_mods(params.fixed_modifications), var_mods(params.variable_modifications);
  TEST_EQUAL(fix_mods.size(), 1)
  TEST_EQUAL(var_mods.size(), 12)

  TEST_EQUAL(var_mods[0], "Ammonia-loss (N-term C)")
  TEST_EQUAL(var_mods[1], "Glu->pyro-Glu (N-term E)")
  TEST_EQUAL(var_mods[2], "Oxidation (M)")
  TEST_EQUAL(var_mods[3], "Gln->pyro-Glu (N-term Q)")

  TEST_EQUAL(var_mods[4], "M[+1.0]")
  TEST_EQUAL(var_mods[5], ".n[+2.0]")
  TEST_EQUAL(var_mods[6], ".c[+2.0]")
  TEST_EQUAL(var_mods[7], ".n[+2.5]")
  TEST_EQUAL(var_mods[8], ".n[+2.5]")
  TEST_EQUAL(var_mods[9], ".n[-2.5]")
  TEST_EQUAL(var_mods[10], ".n[+2.5]")
  TEST_EQUAL(var_mods[11], ".c[+3.4]")

  /* TODO Probably would be nicer to have the following as fullID for readability
   *  (with the other notation you can't see if it has AA restrictions or if it is protein term)
   *  Actually, I am not sure if you get problems, when you later search by fullID and
   *  erroneously find the another modification with different AA specificity!
   *  We could still use the above notation when writing it to a sequence in
   *  bracket notation
  TEST_EQUAL(var_mods[4], "+1 (M)")
  TEST_EQUAL(var_mods[5], "+2 (N-term M)")
  TEST_EQUAL(var_mods[6], "+2 (Protein C-term L)")
  TEST_EQUAL(var_mods[7], "+2.5 (N-term)")
  TEST_EQUAL(var_mods[8], "+2.5 (Protein N-term)")
  TEST_EQUAL(var_mods[9], "-2.5 (N-term)")
  TEST_EQUAL(var_mods[10], "+2.5 (Protein N-term)")
  TEST_EQUAL(var_mods[11], "+3.4 (Protein C-term)")
   */

  // wrong "experiment_name" produces an exception:
  TEST_EXCEPTION(Exception::ParseError, file.load(filename, proteins, peptides, "abcxyz"));

  // throw an exception if the pepXML file does not exist:
  TEST_EXCEPTION(Exception::FileNotFound, file.load("this_file_does_not_exist_but_should_be_a_pepXML_file.pepXML", proteins, peptides, exp_name));
}
END_SECTION

START_SECTION([EXTRA] void load(const std::string& filename, std::vector<ProteinIdentification>& proteins, PeptideIdentificationList& peptides, const std::string& experiment_name = ""))
{
  vector<ProteinIdentification> proteins;
  PeptideIdentificationList peptides;
  // file contains results from two search runs:
  std::string filename = OPENMS_GET_TEST_DATA_PATH("PepXMLFile_test_extended.pepxml");
  std::string exp_name = "PepXMLFile_test";
  file.keepNativeSpectrumName(true);
  file.load(filename, proteins, peptides, exp_name);

  // peptide IDs:
  TEST_EQUAL(peptides.size(), 2);
  PeptideIdentification first = peptides.front(), last = peptides.back();

  TEST_EQUAL(first.getRT(), 1.3653);   // RT of MS2 spectrum
  TEST_REAL_SIMILAR(first.getMZ(), 538.605);   // recomputed
  TEST_EQUAL(first.getHits().size(), 1);

  TEST_EQUAL(last.getRT(), 488.652);   // RT of MS2 spectrum
  TEST_REAL_SIMILAR(last.getMZ(), 585.3166250319);   // recomputed
  TEST_EQUAL(last.getHits().size(), 1);
  TEST_EQUAL(last.metaValueExists("swath_assay"), true);
  TEST_EQUAL(last.metaValueExists("status"), true);
  TEST_EQUAL(last.metaValueExists("pepxml_spectrum_name"), true);
  TEST_EQUAL(last.getExperimentLabel().empty(), false);

  TEST_EQUAL(last.getMetaValue("swath_assay"), "EIVLTQSPGTL2:9");
  TEST_EQUAL(last.getMetaValue("status"), "target");
  TEST_EQUAL(last.getMetaValue("pepxml_spectrum_name"), "hroest_K120718_SM_OGE10_010_IDA.02552.02552.2");
  TEST_EQUAL(last.getExperimentLabel(), "urine");

  PeptideHit pep_hit = last.getHits()[0];
  TEST_EQUAL(pep_hit.getSequence().toString(), "VVITAPGGNDVK");
  TEST_EQUAL(pep_hit.getSequence().toUnmodifiedString(), "VVITAPGGNDVK");
  TEST_EQUAL(pep_hit.getRank(), 0);
  TEST_EQUAL(pep_hit.getCharge(), 2);

  // check the analysis scores
  TEST_EQUAL(pep_hit.getAnalysisResults().size(), 2);

  PeptideHit::PepXMLAnalysisResult a = pep_hit.getAnalysisResults()[0];
  TEST_EQUAL(a.score_type, "peptideprophet");
  TEST_REAL_SIMILAR(a.main_score, 0.0660);

  TEST_EQUAL(a.sub_scores.find("fval") != a.sub_scores.end(), true);
  TEST_EQUAL(a.sub_scores.find("ntt") != a.sub_scores.end(), true);
  TEST_EQUAL(a.sub_scores.find("empir_irt") != a.sub_scores.end(), true);
  TEST_EQUAL(a.sub_scores.find("swath_window") != a.sub_scores.end(), true);

  TEST_REAL_SIMILAR(a.sub_scores.find("fval")->second, 0.7114);
  TEST_REAL_SIMILAR(a.sub_scores.find("ntt")->second, 2);
  TEST_REAL_SIMILAR(a.sub_scores.find("empir_irt")->second, 79.79);
  TEST_REAL_SIMILAR(a.sub_scores.find("swath_window")->second, 9);

  // <analysis_result analysis="peptideprophet">
  //   <peptideprophet_result probability="0.0660" all_ntt_prob="(0.0000,0.0000,0.0660)">
  //     <search_score_summary>
  //       <parameter name="fval" value="0.7114"/>
  //       <parameter name="ntt" value="2"/>
  //       <parameter name="nmc" value="0"/>
  //       <parameter name="massd" value="-0.027"/>
  //       <parameter name="isomassd" value="0"/>

  //       <parameter name="empir_irt" value="79.79"/>
  //       <parameter name="empir_irt_bin" value="53"/>
  //       <parameter name="swath_window" value="9"/>
  //       <parameter name="alt_swath" value="-1"/>

  //     </search_score_summary>
  //   </peptideprophet_result>
  // </analysis_result>

  // <analysis_result analysis="interprophet">
  //   <interprophet_result probability="0.93814" all_ntt_prob="(0,0,0.93814)">
  //     <search_score_summary>
  //       <parameter name="nss" value="0"/>
  //       <parameter name="nrs" value="10.2137"/>
  //       <parameter name="nse" value="0"/>
  //       <parameter name="nsi" value="0.9793"/>
  //       <parameter name="nsm" value="0"/>
  //     </search_score_summary>
  //   </interprophet_result>
  // </analysis_result>

  a = pep_hit.getAnalysisResults()[1];
  TEST_EQUAL(a.score_type, "interprophet");
  TEST_REAL_SIMILAR(a.main_score, 0.93814);

  TEST_EQUAL(a.sub_scores.find("fval") == a.sub_scores.end(), true);
  TEST_EQUAL(a.sub_scores.find("nss") != a.sub_scores.end(), true);
  TEST_REAL_SIMILAR(a.sub_scores.find("nrs")->second, 10.2137);

  // wrong "experiment_name" produces an exception:
  TEST_EXCEPTION(Exception::ParseError, file.load(filename, proteins, peptides, "abcxyz"));

  // throw an exception if the pepXML file does not exist:
  TEST_EXCEPTION(Exception::FileNotFound, file.load("this_file_does_not_exist_but_should_be_a_pepXML_file.pepXML", proteins, peptides, exp_name));
}
END_SECTION

START_SECTION([EXTRA] void load(const std::string& filename, std::vector<ProteinIdentification>& proteins, PeptideIdentificationList& peptides, const std::string& experiment_name = "") - matching of experiment names)
{
  // runs "c:/tpp/data/light/run1", "c:/tpp/data/heavy/run1" and "c:/tpp/data/light/prerun1" with one PSM each
  // (the TPP writes '/' in "base_name" also on Windows, see issue #3502)
  std::string filename = OPENMS_GET_TEST_DATA_PATH("PepXMLFile_test_base_names.pepxml");
  vector<ProteinIdentification> proteins;
  PeptideIdentificationList peptides;
  // sequence of the PSM loaded for 'experiment_name', empty unless exactly one run and PSM were loaded
  auto loadedSequence = [&](const std::string& experiment_name)
  {
    PepXMLFile().load(filename, proteins, peptides, experiment_name);
    if (proteins.size() != 1 || peptides.size() != 1) return std::string();
    return peptides[0].getHits()[0].getSequence().toString();
  };
  // message of the Exception::ParseError that loading 'experiment_name' throws, empty if it loads
  auto parseErrorMessage = [&](const std::string& experiment_name)
  {
    try
    {
      PepXMLFile().load(filename, proteins, peptides, experiment_name);
    }
    catch (const Exception::ParseError& e)
    {
      return std::string(e.what());
    }
    return std::string();
  };

  // path separators do not matter, e.g. for a native Windows path of the spectra file:
  TEST_EQUAL(loadedSequence("c:\\tpp\\data\\light\\run1.mzML"), "PEPTIDEK")
  TEST_EQUAL(loadedSequence("c:/tpp/data/light/run1"), "PEPTIDEK")
  TEST_EQUAL(loadedSequence("heavy\\run1.mzML"), "SAMPLEK")
  TEST_EQUAL(loadedSequence("light/run1"), "PEPTIDEK")
  TEST_EQUAL(loadedSequence("prerun1.mzML"), "TESTK")

  // only whole path components match: "un1" selects no run, and the error lists the runs:
  std::string message = parseErrorMessage("un1");
  TEST_EQUAL(StringUtils::hasSubstring(message, "Found no experiment with name 'un1'"), true)
  TEST_EQUAL(StringUtils::hasSubstring(message, "'c:/tpp/data/light/run1', 'c:/tpp/data/heavy/run1', 'c:/tpp/data/light/prerun1'"), true)
  // an absolute path has to match the whole "base_name":
  TEST_EQUAL(StringUtils::hasSubstring(parseErrorMessage("/data/light/run1"), "Found no experiment with name"), true)
  // "run1" matches runs of two different spectra files (but not "prerun1"), which are not merged:
  message = parseErrorMessage("run1.mzML");
  TEST_EQUAL(StringUtils::hasSubstring(message, "matches runs with different 'base_name's: 'c:/tpp/data/light/run1', 'c:/tpp/data/heavy/run1'. "), true)

  // no experiment name: all runs
  PepXMLFile().load(filename, proteins, peptides);
  TEST_EQUAL(proteins.size(), 3)
  TEST_EQUAL(peptides.size(), 3)

  // loading again after an error starts from scratch:
  PepXMLFile reused;
  TEST_EXCEPTION(Exception::ParseError, reused.load(filename, proteins, peptides, "run1"))
  reused.load(filename, proteins, peptides, "heavy/run1");
  TEST_EQUAL(peptides.size(), 1)
  TEST_EQUAL(peptides[0].getHits()[0].getSequence().toString(), "SAMPLEK")
}
END_SECTION

START_SECTION(void store(const std::string& filename, std::vector<ProteinIdentification>& protein_ids, PeptideIdentificationList& peptide_ids, const std::string& mz_file = "", const std::string& mz_name = "", bool peptideprophet_analyzed = false))
{
  vector<ProteinIdentification> proteins;
  PeptideIdentificationList peptides;
  std::string filename = OPENMS_GET_TEST_DATA_PATH("PepXMLFile_test_store.pepxml");
  PepXMLFile().load(filename, proteins, peptides);

  // Test PeptideProphet-analyzed pepxml.
  std::string cm_file_out;
  NEW_TMP_FILE(cm_file_out);
  PepXMLFile().store(cm_file_out, proteins, peptides, "", "test", true);

  FuzzyStringComparator fsc;
  fsc.setAcceptableAbsolute(1e-7);
  fsc.setAcceptableRelative(1.0 + 1e-7);
  // fsc.setWhitelist (ListUtils::create<std::string>("base_name, local_path, <spectrum_query "));
  std::string filename_out = OPENMS_GET_TEST_DATA_PATH("PepXMLFile_test_out.pepxml");
  TEST_EQUAL(fsc.compareFiles(cm_file_out.c_str(), filename_out.c_str()), true)

  // Test raw_pepxml storage.
  std::string cm_file_out_1;
  NEW_TMP_FILE(cm_file_out_1);
  PepXMLFile().store(cm_file_out_1, proteins, peptides, "", "test", false);

  FuzzyStringComparator fsc_1;
  fsc_1.setAcceptableAbsolute(1e-7);
  fsc_1.setAcceptableRelative(1.0 + 1e-7);
  // fsc_1.setWhitelist(ListUtils::create<std::string>("base_name, local_path, <spectrum_query "));
  std::string filename_out_1 = OPENMS_GET_TEST_DATA_PATH("PepXMLFile_test_out_1.pepxml");
  TEST_EQUAL(fsc_1.compareFiles(cm_file_out_1.c_str(), filename_out_1.c_str()), true)
}
END_SECTION

START_SECTION([EXTRA] void store(const std::string& filename, std::vector<ProteinIdentification>& protein_ids, PeptideIdentificationList& peptide_ids, const std::string& mz_file = "", const std::string& mz_name = "", bool peptideprophet_analyzed = false))
{
  {  
    vector<ProteinIdentification> proteins;
    PeptideIdentificationList peptides;
    // file contains results from two search runs:
    std::string filename = OPENMS_GET_TEST_DATA_PATH("PepXMLFile_test_extended.pepxml");
    std::string exp_name = "PepXMLFile_test";
    PepXMLFile file;
    file.keepNativeSpectrumName(true);
    file.load(filename, proteins, peptides, exp_name);

    TEST_EQUAL(peptides.size(), 2);
    PeptideIdentification first = peptides.front(), last = peptides.back();
    TEST_REAL_SIMILAR(first.getMZ(), 538.605);   // recomputed
    TEST_REAL_SIMILAR(last.getMZ(), 585.3166250319);   // recomputed

    // Now try to store the file again ... 
    std::string cm_file_out;
    NEW_TMP_FILE(cm_file_out);
    file.store(cm_file_out, proteins, peptides, "", exp_name, false); // peptideprophet_analyzed = false is important!

    // And read it back in again
    vector<ProteinIdentification> proteins_new;
    PeptideIdentificationList peptides_new;
    file.load(cm_file_out, proteins_new, peptides_new, exp_name);

    TEST_EQUAL(proteins.size(), proteins_new.size())
    TEST_EQUAL(peptides.size(), peptides_new.size())

    // peptide IDs:
    TEST_EQUAL(peptides_new.size(), 2);
    first = peptides_new.front(); last = peptides_new.back();

    TEST_EQUAL(first.getRT(), 1.3653);   // RT of MS2 spectrum
    TEST_REAL_SIMILAR(first.getMZ(), 538.6159248633);   // recomputed
    TEST_EQUAL(first.getHits().size(), 1);

    TEST_EQUAL(last.getRT(), 488.652);   // RT of MS2 spectrum
    TEST_REAL_SIMILAR(last.getMZ(), 585.3304219355);   // recomputed
    TEST_EQUAL(last.getHits().size(), 1);
    PeptideHit pep_hit = last.getHits()[0];
    TEST_EQUAL(pep_hit.getSequence().toString(), "VVITAPGGNDVK");
    TEST_EQUAL(pep_hit.getSequence().toUnmodifiedString(), "VVITAPGGNDVK");
    TEST_EQUAL(pep_hit.getRank(), 0);
    TEST_EQUAL(pep_hit.getCharge(), 2);

    // test extra attributes (correctly read and written)
    TEST_EQUAL(last.metaValueExists("swath_assay"), true);
    TEST_EQUAL(last.metaValueExists("status"), true);
    TEST_EQUAL(last.metaValueExists("pepxml_spectrum_name"), true);
    TEST_EQUAL(last.getExperimentLabel().empty(), false);

    TEST_EQUAL(last.getMetaValue("swath_assay"), "EIVLTQSPGTL2:9");
    TEST_EQUAL(last.getMetaValue("status"), "target");
    TEST_EQUAL(last.getMetaValue("pepxml_spectrum_name"), "hroest_K120718_SM_OGE10_010_IDA.02552.02552.22");
    TEST_EQUAL(last.getMetaValue("pepxml_spectrum_name") == "hroest_K120718_SM_OGE10_010_IDA.02552.02552.22", true);
    TEST_EQUAL(last.getExperimentLabel(), "urine");

    // check the analysis scores
    TEST_EQUAL(pep_hit.getAnalysisResults().size(), 2);

    PeptideHit::PepXMLAnalysisResult a = pep_hit.getAnalysisResults()[0];
    TEST_EQUAL(a.score_type, "peptideprophet");
    TEST_REAL_SIMILAR(a.main_score, 0.0660);

    TEST_EQUAL(a.sub_scores.find("fval") != a.sub_scores.end(), true);
    TEST_EQUAL(a.sub_scores.find("ntt") != a.sub_scores.end(), true);
    TEST_EQUAL(a.sub_scores.find("empir_irt") != a.sub_scores.end(), true);
    TEST_EQUAL(a.sub_scores.find("swath_window") != a.sub_scores.end(), true);

    TEST_REAL_SIMILAR(a.sub_scores.find("fval")->second, 0.7114);
    TEST_REAL_SIMILAR(a.sub_scores.find("ntt")->second, 2);
    TEST_REAL_SIMILAR(a.sub_scores.find("empir_irt")->second, 79.79);
    TEST_REAL_SIMILAR(a.sub_scores.find("swath_window")->second, 9);

  }

  // test keep native spectrum name = false
  {  
    vector<ProteinIdentification> proteins;
    PeptideIdentificationList peptides;
    std::string filename = OPENMS_GET_TEST_DATA_PATH("PepXMLFile_test_extended.pepxml");
    std::string exp_name = "PepXMLFile_test";
    PepXMLFile file;
    file.keepNativeSpectrumName(false);
    file.load(filename, proteins, peptides, exp_name);

    // Now try to store the file again ... 
    std::string cm_file_out;
    NEW_TMP_FILE(cm_file_out);
    file.store(cm_file_out, proteins, peptides, "", exp_name, false); // peptideprophet_analyzed = false is important!

    // And read it back in again
    vector<ProteinIdentification> proteins_new;
    PeptideIdentificationList peptides_new;
    file.load(cm_file_out, proteins_new, peptides_new, exp_name);

    // peptide IDs:
    PeptideIdentification last = peptides.back();

    // now this should be fales 
    TEST_EQUAL(last.getMetaValue("pepxml_spectrum_name") != "hroest_K120718_SM_OGE10_010_IDA.02552.02552.22", true);
 }
}
END_SECTION

// store PepXML with mzML file information
START_SECTION(void store(const std::string& filename, std::vector<ProteinIdentification>& protein_ids, PeptideIdentificationList& peptide_ids, const std::string& mz_file = "PepXMLFile_test.mzML", const std::string& mz_name = "", bool peptideprophet_analyzed = false))
{
  vector<ProteinIdentification> proteins;
  PeptideIdentificationList peptides;
  std::string mzML_filename = OPENMS_GET_TEST_DATA_PATH("PepXMLFile_test.mzML");
  std::string filename = OPENMS_GET_TEST_DATA_PATH("PepXMLFile_test_store.pepxml");
  PepXMLFile().load(filename, proteins, peptides);

  // Test PeptideProphet-analyzed pepxml.
  std::string cm_file_out;
  NEW_TMP_FILE(cm_file_out);
  PepXMLFile().store(cm_file_out, proteins, peptides, mzML_filename, "test", true);

  FuzzyStringComparator fsc;
  fsc.setAcceptableAbsolute(1e-7);
  fsc.setAcceptableRelative(1.0 + 1e-7);
  // fsc.setWhitelist (ListUtils::create<std::string>("base_name, local_path, <spectrum_query "));
  std::string filename_out = OPENMS_GET_TEST_DATA_PATH("PepXMLFile_test_out_mzML.pepxml");
  TEST_EQUAL(fsc.compareFiles(cm_file_out.c_str(), filename_out.c_str()), true)
}
END_SECTION

START_SECTION(void keepNativeSpectrumName(bool keep) )
{
  // tested above in the [EXTRA] store as we store / load once with
  // keepNativeSpectrumName and once without
  NOT_TESTABLE 
}
END_SECTION


START_SECTION(([EXTRA] checking pepxml transformation to reusable identifications))

  // PepXMLFile file; // shadow
  vector<ProteinIdentification> proteins, reread_proteins;
  PeptideIdentificationList peptides, reread_peptides;
  std::string filename = OPENMS_GET_TEST_DATA_PATH("PepXMLFile_test_store.pepxml");
  PepXMLFile().load(filename, proteins, peptides);

  // Test PeptideProphet-analyzed pepxml.
  std::string cm_file_out;
  NEW_TMP_FILE(cm_file_out);
  IdXMLFile().store(cm_file_out, proteins, peptides);
  IdXMLFile().load(cm_file_out, reread_proteins, reread_peptides);

  ProteinIdentification::SearchParameters params = proteins[0].getSearchParameters();
  ProteinIdentification::SearchParameters reread_params = reread_proteins[0].getSearchParameters();
  TEST_EQUAL(params.db, reread_params.db);
  TEST_EQUAL(params.mass_type, reread_params.mass_type);

  vector<std::string> fix_mods(params.fixed_modifications), var_mods(params.variable_modifications);
  vector<std::string> reread_fix_mods(reread_params.fixed_modifications), reread_var_mods(reread_params.variable_modifications);
  TEST_EQUAL(fix_mods.size(), reread_fix_mods.size())
  TEST_EQUAL(var_mods.size(), reread_var_mods.size())

  TEST_EQUAL(find(fix_mods.begin(), fix_mods.end(), reread_fix_mods[0]) != fix_mods.end(), true)
  TEST_EQUAL(find(fix_mods.begin(), fix_mods.end(), "Carbamidomethyl (C)") != fix_mods.end(), true)

  for (size_t i = 0; i < reread_var_mods.size(); ++i)
  {
    TEST_EQUAL(find(var_mods.begin(), var_mods.end(), reread_var_mods[i]) != var_mods.end(), true)
  }

END_SECTION

START_SECTION(([EXTRA] store and load X! Tandem results read from pepXML - expect scores, issue #10570))
{
  // X! Tandem results as written by IDFileConverter (from idXML; header of IDFileConverter_17_output.pepXML before fixed modifications were written as variable="N"), three PSMs:
  std::string filename = OPENMS_GET_TEST_DATA_PATH("PepXMLFile_test_xtandem.pepxml");
  vector<ProteinIdentification> proteins;
  PeptideIdentificationList peptides;
  PepXMLFile().load(filename, proteins, peptides);
  TEST_EQUAL(proteins.size(), 1)
  TEST_EQUAL(proteins[0].getSearchEngine(), "X! Tandem")
  // '<specificity cut="" .../>' carries no cleavage information:
  TEST_EQUAL(proteins[0].getSearchParameters().digestion_enzyme.getName(), "unknown_enzyme")
  ABORT_IF(peptides.size() != 3)
  // the reader keeps the expect score as hit score and as "MS:1001330", but not as "E-Value":
  TEST_EQUAL(peptides[0].getHits()[0].metaValueExists("E-Value"), false)
  TEST_REAL_SIMILAR(static_cast<double>(peptides[0].getHits()[0].getMetaValue("MS:1001330")), 0.79432823472)

  // the stored file can be read back (it used to contain '<search_score name="expect" value=""/>'):
  std::string file_out;
  NEW_TMP_FILE(file_out);
  PepXMLFile().store(file_out, proteins, peptides);
  vector<ProteinIdentification> proteins_new;
  PeptideIdentificationList peptides_new;
  PepXMLFile().load(file_out, proteins_new, peptides_new);
  ABORT_IF(proteins_new.size() != 1)
  TEST_EQUAL(proteins_new[0].getSearchParameters().digestion_enzyme.getName(), "unknown_enzyme")
  ABORT_IF(peptides_new.size() != peptides.size())
  for (Size i = 0; i < peptides.size(); ++i)
  {
    TEST_EQUAL(peptides_new[i].getScoreType(), "expect")
    TEST_EQUAL(peptides_new[i].isHigherScoreBetter(), false)
    ABORT_IF(peptides_new[i].getHits().size() != 1)
    const PeptideHit& hit = peptides[i].getHits()[0];
    const PeptideHit& hit_new = peptides_new[i].getHits()[0];
    TEST_EQUAL(hit_new.getSequence(), hit.getSequence())
    TEST_REAL_SIMILAR(hit_new.getScore(), hit.getScore())
    TEST_REAL_SIMILAR(static_cast<double>(hit_new.getMetaValue("MS:1001330")), static_cast<double>(hit.getMetaValue("MS:1001330")))
  }
  TEST_REAL_SIMILAR(peptides_new[2].getHits()[0].getScore(), 0.30199517204)

  // without any expect value (here: X! Tandem hyperscores only, "MS:1001330" empty), no (empty) expect score is written,
  // and the file can still be read:
  for (PeptideIdentification& pep : peptides)
  {
    pep.setScoreType("XTandem");
    for (PeptideHit& hit : pep.getHits())
    {
      hit.setScore(static_cast<double>(hit.getMetaValue("hyperscore")));
      hit.setMetaValue("MS:1001330", "");
    }
  }
  NEW_TMP_FILE(file_out);
  PepXMLFile().store(file_out, proteins, peptides);
  std::ifstream written(file_out);
  std::string content((std::istreambuf_iterator<char>(written)), std::istreambuf_iterator<char>());
  TEST_EQUAL(StringUtils::hasSubstring(content, "name=\"hyperscore\""), true)
  TEST_EQUAL(StringUtils::hasSubstring(content, "name=\"expect\""), false)
  PepXMLFile().load(file_out, proteins_new, peptides_new);
  TEST_EQUAL(peptides_new.size(), 3)

  // an empty "MS:1001330" does not hide the "E-Value" fallback:
  for (PeptideIdentification& pep : peptides)
  {
    for (PeptideHit& hit : pep.getHits())
    {
      hit.setMetaValue("E-Value", 0.5);
    }
  }
  NEW_TMP_FILE(file_out);
  PepXMLFile().store(file_out, proteins, peptides);
  PepXMLFile().load(file_out, proteins_new, peptides_new);
  ABORT_IF(peptides_new.size() != 3 || peptides_new[0].getHits().empty())
  TEST_EQUAL(peptides_new[0].getScoreType(), "expect")
  TEST_REAL_SIMILAR(peptides_new[0].getHits()[0].getScore(), 0.5)
}
END_SECTION

START_SECTION(([EXTRA] store and load Mascot results - expect scores survive repeated round trips, issue #10570))
{
  vector<ProteinIdentification> proteins(1);
  proteins[0].setIdentifier("Mascot_run");
  proteins[0].setSearchEngine("Mascot");
  PeptideIdentificationList peptides(1);
  peptides[0].setIdentifier("Mascot_run");
  peptides[0].setRT(100.0);
  peptides[0].setMZ(464.2347);
  peptides[0].setScoreType("Mascot");
  peptides[0].setHigherScoreBetter(true);
  PeptideHit hit(35.0, 0, 2, AASequence::fromString("PEPTIDEK"));
  PeptideEvidence evidence;
  evidence.setProteinAccession("PROT1");
  evidence.setAABefore('K');
  evidence.setAAAfter('A');
  hit.addPeptideEvidence(evidence);
  hit.setMetaValue("MS:1001172", 0.01); // Mascot:expectation value
  peptides[0].insertHit(hit);

  // store writes the engine as "MASCOT"; the reader has to recognize that to keep "MS:1001172" for the next store:
  for (Size pass = 1; pass <= 2; ++pass)
  {
    std::string file_out;
    NEW_TMP_FILE(file_out);
    PepXMLFile().store(file_out, proteins, peptides);
    PepXMLFile().load(file_out, proteins, peptides);
    TEST_EQUAL(proteins.size(), 1)
    ABORT_IF(peptides.size() != 1 || peptides[0].getHits().size() != 1)
    TEST_EQUAL(peptides[0].getScoreType(), "expect")
    const PeptideHit& hit_new = peptides[0].getHits()[0];
    TEST_EQUAL(hit_new.getSequence().toString(), "PEPTIDEK")
    TEST_REAL_SIMILAR(hit_new.getScore(), 0.01)
    TEST_EQUAL(hit_new.metaValueExists("MS:1001172"), true)
    TEST_REAL_SIMILAR(static_cast<double>(hit_new.getMetaValue("MS:1001172", 0.0)), 0.01)
  }
}
END_SECTION

START_SECTION(([EXTRA] store - fixed and variable modifications of the search parameters, issue #2096))
{
  vector<ProteinIdentification> proteins(1);
  proteins[0].setIdentifier("Mascot_run");
  proteins[0].setSearchEngine("Mascot");
  ProteinIdentification::SearchParameters params;
  params.fixed_modifications = {"Carbamidomethyl (C)", "TMT6plex (N-term)", "Amidated (C-term)"};
  params.variable_modifications = {"Oxidation (M)"};
  proteins[0].setSearchParameters(params);

  // every peptide carries the three fixed modifications; "Phospho (S)" is not part of the search parameters
  const vector<std::string> sequences = {".(TMT6plex)AC(Carbamidomethyl)DM(Oxidation)K.(Amidated)",
                                         ".(TMT6plex)PEPS(Phospho)C(Carbamidomethyl)K.(Amidated)"};
  PeptideIdentificationList peptides(sequences.size());
  for (Size i = 0; i < sequences.size(); ++i)
  {
    peptides[i].setIdentifier("Mascot_run");
    peptides[i].setRT(100.0 + i);
    peptides[i].setMZ(464.2347);
    peptides[i].setScoreType("Mascot");
    peptides[i].setHigherScoreBetter(true);
    PeptideHit hit(35.0, 0, 2, AASequence::fromString(sequences[i]));
    PeptideEvidence evidence;
    evidence.setProteinAccession("PROT1");
    evidence.setAABefore('K');
    evidence.setAAAfter('A');
    hit.addPeptideEvidence(evidence);
    hit.setMetaValue("MS:1001172", 0.01); // Mascot:expectation value
    peptides[i].insertHit(hit);
  }

  std::string file_out;
  NEW_TMP_FILE(file_out);
  PepXMLFile().store(file_out, proteins, peptides);

  // fixed modifications are written as 'variable="N"' (they used to be 'variable="Y"' like all others):
  std::ifstream written(file_out);
  const std::string content((std::istreambuf_iterator<char>(written)), std::istreambuf_iterator<char>());
  TEST_EQUAL(StringUtils::hasSubstring(content, "variable=\"N\" binary=\"N\" description=\"Carbamidomethyl (C)\""), true)
  TEST_EQUAL(StringUtils::hasSubstring(content, "variable=\"N\" description=\"TMT6plex (N-term)\""), true)
  TEST_EQUAL(StringUtils::hasSubstring(content, "variable=\"N\" description=\"Amidated (C-term)\""), true)
  // variable modifications, and modifications that the search parameters do not list, are written as 'variable="Y"':
  TEST_EQUAL(StringUtils::hasSubstring(content, "variable=\"Y\" binary=\"N\" description=\"Oxidation (M)\""), true)
  TEST_EQUAL(StringUtils::hasSubstring(content, "variable=\"Y\" binary=\"N\" description=\"Phospho (S)\""), true)

  // reading the file back tells fixed from variable modifications again, and the peptides are unchanged
  // (modifications are listed in the order of the file: residue, N-terminal and C-terminal ones)
  vector<ProteinIdentification> proteins_new;
  PeptideIdentificationList peptides_new;
  PepXMLFile().load(file_out, proteins_new, peptides_new);
  ABORT_IF(proteins_new.size() != 1)
  const ProteinIdentification::SearchParameters& params_new = proteins_new[0].getSearchParameters();
  ABORT_IF(params_new.fixed_modifications.size() != 3)
  TEST_EQUAL(params_new.fixed_modifications[0], "Carbamidomethyl (C)")
  TEST_EQUAL(params_new.fixed_modifications[1], "TMT6plex (N-term)")
  TEST_EQUAL(params_new.fixed_modifications[2], "Amidated (C-term)")
  ABORT_IF(params_new.variable_modifications.size() != 2)
  TEST_EQUAL(params_new.variable_modifications[0], "Oxidation (M)")
  TEST_EQUAL(params_new.variable_modifications[1], "Phospho (S)")
  ABORT_IF(peptides_new.size() != sequences.size())
  for (Size i = 0; i < sequences.size(); ++i)
  {
    ABORT_IF(peptides_new[i].getHits().size() != 1)
    const AASequence& seq = peptides[i].getHits()[0].getSequence();
    const AASequence& seq_new = peptides_new[i].getHits()[0].getSequence();
    TEST_EQUAL(seq_new.toUnmodifiedString(), seq.toUnmodifiedString())
    TEST_REAL_SIMILAR(seq_new.getMonoWeight(), seq.getMonoWeight())
  }

  // A lower-ranked hit with another modification on C: 'Carbamidomethyl (C)' is then not the only modification
  // of C, and LuciPHOr2 would take 'Methylthio (C)' for it if it were declared as fixed. So it is written as
  // variable, and 'Methylthio (C)' is declared, too (the modifications of all hits are, issue #10915). The
  // fixed terminal modifications, which both hits carry, stay fixed.
  PeptideIdentificationList peptides_lower_rank = peptides;
  PeptideHit lower_rank_hit = peptides[0].getHits()[0];
  lower_rank_hit.setScore(20.0);
  lower_rank_hit.setRank(1);
  lower_rank_hit.setSequence(AASequence::fromString(".(TMT6plex)AC(Methylthio)DM(Oxidation)K.(Amidated)"));
  peptides_lower_rank[0].insertHit(lower_rank_hit);
  NEW_TMP_FILE(file_out);
  PepXMLFile().store(file_out, proteins, peptides_lower_rank);
  std::ifstream written_lower_rank(file_out);
  const std::string content_lower_rank((std::istreambuf_iterator<char>(written_lower_rank)), std::istreambuf_iterator<char>());
  TEST_EQUAL(StringUtils::hasSubstring(content_lower_rank, "variable=\"Y\" binary=\"N\" description=\"Carbamidomethyl (C)\""), true)
  TEST_EQUAL(StringUtils::hasSubstring(content_lower_rank, "variable=\"Y\" binary=\"N\" description=\"Methylthio (C)\""), true)
  TEST_EQUAL(StringUtils::hasSubstring(content_lower_rank, "variable=\"N\" description=\"TMT6plex (N-term)\""), true)
  TEST_EQUAL(StringUtils::hasSubstring(content_lower_rank, "variable=\"N\" description=\"Amidated (C-term)\""), true)

  // A second search run without fixed modifications adds a peptide that carries none of them. The one
  // "search_summary" describes the hits of all runs, and a reader puts a fixed modification on every site
  // that a hit leaves unmodified. So none of the three may be written as fixed any more, and the new
  // peptide has to come back unchanged.
  proteins.push_back(proteins[0]);
  proteins[1].setIdentifier("Mascot_run_2");
  proteins[1].setSearchParameters(ProteinIdentification::SearchParameters());
  PeptideIdentification unmodified = peptides[0];
  unmodified.setIdentifier("Mascot_run_2");
  unmodified.setRT(200.0);
  unmodified.getHits()[0].setSequence(AASequence::fromString("ACDEK"));
  peptides.push_back(unmodified);

  NEW_TMP_FILE(file_out);
  PepXMLFile().store(file_out, proteins, peptides);
  std::ifstream written_runs(file_out);
  const std::string content_runs((std::istreambuf_iterator<char>(written_runs)), std::istreambuf_iterator<char>());
  TEST_EQUAL(StringUtils::hasSubstring(content_runs, "variable=\"Y\" binary=\"N\" description=\"Carbamidomethyl (C)\""), true)
  TEST_EQUAL(StringUtils::hasSubstring(content_runs, "variable=\"Y\" description=\"TMT6plex (N-term)\""), true)
  TEST_EQUAL(StringUtils::hasSubstring(content_runs, "variable=\"Y\" description=\"Amidated (C-term)\""), true)
  TEST_EQUAL(StringUtils::hasSubstring(content_runs, "variable=\"N\""), false)

  PepXMLFile().load(file_out, proteins_new, peptides_new);
  ABORT_IF(peptides_new.size() != 3)
  Size unchanged = 0; // hits that are exactly the unmodified peptide (the order of the peptides is not checked)
  for (const PeptideIdentification& pep : peptides_new)
  {
    ABORT_IF(pep.getHits().size() != 1)
    if (pep.getHits()[0].getSequence().toString() == "ACDEK")
    {
      ++unchanged;
    }
  }
  TEST_EQUAL(unchanged, 1)
}
END_SECTION

START_SECTION(([EXTRA] store and load - declarations and lookup of terminal, protein-terminal and lower-ranked modifications, issue #10915))
{
  vector<ProteinIdentification> proteins(1);
  proteins[0].setIdentifier("Mascot_run");
  proteins[0].setSearchEngine("Mascot");

  // hits in rank order, one entry per peptide identification, with the residue after the peptide in each protein it
  // maps to (']': protein C-terminus; further proteins are written as "alternative_protein")
  AASequence protein_c_term = AASequence::fromString("PEPK");
  protein_c_term.setCTerminalModification("Amidated (Protein C-term)");
  const char at_end = PeptideEvidence::C_TERMINAL_AA;
  const vector<vector<std::pair<AASequence, std::string>>> hits_per_id = {
    {{AASequence::fromString(".(Ammonia-loss)CPEPK"), "A"}},  // same mass difference as 'Gln->pyro-Glu (N-term Q)'
    {{AASequence::fromString(".(Gln->pyro-Glu)QPEPK"), "A"}},
    {{AASequence::fromString(".(Met-loss)MPEPK"), "A"}},      // 'Met-loss (Protein N-term M)'
    {{AASequence::fromString("PEPTIDEK"), std::string(1, at_end)}, {AASequence::fromString("PEPM(Oxidation)IDEK"), "A"}}, // modification of a lower-ranked hit only
    {{protein_c_term, std::string(1, at_end)}},
    {{AASequence::fromString("PEPK.(Amidated)"), std::string(1, at_end)}}, // 'Amidated (C-term)' at a protein C-terminus (see below)
    {{AASequence::fromString("PEPR.(Amidated)"), "A"}},       // 'Amidated (C-term)': same mass as 'Amidated (Protein C-term)'
    {{AASequence::fromString("SAMPLEK"), std::string("A") + at_end}}, // at the protein C-terminus in the alternative protein only
    {{AASequence::fromString("SAMPLER"), "AG"}},              // inside both proteins
    {{AASequence::fromString("SAMPLEH"), std::string("A") + PeptideEvidence::UNKNOWN_AA}}, // unknown position in the alternative protein
    {{AASequence::fromString("AC(Methylthio)DEK"), "A"}}};
  PeptideIdentificationList peptides(hits_per_id.size());
  vector<AASequence> sequences; // all hits, in the order in which they are written
  vector<std::string> next_aa;  // their residues after the peptide
  for (Size i = 0; i < hits_per_id.size(); ++i)
  {
    peptides[i].setIdentifier("Mascot_run");
    peptides[i].setRT(100.0 + i);
    peptides[i].setMZ(500.0);
    peptides[i].setScoreType("Mascot");
    peptides[i].setHigherScoreBetter(true);
    for (Size rank = 0; rank < hits_per_id[i].size(); ++rank)
    {
      PeptideHit hit(35.0 - rank, rank, 2, hits_per_id[i][rank].first);
      for (Size p = 0; p < hits_per_id[i][rank].second.size(); ++p)
      {
        PeptideEvidence evidence;
        evidence.setProteinAccession("PROT" + StringUtils::toStr(p + 1));
        evidence.setAABefore('K');
        evidence.setAAAfter(hits_per_id[i][rank].second[p]);
        hit.addPeptideEvidence(evidence);
      }
      hit.setMetaValue("MS:1001172", 0.01); // Mascot:expectation value
      peptides[i].insertHit(hit);
      sequences.push_back(hits_per_id[i][rank].first);
      next_aa.push_back(hits_per_id[i][rank].second);
    }
  }
  // what is read back: the same, except that the hits give a terminal modification only as the mass of the modified
  // terminus, so a peptide-terminal one at a protein terminus becomes the protein-terminal one with the same mass if
  // that is declared, too (load() warns about this):
  const AASequence ambiguous = AASequence::fromString("PEPK.(Amidated)");
  vector<AASequence> expected = sequences;
  for (AASequence& seq : expected)
  {
    if (seq == ambiguous) seq = protein_c_term;
  }
  // each hit is written as a "spectrum_query" of its own and read back as a peptide identification of its own
  auto readHits = [](const std::string& file)
  {
    vector<ProteinIdentification> proteins_new;
    PeptideIdentificationList peptides_new;
    PepXMLFile().load(file, proteins_new, peptides_new);
    vector<AASequence> hits;
    for (const PeptideIdentification& pep : peptides_new)
    {
      for (const PeptideHit& hit : pep.getHits())
      {
        hits.push_back(hit.getSequence());
      }
    }
    return hits;
  };
  auto readContent = [](const std::string& file)
  {
    std::ifstream in(file);
    return std::string((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
  };
  // position and length of the line in 'content' that declares modification 'name' in the "search_summary"
  auto declaration = [](const std::string& content, const std::string& name)
  {
    const Size pos = content.find("description=\"" + name + "\"");
    if (pos == std::string::npos) return std::make_pair(Size(0), Size(0));
    const Size begin = content.rfind('\n', pos) + 1;
    return std::make_pair(begin, content.find('\n', pos) + 1 - begin);
  };
  auto setFixed = [&declaration](std::string& content, const std::string& name)
  {
    const auto [begin, length] = declaration(content, name);
    std::string line = content.substr(begin, length);
    const Size pos = line.find("variable=\"Y\"");
    if (pos != std::string::npos) line.replace(pos, 12, "variable=\"N\"");
    content.replace(begin, length, line);
  };

  // protein-terminal modifications can be written (store() used to throw for them):
  std::string file_out;
  NEW_TMP_FILE(file_out);
  PepXMLFile().store(file_out, proteins, peptides);
  const std::string content = readContent(file_out);

  // terminal modifications are declared with the mass of the modified terminus (as "mod_nterm_mass"/"mod_cterm_mass"
  // of the hits), not with mass 0; protein-terminal ones with "protein_terminus"; and the modification of the
  // lower-ranked hit is declared, too:
  TEST_EQUAL(StringUtils::hasSubstring(content, "mass=\"0.0\""), false)
  TEST_EQUAL(StringUtils::hasSubstring(content, "description=\"Met-loss (Protein N-term M)\" protein_terminus=\"n\""), true)
  TEST_EQUAL(StringUtils::hasSubstring(content, "description=\"Amidated (Protein C-term)\" protein_terminus=\"c\""), true)
  TEST_EQUAL(StringUtils::hasSubstring(content, "description=\"Ammonia-loss (N-term C)\" protein_terminus=\"\""), true)
  TEST_EQUAL(StringUtils::hasSubstring(content, "description=\"Oxidation (M)\""), true)

  // reading the file back gives the same peptides (see 'expected'); in particular, of the two N-terminal modifications
  // with the same mass, each is assigned to the peptide whose N-terminal residue it fits, and of the two C-terminal
  // ones, each to the peptide whose position in the protein it fits:
  vector<AASequence> hits_new = readHits(file_out);
  ABORT_IF(hits_new.size() != expected.size())
  for (Size i = 0; i < expected.size(); ++i)
  {
    TEST_EQUAL(hits_new[i].toString(), expected[i].toString())
    TEST_EQUAL(hits_new[i] == expected[i], true) // also tells protein-terminal from other terminal modifications
  }

  // a modification that the header does not declare, but that the database knows only one of, is kept
  // (it used to be dropped when there was exactly one match):
  {
    std::string undeclared = content;
    const auto [begin, length] = declaration(undeclared, "Methylthio (C)");
    ABORT_IF(length == 0)
    undeclared.erase(begin, length);
    std::string file_undeclared;
    NEW_TMP_FILE(file_undeclared);
    std::ofstream(file_undeclared) << undeclared;
    hits_new = readHits(file_undeclared);
    ABORT_IF(hits_new.size() != expected.size())
    TEST_EQUAL(hits_new.back().toString(), "AC(Methylthio)DEK")
  }

  // terminal modifications that the header does not declare (or declares with mass="0.0", as OpenMS did before
  // issue #10915) are looked up in the database among those that fit the terminal residue, then among protein-terminal
  // ones ('Met-loss (Protein N-term M)'):
  {
    std::string undeclared = content;
    for (const std::string name : {"Ammonia-loss (N-term C)", "Gln->pyro-Glu (N-term Q)", "Met-loss (Protein N-term M)"})
    {
      const auto [begin, length] = declaration(undeclared, name);
      TEST_NOT_EQUAL(length, Size(0))
      undeclared.erase(begin, length);
    }
    std::string file_undeclared;
    NEW_TMP_FILE(file_undeclared);
    std::ofstream(file_undeclared) << undeclared;
    hits_new = readHits(file_undeclared);
    ABORT_IF(hits_new.size() != expected.size())
    for (Size i = 0; i < 3; ++i) // .(Ammonia-loss)CPEPK, .(Gln->pyro-Glu)QPEPK, .(Met-loss)MPEPK
    {
      TEST_EQUAL(hits_new[i].toString(), expected[i].toString())
      TEST_EQUAL(hits_new[i] == expected[i], true)
    }
  }

  // a terminal modification that fits no declaration or database entry of its terminal residue keeps its mass: the
  // declaration with that mass for another residue is used (here 'Gln->pyro-Glu (N-term Q)' on APEPK, after removing
  // the other declaration with that mass, 'Ammonia-loss (N-term C)'):
  {
    std::string other_residue = content;
    const auto [begin, length] = declaration(other_residue, "Ammonia-loss (N-term C)");
    ABORT_IF(length == 0)
    other_residue.erase(begin, length);
    for (Size pos = other_residue.find("QPEPK"); pos != std::string::npos; pos = other_residue.find("QPEPK", pos))
    {
      other_residue[pos] = 'A';
    }
    std::string file_other_residue;
    NEW_TMP_FILE(file_other_residue);
    std::ofstream(file_other_residue) << other_residue;
    hits_new = readHits(file_other_residue);
    ABORT_IF(hits_new.size() != expected.size())
    TEST_EQUAL(hits_new[1].toUnmodifiedString(), "APEPK")
    TEST_EQUAL(hits_new[1].hasNTerminalModification() ? hits_new[1].getNTerminalModification()->getFullId() : "", "Gln->pyro-Glu (N-term Q)")
  }

  // fixed terminal modifications (as declared by other software): one of a particular N-terminal residue is only put
  // on peptides that start with it, and a protein C-terminal one on the C-terminus of the hits without C-terminal
  // modification that are at the protein C-terminus in one of their proteins or whose position is unknown in one of
  // them (it used to be ignored):
  {
    std::string fixed = content;
    setFixed(fixed, "Gln->pyro-Glu (N-term Q)");
    setFixed(fixed, "Amidated (Protein C-term)");
    TEST_EQUAL(StringUtils::hasSubstring(fixed, "variable=\"N\" description=\"Gln->pyro-Glu (N-term Q)\""), true)
    TEST_EQUAL(StringUtils::hasSubstring(fixed, "variable=\"N\" description=\"Amidated (Protein C-term)\""), true)
    std::string file_fixed;
    NEW_TMP_FILE(file_fixed);
    std::ofstream(file_fixed) << fixed;
    hits_new = readHits(file_fixed);
    ABORT_IF(hits_new.size() != expected.size())
    const std::string terminal_or_unknown{at_end, PeptideEvidence::UNKNOWN_AA};
    for (Size i = 0; i < expected.size(); ++i)
    {
      // N-terminus as written, 'Gln->pyro-Glu (N-term Q)' only where it was (QPEPK):
      TEST_EQUAL(hits_new[i].hasNTerminalModification(), expected[i].hasNTerminalModification())
      if (expected[i].hasNTerminalModification() && hits_new[i].hasNTerminalModification())
      {
        TEST_EQUAL(hits_new[i].getNTerminalModification()->getFullId(), expected[i].getNTerminalModification()->getFullId())
      }
      // C-terminus as written, plus 'Amidated (Protein C-term)' at a protein C-terminus or an unknown position
      // (PEPTIDEK, SAMPLEK, SAMPLEH), but not inside the proteins (SAMPLER):
      const std::string expected_c_term = expected[i].hasCTerminalModification() ? expected[i].getCTerminalModification()->getFullId() :
                                          (next_aa[i].find_first_of(terminal_or_unknown) != std::string::npos ? "Amidated (Protein C-term)" : "");
      TEST_EQUAL(hits_new[i].hasCTerminalModification() ? hits_new[i].getCTerminalModification()->getFullId() : "", expected_c_term)
    }
  }

  // a fixed protein N-terminal modification is also put on hits after an 'M', which may be a removed initiator
  // methionine, but not on hits after another residue:
  {
    AASequence acetylated = AASequence::fromString("SAMPLEK");
    acetylated.setNTerminalModification("Acetyl (Protein N-term)");
    const vector<std::pair<AASequence, char>> hits_met = { // with the residue before the peptide
      {acetylated, PeptideEvidence::N_TERMINAL_AA}, {AASequence::fromString("SAMPLER"), 'M'}, {AASequence::fromString("SAMPLEH"), 'K'}};
    PeptideIdentificationList peptides_met(hits_met.size());
    for (Size i = 0; i < hits_met.size(); ++i)
    {
      peptides_met[i].setIdentifier("Mascot_run");
      peptides_met[i].setRT(100.0 + i);
      peptides_met[i].setMZ(500.0);
      peptides_met[i].setScoreType("Mascot");
      peptides_met[i].setHigherScoreBetter(true);
      PeptideHit hit(35.0, 0, 2, hits_met[i].first);
      PeptideEvidence evidence;
      evidence.setProteinAccession("PROT1");
      evidence.setAABefore(hits_met[i].second);
      evidence.setAAAfter('A');
      hit.addPeptideEvidence(evidence);
      hit.setMetaValue("MS:1001172", 0.01); // Mascot:expectation value
      peptides_met[i].insertHit(hit);
    }
    std::string file_met;
    NEW_TMP_FILE(file_met);
    PepXMLFile().store(file_met, proteins, peptides_met);
    std::string met = readContent(file_met);
    setFixed(met, "Acetyl (Protein N-term)");
    TEST_EQUAL(StringUtils::hasSubstring(met, "variable=\"N\" description=\"Acetyl (Protein N-term)\""), true)
    std::string file_met_fixed;
    NEW_TMP_FILE(file_met_fixed);
    std::ofstream(file_met_fixed) << met;
    hits_new = readHits(file_met_fixed);
    ABORT_IF(hits_new.size() != hits_met.size())
    TEST_EQUAL(hits_new[0] == acetylated, true)
    TEST_EQUAL(hits_new[1].hasNTerminalModification() ? hits_new[1].getNTerminalModification()->getFullId() : "", "Acetyl (Protein N-term)")
    TEST_EQUAL(hits_new[2].hasNTerminalModification(), false)
  }
}
END_SECTION

START_SECTION([EXTRA] void load(const std::string& filename, std::vector<ProteinIdentification>& proteins, PeptideIdentificationList& peptides, const std::string& experiment_name = "") - enzyme synonyms with uppercase letters)
{
  // "sample_enzyme" and "enzymatic_search_constraint" give the enzyme as "Glu-C", a synonym of "glutamyl endopeptidase" (#10571)
  vector<ProteinIdentification> proteins;
  PeptideIdentificationList peptides;
  PepXMLFile().load(OPENMS_GET_TEST_DATA_PATH("PepXMLFile_test_enzyme_synonym.pepxml"), proteins, peptides);
  TEST_EQUAL(proteins.size(), 1)
  TEST_EQUAL(peptides.size(), 1)
  ABORT_IF(proteins.size() != 1)
  TEST_EQUAL(proteins[0].getSearchParameters().digestion_enzyme.getName(), "glutamyl endopeptidase")
}
END_SECTION

START_SECTION([EXTRA] void load(const std::string& filename, std::vector<ProteinIdentification>& proteins, PeptideIdentificationList& peptides, const std::string& experiment_name = "") - merged spectrum queries (end_scan != start_scan))
{
  // the second spectrum_query merges scans 5 to 7: it is read with its start scan and reported as unsupported
  vector<ProteinIdentification> proteins;
  PeptideIdentificationList peptides;
  std::ostringstream errors;
  getGlobalLogError().insert(errors);
  try
  {
    PepXMLFile().load(OPENMS_GET_TEST_DATA_PATH("PepXMLFile_test_merged_scans.pepxml"), proteins, peptides);
  }
  catch (...)
  {
    getGlobalLogError().remove(errors);
    throw;
  }
  getGlobalLogError().remove(errors);
  TEST_EQUAL(peptides.size(), 2)
  ABORT_IF(peptides.size() != 2)
  TEST_EQUAL(peptides[0].getSpectrumReference(), "scan=1")
  TEST_EQUAL(peptides[1].getSpectrumReference(), "scan=5")
  const std::string msg = "Merged spectrum queries not supported";
  const Size first = errors.str().find(msg);
  TEST_EQUAL(first != std::string::npos, true)
  TEST_EQUAL(first != std::string::npos && errors.str().find(msg, first + 1) == std::string::npos, true) // not for the single-scan query
}
END_SECTION

START_SECTION([EXTRA] void load(const std::string& filename, std::vector<ProteinIdentification>& proteins, PeptideIdentificationList& peptides, const std::string& experiment_name = "") - spectrum queries without end_scan)
{
  // end_scan is only needed for the merged-query warning, so a file without it still loads
  vector<ProteinIdentification> proteins;
  PeptideIdentificationList peptides;
  PepXMLFile().load(OPENMS_GET_TEST_DATA_PATH("PepXMLFile_test_no_end_scan.pepxml"), proteins, peptides);
  TEST_EQUAL(peptides.size(), 2)
  ABORT_IF(peptides.size() != 2)
  TEST_EQUAL(peptides[0].getSpectrumReference(), "scan=1")
  TEST_EQUAL(peptides[1].getSpectrumReference(), "scan=5")
}
END_SECTION

START_SECTION([EXTRA] void load(const std::string& filename, std::vector<ProteinIdentification>& proteins, PeptideIdentificationList& peptides, const std::string& experiment_name = "") - undeclared protein-terminal modifications)
{
  // mod_nterm_mass/mod_cterm_mass that the search_summary does not declare and that
  // ModificationsDB has only as Protein N-term/C-term modifications
  vector<ProteinIdentification> proteins;
  PeptideIdentificationList peptides;
  PepXMLFile().load(OPENMS_GET_TEST_DATA_PATH("PepXMLFile_test_protein_terminal_mods.pepxml"), proteins, peptides);
  TEST_EQUAL(peptides.size(), 3)
  ABORT_IF(peptides.size() != 3)

  const AASequence& n_seq = peptides[0].getHits()[0].getSequence();
  TEST_EQUAL(n_seq.hasNTerminalModification(), true)
  TEST_EQUAL(n_seq.getNTerminalModificationName(), "Acetyl:13C(2)")
  TEST_EQUAL(n_seq.getNTerminalModification() != nullptr &&
             n_seq.getNTerminalModification()->getTermSpecificity() == ResidueModification::PROTEIN_N_TERM, true)

  const AASequence& c_seq = peptides[1].getHits()[0].getSequence();
  TEST_EQUAL(c_seq.hasCTerminalModification(), true)
  TEST_EQUAL(c_seq.getCTerminalModificationName(), "Glu")
  TEST_EQUAL(c_seq.getCTerminalModification() != nullptr &&
             c_seq.getCTerminalModification()->getTermSpecificity() == ResidueModification::PROTEIN_C_TERM, true)

  // the sequences survive a round trip through their string form (as in idXML)
  TEST_EQUAL(AASequence::fromString(n_seq.toString()), n_seq)
  TEST_EQUAL(AASequence::fromString(c_seq.toString()), c_seq)

  // third hit: mod_nterm_mass matches "Carboxy (Protein N-term M)" only, but this peptide
  // starts with P, not M -- the residue-aware search must not misapply it
  const AASequence& non_matching_seq = peptides[2].getHits()[0].getSequence();
  TEST_EQUAL(non_matching_seq.hasNTerminalModification(), false)
  TEST_EQUAL(AASequence::fromString(non_matching_seq.toString()), non_matching_seq)
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
/// check the temporary files written above against their XML schema (types without a validator are skipped)
VALIDATE_TMP_FILES

END_TEST
