// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow $
// $Authors: Marc Sturm $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <optional>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/TestFileValidation.h>
#include <OpenMS/test_config.h>

///////////////////////////

#include <iostream>

#include <OpenMS/ANALYSIS/ID/IDMapper.h>
#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/FORMAT/IdXMLFile.h>
#include <OpenMS/FORMAT/FeatureXMLFile.h>
#include <OpenMS/FORMAT/ConsensusXMLFile.h>
#include <OpenMS/METADATA/AnnotatedMSRun.h>
#include <OpenMS/ANALYSIS/ID/IDConflictResolverAlgorithm.h>
#include <OpenMS/METADATA/ID/IdentificationDataConverter.h>

///////////////////////////

using namespace OpenMS;
class IDMapper2 : public IDMapper
{
  public:
    double getAbsoluteMZTolerance2_(const double mz)
    {
      return getAbsoluteMZTolerance_(mz);
    }

    bool isMatch2_(const double rt_distance, const double mz_theoretical, const double mz_observed)
    {
      return isMatch_(rt_distance, mz_theoretical, mz_observed);
    }

};

namespace
{
  // Identifications at (RT 100, m/z 500) and (RT 300, m/z 800) with one hit each, in run "search"
  IdentificationData nativeIDs()
  {
    std::vector<ProteinIdentification> proteins(1);
    proteins[0].setIdentifier("search");
    proteins[0].setSearchEngine("Engine");
    PeptideIdentificationList peptides;
    for (const auto& [rt, mz, sequence] : std::vector<std::tuple<double, double, std::string>> {{100.0, 500.0, "PEPTIDE"}, {300.0, 800.0, "PEPTIDER"}})
    {
      PeptideIdentification peptide;
      peptide.setIdentifier("search");
      peptide.setScoreType("score");
      peptide.setRT(rt);
      peptide.setMZ(mz);
      peptide.insertHit(PeptideHit(1.0, 1, 2, AASequence::fromString(sequence)));
      peptides.push_back(peptide);
    }
    return IdentificationDataAdapter::fromLegacy(proteins, peptides);
  }

  IDMapper centroidMapper()
  {
    IDMapper mapper;
    Param p = mapper.getParameters();
    p.setValue("rt_tolerance", 5.0);
    p.setValue("mz_tolerance", 0.1);
    p.setValue("mz_measure", "Da");
    p.setValue("ignore_charge", "true");
    mapper.setParameters(p);
    return mapper;
  }
}

START_TEST(IDMapper, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////


using namespace std;

IDMapper* ptr = nullptr;
IDMapper* nullPointer = nullptr;
START_SECTION((IDMapper()))
  ptr = new IDMapper();
  TEST_NOT_EQUAL(ptr, nullPointer)
END_SECTION

START_SECTION((~IDMapper()))
  delete ptr;
END_SECTION

START_SECTION((IDMapper(const IDMapper& cp)))
{
  IDMapper mapper;
  Param p = mapper.getParameters();
  p.setValue("rt_tolerance", 0.5);
  p.setValue("mz_tolerance", 0.05);
  p.setValue("mz_measure","ppm");
  mapper.setParameters(p);
  IDMapper m2(mapper);
  TEST_EQUAL(m2.getParameters(), p);
}
END_SECTION


START_SECTION((IDMapper& operator = (const IDMapper& rhs)))
  IDMapper mapper;
  Param p = mapper.getParameters();
  p.setValue("rt_tolerance", 0.5);
  p.setValue("mz_tolerance", 0.05);
  p.setValue("mz_measure", "ppm");
  mapper.setParameters(p);
  IDMapper m2=mapper;
  TEST_EQUAL(m2.getParameters(), p);
END_SECTION

START_SECTION((void annotate(AnnotatedMSRun& map, const FeatureMap& fmap, const bool clear_ids = false, const bool map_ms1 = false)))
  using ID = IdentificationData;
  // a feature with two identifications: one without m/z and RT (those of the feature are taken) and one with them
  FeatureMap fm;
  auto& run = fm.getIdentificationData().addRun("myID");
  ID::ScoreDefinition score;
  score.name = "score";
  run.setPrimaryScore(run.addScore(score));
  const auto source = run.addSource(ID::SourceFile());
  ID::Observation without_position, with_position;
  with_position.mz = 800.0;
  with_position.rt = 9.05;
  Feature f;
  f.setMZ(900.0);
  f.setRT(9.0);
  for (const auto& observation : {without_position, with_position})
  {
    const auto query = run.addIdentification(source, observation);
    f.addIDQuery({run.getUuid(), query});
    for (const std::string sequence : {"PEPTIDE", "PEPTIDER", "PEPTIDA", "PEPTIDAR"})
    {
      ID::MatchData match;
      match.representation = sequence;
      match.charge = 2;
      f.addIDMatch({run.getUuid(), run.addMatch(query, match, {1.0})});
    }
  }
  fm.push_back(f);

  // create experiment
  AnnotatedMSRun annotated_experiment;
  MSExperiment& experiment = annotated_experiment.getMSExperiment();
  MSSpectrum spectrum;
  Precursor precursor;
  precursor.setMZ(0);
  spectrum.setRT(8.9);
  experiment.addSpectrum(spectrum);
  experiment[0].getPrecursors().push_back(precursor);
  precursor.setMZ(20);
  spectrum.setRT(9.1);
  experiment.addSpectrum(spectrum);
  experiment[1].getPrecursors().push_back(precursor);
  precursor.setMZ(11);
  spectrum.setRT(12.0);
  experiment.addSpectrum(spectrum);
  experiment[2].getPrecursors().push_back(precursor);

  // map
  IDMapper mapper;
  Param p = mapper.getParameters();
  p.setValue("rt_tolerance", 0.3);
  p.setValue("mz_tolerance", 0.05);
  p.setValue("mz_measure", "Da");
  p.setValue("ignore_charge", "true");
  mapper.setParameters(p);

  mapper.annotate(annotated_experiment, fm, true, true);

  //test
  TEST_EQUAL(annotated_experiment.getIdentificationData().getRuns().size(), 1)
  TEST_EQUAL(annotated_experiment.getIdentificationData().getRuns()[0].getUuid(), run.getUuid())
  //scan 1 and 2: both identifications, with their matches
  for (Size index : {0, 1})
  {
    const auto identifications = annotated_experiment.getSpectrumIdentifications(index);
    ABORT_IF(identifications.size() != 2)
    TEST_EQUAL(identifications[0].matches.size(), 4)
    TEST_EQUAL(identifications[1].matches.size(), 4)
    // the identifications keep their own positions
    TEST_EQUAL(bool(identifications[0].query->mz), false)
    TEST_REAL_SIMILAR(*identifications[1].query->mz, 800.0)
  }
  //scan 3
  TEST_EQUAL(annotated_experiment.getSpectrumIdentifications(2).size(), 0)

  // a feature can link some of the matches of an identification: the spectra get those
  FeatureMap partial = fm;
  std::erase_if(partial[0].getIDMatches(), [&](const ID::MatchReference& reference) {
    return partial.getIdentificationData().findRunByUuid(reference.run_uuid)->getMatch(reference.match).representation == "PEPTIDAR";
  });
  mapper.annotate(annotated_experiment, partial, true, true);
  TEST_EQUAL(annotated_experiment.getSpectrumIdentifications(0)[0].matches.size(), 3)
  TEST_EQUAL(annotated_experiment.getIdentificationData().getRuns()[0].getNumberOfMatches(), 6)

  mapper.annotate(annotated_experiment, fm, true, false); // no MS1 mapping. MZ threshold never fulfilled
  //test: the run, without identifications
  TEST_EQUAL(annotated_experiment.getIdentificationData().getRuns().size(), 1)
  TEST_EQUAL(annotated_experiment.getIdentificationData().getRuns()[0].getNumberOfMatches(), 0)
  TEST_EQUAL(annotated_experiment.hasSpectrumIdentifications(), false)
END_SECTION

START_SECTION([EXTRA] void annotate(AnnotatedMSRun&, const FeatureMap&, bool, bool) - features that link different matches of one identification)
{
  using ID = IdentificationData;
  // an identification without position and spectrum reference: features of different RT link one of its matches each
  FeatureMap features;
  auto& run = features.getIdentificationData().addRun("search");
  ID::ScoreDefinition score;
  score.name = "score";
  run.setPrimaryScore(run.addScore(score));
  ID::SourceFile file;
  file.path = "a.mzML";
  ID::Observation observation;
  observation.setMetaValue("origin", "query");
  const auto query = run.addIdentification(run.addSource(file), observation);
  const auto addMatch = [&](const std::string& sequence, double value)
  {
    ID::MatchData match;
    match.representation = sequence;
    match.charge = 2;
    match.setMetaValue("origin", sequence);
    return ID::MatchReference {run.getUuid(), run.addMatch(query, match, {value})};
  };
  const auto a = addMatch("PEPTIDEA", 1.0);
  const auto b = addMatch("PEPTIDEC", 5.0); // a better score
  const auto addFeature = [&](double rt, const std::vector<ID::MatchReference>& matches)
  {
    Feature feature;
    feature.setRT(rt);
    feature.setMZ(500.0);
    feature.addIDQuery({run.getUuid(), query});
    for (const auto& match : matches) feature.addIDMatch(match);
    features.push_back(feature);
  };
  addFeature(10.0, {a});
  addFeature(30.0, {b});

  AnnotatedMSRun annotated;
  for (double rt : {10.0, 30.0, 50.0, 70.0})
  {
    MSSpectrum spectrum;
    spectrum.setRT(rt);
    spectrum.setMSLevel(2);
    Precursor precursor;
    precursor.setMZ(500.0);
    spectrum.getPrecursors().push_back(precursor);
    annotated.getMSExperiment().addSpectrum(spectrum);
  }
  IDMapper mapper;
  Param p = mapper.getParameters();
  p.setValue("rt_tolerance", 1.0);
  mapper.setParameters(p);
  // the sequences and scores that a spectrum has, one entry for each identification
  const auto matchesOf = [&](Size index)
  {
    std::vector<std::string> result;
    for (const auto& identification : annotated.getSpectrumIdentifications(index))
    {
      std::string text;
      for (const auto* match : identification.matches)
      {
        text += match->representation + ":" + StringUtils::toStr(*identification.run->getScores(*match)[0]) + ";";
        TEST_EQUAL(match->getMetaValue("origin").toString(), match->representation)
      }
      // each identification has the values, the run and the source of the original one
      TEST_EQUAL(identification.query->getMetaValue("origin").toString(), "query")
      TEST_EQUAL(identification.run->getUuid(), run.getUuid())
      result.push_back(text);
    }
    return result;
  };
  using Matches = std::vector<std::string>;
  for (bool map_ms1 : {false, true})
  {
    mapper.annotate(annotated, features, true, map_ms1);
    TEST_TRUE(matchesOf(0) == Matches({"PEPTIDEA:1.0;"}))
    TEST_TRUE(matchesOf(1) == Matches({"PEPTIDEC:5.0;"}))
    TEST_TRUE(matchesOf(2).empty())
    TEST_EQUAL(annotated.getIdentificationData().getRuns()[0].getNumberOfMatches(), 2)
    TEST_EQUAL(annotated.getIdentificationData().getRuns()[0].getSources().size(), 1)
    annotated.getIdentificationData().validate();
  }
  // the identifications of the features stay as they are
  TEST_EQUAL(run.getNumberOfMatches(), 2)
  TEST_EQUAL(run.getSources()[0].identifications.size(), 1)

  // features at one spectrum: it has the matches of both; spectra with the same matches share an identification
  addFeature(50.0, {a});
  addFeature(50.1, {b});
  addFeature(70.0, {b});
  mapper.annotate(annotated, features, true, false);
  TEST_TRUE(matchesOf(0) == Matches({"PEPTIDEA:1.0;"}))
  TEST_TRUE(matchesOf(1) == Matches({"PEPTIDEC:5.0;"}))
  TEST_TRUE(matchesOf(2) == Matches({"PEPTIDEA:1.0;PEPTIDEC:5.0;"}))
  TEST_TRUE(matchesOf(3) == Matches({"PEPTIDEC:5.0;"}))
  TEST_TRUE(annotated.getSpectrumIDQueries(1) == annotated.getSpectrumIDQueries(3))
  TEST_EQUAL(annotated.getIdentificationData().getRuns()[0].getSources()[0].identifications.size(), 3)

  // a feature that links the identification without its matches: so does its spectrum
  features.clear(false);
  addFeature(10.0, {});
  addFeature(30.0, {a, b});
  mapper.annotate(annotated, features, true, false);
  TEST_TRUE(matchesOf(0) == Matches({""}))
  TEST_TRUE(matchesOf(1) == Matches({"PEPTIDEA:1.0;PEPTIDEC:5.0;"}))
}
END_SECTION

START_SECTION((void annotate(AnnotatedMSRun& map, const PeptideIdentificationList& peptide_ids, const std::vector<ProteinIdentification>& protein_ids, const bool clear_ids = false, const bool mapMS1 = false)))
  // load id
  PeptideIdentificationList identifications;
  vector<ProteinIdentification> protein_identifications;
  std::string document_id;
  IdXMLFile().load(OPENMS_GET_TEST_DATA_PATH("IDMapper_1.idXML"), protein_identifications, identifications, document_id);

  PeptideIdentificationList identifications2;
  vector<ProteinIdentification> protein_identifications2;
  std::string document_id2;
  IdXMLFile().load(OPENMS_GET_TEST_DATA_PATH("IDMapper_7.idXML"), protein_identifications2, identifications2, document_id2);

  TEST_EQUAL(identifications.size(),3)
  TEST_EQUAL(identifications[0].getHits().size(), 2)
  TEST_EQUAL(identifications[1].getHits().size(), 1)
  TEST_EQUAL(identifications[2].getHits().size(), 2)
  TEST_EQUAL(protein_identifications.size(),1)
  TEST_EQUAL(protein_identifications[0].getHits().size(), 2)

  TEST_EQUAL(identifications2.size(),3)
  TEST_EQUAL(identifications2[0].getHits().size(), 2)
  TEST_EQUAL(identifications2[1].getHits().size(), 1)
  TEST_EQUAL(identifications2[2].getHits().size(), 2)
  TEST_EQUAL(protein_identifications2.size(),1)
  TEST_EQUAL(protein_identifications2[0].getHits().size(), 2)

  // TEST RT MAPPING
  // create experiment
  AnnotatedMSRun annotated_experiment;
  MSExperiment & experiment = annotated_experiment.getMSExperiment();
  MSSpectrum spectrum;
  Precursor precursor;
  precursor.setMZ(0);
  spectrum.setRT(60);
  experiment.addSpectrum(spectrum);
  experiment[0].getPrecursors().push_back(precursor);
  precursor.setMZ(20);
  spectrum.setRT(181);
  experiment.addSpectrum(spectrum);
  experiment[1].getPrecursors().push_back(precursor);
  precursor.setMZ(11);
  spectrum.setRT(120.0001);
  experiment.addSpectrum(spectrum);
  experiment[2].getPrecursors().push_back(precursor);

  //map
  IDMapper mapper;
  Param p = mapper.getParameters();
  p.setValue("rt_tolerance", 0.5);
  p.setValue("mz_tolerance", 0.05);
  p.setValue("mz_measure","Da");
  p.setValue("ignore_charge", "true");
  mapper.setParameters(p);
  
  mapper.annotate(annotated_experiment, identifications, protein_identifications);

  //test
  {
    const auto legacy = IdentificationDataAdapter::toLegacy(annotated_experiment.getIdentificationData());
    TEST_EQUAL(legacy.proteins.size(), 1)
    TEST_EQUAL(legacy.proteins[0].getHits().size(),2)
    TEST_EQUAL(legacy.proteins[0].getHits()[0].getAccession(),"ABCDE")
    TEST_EQUAL(legacy.proteins[0].getHits()[1].getAccession(),"FGHIJ")
    // the identifications that map to no spectrum are not added
    TEST_EQUAL(legacy.peptides.size(), 2)
  }
  //scan 1
  {
    const auto identifications = annotated_experiment.getSpectrumIdentifications(0);
    ABORT_IF(identifications.size() != 1)
    TEST_EQUAL(identifications[0].matches.size(), 2)
    TEST_EQUAL(identifications[0].matches[0]->representation, "LHASGITVTEIPVTATNFK")
    TEST_EQUAL(identifications[0].matches[1]->representation, "MRSLGYVAVISAVATDTDK")
  }
  //scan 2
  TEST_EQUAL(annotated_experiment.getSpectrumIdentifications(1).size(), 0)
  //scan 3
  {
    const auto identifications = annotated_experiment.getSpectrumIdentifications(2);
    ABORT_IF(identifications.size() != 1)
    TEST_EQUAL(identifications[0].matches.size(), 1)
    TEST_EQUAL(identifications[0].matches[0]->representation, "HSKLSAK")
  }

  //-----------------------------------------------------------------------------------
  // TEST NATIVE_ID MAPPING

  // create experiment
  AnnotatedMSRun annotated_experiment2;
  MSExperiment& experiment2 = annotated_experiment2.getMSExperiment();  
  MSSpectrum spectrum2;
  Precursor precursor2;
  precursor2.setMZ(0);
  spectrum2.setRT(60);
  spectrum2.setNativeID("spectrum=1234");
  experiment2.addSpectrum(spectrum2);
  experiment2[0].getPrecursors().push_back(precursor2);
  precursor2.setMZ(20);
  spectrum2.setRT(181);
  spectrum2.setNativeID("spectrum=6666");
  experiment2.addSpectrum(spectrum2);
  experiment2[1].getPrecursors().push_back(precursor2);
  precursor2.setMZ(11);
  spectrum2.setRT(120.0001);
  spectrum2.setNativeID("spectrum=4321");
  experiment2.addSpectrum(spectrum2);
  experiment2[2].getPrecursors().push_back(precursor2);

  IDMapper mapper2;
  Param p2 = mapper2.getParameters();
  p2.setValue("rt_tolerance", 0.5);
  p2.setValue("mz_tolerance", 0.05);
  p2.setValue("mz_measure","Da");
  p2.setValue("ignore_charge", "true");
  mapper2.setParameters(p2);

  mapper2.annotate(annotated_experiment2, identifications2, protein_identifications2);

  //test
  {
    const auto legacy = IdentificationDataAdapter::toLegacy(annotated_experiment2.getIdentificationData());
    TEST_EQUAL(legacy.proteins.size(), 1)
    TEST_EQUAL(legacy.proteins[0].getHits().size(),2)
    TEST_EQUAL(legacy.proteins[0].getHits()[0].getAccession(),"ABCDE")
    TEST_EQUAL(legacy.proteins[0].getHits()[1].getAccession(),"FGHIJ")
    // the identifications that map to no spectrum are not added
    TEST_EQUAL(legacy.peptides.size(), 2)
  }
  //scan 1
  {
    const auto identifications = annotated_experiment2.getSpectrumIdentifications(0);
    ABORT_IF(identifications.size() != 1)
    TEST_EQUAL(identifications[0].matches.size(), 2)
    TEST_EQUAL(identifications[0].matches[0]->representation, "LHASGITVTEIPVTATNFK")
    TEST_EQUAL(identifications[0].matches[1]->representation, "MRSLGYVAVISAVATDTDK")
  }
  //scan 2
  TEST_EQUAL(annotated_experiment2.getSpectrumIdentifications(1).size(), 0)
  //scan 3
  {
    const auto identifications = annotated_experiment2.getSpectrumIdentifications(2);
    ABORT_IF(identifications.size() != 1)
    TEST_EQUAL(identifications[0].matches.size(), 1)
    TEST_EQUAL(identifications[0].matches[0]->representation, "HSKLSAK")
  }

END_SECTION


START_SECTION((void annotate(AnnotatedMSRun& map, const IdentificationData& ids, bool clear_ids = false, bool map_ms1 = false)))
{
  // the spectra of the section above: by RT and precursor m/z (IDMapper_1) and by native ID (IDMapper_7)
  const auto makeRun = [](bool native_ids) {
    AnnotatedMSRun run;
    const std::vector<std::tuple<double, double, std::string>> spectra {{60, 0, "spectrum=1234"}, {181, 20, "spectrum=6666"}, {120.0001, 11, "spectrum=4321"}};
    for (const auto& [rt, mz, native_id] : spectra)
    {
      MSSpectrum spectrum;
      spectrum.setRT(rt);
      if (native_ids) spectrum.setNativeID(native_id);
      Precursor precursor;
      precursor.setMZ(mz);
      spectrum.getPrecursors().push_back(precursor);
      run.getMSExperiment().addSpectrum(spectrum);
    }
    return run;
  };
  IDMapper mapper;
  Param p = mapper.getParameters();
  p.setValue("rt_tolerance", 0.5);
  p.setValue("mz_tolerance", 0.05);
  p.setValue("mz_measure", "Da");
  p.setValue("ignore_charge", "true");
  mapper.setParameters(p);

  for (const auto& [file, native_ids] : std::vector<std::pair<std::string, bool>> {{"IDMapper_1.idXML", false}, {"IDMapper_7.idXML", true}})
  {
    IdentificationData ids;
    FileHandler().loadIdentifications(OPENMS_GET_TEST_DATA_PATH(file), ids);
    std::vector<ProteinIdentification> proteins;
    PeptideIdentificationList peptides;
    IdXMLFile().load(OPENMS_GET_TEST_DATA_PATH(file), proteins, peptides);

    auto annotated = makeRun(native_ids);
    mapper.annotate(annotated, ids);
    auto legacy_annotated = makeRun(native_ids);
    mapper.annotate(legacy_annotated, peptides, proteins);

    // the spectra link the same identifications as with peptide identifications
    for (Size i = 0; i < 3; ++i)
    {
      const auto linked = annotated.getSpectrumIdentifications(i);
      const auto legacy_linked = legacy_annotated.getSpectrumIdentifications(i);
      ABORT_IF(linked.size() != legacy_linked.size())
      for (Size j = 0; j < linked.size(); ++j)
      {
        TEST_EQUAL(linked[j].query->data_id, legacy_linked[j].query->data_id)
        ABORT_IF(linked[j].matches.size() != legacy_linked[j].matches.size())
        for (Size k = 0; k < linked[j].matches.size(); ++k)
        {
          TEST_EQUAL(linked[j].matches[k]->representation, legacy_linked[j].matches[k]->representation)
        }
      }
    }
    TEST_EQUAL(annotated.getSpectrumIdentifications(0).size(), 1)
    TEST_EQUAL(annotated.getSpectrumIdentifications(1).size(), 0)
    TEST_EQUAL(annotated.getSpectrumIdentifications(2).size(), 1)
    // the identification that maps to no spectrum is not added; the run keeps its proteins
    const auto legacy = IdentificationDataAdapter::toLegacy(annotated.getIdentificationData());
    TEST_EQUAL(legacy.peptides.size(), 2)
    ABORT_IF(legacy.proteins.size() != 1)
    TEST_EQUAL(legacy.proteins[0].getHits().size(), 2)

    // the same identifications again add nothing (it is the same run), also after clearing
    mapper.annotate(annotated, ids);
    TEST_EQUAL(annotated.getIdentificationData().getRuns().size(), 1)
    TEST_EQUAL(annotated.getSpectrumIdentifications(0).size(), 1)
    mapper.annotate(annotated, ids, true);
    TEST_EQUAL(annotated.getSpectrumIdentifications(0).size(), 1)
    TEST_EQUAL(IdentificationDataAdapter::toLegacy(annotated.getIdentificationData()).peptides.size(), 2)
  }

  // identifications need RT and m/z
  IdentificationData ids;
  auto& run = ids.addRun("search");
  IdentificationData::Observation observation;
  observation.mz = 500.0;
  run.addIdentification(run.addSource({}), observation);
  AnnotatedMSRun annotated = makeRun(false);
  TEST_EXCEPTION(Exception::MissingInformation, mapper.annotate(annotated, ids))
}
END_SECTION

START_SECTION((template < typename FeatureType > void annotate(FeatureMap< FeatureType > &map, const PeptideIdentificationList &ids, const std::vector< ProteinIdentification > &protein_ids, bool use_centroid_rt=false, bool use_centroid_mz=false)))
{
  //load id data
  PeptideIdentificationList identifications;
  vector<ProteinIdentification> protein_identifications;
  std::string document_id;
  IdXMLFile().load(OPENMS_GET_TEST_DATA_PATH("IDMapper_2.idXML"), protein_identifications, identifications, document_id);

  //--------------------------------------------------------------------------------------
  //TEST MAPPING TO CONVEX HULLS
  FeatureMap fm;
  FeatureXMLFile().load(OPENMS_GET_TEST_DATA_PATH("IDMapper_2.featureXML"), fm);

  IDMapper mapper;
  Param p = mapper.getParameters();
  p.setValue("rt_tolerance", 0.0);
  p.setValue("mz_tolerance", 0.0);
  p.setValue("mz_measure","Da");
  p.setValue("ignore_charge", "true");
  mapper.setParameters(p);

  mapper.annotate(fm,identifications,protein_identifications);
  auto fm_ids = IdentificationDataConverter::exportMapIdentifications(fm);

  //test protein ids
  TEST_EQUAL(fm_ids.proteins.size(),1)
  TEST_EQUAL(fm_ids.proteins[0].getHits().size(),2)
  TEST_EQUAL(fm_ids.proteins[0].getHits()[0].getAccession(),"ABCDE")
  TEST_EQUAL(fm_ids.proteins[0].getHits()[1].getAccession(),"FGHIJ")

  //test peptide ids
  TEST_EQUAL(fm_ids.at({0}).size(),7)
  TEST_EQUAL(fm_ids.at({0})[0].getHits().size(),1)
  TEST_EQUAL(fm_ids.at({0})[1].getHits().size(),1)
  TEST_EQUAL(fm_ids.at({0})[2].getHits().size(),1)
  TEST_EQUAL(fm_ids.at({0})[3].getHits().size(),1)
  TEST_EQUAL(fm_ids.at({0})[4].getHits().size(),1)
  TEST_EQUAL(fm_ids.at({0})[5].getHits().size(),1)
  TEST_EQUAL(fm_ids.at({0})[6].getHits().size(),1)
  TEST_EQUAL(fm_ids.at({0})[0].getHits()[0].getSequence(),AASequence::fromString("A"))
  TEST_EQUAL(fm_ids.at({0})[1].getHits()[0].getSequence(),AASequence::fromString("K"))
  TEST_EQUAL(fm_ids.at({0})[2].getHits()[0].getSequence(),AASequence::fromString("C"))
  TEST_EQUAL(fm_ids.at({0})[3].getHits()[0].getSequence(),AASequence::fromString("D"))
  TEST_EQUAL(fm_ids.at({0})[4].getHits()[0].getSequence(),AASequence::fromString("E"))
  TEST_EQUAL(fm_ids.at({0})[5].getHits()[0].getSequence(),AASequence::fromString("F"))
  TEST_EQUAL(fm_ids.at({0})[6].getHits()[0].getSequence(),AASequence::fromString("I"))

  //test unassigned peptide ids
  TEST_EQUAL(fm_ids.unassigned.size(),3)
  TEST_EQUAL(fm_ids.unassigned[0].getHits()[0].getSequence(),AASequence::fromString("G"))
  TEST_EQUAL(fm_ids.unassigned[1].getHits()[0].getSequence(),AASequence::fromString("H"))
  TEST_EQUAL(fm_ids.unassigned[2].getHits()[0].getSequence(),AASequence::fromString("L"))

  //--------------------------------------------------------------------------------------
  //TEST MAPPING TO CENTROIDS
  FeatureMap fm2;
  FeatureXMLFile().load(OPENMS_GET_TEST_DATA_PATH("IDMapper_2.featureXML"), fm2);
  p.setValue("rt_tolerance", 4.0);
  p.setValue("mz_tolerance", 1.5);
  p.setValue("mz_measure","Da");
  p.setValue("ignore_charge", "true");
  mapper.setParameters(p);

  mapper.annotate(fm2,identifications,protein_identifications, true, true);
  const auto fm2_ids = IdentificationDataConverter::exportMapIdentifications(fm2);

  //test protein ids
  TEST_EQUAL(fm2_ids.proteins.size(),1)
  TEST_EQUAL(fm2_ids.proteins[0].getHits().size(),2)
  TEST_EQUAL(fm2_ids.proteins[0].getHits()[0].getAccession(),"ABCDE")
  TEST_EQUAL(fm2_ids.proteins[0].getHits()[1].getAccession(),"FGHIJ")

  //test peptide ids
  TEST_EQUAL(fm2_ids.at({0}).size(),2)
  TEST_EQUAL(fm2_ids.at({0})[0].getHits().size(),1)
  TEST_EQUAL(fm2_ids.at({0})[1].getHits().size(),1)
  TEST_EQUAL(fm2_ids.at({0})[0].getHits()[0].getSequence(),AASequence::fromString("A"))
  TEST_EQUAL(fm2_ids.at({0})[1].getHits()[0].getSequence(),AASequence::fromString("K"))

  //test unassigned peptide ids
  TEST_EQUAL(fm2_ids.unassigned.size(),8)
  TEST_EQUAL(fm2_ids.unassigned[0].getHits()[0].getSequence(),AASequence::fromString("C"))
  TEST_EQUAL(fm2_ids.unassigned[1].getHits()[0].getSequence(),AASequence::fromString("D"))
  TEST_EQUAL(fm2_ids.unassigned[2].getHits()[0].getSequence(),AASequence::fromString("E"))
  TEST_EQUAL(fm2_ids.unassigned[3].getHits()[0].getSequence(),AASequence::fromString("F"))
  TEST_EQUAL(fm2_ids.unassigned[4].getHits()[0].getSequence(),AASequence::fromString("G"))
  TEST_EQUAL(fm2_ids.unassigned[5].getHits()[0].getSequence(),AASequence::fromString("H"))
  TEST_EQUAL(fm2_ids.unassigned[6].getHits()[0].getSequence(),AASequence::fromString("I"))
  TEST_EQUAL(fm2_ids.unassigned[7].getHits()[0].getSequence(),AASequence::fromString("L"))

  // ******* test charge-specific matching *******

  FeatureXMLFile().load(OPENMS_GET_TEST_DATA_PATH("IDMapper_2.featureXML"), fm);

  p.setValue("rt_tolerance", 0.0);
  p.setValue("mz_tolerance", 0.0);
  p.setValue("mz_measure", "Da");
  p.setValue("ignore_charge", "false");
  mapper.setParameters(p);

  mapper.annotate(fm, identifications, protein_identifications);
  fm_ids = IdentificationDataConverter::exportMapIdentifications(fm);

  //test protein ids
  TEST_EQUAL(fm_ids.proteins.size(), 1)
  TEST_EQUAL(fm_ids.proteins[0].getHits().size(), 2)
  TEST_EQUAL(fm_ids.proteins[0].getHits()[0].getAccession(),
             "ABCDE")
  TEST_EQUAL(fm_ids.proteins[0].getHits()[1].getAccession(),
             "FGHIJ")

  //test peptide ids
  TEST_EQUAL(fm_ids.at({0}).size(), 3)
  TEST_EQUAL(fm_ids.at({0})[0].getHits().size(),1)
  TEST_EQUAL(fm_ids.at({0})[1].getHits().size(),1)
  TEST_EQUAL(fm_ids.at({0})[2].getHits().size(),1)
  TEST_EQUAL(fm_ids.at({0})[0].getHits()[0].getSequence(), AASequence::fromString("A"))
  TEST_EQUAL(fm_ids.at({0})[1].getHits()[0].getSequence(), AASequence::fromString("K"))
  TEST_EQUAL(fm_ids.at({0})[2].getHits()[0].getSequence(), AASequence::fromString("C"))

  //test unassigned peptide ids
  TEST_EQUAL(fm_ids.unassigned.size(), 7)


  // ******* PPM test *******
  IdXMLFile().load(OPENMS_GET_TEST_DATA_PATH("IDMapper_4.idXML"), protein_identifications, identifications);

  FeatureMap fm_ppm;
  FeatureXMLFile().load(OPENMS_GET_TEST_DATA_PATH("IDMapper_4.featureXML"), fm_ppm);
  p.setValue("rt_tolerance", 4.0);
  p.setValue("mz_tolerance", 3.0);
  p.setValue("mz_measure","ppm");
  p.setValue("ignore_charge", "true");
  mapper.setParameters(p);

  mapper.annotate(fm_ppm,identifications,protein_identifications);
  const auto fm_ppm_ids = IdentificationDataConverter::exportMapIdentifications(fm_ppm);

  //test peptide ids
  TEST_EQUAL(fm_ppm_ids.at({0}).size(),1)
  TEST_EQUAL(fm_ppm_ids.at({0})[0].getHits().size(),2)
  TEST_EQUAL(fm_ppm_ids.at({0})[0].getHits()[0].getSequence(), AASequence::fromString("LHASGITVTEIPVTATNFK"))

  TEST_EQUAL(fm_ppm_ids.at({1}).size(),0)

  TEST_EQUAL(fm_ppm_ids.at({2}).size(),1)
  TEST_EQUAL(fm_ppm_ids.at({2})[0].getHits().size(),1)
  TEST_EQUAL(fm_ppm_ids.at({2})[0].getHits()[0].getSequence(), AASequence::fromString("HSKLSAK"))

  TEST_EQUAL(fm_ppm_ids.at({3}).size(),0)

  TEST_EQUAL(fm_ppm_ids.at({4}).size(),1)
  TEST_EQUAL(fm_ppm_ids.at({4})[0].getHits().size(),2)
  TEST_EQUAL(fm_ppm_ids.at({4})[0].getHits()[0].getSequence(), AASequence::fromString("RASNSPQDPQSATAHSFR"))

  TEST_EQUAL(fm_ppm_ids.at({5}).size(),0)


  TEST_EQUAL(fm_ppm_ids.unassigned.size(),2)
  TEST_EQUAL(fm_ppm_ids.unassigned[0].getHits()[0].getSequence(), AASequence::fromString("DEAD"))
  TEST_EQUAL(fm_ppm_ids.unassigned[0].getHits()[1].getSequence(), AASequence::fromString("DEADA"))
  TEST_EQUAL(fm_ppm_ids.unassigned[1].getHits()[0].getSequence(), AASequence::fromString("DEADAA"))
  TEST_EQUAL(fm_ppm_ids.unassigned[1].getHits()[1].getSequence(), AASequence::fromString("DEADAAA"))
}
END_SECTION


START_SECTION((void annotate(ConsensusMap& map, const PeptideIdentificationList& ids, const std::vector<ProteinIdentification>& protein_ids, bool measure_from_subelements=false)))
{
  IDMapper mapper;
  Param p = mapper.getParameters();
  p.setValue("mz_tolerance", 0.01);
  p.setValue("mz_measure","Da");
  p.setValue("ignore_charge", "true");
  mapper.setParameters(p);

  TOLERANCE_ABSOLUTE(0.01);

  std::vector<ProteinIdentification> protein_ids;
  std::vector<ProteinIdentification> protein_ids2;
  PeptideIdentificationList peptide_ids;
  PeptideIdentificationList peptide_ids2;
  std::string document_id;
  std::string document_id2;
  IdXMLFile().load(OPENMS_GET_TEST_DATA_PATH("IDMapper_3.idXML"), protein_ids, peptide_ids, document_id);
  IdXMLFile().load(OPENMS_GET_TEST_DATA_PATH("IDMapper_5.idXML"), protein_ids2, peptide_ids2, document_id2);

  ConsensusXMLFile cons_file;

  {
    std::string tmp_filename;
    NEW_TMP_FILE(tmp_filename);
    ConsensusMap cons_map;
    cons_file.load(OPENMS_GET_TEST_DATA_PATH("IDMapper_3.consensusXML"), cons_map);
    mapper.annotate(cons_map, peptide_ids, protein_ids);
    cons_file.store(tmp_filename,cons_map);
    WHITELIST("<?xml-stylesheet, date=");
    TEST_FILE_SIMILAR(tmp_filename,OPENMS_GET_TEST_DATA_PATH("IDMapper_3_out1.consensusXML"));
  }

  {
    std::string tmp_filename;
    NEW_TMP_FILE(tmp_filename);
    ConsensusMap cons_map;
    cons_file.load(OPENMS_GET_TEST_DATA_PATH("IDMapper_3.consensusXML"), cons_map);
    mapper.annotate(cons_map, peptide_ids, protein_ids, true);
    cons_file.store(tmp_filename,cons_map);
    WHITELIST("<?xml-stylesheet, date=");
    TEST_FILE_SIMILAR(tmp_filename,OPENMS_GET_TEST_DATA_PATH("IDMapper_3_out2.consensusXML"));
  }

  {
    IDMapper mapper5;
    Param p5 = mapper5.getParameters();
    p5.setValue("rt_tolerance", 20.0);
    p5.setValue("mz_tolerance", 20.0);
    p5.setValue("mz_measure","ppm");
    p5.setValue("ignore_charge", "true");
    p5.setValue("consensus:use_subelements", "true");
    p5.setValue("consensus:annotate_ids_with_subelements", "true");
    mapper5.setParameters(p5);

    std::string tmp_filename;
    NEW_TMP_FILE(tmp_filename);
    ConsensusMap cons_map;
    cons_file.load(OPENMS_GET_TEST_DATA_PATH("IDMapper_5.consensusXML"), cons_map);
    mapper5.annotate(cons_map, peptide_ids2, protein_ids2, true, true);
    cons_file.store(tmp_filename,cons_map);
    WHITELIST("<?xml-stylesheet, date=");
    TEST_FILE_SIMILAR(tmp_filename,OPENMS_GET_TEST_DATA_PATH("IDMapper_5_out1.consensusXML"));
  }

  // check charge-specific matching:
  {
    ConsensusMap cm;
    cm.resize(1);
    cm[0].setRT(4101.48);
    cm[0].setMZ(117.1);
    cm[0].setCharge(2);

    mapper.annotate(cm, peptide_ids, protein_ids);
    auto cm_ids = IdentificationDataConverter::exportMapIdentifications(cm);

    TEST_EQUAL(cm_ids.at({0}).size(), 1);
    TEST_EQUAL(cm_ids.at({0})[0].getHits()[0].getSequence(),
    AASequence::fromString("ACSF"));
    TEST_EQUAL(cm_ids.unassigned.size(),
    peptide_ids.size() - 1);

    cm.clearIdentifications();
    p.setValue("ignore_charge", "false");
    mapper.setParameters(p);
    mapper.annotate(cm, peptide_ids, protein_ids);
    cm_ids = IdentificationDataConverter::exportMapIdentifications(cm);
    TEST_EQUAL(cm_ids.at({0}).size(), 0);
    TEST_EQUAL(cm_ids.unassigned.size(),
               peptide_ids.size());
  }

  // annotation of precursors without id
  IDMapper mapper6;
  p = mapper6.getParameters();
  p.setValue("mz_tolerance", 0.01);
  p.setValue("mz_measure","Da");
  p.setValue("ignore_charge", "true");
  mapper6.setParameters(p);

  TOLERANCE_ABSOLUTE(0.01);

  PeakMap experiment;
  MSSpectrum spectrum;

  // match exactly to the first 10 consensusXML centroids 
  double mzs[10] = { 426.849, 405.85, 506.815, 484.83, 496.244, 430.212, 446.081, 453.233, 400.172, 437.227 }; 
  double rts[10] = { 306.58, 306.58, 312.738, 312.738, 3112.53, 3840.95, 3849.22, 3870.67, 3880.9, 3892.26}; 

  for (Size i = 0; i != 10; ++i)
  {
    vector<Precursor> precursors;
    Precursor prec;
    prec.setMZ(mzs[i]);
    precursors.push_back(prec);
    spectrum.setRT(rts[i]);
    spectrum.setPrecursors(precursors);
    experiment.addSpectrum(spectrum);
  }

  {
    std::string tmp_filename;
    NEW_TMP_FILE(tmp_filename);
    ConsensusMap cons_map;
    cons_file.load(OPENMS_GET_TEST_DATA_PATH("IDMapper_3.consensusXML"), cons_map);
    mapper6.annotate(cons_map, PeptideIdentificationList(), vector<ProteinIdentification>(), false, false, experiment);
    cons_file.store(tmp_filename, cons_map);
    WHITELIST("<?xml-stylesheet, date=");
    TEST_FILE_SIMILAR(tmp_filename, OPENMS_GET_TEST_DATA_PATH("IDMapper_6_out1.consensusXML"));
  }

  experiment.clear(true);


  // only 5 should be in the 0.01 Da tolerance (every second entry is too much off)
  double mzs_5_mismatch[10] = { 426.85899, 405, 506.815, 484.85, 496.244, 430, 446.081, 453, 400.172, 437.239 }; 

  for (Size i = 0; i != 10; ++i)
  {
    vector<Precursor> precursors;
    Precursor prec;
    prec.setMZ(mzs_5_mismatch[i]);
    precursors.push_back(prec);
    spectrum.setRT(rts[i]);
    spectrum.setPrecursors(precursors);
    experiment.addSpectrum(spectrum);
  }

  {
    std::string tmp_filename;
    NEW_TMP_FILE(tmp_filename);
    ConsensusMap cons_map;
    cons_file.load(OPENMS_GET_TEST_DATA_PATH("IDMapper_3.consensusXML"), cons_map);
    mapper6.annotate(cons_map, PeptideIdentificationList(), vector<ProteinIdentification>(), false, false, experiment);
    cons_file.store(tmp_filename, cons_map);
    WHITELIST("<?xml-stylesheet, date=");
    TEST_FILE_SIMILAR(tmp_filename, OPENMS_GET_TEST_DATA_PATH("IDMapper_6_out2.consensusXML"));
  }

  // check mappings of multiple precursors to one consensus feature
  experiment.clear(true);
  double rts_multiple[5] = { 306.58, 305.58, 307.58, 304.58, 308.58 };
  for (Size i = 0; i != 5; ++i)
  {
    vector<Precursor> precursors;
    Precursor prec;
    prec.setMZ(426.849);
    precursors.push_back(prec);
    spectrum.setRT(rts_multiple[i]);
    spectrum.setPrecursors(precursors);
    experiment.addSpectrum(spectrum);
  }

  {
    std::string tmp_filename;
    NEW_TMP_FILE(tmp_filename);
    ConsensusMap cons_map;
    cons_file.load(OPENMS_GET_TEST_DATA_PATH("IDMapper_3.consensusXML"), cons_map);
    mapper6.annotate(cons_map, PeptideIdentificationList(), vector<ProteinIdentification>(), false, false, experiment);
    cons_file.store(tmp_filename, cons_map);
    WHITELIST("<?xml-stylesheet, date=");
    TEST_FILE_SIMILAR(tmp_filename, OPENMS_GET_TEST_DATA_PATH("IDMapper_6_out3.consensusXML"));
  }
}
END_SECTION

START_SECTION([EXTRA] double getAbsoluteMZTolerance_(const double mz) const)
  IDMapper2 mapper;
  Param p = mapper.getParameters();
  p.setValue("mz_tolerance", 1.0);
  mapper.setParameters(p);
  TEST_REAL_SIMILAR(mapper.getAbsoluteMZTolerance2_(1000), 0.001)
  p.setValue("mz_tolerance", 3.0);
  mapper.setParameters(p);
  TEST_REAL_SIMILAR(mapper.getAbsoluteMZTolerance2_(1000), 0.003)
  p.setValue("mz_measure","Da");
  mapper.setParameters(p);
  TEST_REAL_SIMILAR(mapper.getAbsoluteMZTolerance2_(1000), 3)
END_SECTION

START_SECTION(([EXTRA] annotate(ConsensusMap& map, ...) with TMT/iTRAQ spectrum references that are bare scan numbers))
{
  // Search engines such as Sage report bare scan numbers, while the consensus features of
  // TMT/iTRAQ data carry the native IDs of their spectra.
  auto annotate = [](const std::vector<std::string>& native_ids, const std::vector<std::string>& references)
  {
    ConsensusMap map;
    map.getColumnHeaders()[0].filename = "tmt.mzML";
    for (const auto& native_id : native_ids)
    {
      ConsensusFeature cf;
      cf.insert(0, Peak2D(), 0);
      cf.setMetaValue("scan_id", native_id);
      map.push_back(cf);
    }
    PeptideIdentificationList ids;
    for (const auto& reference : references)
    {
      PeptideIdentification id;
      id.setIdentifier("run");
      id.setScoreType("score");
      id.setRT(100.0);
      id.setMZ(500.0);
      id.setSpectrumReference(reference);
      id.insertHit(PeptideHit(1.0, 1, 2, AASequence::fromString("PEPTIDE")));
      ids.push_back(id);
    }
    std::vector<ProteinIdentification> proteins(1);
    proteins[0].setIdentifier("run");
    proteins[0].setPrimaryMSRunPath({"tmt.mzML"});
    IDMapper().annotate(map, ids, proteins);
    return map;
  };

  // The scan number is taken from the native ID (this aborted with a ParseError before).
  ConsensusMap thermo = annotate({"controllerType=0 controllerNumber=1 scan=42", "controllerType=0 controllerNumber=1 scan=43"},
                                 {"43", "42"});
  const auto thermo_ids = IdentificationDataConverter::exportMapIdentifications(thermo);
  TEST_EQUAL(thermo_ids.at({0}).size(), 1)
  TEST_EQUAL(thermo_ids.at({0})[0].getSpectrumReference(), "42")
  TEST_EQUAL(thermo_ids.at({1}).size(), 1)
  TEST_EQUAL(thermo_ids.at({1})[0].getSpectrumReference(), "43")

  // A WIFF native ID's scan number is cycle * 1000 + experiment, not its last number:
  // reference "1" must not be attached to the spectrum with experiment=1.
  ConsensusMap wiff = annotate({"sample=1 period=1 cycle=96 experiment=1", "sample=1 period=1 cycle=97 experiment=2"},
                               {"96001", "1"});
  const auto wiff_ids = IdentificationDataConverter::exportMapIdentifications(wiff);
  TEST_EQUAL(wiff_ids.at({0}).size(), 1)
  TEST_EQUAL(wiff_ids.at({0})[0].getSpectrumReference(), "96001")
  TEST_EQUAL(wiff_ids.at({1}).size(), 0)
}
END_SECTION

START_SECTION((void annotate(FeatureMap& map, const IdentificationData& ids, bool use_centroid_rt = false, bool use_centroid_mz = false, const PeakMap& spectra = PeakMap())))
{
  // two overlapping features at the first identification
  FeatureMap map;
  for (double mz : {500.0, 500.05})
  {
    Feature feature;
    feature.setRT(100.0);
    feature.setMZ(mz);
    map.push_back(feature);
  }
  // a spectrum whose precursor has no identification, at the second feature
  PeakMap spectra;
  MSSpectrum spectrum;
  spectrum.setRT(101.0);
  spectrum.setNativeID("scan=7");
  Precursor precursor;
  precursor.setMZ(500.14);
  spectrum.setPrecursors({precursor});
  spectra.addSpectrum(spectrum);

  centroidMapper().annotate(map, nativeIDs(), true, true, spectra);
  const auto& data = map.getIdentificationData();
  TEST_EQUAL(map.getDataProcessing().size(), 1)
  TEST_EQUAL(map.getDataProcessing()[0].getSoftware().getName(), "Engine")

  // one identification per spectrum: both features link the same identification
  const auto first = map[0].getLinkedIdentifications(data);
  const auto second = map[1].getLinkedIdentifications(data);
  TEST_EQUAL(first.size(), 1)
  ABORT_IF(first.size() != 1)
  TEST_EQUAL(first[0].matches.size(), 1)
  TEST_EQUAL(second.size(), 2)
  ABORT_IF(second.size() != 2)
  TEST_EQUAL(second[0].query == first[0].query, true)

  // the precursor without identification: an identification without matches that the second feature links
  TEST_EQUAL(second[1].matches.empty(), true)
  TEST_EQUAL(second[1].query->getMatches().empty(), true)
  TEST_EQUAL(second[1].query->data_id, "scan=7")
  TEST_EQUAL(second[1].query->getMetaValue("spectrum_index"), 0)
  TEST_EQUAL(second[1].run->getPrimaryScore().has_value(), false)
  TEST_EQUAL(IdentificationDataAdapter::legacyIdentifier(*second[1].run), first[0].run->getIdentifier())

  // the identification that maps to no feature stays unassigned
  const auto unassigned = map.getUnassignedIdentifications();
  TEST_EQUAL(unassigned.size(), 1)
  ABORT_IF(unassigned.size() != 1)
  TEST_REAL_SIMILAR(*unassigned[0].query->rt, 300.0)

  // export: a peptide identification per linking feature, the precursor's without score type, in one protein run
  const auto exported = IdentificationDataConverter::exportMapIdentifications(map);
  TEST_EQUAL(exported.proteins.size(), 1)
  TEST_EQUAL(exported.at({0}).size(), 1)
  TEST_EQUAL(exported.at({1}).size(), 2)
  ABORT_IF(exported.at({1}).size() != 2)
  TEST_EQUAL(exported.at({1})[0].getScoreType(), "score")
  TEST_EQUAL(exported.at({1})[1].getScoreType(), "")
  TEST_EQUAL(exported.at({1})[1].getIdentifier(), exported.proteins[0].getIdentifier())
  TEST_EQUAL(exported.unassigned.size(), 1)

  // the overload for peptide identifications annotates a map with identification data as identification data
  FeatureMap native;
  native.push_back(map[0]);
  native[0].getIDMatches().clear();
  native[0].getIDQueries().clear();
  native.getIdentificationData().addRun("other");
  std::vector<ProteinIdentification> proteins;
  PeptideIdentificationList peptides;
  IdentificationDataConverter::exportIDs(nativeIDs(), proteins, peptides);
  centroidMapper().annotate(native, peptides, proteins, true, true);
  TEST_EQUAL(native[0].getLinkedIdentifications(native.getIdentificationData()).size(), 1)
}
END_SECTION

START_SECTION((void annotate(ConsensusMap& map, const IdentificationData& ids, bool measure_from_subelements = false, bool annotate_ids_with_subelements = false, const PeakMap& spectra = PeakMap())))
{
  // two consensus features with subelements of maps 0 and 1 at the first identification
  ConsensusMap map;
  for (UInt64 map_index : {0, 1})
  {
    ConsensusFeature feature;
    feature.setRT(100.0);
    feature.setMZ(500.0);
    feature.insert(map_index, Peak2D({100.0, 500.0}, 1.0), map_index);
    map.push_back(feature);
  }

  // shared: both consensus features link the identification
  ConsensusMap shared = map;
  centroidMapper().annotate(shared, nativeIDs(), true, false);
  TEST_EQUAL(shared.getIdentificationData().getRuns()[0].getNumberOfIdentifications(), 2)
  TEST_EQUAL(shared[0].getLinkedIdentifications(shared.getIdentificationData())[0].query
             == shared[1].getLinkedIdentifications(shared.getIdentificationData())[0].query, true)
  TEST_EQUAL(shared.getUnassignedIdentifications().size(), 1)

  // with the map index of the subelement: an identification per assignment, which replaces the one it copies
  centroidMapper().annotate(map, nativeIDs(), true, true);
  const auto& data = map.getIdentificationData();
  TEST_EQUAL(data.getRuns()[0].getNumberOfIdentifications(), 3)
  for (Size i = 0; i < map.size(); ++i)
  {
    const auto linked = map[i].getLinkedIdentifications(data);
    TEST_EQUAL(linked.size(), 1)
    ABORT_IF(linked.size() != 1)
    TEST_EQUAL(linked[0].query->getMetaValue("map_index"), i)
    TEST_EQUAL(linked[0].matches.size(), 1)
    ABORT_IF(linked[0].matches.empty())
    TEST_EQUAL(linked[0].matches[0]->representation, "PEPTIDE")
    TEST_REAL_SIMILAR(*linked[0].run->getScore(linked[0].matches[0]->getId(), *linked[0].run->getPrimaryScore()), 1.0)
  }
  TEST_EQUAL(map.getUnassignedIdentifications().size(), 1)
}
END_SECTION

START_SECTION(([EXTRA] annotate_ids_with_subelements: the identifications of a consensus feature follow the order of its maps))
{
  // the consensus feature has a light (map 0) and a heavy (map 1) subelement; the heavy one is identified first
  ConsensusFeature feature;
  feature.setRT(100.0);
  feature.setMZ(500.0);
  feature.insert(0, Peak2D({100.0, 500.0}, 1.0), 0);
  feature.insert(1, Peak2D({100.0, 504.0}, 1.0), 1);
  ConsensusMap map;
  map.push_back(feature);
  IdentificationData ids;
  auto& run = ids.addRun("search");
  IdentificationData::ScoreDefinition score;
  score.name = "q-value";
  score.higher_better = false;
  run.setPrimaryScore(run.addScore(score));
  const auto source = run.addSource({});
  for (const auto& [mz, sequence] : std::vector<std::pair<double, std::string>> {{504.0, "PEPTIDEK(Label:13C(6)15N(2))"}, {500.0, "PEPTIDEK"}})
  {
    IdentificationData::Observation observation;
    observation.rt = 100.0;
    observation.mz = mz;
    IdentificationData::MatchData match;
    match.representation = sequence;
    match.charge = 2;
    run.addMatch(run.addIdentification(source, observation), match, {0.01});
  }
  centroidMapper().annotate(map, ids, true, true);
  const auto linked = map[0].getLinkedIdentifications(map.getIdentificationData());
  ABORT_IF(linked.size() != 2)
  TEST_EQUAL(linked[0].query->getMetaValue("map_index"), 0)
  TEST_EQUAL(linked[0].matches[0]->representation, "PEPTIDEK")
  TEST_EQUAL(linked[1].query->getMetaValue("map_index"), 1)
  // of the equally good ones, the light one stays
  IDConflictResolverAlgorithm::resolve(map);
  const auto resolved = map[0].getLinkedIdentifications(map.getIdentificationData());
  ABORT_IF(resolved.size() != 1)
  TEST_EQUAL(resolved[0].matches[0]->representation, "PEPTIDEK")
}
END_SECTION

START_SECTION(([EXTRA] parameter 'match_meta_value'))
{
  // three consensus features at the identification: at two FAIMS CVs and without one
  ConsensusMap map;
  for (const std::optional<double> cv : {std::optional<double>(-45.0), std::optional<double>(-65.0), std::optional<double>()})
  {
    ConsensusFeature feature;
    feature.setRT(100.0);
    feature.setMZ(500.0);
    if (cv) feature.setMetaValue(Constants::UserParam::FAIMS_CV, *cv);
    map.push_back(feature);
  }
  std::vector<ProteinIdentification> proteins(1);
  proteins[0].setIdentifier("search");
  PeptideIdentificationList peptides;
  for (const std::optional<double> cv : {std::optional<double>(-45.0), std::optional<double>()})
  {
    PeptideIdentification peptide;
    peptide.setIdentifier("search");
    peptide.setScoreType("score");
    peptide.setRT(100.0);
    peptide.setMZ(500.0);
    peptide.insertHit(PeptideHit(1.0, 1, 2, AASequence::fromString("PEPTIDE")));
    if (cv) peptide.setMetaValue(Constants::UserParam::FAIMS_CV, *cv);
    peptides.push_back(peptide);
  }

  // without it, every identification maps onto every consensus feature
  ConsensusMap all = map;
  centroidMapper().annotate(all, IdentificationDataAdapter::fromLegacy(proteins, peptides));
  for (const auto& feature : all)
  {
    TEST_EQUAL(feature.getLinkedIdentifications(all.getIdentificationData()).size(), 2)
  }

  // with it, only onto those with the same value (or both without one)
  IDMapper mapper = centroidMapper();
  Param p = mapper.getParameters();
  p.setValue("match_meta_value", Constants::UserParam::FAIMS_CV);
  mapper.setParameters(p);
  mapper.annotate(map, IdentificationDataAdapter::fromLegacy(proteins, peptides));
  const auto& data = map.getIdentificationData();
  const auto first = map[0].getLinkedIdentifications(data);
  ABORT_IF(first.size() != 1)
  TEST_REAL_SIMILAR((double)first[0].query->getMetaValue(Constants::UserParam::FAIMS_CV), -45.0)
  TEST_EQUAL(map[1].getLinkedIdentifications(data).empty(), true)
  const auto third = map[2].getLinkedIdentifications(data);
  ABORT_IF(third.size() != 1)
  TEST_EQUAL(third[0].query->metaValueExists(Constants::UserParam::FAIMS_CV), false)

  // feature maps as well
  FeatureMap features;
  for (const std::optional<double> cv : {std::optional<double>(-45.0), std::optional<double>(-65.0)})
  {
    Feature feature;
    feature.setRT(100.0);
    feature.setMZ(500.0);
    if (cv) feature.setMetaValue(Constants::UserParam::FAIMS_CV, *cv);
    features.push_back(feature);
  }
  mapper.annotate(features, IdentificationDataAdapter::fromLegacy(proteins, peptides), true, true);
  TEST_EQUAL(features[0].getLinkedIdentifications(features.getIdentificationData()).size(), 1)
  TEST_EQUAL(features[1].getLinkedIdentifications(features.getIdentificationData()).empty(), true)
  TEST_EQUAL(features.getUnassignedIdentifications().size(), 1)
}
END_SECTION

START_SECTION([EXTRA] bool isMatch_(const double rt_distance, const double mz_theoretical, const double mz_observed) const)
  IDMapper2 mapper;
  TEST_EQUAL(mapper.isMatch2_(1, 1000, 1000.001), true)
  Param p = mapper.getParameters();
  p.setValue("mz_tolerance", 3.0);
  mapper.setParameters(p);
  TEST_EQUAL(mapper.isMatch2_(4, 1000, 1000.0028), true)
  TEST_EQUAL(mapper.isMatch2_(4, 1000, 1000.004), false)
  TEST_EQUAL(mapper.isMatch2_(4, 1000, 999.9972), true)
  TEST_EQUAL(mapper.isMatch2_(4, 1000, 999.996), false)
  p.setValue("mz_measure","Da");
  mapper.setParameters(p);
  TEST_EQUAL(mapper.isMatch2_(5, 999, 1002), true)
  TEST_EQUAL(mapper.isMatch2_(5, 999, 1002.1), false)
END_SECTION


/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

/// check the temporary files written above against their XML schema (types without a validator are skipped)
VALIDATE_TMP_FILES

END_TEST
