// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Hendrik Weisser $
// $Authors: Hendrik Weisser $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

#include <OpenMS/ANALYSIS/MAPMATCHING/MapAlignmentAlgorithmIdentification.h>
#include <OpenMS/FORMAT/IdXMLFile.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/METADATA/ID/IdentificationDataConverter.h>

#include <functional>
#include <iostream>
#include <tuple>

using namespace std;
using namespace OpenMS;

/////////////////////////////////////////////////////////////

START_TEST(MapAlignmentAlgorithmIdentification, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////


MapAlignmentAlgorithmIdentification* ptr = nullptr;
MapAlignmentAlgorithmIdentification* nullPointer = nullptr;
START_SECTION((MapAlignmentAlgorithmIdentification()))
	ptr = new MapAlignmentAlgorithmIdentification();
	TEST_NOT_EQUAL(ptr, nullPointer)
END_SECTION


START_SECTION((virtual ~MapAlignmentAlgorithmIdentification()))
	delete ptr;
END_SECTION

vector<PeptideIdentificationList > peptides(2);
vector<ProteinIdentification> proteins;
IdXMLFile().load(OPENMS_GET_TEST_DATA_PATH("MapAlignmentAlgorithmIdentification_test_1.idXML"),	proteins, peptides[0]);
IdXMLFile().load(OPENMS_GET_TEST_DATA_PATH("MapAlignmentAlgorithmIdentification_test_2.idXML"),	proteins, peptides[1]);

MapAlignmentAlgorithmIdentification aligner;
aligner.setLogType(ProgressLogger::CMD);
Param params = aligner.getParameters();
params.setValue("peptide_score_threshold", 0.0);
aligner.setParameters(params);
vector<double> reference_rts; // needed later

START_SECTION((template <typename DataType> void align(std::vector<DataType>& data, std::vector<TransformationDescription>& transformations, Int reference_index = -1)))
{
  // alignment without reference, to a consensus of the input maps:
  Param consensus_params = params;
  consensus_params.setValue("auto_reference", "consensus");
  aligner.setParameters(consensus_params);
	vector<TransformationDescription> transforms;
	aligner.align(peptides, transforms);

  TEST_EQUAL(transforms.size(), 2);
  TEST_EQUAL(transforms[0].getDataPoints().size(), 10);
  TEST_EQUAL(transforms[1].getDataPoints().size(), 10);

  reference_rts.reserve(10);
  for (Size i = 0; i < transforms[0].getDataPoints().size(); ++i)
  {
    // both RT transforms should map to a common RT scale:
    TEST_REAL_SIMILAR(transforms[0].getDataPoints()[i].second,
                      transforms[1].getDataPoints()[i].second);
    reference_rts.push_back(transforms[0].getDataPoints()[i].first);
  }
  aligner.setParameters(params); // back to the default ("best_run")

  // alignment with internal reference:
  transforms.clear();
  aligner.align(peptides, transforms, 0);

  TEST_EQUAL(transforms.size(), 2);
  TEST_EQUAL(transforms[0].getModelType(), "identity");
  TEST_EQUAL(transforms[1].getDataPoints().size(), 10);

  map<std::string, double> rts_second; // RTs in the second map, per sequence
  for (Size i = 0; i < transforms[1].getDataPoints().size(); ++i)
  {
    // RT transform should map to RT scale of the reference:
    TEST_REAL_SIMILAR(transforms[1].getDataPoints()[i].second,
                      reference_rts[i]);
    rts_second[transforms[1].getDataPoints()[i].note] =
      transforms[1].getDataPoints()[i].first;
  }

  // alignment without reference, to the map that shares the most sequences
  // with every other map - with two maps a tie, and both have ten sequences,
  // so the first map is used:
  transforms.clear();
  aligner.align(peptides, transforms);

  TEST_EQUAL(transforms.size(), 2);
  TEST_EQUAL(transforms[0].getModelType(), "identity");
  TEST_EQUAL(transforms[1].getDataPoints().size(), 10);
  for (Size i = 0; i < transforms[1].getDataPoints().size(); ++i)
  {
    TEST_REAL_SIMILAR(transforms[1].getDataPoints()[i].second,
                      reference_rts[i]);
  }

  // with one ID less in the first map, the second one (more IDs) wins the tie:
  vector<PeptideIdentificationList> fewer_in_first = peptides;
  fewer_in_first[0].erase(fewer_in_first[0].begin());
  transforms.clear();
  aligner.align(fewer_in_first, transforms);

  TEST_EQUAL(transforms.size(), 2);
  TEST_EQUAL(transforms[0].getDataPoints().size(), 9);
  TEST_EQUAL(transforms[1].getModelType(), "identity");
  for (const auto& point : transforms[0].getDataPoints())
  {
    // RT transform should map to RT scale of the second map:
    TEST_REAL_SIMILAR(point.second, rts_second[point.note]);
  }

  // the reference picked in one call must not carry over into the next one
  // (it would be used as an external reference, so no map would get the
  // identity transformation):
  transforms.clear();
  aligner.align(peptides, transforms);

  TEST_EQUAL(transforms.size(), 2);
  TEST_EQUAL(transforms[0].getModelType(), "identity");
  TEST_EQUAL(transforms[1].getDataPoints().size(), 10);

  // algorithm works the same way for other input data types -> no extra tests
}
END_SECTION


START_SECTION([EXTRA] repeated align() with internal reference does not leak stale reference state)
{
  // Regression: checkParameters_ used to inspect reference_ left over from a
  // previous align() call when the user asked for an internal reference, so
  // the effective run count was inflated by 1 on every subsequent call. With
  // min_run_occur larger than the actual number of input maps, the cap that
  // normally clamps it to the run count no longer fired, and the per-sequence
  // filter in computeTransformations_ dropped every peptide -> identity
  // transforms. Two consecutive calls with the same inputs must therefore
  // produce identical, non-empty alignments.
  MapAlignmentAlgorithmIdentification repeat_aligner;
  repeat_aligner.setLogType(ProgressLogger::CMD);
  Param repeat_params = repeat_aligner.getParameters();
  // Force the cap path: min_run_occur (3) > data.size() (2).
  repeat_params.setValue("min_run_occur", 3);
  repeat_aligner.setParameters(repeat_params);

  vector<TransformationDescription> first_transforms;
  repeat_aligner.align(peptides, first_transforms, 0);
  vector<TransformationDescription> second_transforms;
  repeat_aligner.align(peptides, second_transforms, 0);

  TEST_EQUAL(first_transforms.size(), 2);
  TEST_EQUAL(second_transforms.size(), 2);
  TEST_EQUAL(first_transforms[0].getModelType(), "identity"); // reference map
  TEST_EQUAL(second_transforms[0].getModelType(), "identity");
  const auto& first_points = first_transforms[1].getDataPoints();
  const auto& second_points = second_transforms[1].getDataPoints();
  TEST_NOT_EQUAL(first_points.size(), 0);
  TEST_EQUAL(second_points.size(), first_points.size());
  for (Size i = 0; i < first_points.size(); ++i)
  {
    TEST_REAL_SIMILAR(second_points[i].first, first_points[i].first);
    TEST_REAL_SIMILAR(second_points[i].second, first_points[i].second);
  }
  for (Size i = 0; i < first_transforms[1].getDataPoints().size(); ++i)
  {
    TEST_REAL_SIMILAR(second_transforms[1].getDataPoints()[i].first,
                      first_transforms[1].getDataPoints()[i].first);
    TEST_REAL_SIMILAR(second_transforms[1].getDataPoints()[i].second,
                      first_transforms[1].getDataPoints()[i].second);
  }
}
END_SECTION


START_SECTION([EXTRA] the automatic reference shares IDs with every other input)
{
  const std::string residues = "ACDEFGHIKLMNPQRSTVWY";
  auto sequence = [&residues](Size i)
  {
    return "PEPTIDE" + std::string(1, residues[i / 20]) + residues[i % 20];
  };
  auto add_id = [](PeptideIdentificationList& run, const std::string& seq, double rt)
  {
    PeptideHit hit;
    hit.setSequence(AASequence::fromString(seq));
    hit.setScore(1.0);
    PeptideIdentification pep;
    pep.setRT(rt);
    pep.setHits({hit});
    run.push_back(pep);
  };

  // A has the most IDs (20 shared with B, 40 only its own), but shares none
  // with C; B shares 20 with each of the others, so it becomes the reference:
  vector<PeptideIdentificationList> runs(3);
  for (Size i = 0; i < 20; ++i)
  {
    double rt = 100.0 + 30.0 * i;
    add_id(runs[0], sequence(i), rt);
    add_id(runs[1], sequence(i), rt + 10.0);
    add_id(runs[1], sequence(20 + i), rt + 10.0);
    add_id(runs[2], sequence(20 + i), rt + 50.0);
  }
  for (Size i = 0; i < 40; ++i)
  {
    add_id(runs[0], sequence(40 + i), 100.0 + 15.0 * i);
  }

  MapAlignmentAlgorithmIdentification auto_aligner;
  vector<TransformationDescription> transforms;
  auto_aligner.align(runs, transforms);

  TEST_EQUAL(transforms.size(), 3);
  TEST_EQUAL(transforms[0].getDataPoints().size(), 20);
  TEST_EQUAL(transforms[1].getModelType(), "identity");
  TEST_EQUAL(transforms[2].getDataPoints().size(), 20);
  for (TransformationDescription& trafo : transforms)
  {
    trafo.fitModel("b_spline"); // throws if a run has too few data points
  }

  // each pair of runs shares only one sequence, so no run can be the
  // reference for both others - the runs are aligned to a consensus instead:
  vector<PeptideIdentificationList> sparse(3);
  add_id(sparse[0], sequence(0), 100.0);
  add_id(sparse[1], sequence(0), 110.0);
  add_id(sparse[1], sequence(1), 200.0);
  add_id(sparse[2], sequence(1), 250.0);
  add_id(sparse[2], sequence(2), 300.0);
  add_id(sparse[0], sequence(2), 290.0);

  transforms.clear();
  auto_aligner.align(sparse, transforms);

  TEST_EQUAL(transforms.size(), 3);
  for (const TransformationDescription& trafo : transforms)
  {
    TEST_EQUAL(trafo.getDataPoints().size(), 2);
  }
}
END_SECTION


START_SECTION([EXTRA] other references or a consensus if the automatic reference provides too few alignment points)
{
  const std::string residues = "ACDEFGHIKLMNPQRSTVWY";
  auto sequence = [&residues](Size i)
  {
    return "PEPTIDE" + std::string(1, residues[i / 20]) + residues[i % 20];
  };
  auto add_id = [](PeptideIdentificationList& run, const std::string& seq, double rt)
  {
    PeptideHit hit;
    hit.setSequence(AASequence::fromString(seq));
    hit.setScore(1.0);
    PeptideIdentification pep;
    pep.setRT(rt);
    pep.setHits({hit});
    run.push_back(pep);
  };

  // four runs, each pair shares four sequences that no other run has: any run
  // as reference gives the others only four points each, while a consensus
  // gives every run all of its twelve sequences:
  vector<PeptideIdentificationList> runs(4);
  Size pair_index = 0;
  for (Size i = 0; i < 4; ++i)
  {
    for (Size j = i + 1; j < 4; ++j, ++pair_index)
    {
      for (Size k = 0; k < 4; ++k)
      {
        Size s = 4 * pair_index + k;
        add_id(runs[i], sequence(s), 100.0 + 30.0 * s + 10.0 * i);
        add_id(runs[j], sequence(s), 100.0 + 30.0 * s + 10.0 * j);
      }
    }
  }

  MapAlignmentAlgorithmIdentification fallback_aligner;
  vector<TransformationDescription> transforms;
  fallback_aligner.align(runs, transforms);

  TEST_EQUAL(transforms.size(), 4);
  for (const TransformationDescription& trafo : transforms)
  {
    TEST_EQUAL(trafo.getDataPoints().size(), 12);
  }

  // four points are enough if the threshold says so - then the first run
  // (tie) stays the reference:
  Param fallback_params = fallback_aligner.getParameters();
  fallback_params.setValue("auto_reference_min_points", 4);
  fallback_aligner.setParameters(fallback_params);
  transforms.clear();
  fallback_aligner.align(runs, transforms);

  TEST_EQUAL(transforms.size(), 4);
  TEST_EQUAL(transforms[0].getModelType(), "identity");
  for (Size i = 1; i < 4; ++i)
  {
    TEST_EQUAL(transforms[i].getDataPoints().size(), 4);
  }

  // a run with few IDs overall can't get enough points from any reference, so
  // the first choice is kept:
  vector<PeptideIdentificationList> with_sparse(3);
  for (Size s = 0; s < 33; ++s)
  {
    add_id(with_sparse[0], sequence(s), 100.0 + 30.0 * s);
    add_id(with_sparse[1], sequence(s), 110.0 + 30.0 * s);
    if (s >= 30) add_id(with_sparse[2], sequence(s), 150.0 + 30.0 * s);
  }
  MapAlignmentAlgorithmIdentification sparse_aligner;
  transforms.clear();
  sparse_aligner.align(with_sparse, transforms);

  TEST_EQUAL(transforms.size(), 3);
  TEST_EQUAL(transforms[0].getModelType(), "identity");
  TEST_EQUAL(transforms[1].getDataPoints().size(), 33);
  TEST_EQUAL(transforms[2].getDataPoints().size(), 3);

  // such a sparse run (D) must not hide another run (B) that a different
  // reference can give enough points: with sequence sets X (30), Y (5),
  // W (30), Z (2) and U (100), every run shares at least two sequences with
  // every other, and A (most IDs) is the first choice, but gives B only 7
  // points - C gives A and B 32 each:
  const Size x = 0, y = 30, w = 35, z = 65, u = 67, n_seqs = 167;
  vector<PeptideIdentificationList> sparse_and_short(4);
  const double offsets[] = {0.0, 180.0, 60.0, 90.0};
  auto add_range = [&](Size run, Size from, Size to)
  {
    for (Size s = from; s < to; ++s)
    {
      add_id(sparse_and_short[run], sequence(s), 300.0 + 50.0 * (s % 67) + offsets[run]);
    }
  };
  add_range(0, x, w); // A: X + Y
  add_range(0, z, n_seqs); // A: Z + U
  add_range(1, y, u); // B: Y + W + Z
  add_range(2, x, y); // C: X
  add_range(2, w, u); // C: W + Z
  add_range(3, z, u); // D: Z
  MapAlignmentAlgorithmIdentification switch_aligner;
  transforms.clear();
  switch_aligner.align(sparse_and_short, transforms);

  TEST_EQUAL(transforms.size(), 4);
  TEST_EQUAL(transforms[0].getDataPoints().size(), 32);
  TEST_EQUAL(transforms[1].getDataPoints().size(), 32);
  TEST_EQUAL(transforms[2].getModelType(), "identity");
  TEST_EQUAL(transforms[3].getDataPoints().size(), 2);

  // the choice considers outliers ("max_rt_shift"): with the same 100
  // sequences in four runs, shifted by 0, 240, 480 and 0 seconds, the first
  // run leaves the third without points (shift over 10% of the RT range);
  // the second run gives every run all points:
  vector<PeptideIdentificationList> shifted(4);
  const double shifts[] = {0.0, 240.0, 480.0, 0.0};
  for (Size run = 0; run < 4; ++run)
  {
    for (Size s = 0; s < 100; ++s)
    {
      add_id(shifted[run], sequence(s), 300.0 + 30.0 * s + shifts[run]);
    }
  }
  MapAlignmentAlgorithmIdentification shift_aligner;
  Param shift_params = shift_aligner.getParameters();
  shift_params.setValue("max_rt_shift", 0.1);
  shift_aligner.setParameters(shift_params);
  transforms.clear();
  shift_aligner.align(shifted, transforms);

  TEST_EQUAL(transforms.size(), 4);
  TEST_EQUAL(transforms[0].getDataPoints().size(), 100);
  TEST_EQUAL(transforms[1].getModelType(), "identity");
  TEST_EQUAL(transforms[2].getDataPoints().size(), 100);
  TEST_EQUAL(transforms[3].getDataPoints().size(), 100);
}
END_SECTION


START_SECTION([EXTRA] align() of feature and consensus maps uses their identifications as identification data)
{
  vector<vector<ProteinIdentification>> runs(2);
  vector<PeptideIdentificationList> ids(2);
  IdXMLFile().load(OPENMS_GET_TEST_DATA_PATH("MapAlignmentAlgorithmIdentification_test_1.idXML"), runs[0], ids[0]);
  IdXMLFile().load(OPENMS_GET_TEST_DATA_PATH("MapAlignmentAlgorithmIdentification_test_2.idXML"), runs[1], ids[1]);
  vector<TransformationDescription> expected;
  aligner.align(ids, expected, 0);
  ABORT_IF(expected.size() != 2 || expected[1].getDataPoints().empty())
  // the data points of the second map, as "sequence:RT->reference RT" (shifted by @p offset)
  auto points = [](const TransformationDescription& transform, double offset) {
    vector<std::string> result;
    for (const auto& point : transform.getDataPoints())
      result.push_back(point.note + ":" + StringUtils::toStr(point.first + offset) + "->" + StringUtils::toStr(point.second + offset));
    return ListUtils::concatenate(result, ",");
  };

  // the identifications unassigned: same data points as with the peptide identifications
  // (a map needs a feature, else it counts as empty, see setReference())
  vector<FeatureMap> maps(2);
  vector<ConsensusMap> consensus(2);
  for (Size i = 0; i < 2; ++i)
  {
    MapPeptideIdentifications unassigned;
    unassigned.proteins = runs[i];
    unassigned.unassigned = ids[i];
    maps[i].push_back(Feature());
    IdentificationDataConverter::importMapIdentifications(maps[i], unassigned);
    consensus[i].push_back(ConsensusFeature());
    IdentificationDataConverter::importMapIdentifications(consensus[i], unassigned);
  }
  TEST_FALSE(maps[0].getIdentificationData().empty())
  vector<TransformationDescription> transforms;
  aligner.align(maps, transforms, 0);
  TEST_EQUAL(points(transforms[1], 0), points(expected[1], 0))
  transforms.clear();
  aligner.align(consensus, transforms, 0);
  TEST_EQUAL(points(transforms[1], 0), points(expected[1], 0))
  // the map as reference:
  aligner.setReference(maps[0]);
  transforms.clear();
  aligner.align(vector<FeatureMap>(1, maps[1]), transforms);
  TEST_EQUAL(points(transforms[0], 0), points(expected[1], 0))
  aligner.setReference(FeatureMap());

  // each identification on a feature 10 s later: with feature RTs, the data points move by 10 s
  for (Size i = 0; i < 2; ++i)
  {
    maps[i] = FeatureMap();
    MapPeptideIdentifications on_features;
    on_features.proteins = runs[i];
    for (const auto& id : ids[i])
    {
      Feature feature;
      feature.setRT(id.getRT() + 10);
      feature.setUniqueId();
      on_features.features[{maps[i].size()}].push_back(id);
      maps[i].push_back(feature);
    }
    IdentificationDataConverter::importMapIdentifications(maps[i], on_features);
  }
  Param feature_rt = params;
  feature_rt.setValue("use_feature_rt", "true");
  aligner.setParameters(feature_rt);
  transforms.clear();
  aligner.align(maps, transforms, 0);
  TEST_EQUAL(points(transforms[1], 0), points(expected[1], 10))
  // without feature RTs, the identification RTs count
  aligner.setParameters(params);
  transforms.clear();
  aligner.align(maps, transforms, 0);
  TEST_EQUAL(points(transforms[1], 0), points(expected[1], 0))
}
END_SECTION

START_SECTION((void reduceIdentifications(FeatureMap& map) const))
{
  // Two maps with different scores: features with identifications (two of the first feature), and an unassigned one
  const std::vector<std::string> sequences = {"PEPTIDEK", "PEPTIDER", "ELVISLIVESK", "DLGEEHFK", "LVNELTEFAK", "YLYEIAR", "AEFVEVTK", "QTALVELLK"};
  std::vector<FeatureMap> maps(2);
  for (Size i = 0; i < 2; ++i)
  {
    auto& run = maps[i].getIdentificationData().addRun("search");
    IdentificationData::ScoreDefinition score;
    score.name = i == 0 ? "hyperscore" : "expect";
    score.higher_better = i == 0;
    run.setPrimaryScore(run.addScore(score));
    const auto source = run.addSource({});
    const auto add = [&](double rt, const std::string& sequence, double good) {
      IdentificationData::Observation observation;
      observation.rt = rt;
      const auto query = run.addIdentification(source, observation);
      IdentificationData::MatchData match;
      match.charge = 2;
      match.representation = "SECQNDBEST";
      run.addMatch(query, match, {i == 0 ? good - 1.0 : 11.0 - good});
      match.representation = sequence;
      run.addMatch(query, match, {i == 0 ? good : 10.0 - good});
      return IdentificationData::QueryReference {run.getUuid(), query};
    };
    for (Size j = 0; j < sequences.size(); ++j)
    {
      Feature feature;
      feature.setUniqueId();
      feature.setRT(100.0 * double(j + 1) + 7.0 * double(i * j));
      const auto link = [&](const IdentificationData::QueryReference& query) {
        feature.addIDQuery(query);
        for (const auto& match : run.getIdentification(query.query).getMatches()) feature.addIDMatch({run.getUuid(), match.getId()});
      };
      link(add(feature.getRT() + 2.0, sequences[j], j == 3 ? 4.0 : 9.0)); // one fails the cut-off in both maps
      if (j == 0) link(add(feature.getRT() + 1.0, "OTHERPEPTIDEK", 9.0));
      maps[i].push_back(feature);
    }
    add(950.0 + 60.0 * double(i), "HLVDEPQNLIK", 9.0);
  }
  auto combined = maps[0];
  TEST_EXCEPTION(Exception::IncompatibleScores, combined += maps[1])

  const auto points = [](const std::vector<TransformationDescription>& transforms) {
    std::vector<std::string> result;
    for (const auto& transform : transforms)
      for (const auto& point : transform.getDataPoints())
        result.push_back(point.note + ":" + StringUtils::toStr(point.first) + "->" + StringUtils::toStr(point.second));
    return ListUtils::concatenate(result, ",");
  };
  // in both score directions, a score of 5 is the cut-off
  for (const auto& [use_feature_rt, score_cutoff] : std::vector<std::pair<std::string, std::string>> {{"false", "false"}, {"false", "true"}, {"true", "false"}, {"true", "true"}})
  {
    MapAlignmentAlgorithmIdentification algorithm;
    Param p = algorithm.getParameters();
    p.setValue("use_feature_rt", use_feature_rt);
    p.setValue("score_cutoff", score_cutoff);
    p.setValue("min_score", 5.0);
    algorithm.setParameters(p);
    std::vector<TransformationDescription> expected, reduced;
    algorithm.align(maps, expected, 0);
    auto copies = maps;
    for (auto& map : copies) algorithm.reduceIdentifications(map);
    algorithm.align(copies, reduced, 0);
    ABORT_IF(expected.size() != 2)
    // the sequences of the features (of the first one, "OTHERPEPTIDEK" is closer in RT), those that pass
    const Size n_sequences = sequences.size() - (score_cutoff == "true" ? 1 : 0) + (use_feature_rt == "false" ? 2 : 0);
    TEST_EQUAL(expected[1].getDataPoints().size(), n_sequences)
    TEST_EQUAL(points(reduced), points(expected))
    // one match per identification, and the maps can be combined
    const auto& run = copies[0].getIdentificationData().getRuns()[0];
    TEST_EQUAL(run.getNumberOfMatches(), run.getNumberOfIdentifications())
    copies[0] += copies[1];
    TEST_EQUAL(copies[0].size(), 2 * sequences.size())
  }
}
END_SECTION


START_SECTION(([EXTRA] 'score_cutoff' filters identifications in their score direction))
{
  const std::vector<std::string> sequences = {"PEPTIDEK", "PEPTIDER", "ELVISLIVESK", "DLGEEHFK", "LVNELTEFAK",
                                              "YLYEIAR", "AEFVEVTK", "QTALVELLK", "HLVDEPQNLIK", "GACLLPK"};
  const auto identification = [](const std::string& sequence, double rt, const std::string& score_type, bool higher_better, double score)
  {
    PeptideIdentification peptide;
    peptide.setRT(rt);
    peptide.setMZ(500.0);
    peptide.setScoreType(score_type);
    peptide.setHigherScoreBetter(higher_better);
    peptide.setIdentifier("search");
    peptide.insertHit(PeptideHit(score, 1, 2, AASequence::fromString(sequence)));
    return peptide;
  };
  MapAlignmentAlgorithmIdentification cutoff_aligner;
  Param cutoff_params = cutoff_aligner.getParameters();
  cutoff_params.setValue("score_cutoff", "true");
  cutoff_params.setValue("min_score", 0.05);
  cutoff_aligner.setParameters(cutoff_params);

  // peptide identifications (idXML input): the second run has one PEP above the cut-off
  std::vector<PeptideIdentificationList> runs(2);
  for (Size i = 0; i < sequences.size(); ++i)
  {
    const double rt = 100.0 * double(i + 1);
    runs[0].push_back(identification(sequences[i], rt, "Posterior Error Probability", false, 0.01));
    runs[1].push_back(identification(sequences[i], rt + 10.0, "Posterior Error Probability", false, i + 1 == sequences.size() ? 0.5 : 0.01));
  }
  std::vector<TransformationDescription> transforms;
  cutoff_aligner.align(runs, transforms, 0);
  ABORT_IF(transforms.size() != 2)
  // the identification above the cut-off is not an alignment point (it was before the cut-off applied to idXML input)
  TEST_EQUAL(transforms[1].getDataPoints().size(), sequences.size() - 1)
  for (const auto& point : transforms[1].getDataPoints())
  {
    TEST_REAL_SIMILAR(point.first - point.second, 10.0)
  }

  // feature maps: their identifications are identification data, whose runs share one primary score, so its
  // direction applies to all of them; the first feature of the second map has no identification at all
  const auto feature_map = [&](double shift, bool unidentified_first, const std::function<PeptideIdentification(Size, double)>& identify)
  {
    FeatureMap map;
    MapPeptideIdentifications identifications;
    identifications.proteins.resize(1);
    identifications.proteins[0].setIdentifier("search");
    if (unidentified_first)
    {
      Feature unidentified;
      unidentified.setRT(50.0 + shift);
      unidentified.setMZ(400.0);
      map.push_back(unidentified);
    }
    for (Size i = 0; i < sequences.size(); ++i)
    {
      Feature feature;
      feature.setRT(100.0 * double(i + 1) + shift);
      feature.setMZ(500.0 + double(i));
      feature.setUniqueId();
      identifications.features[{map.size()}].push_back(identify(i, feature.getRT()));
      map.push_back(feature);
    }
    IdentificationDataConverter::importMapIdentifications(map, identifications);
    return map;
  };
  // in either direction, all identifications pass the cut-off (none would in the other direction)
  for (const auto& [score_type, higher_better, score] : std::vector<std::tuple<std::string, bool, double>>{
         {"Posterior Error Probability", false, 0.01}, {"hyperscore", true, 30.0}})
  {
    // init-captures: Clang cannot capture a structured binding with OpenMP enabled
    const auto identify = [&, &type = score_type, higher = higher_better, cutoff = score](Size i, double rt)
    {
      return identification(sequences[i], rt, type, higher, cutoff);
    };
    std::vector<FeatureMap> maps = {feature_map(0.0, false, identify), feature_map(10.0, true, identify)};
    cutoff_aligner.align(maps, transforms, 0);
    ABORT_IF(transforms.size() != 2)
    TEST_EQUAL(transforms[1].getDataPoints().size(), sequences.size())
    for (const auto& point : transforms[1].getDataPoints())
    {
      TEST_REAL_SIMILAR(point.first - point.second, 10.0)
    }
  }
  // a map cannot mix score directions: the import rejects identifications whose scores differ (cf. the score contract)
  const auto mixed = [&](Size i, double rt)
  {
    return i == 0 ? identification(sequences[i], rt, "hyperscore", true, 30.0)
                  : identification(sequences[i], rt, "Posterior Error Probability", false, 0.01);
  };
  TEST_EXCEPTION(Exception::InvalidValue, feature_map(0.0, false, mixed))

  // with 'use_feature_rt', a feature whose identifications all fail the cut-off is no alignment point (its RT was
  // stored under an empty sequence, which such features of the other maps shared)
  cutoff_params.setValue("use_feature_rt", "true");
  cutoff_aligner.setParameters(cutoff_params);
  const auto failing_last = [&](Size i, double rt)
  {
    return identification(sequences[i], rt, "Posterior Error Probability", false, i + 1 == sequences.size() ? 0.5 : 0.01);
  };
  std::vector<FeatureMap> maps = {feature_map(0.0, false, failing_last), feature_map(10.0, false, failing_last)};
  cutoff_aligner.align(maps, transforms, 0);
  ABORT_IF(transforms.size() != 2)
  TEST_EQUAL(transforms[1].getDataPoints().size(), sequences.size() - 1)
}
END_SECTION

START_SECTION((template <typename DataType> void setReference(DataType& data)))
{
  // alignment with external reference:
  aligner.setReference(peptides[0]);
  peptides.erase(peptides.begin());

  vector<TransformationDescription> transforms;
  aligner.align(peptides, transforms);

  TEST_EQUAL(transforms.size(), 1);
  TEST_EQUAL(transforms[0].getDataPoints().size(), 10);

  for (Size i = 0; i < transforms[0].getDataPoints().size(); ++i)
  {
    // RT transform should map to RT scale of the reference:
    TEST_REAL_SIMILAR(transforms[0].getDataPoints()[i].second,
                      reference_rts[i]);
  }
}
END_SECTION


START_SECTION(([EXTRA] setReference() filters the reference with 'min_score', as align() does))
{
  // Feature maps whose identifications have lower-is-better scores. The last one of the reference is above the cut-off.
  const std::vector<std::string> sequences = {"PEPTIDEK", "PEPTIDER", "ELVISLIVESK", "DLGEEHFK", "LVNELTEFAK",
                                              "YLYEIAR", "AEFVEVTK", "QTALVELLK", "HLVDEPQNLIK", "GACLLPK"};
  const auto feature_map = [&](double shift, double last_score) {
    FeatureMap map;
    MapPeptideIdentifications identifications;
    identifications.proteins.resize(1);
    identifications.proteins[0].setIdentifier("search");
    for (Size i = 0; i < sequences.size(); ++i)
    {
      Feature feature;
      feature.setRT(100.0 * double(i + 1) + shift);
      feature.setMZ(500.0 + double(i));
      feature.setUniqueId();
      PeptideIdentification peptide;
      peptide.setIdentifier("search");
      peptide.setRT(feature.getRT());
      peptide.setMZ(feature.getMZ());
      peptide.setScoreType("Posterior Error Probability");
      peptide.setHigherScoreBetter(false);
      peptide.insertHit(PeptideHit(i + 1 == sequences.size() ? last_score : 0.01, 1, 2, AASequence::fromString(sequences[i])));
      identifications.features[{i}].push_back(peptide);
      map.push_back(feature);
    }
    IdentificationDataConverter::importMapIdentifications(map, identifications);
    return map;
  };
  MapAlignmentAlgorithmIdentification cutoff_aligner;
  Param cutoff_params = cutoff_aligner.getParameters();
  cutoff_params.setValue("score_cutoff", "true");
  cutoff_params.setValue("min_score", 0.05);
  cutoff_aligner.setParameters(cutoff_params);
  // setReference() is called before align(), so 'min_score' was not read yet: the reference kept no identification
  // (none has a score of at most 0) and setReference() threw
  cutoff_aligner.setReference(feature_map(0.0, 0.5));
  std::vector<FeatureMap> maps = {feature_map(10.0, 0.01)};
  std::vector<TransformationDescription> transforms;
  cutoff_aligner.align(maps, transforms);
  ABORT_IF(transforms.size() != 1)
  // the identifications of the reference within the cut-off: all but the last
  TEST_EQUAL(transforms[0].getDataPoints().size(), sequences.size() - 1)
  for (const auto& point : transforms[0].getDataPoints())
  {
    TEST_REAL_SIMILAR(point.first - point.second, 10.0)
  }
}
END_SECTION

START_SECTION(([EXTRA] setReference() tells adducts apart according to 'use_adducts', as align() does))
{
  // identifications of oligos, all with a sodium adduct
  const std::vector<std::string> sequences = {"ACGU", "AACCGGUU", "GGGAAA", "UUUCCC", "ACACAC"};
  const auto id_data = [&](double shift) {
    IdentificationData data;
    auto& run = data.addRun("NASE", IdentificationData::MoleculeKind::OLIGONUCLEOTIDE);
    IdentificationData::ScoreDefinition hyperscore;
    hyperscore.name = "hyperscore";
    run.setPrimaryScore(run.addScore(hyperscore));
    IdentificationData::SourceFile file;
    file.path = "test.mzML";
    const auto source = run.addSource(file);
    for (Size i = 0; i < sequences.size(); ++i)
    {
      IdentificationData::Observation observation;
      observation.data_id = "scan=" + StringUtils::toStr(i + 1);
      observation.rt = 100.0 * double(i + 1) + shift;
      observation.mz = 500.0 + double(i);
      IdentificationData::MatchData match;
      match.encoding = IdentificationData::Encoding::NA_SEQUENCE;
      match.representation = sequences[i];
      match.charge = -2;
      // the adduct of the ion, as NucleicAcidSearchEngine stores "Na:+" for charge -2: [M+Na-3H]2-
      match.details.emplace().adduct = AdductInfo("Na:+", EmpiricalFormula("Na") + EmpiricalFormula("H") * -3, -2);
      run.addMatch(run.addIdentification(source, observation), match, {10.0});
    }
    return data;
  };
  // 'use_adducts' is "true" by default; setReference() is called before align(), which read it so far
  MapAlignmentAlgorithmIdentification adduct_aligner;
  adduct_aligner.setReference(id_data(0.0));
  std::vector<IdentificationData> inputs;
  inputs.push_back(id_data(10.0));
  std::vector<TransformationDescription> transforms;
  adduct_aligner.align(inputs, transforms);
  ABORT_IF(transforms.size() != 1)
  // the reference and the input share all adducted oligos
  TEST_EQUAL(transforms[0].getDataPoints().size(), sequences.size())
  for (const auto& point : transforms[0].getDataPoints())
  {
    TEST_REAL_SIMILAR(point.first - point.second, 10.0)
  }
}
END_SECTION

START_SECTION(([EXTRA] identification data: of tied candidates, the one in value order is aligned, whatever their order))
{
  using ID = IdentificationData;
  // one candidate per spectrum, except a tie at the last spectrum (in the given order)
  const auto id_data = [](double shift, const std::vector<std::vector<std::string>>& candidates) {
    ID data;
    auto& run = data.addRun("search");
    ID::ScoreDefinition hyperscore;
    hyperscore.name = "hyperscore";
    run.setPrimaryScore(run.addScore(hyperscore));
    const auto source = run.addSource({});
    for (Size i = 0; i < candidates.size(); ++i)
    {
      ID::Observation observation;
      observation.data_id = "scan=" + StringUtils::toStr(i + 1);
      observation.rt = 100.0 * double(i + 1) + shift;
      const auto query = run.addIdentification(source, observation);
      for (const auto& sequence : candidates[i])
      {
        ID::MatchData match;
        match.representation = sequence;
        match.charge = 2;
        run.addMatch(query, match, {10.0});
      }
    }
    return data;
  };
  const std::vector<std::vector<std::string>> reference = {{"PEPTIDEA"}, {"PEPTIDEC"}, {"PEPTIDED"}, {"PEPTIDEE"}, {"PEPTIDEF"}, {"AAAK"}};
  std::vector<std::vector<TransformationDescription::DataPoint>> points;
  for (const bool reversed : {false, true})
  {
    auto candidates = reference;
    // "AAAK" (in the reference) and "PEPTIDEG" (not) score the same: "AAAK" comes first in value order
    candidates.back() = reversed ? std::vector<std::string> {"AAAK", "PEPTIDEG"} : std::vector<std::string> {"PEPTIDEG", "AAAK"};
    MapAlignmentAlgorithmIdentification aligner;
    aligner.setReference(id_data(0.0, reference));
    std::vector<ID> inputs;
    inputs.push_back(id_data(10.0, candidates));
    std::vector<TransformationDescription> transforms;
    aligner.align(inputs, transforms);
    ABORT_IF(transforms.size() != 1)
    points.push_back(transforms[0].getDataPoints());
  }
  TEST_EQUAL(points[0].size(), reference.size())
  TEST_TRUE(points[0] == points[1])
}
END_SECTION

START_SECTION(([EXTRA] identification data: every input is ranked by the score definition that the first one selected))
{
  using ID = IdentificationData;
  // Two 'PEP' scores of different software that rank the candidates of every spectrum oppositely; B is primary.
  ID::ScoreDefinition pep_a;
  pep_a.name = "PEP";
  pep_a.higher_better = false;
  pep_a.software = "A";
  ID::ScoreDefinition pep_b = pep_a;
  pep_b.software = "B";
  const std::vector<std::string> best_by_b = {"PEPTIDEA", "PEPTIDEC", "PEPTIDED", "PEPTIDEE", "PEPTIDEF"};
  const auto id_data = [&](double shift, bool b_first) {
    ID data;
    auto& run = data.addRun("search");
    run.addScore(b_first ? pep_b : pep_a);
    run.addScore(b_first ? pep_a : pep_b);
    // values in the order of the definitions
    const auto values = [&](double a, double b) { return b_first ? std::vector<std::optional<double>> {b, a} : std::vector<std::optional<double>> {a, b}; };
    const auto source = run.addSource({});
    for (Size i = 0; i < best_by_b.size(); ++i)
    {
      ID::Observation observation;
      observation.data_id = "scan=" + StringUtils::toStr(i + 1);
      observation.rt = 100.0 * double(i + 1) + shift;
      const auto query = run.addIdentification(source, observation);
      ID::MatchData match;
      match.charge = 2;
      match.representation = best_by_b[i];
      run.addMatch(query, match, values(0.9, 0.01));
      match.representation = "SAMPLER" + std::string(i + 1, 'K'); // best by A
      run.addMatch(query, match, values(0.01, 0.9));
    }
    run.setPrimaryScore(run.findScore(pep_b));
    return data;
  };
  // The reference selects its primary score B; the other input is ranked by B too, whatever the order of its scores.
  std::vector<std::vector<TransformationDescription::DataPoint>> points;
  for (const bool b_first : {false, true})
  {
    MapAlignmentAlgorithmIdentification aligner;
    std::vector<ID> inputs;
    inputs.push_back(id_data(0.0, ! b_first));
    inputs.push_back(id_data(10.0, b_first));
    std::vector<TransformationDescription> transforms;
    aligner.align(inputs, transforms, 0);
    ABORT_IF(transforms.size() != 2)
    points.push_back(transforms[1].getDataPoints());
  }
  ABORT_IF(points[0].size() != best_by_b.size())
  TEST_TRUE(points[0] == points[1])
  for (const auto& point : points[0])
  {
    TEST_TRUE(std::find(best_by_b.begin(), best_by_b.end(), point.note) != best_by_b.end())
  }
  // An explicit score type that names both scores is ambiguous.
  MapAlignmentAlgorithmIdentification aligner;
  Param params = aligner.getParameters();
  params.setValue("score_type", "PEP");
  aligner.setParameters(params);
  TEST_EXCEPTION(Exception::InvalidParameter, aligner.setReference(id_data(0.0, false)))
}
END_SECTION

// can't test protected methods...

// START_SECTION((void computeMedians_(SeqToList&, SeqToValue&, bool)))
// {
// 	map<std::string, DoubleList> seq_to_list;
// 	map<std::string, double> seq_to_value;
// 	seq_to_list["ABC"] << -1.0 << 2.5 << 0.5 << -3.5;
// 	seq_to_list["DEF"] << 1.5 << -2.5 << -1;
// 	computeMedians_(seq_to_list, seq_to_value, false);
// 	TEST_EQUAL(seq_to_value.size(), 2);
// 	TEST_EQUAL(seq_to_value["ABC"], -0.25);
// 	TEST_EQUAL(seq_to_value["DEF"], -1);
// 	seq_to_value.clear();
// 	computeMedians_(seq_to_list, seq_to_value, true); // should be sorted now
// 	TEST_EQUAL(seq_to_value.size(), 2);
// 	TEST_EQUAL(seq_to_value["ABC"], -0.25);
// 	TEST_EQUAL(seq_to_value["DEF"], -1);
// }
// END_SECTION


/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
END_TEST
