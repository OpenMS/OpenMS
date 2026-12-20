// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
// 
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow $
// $Authors: Andreas Bertsch $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/test_config.h>
#include <OpenMS/FORMAT/IdXMLFile.h>
#include <OpenMS/METADATA/PeptideIdentification.h>
#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/PROCESSING/ID/IDFilter.h>

///////////////////////////
#include <OpenMS/ANALYSIS/ID/FalseDiscoveryRate.h>
#include <OpenMS/KERNEL/ConsensusMap.h>
#include <OpenMS/NativeIdentificationTest.h>

#include <limits>
#include <map>
#include <tuple>
///////////////////////////

using namespace OpenMS;
using namespace std;

namespace
{
// A consensus map of the PSMs of FalseDiscoveryRate_OMSSA.idXML: two of three are assigned (to features of one PSM),
// the others unassigned.
ConsensusMap omssaMap(const vector<ProteinIdentification>& prot_ids, const PeptideIdentificationList& pep_ids)
{
  ConsensusMap cmap;
  MapPeptideIdentifications ids;
  ids.proteins = prot_ids;
  for (Size i = 0; i < pep_ids.size(); ++i)
  {
    if (i % 3 == 0)
    {
      ids.unassigned.push_back(pep_ids[i]);
      continue;
    }
    ConsensusFeature feature;
    feature.setUniqueId(i + 1);
    ids.features[{cmap.size()}].push_back(pep_ids[i]);
    cmap.push_back(feature);
  }
  IdentificationDataConverter::importMapIdentifications(cmap, ids);
  return cmap;
}
/// The peptide identifications of the features of @p cmap
PeptideIdentificationList assignedPSMs(const ConsensusMap& cmap)
{
  PeptideIdentificationList result;
  for (const auto& [path, peptides] : IdentificationDataConverter::exportMapIdentifications(cmap).features)
    result.insert(result.end(), peptides.begin(), peptides.end());
  return result;
}
/// The unassigned peptide identifications of @p cmap
PeptideIdentificationList unassignedPSMs(const ConsensusMap& cmap)
{
  return IdentificationDataConverter::exportMapIdentifications(cmap).unassigned;
}
/// A consensus map with a feature for each identification of @p psms, of the protein run "run"
ConsensusMap psmMap(const PeptideIdentificationList& psms)
{
  ConsensusMap cmap;
  MapPeptideIdentifications ids;
  ProteinIdentification run;
  run.setIdentifier("run");
  ids.proteins = {run};
  for (const auto& psm : psms)
  {
    ConsensusFeature feature;
    feature.setUniqueId(cmap.size() + 1);
    ids.features[{cmap.size()}].push_back(psm);
    cmap.push_back(feature);
  }
  IdentificationDataConverter::importMapIdentifications(cmap, ids);
  return cmap;
}
/// A consensus map without features whose unassigned peptide identifications are @p unassigned, of the protein runs @p runs
ConsensusMap unassignedMap(const vector<ProteinIdentification>& runs, const PeptideIdentificationList& unassigned)
{
  ConsensusMap cmap;
  MapPeptideIdentifications ids;
  ids.proteins = runs;
  ids.unassigned = unassigned;
  IdentificationDataConverter::importMapIdentifications(cmap, ids);
  return cmap;
}
/// The peptide identifications of the features of @p cmap, then the unassigned ones
PeptideIdentificationList allPSMs(const ConsensusMap& cmap)
{
  auto result = assignedPSMs(cmap);
  const auto unassigned = unassignedPSMs(cmap);
  result.insert(result.end(), unassigned.begin(), unassigned.end());
  return result;
}
} // namespace

START_TEST(FalseDiscoveryRate, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

FalseDiscoveryRate* ptr = nullptr;
FalseDiscoveryRate* nullPointer = nullptr;
START_SECTION(FalseDiscoveryRate())
{
  ptr = new FalseDiscoveryRate();
  TEST_NOT_EQUAL(ptr, nullPointer)
}
END_SECTION

START_SECTION(~FalseDiscoveryRate())
{
  delete ptr;
}
END_SECTION

START_SECTION((void apply(PeptideIdentificationList &fwd_ids, PeptideIdentificationList &rev_ids)))
{
  ptr = new FalseDiscoveryRate();
  vector<ProteinIdentification> fwd_prot_ids, rev_prot_ids;
  PeptideIdentificationList fwd_pep_ids, rev_pep_ids;
  std::string document_id;
  IdXMLFile().load(OPENMS_GET_TEST_DATA_PATH("XTandem_fwd_ids.idXML"), fwd_prot_ids, fwd_pep_ids, document_id);
  IdXMLFile().load(OPENMS_GET_TEST_DATA_PATH("XTandem_rev_ids.idXML"), rev_prot_ids, rev_pep_ids, document_id);
  ptr->apply(fwd_pep_ids, rev_pep_ids);
  TOLERANCE_ABSOLUTE(0.0001)
  for (PeptideIdentificationList::const_iterator it = fwd_pep_ids.begin(); it != fwd_pep_ids.end(); ++it)
  {
    if (!it->getHits().empty())
    {
      PeptideHit hit(*it->getHits().begin());
      double fdr(hit.getScore());
      double orig_score((double)hit.getMetaValue("XTandem_score"));
      
      if (orig_score >= 39.4)
      {
        TEST_REAL_SIMILAR(fdr, 0)
      }
      if (orig_score <= 37.9 + 0.0001 && orig_score >= 37.9 - 0.0001)
      {
        TEST_REAL_SIMILAR(fdr, 0.08)
      }
    }
  }
}
END_SECTION

START_SECTION((void apply(std::vector<ProteinIdentification> &fwd_ids, std::vector<ProteinIdentification> &rev_ids)))
{
  vector<ProteinIdentification> fwd_prot_ids, rev_prot_ids;
  PeptideIdentificationList fwd_pep_ids, rev_pep_ids;
  std::string document_id;
  IdXMLFile().load(OPENMS_GET_TEST_DATA_PATH("XTandem_fwd_ids_withProtScores.idXML"), fwd_prot_ids, fwd_pep_ids, document_id);
  IdXMLFile().load(OPENMS_GET_TEST_DATA_PATH("XTandem_rev_ids_withProtScores.idXML"), rev_prot_ids, rev_pep_ids, document_id);
  ptr->apply(fwd_prot_ids, rev_prot_ids);
  TOLERANCE_ABSOLUTE(0.001)
	
  for (vector<ProteinIdentification>::const_iterator prot_it = fwd_prot_ids.begin(); prot_it != fwd_prot_ids.end(); ++prot_it)
  {
    if (!prot_it->getHits().empty())
    {
      for (vector<ProteinHit>::const_iterator it = prot_it->getHits().begin(); it != prot_it->getHits().end(); ++it)
      {
        ProteinHit hit(*it);
        double fdr(hit.getScore());
        double orig_score((double)hit.getMetaValue("XTandem_score"));
        
        // it gets here, but neither of the conditions below are ever satisfied
        if (orig_score < -1.8)
        {
          TEST_REAL_SIMILAR(fdr, 0)
        }
        if (orig_score == 0.0)
        {
          TEST_REAL_SIMILAR(fdr, 0.897384)
        }
      }
    }
  }
}
END_SECTION

START_SECTION((void apply(PeptideIdentificationList &id)))
{
  vector<ProteinIdentification> prot_ids;
  PeptideIdentificationList pep_ids;
  IdXMLFile().load(OPENMS_GET_TEST_DATA_PATH("FalseDiscoveryRate_OMSSA.idXML"), prot_ids, pep_ids);

  ptr->apply(pep_ids);
  TOLERANCE_ABSOLUTE(0.001)
	
  for (Size z = 1; z <= 4; ++z)
  {
    for (PeptideIdentificationList::const_iterator it = pep_ids.begin(); it != pep_ids.end(); ++it)
  	{
      for (vector<PeptideHit>::const_iterator pit = it->getHits().begin(); pit != it->getHits().end(); ++pit)
      {
      	double fdr(pit->getScore());
      	double orig_score((double)pit->getMetaValue("OMSSA_score"));

      	if (orig_score <= 10e-4)
        {
          TEST_REAL_SIMILAR(fdr, 0)
        }
      	if (orig_score >= 1000 && pit->getCharge() != 1)
        {
          TEST_EQUAL(fdr > 0.1, true)
        }
      }
    }

    // target hit
    PeptideIdentification pep_id = pep_ids[0];
    PeptideHit pit = pep_id.getHits()[0];
    double fdr(pit.getScore());
    TEST_REAL_SIMILAR(fdr, 0.0730478589420655);

    // target+decoy hit considered as target
    pep_id = pep_ids[5];
    pit = pep_id.getHits()[0];
    fdr = pit.getScore();
    TEST_REAL_SIMILAR(fdr, 0.409926470588235);

    // decoy hit removed
    pep_id = pep_ids[9];
    TEST_EQUAL(pep_id.getHits().size(), 0)
  }
}
END_SECTION

START_SECTION((void apply(std::vector<ProteinIdentification>& ids)))
{
  vector<ProteinIdentification> fwd_prot_ids, rev_prot_ids, prot_ids;
  PeptideIdentificationList fwd_pep_ids, rev_pep_ids, pep_ids;
  std::string document_id;
  IdXMLFile().load(OPENMS_GET_TEST_DATA_PATH("XTandem_fwd_ids.idXML"), fwd_prot_ids, fwd_pep_ids, document_id);
  IdXMLFile().load(OPENMS_GET_TEST_DATA_PATH("XTandem_rev_ids.idXML"), rev_prot_ids, rev_pep_ids, document_id);

  for (vector<ProteinIdentification>::const_iterator it = fwd_prot_ids.begin(); it != fwd_prot_ids.end(); ++it)
  {
    prot_ids.push_back(*it);
    for (vector<ProteinHit>::iterator hit_it = prot_ids.back().getHits().begin(); hit_it != prot_ids.back().getHits().end(); ++hit_it)
    {
      hit_it->setMetaValue("target_decoy", "target");
    }
  }
  
  for (vector<ProteinIdentification>::const_iterator it = rev_prot_ids.begin(); it != rev_prot_ids.end(); ++it)
  {
    prot_ids.push_back(*it);
    for (vector<ProteinHit>::iterator hit_it = prot_ids.back().getHits().begin(); hit_it != prot_ids.back().getHits().end(); ++hit_it)
    {
      hit_it->setMetaValue("target_decoy", "decoy");
    }
  }

  ptr->apply(prot_ids);

  TOLERANCE_ABSOLUTE(0.001)

  for (vector<ProteinIdentification>::const_iterator prot_it = prot_ids.begin(); prot_it != prot_ids.end(); ++prot_it)
  {
    if (!prot_it->getHits().empty())
    {
      for (vector<ProteinHit>::const_iterator it = prot_it->getHits().begin(); it != prot_it->getHits().end(); ++it)
      {
        ProteinHit hit(*it);
        double fdr(hit.getScore());
        double orig_score((double)hit.getMetaValue("XTandem_score"));

        if (orig_score < -1.8)
        {
          TEST_REAL_SIMILAR(fdr, 0)
        }
        if (orig_score == -1.7)
        {
          TEST_REAL_SIMILAR(fdr, 0.0617284)
        }
        if (orig_score > -1.2)
        {
          TEST_EQUAL(fdr > 0.1, true)
        }
      }
    }
  }
}
END_SECTION

START_SECTION((void applyPicked(std::vector<ProteinIdentification>& ids)))
{
  vector<ProteinIdentification> prot_ids;
  PeptideIdentificationList pep_ids;
  IdXMLFile().load(OPENMS_GET_TEST_DATA_PATH("FalseDiscoveryRate_picked_in.idXML"), prot_ids, pep_ids);

  ptr->applyPickedProteinFDR(prot_ids[0],"decoy_");

  // Lower score = better. Picked winners: 1 T (P01903), 3 T (P20848), 4 T (P01009), 5 D (Q5TYW2),
  // 7 T (Q5VUR7), 8 D (Q4UJ75), 9 T ("decoy_P01009", annotated as target). FDR (D+1)/T: 1, 1/2, 1/3,
  // 2/3, 2/4, 3/4, 3/5; q: 1/3, 1/3, 1/3, 1/2, 1/2, 3/5, 3/5. The decoys are removed; Q5TYW2 (6) gets
  // the q-value of the closest better score 5.
  TOLERANCE_ABSOLUTE(0.001)
  const auto& hits = prot_ids[0].getHits();
  TEST_REAL_SIMILAR(hits[0].getScore(),1.0 / 3.0)
  TEST_REAL_SIMILAR(hits[1].getScore(),1.0 / 3.0)
  TEST_REAL_SIMILAR(hits[2].getScore(),1.0 / 3.0)
  TEST_REAL_SIMILAR(hits[3].getScore(),0.5)
  TEST_REAL_SIMILAR(hits[4].getScore(),0.5)
  TEST_REAL_SIMILAR(hits[5].getScore(),0.6)
}
END_SECTION

START_SECTION((void applyPickedProteinFDR(ProteinIdentification& id, std::string decoy_string, bool prefix, bool groups_too)))
{
  // Hand-computed oracles for picked protein-GROUP q-values (defaults: q-values, conservative FDR
  // (D+1)/T over the voting groups at least as good as a score, at most 1, then a cumulative minimum).
  // A group votes target if a member's target won its target/decoy pair, else decoy if a member's
  // decoy won it; groups whose members all lost do not vote. Decoys carry the prefix DECOY_.
  auto picked_run = [](bool higher_better, const vector<pair<string, double>>& hits,
                       const vector<pair<double, vector<string>>>& groups)
  {
    ProteinIdentification run;
    run.setScoreType("score");
    run.setHigherScoreBetter(higher_better);
    for (const auto& [acc, score] : hits)
    {
      ProteinHit hit(score, 1, acc, "");
      hit.setMetaValue("target_decoy", acc.rfind("DECOY_", 0) == 0 ? "decoy" : "target");
      run.getHits().push_back(hit);
    }
    for (const auto& [score, accs] : groups)
    {
      ProteinIdentification::ProteinGroup grp;
      grp.probability = score;
      grp.accessions = accs;
      run.getIndistinguishableProteins().push_back(grp);
    }
    return run;
  };
  auto group_qvalues = [](const ProteinIdentification& run)
  {
    vector<double> qs;
    for (const auto& grp : run.getIndistinguishableProteins()) qs.push_back(grp.probability);
    return qs;
  };
  FalseDiscoveryRate fdr;
  TOLERANCE_ABSOLUTE(1e-6)

  // (1) lower score = better. Pairs: A wins (0.01 < 0.02), DECOY_B wins (0.04 < 0.05), C has no decoy.
  // Votes: {A} 0.01 T, {C} 0.02 T, {DECOY_B} 0.04 D; {DECOY_A} and {B} lost and do not vote.
  // FDR: 0.01 -> 1/1, 0.02 -> 1/2, 0.04 -> 2/2; q: 0.01 -> 1/2, 0.02 -> 1/2, 0.04 -> 1.
  // {B} (0.05) is worse than every calibrated score: q = 1 (all calibrated groups accepted).
  // Before the fix, its lookup dereferenced the end of the score map (ASan stack-buffer-overflow).
  {
    ProteinIdentification run = picked_run(false,
      {{"A", 0.01}, {"DECOY_A", 0.02}, {"B", 0.05}, {"DECOY_B", 0.04}, {"C", 0.02}},
      {{0.01, {"A"}}, {0.02, {"DECOY_A"}}, {0.05, {"B"}}, {0.04, {"DECOY_B"}}, {0.02, {"C"}}});
    IDFilter::recordGroupScoreThreshold(run, 0.045); // applies to the old group scores only
    fdr.applyPickedProteinFDR(run, "DECOY_", true);
    TEST_EQUAL(run.metaValueExists(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD), false)
    vector<double> qs = group_qvalues(run);
    TEST_REAL_SIMILAR(qs[0], 0.5)
    TEST_REAL_SIMILAR(qs[1], 0.5)
    TEST_REAL_SIMILAR(qs[2], 1.0)
    TEST_REAL_SIMILAR(qs[3], 1.0)
    TEST_REAL_SIMILAR(qs[4], 0.5)
  }

  // (2) higher score = better. DECOY_A (0.95, in no group) beats A (0.9). {C} 0.5 T, {E} 0.4 T and
  // {G} 0.3 T vote: FDR 1/1, 1/2, 1/3; q 1/3 for all three.
  // {A} (0.9) is better than every calibrated score: q = 1/3, the best calibrated q-value.
  // Before the fix, its lookup dereferenced the end of the score map.
  {
    ProteinIdentification run = picked_run(true,
      {{"A", 0.9}, {"DECOY_A", 0.95}, {"C", 0.5}, {"E", 0.4}, {"G", 0.3}},
      {{0.9, {"A"}}, {0.5, {"C"}}, {0.4, {"E"}}, {0.3, {"G"}}});
    fdr.applyPickedProteinFDR(run, "DECOY_", true);
    vector<double> qs = group_qvalues(run);
    TEST_REAL_SIMILAR(qs[0], 1.0 / 3.0)
    TEST_REAL_SIMILAR(qs[1], 1.0 / 3.0)
    TEST_REAL_SIMILAR(qs[2], 1.0 / 3.0)
    TEST_REAL_SIMILAR(qs[3], 1.0 / 3.0)
  }

  // (3) No group votes (the only group lost its pair): nothing to calibrate group q-values on.
  {
    ProteinIdentification run = picked_run(true, {{"A", 0.9}, {"DECOY_A", 0.95}}, {{0.9, {"A"}}});
    TEST_EXCEPTION(Exception::MissingInformation, fdr.applyPickedProteinFDR(run, "DECOY_", true))
  }

  // (4) Score direction. Lower score = better. Pairs: P1, P4 have no decoy; P2 wins (0.02 < 0.025);
  // DECOY_P3 wins (0.03 < 0.06). Votes: 0.01 T, 0.02 T, 0.03 D, 0.05 T.
  // FDR: 0.01 -> 1/1, 0.02 -> 1/2, 0.03 -> 2/2, 0.05 -> 2/3; q: 1/2, 1/2, 2/3, 2/3.
  // {DECOY_P2} (0.025) lies between 0.02 and 0.03: its closest equal-or-better calibrated score is
  // 0.02, so q = 1/2 (as for a higher-better score). Before the fix it got the WORSE neighbour's 2/3.
  // The same fixture with negated scores and higher = better must give the same q-values.
  {
    for (bool higher_better : {false, true})
    {
      const double s = higher_better ? -1.0 : 1.0;
      ProteinIdentification run = picked_run(higher_better,
        {{"P1", s * 0.01}, {"P2", s * 0.02}, {"DECOY_P2", s * 0.025}, {"DECOY_P3", s * 0.03}, {"P3", s * 0.06}, {"P4", s * 0.05}},
        {{s * 0.01, {"P1"}}, {s * 0.02, {"P2"}}, {s * 0.025, {"DECOY_P2"}}, {s * 0.03, {"DECOY_P3"}}, {s * 0.06, {"P3"}}, {s * 0.05, {"P4"}}});
      fdr.applyPickedProteinFDR(run, "DECOY_", true);
      vector<double> qs = group_qvalues(run);
      TEST_REAL_SIMILAR(qs[0], 0.5)
      TEST_REAL_SIMILAR(qs[1], 0.5)
      TEST_REAL_SIMILAR(qs[2], 0.5)
      TEST_REAL_SIMILAR(qs[3], 2.0 / 3.0)
      TEST_REAL_SIMILAR(qs[4], 2.0 / 3.0)
      TEST_REAL_SIMILAR(qs[5], 2.0 / 3.0)
    }
  }

  // (5) Mixed target/decoy group, one vote, independent of accession order. Higher score = better.
  // Pairs: Z, W have no decoy; Y ties with DECOY_Y (0.8) -> the target wins; DECOY_X (0.8) beats X (0.5).
  // {DECOY_X, Y} holds a winning decoy AND a winning target: it votes once, as target.
  // Votes: 0.9 T, 0.8 T, 0.7 T. FDR: 1/1, 1/2, 1/3; q: 1/3 for all. {DECOY_Y} (0.8) and {X} (0.5)
  // do not vote and get q = 1/3. Before the fix, the decoy-first order added a second (decoy) vote
  // at 0.8 (FDR 1, 2/2, 2/3: q = 2/3 for every group), while the target-first order gave 1/3.
  {
    for (const vector<string>& mixed : {vector<string>{"DECOY_X", "Y"}, vector<string>{"Y", "DECOY_X"}})
    {
      ProteinIdentification run = picked_run(true,
        {{"Z", 0.9}, {"Y", 0.8}, {"DECOY_Y", 0.8}, {"X", 0.5}, {"DECOY_X", 0.8}, {"W", 0.7}},
        {{0.9, {"Z"}}, {0.8, mixed}, {0.8, {"DECOY_Y"}}, {0.5, {"X"}}, {0.7, {"W"}}});
      fdr.applyPickedProteinFDR(run, "DECOY_", true);
      for (double q : group_qvalues(run))
      {
        TEST_REAL_SIMILAR(q, 1.0 / 3.0)
      }
    }
  }

  // (6) Raw FDR (no_qvalues). Fixture (2): {A} (0.9) is better than every calibrated score, so no
  // voting group is accepted at its score: FDR 1 (a q-value takes the minimum, 1/3).
  // {C}, {E}, {G}: 1/1, 1/2, 1/3. Fixture (1), lower = better: conservative FDR (D+1)/T 0.01 -> 1/1,
  // 0.02 -> 1/2, 0.04 -> 2/2; with conservative = false (D+1)/(T+D), 0.04 -> 2/3. {B} (0.05) gets the
  // value of 0.04.
  {
    FalseDiscoveryRate raw;
    Param p = raw.getParameters();
    p.setValue("no_qvalues", "true");
    raw.setParameters(p);
    for (bool higher_better : {true, false})
    {
      const double s = higher_better ? 1.0 : -1.0;
      ProteinIdentification run = picked_run(higher_better,
        {{"A", s * 0.9}, {"DECOY_A", s * 0.95}, {"C", s * 0.5}, {"E", s * 0.4}, {"G", s * 0.3}},
        {{s * 0.9, {"A"}}, {s * 0.5, {"C"}}, {s * 0.4, {"E"}}, {s * 0.3, {"G"}}});
      raw.applyPickedProteinFDR(run, "DECOY_", true);
      vector<double> fdrs = group_qvalues(run);
      TEST_REAL_SIMILAR(fdrs[0], 1.0)
      TEST_REAL_SIMILAR(fdrs[1], 1.0)
      TEST_REAL_SIMILAR(fdrs[2], 0.5)
      TEST_REAL_SIMILAR(fdrs[3], 1.0 / 3.0)
    }
    for (bool conservative : {true, false})
    {
      p.setValue("conservative", conservative ? "true" : "false");
      raw.setParameters(p);
      ProteinIdentification run = picked_run(false,
        {{"A", 0.01}, {"DECOY_A", 0.02}, {"B", 0.05}, {"DECOY_B", 0.04}, {"C", 0.02}},
        {{0.01, {"A"}}, {0.02, {"DECOY_A"}}, {0.05, {"B"}}, {0.04, {"DECOY_B"}}, {0.02, {"C"}}});
      raw.applyPickedProteinFDR(run, "DECOY_", true);
      vector<double> fdrs = group_qvalues(run);
      const double last = conservative ? 1.0 : 2.0 / 3.0;
      TEST_REAL_SIMILAR(fdrs[0], 1.0)
      TEST_REAL_SIMILAR(fdrs[1], 0.5)
      TEST_REAL_SIMILAR(fdrs[2], last)
      TEST_REAL_SIMILAR(fdrs[3], last)
      TEST_REAL_SIMILAR(fdrs[4], 0.5)
    }
  }

  // (7) A group without a score (NaN) that takes no part in the competition gets the worst
  // calibrated q-value, in both score directions. Fixture (1) with {B}'s group score NaN: 1.
  {
    for (bool higher_better : {false, true})
    {
      const double s = higher_better ? -1.0 : 1.0;
      ProteinIdentification run = picked_run(higher_better,
        {{"A", s * 0.01}, {"DECOY_A", s * 0.02}, {"B", s * 0.05}, {"DECOY_B", s * 0.04}, {"C", s * 0.02}},
        {{s * 0.01, {"A"}}, {std::numeric_limits<double>::quiet_NaN(), {"B"}}, {s * 0.02, {"C"}}, {s * 0.04, {"DECOY_B"}}});
      fdr.applyPickedProteinFDR(run, "DECOY_", true);
      TEST_REAL_SIMILAR(group_qvalues(run)[1], 1.0)
    }
  }

  // (8) Prefix mode: a target accession that ends with the decoy string is still a target.
  // {XDECOY_} 0.9 T, {C} 0.5 T: FDR 1/1, 1/2; q = 1/2 for both. Before the fix the decoy string was
  // also removed as a suffix, and the lookup of "X" threw std::out_of_range.
  {
    ProteinIdentification run = picked_run(true, {{"XDECOY_", 0.9}, {"C", 0.5}}, {{0.9, {"XDECOY_"}}, {0.5, {"C"}}});
    fdr.applyPickedProteinFDR(run, "DECOY_", true);
    vector<double> qs = group_qvalues(run);
    TEST_REAL_SIMILAR(qs[0], 0.5)
    TEST_REAL_SIMILAR(qs[1], 0.5)
  }

  // (9) Two equal-scoring hits of the same decoy (no target) stay a decoy: {DECOY_A} 0.9 D, then
  // {C} 0.5 T, {E} 0.4 T, {G} 0.3 T. FDR 0.9 -> 1 (no target), 0.5 -> (1+1)/1 -> 1, 0.4 -> 2/2,
  // 0.3 -> 2/3; q = 2/3 for all. Before the fix the tie made the pair's winner a target, {DECOY_A} did
  // not vote and every group got 1/3 (FDR 1/1, 1/2, 1/3).
  {
    ProteinIdentification run = picked_run(true,
      {{"DECOY_A", 0.9}, {"DECOY_A", 0.9}, {"C", 0.5}, {"E", 0.4}, {"G", 0.3}},
      {{0.9, {"DECOY_A"}}, {0.5, {"C"}}, {0.4, {"E"}}, {0.3, {"G"}}});
    fdr.applyPickedProteinFDR(run, "DECOY_", true);
    for (double q : group_qvalues(run))
    {
      TEST_REAL_SIMILAR(q, 2.0 / 3.0)
    }
    // The tie also decides the protein hits' FDR (same picked scores, decoys removed by default):
    // C, E and G get q = 2/3. Before the fix A counted as a target winner at 0.9: FDR 1/1, 1/2, 1/3,
    // 1/4 and q = 1/4.
    ABORT_IF(run.getHits().size() != 3)
    TEST_STRING_EQUAL(run.getHits()[0].getAccession(), "C")
    for (const auto& hit : run.getHits())
    {
      TEST_REAL_SIMILAR(hit.getScore(), 2.0 / 3.0)
    }
  }
}
END_SECTION

START_SECTION((void applyBasic(ProteinIdentification & id, bool groups_too = true)))
{
  // Protein-group q-values for lower-is-better scores. Scores within 1e-12 count as one score; its
  // key is the best one. Groups: {T1} 0.01 T, {T2} 0.01 + 5e-13 T, {DECOY_D} 0.02 D, {T3} 0.03 T.
  // FDR (D+1)/T: 0.01 -> 1/2, 0.02 -> 2/2, 0.03 -> 2/3; q: 1/2, 2/3, 2/3. {T2} gets the q-value of
  // its own score 0.01, 1/2; before the fix it got the one of the next worse score 0.02 (2/3).
  ProteinIdentification run;
  run.setScoreType("score");
  run.setHigherScoreBetter(false);
  for (const auto& [acc, score] : vector<pair<string, double>>{{"T1", 0.01}, {"T2", 0.01 + 5e-13}, {"DECOY_D", 0.02}, {"T3", 0.03}})
  {
    ProteinHit hit(score, 1, acc, "");
    hit.setMetaValue("target_decoy", acc.rfind("DECOY_", 0) == 0 ? "decoy" : "target");
    run.getHits().push_back(hit);
    ProteinIdentification::ProteinGroup grp;
    grp.probability = score;
    grp.accessions = {acc};
    run.getIndistinguishableProteins().push_back(grp);
  }
  // a group score cutoff recorded before (e.g. by IDFilter) applies to the old group scores only
  IDFilter::recordGroupScoreThreshold(run, 0.015);
  ProteinIdentification proteins_only = run;
  FalseDiscoveryRate fdr;
  fdr.applyBasic(run, true);
  TOLERANCE_ABSOLUTE(1e-6)
  const auto& grps = run.getIndistinguishableProteins();
  TEST_REAL_SIMILAR(grps[0].probability, 0.5)
  TEST_REAL_SIMILAR(grps[1].probability, 0.5)
  TEST_REAL_SIMILAR(grps[2].probability, 2.0 / 3.0)
  TEST_REAL_SIMILAR(grps[3].probability, 2.0 / 3.0)
  TEST_EQUAL(run.metaValueExists(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD), false)
  TEST_EQUAL(run.metaValueExists(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD_TYPE), false)
  // without group FDR, the group scores and the cutoff stay
  fdr.applyBasic(proteins_only, false);
  TEST_REAL_SIMILAR(proteins_only.getIndistinguishableProteins()[0].probability, 0.01)
  TEST_REAL_SIMILAR(proteins_only.getMetaValue(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD, 0.0), 0.015)
}
END_SECTION

START_SECTION([EXTRA] basic FDR: (D+1)/T if conservative; else (D+1)/(T+D); at most 1)
{
  // One peptide per score, higher = better; T and D count the targets and decoys at least as good:
  //   score   0.99 0.98 0.97 0.96 0.95 0.90 0.85 0.80
  //   label   T    T    T    T    D    T    D    T
  //   T, D    1,0  2,0  3,0  4,0  4,1  5,1  5,2  6,2
  // conservative (D+1)/T:          1, 1/2, 1/3, 1/4, 2/4, 2/5, 3/5, 3/6
  // not conservative (D+1)/(T+D):  1, 1/2, 1/3, 1/4, 2/5, 2/6, 3/7, 3/8
  // conservative q-values (cumulative minimum from the worst score): 1/4 (x4), 2/5, 2/5, 1/2, 1/2
  // Starting with a decoy: D 0.99, T 0.9, T 0.8, T 0.7. conservative: T = 0 -> 1, 2/1 -> 1, 2/2, 2/3;
  // not conservative: 2/1 -> 1, 2/2, 2/3, 2/4.
  auto make_ids = [](const vector<pair<double, string>>& scores_labels)
  {
    PeptideIdentificationList ids;
    const vector<string> sequences = {"AAAAAAAK", "CCCCCCCK", "DDDDDDDK", "EEEEEEEK", "FFFFFFFK", "GGGGGGGK", "HHHHHHHK", "IIIIIIIK"};
    for (Size i = 0; i < scores_labels.size(); ++i)
    {
      PeptideHit hit;
      hit.setSequence(AASequence::fromString(sequences[i]));
      hit.setScore(scores_labels[i].first);
      hit.setCharge(2);
      hit.setMetaValue("target_decoy", scores_labels[i].second);
      PeptideIdentification id;
      id.setScoreType("score");
      id.setHigherScoreBetter(true);
      id.setHits({hit});
      ids.push_back(id);
    }
    return ids;
  };
  auto values = [](const PeptideIdentificationList& ids)
  {
    vector<double> v;
    for (const auto& id : ids) v.push_back(id.getHits()[0].getScore());
    return v;
  };
  auto run = [&](const vector<pair<double, string>>& scores_labels, bool conservative, bool q_values)
  {
    FalseDiscoveryRate fdr;
    Param p = fdr.getParameters();
    p.setValue("conservative", conservative ? "true" : "false");
    p.setValue("no_qvalues", q_values ? "false" : "true");
    p.setValue("add_decoy_peptides", "true");
    fdr.setParameters(p);
    PeptideIdentificationList ids = make_ids(scores_labels);
    fdr.applyBasicPeptideLevel(ids);
    return values(ids);
  };
  auto test_values = [](const vector<double>& actual, const vector<double>& expected)
  {
    TEST_EQUAL(actual.size(), expected.size())
    for (Size i = 0; i < std::min(actual.size(), expected.size()); ++i)
    {
      TEST_REAL_SIMILAR(actual[i], expected[i])
    }
  };
  TOLERANCE_ABSOLUTE(1e-9)

  const vector<pair<double, string>> list = {{0.99, "target"}, {0.98, "target"}, {0.97, "target"}, {0.96, "target"},
                                             {0.95, "decoy"}, {0.90, "target"}, {0.85, "decoy"}, {0.80, "target"}};
  test_values(run(list, true, false), {1.0, 1.0 / 2, 1.0 / 3, 1.0 / 4, 2.0 / 4, 2.0 / 5, 3.0 / 5, 3.0 / 6});
  test_values(run(list, false, false), {1.0, 1.0 / 2, 1.0 / 3, 1.0 / 4, 2.0 / 5, 2.0 / 6, 3.0 / 7, 3.0 / 8});
  test_values(run(list, true, true), {1.0 / 4, 1.0 / 4, 1.0 / 4, 1.0 / 4, 2.0 / 5, 2.0 / 5, 1.0 / 2, 1.0 / 2});

  const vector<pair<double, string>> decoy_first = {{0.99, "decoy"}, {0.9, "target"}, {0.8, "target"}, {0.7, "target"}};
  test_values(run(decoy_first, true, false), {1.0, 1.0, 1.0, 2.0 / 3});
  test_values(run(decoy_first, false, false), {1.0, 1.0, 2.0 / 3, 2.0 / 4});
}
END_SECTION

START_SECTION([EXTRA] apply() raw FDR: D/T; at most 1; decoys get the FDR of the closest target)
{
  // One PSM per score. apply() estimates D/T at each target, with T and D the targets and decoys at least as good, and
  // gives each decoy the value of the closest target:
  //   score (higher = better)  0.99 0.98 0.90 0.80 0.70 0.68 0.60 0.50
  //   score (lower = better)   0.01 0.02 0.10 0.20 0.30 0.32 0.40 0.50
  //   label                    D    D    T    T    T    D    T    T
  // raw FDRs of the targets: 2/1 -> 1, 2/2, 2/3, 3/4, 3/5 (without the cap the first was 2)
  // raw FDRs of the decoys: the two above all targets get the best target's 1, the third the 2/3 of the target next to
  // it. Before the fix the search for the closest target ran over the targets in the wrong order: 3/5, 3/5 and 1.
  // q-values (cumulative minimum from the worst score): 3/5 for all
  const vector<pair<double, string>> higher_better = {{0.99, "decoy"}, {0.98, "decoy"}, {0.90, "target"}, {0.80, "target"},
                                                      {0.70, "target"}, {0.68, "decoy"}, {0.60, "target"}, {0.50, "target"}};
  const vector<pair<double, string>> lower_better = {{0.01, "decoy"}, {0.02, "decoy"}, {0.10, "target"}, {0.20, "target"},
                                                     {0.30, "target"}, {0.32, "decoy"}, {0.40, "target"}, {0.50, "target"}};
  const vector<string> sequences = {"AAAAAAAK", "CCCCCCCK", "DDDDDDDK", "EEEEEEEK", "FFFFFFFK", "GGGGGGGK", "HHHHHHHK", "IIIIIIIK"};
  auto run = [&](bool q_values, bool higher_score_better, bool add_decoys)
  {
    const vector<pair<double, string>>& list = higher_score_better ? higher_better : lower_better;
    PeptideIdentificationList ids;
    for (Size i = 0; i < list.size(); ++i)
    {
      PeptideHit hit;
      hit.setSequence(AASequence::fromString(sequences[i]));
      hit.setScore(list[i].first);
      hit.setCharge(2);
      hit.setMetaValue("target_decoy", list[i].second);
      PeptideIdentification id;
      id.setScoreType("score");
      id.setHigherScoreBetter(higher_score_better);
      id.setHits({hit});
      ids.push_back(id);
    }
    FalseDiscoveryRate fdr;
    Param p = fdr.getParameters();
    p.setValue("no_qvalues", q_values ? "false" : "true");
    p.setValue("add_decoy_peptides", add_decoys ? "true" : "false");
    fdr.setParameters(p);
    fdr.apply(ids);
    vector<double> v; // in input order (without add_decoys, decoy hits are removed)
    for (const auto& id : ids)
    {
      for (const auto& hit : id.getHits()) v.push_back(hit.getScore());
    }
    return v;
  };
  auto test_values = [](const vector<double>& actual, const vector<double>& expected)
  {
    TEST_EQUAL(actual.size(), expected.size())
    for (Size i = 0; i < std::min(actual.size(), expected.size()); ++i)
    {
      TEST_REAL_SIMILAR(actual[i], expected[i])
    }
  };
  TOLERANCE_ABSOLUTE(1e-9)

  for (bool higher_score_better : {true, false})
  {
    test_values(run(false, higher_score_better, false), {1.0, 1.0, 2.0 / 3, 3.0 / 4, 3.0 / 5});
    test_values(run(false, higher_score_better, true), {1.0, 1.0, 1.0, 1.0, 2.0 / 3, 2.0 / 3, 3.0 / 4, 3.0 / 5});
    test_values(run(true, higher_score_better, false), vector<double>(5, 3.0 / 5));
    test_values(run(true, higher_score_better, true), vector<double>(8, 3.0 / 5));
  }
}
END_SECTION


START_SECTION((void apply(std::vector<ProteinIdentification>& ids)))
{
  vector<ProteinIdentification> fwd_prot_ids, rev_prot_ids, prot_ids;
  PeptideIdentificationList fwd_pep_ids, rev_pep_ids, pep_ids;
  std::string document_id;
  IdXMLFile().load(OPENMS_GET_TEST_DATA_PATH("XTandem_fwd_ids.idXML"), fwd_prot_ids, fwd_pep_ids, document_id);
  IdXMLFile().load(OPENMS_GET_TEST_DATA_PATH("XTandem_rev_ids.idXML"), rev_prot_ids, rev_pep_ids, document_id);

  for (vector<ProteinIdentification>::const_iterator it = fwd_prot_ids.begin(); it != fwd_prot_ids.end(); ++it)
  {
    prot_ids.push_back(*it);
    for (vector<ProteinHit>::iterator hit_it = prot_ids.back().getHits().begin(); hit_it != prot_ids.back().getHits().end(); ++hit_it)
    {
      hit_it->setMetaValue("target_decoy", "target");
    }
  }

  for (vector<ProteinIdentification>::const_iterator it = rev_prot_ids.begin(); it != rev_prot_ids.end(); ++it)
  {
    prot_ids.push_back(*it);
    for (vector<ProteinHit>::iterator hit_it = prot_ids.back().getHits().begin(); hit_it != prot_ids.back().getHits().end(); ++hit_it)
    {
      hit_it->setMetaValue("target_decoy", "decoy");
    }
  }

  ptr->apply(prot_ids);

  TOLERANCE_ABSOLUTE(0.001)

  for (vector<ProteinIdentification>::const_iterator prot_it = prot_ids.begin(); prot_it != prot_ids.end(); ++prot_it)
  {
    if (!prot_it->getHits().empty())
    {
      for (vector<ProteinHit>::const_iterator it = prot_it->getHits().begin(); it != prot_it->getHits().end(); ++it)
      {
        ProteinHit hit(*it);
        double fdr(hit.getScore());
        double orig_score((double)hit.getMetaValue("XTandem_score"));

        if (orig_score < -1.8)
        {
          TEST_REAL_SIMILAR(fdr, 0)
        }
        if (orig_score == -1.7)
        {
          TEST_REAL_SIMILAR(fdr, 0.0617284)
        }
        if (orig_score > -1.2)
        {
          TEST_EQUAL(fdr > 0.1, true)
        }
      }
    }
  }
}
END_SECTION

START_SECTION((void applyBasicPeptideLevel(PeptideIdentificationList & ids)))
{
  // Regression test for issue #9767 finding #3:
  // addToPeptideScoreMap_() must keep the BEST score per unmodified peptide
  // sequence, regardless of the order in which duplicate sequences are seen.
  // Before the fix the try_emplace "inserted" flag was misused, so the map kept
  // the FIRST-seen score and the peptide-level q-value assigned to a duplicated
  // sequence depended on input order. We assert order-independence, which needs
  // no hand-computed FDR values and fails before / passes after the fix.
  auto build_ids = [](bool dup_worse_first) -> PeptideIdentificationList
  {
    PeptideIdentificationList ids;
    auto add = [&ids](const std::string& seq, double score, const std::string& td)
    {
      PeptideHit h;
      h.setSequence(AASequence::fromString(seq));
      h.setScore(score);
      h.setCharge(2);
      h.setMetaValue("target_decoy", td);
      PeptideIdentification pid;
      pid.setScoreType("score");
      pid.setHigherScoreBetter(true);
      pid.setHits({h});
      ids.push_back(pid);
    };
    // targets spanning the score range
    add("AAAAAAAK", 0.90, "target");
    add("CCCCCCCK", 0.80, "target");
    add("DDDDDDDK", 0.70, "target");
    // decoys sitting between the duplicate's two candidate scores (0.10 and 0.95)
    add("FFFFFFFK", 0.50, "decoy");
    add("HHHHHHHK", 0.30, "decoy");
    // the SAME sequence twice (both targets), in the requested order
    if (dup_worse_first)
    {
      add("EEEEEEEK", 0.10, "target");
      add("EEEEEEEK", 0.95, "target");
    }
    else
    {
      add("EEEEEEEK", 0.95, "target");
      add("EEEEEEEK", 0.10, "target");
    }
    return ids;
  };

  // peptide q-value assigned to a surviving EEEEEEEK identification (-1 if absent)
  auto dup_qvalue = [](const PeptideIdentificationList& ids) -> double
  {
    for (const auto& id : ids)
    {
      if (id.getHits().empty()) continue;
      if (id.getHits()[0].getSequence().toUnmodifiedString() == "EEEEEEEK")
      {
        return id.getHits()[0].getScore();
      }
    }
    return -1.0;
  };

  FalseDiscoveryRate fdr;

  PeptideIdentificationList ids_worse_first = build_ids(true);
  PeptideIdentificationList ids_better_first = build_ids(false);

  fdr.applyBasicPeptideLevel(ids_worse_first);
  fdr.applyBasicPeptideLevel(ids_better_first);

  const double q_worse_first = dup_qvalue(ids_worse_first);
  const double q_better_first = dup_qvalue(ids_better_first);

  // both orders must resolve to a real (found) q-value ...
  TEST_NOT_EQUAL(q_worse_first, -1.0)
  TEST_NOT_EQUAL(q_better_first, -1.0)
  // ... and, because the BEST score (0.95) is the representative regardless of
  // input order, the two runs must agree (before the fix they differed).
  TEST_REAL_SIMILAR(q_worse_first, q_better_first)

  // Label consistency: when the better duplicate is a TARGET but an earlier duplicate
  // of the same sequence was a DECOY, the stored representative must become
  // (best score, target) and not keep the earlier decoy label. Otherwise the result is
  // again order-dependent (a high-scoring "decoy" would distort the FDR). We assert
  // order-independence for a mixed-label duplicate.
  auto build_mixed = [](bool decoy_first, double decoy_score, double target_score) -> PeptideIdentificationList
  {
    PeptideIdentificationList ids;
    auto add = [&ids](const std::string& seq, double score, const std::string& td)
    {
      PeptideHit h;
      h.setSequence(AASequence::fromString(seq));
      h.setScore(score);
      h.setCharge(2);
      h.setMetaValue("target_decoy", td);
      PeptideIdentification pid;
      pid.setScoreType("score");
      pid.setHigherScoreBetter(true);
      pid.setHits({h});
      ids.push_back(pid);
    };
    add("AAAAAAAK", 0.90, "target");
    add("CCCCCCCK", 0.80, "target");
    add("DDDDDDDK", 0.70, "target");
    add("FFFFFFFK", 0.50, "decoy");
    add("HHHHHHHK", 0.30, "decoy");
    // same sequence twice with DIFFERENT labels, in the requested order
    if (decoy_first)
    {
      add("EEEEEEEK", decoy_score, "decoy");
      add("EEEEEEEK", target_score, "target");
    }
    else
    {
      add("EEEEEEEK", target_score, "target");
      add("EEEEEEEK", decoy_score, "decoy");
    }
    return ids;
  };

  // (a) strictly-better target (0.95) over an earlier decoy (0.10)
  PeptideIdentificationList ids_decoy_first = build_mixed(true, 0.10, 0.95);
  PeptideIdentificationList ids_target_first = build_mixed(false, 0.10, 0.95);
  fdr.applyBasicPeptideLevel(ids_decoy_first);
  fdr.applyBasicPeptideLevel(ids_target_first);
  const double q_decoy_first = dup_qvalue(ids_decoy_first);   // surviving target EEEEEEEK
  const double q_target_first = dup_qvalue(ids_target_first);
  TEST_NOT_EQUAL(q_decoy_first, -1.0)
  TEST_NOT_EQUAL(q_target_first, -1.0)
  TEST_REAL_SIMILAR(q_decoy_first, q_target_first)

  // (b) EQUAL scores (tie): a tie between a target and a decoy of the same sequence
  // must deterministically resolve to the target (as getPickedProteinScores_ does),
  // so the surviving target's q-value is again independent of input order.
  PeptideIdentificationList ids_tie_decoy_first = build_mixed(true, 0.95, 0.95);
  PeptideIdentificationList ids_tie_target_first = build_mixed(false, 0.95, 0.95);
  fdr.applyBasicPeptideLevel(ids_tie_decoy_first);
  fdr.applyBasicPeptideLevel(ids_tie_target_first);
  const double q_tie_decoy_first = dup_qvalue(ids_tie_decoy_first);
  const double q_tie_target_first = dup_qvalue(ids_tie_target_first);
  TEST_NOT_EQUAL(q_tie_decoy_first, -1.0)
  TEST_NOT_EQUAL(q_tie_target_first, -1.0)
  TEST_REAL_SIMILAR(q_tie_decoy_first, q_tie_target_first)
}
END_SECTION

START_SECTION([EXTRA] applyBasicPeptideLevel gives scores within 1e-12 of each other the q-value of their group)
{
  // calculateFDRBasic_() takes scores within 1e-12 of each other as one group and records its FDR under the best of
  // them. The other scores of the group have to find that record: looked up the wrong way round, a score next to the
  // best one got the q-value of the next worse group, and one of the worst group read past the end of the record.
  // Two groups, with either orientation: two targets (FDR (0 + 1) / 2), then a decoy and a target ((1 + 1) / 3).
  auto q_values = [](bool higher_score_better, const std::vector<double>& scores)
  {
    PeptideIdentificationList ids;
    const std::vector<std::pair<std::string, std::string>> peptides = {
      {"AAAAAAAK", "target"}, {"CCCCCCCK", "target"}, {"DDDDDDDK", "decoy"}, {"EEEEEEEK", "target"}};
    for (Size i = 0; i < peptides.size(); ++i)
    {
      PeptideHit h;
      h.setSequence(AASequence::fromString(peptides[i].first));
      h.setScore(scores[i]);
      h.setCharge(2);
      h.setMetaValue("target_decoy", peptides[i].second);
      PeptideIdentification pid;
      pid.setScoreType("score");
      pid.setHigherScoreBetter(higher_score_better);
      pid.setHits({h});
      ids.push_back(pid);
    }
    FalseDiscoveryRate fdr;
    fdr.applyBasicPeptideLevel(ids);
    std::map<std::string, double> q; // of the peptides that are left (the decoy is removed by default)
    for (const PeptideIdentification& id : ids)
    {
      if (!id.getHits().empty()) { q[id.getHits()[0].getSequence().toUnmodifiedString()] = id.getHits()[0].getScore(); }
    }
    return q;
  };
  // (each second score of a group differs from the first by less than 1e-12, and is a different number)
  const std::vector<double> higher_better = {10.0, 10.0 - 5e-13, 5.0, 5.0 - 2e-13};
  const std::vector<double> lower_better = {1e-15, 3e-15, 0.5, 0.5 + 5e-13};
  TEST_NOT_EQUAL(higher_better[0], higher_better[1])
  TEST_NOT_EQUAL(higher_better[2], higher_better[3])
  TEST_NOT_EQUAL(lower_better[2], lower_better[3])
  for (const bool higher_score_better : {true, false})
  {
    const std::map<std::string, double> q = q_values(higher_score_better, higher_score_better ? higher_better : lower_better);
    ABORT_IF(q.count("AAAAAAAK") == 0 || q.count("CCCCCCCK") == 0 || q.count("EEEEEEEK") == 0)
    TEST_REAL_SIMILAR(q.at("AAAAAAAK"), 0.5)
    TEST_REAL_SIMILAR(q.at("CCCCCCCK"), 0.5)        // (not the 2/3 of the group after it)
    TEST_REAL_SIMILAR(q.at("EEEEEEEK"), 2.0 / 3.0)  // (the last group)
  }
}
END_SECTION

START_SECTION([EXTRA] protein FDR without indistinguishable groups skips the group pass)
{
  // Inference without group annotation (e.g. for '-protein_quantification strictly_unique_peptides')
  // leaves no groups. The group-level FDR then has nothing to score: it must be skipped, not warn about
  // missing target-decoy annotation, while the protein-level FDR still runs.
  auto make_run = []()
  {
    ProteinIdentification run;
    run.setScoreType("score");
    run.setHigherScoreBetter(true);
    const std::vector<std::pair<std::string, double>> proteins = {
      {"P1", 0.9}, {"P2", 0.8}, {"decoy_P3", 0.7}, {"P3", 0.6}, {"decoy_P1", 0.5}};
    for (const auto& [accession, score] : proteins)
    {
      ProteinHit hit;
      hit.setAccession(accession);
      hit.setScore(score);
      hit.setMetaValue("target_decoy", accession.rfind("decoy_", 0) == 0 ? "decoy" : "target");
      run.getHits().push_back(hit);
    }
    return run;
  };

  FalseDiscoveryRate fdr;
  for (bool picked : {false, true})
  {
    ProteinIdentification run = make_run();
    // Start from a clean log: lines written with '\n' wait in the buffer until the next sync (which
    // remove() does into the streams still attached), and a line repeating a cached one is not passed
    // on at all. An earlier section emits this very warning (a group FDR finding no competing group),
    // so without flushing and clearing the cache the capture would see its line, or miss ours.
    OPENMS_LOG_WARN.flush();
    OPENMS_LOG_WARN.rdbuf()->clearCache();
    std::ostringstream captured;
    OPENMS_LOG_WARN.insert(captured);
    try
    {
      if (picked) { fdr.applyPickedProteinFDR(run, "decoy_", true); }
      else { fdr.applyBasic(run); }
    }
    catch (...)
    {
      OPENMS_LOG_WARN.remove(captured);
      throw;
    }
    OPENMS_LOG_WARN.remove(captured);

    TEST_TRUE(captured.str().find("No scores extracted") == std::string::npos)
    TEST_TRUE(run.getIndistinguishableProteins().empty())
    TEST_EQUAL(run.getScoreType(), "q-value")
  }
}
END_SECTION

START_SECTION([EXTRA] FDRs and q-values on a ConsensusMap are lower-is-better whatever the search score)
{
  // The q-values are lower-is-better even after a higher-is-better search score (a hyperscore), so
  // filtering by them keeps the best hits.
  auto make_psms = []()
  {
    PeptideIdentificationList ids;
    const std::vector<std::tuple<std::string, double, std::string>> psms = {
      {"AAAAAAAK", 90.0, "target"}, {"CCCCCCCK", 80.0, "target"}, {"DDDDDDDK", 70.0, "target"},
      {"FFFFFFFK", 50.0, "decoy"}, {"EEEEEEEK", 40.0, "target"}, {"HHHHHHHK", 30.0, "decoy"}};
    for (const auto& [sequence, score, target_decoy] : psms)
    {
      PeptideHit hit;
      hit.setSequence(AASequence::fromString(sequence));
      hit.setScore(score);
      hit.setCharge(2);
      hit.setMetaValue("target_decoy", target_decoy);
      PeptideIdentification id;
      id.setIdentifier("run");
      id.setScoreType("hyperscore");
      id.setHigherScoreBetter(true);
      id.setHits({hit});
      ids.push_back(id);
    }
    return ids;
  };

  // q-value of the hit with this sequence (-1 if it is gone)
  auto qvalue = [](const PeptideIdentificationList& ids, const std::string& sequence)
  {
    for (const auto& id : ids)
    {
      if (!id.getHits().empty() && id.getHits()[0].getSequence().toUnmodifiedString() == sequence)
      {
        return id.getHits()[0].getScore();
      }
    }
    return -1.0;
  };

  for (bool peptide_level : {false, true})
  {
    ConsensusMap cmap = psmMap(make_psms());
    FalseDiscoveryRate fdr;
    if (peptide_level) { fdr.applyBasicPeptideLevel(cmap, true); }
    else { fdr.applyBasic(cmap, true); }

    TEST_EQUAL(cmap.getIdentificationData().getPrimaryScoreDefinition()->higher_better, false)
    PeptideIdentificationList ids = assignedPSMs(cmap);
    for (const auto& id : ids)
    {
      if (id.getHits().empty()) { continue; } // a decoy, removed
      TEST_EQUAL(id.isHigherScoreBetter(), false)
    }

    // the best target has a lower q-value than the target ranked below a decoy ...
    const double q_best = qvalue(ids, "AAAAAAAK");
    const double q_worse = qvalue(ids, "EEEEEEEK");
    TEST_EQUAL(q_best < q_worse, true)

    // ... so filtering at the best target's q-value keeps it and removes the other one
    IDFilter::filterHitsByScore(ids, q_best);
    TEST_REAL_SIMILAR(qvalue(ids, "AAAAAAAK"), q_best)
    TEST_REAL_SIMILAR(qvalue(ids, "EEEEEEEK"), -1.0)
  }

  // the same for the PeptideIdentificationList overload of the peptide-level FDR
  PeptideIdentificationList ids = make_psms();
  FalseDiscoveryRate fdr;
  fdr.applyBasicPeptideLevel(ids);
  for (const auto& id : ids)
  {
    if (id.getHits().empty()) { continue; }
    TEST_EQUAL(id.isHigherScoreBetter(), false)
  }
}
END_SECTION

START_SECTION([EXTRA] PSM-level FDR skips identifications without hits)
{
  // An identification can lose all its hits, e.g. when protein inference removes the only (decoy) protein of an
  // unassigned PSM and the hit with its dangling reference. The PSM-level FDR must skip it (it read the first hit of
  // the empty list before, and threw or crashed).
  auto make_hit = [](const std::string& sequence, double score, const std::string& target_decoy)
  {
    PeptideHit hit;
    hit.setSequence(AASequence::fromString(sequence));
    hit.setScore(score);
    hit.setCharge(2);
    hit.setMetaValue("target_decoy", target_decoy);
    return hit;
  };
  auto make_id = [](const std::vector<PeptideHit>& hits)
  {
    PeptideIdentification id;
    id.setIdentifier("run");
    id.setScoreType("Posterior Error Probability");
    id.setHigherScoreBetter(false);
    id.setHits(hits);
    return id;
  };

  // the identifications of the features (one each) and the unassigned ones
  const auto make_map = [](const std::vector<PeptideIdentification>& assigned, const PeptideIdentificationList& unassigned)
  {
    ConsensusMap cmap;
    MapPeptideIdentifications ids;
    ProteinIdentification run;
    run.setIdentifier("run");
    ids.proteins = {run};
    for (const auto& id : assigned)
    {
      ConsensusFeature feature;
      feature.setUniqueId(cmap.size() + 1);
      ids.features[{cmap.size()}].push_back(id);
      cmap.push_back(feature);
    }
    ids.unassigned = unassigned;
    IdentificationDataConverter::importMapIdentifications(cmap, ids);
    return cmap;
  };
  std::vector<PeptideIdentification> assigned;
  for (const auto& [sequence, score, target_decoy] : std::vector<std::tuple<std::string, double, std::string>>{
         {"AAAAAAAK", 0.01, "target"}, {"CCCCCCCK", 0.02, "target"}, {"FFFFFFFK", 0.5, "decoy"}})
  {
    assigned.push_back(make_id({make_hit(sequence, score, target_decoy)}));
  }
  const PeptideIdentification unassigned_target = make_id({make_hit("EEEEEEEK", 0.03, "target")});
  ConsensusMap cmap = make_map(assigned, {unassigned_target});
  // the same map with identifications without hits, assigned and unassigned
  std::vector<PeptideIdentification> assigned_with_empty = assigned;
  assigned_with_empty.push_back(make_id({}));
  ConsensusMap with_empty = make_map(assigned_with_empty, {make_id({}), unassigned_target});

  FalseDiscoveryRate fdr;
  fdr.applyBasic(cmap, true);
  fdr.applyBasic(with_empty, true);
  const MapPeptideIdentifications scored = IdentificationDataConverter::exportMapIdentifications(cmap);
  const MapPeptideIdentifications scored_with_empty = IdentificationDataConverter::exportMapIdentifications(with_empty);
  TEST_EQUAL(scored_with_empty.at({3}).size(), 1)
  TEST_EQUAL(scored_with_empty.at({3})[0].getHits().empty(), true)
  TEST_EQUAL(scored_with_empty.unassigned.size(), 2)
  // the empty identifications change nothing
  for (Size i = 0; i < 2; ++i)
  {
    const PeptideIdentification& id = scored_with_empty.at({i})[0];
    TEST_EQUAL(id.getScoreType(), "q-value")
    TEST_EQUAL(id.getHits().size(), 1)
    TEST_REAL_SIMILAR(id.getHits()[0].getScore(), scored.at({i})[0].getHits()[0].getScore())
  }
  Size n_empty = 0;
  for (const auto& unassigned : scored_with_empty.unassigned)
  {
    if (unassigned.getHits().empty())
    {
      ++n_empty;
      continue;
    }
    TEST_EQUAL(unassigned.getScoreType(), "q-value")
    TEST_REAL_SIMILAR(unassigned.getHits()[0].getScore(), scored.unassigned[0].getHits()[0].getScore())
  }
  TEST_EQUAL(n_empty, 1)

  // the same for an identification list
  PeptideIdentificationList ids = {make_id({make_hit("AAAAAAAK", 0.01, "target")}), make_id({}),
                                   make_id({make_hit("FFFFFFFK", 0.5, "decoy")})};
  fdr.applyBasic(ids, false);
  TEST_EQUAL(ids[0].getScoreType(), "q-value")
  TEST_EQUAL(ids[1].getHits().empty(), true)
}
END_SECTION

START_SECTION([EXTRA] peptide-level FDR scores the best hit of an identification and the hits tied with it)
{
  // Only the best hit of each identification, and a hit tied with it whose peptide has a q-value,
  // get a peptide q-value. Any other hit would keep its search score (0.1) under the q-value score
  // type and pass a q-value filter at 0.25. The best hit is kept even when it is not stored first.
  auto make_psms = []()
  {
    PeptideIdentificationList ids;
    const std::vector<std::tuple<std::string, double, std::string>> psms = {
      {"AAAAAAAK", 90.0, "target"}, {"CCCCCCCK", 80.0, "target"}, {"FFFFFFFK", 50.0, "decoy"}};
    for (const auto& [sequence, score, target_decoy] : psms)
    {
      std::vector<PeptideHit> hits(1);
      hits[0].setSequence(AASequence::fromString(sequence));
      hits[0].setScore(score);
      hits[0].setCharge(2);
      hits[0].setMetaValue("target_decoy", target_decoy);
      if (sequence == "AAAAAAAK")
      {
        hits.push_back(hits[0]); // a much worse candidate for the same spectrum
        hits[1].setSequence(AASequence::fromString("KKKKKKKK"));
        hits[1].setScore(0.1);
        hits.push_back(hits[0]); // tied, and the best hit of another identification: kept
        hits[2].setSequence(AASequence::fromString("CCCCCCCK"));
        hits.push_back(hits[0]); // tied, but its peptide has no q-value: removed
        hits[3].setSequence(AASequence::fromString("EEEEEEEK"));
      }
      if (sequence == "CCCCCCCK") // the same, but stored before the best hit
      {
        hits.insert(hits.begin(), hits[0]);
        hits[0].setSequence(AASequence::fromString("KKKKKKKK"));
        hits[0].setScore(0.1);
      }
      PeptideIdentification id;
      id.setIdentifier("run");
      id.setScoreType("hyperscore");
      id.setHigherScoreBetter(true);
      id.setHits(hits);
      ids.push_back(id);
    }
    return ids;
  };

  auto check = [](const PeptideIdentificationList& ids)
  {
    for (const auto& id : ids)
    {
      if (id.getHits().empty()) { continue; } // a decoy, removed
      std::vector<std::string> sequences;
      for (const auto& hit : id.getHits())
      {
        sequences.push_back(hit.getSequence().toUnmodifiedString());
        TEST_EQUAL(hit.getScore() <= 1.0, true) // a q-value, not the search score
      }
      if (sequences[0] == "AAAAAAAK") { TEST_EQUAL(ListUtils::concatenate(sequences, ","), "AAAAAAAK,CCCCCCCK") }
      else { TEST_EQUAL(sequences.size(), 1) }
      TEST_NOT_EQUAL(sequences[0], "KKKKKKKK")
    }
  };

  FalseDiscoveryRate fdr;
  ConsensusMap cmap = psmMap(make_psms());
  fdr.applyBasicPeptideLevel(cmap, true);
  check(assignedPSMs(cmap));

  PeptideIdentificationList ids = make_psms();
  fdr.applyBasicPeptideLevel(ids);
  check(ids);
}
END_SECTION

START_SECTION(([EXTRA] applyToObservationMatches without 'use_all_hits' scores the match that best-match filtering keeps))
{
  using ID = IdentificationData;
  ID::ScoreDefinition hyperscore;
  hyperscore.name = "hyperscore";
  // spectrum 1: two equally scoring candidates (in the given order); spectrum 2: one candidate
  const auto make = [&](const std::vector<std::pair<std::string, ID::TargetDecoy>>& tie, const std::string& other, ID::TargetDecoy other_state,
                        double other_score) {
    ID data;
    auto& run = data.addRun("search");
    run.setPrimaryScore(run.addScore(hyperscore));
    const auto source = run.addSource({});
    ID::Observation observation;
    observation.data_id = "scan=1";
    const auto first = run.addIdentification(source, observation);
    for (const auto& [sequence, state] : tie)
    {
      ID::MatchData match;
      match.representation = sequence;
      match.charge = 2;
      match.target_decoy = state;
      run.addMatch(first, match, {10.0});
    }
    observation.data_id = "scan=2";
    ID::MatchData match;
    match.representation = other;
    match.charge = 2;
    match.target_decoy = other_state;
    run.addMatch(run.addIdentification(source, observation), match, {other_score});
    return data;
  };
  // q-values by molecule
  const auto qvalues = [](const ID& data, const ID::ScoreDefinition& qvalue) {
    std::map<std::string, std::optional<double>> result;
    const auto& run = data.getRuns().front();
    for (const auto& source : run.getSources())
      for (const auto& query : source.identifications)
        for (const auto& match : query.getMatches())
          result[match.representation] = run.getScore(match.getId(), run.findScore(qvalue));
    return result;
  };
  FalseDiscoveryRate fdr;
  // Tied targets: FDR, best-match filtering and a q-value filter keep the same match in both orders.
  for (const bool reversed : {false, true})
  {
    std::vector<std::pair<std::string, ID::TargetDecoy>> tie = {{"PEPTIDE", ID::TargetDecoy::TARGET}, {"GAS", ID::TargetDecoy::TARGET}};
    if (reversed) std::swap(tie[0], tie[1]);
    auto data = make(tie, "DECOYK", ID::TargetDecoy::DECOY, 1.0);
    const auto qvalue = fdr.applyToObservationMatches(data, hyperscore);
    IDFilter::keepBestMatchPerObservation(data, hyperscore);
    IDFilter::filterObservationMatchesByScore(data, qvalue, 0.05);
    const auto& run = data.getRuns().front();
    ABORT_IF(run.getNumberOfMatches() != 1)
    const auto& survivor = run.getSources()[0].identifications[0].getMatches()[0];
    TEST_EQUAL(survivor.representation, "GAS") // first in value order
    TEST_TRUE(run.getScore(survivor.getId(), run.findScore(qvalue)).has_value())
  }
  // A target/decoy tie: the same q-values in both orders, and the scored match of the tie is the one filtering keeps.
  auto params = fdr.getParameters();
  params.setValue("add_decoy_peptides", "true");
  fdr.setParameters(params);
  std::map<std::string, std::optional<double>> expected;
  for (const bool reversed : {false, true})
  {
    std::vector<std::pair<std::string, ID::TargetDecoy>> tie = {{"PEPTIDE", ID::TargetDecoy::TARGET}, {"GAS", ID::TargetDecoy::DECOY}};
    if (reversed) std::swap(tie[0], tie[1]);
    auto data = make(tie, "SAMPLER", ID::TargetDecoy::TARGET, 5.0);
    const auto qvalue = fdr.applyToObservationMatches(data, hyperscore);
    const auto values = qvalues(data, qvalue);
    if (! reversed) expected = values;
    TEST_TRUE(values == expected)
    TEST_TRUE(values.at("GAS").has_value())
    TEST_FALSE(values.at("PEPTIDE").has_value())
    IDFilter::keepBestMatchPerObservation(data, hyperscore);
    const auto& query = data.getRuns().front().getSources()[0].identifications[0];
    ABORT_IF(query.getMatches().size() != 1)
    TEST_EQUAL(query.getMatches()[0].representation, "GAS")
  }
}
END_SECTION

START_SECTION(([EXTRA] applyToObservationMatches overwrites the FDR scores of an earlier calculation))
{
  using ID = IdentificationData;
  ID::ScoreDefinition hyperscore;
  hyperscore.name = "hyperscore";
  // spectrum 1: targets A (better) and B; spectrum 2: a decoy
  ID data;
  ID::MatchId a, b, decoy;
  {
    auto& run = data.addRun("search");
    run.setPrimaryScore(run.addScore(hyperscore));
    const auto source = run.addSource({});
    ID::Observation observation;
    observation.data_id = "scan=1";
    const auto first = run.addIdentification(source, observation);
    ID::MatchData match;
    match.charge = 2;
    match.target_decoy = ID::TargetDecoy::TARGET;
    match.representation = "PEPTIDEA";
    a = run.addMatch(first, match, {10.0});
    match.representation = "PEPTIDEB";
    b = run.addMatch(first, match, {5.0});
    observation.data_id = "scan=2";
    match.representation = "DECOYK";
    match.target_decoy = ID::TargetDecoy::DECOY;
    decoy = run.addMatch(run.addIdentification(source, observation), match, {1.0});
  }
  const auto has_qvalue = [&](ID::MatchId match, const ID::ScoreDefinition& qvalue) {
    const auto& run = data.getRun("search");
    return run.getScore(match, run.findScore(qvalue)).has_value();
  };
  FalseDiscoveryRate fdr;
  auto qvalue = fdr.applyToObservationMatches(data, hyperscore);
  TEST_TRUE(has_qvalue(a, qvalue))
  TEST_FALSE(has_qvalue(b, qvalue))
  // After rescoring, B is the best match: A loses its q-value.
  auto& rescored = data.getRun("search");
  rescored.setScore(b, rescored.findScore(hyperscore), 20.0);
  qvalue = fdr.applyToObservationMatches(data, hyperscore);
  TEST_FALSE(has_qvalue(a, qvalue))
  TEST_TRUE(has_qvalue(b, qvalue))
  // Decoys included, then excluded: the decoy loses its q-value.
  auto params = fdr.getParameters();
  params.setValue("add_decoy_peptides", "true");
  fdr.setParameters(params);
  qvalue = fdr.applyToObservationMatches(data, hyperscore);
  TEST_TRUE(has_qvalue(decoy, qvalue))
  params.setValue("add_decoy_peptides", "false");
  fdr.setParameters(params);
  qvalue = fdr.applyToObservationMatches(data, hyperscore);
  TEST_FALSE(has_qvalue(decoy, qvalue))
  TEST_TRUE(has_qvalue(b, qvalue))
  // The q-values of all matches as the primary score: a calculation that would remove one is rejected and changes nothing.
  params.setValue("add_decoy_peptides", "true");
  params.setValue("use_all_hits", "true");
  fdr.setParameters(params);
  qvalue = fdr.applyToObservationMatches(data, hyperscore);
  data.setPrimaryScore(qvalue);
  const ID before(data);
  params.setValue("add_decoy_peptides", "false");
  fdr.setParameters(params);
  TEST_EXCEPTION(Exception::IllegalArgument, fdr.applyToObservationMatches(data, hyperscore))
  TEST_TRUE(data == before)
  TEST_TRUE(has_qvalue(decoy, qvalue))
}
END_SECTION

delete ptr;

START_SECTION((void applyBasic(ConsensusMap & cmap, bool include_unassigned_peptides)))
{
  using Internal::ClassTest::NativeIdentificationDetail::peptideDifference;
  vector<ProteinIdentification> prot_ids;
  PeptideIdentificationList pep_ids;
  IdXMLFile().load(OPENMS_GET_TEST_DATA_PATH("FalseDiscoveryRate_OMSSA.idXML"), prot_ids, pep_ids);
  FalseDiscoveryRate fdr;

  // With the unassigned PSMs, the PSMs of the map get what they get together.
  auto cmap = omssaMap(prot_ids, pep_ids);
  const auto assigned_count = assignedPSMs(cmap).size();
  auto expected = allPSMs(cmap);
  fdr.applyBasic(prot_ids, expected);
  fdr.applyBasic(cmap, true);
  TEST_EQUAL(cmap.getIdentificationData().getPrimaryScoreDefinition()->name, "q-value")
  TEST_EQUAL(unassignedPSMs(cmap).size(), pep_ids.size() - assigned_count) // the unassigned ones stay
  auto actual = allPSMs(cmap);
  TEST_EQUAL(peptideDifference(expected, actual), "")
  TEST_EQUAL(actual[0].getScoreType(), "q-value")
  TEST_TRUE(actual[0].getHits()[0].metaValueExists("OMSSA_score"))

  // Without, the FDR is that of the assigned PSMs; the unassigned ones get the q-value of their score, keep their decoys.
  cmap = omssaMap(prot_ids, pep_ids);
  expected = assignedPSMs(cmap);
  TEST_EQUAL(expected.size(), assigned_count)
  fdr.applyBasic(prot_ids, expected);
  fdr.applyBasic(cmap, false);
  TEST_EQUAL(peptideDifference(expected, assignedPSMs(cmap)), "")
  std::map<double, double> q_values; // OMSSA score -> q-value of the assigned PSMs
  for (const auto& id : expected)
    for (const auto& hit : id.getHits())
      q_values[hit.getMetaValue("OMSSA_score")] = hit.getScore();
  Size decoys = 0, shared_scores = 0;
  for (const auto& id : unassignedPSMs(cmap))
  {
    TEST_EQUAL(id.getScoreType(), "q-value")
    TEST_EQUAL(id.isHigherScoreBetter(), false)
    for (const auto& hit : id.getHits())
    {
      TEST_EQUAL(hit.getScore() >= 0.0 && hit.getScore() <= 1.0, true)
      if (hit.getMetaValue("target_decoy") == "decoy") ++decoys;
      const auto found = q_values.find(hit.getMetaValue("OMSSA_score"));
      if (found == q_values.end()) continue;
      ++shared_scores;
      TEST_REAL_SIMILAR(hit.getScore(), found->second)
    }
  }
  TEST_NOT_EQUAL(decoys, 0)
  TEST_NOT_EQUAL(shared_scores, 0)
}
END_SECTION

START_SECTION((double rocN(const ConsensusMap& ids, Size fp_cutoff, bool include_unassigned_peptides) const))
{
  vector<ProteinIdentification> prot_ids;
  PeptideIdentificationList pep_ids;
  IdXMLFile().load(OPENMS_GET_TEST_DATA_PATH("FalseDiscoveryRate_OMSSA.idXML"), prot_ids, pep_ids);
  FalseDiscoveryRate fdr;
  const auto cmap = omssaMap(prot_ids, pep_ids);
  const auto all = allPSMs(cmap);
  const auto assigned = assignedPSMs(cmap);
  TEST_REAL_SIMILAR(fdr.rocN(cmap, 50, true), fdr.rocN(all, 50))
  TEST_REAL_SIMILAR(fdr.rocN(cmap, 50, false), fdr.rocN(assigned, 50))
  TEST_REAL_SIMILAR(fdr.rocN(cmap, 50, prot_ids[1].getIdentifier(), true), fdr.rocN(all, 50, prot_ids[1].getIdentifier()))
}
END_SECTION

START_SECTION((void applyBasicPeptideLevel(ConsensusMap & map, bool include_unassigned)))
{
  vector<ProteinIdentification> prot_ids;
  PeptideIdentificationList pep_ids;
  IdXMLFile().load(OPENMS_GET_TEST_DATA_PATH("FalseDiscoveryRate_OMSSA.idXML"), prot_ids, pep_ids);
  FalseDiscoveryRate fdr;
  // With the unassigned PSMs, (best) hits get the q-values of their peptides as with the PSMs together.
  auto cmap = omssaMap(prot_ids, pep_ids);
  auto expected = allPSMs(cmap);
  fdr.applyBasicPeptideLevel(expected);
  fdr.applyBasicPeptideLevel(cmap, true);
  const auto actual = allPSMs(cmap);
  ABORT_IF(actual.size() != expected.size())
  Size compared = 0;
  for (Size i = 0; i < actual.size(); ++i)
  {
    TEST_EQUAL(actual[i].getHits().size(), expected[i].getHits().size())
    if (expected[i].getHits().empty() || actual[i].getHits().empty()) continue;
    TEST_EQUAL(actual[i].getScoreType(), expected[i].getScoreType())
    TEST_REAL_SIMILAR(actual[i].getHits()[0].getScore(), expected[i].getHits()[0].getScore())
    TEST_EQUAL(actual[i].getHits()[0].getMetaValue("OMSSA"), expected[i].getHits()[0].getMetaValue("OMSSA"))
    ++compared;
  }
  TEST_NOT_EQUAL(compared, 0)
}
END_SECTION

START_SECTION([EXTRA] applyBasic(ids, hsb, charge, identifier) converts only the hits of that run and charge)
{
  auto make_id = [](const std::string& run, std::vector<std::tuple<double, std::string, int>> hits)
  {
    PeptideIdentification id;
    id.setIdentifier(run);
    id.setScoreType("score");
    id.setHigherScoreBetter(true);
    std::vector<PeptideHit> phs;
    for (const auto& [score, td, charge] : hits)
    {
      PeptideHit hit(score, 1, charge, AASequence::fromString("PEPTIDE"));
      hit.setMetaValue("target_decoy", td);
      phs.push_back(hit);
    }
    id.setHits(phs);
    return id;
  };
  PeptideIdentificationList ids;
  ids.push_back(make_id("run1", {{10.0, "target", 2}}));
  ids.push_back(make_id("run1", {{9.0, "target", 2}}));
  ids.push_back(make_id("run1", {{8.0, "target", 2}}));
  ids.push_back(make_id("run1", {{5.0, "decoy", 2}}));
  // charge 3, scoring above every charge-2 hit: not part of the charge-2 FDR, so not converted
  ids.push_back(make_id("run1", {{50.0, "target", 3}}));
  // another run: not converted either
  ids.push_back(make_id("run2", {{7.0, "target", 2}}));

  FalseDiscoveryRate fdr;
  fdr.applyBasic(ids, true, 2, "run1");
  // charge 2 of run 1, best first: 10 T, 9 T, 8 T, 5 D -> (D+1)/T = 1, 1/2, 1/3, 2/3 -> q-values 1/3
  for (Size i = 0; i < 3; ++i)
  {
    TEST_EQUAL(ids[i].getScoreType(), "q-value")
    TEST_REAL_SIMILAR(ids[i].getHits()[0].getScore(), 1.0 / 3.0)
  }
  TEST_EQUAL(ids[3].getHits().size(), 0) // decoy removed
  TEST_EQUAL(ids[4].getScoreType(), "score")
  TEST_EQUAL(ids[4].isHigherScoreBetter(), true)
  TEST_REAL_SIMILAR(ids[4].getHits()[0].getScore(), 50.0)
  TEST_EQUAL(ids[4].getHits()[0].metaValueExists("score_score"), false)
  TEST_EQUAL(ids[5].getScoreType(), "score")
  TEST_REAL_SIMILAR(ids[5].getHits()[0].getScore(), 7.0)
}
END_SECTION

START_SECTION([EXTRA] a hit scoring better than every scored hit gets the FDR of the best one (ConsensusMap, per charge))
{
  // Only the best hit of an identification is scored. Identification B's best hit has charge 3, so its charge-2 hit,
  // which scores above every scored charge-2 hit, is converted with the charge-2 FDRs without having been scored.
  auto make_id = [](std::vector<std::tuple<double, std::string, int>> hits)
  {
    PeptideIdentification id;
    id.setIdentifier("run1");
    id.setScoreType("score");
    id.setHigherScoreBetter(true);
    std::vector<PeptideHit> phs;
    for (const auto& [score, td, charge] : hits)
    {
      PeptideHit hit(score, 1, charge, AASequence::fromString("PEPTIDE"));
      hit.setMetaValue("target_decoy", td);
      phs.push_back(hit);
    }
    id.setHits(phs);
    return id;
  };
  vector<ProteinIdentification> runs(2);
  for (Size r = 0; r < 2; ++r)
  {
    runs[r].setIdentifier(r == 0 ? "run1" : "run2");
    ProteinIdentification::SearchParameters sp;
    sp.charges = "2";
    runs[r].setSearchParameters(sp);
  }
  PeptideIdentificationList unassigned;
  unassigned.push_back(make_id({{10.0, "target", 2}}));
  unassigned.push_back(make_id({{9.0, "target", 2}}));
  unassigned.push_back(make_id({{8.0, "target", 2}}));
  unassigned.push_back(make_id({{5.0, "decoy", 2}}));
  unassigned.push_back(make_id({{50.0, "target", 3}, {40.0, "target", 2}}));
  ConsensusMap cmap = unassignedMap(runs, unassigned);

  FalseDiscoveryRate fdr;
  Param p = fdr.getParameters();
  p.setValue("treat_runs_separately", "true");
  p.setValue("split_charge_variants", "true");
  fdr.setParameters(p);
  fdr.applyBasic(cmap, true);
  const PeptideIdentificationList scored = unassignedPSMs(cmap);
  ABORT_IF(scored.size() != 5)
  const auto& b_hits = scored[4].getHits();
  TEST_EQUAL(b_hits.size(), 2)
  TEST_REAL_SIMILAR(b_hits[0].getScore(), 1.0) // charge 3 is not in the charge range: no FDRs, so FDR 1
  TEST_REAL_SIMILAR(b_hits[0].getMetaValue("score_score"), 50.0)
  TEST_REAL_SIMILAR(b_hits[1].getScore(), 1.0 / 3.0) // the q-value of the best charge-2 score (10)
}
END_SECTION

START_SECTION([EXTRA] applyBasic(run_info, ids) with split_charge_variants: every charge in the charge range of the search gets its own FDR)
{
  auto make_id = [](double score, const std::string& td, int charge)
  {
    PeptideIdentification id;
    id.setIdentifier("run1");
    id.setScoreType("score");
    id.setHigherScoreBetter(true);
    PeptideHit hit(score, 1, charge, AASequence::fromString("PEPTIDE"));
    hit.setMetaValue("target_decoy", td);
    id.setHits({hit});
    return id;
  };
  PeptideIdentificationList ids;
  // charge 1: 10 T, 9 T, 8 T, 5 D -> q-values 1/3
  ids.push_back(make_id(10.0, "target", 1));
  ids.push_back(make_id(9.0, "target", 1));
  ids.push_back(make_id(8.0, "target", 1));
  ids.push_back(make_id(5.0, "decoy", 1));
  // charge 2: 20 T, 19 T -> (0+1)/1 = 1, 1/2 -> q-values 1/2
  ids.push_back(make_id(20.0, "target", 2));
  ids.push_back(make_id(19.0, "target", 2));
  // no hits of charge 3 (part of the range)
  std::vector<ProteinIdentification> runs(1);
  runs[0].setIdentifier("run1");
  ProteinIdentification::SearchParameters sp;
  sp.charges = "1-3";
  runs[0].setSearchParameters(sp);

  FalseDiscoveryRate fdr;
  Param p = fdr.getParameters();
  p.setValue("split_charge_variants", "true");
  fdr.setParameters(p);
  fdr.applyBasic(runs, ids);
  for (Size i = 0; i < 3; ++i)
  {
    TEST_REAL_SIMILAR(ids[i].getHits()[0].getScore(), 1.0 / 3.0)
  }
  TEST_EQUAL(ids[3].getHits().size(), 0) // decoy removed
  for (Size i = 4; i < 6; ++i)
  {
    TEST_EQUAL(ids[i].getScoreType(), "q-value")
    TEST_REAL_SIMILAR(ids[i].getHits()[0].getScore(), 0.5)
    TEST_REAL_SIMILAR(ids[i].getHits()[0].getMetaValue("score_score"), i == 4 ? 20.0 : 19.0)
  }

  // the same per run: charge 3 without hits is skipped too
  PeptideIdentificationList ids2;
  ids2.push_back(make_id(20.0, "target", 2));
  ids2.push_back(make_id(19.0, "target", 2));
  p.setValue("treat_runs_separately", "true");
  fdr.setParameters(p);
  fdr.applyBasic(runs, ids2);
  TEST_REAL_SIMILAR(ids2[0].getHits()[0].getScore(), 0.5)
}
END_SECTION

START_SECTION([EXTRA] applyBasic(ConsensusMap) per run: each run gets FDRs from its own scores)
{
  auto make_id = [](const std::string& run, double score, const std::string& td)
  {
    PeptideIdentification id;
    id.setIdentifier(run);
    id.setScoreType("score");
    id.setHigherScoreBetter(true);
    PeptideHit hit(score, 1, 2, AASequence::fromString("PEPTIDE"));
    hit.setMetaValue("target_decoy", td);
    id.setHits({hit});
    return id;
  };
  vector<ProteinIdentification> runs(2);
  runs[0].setIdentifier("run1");
  runs[1].setIdentifier("run2");
  PeptideIdentificationList unassigned;
  unassigned.push_back(make_id("run1", 10.0, "target"));
  unassigned.push_back(make_id("run1", 5.0, "decoy"));
  unassigned.push_back(make_id("run2", 4.0, "target"));
  unassigned.push_back(make_id("run2", 3.0, "target"));
  ConsensusMap cmap = unassignedMap(runs, unassigned);

  FalseDiscoveryRate fdr;
  Param p = fdr.getParameters();
  p.setValue("treat_runs_separately", "true");
  fdr.setParameters(p);
  fdr.applyBasic(cmap, true);
  // run 2 alone: 4 T, 3 T -> (0+1)/1 = 1, 1/2 -> q-values 0.5 (scores of run 1 included: 2/3)
  Size n_run2 = 0;
  for (const auto& id : unassignedPSMs(cmap))
  {
    if (id.getIdentifier() != "run2") continue;
    ++n_run2;
    TEST_EQUAL(id.getHits().size(), 1)
    TEST_REAL_SIMILAR(id.getHits()[0].getScore(), 0.5)
  }
  TEST_EQUAL(n_run2, 2)

  // the same per charge
  for (auto& run : runs)
  {
    ProteinIdentification::SearchParameters sp;
    sp.charges = "2";
    run.setSearchParameters(sp);
  }
  ConsensusMap per_charge = unassignedMap(runs, unassigned);
  p.setValue("split_charge_variants", "true");
  fdr.setParameters(p);
  fdr.applyBasic(per_charge, true);
  n_run2 = 0;
  for (const auto& id : unassignedPSMs(per_charge))
  {
    if (id.getIdentifier() != "run2") continue;
    ++n_run2;
    TEST_REAL_SIMILAR(id.getHits()[0].getScore(), 0.5)
  }
  TEST_EQUAL(n_run2, 2)
}
END_SECTION

START_SECTION([EXTRA] applyBasic(ConsensusMap) per run: a run without PSMs in the scope gets the FDR 1)
{
  // Every PSM of a map is rescored (the score of a run covers all its PSMs). A run without PSMs in the scope (here: all
  // are unassigned, which are left out) has no FDRs of its own: its PSMs get the FDR 1, not the FDRs of other runs.
  auto make_id = [](const std::string& run, double score, const std::string& td)
  {
    PeptideIdentification id;
    id.setIdentifier(run);
    id.setScoreType("score");
    id.setHigherScoreBetter(true);
    PeptideHit hit(score, 1, 2, AASequence::fromString("PEPTIDE"));
    hit.setMetaValue("target_decoy", td);
    id.setHits({hit});
    return id;
  };
  ConsensusMap cmap;
  MapPeptideIdentifications ids;
  ids.proteins.resize(2);
  ids.proteins[0].setIdentifier("run1");
  ids.proteins[1].setIdentifier("run2");
  for (const auto& [score, td] : std::vector<std::pair<double, std::string>>{{10.0, "target"}, {9.0, "target"}, {5.0, "decoy"}})
  {
    ConsensusFeature feature;
    feature.setUniqueId(cmap.size() + 1);
    ids.features[{cmap.size()}].push_back(make_id("run1", score, td));
    cmap.push_back(feature);
  }
  ids.unassigned.push_back(make_id("run2", 9.5, "target"));
  ids.unassigned.push_back(make_id("run2", 3.0, "decoy"));
  IdentificationDataConverter::importMapIdentifications(cmap, ids);

  FalseDiscoveryRate fdr;
  Param p = fdr.getParameters();
  p.setValue("treat_runs_separately", "true");
  fdr.setParameters(p);
  fdr.applyBasic(cmap, false);
  // run 1: 10 T, 9 T, 5 D -> (D+1)/T = 1, 1/2, 1 -> q-values 1/2 (its FDRs would give run 2's 9.5 the q-value 1/2)
  Size n_targets = 0;
  for (const auto& id : assignedPSMs(cmap))
  {
    for (const auto& hit : id.getHits())
    {
      ++n_targets;
      TEST_REAL_SIMILAR(hit.getScore(), 0.5)
    }
  }
  TEST_EQUAL(n_targets, 2) // the decoy is removed
  const PeptideIdentificationList run2 = unassignedPSMs(cmap);
  ABORT_IF(run2.size() != 2)
  for (const auto& id : run2)
  {
    TEST_EQUAL(id.getScoreType(), "q-value")
    TEST_EQUAL(id.getHits().size(), 1) // out of the scope: the decoy stays
    TEST_REAL_SIMILAR(id.getHits()[0].getScore(), 1.0)
  }
}
END_SECTION

START_SECTION([EXTRA] apply(std::vector<ProteinIdentification>&) without identifications)
{
  std::vector<ProteinIdentification> no_ids;
  FalseDiscoveryRate fdr;
  fdr.apply(no_ids); // only warns
  TEST_EQUAL(no_ids.empty(), true)
}
END_SECTION

START_SECTION([EXTRA] rocN(ConsensusMap, fp_cutoff, identifier) with a first feature without identifications)
{
  ConsensusMap cmap;
  cmap.resize(2); // the first feature has no identifications
  MapPeptideIdentifications ids;
  ids.proteins.resize(1);
  ids.proteins[0].setIdentifier("run1");
  PeptideIdentificationList& pep_ids = ids.features[{1}];
  for (const auto& [score, td] : std::vector<std::pair<double, std::string>>{{10.0, "target"}, {9.0, "decoy"}, {8.0, "target"}})
  {
    PeptideIdentification id;
    id.setIdentifier("run1");
    id.setScoreType("score");
    id.setHigherScoreBetter(true);
    PeptideHit hit(score, 1, 2, AASequence::fromString("PEPTIDE"));
    hit.setMetaValue("target_decoy", td);
    id.setHits({hit});
    pep_ids.push_back(id);
  }
  IdentificationDataConverter::importMapIdentifications(cmap, ids);
  FalseDiscoveryRate fdr;
  // the same as without identifier, which finds the orientation in the second feature
  TEST_REAL_SIMILAR(fdr.rocN(cmap, 0, "run1", false), fdr.rocN(cmap, 0, false))
  ConsensusMap empty;
  TEST_EXCEPTION(Exception::MissingInformation, fdr.rocN(empty, 0, "run1", false))
}
END_SECTION

START_SECTION([EXTRA] per-charge FDR with identifications spanning charges and best hits only and lower scores better)
{
  // Only the best hit of an identification is a PSM (use_all_hits = false). The FDRs of all charges are calculated from
  // the unconverted PSMs; then every hit gets the FDR of its charge, or 1 if its charge has no PSM.
  auto make_id = [](const std::string& run, std::vector<std::tuple<double, std::string, int>> hits)
  {
    PeptideIdentification id;
    id.setIdentifier(run);
    id.setScoreType("score");
    id.setHigherScoreBetter(false);
    std::vector<PeptideHit> phs;
    for (const auto& [score, td, charge] : hits)
    {
      PeptideHit hit(score, 1, charge, AASequence::fromString("PEPTIDE"));
      hit.setMetaValue("target_decoy", td);
      phs.push_back(hit);
    }
    id.setHits(phs);
    return id;
  };
  auto make_ids = [&make_id](const std::string& run)
  {
    PeptideIdentificationList ids;
    ids.push_back(make_id(run, {{0.0005, "target", 2}}));                            // A
    ids.push_back(make_id(run, {{0.001, "decoy", 2}, {0.002, "target", 3}}));        // M: a decoy PSM; charge 3 only secondary
    ids.push_back(make_id(run, {{0.01, "target", 3}}));                              // X1
    ids.push_back(make_id(run, {{0.02, "target", 3}}));                              // X2
    ids.push_back(make_id(run, {{0.03, "target", 3}}));                              // X3
    ids.push_back(make_id(run, {{0.5, "decoy", 3}}));                                // Y
    ids.push_back(make_id(run, {{0.0007, "target", 2}, {0.003, "target", 4}}));      // R: charge 4 has no PSM
    ids.push_back(make_id(run, {{0.0006, "target", 2}, {0.0001, "decoy", 4}}));      // S: a secondary decoy of charge 4
    return ids;
  };
  // charge 2 PSMs: 0.0005 T, 0.0006 T, 0.0007 T, 0.001 D -> (D+1)/T = 1, 1/2, 1/3, 2/3 -> q-values 1/3
  // charge 3 PSMs: 0.01 T, 0.02 T, 0.03 T, 0.5 D -> q-values 1/3; M's 0.002 (not a PSM) is better than all: 1/3
  // charge 4: no PSM -> FDR 1
  auto check = [](const PeptideIdentificationList& ids)
  {
    TEST_EQUAL(ids[0].getScoreType(), "q-value")
    TEST_EQUAL(ids[0].isHigherScoreBetter(), false)
    TEST_REAL_SIMILAR(ids[0].getHits()[0].getScore(), 1.0 / 3.0)
    TEST_EQUAL(ids[1].getHits().size(), 1) // the decoy is removed
    TEST_REAL_SIMILAR(ids[1].getHits()[0].getScore(), 1.0 / 3.0)
    TEST_REAL_SIMILAR(ids[1].getHits()[0].getMetaValue("score_score"), 0.002)
    for (Size i = 2; i < 5; ++i) TEST_REAL_SIMILAR(ids[i].getHits()[0].getScore(), 1.0 / 3.0)
    TEST_EQUAL(ids[5].getHits().size(), 0)
    TEST_EQUAL(ids[6].getHits().size(), 2)
    TEST_REAL_SIMILAR(ids[6].getHits()[0].getScore(), 1.0 / 3.0)
    TEST_REAL_SIMILAR(ids[6].getHits()[1].getScore(), 1.0)
    TEST_REAL_SIMILAR(ids[6].getHits()[1].getMetaValue("score_score"), 0.003)
    TEST_EQUAL(ids[7].getHits().size(), 1) // the secondary decoy is removed too
    TEST_EQUAL(ids[7].getHits()[0].getCharge(), 2)
  };
  std::vector<ProteinIdentification> runs(2);
  for (Size r = 0; r < 2; ++r)
  {
    runs[r].setIdentifier(r == 0 ? "run1" : "run2");
    ProteinIdentification::SearchParameters sp;
    sp.charges = "2-4";
    runs[r].setSearchParameters(sp);
  }
  FalseDiscoveryRate fdr;
  Param p = fdr.getParameters();
  p.setValue("split_charge_variants", "true");
  fdr.setParameters(p);
  {
    PeptideIdentificationList ids = make_ids("run1");
    fdr.applyBasic(std::vector<ProteinIdentification>{runs[0]}, ids);
    check(ids);
  }
  p.setValue("treat_runs_separately", "true");
  fdr.setParameters(p);
  {
    PeptideIdentificationList ids = make_ids("run1");
    fdr.applyBasic(runs, ids);
    check(ids);
  }
  {
    // On identification data, the PSM of an identification is its best-scoring match, not its first hit (see
    // IdentificationData::QueryMatches::getBestMatch()). S's decoy (0.0001) scores better than its first hit, so it
    // would be the charge-4 PSM there and replace S's target among the charge-2 PSMs: it is made secondary by its
    // score too (0.004, worse than 0.0006), so that S is the same case as above.
    PeptideIdentificationList ids = make_ids("run1");
    ids[7].getHits()[1].setScore(0.004);
    ConsensusMap cmap = unassignedMap(runs, ids);
    fdr.applyBasic(cmap, true);
    const PeptideIdentificationList scored = unassignedPSMs(cmap);
    ABORT_IF(scored.size() != ids.size())
    check(scored);
  }

  // one identification, charges 2 and 3 in the range, charge 3 without a PSM: both hits get FDRs (q = 1)
  PeptideIdentificationList single;
  single.push_back(make_id("run1", {{0.001, "target", 2}, {0.002, "target", 3}}));
  std::vector<ProteinIdentification> run23(1);
  run23[0].setIdentifier("run1");
  ProteinIdentification::SearchParameters sp23;
  sp23.charges = "2-3";
  run23[0].setSearchParameters(sp23);
  p.setValue("treat_runs_separately", "false");
  fdr.setParameters(p);
  fdr.applyBasic(run23, single);
  TEST_EQUAL(single[0].getScoreType(), "q-value")
  TEST_REAL_SIMILAR(single[0].getHits()[0].getScore(), 1.0)
  TEST_REAL_SIMILAR(single[0].getHits()[1].getScore(), 1.0) // not its raw score 0.002
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
START_SECTION((void applyEstimated(ProteinIdentification& id, bool groups_too = true) const))
{
  // posteriors of a protein inference; q = mean PEP of the targets at least as good, ties accepted together
  auto makeRun = [](bool as_pep)
  {
    ProteinIdentification run;
    run.setScoreType(as_pep ? "Posterior Error Probability" : "Posterior Probability");
    run.setHigherScoreBetter(!as_pep);
    const std::vector<std::tuple<std::string, double, int>> hits {
      // accession, posterior, 1 target / 0 decoy / -1 no annotation
      {"P1", 0.99, 1}, {"P2", 0.9, 1}, {"DECOY_X", 0.8, 0}, {"P3", 0.8, 1}, {"P4", 0.5, 1}, {"U", 0.2, -1}};
    for (const auto& [acc, pp, td] : hits)
    {
      ProteinHit h;
      h.setAccession(acc);
      h.setScore(as_pep ? 1.0 - pp : pp);
      if (td >= 0) h.setTargetDecoyType(td == 1 ? ProteinHit::TargetDecoyType::TARGET : ProteinHit::TargetDecoyType::DECOY);
      run.insertHit(h);
    }
    auto group = [&](std::vector<std::string> accs, double pp)
    {
      ProteinIdentification::ProteinGroup g;
      g.accessions = accs;
      g.probability = as_pep ? 1.0 - pp : pp;
      run.getIndistinguishableProteins().push_back(g);
    };
    group({"P1"}, 0.99);
    group({"P2", "P3"}, 0.95);
    group({"DECOY_X"}, 0.8);
    group({"P4"}, 0.5);
    return run;
  };

  for (bool as_pep : {false, true})
  {
    ProteinIdentification run = makeRun(as_pep);
    FalseDiscoveryRate fdr;
    fdr.applyEstimated(run, true);
    TEST_EQUAL(run.getScoreType(), "q-value")
    TEST_EQUAL(run.isHigherScoreBetter(), false)
    // PEPs of the targets in order: 0.01, 0.1, 0.2 (tied with the decoy), 0.5, 0.8 (no annotation: target)
    std::map<std::string, double> q;
    for (const auto& h : run.getHits()) q[h.getAccession()] = h.getScore();
    TEST_EQUAL(q.size(), 5) // the decoy is removed (add_decoy_proteins false)
    TEST_REAL_SIMILAR(q["P1"], 0.01)
    TEST_REAL_SIMILAR(q["P2"], 0.055)
    TEST_REAL_SIMILAR(q["P3"], 0.31 / 3.0)
    TEST_REAL_SIMILAR(q["P4"], 0.81 / 4.0)
    TEST_REAL_SIMILAR(q["U"], 1.61 / 5.0)
    TEST_REAL_SIMILAR(static_cast<double>(run.getHits()[0].getMetaValue(as_pep ? "Posterior Error Probability_score" : "Posterior Probability_score")),
                      as_pep ? 0.01 : 0.99)
    // groups: target PEPs 0.01, 0.05, (decoy group), 0.5
    const auto& groups = run.getIndistinguishableProteins();
    TEST_REAL_SIMILAR(groups[0].probability, 0.01)
    TEST_REAL_SIMILAR(groups[1].probability, 0.03)
    TEST_REAL_SIMILAR(groups[2].probability, 0.03) // the decoy group accepts no further target
    TEST_REAL_SIMILAR(groups[3].probability, 0.56 / 3.0)
    TEST_EQUAL(run.getMetaValue(Constants::UserParam::PROTEIN_GROUP_SCORE_TYPE, "").toString(), "q-value")
  }

  // decoys kept on request, with the q-value at their score; groups untouched without groups_too
  ProteinIdentification run = makeRun(false);
  FalseDiscoveryRate fdr;
  Param p = fdr.getParameters();
  p.setValue("add_decoy_proteins", "true");
  fdr.setParameters(p);
  fdr.applyEstimated(run, false);
  TEST_EQUAL(run.getHits().size(), 6)
  TEST_REAL_SIMILAR(run.getHits()[2].getScore(), 0.31 / 3.0)
  TEST_REAL_SIMILAR(run.getIndistinguishableProteins()[1].probability, 0.95)
  TEST_EQUAL(run.metaValueExists(Constants::UserParam::PROTEIN_GROUP_SCORE_TYPE), false)

  // an undefined posterior (NaN) takes no part in the estimate and is not accepted at any level: q = 1 (for proteins
  // and groups), even next to a confident one
  {
    ProteinIdentification nan_run;
    nan_run.setScoreType("Posterior Probability");
    nan_run.setHigherScoreBetter(true);
    for (const auto& [acc, pp] : std::vector<std::pair<std::string, double>>{{"P1", 0.999}, {"P2", std::numeric_limits<double>::quiet_NaN()}})
    {
      ProteinHit h;
      h.setAccession(acc);
      h.setScore(pp);
      h.setTargetDecoyType(ProteinHit::TargetDecoyType::TARGET);
      nan_run.insertHit(h);
      ProteinIdentification::ProteinGroup g;
      g.accessions = {acc};
      g.probability = pp;
      nan_run.getIndistinguishableProteins().push_back(g);
    }
    FalseDiscoveryRate().applyEstimated(nan_run, true);
    TEST_REAL_SIMILAR(nan_run.getHits()[0].getScore(), 0.001)
    TEST_REAL_SIMILAR(nan_run.getHits()[1].getScore(), 1.0)
    TEST_REAL_SIMILAR(nan_run.getIndistinguishableProteins()[0].probability, 0.001)
    TEST_REAL_SIMILAR(nan_run.getIndistinguishableProteins()[1].probability, 1.0)
  }

  // the same for infinite posteriors (+inf and -inf, proteins and groups), in both score directions; it must terminate
  for (bool as_pep : {false, true})
  {
    ProteinIdentification inf_run;
    inf_run.setScoreType(as_pep ? "Posterior Error Probability" : "Posterior Probability");
    inf_run.setHigherScoreBetter(!as_pep);
    const double inf = std::numeric_limits<double>::infinity();
    for (const auto& [acc, pp] : std::vector<std::pair<std::string, double>>{{"P1", 0.999}, {"P2", inf}, {"P3", -inf}})
    {
      ProteinHit h;
      h.setAccession(acc);
      h.setScore(as_pep ? 1.0 - pp : pp);
      h.setTargetDecoyType(ProteinHit::TargetDecoyType::TARGET);
      inf_run.insertHit(h);
      ProteinIdentification::ProteinGroup g;
      g.accessions = {acc};
      g.probability = as_pep ? 1.0 - pp : pp;
      inf_run.getIndistinguishableProteins().push_back(g);
    }
    FalseDiscoveryRate().applyEstimated(inf_run, true);
    TEST_EQUAL(inf_run.getHits().size(), 3)
    TEST_REAL_SIMILAR(inf_run.getHits()[0].getScore(), 0.001)
    TEST_REAL_SIMILAR(inf_run.getHits()[1].getScore(), 1.0)
    TEST_REAL_SIMILAR(inf_run.getHits()[2].getScore(), 1.0)
    TEST_REAL_SIMILAR(inf_run.getIndistinguishableProteins()[0].probability, 0.001)
    TEST_REAL_SIMILAR(inf_run.getIndistinguishableProteins()[1].probability, 1.0)
    TEST_REAL_SIMILAR(inf_run.getIndistinguishableProteins()[2].probability, 1.0)
  }

  // no valid score at all, for the groups or for the proteins: the run is still converted completely (score types,
  // decoy removal), every invalid score gets q = 1
  {
    const double inf = std::numeric_limits<double>::infinity();
    const auto makeInvalidRun = [inf](double p1, double p2, double g1, double g2)
    {
      ProteinIdentification run;
      run.setScoreType("Posterior Probability");
      run.setHigherScoreBetter(true);
      run.setMetaValue(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD, 0.5);
      for (const auto& [acc, pp, gp, decoy] : std::vector<std::tuple<std::string, double, double, bool>>{
             {"P1", p1, g1, false}, {"P2", p2, g2, false}, {"DECOY_P3", -inf, -inf, true}})
      {
        ProteinHit h;
        h.setAccession(acc);
        h.setScore(pp);
        h.setTargetDecoyType(decoy ? ProteinHit::TargetDecoyType::DECOY : ProteinHit::TargetDecoyType::TARGET);
        run.insertHit(h);
        ProteinIdentification::ProteinGroup g;
        g.accessions = {acc};
        g.probability = gp;
        run.getIndistinguishableProteins().push_back(g);
      }
      return run;
    };
    const double nan = std::numeric_limits<double>::quiet_NaN();

    // all groups invalid, proteins valid
    ProteinIdentification bad_groups = makeInvalidRun(0.999, 0.9, -inf, nan);
    FalseDiscoveryRate().applyEstimated(bad_groups, true);
    TEST_EQUAL(bad_groups.getScoreType(), "q-value")
    TEST_EQUAL(bad_groups.getHits().size(), 2)
    TEST_REAL_SIMILAR(bad_groups.getHits()[0].getScore(), 0.001)
    TEST_REAL_SIMILAR(bad_groups.getHits()[1].getScore(), (0.001 + 0.1) / 2.0)
    TEST_EQUAL(bad_groups.getMetaValue(Constants::UserParam::PROTEIN_GROUP_SCORE_TYPE), "q-value")
    TEST_EQUAL(bad_groups.metaValueExists(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD), false)
    for (const auto& g : bad_groups.getIndistinguishableProteins())
    {
      TEST_REAL_SIMILAR(g.probability, 1.0)
    }

    // all proteins invalid, groups valid
    ProteinIdentification bad_proteins = makeInvalidRun(inf, nan, 0.999, 0.9);
    FalseDiscoveryRate().applyEstimated(bad_proteins, true);
    TEST_EQUAL(bad_proteins.getScoreType(), "q-value")
    TEST_EQUAL(bad_proteins.isHigherScoreBetter(), false)
    TEST_EQUAL(bad_proteins.getHits().size(), 2) // the decoy is removed
    TEST_REAL_SIMILAR(bad_proteins.getHits()[0].getScore(), 1.0)
    TEST_REAL_SIMILAR(bad_proteins.getHits()[1].getScore(), 1.0)
    TEST_EQUAL(std::isinf(double(bad_proteins.getHits()[0].getMetaValue("Posterior Probability_score"))), true)
    TEST_REAL_SIMILAR(bad_proteins.getIndistinguishableProteins()[0].probability, 0.001)
    TEST_REAL_SIMILAR(bad_proteins.getIndistinguishableProteins()[1].probability, (0.001 + 0.1) / 2.0)
    TEST_REAL_SIMILAR(bad_proteins.getIndistinguishableProteins()[2].probability, 1.0)

    // nothing valid at all
    ProteinIdentification bad_all = makeInvalidRun(nan, -inf, inf, nan);
    FalseDiscoveryRate().applyEstimated(bad_all, true);
    TEST_EQUAL(bad_all.getScoreType(), "q-value")
    TEST_EQUAL(bad_all.getHits().size(), 2)
    TEST_EQUAL(bad_all.getMetaValue(Constants::UserParam::PROTEIN_GROUP_SCORE_TYPE), "q-value")
    for (const auto& h : bad_all.getHits())
    {
      TEST_REAL_SIMILAR(h.getScore(), 1.0)
    }
    for (const auto& g : bad_all.getIndistinguishableProteins())
    {
      TEST_REAL_SIMILAR(g.probability, 1.0)
    }

    // a run without proteins is left unchanged
    ProteinIdentification empty_run;
    empty_run.setScoreType("Posterior Probability");
    empty_run.setHigherScoreBetter(true);
    FalseDiscoveryRate().applyEstimated(empty_run, true);
    TEST_EQUAL(empty_run.getScoreType(), "Posterior Probability")
    TEST_EQUAL(empty_run.isHigherScoreBetter(), true)
  }

  // posteriors that differ only by rounding (within 1e-9) are ties: same q-value whatever their order; a posterior
  // 1e-6 away is not
  {
    ProteinIdentification tie_run;
    tie_run.setScoreType("Posterior Probability");
    tie_run.setHigherScoreBetter(true);
    for (const auto& [acc, pp] : std::vector<std::pair<std::string, double>>{
           {"P1", 0.99}, {"P2", 0.7 + 1e-6}, {"P3", 0.7 + 2e-13}, {"P4", 0.7}, {"P5", 0.7 + 1e-13}})
    {
      ProteinHit h;
      h.setAccession(acc);
      h.setScore(pp);
      h.setTargetDecoyType(ProteinHit::TargetDecoyType::TARGET);
      tie_run.insertHit(h);
    }
    FalseDiscoveryRate().applyEstimated(tie_run, false);
    std::map<std::string, double> q;
    for (const auto& h : tie_run.getHits()) q[h.getAccession()] = h.getScore();
    TEST_REAL_SIMILAR(q["P1"], 0.01)
    TEST_REAL_SIMILAR(q["P2"], (0.01 + 0.3 - 1e-6) / 2.0)
    const double tied_q = (0.01 + 0.3 - 1e-6 + 3 * 0.3) / 5.0;
    TEST_REAL_SIMILAR(q["P3"], tied_q)
    TEST_REAL_SIMILAR(q["P4"], tied_q)
    TEST_REAL_SIMILAR(q["P5"], tied_q)
  }

  // the vector version processes the first run; other score types are rejected
  std::vector<ProteinIdentification> runs {makeRun(false)};
  fdr.applyEstimated(runs);
  TEST_EQUAL(runs[0].getScoreType(), "q-value")
  ProteinIdentification raw;
  raw.setScoreType("XTandem");
  TEST_EXCEPTION(Exception::InvalidValue, fdr.applyEstimated(raw))
}
END_SECTION

START_SECTION([EXTRA] apply(PeptideIdentificationList&) with a score type that is no valid meta value name leaves the hits intact)
{
  // the search score is kept as meta value "<score type>_score"; a non-ASCII name is rejected by MetaInfoRegistry
  auto make_ids = []()
  {
    PeptideIdentification id;
    id.setScoreType("Sc\xC3\xB6re");
    id.setHigherScoreBetter(true);
    for (const auto& [sequence, charge, score, label] : vector<tuple<string, int, double, string>>{
           {"PEPTIDER", 3, 9.0, "target"}, {"PEPTIDEK", 2, 8.0, "target"}, {"KEDITPEP", 2, 5.0, "decoy"}})
    {
      PeptideHit hit;
      hit.setSequence(AASequence::fromString(sequence));
      hit.setCharge(charge);
      hit.setScore(score);
      hit.setMetaValue("target_decoy", label);
      id.insertHit(hit);
    }
    return PeptideIdentificationList{id};
  };
  FalseDiscoveryRate fdr;
  Param p = fdr.getParameters();
  p.setValue("use_all_hits", "true");
  p.setValue("split_charge_variants", "true");
  fdr.setParameters(p);
  // charge 2 is processed first: the charge 3 hit must not have been moved out (leaving an empty hit) when the name is rejected
  PeptideIdentificationList ids = make_ids();
  TEST_EXCEPTION(Exception::InvalidMetaValueName, fdr.apply(ids))
  TEST_EQUAL(ids[0].getHits().size(), 3)
  TEST_EQUAL(ids[0].getHits()[0].getSequence().toString(), "PEPTIDER")
  TEST_EQUAL(ids[0].getHits()[0].metaValueExists("target_decoy"), true)
  TEST_REAL_SIMILAR(ids[0].getHits()[0].getScore(), 9.0)

  // with peptide FDRs: the first hit must not have got its peptide q-value when the name is rejected
  p.setValue("split_charge_variants", "false");
  fdr.setParameters(p);
  ids = make_ids();
  TEST_EXCEPTION(Exception::InvalidMetaValueName, fdr.apply(ids, true))
  TEST_EQUAL(ids[0].getHits()[0].getSequence().toString(), "PEPTIDER")
  TEST_EQUAL(ids[0].getHits()[0].metaValueExists(Constants::UserParam::PEPTIDE_Q_VALUE), false)

  // with the default use_all_hits=false: the identification must not have been cut to its best hit
  p.setValue("use_all_hits", "false");
  fdr.setParameters(p);
  ids = make_ids();
  TEST_EXCEPTION(Exception::InvalidMetaValueName, fdr.apply(ids))
  TEST_EQUAL(ids[0].getHits().size(), 3)

  // several identifications: the first (valid name) must not have been converted when the second, with or without
  // hits, is rejected
  p.setValue("use_all_hits", "true");
  fdr.setParameters(p);
  for (const bool second_has_hits : {true, false})
  {
    ids = make_ids();
    PeptideIdentification second = ids[0];
    if (!second_has_hits) { second.getHits().clear(); }
    ids.push_back(second);
    ids[0].setScoreType("Score");
    TEST_EXCEPTION(Exception::InvalidMetaValueName, fdr.apply(ids))
    TEST_EQUAL(ids[0].getHits().size(), 3)
    TEST_REAL_SIMILAR(ids[0].getHits()[0].getScore(), 9.0)
  }
}
END_SECTION

END_TEST


