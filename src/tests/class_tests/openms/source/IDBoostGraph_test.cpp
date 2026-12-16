// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Julianus Pfeuffer $
// $Authors: Julianus Pfeuffer $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/TestFileValidation.h>
#include <OpenMS/ANALYSIS/ID/IDBoostGraph.h>
#include <OpenMS/ANALYSIS/ID/IDScoreGetterSetter.h>
#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/KERNEL/ConsensusMap.h>
#include <OpenMS/METADATA/ExperimentalDesign.h>
#include <OpenMS/PROCESSING/ID/IDFilter.h>
#include <OpenMS/FORMAT/IdXMLFile.h>
#include <OpenMS/METADATA/ID/IdentificationDataAdapter.h>
#include <OpenMS/METADATA/ID/IdentificationDataConverter.h>
#include <OpenMS/test_config.h>

using namespace OpenMS;
using namespace std;
using Internal::IDBoostGraph;

static void runIBGResolve(vector<ProteinIdentification>& inferred_protein_ids,
                          PeptideIdentificationList& inferred_peptide_ids)
{
  IDBoostGraph ibg(inferred_protein_ids[0], inferred_peptide_ids, 1, false, false);
  ibg.computeConnectedComponents();
  ibg.clusterIndistProteinsAndPeptides(); //TODO check in resolve or do it there if not done yet!
  //Note: the above does not add singleton groups to graph
  ibg.resolveGraphPeptideCentric(true);
  inferred_protein_ids[0].getIndistinguishableProteins().clear();
  inferred_protein_ids[0].getProteinGroups().clear();
  ibg.annotateIndistProteins(true); // this does not really add singletons since they are not in the graph
  IDFilter::removeUnreferencedProteins(inferred_protein_ids[0], inferred_peptide_ids);
  IDFilter::updateProteinGroups(inferred_protein_ids[0].getIndistinguishableProteins(),inferred_protein_ids[0].getHits());
  inferred_protein_ids[0].fillIndistinguishableGroupsWithSingletons();
  auto & ipg = inferred_protein_ids[0].getIndistinguishableProteins();
  std::sort(std::begin(ipg), std::end(ipg));
}

/// A consensus map with the identifications @p peps of the protein runs @p prots: each linked by a feature of its own,
/// or all unassigned
static ConsensusMap nativeMap(const vector<ProteinIdentification>& prots, const PeptideIdentificationList& peps, bool features)
{
  ConsensusMap cmap;
  MapPeptideIdentifications ids;
  ids.proteins = prots;
  for (const auto& pep : peps)
  {
    if (!features)
    {
      ids.unassigned.push_back(pep);
      continue;
    }
    ConsensusFeature feature;
    feature.setUniqueId(cmap.size() + 1);
    ids.features[{cmap.size()}].push_back(pep);
    cmap.push_back(feature);
  }
  IdentificationDataConverter::importMapIdentifications(cmap, ids);
  return cmap;
}

/// The protein accessions of the hits of each peptide identification, as "sequence:accession,..." in their order
static std::vector<std::string> evidence(const PeptideIdentificationList& peps)
{
  std::vector<std::string> result;
  for (const auto& pep : peps)
  {
    for (const auto& hit : pep.getHits())
    {
      std::string entry = hit.getSequence().toString() + ":";
      for (const auto& acc : hit.extractProteinAccessionsSet()) entry += acc + ",";
      result.push_back(entry);
    }
  }
  return result;
}

START_TEST(IDBoostGraph, "$Id$")

    START_SECTION(IDBoostGraph only best PSMs)
    {
      vector<ProteinIdentification> prots;
      PeptideIdentificationList peps;
      IdXMLFile idf;
      idf.load(OPENMS_GET_TEST_DATA_PATH("newMergerTest_out.idXML"),prots,peps);
      IDBoostGraph idb{prots[0], peps, 1, false, false};
      TEST_EQUAL(idb.getNrConnectedComponents(), 0)
      // 6 proteins (1 unmatched and omitted since we build the graph psm-centric) plus 4 peptides (top per psm).
      TEST_EQUAL(boost::num_vertices(idb.getComponent(0)), 9)
      idb.computeConnectedComponents();
      TEST_EQUAL(idb.getNrConnectedComponents(), 3)
      TEST_EQUAL(boost::num_vertices(idb.getComponent(0)), 3)
      TEST_EQUAL(boost::num_vertices(idb.getComponent(1)), 4)
      TEST_EQUAL(boost::num_vertices(idb.getComponent(2)), 2)
      TEST_EXCEPTION(Exception::MissingInformation, idb.clusterIndistProteinsAndPeptidesAndExtendGraph());
      idb.clusterIndistProteinsAndPeptides();
      TEST_EQUAL(idb.getNrConnectedComponents(), 3)
      // Only cc 0 and 1 have indist prot group
      TEST_EQUAL(boost::num_vertices(idb.getComponent(0)), 4)
      TEST_EQUAL(boost::num_vertices(idb.getComponent(1)), 5)
      TEST_EQUAL(boost::num_vertices(idb.getComponent(2)), 2)
    }
    END_SECTION

    /* TODO test graph-based resolution
    START_SECTION(IDBoostGraph graph-based group resolution)
        {
          vector<ProteinIdentification> prots;
          PeptideIdentificationList peps;
          IdXMLFile idf;
          idf.load(OPENMS_GET_TEST_DATA_PATH("newMergerTest_out.idXML"),prots,peps);
          IDBoostGraph idb{prots[0], peps, 1, false};
          TEST_EQUAL(idb.getNrConnectedComponents(), 0)
          TEST_EQUAL(boost::num_vertices(idb.getComponent(0)), 9)
          idb.computeConnectedComponents();
          TEST_EQUAL(idb.getNrConnectedComponents(), 3)
          // The next lines do not sum up to 9 because protein PH2 is unmatched
          // If you want to avoid that, filter unmatched proteins first!
          TEST_EQUAL(boost::num_vertices(idb.getComponent(0)), 3)
          TEST_EQUAL(boost::num_vertices(idb.getComponent(1)), 4)
          TEST_EQUAL(boost::num_vertices(idb.getComponent(2)), 2)
          TEST_EXCEPTION(Exception::MissingInformation, idb.clusterIndistProteinsAndPeptidesAndExtendGraph());
          idb.clusterIndistProteinsAndPeptides();
          TEST_EQUAL(idb.getNrConnectedComponents(), 3)
          // Only cc 0 and 1 have indist prot group
          TEST_EQUAL(boost::num_vertices(idb.getComponent(0)), 4)
          TEST_EQUAL(boost::num_vertices(idb.getComponent(1)), 5)
          TEST_EQUAL(boost::num_vertices(idb.getComponent(2)), 2)
        }
    END_SECTION
     */

    START_SECTION(IDBoostGraph all PSMs)
        {
          vector<ProteinIdentification> prots;
          PeptideIdentificationList peps;
          IdXMLFile idf;
          idf.load(OPENMS_GET_TEST_DATA_PATH("newMergerTest_out.idXML"),prots,peps);
          IDBoostGraph idb{prots[0], peps, 0, false, false};
          TEST_EQUAL(idb.getNrConnectedComponents(), 0)
          TEST_EQUAL(boost::num_vertices(idb.getComponent(0)), 14)
          idb.computeConnectedComponents();
          // Now it is 5 ccs because there is an unmatched peptide and a new PSM that only matches to
          // previously uncovered protein PH2.
          TEST_EQUAL(idb.getNrConnectedComponents(), 5)
          TEST_EQUAL(boost::num_vertices(idb.getComponent(0)), 4)
          TEST_EQUAL(boost::num_vertices(idb.getComponent(1)), 2)
          TEST_EQUAL(boost::num_vertices(idb.getComponent(2)), 5)
          TEST_EQUAL(boost::num_vertices(idb.getComponent(3)), 1)
          TEST_EQUAL(boost::num_vertices(idb.getComponent(4)), 2)
        }
    END_SECTION

    START_SECTION(IDBoostGraph only best PSMs with runinfo)
        {
          vector<ProteinIdentification> prots;
          PeptideIdentificationList peps;
          IdXMLFile idf;
          idf.load(OPENMS_GET_TEST_DATA_PATH("IDBoostGraph_test_in.idXML"),prots,peps);

          IDBoostGraph idb{prots[0], peps, 1, true, false};
          TEST_EQUAL(idb.getNrConnectedComponents(), 0)
          TEST_EQUAL(boost::num_vertices(idb.getComponent(0)), 8)
          idb.computeConnectedComponents();
          TEST_EQUAL(idb.getNrConnectedComponents(), 2)
          TEST_EQUAL(boost::num_vertices(idb.getComponent(0)), 6)
          TEST_EQUAL(boost::num_vertices(idb.getComponent(1)), 2)

          idb.clusterIndistProteinsAndPeptidesAndExtendGraph();

          TEST_EQUAL(idb.getNrConnectedComponents(), 2)
          // Only cc 0 and 1 have indist prot group
          //TODO we could reduce the number of nodes by removing ones without evidence
          TEST_EQUAL(boost::num_vertices(idb.getComponent(0)), 25)
          TEST_EQUAL(boost::num_vertices(idb.getComponent(1)), 11)

        }
    END_SECTION

    START_SECTION(IDBoostGraph graph-based group resolution)
        {
          vector<ProteinIdentification> prots;
          PeptideIdentificationList peps;
          IdXMLFile idf;
          idf.load(OPENMS_GET_TEST_DATA_PATH("newMergerTest_out.idXML"),prots,peps);
          IDBoostGraph idb{prots[0], peps, 1, false, false};
          TEST_EQUAL(idb.getNrConnectedComponents(), 0)
          TEST_EQUAL(boost::num_vertices(idb.getComponent(0)), 9)
          idb.computeConnectedComponents();
          TEST_EQUAL(idb.getNrConnectedComponents(), 3)
          TEST_EQUAL(boost::num_vertices(idb.getComponent(0)), 3)
          TEST_EQUAL(boost::num_vertices(idb.getComponent(1)), 4)
          TEST_EQUAL(boost::num_vertices(idb.getComponent(2)), 2)
          TEST_EXCEPTION(Exception::MissingInformation, idb.clusterIndistProteinsAndPeptidesAndExtendGraph());
          idb.clusterIndistProteinsAndPeptides();
          // Only cc 0 and 1 have indist prot group
          TEST_EQUAL(boost::num_edges(idb.getComponent(0)), 3)
          TEST_EQUAL(boost::num_edges(idb.getComponent(1)), 4)
          TEST_EQUAL(boost::num_edges(idb.getComponent(2)), 1)
          idb.resolveGraphPeptideCentric();
          TEST_EQUAL(idb.getNrConnectedComponents(), 3)
          // Only cc 0 and 1 have indist prot group
          TEST_EQUAL(boost::num_edges(idb.getComponent(0)), 3)
          // There is one shared peptide in the second component whose edge will be resolved
          TEST_EQUAL(boost::num_edges(idb.getComponent(1)), 3)
          TEST_EQUAL(boost::num_edges(idb.getComponent(2)), 1)
          TEST_EQUAL(boost::num_vertices(idb.getComponent(0)), 4)
          TEST_EQUAL(boost::num_vertices(idb.getComponent(1)), 5)
          TEST_EQUAL(boost::num_vertices(idb.getComponent(2)), 2)
        }
    END_SECTION


    START_SECTION((IDBoostGraph(ProteinIdentification& proteins, const ConsensusMap& cmap, Size use_top_psms, bool use_run_info, bool use_unassigned_ids, bool best_psms_annotated, const std::optional<const ExperimentalDesign>& ed)))
    {
      // the same graph as on the peptide identifications (see the first section), from the identification data of a map
      vector<ProteinIdentification> prots;
      PeptideIdentificationList peps;
      IdXMLFile().load(OPENMS_GET_TEST_DATA_PATH("newMergerTest_out.idXML"), prots, peps);
      for (bool features : {true, false})
      {
        const ConsensusMap cmap = nativeMap(prots, peps, features);
        ProteinIdentification proteins = IdentificationDataAdapter::pooledInferenceResult(cmap.getIdentificationData())->proteins;
        IDBoostGraph idb{proteins, cmap, 1, false, true, false};
        TEST_EQUAL(boost::num_vertices(idb.getComponent(0)), 9)
        idb.computeConnectedComponents();
        TEST_EQUAL(idb.getNrConnectedComponents(), 3)
        TEST_EQUAL(boost::num_vertices(idb.getComponent(0)), 3)
        TEST_EQUAL(boost::num_vertices(idb.getComponent(1)), 4)
        TEST_EQUAL(boost::num_vertices(idb.getComponent(2)), 2)

        // all matches of each identification
        IDBoostGraph all{proteins, cmap, 0, false, true, false};
        TEST_EQUAL(boost::num_vertices(all.getComponent(0)), 14)

        // without the unassigned identifications
        IDBoostGraph assigned{proteins, cmap, 1, false, false, false};
        assigned.computeConnectedComponents();
        TEST_EQUAL(assigned.getNrConnectedComponents(), features ? 3 : 0)
      }
    }
    END_SECTION

    START_SECTION((void applyToIdentificationData(IdentificationData& data, bool scores) const))
    {
      // group resolution removes the same protein references from the matches as from the peptide hits
      vector<ProteinIdentification> prots;
      PeptideIdentificationList peps;
      IdXMLFile().load(OPENMS_GET_TEST_DATA_PATH("PeptideProteinResolution_in.idXML"), prots, peps);
      ConsensusMap cmap = nativeMap(prots, peps, true);
      {
        IDBoostGraph ibg(prots[0], peps, 1, false, false);
        ibg.computeConnectedComponents();
        ibg.clusterIndistProteinsAndPeptides();
        ibg.resolveGraphPeptideCentric(true);
      }
      ProteinIdentification proteins = IdentificationDataAdapter::pooledInferenceResult(cmap.getIdentificationData())->proteins;
      {
        IDBoostGraph ibg(proteins, cmap, 1, false, false, false);
        ibg.computeConnectedComponents();
        ibg.clusterIndistProteinsAndPeptides();
        ibg.resolveGraphPeptideCentric(true);
        ibg.applyToIdentificationData(cmap.getIdentificationData(), false);
      }
      PeptideIdentificationList native;
      for (const auto& [path, feature_peps] : IdentificationDataConverter::exportMapIdentifications(cmap).features)
      {
        native.insert(native.end(), feature_peps.begin(), feature_peps.end());
      }
      TEST_EQUAL(evidence(native) == evidence(peps), true)
      TEST_EQUAL(evidence(native).size(), evidence(peps).size())
    }
    END_SECTION

    START_SECTION(Resolution)
    {
      // TODO problem is that there is no way to build the graph using existing groups.
      //  therefore resolution on the graph will redo groups and assign new scores.
      //  Therefore we need slightly different test files.
      vector<ProteinIdentification> prots;
      PeptideIdentificationList peps;
      IdXMLFile idf;
      idf.load(OPENMS_GET_TEST_DATA_PATH("PeptideProteinResolution_in.idXML"), prots, peps);
      runIBGResolve(prots, peps);
      std::string tmp_filename;
      NEW_TMP_FILE(tmp_filename);
      IdXMLFile().store(tmp_filename, prots, peps);
      TEST_FILE_SIMILAR(OPENMS_GET_TEST_DATA_PATH("PeptideProteinResolution_out_ibg.idXML"), tmp_filename);

      prots.clear();
      peps.clear();
      tmp_filename.clear();
      NEW_TMP_FILE(tmp_filename);
      idf.load(OPENMS_GET_TEST_DATA_PATH("PeptideProteinResolution_in2.idXML"), prots, peps);
      runIBGResolve(prots, peps);
      IdXMLFile().store(tmp_filename, prots, peps);
      TEST_FILE_SIMILAR(OPENMS_GET_TEST_DATA_PATH("PeptideProteinResolution_out2_ibg.idXML"), tmp_filename);
    }
    END_SECTION

    START_SECTION([EXTRA] run information with fewer hits than top_PSMs and a user-supplied design)
    {
      auto makeProteins = [](ProteinIdentification& prot)
      {
        prot.setIdentifier("run");
        prot.setPrimaryMSRunPath({"a.mzML"});
        ProteinHit p1, p2;
        p1.setAccession("P1");
        p1.setMetaValue("target_decoy", "target");
        p2.setAccession("P2");
        p2.setMetaValue("target_decoy", "target");
        prot.setHits({p1, p2});
      };
      auto makeHit = [](const std::string& seq, double score, const std::string& acc)
      {
        PeptideHit h;
        h.setSequence(AASequence::fromString(seq));
        h.setScore(score);
        PeptideEvidence ev;
        ev.setProteinAccession(acc);
        h.addPeptideEvidence(ev);
        return h;
      };
      auto makeSpectrum = [](const std::vector<PeptideHit>& hits)
      {
        PeptideIdentification pid;
        pid.setIdentifier("run");
        pid.setScoreType("Posterior Probability"); // identification data (of the ConsensusMap) requires a score type
        pid.setHigherScoreBetter(true);
        pid.setMetaValue(Constants::UserParam::ID_MERGE_INDEX, 0);
        pid.setHits(hits);
        return pid;
      };
      // spectrum 1 has a single hit, i.e. fewer than top_PSMs = 2 (this used to read past the end of the hits).
      // spectrum 2 has three hits; only the first two are used, the third would add PEPTIDEC to P1.
      const PeptideIdentification spec1 = makeSpectrum({makeHit("PEPTIDEK", 0.9, "P1")});
      const PeptideIdentification spec2 = makeSpectrum({makeHit("PEPTIDER", 0.9, "P2"),
                                                        makeHit("PEPTIDEA", 0.5, "P2"),
                                                        makeHit("PEPTIDEC", 0.1, "P1")});

      // PeptideIdentifications, design derived from the identifications
      {
        ProteinIdentification prot;
        makeProteins(prot);
        PeptideIdentificationList peps;
        peps.push_back(spec1);
        peps.push_back(spec2);
        IDBoostGraph idb{prot, peps, 2, true, false};
        // 1 + 2 PSMs and 2 proteins
        TEST_EQUAL(boost::num_vertices(idb.getComponent(0)), 5)
        idb.computeConnectedComponents();
        TEST_EQUAL(idb.getNrConnectedComponents(), 2)
      }

      // ConsensusMap with a column that has a fraction but no fraction group: the design cannot be
      // derived from the map, but a user-supplied design must still be accepted.
      {
        ProteinIdentification prot;
        makeProteins(prot);
        ConsensusMap cmap;
        cmap.setExperimentType("label-free");
        ConsensusMap::ColumnHeader ch;
        ch.filename = "a.mzML";
        ch.setMetaValue("fraction", 1);
        cmap.getColumnHeaders()[0] = ch;
        ConsensusFeature cf;
        cf.setUniqueId(1);
        cmap.push_back(cf);
        // spectrum 1 is linked by the feature, spectrum 2 is unassigned
        MapPeptideIdentifications ids;
        ids.proteins = {prot};
        ids.features[{0}].push_back(spec1);
        ids.unassigned.push_back(spec2);
        IdentificationDataConverter::importMapIdentifications(cmap, ids);

        TEST_EXCEPTION(Exception::MissingInformation, ExperimentalDesign::fromConsensusMap(cmap))
        const ExperimentalDesign ed = ExperimentalDesign::fromIdentifications({prot});
        ProteinIdentification proteins = IdentificationDataAdapter::pooledInferenceResult(cmap.getIdentificationData())->proteins;

        IDBoostGraph with_unassigned{proteins, cmap, 2, true, true, false, ed};
        TEST_EQUAL(boost::num_vertices(with_unassigned.getComponent(0)), 5)

        IDBoostGraph without_unassigned{proteins, cmap, 2, true, false, false, ed};
        TEST_EQUAL(boost::num_vertices(without_unassigned.getComponent(0)), 2)
      }
    }
    END_SECTION

    START_SECTION(IDBoostGraph on consensusXML TODO)
    {

    }
    END_SECTION

    START_SECTION([EXTRA] target_decoy annotations are required)
    {
      vector<ProteinIdentification> prots;
      PeptideIdentificationList peps;
      IdXMLFile idf;
      idf.load(OPENMS_GET_TEST_DATA_PATH("newMergerTest_out.idXML"), prots, peps);

      // Positive path: with "target_decoy" set on every protein hit, scoring labels targets as 1.0.
      // (meta values are set in place before graph construction, so the graph's ProteinHit*
      //  pointers observe them; no reallocation occurs.)
      for (auto& ph : prots[0].getHits()) { ph.setMetaValue("target_decoy", "target"); }
      {
        IDBoostGraph idb{prots[0], peps, 1, false, false};
        idb.computeConnectedComponents();
        ScoreToTgtDecLabelPairs scores;
        idb.getProteinScores_(scores);
        TEST_FALSE(scores.empty())
        bool all_target = true;
        for (const auto& s : scores) { if (s.second != 1.0) { all_target = false; } }
        TEST_TRUE(all_target)
      }

      // The resolver parallelizes connected components with OpenMP. Missing annotations must be
      // rejected on the caller thread before an exception can escape a worksharing-loop iteration.
      {
        IDBoostGraph idb{prots[0], peps, 1, false, false};
        idb.computeConnectedComponents();
        idb.clusterIndistProteinsAndPeptides();
        for (auto& ph : prots[0].getHits()) { ph.removeMetaValue("target_decoy"); }
        TEST_EXCEPTION(Exception::MissingInformation, idb.resolveGraphPeptideCentric())
      }

      // A missing "target_decoy" must throw MissingInformation instead of silently being
      // misclassified as a decoy (score label 0).
      {
        IDBoostGraph idb{prots[0], peps, 1, false, false};
        idb.computeConnectedComponents();
        ScoreToTgtDecLabelPairs scores;
        TEST_EXCEPTION(Exception::MissingInformation, idb.getProteinScores_(scores))
      }
    }
    END_SECTION

/// check the temporary files written above against their XML schema (types without a validator are skipped)
VALIDATE_TMP_FILES

END_TEST
