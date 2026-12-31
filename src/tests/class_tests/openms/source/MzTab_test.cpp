// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg$
// $Authors: Timo Sachsenberg$
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/DATASTRUCTURES/DataValue.h>
#include <OpenMS/test_config.h>

///////////////////////////
#include <OpenMS/FORMAT/MzTab.h>
///////////////////////////

#include <OpenMS/METADATA/ProteinIdentification.h>
#include <OpenMS/METADATA/PeptideIdentification.h>
#include <OpenMS/METADATA/PeptideHit.h>
#include <OpenMS/METADATA/PeptideIdentificationList.h>
#include <OpenMS/KERNEL/FeatureHandle.h>
#include <OpenMS/FORMAT/ConsensusXMLFile.h>
#include <OpenMS/FORMAT/FeatureXMLFile.h>
#include <OpenMS/FORMAT/MzTabFile.h>
#include <OpenMS/METADATA/ID/IdentificationDataConverter.h>
#include <OpenMS/KERNEL/ConsensusMap.h>

#include <fstream>
#include <iterator>

using namespace OpenMS;
using namespace std;

// Builds a label-free consensus map with one feature per map and a PSM on that feature; the PSM belongs to run
// @p psm_run. Run "run_0" has the primary MS run path @p run_files (left unset when empty); another @p psm_run has none.
static ConsensusMap consensusMapForMzTabExport(const vector<string>& map_files, const StringList& run_files,
                                              const std::string& psm_run = "run_0")
{
  ConsensusMap consensus_map;
  consensus_map.setExperimentType("label-free");
  ConsensusMap::ColumnHeaders headers;
  ConsensusFeature feature;
  for (Size i = 0; i < map_files.size(); ++i)
  {
    ConsensusMap::ColumnHeader header;
    header.filename = map_files[i];
    header.label = "";
    headers[i] = header;
    feature.insert(FeatureHandle(i, Peak2D({10.0 + i, 500.0}, 1.0), i + 1));
  }
  consensus_map.setColumnHeaders(headers);
  consensus_map.push_back(feature);

  PeptideIdentification pep;
  pep.setIdentifier(psm_run);
  pep.setScoreType("score");
  pep.setRT(10.0);
  pep.setMZ(500.0);
  pep.setSpectrumReference("scan=1");
  pep.setHits({PeptideHit(1.0, 1, 2, AASequence::fromString("PEPTIDE"))});
  MapPeptideIdentifications ids;
  ids.features[{0}] = {pep};

  ProteinIdentification protein_id;
  protein_id.setIdentifier("run_0");
  if (!run_files.empty()) protein_id.setPrimaryMSRunPath(run_files);
  ids.proteins = {protein_id};
  if (psm_run != "run_0")
  {
    ProteinIdentification unannotated_run;
    unannotated_run.setIdentifier(psm_run);
    ids.proteins.push_back(unannotated_run);
  }
  IdentificationDataConverter::importMapIdentifications(consensus_map, ids);
  return consensus_map;
}

START_TEST(MzTab, "$Id$")

using namespace OpenMS;
using namespace std;

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

MzTab* ptr = nullptr;
MzTab* null_ptr = nullptr;
START_SECTION(MzTab())
{
	ptr = new MzTab();
	TEST_NOT_EQUAL(ptr, null_ptr)
}
END_SECTION

START_SECTION(~MzTab())
{
	delete ptr;
}
END_SECTION

START_SECTION(std::vector<std::string> getPSMOptionalColumnNames() const)
{
  MzTab mztab;
  MzTabPSMSectionRow row;
  MzTabPSMSectionRows rows;
  MzTabString s;
  MzTabOptionalColumnEntry e;

  // row 1 //////////////////////
  row.sequence.fromCellString("NDYKAPPQPAPGK");
  row.PSM_ID.fromCellString("38");
  row.accession.fromCellString("IPI:B1");
  row.unique.fromCellString("1");
  row.database.fromCellString("null");
  row.database_version.fromCellString("null");
  row.search_engine.fromCellString("[, , Percolator, ]");
  row.search_engine_score[0].fromCellString("51.9678841193106");

  e.first = "Percolator_score";
  s.fromCellString("0.359083");
  e.second = s;
  row.opt_.push_back(e);

  e.first = "Percolator_qvalue";
  s.fromCellString("0.00649874");
  e.second = s;
  row.opt_.push_back(e);

  e.first = "Percolator_PEP";
  s.fromCellString("0.0420992");
  e.second = s;
  row.opt_.push_back(e);

  e.first = "search_engine_sequence";
  s.fromCellString("NDYKAPPQPAPGK");
  e.second = s;
  row.opt_.push_back(e);

  rows.push_back(row);

  // row 2 //////////////////////
  row.sequence.fromCellString("IRRS(Phospho)SFSSK");
  row.PSM_ID.fromCellString("39");
  row.accession.fromCellString("IPI:IPI00009899.4");
  row.unique.fromCellString("0");
  row.database.fromCellString("null");
  row.database_version.fromCellString("null");
  row.search_engine.fromCellString("[, , Percolator, ]");
  row.search_engine_score[0].fromCellString("9.55915773892318");

  e.first = "Percolator_score";
  s.fromCellString("0.157068");
  e.second = s;
  row.opt_.push_back(e);

  e.first = "Percolator_qvalue";
  s.fromCellString("0.00774619");
  e.second = s;
  row.opt_.push_back(e);

  e.first = "Percolator_PEP";
  s.fromCellString("0.0779777");
  e.second = s;
  row.opt_.push_back(e);

  e.first = "search_engine_sequence";
  s.fromCellString("IRRSSFS(Phospho)SK");
  e.second = s;
  row.opt_.push_back(e);

  e.first = "AScore_1";
  s.fromCellString("3.64384830671351");
  e.second = s;
  row.opt_.push_back(e);
  rows.push_back(row);

  mztab.setPSMSectionRows(rows);

  // Tests ///////////////////////////////
  vector<std::string> optional_columns = mztab.getPSMOptionalColumnNames();

  TEST_EQUAL(mztab.getPSMSectionRows().size(),2)
  TEST_EQUAL(optional_columns.size(),5)
}
END_SECTION

START_SECTION(static void addMetaInfoToOptionalColumns(const std::set<std::string>& keys, std::vector<MzTabOptionalColumnEntry>& opt, const std::string& id, const MetaInfoInterface& meta))
{
  // keys will have spaces replaced with underscore
  std::set<std::string> keys{ "FWHM", "with space", "ppm_errors" };
  // values should remain as they are
  MetaInfoInterface meta;
  meta.setMetaValue("FWHM", 34.5);
  DataValue dv(DoubleList{ 0.5, 1.4, -2.0, 0.1 });
  meta.setMetaValue("ppm_errors", dv);
  std::vector<MzTabOptionalColumnEntry> opt;
  MzTab::addMetaInfoToOptionalColumns(keys, opt, "global", meta);
  TEST_EQUAL(opt.size(), 3)
  TEST_EQUAL(opt[0].first, "opt_global_FWHM");
  TEST_EQUAL(opt[1].first, "opt_global_ppm_errors");
  TEST_EQUAL(opt[2].first, "opt_global_with_space");
  TEST_EQUAL(opt[0].second.toCellString(), "34.5");
  TEST_EQUAL(opt[1].second.toCellString(), "[0.5, 1.4, -2.0, 0.1]");
  TEST_EQUAL(opt[2].second.toCellString(), "null");
}
END_SECTION

START_SECTION([EXTRA] exportIdentificationsToMzTab terminates with export_all_psms on empty-hit PeptideIdentification)
{
  // regression: in IDMzTabStream::nextPSMRow the advance condition used
  // 'current_psm_idx_ == pid->getHits().size()-1', which underflows to SIZE_MAX for an
  // EMPTY hit list. With export_all_psms=true the caller then looped forever appending
  // rows (CI hang). The fix advances via 'current_psm_idx_ + 1 >= pid->getHits().size()'.
  // This test simply COMPLETING proves termination; before the fix it would hang.

  const std::string run_id = "run_0";

  // one protein run with a matching identifier and a primary MS run path
  ProteinIdentification prot;
  prot.setIdentifier(run_id);
  prot.setPrimaryMSRunPath(StringList{"file.mzML"});
  std::vector<ProteinIdentification> prot_ids{prot};

  // one spectrum-level PeptideIdentification with NO hits, matching the run identifier
  PeptideIdentification pep;
  pep.setIdentifier(run_id);
  pep.setRT(123.4);
  pep.setMZ(567.8);
  pep.setHits(std::vector<PeptideHit>{}); // empty hit list triggers the underflow pre-fix
  PeptideIdentificationList pep_ids;
  pep_ids.push_back(pep);

  MzTab mztab = MzTab::exportIdentificationsToMzTab(
      prot_ids,
      pep_ids,
      "test.idXML",
      /* first_run_inference_only */ false,
      /* export_empty_pep_ids */ false,
      /* export_all_psms */ true,
      /* title */ "regression test");

  // The key assertion is that we get here at all (finite, terminating): pre-fix the
  // caller looped forever appending rows. Post-fix the single empty-hit PeptideIdentification
  // yields at most one PSM row before the stream advances and finishes (the exact
  // empty-row count is an implementation detail; termination is what we regress on).
  TEST_TRUE(mztab.getPSMSectionRows().size() <= 1)
}
END_SECTION

START_SECTION([EXTRA] exportIdentificationsToMzTab with a file listed by two runs)
{
  // Run A lists a.mzML; run B lists a.mzML and b.mzML. a.mzML must keep one ms_run, and b.mzML must get
  // the next ms_run with its own location (it used to inherit the location of the repeated a.mzML).
  ProteinIdentification run_a, run_b;
  run_a.setIdentifier("A");
  run_a.setPrimaryMSRunPath(StringList{"a.mzML"});
  run_b.setIdentifier("B");
  run_b.setPrimaryMSRunPath(StringList{"a.mzML", "b.mzML"});
  std::vector<ProteinIdentification> prot_ids{run_a, run_b};

  PeptideIdentificationList pep_ids;
  const auto add_psm = [&](const std::string& run, Int merge_index, const std::string& reference, const std::string& sequence) {
    PeptideIdentification pep;
    pep.setIdentifier(run);
    pep.setRT(100.0);
    pep.setMZ(500.0);
    pep.setSpectrumReference(reference);
    if (merge_index >= 0) pep.setMetaValue(Constants::UserParam::ID_MERGE_INDEX, merge_index);
    pep.setHits({PeptideHit(1.0, 1, 2, AASequence::fromString(sequence))});
    pep_ids.push_back(pep);
  };
  add_psm("A", -1, "scan=1", "PEPTIDE");
  add_psm("B", 0, "scan=2", "PEPTIDEK");
  add_psm("B", 1, "scan=3", "PEPTIDER");

  MzTab mztab = MzTab::exportIdentificationsToMzTab(prot_ids, pep_ids, "test.idXML", false);
  const auto& ms_runs = mztab.getMetaData().ms_run;
  TEST_EQUAL(ms_runs.size(), 2)
  TEST_EQUAL(ms_runs.at(1).location.get(), "file://a.mzML")
  TEST_EQUAL(ms_runs.at(2).location.get(), "file://b.mzML")
  std::map<std::string, Size> ms_run_of_sequence;
  for (const auto& row : mztab.getPSMSectionRows())
    ms_run_of_sequence[row.sequence.get()] = row.spectra_ref.getMSFile();
  TEST_EQUAL(ms_run_of_sequence["PEPTIDE"], 1)
  TEST_EQUAL(ms_run_of_sequence["PEPTIDEK"], 1)
  TEST_EQUAL(ms_run_of_sequence["PEPTIDER"], 2)
}
END_SECTION

START_SECTION([EXTRA] MzTabBoolean setNull / isNull polarity)
{
  // regression: setNull(true) must make the cell null, setNull(false) must make it not-null (the branches were inverted).
  MzTabBoolean b(true);
  TEST_EQUAL(b.isNull(), false)
  b.setNull(true);
  TEST_EQUAL(b.isNull(), true)
  TEST_EQUAL(b.toCellString(), "null")
  b.setNull(false);
  TEST_EQUAL(b.isNull(), false)
}
END_SECTION

START_SECTION([EXTRA] consensus-map assays use fraction-group/label grain and samples are study variables)
{
  ConsensusMap consensus_map;
  consensus_map.setExperimentType("label-free");

  // One sample owns two fraction groups. The first assay has two measured fractions.
  const vector<string> paths{"sample_f1.mzML", "sample_f2.mzML", "sample_replicate.mzML"};
  ConsensusMap::ColumnHeaders headers;
  for (Size i = 0; i < paths.size(); ++i)
  {
    ConsensusMap::ColumnHeader header;
    header.filename = paths[i];
    header.label = "label-free";
    header.setMetaValue("fraction_group", i < 2 ? 1 : 2);
    header.setMetaValue("fraction", i < 2 ? i + 1 : 1);
    header.setMetaValue("sample_name", "sample_A");
    headers[i] = header;
  }
  consensus_map.setColumnHeaders(headers);

  ConsensusFeature feature;
  feature.insert(FeatureHandle(0, Peak2D({10.0, 500.0}, 2.0), 1));
  feature.insert(FeatureHandle(1, Peak2D({11.0, 500.0}, 3.0), 2));
  feature.insert(FeatureHandle(2, Peak2D({12.0, 500.0}, 7.0), 3));
  consensus_map.push_back(feature);

  ProteinIdentification protein_id;
  protein_id.setIdentifier("run_0");
  protein_id.setPrimaryMSRunPath(paths);
  ProteinHit protein_hit;
  protein_hit.setAccession("P1");
  protein_id.setHits({protein_hit});

  ProteinIdentification::ProteinGroup group;
  group.accessions = {"P1"};
  // The assay arrays themselves are the quantified-group gate; no legacy sample array is needed.
  group.getFloatDataArrays().resize(1);
  group.getFloatDataArrays()[0].setName("fraction_group_level_abundance");
  // Reverse the key order to verify matching through the parallel arrays, not by position.
  group.getFloatDataArrays()[0].push_back(20.0f);
  group.getFloatDataArrays()[0].push_back(10.0f);
  group.getIntegerDataArrays().resize(2);
  group.getIntegerDataArrays()[0].setName("fraction_group_level_fraction_group");
  group.getIntegerDataArrays()[0].push_back(2);
  group.getIntegerDataArrays()[0].push_back(1);
  group.getIntegerDataArrays()[1].setName("fraction_group_level_label");
  group.getIntegerDataArrays()[1].push_back(1);
  group.getIntegerDataArrays()[1].push_back(1);
  protein_id.insertIndistinguishableProteins(group);
  MapPeptideIdentifications ids;
  ids.proteins = {protein_id};
  IdentificationDataConverter::importMapIdentifications(consensus_map, ids);

  const MzTab mz_tab = MzTab::exportConsensusMapToMzTab(
    consensus_map,
    "test.consensusXML",
    /* first_run_inference_only */ false,
    /* export_unidentified_features */ true,
    /* export_unassigned_ids */ false,
    /* export_subfeatures */ false);

  const MzTabMetaData& meta = mz_tab.getMetaData();
  TEST_EQUAL(meta.assay.size(), 2)
  if (meta.assay.size() == 2)
  {
    TEST_EQUAL(meta.assay.at(1).ms_run_ref.size(), 2)
    TEST_EQUAL(meta.assay.at(1).ms_run_ref[0], 1)
    TEST_EQUAL(meta.assay.at(1).ms_run_ref[1], 2)
    TEST_EQUAL(meta.assay.at(2).ms_run_ref.size(), 1)
    TEST_EQUAL(meta.assay.at(2).ms_run_ref[0], 3)
  }
  TEST_EQUAL(meta.study_variable.size(), 1)
  TEST_EQUAL(meta.study_variable.at(1).assay_refs.size(), 2)
  if (meta.study_variable.at(1).assay_refs.size() == 2)
  {
    TEST_EQUAL(meta.study_variable.at(1).assay_refs[0], 1)
    TEST_EQUAL(meta.study_variable.at(1).assay_refs[1], 2)
  }

  const MzTabProteinSectionRow& protein_row = mz_tab.getProteinSectionRows().back();
  TEST_EQUAL(protein_row.protein_abundance_assay.size(), 2)
  if (protein_row.protein_abundance_assay.size() == 2)
  {
    TEST_REAL_SIMILAR(protein_row.protein_abundance_assay.at(1).get(), 10.0)
    TEST_REAL_SIMILAR(protein_row.protein_abundance_assay.at(2).get(), 20.0)
  }
  TEST_TRUE(protein_row.protein_abundance_study_variable.at(1).isNull())

  const MzTabPeptideSectionRow& peptide_row = mz_tab.getPeptideSectionRows().front();
  TEST_EQUAL(peptide_row.peptide_abundance_assay.size(), 2)
  if (peptide_row.peptide_abundance_assay.size() == 2)
  {
    TEST_REAL_SIMILAR(peptide_row.peptide_abundance_assay.at(1).get(), 5.0)
    TEST_REAL_SIMILAR(peptide_row.peptide_abundance_assay.at(2).get(), 7.0)
  }
  TEST_TRUE(peptide_row.peptide_abundance_study_variable.at(1).isNull())
}
END_SECTION

START_SECTION([EXTRA] maps export their identification data as peptide identifications)
{
  // The mzTab file a map is exported to
  const auto exported = [](const MzTab& mz_tab) {
    std::string filename;
    NEW_TMP_FILE(filename);
    MzTabFile().store(filename, mz_tab);
    std::ifstream in(filename);
    return std::string(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
  };

  ConsensusMap consensus;
  ConsensusXMLFile().load(OPENMS_GET_TEST_DATA_PATH("BSA.consensusXML"), consensus);
  TEST_FALSE(consensus.getIdentificationData().empty())
  TEST_EQUAL(exported(MzTab::exportConsensusMapToMzTab(consensus, "BSA.consensusXML", true, true, true, true, true, true)).find("PSM\t") != std::string::npos, true)

  FeatureMap features;
  FeatureXMLFile().load(OPENMS_GET_TEST_DATA_PATH("MQEvidence_1.featureXML"), features);
  TEST_FALSE(features.getIdentificationData().empty())
  TEST_EQUAL(exported(MzTab::exportFeatureMapToMzTab(features, "MQEvidence_1.featureXML")).find("PEP\t") != std::string::npos, true)
}
END_SECTION

START_SECTION([EXTRA] consensus-map export fails on maps with the same MS file and channel (#5357))
{
  // Three maps named after the same file used to be merged silently into one assay.
  ConsensusMap same_file = consensusMapForMzTabExport({"same.mzML", "same.mzML", "same.mzML"},
                                                      {"same.mzML"});
  TEST_EXCEPTION_WITH_MESSAGE(Exception::InvalidParameter,
    MzTab::exportConsensusMapToMzTab(same_file, "test.consensusXML", false, true, false, false),
    "Cannot export to mzTab: maps 0, 1, 2 of the consensus map have the same MS file 'same.mzML' and channel 1, "
    "so they cannot be told apart and would be merged into one assay. Each map needs its own MS file name "
    "(the 'name' of the <map> element in consensusXML), or, for labeled data, its own 'channel_id'. The file name "
    "is taken from the primary MS run path of the input feature map, so make sure the feature maps reference "
    "their mzML files before linking.")

  // Distinct files export one assay per map.
  ConsensusMap distinct_files = consensusMapForMzTabExport({"a.mzML", "b.mzML"}, {"a.mzML"});
  MzTab mz_tab = MzTab::exportConsensusMapToMzTab(distinct_files, "test.consensusXML", false, true, false, false);
  TEST_EQUAL(mz_tab.getMetaData().assay.size(), 2)

  // Assays are keyed by the resolved channel (ColumnHeader::getLabelAsUInt), not by the label text.
  // Labeled maps of one file without a channel_id all fall back to channel 1, whatever their labels say.
  ConsensusMap no_channel_ids = consensusMapForMzTabExport({"same.mzML", "same.mzML"}, {"same.mzML"});
  no_channel_ids.setExperimentType("labeled_MS1");
  no_channel_ids.getColumnHeaders()[0].label = "light";
  no_channel_ids.getColumnHeaders()[1].label = "heavy";
  TEST_EXCEPTION_WITH_MESSAGE(Exception::InvalidParameter,
    MzTab::exportConsensusMapToMzTab(no_channel_ids, "test.consensusXML", false, true, false, false),
    "Cannot export to mzTab: maps 0, 1 of the consensus map have the same MS file 'same.mzML' and channel 1, "
    "so they cannot be told apart and would be merged into one assay. Each map needs its own MS file name "
    "(the 'name' of the <map> element in consensusXML), or, for labeled data, its own 'channel_id'. The file name "
    "is taken from the primary MS run path of the input feature map, so make sure the feature maps reference "
    "their mzML files before linking.")

  // Maps of one file with the same label text but different channel_ids are different assays.
  ConsensusMap channel_ids = consensusMapForMzTabExport({"same.mzML", "same.mzML"}, {"same.mzML"});
  channel_ids.setExperimentType("labeled_MS1");
  channel_ids.getColumnHeaders()[0].setMetaValue("channel_id", 0);
  channel_ids.getColumnHeaders()[1].setMetaValue("channel_id", 1);
  MzTab labeled = MzTab::exportConsensusMapToMzTab(channel_ids, "test.consensusXML", false, true, false, false);
  TEST_EQUAL(labeled.getMetaData().assay.size(), 2)
}
END_SECTION

START_SECTION([EXTRA] consensus-map export names the ID run that has no primary MS run path)
{
  ConsensusMap no_run_path = consensusMapForMzTabExport({"a.mzML", "b.mzML"}, {});
  TEST_EXCEPTION_WITH_MESSAGE(Exception::MissingInformation,
    MzTab::exportConsensusMapToMzTab(no_run_path, "test.consensusXML", false, true, false, false),
    "PSM scan=1 belongs to identification run 'run_0', which has no primary MS run path ('spectra_data'), "
    "so it cannot be assigned to an MS file of the consensus map. Annotate the identification runs with "
    "their mzML files before mapping and linking.")

  // A run without a path after an annotated one: its placeholder index equals the first file's ms_run,
  // so the PSM must not be credited to that file.
  ConsensusMap second_run_no_path = consensusMapForMzTabExport({"a.mzML", "b.mzML"}, {"a.mzML", "b.mzML"}, "run_1");
  TEST_EXCEPTION_WITH_MESSAGE(Exception::MissingInformation,
    MzTab::exportConsensusMapToMzTab(second_run_no_path, "test.consensusXML", false, true, false, false),
    "PSM scan=1 belongs to identification run 'run_1', which has no primary MS run path ('spectra_data'), "
    "so it cannot be assigned to an MS file of the consensus map. Annotate the identification runs with "
    "their mzML files before mapping and linking.")
}
END_SECTION

START_SECTION([EXTRA] MzTabParameter round-trips a name with a comma not followed by a space)
{
  // fromCellString splits on every unquoted comma, so toCellString must quote
  // any comma, not only one followed by a space.
  MzTabParameter param;
  param.setCVLabel("MS");
  param.setAccession("MS:1001460");
  param.setName("N,N-dimethyl");
  param.setValue("");
  std::string cell = param.toCellString();

  MzTabParameter round_tripped;
  round_tripped.fromCellString(cell);
  TEST_EQUAL(round_tripped.getName(), "N,N-dimethyl")
}
END_SECTION

START_SECTION([EXTRA] MzTabModification round-trips a CHEMMOD identifier with a negative mass)
{
  // getModificationIdentifier_ writes "CHEMMOD:" + the (possibly negative)
  // diff mono mass for any modification without a UNIMOD accession, with no
  // position prefix when the modification carries no site information.
  MzTabModification no_position;
  no_position.fromCellString("CHEMMOD:-18.010565");
  TEST_EQUAL(no_position.getModOrSubstIdentifier().toCellString(), "CHEMMOD:-18.010565")
  TEST_EQUAL(no_position.getPositionsAndParameters().size(), 0)

  // A positioned modification whose identifier is also a negative-mass
  // CHEMMOD: the position must split off before the identifier's own dash.
  MzTabModification with_position;
  with_position.fromCellString("3-CHEMMOD:-18.010565");
  TEST_EQUAL(with_position.getModOrSubstIdentifier().toCellString(), "CHEMMOD:-18.010565")
  std::vector<std::pair<Size, MzTabParameter> > pos = with_position.getPositionsAndParameters();
  TEST_EQUAL(pos.size(), 1)
  TEST_EQUAL(pos[0].first, 3)

  // The position's own bracketed parameter can carry a '-' too (scientific
  // notation, e.g. a false-localization-rate of 0.005 written as "5e-03" by
  // StringUtils::toStr) -- that dash must not be mistaken for the split point.
  MzTabModification with_bracketed_param;
  with_bracketed_param.fromCellString("3[MS, MS:1002380, false localization rate, 5e-03]-UNIMOD:21");
  TEST_EQUAL(with_bracketed_param.getModOrSubstIdentifier().toCellString(), "UNIMOD:21")
  std::vector<std::pair<Size, MzTabParameter> > bracketed_pos = with_bracketed_param.getPositionsAndParameters();
  TEST_EQUAL(bracketed_pos.size(), 1)
  TEST_EQUAL(bracketed_pos[0].first, 3)
  TEST_STRING_EQUAL(bracketed_pos[0].second.toCellString(), "[MS, MS:1002380, false localization rate, 5e-03]")
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
START_SECTION([EXTRA] exportIdentificationsToMzTab with first_run_inference_only and PSMs of the first run)
{
  // With first_run_inference_only, the first run is skipped when search engines are mapped to runs. A PSM
  // that still refers to it used to dereference the begin() of an empty search engine list.
  ProteinIdentification inference, search;
  inference.setIdentifier("inference");
  inference.setSearchEngine("Fido");
  inference.setPrimaryMSRunPath(StringList{"file.mzML"});
  search.setIdentifier("search");
  search.setSearchEngine("Comet");
  search.setPrimaryMSRunPath(StringList{"file.mzML"});
  std::vector<ProteinIdentification> prot_ids{inference, search};

  PeptideIdentificationList pep_ids;
  for (const std::string run : {"inference", "search"})
  {
    PeptideIdentification pep;
    pep.setIdentifier(run);
    pep.setRT(100.0);
    pep.setMZ(500.0);
    pep.setSpectrumReference("scan=1");
    pep.setHits({PeptideHit(1.0, 1, 2, AASequence::fromString("PEPTIDE"))});
    pep_ids.push_back(pep);
  }

  MzTab mztab = MzTab::exportIdentificationsToMzTab(prot_ids, pep_ids, "test.idXML", true);
  TEST_EQUAL(mztab.getPSMSectionRows().size(), 2)
}
END_SECTION

START_SECTION([EXTRA] exportConsensusMapToMzTab with a peptide identification without hits)
{
  // A consensus feature can carry unidentified spectra (peptide identifications without hits). The PEP row
  // used to read the first hit of the first peptide identification, which had none.
  ConsensusMap consensus_map;
  ConsensusMap::ColumnHeaders headers;
  ConsensusMap::ColumnHeader header;
  header.filename = "a.mzML";
  header.label = "label-free";
  headers[0] = header;
  consensus_map.setColumnHeaders(headers);

  ProteinIdentification protein_id;
  protein_id.setIdentifier("run_0");
  protein_id.setPrimaryMSRunPath(StringList{"a.mzML"});

  ConsensusFeature feature;
  feature.insert(FeatureHandle(0, Peak2D({10.0, 500.0}, 2.0), 1));
  consensus_map.push_back(feature);
  PeptideIdentification unidentified;
  unidentified.setIdentifier("run_0");
  unidentified.setScoreType("score");
  unidentified.setRT(10.0);
  unidentified.setMZ(500.0);
  PeptideIdentification identified = unidentified;
  identified.setHits({PeptideHit(1.0, 1, 2, AASequence::fromString("PEPTIDE"))});
  MapPeptideIdentifications ids;
  ids.proteins = {protein_id};
  ids.features[{0}] = {unidentified, identified};
  IdentificationDataConverter::importMapIdentifications(consensus_map, ids);

  const MzTab mz_tab = MzTab::exportConsensusMapToMzTab(
    consensus_map, "test.consensusXML",
    /* first_run_inference_only */ false,
    /* export_unidentified_features */ true,
    /* export_unassigned_ids */ false,
    /* export_subfeatures */ false);
  ABORT_IF(mz_tab.getPeptideSectionRows().size() != 1)
  TEST_EQUAL(mz_tab.getPeptideSectionRows()[0].sequence.toCellString(), "PEPTIDE")
}
END_SECTION

START_SECTION([EXTRA] exportConsensusMapToMzTab skips unidentified features (also at the end of the map))
{
  ConsensusMap consensus_map;
  ConsensusMap::ColumnHeaders headers;
  ConsensusMap::ColumnHeader header;
  header.filename = "a.mzML";
  header.label = "label-free";
  headers[0] = header;
  consensus_map.setColumnHeaders(headers);

  ProteinIdentification protein_id;
  protein_id.setIdentifier("run_0");
  protein_id.setPrimaryMSRunPath(StringList{"a.mzML"});
  MapPeptideIdentifications ids;
  ids.proteins = {protein_id};

  // features: unidentified (hit-less peptide identification), identified, unidentified (no identification),
  // unidentified (hit-less peptide identification)
  for (Size i = 0; i < 4; ++i)
  {
    ConsensusFeature feature;
    feature.insert(FeatureHandle(0, Peak2D({10.0 + i, 500.0}, 2.0), i));
    consensus_map.push_back(feature);
    PeptideIdentification pep;
    pep.setIdentifier("run_0");
    pep.setScoreType("score");
    pep.setRT(10.0 + i);
    pep.setMZ(500.0);
    if (i == 1) { pep.setHits({PeptideHit(1.0, 1, 2, AASequence::fromString("PEPTIDE"))}); }
    if (i != 2) { ids.features[{i}] = {pep}; }
  }
  IdentificationDataConverter::importMapIdentifications(consensus_map, ids);

  const MzTab identified_only = MzTab::exportConsensusMapToMzTab(consensus_map, "test.consensusXML", false,
    /* export_unidentified_features */ false, false, false);
  ABORT_IF(identified_only.getPeptideSectionRows().size() != 1)
  TEST_EQUAL(identified_only.getPeptideSectionRows()[0].sequence.toCellString(), "PEPTIDE")

  const MzTab all = MzTab::exportConsensusMapToMzTab(consensus_map, "test.consensusXML", false,
    /* export_unidentified_features */ true, false, false);
  TEST_EQUAL(all.getPeptideSectionRows().size(), 4)
}
END_SECTION

START_SECTION([EXTRA] MzTabModificationList::fromCellString with and without parameters)
{
  MzTabModificationList plain;
  plain.fromCellString("1-UNIMOD:1,5-UNIMOD:35,CHEMMOD:-18.0106");
  ABORT_IF(plain.get().size() != 3)
  TEST_EQUAL(plain.get()[0].getPositionsAndParameters()[0].first, 1)
  TEST_EQUAL(plain.get()[2].getModOrSubstIdentifier().toCellString(), "CHEMMOD:-18.0106")
  TEST_EQUAL(plain.toCellString(), "1-UNIMOD:1,5-UNIMOD:35,CHEMMOD:-18.0106")

  // commas inside parameter brackets must not split the list
  // (note: a comma inside quoted text within the brackets is currently not protected)
  MzTabModificationList with_params;
  with_params.fromCellString("3|4[a,b,,v]|8[,,\"blabla [bla]\",v]-UNIMOD:21,1|2-UNIMOD:35");
  ABORT_IF(with_params.get().size() != 2)
  const auto pp = with_params.get()[0].getPositionsAndParameters();
  ABORT_IF(pp.size() != 3)
  TEST_EQUAL(pp[0].first, 3)
  TEST_EQUAL(pp[0].second.isNull(), true)
  TEST_EQUAL(pp[1].first, 4)
  TEST_EQUAL(pp[1].second.getCVLabel(), "a")
  TEST_EQUAL(pp[1].second.getAccession(), "b")
  TEST_EQUAL(pp[1].second.getValue(), "v")
  TEST_EQUAL(pp[2].first, 8)
  TEST_EQUAL(pp[2].second.getName(), "blabla bla")
  TEST_EQUAL(with_params.get()[0].getModOrSubstIdentifier().toCellString(), "UNIMOD:21")
  TEST_EQUAL(with_params.get()[1].getPositionsAndParameters().size(), 2)

  MzTabModificationList null_list;
  null_list.fromCellString(" NULL ");
  TEST_EQUAL(null_list.isNull(), true)
}
END_SECTION

START_SECTION([EXTRA] MzTabPSMSectionRow::addPepEvidenceToRows)
{
  MzTabPSMSectionRow row;
  vector<PeptideEvidence> evidences;
  evidences.emplace_back("P1", 0, 7, PeptideEvidence::N_TERMINAL_AA, 'A');
  evidences.emplace_back("P2", PeptideEvidence::UNKNOWN_POSITION, PeptideEvidence::UNKNOWN_POSITION,
                         PeptideEvidence::UNKNOWN_AA, PeptideEvidence::C_TERMINAL_AA);
  evidences.emplace_back("P3", 10, 17, 'K', PeptideEvidence::UNKNOWN_AA);
  row.addPepEvidenceToRows(evidences);
  TEST_EQUAL(row.accession.get(), "P1,P2,P3")
  TEST_EQUAL(row.pre.get(), "-,null,K")
  TEST_EQUAL(row.post.get(), "A,-,null")
  TEST_EQUAL(row.start.get(), "1,null,11")
  TEST_EQUAL(row.end.get(), "8,null,18")

  row.addPepEvidenceToRows({});
  TEST_EQUAL(row.pre.isNull(), true)
  TEST_EQUAL(row.start.isNull(), true)
  TEST_EQUAL(row.accession.get(), "P1,P2,P3") // left unchanged without evidences
}
END_SECTION

START_SECTION([EXTRA] extractModificationList)
{
  PeptideHit hit(1.0, 1, 2, AASequence::fromString("(Acetyl)PEPM(Oxidation)C(Carbamidomethyl)K.(Amidated)"));
  hit.setMetaValue("Luciphor_global_flr", 0.05);

  // fixed modifications are not reported
  MzTabModificationList without_fixed = MzTab::extractModificationList(hit, {"Carbamidomethyl"}, {});
  TEST_EQUAL(without_fixed.toCellString(), "0-UNIMOD:1,4-UNIMOD:35,7-UNIMOD:2")

  // localized modifications carry the localization score
  MzTabModificationList all = MzTab::extractModificationList(hit, {}, {"Oxidation (M)"});
  const auto mods = all.get();
  ABORT_IF(mods.size() != 4)
  TEST_EQUAL(mods[0].getPositionsAndParameters()[0].first, 0)
  TEST_EQUAL(mods[0].getPositionsAndParameters()[0].second.isNull(), true)
  TEST_EQUAL(mods[1].getPositionsAndParameters()[0].first, 4)
  TEST_EQUAL(mods[1].getPositionsAndParameters()[0].second.getAccession(), "MS:1002380")
  TEST_EQUAL(mods[2].getPositionsAndParameters()[0].first, 5)
  TEST_EQUAL(mods[2].getPositionsAndParameters()[0].second.isNull(), true)
  TEST_EQUAL(mods[3].getPositionsAndParameters()[0].first, 7)
  TEST_EQUAL(mods[3].getModOrSubstIdentifier().toCellString(), "UNIMOD:2")

  PeptideHit unmodified(1.0, 1, 2, AASequence::fromString("PEPTIDE"));
  TEST_EQUAL(MzTab::extractModificationList(unmodified, {}, {}).isNull(), true)
}
END_SECTION

END_TEST
