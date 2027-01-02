// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
// 
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Andreas Bertsch $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>
///////////////////////////

#include <OpenMS/FORMAT/MSPFile.h>
#include <OpenMS/FORMAT/FileTypes.h>
#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/KERNEL/StandardTypes.h>
#include <OpenMS/KERNEL/MSSpectrum.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/SYSTEM/PathUtils.h>

#include <array>
#include <fstream>

using namespace OpenMS;
using namespace std;

///////////////////////////

START_TEST(MSPFile, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

MSPFile* ptr = nullptr;
MSPFile* nullPointer = nullptr;
START_SECTION((MSPFile()))
	ptr = new MSPFile;
	TEST_NOT_EQUAL(ptr, nullPointer)
END_SECTION

START_SECTION((~MSPFile()))
	delete ptr;
END_SECTION

START_SECTION(MSPFile(const MSPFile &rhs))
	MSPFile f1, f2;
	Param p = f1.getParameters();
	p.setValue("instrument", "it");
	f1.setParameters(p);
	TEST_EQUAL(f1.getParameters() == f2.getParameters(), false)
	MSPFile f3(f1);
	TEST_EQUAL(f1.getParameters() == f3.getParameters(), true)
END_SECTION

START_SECTION(MSPFile& operator=(const MSPFile &rhs))
	MSPFile f1, f2;
	Param p = f1.getParameters();
	p.setValue("instrument", "it");
	f1.setParameters(p);
	TEST_EQUAL(f1.getParameters() == f2.getParameters(), false)
	f2 = f1;
	TEST_EQUAL(f1.getParameters() == f2.getParameters(), true)
END_SECTION

START_SECTION(void load(const std::string &filename, std::vector< PeptideIdentification > &ids, PeakMap &exp))
	MSPFile msp_file;
	PeptideIdentificationList ids;
	PeakMap exp;
	msp_file.load(OPENMS_GET_TEST_DATA_PATH("MSPFile_test.msp"), ids, exp);
	TEST_EQUAL(exp.size(), 7)
	TEST_EQUAL(ids.size(), 7)

	// loading again into the same containers must replace, not accumulate (regression: 'ids' was previously appended to)
	msp_file.load(OPENMS_GET_TEST_DATA_PATH("MSPFile_test.msp"), ids, exp);
	TEST_EQUAL(exp.size(), 7)
	TEST_EQUAL(ids.size(), 7)

		//test DocumentIdentifier addition
	TEST_STRING_EQUAL(exp.getLoadedFilePath(), OPENMS_GET_TEST_DATA_PATH("MSPFile_test.msp"));
  TEST_STRING_EQUAL(FileTypes::typeToName(exp.getLoadedFileType()),"msp");


  // precursor m/z, compare with "Parent=" in the comment
  TEST_REAL_SIMILAR(exp[0].getPrecursors()[0].getMZ(), 928.959)
  TEST_REAL_SIMILAR(exp[5].getPrecursors()[0].getMZ(), 650.820)
  TEST_REAL_SIMILAR(exp[6].getPrecursors()[0].getMZ(), 983.827) // charge 3

	TEST_STRING_EQUAL(exp[0].getNativeID(), "index=0")
	TEST_STRING_EQUAL(exp[1].getNativeID(), "index=1")
	TEST_STRING_EQUAL(exp[2].getNativeID(), "index=2")
	TEST_STRING_EQUAL(exp[3].getNativeID(), "index=3")
	TEST_STRING_EQUAL(exp[4].getNativeID(), "index=4")
  TEST_STRING_EQUAL(exp[5].getNativeID(), "index=5")
  TEST_STRING_EQUAL(exp[6].getNativeID(), "index=6")
  TEST_STRING_EQUAL(ids[5].getHits()[0].getSequence().toString(), ".(Acetyl)AAAAAAGAGPEM(Oxidation)VR")
  TEST_STRING_EQUAL( ids[5].getHits()[0].getPeakAnnotations()[0].annotation, "a3")
  TEST_STRING_EQUAL( ids[5].getHits()[0].getPeakAnnotations()[1].annotation, "b3")
  TEST_EQUAL( ids[5].getHits()[0].getPeakAnnotations()[1].charge, 1)
  // next only with parse_firstonly = false
  //TEST_STRING_EQUAL( ids[5].getHits()[0].getPeakAnnotations()[2].annotation, "y2-H2O")
  //TEST_EQUAL( ids[5].getHits()[0].getPeakAnnotations()[2].charge, 1)
  TEST_STRING_EQUAL( ids[5].getHits()[0].getPeakAnnotations()[2].annotation, "?")
  TEST_EQUAL( ids[5].getHits()[0].getPeakAnnotations()[2].charge, 0)
  TEST_STRING_EQUAL( ids[5].getHits()[0].getPeakAnnotations()[3].annotation, "y4")
  TEST_EQUAL( ids[5].getHits()[0].getPeakAnnotations()[3].charge, 2)
  TEST_STRING_EQUAL(ids[6].getHits()[0].getSequence().toString(), ".(Acetyl)AAAAAAVGPGAGGAGSAVPGGAGPC(Carbamidomethyl)ATVSVFPGAR")


	Param p(msp_file.getParameters());
	p.setValue("instrument", "qtof");
	msp_file.setParameters(p);
	ids.clear();
	exp.clear(true);
	msp_file.load(OPENMS_GET_TEST_DATA_PATH("MSPFile_test.msp"), ids, exp);
	TEST_EQUAL(exp.size(), 2)
	TEST_EQUAL(ids.size(), 2)

	TEST_STRING_EQUAL(exp[0].getNativeID(), "index=0")
	TEST_STRING_EQUAL(exp[1].getNativeID(), "index=1")

	p.setValue("instrument", "it");
	msp_file.setParameters(p);
	ids.clear();
	exp.clear(true);
	msp_file.load(OPENMS_GET_TEST_DATA_PATH("MSPFile_test.msp"), ids, exp);
	TEST_EQUAL(exp.size(), 5)
	TEST_EQUAL(ids.size(), 5)

	TEST_STRING_EQUAL(exp[0].getNativeID(), "index=2")
	TEST_STRING_EQUAL(exp[1].getNativeID(), "index=3")
	TEST_STRING_EQUAL(exp[2].getNativeID(), "index=4")

END_SECTION

START_SECTION([EXTRA] load: a key of the comment with non-ASCII characters is reported with the file)
{
  // with 'parse_headers', the keys of the comment become meta value names, which have to be ASCII ("Saeule" with an umlaut)
  std::string filename;
  NEW_TMP_FILE(filename)
  {
    std::ofstream os(filename, std::ios::binary); // the same line ends on every platform
    os << "Name: AAFDIFVLGAEDGCISTK/2\n"
       << "MW: 1857.918\n"
       << "Comment: Spec=Consensus S\xC3\xA4ule=C18 Mods=0 Inst=qtof\n"
       << "Num peaks: 1\n"
       << "608.7\t974\t\"y6/0.39 2/2 2.4\"\n";
  }
  MSPFile msp_file;
  Param param = msp_file.getParameters();
  param.setValue("parse_headers", "true");
  msp_file.setParameters(param);
  PeptideIdentificationList ids;
  PeakMap exp;
  TEST_EXCEPTION_WITH_MESSAGE(Exception::ParseError, msp_file.load(filename, ids, exp),
                              "the value 'S\xC3\xA4ule' was used but is not valid; Meta value names must not contain non-ASCII characters! in: " + filename)
}
END_SECTION

START_SECTION([EXTRA] load: library written by SpectraST (#11406))
{
  // peptide with its modifications, entry in "Mods=", expected sequence. SpectraST writes each modification to both.
  const std::vector<std::array<std::string, 3>> entries = {
    // modified first residue: the modification must not be added to the N-terminus, too
    {"C[160]PEPTIDEK", "1/0,C,Carbamidomethyl", "C(Carbamidomethyl)PEPTIDEK"},
    {"K[170]PEPTIDEK[170]", "2/0,K,Acetyl/8,K,Acetyl", "K(Acetyl)PEPTIDEK(Acetyl)"},
    // the mass alone would give Acetyl
    {"K[170]PEPTIDEK", "1/0,K,Trimethyl", "K(Trimethyl)PEPTIDEK"},
    // N-terminal modification that is written to the first residue
    {"Q[111]PEPTIDEK", "1/0,Q,Gln->pyro-Glu", ".(Gln->pyro-Glu)QPEPTIDEK"},
    {"C[143]PEPTIDEK", "1/0,C,Pyro-carbamidomethyl", ".(Pyro-carbamidomethyl)CPEPTIDEK"},
    // N-terminus (position -1) and first residue
    {"n[43]APEPTIDEK", "1/-1,A,Acetyl", ".(Acetyl)APEPTIDEK"},
    {"n[43]K[170]PEPTIDEK", "2/-1,K,Acetyl/0,K,Acetyl", ".(Acetyl)K(Acetyl)PEPTIDEK"},
    // the mass alone would give Dimethyl
    {"n[29]APEPTIDEK", "1/-1,A,Formyl", ".(Formyl)APEPTIDEK"},
    {"PEPTIDEKc[16]", "1/-2,K,Amidated", "PEPTIDEK.(Amidated)"},
    // unknown name: the modification of the peptide is kept
    {"n[43]APEPTIDEK", "1/-1,A,NoSuchModification", ".(Acetyl)APEPTIDEK"},
    {"PEPTIDEM[147]", "1/7,M,Oxidation", "PEPTIDEM(Oxidation)"}
  };

  std::string filename;
  NEW_TMP_FILE(filename)
  {
    std::ofstream os(to_path(filename), std::ios::binary); // the same line ends on every platform
    for (const auto& [name, mods, sequence] : entries)
    {
      os << "Name: " << name << "/2\n"
         << "Comment: Mods=" << mods << " Inst=0\n"
         << "NumPeaks: 9\n"
         // annotations without quotes
         << "100.1\t10.0\ty1-18/-0.001,a4^2/0.017\t2/2 0.0000|0.48\n"
         << "200.1\t10.0\ty9-98^2/0.010\t\n"
         << "200.6\t10.0\ty9-98^2i/0.010\t\n"
         << "300.1\t10.0\ty3i/0.010\t\n"
         << "400.1\t10.0\t[b6+18^2/-0.986]\t\n"
         << "400.2\t10.0\t[y5]\t\n"
         << "400.3\t10.0\t[y5^2]\t\n"
         << "500.1\t10.0\tIKB/0.001\t\n"
         << "600.1\t10.0\t?\t3/2 0.0000|0.05\n\n";
    }
  }
  PeptideIdentificationList ids;
  PeakMap exp;
  MSPFile().load(filename, ids, exp); // default parameters
  TEST_EQUAL(exp.size(), entries.size())
  ABORT_IF(ids.size() != entries.size())
  for (Size i = 0; i < entries.size(); ++i)
  {
    TEST_STRING_EQUAL(ids[i].getHits()[0].getSequence().toString(), entries[i][2])
  }

  const std::vector<std::pair<std::string, int>> annotations = {{"y1-18", 1}, {"y9-98", 2}, {"y9-98i", 2}, {"y3i", 1}, {"[b6+18]", 2}, {"[y5]", 1}, {"[y5]", 2}, {"IKB", 1}, {"?", 0}};
  const std::vector<PeptideHit::PeakAnnotation> loaded = ids[0].getHits()[0].getPeakAnnotations();
  TEST_EQUAL(exp[0].size(), annotations.size())
  ABORT_IF(loaded.size() != annotations.size())
  for (Size i = 0; i < annotations.size(); ++i)
  {
    TEST_STRING_EQUAL(loaded[i].annotation, annotations[i].first)
    TEST_EQUAL(loaded[i].charge, annotations[i].second)
  }
}
END_SECTION

START_SECTION(void store(const std::string& filename, const AnnotatedMSRun& annot_exp) const)
	MSPFile msp_file;
	AnnotatedMSRun annot_exp;
	msp_file.load(OPENMS_GET_TEST_DATA_PATH("MSPFile_test.msp"), annot_exp);
	std::string filename;
	NEW_TMP_FILE(filename);
	msp_file.store(filename, annot_exp);

	PeakMap exp;
	PeptideIdentificationList ids;
	msp_file.load(filename, ids, exp);
	TEST_EQUAL(ids.size(), 7)
	TEST_EQUAL(exp.size(), 7)

	TEST_EQUAL(ids[0].getHits().size(), 1)
	TEST_EQUAL(ids[1].getHits().size(), 1)
	TEST_EQUAL(ids[2].getHits().size(), 1)
	TEST_EQUAL(ids[3].getHits().size(), 1)
	TEST_EQUAL(ids[4].getHits().size(), 1)
	TEST_EQUAL(ids[0].getHits().begin()->getSequence().isModified(), false)
	TEST_EQUAL(ids[1].getHits().begin()->getSequence().isModified(), false)
	TEST_EQUAL(ids[2].getHits().begin()->getSequence().isModified(), false)
	TEST_EQUAL(ids[3].getHits().begin()->getSequence().isModified(), true)
	TEST_EQUAL(ids[4].getHits().begin()->getSequence().isModified(), false)
	TEST_EQUAL(ids[0].getHits().begin()->getCharge(), 2)
	TEST_EQUAL(ids[1].getHits().begin()->getCharge(), 2)
	TEST_EQUAL(ids[2].getHits().begin()->getCharge(), 2)
	TEST_EQUAL(ids[3].getHits().begin()->getCharge(), 2)
	TEST_EQUAL(ids[4].getHits().begin()->getCharge(), 3)

  // store() writes the precursor m/z of the peptide
  for (Size i = 0; i < exp.size(); ++i)
  {
    const PeptideHit& hit = ids[i].getHits()[0];
    TEST_REAL_SIMILAR(exp[i].getPrecursors()[0].getMZ(), hit.getSequence().getMZ(hit.getCharge()))
  }
	
END_SECTION

START_SECTION([EXTRA] store/load: modified peptides keep residue and terminal modifications)
{
  std::vector<std::string> sequences = {
    "PEPTM(Oxidation)IDEK",
    "PEPTIDEK.(Amidated)",
    "M(Oxidation)PEPTIDEK",
    "PEPTIDEC(Carbamidomethyl)",
    // the modification could be mistaken for a terminal one
    "C(Carbamidomethyl)PEPTIDEK",
    "PEPTIDEM(Oxidation)",
    // terminal and residue modification at the same position
    ".(Acetyl)C(Carbamidomethyl)PEPTIDEK",
    ".(TMT6plex)K(TMT6plex)PEPTIDEK(TMT6plex)",
    "PEPTIDEM(Oxidation).(Amidated)",
    // the first residue is also the last one
    "K.(Amidated)"
  };

  AnnotatedMSRun run;
  MSExperiment exp;
  PeptideIdentificationList ids;
  for (Size i = 0; i < sequences.size(); ++i)
  {
    MSSpectrum spec;
    spec.setRT(1.0 + i);
    Peak1D peak;
    peak.setMZ(100.0);
    peak.setIntensity(1.0);
    spec.push_back(peak);
    exp.addSpectrum(spec);

    PeptideIdentification pid;
    pid.setRT(1.0 + i);
    pid.setMZ(100.0);
    pid.setScoreType("score");
    PeptideHit hit;
    hit.setSequence(AASequence::fromString(sequences[i]));
    hit.setCharge(2);
    hit.setScore(1.0);
    pid.setHits(std::vector<PeptideHit>{hit});
    ids.push_back(pid);
  }
  run.setMSExperiment(exp);
  run.setPeptideIdentifications(ids);

  MSPFile msp_file;
  std::string filename;
  NEW_TMP_FILE(filename);
  msp_file.store(filename, run);

  AnnotatedMSRun loaded;
  msp_file.load(filename, loaded);
  const PeptideIdentificationList& loaded_ids = loaded.getPeptideIdentifications();
  TEST_EQUAL(loaded_ids.size(), sequences.size())
  for (Size i = 0; i < sequences.size(); ++i)
  {
    TEST_EQUAL(loaded_ids[i].getHits().size(), 1)
    TEST_STRING_EQUAL(loaded_ids[i].getHits()[0].getSequence().toString(), sequences[i])
  }
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
END_TEST
