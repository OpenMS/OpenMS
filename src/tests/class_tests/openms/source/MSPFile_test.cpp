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
#include <cmath>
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

START_SECTION([EXTRA] load: the precursor m/z is taken from "Parent=" if "MW:" is not m/z times charge)
{
  // line "MW:" and comment of LVNELTEFAK/2. The m/z is always 582.318964
  const std::vector<std::array<std::string, 2>> entries = {
    {"MW: 1164.637928\n", "Mods=0 Parent=582.319"}, // NIST, SpectraST: m/z times charge, more digits than "Parent="
    {"MW: 1162.623375\n", "Mods=0 Parent=582.318964"}, // MS2PIP: mass of the uncharged peptide
    {"MW: 582.318964\n", "Parent=582.318964 Mods=0"}, // Oktoberfest: m/z
    {"", "Mods=0 Parent=582.318964"}, // no "MW:"
    {"MW: 1164.637928\n", "Mods=0"}, // no "Parent="
    {"MW: 1164.637928\n", "Mods=0 Parent=unknown"}, // not a number
    {"MW: 1164.637928\n", "Mods=0 Parent=583,319"}, // not a number, but starts with one
    {"MW: 1164.637928\n", "Mods=0 Parent=0"}, // not an m/z
    {"MW: 1164.637928\n", "Mods=0 Parent=inf"},
    {"MW: 1162.623375\n", "Mods=0 Parent=582.318964\r"} // line end of Windows
  };
  std::string filename;
  NEW_TMP_FILE(filename)
  {
    std::ofstream os(to_path(filename), std::ios::binary); // the same line ends on every platform
    for (const auto& [mw, comment] : entries)
    {
      os << "Name: LVNELTEFAK/2\n" << mw << "Comment: " << comment << "\n"
         << "Num peaks: 1\n"
         << "147.1128\t100\t\"y1/0.0\"\n\n";
    }
  }
  PeptideIdentificationList ids;
  PeakMap exp;
  MSPFile().load(filename, ids, exp);
  ABORT_IF(exp.size() != entries.size())
  for (Size i = 0; i < entries.size(); ++i)
  {
    ABORT_IF(exp[i].getPrecursors().size() != 1)
    TEST_EQUAL(std::fabs(exp[i].getPrecursors()[0].getMZ() - 582.318964) < 0.000001, true)
  }

  // the precursor of an entry of another instrument must not be used for the next entry, which has no "MW:"
  {
    std::ofstream os(to_path(filename), std::ios::binary);
    os << "Name: LVNELTEFAK/2\nMW: 1164.64\nComment: Mods=0 Inst=qtof\nNum peaks: 1\n147.1128\t100\t\"y1/0.0\"\n\n"
       << "Name: LVNELTEFAK/2\nComment: Mods=0 Parent=582.326 Inst=it\nNum peaks: 1\n147.1128\t100\t\"y1/0.0\"\n\n"
       << "Name: LVNELTEFAK/2\nMW: 1164.64\nComment: Mods=0 Inst=qtof\nNum peaks: 1\n147.1128\t100\t\"y1/0.0\"\n\n"
       << "Name: LVNELTEFAK/2\nComment: Mods=0 Inst=it\nNum peaks: 1\n147.1128\t100\t\"y1/0.0\"\n\n"
       << "Name: LVNELTEFAK/2\nComment: Mods=0 Parent=nan Inst=it\nNum peaks: 1\n147.1128\t100\t\"y1/0.0\"\n\n";
  }
  MSPFile msp_file;
  Param param = msp_file.getParameters();
  param.setValue("instrument", "it");
  msp_file.setParameters(param);
  msp_file.load(filename, ids, exp);
  ABORT_IF(exp.size() != 3)
  ABORT_IF(exp[0].getPrecursors().size() != 1)
  TEST_EQUAL(std::fabs(exp[0].getPrecursors()[0].getMZ() - 582.326) < 0.000001, true)
  TEST_EQUAL(exp[1].getPrecursors().size(), 0)
  TEST_EQUAL(exp[2].getPrecursors().size(), 0) // "Parent=nan"
}
END_SECTION

START_SECTION([EXTRA] load: entries without a blank line between them)
{
  // written by Oktoberfest. The second entry has no peaks, the last line has no line end
  std::string filename;
  NEW_TMP_FILE(filename)
  {
    std::ofstream os(to_path(filename), std::ios::binary); // the same line ends on every platform
    os << "Name: LVNELTEFAK/2\nMW: 1164.637928\nComment: Mods=0 Inst=it\nNum peaks: 2\n147.1128\t100\t\"y1/0.0\"\n218.1499\t50\t\"y2/0.0\"\n"
       << "Name: PEPTIDEK/1\nMW: 928.4622\nComment: Mods=0 Inst=qtof\nNum peaks: 0\n"
       << "Name: PEPTMK/3\nMW: 720.3585\nComment: Mods=1/4,M,Oxidation Inst=qtof\nNum peaks: 1\n147.1128\t100\t\"y1/0.0\"\n"
       << "Name: AAAK/1\nMW: 360.2241\nComment: Mods=0 Inst=it\nNum peaks: 1\n147.1128\t100\t\"y1/0.0\"";
  }
  MSPFile msp_file;
  PeptideIdentificationList ids;
  PeakMap exp;
  msp_file.load(filename, ids, exp);
  ABORT_IF(exp.size() != 4 || ids.size() != 4)
  const std::vector<std::string> sequences = {"LVNELTEFAK", "PEPTIDEK", "PEPTM(Oxidation)K", "AAAK"};
  const std::vector<Int> charges = {2, 1, 3, 1};
  const std::vector<Size> num_peaks = {2, 0, 1, 1};
  for (Size i = 0; i < 4; ++i)
  {
    const PeptideHit& hit = ids[i].getHits()[0];
    TEST_STRING_EQUAL(hit.getSequence().toString(), sequences[i])
    TEST_EQUAL(hit.getCharge(), charges[i])
    TEST_EQUAL(exp[i].size(), num_peaks[i])
    TEST_EQUAL(hit.getPeakAnnotations().size(), num_peaks[i])
    TEST_REAL_SIMILAR(exp[i].getPrecursors()[0].getMZ(), hit.getSequence().getMZ(charges[i]))
  }

  // the peaks of an entry of another instrument are skipped, but not the entry after them
  Param param = msp_file.getParameters();
  param.setValue("instrument", "it");
  msp_file.setParameters(param);
  msp_file.load(filename, ids, exp);
  ABORT_IF(exp.size() != 2 || ids.size() != 2)
  TEST_STRING_EQUAL(ids[0].getHits()[0].getSequence().toString(), "LVNELTEFAK")
  TEST_STRING_EQUAL(ids[1].getHits()[0].getSequence().toString(), "AAAK")
  TEST_STRING_EQUAL(exp[1].getNativeID(), "index=3")
}
END_SECTION

START_SECTION([EXTRA] load: isotope peaks of NIST libraries)
{
  // annotation in the file, expected annotation and charge
  const std::vector<std::pair<std::string, std::pair<std::string, int>>> annotations = {
    {"y7+i/0.5ppm", {"y7+i", 1}},
    {"y7+2i/0.5ppm", {"y7+2i", 1}},
    {"y7^2/0.5ppm", {"y7", 2}},
    {"y7^2+i/0.5ppm", {"y7+i", 2}},
    {"y7^2+2i/-0.5ppm", {"y7+2i", 2}},
    {"y7-H2O^3+i/0.5ppm", {"y7-H2O+i", 3}},
    {"p^10+10i/0.5ppm", {"p+10i", 10}}
  };
  std::string filename;
  NEW_TMP_FILE(filename)
  {
    std::ofstream os(to_path(filename), std::ios::binary); // the same line ends on every platform
    os << "Name: LVNELTEFAK/2\nComment: Mods=0 Parent=582.3190\nNum peaks: " << annotations.size() << "\n";
    for (Size i = 0; i < annotations.size(); ++i)
    {
      os << 100 + i << ".1\t10.0\t\"" << annotations[i].first << " 12/12\"\n";
    }
  }
  PeptideIdentificationList ids;
  PeakMap exp;
  MSPFile().load(filename, ids, exp); // default parameters
  ABORT_IF(ids.size() != 1)
  const std::vector<PeptideHit::PeakAnnotation> loaded = ids[0].getHits()[0].getPeakAnnotations();
  ABORT_IF(loaded.size() != annotations.size())
  for (Size i = 0; i < annotations.size(); ++i)
  {
    TEST_STRING_EQUAL(loaded[i].annotation, annotations[i].second.first)
    TEST_EQUAL(loaded[i].charge, annotations[i].second.second)
  }

  // a charge that is not a number is still an error
  {
    std::ofstream os(to_path(filename), std::ios::binary);
    os << "Name: LVNELTEFAK/2\nComment: Mods=0 Parent=582.3190\nNum peaks: 1\n100.1\t10.0\t\"y7^+i/0.5ppm\"\n";
  }
  TEST_EXCEPTION(Exception::ConversionError, MSPFile().load(filename, ids, exp))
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
