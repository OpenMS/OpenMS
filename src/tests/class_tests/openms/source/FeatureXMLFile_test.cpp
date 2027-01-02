// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow $
// $Authors: Marc Sturm, Chris Bielow, Clemens Groepl $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/TestFileValidation.h>
#include <OpenMS/test_config.h>
///////////////////////////

#include <OpenMS/FORMAT/FeatureXMLFile.h>
#include <iterator>
#include <OpenMS/SYSTEM/File.h>
#include <OpenMS/METADATA/PeptideEvidence.h>
#include <OpenMS/METADATA/ProteinHit.h>
#include <OpenMS/SYSTEM/SystemSettings.h>
#include <OpenMS/KERNEL/FeatureMap.h>
#include <OpenMS/FORMAT/OPTIONS/FeatureFileOptions.h>
#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/METADATA/ProteinIdentification.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/CHEMISTRY/EmpiricalFormula.h>
#include <OpenMS/CHEMISTRY/ModificationsDB.h>
#include <OpenMS/CHEMISTRY/ResidueModification.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/DATASTRUCTURES/DateTime.h>
#include <OpenMS/KERNEL/MSSpectrum.h>
#include <OpenMS/KERNEL/MSExperiment.h>

#include <OpenMS/METADATA/ID/IdentificationData.h>
#include <fstream>
#include <sstream>

using namespace OpenMS;
using namespace std;

DRange<1> makeRange(double a, double b)
{
  DPosition<1> pa(a), pb(b);
  return DRange<1>(pa, pb);
}

///////////////////////////

namespace
{
  // registers a tool-defined modification; ModificationsDB is process-wide, so every section uses its own name
  const ResidueModification* defineMod4b(const std::string& id, char origin, const std::string& formula)
  {
    ResidueModification d;
    d.setId(id);
    d.setOrigin(origin);
    d.setTermSpecificity(ResidueModification::ANYWHERE);
    d.setFullId();
    d.setDiffFormula(EmpiricalFormula(formula));
    d.setDiffMonoMass(EmpiricalFormula(formula).getMonoWeight());
    return ModificationsDB::getInstance()->registerDefinition(d);
  }

  // a definition record for a name that is NOT registered in this process
  std::string freshRecord4b(const std::string& id, char origin, const std::string& formula)
  {
    ResidueModification d;
    d.setId(id);
    d.setOrigin(origin);
    d.setTermSpecificity(ResidueModification::ANYWHERE);
    d.setFullId();
    d.setDiffFormula(EmpiricalFormula(formula));
    d.setDiffMonoMass(EmpiricalFormula(formula).getMonoWeight());
    return d.toDefinitionString();
  }

  std::string slurp4b(const std::string& path)
  {
    std::ifstream in(path);
    std::stringstream ss;
    ss << in.rdbuf();
    return ss.str();
  }

  bool fileContains4b(const std::string& path, const std::string& needle)
  {
    return slurp4b(path).find(needle) != std::string::npos;
  }

  // first occurrence only; returns false when @p from is absent
  bool replaceInFile4b(const std::string& path, const std::string& from, const std::string& to)
  {
    std::string s = slurp4b(path);
    const std::size_t pos = s.find(from);
    if (pos == std::string::npos) return false;
    s.replace(pos, from.size(), to);
    std::ofstream out(path);
    out << s;
    return true;
  }

  // UTF-8 text from a u8"" literal (keeps this source ASCII-only)
  std::string utf8NonAscii(const char8_t* s)
  {
    return std::string(reinterpret_cast<const char*>(s));
  }
}

START_TEST(FeatureXMLFile, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

FeatureXMLFile * ptr = nullptr;
FeatureXMLFile* nullPointer = nullptr;
START_SECTION((FeatureXMLFile()))
{
  ptr = new FeatureXMLFile();
  TEST_NOT_EQUAL(ptr, nullPointer)
}
END_SECTION

START_SECTION((~FeatureXMLFile()))
{
  delete ptr;
}
END_SECTION

START_SECTION((Size loadSize(const std::string &filename)))
{
  FeatureMap e;
  FeatureXMLFile dfmap_file;
  //test exception
  TEST_EXCEPTION(Exception::FileNotFound, dfmap_file.loadSize("dummy/dummy.MzData"))
  // real test
  Size r = dfmap_file.loadSize(OPENMS_GET_TEST_DATA_PATH("FeatureXMLFile_1.featureXML"));
  TEST_EQUAL(r, 2);
  // again, to test if reset internally works
  r = dfmap_file.loadSize(OPENMS_GET_TEST_DATA_PATH("FeatureXMLFile_1.featureXML"));
  TEST_EQUAL(r, 2);
}
END_SECTION

START_SECTION((void load(const std::string &filename, FeatureMap&feature_map)))
{
  TOLERANCE_ABSOLUTE(0.01)

  FeatureMap e;
  FeatureXMLFile dfmap_file;

  //test exception
  TEST_EXCEPTION(Exception::FileNotFound, dfmap_file.load("dummy/dummy.MzData", e))

  // real test
  dfmap_file.load(OPENMS_GET_TEST_DATA_PATH("FeatureXMLFile_1.featureXML"), e);
  TEST_EQUAL(e.getIdentifier(), "lsid");

  //test DocumentIdentifier addition
  TEST_STRING_EQUAL(e.getLoadedFilePath(), OPENMS_GET_TEST_DATA_PATH("FeatureXMLFile_1.featureXML"));
  TEST_STRING_EQUAL(FileTypes::typeToName(e.getLoadedFileType()), "featureXML");

  TEST_EQUAL(e.size(), 2)
  TEST_REAL_SIMILAR(e[0].getRT(), 25)
  TEST_REAL_SIMILAR(e[0].getMZ(), 0)
  TEST_REAL_SIMILAR(e[0].getIntensity(), 300)
  TEST_EQUAL(e[0].getMetaValue("stringparametername"), "stringparametervalue")
  TEST_EQUAL((UInt)e[0].getMetaValue("intparametername"), 4)
  TEST_REAL_SIMILAR((double)e[0].getMetaValue("floatparametername"), 4.551)
  TEST_REAL_SIMILAR(e[1].getRT(), 0)
  TEST_REAL_SIMILAR(e[1].getMZ(), 35)
  TEST_REAL_SIMILAR(e[1].getIntensity(), 500)
  //data processing
  TEST_EQUAL(e.getDataProcessing().size(), 2)
  TEST_STRING_EQUAL(e.getDataProcessing()[0].getSoftware().getName(), "Software1")
  TEST_STRING_EQUAL(e.getDataProcessing()[0].getSoftware().getVersion(), "0.91a")
  TEST_EQUAL(e.getDataProcessing()[0].getProcessingActions().size(), 1)
  TEST_EQUAL(e.getDataProcessing()[0].getProcessingActions().count(DataProcessing::DEISOTOPING), 1)
  TEST_STRING_EQUAL(e.getDataProcessing()[0].getMetaValue("name"), "dataProcessing")
  TEST_STRING_EQUAL(e.getDataProcessing()[1].getSoftware().getName(), "Software2")
  TEST_STRING_EQUAL(e.getDataProcessing()[1].getSoftware().getVersion(), "0.92a")
  TEST_EQUAL(e.getDataProcessing()[1].getProcessingActions().size(), 2)
  TEST_EQUAL(e.getDataProcessing()[1].getProcessingActions().count(DataProcessing::SMOOTHING), 1)
  TEST_EQUAL(e.getDataProcessing()[1].getProcessingActions().count(DataProcessing::BASELINE_REDUCTION), 1)
  //protein identifications
  TEST_EQUAL(e.getProteinIdentifications().size(), 2)
  TEST_EQUAL(e.getProteinIdentifications()[0].getHits().size(), 2)
  TEST_EQUAL(e.getProteinIdentifications()[0].getHits()[0].getSequence(), "ABCDEFG")
  TEST_EQUAL(e.getProteinIdentifications()[0].getHits()[1].getSequence(), "HIJKLMN")
  TEST_EQUAL(e.getProteinIdentifications()[1].getHits().size(), 1)
  TEST_EQUAL(e.getProteinIdentifications()[1].getHits()[0].getSequence(), "OPQREST")
  //peptide identifications
  TEST_EQUAL(e[0].getPeptideIdentifications().size(), 2)
  TEST_EQUAL(e[0].getPeptideIdentifications()[0].getHits().size(), 1)
  TEST_EQUAL(e[0].getPeptideIdentifications()[0].getHits()[0].getSequence(), AASequence::fromString("A"))
  TEST_EQUAL(e[0].getPeptideIdentifications()[1].getHits().size(), 2)
  TEST_EQUAL(e[0].getPeptideIdentifications()[1].getHits()[0].getSequence(), AASequence::fromString("C"))
  TEST_EQUAL(e[0].getPeptideIdentifications()[1].getHits()[1].getSequence(), AASequence::fromString("D"))
  TEST_EQUAL(e[1].getPeptideIdentifications().size(), 1)
  TEST_EQUAL(e[1].getPeptideIdentifications()[0].getHits().size(), 1)
  TEST_EQUAL(e[1].getPeptideIdentifications()[0].getHits()[0].getSequence(), AASequence::fromString("E"))
  //unassigned peptide identifications
  TEST_EQUAL(e.getUnassignedPeptideIdentifications().size(), 2)
  TEST_EQUAL(e.getUnassignedPeptideIdentifications()[0].getHits().size(), 1)
  TEST_EQUAL(e.getUnassignedPeptideIdentifications()[0].getHits()[0].getSequence(), AASequence::fromString("F"))
  TEST_EQUAL(e.getUnassignedPeptideIdentifications()[1].getHits().size(), 2)
  TEST_EQUAL(e.getUnassignedPeptideIdentifications()[1].getHits()[0].getSequence(), AASequence::fromString("G"))
  TEST_EQUAL(e.getUnassignedPeptideIdentifications()[1].getHits()[1].getSequence(), AASequence::fromString("H"))

  // test meta values:
  TEST_EQUAL(e[0].getMetaValue("myIntList") == ListUtils::create<Int>("1,10,12"), true);
  TEST_EQUAL(e[0].getMetaValue("myDoubleList") == ListUtils::create<double>("1.111,10.999,12.45"), true);
  TEST_EQUAL(e[0].getMetaValue("myStringList") == ListUtils::create<std::string>("myABC1,Stuff,12"), true);
  TEST_EQUAL(e[1].getMetaValue("myDoubleList") == ListUtils::create<double>("6.442"), true);

  //test if loading a second file works (initialization)
  FeatureMap e2;
  dfmap_file.load(OPENMS_GET_TEST_DATA_PATH("FeatureXMLFile_1.featureXML"), e2);
  std::string tmp_filename;
  NEW_TMP_FILE(tmp_filename);
  dfmap_file.store(tmp_filename, e2);
  TEST_FILE_SIMILAR(OPENMS_GET_TEST_DATA_PATH("FeatureXMLFile_1.featureXML"), tmp_filename)

  //test of old file with mzData description (version 1.2)
  //here only the downward-compatibility of the new parser is tested
  //no exception should be thrown
  dfmap_file.load(OPENMS_GET_TEST_DATA_PATH("FeatureXMLFile_3_old.featureXML"), e);
  TEST_EQUAL(e.size(), 1)

  //FeatureFileOptions tests
  dfmap_file.getOptions().setRTRange(makeRange(0, 10));
  dfmap_file.load(OPENMS_GET_TEST_DATA_PATH("FeatureXMLFile_1.featureXML"), e);
  TEST_EQUAL(e.size(), 1)
  TEST_REAL_SIMILAR(e[0].getRT(), 0)
  TEST_REAL_SIMILAR(e[0].getMZ(), 35)
  TEST_REAL_SIMILAR(e[0].getIntensity(), 500)

  dfmap_file.getOptions() = FeatureFileOptions();
  dfmap_file.getOptions().setMZRange(makeRange(10, 50));
  dfmap_file.load(OPENMS_GET_TEST_DATA_PATH("FeatureXMLFile_1.featureXML"), e);
  TEST_EQUAL(e.size(), 1)
  TEST_REAL_SIMILAR(e[0].getRT(), 0)
  TEST_REAL_SIMILAR(e[0].getMZ(), 35)
  TEST_REAL_SIMILAR(e[0].getIntensity(), 500)

  dfmap_file.getOptions() = FeatureFileOptions();
  dfmap_file.getOptions().setIntensityRange(makeRange(400, 600));
  dfmap_file.load(OPENMS_GET_TEST_DATA_PATH("FeatureXMLFile_1.featureXML"), e);
  TEST_EQUAL(e.size(), 1)
  TEST_REAL_SIMILAR(e[0].getRT(), 0)
  TEST_REAL_SIMILAR(e[0].getMZ(), 35)
  TEST_REAL_SIMILAR(e[0].getIntensity(), 500)
  {
    // convex hulls:
    dfmap_file.getOptions() = FeatureFileOptions();
    FeatureMap e_full;
    dfmap_file.load(OPENMS_GET_TEST_DATA_PATH("FeatureXMLFile_2_options.featureXML"), e_full);
    dfmap_file.getOptions().setLoadConvexHull(false);
    dfmap_file.load(OPENMS_GET_TEST_DATA_PATH("FeatureXMLFile_2_options.featureXML"), e);
    // delete CH's manually
    std::vector<ConvexHull2D> empty_hull;
    for (Size ic = 0; ic < e_full.size(); ++ic)
      e_full[ic].setConvexHulls(empty_hull);
    e_full.updateRanges();
    e.updateRanges();
    TEST_EQUAL(e_full, e)
  }

  // subordinates:
  {
    dfmap_file.getOptions() = FeatureFileOptions();
    FeatureMap e_full;
    dfmap_file.load(OPENMS_GET_TEST_DATA_PATH("FeatureXMLFile_2_options.featureXML"), e_full);
    dfmap_file.getOptions().setLoadSubordinates(false);
    dfmap_file.load(OPENMS_GET_TEST_DATA_PATH("FeatureXMLFile_2_options.featureXML"), e);
    // delete SO's manually
    std::vector<Feature> empty_f;
    for (Size ic = 0; ic < e_full.size(); ++ic)
      e_full[ic].setSubordinates(empty_f);
    TEST_EQUAL(e_full, e)
  }
}
END_SECTION

START_SECTION((void store(const std::string &filename, const FeatureMap&feature_map)))
{
  FeatureMap map;
  FeatureXMLFile f;

  f.load(OPENMS_GET_TEST_DATA_PATH("FeatureXMLFile_1.featureXML"), map);
  std::string tmp_filename;
  NEW_TMP_FILE(tmp_filename);
  f.store(tmp_filename, map);
  WHITELIST("?xml-stylesheet")
  TEST_FILE_SIMILAR(OPENMS_GET_TEST_DATA_PATH("FeatureXMLFile_1.featureXML"), tmp_filename)
}
END_SECTION

START_SECTION([EXTRA] store and load gzip and bzip2 compressed files - round-trip)
{
  // XMLFile::save_() compresses on the fly when the filename ends in
  // ".gz"/".bz2" and load() transparently decompresses. This verifies that a
  // store->load round-trip through a compressed file preserves the feature
  // content (mirrors IdXMLFile_test's compressed round-trip).
  // Note: a full FeatureMap operator== comparison is intentionally avoided
  // because store() regenerates invalid unique ids on every call, which is
  // unrelated to compression; instead the actual feature data is checked.
  FeatureXMLFile f;

  FeatureMap map_original;
  f.load(OPENMS_GET_TEST_DATA_PATH("FeatureXMLFile_1.featureXML"), map_original);
  TEST_EQUAL(map_original.size() > 0, true) // guard against a vacuous test

  // read the leading bytes of a file to confirm it is really compressed
  auto first_bytes = [](const std::string& fn, size_t n) -> std::string
  {
    std::ifstream is(fn.c_str(), std::ios::in | std::ios::binary);
    std::string buf(n, '\0');
    is.read(&buf[0], static_cast<std::streamsize>(n));
    buf.resize(static_cast<size_t>(is.gcount()));
    return buf;
  };

  // compare the feature content (everything except regenerated unique ids)
  auto check_same_features = [](const FeatureMap& a, const FeatureMap& b)
  {
    TEST_EQUAL(a.size(), b.size())
    for (Size i = 0; i < a.size() && i < b.size(); ++i)
    {
      TEST_REAL_SIMILAR(a[i].getRT(), b[i].getRT())
      TEST_REAL_SIMILAR(a[i].getMZ(), b[i].getMZ())
      TEST_REAL_SIMILAR(a[i].getIntensity(), b[i].getIntensity())
      TEST_EQUAL(a[i].getCharge(), b[i].getCharge())
      TEST_REAL_SIMILAR(a[i].getOverallQuality(), b[i].getOverallQuality())
    }
  };

  // gzip round-trip
  {
    std::string tmp_gz;
    NEW_TMP_FILE(tmp_gz);
    tmp_gz += ".featureXML.gz";
    f.store(tmp_gz, map_original);

    // the written file must really be gzip-compressed (magic bytes 0x1f 0x8b),
    // otherwise the round-trip could pass on a plain-text file with a .gz name
    std::string magic = first_bytes(tmp_gz, 2);
    TEST_EQUAL(magic.size(), 2)
    TEST_EQUAL(static_cast<int>(static_cast<unsigned char>(magic[0])), 0x1f)
    TEST_EQUAL(static_cast<int>(static_cast<unsigned char>(magic[1])), 0x8b)

    FeatureMap map_gz;
    f.load(tmp_gz, map_gz);
    check_same_features(map_original, map_gz);
  }

  // bzip2 round-trip
  {
    std::string tmp_bz2;
    NEW_TMP_FILE(tmp_bz2);
    tmp_bz2 += ".featureXML.bz2";
    f.store(tmp_bz2, map_original);

    // the written file must really be bzip2-compressed (magic bytes "BZh")
    std::string magic = first_bytes(tmp_bz2, 3);
    TEST_STRING_EQUAL(magic, "BZh")

    FeatureMap map_bz2;
    f.load(tmp_bz2, map_bz2);
    check_same_features(map_original, map_bz2);
  }
}
END_SECTION

START_SECTION((FeatureFileOptions & getOptions()))
{
  FeatureXMLFile f;
  FeatureMap e;
  f.getOptions().setRTRange(makeRange(1.5, 4.5));
  f.load(OPENMS_GET_TEST_DATA_PATH("FeatureXMLFile_2_options.featureXML"), e);
  TEST_EQUAL(e.size(), 5)

  f.getOptions().setMZRange(makeRange(1025.0, 2000.0));
  f.load(OPENMS_GET_TEST_DATA_PATH("FeatureXMLFile_2_options.featureXML"), e);
  TEST_EQUAL(e.size(), 3)

  f.getOptions().setIntensityRange(makeRange(290.0, 310.0));
  f.load(OPENMS_GET_TEST_DATA_PATH("FeatureXMLFile_2_options.featureXML"), e);
  TEST_EQUAL(e.size(), 1)

  f.getOptions().setMetadataOnly(true);
  f.load(OPENMS_GET_TEST_DATA_PATH("FeatureXMLFile_2_options.featureXML"), e);
  TEST_EQUAL(e.getIdentifier(), "lsid2")
  TEST_EQUAL(e.size(), 0)
}
END_SECTION

START_SECTION([EXTRA] static bool isValid(const std::string& filename))
{
  FeatureXMLFile f;
  TEST_EQUAL(f.isValid(OPENMS_GET_TEST_DATA_PATH("FeatureXMLFile_1.featureXML"), std::cerr), true);
  TEST_EQUAL(f.isValid(OPENMS_GET_TEST_DATA_PATH("FeatureXMLFile_2_options.featureXML"), std::cerr), true);

  FeatureMap e;
  std::string filename;

  //test if empty file is valid
  NEW_TMP_FILE(filename)
  f.store(filename, e);
  TEST_EQUAL(f.isValid(filename, std::cerr), true);

  //test if full file is valid
  NEW_TMP_FILE(filename);
  f.load(OPENMS_GET_TEST_DATA_PATH("FeatureXMLFile_1.featureXML"), e);
  f.store(filename, e);
  TEST_EQUAL(f.isValid(filename, std::cerr), true);
}
END_SECTION

START_SECTION((const FeatureFileOptions &getOptions() const))
{
  FeatureXMLFile f;
  f.getOptions().setRTRange(makeRange(1.5, 4.5));
  f.getOptions().setIntensityRange(makeRange(290.0, 310.0));

  const FeatureFileOptions pfo = f.getOptions();

  TEST_EQUAL(pfo.getRTRange(), makeRange(1.5, 4.5))
  TEST_EQUAL(pfo.getIntensityRange(), makeRange(290.0, 310.0))
}
END_SECTION

START_SECTION(( void setOptions(const FeatureFileOptions &) ))
{
  FeatureXMLFile f;
  FeatureFileOptions pfo = f.getOptions();
  pfo.setMetadataOnly(true);
  pfo.setLoadConvexHull(false);
  pfo.setRTRange(makeRange(1.5, 4.5));
  pfo.setIntensityRange(makeRange(290.0, 310.0));

  f.setOptions(pfo);
  TEST_EQUAL(pfo.getMetadataOnly(), f.getOptions().getMetadataOnly())
  TEST_EQUAL(pfo.getLoadConvexHull(), f.getOptions().getLoadConvexHull())
  TEST_EQUAL(pfo.getRTRange(), f.getOptions().getRTRange())
  TEST_EQUAL(pfo.getIntensityRange(), f.getOptions().getIntensityRange())
}
END_SECTION

START_SECTION([EXTRA])
{
  Feature f1;
  f1.setRT(1001);
  f1.setMZ(1002);
  f1.setCharge(1003);
  Feature f1_cpy(f1);
  Feature f11;
  f11.setRT(1101);
  f11.setMZ(1102);
  Feature f12;
  f12.setRT(1201);
  f12.setMZ(1202);
  Feature f13;
  f13.setRT(1301);
  f13.setMZ(1302);
  TEST_EQUAL(f1.getSubordinates().empty(), true);
  f1.getSubordinates().push_back(f11);
  TEST_EQUAL(f1.getSubordinates().size(), 1);
  f1.getSubordinates().push_back(f12);
  TEST_EQUAL(f1.getSubordinates().size(), 2);
  f1.getSubordinates().push_back(f13);
  TEST_EQUAL(f1.getSubordinates().size(), 3);
  TEST_EQUAL(f1.getRT(), 1001);
  TEST_EQUAL(f1.getSubordinates()[0].getRT(), 1101);
  TEST_EQUAL(f1.getSubordinates()[1].getRT(), 1201);
  TEST_EQUAL(f1.getSubordinates()[2].getRT(), 1301);
  const Feature& f1_cref = f1;
  TEST_EQUAL(f1_cref.getMZ(), 1002);
  TEST_EQUAL(f1_cref.getSubordinates()[0].getMZ(), 1102);
  TEST_EQUAL(f1_cref.getSubordinates()[1].getMZ(), 1202);
  TEST_EQUAL(f1_cref.getSubordinates()[2].getMZ(), 1302);
  TEST_NOT_EQUAL(f1_cref, f1_cpy);
  Feature f1_cpy2(f1);
  TEST_EQUAL(f1_cpy2, f1);
  f1.getSubordinates().clear();
  TEST_EQUAL(f1_cref, f1_cpy);

  Feature f2;
  f2.setRT(1001);
  f2.setMZ(1002);
  f2.setCharge(1003);
  TEST_NOT_EQUAL(f1_cpy2.getSubordinates().empty(), true);
  f2.setSubordinates(f1_cpy2.getSubordinates());
  TEST_EQUAL(f2, f1_cpy2);

  std::string filename;
  NEW_TMP_FILE(filename);
  FeatureXMLFile f;
  FeatureMap e;
  e.push_back(f1);
  e.push_back(f2);

  // this will print the number of newly assigned unique ids
  STATUS(e.applyMemberFunction(&UniqueIdInterface::ensureUniqueId));

  f.store(filename, e);
  FeatureMap e2;
  f.load(filename, e2);
  e.updateRanges();
  TEST_TRUE(e == e2);
  std::string filename2;
  NEW_TMP_FILE(filename2);
  f.store(filename2, e2);

}
END_SECTION



START_SECTION([EXTRA] store/load - tool-defined modifications on assigned and unassigned identifications travel with their definitions)
{
  TEST_TRUE(defineMod4b("TestFXML:Assigned", 'K', "C2H2O") != nullptr)
  TEST_TRUE(defineMod4b("TestFXML:Unassigned", 'R', "CH2") != nullptr)
  FeatureMap map;
  map.ensureUniqueId();
  ProteinIdentification prot;
  prot.setIdentifier("run4b");
  prot.setDateTime(DateTime::now());
  map.getProteinIdentifications().push_back(prot);

  Feature f;
  f.setRT(100.0);
  f.setMZ(500.0);
  f.setIntensity(1000.0);
  f.ensureUniqueId();
  PeptideIdentification pa;
  pa.setIdentifier("run4b");
  PeptideHit ha;
  ha.setSequence(AASequence::fromString("PEPK(TestFXML:Assigned)IDE"));
  pa.insertHit(ha);
  f.getPeptideIdentifications().push_back(pa);
  map.push_back(f);

  PeptideIdentification pu;
  pu.setIdentifier("run4b");
  PeptideHit hu;
  hu.setSequence(AASequence::fromString("PEPR(TestFXML:Unassigned)IDE"));
  pu.insertHit(hu);
  map.getUnassignedPeptideIdentifications().push_back(pu);

  std::string tmp_filename;
  NEW_TMP_FILE(tmp_filename)
  FeatureXMLFile().store(tmp_filename, map);
  TEST_TRUE(fileContains4b(tmp_filename, "name=\"modification_definitions\""))
  TEST_TRUE(fileContains4b(tmp_filename, "1|TestFXML:Assigned|TestFXML:Assigned (K)|"))
  TEST_TRUE(fileContains4b(tmp_filename, "1|TestFXML:Unassigned|TestFXML:Unassigned (R)|"))

  FeatureMap in;
  FeatureXMLFile().load(tmp_filename, in);
  TEST_EQUAL(in.size(), 1)
  TEST_EQUAL(in.getUnassignedPeptideIdentifications().size(), 1)
  if (in.size() == 1 && !in[0].getPeptideIdentifications().empty() && !in[0].getPeptideIdentifications()[0].getHits().empty())
  {
    TEST_EQUAL(in[0].getPeptideIdentifications()[0].getHits()[0].getSequence().toString(), "PEPK(TestFXML:Assigned)IDE")
  }
  if (in.getUnassignedPeptideIdentifications().size() == 1 && !in.getUnassignedPeptideIdentifications()[0].getHits().empty())
  {
    TEST_EQUAL(in.getUnassignedPeptideIdentifications()[0].getHits()[0].getSequence().toString(), "PEPR(TestFXML:Unassigned)IDE")
  }
}
END_SECTION

START_SECTION([EXTRA] load - definitions are registered before the sequences are parsed)
{
  const ModificationsDB* db = ModificationsDB::getInstance();
  TEST_FALSE(db->hasDefinedModification("TestFXML:Fresh"))
  FeatureMap map;
  map.ensureUniqueId();
  ProteinIdentification prot;
  prot.setIdentifier("run4b_fresh");
  prot.setDateTime(DateTime::now());
  ProteinIdentification::SearchParameters sp;
  sp.setMetaValue(Constants::UserParam::MODIFICATION_DEFINITIONS, freshRecord4b("TestFXML:Fresh", 'K', "C2H2O"));
  prot.setSearchParameters(sp);
  map.getProteinIdentifications().push_back(prot);
  Feature f;
  f.setRT(100.0);
  f.setMZ(500.0);
  f.setIntensity(1000.0);
  f.ensureUniqueId();
  PeptideIdentification pep;
  pep.setIdentifier("run4b_fresh");
  PeptideHit hit;
  hit.setSequence(AASequence::fromString("PEPTKIDE"));
  pep.insertHit(hit);
  f.getPeptideIdentifications().push_back(pep);
  map.push_back(f);

  std::string tmp_filename;
  NEW_TMP_FILE(tmp_filename)
  FeatureXMLFile().store(tmp_filename, map);
  TEST_FALSE(db->hasDefinedModification("TestFXML:Fresh")) // storing registers nothing
  // a hit using the not-yet-registered name, as a file from another process would carry it
  TEST_TRUE(replaceInFile4b(tmp_filename, "sequence=\"PEPTKIDE\"", "sequence=\"PEPTK(TestFXML:Fresh)IDE\""))

  FeatureMap in;
  FeatureXMLFile().load(tmp_filename, in);
  TEST_TRUE(db->hasDefinedModification("TestFXML:Fresh"))
  if (in.size() == 1 && !in[0].getPeptideIdentifications().empty() && !in[0].getPeptideIdentifications()[0].getHits().empty())
  {
    TEST_EQUAL(in[0].getPeptideIdentifications()[0].getHits()[0].getSequence().toString(), "PEPTK(TestFXML:Fresh)IDE")
  }
}
END_SECTION

START_SECTION([EXTRA] store/load - every peptide identification needs its protein identification run)
{
  const std::string message = "Peptide identification has no matching protein run: 'other'. Every peptide identification "
                              "needs the protein identification run (search run) with its identifier, which may have no protein hits.";
  FeatureMap map;
  ProteinIdentification run; // no protein hits, e.g. a de novo or peptidomics search
  run.setIdentifier("search");
  run.setDateTime(DateTime::now());
  map.setProteinIdentifications({run});
  Feature feature;
  feature.setRT(100.0);
  feature.setMZ(500.0);
  PeptideIdentification peptide;
  peptide.setIdentifier("search");
  PeptideHit hit;
  hit.setSequence(AASequence::fromString("PEPTIDE"));
  peptide.insertHit(hit);
  feature.getPeptideIdentifications().push_back(peptide);
  map.push_back(feature);
  map.getUnassignedPeptideIdentifications().push_back(peptide);
  map.ensureUniqueId();
  map[0].setUniqueId(1);

  // not omitted: storing fails before the file is opened
  for (int assigned = 0; assigned < 2; ++assigned)
  {
    FeatureMap bad = map;
    (assigned ? bad[0].getPeptideIdentifications() : bad.getUnassignedPeptideIdentifications())[0].setIdentifier("other");
    std::string bad_file;
    NEW_TMP_FILE_EXT(bad_file, ".featureXML")
    TEST_EXCEPTION_WITH_MESSAGE(Exception::InvalidParameter, FeatureXMLFile().store(bad_file, bad), message)
    TEST_FALSE(File::exists(bad_file))
  }

  // a protein that is no protein hit of the run cannot be referenced (it was written as "PH_0", i.e. another protein)
  {
    FeatureMap bad = map;
    bad.getUnassignedPeptideIdentifications()[0].getHits()[0].addPeptideEvidence(PeptideEvidence("PROT_X", 0, 6, '-', '-'));
    std::string bad_file;
    NEW_TMP_FILE_EXT(bad_file, ".featureXML")
    TEST_EXCEPTION(Exception::ElementNotFound, FeatureXMLFile().store(bad_file, bad))
    TEST_FALSE(File::exists(bad_file))
  }

  // a file whose peptide identification references an unknown identification run cannot be loaded
  std::string file;
  NEW_TMP_FILE_EXT(file, ".featureXML")
  FeatureXMLFile().store(file, map);
  FeatureMap in;
  FeatureXMLFile().load(file, in);
  TEST_EQUAL(in.getUnassignedPeptideIdentifications().size(), 1)
  TEST_EQUAL(in.getUnassignedPeptideIdentifications()[0].getIdentifier(), in.getProteinIdentifications()[0].getIdentifier())
  std::string content;
  {
    std::ifstream is(file);
    content.assign(std::istreambuf_iterator<char>(is), std::istreambuf_iterator<char>());
  }
  const std::string ref = "identification_run_ref=\"PI_0\"";
  const Size pos = content.rfind(ref); // the unassigned peptide identification
  TEST_NOT_EQUAL(pos, std::string::npos)
  content.replace(pos, ref.size(), "identification_run_ref=\"PI_7\"");
  // (not a NEW_TMP_FILE: it does not validate against the schema, which is the point)
  const std::string dangling = SystemSettings::getTempDirectory() + "/" + File::getUniqueName() + ".featureXML";
  {
    std::ofstream os(dangling);
    os << content;
  }
  TEST_EXCEPTION(Exception::ParseError, FeatureXMLFile().load(dangling, in))
  File::remove(dangling);

  // a peptide hit may only reference the protein hits of its run (a reference to another run's protein, as written
  // for unknown accessions by former versions, cannot be loaded)
  {
    FeatureMap two_runs = map;
    ProteinIdentification other;
    other.setIdentifier("other");
    other.setDateTime(DateTime::now());
    other.insertHit(ProteinHit(0.0, 1, "PROT_B", ""));
    two_runs.getProteinIdentifications()[0].insertHit(ProteinHit(0.0, 1, "PROT_A", ""));
    two_runs.getProteinIdentifications().push_back(other);
    two_runs.getUnassignedPeptideIdentifications()[0].getHits()[0].addPeptideEvidence(PeptideEvidence("PROT_A", 0, 6, '-', '-'));
    std::string two_runs_file;
    NEW_TMP_FILE_EXT(two_runs_file, ".featureXML")
    FeatureXMLFile().store(two_runs_file, two_runs);
    FeatureMap two_runs_in;
    FeatureXMLFile().load(two_runs_file, two_runs_in);
    TEST_EQUAL(two_runs_in.getUnassignedPeptideIdentifications()[0].getHits()[0].getPeptideEvidences()[0].getProteinAccession(), "PROT_A")
    std::string text;
    {
      std::ifstream is(two_runs_file);
      text.assign(std::istreambuf_iterator<char>(is), std::istreambuf_iterator<char>());
    }
    const Size ref_pos = text.find("protein_refs=\"PH_0\""); // PROT_A of the first run
    TEST_NOT_EQUAL(ref_pos, std::string::npos)
    text.replace(ref_pos, std::string("protein_refs=\"PH_0\"").size(), "protein_refs=\"PH_1\""); // PROT_B of the other run
    const std::string cross_run = SystemSettings::getTempDirectory() + "/" + File::getUniqueName() + ".featureXML";
    {
      std::ofstream os(cross_run);
      os << text;
    }
    TEST_EXCEPTION(Exception::ParseError, FeatureXMLFile().load(cross_run, two_runs_in))
    File::remove(cross_run);
  }

  // the protein hits of runs "A" and "A_B" are distinct, also for accessions "B_C" and "C" (both pairs were looked
  // up as "A_B_C" when writing, so a peptide hit referenced the protein of the other run)
  {
    FeatureMap runs = map;
    runs.getUnassignedPeptideIdentifications().clear();
    for (const auto& [identifier, accession] : std::vector<std::pair<std::string, std::string>>{{"A", "B_C"}, {"A_B", "C"}})
    {
      ProteinIdentification protein_run;
      protein_run.setIdentifier(identifier);
      protein_run.setDateTime(DateTime::now());
      protein_run.insertHit(ProteinHit(0.0, 1, accession, ""));
      runs.getProteinIdentifications().push_back(protein_run);
      PeptideIdentification run_peptide = peptide;
      run_peptide.setIdentifier(identifier);
      run_peptide.getHits()[0].addPeptideEvidence(PeptideEvidence(accession, 0, 6, '-', '-'));
      runs.getUnassignedPeptideIdentifications().push_back(run_peptide);
    }
    std::string runs_file;
    NEW_TMP_FILE_EXT(runs_file, ".featureXML")
    FeatureXMLFile().store(runs_file, runs);
    FeatureMap runs_in;
    FeatureXMLFile().load(runs_file, runs_in);
    ABORT_IF(runs_in.getUnassignedPeptideIdentifications().size() != 2 || runs_in.getProteinIdentifications().size() != 3)
    for (Size i = 0; i < 2; ++i) // (run identifiers are made unique on load)
    {
      const PeptideIdentification& run_peptide = runs_in.getUnassignedPeptideIdentifications()[i];
      const ProteinIdentification& protein_run = runs_in.getProteinIdentifications()[i + 1];
      TEST_EQUAL(run_peptide.getIdentifier(), protein_run.getIdentifier())
      TEST_EQUAL(run_peptide.getHits()[0].getPeptideEvidences()[0].getProteinAccession(), protein_run.getHits()[0].getAccession())
    }
    TEST_EQUAL(runs_in.getProteinIdentifications()[1].getHits()[0].getAccession(), "B_C")
    TEST_EQUAL(runs_in.getProteinIdentifications()[2].getHits()[0].getAccession(), "C")
  }
}
END_SECTION

START_SECTION([EXTRA] store/load - non-ASCII text is written as character references and read back unchanged)
{
  // the document declares encoding="ISO-8859-1", so UTF-8 text must not be written as raw bytes
  const std::string na = utf8NonAscii(u8"\u8c31 \u00f6\u00e9");
  FeatureMap map;
  map.setIdentifier("/data/" + na + ".mzML");
  map.setMetaValue("map_key", "value " + na + " & <x>");
  DataProcessing dp;
  dp.getSoftware().setName("Software " + na);
  dp.getSoftware().setVersion("1.0 " + na);
  dp.setCompletionTime(DateTime::now());
  dp.setMetaValue("dp_key", na);
  map.getDataProcessing().push_back(dp);

  ProteinIdentification prot;
  prot.setIdentifier("run_na");
  prot.setDateTime(DateTime::now());
  prot.setSearchEngine("Engine " + na);
  prot.setSearchEngineVersion("v " + na);
  prot.setScoreType("score " + na);
  ProteinIdentification::SearchParameters sp;
  sp.db = "/db/" + na + ".fasta";
  sp.db_version = "db " + na;
  sp.taxonomy = "tax " + na;
  sp.charges = "+1 " + na;
  prot.setSearchParameters(sp);
  ProteinHit ph;
  ph.setAccession("ACC_" + na);
  ph.setScore(1.0);
  ph.setMetaValue("hit_key", na);
  prot.insertHit(ph);
  map.getProteinIdentifications().push_back(prot);

  Feature f;
  f.setRT(100.0);
  f.setMZ(500.0);
  f.setIntensity(1000.0);
  f.ensureUniqueId();
  f.setMetaValue("feature_key", "text " + na);
  PeptideIdentification pep;
  pep.setIdentifier("run_na");
  pep.setScoreType("pep score " + na);
  pep.setMetaValue("spectrum_reference", "spec=" + na);
  PeptideHit hit;
  hit.setSequence(AASequence::fromString("PEPTIDE"));
  PeptideEvidence pe;
  pe.setProteinAccession("ACC_" + na);
  hit.addPeptideEvidence(pe);
  hit.setMetaValue("pephit_key", na);
  pep.insertHit(hit);
  f.getPeptideIdentifications().push_back(pep);
  map.push_back(f);

  std::string tmp_filename;
  NEW_TMP_FILE(tmp_filename)
  FeatureXMLFile().store(tmp_filename, map);

  const std::string content = slurp4b(tmp_filename);
  bool ascii_only = true;
  for (char c : content)
  {
    if (static_cast<unsigned char>(c) >= 0x80) ascii_only = false;
  }
  TEST_EQUAL(ascii_only, true)
  TEST_EQUAL(content.find("&#") != std::string::npos, true)

  FeatureMap in;
  FeatureXMLFile().load(tmp_filename, in);
  TEST_STRING_EQUAL(in.getIdentifier(), "/data/" + na + ".mzML")
  TEST_STRING_EQUAL(in.getMetaValue("map_key").toString(), "value " + na + " & <x>")
  ABORT_IF(in.getDataProcessing().size() != 1)
  TEST_STRING_EQUAL(in.getDataProcessing()[0].getSoftware().getName(), "Software " + na)
  TEST_STRING_EQUAL(in.getDataProcessing()[0].getSoftware().getVersion(), "1.0 " + na)
  TEST_STRING_EQUAL(in.getDataProcessing()[0].getMetaValue("dp_key").toString(), na)
  ABORT_IF(in.getProteinIdentifications().size() != 1)
  const ProteinIdentification& prot_in = in.getProteinIdentifications()[0];
  TEST_STRING_EQUAL(prot_in.getSearchEngine(), "Engine " + na)
  TEST_STRING_EQUAL(prot_in.getSearchEngineVersion(), "v " + na)
  TEST_STRING_EQUAL(prot_in.getScoreType(), "score " + na)
  TEST_STRING_EQUAL(prot_in.getSearchParameters().db, "/db/" + na + ".fasta")
  TEST_STRING_EQUAL(prot_in.getSearchParameters().db_version, "db " + na)
  TEST_STRING_EQUAL(prot_in.getSearchParameters().taxonomy, "tax " + na)
  TEST_STRING_EQUAL(prot_in.getSearchParameters().charges, "+1 " + na)
  ABORT_IF(prot_in.getHits().size() != 1)
  TEST_STRING_EQUAL(prot_in.getHits()[0].getAccession(), "ACC_" + na)
  TEST_STRING_EQUAL(prot_in.getHits()[0].getMetaValue("hit_key").toString(), na)
  ABORT_IF(in.size() != 1)
  TEST_STRING_EQUAL(in[0].getMetaValue("feature_key").toString(), "text " + na)
  ABORT_IF(in[0].getPeptideIdentifications().size() != 1)
  const PeptideIdentification& pep_in = in[0].getPeptideIdentifications()[0];
  TEST_STRING_EQUAL(pep_in.getScoreType(), "pep score " + na)
  TEST_STRING_EQUAL(pep_in.getMetaValue("spectrum_reference").toString(), "spec=" + na)
  ABORT_IF(pep_in.getHits().size() != 1)
  TEST_STRING_EQUAL(pep_in.getHits()[0].getMetaValue("pephit_key").toString(), na)
  ABORT_IF(pep_in.getHits()[0].getPeptideEvidences().size() != 1)
  TEST_STRING_EQUAL(pep_in.getHits()[0].getPeptideEvidences()[0].getProteinAccession(), "ACC_" + na)
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
/// check the temporary files written above against their XML schema (types without a validator are skipped)
VALIDATE_TMP_FILES

START_SECTION([EXTRA] native identifications of a map without legacy ones are written as legacy identifications)
{
  using ID = IdentificationData;
  FeatureMap map;
  auto& run = map.getIdentificationData().addRun("search");
  ID::ScoreDefinition pep;
  pep.name = "Posterior Error Probability";
  pep.higher_better = false;
  run.setPrimaryScore(run.addScore(pep));
  ID::Observation observation;
  observation.data_id = "scan=7";
  observation.rt = 12.5;
  observation.mz = 400.25;
  const auto query = run.addIdentification(run.addSource({}), observation);
  ID::MatchData match;
  match.representation = "PEPTIDE";
  match.charge = 2;
  const auto id = run.addMatch(query, match, {0.01});
  Feature feature;
  feature.setRT(12.5);
  feature.setMZ(400.25);
  feature.setUniqueId(5);
  feature.addIDQuery({run.getUuid(), query});
  feature.addIDMatch({run.getUuid(), id});
  map.push_back(feature);
  map.setUniqueId(3);
  std::string file;
  NEW_TMP_FILE(file)
  FeatureXMLFile().store(file, map);
  FeatureMap loaded;
  FeatureXMLFile().load(file, loaded);
  TEST_EQUAL(loaded.getProteinIdentifications().size(), 1)
  ABORT_IF(loaded.size() != 1 || loaded[0].getPeptideIdentifications().size() != 1)
  const auto& legacy = loaded[0].getPeptideIdentifications()[0];
  TEST_EQUAL(legacy.getScoreType(), "Posterior Error Probability")
  TEST_EQUAL(legacy.getSpectrumReference(), "scan=7")
  ABORT_IF(legacy.getHits().size() != 1)
  TEST_EQUAL(legacy.getHits()[0].getSequence().toString(), "PEPTIDE")
  TEST_REAL_SIMILAR(legacy.getHits()[0].getScore(), 0.01)
  // The map to store is not changed.
  TEST_EQUAL(map[0].getPeptideIdentifications().size(), 0)
  TEST_EQUAL(map.getIdentificationData().getRuns().size(), 1)

  // A map with legacy identifications and identification data is rejected before the file is opened: one of them may
  // be stale (here the legacy score). Protein or unassigned peptide identifications count as legacy identifications.
  loaded[0].getPeptideIdentifications()[0].getHits()[0].setScore(0.5);
  for (int part = 0; part < 3; ++part)
  {
    FeatureMap mixed = loaded;
    mixed.getIdentificationData() = map.getIdentificationData();
    if (part > 0) mixed[0].getPeptideIdentifications().clear();
    if (part == 2) mixed.getUnassignedPeptideIdentifications().push_back(loaded[0].getPeptideIdentifications()[0]);
    std::string mixed_file;
    NEW_TMP_FILE(mixed_file)
    TEST_EXCEPTION(Exception::InvalidParameter, FeatureXMLFile().store(mixed_file, mixed))
    TEST_FALSE(File::exists(mixed_file))
  }
  // A map with legacy identifications only is written as it is.
  FeatureXMLFile().store(file, loaded);
  FeatureMap again;
  FeatureXMLFile().load(file, again);
  TEST_REAL_SIMILAR(again[0].getPeptideIdentifications()[0].getHits()[0].getScore(), 0.5)
}
END_SECTION

START_SECTION([EXTRA] load - an empty file list ('spectra_data') is not stored)
{
  // older versions wrote one for runs without files
  FeatureMap map;
  ProteinIdentification run;
  run.setIdentifier("run");
  run.setMetaValue("spectra_data", StringList());
  run.setMetaValue("spectra_data_raw", StringList());
  map.getProteinIdentifications().push_back(run);
  std::string file;
  NEW_TMP_FILE_EXT(file, ".featureXML")
  FeatureXMLFile().store(file, map);
  FeatureMap loaded;
  FeatureXMLFile().load(file, loaded);
  TEST_EQUAL(loaded.getProteinIdentifications().size(), 1)
  TEST_EQUAL(loaded.getProteinIdentifications()[0].metaValueExists("spectra_data"), false)
  TEST_EQUAL(loaded.getProteinIdentifications()[0].metaValueExists("spectra_data_raw"), false)
}
END_SECTION

START_SECTION([EXTRA] load - a meta value name with non-ASCII characters is reported with the file)
{
  // Meta value names have to be ASCII, but a document can have another one (e.g. written before that rule): the
  // stored ASCII name is replaced by "Intensitaet" with an umlaut, as a character reference
  FeatureMap map;
  Feature feature;
  feature.setMetaValue("ascii_name", 1.5);
  map.push_back(feature);
  std::string stored;
  NEW_TMP_FILE(stored)
  FeatureXMLFile().store(stored, map);
  std::string document = slurp4b(stored);
  TEST_EQUAL(document.find("name=\"ascii_name\"") != std::string::npos, true)
  StringUtils::substitute(document, "name=\"ascii_name\"", "name=\"Intensit&#228;t\"");
  std::string filename;
  NEW_TMP_FILE(filename)
  {
    std::ofstream os(filename);
    os << document;
  }
  FeatureMap loaded;
  TEST_EXCEPTION_WITH_MESSAGE(Exception::ParseError, FeatureXMLFile().load(filename, loaded),
                              "the value 'Intensit\xC3\xA4t' was used but is not valid; Meta value names must not contain non-ASCII characters! in: " + filename)
}
END_SECTION

START_SECTION([EXTRA] load - the width is taken from FWHM without changing or rejecting the meta value)
{
  // FWHM values that a float cannot represent, or that are no number at all; on a feature and on its subordinate
  FeatureMap map;
  for (const DataValue& fwhm : {DataValue(0.1), DataValue("n/a")})
  {
    Feature sub;
    sub.setUniqueId(map.size() + 101);
    sub.setMetaValue("FWHM", fwhm);
    Feature top;
    top.setUniqueId(map.size() + 1);
    top.setMetaValue("FWHM", fwhm);
    top.getSubordinates().push_back(sub);
    map.push_back(top);
  }

  std::string tmp;
  NEW_TMP_FILE(tmp)
  FeatureXMLFile().store(tmp, map);
  FeatureMap loaded;
  FeatureXMLFile().load(tmp, loaded);
  TEST_EQUAL(loaded.size(), 2)
  ABORT_IF(loaded.size() != 2 || loaded[0].getSubordinates().size() != 1 || loaded[1].getSubordinates().size() != 1)
  for (const Feature& numeric : {loaded[0], loaded[0].getSubordinates()[0]})
  {
    TEST_REAL_SIMILAR(numeric.getWidth(), 0.1)
    TEST_TRUE((double)numeric.getMetaValue("FWHM") == 0.1) // exact, not rounded to float (DataValue::operator== is tolerant)
  }
  for (const Feature& text : {loaded[1], loaded[1].getSubordinates()[0]})
  {
    TEST_REAL_SIMILAR(text.getWidth(), 0.0)
    TEST_EQUAL(text.getMetaValue("FWHM"), "n/a")
  }
}
END_SECTION

END_TEST
