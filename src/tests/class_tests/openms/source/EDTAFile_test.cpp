// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
// 
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow $
// $Authors: Chris Bielow $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

///////////////////////////
#include <OpenMS/FORMAT/EDTAFile.h>
///////////////////////////

#include <OpenMS/KERNEL/FeatureMap.h>
#include <OpenMS/KERNEL/ConsensusMap.h>
#include <OpenMS/KERNEL/MSSpectrum.h>
#include <OpenMS/FORMAT/FeatureXMLFile.h>

#include <fstream>

using namespace OpenMS;
using namespace std;

START_TEST(EDTAFile, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

EDTAFile* ptr = nullptr;
EDTAFile* null_ptr = nullptr;
START_SECTION(EDTAFile())
{
	ptr = new EDTAFile();
	TEST_NOT_EQUAL(ptr, null_ptr)
}
END_SECTION

START_SECTION(virtual ~EDTAFile())
{
	delete ptr;
}
END_SECTION


START_SECTION(void load(const std::string &filename, ConsensusMap &consensus_map))
{
  EDTAFile f;
  ConsensusMap fm;
  f.load(OPENMS_GET_TEST_DATA_PATH("EDTAFile_test_1.edta"), fm);
  TEST_EQUAL(fm.size(),2)
  ABORT_IF(fm.size()!=2)
  TEST_EQUAL(fm[0].getRT(), 321)
  TEST_EQUAL(fm[0].getMZ(), 405.233)
  TEST_EQUAL(fm[0].getIntensity(), 24543534)
  TEST_EQUAL(fm[0].getCharge(), 2)
  TEST_EQUAL(StringUtils::toStr(fm[0].getMetaValue("mymeta")),std::string("lala"))
  TEST_EQUAL(fm[1].getRT(), 322)
  TEST_EQUAL(fm[1].getMZ(), 406.207)
  TEST_EQUAL(fm[1].getIntensity(), 4343344)
  TEST_EQUAL(fm[1].getCharge(), 3)
  TEST_EQUAL(StringUtils::toStr(fm[1].getMetaValue("mymeta")),std::string("blubb"))

  
  f.load(OPENMS_GET_TEST_DATA_PATH("EDTAFile_test_3.edta"), fm);
  TEST_EQUAL(fm.size(),3)

  TEST_EXCEPTION(Exception::ParseError, f.load(OPENMS_GET_TEST_DATA_PATH("EDTAFile_test_2.edta"), fm));
  
  TEST_EXCEPTION(Exception::FileNotFound, f.load(OPENMS_GET_TEST_DATA_PATH("EDTAFile_test_3_doesnotexist.edta"), fm));
      
}
END_SECTION

START_SECTION([EXTRA] load: a column header with non-ASCII characters is reported with the file)
{
  // the headers of the additional columns become meta value names, which have to be ASCII ("Intensitaet" with an umlaut)
  std::string filename;
  NEW_TMP_FILE(filename)
  {
    std::ofstream os(filename, std::ios::binary); // the same line ends on every platform
    os << "RT m/z Intensity charge Intensit\xC3\xA4t\n"
       << "321 405.233 24543534 2 5\n";
  }
  ConsensusMap map;
  TEST_EXCEPTION_WITH_MESSAGE(Exception::ParseError, EDTAFile().load(filename, map),
                              "the value 'Intensit\xC3\xA4t' was used but is not valid; Meta value names must not contain non-ASCII characters! in: " + filename)
}
END_SECTION

START_SECTION((void store(const std::string& filename, const ConsensusMap& map) const))
{
  EDTAFile f;
  ConsensusMap cm;
  f.load(OPENMS_GET_TEST_DATA_PATH("EDTAFile_test_4.edta"), cm);
  
  std::string outfile;
  NEW_TMP_FILE(outfile)
  f.store(outfile, cm);

  ConsensusMap cm2;
  f.load(outfile, cm2);

  TEST_EQUAL(cm.size(),cm2.size())
  ABORT_IF(cm.size()!=cm2.size())
  for (Size i=0; i< cm.size(); ++i)
  {
    TEST_REAL_SIMILAR(cm[i].getRT(), cm2[i].getRT())
    TEST_REAL_SIMILAR(cm[i].getMZ(), cm2[i].getMZ())
    TEST_REAL_SIMILAR(cm[i].getIntensity(), cm2[i].getIntensity())
    TEST_EQUAL(cm[i].getCharge(), cm2[i].getCharge())
    TEST_EQUAL(cm[i].getFeatures().size(), cm2[i].getFeatures().size())
    // cannot test for metavalues, since they are not written to EDTA (yet)
  }

  // a sub-feature keeps its map index, even if the maps before it have none
  ConsensusMap gap;
  ConsensusFeature cf;
  cf.setRT(100.0);
  cf.setMZ(500.0);
  cf.setIntensity(1000.0f);
  Feature sub;
  sub.setRT(101.0);
  sub.setMZ(500.5);
  sub.setIntensity(400.0f);
  sub.setUniqueId(1);
  cf.insert(1, sub); // map 1 only, nothing from map 0
  gap.push_back(cf);
  ConsensusFeature cf2;
  cf2.setRT(200.0);
  cf2.setMZ(600.0);
  cf2.setIntensity(1000.0f);
  sub.setRT(201.0);
  cf2.insert(0, sub);
  sub.setRT(202.0);
  cf2.insert(2, sub); // maps 0 and 2, nothing from map 1
  gap.push_back(cf2);
  std::string gap_file;
  NEW_TMP_FILE(gap_file)
  f.store(gap_file, gap);
  ConsensusMap gap2;
  f.load(gap_file, gap2);
  ABORT_IF(gap2.size() != 2 || gap2[0].getFeatures().size() != 1 || gap2[1].getFeatures().size() != 2)
  TEST_EQUAL(gap2[0].getFeatures().begin()->getMapIndex(), 1)
  TEST_REAL_SIMILAR(gap2[0].getFeatures().begin()->getRT(), 101.0)
  TEST_EQUAL(gap2[1].getFeatures().begin()->getMapIndex(), 0)
  TEST_REAL_SIMILAR(gap2[1].getFeatures().begin()->getRT(), 201.0)
  TEST_EQUAL(gap2[1].getFeatures().rbegin()->getMapIndex(), 2)
  TEST_REAL_SIMILAR(gap2[1].getFeatures().rbegin()->getRT(), 202.0)
}
END_SECTION

 START_SECTION((void store(const std::string& filename, const FeatureMap& map) const))
{
  FeatureMap fm;
  FeatureXMLFile().load(OPENMS_GET_TEST_DATA_PATH("EDTAFile_test_out_1.featureXML"), fm);

  EDTAFile f;

  std::string outfile;
  NEW_TMP_FILE(outfile)

  f.store(outfile, fm);

  ConsensusMap cm;
  f.load(outfile, cm);


  TEST_EQUAL(fm.size(), cm.size());
  ABORT_IF(fm.size() != cm.size());
  for (Size i=0; i< fm.size(); ++i)
  {
    TEST_REAL_SIMILAR(fm[i].getRT(), cm[i].getRT())
    TEST_REAL_SIMILAR(fm[i].getMZ(), cm[i].getMZ())
    TEST_REAL_SIMILAR(fm[i].getIntensity(), cm[i].getIntensity())
  }

}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
END_TEST



