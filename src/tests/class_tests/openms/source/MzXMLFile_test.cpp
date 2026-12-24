// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Marc Sturm, Chris Bielow $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/TestFileValidation.h>
#include <OpenMS/test_config.h>

///////////////////////////

#include <OpenMS/FORMAT/MzXMLFile.h>
#include <OpenMS/FORMAT/FileTypes.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/KERNEL/StandardTypes.h>
#include <OpenMS/SYSTEM/PathUtils.h>

#include <algorithm>
#include <fstream>
#include <iterator>

using namespace OpenMS;
using namespace std;

DRange<1> makeRange(double a, double b)
{
  DPosition<1> pa(a), pb(b);
  return DRange<1>(pa, pb);
}

class TICConsumer : 
    public Interfaces::IMSDataConsumer
{

    typedef PeakMap MapType;
    typedef MapType::SpectrumType SpectrumType;
    typedef MapType::ChromatogramType ChromatogramType;

public:
  double TIC;
  int nr_spectra;
  long int nr_peaks;

  // Create new consumer, set TIC to zero
  TICConsumer() :
    TIC(0.0),
    nr_spectra(0.0),
    nr_peaks(0)
    {}

  void consumeSpectrum(SpectrumType & s) override
  {
    for (Size i = 0; i < s.size(); i++) 
    { 
      TIC += s[i].getIntensity(); 
    }
    nr_peaks += s.size();
    nr_spectra++;
  }

  void consumeChromatogram(ChromatogramType& /* c */) override {}
  void setExpectedSize(Size /* expectedSpectra */, Size /* expectedChromatograms */) override {}
  void setExperimentalSettings(const ExperimentalSettings& /* exp */) override {}
};

///////////////////////////

START_TEST(MzXMLFile, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

MzXMLFile* ptr = nullptr;
MzXMLFile* nullPointer = nullptr;

START_SECTION((MzXMLFile()))
{
  ptr = new MzXMLFile;
  TEST_NOT_EQUAL(ptr, nullPointer)
}
END_SECTION

START_SECTION((~MzXMLFile()))
{
  delete ptr;
}
END_SECTION

START_SECTION(const PeakFileOptions& getOptions() const)
{
  MzXMLFile file;
  TEST_EQUAL(file.getOptions().hasMSLevels(),false)
}
END_SECTION

START_SECTION(PeakFileOptions& getOptions())
{
  MzXMLFile file;
  file.getOptions().addMSLevel(1);
  TEST_EQUAL(file.getOptions().hasMSLevels(),true);
}
END_SECTION

START_SECTION((template<typename MapType> void load(const std::string& filename, MapType& map) ))
{
  TOLERANCE_ABSOLUTE(0.01)

    MzXMLFile file;

  //exception
  PeakMap e;
  TEST_EXCEPTION( Exception::FileNotFound , file.load("dummy/dummy.mzXML",e) )

    //real test
    file.load(OPENMS_GET_TEST_DATA_PATH("MzXMLFile_1.mzXML"),e);

  //test DocumentIdentifier addition
  TEST_STRING_EQUAL(e.getLoadedFilePath(), OPENMS_GET_TEST_DATA_PATH("MzXMLFile_1.mzXML"));
  TEST_STRING_EQUAL(FileTypes::typeToName(e.getLoadedFileType()),"mzXML");

  //---------------------------------------------------------------------------
  // actual peak data
  // 60 : (120,100)
  // 120: (110,100) (120,200) (130,100)
  // 180: (100,100) (110,200) (120,300) (130,200) (140,100)
  //---------------------------------------------------------------------------
  TEST_EQUAL(e.size(), 4)
    TEST_EQUAL(e[0].getMSLevel(), 1)
    TEST_EQUAL(e[1].getMSLevel(), 1)
    TEST_EQUAL(e[2].getMSLevel(), 1)
    TEST_EQUAL(e[3].getMSLevel(), 2)
    TEST_EQUAL(e[0].size(), 1)
    TEST_EQUAL(e[1].size(), 3)
    TEST_EQUAL(e[2].size(), 5)
    TEST_EQUAL(e[3].size(), 5)
    TEST_STRING_EQUAL(e[0].getNativeID(),"scan=10")
    TEST_STRING_EQUAL(e[1].getNativeID(),"scan=11")
    TEST_STRING_EQUAL(e[2].getNativeID(),"scan=12")
    TEST_STRING_EQUAL(e[3].getNativeID(),"scan=13")

    TEST_REAL_SIMILAR(e[0][0].getPosition()[0], 120)
    TEST_REAL_SIMILAR(e[0][0].getIntensity(), 100)
    TEST_REAL_SIMILAR(e[1][0].getPosition()[0], 110)
    TEST_REAL_SIMILAR(e[1][0].getIntensity(), 100)
    TEST_REAL_SIMILAR(e[1][1].getPosition()[0], 120)
    TEST_REAL_SIMILAR(e[1][1].getIntensity(), 200)
    TEST_REAL_SIMILAR(e[1][2].getPosition()[0], 130)
    TEST_REAL_SIMILAR(e[1][2].getIntensity(), 100)
    TEST_REAL_SIMILAR(e[2][0].getPosition()[0], 100)
    TEST_REAL_SIMILAR(e[2][0].getIntensity(), 100)
    TEST_REAL_SIMILAR(e[2][1].getPosition()[0], 110)
    TEST_REAL_SIMILAR(e[2][1].getIntensity(), 200)
    TEST_REAL_SIMILAR(e[2][2].getPosition()[0], 120)
    TEST_REAL_SIMILAR(e[2][2].getIntensity(), 300)
    TEST_REAL_SIMILAR(e[2][3].getPosition()[0], 130)
    TEST_REAL_SIMILAR(e[2][3].getIntensity(), 200)
    TEST_REAL_SIMILAR(e[2][4].getPosition()[0], 140)
    TEST_REAL_SIMILAR(e[2][4].getIntensity(), 100)

    TEST_EQUAL(e[0].getMetaValue("URL1"), "www.open-ms.de")
    TEST_EQUAL(e[0].getMetaValue("URL2"), "www.uni-tuebingen.de")
    TEST_EQUAL(e[0].getComment(), "Scan Comment")

    //---------------------------------------------------------------------------
    // source file
    //---------------------------------------------------------------------------
    TEST_EQUAL(e.getSourceFiles().size(),2)
    TEST_STRING_EQUAL(e.getSourceFiles()[0].getNameOfFile(), "File_test_1.raw");
  TEST_STRING_EQUAL(e.getSourceFiles()[0].getPathToFile(), "");
  TEST_STRING_EQUAL(e.getSourceFiles()[0].getFileType(), "RAWData");
  TEST_STRING_EQUAL(e.getSourceFiles()[0].getChecksum(), "2fd4e1c67a2d28fced849ee1bb76e7391b93eb12");
  TEST_EQUAL(e.getSourceFiles()[0].getChecksumType(),SourceFile::ChecksumType::SHA1)
    TEST_STRING_EQUAL(e.getSourceFiles()[1].getNameOfFile(), "File_test_2.raw");
  TEST_STRING_EQUAL(e.getSourceFiles()[1].getPathToFile(), "");
  TEST_STRING_EQUAL(e.getSourceFiles()[1].getFileType(), "processedData");
  TEST_STRING_EQUAL(e.getSourceFiles()[1].getChecksum(), "2fd4e1c67a2d28fced849ee1bb76e7391b93eb13");
  TEST_EQUAL(e.getSourceFiles()[1].getChecksumType(),SourceFile::ChecksumType::SHA1)

    //---------------------------------------------------------------------------
    // data processing (assigned to each spectrum)
    //---------------------------------------------------------------------------
    for (Size i=0; i<e.size(); ++i)
    {
      TEST_EQUAL(e[i].getDataProcessing().size(),2)

        TEST_EQUAL(e[i].getDataProcessing()[0]->getSoftware().getName(), "MS-X");
      TEST_EQUAL(e[i].getDataProcessing()[0]->getSoftware().getVersion(), "1.0");
      TEST_STRING_EQUAL(e[i].getDataProcessing()[0]->getMetaValue("#type").toString(), "conversion");
      TEST_STRING_EQUAL(e[i].getDataProcessing()[0]->getMetaValue("processing 1").toString(), "done 1");
      TEST_STRING_EQUAL(e[i].getDataProcessing()[0]->getMetaValue("processing 2").toString(), "done 2");
      TEST_EQUAL(e[i].getDataProcessing()[0]->getCompletionTime().get(), "2001-02-03 04:05:06");
      TEST_EQUAL(e[i].getDataProcessing()[0]->getProcessingActions().size(),0)

        TEST_EQUAL(e[i].getDataProcessing()[1]->getSoftware().getName(), "MS-Y");
      TEST_EQUAL(e[i].getDataProcessing()[1]->getSoftware().getVersion(), "1.1");
      TEST_STRING_EQUAL(e[i].getDataProcessing()[1]->getMetaValue("#type").toString(), "processing");
      TEST_REAL_SIMILAR((double)(e[i].getDataProcessing()[1]->getMetaValue("#intensity_cutoff")), 3.4);
      TEST_STRING_EQUAL(e[i].getDataProcessing()[1]->getMetaValue("processing 3").toString(), "done 3");
      TEST_EQUAL(e[i].getDataProcessing()[1]->getCompletionTime().get(), "0000-00-00 00:00:00");
      TEST_EQUAL(e[i].getDataProcessing()[1]->getProcessingActions().size(),3)
        TEST_EQUAL(e[i].getDataProcessing()[1]->getProcessingActions().count(DataProcessing::DEISOTOPING),1)
        TEST_EQUAL(e[i].getDataProcessing()[1]->getProcessingActions().count(DataProcessing::CHARGE_DECONVOLUTION),1)
        TEST_EQUAL(e[i].getDataProcessing()[1]->getProcessingActions().count(DataProcessing::PEAK_PICKING),1)
    }

  //---------------------------------------------------------------------------
  // instrument
  //---------------------------------------------------------------------------
  const Instrument& inst = e.getInstrument();
  TEST_EQUAL(inst.getVendor(), "MS-Vendor")
    TEST_EQUAL(inst.getModel(), "MS 1")
    TEST_EQUAL(inst.getMetaValue("URL1"), "www.open-ms.de")
    TEST_EQUAL(inst.getMetaValue("URL2"), "www.uni-tuebingen.de")
    TEST_EQUAL(inst.getMetaValue("#comment"), "Instrument Comment")
    TEST_EQUAL(inst.getName(), "")
    TEST_EQUAL(inst.getCustomizations(), "")
    TEST_EQUAL(inst.getIonSources().size(),1)
    TEST_EQUAL(inst.getIonSources()[0].getIonizationMethod(), IonSource::IonizationMethod::ESI)
    TEST_EQUAL(inst.getIonSources()[0].getInletType(), IonSource::InletType::INLETNULL)
    TEST_EQUAL(inst.getIonSources()[0].getPolarity(), IonSource::Polarity::POLNULL)
    TEST_EQUAL(inst.getIonDetectors().size(),1)
    TEST_EQUAL(inst.getIonDetectors()[0].getType(), IonDetector::Type::FARADAYCUP)
    TEST_REAL_SIMILAR(inst.getIonDetectors()[0].getResolution(), 0.0f)
    TEST_REAL_SIMILAR(inst.getIonDetectors()[0].getADCSamplingFrequency(), 0.0f)
    TEST_EQUAL(inst.getIonDetectors()[0].getAcquisitionMode(), IonDetector::AcquisitionMode::ACQMODENULL)
    TEST_EQUAL(inst.getMassAnalyzers().size(), 1)
    TEST_EQUAL(inst.getMassAnalyzers()[0].getType(), MassAnalyzer::AnalyzerType::PAULIONTRAP)
    TEST_EQUAL(inst.getMassAnalyzers()[0].getResolutionMethod(), MassAnalyzer::ResolutionMethod::FWHM)
    TEST_EQUAL(inst.getMassAnalyzers()[0].getResolutionType(), MassAnalyzer::ResolutionType::RESTYPENULL)
    TEST_EQUAL(inst.getMassAnalyzers()[0].getScanDirection(), MassAnalyzer::ScanDirection::SCANDIRNULL)
    TEST_EQUAL(inst.getMassAnalyzers()[0].getScanLaw(), MassAnalyzer::ScanLaw::SCANLAWNULL)
    TEST_EQUAL(inst.getMassAnalyzers()[0].getReflectronState(), MassAnalyzer::ReflectronState::REFLSTATENULL)
    TEST_EQUAL(inst.getMassAnalyzers()[0].getResolution(), 0.0f)
    TEST_EQUAL(inst.getMassAnalyzers()[0].getAccuracy(), 0.0f)
    TEST_EQUAL(inst.getMassAnalyzers()[0].getScanRate(), 0.0f)
    TEST_EQUAL(inst.getMassAnalyzers()[0].getScanTime(), 0.0f)
    TEST_EQUAL(inst.getMassAnalyzers()[0].getTOFTotalPathLength(), 0.0f)
    TEST_EQUAL(inst.getMassAnalyzers()[0].getIsolationWidth(), 0.0f)
    TEST_EQUAL(inst.getMassAnalyzers()[0].getFinalMSExponent(), 0)
    TEST_EQUAL(inst.getMassAnalyzers()[0].getMagneticFieldStrength(), 0.0f)
    TEST_EQUAL(inst.getSoftware().getName(),"MS-Z")
    TEST_EQUAL(inst.getSoftware().getVersion(),"3.0")

    //---------------------------------------------------------------------------
    // contact persons
    //---------------------------------------------------------------------------
    const vector<ContactPerson>& contacts = e.getContacts();
  TEST_EQUAL(contacts.size(),1)
    TEST_STRING_EQUAL(contacts[0].getFirstName(),"FirstName")
    TEST_STRING_EQUAL(contacts[0].getLastName(),"LastName")
    TEST_STRING_EQUAL(contacts[0].getMetaValue("#phone"),"0049")
    TEST_STRING_EQUAL(contacts[0].getEmail(),"a@b.de")
    TEST_STRING_EQUAL(contacts[0].getURL(),"http://bla.de")
    TEST_STRING_EQUAL(contacts[0].getContactInfo(),"")

    //---------------------------------------------------------------------------
    // sample
    //---------------------------------------------------------------------------
    TEST_EQUAL(e.getSample().getName(), "")
    TEST_EQUAL(e.getSample().getNumber(), "")
    TEST_EQUAL(e.getSample().getState(), Sample::SampleState::SAMPLENULL)
    TEST_EQUAL(e.getSample().getMass(), 0.0f)
    TEST_EQUAL(e.getSample().getVolume(), 0.0f)
    TEST_EQUAL(e.getSample().getConcentration(), 0.0f)

    //---------------------------------------------------------------------------
    // precursors
    //---------------------------------------------------------------------------
    TEST_EQUAL(e[0].getPrecursors().size(),0)
    TEST_EQUAL(e[1].getPrecursors().size(),0)
    TEST_EQUAL(e[2].getPrecursors().size(),0)
    TEST_EQUAL(e[3].getPrecursors().size(),3)

    TEST_REAL_SIMILAR(e[3].getPrecursors()[0].getMZ(),101.0)
    TEST_REAL_SIMILAR(e[3].getPrecursors()[0].getIntensity(),100.0)
    TEST_REAL_SIMILAR(e[3].getPrecursors()[0].getIsolationWindowLowerOffset(),5)
    TEST_REAL_SIMILAR(e[3].getPrecursors()[0].getIsolationWindowUpperOffset(),5)
    TEST_EQUAL(e[3].getPrecursors()[0].getCharge(),1)

    TEST_REAL_SIMILAR(e[3].getPrecursors()[1].getMZ(),201.0)
    TEST_REAL_SIMILAR(e[3].getPrecursors()[1].getIntensity(),200.0)
    TEST_REAL_SIMILAR(e[3].getPrecursors()[1].getIsolationWindowLowerOffset(),10)
    TEST_REAL_SIMILAR(e[3].getPrecursors()[1].getIsolationWindowUpperOffset(),10)
    TEST_EQUAL(e[3].getPrecursors()[1].getCharge(),2)

    TEST_REAL_SIMILAR(e[3].getPrecursors()[2].getMZ(),301.0)
    TEST_REAL_SIMILAR(e[3].getPrecursors()[2].getIntensity(),300.0)
    TEST_REAL_SIMILAR(e[3].getPrecursors()[2].getIsolationWindowLowerOffset(),15)
    TEST_REAL_SIMILAR(e[3].getPrecursors()[2].getIsolationWindowUpperOffset(),15)
    TEST_EQUAL(e[3].getPrecursors()[2].getCharge(),3)

    /////////////////////// TESTING SPECIAL CASES ///////////////////////

    //load a second time to make sure everything is re-initialized correctly
    PeakMap e2;
  file.load(OPENMS_GET_TEST_DATA_PATH("MzXMLFile_1.mzXML"),e2);
  TEST_EQUAL(e==e2,true)

    //test reading 64 bit data
    PeakMap e3;
  file.load(OPENMS_GET_TEST_DATA_PATH("MzXMLFile_3_64bit.mzXML"),e3);

  TEST_EQUAL(e3.size(), 3)
    TEST_EQUAL(e3[0].getMSLevel(), 1)
    TEST_EQUAL(e3[1].getMSLevel(), 1)
    TEST_EQUAL(e3[2].getMSLevel(), 1)
    TEST_REAL_SIMILAR(e3[0].getRT(), 1)
    TEST_REAL_SIMILAR(e3[1].getRT(), 121)
    TEST_REAL_SIMILAR(e3[2].getRT(), 3661)
    TEST_EQUAL(e3[0].size(), 1)
    TEST_EQUAL(e3[1].size(), 3)
    TEST_EQUAL(e3[2].size(), 5)

    TEST_REAL_SIMILAR(e3[0][0].getPosition()[0], 120)
    TEST_REAL_SIMILAR(e3[0][0].getIntensity(), 100)
    TEST_REAL_SIMILAR(e3[1][0].getPosition()[0], 110)
    TEST_REAL_SIMILAR(e3[1][0].getIntensity(), 100)
    TEST_REAL_SIMILAR(e3[1][1].getPosition()[0], 120)
    TEST_REAL_SIMILAR(e3[1][1].getIntensity(), 200)
    TEST_REAL_SIMILAR(e3[1][2].getPosition()[0], 130)
    TEST_REAL_SIMILAR(e3[1][2].getIntensity(), 100)
    TEST_REAL_SIMILAR(e3[2][0].getPosition()[0], 100)
    TEST_REAL_SIMILAR(e3[2][0].getIntensity(), 100)
    TEST_REAL_SIMILAR(e3[2][1].getPosition()[0], 110)
    TEST_REAL_SIMILAR(e3[2][1].getIntensity(), 200)
    TEST_REAL_SIMILAR(e3[2][2].getPosition()[0], 120)
    TEST_REAL_SIMILAR(e3[2][2].getIntensity(), 300)
    TEST_REAL_SIMILAR(e3[2][3].getPosition()[0], 130)
    TEST_REAL_SIMILAR(e3[2][3].getIntensity(), 200)
    TEST_REAL_SIMILAR(e3[2][4].getPosition()[0], 140)
    TEST_REAL_SIMILAR(e3[2][4].getIntensity(), 100)

    //loading a minimal file containing one spectrum - with whitespaces inside the base64 data
    PeakMap e4;
  file.load(OPENMS_GET_TEST_DATA_PATH("MzXMLFile_2_minimal.mzXML"),e4);
  TEST_EQUAL(e4.size(),1)
    TEST_EQUAL(e4[0].size(),1)

    //load one extremely long spectrum - tests CDATA splitting
    PeakMap e5;
  file.load(OPENMS_GET_TEST_DATA_PATH("MzXMLFile_4_long.mzXML"),e5);
  TEST_EQUAL(e5.size(), 1)
    TEST_EQUAL(e5[0].size(), 997530)

    //zlib functionality
    PeakMap zlib;
  PeakMap none;
  file.load(OPENMS_GET_TEST_DATA_PATH("MzXMLFile_1.mzXML"),none);
  file.load(OPENMS_GET_TEST_DATA_PATH("MzXMLFile_1_compressed.mzXML"),zlib);
  TEST_EQUAL(zlib==none,true)
}
END_SECTION

START_SECTION(([EXTRA] load with metadata only flag))
{
  TOLERANCE_ABSOLUTE(0.01)

    PeakMap e;
  MzXMLFile file;
  file.getOptions().setMetadataOnly(true);

  // real test
  file.load(OPENMS_GET_TEST_DATA_PATH("MzXMLFile_1.mzXML"),e);

  TEST_EQUAL(e.size(),0)
    TEST_EQUAL(e.getSourceFiles().size(),2)
    TEST_STRING_EQUAL(e.getSourceFiles()[0].getNameOfFile(), "File_test_1.raw");
  TEST_STRING_EQUAL(e.getSourceFiles()[0].getPathToFile(), "");
  TEST_EQUAL(e.getContacts().size(),1)
    TEST_STRING_EQUAL(e.getContacts()[0].getFirstName(),"FirstName")
    TEST_STRING_EQUAL( e.getContacts()[0].getLastName(),"LastName")
    TEST_STRING_EQUAL(e.getSample().getName(), "")
    TEST_STRING_EQUAL(e.getSample().getNumber(), "")
}
END_SECTION

START_SECTION(([EXTRA] load with selected MS levels))
{
  TOLERANCE_ABSOLUTE(0.01)

    PeakMap e;
  MzXMLFile file;

  // load only MS level 1
  file.getOptions().addMSLevel(1);
  file.load(OPENMS_GET_TEST_DATA_PATH("MzXMLFile_1.mzXML"),e);

  TEST_EQUAL(e.size(), 3)
    TEST_EQUAL(e[0].getMSLevel(), 1)
    TEST_EQUAL(e[1].getMSLevel(), 1)
    TEST_EQUAL(e[2].getMSLevel(), 1)
    TEST_EQUAL(e[0].size(), 1)
    TEST_EQUAL(e[1].size(), 3)
    TEST_EQUAL(e[2].size(), 5)
    TEST_STRING_EQUAL(e[0].getNativeID(),"scan=10")
    TEST_STRING_EQUAL(e[1].getNativeID(),"scan=11")
    TEST_STRING_EQUAL(e[2].getNativeID(),"scan=12")

    // load all levels
    file.getOptions().clearMSLevels();
  file.load(OPENMS_GET_TEST_DATA_PATH("MzXMLFile_1.mzXML"),e);

  TEST_EQUAL(e.size(), 4)
}
END_SECTION

START_SECTION(([EXTRA] load with selected MZ range))
{
  TOLERANCE_ABSOLUTE(0.01)

    PeakMap e;
  MzXMLFile file;

  file.getOptions().setMZRange(makeRange(115,135));
  file.load(OPENMS_GET_TEST_DATA_PATH("MzXMLFile_1.mzXML"),e);
  //---------------------------------------------------------------------------
  // 60 : +(120,100)
  // 120: -(110,100) +(120,200) +(130,100)
  // 180: -(100,100) -(110,200) +(120,300) +(130,200) -(140,100)
  //---------------------------------------------------------------------------

  TEST_EQUAL(e[0].size(), 1)
    TEST_EQUAL(e[1].size(), 2)
    TEST_EQUAL(e[2].size(), 2)

    TEST_REAL_SIMILAR(e[0][0].getPosition()[0], 120)
    TEST_REAL_SIMILAR(e[0][0].getIntensity(), 100)
    TEST_REAL_SIMILAR(e[1][0].getPosition()[0], 120)
    TEST_REAL_SIMILAR(e[1][0].getIntensity(), 200)
    TEST_REAL_SIMILAR(e[1][1].getPosition()[0], 130)
    TEST_REAL_SIMILAR(e[1][1].getIntensity(), 100)
    TEST_REAL_SIMILAR(e[2][0].getPosition()[0], 120)
    TEST_REAL_SIMILAR(e[2][0].getIntensity(), 300)
    TEST_REAL_SIMILAR(e[2][1].getPosition()[0], 130)
    TEST_REAL_SIMILAR(e[2][1].getIntensity(), 200)
}
END_SECTION

START_SECTION(([EXTRA] load with RT range))
{
  TOLERANCE_ABSOLUTE(0.01)

    PeakMap e;
  MzXMLFile file;
  file.getOptions().setRTRange(makeRange(100, 200));
  file.load(OPENMS_GET_TEST_DATA_PATH("MzXMLFile_1.mzXML"),e);
  //---------------------------------------------------------------------------
  // 120: (110,100) (120,200) (130,100)
  // 180: (100,100) (110,200) (120,300) (130,200) (140,100)
  //---------------------------------------------------------------------------
  TEST_EQUAL(e.size(), 2)
    TEST_EQUAL(e[0].size(), 3)
    TEST_EQUAL(e[1].size(), 5)

    TEST_REAL_SIMILAR(e[0][0].getPosition()[0], 110)
    TEST_REAL_SIMILAR(e[0][0].getIntensity(), 100)
    TEST_REAL_SIMILAR(e[0][1].getPosition()[0], 120)
    TEST_REAL_SIMILAR(e[0][1].getIntensity(), 200)
    TEST_REAL_SIMILAR(e[0][2].getPosition()[0], 130)
    TEST_REAL_SIMILAR(e[0][2].getIntensity(), 100)
    TEST_REAL_SIMILAR(e[1][0].getPosition()[0], 100)
    TEST_REAL_SIMILAR(e[1][0].getIntensity(), 100)
    TEST_REAL_SIMILAR(e[1][1].getPosition()[0], 110)
    TEST_REAL_SIMILAR(e[1][1].getIntensity(), 200)
    TEST_REAL_SIMILAR(e[1][2].getPosition()[0], 120)
    TEST_REAL_SIMILAR(e[1][2].getIntensity(), 300)
    TEST_REAL_SIMILAR(e[1][3].getPosition()[0], 130)
    TEST_REAL_SIMILAR(e[1][3].getIntensity(), 200)
    TEST_REAL_SIMILAR(e[1][4].getPosition()[0], 140)
    TEST_REAL_SIMILAR(e[1][4].getIntensity(), 100)
}
END_SECTION

START_SECTION(([EXTRA] load with intensity range))
{
  TOLERANCE_ABSOLUTE(0.01)

    PeakMap e;
  MzXMLFile file;
  file.getOptions().setIntensityRange(makeRange(150, 350));
  file.load(OPENMS_GET_TEST_DATA_PATH("MzXMLFile_1.mzXML"),e);
  //---------------------------------------------------------------------------
  // 60 : -(120,100)
  // 120: -(110,100) +(120,200) -(130,100)
  // 180: -(100,100) +(110,200) +(120,300) +(130,200) -(140,100)
  //---------------------------------------------------------------------------
  TEST_EQUAL(e[0].size(), 0)
    TEST_EQUAL(e[1].size(), 1)
    TEST_EQUAL(e[2].size(), 3)

    TEST_REAL_SIMILAR(e[1][0].getPosition()[0], 120)
    TEST_REAL_SIMILAR(e[1][0].getIntensity(), 200)
    TEST_REAL_SIMILAR(e[2][0].getPosition()[0], 110)
    TEST_REAL_SIMILAR(e[2][0].getIntensity(), 200)
    TEST_REAL_SIMILAR(e[2][1].getPosition()[0], 120)
    TEST_REAL_SIMILAR(e[2][1].getIntensity(), 300)
    TEST_REAL_SIMILAR(e[2][2].getPosition()[0], 130)
    TEST_REAL_SIMILAR(e[2][2].getIntensity(), 200)
}
END_SECTION

START_SECTION(([EXTRA] load/store for nested scans))
{
  std::string tmp_filename;
  NEW_TMP_FILE(tmp_filename);
  MzXMLFile f;
  PeakMap e2;
  e2.resize(5);

  //alternating
  e2[0].setMSLevel(1);
  e2[1].setMSLevel(2);
  e2[2].setMSLevel(1);
  e2[3].setMSLevel(2);
  e2[4].setMSLevel(1);
  f.store(tmp_filename,e2);
  f.load(tmp_filename,e2);
  TEST_EQUAL(e2.size(),5);

  //ending with ms level 2
  e2[0].setMSLevel(1);
  e2[1].setMSLevel(2);
  e2[2].setMSLevel(1);
  e2[3].setMSLevel(2);
  e2[4].setMSLevel(2);
  f.store(tmp_filename,e2);
  f.load(tmp_filename,e2);
  TEST_EQUAL(e2.size(),5);

  //MS level 1-3
  e2[0].setMSLevel(1);
  e2[1].setMSLevel(2);
  e2[2].setMSLevel(3);
  e2[3].setMSLevel(2);
  e2[4].setMSLevel(3);
  f.store(tmp_filename,e2);
  f.load(tmp_filename,e2);
  TEST_EQUAL(e2.size(),5);

  //MS level 2
  e2[0].setMSLevel(2);
  e2[1].setMSLevel(2);
  e2[2].setMSLevel(2);
  e2[3].setMSLevel(2);
  e2[4].setMSLevel(2);
  f.store(tmp_filename,e2);
  f.load(tmp_filename,e2);
  TEST_EQUAL(e2.size(),5);

  //MS level 2-3
  e2[0].setMSLevel(2);
  e2[1].setMSLevel(2);
  e2[2].setMSLevel(3);
  e2[3].setMSLevel(2);
  e2[4].setMSLevel(3);
  f.store(tmp_filename,e2);
  f.load(tmp_filename,e2);
  TEST_EQUAL(e2.size(),5);

  //MS level 1-3 (not starting with 1)
  e2[0].setMSLevel(2);
  e2[1].setMSLevel(1);
  e2[2].setMSLevel(2);
  e2[3].setMSLevel(3);
  e2[4].setMSLevel(1);
  f.store(tmp_filename,e2);
  f.load(tmp_filename,e2);
  TEST_EQUAL(e2.size(),5);
}
END_SECTION

START_SECTION((template<typename MapType> void store(const std::string& filename, const MapType& map) const ))
{
  std::string tmp_filename;
  PeakMap e1, e2;
  MzXMLFile f;

  NEW_TMP_FILE(tmp_filename);
  f.load(OPENMS_GET_TEST_DATA_PATH("MzXMLFile_1.mzXML"),e1);
  TEST_EQUAL(e1.size(), 4)

    f.store(tmp_filename, e1);
  f.load(tmp_filename, e2);
  TEST_TRUE(e1 == e2);
}
END_SECTION

START_SECTION(([EXTRA] collisionEnergy of a normalized collision energy))
{
  for (const char* energy : {"collision energy", "normalized collision energy"})
  {
    MSSpectrum spec;
    spec.setMSLevel(2);
    spec.setRT(1.0);
    spec.setNativeID("scan=1");
    Precursor precursor;
    precursor.setMZ(500.0);
    precursor.setMetaValue(energy, 30.0);
    spec.setPrecursors({precursor});
    PeakMap exp;
    exp.addSpectrum(spec);
    std::string filename;
    NEW_TMP_FILE(filename)
    MzXMLFile().store(filename, exp);
    std::ifstream in(to_path(filename));
    const std::string content((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    TEST_TRUE(content.find("collisionEnergy=\"30.0\"") != std::string::npos)
  }
}
END_SECTION

START_SECTION(([EXTRA] store/load of non-ASCII text is ASCII-only and round-trips))
{
  // the file is declared ISO-8859-1, so non-ASCII text must be written as character references
  auto utf8 = [](const char8_t* s) { return std::string(reinterpret_cast<const char*>(s)); };
  const std::string path = utf8(u8"/data/\u8c31 \u00f6.mzML");
  const std::string text = utf8(u8"\u8c31\u56fe \u00e4\u00f6\u00fc & <\u00df>");
  const std::string param_name = "param_name"; // user param names are written unchanged (ASCII by convention)

  PeakMap e1, e2;
  SourceFile sf;
  sf.setNameOfFile(path);
  e1.getSourceFiles().push_back(sf);

  e1.getInstrument().setVendor(text + " vendor");
  e1.getInstrument().setModel(text + " model");
  e1.getInstrument().getSoftware().setName(text + " acq");
  e1.getInstrument().getSoftware().setVersion(utf8(u8"1.\u00e9"));
  e1.getInstrument().setMetaValue("#comment", text + " instrument comment");
  e1.getInstrument().setMetaValue(param_name, text + " instrument param");

  ContactPerson cp;
  cp.setFirstName(utf8(u8"J\u00fcrgen"));
  cp.setLastName(utf8(u8"\u738b"));
  cp.setEmail(utf8(u8"j\u00fc@example.org"));
  e1.getContacts().push_back(cp);

  DataProcessingPtr dp(new DataProcessing);
  dp->getSoftware().setName(text + " proc");
  dp->getSoftware().setVersion("2.0");
  dp->setMetaValue(param_name, text + " processing param");

  MSSpectrum spec;
  spec.setMSLevel(1);
  spec.setRT(10.0);
  spec.push_back(Peak1D(100.0, 200.0f));
  spec.setComment(text + " spectrum comment");
  spec.setMetaValue(param_name, text + " spectrum param");
  spec.getDataProcessing().push_back(dp);
  e1.addSpectrum(spec);

  std::string tmp_filename;
  NEW_TMP_FILE(tmp_filename);
  MzXMLFile f;
  f.store(tmp_filename, e1);

  std::ifstream is(tmp_filename, std::ios::in | std::ios::binary);
  std::string content((std::istreambuf_iterator<char>(is)), std::istreambuf_iterator<char>());
  TEST_EQUAL(std::count_if(content.begin(), content.end(), [](char c) { return static_cast<unsigned char>(c) >= 0x80; }), 0)
  TEST_EQUAL(content.find("&#") != std::string::npos, true)

  f.load(tmp_filename, e2);
  TEST_EQUAL(e2.getSourceFiles().size(), 1)
  TEST_STRING_EQUAL(e2.getSourceFiles()[0].getNameOfFile(), path)
  TEST_STRING_EQUAL(e2.getInstrument().getVendor(), text + " vendor")
  TEST_STRING_EQUAL(e2.getInstrument().getModel(), text + " model")
  TEST_STRING_EQUAL(e2.getInstrument().getSoftware().getName(), text + " acq")
  TEST_STRING_EQUAL(e2.getInstrument().getSoftware().getVersion(), utf8(u8"1.\u00e9"))
  TEST_STRING_EQUAL(e2.getInstrument().getMetaValue("#comment").toString(), text + " instrument comment")
  TEST_STRING_EQUAL(e2.getInstrument().getMetaValue(param_name).toString(), text + " instrument param")
  TEST_EQUAL(e2.getContacts().size(), 1)
  TEST_STRING_EQUAL(e2.getContacts()[0].getFirstName(), utf8(u8"J\u00fcrgen"))
  TEST_STRING_EQUAL(e2.getContacts()[0].getLastName(), utf8(u8"\u738b"))
  TEST_STRING_EQUAL(e2.getContacts()[0].getEmail(), utf8(u8"j\u00fc@example.org"))
  TEST_EQUAL(e2.size(), 1)
  TEST_STRING_EQUAL(e2[0].getComment(), text + " spectrum comment")
  TEST_STRING_EQUAL(e2[0].getMetaValue(param_name).toString(), text + " spectrum param")
  TEST_EQUAL(e2[0].getDataProcessing().size(), 1)
  TEST_STRING_EQUAL(e2[0].getDataProcessing()[0]->getSoftware().getName(), text + " proc")
  TEST_STRING_EQUAL(e2[0].getDataProcessing()[0]->getMetaValue(param_name).toString(), text + " processing param")
}
END_SECTION

START_SECTION(([EXTRA] comments of spectra skipped by an RT range are not assigned to other spectra))
{
  auto utf8 = [](const char8_t* s) { return std::string(reinterpret_cast<const char*>(s)); };
  PeakMap e1;
  for (int i = 1; i <= 3; ++i)
  {
    MSSpectrum spec;
    spec.setMSLevel(1);
    spec.setRT(10.0 * i);
    spec.push_back(Peak1D(100.0, 200.0f));
    // non-ASCII => written as character references => the parser reports the comment in several chunks
    spec.setComment(utf8(u8"comment \u00e4 ") + std::to_string(i));
    spec.setMetaValue("index", i); // mzXML 3.1 allows a scan <comment> only after a <nameValue>
    e1.addSpectrum(spec);
  }
  std::string tmp_filename;
  NEW_TMP_FILE(tmp_filename);
  MzXMLFile f;
  f.store(tmp_filename, e1);

  // keep only the middle spectrum: the skipped spectra before and after it must not change its comment
  PeakMap e2;
  f.getOptions().setRTRange(makeRange(15.0, 25.0));
  f.load(tmp_filename, e2);
  TEST_EQUAL(e2.size(), 1)
  ABORT_IF(e2.size() != 1)
  TEST_REAL_SIMILAR(e2[0].getRT(), 20.0)
  TEST_STRING_EQUAL(e2[0].getComment(), utf8(u8"comment \u00e4 2"))
}
END_SECTION

START_SECTION([EXTRA] static bool isValid(const std::string& filename))
{
  std::string tmp_filename;
  MzXMLFile f;
  PeakMap e;

  //Note: empty mzXML files are not valid, thus this test is omitted

  // test if full file is valid
  NEW_TMP_FILE(tmp_filename);
  f.load(OPENMS_GET_TEST_DATA_PATH("MzXMLFile_1.mzXML"), e);
  f.store(tmp_filename, e);
  TEST_EQUAL(f.isValid(tmp_filename, std::cerr), true);
}
END_SECTION

START_SECTION(void transform(const std::string& filename_in, Interfaces::IMSDataConsumer * consumer, bool skip_full_count = false))
{
  // Create the consumer, set output file name, transform
  TICConsumer consumer;
  MzXMLFile f;
  std::string in = OPENMS_GET_TEST_DATA_PATH("MzXMLFile_1.mzXML");

  PeakFileOptions opt = f.getOptions();
  opt.setFillData(true); // whether to actually load any data
  opt.setSkipXMLChecks(true); // save time by not checking base64 strings for whitespaces 
  opt.setMaxDataPoolSize(100);
  opt.setAlwaysAppendData(false);
  f.setOptions(opt);
  f.transform(in, &consumer, true);

  TEST_EQUAL(consumer.nr_spectra, 4)
  TEST_EQUAL(consumer.nr_peaks, 14)
  TEST_REAL_SIMILAR(consumer.TIC, 2300)
}
END_SECTION

START_SECTION(void transform(const std::string& filename_in, Interfaces::IMSDataConsumer * consumer, MapType& map, bool skip_full_count = false) )
{
  // Create the consumer, set output file name, transform
  TICConsumer consumer;
  MzXMLFile f;
  PeakMap map;
  std::string in = OPENMS_GET_TEST_DATA_PATH("MzXMLFile_1.mzXML");

  PeakFileOptions opt = f.getOptions();
  opt.setFillData(true); // whether to actually load any data
  opt.setSkipXMLChecks(true); // save time by not checking base64 strings for whitespaces 
  opt.setMaxDataPoolSize(100);
  opt.setAlwaysAppendData(false);
  f.setOptions(opt);
  f.transform(in, &consumer, map, true);

  TEST_EQUAL(consumer.nr_spectra, 4)
  TEST_EQUAL(consumer.nr_peaks, 14)
  TEST_REAL_SIMILAR(consumer.TIC, 2300)

  TEST_EQUAL(map.getNrSpectra(), 4)
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
/// check the temporary files written above against their XML schema (types without a validator are skipped)
VALIDATE_TMP_FILES

END_TEST
