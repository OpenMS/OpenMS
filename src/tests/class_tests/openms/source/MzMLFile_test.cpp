// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Marc Sturm, Chris Bielow, Hannes Roest $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/DATASTRUCTURES/DataValue.h>
#include <OpenMS/TestFileValidation.h>
#include <OpenMS/test_config.h>

///////////////////////////
#include <OpenMS/FORMAT/MzMLFile.h>
///////////////////////////

#include <OpenMS/FORMAT/DATAACCESS/MSDataTransformingConsumer.h>
#include <OpenMS/FORMAT/DATAACCESS/MSDataWritingConsumer.h>
#include <OpenMS/FORMAT/FileTypes.h>
#include <OpenMS/FORMAT/GzipIfstream.h>
#include <OpenMS/FORMAT/HANDLERS/IndexedMzMLDecoder.h>
#include <OpenMS/FORMAT/HANDLERS/MzMLHandler.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/KERNEL/OnDiscMSExperiment.h>
#include <OpenMS/SYSTEM/File.h>

#ifdef _OPENMP
#include <omp.h>
#endif

#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <fstream>
#include <locale>
#include <sstream>
#include <stdexcept>

using namespace OpenMS;
using namespace std;

///////////////////////////

DRange<1> makeRange(double a, double b)
{
  DPosition<1> pa(a), pb(b);
  return DRange<1>(pa, pb);
}

///////////////////////////

// store() encodes chunks of spectra in parallel; the file must be the one a single thread writes
namespace
{
  MSExperiment manySpectra(bool renew_native_ids)
  {
    MSExperiment exp;
    for (int s = 0; s < 700; ++s)
    {
      MSSpectrum spectrum;
      spectrum.setNativeID((renew_native_ids && s == 400) ? std::string("no_equals_sign") : "scan=" + std::to_string(s + 1));
      spectrum.setRT(1.0 + 0.37 * s);
      spectrum.setMSLevel(s % 3 == 0 ? 1 : 2);
      if (spectrum.getMSLevel() == 2)
      {
        Precursor precursor;
        precursor.setMZ(400.0 + (s * 37) % 600 + 0.123456789);
        precursor.setCharge(2 + s % 3);
        spectrum.getPrecursors().push_back(precursor);
      }
      // two spectra of 150,000 peaks (one with ion mobility): estimated 6.6 and 3.3 MB of text, so chunks are cut by size
      const int n_peaks = (s == 100 || s == 101) ? 150000 : (s == 5 ? 0 : 1 + (s * 7) % 50);
      MSSpectrum::FloatDataArray im;
      im.setName("Ion Mobility");
      for (int k = 0; k < n_peaks; ++k)
      {
        spectrum.push_back(Peak1D(100.0 + 0.0137 * k + 1e-7 * s, 1.0 + (k * 31 + s) % 9973));
        im.push_back(0.6f + 0.00001f * (float)k);
      }
      if (s % 2 == 0) { spectrum.getFloatDataArrays().push_back(im); }
      if (s % 5 == 0)
      {
        MSSpectrum::IntegerDataArray charges;
        charges.setName("charge");
        charges.assign((Size)n_peaks, s % 4);
        spectrum.getIntegerDataArrays().push_back(charges);
      }
      if (s % 11 == 0)
      {
        MSSpectrum::StringDataArray labels;
        labels.setName("label");
        labels.assign((Size)n_peaks, "p" + std::to_string(s));
        spectrum.getStringDataArrays().push_back(labels);
      }
      if (s % 13 == 0) { spectrum.setMetaValue("filter string", "FTMS + p NSI Full ms [" + std::to_string(s) + "]"); }
      exp.addSpectrum(spectrum);
    }
    MSChromatogram chromatogram;
    chromatogram.setNativeID("TIC");
    for (int k = 0; k < 20; ++k) { chromatogram.push_back(ChromatogramPeak(1.0 + k, 1e5 + k)); }
    exp.addChromatogram(chromatogram);
    return exp;
  }

  std::string fileText(const std::string& filename)
  {
    std::ifstream is(filename, std::ios::binary);
    std::stringstream buffer;
    buffer << is.rdbuf();
    return buffer.str();
  }

  std::string gunzip(const std::string& filename)
  {
    GzipIfstream gz(filename.c_str());
    std::string text;
    char b[65536];
    while (gz.isOpen()) { text.append(b, gz.read(b, sizeof(b))); }
    return text;
  }

  // sets the OpenMP thread count for its lifetime
  struct Threads
  {
    [[maybe_unused]] int previous = 1;
    explicit Threads([[maybe_unused]] int n)
    {
#ifdef _OPENMP
      previous = omp_get_max_threads();
      omp_set_num_threads(n);
#endif
    }
    ~Threads()
    {
#ifdef _OPENMP
      omp_set_num_threads(previous);
#endif
    }
  };

  void storeWithThreads(const std::string& filename, const MSExperiment& exp, const PeakFileOptions& options, int threads)
  {
    Threads t(threads);
    MzMLFile f;
    f.setOptions(options);
    f.store(filename, exp);
  }

  // the number of index entries that do not point at the element they name, plus the entries missing of n_expected
  Size wrongOffsets(const std::string& doc, Size n_expected)
  {
    Size wrong = 0, n = 0;
    for (Size at = doc.find("<offset idRef=\""); at != std::string::npos; at = doc.find("<offset idRef=\"", at + 1), ++n)
    {
      const Size id_end = doc.find('"', at + 15);
      const std::string id = doc.substr(at + 15, id_end - at - 15);
      const Size offset = std::stoull(doc.substr(doc.find('>', id_end) + 1));
      const std::string spectrum = "<spectrum id=\"" + id + "\"", chromatogram = "<chromatogram id=\"" + id + "\"";
      if (doc.compare(offset, spectrum.size(), spectrum) != 0 && doc.compare(offset, chromatogram.size(), chromatogram) != 0) { ++wrong; }
    }
    if (n != n_expected) { wrong += n > n_expected ? n - n_expected : n_expected - n; }
    const Size list_at = doc.find("<indexListOffset>");
    if (list_at == std::string::npos) { return wrong + 1; }
    Size list = std::stoull(doc.substr(list_at + 17));
    while (list < doc.size() && std::isspace((unsigned char)doc[list])) { ++list; }   // the writer points at the newline before it
    if (doc.compare(list, 10, "<indexList") != 0) { ++wrong; }
    return wrong;
  }

  // a number format that fails for one value, as an allocation failure in the middle of a chunk would
  struct FailingNumPut : std::num_put<char>
  {
    iter_type do_put(iter_type out, std::ios_base& str, char_type fill, unsigned long v) const override
    {
      if (v == 523) { throw std::runtime_error("injected write failure"); }
      return std::num_put<char>::do_put(out, str, fill, v);
    }
    iter_type do_put(iter_type out, std::ios_base& str, char_type fill, unsigned long long v) const override
    {
      if (v == 523) { throw std::runtime_error("injected write failure"); }
      return std::num_put<char>::do_put(out, str, fill, v);
    }
  };
}

START_TEST(MzMLFile, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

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

//Note: This code generates the test files for meta data arrays of different types. Do not delete it!
#if 0
{
  //template spectrum with 100 peaks
  MSSpectrum template_spec;
  for (Size i=0; i<100; ++i)
  {
    Peak1D p;
    p.setIntensity(i);
    p.setMZ(i);
    template_spec.push_back(p);
  }
  
  MSSpectrum spec;
  PeakMap exp;
  Size spectrum_number = 0;
  Size array_number = 1;
  
  //spectrum 1 - 3 float arrays of size 50,100,200
  spec = template_spec; ++spectrum_number; array_number = 1;
  spec.setNativeID(std::string("index=") + spectrum_number);
  spec.setRT(1.0 * spectrum_number);
  spec.setName(std::string("spectum number=") + spectrum_number);
  Size array_size=50;
  for (Size i=0; i<3; ++i)
  {
    spec.getFloatDataArrays().resize(i+1);
    for (Size j=0; j<array_size; ++j)
    {
      spec.getFloatDataArrays()[i].push_back(100*(i+1) + j);
    }
    spec.getFloatDataArrays()[i].setName(std::string("array number=") + array_number);
    array_size *=2;
    array_number +=1;
  }
  exp.push_back(spec);
  
  //spectrum 2 - 3 string arrays of size 50,100,200
  spec = template_spec; ++spectrum_number; array_number = 1;
  spec.setNativeID(std::string("index=") + spectrum_number);
  spec.setRT(1.0 * spectrum_number);
  spec.setName(std::string("spectum number=") + spectrum_number);
  array_size=50;
  for (Size i=0; i<3; ++i)
  {
    spec.getStringDataArrays().resize(i+1);
    for (Size j=0; j<array_size; ++j)
    {
      spec.getStringDataArrays()[i].push_back(StringUtils::toStr(100*(i+1) + j));
    }
    spec.getStringDataArrays()[i].setName(std::string("array number=") + array_number);
    array_size *=2;
    array_number +=1;
  }
  exp.push_back(spec);
  
  //spectrum 3 - 3 integer arrays of size 50,100,200
  spec = template_spec; ++spectrum_number; array_number = 1;
  spec.setNativeID(std::string("index=") + spectrum_number);
  spec.setRT(1.0 * spectrum_number);
  spec.setName(std::string("spectum number=") + spectrum_number);
  array_size=50;
  for (Size i=0; i<3; ++i)
  {
    spec.getIntegerDataArrays().resize(i+1);
    for (Size j=0; j<array_size; ++j)
    {
      spec.getIntegerDataArrays()[i].push_back(100*(i+1) + j);
    }
    spec.getIntegerDataArrays()[i].setName(std::string("array number=") + array_number);
    array_size *=2;
    array_number +=1;
  }
  exp.push_back(spec);
  
  
  //spectrum 4 - 2 float arrays of size 50,100 + 1 string arrays of size 200 + 3 integer arrays of size 50,100,200
  spec = template_spec; ++spectrum_number; array_number = 1;
  spec.setNativeID(std::string("index=") + spectrum_number);
  spec.setRT(1.0 * spectrum_number);
  spec.setName(std::string("spectum number=") + spectrum_number);
  array_size=50;
  for (Size i=0; i<2; ++i)
  {
    spec.getFloatDataArrays().resize(i+1);
    for (Size j=0; j<array_size; ++j)
    {
      spec.getFloatDataArrays()[i].push_back(100*(i+1) + j);
    }
    spec.getFloatDataArrays()[i].setName(std::string("array number=") + array_number);
    array_size *=2;
    array_number +=1;
  }
  array_size=200;
  for (Size i=0; i<1; ++i)
  {
    spec.getStringDataArrays().resize(i+1);
    for (Size j=0; j<array_size; ++j)
    {
      spec.getStringDataArrays()[i].push_back(StringUtils::toStr(100*(i+1) + j));
    }
    spec.getStringDataArrays()[i].setName(std::string("array number=") + array_number);
    array_size *=2;
    array_number +=1;
  }
  array_size=50;
  for (Size i=0; i<3; ++i)
  {
    spec.getIntegerDataArrays().resize(i+1);
    for (Size j=0; j<array_size; ++j)
    {
      spec.getIntegerDataArrays()[i].push_back(100*(i+1) + j);
    }
    spec.getIntegerDataArrays()[i].setName(std::string("array number=") + array_number);
    array_size *=2;
    array_number +=1;
  }
  exp.push_back(spec);
  
  MzMLFile f;
  f.store("data/MzMLFile_6_uncompressed.mzML",exp);
  f.getOptions().setCompression(true);
  f.store("data/MzMLFile_6_compressed.mzML",exp);

  /////////////////////////////////////////////////////////////
  /////////////////////////////////////////////////////////////
  MzMLFile* ptr = 0;
  MzMLFile* nullPointer = 0;
  START_SECTION((MzMLFile()))
  ptr = new MzMLFile;
  TEST_NOT_EQUAL(ptr, nullPointer)
  END_SECTION

  START_SECTION((~MzMLFile()))
  delete ptr;
  END_SECTION

  START_SECTION(([EXTRA] Chromatogram section))
  MzMLFile file;
  PeakMap exp;
  file.load(OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML"), exp);
  TEST_EQUAL(exp.getChromatograms().size(), 2)
  TEST_EQUAL(exp.getChromatograms()[0].size(), 15)
  TEST_EQUAL(exp.getChromatograms()[1].size(), 10)
  END_SECTION

  START_SECTION(const PeakFileOptions& getOptions() const)
  MzMLFile file;
  TEST_EQUAL(file.getOptions().hasMSLevels(),false)
  END_SECTION

  START_SECTION(PeakFileOptions& getOptions())
  MzMLFile file;
  file.getOptions().addMSLevel(1);
  TEST_EQUAL(file.getOptions().hasMSLevels(),true);
  END_SECTION
}
#endif
TOLERANCE_ABSOLUTE(0.01)


START_SECTION((Size loadSize(const std::string & filename, Size& scount, Size& ccount)))
{
  MzMLFile file;
  Size spectra_count, chrom_count;
  file.loadSize(OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML"), spectra_count, chrom_count);
  TEST_EQUAL(spectra_count, 4);
  TEST_EQUAL(chrom_count, 2);
  
  file.getOptions().addMSLevel(2); // only count MS2 scans
  file.loadSize(OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML"), spectra_count, chrom_count);
  TEST_EQUAL(spectra_count, 1);
  TEST_EQUAL(chrom_count, 2);

  file.getOptions().addMSLevel(1); // only count MS1 + MS2 scans
  file.loadSize(OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML"), spectra_count, chrom_count);
  TEST_EQUAL(spectra_count, 4);
  TEST_EQUAL(chrom_count, 2);

  file.getOptions().clearMSLevels();
  file.getOptions().setRTRange(makeRange(5.0, 5.25));
  file.loadSize(OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML"), spectra_count, chrom_count);
  TEST_EQUAL(spectra_count, 2);
  TEST_EQUAL(chrom_count, 2);

  file.getOptions().addMSLevel(1); // only count MS1 and range
  file.loadSize(OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML"), spectra_count, chrom_count);
  TEST_EQUAL(spectra_count, 1);
  TEST_EQUAL(chrom_count, 2);

}
END_SECTION


START_SECTION((template <typename MapType> void load(const std::string& filename, MapType& map)))
{
  MzMLFile file;
  PeakMap exp;
  file.load(OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML"),exp);

  //test DocumentIdentifier addition
  TEST_STRING_EQUAL(exp.getLoadedFilePath(), OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML"));
  TEST_STRING_EQUAL(FileTypes::typeToName(exp.getLoadedFileType()),"mzML");

  //-------------------------- general information --------------------------

  TEST_EQUAL(exp.size(),4)
  //run
  TEST_EQUAL(exp.getIdentifier(),"document_accession")
  TEST_EQUAL(exp.getFractionIdentifier(),"the_best_fraction_ever")
  TEST_EQUAL(exp.getDateTime().get(),"2007-06-27 15:23:45")
  //contacts
  TEST_EQUAL(exp.getContacts().size(),2)
  TEST_STRING_EQUAL(exp.getContacts()[0].getFirstName(),"William")
  TEST_STRING_EQUAL(exp.getContacts()[0].getLastName(),"Pennington")
  TEST_STRING_EQUAL(exp.getContacts()[0].getEmail(),"wpennington@higglesworth.edu")
  TEST_STRING_EQUAL(exp.getContacts()[0].getURL(),"http://www.higglesworth.edu/")
  TEST_STRING_EQUAL(exp.getContacts()[0].getAddress(),"Higglesworth University, 12 Higglesworth Avenue, 12045, HI, USA")
  TEST_STRING_EQUAL(exp.getContacts()[1].getFirstName(),"Guybrush")
  TEST_STRING_EQUAL(exp.getContacts()[1].getLastName(),"Threepwood")
  TEST_STRING_EQUAL(exp.getContacts()[1].getEmail(),"")
  TEST_STRING_EQUAL(exp.getContacts()[1].getURL(),"")
  TEST_STRING_EQUAL(exp.getContacts()[1].getAddress(),"")
  //source files
  TEST_EQUAL(exp.getSourceFiles().size(),5);
  TEST_STRING_EQUAL(exp.getSourceFiles()[0].getNameOfFile(),"tiny1.RAW")
  TEST_STRING_EQUAL(exp.getSourceFiles()[0].getPathToFile(),"file:///F:/data/Exp01")
  TEST_STRING_EQUAL(exp.getSourceFiles()[0].getChecksum(),"71be39fb2700ab2f3c8b2234b91274968b6899b1")
  TEST_EQUAL(exp.getSourceFiles()[0].getChecksumType(),SourceFile::ChecksumType::SHA1)
  TEST_STRING_EQUAL(exp.getSourceFiles()[0].getFileType(),"Thermo RAW format")
  TEST_STRING_EQUAL(exp.getSourceFiles()[0].getNativeIDType(),"multiple peak list nativeID format")
  //sample
  TEST_STRING_EQUAL(exp.getSample().getName(),"Sample1")
  TEST_REAL_SIMILAR(exp.getSample().getMass(),11.7)
  TEST_STRING_EQUAL(exp.getSample().getNumber(),"5")
  TEST_REAL_SIMILAR(exp.getSample().getVolume(),3.1)
  TEST_REAL_SIMILAR(exp.getSample().getConcentration(),5.5)
  TEST_EQUAL(exp.getSample().getState(),Sample::SampleState::SUSPENSION)
  //instrument (general)
  TEST_STRING_EQUAL(exp.getInstrument().getName(),"LCQ Deca")
  TEST_STRING_EQUAL(exp.getInstrument().getCustomizations(),"Umbau")
  //ion sources
  TEST_EQUAL(exp.getInstrument().getIonSources().size(),2)
  TEST_EQUAL(exp.getInstrument().getIonSources()[0].getOrder(),101)
  TEST_EQUAL(exp.getInstrument().getIonSources()[0].getInletType(),IonSource::InletType::DIRECT)
  TEST_EQUAL(exp.getInstrument().getIonSources()[0].getIonizationMethod(),IonSource::IonizationMethod::ESI)
  TEST_EQUAL(exp.getInstrument().getIonSources()[1].getOrder(),102)
  TEST_EQUAL(exp.getInstrument().getIonSources()[1].getInletType(),IonSource::InletType::DIRECT)
  TEST_EQUAL(exp.getInstrument().getIonSources()[1].getIonizationMethod(),IonSource::IonizationMethod::FAB)
  //mass analyzers
  TEST_EQUAL(exp.getInstrument().getMassAnalyzers().size(),2)
  TEST_EQUAL(exp.getInstrument().getMassAnalyzers()[0].getOrder(),201)
  TEST_EQUAL(exp.getInstrument().getMassAnalyzers()[0].getType(),MassAnalyzer::AnalyzerType::PAULIONTRAP)
  TEST_REAL_SIMILAR(exp.getInstrument().getMassAnalyzers()[0].getAccuracy(),10.5)
  TEST_REAL_SIMILAR(exp.getInstrument().getMassAnalyzers()[0].getMagneticFieldStrength(),14.56)
  TEST_REAL_SIMILAR(exp.getInstrument().getMassAnalyzers()[0].getTOFTotalPathLength(),11.1)
  TEST_EQUAL(exp.getInstrument().getMassAnalyzers()[1].getOrder(),202)
  TEST_EQUAL(exp.getInstrument().getMassAnalyzers()[1].getType(),MassAnalyzer::AnalyzerType::LIT)
  TEST_REAL_SIMILAR(exp.getInstrument().getMassAnalyzers()[1].getMagneticFieldStrength(),1414.14)
  //detectors
  TEST_EQUAL(exp.getInstrument().getIonDetectors().size(),2)
  TEST_EQUAL(exp.getInstrument().getIonDetectors()[0].getOrder(),301)
  TEST_EQUAL(exp.getInstrument().getIonDetectors()[0].getType(),IonDetector::Type::ELECTRONMULTIPLIER)
  TEST_EQUAL(exp.getInstrument().getIonDetectors()[0].getAcquisitionMode(),IonDetector::AcquisitionMode::TDC)
  TEST_REAL_SIMILAR(exp.getInstrument().getIonDetectors()[0].getResolution(),5.1)
  TEST_REAL_SIMILAR(exp.getInstrument().getIonDetectors()[0].getADCSamplingFrequency(),1.1)
  TEST_EQUAL(exp.getInstrument().getIonDetectors()[1].getOrder(),302)
  TEST_EQUAL(exp.getInstrument().getIonDetectors()[1].getType(),IonDetector::Type::ELECTRONMULTIPLIER)
  TEST_EQUAL(exp.getInstrument().getIonDetectors()[1].getAcquisitionMode(),IonDetector::AcquisitionMode::TDC)
  TEST_REAL_SIMILAR(exp.getInstrument().getIonDetectors()[1].getResolution(),6.1)
  TEST_REAL_SIMILAR(exp.getInstrument().getIonDetectors()[1].getADCSamplingFrequency(),1.1)
  //instrument software
  TEST_EQUAL(exp.getInstrument().getSoftware().getName(),"Bioworks")
  TEST_EQUAL(exp.getInstrument().getSoftware().getVersion(),"3.3.1 sp1")

  //-------------------------- spectrum 0 --------------------------
  {
    const MSSpectrum& spec = exp[0];
    //peaks
    TEST_EQUAL(spec.size(),15)
    for (UInt i=0; i<15; ++i)
    {
      TEST_REAL_SIMILAR(spec[(Size)i].getMZ(),i);
      TEST_REAL_SIMILAR(spec[(Size)i].getIntensity(),15-i);
    }
    //general info
    TEST_EQUAL(spec.getMSLevel(),1)
    TEST_EQUAL(spec.getInstrumentSettings().getScanMode(),InstrumentSettings::ScanMode::MS1SPECTRUM)
    TEST_EQUAL(spec.getFloatDataArrays().size(),0)
    TEST_EQUAL(spec.getType(),SpectrumSettings::SpectrumType::CENTROID)
    TEST_REAL_SIMILAR(spec.getRT(),5.1)
    TEST_REAL_SIMILAR(spec.getDriftTime(),7.1)
    TEST_EQUAL(spec.getDriftTimeUnit() == DriftTimeUnit::MILLISECOND, true)
    TEST_EQUAL(spec.getInstrumentSettings().getScanWindows().size(),1)
    TEST_REAL_SIMILAR(spec.getInstrumentSettings().getScanWindows()[0].begin,400.0)
    TEST_REAL_SIMILAR(spec.getInstrumentSettings().getScanWindows()[0].end,1800.0)
    TEST_STRING_EQUAL(spec.getAcquisitionInfo().getMethodOfCombination(),"median of spectra")
    TEST_EQUAL(spec.getAcquisitionInfo().size(),2)
    TEST_EQUAL(spec.getAcquisitionInfo()[0].getIdentifier(),"4711")
    TEST_STRING_EQUAL(spec.getAcquisitionInfo()[0].getMetaValue("source_file_name"),"ac.dta")
    TEST_STRING_EQUAL(spec.getAcquisitionInfo()[0].getMetaValue("source_file_path"),"file:///F:/data/Exp02")
    TEST_EQUAL(spec.getAcquisitionInfo()[1].getIdentifier(),"4712")
    TEST_EQUAL(spec.getSourceFile()==SourceFile(),true)
    //ids
    TEST_STRING_EQUAL(spec.getNativeID(),"index=0")
    TEST_STRING_EQUAL(spec.getMetaValue("maldi_spot_id"),"M0")
    //precursors
    TEST_EQUAL(spec.getPrecursors().size(),0)
    TEST_EQUAL(spec.getProducts().size(),0)
    //data processing
    TEST_EQUAL(spec.getDataProcessing().size(),2)
    TEST_EQUAL(spec.getDataProcessing()[0]->getSoftware().getName(),"Xcalibur")
    TEST_EQUAL(spec.getDataProcessing()[0]->getSoftware().getVersion(),"2.0.5")
    TEST_EQUAL(spec.getDataProcessing()[0]->getProcessingActions().size(),2)
    TEST_EQUAL(spec.getDataProcessing()[0]->getProcessingActions().count(DataProcessing::DEISOTOPING),1)
    TEST_EQUAL(spec.getDataProcessing()[0]->getProcessingActions().count(DataProcessing::CHARGE_DECONVOLUTION),1)
    TEST_STRING_EQUAL(spec.getDataProcessing()[0]->getCompletionTime().get(),"2001-02-03 04:05:00")
    TEST_REAL_SIMILAR(double(spec.getDataProcessing()[0]->getMetaValue("low_intensity_threshold")),5.9)
    TEST_REAL_SIMILAR(double(spec.getDataProcessing()[0]->getMetaValue("high_intensity_threshold")),10.9)
    TEST_EQUAL(spec.getDataProcessing()[0]->isMetaEmpty(),false)
    TEST_EQUAL(spec.getDataProcessing()[1]->getSoftware().getName(),"ProteoWizard software")
    TEST_EQUAL(spec.getDataProcessing()[1]->getSoftware().getVersion(),"1.0")
    TEST_EQUAL(spec.getDataProcessing()[1]->getProcessingActions().size(),1)
    TEST_EQUAL(spec.getDataProcessing()[1]->getProcessingActions().count(DataProcessing::CONVERSION_MZML),1)
    TEST_EQUAL(spec.getDataProcessing()[1]->isMetaEmpty(),false)
  }

  //-------------------------- spectrum 1 --------------------------
  {
    const MSSpectrum& spec = exp[1];
    //peaks
    TEST_EQUAL(spec.size(),10)
    for (Size i=0; i<10; ++i)
    {
      TEST_REAL_SIMILAR(spec[i].getMZ(),2.0*i);
      TEST_REAL_SIMILAR(spec[i].getIntensity(),20-2.0*i);
    }
    //general info
    TEST_EQUAL(spec.getMSLevel(),2)
    TEST_EQUAL(spec.getInstrumentSettings().getScanMode(),InstrumentSettings::ScanMode::MSNSPECTRUM)
    TEST_EQUAL(spec.getType(),SpectrumSettings::SpectrumType::CENTROID)
    TEST_REAL_SIMILAR(spec.getRT(),5.2)
    // in the mzML, drift time is stored in precursor only but we still create a spectrum attribute for convenience
    TEST_REAL_SIMILAR(spec.getDriftTime(),8.1)
    TEST_EQUAL(spec.getDriftTimeUnit() == DriftTimeUnit::MILLISECOND, true)
    TEST_EQUAL(spec.getInstrumentSettings().getPolarity(),IonSource::Polarity::POSITIVE)
    TEST_EQUAL(spec.getInstrumentSettings().getScanWindows().size(),3)
    TEST_REAL_SIMILAR(spec.getInstrumentSettings().getScanWindows()[0].begin,100.0)
    TEST_REAL_SIMILAR(spec.getInstrumentSettings().getScanWindows()[0].end,500.0)
    TEST_REAL_SIMILAR(spec.getInstrumentSettings().getScanWindows()[1].begin,600.0)
    TEST_REAL_SIMILAR(spec.getInstrumentSettings().getScanWindows()[1].end,1000.0)
    TEST_REAL_SIMILAR(spec.getInstrumentSettings().getScanWindows()[2].begin,1100.0)
    TEST_REAL_SIMILAR(spec.getInstrumentSettings().getScanWindows()[2].end,1500.0)
    TEST_EQUAL(spec.getAcquisitionInfo().getMethodOfCombination(),"no combination")
    TEST_EQUAL(spec.getAcquisitionInfo().size(),1)
    TEST_EQUAL(spec.getAcquisitionInfo()[0].getIdentifier(),"0")
    //meta data arrays
    TEST_EQUAL(spec.getFloatDataArrays().size(),2)
    TEST_STRING_EQUAL(spec.getFloatDataArrays()[0].getName(),"signal to noise array")
    TEST_EQUAL(spec.getFloatDataArrays()[0].size(),10)
    TEST_EQUAL(spec.getFloatDataArrays()[0].getDataProcessing().size(),1)
    TEST_EQUAL(spec.getFloatDataArrays()[0].getDataProcessing()[0]->getSoftware().getName(), "FileFilter")
    TEST_EQUAL(spec.getFloatDataArrays()[0].getDataProcessing()[0]->getSoftware().getVersion(), "1.6.1")
    TEST_EQUAL(spec.getFloatDataArrays()[0].getDataProcessing()[0]->getProcessingActions().size(), 1)
    TEST_EQUAL(spec.getFloatDataArrays()[0].getDataProcessing()[0]->getProcessingActions().count(DataProcessing::CHARGE_CALCULATION), 1)
    TEST_STRING_EQUAL(spec.getFloatDataArrays()[0].getDataProcessing()[0]->getCompletionTime().get(),"2001-02-03 04:15:00")
    TEST_STRING_EQUAL(spec.getFloatDataArrays()[1].getName(),"user-defined name")
    TEST_EQUAL(spec.getFloatDataArrays()[1].getDataProcessing().size(),0)
    TEST_EQUAL(spec.getFloatDataArrays()[1].size(),10)
    //precursors
    TEST_EQUAL(spec.getPrecursors().size(),2)
    TEST_REAL_SIMILAR(spec.getPrecursors()[0].getIntensity(),120053)
    TEST_EQUAL(spec.getPrecursors()[0].getCharge(),2)
    TEST_REAL_SIMILAR(spec.getPrecursors()[0].getMZ(),5.55)
    TEST_REAL_SIMILAR(spec.getPrecursors()[0].getDriftTime(),8.1)
    TEST_EQUAL(spec.getPrecursors()[0].getDriftTimeUnit() == DriftTimeUnit::MILLISECOND, true)
    TEST_EQUAL(spec.getPrecursors()[0].getActivationMethods().size(),2)
    TEST_EQUAL(spec.getPrecursors()[0].getActivationMethods().count(Precursor::ActivationMethod::CID),1)
    TEST_EQUAL(spec.getPrecursors()[0].getActivationMethods().count(Precursor::ActivationMethod::PD),1)
    TEST_REAL_SIMILAR(spec.getPrecursors()[0].getActivationEnergy(),35)
    TEST_REAL_SIMILAR(spec.getPrecursors()[0].getIsolationWindowLowerOffset(),6.66)
    TEST_REAL_SIMILAR(spec.getPrecursors()[0].getIsolationWindowUpperOffset(),7.77)
    TEST_EQUAL(spec.getPrecursors()[0].getPossibleChargeStates().size(),3)
    TEST_EQUAL(spec.getPrecursors()[0].getPossibleChargeStates()[0],1)
    TEST_EQUAL(spec.getPrecursors()[0].getPossibleChargeStates()[1],3)
    TEST_EQUAL(spec.getPrecursors()[0].getPossibleChargeStates()[2],4)
    TEST_REAL_SIMILAR(spec.getPrecursors()[1].getMZ(),15.55)
    TEST_REAL_SIMILAR(spec.getPrecursors()[1].getDriftTime(),-1) // none set
    TEST_EQUAL(spec.getPrecursors()[1].getDriftTimeUnit() == DriftTimeUnit::NONE, true) // none set
    TEST_REAL_SIMILAR(spec.getPrecursors()[1].getIsolationWindowLowerOffset(),16.66)
    TEST_REAL_SIMILAR(spec.getPrecursors()[1].getIsolationWindowUpperOffset(),17.77)
    TEST_EQUAL(spec.getPrecursors()[1].getActivationMethods().size(),1)
    TEST_EQUAL(spec.getPrecursors()[1].getActivationMethods().count(Precursor::ActivationMethod::ETD),1)
    TEST_REAL_SIMILAR(spec.getPrecursors()[1].getActivationEnergy(),36)
    TEST_REAL_SIMILAR(spec.getPrecursors()[1].getIntensity(),0.0f)
    TEST_EQUAL(spec.getPrecursors()[1].getCharge(),0)
    TEST_EQUAL(spec.getPrecursors()[1].getPossibleChargeStates().size(),0)
    //products
    TEST_EQUAL(spec.getProducts().size(),0)
    //source file
    TEST_STRING_EQUAL(spec.getSourceFile().getNameOfFile(),"tiny1.dta")
    TEST_STRING_EQUAL(spec.getSourceFile().getPathToFile(),"file:///F:/data/Exp01")
    TEST_STRING_EQUAL(spec.getSourceFile().getChecksum(),"81be39fb2700ab2f3c8b2234b91274968b6899b1")
    TEST_EQUAL(spec.getSourceFile().getChecksumType(),SourceFile::ChecksumType::SHA1)
    //ids
    TEST_STRING_EQUAL(spec.getNativeID(),"index=1")
    TEST_STRING_EQUAL(spec.getMetaValue("maldi_spot_id"),"M1")
    //data processing
    TEST_EQUAL(spec.getDataProcessing().size(),2)
    TEST_EQUAL(spec.getDataProcessing()[0]->getSoftware().getName(),"Xcalibur")
    TEST_EQUAL(spec.getDataProcessing()[0]->getSoftware().getVersion(),"2.0.5")
    TEST_EQUAL(spec.getDataProcessing()[0]->getProcessingActions().size(),2)
    TEST_EQUAL(spec.getDataProcessing()[0]->getProcessingActions().count(DataProcessing::DEISOTOPING),1)
    TEST_EQUAL(spec.getDataProcessing()[0]->getProcessingActions().count(DataProcessing::CHARGE_DECONVOLUTION),1)
    TEST_STRING_EQUAL(spec.getDataProcessing()[0]->getCompletionTime().get(),"2001-02-03 04:05:00")
    TEST_REAL_SIMILAR(double(spec.getDataProcessing()[0]->getMetaValue("low_intensity_threshold")),5.9)
    TEST_REAL_SIMILAR(double(spec.getDataProcessing()[0]->getMetaValue("high_intensity_threshold")),10.9)
    TEST_EQUAL(spec.getDataProcessing()[0]->isMetaEmpty(),false)
    TEST_EQUAL(spec.getDataProcessing()[1]->getSoftware().getName(),"ProteoWizard software")
    TEST_EQUAL(spec.getDataProcessing()[1]->getSoftware().getVersion(),"1.0")
    TEST_EQUAL(spec.getDataProcessing()[1]->getProcessingActions().size(),1)
    TEST_EQUAL(spec.getDataProcessing()[1]->getProcessingActions().count(DataProcessing::CONVERSION_MZML),1)
    TEST_EQUAL(spec.getDataProcessing()[1]->isMetaEmpty(),false)
  }

  //-------------------------- spectrum 2 --------------------------
  {
    const MSSpectrum& spec = exp[2];
    //peaks
    TEST_EQUAL(spec.size(),15)
    for (UInt i=0; i<15; ++i)
    {
      TEST_REAL_SIMILAR(spec[(Size)i].getMZ(),i);
      TEST_REAL_SIMILAR(spec[(Size)i].getIntensity(),15-i);
    }
    //general info
    TEST_EQUAL(spec.getMSLevel(),1)
    TEST_EQUAL(spec.getInstrumentSettings().getScanMode(),InstrumentSettings::ScanMode::MS1SPECTRUM)
    TEST_EQUAL(spec.getFloatDataArrays().size(),0)
    TEST_EQUAL(spec.getType(),SpectrumSettings::SpectrumType::CENTROID)
    TEST_REAL_SIMILAR(spec.getRT(),5.3)
    TEST_EQUAL(spec.getInstrumentSettings().getPolarity(),IonSource::Polarity::POSITIVE)
    TEST_EQUAL(spec.getInstrumentSettings().getScanWindows().size(),1)
    TEST_REAL_SIMILAR(spec.getInstrumentSettings().getScanWindows()[0].begin,400.0)
    TEST_REAL_SIMILAR(spec.getInstrumentSettings().getScanWindows()[0].end,1800.0)
    //acquisition
    TEST_STRING_EQUAL(spec.getAcquisitionInfo().getMethodOfCombination(),"median of spectra")
    TEST_EQUAL(spec.getAcquisitionInfo().size(),2)
    TEST_EQUAL(spec.getAcquisitionInfo()[0].getIdentifier(),"4711")
    TEST_EQUAL(spec.getAcquisitionInfo()[1].getIdentifier(),"4712")
    TEST_EQUAL(spec.getSourceFile()==SourceFile(),true)
    //ids
    TEST_STRING_EQUAL(spec.getNativeID(),"index=2")
    TEST_STRING_EQUAL(spec.getMetaValue("maldi_spot_id"),"M2")
    //precursors
    TEST_EQUAL(spec.getPrecursors().size(),0)
    //products
    TEST_EQUAL(spec.getProducts().size(),2)
    TEST_REAL_SIMILAR(spec.getProducts()[0].getMZ(),18.88)
    TEST_REAL_SIMILAR(spec.getProducts()[0].getIsolationWindowLowerOffset(),1.0)
    TEST_REAL_SIMILAR(spec.getProducts()[0].getIsolationWindowUpperOffset(),2.0)
    TEST_REAL_SIMILAR(spec.getProducts()[1].getMZ(),19.99)
    TEST_REAL_SIMILAR(spec.getProducts()[1].getIsolationWindowLowerOffset(),3.0)
    TEST_REAL_SIMILAR(spec.getProducts()[1].getIsolationWindowUpperOffset(),4.0)
    //data processing
    TEST_EQUAL(spec.getDataProcessing().size(),1)
    TEST_EQUAL(spec.getDataProcessing()[0]->getSoftware().getName(),"Xcalibur")
    TEST_EQUAL(spec.getDataProcessing()[0]->getSoftware().getVersion(),"2.0.5")
    TEST_EQUAL(spec.getDataProcessing()[0]->getProcessingActions().size(),2)
    TEST_EQUAL(spec.getDataProcessing()[0]->getProcessingActions().count(DataProcessing::DEISOTOPING),1)
    TEST_EQUAL(spec.getDataProcessing()[0]->getProcessingActions().count(DataProcessing::CHARGE_DECONVOLUTION),1)
    TEST_STRING_EQUAL(spec.getDataProcessing()[0]->getCompletionTime().get(),"2001-02-03 04:05:00")
    TEST_REAL_SIMILAR(double(spec.getDataProcessing()[0]->getMetaValue("low_intensity_threshold")),5.9)
    TEST_REAL_SIMILAR(double(spec.getDataProcessing()[0]->getMetaValue("high_intensity_threshold")),10.9)
    TEST_EQUAL(spec.getDataProcessing()[0]->isMetaEmpty(),false)
  }

  //-------------------------- spectrum 3 (no peaks) --------------------------
  {
    const MSSpectrum& spec = exp[3];
    //peaks
    TEST_EQUAL(spec.size(),0)
    //general info
    TEST_EQUAL(spec.getMSLevel(),1)
    TEST_REAL_SIMILAR(spec.getRT(),5.4)
    TEST_EQUAL(spec.getInstrumentSettings().getScanMode(),InstrumentSettings::ScanMode::MS1SPECTRUM)
    TEST_EQUAL(spec.getInstrumentSettings().getZoomScan(),true)
    TEST_EQUAL(spec.getFloatDataArrays().size(),0)
    TEST_EQUAL(spec.getType(),SpectrumSettings::SpectrumType::PROFILE)
    TEST_EQUAL(spec.getInstrumentSettings().getScanWindows().size(),1)
    TEST_REAL_SIMILAR(spec.getInstrumentSettings().getScanWindows()[0].begin,110.0)
    TEST_REAL_SIMILAR(spec.getInstrumentSettings().getScanWindows()[0].end,905.0)
    TEST_STRING_EQUAL(spec.getAcquisitionInfo().getMethodOfCombination(),"no combination")
    TEST_EQUAL(spec.getAcquisitionInfo().size(),1)
    TEST_EQUAL(spec.getAcquisitionInfo()[0].getIdentifier(),"0")
    //ids
    TEST_STRING_EQUAL(spec.getNativeID(),"index=3")
    TEST_EQUAL(spec.metaValueExists("maldi_spot_id"),false)
    //precursors
    TEST_EQUAL(spec.getPrecursors().size(),0)
    TEST_EQUAL(spec.getProducts().size(),0)
    //data processing
    TEST_EQUAL(spec.getDataProcessing().size(),1)
    TEST_EQUAL(spec.getDataProcessing()[0]->getSoftware().getName(),"ProteoWizard software")
    TEST_EQUAL(spec.getDataProcessing()[0]->getSoftware().getVersion(),"1.0")
    TEST_EQUAL(spec.getDataProcessing()[0]->getProcessingActions().size(),1)
    TEST_EQUAL(spec.getDataProcessing()[0]->getProcessingActions().count(DataProcessing::CONVERSION_MZML),1)
    TEST_EQUAL(spec.getDataProcessing()[0]->isMetaEmpty(),false)

  }

  //-------------------------- userParam --------------------------
  //run
  TEST_STRING_EQUAL(exp.getMetaValue("mzml_id"),"document_id")
  TEST_EQUAL(exp.getMetaValue("flag").valueType(),DataValue::STRING_VALUE)
  TEST_STRING_EQUAL(exp.getMetaValue("flag"),"")
  TEST_EQUAL(exp.getMetaValue("string").valueType(),DataValue::STRING_VALUE)
  TEST_STRING_EQUAL(exp.getMetaValue("string"),"bla")
  TEST_EQUAL(exp.getMetaValue("float").valueType(),DataValue::DOUBLE_VALUE)
  TEST_REAL_SIMILAR((double)exp.getMetaValue("float"),5.11)
  TEST_EQUAL(exp.getMetaValue("int").valueType(),DataValue::INT_VALUE)
  TEST_EQUAL((Int)exp.getMetaValue("int"),5)
  //instrumentConfiguration
  TEST_EQUAL(exp.getInstrument().getIonOptics(),Instrument::IonOpticsType::MAGNETIC_DEFLECTION)
  TEST_STRING_EQUAL(exp.getInstrument().getMetaValue("name"),"instrumentConfiguration")
  TEST_STRING_EQUAL(exp.getInstrument().getIonSources()[0].getMetaValue("name"),"source1")
  TEST_STRING_EQUAL(exp.getInstrument().getIonSources()[1].getMetaValue("name"),"source2")
  TEST_STRING_EQUAL(exp.getInstrument().getMassAnalyzers()[0].getMetaValue("name"),"analyzer1")
  TEST_STRING_EQUAL(exp.getInstrument().getMassAnalyzers()[1].getMetaValue("name"),"analyzer2")
  TEST_STRING_EQUAL(exp.getInstrument().getIonDetectors()[0].getMetaValue("name"),"detector1")
  TEST_STRING_EQUAL(exp.getInstrument().getIonDetectors()[1].getMetaValue("name"),"detector2")
  //sample
  TEST_STRING_EQUAL(exp.getSample().getMetaValue("name"),"sample")
  TEST_STRING_EQUAL(exp.getSample().getMetaValue("brenda source tissue"),"cardiac muscle")
  TEST_STRING_EQUAL(exp.getSample().getMetaValue("GO cellular component"),"nucleus")
  TEST_STRING_EQUAL(exp.getSample().getMetaValue("cellular quality"),"11.11")
  //contact
  TEST_STRING_EQUAL(exp.getContacts()[0].getMetaValue("name"),"contact1")
  TEST_STRING_EQUAL(exp.getContacts()[1].getMetaValue("name"),"Pirate")
  //spectrum
  TEST_STRING_EQUAL((std::string)exp[0].getMetaValue("sdname"),"spectrumdescription1")
  TEST_STRING_EQUAL((std::string)exp[1].getMetaValue("sdname"),"spectrumdescription2")
  TEST_STRING_EQUAL((std::string)exp[2].getMetaValue("sdname"),"spectrumdescription3")
  TEST_STRING_EQUAL((std::string)exp[3].getMetaValue("sdname"),"spectrumdescription4")
  TEST_STRING_EQUAL((std::string)exp[0].getMetaValue("mzname"),"mzarray1")
  TEST_STRING_EQUAL((std::string)exp[0].getMetaValue("itname"),"itarray1")
  TEST_STRING_EQUAL((std::string)exp[1].getMetaValue("mzname"),"mzarray2")
  TEST_STRING_EQUAL((std::string)exp[1].getMetaValue("itname"),"itarray2")
  //binaryDataArray
  TEST_STRING_EQUAL((std::string)exp[1].getFloatDataArrays()[0].getMetaValue("name"),"binaryDataArray_sn")
  TEST_STRING_EQUAL((std::string)exp[1].getFloatDataArrays()[0].getMetaValue("name2"),"binaryDataArray_sn2")
  TEST_STRING_EQUAL((std::string)exp[1].getFloatDataArrays()[1].getMetaValue("name"),"binaryDataArray_c")
  TEST_STRING_EQUAL(StringUtils::toStr(exp[1].getFloatDataArrays()[1].getMetaValue("name2")),"")
  //acquisition list
  TEST_STRING_EQUAL((std::string)exp[0].getAcquisitionInfo().getMetaValue("name"),"acquisition_list")
  //acquisition
  TEST_STRING_EQUAL((std::string)exp[0].getAcquisitionInfo()[0].getMetaValue("name"),"acquisition1")
  TEST_STRING_EQUAL((std::string)exp[0].getAcquisitionInfo()[1].getMetaValue("name"),"acquisition2")
  //source file
  TEST_STRING_EQUAL(exp.getSourceFiles()[0].getMetaValue("name"),"sourcefile1")
  TEST_STRING_EQUAL((std::string)exp[1].getSourceFile().getMetaValue("name"),"sourcefile4")
  //data processing
  TEST_STRING_EQUAL(exp[0].getDataProcessing()[0]->getMetaValue("p1").toString(),"value1")
  TEST_STRING_EQUAL(exp[0].getDataProcessing()[1]->getMetaValue("p2").toString(),"value2")
  TEST_STRING_EQUAL(exp[1].getDataProcessing()[0]->getMetaValue("p1").toString(),"value1")
  TEST_STRING_EQUAL(exp[1].getDataProcessing()[1]->getMetaValue("p2").toString(),"value2")
  TEST_STRING_EQUAL(exp[2].getDataProcessing()[0]->getMetaValue("p1").toString(),"value1")
  TEST_STRING_EQUAL(exp[3].getDataProcessing()[0]->getMetaValue("p2").toString(),"value2")
  TEST_STRING_EQUAL(exp[1].getFloatDataArrays()[0].getDataProcessing()[0]->getMetaValue("p3").toString(),"value3")
  //precursor
  TEST_STRING_EQUAL(exp[1].getPrecursors()[0].getMetaValue("iwname").toString(),"isolationwindow1")
  TEST_STRING_EQUAL(exp[1].getPrecursors()[0].getMetaValue("siname").toString(),"selectedion1")
  TEST_STRING_EQUAL(exp[1].getPrecursors()[0].getMetaValue("acname").toString(),"activation1")
  TEST_STRING_EQUAL(exp[1].getPrecursors()[1].getMetaValue("acname").toString(),"activation2")
  TEST_STRING_EQUAL(exp[1].getPrecursors()[1].getMetaValue("iwname").toString(),"isolationwindow2")
  //product
  TEST_STRING_EQUAL(exp[2].getProducts()[0].getMetaValue("iwname").toString(),"isolationwindow3")
  TEST_STRING_EQUAL(exp[2].getProducts()[1].getMetaValue("iwname").toString(),"isolationwindow4")
  //scan window
  TEST_STRING_EQUAL((std::string)exp[0].getInstrumentSettings().getScanWindows()[0].getMetaValue("name"),"scanwindow1")
  //-------------------------- cvParam (but no member => meta data)--------------------------
  //general
  TEST_STRING_EQUAL(exp.getSample().getMetaValue("sample batch"),"4.4")
  //spectrum 1
  TEST_REAL_SIMILAR((double)exp[0].getMetaValue("elution time (seconds)"),55.11)
  TEST_REAL_SIMILAR((double)exp[0].getMetaValue("lowest observed m/z"),400.39)
  TEST_REAL_SIMILAR((double)exp[0].getMetaValue("highest observed m/z"),1795.56)
  TEST_REAL_SIMILAR((double)exp[0].getMetaValue("lowest observed wavelength"),500.39)
  TEST_REAL_SIMILAR((double)exp[0].getMetaValue("highest observed wavelength"),795.56)
  TEST_REAL_SIMILAR((double)exp[0].getMetaValue("base peak m/z"),445.347)
  TEST_REAL_SIMILAR((double)exp[0].getMetaValue("base peak intensity"),120054)
  TEST_REAL_SIMILAR((double)exp[0].getMetaValue("total ion current"),16675500)
  TEST_STRING_EQUAL((std::string)exp[0].getMetaValue("spectrum title"),"title")
  TEST_STRING_EQUAL((std::string)exp[0].getMetaValue("peak list scans"),"15 scans")
  TEST_STRING_EQUAL((std::string)exp[0].getMetaValue("peak list raw scans"),"16 scans")

  TEST_STRING_EQUAL((std::string)exp[0].getMetaValue("mass resolution"),"4.3")
  TEST_REAL_SIMILAR((double)exp[0].getMetaValue("analyzer scan offset"),-4.5)
  TEST_REAL_SIMILAR((double)exp[0].getMetaValue("dwell time"),123.45)
  TEST_STRING_EQUAL((std::string)exp[0].getMetaValue("filter string"),"+ c NSI Full ms [ 400.00-1800.00]")
  TEST_STRING_EQUAL((std::string)exp[0].getMetaValue("preset scan configuration"),"3 abc")
  TEST_REAL_SIMILAR((double)exp[0].getMetaValue("scan rate"),17.17)
  //spectrum 2
  TEST_STRING_EQUAL((std::string)exp[1].getMetaValue("mass resolution"),"4.1")
  TEST_STRING_EQUAL((std::string)exp[1].getPrecursors()[0].getMetaValue("collision gas"), "Argon")
  TEST_STRING_EQUAL((std::string)exp[1].getPrecursors()[0].getMetaValue("buffer gas"), "Krypton")
  TEST_STRING_EQUAL((std::string)exp[1].getPrecursors()[0].getMetaValue("source_file_name"),"pr.dta")
  TEST_STRING_EQUAL((std::string)exp[1].getPrecursors()[0].getMetaValue("source_file_path"),"file:///F:/data/Exp03")

  /////////////////////// TESTING SPECIAL CASES ///////////////////////

  //load a second time to make sure everything is re-initialized correctly
  PeakMap exp2;
  file.load(OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML"),exp2);
  TEST_EQUAL(exp==exp2,true)

  //load minimal file
  PeakMap exp3;
  file.load(OPENMS_GET_TEST_DATA_PATH("MzMLFile_2_minimal.mzML"),exp3);
  TEST_EQUAL(exp3.size(), 0)

  //load file with huge CDATA and whitespaces in CDATA
  PeakMap exp4;
  file.load(OPENMS_GET_TEST_DATA_PATH("MzMLFile_5_long.mzML"), exp4);
  TEST_EQUAL(exp4.size(), 1)
  TEST_EQUAL(exp4[0].size(), 997530)

  //test 32/64 bit floats, 32/64 bit integer, null terminated strings, zlib compression
  PeakMap exp_ucomp;
  STATUS("Reading uncompressed...")
  file.load(OPENMS_GET_TEST_DATA_PATH("MzMLFile_6_uncompressed.mzML"), exp_ucomp);
  STATUS("Reading uncompressed done.")
  PeakMap exp_comp;
  STATUS("Reading compressed...")
  file.load(OPENMS_GET_TEST_DATA_PATH("MzMLFile_6_compressed.mzML"), exp_comp);
  STATUS("Reading compressed done.")
  TEST_EQUAL(exp_ucomp.size(), exp_comp.size())
  for (Size s = 0; s < exp_ucomp.size(); ++s)
  {
    //check if the same number of peak and meta data arrays is present
    TEST_EQUAL(exp_ucomp[s].size(),exp_comp[s].size())
    TEST_EQUAL(exp_ucomp[s].getFloatDataArrays().size(),exp_comp[s].getFloatDataArrays().size())
    TEST_EQUAL(exp_ucomp[s].getIntegerDataArrays().size(),exp_comp[s].getIntegerDataArrays().size())
    TEST_EQUAL(exp_ucomp[s].getStringDataArrays().size(),exp_comp[s].getStringDataArrays().size())
    //check content of peak array
    for (Size p = 0; p < exp_ucomp[s].size(); ++p)
    {
      TEST_REAL_SIMILAR(exp_ucomp[s][p].getMZ(),exp_comp[s][p].getMZ())
        TEST_REAL_SIMILAR(exp_ucomp[s][p].getIntensity(),exp_comp[s][p].getIntensity())
    }
    //check content of float arrays
    for (Size a = 0; a < exp_ucomp[s].getFloatDataArrays().size(); ++a)
    {
      for (Size m = 0; m < exp_ucomp[s].getFloatDataArrays()[a].size(); ++m)
      {
        TEST_REAL_SIMILAR(exp_ucomp[s].getFloatDataArrays()[a][m],exp_comp[s].getFloatDataArrays()[a][m])
      }
    }
    //check content of integer arrays
    for (Size a = 0; a < exp_ucomp[s].getIntegerDataArrays().size(); ++a)
    {
      for (Size m = 0; m < exp_ucomp[s].getIntegerDataArrays()[a].size(); ++m)
      {
        TEST_EQUAL(exp_ucomp[s].getIntegerDataArrays()[a][m],exp_comp[s].getIntegerDataArrays()[a][m])
      }
    }
    //check content of string arrays
    for (Size a = 0; a < exp_ucomp[s].getStringDataArrays().size(); ++a)
    {
      for (Size m = 0; m < exp_ucomp[s].getStringDataArrays()[a].size(); ++m)
      {
        TEST_STRING_EQUAL(exp_ucomp[s].getStringDataArrays()[a][m],exp_comp[s].getStringDataArrays()[a][m])
      }
    }
  }

  //Testing gzip compression of a whole file
  PeakMap exp_whole_comp;
  file.load(OPENMS_GET_TEST_DATA_PATH("MzMLFile_6_uncompressed.mzML.gz"),exp_whole_comp);
  TEST_EQUAL(exp_ucomp.size(),exp_whole_comp.size())
  for (Size s=0; s< exp_ucomp.size(); ++s)
  {
    //check if the same number of peak and meta data arrays is present
    TEST_EQUAL(exp_ucomp[s].size(),exp_whole_comp[s].size())
      TEST_EQUAL(exp_ucomp[s].getFloatDataArrays().size(),exp_whole_comp[s].getFloatDataArrays().size())
      TEST_EQUAL(exp_ucomp[s].getIntegerDataArrays().size(),exp_whole_comp[s].getIntegerDataArrays().size())
      TEST_EQUAL(exp_ucomp[s].getStringDataArrays().size(),exp_whole_comp[s].getStringDataArrays().size())
      //check content of peak array
      for (Size p=0; p< exp_ucomp[s].size(); ++p)
      {
        TEST_REAL_SIMILAR(exp_ucomp[s][p].getMZ(),exp_whole_comp[s][p].getMZ())
        TEST_REAL_SIMILAR(exp_ucomp[s][p].getIntensity(),exp_whole_comp[s][p].getIntensity())
      }
    //check content of float arrays
    for (Size a=0; a<exp_ucomp[s].getFloatDataArrays().size(); ++a)
    {
      for (Size m=0; m< exp_ucomp[s].getFloatDataArrays()[a].size(); ++m)
      {
        TEST_REAL_SIMILAR(exp_ucomp[s].getFloatDataArrays()[a][m],exp_whole_comp[s].getFloatDataArrays()[a][m])
      }
    }
    //check content of integer arrays
    for (Size a=0; a<exp_ucomp[s].getIntegerDataArrays().size(); ++a)
    {
      for (Size m=0; m< exp_ucomp[s].getIntegerDataArrays()[a].size(); ++m)
      {
        TEST_EQUAL(exp_ucomp[s].getIntegerDataArrays()[a][m],exp_whole_comp[s].getIntegerDataArrays()[a][m])
      }
    }
    //check content of string arrays
    for (Size a=0; a<exp_ucomp[s].getStringDataArrays().size(); ++a)
    {
      for (Size m=0; m< exp_ucomp[s].getStringDataArrays()[a].size(); ++m)
      {
        TEST_STRING_EQUAL(exp_ucomp[s].getStringDataArrays()[a][m],exp_whole_comp[s].getStringDataArrays()[a][m])
      }
    }
  }

  //Testing bzip2 compression of a whole file
  PeakMap exp_bz;
  file.load(OPENMS_GET_TEST_DATA_PATH("MzMLFile_6_uncompressed.mzML.bz2"),exp_bz);
  TEST_EQUAL(exp_ucomp.size(),exp_bz.size())
  for (Size s=0; s< exp_ucomp.size(); ++s)
  {
    //check if the same number of peak and meta data arrays is present
    TEST_EQUAL(exp_ucomp[s].size(),exp_bz[s].size())
    TEST_EQUAL(exp_ucomp[s].getFloatDataArrays().size(),exp_bz[s].getFloatDataArrays().size())
    TEST_EQUAL(exp_ucomp[s].getIntegerDataArrays().size(),exp_bz[s].getIntegerDataArrays().size())
    TEST_EQUAL(exp_ucomp[s].getStringDataArrays().size(),exp_bz[s].getStringDataArrays().size())
    //check content of peak array
    for (Size p=0; p< exp_ucomp[s].size(); ++p)
    {
      TEST_REAL_SIMILAR(exp_ucomp[s][p].getMZ(),exp_bz[s][p].getMZ())
      TEST_REAL_SIMILAR(exp_ucomp[s][p].getIntensity(),exp_bz[s][p].getIntensity())
    }
    //check content of float arrays
    for (Size a=0; a<exp_ucomp[s].getFloatDataArrays().size(); ++a)
    {
      for (Size m=0; m< exp_ucomp[s].getFloatDataArrays()[a].size(); ++m)
      {
        TEST_REAL_SIMILAR(exp_ucomp[s].getFloatDataArrays()[a][m],exp_bz[s].getFloatDataArrays()[a][m])
      }
    }
    //check content of integer arrays
    for (Size a=0; a<exp_ucomp[s].getIntegerDataArrays().size(); ++a)
    {
      for (Size m=0; m< exp_ucomp[s].getIntegerDataArrays()[a].size(); ++m)
      {
        TEST_EQUAL(exp_ucomp[s].getIntegerDataArrays()[a][m],exp_bz[s].getIntegerDataArrays()[a][m])
      }
    }
    //check content of string arrays
    for (Size a=0; a<exp_ucomp[s].getStringDataArrays().size(); ++a)
    {
      for (Size m=0; m< exp_ucomp[s].getStringDataArrays()[a].size(); ++m)
      {
        TEST_STRING_EQUAL(exp_ucomp[s].getStringDataArrays()[a][m],exp_bz[s].getStringDataArrays()[a][m])
      }
    }
  }
  //Testing corrupted files
  // Note: the following two statements will trigger the AddressSanitizer
  PeakMap exp_cor;
  TEST_EXCEPTION(Exception::ParseError,file.load(OPENMS_GET_TEST_DATA_PATH("MzMLFile_6_uncompresscor.MzML.gz"),exp_cor)) // ASan says this leaks memory
  PeakMap exp_cor2;
  TEST_EXCEPTION(Exception::ParseError,file.load(OPENMS_GET_TEST_DATA_PATH("MzMLFile_6_uncompresscor.bz2"),exp_cor2)) // ASan says this leaks memory

  {
    //Testing automated sorting of files
    PeakMap exp_inverse;
    MSSpectrum spec;
    MSChromatogram chrom;
    Peak1D sp;
    ChromatogramPeak cp;
    // create spectrum and chromatogram in inversed order
    for (Size i = 10; i != 0; --i)
    {
      sp.setMZ(i);
      spec.push_back(sp);
      cp.setRT(i);
      chrom.push_back(cp);
    }
    exp_inverse.addSpectrum(spec);
    exp_inverse.addChromatogram(chrom);
    PeakMap exp_sorted(exp_inverse);
    exp_sorted.sortSpectra(true);
    exp_sorted.sortChromatograms(true);
    MzMLFile file;
    std::string tmp_filename;
    NEW_TMP_FILE(tmp_filename);
    TEST_EQUAL(exp_inverse.getSpectrum(0).isSorted(), false);
    TEST_EQUAL(exp_inverse.getChromatogram(0).isSorted(), false);
    file.store(tmp_filename, exp_inverse);
    PeakMap exp_sorted_on_load;
    file.load(tmp_filename, exp_sorted_on_load);
    TEST_EQUAL(exp_sorted_on_load.getSpectrum(0).isSorted(), true);
    TEST_EQUAL(exp_sorted_on_load.getChromatogram(0).isSorted(), true);
  }
}
END_SECTION

START_SECTION([EXTRA] load only meta data)
{
  MzMLFile file;
  file.getOptions().setMetadataOnly(true);
  PeakMap exp;
  file.load(OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML"),exp);

  TEST_EQUAL(exp.size(),0)
  TEST_EQUAL(exp.getIdentifier(),"document_accession");
  TEST_EQUAL(exp.getContacts().size(),2)
  TEST_EQUAL(exp.getSourceFiles().size(),5);
  TEST_EQUAL(exp.getInstrument().getMassAnalyzers().size(),2)
}
END_SECTION

START_SECTION([EXTRA] load with restricted MS levels)
{
  MzMLFile file;
  file.getOptions().addMSLevel(1);
  PeakMap exp;
  file.load(OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML"),exp);

  TEST_EQUAL(exp.size(),3)
  TEST_REAL_SIMILAR(exp[0].getRT(),5.1)
  TEST_REAL_SIMILAR(exp[1].getRT(),5.3)
  TEST_REAL_SIMILAR(exp[2].getRT(),5.4)
}
END_SECTION

START_SECTION([EXTRA] load with the peaks of chosen MS levels skipped)
{
  // the spectra of a skipped level as with fill data off, the others as in a full load; all in file order
  const std::string file_name = OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML");
  PeakMap full, no_peaks;
  MzMLFile file;
  file.load(file_name, full);
  file.getOptions().setFillData(false);
  file.load(file_name, no_peaks);
  Size ms1_with_peaks = 0, ms2 = 0;
  for (const MSSpectrum& s : full)
  {
    ms1_with_peaks += s.getMSLevel() == 1 && !s.empty();
    ms2 += s.getMSLevel() == 2;
  }
  TEST_EQUAL(ms1_with_peaks > 0 && ms2 > 0, true)
  for (const Int skipped : {1, 2})
  {
    MzMLFile skipping;
    skipping.getOptions().setSkipPeaksMSLevels({skipped});
    PeakMap exp;
    skipping.load(file_name, exp);
    // ... and streamed
    PeakMap streamed;
    MSDataTransformingConsumer consumer;
    consumer.setSpectraProcessingFunc([&streamed](MSSpectrum& s) { streamed.addSpectrum(s); });
    skipping.transform(file_name, &consumer);
    TEST_EQUAL(exp.size(), full.size())
    TEST_EQUAL(streamed.size(), full.size())
    ABORT_IF(exp.size() != full.size() || streamed.size() != full.size())
    for (Size i = 0; i < full.size(); ++i)
    {
      const MSSpectrum& expected = Int(full[i].getMSLevel()) == skipped ? no_peaks[i] : full[i];
      TEST_EQUAL(exp[i] == expected, true)
      TEST_EQUAL(streamed[i] == expected, true)
    }
    TEST_EQUAL(exp.getNrChromatograms(), full.getNrChromatograms()) // chromatograms are not affected
    ABORT_IF(exp.getNrChromatograms() != full.getNrChromatograms())
    for (Size i = 0; i < full.getNrChromatograms(); ++i) { TEST_EQUAL(exp.getChromatogram(i) == full.getChromatogram(i), true) }
  }
}
END_SECTION

START_SECTION([EXTRA] load with restricted RT range)
{
  MzMLFile file;
  file.getOptions().setRTRange(makeRange(5.15,5.35));
  PeakMap exp;
  file.load(OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML"),exp);
  TEST_EQUAL(exp.size(),2)
  TEST_REAL_SIMILAR(exp[0].getRT(),5.2)
  TEST_REAL_SIMILAR(exp[1].getRT(),5.3)
}
END_SECTION

START_SECTION([EXTRA] load with restricted m/z range)
{
  MzMLFile file;
  file.getOptions().setMZRange(makeRange(6.5,9.5));
  PeakMap exp;
  file.load(OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML"),exp);

  TEST_EQUAL(exp.size(),4)
  TEST_EQUAL(exp[0].size(),3)
  TEST_REAL_SIMILAR(exp[0][0].getMZ(),7.0)
  TEST_REAL_SIMILAR(exp[0][1].getMZ(),8.0)
  TEST_REAL_SIMILAR(exp[0][2].getMZ(),9.0)
  TEST_EQUAL(exp[1].size(),1)
  TEST_REAL_SIMILAR(exp[1][0].getMZ(),8.0)
  TEST_EQUAL(exp[2].size(),3)
  TEST_REAL_SIMILAR(exp[2][0].getMZ(),7.0)
  TEST_REAL_SIMILAR(exp[2][1].getMZ(),8.0)
  TEST_REAL_SIMILAR(exp[2][2].getMZ(),9.0)
  TEST_EQUAL(exp[3].size(),0)
}
END_SECTION

START_SECTION([EXTRA] load intensity range)
{
  MzMLFile file;
  file.getOptions().setIntensityRange(makeRange(6.5,9.5));
  PeakMap exp;
  file.load(OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML"),exp);

  TEST_EQUAL(exp.size(),4)
  TEST_EQUAL(exp[0].size(),3)
  TEST_REAL_SIMILAR(exp[0][0].getIntensity(),9.0)
  TEST_REAL_SIMILAR(exp[0][1].getIntensity(),8.0)
  TEST_REAL_SIMILAR(exp[0][2].getIntensity(),7.0)
  TEST_EQUAL(exp[1].size(),1)
  TEST_REAL_SIMILAR(exp[1][0].getIntensity(),8.0)
  TEST_EQUAL(exp[2].size(),3)
  TEST_REAL_SIMILAR(exp[2][0].getIntensity(),9.0)
  TEST_REAL_SIMILAR(exp[2][1].getIntensity(),8.0)
  TEST_REAL_SIMILAR(exp[2][2].getIntensity(),7.0)
  TEST_EQUAL(exp[3].size(),0)
}
END_SECTION

START_SECTION([EXTRA] load xsd:integer types)
{
  MzMLFile file;
  PeakMap exp;
  // just load without crashing...
  file.load(OPENMS_GET_TEST_DATA_PATH("MzMLFile_xsd-ranges.mzML"), exp);
  NOT_TESTABLE
}
END_SECTION

// Loading from an HTTP server needs network access: set OPENMS_TEST_HTTP_URL to the URL of a copy of MzMLFile_1.mzML
// (or of a gzip/bzip2 compressed copy), e.g. https://raw.githubusercontent.com/OpenMS/OpenMS/develop/src/tests/class_tests/openms/data/MzMLFile_1.mzML
START_SECTION([EXTRA] load from HTTP URL)
{
  MzMLFile file;
  PeakMap exp;
  // a server that cannot be reached is a load error (port 1 on the local host: no network access needed)
  TEST_EXCEPTION(Exception::ParseError, file.load("http://127.0.0.1:1/run.mzML", exp))
  // the error does not name the credentials of the URL
  TEST_EXCEPTION_WITH_MESSAGE(Exception::ParseError, file.load("http://user:secret@127.0.0.1:1/run.mzML?token=1", exp),
                              "IOException: IO error for file 'http://127.0.0.1:1/run.mzML' in: http://127.0.0.1:1/run.mzML")
  const char* url = std::getenv("OPENMS_TEST_HTTP_URL");
  if (url != nullptr)
  {
    PeakMap local, remote;
    file.load(OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML"), local);
    file.load(url, remote);
    TEST_EQUAL(remote.size(), local.size())
    TEST_EQUAL(remote.getChromatograms().size(), local.getChromatograms().size())
    TEST_TRUE(remote.getSpectra() == local.getSpectra())
    TEST_EQUAL(remote.getLoadedFilePath(), url)
  }
}
END_SECTION

START_SECTION((template <typename MapType> void store(const std::string& filename, const MapType& map) const))
{
  MzMLFile file;

  //test with full file
  {
    //load map
    PeakMap exp_original;
    file.load(OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML"), exp_original);
    //store map
    std::string tmp_filename;
    NEW_TMP_FILE(tmp_filename);
    file.store(tmp_filename, exp_original);
    //load written map
    PeakMap exp;
    file.load(tmp_filename, exp);
    //test if everything worked
    TEST_TRUE(exp == exp_original)
    //NOTE: If it does not work, use this code to find out where the difference is
    TEST_EQUAL(exp.size() == exp_original.size(), true)
    TEST_EQUAL(exp.ExperimentalSettings::operator==(exp_original), true)
    TEST_EQUAL(exp[0].SpectrumSettings::operator==(exp_original[0]), true)
    TEST_EQUAL(exp[0] == exp_original[0], true)
    TEST_EQUAL(exp[1].SpectrumSettings::operator==(exp_original[1]), true)
    TEST_EQUAL(exp[1] == exp_original[1], true)
    TEST_EQUAL(exp[2].SpectrumSettings::operator==(exp_original[2]), true)
    TEST_EQUAL(exp[2] == exp_original[2], true)
    TEST_EQUAL(exp[3].SpectrumSettings::operator==(exp_original[3]), true)
    TEST_EQUAL(exp[3] == exp_original[3], true)
    TEST_EQUAL(exp.getChromatograms().size(), exp_original.getChromatograms().size());
    TEST_EQUAL(exp.getChromatograms() == exp_original.getChromatograms(), true);
  }

  //test with empty map
  {

    PeakMap empty, exp;

    std::string tmp_filename;
    NEW_TMP_FILE(tmp_filename);
    file.store(tmp_filename,empty);
    file.load(tmp_filename,exp);
    TEST_EQUAL(exp==empty,true)
  }

  //test with one empty spectrum
  {
    PeakMap empty, exp;
    empty.resize(1);
    empty[0].setRT(17.1234);

    //this will be set when writing (forced by mzML)
    empty[0].setNativeID("spectrum=0");
    empty[0].getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::MS1SPECTRUM);
    empty[0].getDataProcessing().emplace_back( new DataProcessing() );
    empty[0].getDataProcessing()[0]->getProcessingActions().insert(DataProcessing::CONVERSION_MZML);
    empty[0].getAcquisitionInfo().setMethodOfCombination("no combination");
    empty[0].getAcquisitionInfo().resize(1);

    std::string tmp_filename;
    NEW_TMP_FILE(tmp_filename);    

    file.store(tmp_filename,empty);
    file.load(tmp_filename,exp);

    TEST_EQUAL(exp == empty,true)

    //NOTE: If it does not work, use this code to find out where the difference is
    //    TEST_EQUAL(exp.size()==empty.size(),true)
    //    TEST_EQUAL(exp.ExperimentalSettings::operator==(empty),true)
    //    TEST_EQUAL(exp[0].SpectrumSettings::operator==(empty[0]),true)
    //    TEST_EQUAL(exp[0]==empty[0],true);
  }

  //test 32/64 bit floats, 32/64 bit integer, null terminated strings, zlib compression
  {
    //load map
    PeakMap exp_original;
    file.load(OPENMS_GET_TEST_DATA_PATH("MzMLFile_6_uncompressed.mzML"),exp_original);
    //store map
    std::string tmp_filename;
    NEW_TMP_FILE(tmp_filename);
    file.getOptions().setCompression(true);
    file.store(tmp_filename,exp_original);
    //load written map
    PeakMap exp;
    file.load(tmp_filename,exp);
    //test if everything worked
    TEST_EQUAL(exp == exp_original,true)
  }

}
END_SECTION

START_SECTION([EXTRA] load and store zstd compressed binary data arrays)
{
  MzMLFile file;

  // externally generated file (Python numpy + zstandard) using all zstd compression variants
  PeakMap exp;
  file.load(OPENMS_GET_TEST_DATA_PATH("MzMLFile_zstd.mzML"), exp);
  TEST_EQUAL(exp.size(), 2)
  ABORT_IF(exp.size() != 2)
  TEST_EQUAL(exp[0].size(), 5)
  ABORT_IF(exp[0].size() != 5)
  const std::vector<double> mz = {100.5, 200.25, 300.125, 400.0, 500.0625}; // byte-shuffled zstd
  const std::vector<double> intensity = {10, 20, 10, 30, 20}; // dictionary-encoded zstd
  for (Size i = 0; i < mz.size(); ++i)
  {
    TEST_REAL_SIMILAR(exp[0][i].getMZ(), mz[i])
    TEST_REAL_SIMILAR(exp[0][i].getIntensity(), intensity[i])
  }
  TEST_EQUAL(exp[0].getFloatDataArrays().size(), 1)
  ABORT_IF(exp[0].getFloatDataArrays().size() != 1)
  TEST_EQUAL(exp[0].getFloatDataArrays()[0].getName(), "float values")
  TEST_EQUAL(exp[0].getFloatDataArrays()[0].size(), 5)
  ABORT_IF(exp[0].getFloatDataArrays()[0].size() != 5)
  TEST_REAL_SIMILAR(exp[0].getFloatDataArrays()[0][0], 0.5)
  TEST_REAL_SIMILAR(exp[0].getFloatDataArrays()[0][4], 4.5)
  TEST_EQUAL(exp[0].getIntegerDataArrays().size(), 2)
  ABORT_IF(exp[0].getIntegerDataArrays().size() != 2)
  TEST_EQUAL(exp[0].getIntegerDataArrays()[0].getName(), "int32 values")
  const std::vector<Int> int32_values = {7, -1, 7, 7, 300};
  const auto& int32_array = exp[0].getIntegerDataArrays()[0];
  TEST_EQUAL(std::vector<Int>(int32_array.begin(), int32_array.end()) == int32_values, true)
  TEST_EQUAL(exp[0].getIntegerDataArrays()[1].getName(), "int64 values")
  TEST_EQUAL(exp[0].getIntegerDataArrays()[1].size(), 5)
  ABORT_IF(exp[0].getIntegerDataArrays()[1].size() != 5)
  TEST_EQUAL(exp[0].getIntegerDataArrays()[1][2], 3)
  TEST_EQUAL(exp[0].getStringDataArrays().size(), 1)
  ABORT_IF(exp[0].getStringDataArrays().size() != 1)
  TEST_EQUAL(exp[0].getStringDataArrays()[0].size(), 3)
  ABORT_IF(exp[0].getStringDataArrays()[0].size() != 3)
  TEST_EQUAL(exp[0].getStringDataArrays()[0][0], "alpha")
  TEST_EQUAL(exp[0].getStringDataArrays()[0][2], "gamma")
  TEST_EQUAL(exp[1].size(), 0) // empty arrays
  TEST_EQUAL(exp.getChromatograms().size(), 1)
  ABORT_IF(exp.getChromatograms().size() != 1)
  TEST_EQUAL(exp.getChromatograms()[0].size(), 3)
  ABORT_IF(exp.getChromatograms()[0].size() != 3)
  TEST_REAL_SIMILAR(exp.getChromatograms()[0][1].getRT(), 2.0)
  TEST_REAL_SIMILAR(exp.getChromatograms()[0][1].getIntensity(), 200.0)

  // lossless round-trip (32/64 bit floats, 32/64 bit integers, null terminated strings)
  PeakMap exp_original;
  file.load(OPENMS_GET_TEST_DATA_PATH("MzMLFile_6_uncompressed.mzML"), exp_original);
  file.getOptions().setZstdCompression(true);
  std::string encoded;
  file.storeBuffer(encoded, exp_original);
  TEST_TRUE(StringUtils::hasSubstring(encoded, "MS:1003781")) // numeric arrays
  TEST_TRUE(StringUtils::hasSubstring(encoded, "MS:1003780")) // string arrays
  TEST_FALSE(StringUtils::hasSubstring(encoded, "MS:1000574"))
  TEST_FALSE(StringUtils::hasSubstring(encoded, "MS:1000576"))
  PeakMap exp_zstd;
  file.loadBuffer(encoded, exp_zstd);
  TEST_EQUAL(exp_zstd == exp_original, true)

  // zstd takes precedence over zlib
  file.getOptions().setCompression(true);
  std::string encoded_both;
  file.storeBuffer(encoded_both, exp_original);
  TEST_EQUAL(encoded_both, encoded)
  file.getOptions().setCompression(false);

  // numpress followed by zstd yields the same values as numpress followed by zlib
  MSNumpressCoder::NumpressConfig np_mz, np_int;
  np_mz.setCompression("linear");
  np_mz.estimate_fixed_point = true;
  np_int.setCompression("slof");
  np_int.estimate_fixed_point = true;
  file.getOptions().setNumpressConfigurationMassTime(np_mz);
  file.getOptions().setNumpressConfigurationIntensity(np_int);
  file.storeBuffer(encoded, exp_original);
  TEST_TRUE(StringUtils::hasSubstring(encoded, "MS:1003783"))
  TEST_TRUE(StringUtils::hasSubstring(encoded, "MS:1003785"))
  PeakMap exp_np_zstd;
  file.loadBuffer(encoded, exp_np_zstd);

  file.getOptions().setZstdCompression(false);
  file.getOptions().setCompression(true);
  file.storeBuffer(encoded, exp_original);
  TEST_TRUE(StringUtils::hasSubstring(encoded, "MS:1002746"))
  PeakMap exp_np_zlib;
  file.loadBuffer(encoded, exp_np_zlib);
  TEST_EQUAL(exp_np_zstd.size(), exp_np_zlib.size())
  TEST_EQUAL(exp_np_zstd == exp_np_zlib, true)

  // the same for numpress pic followed by zstd
  np_int.setCompression("pic");
  file.getOptions().setNumpressConfigurationIntensity(np_int);
  file.storeBuffer(encoded, exp_original);
  TEST_TRUE(StringUtils::hasSubstring(encoded, "MS:1002747"))
  file.loadBuffer(encoded, exp_np_zlib);
  file.getOptions().setZstdCompression(true);
  file.storeBuffer(encoded, exp_original);
  TEST_TRUE(StringUtils::hasSubstring(encoded, "MS:1003784"))
  file.loadBuffer(encoded, exp_np_zstd);
  TEST_EQUAL(exp_np_zstd.size(), exp_np_zlib.size())
  TEST_EQUAL(exp_np_zstd == exp_np_zlib, true)
}
END_SECTION

START_SECTION([EXTRA] store and load gzip and bzip2 compressed files - round-trip)
{
  // The file format is inferred from the extension before the compression
  // suffix; XMLFile::save_() compresses on the fly when the filename ends in
  // ".gz"/".bz2" and load() transparently decompresses. This verifies that a
  // store->load round-trip through a compressed file preserves the content
  // (mirrors IdXMLFile_test's compressed round-trip).
  MzMLFile file;

  PeakMap exp_original;
  file.load(OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML"), exp_original);

  // uncompressed store->load result used as the reference: this isolates
  // "does compression preserve data" from "does store/load preserve data".
  PeakMap exp_plain;
  {
    std::string tmp_plain;
    NEW_TMP_FILE(tmp_plain);
    file.store(tmp_plain, exp_original);
    file.load(tmp_plain, exp_plain);
  }

  // read the leading bytes of a file to confirm it is really compressed
  auto first_bytes = [](const std::string& fn, size_t n) -> std::string
  {
    std::ifstream is(fn.c_str(), std::ios::in | std::ios::binary);
    std::string buf(n, '\0');
    is.read(&buf[0], static_cast<std::streamsize>(n));
    buf.resize(static_cast<size_t>(is.gcount()));
    return buf;
  };

  // gzip round-trip
  {
    std::string tmp_gz;
    NEW_TMP_FILE(tmp_gz);
    tmp_gz += ".mzML.gz";
    file.store(tmp_gz, exp_original);

    // the written file must really be gzip-compressed (magic bytes 0x1f 0x8b),
    // otherwise the round-trip could pass on a plain-text file with a .gz name
    std::string magic = first_bytes(tmp_gz, 2);
    TEST_EQUAL(magic.size(), 2)
    TEST_EQUAL(static_cast<int>(static_cast<unsigned char>(magic[0])), 0x1f)
    TEST_EQUAL(static_cast<int>(static_cast<unsigned char>(magic[1])), 0x8b)

    PeakMap exp_gz;
    file.load(tmp_gz, exp_gz);
    TEST_TRUE(exp_gz == exp_plain)
  }

  // bzip2 round-trip
  {
    std::string tmp_bz2;
    NEW_TMP_FILE(tmp_bz2);
    tmp_bz2 += ".mzML.bz2";
    file.store(tmp_bz2, exp_original);

    // the written file must really be bzip2-compressed (magic bytes "BZh")
    std::string magic = first_bytes(tmp_bz2, 3);
    TEST_STRING_EQUAL(magic, "BZh")

    PeakMap exp_bz2;
    file.load(tmp_bz2, exp_bz2);
    TEST_TRUE(exp_bz2 == exp_plain)
  }

  // the suffix counts in any letter case, as it does on input and in the TOPP tools' output check
  {
    std::string tmp_gz;
    NEW_TMP_FILE(tmp_gz);
    tmp_gz += ".mzML.GZ";
    file.store(tmp_gz, exp_original);

    std::string magic = first_bytes(tmp_gz, 2);
    TEST_EQUAL(magic.size(), 2)
    TEST_EQUAL(static_cast<int>(static_cast<unsigned char>(magic[0])), 0x1f)
    TEST_EQUAL(static_cast<int>(static_cast<unsigned char>(magic[1])), 0x8b)
  }
}
END_SECTION

START_SECTION([EXTRA] the streaming mzML writer refuses compressed file names)
{
  // PlainMSDataWritingConsumer (behind FileConverter -process_lowmemory and other low-memory modes) writes
  // plain mzML, so a name that promises compression is refused before anything is written
  for (const std::string suffix : {".mzML.gz", ".mzML.BZ2", ".mzML.zip"})
  {
    std::string tmp;
    NEW_TMP_FILE(tmp);
    tmp += suffix;
    TEST_EXCEPTION(Exception::UnableToCreateFile, PlainMSDataWritingConsumer consumer(tmp))
    TEST_FALSE(File::exists(tmp))
  }

  // a plain name still works
  std::string tmp;
  NEW_TMP_FILE(tmp);
  tmp += ".mzML";
  {
    PlainMSDataWritingConsumer consumer(tmp);
    consumer.setExpectedSize(1, 0);
    MSSpectrum spec;
    spec.setRT(1.0);
    spec.push_back(Peak1D(100.0, 1.0f));
    consumer.consumeSpectrum(spec);
  }
  PeakMap exp;
  MzMLFile().load(tmp, exp);
  TEST_EQUAL(exp.size(), 1)
}
END_SECTION

START_SECTION([EXTRA] explicitly finalizing a streaming mzML checks the result)
{
  std::string path;
  NEW_TMP_FILE(path);
  {
    PlainMSDataWritingConsumer writer(path);
    writer.setExpectedSize(1, 0);
    MSSpectrum s;
    s.setNativeID("scan=1");
    s.setRT(1.0);
    s.push_back(Peak1D(111., 7.f));
    writer.consumeSpectrum(s);
    writer.finalize();
    const auto size = File::fileSize(path);
    writer.finalize();
    TEST_EQUAL(File::fileSize(path), size)
    OnDiscMSExperiment parsed;
    TEST_EQUAL(parsed.openFile(path), true)
    TEST_EQUAL(parsed.getNrSpectra(), 1)
    TEST_REAL_SIMILAR(parsed.getSpectrum(0)[0].getMZ(), 111.)
    TEST_EXCEPTION(Exception::IllegalArgument, writer.consumeSpectrum(s))
    MSChromatogram chrom;
    TEST_EXCEPTION(Exception::IllegalArgument, writer.consumeChromatogram(chrom))
  }
  // A stream can open successfully and fail only after data has been accepted.
  struct FailingWriter : MSDataWritingConsumer
  {
    using MSDataWritingConsumer::MSDataWritingConsumer;
    void processSpectrum_(MSSpectrum&) override {}
    void processChromatogram_(MSChromatogram&) override {}
    void simulateWriteFailure() { ofs_.setstate(std::ios::badbit); }
  };
  std::string failure;
  NEW_TMP_FILE(failure);
  {
    FailingWriter writer(failure);
    MSSpectrum s;
    s.setNativeID("scan=1");
    s.push_back(Peak1D(111., 7.f));
    writer.setExpectedSize(1, 0);
    writer.consumeSpectrum(s);
    writer.simulateWriteFailure();
    TEST_EXCEPTION(Exception::UnableToCreateFile, writer.finalize())
    TEST_EXCEPTION(Exception::UnableToCreateFile, writer.finalize())
  }
  // Do not schema-validate a deliberately incomplete file from this test.
  File::remove(failure);
  // Without explicit finalization a write failure must be reported during destruction.
  std::string implicit_failure;
  NEW_TMP_FILE(implicit_failure);
  std::ostringstream errors;
  {
    FailingWriter writer(implicit_failure);
    MSSpectrum s;
    s.setNativeID("scan=1");
    writer.setExpectedSize(1, 0);
    writer.consumeSpectrum(s);
    writer.simulateWriteFailure();
    OPENMS_LOG_ERROR.insert(errors);
  }
  OPENMS_LOG_ERROR.remove(errors);
  TEST_EQUAL(errors.str().find("'" + implicit_failure + "' is incomplete") != std::string::npos, true)
  File::remove(implicit_failure);
  // A regular file cannot be an output directory on any supported system.
  PlainMSDataWritingConsumer bad(path + "/child.mzML");
  TEST_EXCEPTION(Exception::UnableToCreateFile, bad.finalize())
  TEST_EXCEPTION(Exception::UnableToCreateFile, bad.finalize())
  // Existing users rely on an empty name for a consumer which writes nothing.
  NoopMSDataWritingConsumer noop("");
  MSSpectrum unused;
  MSDataWritingConsumer& sink = noop;
  sink.consumeSpectrum(unused);
  sink.finalize();
  sink.finalize();
}
END_SECTION

START_SECTION([EXTRA] the streaming mzML writer corrects the count of spectra it announced)
{
  // The writer gets the number of spectra before the first one (setExpectedSize()) and writes it into the
  // spectrumList tag then. A source that leaves spectra out afterwards (BrukerTimsFile::transform() for
  // precursors without peaks, any filter) writes fewer: the tag is corrected when the file is closed, in
  // place, so that the offsets of the index stay valid.
  const auto write = [](Size expected, Size written, bool index)
  {
    std::string file;
    NEW_TMP_FILE(file);
    file += ".mzML";
    {
      PlainMSDataWritingConsumer consumer(file);
      consumer.getOptions().setWriteIndex(index);
      consumer.setExpectedSize(expected, 0);
      for (Size i = 0; i < written; ++i)
      {
        MSSpectrum spec;
        spec.setRT(static_cast<double>(i));
        spec.setNativeID("scan=" + std::to_string(i + 1));
        spec.push_back(Peak1D(100.0 + i, 1.0f));
        consumer.consumeSpectrum(spec);
      }
    }
    return file;
  };
  // the spectrumList tag of a file, and the spectra read through the index of the file
  const auto list_tag = [](const std::string& file) -> std::string
  {
    std::ifstream is(file.c_str());
    for (std::string line; std::getline(is, line);)
    {
      if (line.find("<spectrumList") != std::string::npos) return line;
    }
    return "";
  };

  // as announced: the tag is the one that was written first
  std::string file = write(3, 3, true);
  TEST_STRING_EQUAL(list_tag(file), "\t\t<spectrumList count=\"3\" defaultDataProcessingRef=\"dp_sp_0\">")
  // fewer spectra than announced, same number of digits
  file = write(5, 3, true);
  TEST_STRING_EQUAL(list_tag(file), "\t\t<spectrumList count=\"3\" defaultDataProcessingRef=\"dp_sp_0\">")
  // fewer digits: blanks keep the length of the tag
  file = write(1200, 12, true);
  TEST_STRING_EQUAL(list_tag(file), "\t\t<spectrumList count=\"12\" defaultDataProcessingRef=\"dp_sp_0\"  >")
  PeakMap exp;
  MzMLFile().load(file, exp);
  TEST_EQUAL(exp.size(), 12)
  // ... so the index still leads to the spectra
  OnDiscMSExperiment on_disc;
  TEST_EQUAL(on_disc.openFile(file), true)
  TEST_EQUAL(on_disc.getNrSpectra(), 12)
  TEST_STRING_EQUAL(on_disc.getSpectrum(11).getNativeID(), "scan=12")
  TEST_REAL_SIMILAR(on_disc.getSpectrum(7)[0].getMZ(), 107.0)
  // more spectra than announced: corrected if the number has no more digits
  file = write(2, 7, false);
  TEST_STRING_EQUAL(list_tag(file), "\t\t<spectrumList count=\"7\" defaultDataProcessingRef=\"dp_sp_0\">")
  // a number with more digits does not fit: the tag keeps what was announced
  file = write(2, 11, false);
  TEST_STRING_EQUAL(list_tag(file), "\t\t<spectrumList count=\"2\" defaultDataProcessingRef=\"dp_sp_0\">")
  MzMLFile().load(file, exp);
  TEST_EQUAL(exp.size(), 11)

  // setExpectedSize() after the first spectrum: the count in the tag (0) is corrected, and the correction
  // goes by the digits of that count, not of the number expected at the end
  NEW_TMP_FILE(file);
  file += ".mzML";
  {
    PlainMSDataWritingConsumer consumer(file);
    for (Size i = 0; i < 3; ++i)
    {
      if (i == 1) consumer.setExpectedSize(10, 0);
      MSSpectrum spec;
      spec.setRT(static_cast<double>(i));
      spec.setNativeID("scan=" + std::to_string(i + 1));
      spec.push_back(Peak1D(100.0 + i, 1.0f));
      consumer.consumeSpectrum(spec);
    }
  }
  TEST_STRING_EQUAL(list_tag(file), "\t\t<spectrumList count=\"3\" defaultDataProcessingRef=\"dp_sp_0\">")
  OnDiscMSExperiment on_disc_late;
  TEST_EQUAL(on_disc_late.openFile(file), true)
  TEST_EQUAL(on_disc_late.getNrSpectra(), 3)
  TEST_STRING_EQUAL(on_disc_late.getSpectrum(0).getNativeID(), "scan=1")
  TEST_REAL_SIMILAR(on_disc_late.getSpectrum(2)[0].getMZ(), 102.0)
}
END_SECTION

START_SECTION([EXTRA] the streaming mzML writer writes a run without spectra)
{
  // A reader that gives the settings of its input and then no spectrum (all of them filtered out) leaves
  // the mzML document of a run without spectra, as MzMLFile::store() writes it, not an empty file
  PeakMap empty_run;
  empty_run.setLoadedFilePath(OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML"));
  empty_run.getSample().setName("a sample");
  std::string streamed, stored, no_settings;
  NEW_TMP_FILE(streamed);
  NEW_TMP_FILE(stored);
  NEW_TMP_FILE(no_settings);
  {
    PlainMSDataWritingConsumer consumer(streamed);
    consumer.setExpectedSize(5, 0);
    consumer.setExperimentalSettings(empty_run);
  }
  MzMLFile().store(stored, empty_run);
  TEST_FILE_EQUAL(streamed.c_str(), stored.c_str())
  PeakMap exp;
  MzMLFile().load(streamed, exp);
  TEST_EQUAL(exp.size(), 0)
  TEST_STRING_EQUAL(exp.getSample().getName(), "a sample")

  // without settings there is nothing to write
  {
    PlainMSDataWritingConsumer consumer(no_settings);
  }
  TEST_EQUAL(File::empty(no_settings), true)
}
END_SECTION

START_SECTION((void storeBuffer(std::string & output, const PeakMap& map) const))
{
  MzMLFile file;

  // test with full file
  {
    // load map
    PeakMap exp_original;
    file.load(OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML"), exp_original);

    // store map in our output buffer
    std::string out;
    file.storeBuffer(out, exp_original);
    TEST_TRUE(out.size() > 0)
    TEST_TRUE(StringUtils::hasPrefix(out, "<?xml version=\"1.0\" encoding=\"ISO-8859-1\"?>"))
    PeakMap reloaded;
    file.loadBuffer(out, reloaded);
    TEST_EQUAL(reloaded.size(), exp_original.size())
    TEST_EQUAL(reloaded.getChromatograms().size(), exp_original.getChromatograms().size())
    TEST_TRUE(StringUtils::hasSubstring(out, "</indexedmzML>"))

    TEST_EQUAL(StringUtils::hasSubstring(std::string(out), "<spectrumList count=\"4\" defaultDataProcessingRef=\"dp_sp_0\">"), true)
    TEST_EQUAL(StringUtils::hasSubstring(std::string(out), "<chromatogramList count=\"2\" defaultDataProcessingRef=\"dp_sp_0\">"), true)
  }

  //test with empty map
  {
    PeakMap empty;

    //store map
    std::string out;
    file.storeBuffer(out, empty);
    TEST_TRUE(out.size() > 0)
    TEST_TRUE(StringUtils::hasPrefix(out, "<?xml version=\"1.0\" encoding=\"ISO-8859-1\"?>"))
    PeakMap reloaded;
    file.loadBuffer(out, reloaded);
    TEST_TRUE(reloaded.empty())
    TEST_TRUE(StringUtils::hasSubstring(out, "</indexedmzML>"))
  }

}
END_SECTION

START_SECTION(([EXTRA] FAIMS compensation voltages survive a store and load))
{
  MzMLFile file;
  PeakMap exp;
  // spectra built in code carry no acquisition info: the CV goes into the <scan> written in its place
  MSSpectrum ms1;
  ms1.setMSLevel(1);
  ms1.setRT(10.0);
  ms1.setNativeID("scan=1");
  ms1.setDriftTime(-45.0);
  ms1.setDriftTimeUnit(DriftTimeUnit::FAIMS_COMPENSATION_VOLTAGE);
  exp.addSpectrum(ms1);
  // a CV given for the precursor (MS:1001581 in <selectedIon>, as read from such files) stays a CV
  MSSpectrum ms2;
  ms2.setMSLevel(2);
  ms2.setRT(11.0);
  ms2.setNativeID("scan=2");
  ms2.setDriftTime(-55.0);
  ms2.setDriftTimeUnit(DriftTimeUnit::FAIMS_COMPENSATION_VOLTAGE);
  ms2.getAcquisitionInfo().push_back(Acquisition());
  Precursor precursor;
  precursor.setMZ(500.0);
  precursor.setDriftTime(-55.0);
  precursor.setDriftTimeUnit(DriftTimeUnit::FAIMS_COMPENSATION_VOLTAGE);
  ms2.getPrecursors().push_back(precursor);
  exp.addSpectrum(ms2);

  std::string out;
  file.storeBuffer(out, exp);
  TEST_EQUAL(StringUtils::hasSubstring(out, "name=\"ion mobility drift time\""), false)
  PeakMap reloaded;
  file.loadBuffer(out, reloaded);
  ABORT_IF(reloaded.size() != 2)
  TEST_EQUAL(reloaded[0].getDriftTimeUnit() == DriftTimeUnit::FAIMS_COMPENSATION_VOLTAGE, true)
  TEST_REAL_SIMILAR(reloaded[0].getDriftTime(), -45.0)
  TEST_EQUAL(reloaded[1].getDriftTimeUnit() == DriftTimeUnit::FAIMS_COMPENSATION_VOLTAGE, true)
  TEST_REAL_SIMILAR(reloaded[1].getDriftTime(), -55.0)
  ABORT_IF(reloaded[1].getPrecursors().size() != 1)
  TEST_EQUAL(reloaded[1].getPrecursors()[0].getDriftTimeUnit() == DriftTimeUnit::FAIMS_COMPENSATION_VOLTAGE, true)
  TEST_REAL_SIMILAR(reloaded[1].getPrecursors()[0].getDriftTime(), -55.0)

  // and again: a second round trip changes nothing
  std::string out2;
  file.storeBuffer(out2, reloaded);
  PeakMap reloaded2;
  file.loadBuffer(out2, reloaded2);
  ABORT_IF(reloaded2.size() != 2)
  TEST_EQUAL(reloaded2[1].getDriftTimeUnit() == DriftTimeUnit::FAIMS_COMPENSATION_VOLTAGE, true)
  TEST_REAL_SIMILAR(reloaded2[1].getDriftTime(), -55.0)
}
END_SECTION

START_SECTION(([EXTRA] chromatograms are stored with a precursor or product only if they have one))
{
  // a TIC has neither, an MS1 chromatogram has no product; they used to be written with an empty precursor and a
  // product isolation window at m/z 0
  MSChromatogram tic;
  tic.setNativeID("TIC");
  tic.setChromatogramType(ChromatogramSettings::ChromatogramType::TOTAL_ION_CURRENT_CHROMATOGRAM);
  tic.push_back(ChromatogramPeak(1.0, 10.0));
  MSChromatogram ms1(tic);
  ms1.setNativeID("MS1");
  ms1.setChromatogramType(ChromatogramSettings::ChromatogramType::SELECTED_ION_CURRENT_CHROMATOGRAM);
  Precursor precursor;
  precursor.setMZ(500.25);
  ms1.setPrecursor(precursor);
  MSChromatogram srm(ms1);
  srm.setNativeID("SRM");
  srm.setChromatogramType(ChromatogramSettings::ChromatogramType::SELECTED_REACTION_MONITORING_CHROMATOGRAM);
  Product product;
  product.setMZ(600.5);
  srm.setProduct(product);
  PeakMap exp;
  exp.addChromatogram(tic);
  exp.addChromatogram(ms1);
  exp.addChromatogram(srm);

  std::string tmp_filename;
  NEW_TMP_FILE(tmp_filename);
  MzMLFile().store(tmp_filename, exp);
  std::ifstream is(tmp_filename);
  std::string out((std::istreambuf_iterator<char>(is)), std::istreambuf_iterator<char>());
  auto chromatogramXML = [&out](const std::string& id)
  {
    Size start = out.find("<chromatogram id=\"" + id + "\"");
    return out.substr(start, out.find("</chromatogram>", start) - start);
  };
  TEST_FALSE(StringUtils::hasSubstring(chromatogramXML("TIC"), "<precursor"))
  TEST_FALSE(StringUtils::hasSubstring(chromatogramXML("TIC"), "<product"))
  TEST_TRUE(StringUtils::hasSubstring(chromatogramXML("MS1"), "<precursor"))
  TEST_FALSE(StringUtils::hasSubstring(chromatogramXML("MS1"), "<product"))
  TEST_TRUE(StringUtils::hasSubstring(chromatogramXML("SRM"), "<precursor"))
  TEST_TRUE(StringUtils::hasSubstring(chromatogramXML("SRM"), "<product"))

  PeakMap reloaded;
  MzMLFile().load(tmp_filename, reloaded);
  TEST_EQUAL(reloaded.getChromatograms().size(), 3)
  TEST_TRUE(reloaded.getChromatograms()[0].getPrecursor() == Precursor())
  TEST_TRUE(reloaded.getChromatograms()[0].getProduct() == Product())
  TEST_REAL_SIMILAR(reloaded.getChromatograms()[1].getPrecursor().getMZ(), 500.25)
  TEST_TRUE(reloaded.getChromatograms()[1].getProduct() == Product())
  TEST_REAL_SIMILAR(reloaded.getChromatograms()[2].getPrecursor().getMZ(), 500.25)
  TEST_REAL_SIMILAR(reloaded.getChromatograms()[2].getProduct().getMZ(), 600.5)
}
END_SECTION

START_SECTION(([EXTRA] the MALDI spot is stored as the spotID attribute))
{
  // The reader keeps the spotID attribute as the MetaValue maldi_spot_id, which used to be written back as a userParam
  // that other readers do not find
  PeakMap exp;
  MSSpectrum spot;
  spot.setNativeID("spectrum=1");
  spot.setMetaValue("maldi_spot_id", "R00X019Y012 <\"&'>");
  spot.push_back(Peak1D(100.0, 1.0));
  MSSpectrum no_spot(spot);
  no_spot.setNativeID("spectrum=2");
  no_spot.removeMetaValue("maldi_spot_id");
  exp.addSpectrum(spot);
  exp.addSpectrum(no_spot);

  std::string tmp_filename;
  NEW_TMP_FILE(tmp_filename);
  MzMLFile().store(tmp_filename, exp);
  std::ifstream is(tmp_filename);
  std::string out((std::istreambuf_iterator<char>(is)), std::istreambuf_iterator<char>());
  TEST_TRUE(StringUtils::hasSubstring(out, "spotID=\"R00X019Y012 &lt;&quot;&amp;&apos;&gt;\""))
  TEST_TRUE(out.find("spotID=") == out.rfind("spotID=")) // only for the spectrum with a spot
  TEST_FALSE(StringUtils::hasSubstring(out, "maldi_spot_id"))
  std::ostringstream errors;
  TEST_TRUE(MzMLFile().isValid(tmp_filename, errors)) // spotID is an attribute of <spectrum> in the mzML 1.1 schema

  PeakMap reloaded;
  MzMLFile().load(tmp_filename, reloaded);
  TEST_EQUAL(reloaded.size(), 2)
  TEST_STRING_EQUAL(reloaded[0].getMetaValue("maldi_spot_id").toString(), "R00X019Y012 <\"&'>")
  TEST_FALSE(reloaded[1].metaValueExists("maldi_spot_id"))
}
END_SECTION

START_SECTION(([EXTRA] scan attributes are stored in the scan, also those kept under their accession))
{
  // The reader keeps some scan attributes with the spectrum, as MSSpectrum has no member for them, but mzML allows them
  // only in a scan. Other scan attributes it keeps with the scan, under their accession. Both used to be written as
  // userParams, which other readers do not find.
  PeakMap exp;
  MSSpectrum with_scan; // all values as the mzML reader stores them
  with_scan.setNativeID("scan=1");
  with_scan.setRT(1.0);
  DataValue dwell(0.25);
  dwell.setUnit(10); // UO:0000010 second
  dwell.setUnitType(DataValue::UnitType::UNIT_ONTOLOGY);
  with_scan.setMetaValue("dwell time", dwell);
  with_scan.setMetaValue("mass resolution", "4.3");
  DataValue rate(17.5);
  rate.setUnit(1000807); // MS:1000807 Th/s
  rate.setUnitType(DataValue::UnitType::MS_ONTOLOGY);
  with_scan.setMetaValue("scan rate", rate);
  with_scan.setMetaValue("filter string", "FTMS + p NSI Full ms [350.0000-1400.0000]");
  with_scan.setMetaValue("preset scan configuration", "1");
  with_scan.setMetaValue("mass resolving power", "60000");
  DataValue offset(-4.5);
  offset.setUnit(1000040); // MS:1000040 m/z
  offset.setUnitType(DataValue::UnitType::MS_ONTOLOGY);
  with_scan.setMetaValue("analyzer scan offset", offset);
  DataValue delay(0.5);
  delay.setUnit(10); // UO:0000010 second
  delay.setUnitType(DataValue::UnitType::UNIT_ONTOLOGY);
  with_scan.setMetaValue("interchannel delay", delay);
  with_scan.setMetaValue("elution time (seconds)", 55.5); // without its unit
  with_scan.getAcquisitionInfo().push_back(Acquisition());
  DataValue injection(12.5);
  injection.setUnit(28); // UO:0000028 millisecond
  injection.setUnitType(DataValue::UnitType::UNIT_ONTOLOGY);
  with_scan.getAcquisitionInfo().back().setMetaValue("MS:1000927", injection); // ion injection time
  exp.addSpectrum(with_scan);
  MSSpectrum without_scan; // written with a scan of its own
  without_scan.setNativeID("scan=2");
  without_scan.setRT(2.0);
  without_scan.setMetaValue("mass resolving power", 30000);
  exp.addSpectrum(without_scan);
  MSSpectrum also_in_scan; // a value of the scan itself is written once, and takes precedence
  also_in_scan.setNativeID("scan=3");
  also_in_scan.setRT(3.0);
  also_in_scan.setMetaValue("mass resolving power", 15000);
  also_in_scan.getAcquisitionInfo().push_back(Acquisition());
  also_in_scan.getAcquisitionInfo().back().setMetaValue("mass resolving power", 17500);
  exp.addSpectrum(also_in_scan);
  MSSpectrum none;
  none.setNativeID("scan=4");
  none.setRT(4.0);
  exp.addSpectrum(none);

  std::string tmp_filename;
  NEW_TMP_FILE(tmp_filename);
  MzMLFile().store(tmp_filename, exp);
  std::ifstream is(tmp_filename);
  std::string out((std::istreambuf_iterator<char>(is)), std::istreambuf_iterator<char>());
  // the spectrum element up to its scan list, and the scan list
  auto spectrumXML = [&out](const std::string& id)
  {
    const Size start = out.find("<spectrum id=\"" + id + "\"");
    const Size scans = out.find("<scanList", start);
    return std::make_pair(out.substr(start, scans - start), out.substr(scans, out.find("</scanList>", scans) - scans));
  };
  auto count = [](const std::string& text, const std::string& pattern)
  {
    Size n = 0;
    for (Size pos = text.find(pattern); pos != std::string::npos; pos = text.find(pattern, pos + 1)) ++n;
    return n;
  };
  const std::vector<std::string> names = {"dwell time", "mass resolution", "scan rate", "elution time", "filter string",
                                          "analyzer scan offset", "preset scan configuration", "mass resolving power",
                                          "interchannel delay", "ion injection time"};
  for (const std::string& name : names)
  {
    TEST_FALSE(StringUtils::hasSubstring(out, "<userParam name=\"" + name))
  }
  TEST_FALSE(StringUtils::hasSubstring(out, "<userParam name=\"MS:1000927\""))
  for (const char* id : {"scan=1", "scan=2", "scan=3", "scan=4"})
  {
    for (const std::string& name : names)
    {
      TEST_FALSE(StringUtils::hasSubstring(spectrumXML(id).first, name))
    }
  }
  const std::vector<std::string> scan_terms = {
    "accession=\"MS:1000502\" name=\"dwell time\" value=\"0.25\" unitAccession=\"UO:0000010\" unitName=\"second\" unitCvRef=\"UO\"/>",
    "accession=\"MS:1000011\" name=\"mass resolution\" value=\"4.3\"/>",
    "accession=\"MS:1000015\" name=\"scan rate\" value=\"17.5\" unitAccession=\"MS:1000807\" unitName=\"Th/s\" unitCvRef=\"MS\"/>",
    "accession=\"MS:1000512\" name=\"filter string\" value=\"FTMS + p NSI Full ms [350.0000-1400.0000]\"/>",
    "accession=\"MS:1000616\" name=\"preset scan configuration\" value=\"1\"/>",
    "accession=\"MS:1000800\" name=\"mass resolving power\" value=\"60000\"/>",
    "accession=\"MS:1000803\" name=\"analyzer scan offset\" value=\"-4.5\" unitAccession=\"MS:1000040\" unitName=\"m/z\" unitCvRef=\"MS\"/>",
    "accession=\"MS:1000880\" name=\"interchannel delay\" value=\"0.5\" unitAccession=\"UO:0000010\" unitName=\"second\" unitCvRef=\"UO\"/>",
    "accession=\"MS:1000826\" name=\"elution time\" value=\"55.5\" unitAccession=\"UO:0000010\" unitName=\"second\" unitCvRef=\"UO\"/>",
    "accession=\"MS:1000927\" name=\"ion injection time\" value=\"12.5\" unitAccession=\"UO:0000028\" unitName=\"millisecond\" unitCvRef=\"UO\"/>"};
  for (const std::string& scan_term : scan_terms)
  {
    TEST_TRUE(StringUtils::hasSubstring(spectrumXML("scan=1").second, scan_term))
  }
  const std::string term = "accession=\"MS:1000800\" name=\"mass resolving power\" value=\"";
  TEST_TRUE(StringUtils::hasSubstring(spectrumXML("scan=2").second, term + "30000\""))
  TEST_EQUAL(count(spectrumXML("scan=3").second, "mass resolving power"), 1)
  TEST_TRUE(StringUtils::hasSubstring(spectrumXML("scan=3").second, term + "17500\""))
  TEST_FALSE(StringUtils::hasSubstring(spectrumXML("scan=4").second, "mass resolving power"))

  MzMLFile file;
  StringList errors, warnings;
  TEST_TRUE(file.isValid(tmp_filename))
  TEST_TRUE(file.isSemanticallyValid(tmp_filename, errors, warnings))
  TEST_EQUAL(errors.size(), 0)
  TEST_EQUAL(warnings.size(), 0)

  // read back as before, as from mzML written by other software
  PeakMap reloaded;
  file.load(tmp_filename, reloaded);
  ABORT_IF(reloaded.size() != 4)
  TEST_REAL_SIMILAR((double)reloaded[0].getMetaValue("dwell time"), 0.25)
  TEST_EQUAL(reloaded[0].getMetaValue("mass resolution").toString(), "4.3")
  TEST_REAL_SIMILAR((double)reloaded[0].getMetaValue("scan rate"), 17.5)
  TEST_EQUAL(reloaded[0].getMetaValue("filter string").toString(), "FTMS + p NSI Full ms [350.0000-1400.0000]")
  TEST_EQUAL(reloaded[0].getMetaValue("preset scan configuration").toString(), "1")
  TEST_REAL_SIMILAR((double)reloaded[0].getMetaValue("analyzer scan offset"), -4.5)
  TEST_REAL_SIMILAR((double)reloaded[0].getMetaValue("interchannel delay"), 0.5)
  TEST_REAL_SIMILAR((double)reloaded[0].getMetaValue("elution time (seconds)"), 55.5)
  ABORT_IF(reloaded[0].getAcquisitionInfo().size() != 1)
  TEST_REAL_SIMILAR((double)reloaded[0].getAcquisitionInfo()[0].getMetaValue("MS:1000927"), 12.5)
  TEST_EQUAL(reloaded[0].getAcquisitionInfo()[0].getMetaValue("MS:1000927").getUnit(), 28)
  TEST_EQUAL(reloaded[0].getMetaValue("mass resolving power").toString(), "60000")
  TEST_EQUAL(reloaded[1].getMetaValue("mass resolving power").toString(), "30000")
  TEST_EQUAL(reloaded[2].getMetaValue("mass resolving power").toString(), "17500")
  TEST_FALSE(reloaded[3].metaValueExists("mass resolving power"))
}
END_SECTION

START_SECTION(bool isValid(const std::string& filename, std::ostream& os = std::cerr))
{
  std::string tmp_filename;
  MzMLFile file;
  PeakMap e;

  //written empty file
  NEW_TMP_FILE(tmp_filename);
  file.store(tmp_filename,e);
  TEST_EQUAL(file.isValid(tmp_filename),true);

  //written filled file
  NEW_TMP_FILE(tmp_filename);
  file.load(OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML"),e);
  file.store(tmp_filename,e);
  TEST_EQUAL(file.isValid(tmp_filename),true);

  //indexed file
  TEST_EQUAL(file.isValid(OPENMS_GET_TEST_DATA_PATH("MzMLFile_4_indexed.mzML")),true)
}
END_SECTION

START_SECTION(bool isSemanticallyValid(const std::string& filename, StringList& errors, StringList& warnings))
{
  std::string tmp_filename;
  MzMLFile file;
  StringList errors, warnings;
  PeakMap e;

  //written empty file
  NEW_TMP_FILE(tmp_filename);
  file.store(tmp_filename,e);
  TEST_EQUAL(file.isSemanticallyValid(tmp_filename, errors, warnings),true);
  TEST_EQUAL(errors.size(),0)
  TEST_EQUAL(warnings.size(),0)

  //written filled file
  NEW_TMP_FILE(tmp_filename);
  file.load(OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML"),e);
  file.store(tmp_filename,e);
  TEST_EQUAL(file.isSemanticallyValid(tmp_filename, errors, warnings),true);
  TEST_EQUAL(errors.size(),0)
  TEST_EQUAL(warnings.size(),0) // its chromatograms have no precursor, whose activation would have no mapping rule

  //valid file
  TEST_EQUAL(file.isSemanticallyValid(OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML"), errors, warnings),true)
  TEST_EQUAL(errors.size(),0)
  TEST_EQUAL(warnings.size(),0)
  for (Size i=0; i<errors.size(); ++i)
  {
    cout << "ERROR: " << errors[i] << endl;
  }
  for (Size i=0; i<warnings.size(); ++i)
  {
    cout << "WARNING: " << warnings[i] << endl;
  }

  //indexed MzML
  TEST_EQUAL(file.isSemanticallyValid(OPENMS_GET_TEST_DATA_PATH("MzMLFile_4_indexed.mzML"), errors, warnings),true)
  TEST_EQUAL(errors.size(), 0)
  TEST_EQUAL(warnings.size(), 0)

  //value of a term whose value type is a list (MS:1003820 coordinate spacing model: list of doubles)
  TEST_EQUAL(file.isSemanticallyValid(OPENMS_GET_TEST_DATA_PATH("MzMLFile_list_value.mzML"), errors, warnings),true)
  TEST_EQUAL(errors.size(), 0)
  TEST_EQUAL(warnings.size(), 0)

  //invalid file
  TEST_EQUAL(file.isSemanticallyValid(OPENMS_GET_TEST_DATA_PATH("MzMLFile_3_invalid.mzML"), errors, warnings),false)
  TEST_EQUAL(errors.size(), 8)
  TEST_EQUAL(warnings.size(), 1)
  //  for (Size i=0; i<errors.size(); ++i)
  //  {
  //    cout << "ERROR: " << errors[i] << endl;
  //  }
  //  for (Size i=0; i<warnings.size(); ++i)
  //  {
  //    cout << "WARNING: " << warnings[i] << endl;
  //  }
}
END_SECTION

START_SECTION(([EXTRA] combined activation methods and legacy mass analyzer types are stored as valid mzML))
{
  // PSI-MS lists the combined dissociation methods (EThcD, ETciD) as precursor activation attributes and no longer
  // lists SWIFT or cyclotron as mass analyzer types, but mzML requires a dissociation method and a mass analyzer type
  std::string tmp_filename;
  MzMLFile file;
  StringList errors, warnings;
  PeakMap exp;

  Instrument instrument;
  IonSource source;
  source.setOrder(1);
  source.setIonizationMethod(IonSource::IonizationMethod::ESI);
  instrument.getIonSources().push_back(source);
  const std::vector<MassAnalyzer::AnalyzerType> analyzer_types = {MassAnalyzer::AnalyzerType::CYCLOTRON, MassAnalyzer::AnalyzerType::SWIFT,
                                                                  MassAnalyzer::AnalyzerType::IONSTORAGE, MassAnalyzer::AnalyzerType::ANALYZERNULL};
  for (Size i = 0; i < analyzer_types.size(); ++i)
  {
    MassAnalyzer analyzer;
    analyzer.setOrder(2 + static_cast<Int>(i));
    analyzer.setType(analyzer_types[i]);
    instrument.getMassAnalyzers().push_back(analyzer);
  }
  instrument.getMassAnalyzers().back().setMetaValue("legacy mass analyzer type", "no analyzer type"); // not a type: stays a meta value
  IonDetector detector;
  detector.setOrder(6);
  detector.setType(IonDetector::Type::ELECTRONMULTIPLIER);
  instrument.getIonDetectors().push_back(detector);
  exp.setInstrument(instrument);

  using Method = Precursor::ActivationMethod;
  const std::vector<std::set<Method>> activations = {{Method::EThcD}, {Method::ETciD}, {Method::HCID}, {}, {Method::ETD, Method::EThcD}};
  for (Size i = 0; i < activations.size(); ++i)
  {
    MSSpectrum spec;
    spec.setNativeID("scan=" + std::to_string(i + 1));
    spec.setRT(i + 1.0);
    spec.setMSLevel(2);
    spec.setType(SpectrumSettings::SpectrumType::CENTROID);
    Precursor precursor;
    precursor.setMZ(500.0);
    precursor.getActivationMethods() = activations[i];
    spec.getPrecursors().push_back(precursor);
    exp.addSpectrum(spec);
  }
  // ETD with supplemental beam-type CID (as written by ThermoRawFileParser): no combined term needed
  exp[4].getPrecursors()[0].setMetaValue("supplemental beam-type collision-induced dissociation", "");

  NEW_TMP_FILE(tmp_filename);
  file.store(tmp_filename, exp);
  TEST_EQUAL(file.isSemanticallyValid(tmp_filename, errors, warnings), true)
  TEST_EQUAL(errors.size(), 0)
  TEST_EQUAL(warnings.size(), 0)
  for (const auto& error : errors)
  {
    cout << "ERROR: " << error << endl;
  }

  // the generic dissociation method is written for EThcD only, ETciD only and no activation method
  std::string encoded;
  file.storeBuffer(encoded, exp);
  Size generic_methods = 0;
  for (Size pos = encoded.find("accession=\"MS:1000044\""); pos != std::string::npos; pos = encoded.find("accession=\"MS:1000044\"", pos + 1))
  {
    ++generic_methods;
  }
  TEST_EQUAL(generic_methods, 3)

  PeakMap loaded;
  file.load(tmp_filename, loaded);
  TEST_EQUAL(loaded.size(), activations.size())
  for (Size i = 0; i < loaded.size(); ++i)
  {
    TEST_TRUE(loaded[i].getPrecursors()[0].getActivationMethods() == activations[i])
  }
  const auto& analyzers = loaded.getInstrument().getMassAnalyzers();
  TEST_EQUAL(analyzers.size(), analyzer_types.size())
  for (Size i = 0; i < analyzers.size(); ++i)
  {
    TEST_EQUAL(analyzers[i].getType(), analyzer_types[i])
  }
  TEST_FALSE(analyzers[0].metaValueExists("legacy mass analyzer type"))
  TEST_EQUAL(analyzers[3].getMetaValue("legacy mass analyzer type"), "no analyzer type")

  // an instrument without mass analyzer gets an invented generic one
  PeakMap source_only;
  Instrument partial;
  partial.getIonSources().push_back(source);
  source_only.setInstrument(partial);
  NEW_TMP_FILE(tmp_filename);
  file.store(tmp_filename, source_only);
  TEST_EQUAL(file.isSemanticallyValid(tmp_filename, errors, warnings), true)
  TEST_EQUAL(errors.size(), 0)
  TEST_EQUAL(warnings.size(), 0)
  file.load(tmp_filename, loaded);
  TEST_EQUAL(loaded.getInstrument().getMassAnalyzers().size(), 1)
  TEST_EQUAL(loaded.getInstrument().getMassAnalyzers()[0].getType(), MassAnalyzer::AnalyzerType::ANALYZERNULL)
}
END_SECTION

START_SECTION(void transform(const std::string& filename_in, Interfaces::IMSDataConsumer * consumer, bool skip_full_count = false, bool skip_first_pass = false))
{
  // Create the consumer, set output file name, transform
  TICConsumer consumer;
  MzMLFile mzml;
  std::string in = OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML");

  PeakFileOptions opt = mzml.getOptions();
  opt.setFillData(true); // whether to actually load any data
  opt.setSkipXMLChecks(true); // save time by not checking base64 strings for whitespaces 
  opt.setMaxDataPoolSize(100);
  opt.setAlwaysAppendData(false);
  mzml.setOptions(opt);
  mzml.transform(in, &consumer, true, true);

  TEST_EQUAL(consumer.nr_spectra, 4)
  TEST_EQUAL(consumer.nr_peaks, 40)
  TEST_REAL_SIMILAR(consumer.TIC, 350)
}
END_SECTION

START_SECTION(void transform(const std::string& filename_in, Interfaces::IMSDataConsumer * consumer, PeakMap& map, bool skip_full_count = false, bool skip_first_pass = false))
{
  // Create the consumer, set output file name, transform
  TICConsumer consumer;
  MzMLFile mzml;
  PeakMap map;
  std::string in = OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML");

  PeakFileOptions opt = mzml.getOptions();
  opt.setFillData(true); // whether to actually load any data
  opt.setSkipXMLChecks(true); // save time by not checking base64 strings for whitespaces 
  opt.setMaxDataPoolSize(100);
  opt.setAlwaysAppendData(false);
  mzml.setOptions(opt);
  mzml.transform(in, &consumer, map, true, true);

  TEST_EQUAL(consumer.nr_spectra, 4)
  TEST_EQUAL(consumer.nr_peaks, 40)
  TEST_REAL_SIMILAR(consumer.TIC, 350)

  TEST_EQUAL(map.getNrSpectra(), 4)
}
END_SECTION

START_SECTION([EXTRA] transform() ends the progress of a first pass that stops before the end of the file)
{
  // records the nesting depth of every progress started with it
  class DepthRecorder : public ProgressLogger::ProgressLoggerImpl
  {
  public:
    explicit DepthRecorder(std::vector<int>& depths) : depths_(depths) {}
    void startProgress(const SignedSize, const SignedSize, const std::string&, const int current_recursion_depth) const override
    {
      depths_.push_back(current_recursion_depth);
    }
    void setProgress(const SignedSize, const int) const override {}
    SignedSize nextProgress() const override { return 0; }
    void endProgress(const int, UInt64) const override {}

  private:
    std::vector<int>& depths_;
  };

  // the first pass stops at the spectrum list (metadata only) or at the chromatogram list (counting); the progress of
  // the next file must not be nested deeper
  for (bool skip_full_count : {true, false})
  {
    std::vector<int> first, second;
    MzMLFile mzml;
    MSDataTransformingConsumer consumer;
    mzml.setLogger(new DepthRecorder(first));
    mzml.transform(OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML"), &consumer, skip_full_count);
    mzml.setLogger(new DepthRecorder(second));
    mzml.transform(OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML"), &consumer, skip_full_count);
    TEST_FALSE(first.empty())
    TEST_TRUE(first == second)
  }
}
END_SECTION

START_SECTION((void testSkipChromatograms()))
{
  MzMLFile file;
  const std::string filename = OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML");
  PeakMap expected;
  file.load(filename, expected);

  PeakFileOptions opts;
  opts.setSkipChromatograms(true);
  file.setOptions(opts);

  PeakMap pm;
  file.load(filename, pm);
  TEST_EQUAL(pm.getChromatograms().size(), 0)
  TEST_EQUAL(pm.size(), expected.size())
  for (Size i = 0; i < expected.size(); ++i)
  {
    TEST_EQUAL(pm[i] == expected[i], true)
  }
  TEST_EQUAL(pm.getSourceFiles() == expected.getSourceFiles(), true)
  TEST_EQUAL(pm.getInstrument() == expected.getInstrument(), true)

  std::vector<Size> transformed_spectrum_sizes;
  Size transformed_chromatogram_count = 0;
  MSDataTransformingConsumer consumer;
  consumer.setSpectraProcessingFunc([&](MSSpectrum& spectrum) { transformed_spectrum_sizes.push_back(spectrum.size()); });
  consumer.setChromatogramProcessingFunc([&](MSChromatogram&) { ++transformed_chromatogram_count; });
  file.transform(filename, &consumer);
  TEST_EQUAL(transformed_chromatogram_count, 0)
  TEST_EQUAL(transformed_spectrum_sizes.size(), expected.size())
  for (Size i = 0; i < expected.size(); ++i)
  {
    TEST_EQUAL(transformed_spectrum_sizes[i], expected[i].size())
  }

  opts.setSkipChromatograms(false);
  file.setOptions(opts);
  file.load(filename, pm);
  TEST_NOT_EQUAL(pm.getChromatograms().size(), 0)
}
END_SECTION

START_SECTION((test negative isolation window offsets are skipped))
{
  // Test that negative isolation window offsets (which indicate null/invalid values) 
  // are properly skipped and don't cause exceptions
  MzMLFile file;
  PeakMap exp;
  
  // This should not throw an exception even though the file contains negative offsets
  file.load(OPENMS_GET_TEST_DATA_PATH("MzMLFile_negative_offsets.mzML"), exp);
  
  // Verify the file was loaded
  TEST_EQUAL(exp.size(), 2)
  
  // Check the MS2 spectrum (second spectrum, index 1)
  TEST_EQUAL(exp[1].getPrecursors().size(), 1)
  
  // Verify that the precursor m/z was set correctly
  TEST_REAL_SIMILAR(exp[1].getPrecursors()[0].getMZ(), 577.298034667969)
  
  // Verify that the negative offsets were NOT set (should remain at default value of 0)
  TEST_REAL_SIMILAR(exp[1].getPrecursors()[0].getIsolationWindowLowerOffset(), 0.0)
  TEST_REAL_SIMILAR(exp[1].getPrecursors()[0].getIsolationWindowUpperOffset(), 0.0)
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
/// check the temporary files written above against their XML schema (types without a validator are skipped)
VALIDATE_TMP_FILES


START_SECTION((XML metadata uses UTF-8 and a strict ASCII fast path))
{
  TEST_TRUE(Internal::StringManager::isASCII(u"ASCII", 5))
  TEST_FALSE(Internal::StringManager::isASCII(u"M\u00fcller", 6))
  TEST_FALSE(Internal::StringManager::isASCII(u"1234567\u00fc", 8))
  // UTF-8 spelled out in bytes: MSVC narrow literals follow the system code page, not UTF-8
  TEST_EQUAL(Internal::StringManager::convert(u"M\u00fcller \u03b1 \U0001f9ea"), std::string("M\xC3\xBC" "ller \xCE\xB1 \xF0\x9F\xA7\xAA"))
}
END_SECTION

START_SECTION((Thermo metadata survives mzML serialization, sorting, and reloading))
{
  PeakMap original;
  original.setDateTime(DateTime::fromString("2024-01-02T03:04:05", "yyyy-MM-ddThh:mm:ss"));
  original.setMetaValue("mzml_start_time_stamp", "2024-01-02T03:04:05.1234567Z");
  original.setMetaValue("Thermo instrument methods", "[\"method\\nsecond line\"]");
  original.getSample().setMetaValue("Thermo sample volume", 2.5);
  const std::string utf8_sample_name("M\xC3\xBC" "ller & sample \xCE\xB1 \xF0\x9F\xA7\xAA"); // "Müller & sample α 🧪" as UTF-8 bytes
  original.getSample().setName(utf8_sample_name);
  original.getSample().setComment("first line\nsecond line\tend");
  Instrument instrument;
  instrument.setName("Orbitrap Astral");
  instrument.setMetaValue("instrument serial number", "serial-123");
  IonSource source;
  source.setOrder(1);
  source.setIonizationMethod(IonSource::IonizationMethod::ESI);
  instrument.getIonSources().push_back(source);
  MassAnalyzer analyzer;
  analyzer.setOrder(2);
  analyzer.setType(MassAnalyzer::AnalyzerType::ORBITRAP);
  instrument.getMassAnalyzers().push_back(analyzer);
  IonDetector detector;
  detector.setOrder(3);
  detector.setType(IonDetector::Type::INDUCTIVEDETECTOR);
  instrument.getIonDetectors().push_back(detector);
  original.setInstrument(instrument);
  instrument.getMassAnalyzers()[0].setMetaValue("mass analyzer accession", "MS:1003379");
  original.getInstrumentConfigurations()["astral"] = instrument;

  MSSpectrum parent;
  parent.setNativeID("controllerType=0 controllerNumber=1 scan=10");
  parent.setRT(1);
  parent.setMSLevel(1);
  parent.setType(SpectrumSettings::SpectrumType::CENTROID);
  Peak1D peak;
  peak.setMZ(501); peak.setIntensity(10); parent.push_back(peak);
  peak.setMZ(499); peak.setIntensity(20); parent.push_back(peak);
  // Three independently sampled points versus two spectrum peaks; double precision matters.
  const vector<double> noise_mz = {498.123456789012, 500.345678901234, 502.567890123456};
  parent.setMetaValue("sampled noise m/z array", noise_mz);
  parent.setMetaValue("sampled noise intensity array", vector<double>{1.123456789012, 2.345678901234, 3.567890123456});
  parent.setMetaValue("sampled noise baseline array", vector<double>{0.123456789012, 0.234567890123, 0.345678901234});
  MSSpectrum::IntegerDataArray charges;
  charges.setName("charge array"); charges.push_back(1); charges.push_back(2);
  parent.getIntegerDataArrays().push_back(charges);
  Acquisition acquisition;
  acquisition.setMetaValue("Thermo trailer extra", "[{\"label\":\"example:\",\"value\":\"a & b\"}]");
  parent.getAcquisitionInfo().push_back(acquisition);
  original.addSpectrum(parent);

  MSSpectrum child;
  child.setNativeID("controllerType=0 controllerNumber=1 scan=11");
  child.setRT(2); child.setMSLevel(2);
  child.setType(SpectrumSettings::SpectrumType::CENTROID);
  child.push_back(peak);
  acquisition.setMetaValue("instrument_configuration_ref", "astral");
  child.getAcquisitionInfo().push_back(acquisition);
  Precursor precursor;
  precursor.setMZ(500);
  precursor.setMetaValue("selected ion m/z", 499.5);
  precursor.setIsolationWindowLowerOffset(0);
  precursor.setIsolationWindowUpperOffset(2);
  precursor.setMetaValue("isolation window lower offset", 0.0);
  precursor.setMetaValue("spectrum_ref", parent.getNativeID());
  precursor.setIntensity(30);
  precursor.setMetaValue("peak intensity unit accession", "MS:1000131");
  precursor.getActivationMethods().insert(Precursor::ActivationMethod::ETD);
  precursor.setMetaValue("supplemental beam-type collision-induced dissociation", "");
  DataValue energy(25.0);
  energy.setUnitType(DataValue::UnitType::UNIT_ONTOLOGY); energy.setUnit(266);
  precursor.setMetaValue("collision energy", energy);
  precursor.setMetaValue("supplemental collision energy", energy);
  child.getPrecursors().push_back(precursor);
  original.addSpectrum(child);

  MSSpectrum pda;
  pda.setNativeID("controllerType=4 controllerNumber=1 scan=1");
  pda.setRT(3); pda.setMSLevel(0); pda.setType(SpectrumSettings::SpectrumType::PROFILE);
  pda.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::ABSORPTION);
  pda.setMetaValue("mzml coordinate array", "wavelength");
  pda.setMetaValue("mzml intensity array", "absorption");
  peak.setMZ(220); peak.setIntensity(0.25); pda.push_back(peak);
  peak.setMZ(500); peak.setIntensity(0.5); pda.push_back(peak);
  ScanWindow window;
  window.begin = 220; window.end = 500; window.setMetaValue("unit_accession", "UO:0000018");
  pda.getInstrumentSettings().getScanWindows().push_back(window);
  original.addSpectrum(pda);

  MSChromatogram pressure;
  pressure.setNativeID("Analog#1_Pressure");
  pressure.setMetaValue("chromatogram type accession", "MS:1003019");
  pressure.setMetaValue("mzml intensity array", "pressure");
  pressure.setMetaValue("Thermo detector units", "bar");
  pressure.push_back(ChromatogramPeak(1, 200));
  pressure.push_back(ChromatogramPeak(2, 210));
  original.addChromatogram(pressure);

  MzMLFile file;
  string encoded;
  file.storeBuffer(encoded, original);
  for (const string& accession : {"MS:1000529", "MS:1003379", "MS:1002678", "MS:1002680", "MS:1002743", "MS:1002744", "MS:1002745", "MS:1000516", "MS:1000617", "MS:1003019", "MS:1000821"})
  {
    TEST_TRUE(StringUtils::hasSubstring(encoded, accession))
  }
  TEST_TRUE(StringUtils::hasSubstring(encoded, "2024-01-02T03:04:05.1234567Z"))
  TEST_TRUE(StringUtils::hasSubstring(encoded, "instrumentConfigurationRef=\"astral\""))
  TEST_TRUE(StringUtils::hasSubstring(encoded, "&#252;"))
  TEST_TRUE(StringUtils::hasSubstring(encoded, "&#129514;"))
  PeakMap loaded;
  file.loadBuffer(encoded, loaded);
  TEST_EQUAL(loaded.size(), 3)
  TEST_EQUAL(loaded.getSample().getName(), utf8_sample_name)
  TEST_EQUAL(loaded.getSample().getComment(), "first line\nsecond line\tend")
  TEST_EQUAL(loaded.getInstrumentConfigurations().size(), 1)
  TEST_EQUAL(loaded.getInstrumentConfigurations().at("astral").getMassAnalyzers()[0].getMetaValue("mass analyzer accession"), "MS:1003379")
  TEST_EQUAL(loaded[0].getMetaValue("sampled noise m/z array").toDoubleList(), noise_mz)
  TEST_EQUAL(loaded[0].getMetaValue("sampled noise intensity array").toDoubleList(), parent.getMetaValue("sampled noise intensity array").toDoubleList())
  TEST_EQUAL(loaded[0].getMetaValue("sampled noise baseline array").toDoubleList(), parent.getMetaValue("sampled noise baseline array").toDoubleList())
  TEST_EQUAL(loaded[0].getFloatDataArrays().size(), 0)
  TEST_EQUAL(loaded[0].getIntegerDataArrays()[0].size(), 2)
  TEST_EQUAL(loaded[0].getIntegerDataArrays()[0][0], 2) // charge follows sorted peak
  TEST_REAL_SIMILAR(loaded[1].getPrecursors()[0].getMZ(), 499.5)
  TEST_EQUAL(loaded[1].getPrecursors()[0].getMetaValue("isolation window target m/z"), 500.0)
  TEST_EQUAL(loaded[1].getPrecursors()[0].getMetaValue("spectrum_ref"), parent.getNativeID())
  TEST_EQUAL(loaded[1].getPrecursors()[0].getMetaValue("peak intensity unit accession"), "MS:1000131")
  TEST_TRUE(loaded[1].getPrecursors()[0].metaValueExists("supplemental collision energy"))
  TEST_EQUAL(loaded[2].size(), 2)
  TEST_REAL_SIMILAR(loaded[2][0].getMZ(), 220)
  TEST_EQUAL(loaded[2].getMetaValue("mzml intensity array"), "absorption")
  TEST_EQUAL(loaded.getChromatograms().size(), 1)
  TEST_EQUAL(loaded.getChromatograms()[0].size(), 2)
  TEST_EQUAL(loaded.getChromatograms()[0].getMetaValue("mzml intensity array"), "pressure")
  TEST_EQUAL(loaded.getChromatograms()[0].getMetaValue("Thermo detector units"), "bar")
  // Re-export must retain CV terms instead of falling back to unrelated generic arrays.
  string encoded_again;
  file.storeBuffer(encoded_again, loaded);
  TEST_TRUE(StringUtils::hasSubstring(encoded_again, "MS:1002743"))
  TEST_TRUE(StringUtils::hasSubstring(encoded_again, "MS:1002744"))
  TEST_TRUE(StringUtils::hasSubstring(encoded_again, "MS:1002745"))
  TEST_TRUE(StringUtils::hasSubstring(encoded_again, "MS:1000617"))
  TEST_TRUE(StringUtils::hasSubstring(encoded_again, "MS:1002678"))

  MzMLFile filtered_file;
  filtered_file.getOptions().setMZRange(makeRange(500.0, 502.0));
  PeakMap filtered;
  filtered_file.loadBuffer(encoded, filtered);
  TEST_EQUAL(filtered[0].size(), 1)
  for (const auto& name : {"sampled noise m/z array", "sampled noise intensity array", "sampled noise baseline array"})
  {
    TEST_EQUAL(filtered[0].getMetaValue(name).toDoubleList(), parent.getMetaValue(name).toDoubleList())
  }

  // PeakFileOptions::SampledNoise: SKIP does not load the noise arrays (the peaks and other arrays are kept), LOAD does,
  // as the format default of mzML
  MzMLFile noise_file;
  noise_file.getOptions().setSampledNoise(PeakFileOptions::SampledNoise::SKIP);
  PeakMap without_noise;
  noise_file.loadBuffer(encoded, without_noise);
  TEST_EQUAL(without_noise.size(), 3)
  TEST_EQUAL(without_noise[0].size(), 2)
  TEST_REAL_SIMILAR(without_noise[0][0].getMZ(), 499)
  TEST_EQUAL(without_noise[0].getIntegerDataArrays().size(), 1)
  TEST_EQUAL(without_noise[0].getIntegerDataArrays()[0].size(), 2)
  TEST_EQUAL(without_noise[0].getFloatDataArrays().size(), 0)
  TEST_EQUAL(without_noise[2].size(), 2)
  TEST_EQUAL(without_noise.getChromatograms()[0].size(), 2)
  for (const auto& name : {"sampled noise m/z array", "sampled noise intensity array", "sampled noise baseline array"})
  {
    TEST_FALSE(without_noise[0].metaValueExists(name))
  }
  // nor as a spectrum userParam of that name (e.g. written by another program)
  string with_user_param = encoded;
  const Size scan_list = with_user_param.find("<scanList");
  TEST_NOT_EQUAL(scan_list, string::npos)
  // (not converted either: this value is no xsd:double)
  with_user_param.insert(scan_list, "<userParam name=\"sampled noise intensity array\" type=\"xsd:double\" value=\"n/a\"/>\n");
  PeakMap user_param_skipped;
  noise_file.loadBuffer(with_user_param, user_param_skipped);
  TEST_FALSE(user_param_skipped[0].metaValueExists("sampled noise intensity array"))
  TEST_EQUAL(user_param_skipped[0].size(), 2)
  noise_file.getOptions().setSampledNoise(PeakFileOptions::SampledNoise::LOAD);
  PeakMap with_noise;
  noise_file.loadBuffer(encoded, with_noise);
  for (const auto& name : {"sampled noise m/z array", "sampled noise intensity array", "sampled noise baseline array"})
  {
    TEST_EQUAL(with_noise[0].getMetaValue(name).toDoubleList(), parent.getMetaValue(name).toDoubleList())
  }

  // A zero-valued measurement is distinct from an absent intensity: the "peak intensity"
  // meta value forces the export of a zero intensity (as ThermoRawFileParser does). Editing
  // a previously zero isolation offset must override its preservation metadata.
  auto& edited_precursor = loaded[1].getPrecursors()[0];
  edited_precursor.setIntensity(0);
  edited_precursor.setMetaValue("peak intensity", 0.0);
  edited_precursor.setIsolationWindowLowerOffset(1.25);
  file.storeBuffer(encoded_again, loaded);
  TEST_TRUE(StringUtils::hasSubstring(encoded_again, "name=\"peak intensity\" value=\"0\""))
  PeakMap edited;
  file.loadBuffer(encoded_again, edited);
  TEST_REAL_SIMILAR(edited[1].getPrecursors()[0].getIsolationWindowLowerOffset(), 1.25)
  TEST_REAL_SIMILAR(edited[1].getPrecursors()[0].getIntensity(), 0)
  TEST_EQUAL(edited[1].getPrecursors()[0].getMetaValue("peak intensity unit accession"), "MS:1000131")
}
END_SECTION

START_SECTION((data array names and the fraction identifier are XML-escaped))
{
  // These two are the values a writer takes verbatim from the data: the name of a non-standard
  // data array (from the input file, or set by a tool) and the fraction identifier (from the
  // experimental design). Written unescaped, an '&' or '<' in them produced mzML that no reader
  // can parse, including OpenMS' own.
  const std::string tricky = "a & b < c > \"d\"";

  PeakMap original;
  original.setFractionIdentifier(tricky);
  MSSpectrum spectrum;
  spectrum.setNativeID("scan=1");
  spectrum.setRT(1); spectrum.setMSLevel(1);
  spectrum.push_back(Peak1D(100.0, 1.0f));
  MSSpectrum::FloatDataArray fda;
  fda.setName(tricky);
  fda.push_back(1.0f);
  spectrum.getFloatDataArrays().push_back(fda);
  MSSpectrum::IntegerDataArray ida;
  ida.setName(tricky);
  ida.push_back(2);
  spectrum.getIntegerDataArrays().push_back(ida);
  original.addSpectrum(spectrum);

  MSChromatogram chromatogram;
  chromatogram.setNativeID("chrom=1");
  chromatogram.push_back(ChromatogramPeak(1, 200));
  MSChromatogram::FloatDataArray cfda;
  cfda.setName(tricky);
  cfda.push_back(3.0f);
  chromatogram.getFloatDataArrays().push_back(cfda);
  original.addChromatogram(chromatogram);

  MzMLFile file;
  std::string encoded;
  file.storeBuffer(encoded, original);
  TEST_TRUE(StringUtils::hasSubstring(encoded, "a &amp; b &lt; c &gt;"))
  TEST_FALSE(StringUtils::hasSubstring(encoded, "value=\"a & b"))

  PeakMap loaded;
  file.loadBuffer(encoded, loaded); // an unescaped '&' makes this throw
  ABORT_IF(loaded.size() != 1)
  TEST_EQUAL(loaded.getFractionIdentifier(), tricky)
  ABORT_IF(loaded[0].getFloatDataArrays().empty())
  TEST_EQUAL(loaded[0].getFloatDataArrays()[0].getName(), tricky)
  ABORT_IF(loaded[0].getIntegerDataArrays().empty())
  TEST_EQUAL(loaded[0].getIntegerDataArrays()[0].getName(), tricky)
  ABORT_IF(loaded.getChromatograms().empty() || loaded.getChromatograms()[0].getFloatDataArrays().empty())
  TEST_EQUAL(loaded.getChromatograms()[0].getFloatDataArrays()[0].getName(), tricky)
}
END_SECTION

START_SECTION(([EXTRA] non-ASCII software version, checksum, external spectrum ID and index IDs are written as character references))
{
  // The document is declared ISO-8859-1; raw UTF-8 bytes would be read back as Latin-1 (garbled).
  auto utf8NonAscii = [](const char8_t* text) { return std::string(reinterpret_cast<const char*>(text)); };
  const std::string native_id = utf8NonAscii(u8"scan=1 \u8c31\u00f6");
  const std::string version = utf8NonAscii(u8"1.0-\u8c31\u00e9");
  const std::string checksum = utf8NonAscii(u8"\u00f6\u8c31");
  const std::string external_id = utf8NonAscii(u8"ext \u00e4\u8c31");
  const std::string chromatogram_id = utf8NonAscii(u8"chrom \u00fc\u8c31");

  PeakMap original;
  original.getInstrument().getSoftware().setName("Xcalibur");
  original.getInstrument().getSoftware().setVersion(version);
  SourceFile source_file;
  source_file.setNameOfFile("a.raw");
  source_file.setPathToFile("file:///data");
  source_file.setChecksum(checksum, SourceFile::ChecksumType::MD5);
  original.getSourceFiles().push_back(source_file);
  MSSpectrum spectrum;
  spectrum.setNativeID(native_id);
  spectrum.setRT(1); spectrum.setMSLevel(1);
  spectrum.push_back(Peak1D(100.0, 1.0f));
  Acquisition acquisition;
  acquisition.setIdentifier(external_id);
  spectrum.getAcquisitionInfo().push_back(acquisition);
  original.addSpectrum(spectrum);
  MSChromatogram chromatogram;
  chromatogram.setNativeID(chromatogram_id);
  chromatogram.push_back(ChromatogramPeak(1, 200));
  original.addChromatogram(chromatogram);

  std::string filename;
  NEW_TMP_FILE(filename)
  MzMLFile file;
  file.getOptions().setWriteIndex(true);
  file.store(filename, original);

  std::ifstream in(filename, std::ios::binary);
  const std::string content((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
  TEST_EQUAL(std::count_if(content.begin(), content.end(), [](char c) { return static_cast<unsigned char>(c) >= 0x80; }), 0)
  TEST_TRUE(StringUtils::hasSubstring(content, "&#"))

  PeakMap loaded;
  file.load(filename, loaded);
  ABORT_IF(loaded.size() != 1 || loaded.getChromatograms().size() != 1)
  TEST_STRING_EQUAL(loaded.getInstrument().getSoftware().getVersion(), version)
  ABORT_IF(loaded.getSourceFiles().empty())
  TEST_STRING_EQUAL(loaded.getSourceFiles()[0].getChecksum(), checksum)
  TEST_STRING_EQUAL(loaded[0].getNativeID(), native_id)
  ABORT_IF(loaded[0].getAcquisitionInfo().empty())
  TEST_STRING_EQUAL(loaded[0].getAcquisitionInfo()[0].getIdentifier(), external_id)
  TEST_STRING_EQUAL(loaded.getChromatograms()[0].getNativeID(), chromatogram_id)

  // the index refers to the spectrum and chromatogram by their (decoded) IDs
  IndexedMzMLDecoder decoder;
  IndexedMzMLDecoder::OffsetVector spectra_offsets, chromatograms_offsets;
  const std::streampos index_offset = decoder.findIndexListOffset(filename);
  TEST_EQUAL(decoder.parseOffsets(filename, index_offset, spectra_offsets, chromatograms_offsets), 0)
  ABORT_IF(spectra_offsets.size() != 1 || chromatograms_offsets.size() != 1)
  TEST_STRING_EQUAL(spectra_offsets[0].first, native_id)
  TEST_STRING_EQUAL(chromatograms_offsets[0].first, chromatogram_id)
}
END_SECTION

// An indexed file of several MB is loaded in parallel parts (one per thread or more, at least 1 MB each), also with the
// spectrum filters of the options (MS levels, RT and precursor m/z range). Every load gives the experiment that the serial
// streaming parse (one thread) gives.
START_SECTION(([EXTRA] load() of an indexed file in parallel, with and without filters, equals the serial load))
{
  MSExperiment written;
  for (int s = 0; s < 240; ++s)
  {
    MSSpectrum spectrum;
    spectrum.setNativeID("scan=" + std::to_string(s + 1));
    spectrum.setRT(10.0 + 2.5 * s);
    spectrum.setMSLevel(s % 4 == 0 ? 1 : 2);
    if (spectrum.getMSLevel() == 2)
    {
      Precursor precursor;
      precursor.setMZ(400.0 + (s * 37) % 600);
      precursor.setCharge(2);
      spectrum.getPrecursors().push_back(precursor);
    }
    for (int k = 0; k < 1500; ++k)
    {
      spectrum.push_back(Peak1D(200.0 + 0.61 * k + 0.001 * s, 100.0 + (k * 7 + s) % 997));
    }
    written.addSpectrum(spectrum);
  }
  MSChromatogram chromatogram;
  chromatogram.setNativeID("TIC");
  for (int k = 0; k < 100; ++k) { chromatogram.push_back(ChromatogramPeak(10.0 + 6.0 * k, 1e5 + k)); }
  written.addChromatogram(chromatogram);
  std::string indexed_file;
  NEW_TMP_FILE(indexed_file);
  MzMLFile writer;
  writer.getOptions().setWriteIndex(true);
  writer.store(indexed_file, written);
  TEST_EQUAL(MzMLFile().hasIndex(indexed_file), true)
  TEST_EQUAL(File::fileSize(indexed_file) > 4 * (1 << 20), true) // enough for several parallel parts

  std::vector<std::pair<std::string, PeakFileOptions>> cases(7);
  cases[0].first = "no filter";
  cases[1].first = "MS1";
  cases[1].second.addMSLevel(1);
  cases[2].first = "MS2";
  cases[2].second.addMSLevel(2);
  cases[3].first = "RT range";
  cases[3].second.setRTRange(DRange<1>(DPosition<1>(150.0), DPosition<1>(450.0)));
  cases[4].first = "precursor m/z range";
  cases[4].second.setPrecursorMZRange(DRange<1>(DPosition<1>(500.0), DPosition<1>(700.0)));
  cases[5].first = "MS2, RT and m/z range";
  cases[5].second.addMSLevel(2);
  cases[5].second.setRTRange(DRange<1>(DPosition<1>(150.0), DPosition<1>(450.0)));
  cases[5].second.setMZRange(DRange<1>(DPosition<1>(300.0), DPosition<1>(600.0)));
  cases[6].first = "MS1 peaks skipped";
  cases[6].second.setSkipPeaksMSLevels({1});

  auto load = [&](const PeakFileOptions& options, [[maybe_unused]] int threads)
  {
#ifdef _OPENMP
    const int max_threads = omp_get_max_threads();
    omp_set_num_threads(threads);
#endif
    MzMLFile reader;
    reader.setOptions(options);
    MSExperiment loaded;
    reader.load(indexed_file, loaded);
#ifdef _OPENMP
    omp_set_num_threads(max_threads);
#endif
    return loaded;
  };
  for (const auto& [name, options] : cases)
  {
    const MSExperiment serial = load(options, 1);
    TEST_EQUAL(serial.empty(), false)
    for (int threads : {2, 4})
    {
      const MSExperiment parallel = load(options, threads);
      TEST_EQUAL(parallel.size(), serial.size())
      TEST_EQUAL(parallel == serial, true)
    }
  }
  // the filters do filter
  TEST_EQUAL(load(cases[1].second, 4).size(), 60)
  TEST_EQUAL(load(cases[2].second, 4).size(), 180)
  const MSExperiment skipped = load(cases[6].second, 4);
  TEST_EQUAL(skipped.size(), 240)
  Size with_peaks = 0;
  for (const MSSpectrum& s : skipped) { with_peaks += !s.empty(); }
  TEST_EQUAL(with_peaks, 180)
}
END_SECTION

START_SECTION(([EXTRA] load: a userParam name with non-ASCII characters is reported with the file))
{
  // Meta value names have to be ASCII, but a file can have another one (from another program, or written before
  // that rule): the stored ASCII name is replaced by "Intensitaet" with an umlaut, as a character reference of
  // the same length (the file has an index)
  MSExperiment exp;
  MSSpectrum spectrum;
  spectrum.setRT(1.0);
  spectrum.setMSLevel(1);
  spectrum.setNativeID("scan=1");
  spectrum.push_back(Peak1D(100.0, 1.0));
  spectrum.setMetaValue("ascii_name_0123", 35.0);
  exp.addSpectrum(spectrum);
  std::string stored;
  NEW_TMP_FILE(stored)
  MzMLFile().store(stored, exp);
  std::string document;
  {
    std::ifstream is(stored, std::ios::binary);
    std::stringstream buffer;
    buffer << is.rdbuf();
    document = buffer.str();
  }
  TEST_EQUAL(document.find("name=\"ascii_name_0123\"") != std::string::npos, true)
  StringUtils::substitute(document, "name=\"ascii_name_0123\"", "name=\"Intensit&#228;t\"");
  std::string filename;
  NEW_TMP_FILE(filename)
  {
    std::ofstream os(filename, std::ios::binary);
    os << document;
  }
  MSExperiment loaded;
  TEST_EXCEPTION_WITH_MESSAGE(Exception::ParseError, MzMLFile().load(filename, loaded),
                              "the value 'Intensit\xC3\xA4t' was used but is not valid; Meta value names must not contain non-ASCII characters! in: " + filename)
}
END_SECTION

START_SECTION(([EXTRA] store() in parallel writes the bytes of the serial store, with a correct index, also compressed))
{
  for (const bool renew_native_ids : {false, true})
  {
    const MSExperiment exp = manySpectra(renew_native_ids);
    std::vector<PeakFileOptions> cases(6);
    cases[1].setCompression(true);
    MSNumpressCoder::NumpressConfig np_mz, np_int;
    np_mz.np_compression = MSNumpressCoder::LINEAR;
    np_mz.estimate_fixed_point = true;
    np_int.np_compression = MSNumpressCoder::SLOF;
    np_int.estimate_fixed_point = true;
    cases[2].setNumpressConfigurationMassTime(np_mz);
    cases[2].setNumpressConfigurationIntensity(np_int);
    cases[3].setZstdCompression(true);
    cases[4].setMz32Bit(true);
    cases[4].setIntensity32Bit(false);
    cases[5].setWriteIndex(false);
    for (Size i = 0; i < cases.size(); ++i)
    {
      const PeakFileOptions& options = cases[i];
      std::string serial_file;
      NEW_TMP_FILE(serial_file)
      storeWithThreads(serial_file, exp, options, 1);
      const std::string serial = fileText(serial_file);
      if (options.getWriteIndex()) { TEST_EQUAL(wrongOffsets(serial, exp.size() + 1), 0) }
      for (const int threads : {3, 8})
      {
        std::string parallel_file;
        NEW_TMP_FILE(parallel_file)
        storeWithThreads(parallel_file, exp, options, threads);
        const std::string parallel = fileText(parallel_file);
        TEST_EQUAL(parallel.size(), serial.size())
        TEST_EQUAL(parallel == serial, true)
        if (options.getWriteIndex()) { TEST_EQUAL(wrongOffsets(parallel, exp.size() + 1), 0) }
      }
    }
  }
  const MSExperiment exp = manySpectra(false);
  {
    // gzip output has no file position (tellp() is -1): the index of the parallel store must still be the one of the
    // serial loop, which records -1 + 3 for every spectrum
    std::string serial_gz, parallel_gz;
    NEW_TMP_FILE_EXT(serial_gz, ".mzML.gz")
    NEW_TMP_FILE_EXT(parallel_gz, ".mzML.gz")
    storeWithThreads(serial_gz, exp, PeakFileOptions(), 1);
    storeWithThreads(parallel_gz, exp, PeakFileOptions(), 4);
    const std::string serial = gunzip(serial_gz), parallel = gunzip(parallel_gz);
    TEST_EQUAL(serial.find("</indexedmzML>") != std::string::npos, true)
    TEST_EQUAL(parallel.size(), serial.size())
    TEST_EQUAL(parallel == serial, true)
    Size serial_offsets = 0;
    for (Size at = parallel.find("\">2</offset>"); at != std::string::npos; at = parallel.find("\">2</offset>", at + 1)) { ++serial_offsets; }
    TEST_EQUAL(serial_offsets, exp.size() + 1)   // and the chromatogram
  }
  {
    // the same for bzip2 (its output bytes depend only on the text)
    std::string serial_bz2, parallel_bz2;
    NEW_TMP_FILE_EXT(serial_bz2, ".mzML.bz2")
    NEW_TMP_FILE_EXT(parallel_bz2, ".mzML.bz2")
    storeWithThreads(serial_bz2, exp, PeakFileOptions(), 1);
    storeWithThreads(parallel_bz2, exp, PeakFileOptions(), 4);
    TEST_EQUAL(fileText(parallel_bz2) == fileText(serial_bz2), true)
  }
#ifdef _OPENMP
  {
    // called from inside a parallel region: the serial loop
    std::string serial_file, nested_file;
    NEW_TMP_FILE(serial_file)
    NEW_TMP_FILE(nested_file)
    storeWithThreads(serial_file, exp, PeakFileOptions(), 1);
    Threads t(4);
#pragma omp parallel num_threads(2)
    {
#pragma omp single
      MzMLFile().store(nested_file, exp);
    }
    TEST_EQUAL(fileText(nested_file) == fileText(serial_file), true)
  }
#endif
}
END_SECTION

#ifdef _OPENMP
START_SECTION(([EXTRA] store() in parallel throws when a chunk cannot be written, instead of writing a truncated file))
{
  // the serial loop (one thread) writes to the file stream directly and keeps its behaviour; this is about the chunk
  // buffers of the parallel path
  const MSExperiment exp = manySpectra(false);   // spectrum 523 is in a later chunk
  std::string filename;
  NEW_TMP_FILE(filename)
  struct GlobalLocale
  {
    std::locale previous;
    explicit GlobalLocale(const std::locale& l) : previous(std::locale::global(l)) {}
    ~GlobalLocale() { std::locale::global(previous); }
  };
  struct ProgressDepth : ProgressLogger
  {
    static int get() { return recursion_depth_.load(); }
  };
  const int depth = ProgressDepth::get();
  bool threw = false;
  std::string what;
  {
    GlobalLocale failing(std::locale(std::locale::classic(), new FailingNumPut));
    try
    {
      storeWithThreads(filename, exp, PeakFileOptions(), 4);
    }
    catch (const std::runtime_error& e)
    {
      threw = true;
      what = e.what();
    }
  }
  TEST_EQUAL(threw, true)
  TEST_STRING_EQUAL(what, "injected write failure")
  TEST_EQUAL(ProgressDepth::get(), depth)   // the progress display of the failed store was ended
}
END_SECTION
#endif

END_TEST
