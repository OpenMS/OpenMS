// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Marc Sturm $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/TestFileValidation.h>
#include <OpenMS/CompoundFileTestWriter.h>
#include <OpenMS/test_config.h>

///////////////////////////
#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/FORMAT/FileTypes.h>
#include <OpenMS/FORMAT/DATAACCESS/MSDataStoringConsumer.h>
#include <OpenMS/FORMAT/DATAACCESS/MSDataTransformingConsumer.h>
#include <OpenMS/FORMAT/MzMLFile.h>
#include <OpenMS/FORMAT/MzPeakFile.h>
#include <OpenMS/IONMOBILITY/IMDataConverter.h>
#include <OpenMS/IONMOBILITY/IMTypes.h>
#include <OpenMS/FORMAT/FeatureMapArrowIO.h>
#include <OpenMS/FORMAT/ImzMLFile.h>
#include <OpenMS/FORMAT/SqliteConnector.h>
#include <OpenMS/FORMAT/ZipArchiveFile.h>
#include <OpenMS/IMAGING/MSImagingExperiment.h>
#include <OpenMS/IMAGING/OnDiscMSImagingExperiment.h>
///////////////////////////

#include <OpenMS/KERNEL/FeatureMap.h>
#include <OpenMS/KERNEL/ConsensusMap.h>
#include <OpenMS/KERNEL/ConsensusFeature.h>
#include <OpenMS/KERNEL/MSSpectrum.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/SYSTEM/File.h>
#include <OpenMS/SYSTEM/SystemSettings.h>
#include <OpenMS/SYSTEM/TempFiles.h>
#include <OpenMS/METADATA/ProteinIdentification.h>
#include <OpenMS/METADATA/PeptideIdentification.h>
#include <OpenMS/METADATA/PeptideIdentificationList.h>
#include <OpenMS/METADATA/ID/IdentificationData.h>
#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/CONCEPT/Constants.h>
#ifdef WITH_SCIEX_WIFF
#include <OpenMS/SciexWiffTestFixture.h>
#endif
#ifdef WITH_OPENTIMS
#include "BrukerTimsTestData.h"
#endif

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <map>
#include <set>

START_TEST(FileHandler, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

using namespace OpenMS;
using namespace std;

START_SECTION((static FileTypes::Type getTypeByFileName(const std::string &filename)))
FileHandler tmp;
TEST_EQUAL(tmp.getTypeByFileName("test.bla"), FileTypes::UNKNOWN)
TEST_EQUAL(tmp.getTypeByFileName("test.dta"), FileTypes::DTA)
TEST_EQUAL(tmp.getTypeByFileName("test.DTA2D"), FileTypes::DTA2D)
TEST_EQUAL(tmp.getTypeByFileName("test.MzData"), FileTypes::MZDATA)
TEST_EQUAL(tmp.getTypeByFileName("test.MZXML"), FileTypes::MZXML)
TEST_EQUAL(tmp.getTypeByFileName("test.featureXML"), FileTypes::FEATUREXML)
TEST_EQUAL(tmp.getTypeByFileName("test.idXML"), FileTypes::IDXML)
TEST_EQUAL(tmp.getTypeByFileName("test.consensusXML"), FileTypes::CONSENSUSXML)
TEST_EQUAL(tmp.getTypeByFileName("test.mGf"), FileTypes::MGF)
TEST_EQUAL(tmp.getTypeByFileName("test.ini"), FileTypes::INI)
TEST_EQUAL(tmp.getTypeByFileName("test.toPPas"), FileTypes::TOPPAS)
TEST_EQUAL(tmp.getTypeByFileName("test.TraFoXML"), FileTypes::TRANSFORMATIONXML)
TEST_EQUAL(tmp.getTypeByFileName("test.MzML"), FileTypes::MZML)
TEST_EQUAL(tmp.getTypeByFileName("test.imzML"), FileTypes::IMZML)
TEST_EQUAL(tmp.getTypeByFileName(OPENMS_GET_TEST_DATA_PATH("ImzMLFile_1_Example_Continuous.imzML")), FileTypes::IMZML)
TEST_EQUAL(tmp.getTypeByFileName(OPENMS_GET_TEST_DATA_PATH("MzMLFile_6_uncompressed.mzML.bz2")), FileTypes::MZML)
TEST_EQUAL(tmp.getTypeByFileName(OPENMS_GET_TEST_DATA_PATH("MzMLFile_6_uncompressed.mzML.gz")), FileTypes::MZML)
TEST_EQUAL(tmp.getTypeByFileName("test.mS2"), FileTypes::MS2)
TEST_EQUAL(tmp.getTypeByFileName("test.pepXML"), FileTypes::PEPXML)
TEST_EQUAL(tmp.getTypeByFileName("test.pep.xml"), FileTypes::PEPXML)
TEST_EQUAL(tmp.getTypeByFileName("test.protXML"), FileTypes::PROTXML)
TEST_EQUAL(tmp.getTypeByFileName("test.prot.xml"), FileTypes::PROTXML)
TEST_EQUAL(tmp.getTypeByFileName("test.mzid"), FileTypes::MZIDENTML)
TEST_EQUAL(tmp.getTypeByFileName("test.GELML"), FileTypes::GELML)
TEST_EQUAL(tmp.getTypeByFileName("test.TRAML"), FileTypes::TRAML)
TEST_EQUAL(tmp.getTypeByFileName("test.MSP"), FileTypes::MSP)
TEST_EQUAL(tmp.getTypeByFileName("test.OMSSAXML"), FileTypes::OMSSAXML)
TEST_EQUAL(tmp.getTypeByFileName("test.png"), FileTypes::PNG)
TEST_EQUAL(tmp.getTypeByFileName("./foo.bar/XMass/fid"), FileTypes::XMASS);
TEST_EQUAL(tmp.getTypeByFileName("test.TSV"), FileTypes::TSV)
TEST_EQUAL(tmp.getTypeByFileName("test.PEPLIST"), FileTypes::PEPLIST)
TEST_EQUAL(tmp.getTypeByFileName("test.HARDKLOER"), FileTypes::HARDKLOER)
TEST_EQUAL(tmp.getTypeByFileName("test.fasta"), FileTypes::FASTA)
TEST_EQUAL(tmp.getTypeByFileName("test.peff"), FileTypes::PEFF)
TEST_EQUAL(tmp.getTypeByFileName("test.EDTA"), FileTypes::EDTA)
TEST_EQUAL(tmp.getTypeByFileName("test.csv"), FileTypes::CSV)
TEST_EQUAL(tmp.getTypeByFileName("test.bedrmod"), FileTypes::BEDRMOD)
TEST_EQUAL(tmp.getTypeByFileName("ordinary.bed"), FileTypes::UNKNOWN)
TEST_EQUAL(tmp.getTypeByFileName("test.txt"), FileTypes::TXT)
// new 3.6 directory-based parquet bundle types
TEST_EQUAL(tmp.getTypeByFileName("test.idparquet"), FileTypes::IDPARQUET)
TEST_EQUAL(tmp.getTypeByFileName("test.featureparquet"), FileTypes::FEATUREPARQUET)
TEST_EQUAL(tmp.getTypeByFileName("test.consensusparquet"), FileTypes::CONSENSUSPARQUET)
// Bruker TimsTOF: a ".d" directory and its zipped ".d.zip" form both resolve by name.
// For ".d.zip" the ".zip" compression suffix is stripped, leaving ".d" -> BRUKER_TDF.
TEST_EQUAL(tmp.getTypeByFileName("sample.d"), FileTypes::BRUKER_TDF)
TEST_EQUAL(tmp.getTypeByFileName("sample.d.zip"), FileTypes::BRUKER_TDF)
TEST_EQUAL(tmp.getTypeByFileName("/data/run 1.d.zip"), FileTypes::BRUKER_TDF)
TEST_EQUAL(tmp.getTypeByFileName("plain_archive.zip"), FileTypes::UNKNOWN) // a plain .zip is not a Bruker .d
// SCIEX .wiff: by name only; its .wiff.scan companion is no type of its own
TEST_EQUAL(tmp.getTypeByFileName("run.wiff"), FileTypes::WIFF)
TEST_EQUAL(tmp.getTypeByFileName("/data/RUN 1.WIFF"), FileTypes::WIFF)
TEST_EQUAL(tmp.getTypeByFileName("run.wiff.scan"), FileTypes::UNKNOWN)
END_SECTION

START_SECTION((static bool hasValidExtension(const std::string& filename, const FileTypes::Type type)))
TEST_EQUAL(FileHandler::hasValidExtension("test.bla", FileTypes::UNKNOWN), true)
TEST_EQUAL(FileHandler::hasValidExtension("test.idXML", FileTypes::IDXML), true)
TEST_EQUAL(FileHandler::hasValidExtension("test.consensusXML", FileTypes::CONSENSUSXML), true)

// tmp (UNKNOWN)
TEST_EQUAL(FileHandler::hasValidExtension("test.tmp", FileTypes::UNKNOWN), true)
TEST_EQUAL(FileHandler::hasValidExtension("test.tmp", FileTypes::IDXML), true)
TEST_EQUAL(FileHandler::hasValidExtension("test.tmp", FileTypes::CONSENSUSXML), true)

// known other file type
TEST_EQUAL(FileHandler::hasValidExtension("test.consensusXML", FileTypes::IDXML), false)
TEST_EQUAL(FileHandler::hasValidExtension("test.idXML", FileTypes::CONSENSUSXML), false)
END_SECTION

START_SECTION((static FileTypes::Type getTypeByContent(const std::string &filename)))
  FileHandler tmp;
  TEST_EQUAL(tmp.getTypeByContent(OPENMS_GET_TEST_DATA_PATH("MzDataFile_1.mzData")), FileTypes::MZDATA)
  TEST_EQUAL(tmp.getTypeByContent(OPENMS_GET_TEST_DATA_PATH("MzXMLFile_1.mzXML")), FileTypes::MZXML)
  TEST_EQUAL(tmp.getTypeByContent(OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML")), FileTypes::MZML)
  TEST_EQUAL(tmp.getTypeByContent(OPENMS_GET_TEST_DATA_PATH("ImzMLFile_1_Example_Continuous.imzML")), FileTypes::IMZML)
  TEST_EQUAL(tmp.getTypeByContent(OPENMS_GET_TEST_DATA_PATH("MzMLFile_6_uncompressed.mzML.bz2")), FileTypes::MZML)
  TEST_EQUAL(tmp.getTypeByContent(OPENMS_GET_TEST_DATA_PATH("MzMLFile_6_uncompressed.mzML.gz")), FileTypes::MZML)
  TEST_EQUAL(tmp.getTypeByContent(OPENMS_GET_TEST_DATA_PATH("MzIdentML_3runs.mzid")), FileTypes::MZIDENTML)
  TEST_EQUAL(tmp.getTypeByContent(OPENMS_GET_TEST_DATA_PATH("FeatureXMLFile_1.featureXML")), FileTypes::FEATUREXML)
  TEST_EQUAL(tmp.getTypeByContent(OPENMS_GET_TEST_DATA_PATH("ConsensusXMLFile_1.consensusXML")), FileTypes::CONSENSUSXML)
  TEST_EQUAL(tmp.getTypeByContent(OPENMS_GET_TEST_DATA_PATH("IdXMLFile_whole.idXML")), FileTypes::IDXML)
  TEST_EQUAL(tmp.getTypeByContent(OPENMS_GET_TEST_DATA_PATH("DTAFile_test.dta")), FileTypes::DTA)
  TEST_EQUAL(tmp.getTypeByContent(OPENMS_GET_TEST_DATA_PATH("DTA2DFile_test_1.dta2d")), FileTypes::DTA2D)
  TEST_EQUAL(tmp.getTypeByContent(OPENMS_GET_TEST_DATA_PATH("DTA2DFile_test_2.dta2d")), FileTypes::DTA2D)
  TEST_EQUAL(tmp.getTypeByContent(OPENMS_GET_TEST_DATA_PATH("class_test_infile.txt")), FileTypes::UNKNOWN)
  TEST_EQUAL(tmp.getTypeByContent(OPENMS_GET_TEST_DATA_PATH("TransformationXMLFile_1.trafoXML")), FileTypes::TRANSFORMATIONXML)
  TEST_EQUAL(tmp.getTypeByContent(OPENMS_GET_TEST_DATA_PATH("FASTAFile_test.fasta")), FileTypes::FASTA)
  TEST_EQUAL(tmp.getTypeByContent(OPENMS_GET_TEST_DATA_PATH("FileHandler_toppas.toppas")), FileTypes::TOPPAS)
  TEST_EQUAL(tmp.getTypeByContent(OPENMS_GET_TEST_DATA_PATH("FileHandler_MGFbyContent1.mgf")), FileTypes::MGF) // detect via 'FORMAT=Mascot generic\n'
  TEST_EQUAL(tmp.getTypeByContent(OPENMS_GET_TEST_DATA_PATH("FileHandler_MGFbyContent2.mgf")), FileTypes::MGF) // detect via 'BEGIN IONS\n'

  TEST_EXCEPTION(Exception::FileNotFound, tmp.getTypeByContent("/bli/bla/bluff"))
END_SECTION

START_SECTION((static FileTypes::Type getType(const std::string &filename)))
  FileHandler tmp;
  TEST_EQUAL(tmp.getType(OPENMS_GET_TEST_DATA_PATH("header_file.h")), FileTypes::UNKNOWN)
  TEST_EQUAL(tmp.getType(OPENMS_GET_TEST_DATA_PATH("class_test_infile.txt")), FileTypes::TXT)
  TEST_EQUAL(tmp.getType(OPENMS_GET_TEST_DATA_PATH("IdXMLFile_whole.idXML")), FileTypes::IDXML)
  TEST_EQUAL(tmp.getType(OPENMS_GET_TEST_DATA_PATH("ConsensusXMLFile.consensusXML")), FileTypes::CONSENSUSXML)
  TEST_EQUAL(tmp.getType(OPENMS_GET_TEST_DATA_PATH("TransformationXMLFile_1.trafoXML")), FileTypes::TRANSFORMATIONXML)
  TEST_EQUAL(tmp.getType(OPENMS_GET_TEST_DATA_PATH("FileHandler_toppas.toppas")), FileTypes::TOPPAS)
  TEST_EQUAL(tmp.getType(OPENMS_GET_TEST_DATA_PATH("pepnovo.txt")), FileTypes::TXT)

  // .d.zip: a zipped Bruker TimsTOF .d directory. getType() looks at the list of entries of
  // the archive (see BrukerTimsFile_test for archives with entries). A file whose entries
  // cannot be listed, as this one, is taken for Bruker data by its name; the reader then
  // reports what is wrong with it.
  {
    std::string dzip_base;
    NEW_TMP_FILE(dzip_base)
    std::string dzip = dzip_base + ".d.zip";
    { std::ofstream os(dzip.c_str()); os << "PK\003\004 placeholder (contents irrelevant for type detection)"; }
    TEST_EQUAL(File::exists(dzip), true)
#ifdef WITH_OPENTIMS
    TEST_EQUAL(tmp.getType(dzip), FileTypes::BRUKER_TDF)
#else
    TEST_EQUAL(tmp.getType(dzip), FileTypes::UNKNOWN) // the .d family requires WITH_OPENTIMS
#endif
    File::remove(dzip);
    // an archive that can be read but has no entries (just the end of central directory record) holds no .d
    { std::ofstream os(dzip.c_str(), std::ios::binary); os << std::string("PK\005\006", 4) << std::string(18, '\0'); }
    TEST_EQUAL(tmp.getType(dzip), FileTypes::UNKNOWN)
    File::remove(dzip);
  }

  // .wiff: a SCIEX WIFF file is a Compound File Binary (OLE2) container, which getType() checks for (WITH_SCIEX_WIFF)
  {
    std::string wiff_base;
    NEW_TMP_FILE(wiff_base)
    const std::string wiff = wiff_base + ".wiff";
    { std::ofstream os(wiff.c_str(), std::ios::binary); os << "not a compound file"; }
    TEST_EQUAL(tmp.getType(wiff), FileTypes::UNKNOWN)
    File::remove(wiff);

    Test::CompoundFileTestWriter writer;
    writer.addStream("/SampleSubtree/Sample1/Idx", std::vector<std::uint8_t>(16, 0));
    writer.write(wiff);
#ifdef WITH_SCIEX_WIFF
    TEST_EQUAL(tmp.getType(wiff), FileTypes::WIFF)
#else
    TEST_EQUAL(tmp.getType(wiff), FileTypes::UNKNOWN) // .wiff requires WITH_SCIEX_WIFF
#endif
    // a .wiff is no allowed type for a reader of mzML only
    PeakMap wiff_exp;
    TEST_EXCEPTION(Exception::ParseError, FileHandler().loadExperiment(wiff, wiff_exp, {FileTypes::MZML}))
    File::remove(wiff);
    // a .wiff that is not there is reported as missing, not as of unknown type
    TEST_EXCEPTION(Exception::FileNotFound, tmp.getType(wiff))
  }

  TEST_EXCEPTION(Exception::FileNotFound, tmp.getType("/bli/bla/bluff"))

  // a remote location: by its name (without the query), its content is not looked at
  TEST_EQUAL(tmp.getType("s3://bucket/data/run.mzML"), FileTypes::MZML)
  TEST_EQUAL(tmp.getType("s3://key:secret@bucket/run.mzML.gz?endpoint_override=localhost:9000&scheme=http"), FileTypes::MZML)
  TEST_EQUAL(tmp.getType("https://example.org/data/run.mzXML?file=/data/run.mzML"), FileTypes::MZXML)
  TEST_EQUAL(tmp.getType("https://example.org/data/run"), FileTypes::UNKNOWN)
END_SECTION

START_SECTION((static bool isRemote(const std::string& filename)))
  TEST_TRUE(FileHandler::isRemote("s3://bucket/data/run.mzML"))
  TEST_TRUE(FileHandler::isRemote("http://example.org/run.mzML"))
  TEST_TRUE(FileHandler::isRemote("https://example.org/run.mzML?token=1"))
  TEST_TRUE(FileHandler::isRemote("ftp://example.org/run.mzML"))
  TEST_FALSE(FileHandler::isRemote("run.mzML"))
  TEST_FALSE(FileHandler::isRemote("/data/s3://bucket/run.mzML"))
  TEST_FALSE(FileHandler::isRemote("file:///data/run.mzML")) // a local file
  TEST_FALSE(FileHandler::isRemote("C:/data/run.mzML"))
  TEST_FALSE(FileHandler::isRemote(""))
END_SECTION

START_SECTION((static std::string displayName(const std::string& filename)))
  // a remote location: without user info, query and fragment
  TEST_STRING_EQUAL(FileHandler::displayName("s3://key:secret@bucket/data/run.mzML?region=eu-central-1"), "s3://bucket/data/run.mzML")
  TEST_STRING_EQUAL(FileHandler::displayName("https://example.org/data/run.mzML?X-Amz-Signature=abc#part"), "https://example.org/data/run.mzML")
  TEST_STRING_EQUAL(FileHandler::displayName("s3://bucket/data/run.mzML"), "s3://bucket/data/run.mzML")
  // names derived from it are those of the file
  TEST_STRING_EQUAL(File::basename(FileHandler::displayName("s3://bucket/data/run.mzML?endpoint_override=localhost:9000/x")), "run.mzML")
  // a local file name is kept
  TEST_STRING_EQUAL(FileHandler::displayName("/data/run?1#2@3.mzML"), "/data/run?1#2@3.mzML")
  TEST_STRING_EQUAL(FileHandler::displayName("run.mzML"), "run.mzML")
  TEST_STRING_EQUAL(FileHandler::displayName(""), "")
END_SECTION

START_SECTION((static std::string displayText(const std::string& text)))
  TEST_STRING_EQUAL(FileHandler::displayText("ProSE -in s3://key:secret@bucket/run.mzML?region=eu-central-1 -out run.idXML"),
                    "ProSE -in s3://bucket/run.mzML -out run.idXML")
  TEST_STRING_EQUAL(FileHandler::displayText("Value of string option 'in': https://example.org/run.mzML?X-Amz-Signature=abc"),
                    "Value of string option 'in': https://example.org/run.mzML")
  TEST_STRING_EQUAL(FileHandler::displayText("Value of string option 'in': /data/run.mzML"), "Value of string option 'in': /data/run.mzML")
  TEST_STRING_EQUAL(FileHandler::displayText(""), "")
END_SECTION



START_SECTION((static std::string stripExtension(const std::string& file)))
  TEST_STRING_EQUAL(FileHandler::stripExtension(""), "")
  TEST_STRING_EQUAL(FileHandler::stripExtension(".unknown"), "")
  TEST_STRING_EQUAL(FileHandler::stripExtension(".idXML"), "")
  TEST_STRING_EQUAL(FileHandler::stripExtension("/home/doe/file"), "/home/doe/file")
  TEST_STRING_EQUAL(FileHandler::stripExtension("/home/doe/file.txt"), "/home/doe/file")
  TEST_STRING_EQUAL(FileHandler::stripExtension("/home/doe/file.mzML.gz"), "/home/doe/file") // special extension, known to OpenMS
  TEST_STRING_EQUAL(FileHandler::stripExtension("/home/doe/file.txt.tgz"), "/home/doe/file.txt") // not special to us... just strip the last one
  TEST_STRING_EQUAL(FileHandler::stripExtension("/home/doe/file.unknown"), "/home/doe/file")
  TEST_STRING_EQUAL(FileHandler::stripExtension("/home.with.dot/file"), "/home.with.dot/file")
  TEST_STRING_EQUAL(FileHandler::stripExtension("c:\\home.with.dot\\file"), "c:\\home.with.dot\\file")
  TEST_STRING_EQUAL(FileHandler::stripExtension("./filename"), "./filename")
END_SECTION

START_SECTION((static std::string swapExtension(const std::string& filename, const FileTypes::Type new_type)))
  TEST_STRING_EQUAL(FileHandler::swapExtension("", FileTypes::UNKNOWN), ".unknown")
  TEST_STRING_EQUAL(FileHandler::swapExtension(".unknown", FileTypes::UNKNOWN), ".unknown")
  TEST_STRING_EQUAL(FileHandler::swapExtension(".idXML", FileTypes::UNKNOWN), ".unknown")
  TEST_STRING_EQUAL(FileHandler::swapExtension("/home/doe/file", FileTypes::UNKNOWN), "/home/doe/file.unknown")
  TEST_STRING_EQUAL(FileHandler::swapExtension("/home/doe/file.txt", FileTypes::FEATUREXML), "/home/doe/file.featureXML")
  TEST_STRING_EQUAL(FileHandler::swapExtension("/home/doe/file.mzML.gz", FileTypes::IDXML), "/home/doe/file.idXML") // special extension, known to OpenMS
  TEST_STRING_EQUAL(FileHandler::swapExtension("/home/doe/file.txt.tgz", FileTypes::UNKNOWN), "/home/doe/file.txt.unknown") // not special to us... just strip the last one
  TEST_STRING_EQUAL(FileHandler::swapExtension("/home/doe/file.unknown", FileTypes::UNKNOWN), "/home/doe/file.unknown")
  TEST_STRING_EQUAL(FileHandler::swapExtension("/home.with.dot/file", FileTypes::UNKNOWN), "/home.with.dot/file.unknown")
  TEST_STRING_EQUAL(FileHandler::swapExtension("c:\\home.with.dot\\file", FileTypes::UNKNOWN), "c:\\home.with.dot\\file.unknown")
  TEST_STRING_EQUAL(FileHandler::swapExtension("./filename", FileTypes::UNKNOWN), "./filename.unknown")
  // new 3.6 directory-based parquet bundle types
  TEST_STRING_EQUAL(FileHandler::swapExtension("/home/doe/file.txt", FileTypes::FEATUREPARQUET), "/home/doe/file.featureparquet")
  TEST_STRING_EQUAL(FileHandler::swapExtension("/home/doe/file.idXML", FileTypes::IDPARQUET), "/home/doe/file.idparquet")
  TEST_STRING_EQUAL(FileHandler::swapExtension("/home/doe/file.featureparquet", FileTypes::CONSENSUSPARQUET), "/home/doe/file.consensusparquet")
  // round-trip: a swapped-in parquet extension is recognised back as the same type
  TEST_EQUAL(FileHandler::getTypeByFileName(FileHandler::swapExtension("x.txt", FileTypes::FEATUREPARQUET)), FileTypes::FEATUREPARQUET)
  TEST_EQUAL(FileHandler::getTypeByFileName(FileHandler::swapExtension("x.txt", FileTypes::IDPARQUET)), FileTypes::IDPARQUET)
  TEST_EQUAL(FileHandler::getTypeByFileName(FileHandler::swapExtension("x.txt", FileTypes::CONSENSUSPARQUET)), FileTypes::CONSENSUSPARQUET)
END_SECTION

START_SECTION((FileTypes::Type FileHandler::getConsistentOutputfileType(const std::string& output_filename, const std::string& requested_type)))
  TEST_EQUAL(FileHandler::getConsistentOutputfileType("", ""), FileTypes::UNKNOWN)
  TEST_EQUAL(FileHandler::getConsistentOutputfileType("a.unknown", "weird"), FileTypes::UNKNOWN)
  TEST_EQUAL(FileHandler::getConsistentOutputfileType("a.idXML", ""), FileTypes::IDXML)
  TEST_EQUAL(FileHandler::getConsistentOutputfileType("/home/doe/file.txt", ""), FileTypes::TXT)
  TEST_EQUAL(FileHandler::getConsistentOutputfileType("/home/doe/file.txt", "featureXML"), FileTypes::UNKNOWN)
  TEST_EQUAL(FileHandler::getConsistentOutputfileType("/home/doe/file.mzML.gz", ""), FileTypes::MZML)          // special extension, known to OpenMS
  TEST_EQUAL(FileHandler::getConsistentOutputfileType("/home/doe/file.mzML.gz", "mzML"), FileTypes::MZML)      // special extension, known to OpenMS
  TEST_EQUAL(FileHandler::getConsistentOutputfileType("/home/doe/file.txt.tgz", ""), FileTypes::UNKNOWN)       // not special to us... 
  TEST_EQUAL(FileHandler::getConsistentOutputfileType("/home/doe/file.unknown", "idxml"), FileTypes::IDXML)
  TEST_EQUAL(FileHandler::getConsistentOutputfileType("/home.with.dot/file", "mzML"), FileTypes::MZML)
  TEST_EQUAL(FileHandler::getConsistentOutputfileType("c:\\home.with.dot\\file", "mzML"), FileTypes::MZML)
  // new 3.6 directory-based parquet bundle types: an explicit out_type fills in for a
  // ".unknown" (or extension-less) output name, a matching extension is accepted, and a
  // conflicting one is rejected.
  TEST_EQUAL(FileHandler::getConsistentOutputfileType("out.unknown", "featureparquet"), FileTypes::FEATUREPARQUET)
  TEST_EQUAL(FileHandler::getConsistentOutputfileType("out.unknown", "idparquet"), FileTypes::IDPARQUET)
  TEST_EQUAL(FileHandler::getConsistentOutputfileType("out", "consensusparquet"), FileTypes::CONSENSUSPARQUET)
  TEST_EQUAL(FileHandler::getConsistentOutputfileType("out.featureparquet", ""), FileTypes::FEATUREPARQUET)
  TEST_EQUAL(FileHandler::getConsistentOutputfileType("out.featureparquet", "featureparquet"), FileTypes::FEATUREPARQUET)
  TEST_EQUAL(FileHandler::getConsistentOutputfileType("out.featureparquet", "consensusparquet"), FileTypes::UNKNOWN) // inconsistent
END_SECTION



START_SECTION((template < class PeakType > bool loadExperiment(const std::string &filename, MSExperiment< PeakType > &exp, FileTypes::Type force_type=FileTypes::UNKNOWN, ProgressLogger::LogType log=ProgressLogger::NONE, const bool compute_hash=true)))
FileHandler tmp;
PeakMap exp;
TEST_EXCEPTION(Exception::FileNotFound, tmp.loadExperiment("test.bla", exp))

tmp.loadExperiment(OPENMS_GET_TEST_DATA_PATH("MzDataFile_1.mzData"), exp);
TEST_REAL_SIMILAR(exp[1][0].getPosition()[0], 110)
TEST_REAL_SIMILAR(exp[1][1].getPosition()[0], 120)
TEST_REAL_SIMILAR(exp[1][2].getPosition()[0], 130)

// starts with 110, so this one should skip the first
tmp.getOptions().setMZRange(DRange<1>(115, 1000));
tmp.loadExperiment(OPENMS_GET_TEST_DATA_PATH("MzDataFile_1.mzData"), exp);
TEST_REAL_SIMILAR(exp[1][0].getPosition()[0], 120)
TEST_REAL_SIMILAR(exp[1][1].getPosition()[0], 130)

tmp.getOptions() = PeakFileOptions();
tmp.loadExperiment(OPENMS_GET_TEST_DATA_PATH("MzXMLFile_1.mzXML"), exp);
TEST_REAL_SIMILAR(exp[2][0].getPosition()[0], 100)
TEST_REAL_SIMILAR(exp[2][1].getPosition()[0], 110)
TEST_REAL_SIMILAR(exp[2][2].getPosition()[0], 120)

tmp.getOptions().setMZRange(DRange<1>(115, 1000));
tmp.loadExperiment(OPENMS_GET_TEST_DATA_PATH("MzXMLFile_1.mzXML"), exp);
TEST_REAL_SIMILAR(exp[2][0].getPosition()[0], 120)
TEST_REAL_SIMILAR(exp[2][1].getPosition()[0], 130)
TEST_REAL_SIMILAR(exp[2][2].getPosition()[0], 140)

tmp.getOptions() = PeakFileOptions();
tmp.loadExperiment(OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML"), exp, {FileTypes::MZML}, OpenMS::ProgressLogger::NONE, true, true);
TEST_EQUAL(exp.size(), 4)
TEST_STRING_EQUAL(exp.getSourceFiles()[0].getChecksum(), "36007593dbca0ba59a1f4fc32fb970f0e8991fa6")
TEST_EQUAL(exp.getSourceFiles()[0].getChecksumType(), SourceFile::ChecksumType::SHA1)

tmp.getOptions() = PeakFileOptions();
tmp.loadExperiment(OPENMS_GET_TEST_DATA_PATH("DTA2DFile_test_1.dta2d"), exp);
TEST_REAL_SIMILAR(exp[0][0].getPosition()[0], 230.02)
TEST_REAL_SIMILAR(exp[0][1].getPosition()[0], 430.02)
TEST_REAL_SIMILAR(exp[0][2].getPosition()[0], 630.02)

tmp.getOptions().setMZRange(DRange<1>(300, 1000));
tmp.loadExperiment(OPENMS_GET_TEST_DATA_PATH("DTA2DFile_test_1.dta2d"), exp, {FileTypes::DTA2D}, OpenMS::ProgressLogger::NONE, true, true);
TEST_REAL_SIMILAR(exp[0][0].getPosition()[0], 430.02)
TEST_REAL_SIMILAR(exp[0][1].getPosition()[0], 630.02)
TEST_STRING_EQUAL(exp.getSourceFiles()[0].getChecksum(), "d50d5144cc3805749b9e8d16f3bc8994979d8142")
TEST_EQUAL(exp.getSourceFiles()[0].getChecksumType(), SourceFile::ChecksumType::SHA1)

// disable hash computation
tmp.loadExperiment(OPENMS_GET_TEST_DATA_PATH("DTA2DFile_test_1.dta2d"), exp, {}, ProgressLogger::NONE, true, false);
TEST_STRING_EQUAL(exp.getSourceFiles()[0].getChecksum(), "")
TEST_EQUAL(exp.getSourceFiles()[0].getChecksumType(), SourceFile::ChecksumType::UNKNOWN_CHECKSUM)
// Test that we fail if given a known bogus type restriction
TEST_EXCEPTION(Exception::ParseError, tmp.loadExperiment(OPENMS_GET_TEST_DATA_PATH("DTA2DFile_test_1.dta2d"), exp, {FileTypes::SIZE_OF_TYPE}, ProgressLogger::NONE, true, false))

END_SECTION

START_SECTION((static std::string computeFileHash(const std::string& filename)))
PeakMap exp;
FileHandler tmp;
// Test that we load with the correct file type restriction
tmp.loadExperiment(OPENMS_GET_TEST_DATA_PATH("DTA2DFile_test_1.dta2d"), exp, {FileTypes::DTA2D}, ProgressLogger::NONE, true, true);
// compute hash
TEST_STRING_EQUAL(exp.getSourceFiles()[0].getChecksum(), "d50d5144cc3805749b9e8d16f3bc8994979d8142")

// Regression test: computeFileHash must work with non-ASCII paths
{
  namespace fs = std::filesystem;
  // Use u8"" for portable path construction. Only use Latin-1 characters (ä, ü) that are
  // representable in Windows-1252 so that path::string() round-trips correctly on Windows.
  // CJK characters would fail because Windows path::string() uses the Active Code Page.
  fs::path nonascii_dir = fs::path(std::string(SystemSettings::getTempDirectory())) / u8"openms_t\u00e4st_\u00fc";
  std::error_code ec;
  fs::create_directories(nonascii_dir, ec);
  if (!ec)
  {
    fs::path nonascii_file = nonascii_dir / "test.txt";
    {
      std::ofstream ofs{nonascii_file, std::ios::binary};
      ofs << "hello";
    }
    std::string hash = FileHandler::computeFileHash(nonascii_file.string());
    TEST_EQUAL(hash.empty(), false) // must succeed, not return ""
    // Clean up
    fs::remove(nonascii_file, ec);
    fs::remove(nonascii_dir, ec);
  }
  else
  {
    STATUS("Skipping non-ASCII path test: could not create directory")
  }
}
END_SECTION


START_SECTION((static bool isSupported(FileTypes::Type type)))
FileHandler tmp;
TEST_EQUAL(false, tmp.isSupported(FileTypes::UNKNOWN));
TEST_EQUAL(true, tmp.isSupported(FileTypes::DTA));
TEST_EQUAL(true, tmp.isSupported(FileTypes::DTA2D));
TEST_EQUAL(true, tmp.isSupported(FileTypes::MZDATA));
TEST_EQUAL(true, tmp.isSupported(FileTypes::MZML));
TEST_EQUAL(true, tmp.isSupported(FileTypes::MZXML));
TEST_EQUAL(true, tmp.isSupported(FileTypes::XMASS));
TEST_EQUAL(true, tmp.isSupported(FileTypes::FEATUREXML));
END_SECTION

START_SECTION((const PeakFileOptions &getOptions() const))
FileHandler a;
TEST_EQUAL(a.getOptions().hasMSLevels(), false)
END_SECTION

START_SECTION((PeakFileOptions & getOptions()))
FileHandler a;
a.getOptions().addMSLevel(1);
TEST_EQUAL(a.getOptions().hasMSLevels(), true);
END_SECTION

START_SECTION((template <class FeatureType> bool loadFeatures(const std::string &filename, FeatureMap<FeatureType>&map, FileTypes::Type force_type = FileTypes::UNKNOWN)))
FileHandler tmp;
FeatureMap map;
TEST_EXCEPTION(Exception::FileNotFound, tmp.loadFeatures("test.bla", map))
tmp.loadFeatures(OPENMS_GET_TEST_DATA_PATH("FeatureXMLFile_2_options.featureXML"), map);
TEST_EQUAL(map.size(), 7);
tmp.loadFeatures(OPENMS_GET_TEST_DATA_PATH("FeatureXMLFile_2_options.featureXML"), map);
TEST_EQUAL(map.size(), 7);
END_SECTION

START_SECTION((void loadExperiment imzML is rejected by FileHandler))
  // imzML is a mass spectrometry imaging format; FileHandler no longer loads it into a
  // flat MSExperiment. Callers must use ImzMLFile to load it into an MSImagingExperiment.
  FileHandler fh_imz;
  PeakMap exp_imz;
  const std::string imzml_path = OPENMS_GET_TEST_DATA_PATH("ImzMLFile_1_Example_Continuous.imzML");
  TEST_EXCEPTION(Exception::InvalidFileType, fh_imz.loadExperiment(imzml_path, exp_imz))
END_SECTION

START_SECTION((void loadImagingExperiment(const std::string& filename, MSImagingExperiment& exp, const std::vector<FileTypes::Type> allowed_types, ProgressLogger::LogType log)))
{
  // imzML goes through ImzMLFile, so FileHandler must give the same experiment.
  const std::string imzml_path = OPENMS_GET_TEST_DATA_PATH("ImzMLFile_1_Example_Continuous.imzML");
  MSImagingExperiment img, ref;
  FileHandler().loadImagingExperiment(imzml_path, img);
  ImzMLFile().load(imzml_path, ref);
  TEST_EQUAL(img.getGeometry().getNumberOfPixels() > 0, true)
  TEST_EQUAL(img.getGeometry().getNumberOfPixels(), ref.getGeometry().getNumberOfPixels())
  TEST_EQUAL(img.getMSExperiment().size(), ref.getMSExperiment().size())

  // Non-imaging formats are rejected; allowed_types is honored.
  TEST_EXCEPTION(Exception::InvalidFileType, FileHandler().loadImagingExperiment(OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML"), img))
  TEST_EXCEPTION(Exception::ParseError, FileHandler().loadImagingExperiment(imzml_path, img, {FileTypes::BRUKER_TDF}))
  // a path that does not exist
  TEST_EXCEPTION(Exception::FileNotFound, FileHandler().loadImagingExperiment(OPENMS_GET_TEST_DATA_PATH("FileHandler_missing.d"), img))
}
END_SECTION

START_SECTION((OnDiscMSImagingExperiment openImagingExperiment(const std::string& filename) const))
{
  // the same number of spectra and the same geometry as loadImagingExperiment
  const std::string imzml_path = OPENMS_GET_TEST_DATA_PATH("ImzMLFile_1_Example_Continuous.imzML");
  MSImagingExperiment mem;
  FileHandler().loadImagingExperiment(imzml_path, mem);
  const OnDiscMSImagingExperiment disc = FileHandler().openImagingExperiment(imzml_path);
  TEST_EQUAL(disc.getNrSpectra(), mem.getNrSpectra())
  const MSImagingGeometry& dg = disc.getGeometry();
  const MSImagingGeometry& mg = mem.getGeometry();
  TEST_TRUE(dg.getRasterStamp() == mg.getRasterStamp())
  TEST_REAL_SIMILAR(dg.getPixelSizeX(), mg.getPixelSizeX())
  TEST_REAL_SIMILAR(dg.getPixelSizeY(), mg.getPixelSizeY())
  TEST_EQUAL(dg.getPixelSizeUnit(), mg.getPixelSizeUnit())
  TEST_EQUAL(dg.getNumberOfPixels(), mg.getNumberOfPixels())
  for (Size i = 0; i < std::min(dg.getPixels().size(), mg.getPixels().size()); ++i)
  {
    TEST_EQUAL(dg.getPixels()[i].x, mg.getPixels()[i].x)
    TEST_EQUAL(dg.getPixels()[i].y, mg.getPixels()[i].y)
    TEST_EQUAL(dg.getPixels()[i].spectrum_index.value(), mg.getPixels()[i].spectrum_index.value())
  }

  // the handler's options are applied: the file names no MS level, so its spectra count as level 1
  FileHandler ms2;
  ms2.getOptions().setMSLevels({2});
  const OnDiscMSImagingExperiment filtered = ms2.openImagingExperiment(imzml_path);
  TEST_EQUAL(filtered.getNrSpectra(), mem.getNrSpectra())
  TEST_EQUAL(filtered.getSpectrum(SpectrumIndex(0)).empty(), true)
  TEST_EQUAL(filtered.getSpectrum(SpectrumIndex(0)).metaValueExists("filtered_by_load_option"), true)
  TEST_EQUAL(disc.getSpectrum(SpectrumIndex(0)).empty(), false)
  TEST_EQUAL(filtered.getGeometry().getNumberOfPixels(), 0)
  TEST_TRUE(filtered.getGeometry().getRasterStamp() == dg.getRasterStamp())

  // a file that is not imaging data
  TEST_EXCEPTION(Exception::InvalidFileType, FileHandler().openImagingExperiment(OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML")))
  // a path that does not exist
  TEST_EXCEPTION(Exception::FileNotFound, FileHandler().openImagingExperiment(OPENMS_GET_TEST_DATA_PATH("FileHandler_missing.d")))
}
END_SECTION

#ifdef WITH_OPENTIMS
START_SECTION(([Bruker .d] MALDI imaging is rejected by loadExperiment and transformExperiment and routed by loadImagingExperiment))
{
  // Fake .d folders with only GlobalMetadata: enough for type detection and the
  // imaging probe, both of which run before any frame is read. TempDir removes them
  // on scope exit, so reruns start from scratch.
  TempDir tmp_dir;
  auto fake_d = [&tmp_dir](const std::string& application_type)
  {
    const std::string d = tmp_dir.getPath() + "/" + application_type + ".d";
    std::filesystem::create_directories(d);
    SqliteConnector conn(d + "/analysis.tdf", SqliteConnector::SqlOpenMode::READWRITE_OR_CREATE);
    conn.executeStatement("CREATE TABLE GlobalMetadata (Key TEXT PRIMARY KEY, Value TEXT);");
    conn.executeStatement("INSERT INTO GlobalMetadata VALUES ('MaldiApplicationType', '" + application_type + "');");
    return d;
  };

  PeakMap exp;
  const std::string imaging = fake_d("Imaging");
  TEST_EXCEPTION(Exception::InvalidFileType, FileHandler().loadExperiment(imaging, exp))
  MSDataStoringConsumer streamed;
  TEST_EXCEPTION(Exception::InvalidFileType, FileHandler().transformExperiment(imaging, &streamed))
  TEST_EQUAL(streamed.getData().size(), 0)
  // Bruker imaging data is opened on disc by BrukerTimsImagingReader: this folder has no Frames table
  TEST_EXCEPTION(Exception::ParseError, FileHandler().openImagingExperiment(imaging))

  // A non-imaging .d reaches BrukerTimsImagingFile, whose strict imaging check rejects it.
  MSImagingExperiment img;
  TEST_EXCEPTION(Exception::InvalidValue, FileHandler().loadImagingExperiment(fake_d("SingleSpectra"), img))

  // The same for zipped runs (#10596): the imaging probe reads the analysis.tdf in the archive. It looked for
  // <archive>/analysis.tdf, so a zipped imaging run was read as DDA data.
  auto zip_d = [](const std::string& d)
  {
    const std::string dir = d + "_zip";
    File::makeDir(dir);
    std::filesystem::copy(d, dir + "/run.d", std::filesystem::copy_options::recursive);
    const std::string archive = d + ".zip";
    ZipArchiveFile::zipDirectory(dir, archive);
    return archive;
  };
  const std::string imaging_zip = zip_d(imaging);
  TEST_EQUAL(FileHandler::getType(imaging_zip), FileTypes::BRUKER_TDF)
  TEST_EXCEPTION(Exception::InvalidFileType, FileHandler().loadExperiment(imaging_zip, exp))
  TEST_EXCEPTION(Exception::InvalidFileType, FileHandler().transformExperiment(imaging_zip, &streamed))
  TEST_EQUAL(streamed.getData().size(), 0)
  TEST_EXCEPTION(Exception::InvalidValue, FileHandler().loadImagingExperiment(zip_d(tmp_dir.getPath() + "/SingleSpectra.d"), img))
}
END_SECTION

START_SECTION(([Bruker .d] openImagingExperiment gives the number of spectra and the geometry of loadImagingExperiment))
{
  TempDir tmp_dir;
  for (const std::string& d : {BrukerTimsTestData::makeTdfImagingRun(tmp_dir.getPath() + "/tdf.d"),
                               BrukerTimsTestData::makeTsfImagingRun(tmp_dir.getPath() + "/tsf.d")})
  {
    MSImagingExperiment mem;
    FileHandler().loadImagingExperiment(d, mem);
    const OnDiscMSImagingExperiment disc = FileHandler().openImagingExperiment(d);
    TEST_EQUAL(disc.getNrSpectra(), mem.getNrSpectra())
    const MSImagingGeometry& dg = disc.getGeometry();
    const MSImagingGeometry& mg = mem.getGeometry();
    TEST_TRUE(dg.getRasterStamp() == mg.getRasterStamp())
    TEST_REAL_SIMILAR(dg.getPixelSizeX(), mg.getPixelSizeX())
    TEST_REAL_SIMILAR(dg.getPixelSizeY(), mg.getPixelSizeY())
    TEST_EQUAL(dg.getPixelSizeUnit(), mg.getPixelSizeUnit())
    TEST_EQUAL(dg.getNumberOfPixels(), mg.getNumberOfPixels())
    for (Size i = 0; i < std::min(dg.getPixels().size(), mg.getPixels().size()); ++i)
    {
      TEST_EQUAL(dg.getPixels()[i].x, mg.getPixels()[i].x)
      TEST_EQUAL(dg.getPixels()[i].y, mg.getPixels()[i].y)
      TEST_EQUAL(dg.getPixels()[i].spectrum_index.value(), mg.getPixels()[i].spectrum_index.value())
    }
  }
}
END_SECTION

START_SECTION(([Bruker .d] getType() looks at the files of a .d directory))
{
  // TDF and TSF data (timsTOF with and without ion mobility) are what can be read. BAF data is taken as Bruker .d
  // as well, so that loading it fails with a message that names the format, not with an unknown file type.
  TempDir tmp_dir;
  auto make_d = [&tmp_dir](const std::string& name, const std::string& file)
  {
    const std::string d = tmp_dir.getPath() + "/" + name + ".d";
    std::filesystem::create_directories(d);
    if (!file.empty()) { std::ofstream os((d + "/" + file).c_str()); os << "no data"; }
    return d;
  };
  TEST_EQUAL(FileHandler::getType(make_d("tdf", "analysis.tdf")), FileTypes::BRUKER_TDF)
  TEST_EQUAL(FileHandler::getType(make_d("tdf_bin", "analysis.tdf_bin")), FileTypes::BRUKER_TDF)
  TEST_EQUAL(FileHandler::getType(make_d("tdf", "analysis.tdf") + "/"), FileTypes::BRUKER_TDF) // as shells complete it
  TEST_EQUAL(FileHandler::getType(make_d("tsf", "analysis.tsf")), FileTypes::BRUKER_TDF)
  TEST_EQUAL(FileHandler::getType(make_d("baf", "analysis.baf")), FileTypes::BRUKER_TDF)
  TEST_EQUAL(FileHandler::getType(make_d("empty", "")), FileTypes::UNKNOWN)
  TEST_EQUAL(FileHandler::getType(make_d("other", "readme.txt")), FileTypes::UNKNOWN)

  PeakMap exp;
  MSImagingExperiment img;
  // BAF data cannot be read: every function says so
  TEST_EXCEPTION(Exception::ParseError, FileHandler().loadExperiment(make_d("baf", "analysis.baf"), exp))
  TEST_EXCEPTION(Exception::ParseError, FileHandler().loadExperiment(make_d("baf", "analysis.baf"), exp, {FileTypes::MZML, FileTypes::BRUKER_TDF}))
  TEST_EXCEPTION(Exception::ParseError, FileHandler().loadImagingExperiment(make_d("baf", "analysis.baf"), img))
  MSDataStoringConsumer streamed;
  TEST_EXCEPTION(Exception::ParseError, FileHandler().transformExperiment(make_d("baf", "analysis.baf"), &streamed))
  // TSF data is read: an analysis.tsf that is no SQLite file is reported as such, and an imaging run is not
  // recognized in it (as for such an analysis.tdf)
  TEST_EXCEPTION(Exception::ParseError, FileHandler().loadExperiment(make_d("tsf", "analysis.tsf"), exp))
  TEST_EXCEPTION(Exception::ParseError, FileHandler().transformExperiment(make_d("tsf", "analysis.tsf"), &streamed))
  TEST_EXCEPTION(Exception::InvalidValue, FileHandler().loadImagingExperiment(make_d("tsf", "analysis.tsf"), img))
}
END_SECTION
#endif

#ifdef WITH_SCIEX_WIFF
START_SECTION(([SCIEX .wiff] metadata-only and fill-data off load and stream the spectra without peaks))
{
  // The synthetic one-cycle SWATH run (an MS1 and an MS2 spectrum with one peak each, see SciexWiffTestFixture.h)
  TempDir dir;
  const std::string wiff = Test::SciexWiffFixture::writeSyntheticWiffPair(dir.getPath());
  PeakMap ref;
  FileHandler().loadExperiment(wiff, ref, {FileTypes::WIFF});
  TEST_EQUAL(ref.size(), 2)
  ABORT_IF(ref.size() != 2)
  TEST_EQUAL(ref[0].size(), 1)
  TEST_EQUAL(ref[1].size(), 1)

  for (const bool metadata_only : {true, false})
  {
    FileHandler fh;
    if (metadata_only) { fh.getOptions().setMetadataOnly(true); }
    else { fh.getOptions().setFillData(false); }
    PeakMap loaded;
    fh.loadExperiment(wiff, loaded, {FileTypes::WIFF});
    MSDataStoringConsumer store;
    fh.transformExperiment(wiff, &store, {FileTypes::WIFF});
    const PeakMap streamed = store.getData();
    for (const PeakMap* e : {static_cast<const PeakMap*>(&loaded), &streamed})
    {
      TEST_EQUAL(e->size(), ref.size())
      if (e->size() != ref.size()) { continue; }
      for (Size i = 0; i < ref.size(); ++i)
      {
        const MSSpectrum& s = (*e)[i];
        TEST_EQUAL(s.size(), 0)
        TEST_EQUAL(s.getRT(), ref[i].getRT())
        TEST_EQUAL(s.getMSLevel(), ref[i].getMSLevel())
        TEST_EQUAL(s.getNativeID(), ref[i].getNativeID())
        TEST_TRUE(s.getPrecursors() == ref[i].getPrecursors())
      }
    }
  }

  // The options must reach SciexWiffFile so that it does not even read the peak blocks (the peaks would be dropped
  // afterwards anyway, so the output alone cannot show this). This consumer removes all blocks from the .wiff.scan
  // file once the run is open (after the layout check, before the first block is read): a reader that decodes
  // peaks then fails, a metadata-only one does not.
  struct TruncatingConsumer : MSDataStoringConsumer
  {
    std::string wiff_path;
    bool truncated = false;
    void setExperimentalSettings(const ExperimentalSettings& settings) override
    {
      truncated = Test::SciexWiffFixture::truncateScanBlocks(wiff_path);
      MSDataStoringConsumer::setExperimentalSettings(settings);
    }
  };
  {
    TempDir dir2;
    TruncatingConsumer consumer;
    consumer.wiff_path = Test::SciexWiffFixture::writeSyntheticWiffPair(dir2.getPath());
    TEST_EXCEPTION(Exception::ParseError, FileHandler().transformExperiment(consumer.wiff_path, &consumer, {FileTypes::WIFF}))
    TEST_TRUE(consumer.truncated)
  }
  for (const bool metadata_only : {true, false})
  {
    TempDir dir2;
    TruncatingConsumer consumer;
    consumer.wiff_path = Test::SciexWiffFixture::writeSyntheticWiffPair(dir2.getPath());
    FileHandler fh;
    if (metadata_only) { fh.getOptions().setMetadataOnly(true); }
    else { fh.getOptions().setFillData(false); }
    fh.transformExperiment(consumer.wiff_path, &consumer, {FileTypes::WIFF}); // does not throw: no block is read
    TEST_TRUE(consumer.truncated)
    TEST_EQUAL(consumer.getData().size(), 2)
  }
}
END_SECTION
#endif

START_SECTION((void storeExperiment(const std::string &filename, const MSExperiment<>&exp, ProgressLogger::LogType log = ProgressLogger::NONE)))
FileHandler fh;
PeakMap exp;
fh.loadExperiment(OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML"), exp);

//test mzML
std::string filename, filename2;
NEW_TMP_FILE_EXT(filename, ".mzML");
fh.storeExperiment(filename, exp, {FileTypes::MZML}, ProgressLogger::NONE);
TEST_EQUAL(fh.getTypeByContent(filename), FileTypes::MZML)

//Test that we throw an exception when given a bogus type restriction
TEST_EXCEPTION(Exception::InvalidFileType, fh.storeExperiment(filename, exp, {FileTypes::SIZE_OF_TYPE}))

//other types cannot be tested, because the NEW_TMP_FILE template does not support file extensions...
END_SECTION

START_SECTION(([EXTRA] storeIdentifications_loadIdentifications_idparquet_round_trip))
{
  std::vector<ProteinIdentification> prot_ids;
  PeptideIdentificationList pep_ids;

  ProteinIdentification prot;
  prot.setIdentifier("run_1");
  prot.setScoreType("score");
  prot.setHigherScoreBetter(true);
  prot_ids.push_back(prot);

  PeptideIdentification pid;
  pid.setIdentifier("run_1");
  pid.setScoreType("score");
  pid.setHigherScoreBetter(true);
  PeptideHit hit;
  hit.setSequence(AASequence::fromString("PEPTIDE"));
  hit.setCharge(2);
  hit.setScore(0.5);
  pid.getHits().push_back(hit);
  pep_ids.push_back(pid);

  std::string dir;
  NEW_TMP_FILE(dir)
  dir += ".idparquet";

  FileHandler().storeIdentifications(dir, prot_ids, pep_ids, {FileTypes::IDPARQUET});

  std::vector<ProteinIdentification> prot_ids_in;
  PeptideIdentificationList pep_ids_in;
  FileHandler().loadIdentifications(dir, prot_ids_in, pep_ids_in, {FileTypes::IDPARQUET});

  TEST_EQUAL(prot_ids_in.size(), 1);
  TEST_EQUAL(pep_ids_in.size(), 1);

  // Verify key fields actually round-trip rather than just counting containers.
  // Identifier is synthesized on load per IdXMLFile.cpp:530 parity; stored "run_1"
  // becomes `<search_engine>_<date>_<UniqueIdGenerator>`. Pep_ids re-stamp in lock-step.
  TEST_NOT_EQUAL(prot_ids_in[0].getIdentifier(), "");
  TEST_NOT_EQUAL(prot_ids_in[0].getIdentifier(), "run_1");
  TEST_STRING_EQUAL(prot_ids_in[0].getScoreType(), "score");
  TEST_EQUAL(prot_ids_in[0].isHigherScoreBetter(), true);

  TEST_STRING_EQUAL(pep_ids_in[0].getIdentifier(), prot_ids_in[0].getIdentifier());
  TEST_STRING_EQUAL(pep_ids_in[0].getScoreType(), "score");
  TEST_EQUAL(pep_ids_in[0].isHigherScoreBetter(), true);
  TEST_EQUAL(pep_ids_in[0].getHits().size(), 1);
  const PeptideHit& h = pep_ids_in[0].getHits()[0];
  TEST_STRING_EQUAL(h.getSequence().toString(), "PEPTIDE");
  TEST_EQUAL(h.getCharge(), 2);
  TEST_REAL_SIMILAR(h.getScore(), 0.5);

  File::removeDirRecursively(dir);

  // every peptide identification needs its protein identification run: refused before anything is written
  PeptideIdentificationList orphan = pep_ids;
  orphan[0].setIdentifier("run_unknown");
  std::string orphan_dir;
  NEW_TMP_FILE(orphan_dir)
  orphan_dir += ".idparquet";
  TEST_EXCEPTION_WITH_MESSAGE(Exception::InvalidParameter, FileHandler().storeIdentifications(orphan_dir, prot_ids, orphan, {FileTypes::IDPARQUET}),
    "Peptide identification has no matching protein run: 'run_unknown'. Every peptide identification needs the protein identification run (search run) with its identifier, which may have no protein hits.")
  TEST_FALSE(File::exists(orphan_dir))
}
END_SECTION

START_SECTION(([EXTRA] RNA idXML is read into identification data as oligonucleotides))
{
  // NucleicAcidSearchEngine output: an empty peptide sequence, the oligonucleotide in 'label', 'molecule_type' "RNA"
  const std::string idxml = OPENMS_GET_TEST_DATA_PATH("../../../topp/NucleicAcidSearchEngine_11_out.idXML");
  const auto check = [](const IdentificationData& data) {
    TEST_EQUAL(data.getRuns().size(), 1)
    if (data.getRuns().size() != 1) return;
    const auto& run = data.getRuns()[0];
    TEST_TRUE(run.getMoleculeKind() == IdentificationData::MoleculeKind::OLIGONUCLEOTIDE)
    TEST_EQUAL(run.getNumberOfMatches(), 1)
    if (run.getNumberOfMatches() != 1 || run.getSources().empty() || run.getSources()[0].identifications.empty()) return;
    const auto& match = run.getSources()[0].identifications[0].getMatches()[0];
    TEST_EQUAL(match.representation, "UGAGGUAGUAGGUUGUAUAGU")
    TEST_TRUE(match.encoding == IdentificationData::Encoding::NA_SEQUENCE)
    TEST_TRUE(run.getPrimaryScore().has_value())
    if (run.getPrimaryScore())
    {
      TEST_EQUAL(run.getScoreDefinition(*run.getPrimaryScore()).name, "hyperscore")
    }
  };
  IdentificationData data;
  FileHandler().loadIdentifications(idxml, data, {FileTypes::IDXML});
  check(data);
  // Legacy values stored as a native bundle (as IDFileConverter converts idXML to .idparquet)
  std::vector<ProteinIdentification> proteins;
  PeptideIdentificationList peptides;
  FileHandler().loadIdentifications(idxml, proteins, peptides, {FileTypes::IDXML});
  std::string bundle;
  NEW_TMP_FILE(bundle)
  bundle += ".idparquet";
  FileHandler().storeIdentifications(bundle, proteins, peptides, {FileTypes::IDPARQUET});
  IdentificationData stored;
  FileHandler().loadIdentifications(bundle, stored, {FileTypes::IDPARQUET});
  check(stored);
  // ... and read back as legacy values, as tools without support for identification data do
  std::vector<ProteinIdentification> restored_proteins;
  PeptideIdentificationList restored_peptides;
  FileHandler().loadIdentifications(bundle, restored_proteins, restored_peptides, {FileTypes::IDPARQUET});
  TEST_EQUAL(restored_proteins.size(), 1)
  TEST_EQUAL(restored_peptides.size(), peptides.size())
  ABORT_IF(restored_peptides.empty() || restored_peptides[0].getHits().size() != 1 || peptides[0].getHits().size() != 1)
  TEST_EQUAL(restored_peptides[0].getIdentifier(), restored_proteins[0].getIdentifier())
  TEST_EQUAL(restored_peptides[0].getScoreType(), "hyperscore")
  TEST_REAL_SIMILAR(restored_peptides[0].getHits()[0].getScore(), peptides[0].getHits()[0].getScore())
  TEST_EQUAL(restored_peptides[0].getHits()[0].getMetaValue("label").toString(), "UGAGGUAGUAGGUUGUAUAGU")
  TEST_EQUAL(restored_peptides[0].getHits()[0].getMetaValue("molecule_type").toString(), "RNA")
  File::removeDirRecursively(bundle);

  // The definition of a second score has no place in legacy values: the error lists it and says how to convert the bundle.
  auto& run = stored.getRun(stored.getRuns()[0].getIdentifier());
  IdentificationData::ScoreDefinition qvalue;
  qvalue.name = "q-value";
  run.addScore(qvalue);
  FileHandler().storeIdentifications(bundle, stored, {FileTypes::IDPARQUET});
  std::string message;
  try
  {
    FileHandler().loadIdentifications(bundle, restored_proteins, restored_peptides, {FileTypes::IDPARQUET});
  }
  catch (const Exception::InvalidParameter& error)
  {
    message = error.what();
  }
  TEST_TRUE(message.find("- Legacy export cannot retain complete secondary score definitions") != std::string::npos)
  TEST_TRUE(message.find("convert it with IDFileConverter (e.g. to idXML) and its flag 'allow_loss'") != std::string::npos)
  File::removeDirRecursively(bundle);
}
END_SECTION

START_SECTION(([EXTRA] storeFeatures_loadFeatures_featureparquet_round_trip))
{
  FeatureMap fm;
  Feature f;
  f.setUniqueId(42);
  f.setRT(123.4);
  f.setMZ(567.89);
  f.setIntensity(1000.0f);
  f.setCharge(2);
  f.setOverallQuality(0.9f);

  // Minimal ID sidecar: ProteinIdentification on the map, PeptideIdentification
  // on the feature, linked via shared identifier.
  ProteinIdentification prot;
  prot.setIdentifier("run_1");
  prot.setScoreType("score");
  prot.setHigherScoreBetter(true);
  fm.getProteinIdentifications().push_back(prot);

  PeptideIdentification pid;
  pid.setIdentifier("run_1");
  pid.setScoreType("score");
  pid.setHigherScoreBetter(true);
  PeptideHit hit;
  hit.setSequence(AASequence::fromString("PEPTIDE"));
  hit.setCharge(2);
  hit.setScore(0.8);
  pid.getHits().push_back(hit);
  f.getPeptideIdentifications().push_back(pid);

  fm.push_back(f);

  std::string dir;
  NEW_TMP_FILE(dir)
  dir += ".featureparquet";

  FileHandler().storeFeatures(dir, fm, {FileTypes::FEATUREPARQUET});

  FeatureMap fm_in;
  FileHandler().loadFeatures(dir, fm_in, {FileTypes::FEATUREPARQUET});

  TEST_EQUAL(fm_in.size(), 1);
  TEST_EQUAL(fm_in[0].getUniqueId(), 42);
  TEST_REAL_SIMILAR(fm_in[0].getRT(), 123.4);
  TEST_REAL_SIMILAR(fm_in[0].getMZ(), 567.89);
  TEST_REAL_SIMILAR(fm_in[0].getIntensity(), 1000.0f);
  TEST_EQUAL(fm_in[0].getCharge(), 2);
  TEST_REAL_SIMILAR(fm_in[0].getOverallQuality(), 0.9f);

  // ID sidecar round-trip — identifier is synthesized on load (IdXMLFile.cpp:530
  // parity); pep_ids re-stamp in lock-step.
  TEST_EQUAL(fm_in.getProteinIdentifications().size(), 1);
  TEST_NOT_EQUAL(fm_in.getProteinIdentifications()[0].getIdentifier(), "");
  TEST_NOT_EQUAL(fm_in.getProteinIdentifications()[0].getIdentifier(), "run_1");
  TEST_STRING_EQUAL(fm_in.getProteinIdentifications()[0].getScoreType(), "score");
  TEST_EQUAL(fm_in.getProteinIdentifications()[0].isHigherScoreBetter(), true);
  TEST_EQUAL(fm_in[0].getPeptideIdentifications().size(), 1);
  TEST_STRING_EQUAL(fm_in[0].getPeptideIdentifications()[0].getIdentifier(),
                    fm_in.getProteinIdentifications()[0].getIdentifier());
  TEST_EQUAL(fm_in[0].getPeptideIdentifications()[0].getHits().size(), 1);
  const PeptideHit& h_in = fm_in[0].getPeptideIdentifications()[0].getHits()[0];
  TEST_STRING_EQUAL(h_in.getSequence().toString(), "PEPTIDE");
  TEST_EQUAL(h_in.getCharge(), 2);
  TEST_REAL_SIMILAR(h_in.getScore(), 0.8);

  File::removeDirRecursively(dir);
}
END_SECTION

START_SECTION(([EXTRA] storeFeatures unknown extension adopts the single allowed type))
{
  // FileHandler::storeFeatures adopts a single allowed_type when the output
  // filename has no informative extension (here ".unknown"): the type stays
  // UNKNOWN from the name but allowed_types has exactly one entry, so
  // FEATUREPARQUET is adopted and a parquet bundle is written. The
  // .featureparquet round-trip above always detects the type from the
  // extension, so this exercises the size-1 fallback branch instead.
  FeatureMap fm;
  Feature f;
  f.setUniqueId(7);
  f.setRT(11.5);
  f.setMZ(222.22);
  f.setIntensity(345.0f);
  f.setCharge(3);
  fm.push_back(f);

  std::string dir;
  NEW_TMP_FILE(dir)
  dir += ".unknown"; // getTypeByFileName -> UNKNOWN

  // store: the single allowed type is adopted -- otherwise storeFeatures would
  // throw InvalidFileType for an UNKNOWN type. A featureparquet bundle is written.
  FileHandler().storeFeatures(dir, fm, {FileTypes::FEATUREPARQUET});

  // Read the bundle back via the Arrow API and confirm the feature survived the
  // adopted-type store. (loadFeatures resolves the type via getType(), which
  // cannot classify a directory whose name ends in ".unknown", so we read the
  // bundle directly here.)
  FeatureMap fm_in;
  TEST_EQUAL(FeatureMapArrowIO::importFromParquet(dir, fm_in), true);
  TEST_EQUAL(fm_in.size(), 1);
  TEST_EQUAL(fm_in[0].getUniqueId(), 7);
  TEST_REAL_SIMILAR(fm_in[0].getRT(), 11.5);
  TEST_REAL_SIMILAR(fm_in[0].getMZ(), 222.22);
  TEST_EQUAL(fm_in[0].getCharge(), 3);

  File::removeDirRecursively(dir);

  // negative: an UNKNOWN extension with more than one allowed type is
  // ambiguous, so the fallback does NOT fire and the type stays UNKNOWN ->
  // InvalidFileType (proving the adoption is specifically the size-1 case).
  std::string dir2;
  NEW_TMP_FILE(dir2)
  dir2 += ".unknown";
  TEST_EXCEPTION(Exception::InvalidFileType,
                 FileHandler().storeFeatures(dir2, fm, {FileTypes::FEATUREPARQUET, FileTypes::FEATUREXML}));
}
END_SECTION

START_SECTION(([EXTRA] consensusparquet_round_trip_ProteomicsLFQ_real_output))
{
  // Round-trip a real ProteomicsLFQ consensusXML through .consensusparquet
  // (load -> store as parquet bundle -> load back) and verify the bits that
  // matter for downstream consumers: map references (column headers <->
  // FeatureHandle.map_index), run references (PeptideIdentification.identifier
  // -> ProteinIdentification.identifier), id_merge_index linking PSMs to their
  // original input file via spectra_data, inference info (indistinguishable
  // proteins), and per-PSM hit content.
  ConsensusMap cmap_ref;
  FileHandler().loadConsensusFeatures(
    OPENMS_GET_TEST_DATA_PATH("ExperimentalDesign_ProteomicsLFQ_1_subset_out.consensusXML"),
    cmap_ref, {FileTypes::CONSENSUSXML});

  // Sanity-anchor the reference: stable counts for this test fixture.
  TEST_EQUAL(cmap_ref.size(), 39);
  TEST_EQUAL(cmap_ref.getColumnHeaders().size(), 5);
  TEST_EQUAL(cmap_ref.getProteinIdentifications().size(), 1);
  TEST_EQUAL(cmap_ref.getUnassignedPeptideIdentifications().size(), 65);
  TEST_EQUAL(cmap_ref.getProteinIdentifications()[0].getHits().size(), 25);
  TEST_EQUAL(cmap_ref.getProteinIdentifications()[0].getIndistinguishableProteins().size(), 18);
  // ConsensusXMLHandler rebuilds the run identifier as "<engine>_<date>_<hash>"
  // on load — the file-level XML id="PI_0" is only an internal cross-reference.
  TEST_EQUAL(StringUtils::hasPrefix(cmap_ref.getProteinIdentifications()[0].getIdentifier(), "OMSSA_"), true);

  std::string dir;
  NEW_TMP_FILE(dir)
  dir += ".consensusparquet";

  FileHandler().storeConsensusFeatures(dir, cmap_ref, {FileTypes::CONSENSUSPARQUET});

  ConsensusMap cmap_in;
  FileHandler().loadConsensusFeatures(dir, cmap_in, {FileTypes::CONSENSUSPARQUET});

  // ---- Top-level container counts ----
  TEST_EQUAL(cmap_in.size(), cmap_ref.size());
  TEST_EQUAL(cmap_in.getColumnHeaders().size(), cmap_ref.getColumnHeaders().size());
  TEST_EQUAL(cmap_in.getProteinIdentifications().size(), cmap_ref.getProteinIdentifications().size());
  TEST_EQUAL(cmap_in.getUnassignedPeptideIdentifications().size(), cmap_ref.getUnassignedPeptideIdentifications().size());

  // ---- ColumnHeaders (map references): filename, label, unique_id per map ----
  for (const auto& [map_idx, header_ref] : cmap_ref.getColumnHeaders())
  {
    auto it = cmap_in.getColumnHeaders().find(map_idx);
    TEST_EQUAL(it != cmap_in.getColumnHeaders().end(), true);
    if (it == cmap_in.getColumnHeaders().end()) continue;
    TEST_STRING_EQUAL(it->second.filename, header_ref.filename);
    TEST_STRING_EQUAL(it->second.label, header_ref.label);
    TEST_EQUAL(it->second.unique_id, header_ref.unique_id);
  }

  // ---- FeatureHandle.map_index distribution ----
  // Build per-map_index handle multisets keyed on (uid,map_idx) so any
  // permutation of features still compares equal.
  auto handle_keys = [](const ConsensusMap& m) {
    std::multiset<std::pair<UInt64, UInt64>> keys;
    for (const auto& cf : m)
      for (const auto& fh : cf.getFeatures())
        keys.emplace(fh.getUniqueId(), fh.getMapIndex());
    return keys;
  };
  TEST_EQUAL(handle_keys(cmap_in) == handle_keys(cmap_ref), true);

  // Per-map_index handle counts must match (covers the 5-map distribution).
  auto handles_per_map = [](const ConsensusMap& m) {
    std::map<UInt64, Size> counts;
    for (const auto& cf : m)
      for (const auto& fh : cf.getFeatures())
        ++counts[fh.getMapIndex()];
    return counts;
  };
  TEST_EQUAL(handles_per_map(cmap_in) == handles_per_map(cmap_ref), true);

  // ---- Run references: every PeptideIdentification points to a known run ----
  // Both lanes synthesize fresh identifiers on load (IdXMLFile.cpp:530 parity);
  // identifier SUFFIXES differ between lanes by design, but each lane is internally
  // consistent (no dangling pep_id->prot_id references) and the set sizes match.
  std::set<std::string> run_ids_ref, run_ids_in;
  for (const auto& p : cmap_ref.getProteinIdentifications()) run_ids_ref.insert(p.getIdentifier());
  for (const auto& p : cmap_in.getProteinIdentifications()) run_ids_in.insert(p.getIdentifier());
  TEST_EQUAL(run_ids_in.size(), run_ids_ref.size());

  Size dangling_ref = 0, dangling_in = 0;
  for (const auto& cf : cmap_ref)
    for (const auto& pid : cf.getPeptideIdentifications())
      if (!run_ids_ref.count(pid.getIdentifier())) ++dangling_ref;
  for (const auto& pid : cmap_ref.getUnassignedPeptideIdentifications())
    if (!run_ids_ref.count(pid.getIdentifier())) ++dangling_ref;
  for (const auto& cf : cmap_in)
    for (const auto& pid : cf.getPeptideIdentifications())
      if (!run_ids_in.count(pid.getIdentifier())) ++dangling_in;
  for (const auto& pid : cmap_in.getUnassignedPeptideIdentifications())
    if (!run_ids_in.count(pid.getIdentifier())) ++dangling_in;
  TEST_EQUAL(dangling_ref, 0);
  TEST_EQUAL(dangling_in, 0);

  // ---- ProteinIdentification (run-level) round-trip ----
  const auto& prot_ref = cmap_ref.getProteinIdentifications()[0];
  const auto& prot_in  = cmap_in.getProteinIdentifications()[0];
  // Identifier prefix (search_engine_date) must match; the UniqueIdGenerator
  // suffix differs between lanes by design.
  TEST_EQUAL(StringUtils::hasPrefix(prot_in.getIdentifier(), "OMSSA_"), true);
  TEST_EQUAL(StringUtils::hasPrefix(prot_ref.getIdentifier(), "OMSSA_"), true);
  TEST_STRING_EQUAL(prot_in.getSearchEngine(), prot_ref.getSearchEngine());
  TEST_STRING_EQUAL(prot_in.getSearchEngineVersion(), prot_ref.getSearchEngineVersion());
  TEST_STRING_EQUAL(prot_in.getScoreType(), prot_ref.getScoreType());
  TEST_EQUAL(prot_in.isHigherScoreBetter(), prot_ref.isHigherScoreBetter());
  TEST_EQUAL(prot_in.getHits().size(), prot_ref.getHits().size());

  // spectra_data (the per-merge-index file list)
  StringList spectra_ref, spectra_in;
  prot_ref.getPrimaryMSRunPath(spectra_ref);
  prot_in.getPrimaryMSRunPath(spectra_in);
  TEST_EQUAL(spectra_in == spectra_ref, true);
  TEST_EQUAL(spectra_ref.size(), 5);

  // ProteinHit accession set must round-trip exactly.
  auto accessions = [](const ProteinIdentification& p) {
    std::set<std::string> acc;
    for (const auto& h : p.getHits()) acc.insert(h.getAccession());
    return acc;
  };
  TEST_EQUAL(accessions(prot_in) == accessions(prot_ref), true);

  // ---- Inference info: IndistinguishableProteins groups ----
  // Compare as a set of (probability, sorted-accession-list) tuples so group
  // ordering doesn't matter.
  auto group_signature = [](const std::vector<ProteinIdentification::ProteinGroup>& gs) {
    std::set<std::pair<double, std::vector<std::string>>> sig;
    for (const auto& g : gs) {
      std::vector<std::string> accs(g.accessions.begin(), g.accessions.end());
      std::sort(accs.begin(), accs.end());
      sig.emplace(g.probability, std::move(accs));
    }
    return sig;
  };
  TEST_EQUAL(group_signature(prot_in.getIndistinguishableProteins())
             == group_signature(prot_ref.getIndistinguishableProteins()), true);
  TEST_EQUAL(group_signature(prot_in.getProteinGroups())
             == group_signature(prot_ref.getProteinGroups()), true);

  // ---- id_merge_index distribution (PSM -> original-run linkage) ----
  auto merge_index_hist = [](const ConsensusMap& m) {
    std::map<int, Size> hist;
    auto count = [&](const PeptideIdentification& pid) {
      if (pid.metaValueExists(Constants::UserParam::ID_MERGE_INDEX))
        ++hist[(int)pid.getMetaValue(Constants::UserParam::ID_MERGE_INDEX)];
      else
        ++hist[-1];
    };
    for (const auto& cf : m)
      for (const auto& pid : cf.getPeptideIdentifications()) count(pid);
    for (const auto& pid : m.getUnassignedPeptideIdentifications()) count(pid);
    return hist;
  };
  auto hist_ref = merge_index_hist(cmap_ref);
  auto hist_in  = merge_index_hist(cmap_in);
  TEST_EQUAL(hist_in == hist_ref, true);
  TEST_EQUAL(hist_ref.count(-1), 0); // every PSM in this fixture must have id_merge_index
  TEST_EQUAL(hist_ref.size(), 5);    // values 0..4 (one per spectra_data entry)

  // ---- PSM hit content fidelity (sequence/charge/score) ----
  // Build (id_merge_index, RT, MZ, sequence, charge, score) tuples for unassigned
  // PSMs (best hit only). RT/MZ make the tuple stable across order. The pid
  // identifier is omitted because both lanes synthesize independently on load
  // (IdXMLFile.cpp:530 parity); each lane is internally consistent (dangling
  // checks above prove that) but the UniqueIdGenerator suffixes differ.
  using PSMSig = std::tuple<int, double, double, std::string, int, double>;
  auto psm_sigs = [](const auto& pids) {
    std::vector<PSMSig> sigs;
    for (const auto& pid : pids) {
      if (pid.getHits().empty()) continue;
      const auto& h = pid.getHits()[0];
      int mi = pid.metaValueExists(Constants::UserParam::ID_MERGE_INDEX)
               ? (int)pid.getMetaValue(Constants::UserParam::ID_MERGE_INDEX) : -1;
      sigs.emplace_back(mi, pid.getRT(), pid.getMZ(),
                        h.getSequence().toString(), h.getCharge(), h.getScore());
    }
    std::sort(sigs.begin(), sigs.end());
    return sigs;
  };
  TEST_EQUAL(psm_sigs(cmap_in.getUnassignedPeptideIdentifications())
             == psm_sigs(cmap_ref.getUnassignedPeptideIdentifications()), true);

  // Same comparison for feature-attached PSMs, flattened across all features.
  auto attached_sigs = [&](const ConsensusMap& m) {
    std::vector<PeptideIdentification> all;
    for (const auto& cf : m)
      for (const auto& pid : cf.getPeptideIdentifications()) all.push_back(pid);
    return psm_sigs(all);
  };
  TEST_EQUAL(attached_sigs(cmap_in) == attached_sigs(cmap_ref), true);

  File::removeDirRecursively(dir);
}
END_SECTION

START_SECTION(([EXTRA] storeConsensusFeatures_loadConsensusFeatures_consensusparquet_round_trip))
{
  ConsensusMap cmap;
  ConsensusFeature cf;
  cf.setUniqueId(7);
  cf.setRT(50.0);
  cf.setMZ(300.5);
  cf.setIntensity(2000.0f);
  cf.setCharge(3);
  cf.setQuality(0.8f);

  // Minimal ID sidecar: ProteinIdentification on the map, PeptideIdentification
  // on the consensus feature, linked via shared identifier.
  ProteinIdentification prot;
  prot.setIdentifier("run_1");
  prot.setScoreType("score");
  prot.setHigherScoreBetter(true);
  cmap.getProteinIdentifications().push_back(prot);

  PeptideIdentification pid;
  pid.setIdentifier("run_1");
  pid.setScoreType("score");
  pid.setHigherScoreBetter(true);
  PeptideHit hit;
  hit.setSequence(AASequence::fromString("PEPTIDE"));
  hit.setCharge(3);
  hit.setScore(0.7);
  pid.getHits().push_back(hit);
  cf.getPeptideIdentifications().push_back(pid);

  cmap.push_back(cf);

  std::string dir;
  NEW_TMP_FILE(dir)
  dir += ".consensusparquet";

  FileHandler().storeConsensusFeatures(dir, cmap, {FileTypes::CONSENSUSPARQUET});

  ConsensusMap cmap_in;
  FileHandler().loadConsensusFeatures(dir, cmap_in, {FileTypes::CONSENSUSPARQUET});

  TEST_EQUAL(cmap_in.size(), 1);
  TEST_EQUAL(cmap_in[0].getUniqueId(), 7);
  TEST_REAL_SIMILAR(cmap_in[0].getRT(), 50.0);
  TEST_REAL_SIMILAR(cmap_in[0].getMZ(), 300.5);
  TEST_REAL_SIMILAR(cmap_in[0].getIntensity(), 2000.0f);
  TEST_EQUAL(cmap_in[0].getCharge(), 3);
  TEST_REAL_SIMILAR(cmap_in[0].getQuality(), 0.8f);

  // ID sidecar round-trip — identifier is synthesized on load (IdXMLFile.cpp:530
  // parity); pep_ids re-stamp in lock-step.
  TEST_EQUAL(cmap_in.getProteinIdentifications().size(), 1);
  TEST_NOT_EQUAL(cmap_in.getProteinIdentifications()[0].getIdentifier(), "");
  TEST_NOT_EQUAL(cmap_in.getProteinIdentifications()[0].getIdentifier(), "run_1");
  TEST_STRING_EQUAL(cmap_in.getProteinIdentifications()[0].getScoreType(), "score");
  TEST_EQUAL(cmap_in.getProteinIdentifications()[0].isHigherScoreBetter(), true);
  TEST_EQUAL(cmap_in[0].getPeptideIdentifications().size(), 1);
  TEST_STRING_EQUAL(cmap_in[0].getPeptideIdentifications()[0].getIdentifier(),
                    cmap_in.getProteinIdentifications()[0].getIdentifier());
  TEST_EQUAL(cmap_in[0].getPeptideIdentifications()[0].getHits().size(), 1);
  const PeptideHit& h_in = cmap_in[0].getPeptideIdentifications()[0].getHits()[0];
  TEST_STRING_EQUAL(h_in.getSequence().toString(), "PEPTIDE");
  TEST_EQUAL(h_in.getCharge(), 3);
  TEST_REAL_SIMILAR(h_in.getScore(), 0.7);

  File::removeDirRecursively(dir);
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
/// check the temporary files written above against their XML schema (types without a validator are skipped)
VALIDATE_TMP_FILES

START_SECTION(([EXTRA] transformExperiment applies PeakFileOptions to mzML and mzXML like loadExperiment))
{
  for (const std::string& file : {std::string(OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML")), std::string(OPENMS_GET_TEST_DATA_PATH("MzXMLFile_1.mzXML"))})
  {
    PeakMap all;
    FileHandler().loadExperiment(file, all);
    TEST_EQUAL(all.size() > 2, true)
    std::vector<PeakFileOptions> option_sets(7);
    option_sets[0].setMSLevels({1});
    option_sets[1].setRTRange(DRange<1>(DPosition<1>(all[1].getRT() - 0.01), DPosition<1>(all[2].getRT() + 0.01)));
    option_sets[2].setMZRange(DRange<1>(DPosition<1>(0.0), DPosition<1>(all[0].empty() ? 1.0 : all[0][all[0].size() / 2].getMZ())));
    option_sets[3].setMetadataOnly(true);
    option_sets[4].setSkipChromatograms(true);
    option_sets[4].setFillData(false);
    option_sets[5].setSkipPeaksMSLevels({1});
    option_sets[6].setSkipPeaksMSLevels({2});
    option_sets[6].setMSLevels({1, 2});
    for (const PeakFileOptions& options : option_sets)
    {
      FileHandler loader;
      loader.setOptions(options);
      PeakMap loaded;
      loader.loadExperiment(file, loaded);

      FileHandler streamer;
      streamer.setOptions(options);
      MSDataStoringConsumer streamed;
      streamer.transformExperiment(file, &streamed);

      const PeakMap& data = streamed.getData();
      TEST_EQUAL(data.size(), loaded.size())
      ABORT_IF(data.size() != loaded.size())
      for (Size i = 0; i < data.size(); ++i)
      {
        TEST_EQUAL(data[i] == loaded[i], true)
      }
      TEST_EQUAL(data.getNrChromatograms(), loaded.getNrChromatograms())
    }
  }
}
END_SECTION

START_SECTION(([EXTRA] the peaks of chosen MS levels are skipped for any format))
{
  // MzMLFile skips them while reading, MzXMLFile does not know the option (FileHandler removes them)
  for (const std::string& file : {std::string(OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML")), std::string(OPENMS_GET_TEST_DATA_PATH("MzXMLFile_1.mzXML"))})
  {
    PeakMap full;
    FileHandler().loadExperiment(file, full);
    Size ms1_with_peaks = 0;
    for (const MSSpectrum& s : full) { ms1_with_peaks += s.getMSLevel() == 1 && !s.empty(); }
    TEST_EQUAL(ms1_with_peaks > 0, true)
    FileHandler fh;
    fh.getOptions().setSkipPeaksMSLevels({1});
    PeakMap exp;
    fh.loadExperiment(file, exp);
    TEST_EQUAL(exp.size(), full.size())
    ABORT_IF(exp.size() != full.size())
    for (Size i = 0; i < full.size(); ++i)
    {
      if (full[i].getMSLevel() == 1)
      {
        TEST_EQUAL(exp[i].size(), 0)
        TEST_EQUAL(exp[i].getFloatDataArrays().empty(), true)
        TEST_EQUAL(exp[i].getNativeID(), full[i].getNativeID())
      }
      else
      {
        TEST_EQUAL(exp[i] == full[i], true)
      }
    }
  }
}
END_SECTION

START_SECTION(([EXTRA] transformExperiment reads with the options it was called with, also when the consumer changes them))
{
  // MzMLFile_1.mzML (and MzPeakFile_1.mzpeak, written from it): MS levels 1, 2, 1, 1 with 15, 10, 15 and 0 peaks. At the
  // first spectrum the consumer changes the MS levels whose peaks the handler skips: that applies from the next call on.
  std::vector<std::string> files{OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML")};
  if (MzPeakFile::isSupported()) { files.push_back(OPENMS_GET_TEST_DATA_PATH("MzPeakFile_1.mzpeak")); }
  for (const std::string& file : files)
  {
    PeakMap full;
    FileHandler().loadExperiment(file, full);
    TEST_EQUAL(full.size(), 4)
    FileHandler fh;
    fh.getOptions().setSkipPeaksMSLevels({1});
    for (const std::vector<Int>& next : std::vector<std::vector<Int>>{{2}, {1}})
    {
      const std::vector<Int> skipped = fh.getOptions().getSkipPeaksMSLevels();
      PeakMap got;
      MSDataTransformingConsumer consumer;
      consumer.setSpectraProcessingFunc([&](MSSpectrum& s)
      {
        if (got.empty()) { fh.getOptions().setSkipPeaksMSLevels(next); }
        got.addSpectrum(s);
      });
      fh.transformExperiment(file, &consumer);
      TEST_EQUAL(got.size(), full.size())
      if (got.size() != full.size()) { continue; }
      for (Size i = 0; i < full.size(); ++i)
      {
        const bool skip = std::find(skipped.begin(), skipped.end(), Int(full[i].getMSLevel())) != skipped.end();
        TEST_EQUAL(got[i].size(), skip ? 0 : full[i].size())
      }
    }
  }
}
END_SECTION

START_SECTION(([EXTRA] the ion mobility range of the PeakFileOptions, for any format))
{
  // FileHandler applies PeakFileOptions::setIMRange() itself, also to the formats whose readers do not know it: the peaks
  // outside the range leave the spectra with an ion mobility per peak, the spectra with a single ion mobility outside it
  // are left out, and the spectra without ion mobility stay.
  PeakMap exp;
  MSSpectrum per_peak;
  per_peak.setRT(1.0);
  per_peak.setNativeID("spectrum=1");
  for (const auto& [mz, im] : std::vector<std::pair<double, float>>{{100.0, 0.7f}, {200.0, 0.95f}, {300.0, 1.05f}, {400.0, 1.3f}})
  {
    per_peak.push_back(Peak1D(mz, 10.0f));
    if (per_peak.getFloatDataArrays().empty()) per_peak.getFloatDataArrays().resize(1);
    per_peak.getFloatDataArrays()[0].push_back(im);
  }
  IMDataConverter::setIMUnit(per_peak.getFloatDataArrays()[0], DriftTimeUnit::VSSC);
  exp.addSpectrum(per_peak);
  for (const auto& [rt, drift_time] : std::vector<std::pair<double, double>>{{2.0, 1.0}, {3.0, 1.5}})
  {
    MSSpectrum single;
    single.setRT(rt);
    single.setMSLevel(2);
    single.setNativeID("spectrum=" + std::to_string(static_cast<int>(rt)));
    single.setDriftTime(drift_time);
    single.setDriftTimeUnit(DriftTimeUnit::VSSC);
    // as BrukerTimsFile gives DDA MS2 spectra; mzML stores the ion mobility of the precursor
    Precursor precursor;
    precursor.setMZ(700.0);
    precursor.setDriftTime(drift_time);
    precursor.setDriftTimeUnit(DriftTimeUnit::VSSC);
    single.setPrecursors({precursor});
    single.push_back(Peak1D(500.0, 5.0f));
    exp.addSpectrum(single);
  }
  MSSpectrum without;
  without.setRT(4.0);
  without.setNativeID("spectrum=4");
  without.push_back(Peak1D(600.0, 5.0f));
  exp.addSpectrum(without);

  std::string file;
  NEW_TMP_FILE(file);
  file += ".mzML";
  MzMLFile().store(file, exp);

  FileHandler handler;
  handler.getOptions().setIMRange(DRange<1>(0.9, 1.1));
  PeakMap loaded;
  handler.loadExperiment(file, loaded);
  TEST_EQUAL(loaded.size(), 3)
  ABORT_IF(loaded.size() != 3)
  TEST_EQUAL(loaded[0].size(), 2)
  TEST_REAL_SIMILAR(loaded[0][0].getMZ(), 200.0)
  TEST_REAL_SIMILAR(loaded[0][1].getMZ(), 300.0)
  TEST_EQUAL(loaded[0].containsIMData(), true)
  TEST_EQUAL(loaded[0].getFloatDataArrays()[loaded[0].getIMData().first].size(), 2)
  TEST_REAL_SIMILAR(loaded[1].getDriftTime(), 1.0)
  TEST_REAL_SIMILAR(loaded[2].getRT(), 4.0)

  // the same when streamed
  MSDataStoringConsumer streamed;
  handler.transformExperiment(file, &streamed);
  TEST_EQUAL(streamed.getData().size(), loaded.size())
  ABORT_IF(streamed.getData().size() != loaded.size())
  for (Size i = 0; i < loaded.size(); ++i)
  {
    TEST_EQUAL(streamed.getData()[i] == loaded[i], true)
  }

  // with the peaks of MS1 skipped: the range still sees the per-peak mobilities, so the same spectra stay, the MS1
  // spectrum without peaks
  FileHandler skipping;
  skipping.getOptions().setIMRange(DRange<1>(0.9, 1.1));
  skipping.getOptions().setSkipPeaksMSLevels({1});
  for (const bool stream : {false, true})
  {
    PeakMap skipped;
    MSDataStoringConsumer skipped_streamed;
    if (stream) { skipping.transformExperiment(file, &skipped_streamed); }
    else { skipping.loadExperiment(file, skipped); }
    const PeakMap& got = stream ? skipped_streamed.getData() : skipped;
    TEST_EQUAL(got.size(), loaded.size())
    ABORT_IF(got.size() != loaded.size())
    TEST_EQUAL(got[0].getMSLevel(), 1)
    TEST_EQUAL(got[0].size(), 0)
    TEST_EQUAL(got[0].getFloatDataArrays().empty(), true)
    TEST_EQUAL(got[0].getRT(), loaded[0].getRT())
    TEST_EQUAL(got[1] == loaded[1], true)
  }

  // SRM spectra: loadExperiment() turns them into chromatograms, after the ion mobility range has left out the spectra
  // outside it. Two scans of one transition, at RT 1 (ion mobility 1.0, kept) and RT 2 (1.5, left out).
  PeakMap srm;
  for (const auto& [rt, drift_time] : std::vector<std::pair<double, double>>{{1.0, 1.0}, {2.0, 1.5}})
  {
    MSSpectrum scan;
    scan.setRT(rt);
    scan.setMSLevel(2);
    scan.setNativeID("scan=" + std::to_string(static_cast<int>(rt)));
    scan.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::SRM);
    Precursor precursor;
    precursor.setMZ(500.0);
    precursor.setDriftTime(drift_time);
    precursor.setDriftTimeUnit(DriftTimeUnit::VSSC);
    scan.setPrecursors({precursor});
    scan.setDriftTime(drift_time);
    scan.setDriftTimeUnit(DriftTimeUnit::VSSC);
    scan.push_back(Peak1D(400.0, 100.0f * static_cast<float>(rt)));
    srm.addSpectrum(scan);
  }
  std::string srm_file;
  NEW_TMP_FILE(srm_file);
  srm_file += ".mzML";
  MzMLFile().store(srm_file, srm);

  PeakMap srm_all;
  FileHandler().loadExperiment(srm_file, srm_all);
  TEST_EQUAL(srm_all.getChromatograms().size(), 1)
  ABORT_IF(srm_all.getChromatograms().size() != 1)
  TEST_EQUAL(srm_all.getChromatograms()[0].size(), 2) // without a range, both scans

  PeakMap srm_loaded;
  handler.loadExperiment(srm_file, srm_loaded);
  TEST_EQUAL(srm_loaded.size(), 0) // the SRM spectra became chromatograms
  TEST_EQUAL(srm_loaded.getChromatograms().size(), 1)
  ABORT_IF(srm_loaded.getChromatograms().size() != 1)
  TEST_EQUAL(srm_loaded.getChromatograms()[0].size(), 1)
  ABORT_IF(srm_loaded.getChromatograms()[0].size() != 1)
  TEST_REAL_SIMILAR(srm_loaded.getChromatograms()[0][0].getRT(), 1.0)

  // streamed, the SRM spectra stay spectra; the same one is left out
  MSDataStoringConsumer srm_streamed;
  handler.transformExperiment(srm_file, &srm_streamed);
  TEST_EQUAL(srm_streamed.getData().size(), 1)
  ABORT_IF(srm_streamed.getData().size() != 1)
  TEST_REAL_SIMILAR(srm_streamed.getData()[0].getRT(), 1.0)

  // with the peaks of MS1 skipped: an MS1 spectrum whose per-peak ion mobilities (1.0) are inside the range and whose
  // scalar drift time (1.5) is outside it stays, as without skipping (the range is applied to the decoded peaks first)
  PeakMap both;
  MSSpectrum ms1;
  ms1.setRT(1.0);
  ms1.setNativeID("spectrum=1");
  ms1.setDriftTime(1.5);
  ms1.setDriftTimeUnit(DriftTimeUnit::VSSC);
  ms1.push_back(Peak1D(100.0, 10.0f));
  ms1.push_back(Peak1D(200.0, 10.0f));
  ms1.getFloatDataArrays().resize(1);
  ms1.getFloatDataArrays()[0].assign({1.0f, 1.0f});
  IMDataConverter::setIMUnit(ms1.getFloatDataArrays()[0], DriftTimeUnit::VSSC);
  both.addSpectrum(ms1);
  std::string both_file;
  NEW_TMP_FILE(both_file);
  both_file += ".mzML";
  MzMLFile().store(both_file, both);
  PeakMap both_all;
  FileHandler().loadExperiment(both_file, both_all);
  TEST_EQUAL(both_all.size(), 1)
  ABORT_IF(both_all.size() != 1)
  TEST_EQUAL(both_all[0].containsIMData(), true) // (the precondition: both kinds of ion mobility are read)
  TEST_REAL_SIMILAR(both_all[0].getDriftTime(), 1.5)
  for (const bool skip : {false, true})
  {
    FileHandler ranged;
    ranged.getOptions().setIMRange(DRange<1>(0.9, 1.1));
    if (skip) { ranged.getOptions().setSkipPeaksMSLevels({1}); }
    PeakMap got;
    ranged.loadExperiment(both_file, got);
    TEST_EQUAL(got.size(), 1)
    ABORT_IF(got.size() != 1)
    TEST_EQUAL(got[0].size(), skip ? 0 : 2)
  }
}
END_SECTION

START_SECTION(([EXTRA] skipping the peaks of an MS level also drops the sampled noise arrays, with or without an ion mobility range))
{
  // The mzML reader reads the sampled noise arrays into meta values. It does not decode the spectra of a skipped MS
  // level, so they have none; with an ion mobility range it decodes them (the range sees the peaks first), and
  // FileHandler removes the peaks after it: the noise arrays must go with them.
  const std::vector<std::string> noise{"sampled noise m/z array", "sampled noise intensity array", "sampled noise baseline array"};
  PeakMap exp;
  MSSpectrum ms1;
  ms1.setRT(1.0);
  ms1.setMSLevel(1);
  ms1.setNativeID("spectrum=1");
  ms1.push_back(Peak1D(100.0, 10.0f));
  ms1.push_back(Peak1D(200.0, 10.0f));
  ms1.setMetaValue("filter string", "FTMS + p NSI Full ms");
  for (const std::string& name : noise) { ms1.setMetaValue(name, std::vector<double>{1.0, 2.0, 3.0}); }
  exp.addSpectrum(ms1);
  MSSpectrum ms2 = ms1;
  ms2.setRT(2.0);
  ms2.setMSLevel(2);
  ms2.setNativeID("spectrum=2");
  exp.addSpectrum(ms2);
  std::string file;
  NEW_TMP_FILE_EXT(file, ".mzML");
  MzMLFile().store(file, exp);
  PeakMap all;
  FileHandler().loadExperiment(file, all);
  TEST_EQUAL(all.size(), 2)
  ABORT_IF(all.size() != 2)
  TEST_EQUAL(all[0].metaValueExists(noise[0]), true) // (the precondition: the noise arrays are read)
  for (const bool im : {false, true})
  {
    for (const bool stream : {false, true})
    {
      FileHandler fh;
      fh.getOptions().setSkipPeaksMSLevels({1});
      if (im) { fh.getOptions().setIMRange(DRange<1>(0.0, 100.0)); } // (the spectra have no ion mobility: both stay)
      PeakMap loaded;
      MSDataStoringConsumer streamed;
      if (stream) { fh.transformExperiment(file, &streamed); }
      else { fh.loadExperiment(file, loaded); }
      const PeakMap& got = stream ? streamed.getData() : loaded;
      TEST_EQUAL(got.size(), 2)
      ABORT_IF(got.size() != 2)
      TEST_EQUAL(got[0].size(), 0)
      for (const std::string& name : noise)
      {
        TEST_EQUAL(got[0].metaValueExists(name), false)
        TEST_EQUAL(got[1].metaValueExists(name), true)
      }
      TEST_STRING_EQUAL(got[0].getMetaValue("filter string").toString(), "FTMS + p NSI Full ms")
      TEST_EQUAL(got[1].size(), 2)
    }
  }
}
END_SECTION

START_SECTION(([EXTRA] skipping the peaks of an MS level keeps the chromatograms of its SRM spectra))
{
  // SRM spectra (MS2) become chromatograms; skipping the peaks of MS2 must not empty them. One MS1 spectrum besides.
  // The same spectra in an mzML and an mzPeak file: both readers skip the peaks themselves and must keep those of SRM
  // spectra.
  PeakMap srm;
  MSSpectrum survey;
  survey.setRT(0.5);
  survey.setMSLevel(1);
  survey.setNativeID("scan=0");
  survey.push_back(Peak1D(500.0, 50.0f));
  srm.addSpectrum(survey);
  for (const double rt : {1.0, 2.0})
  {
    MSSpectrum scan;
    scan.setRT(rt);
    scan.setMSLevel(2);
    scan.setNativeID("scan=" + std::to_string(static_cast<int>(rt)));
    scan.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::SRM);
    Precursor precursor;
    precursor.setMZ(500.0);
    scan.setPrecursors({precursor});
    scan.push_back(Peak1D(400.0, 100.0f * static_cast<float>(rt)));
    srm.addSpectrum(scan);
  }
  std::string file;
  NEW_TMP_FILE(file);
  file += ".mzML";
  MzMLFile().store(file, srm);
  std::vector<std::string> files{file};
  if (MzPeakFile::isSupported())
  {
    std::string mzpeak_file;
    NEW_TMP_FILE_EXT(mzpeak_file, ".mzpeak");
    MzPeakFile().store(mzpeak_file, srm);
    files.push_back(mzpeak_file);
  }
  for (const std::string& path : files)
  {
    PeakMap full;
    FileHandler().loadExperiment(path, full);
    TEST_EQUAL(full.getChromatograms().size(), 1)
    ABORT_IF(full.getChromatograms().size() != 1)
    TEST_EQUAL(full.getChromatograms()[0].size(), 2)
    for (const std::vector<Int>& levels : std::vector<std::vector<Int>>{{2}, {1, 2}})
    {
      FileHandler fh;
      fh.getOptions().setSkipPeaksMSLevels(levels);
      PeakMap exp;
      fh.loadExperiment(path, exp);
      TEST_EQUAL(exp.getChromatograms().size(), 1)
      ABORT_IF(exp.getChromatograms().size() != 1)
      TEST_EQUAL(exp.getChromatograms()[0] == full.getChromatograms()[0], true)
      TEST_EQUAL(exp.size(), 1) // the MS1 spectrum
      ABORT_IF(exp.size() != 1)
      TEST_EQUAL(exp[0].size(), levels.size() == 2 ? 0 : 1)
      // streamed, the SRM spectra stay spectra, with their peaks
      MSDataStoringConsumer streamed;
      fh.transformExperiment(path, &streamed);
      TEST_EQUAL(streamed.getData().size(), 3)
      ABORT_IF(streamed.getData().size() != 3)
      TEST_EQUAL(streamed.getData()[1].size(), 1)
      TEST_EQUAL(streamed.getData()[2].size(), 1)
    }
  }
}
END_SECTION

START_SECTION([EXTRA] loadExperiment() refreshes the spectrum ranges after turning SRM scans of an mzML file into chromatograms)
{
  // Regression: MzMLFile caches the ranges before the SRM scans are removed, so their peaks used to stay in the
  // spectrum ranges (e.g. Resampler -align_sampling then built its m/z grid from them).
  PeakMap mixed;
  MSSpectrum survey;
  survey.setRT(1.0);
  survey.setMSLevel(1);
  survey.setNativeID("scan=1");
  survey.push_back(Peak1D(500.0, 10.0f));
  survey.push_back(Peak1D(501.0, 20.0f));
  mixed.addSpectrum(survey);
  for (const double rt : {2.0, 3.0})
  {
    MSSpectrum scan;
    scan.setRT(rt);
    scan.setMSLevel(2);
    scan.setNativeID("scan=" + std::to_string(static_cast<int>(rt)));
    scan.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::SRM);
    Precursor precursor;
    precursor.setMZ(300.0);
    scan.setPrecursors({precursor});
    scan.push_back(Peak1D(100.0, 5.0f));
    mixed.addSpectrum(scan);
  }
  std::string mixed_file;
  NEW_TMP_FILE(mixed_file);
  mixed_file += ".mzML";
  MzMLFile().store(mixed_file, mixed);

  PeakMap loaded;
  FileHandler().loadExperiment(mixed_file, loaded);
  TEST_EQUAL(loaded.size(), 1) // only the survey scan is left as a spectrum
  TEST_EQUAL(loaded.getChromatograms().size(), 1) // the SRM transition became a chromatogram
  ABORT_IF(loaded.getChromatograms().size() != 1)
  TEST_EQUAL(loaded.getChromatograms()[0].size(), 2)
  TEST_REAL_SIMILAR(loaded.spectrumRanges().getMinMZ(), 500.0)
  TEST_REAL_SIMILAR(loaded.spectrumRanges().getMaxMZ(), 501.0)
  TEST_REAL_SIMILAR(loaded.spectrumRanges().getMinRT(), 1.0)
  TEST_REAL_SIMILAR(loaded.spectrumRanges().getMaxRT(), 1.0)

  // SRM scans without a precursor are removed without becoming chromatograms; the ranges must still be refreshed
  PeakMap no_precursor;
  no_precursor.addSpectrum(survey);
  MSSpectrum orphan;
  orphan.setRT(4.0);
  orphan.setMSLevel(2);
  orphan.setNativeID("scan=4");
  orphan.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::SRM);
  orphan.push_back(Peak1D(50.0, 5.0f));
  no_precursor.addSpectrum(orphan);
  std::string no_precursor_file;
  NEW_TMP_FILE(no_precursor_file);
  no_precursor_file += ".mzML";
  MzMLFile().store(no_precursor_file, no_precursor);

  PeakMap loaded_no_precursor;
  FileHandler().loadExperiment(no_precursor_file, loaded_no_precursor);
  TEST_EQUAL(loaded_no_precursor.size(), 1)
  TEST_EQUAL(loaded_no_precursor.getChromatograms().size(), 0)
  TEST_REAL_SIMILAR(loaded_no_precursor.spectrumRanges().getMinMZ(), 500.0)
  TEST_REAL_SIMILAR(loaded_no_precursor.spectrumRanges().getMaxRT(), 1.0)
}
END_SECTION

END_TEST
