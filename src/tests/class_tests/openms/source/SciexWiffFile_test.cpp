// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause AND Apache-2.0
// Contains code ported from andes (https://github.com/bigbio/andes, Copyright 2026 The andes authors),
// licensed under the Apache License 2.0; see cmake/third_party_licenses/andes. Modified for OpenMS.
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------

#include <OpenMS/config.h>

#ifdef WITH_SCIEX_WIFF

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

///////////////////////////
#include <OpenMS/FORMAT/SciexWiffFile.h>
#include <OpenMS/FORMAT/HANDLERS/SciexWiffDecoder.h>
///////////////////////////

#include <OpenMS/CompoundFileTestWriter.h>
#include <OpenMS/SciexWiffTestFixture.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/FORMAT/CompoundFileReader.h>
#include <OpenMS/FORMAT/DATAACCESS/MSDataStoringConsumer.h>
#include <OpenMS/FORMAT/MzMLFile.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/METADATA/DataProcessing.h>
#include <OpenMS/METADATA/Precursor.h>
#include <OpenMS/METADATA/SpectrumNativeIDParser.h>
#include <OpenMS/SYSTEM/File.h>
#include <OpenMS/SYSTEM/TempFiles.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <iostream>
#include <iterator>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

using namespace OpenMS;
using namespace OpenMS::Internal;

// Ports the tests of the andes native SCIEX reader (https://github.com/bigbio/andes, PR 627, Apache-2.0):
// the unit tests of crates/input/src/sciex/{wiff,scan,reader}.rs and crates/input/tests/sciex_wiff.rs, with the
// same fixtures and expected values, plus checks of the OpenMS metadata.

namespace
{
  using namespace OpenMS::Test::SciexWiffFixture;

  /// The quadratic calibration of the andes tests
  SciexWiffDecoder::TofCalibration testCal()
  {
    return SciexWiffDecoder::TofCalibration{0.0007018860047, -14.661869181, 0.025};
  }

  SciexWiffDecoder::IdxRecord idxRecord(std::uint64_t scan_offset, std::uint64_t scan_size)
  {
    SciexWiffDecoder::IdxRecord r;
    r.scan_offset = scan_offset;
    r.scan_size = scan_size;
    return r;
  }

  /// The what() text of the Exception::ParseError thrown by @p f, or "<no ParseError>"
  std::string parseErrorOf(const std::function<void()>& f)
  {
    try
    {
      f();
    }
    catch (const Exception::ParseError& e)
    {
      return e.what();
    }
    catch (...)
    {
      return "<other exception>";
    }
    return "<no ParseError>";
  }

  bool contains(const std::string& s, const std::string& part)
  {
    return s.find(part) != std::string::npos;
  }

  /// The nesting depth of the running progress displays (shared by all ProgressLoggers)
  struct ProgressDepth : ProgressLogger
  {
    static int get() { return recursion_depth_.load(); }
  };

  /// andes wiff.rs streams_without_swath_method: a two-experiment run (MS1, then MS2) with no SWATHMethod, as in
  /// a data-dependent acquisition
  Streams streamsWithoutSwathMethod()
  {
    Bytes idx(SciexWiffDecoder::IDX_HEADER_BYTES + SciexWiffDecoder::IDX_RECORD_BYTES, 0);
    putU32(idx, SciexWiffDecoder::IDX_HEADER_BYTES + 4, 8);
    Bytes tdc(72, 0);
    putF64(tdc, 32, SciexWiffDecoder::DEFAULT_TDC_BIN_NS);
    Bytes tof(SciexWiffDecoder::TOF_HEADER_BYTES, 0);
    putF64(tof, 32, 0.0007018860047);
    putF64(tof, 40, -14.661869181);
    Bytes ps(78, 0);
    putU32(ps, 0x4A, 2);
    const Bytes eh0 = experimentHeader(SciexWiffDecoder::SCAN_TYPE_TOF_MS, 1);
    const Bytes eh1 = experimentHeader(SciexWiffDecoder::SCAN_TYPE_TOF_PRODUCT_ION, 2);
    return {
      {"/SampleSubtree/Sample1/Idx", idx},
      {"/SampleSubtree/Sample1/TDCInfo", tdc},
      {"/SampleSubtree/Sample1/TOFCalibrationData", tof},
      {"/MethodSubtree/Method1/DeviceMethod0/Period0/PeriodStream", ps},
      {"/MethodSubtree/Method1/DeviceMethod0/Period0/Experiment0/ExperimentHeader", eh0},
      {"/MethodSubtree/Method1/DeviceMethod0/Period0/Experiment1/ExperimentHeader", eh1},
    };
  }

  /// andes wiff.rs streams_with_one_swath_window: plus a SWATHMethod with one window, so the MS2 experiment has an isolation window
  Streams streamsWithOneSwathWindow()
  {
    Bytes sw(40 + 20, 0);
    putU16(sw, 38, 1);
    putF64(sw, 40, 399.5);
    putF64(sw, 48, 406.5);
    Streams streams = streamsWithoutSwathMethod();
    streams.emplace_back("/MethodSubtree/Method1/DeviceMethod0/SWATHMethod", sw);
    return streams;
  }

  /// Opens the compound file of @p streams (written to @p path) and reads its metadata
  SciexWiffDecoder::Metadata loadMetadataOf(const std::string& path, const Streams& streams)
  {
    writeCompoundFile(path, streams);
    CompoundFileReader cfb(path);
    return SciexWiffDecoder::loadMetadata(cfb);
  }

  /// Checks the run of writeSyntheticWiffPair() (spectra and settings); without peaks if @p with_peaks is false
  /// (SciexWiffFile::setMetadataOnly())
  void checkSyntheticRun(const MSExperiment& exp, bool with_peaks = true)
  {
    TEST_EQUAL(exp.size(), 2)
    if (exp.size() != 2) return;
    const MSSpectrum& ms1 = exp[0];
    const MSSpectrum& ms2 = exp[1];

    // MS1 scan: one peak, the symmetric 5-sample profile centred on tick 1201768
    TEST_EQUAL(ms1.getMSLevel(), 1)
    TEST_EQUAL(ms1.getNativeID(), "sample=1 period=1 cycle=1 experiment=1")
    TOLERANCE_ABSOLUTE(1e-6)
    TEST_REAL_SIMILAR(ms1.getRT(), 0.174)
    TEST_EQUAL(ms1.getType(), SpectrumSettings::SpectrumType::CENTROID)
    TEST_EQUAL(ms1.getPrecursors().size(), 0)
    // TIC of the Idx record of the scan
    TEST_TRUE(ms1.metaValueExists("total ion current"))
    TEST_EQUAL(double(ms1.getMetaValue("total ion current")), 12300.0)
    TEST_EQUAL(ms1.size(), with_peaks ? 1 : 0)
    if (ms1.size() == 1)
    {
      TOLERANCE_ABSOLUTE(0.01)
      TEST_REAL_SIMILAR(ms1[0].getMZ(), 445.123)
      TOLERANCE_ABSOLUTE(1e-6)
      TEST_REAL_SIMILAR(ms1[0].getMZ(), 445.121151)
      TOLERANCE_ABSOLUTE(1e-4)
      TEST_REAL_SIMILAR(ms1[0].getIntensity(), 33.46680)
    }

    // MS2 scan
    TEST_EQUAL(ms2.getMSLevel(), 2)
    TEST_EQUAL(ms2.getNativeID(), "sample=1 period=1 cycle=1 experiment=2")
    TOLERANCE_ABSOLUTE(1e-6)
    TEST_REAL_SIMILAR(ms2.getRT(), 0.231)
    TEST_EQUAL(ms2.getType(), SpectrumSettings::SpectrumType::CENTROID)
    TEST_TRUE(ms2.metaValueExists("total ion current"))
    TEST_EQUAL(double(ms2.getMetaValue("total ion current")), 2500.0)
    TEST_EQUAL(ms2.size(), with_peaks ? 1 : 0)
    if (ms2.size() == 1)
    {
      TEST_REAL_SIMILAR(ms2[0].getMZ(), 185.080219)
      TEST_REAL_SIMILAR(ms2[0].getIntensity(), 3.246575)
    }
    TEST_EQUAL(ms2.getPrecursors().size(), 1)
    if (ms2.getPrecursors().size() == 1)
    {
      const Precursor& p = ms2.getPrecursors()[0];
      TEST_EQUAL(p.getMZ(), 403.0)
      TEST_EQUAL(p.getIsolationWindowLowerOffset(), 3.5)
      TEST_EQUAL(p.getIsolationWindowUpperOffset(), 3.5)
      TEST_REAL_SIMILAR(p.getIsolationWindowLowerOffset() + p.getIsolationWindowUpperOffset(), 7.0)
      TEST_EQUAL(p.getActivationMethods().size(), 1)
      TEST_EQUAL(p.getActivationMethods().count(Precursor::ActivationMethod::HCD), 1) // beam-type CID (MS:1000422)
      TEST_TRUE(p.metaValueExists("collision energy"))
      TOLERANCE_ABSOLUTE(1e-3)
      TEST_REAL_SIMILAR(double(p.getMetaValue("collision energy")), 22.05)
    }
    // no ExperimentHeaderEx in the fixture: no scan windows
    TEST_EQUAL(ms1.getInstrumentSettings().getScanWindows().size(), 0)
    TEST_EQUAL(ms2.getInstrumentSettings().getScanWindows().size(), 0)

    // run-level settings
    TEST_EQUAL(exp.getSourceFiles().size(), 1)
    if (exp.getSourceFiles().size() == 1)
    {
      const SourceFile& sf = exp.getSourceFiles()[0];
      TEST_EQUAL(sf.getNameOfFile(), "synthetic.wiff")
      TEST_EQUAL(sf.getFileType(), "ABI WIFF format")
      TEST_EQUAL(sf.getNativeIDType(), "WIFF nativeID format")
      TEST_EQUAL(sf.getNativeIDTypeAccession(), "MS:1000770")
    }
    TEST_EQUAL(exp.getInstrument().getMassAnalyzers().size(), 1)
    if (!exp.getInstrument().getMassAnalyzers().empty())
    {
      TEST_EQUAL(exp.getInstrument().getMassAnalyzers()[0].getType(), MassAnalyzer::AnalyzerType::TOF)
    }
    for (const MSSpectrum& s : exp)
    {
      TEST_EQUAL(s.getDataProcessing().size(), 1)
      if (s.getDataProcessing().size() == 1)
      {
        const DataProcessing& dp = *s.getDataProcessing()[0];
        TEST_EQUAL(dp.getSoftware().getName(), "OpenMS SCIEX WIFF reader")
        TEST_EQUAL(dp.getProcessingActions().count(DataProcessing::ProcessingAction::FORMAT_CONVERSION), 1)
        TEST_EQUAL(dp.getProcessingActions().count(DataProcessing::ProcessingAction::PEAK_PICKING), 1)
      }
    }
    // one DataProcessing object shared by all spectra (sizes checked above)
    if (exp[0].getDataProcessing().size() == 1 && exp[1].getDataProcessing().size() == 1)
    {
      TEST_TRUE(exp[0].getDataProcessing()[0] == exp[1].getDataProcessing()[0])
    }
  }
}

START_TEST(SciexWiffFile, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

// TEST_REAL_SIMILAR passes if the absolute difference is within TOLERANCE_ABSOLUTE *or* the ratio is within
// TOLERANCE_RELATIVE (default 1 + 1e-5, i.e. 10 ppm). The expected values here are those of andes to 1e-6 or better,
// so the relative tolerance is made negligible: every comparison in this test is governed by its TOLERANCE_ABSOLUTE.
TOLERANCE_RELATIVE(1.0 + 1e-9)

SciexWiffFile* ptr = nullptr;
SciexWiffFile* null_ptr = nullptr;
START_SECTION(SciexWiffFile())
{
  ptr = new SciexWiffFile();
  TEST_NOT_EQUAL(ptr, null_ptr)
}
END_SECTION

START_SECTION(~SciexWiffFile())
{
  delete ptr;
}
END_SECTION

// ------------------------------------------------------------------------------------------------
// andes wiff.rs unit tests
// ------------------------------------------------------------------------------------------------

START_SECTION([EXTRA] SciexWiffDecoder::parseIdx: idx record parses offset size rt_ms and tic)
{
  Bytes buf(SciexWiffDecoder::IDX_HEADER_BYTES + SciexWiffDecoder::IDX_RECORD_BYTES, 0);
  const std::size_t r = SciexWiffDecoder::IDX_HEADER_BYTES;
  putU32(buf, r, 100);
  putU32(buf, r + 4, 532);
  putF64(buf, r + 8, 231.0);
  putF64(buf, r + 18, 16611.0);
  const auto parsed = SciexWiffDecoder::parseIdx(buf);
  TEST_EQUAL(parsed.size(), 1)
  ABORT_IF(parsed.size() != 1)
  TEST_EQUAL(parsed[0].scan_offset, 100)
  TEST_EQUAL(parsed[0].scan_size, 532)
  TOLERANCE_ABSOLUTE(1e-12)
  TEST_REAL_SIMILAR(parsed[0].rt_ms, 231.0)
  TEST_REAL_SIMILAR(parsed[0].tic, 16611.0)

  // a trailing partial record is ignored; a stream shorter than its header is an error
  buf.resize(buf.size() + 53, 0);
  TEST_EQUAL(SciexWiffDecoder::parseIdx(buf).size(), 1)
  TEST_TRUE(contains(parseErrorOf([] { SciexWiffDecoder::parseIdx(Bytes(31, 0)); }), "Idx stream shorter than 32-byte header"))
  TEST_EQUAL(SciexWiffDecoder::parseIdx(Bytes(32, 0)).size(), 0)
}
END_SECTION

START_SECTION([EXTRA] SciexWiffDecoder::checkScanLayout: a scan record past the end of the scan file fails naming the scan)
{
  const std::vector<SciexWiffDecoder::IdxRecord> idx = {idxRecord(0, 100), idxRecord(100, 60), idxRecord(160, 0), idxRecord(160, 32)};
  const std::string e = parseErrorOf([&] { SciexWiffDecoder::checkScanLayout(idx, 44, 200); });
  TEST_TRUE(contains(e, "scan 2 ends at byte 204") && contains(e, "200-byte"))
  TEST_EQUAL(parseErrorOf([&] { SciexWiffDecoder::checkScanLayout(idx, 44, 236); }), "<no ParseError>")
}
END_SECTION

START_SECTION([EXTRA] SciexWiffDecoder::checkScanLayout: the last block must end at the end of the scan file)
{
  // the last block ends at byte 44 + 160 = 204 (not in andes, which reads a block cut short by the end of the file)
  const std::vector<SciexWiffDecoder::IdxRecord> idx = {idxRecord(0, 100), idxRecord(100, 60)};
  TEST_EQUAL(parseErrorOf([&] { SciexWiffDecoder::checkScanLayout(idx, 44, 204); }), "<no ParseError>")
  std::string e = parseErrorOf([&] { SciexWiffDecoder::checkScanLayout(idx, 44, 203); });
  TEST_TRUE(contains(e, "scan 2 ends at byte 204, past the end of the 203-byte .wiff.scan file"))
  e = parseErrorOf([&] { SciexWiffDecoder::checkScanLayout(idx, 44, 145); }); // one byte into the last block
  TEST_TRUE(contains(e, "scan 2 ends at byte 204"))
  e = parseErrorOf([&] { SciexWiffDecoder::checkScanLayout(idx, 44, 144); });
  TEST_TRUE(contains(e, "scan 2 starts at byte 144"))
}
END_SECTION

START_SECTION([EXTRA] SciexWiffDecoder::checkScanLayout: a non-empty block without room for its marker and base tick fails)
{
  const std::vector<SciexWiffDecoder::IdxRecord> idx = {idxRecord(0, 100), idxRecord(100, 5)};
  std::string e = parseErrorOf([&] { SciexWiffDecoder::checkScanLayout(idx, 44, 149); });
  TEST_TRUE(contains(e, "scan 2 has a 5-byte block, shorter than the 8 bytes of its block marker and base tick"))
  const std::vector<SciexWiffDecoder::IdxRecord> inner = {idxRecord(0, 7), idxRecord(7, 100)};
  TEST_TRUE(contains(parseErrorOf([&] { SciexWiffDecoder::checkScanLayout(inner, 44, 151); }), "scan 1 has a 7-byte block"))
  // the smallest block (marker and base tick, no samples) and empty records are accepted
  const std::vector<SciexWiffDecoder::IdxRecord> smallest = {idxRecord(0, 100), idxRecord(100, 0), idxRecord(100, SciexWiffDecoder::MIN_SCAN_BLOCK_BYTES)};
  TEST_EQUAL(parseErrorOf([&] { SciexWiffDecoder::checkScanLayout(smallest, 44, 152); }), "<no ParseError>")
}
END_SECTION

START_SECTION([EXTRA] SciexWiffDecoder::checkScanLayout: a block size that is not a multiple of 4 bytes fails)
{
  // the blocks are padded to whole 4-byte words; these records tile the file but scan 2 has 61 bytes
  const std::vector<SciexWiffDecoder::IdxRecord> idx = {idxRecord(0, 100), idxRecord(100, 61), idxRecord(161, 63)};
  std::string e = parseErrorOf([&] { SciexWiffDecoder::checkScanLayout(idx, 44, 268); });
  TEST_TRUE(contains(e, "scan 2 has a 61-byte block, not a multiple of 4 bytes"))
  for (std::uint64_t size : {9, 10, 11})
  {
    e = parseErrorOf([&] { SciexWiffDecoder::checkScanLayout({idxRecord(0, size)}, 44, 44 + size); });
    TEST_TRUE(contains(e, "scan 1 has a " + std::to_string(size) + "-byte block, not a multiple of 4 bytes"))
  }
  TEST_EQUAL(parseErrorOf([&] { SciexWiffDecoder::checkScanLayout({idxRecord(0, 12)}, 44, 56); }), "<no ParseError>")
}
END_SECTION

START_SECTION([EXTRA] SciexWiffDecoder::checkScanLayout: a scan record before its predecessor fails naming the scan)
{
  const std::vector<SciexWiffDecoder::IdxRecord> idx = {idxRecord(0, 100), idxRecord(100, 52), idxRecord(40, 12)};
  const std::string e = parseErrorOf([&] { SciexWiffDecoder::checkScanLayout(idx, 44, 1000); });
  TEST_TRUE(contains(e, "scan 3 starts at block offset 40"))
}
END_SECTION

START_SECTION([EXTRA] SciexWiffDecoder::checkScanLayout: overlapping blocks fail naming both scans)
{
  // scan 2 claims 900 bytes from offset 100 (a corrupt scan_size): scan 4 at offset 150 starts inside it, although
  // the offsets do not decrease and every block ends inside the file
  const std::vector<SciexWiffDecoder::IdxRecord> idx = {idxRecord(0, 100), idxRecord(100, 900), idxRecord(152, 0), idxRecord(152, 52)};
  const std::string e = parseErrorOf([&] { SciexWiffDecoder::checkScanLayout(idx, 44, 1044); });
  TEST_TRUE(contains(e, "scan 4 starts at byte 196, inside the block of scan 2, which ends at byte 1044"))
  // blocks that touch do not overlap (empty records are skipped)
  const std::vector<SciexWiffDecoder::IdxRecord> ok = {idxRecord(0, 100), idxRecord(100, 52), idxRecord(152, 0), idxRecord(152, 52)};
  TEST_EQUAL(parseErrorOf([&] { SciexWiffDecoder::checkScanLayout(ok, 44, 248); }), "<no ParseError>")
  // a block reaching into the next one fails
  const std::vector<SciexWiffDecoder::IdxRecord> by_four = {idxRecord(0, 104), idxRecord(100, 52)};
  TEST_TRUE(contains(parseErrorOf([&] { SciexWiffDecoder::checkScanLayout(by_four, 44, 196); }), "scan 2 starts at byte 144, inside the block of scan 1, which ends at byte 148"))
}
END_SECTION

START_SECTION([EXTRA] SciexWiffDecoder::checkScanLayout: a gap between blocks (e.g. a missing scan index record) fails)
{
  // the record of a 50-byte scan between scans 1 and 2 is missing
  const std::vector<SciexWiffDecoder::IdxRecord> idx = {idxRecord(0, 100), idxRecord(152, 60)};
  std::string e = parseErrorOf([&] { SciexWiffDecoder::checkScanLayout(idx, 44, 256); });
  TEST_TRUE(contains(e, "scan 2 starts at byte 196, 52 bytes after the end of the block of scan 1 (byte 144)"))
  TEST_TRUE(contains(e, "a scan index record may be missing"))
  // ... also before the first block (the first record is missing), and after empty records
  e = parseErrorOf([&] { SciexWiffDecoder::checkScanLayout({idxRecord(0, 0), idxRecord(12, 60)}, 44, 116); });
  TEST_TRUE(contains(e, "scan 2 starts at byte 56, 12 bytes after the end of the 44-byte file header (byte 44)"))
  e = parseErrorOf([&] { SciexWiffDecoder::checkScanLayout({idxRecord(0, 100), idxRecord(100, 0), idxRecord(104, 60)}, 44, 208); });
  TEST_TRUE(contains(e, "scan 3 starts at byte 148, 4 bytes after the end of the block of scan 1"))
}
END_SECTION

START_SECTION([EXTRA] SciexWiffDecoder::checkScanLayout: data after the last indexed block fail)
{
  // the last non-empty block (scan 2; scan 3 is empty) ends at byte 44 + 160 = 204
  const std::vector<SciexWiffDecoder::IdxRecord> idx = {idxRecord(0, 100), idxRecord(100, 60), idxRecord(160, 0)};
  TEST_EQUAL(parseErrorOf([&] { SciexWiffDecoder::checkScanLayout(idx, 44, 204); }), "<no ParseError>")
  std::string e = parseErrorOf([&] { SciexWiffDecoder::checkScanLayout(idx, 44, 212); });
  TEST_TRUE(contains(e, "the 212-byte .wiff.scan file holds 8 bytes after the end of its last indexed scan (scan 2, ending at byte 204)"))
  TEST_TRUE(contains(e, "may hold further samples or runs") && contains(e, "msconvert"))
  TEST_TRUE(contains(parseErrorOf([&] { SciexWiffDecoder::checkScanLayout(idx, 44, 205); }), "holds 1 bytes after the end of its last indexed scan"))
  // no non-empty block: the indexed data end with the file header
  TEST_EQUAL(parseErrorOf([&] { SciexWiffDecoder::checkScanLayout({idxRecord(0, 0)}, 44, 44); }), "<no ParseError>")
  // a file shorter than its header is truncated, also if every record is empty
  TEST_TRUE(contains(parseErrorOf([&] { SciexWiffDecoder::checkScanLayout({idxRecord(0, 0)}, 44, 10); }),
                     "the .wiff.scan file has 10 bytes, fewer than its 44-byte header"))
  TEST_TRUE(contains(parseErrorOf([&] { SciexWiffDecoder::checkScanLayout({}, 44, 43); }), "fewer than its 44-byte header"))
  TEST_EQUAL(parseErrorOf([&] { SciexWiffDecoder::checkScanLayout({}, 44, 44); }), "<no ParseError>")
  TEST_TRUE(contains(parseErrorOf([&] { SciexWiffDecoder::checkScanLayout({idxRecord(0, 0)}, 44, 1000); }),
                     "the 1000-byte .wiff.scan file holds 956 bytes after its 44-byte header (every scan index record is empty)"))
  TEST_TRUE(contains(parseErrorOf([&] { SciexWiffDecoder::checkScanLayout({}, 44, 45); }), "holds 1 bytes after its 44-byte header"))
}
END_SECTION

START_SECTION([EXTRA] SciexWiffDecoder::checkSingleAcquisition)
{
  // the layout of the real single-sample run of PXD030304: further devices and sample tables are accepted
  const std::vector<std::string> single = {
    "/MethodSubtree/Method1/DeviceMethod0/MSConfigInfo",
    "/MethodSubtree/Method1/DeviceMethod0/Period0/PeriodStream",
    "/MethodSubtree/Method1/DeviceMethod0/Period0/Experiment0/ExperimentHeader",
    "/MethodSubtree/Method1/DeviceMethod0/SWATHMethod",
    "/MethodSubtree/Method1/DeviceMethod1/VendorAppMethod",
    "/MethodSubtree/Method1/DeviceMethod6/ADCMethod",
    "/MethodSubtree/Method1/MethodHeader",
    "/SampleSubtree/DabsInfo",
    "/SampleSubtree/Sample1/Idx",
    "/SampleSubtree/Sample1/SampleDABE/DATA",
    "/SampleSubtree/SampleIdxTable",
    "/SampleSubtree/SampleTable",
  };
  TEST_EQUAL(parseErrorOf([&] { SciexWiffDecoder::checkSingleAcquisition(single); }), "<no ParseError>")

  // further samples (case-insensitive), listed in numeric order
  std::vector<std::string> paths = single;
  paths.push_back("/SAMPLESUBTREE/sample10/Idx");
  paths.push_back("/SampleSubtree/Sample2/Idx");
  paths.push_back("/SampleSubtree/Sample2/TDCInfo");
  std::string e = parseErrorOf([&] { SciexWiffDecoder::checkSingleAcquisition(paths); });
  TEST_TRUE(contains(e, "the .wiff file holds 3 samples (Sample1, Sample2, sample10)"))
  TEST_TRUE(contains(e, "supports single-sample SCIEX .wiff files only") && contains(e, "would silently drop the other samples"))
  TEST_TRUE(contains(e, "Convert it to mzML with msconvert first, which writes each sample to its own mzML file"))

  // zero-padded or zero-numbered sample storages are not Sample1 either: refused, not skipped
  for (const char* other : {"/SampleSubtree/Sample02/Idx", "/SampleSubtree/Sample0/Idx", "/SampleSubtree/Sample2/Devices/Device_0/DevData"})
  {
    paths = single;
    paths.push_back(other);
    e = parseErrorOf([&] { SciexWiffDecoder::checkSingleAcquisition(paths); });
    TEST_TRUE(contains(e, "the .wiff file holds 2 samples (Sample"))
  }

  // a stream (not a storage) named like a sample, or a storage with a non-digit suffix, is not a sample
  paths = single;
  paths.push_back("/SampleSubtree/Sample2");
  paths.push_back("/SampleSubtree/Sample2a/Idx");
  TEST_EQUAL(parseErrorOf([&] { SciexWiffDecoder::checkSingleAcquisition(paths); }), "<no ParseError>")

  // further methods
  paths = single;
  paths.push_back("/MethodSubtree/Method2/DeviceMethod0/SWATHMethod");
  e = parseErrorOf([&] { SciexWiffDecoder::checkSingleAcquisition(paths); });
  TEST_TRUE(contains(e, "the .wiff file holds 2 acquisition methods (Method1, Method2)"))

  // further periods of the mass spectrometer method
  paths = single;
  paths.push_back("/MethodSubtree/Method1/devicemethod0/PERIOD1/PeriodStream");
  e = parseErrorOf([&] { SciexWiffDecoder::checkSingleAcquisition(paths); });
  TEST_TRUE(contains(e, "the acquisition method holds 2 periods (Period0, PERIOD1); multi-period acquisitions are not supported"))
  // periods of other devices are not checked
  paths = single;
  paths.push_back("/MethodSubtree/Method1/DeviceMethod1/Period1/Data");
  TEST_EQUAL(parseErrorOf([&] { SciexWiffDecoder::checkSingleAcquisition(paths); }), "<no ParseError>")
}
END_SECTION

START_SECTION([EXTRA] SciexWiffDecoder::TofCalibration: quadratic calibration matches observed values)
{
  const auto cal = testCal();
  const double mz = cal.mz(1201772.0);
  TEST_TRUE(std::fabs(mz - 445.1238) < 0.002)
  TOLERANCE_ABSOLUTE(1e-6)
  TEST_REAL_SIMILAR(mz, 445.124112)
  // a non-positive root gives 0, as does the m/z width of a non-positive m/z
  TEST_EQUAL(cal.mz(-1.0e9), 0.0)
  TEST_EQUAL(cal.dmPerStep(0.0), 0.0)
  TEST_EQUAL(cal.dmPerStep(std::nan("")), 0.0)
}
END_SECTION

START_SECTION([EXTRA] SciexWiffDecoder::parseMassRangeCollisionEnergy: mass range extracts CE not CES)
{
  Bytes mr;
  append(mr, {0x06, 0x00, 'C', 0, 'E', 0, 'S', 0});
  appendF32(mr, 5.0f);
  append(mr, {0x04, 0x00, 'C', 0, 'E', 0});
  appendF32(mr, 32.5f);
  const auto ce = SciexWiffDecoder::parseMassRangeCollisionEnergy(mr);
  TEST_TRUE(ce.has_value())
  TEST_EQUAL(ce.value_or(-1.0), 32.5)
  TEST_FALSE(SciexWiffDecoder::parseMassRangeCollisionEnergy(Bytes{0x04, 0x00, 'C', 0, 'E', 0, 0x00}).has_value())
}
END_SECTION

START_SECTION([EXTRA] SciexWiffDecoder::parseSwathWindows: swath windows parse all entries)
{
  Bytes sw(40 + 2 * 20, 0);
  putU16(sw, 38, 2);
  putF64(sw, 40, 399.5);
  putF64(sw, 48, 406.5);
  putF32(sw, 56, 5.0f);
  putF64(sw, 60, 405.5);
  putF64(sw, 68, 412.5);
  putF32(sw, 76, 5.0f);
  const auto wins = SciexWiffDecoder::parseSwathWindows(sw);
  TEST_EQUAL(wins.size(), 2)
  TEST_TRUE(wins == (std::vector<std::pair<double, double>>{{399.5, 406.5}, {405.5, 412.5}}))
  // a present stream shorter than the header is corrupt (not in andes, which gives no windows)
  TEST_TRUE(contains(parseErrorOf([] { SciexWiffDecoder::parseSwathWindows(Bytes(39, 0)); }),
                     "SWATHMethod stream is 39 bytes, too short to hold the isolation window table"))
  // a header without windows gives none
  TEST_EQUAL(SciexWiffDecoder::parseSwathWindows(Bytes(40, 0)).size(), 0)
}
END_SECTION

START_SECTION([EXTRA] SciexWiffDecoder::parseSwathWindows: a zero-width swath window fails the read naming the record)
{
  Bytes sw(40 + 3 * 20, 0);
  putU16(sw, 38, 3);
  const std::pair<double, double> windows[3] = {{399.5, 406.5}, {406.0, 406.0}, {405.5, 412.5}};
  for (std::size_t k = 0; k < 3; ++k)
  {
    putF64(sw, 40 + 20 * k, windows[k].first);
    putF64(sw, 40 + 20 * k + 8, windows[k].second);
  }
  const std::string e = parseErrorOf([&] { SciexWiffDecoder::parseSwathWindows(sw); });
  TEST_TRUE(contains(e, "SWATH window 2 of 3") && contains(e, "406.0 to 406.0"))
}
END_SECTION

START_SECTION([EXTRA] SciexWiffDecoder::parseSwathWindows: a swath method with fewer records than declared fails the read)
{
  Bytes sw(40 + 20, 0);
  putU16(sw, 38, 2);
  putF64(sw, 40, 399.5);
  putF64(sw, 48, 406.5);
  const std::string e = parseErrorOf([&] { SciexWiffDecoder::parseSwathWindows(sw); });
  TEST_TRUE(contains(e, "declares 2") && contains(e, "holds 1"))
}
END_SECTION

START_SECTION([EXTRA] SciexWiffDecoder::parseTdcBinNs / loadMetadata: an implausible TDC bin width fails the read)
{
  Bytes tdc(72, 0);
  putF64(tdc, 32, 50.0);
  std::string e = parseErrorOf([&] { SciexWiffDecoder::parseTdcBinNs(tdc); });
  TEST_TRUE(contains(e, "implausible TDC bin width of 50.0 ns"))
  TEST_TRUE(contains(e, "below 10.0 ns"))
  const Bytes short_tdc(tdc.begin(), tdc.begin() + 16);
  TEST_TRUE(contains(parseErrorOf([&] { SciexWiffDecoder::parseTdcBinNs(short_tdc); }), "TDCInfo stream is 16 bytes"))
  putF64(tdc, 32, 0.025);
  TEST_EQUAL(SciexWiffDecoder::parseTdcBinNs(tdc), 0.025)

  TempDir tmp;
  Streams streams = streamsWithOneSwathWindow();
  for (auto& [path, bytes] : streams)
  {
    if (path.ends_with("TDCInfo")) putF64(bytes, 32, -1.0);
  }
  e = parseErrorOf([&] { loadMetadataOf(tmp.getPath() + "/tdc.wiff", streams); });
  TEST_TRUE(contains(e, "implausible TDC bin width of -1.0 ns"))
}
END_SECTION

START_SECTION([EXTRA] SciexWiffDecoder::loadMetadata: a missing TDCInfo stream uses the default bin and is flagged)
{
  TempDir tmp;
  Streams streams;
  for (const auto& s : streamsWithOneSwathWindow())
  {
    if (!s.first.ends_with("TDCInfo")) streams.push_back(s);
  }
  const auto meta = loadMetadataOf(tmp.getPath() + "/no_tdc.wiff", streams);
  TEST_TRUE(meta.tdc_bin_defaulted)
  TEST_EQUAL(meta.default_cal.dt_bin, SciexWiffDecoder::DEFAULT_TDC_BIN_NS)
  TEST_FALSE(loadMetadataOf(tmp.getPath() + "/tdc.wiff", streamsWithOneSwathWindow()).tdc_bin_defaulted)
}
END_SECTION

START_SECTION([EXTRA] SciexWiffDecoder::loadMetadata: an MS2 experiment without an isolation window fails the read)
{
  TempDir tmp;
  const std::string e = parseErrorOf([&] { loadMetadataOf(tmp.getPath() + "/dda.wiff", streamsWithoutSwathMethod()); });
  TEST_TRUE(contains(e, "experiment 2") && contains(e, "SWATH (DIA) acquisitions only"))
}
END_SECTION

START_SECTION([EXTRA] SciexWiffDecoder::loadMetadata: a run without SWATH windows or starting with an MS2 experiment fails the read)
{
  TempDir tmp;
  // MS1-only run (one experiment, no SWATHMethod): andes reads it as MS1 spectra, this reader refuses it
  Streams ms1_only;
  for (auto s : streamsWithoutSwathMethod())
  {
    if (s.first.ends_with("Experiment1/ExperimentHeader")) continue;
    if (s.first.ends_with("PeriodStream")) putU32(s.second, 0x4A, 1);
    ms1_only.push_back(s);
  }
  std::string e = parseErrorOf([&] { loadMetadataOf(tmp.getPath() + "/ms1.wiff", ms1_only); });
  TEST_TRUE(contains(e, "the method has no SWATH isolation windows") && contains(e, "SWATH (DIA) acquisitions only"))
  // a SWATHMethod declaring no windows
  Streams no_windows = ms1_only;
  no_windows.emplace_back("/MethodSubtree/Method1/DeviceMethod0/SWATHMethod", Bytes(40, 0));
  e = parseErrorOf([&] { loadMetadataOf(tmp.getPath() + "/no_windows.wiff", no_windows); });
  TEST_TRUE(contains(e, "the method has no SWATH isolation windows"))
  // first experiment MS2 (MS level of Experiment0 swapped with Experiment1)
  Streams ms2_first = streamsWithOneSwathWindow();
  for (auto& [path, bytes] : ms2_first)
  {
    if (path.ends_with("Experiment0/ExperimentHeader")) putU32(bytes, EXPERIMENT_SCAN_TYPE_POS, SciexWiffDecoder::SCAN_TYPE_TOF_PRODUCT_ION);
    if (path.ends_with("Experiment1/ExperimentHeader")) putU32(bytes, EXPERIMENT_SCAN_TYPE_POS, SciexWiffDecoder::SCAN_TYPE_TOF_MS);
  }
  e = parseErrorOf([&] { loadMetadataOf(tmp.getPath() + "/ms2_first.wiff", ms2_first); });
  TEST_TRUE(contains(e, "the first experiment is an MS2 experiment"))
}
END_SECTION

START_SECTION([EXTRA] SciexWiffDecoder::loadMetadata: only an MS1 experiment followed by one MS2 experiment per window is accepted)
{
  TempDir tmp;
  // [MS1, MS1] with one window (CodeRabbit): the window would have no MS2 experiment
  Streams ms1_ms1 = streamsWithOneSwathWindow();
  for (auto& [path, bytes] : ms1_ms1)
  {
    if (path.ends_with("Experiment1/ExperimentHeader")) putU32(bytes, EXPERIMENT_SCAN_TYPE_POS, SciexWiffDecoder::SCAN_TYPE_TOF_MS);
  }
  std::string e = parseErrorOf([&] { loadMetadataOf(tmp.getPath() + "/ms1_ms1.wiff", ms1_ms1); });
  TEST_TRUE(contains(e, "experiment 2 is a further MS1 experiment") && contains(e, "SWATH (DIA) acquisitions"))
  // [MS1, MS2] with one window: accepted
  TEST_EQUAL(loadMetadataOf(tmp.getPath() + "/ms1_ms2.wiff", streamsWithOneSwathWindow()).experiments.size(), 2)

  // two windows: the PeriodStream declares 2 experiments, so the cycle has 3 (one per window plus MS1)
  Bytes sw2(40 + 2 * 20, 0);
  putU16(sw2, 38, 2);
  putF64(sw2, 40, 399.5);
  putF64(sw2, 48, 406.5);
  putF64(sw2, 60, 405.5);
  putF64(sw2, 68, 412.5);
  Streams two_windows;
  for (const auto& s : streamsWithOneSwathWindow())
  {
    if (!s.first.ends_with("SWATHMethod")) two_windows.push_back(s);
  }
  two_windows.emplace_back("/MethodSubtree/Method1/DeviceMethod0/SWATHMethod", sw2);
  // without an ExperimentHeader, the third experiment is an MS2 experiment by position (as andes) and gets window 2
  const auto meta = loadMetadataOf(tmp.getPath() + "/two_windows.wiff", two_windows);
  TEST_EQUAL(meta.experiments.size(), 3)
  ABORT_IF(meta.experiments.size() != 3)
  TEST_EQUAL(meta.experiments[2].ms_level, 2)
  TEST_EQUAL(meta.experiments[2].isolation_target_mz.value_or(0.0), 409.0)
  // an ExperimentHeader declaring the third experiment MS1 leaves window 2 without an MS2 experiment
  const Bytes eh_ms1 = experimentHeader(SciexWiffDecoder::SCAN_TYPE_TOF_MS, 1);
  Streams window_without_ms2 = two_windows;
  window_without_ms2.emplace_back("/MethodSubtree/Method1/DeviceMethod0/Period0/Experiment2/ExperimentHeader", eh_ms1);
  e = parseErrorOf([&] { loadMetadataOf(tmp.getPath() + "/window_without_ms2.wiff", window_without_ms2); });
  TEST_TRUE(contains(e, "experiment 3 is a further MS1 experiment"))
  // more MS2 experiments than windows: the andes error
  Bytes ps3(78, 0);
  putU32(ps3, 0x4A, 3);
  Streams more_ms2;
  for (auto s : streamsWithOneSwathWindow())
  {
    if (s.first.ends_with("PeriodStream")) s.second = ps3;
    more_ms2.push_back(s);
  }
  e = parseErrorOf([&] { loadMetadataOf(tmp.getPath() + "/more_ms2.wiff", more_ms2); });
  TEST_TRUE(contains(e, "experiment 3 is an MS2 experiment without a SWATH isolation window (1 windows in the method)"))
}
END_SECTION

START_SECTION([EXTRA] SciexWiffDecoder::loadMetadata: experiments with another scan type than TOF MS (8) or TOF product ion (9) are refused)
{
  TempDir tmp;
  auto withScanType = [](const std::string& experiment, std::uint32_t scan_type)
  {
    Streams streams = streamsWithOneSwathWindow();
    for (auto& [path, bytes] : streams)
    {
      if (path.ends_with(experiment + "/ExperimentHeader")) putU32(bytes, EXPERIMENT_SCAN_TYPE_POS, scan_type);
    }
    return streams;
  };
  // MRM (4000 QTRAP, QTRAP 6500) and Q1 multiple ion / SIM (4000 QTRAP)
  std::string e = parseErrorOf([&] { loadMetadataOf(tmp.getPath() + "/type4.wiff", withScanType("Experiment0", 4)); });
  TEST_TRUE(contains(e, "experiment 1 has scan type 4 (MRM); the native .wiff reader supports TripleTOF SWATH runs (TOF MS scan type 8 and "
                        "TOF product ion scan type 9) only"))
  TEST_TRUE(contains(e, "msconvert") && contains(e, "Period0/Experiment0/ExperimentHeader"))
  e = parseErrorOf([&] { loadMetadataOf(tmp.getPath() + "/type1.wiff", withScanType("Experiment1", 1)); });
  TEST_TRUE(contains(e, "experiment 2 has scan type 1 (Q1 multiple ion, SIM)"))
  TEST_TRUE(contains(parseErrorOf([&] { loadMetadataOf(tmp.getPath() + "/type0.wiff", withScanType("Experiment1", 0)); }), "experiment 2 has scan type 0;"))
  // the values andes reads as MS level 1 and 2 (the number of mass ranges at 0xB0) are not scan types
  TEST_TRUE(contains(parseErrorOf([&] { loadMetadataOf(tmp.getPath() + "/type2.wiff", withScanType("Experiment1", 2)); }), "experiment 2 has scan type 2;"))
  TEST_TRUE(contains(parseErrorOf([&] { loadMetadataOf(tmp.getPath() + "/type6.wiff", withScanType("Experiment0", 6)); }), "experiment 1 has scan type 6;"))
  // the MS level comes from the scan type, not from the number of mass ranges (0xB0): a TOF product ion experiment
  // with 5 mass ranges (as in the QSTAR Elite IDA file) is an MS2 experiment, and one with 1 mass range as well
  Streams five_ranges = streamsWithOneSwathWindow();
  for (auto& [path, bytes] : five_ranges)
  {
    if (path.ends_with("Experiment1/ExperimentHeader")) putU32(bytes, EXPERIMENT_MASS_RANGES_POS, 5);
    if (path.ends_with("Experiment0/ExperimentHeader")) putU32(bytes, EXPERIMENT_MASS_RANGES_POS, 2);
  }
  const auto ranges_meta = loadMetadataOf(tmp.getPath() + "/five_ranges.wiff", five_ranges);
  TEST_EQUAL(ranges_meta.experiments.size(), 2)
  ABORT_IF(ranges_meta.experiments.size() != 2)
  TEST_EQUAL(ranges_meta.experiments[0].ms_level, 1)
  TEST_EQUAL(ranges_meta.experiments[1].ms_level, 2)
  // an ExperimentHeader too short to hold the scan type, or without the ff ff after the experiment name
  Streams short_header = streamsWithOneSwathWindow();
  for (auto& [path, bytes] : short_header)
  {
    if (path.ends_with("Experiment1/ExperimentHeader")) bytes.resize(EXPERIMENT_SCAN_TYPE_POS + 3);
  }
  e = parseErrorOf([&] { loadMetadataOf(tmp.getPath() + "/short_header.wiff", short_header); });
  TEST_TRUE(contains(e, "experiment 2 has a 125-byte ExperimentHeader of unexpected layout (no scan type after the experiment name)"))
  Streams no_separator = streamsWithOneSwathWindow();
  for (auto& [path, bytes] : no_separator)
  {
    if (path.ends_with("Experiment0/ExperimentHeader")) putU16(bytes, 0x5A, 30); // the name would end at 0x7A
  }
  TEST_TRUE(contains(parseErrorOf([&] { loadMetadataOf(tmp.getPath() + "/no_separator.wiff", no_separator); }),
                     "experiment 1 has a 180-byte ExperimentHeader of unexpected layout"))
  // a missing ExperimentHeader still falls back by position (MS2 after the first experiment)
  Streams no_header;
  for (const auto& s : streamsWithOneSwathWindow())
  {
    if (!s.first.ends_with("Experiment1/ExperimentHeader")) no_header.push_back(s);
  }
  const auto meta = loadMetadataOf(tmp.getPath() + "/no_header.wiff", no_header);
  TEST_EQUAL(meta.experiments.size(), 2)
  TEST_EQUAL(meta.experiments.size() == 2 ? meta.experiments[1].ms_level : 0, 2)
}
END_SECTION

START_SECTION([EXTRA] SciexWiffDecoder::loadMetadata: a QSTAR Elite IDA run (TOF MS and TOF product ion experiments without SWATH windows) is refused)
{
  // the layout of ProteoWizard's 201208-378803.wiff: TOF MS (8, 1 mass range) and four TOF product ion experiments
  // (9, 5 mass ranges each), no SWATHMethod. The scan types are those of a SWATH run; the missing windows refuse it.
  TempDir tmp;
  Streams ida;
  for (auto s : streamsWithoutSwathMethod())
  {
    if (s.first.ends_with("PeriodStream")) putU32(s.second, 0x4A, 5);
    if (s.first.ends_with("Experiment1/ExperimentHeader")) continue;
    ida.push_back(s);
  }
  for (int k = 1; k <= 4; ++k)
  {
    ida.emplace_back("/MethodSubtree/Method1/DeviceMethod0/Period0/Experiment" + std::to_string(k) + "/ExperimentHeader",
                     experimentHeader(SciexWiffDecoder::SCAN_TYPE_TOF_PRODUCT_ION, 5));
  }
  const std::string e = parseErrorOf([&] { loadMetadataOf(tmp.getPath() + "/ida.wiff", ida); });
  TEST_TRUE(contains(e, "experiment 2 is an MS2 experiment without a SWATH isolation window (0 windows in the method)"))
}
END_SECTION

START_SECTION([EXTRA] SciexWiffDecoder::loadMetadata: non-TOF and non-SWATH acquisitions are refused)
{
  // the test sketch of the maintainer review: a 4000 QTRAP MRM run as the reader sees it (ProteoWizard's
  // Enolase_repeats_AQv1.4.2.wiff with a single sample): one experiment, no SWATHMethod, scan type 4 (MRM) with 6
  // mass ranges (transitions), TOFCalibrationData with the placeholders a = b = 1.7e+307. Each property on its own
  // must be enough to refuse the run.
  TempDir tmp;
  auto mrmRun = [](bool placeholder_cal, std::uint32_t scan_type)
  {
    Streams streams;
    for (auto s : streamsWithoutSwathMethod())
    {
      if (s.first.ends_with("Experiment1/ExperimentHeader")) continue; // one experiment
      if (s.first.ends_with("PeriodStream")) putU32(s.second, 0x4A, 1);
      if (s.first.ends_with("Experiment0/ExperimentHeader")) s.second = experimentHeader(scan_type, 6);
      if (placeholder_cal && s.first.ends_with("TOFCalibrationData"))
      {
        putF64(s.second, 32, 1.7e307);
        putF64(s.second, 40, 1.7e307);
      }
      streams.push_back(s);
    }
    return streams;
  };
  TEST_TRUE(contains(parseErrorOf([&] { loadMetadataOf(tmp.getPath() + "/no_windows.wiff", mrmRun(false, SciexWiffDecoder::SCAN_TYPE_TOF_MS)); }),
                     "the method has no SWATH isolation windows"))
  TEST_TRUE(contains(parseErrorOf([&] { loadMetadataOf(tmp.getPath() + "/type4_only.wiff", mrmRun(false, 4)); }), "experiment 1 has scan type 4 (MRM)"))
  std::string e = parseErrorOf([&] { loadMetadataOf(tmp.getPath() + "/mrm.wiff", mrmRun(true, 4)); });
  TEST_TRUE(contains(e, "TripleTOF TOFCalibrationData stream: its default calibration (a = 1.7e307, b = 1.7e307) is implausible"))
  TEST_TRUE(contains(e, "TripleTOF SWATH runs only") && contains(e, "msconvert"))

  // with a valid SWATH method: an unknown scan type, and a placeholder calibration
  Streams type4, placeholder;
  for (auto s : streamsWithOneSwathWindow())
  {
    auto t = s;
    if (t.first.ends_with("Experiment0/ExperimentHeader")) putU32(t.second, EXPERIMENT_SCAN_TYPE_POS, 4);
    type4.push_back(t);
    if (s.first.ends_with("TOFCalibrationData"))
    {
      putF64(s.second, 32, 1.7e307);
      putF64(s.second, 40, 1.7e307);
    }
    placeholder.push_back(s);
  }
  TEST_TRUE(contains(parseErrorOf([&] { loadMetadataOf(tmp.getPath() + "/type4.wiff", type4); }), "experiment 1 has scan type 4 (MRM)"))
  TEST_TRUE(contains(parseErrorOf([&] { loadMetadataOf(tmp.getPath() + "/placeholder.wiff", placeholder); }), "is implausible for a TOF instrument"))
}
END_SECTION

START_SECTION([EXTRA] SciexWiffDecoder::loadMetadata: metadata of a SWATH run)
{
  TempDir tmp;
  const auto meta = loadMetadataOf(tmp.getPath() + "/swath.wiff", streamsWithOneSwathWindow());
  TEST_EQUAL(meta.idx.size(), 1)
  TEST_EQUAL(meta.default_cal.a, 0.0007018860047)
  TEST_EQUAL(meta.default_cal.b, -14.661869181)
  TEST_EQUAL(meta.default_cal.dt_bin, 0.025)
  TEST_EQUAL(meta.scan_cals.size(), 0)
  TEST_EQUAL(meta.experiments.size(), 2)
  ABORT_IF(meta.experiments.size() != 2)
  TEST_EQUAL(meta.experiments[0].ms_level, 1)
  TEST_FALSE(meta.experiments[0].isolation_target_mz.has_value())
  TEST_EQUAL(meta.experiments[1].ms_level, 2)
  TEST_EQUAL(meta.experiments[1].isolation_target_mz.value_or(0.0), 403.0)
  TEST_EQUAL(meta.experiments[1].isolation_lower_offset.value_or(0.0), 3.5)
  TEST_EQUAL(meta.experiments[1].isolation_upper_offset.value_or(0.0), 3.5)
  TEST_FALSE(meta.experiments[1].collision_energy.has_value())
  // cycle and experiment of a scan
  const auto se = meta.scanExperiment(5);
  TEST_EQUAL(se.cycle, 3)
  TEST_EQUAL(se.experiment, 2)
  TEST_EQUAL(se.meta.ms_level, 2)
  // missing Idx / TOFCalibrationData
  Streams no_idx, no_tof;
  for (const auto& s : streamsWithOneSwathWindow())
  {
    if (!s.first.ends_with("/Idx")) no_idx.push_back(s);
    if (!s.first.ends_with("TOFCalibrationData")) no_tof.push_back(s);
  }
  TEST_TRUE(contains(parseErrorOf([&] { loadMetadataOf(tmp.getPath() + "/no_idx.wiff", no_idx); }), "missing /SampleSubtree/Sample1/Idx stream"))
  const std::string e = parseErrorOf([&] { loadMetadataOf(tmp.getPath() + "/no_tof.wiff", no_tof); });
  TEST_TRUE(contains(e, "missing or empty TripleTOF TOFCalibrationData stream") && contains(e, "msconvert"))
}
END_SECTION

START_SECTION([EXTRA] SciexWiffDecoder::loadMetadata: the TOF calibration records must match the scan index)
{
  TempDir tmp;
  // streamsWithOneSwathWindow(): one Idx record, TOFCalibrationData without per-scan records (count 0): not checked
  auto withTofRecords = [](std::uint32_t declared, std::size_t records)
  {
    Streams streams = streamsWithOneSwathWindow();
    for (auto& [path, bytes] : streams)
    {
      if (!path.ends_with("TOFCalibrationData")) continue;
      bytes.resize(SciexWiffDecoder::TOF_HEADER_BYTES + records * SciexWiffDecoder::TOF_RECORD_BYTES, 0);
      putU32(bytes, SciexWiffDecoder::TOF_RECORD_COUNT_POS, declared);
      for (std::size_t k = 0; k < records; ++k)
      {
        putF64(bytes, SciexWiffDecoder::TOF_HEADER_BYTES + k * SciexWiffDecoder::TOF_RECORD_BYTES, testCal().a);
        putF64(bytes, SciexWiffDecoder::TOF_HEADER_BYTES + k * SciexWiffDecoder::TOF_RECORD_BYTES + 8, testCal().b);
      }
    }
    return streams;
  };
  TEST_EQUAL(loadMetadataOf(tmp.getPath() + "/tof0.wiff", withTofRecords(0, 0)).scan_cals.size(), 0)
  TEST_EQUAL(loadMetadataOf(tmp.getPath() + "/tof1.wiff", withTofRecords(1, 1)).scan_cals.size(), 1)
  // more records than Idx records (e.g. an Idx record is missing)
  std::string e = parseErrorOf([&] { loadMetadataOf(tmp.getPath() + "/tof2.wiff", withTofRecords(2, 2)); });
  TEST_TRUE(contains(e, "the TOFCalibrationData stream declares 2 per-scan calibration records and holds 2, but the scan index has 1 records"))
  TEST_TRUE(contains(e, "an Idx record may be missing"))
  // a count that differs from the records held
  TEST_TRUE(contains(parseErrorOf([&] { loadMetadataOf(tmp.getPath() + "/tof_count.wiff", withTofRecords(2, 1)); }), "declares 2 per-scan calibration records and holds 1"))
  TEST_TRUE(contains(parseErrorOf([&] { loadMetadataOf(tmp.getPath() + "/tof_nocount.wiff", withTofRecords(0, 1)); }), "declares 0 per-scan calibration records and holds 1"))
}
END_SECTION

START_SECTION([EXTRA] SciexWiffDecoder::checkCyclePattern)
{
  // 5 experiments per cycle; retention-time steps as on PXD030304 007L9: 57 ms after the MS1 scan, 31 ms between MS2
  // scans, 179 ms from the last MS2 scan to the next MS1 scan; 12 cycles
  const std::size_t n_exp = 5;
  const double steps[n_exp] = {57.0, 31.0, 31.0, 31.0, 179.0};
  auto periodic = [&](std::size_t n_scans, const double* slot_steps)
  {
    std::vector<SciexWiffDecoder::IdxRecord> idx(n_scans);
    double rt = 174.0;
    for (std::size_t k = 0; k < n_scans; ++k)
    {
      idx[k].rt_ms = rt;
      rt += slot_steps[k % n_exp];
    }
    return idx;
  };
  const std::vector<SciexWiffDecoder::IdxRecord> run = periodic(12 * n_exp + 2, steps);
  TEST_EQUAL(parseErrorOf([&] { SciexWiffDecoder::checkCyclePattern(run, n_exp); }), "<no ParseError>")
  // a missing record anywhere in the run shifts the later scans by one experiment
  for (std::size_t missing : {std::size_t(1), std::size_t(4), std::size_t(5), std::size_t(17), std::size_t(30), std::size_t(43), std::size_t(53)})
  {
    std::vector<SciexWiffDecoder::IdxRecord> idx = run;
    idx.erase(idx.begin() + static_cast<std::ptrdiff_t>(missing));
    const std::string e = parseErrorOf([&] { SciexWiffDecoder::checkCyclePattern(idx, n_exp); });
    TEST_TRUE(contains(e, "the retention-time pattern of the scan index does not repeat every 5 scans"))
    TEST_TRUE(contains(e, "an Idx record may be missing"))
  }
  // a missing first record: every scan is shifted, the MS1 scans are where the method has an MS2 experiment
  {
    std::vector<SciexWiffDecoder::IdxRecord> idx(run.begin() + 1, run.end());
    const std::string e = parseErrorOf([&] { SciexWiffDecoder::checkCyclePattern(idx, n_exp); });
    TEST_TRUE(contains(e, "but the step after the MS1 scan (31.0 ms) does not"))
  }
  // an acquisition pause changes one step: accepted, also at the cycle ends
  for (std::size_t k : {std::size_t(7), std::size_t(10), std::size_t(14)})
  {
    std::vector<SciexWiffDecoder::IdxRecord> idx = run;
    for (std::size_t j = k + 1; j < idx.size(); ++j) idx[j].rt_ms += 2000.0;
    TEST_EQUAL(parseErrorOf([&] { SciexWiffDecoder::checkCyclePattern(idx, n_exp); }), "<no ParseError>")
  }
  // a cycle without timing signature (all steps equal) cannot be checked, nor a cycle of fewer than 3 experiments or
  // fewer than two cycles
  const double flat[n_exp] = {31.0, 31.0, 31.0, 31.0, 31.0};
  std::vector<SciexWiffDecoder::IdxRecord> idx = periodic(12 * n_exp, flat);
  idx.erase(idx.begin() + 17);
  TEST_EQUAL(parseErrorOf([&] { SciexWiffDecoder::checkCyclePattern(idx, n_exp); }), "<no ParseError>")
  idx = run;
  idx.erase(idx.begin() + 17);
  TEST_EQUAL(parseErrorOf([&] { SciexWiffDecoder::checkCyclePattern(idx, 2); }), "<no ParseError>")
  idx = periodic(2 * n_exp, steps);
  idx.erase(idx.begin() + 3);
  TEST_EQUAL(parseErrorOf([&] { SciexWiffDecoder::checkCyclePattern(idx, n_exp); }), "<no ParseError>")
  TEST_EQUAL(parseErrorOf([&] { SciexWiffDecoder::checkCyclePattern({}, n_exp); }), "<no ParseError>")
}
END_SECTION

START_SECTION([EXTRA] SciexWiffDecoder::Metadata::calForScan)
{
  SciexWiffDecoder::Metadata meta;
  meta.default_cal = testCal();
  meta.scan_cals = {{0.0007, -14.0}, {-1.0, 0.0}, {std::nan(""), 0.0}};
  TEST_EQUAL(meta.calForScan(0).a, 0.0007)
  TEST_EQUAL(meta.calForScan(0).b, -14.0)
  TEST_EQUAL(meta.calForScan(0).dt_bin, 0.025)
  TEST_EQUAL(meta.calForScan(1).a, testCal().a)  // invalid record: default
  TEST_EQUAL(meta.calForScan(2).a, testCal().a)
  TEST_EQUAL(meta.calForScan(3).a, testCal().a)  // no record: default
}
END_SECTION

START_SECTION([EXTRA] SciexWiffDecoder::isPlausibleTofCalibration)
{
  // real calibrations: TripleTOF 6600 (PXD030304 007L9 default and the extreme per-scan b), QSTAR Elite, the andes tests
  TEST_TRUE(SciexWiffDecoder::isPlausibleTofCalibration(7.0116890501275349e-4, -14.789611600103022))
  TEST_TRUE(SciexWiffDecoder::isPlausibleTofCalibration(7.0117053743237820e-4, -14.693173684341154))
  TEST_TRUE(SciexWiffDecoder::isPlausibleTofCalibration(3.605687166482515e-4, -3.237450538421399))
  TEST_TRUE(SciexWiffDecoder::isPlausibleTofCalibration(testCal().a, testCal().b))
  // the placeholder of the 4000 QTRAP, and values the andes check accepts but no TOF instrument has
  TEST_FALSE(SciexWiffDecoder::isPlausibleTofCalibration(1.7e307, 1.7e307))
  TEST_FALSE(SciexWiffDecoder::isPlausibleTofCalibration(7.0e-4, 1.7e307))
  TEST_FALSE(SciexWiffDecoder::isPlausibleTofCalibration(7.0e-4, -2000.0))  // |b| above MAX_TOF_OFFSET_NS
  TEST_FALSE(SciexWiffDecoder::isPlausibleTofCalibration(1.0, -15.0))       // m/z 1e10 at 100 us
  TEST_FALSE(SciexWiffDecoder::isPlausibleTofCalibration(1e-6, -15.0))      // m/z 0.01 at 100 us
  TEST_FALSE(SciexWiffDecoder::isPlausibleTofCalibration(0.0, -15.0))
  TEST_FALSE(SciexWiffDecoder::isPlausibleTofCalibration(-7.0e-4, -15.0))
  TEST_FALSE(SciexWiffDecoder::isPlausibleTofCalibration(std::nan(""), -15.0))
  TEST_FALSE(SciexWiffDecoder::isPlausibleTofCalibration(7.0e-4, std::numeric_limits<double>::infinity()))

  // a per-scan record that is not plausible falls back to the default calibration (andes would use it)
  SciexWiffDecoder::Metadata meta;
  meta.default_cal = testCal();
  meta.scan_cals = {{1.7e307, 1.7e307}, {7.0e-4, -2000.0}, {7.0e-4, -14.0}};
  TEST_EQUAL(meta.calForScan(0).a, testCal().a)
  TEST_EQUAL(meta.calForScan(0).b, testCal().b)
  TEST_EQUAL(meta.calForScan(1).b, testCal().b)
  TEST_EQUAL(meta.calForScan(2).a, 7.0e-4)
  TEST_EQUAL(meta.calForScan(2).b, -14.0)
}
END_SECTION

START_SECTION([EXTRA] SciexWiffDecoder::parseExperimentScanWindow and parseExperimentScanType)
{
  // 94-byte ExperimentHeaderEx as in the TripleTOF 6600 run of PXD030304: bytes 00 00 0f 00 00 00 00 00 at 0x3A
  // (where andes reads the lower limit), then the scan range as f64 at 0x42 / 0x4A
  Bytes hx(94, 0);
  hx[0x3C] = 0x0f;
  putF64(hx, 0x42, 100.0);
  putF64(hx, 0x4A, 2000.0);
  const auto w = SciexWiffDecoder::parseExperimentScanWindow(hx);
  TEST_TRUE(w.has_value())
  TEST_EQUAL(w.value_or(std::make_pair(0.0, 0.0)).first, 100.0)
  TEST_EQUAL(w.value_or(std::make_pair(0.0, 0.0)).second, 2000.0)
  // the smallest stream holding both values
  TEST_TRUE(SciexWiffDecoder::parseExperimentScanWindow(Bytes(hx.begin(), hx.begin() + 0x52)).has_value())
  TEST_FALSE(SciexWiffDecoder::parseExperimentScanWindow(Bytes(hx.begin(), hx.begin() + 0x51)).has_value())
  // implausible values give no window
  putF64(hx, 0x4A, 20000.0);
  TEST_FALSE(SciexWiffDecoder::parseExperimentScanWindow(hx).has_value())
  putF64(hx, 0x4A, 100.0); // hi == lo
  TEST_FALSE(SciexWiffDecoder::parseExperimentScanWindow(hx).has_value())
  putF64(hx, 0x4A, 2000.0);
  putF64(hx, 0x42, 3.18e-313); // denormal lower limit (the value andes reports)
  TEST_FALSE(SciexWiffDecoder::parseExperimentScanWindow(hx).has_value())
  putF64(hx, 0x42, std::nan(""));
  TEST_FALSE(SciexWiffDecoder::parseExperimentScanWindow(hx).has_value())
  TEST_FALSE(SciexWiffDecoder::parseExperimentScanWindow(Bytes(0x51, 0)).has_value())

  // ExperimentHeader: the scan type follows the length-prefixed experiment name and ff ff (0x7A for the default
  // name); the last u32 (0xB0) is the number of mass ranges
  Bytes eh = experimentHeader(SciexWiffDecoder::SCAN_TYPE_TOF_PRODUCT_ION, 2);
  TEST_EQUAL(SciexWiffDecoder::parseExperimentScanType(eh).value_or(0), 9)
  putU32(eh, EXPERIMENT_MASS_RANGES_POS, 33);
  TEST_EQUAL(SciexWiffDecoder::parseExperimentScanType(eh).value_or(0), 9)
  putU32(eh, EXPERIMENT_SCAN_TYPE_POS, 4);
  TEST_EQUAL(SciexWiffDecoder::parseExperimentScanType(eh).value_or(0), 4)
  // the smallest header holding the scan type
  TEST_EQUAL(SciexWiffDecoder::parseExperimentScanType(Bytes(eh.begin(), eh.begin() + 0x7E)).value_or(0), 4)
  TEST_FALSE(SciexWiffDecoder::parseExperimentScanType(Bytes(eh.begin(), eh.begin() + 0x7D)).has_value())
  TEST_FALSE(SciexWiffDecoder::parseExperimentScanType(Bytes(0x5B, 0)).has_value())
  // a longer experiment name moves the scan type
  Bytes named(eh.begin(), eh.begin() + 0x78);
  putU16(named, 0x5A, 32);
  named.insert(named.end(), {'s', 0, '2', 0, 0xff, 0xff});
  appendU32(named, SciexWiffDecoder::SCAN_TYPE_TOF_MS);
  TEST_EQUAL(SciexWiffDecoder::parseExperimentScanType(named).value_or(0), 8)
  // no ff ff after the name: not this layout
  Bytes zeros(180, 0);
  TEST_FALSE(SciexWiffDecoder::parseExperimentScanType(zeros).has_value())
  putU32(zeros, 0xB0, 2); // andes' MS level 2
  TEST_FALSE(SciexWiffDecoder::parseExperimentScanType(zeros).has_value())
}
END_SECTION

// ------------------------------------------------------------------------------------------------
// andes scan.rs unit tests
// ------------------------------------------------------------------------------------------------

START_SECTION([EXTRA] SciexWiffDecoder::decodeScanBlock: decodes symmetric intensity and gap opcodes)
{
  Bytes blk;
  appendU32(blk, 1073272);
  append(blk, {0x00});
  append(blk, {0x7d, 0x3a, 0x06});
  append(blk, {0xfd, 0x0d, 0x09});
  append(blk, {0x7d, 0x8e, 0x0f});
  append(blk, {0x82});
  append(blk, {0x7c, 0xc8});
  append(blk, {0xff, 0xff, 0xff, 0xff});
  const auto pts = SciexWiffDecoder::decodeScanBlock(blk);
  const std::vector<SciexWiffDecoder::RawTofPoint> expected = {
    {1073272 + 4, 0x063a}, {1073272 + 4 * (1 + 2317 + 1), 3982}, {1073272 + 4 * (1 + 1 + 2317 + 1 + 2), 200}};
  TEST_EQUAL(pts.size(), 3)
  TEST_TRUE(pts == expected)
  std::vector<SciexWiffDecoder::RawTofPoint> reused = {{1, 1}};
  TEST_TRUE(SciexWiffDecoder::decodeScanBlock(blk, reused) == SciexWiffDecoder::ScanBlockEnd::PADDING)
  TEST_TRUE(reused == expected)
}
END_SECTION

START_SECTION([EXTRA] SciexWiffDecoder::decodeScanBlock: a four-byte intensity token does not shift later bins)
{
  Bytes blk;
  appendU32(blk, 1000000);
  append(blk, {0x7e, 0xa0, 0x86, 0x01, 0x00});
  append(blk, {0x7d, 0x10, 0x27});
  append(blk, {0x85});
  append(blk, {0xfe, 0x03, 0x00, 0x00, 0x00});
  append(blk, {0x05});
  append(blk, {0xff, 0xff, 0xff, 0xff});
  const auto pts = SciexWiffDecoder::decodeScanBlock(blk);
  const std::vector<SciexWiffDecoder::RawTofPoint> expected = {
    {1000000, 100000}, {1000000 + 4, 10000}, {1000000 + 4 * (2 + 5 + 3), 5}};
  TEST_EQUAL(pts.size(), 3)
  TEST_TRUE(pts == expected)
}
END_SECTION

START_SECTION([EXTRA] SciexWiffDecoder::decodeScanBlock: a truncated wide token stops decoding)
{
  Bytes blk;
  appendU32(blk, 1000000);
  append(blk, {0x07, 0x7e, 0x01, 0x02});
  const auto pts = SciexWiffDecoder::decodeScanBlock(blk);
  TEST_EQUAL(pts.size(), 1)
  TEST_TRUE(pts == (std::vector<SciexWiffDecoder::RawTofPoint>{{1000000, 7}}))
  // ... and reports the block as incomplete (SciexWiffFile refuses such a scan; andes keeps the partial samples)
  std::vector<SciexWiffDecoder::RawTofPoint> out;
  TEST_TRUE(SciexWiffDecoder::decodeScanBlock(blk, out) == SciexWiffDecoder::ScanBlockEnd::TRUNCATED_TOKEN)
  TEST_TRUE(out == pts)
  // the same for a wide gap token (0xfd: 2-byte value, 1 present)
  Bytes gap;
  appendU32(gap, 1000000);
  append(gap, {0x07, 0xfd, 0x01});
  TEST_TRUE(SciexWiffDecoder::decodeScanBlock(gap, out) == SciexWiffDecoder::ScanBlockEnd::TRUNCATED_TOKEN)
  TEST_EQUAL(out.size(), 1)
  // 1 to 4 trailing 0xFF bytes are the padding that ends a block, not a truncated gap token: the block is complete
  for (std::size_t n_ff = 1; n_ff <= SciexWiffDecoder::MAX_SCAN_BLOCK_PADDING_BYTES; ++n_ff)
  {
    Bytes padded;
    appendU32(padded, 1000000);
    append(padded, {0x07, 0x08});
    padded.insert(padded.end(), n_ff, 0xff);
    TEST_TRUE(SciexWiffDecoder::decodeScanBlock(padded, out) == SciexWiffDecoder::ScanBlockEnd::PADDING)
    TEST_TRUE(out == (std::vector<SciexWiffDecoder::RawTofPoint>{{1000000, 7}, {1000004, 8}}))
  }
  // ... but 5 to 8 are a truncated gap token
  for (std::size_t n_ff = SciexWiffDecoder::MAX_SCAN_BLOCK_PADDING_BYTES + 1; n_ff <= 8; ++n_ff)
  {
    Bytes cut;
    appendU32(cut, 1000000);
    append(cut, {0x07, 0x08});
    cut.insert(cut.end(), n_ff, 0xff);
    TEST_TRUE(SciexWiffDecoder::decodeScanBlock(cut, out) == SciexWiffDecoder::ScanBlockEnd::TRUNCATED_TOKEN)
  }
  // a block without end marker that ends after a complete token
  Bytes no_marker;
  appendU32(no_marker, 1000000);
  append(no_marker, {0x07, 0x7d, 0x10, 0x27});
  TEST_TRUE(SciexWiffDecoder::decodeScanBlock(no_marker, out) == SciexWiffDecoder::ScanBlockEnd::END_OF_BLOCK)
  TEST_TRUE(out == (std::vector<SciexWiffDecoder::RawTofPoint>{{1000000, 7}, {1000004, 10000}}))
  // a block shorter than its base tick gives nothing and is incomplete
  TEST_EQUAL(SciexWiffDecoder::decodeScanBlock(Bytes{0x01, 0x02, 0x03}).size(), 0)
  TEST_TRUE(SciexWiffDecoder::decodeScanBlock(Bytes{0x01, 0x02, 0x03}, out) == SciexWiffDecoder::ScanBlockEnd::TRUNCATED_TOKEN)
  // a block of just its base tick is complete and empty
  TEST_TRUE(SciexWiffDecoder::decodeScanBlock(Bytes{0x01, 0x02, 0x03, 0x04}, out) == SciexWiffDecoder::ScanBlockEnd::END_OF_BLOCK)
  TEST_EQUAL(out.size(), 0)
}
END_SECTION

START_SECTION([EXTRA] SciexWiffDecoder::decodeScanBlock: ff ff ff ff inside a block is a gap token and not an end marker)
{
  // not as andes, which stops at ff ff ff ff anywhere: the block ends only at its padding
  Bytes blk;
  appendU32(blk, 1000000);
  append(blk, {0x07});
  append(blk, {0xff, 0xff, 0xff, 0xff, 0x00, 0x00, 0x00, 0x00, 0x00}); // gap of 0xffffff steps
  append(blk, {0x08});
  append(blk, {0xff, 0xff});
  std::vector<SciexWiffDecoder::RawTofPoint> out;
  TEST_TRUE(SciexWiffDecoder::decodeScanBlock(blk, out) == SciexWiffDecoder::ScanBlockEnd::PADDING)
  TEST_TRUE(out == (std::vector<SciexWiffDecoder::RawTofPoint>{{1000000, 7}, {1000000 + 4 * (1 + 0xffffff), 8}}))
}
END_SECTION

START_SECTION([EXTRA] SciexWiffDecoder::decodeScanBlock: a block whose ticks reach the uint32 limit stops decoding and centroids)
{
  Bytes blk;
  appendU32(blk, 0xFFFFFFF0u);
  append(blk, {0x10, 0x20, 0x30, 0x20, 0x10, 0x05});
  append(blk, {0xff, 0xff, 0xff, 0xff});
  const auto pts = SciexWiffDecoder::decodeScanBlock(blk);
  std::vector<SciexWiffDecoder::RawTofPoint> out;
  TEST_TRUE(SciexWiffDecoder::decodeScanBlock(blk, out) == SciexWiffDecoder::ScanBlockEnd::TICK_LIMIT)
  std::vector<std::uint32_t> ticks;
  for (const auto& p : pts) ticks.push_back(p.tick);
  TEST_TRUE(ticks == (std::vector<std::uint32_t>{0xFFFFFFF0u, 0xFFFFFFF4u, 0xFFFFFFF8u, 0xFFFFFFFCu}))
  TEST_TRUE(std::is_sorted(ticks.begin(), ticks.end()) && std::adjacent_find(ticks.begin(), ticks.end()) == ticks.end())
  const auto centroids = SciexWiffDecoder::centroidTofPoints(pts, testCal());
  bool all_ok = true;
  for (const auto& [mz, inten] : centroids) all_ok = all_ok && std::isfinite(mz) && inten > 0.0f;
  TEST_TRUE(all_ok)
}
END_SECTION

START_SECTION([EXTRA] SciexWiffDecoder::decodeScanBlock: a wide gap beyond the tick range stops decoding)
{
  Bytes blk;
  appendU32(blk, 1000000);
  append(blk, {0x07, 0x08});
  append(blk, {0xff, 0x00, 0x00, 0x00, 0x00, 0x01, 0x00, 0x00, 0x00});
  append(blk, {0x09});
  append(blk, {0xff, 0xff, 0xff, 0xff});
  const auto pts = SciexWiffDecoder::decodeScanBlock(blk);
  TEST_EQUAL(pts.size(), 2)
  TEST_TRUE(pts == (std::vector<SciexWiffDecoder::RawTofPoint>{{1000000, 7}, {1000004, 8}}))
}
END_SECTION

START_SECTION([EXTRA] SciexWiffDecoder::centroidTofPoints: a falling tick starts a new cluster)
{
  std::vector<SciexWiffDecoder::RawTofPoint> pts;
  for (std::uint32_t tick : {1201764u, 1201768u, 1201772u, 1201760u, 1201764u}) pts.push_back({tick, 1000});
  TEST_EQUAL(SciexWiffDecoder::centroidTofPoints(pts, testCal()).size(), 2)
}
END_SECTION

START_SECTION([EXTRA] SciexWiffDecoder::centroidTofPoints: a cluster longer than the grid limit is split and every peak centroided)
{
  const auto cal = testCal();
  const std::uint32_t n_steps = 20000;
  const std::uint32_t peak_every_steps = 50;
  const std::uint32_t shape[7] = {10, 100, 400, 1000, 400, 100, 10};
  const std::uint32_t x0 = 1000000;
  std::vector<SciexWiffDecoder::RawTofPoint> pts;
  for (std::uint32_t s = 0; s < n_steps; ++s)
  {
    const long long k = static_cast<long long>(s % peak_every_steps) - static_cast<long long>(peak_every_steps / 2) + 3;
    const std::uint32_t count = (k >= 0 && k < 7) ? shape[k] : 1;
    pts.push_back({x0 + SciexWiffDecoder::TICKS_PER_STEP * s, count});
  }
  TEST_TRUE(SciexWiffDecoder::spanSteps(pts.front().tick, pts.back().tick) > SciexWiffDecoder::MAX_CLUSTER_STEPS)
  const auto centroids = SciexWiffDecoder::centroidTofPoints(pts, cal);
  TEST_EQUAL(centroids.size(), n_steps / peak_every_steps)
  std::size_t n_off = 0;
  for (std::size_t k = 0; k < centroids.size() && k < n_steps / peak_every_steps; ++k)
  {
    const std::uint32_t step = static_cast<std::uint32_t>(k) * peak_every_steps + peak_every_steps / 2;
    const double want = cal.mz(static_cast<double>(x0 + SciexWiffDecoder::TICKS_PER_STEP * step));
    if (std::fabs(centroids[k].first - want) >= 1e-6) ++n_off;
  }
  TEST_EQUAL(n_off, 0)
}
END_SECTION

START_SECTION([EXTRA] SciexWiffDecoder::centroidTofPoints: single noise points are filtered and peaks centroided)
{
  const std::vector<SciexWiffDecoder::RawTofPoint> pts = {
    {1070000, 15}, {1201764, 1000}, {1201768, 3000}, {1201772, 4300}, {1201776, 3000}, {1201780, 1000}};
  const auto centroids = SciexWiffDecoder::centroidTofPoints(pts, testCal());
  TEST_EQUAL(centroids.size(), 1)
  ABORT_IF(centroids.size() != 1)
  TEST_TRUE(std::fabs(centroids[0].first - 445.1238) < 0.01)
  TEST_TRUE(centroids[0].second > 10.0f)
}
END_SECTION

START_SECTION([EXTRA] SciexWiffDecoder::centroidTofPoints: empty input and two-point clusters (direct TOF calibration and centroid sanity))
{
  const SciexWiffDecoder::TofCalibration cal{0.000701886, -14.661869, 0.025};
  TEST_EQUAL(SciexWiffDecoder::centroidTofPoints({}, cal).size(), 0)
  TEST_EQUAL(SciexWiffDecoder::centroidTofPoints({{1201768, 100}}, cal).size(), 0)
  // two samples: intensity-weighted tick, trapezoid area times the m/z width of a step
  const auto two = SciexWiffDecoder::centroidTofPoints({{1201768, 100}, {1201772, 300}}, cal);
  TEST_EQUAL(two.size(), 1)
  if (two.size() == 1)
  {
    const double mz = cal.mz((1201768.0 * 100 + 1201772.0 * 300) / 400.0);
    TOLERANCE_ABSOLUTE(1e-9)
    TEST_REAL_SIMILAR(two[0].first, mz)
    TOLERANCE_ABSOLUTE(1e-4)
    TEST_REAL_SIMILAR(two[0].second, 0.5 * 400.0 * 1.0 * cal.dmPerStep(mz))
  }
}
END_SECTION

// ------------------------------------------------------------------------------------------------
// andes reader.rs unit test and tests/sciex_wiff.rs integration tests, plus the OpenMS API
// ------------------------------------------------------------------------------------------------

START_SECTION(static std::string scanFilePath(const std::string& wiff_path))
{
  TEST_EQUAL(SciexWiffFile::scanFilePath("/data/hela.m04.wiff"), "/data/hela.m04.wiff.scan")
}
END_SECTION

START_SECTION((void load(const std::string& wiff_path, MSExperiment& exp)))
{
  // andes reads_synthetic_swath_wiff_pair_and_links_ms1: CFB v3 and v4 containers
  for (unsigned version : {3u, 4u})
  {
    TempDir tmp;
    const std::string wiff = writeSyntheticWiffPair(tmp.getPath(), version);
    SciexWiffFile f;
    MSExperiment exp;
    exp.addSpectrum(MSSpectrum()); // replaced
    f.load(wiff, exp);
    checkSyntheticRun(exp);
    TEST_EQUAL(exp.getSourceFiles().empty() ? std::string() : exp.getSourceFiles()[0].getPathToFile(), File::path(wiff))
  }

  // missing files
  TempDir tmp;
  SciexWiffFile f;
  MSExperiment exp;
  TEST_EXCEPTION(Exception::FileNotFound, f.load(tmp.getPath() + "/missing.wiff", exp))
  const std::string no_scan_dir = tmp.getPath() + "/no_scan";
  File::makeDir(no_scan_dir);
  const std::string wiff_without_scan = writeSyntheticWiffPair(no_scan_dir, 3, false);
  TEST_EXCEPTION(Exception::FileNotFound, f.load(wiff_without_scan, exp))

  // not a compound file
  const std::string not_cfb = tmp.getPath() + "/not_cfb.wiff";
  {
    std::ofstream os(not_cfb, std::ios::binary);
    os << "this is not a compound file, just some text that is long enough to hold a header ...";
  }
  TEST_EXCEPTION(Exception::ParseError, f.load(not_cfb, exp))
}
END_SECTION

START_SECTION([EXTRA] load(): unsupported and malformed runs)
{
  TempDir tmp;
  SciexWiffFile f;
  MSExperiment exp;

  // a data-dependent run (MS2 experiment without SWATH window) is refused with the andes message
  const std::string dda = tmp.getPath() + "/dda.wiff";
  writeCompoundFile(dda, streamsWithoutSwathMethod());
  {
    std::ofstream os(SciexWiffFile::scanFilePath(dda), std::ios::binary);
    os << std::string(100, '\0');
  }
  std::string e = parseErrorOf([&] { f.load(dda, exp); });
  TEST_TRUE(contains(e, "experiment 2 is an MS2 experiment without a SWATH isolation window"))
  TEST_TRUE(contains(e, "SWATH (DIA) acquisitions only"))
  TEST_TRUE(contains(e, dda))

  // Idx records that do not match the .wiff.scan file
  const std::string short_dir = tmp.getPath() + "/short";
  File::makeDir(short_dir);
  const std::string wiff = writeSyntheticWiffPair(short_dir);
  const std::string scan_path = SciexWiffFile::scanFilePath(wiff);
  auto readScan = [&scan_path]()
  {
    std::ifstream is(scan_path, std::ios::binary);
    return std::string((std::istreambuf_iterator<char>(is)), std::istreambuf_iterator<char>());
  };
  auto writeScan = [&scan_path](const std::string& bytes)
  {
    std::ofstream os(scan_path, std::ios::binary | std::ios::trunc);
    os << bytes;
  };
  const std::string good = readScan();
  // 44-byte header, 24-byte MS1 block, 20-byte MS2 block (marker, base tick, three 3-byte tokens, 3 bytes padding)
  TEST_EQUAL(good.size(), 44 + 24 + 20)
  ABORT_IF(good.size() != 44 + 24 + 20)
  writeScan(good.substr(0, 60)); // header plus a part of the first block
  e = parseErrorOf([&] { f.load(wiff, exp); });
  TEST_TRUE(contains(e, "scan 1 ends at byte") && contains(e, "60-byte .wiff.scan file"))

  // the last block may not be cut short (andes reads it up to the end of the file)
  writeScan(good.substr(0, good.size() - 3));
  e = parseErrorOf([&] { f.load(wiff, exp); });
  TEST_TRUE(contains(e, "scan 2 ends at byte 88, past the end of the 85-byte .wiff.scan file"))

  // a block that does not start with its ff ff ff ff marker: the scan index does not match the file
  std::string bytes = good;
  bytes[44 + 24 + 2] = '\x00';
  writeScan(bytes);
  const int depth = ProgressDepth::get();
  e = parseErrorOf([&] { f.load(wiff, exp); });
  TEST_TRUE(contains(e, "read .wiff.scan block 2: the 20-byte block at byte 68 does not start with the ff ff ff ff block marker"))
  // the progress display of the failed load is ended
  TEST_EQUAL(ProgressDepth::get(), depth)
  // ... which a metadata-only load does not read
  {
    SciexWiffFile meta_only;
    meta_only.setMetadataOnly(true);
    TEST_EQUAL(parseErrorOf([&] { meta_only.load(wiff, exp); }), "<no ParseError>")
  }

  // a block that ends inside a token is refused, not emitted as a partial spectrum: the first padding byte of the MS2
  // block becomes a 4-byte intensity token whose value is cut off
  bytes = good;
  bytes[44 + 24 + 17] = '\x7e';
  writeScan(bytes);
  e = parseErrorOf([&] { f.load(wiff, exp); });
  TEST_TRUE(contains(e, "read .wiff.scan block 2: the 20-byte block at byte 68 ends inside a token; the scan block is incomplete"))

  // a block whose ticks pass the uint32 range is refused: a wide gap (0xfe, 4-byte value 0xffffffff) instead of the
  // first token of the MS2 block
  bytes = good;
  const char wide_gap[] = {'\xfe', '\xff', '\xff', '\xff', '\xff'};
  bytes.replace(44 + 24 + 8, 5, wide_gap, 5);
  writeScan(bytes);
  e = parseErrorOf([&] { f.load(wiff, exp); });
  TEST_TRUE(contains(e, "read .wiff.scan block 2") && contains(e, "past the uint32 tick range; the scan block is corrupt"))

  // the intact file still loads
  writeScan(good);
  f.load(wiff, exp);
  checkSyntheticRun(exp);
}
END_SECTION

START_SECTION([EXTRA] load() and transform(): multi-sample and multi-period runs are refused instead of truncated)
{
  TempDir tmp;
  SciexWiffFile f;
  auto loadError = [&f](const std::string& wiff)
  {
    MSExperiment exp;
    return parseErrorOf([&] { f.load(wiff, exp); });
  };
  auto transformError = [&f](const std::string& wiff)
  {
    MSDataStoringConsumer consumer;
    return parseErrorOf([&] { f.transform(wiff, &consumer); });
  };

  // a valid Sample1 followed by a Sample2 with its own Idx, method and scan blocks
  const std::string two_dir = tmp.getPath() + "/two_samples";
  File::makeDir(two_dir);
  WiffPairOptions opt;
  opt.add_sample2 = true;
  const std::string two = writeSyntheticWiffPair(two_dir, opt);
  for (const std::string& e : {loadError(two), transformError(two)})
  {
    TEST_TRUE(contains(e, two))
    TEST_TRUE(contains(e, "the .wiff file holds 2 samples (Sample1, Sample2); this reader supports single-sample SCIEX .wiff files only"))
    TEST_TRUE(contains(e, "Convert it to mzML with msconvert first"))
  }

  // a second period of the mass spectrometer method
  const std::string period_dir = tmp.getPath() + "/two_periods";
  File::makeDir(period_dir);
  opt = WiffPairOptions();
  opt.add_period1 = true;
  const std::string periods = writeSyntheticWiffPair(period_dir, opt);
  for (const std::string& e : {loadError(periods), transformError(periods)})
  {
    TEST_TRUE(contains(e, periods))
    TEST_TRUE(contains(e, "the acquisition method holds 2 periods (Period0, Period1); multi-period acquisitions are not supported"))
  }

  // scan data after the last indexed block (e.g. a further sample whose index is missing)
  const std::string tail_dir = tmp.getPath() + "/tail";
  File::makeDir(tail_dir);
  opt = WiffPairOptions();
  opt.trailing_scan_bytes = 64;
  const std::string tail = writeSyntheticWiffPair(tail_dir, opt);
  for (const std::string& e : {loadError(tail), transformError(tail)})
  {
    TEST_TRUE(contains(e, SciexWiffFile::scanFilePath(tail)))
    TEST_TRUE(contains(e, "holds 64 bytes after the end of its last indexed scan (scan 2,"))
  }
  // ... even a single byte
  opt.trailing_scan_bytes = 1;
  const std::string one = writeSyntheticWiffPair(tail_dir, opt);
  TEST_TRUE(contains(loadError(one), "holds 1 bytes after the end of its last indexed scan (scan 2,"))
}
END_SECTION

START_SECTION([EXTRA] load(): further device methods and sample tables of a single-sample run are accepted)
{
  // the storages of the real single-sample run of PXD030304 besides those that are read
  TempDir tmp;
  WiffPairOptions opt;
  const Bytes data(16, 0);
  for (const char* p : {"/SampleSubtree/DabsInfo", "/SampleSubtree/SampleIdxTable", "/SampleSubtree/SampleTable",
                        "/SampleSubtree/Sample1/SampleDABE/DATA", "/SampleSubtree/Sample1/Devices/Device_0/DevData",
                        "/MethodSubtree/Method1/MethodHeader", "/MethodSubtree/Method1/GLPTables",
                        "/MethodSubtree/Method1/DeviceMethod0/MSConfigInfo", "/MethodSubtree/Method1/DeviceMethod0/Period0/PeriodStreamEx",
                        "/MethodSubtree/Method1/DeviceMethod1/VendorAppMethod", "/MethodSubtree/Method1/DeviceMethod4/VendorAppMethod",
                        "/MethodSubtree/Method1/DeviceMethod5/ADCChannel0", "/MethodSubtree/Method1/DeviceMethod6/ADCMethod"})
  {
    opt.extra_streams.emplace_back(p, data);
  }
  const std::string wiff = writeSyntheticWiffPair(tmp.getPath(), opt);
  SciexWiffFile f;
  MSExperiment exp;
  f.load(wiff, exp);
  checkSyntheticRun(exp);
  MSDataStoringConsumer consumer;
  f.transform(wiff, &consumer);
  checkSyntheticRun(consumer.getData());
}
END_SECTION

START_SECTION([EXTRA] load(): a run without TDCInfo uses the default TDC bin)
{
  TempDir tmp;
  const std::string wiff = writeSyntheticWiffPair(tmp.getPath());
  // rewrite the .wiff without its TDCInfo stream (the fixture's bin equals the default, so the spectra do not change)
  CompoundFileReader cfb(wiff);
  Streams streams;
  for (const std::string& s : cfb.listStreams())
  {
    if (!s.ends_with("TDCInfo")) streams.emplace_back(s, cfb.readStream(s));
  }
  const std::string no_tdc_dir = tmp.getPath() + "/no_tdc";
  File::makeDir(no_tdc_dir);
  const std::string no_tdc = no_tdc_dir + "/synthetic.wiff";
  writeCompoundFile(no_tdc, streams);
  File::copy(SciexWiffFile::scanFilePath(wiff), SciexWiffFile::scanFilePath(no_tdc));
  SciexWiffFile f;
  MSExperiment exp;
  f.load(no_tdc, exp); // logs a warning
  checkSyntheticRun(exp);
}
END_SECTION

START_SECTION((void transform(const std::string& wiff_path, Interfaces::IMSDataConsumer* consumer)))
{
  TempDir tmp;
  const std::string wiff = writeSyntheticWiffPair(tmp.getPath());
  SciexWiffFile f;
  MSDataStoringConsumer consumer;
  f.transform(wiff, &consumer);
  MSExperiment exp = consumer.getData();
  checkSyntheticRun(exp);
  TEST_EXCEPTION(Exception::NullPointer, f.transform(wiff, nullptr))
}
END_SECTION

START_SECTION((void setMetadataOnly(bool metadata_only)))
{
  SciexWiffFile f;
  TEST_EQUAL(f.getMetadataOnly(), false)
  f.setMetadataOnly(true);
  TEST_EQUAL(f.getMetadataOnly(), true)
  f.setMetadataOnly(false);
  TEST_EQUAL(f.getMetadataOnly(), false)
}
END_SECTION

START_SECTION((bool getMetadataOnly() const))
{
  // metadata-only load() and transform(): the spectra and metadata of a normal load, without peaks
  TempDir tmp;
  const std::string wiff = writeSyntheticWiffPair(tmp.getPath());
  SciexWiffFile full;
  MSExperiment ref;
  full.load(wiff, ref);
  checkSyntheticRun(ref);

  SciexWiffFile f;
  f.setMetadataOnly(true);
  TEST_EQUAL(f.getMetadataOnly(), true)
  MSExperiment exp;
  f.load(wiff, exp);
  checkSyntheticRun(exp, false);
  MSDataStoringConsumer consumer;
  f.transform(wiff, &consumer);
  const MSExperiment streamed = consumer.getData();
  checkSyntheticRun(streamed, false);
  for (const MSExperiment* e : {static_cast<const MSExperiment*>(&exp), &streamed})
  {
    TEST_EQUAL(e->size(), ref.size())
    if (e->size() != ref.size()) continue;
    for (Size i = 0; i < ref.size(); ++i)
    {
      const MSSpectrum& s = (*e)[i];
      TEST_EQUAL(s.size(), 0)
      TEST_EQUAL(s.getRT(), ref[i].getRT())
      TEST_EQUAL(s.getMSLevel(), ref[i].getMSLevel())
      TEST_EQUAL(s.getNativeID(), ref[i].getNativeID())
      TEST_TRUE(s.getPrecursors() == ref[i].getPrecursors())
      TEST_TRUE(s.getInstrumentSettings() == ref[i].getInstrumentSettings())
      TEST_EQUAL(double(s.getMetaValue("total ion current")), double(ref[i].getMetaValue("total ion current")))
    }
  }

  // the .wiff.scan file must still exist, and its layout is still checked
  const std::string no_scan_dir = tmp.getPath() + "/no_scan";
  File::makeDir(no_scan_dir);
  TEST_EXCEPTION(Exception::FileNotFound, f.load(writeSyntheticWiffPair(no_scan_dir, 3, false), exp))
  const std::string short_dir = tmp.getPath() + "/short_scan";
  File::makeDir(short_dir);
  const std::string short_wiff = writeSyntheticWiffPair(short_dir);
  {
    // truncate the .wiff.scan file to its header: both scan blocks then start past its end
    std::ofstream os(SciexWiffFile::scanFilePath(short_wiff), std::ios::binary | std::ios::trunc);
    const std::string header(44, '\0');
    os.write(header.data(), static_cast<std::streamsize>(header.size()));
  }
  TEST_EXCEPTION(Exception::ParseError, f.load(short_wiff, exp))
  TEST_EXCEPTION(Exception::ParseError, f.transform(short_wiff, &consumer))
}
END_SECTION

START_SECTION(static bool isWiff(const std::string& path) noexcept)
{
  TempDir tmp;
  const std::string wiff = writeSyntheticWiffPair(tmp.getPath());
  TEST_TRUE(SciexWiffFile::isWiff(wiff))
  // extension is case-insensitive
  const std::string upper = tmp.getPath() + "/UPPER.WIFF";
  File::copy(wiff, upper);
  TEST_TRUE(SciexWiffFile::isWiff(upper))
  // wrong extension, missing file, no CFB signature, the .wiff.scan file itself
  const std::string other_ext = tmp.getPath() + "/synthetic.cfb";
  File::copy(wiff, other_ext);
  TEST_FALSE(SciexWiffFile::isWiff(other_ext))
  TEST_FALSE(SciexWiffFile::isWiff(tmp.getPath() + "/missing.wiff"))
  TEST_FALSE(SciexWiffFile::isWiff(SciexWiffFile::scanFilePath(wiff)))
  const std::string text = tmp.getPath() + "/text.wiff";
  {
    std::ofstream os(text);
    os << "not a compound file";
  }
  TEST_FALSE(SciexWiffFile::isWiff(text))
  TEST_FALSE(SciexWiffFile::isWiff(""))
  TEST_FALSE(SciexWiffFile::isWiff(".wiff"))
}
END_SECTION

// ------------------------------------------------------------------------------------------------
// A real run, on its own (configure with SCIEX_WIFF_TEST_DATA=<run>.wiff, its .wiff.scan next to it): sanity
// checks of the spectra, as the pyOpenMS tests do. Comparing it to a conversion needs SCIEX_WIFF_MZML_TEST_DATA too.
// ------------------------------------------------------------------------------------------------

#ifdef SCIEX_WIFF_TEST_DATA
START_SECTION([EXTRA] load(): a real SWATH run)
{
  TEST_TRUE(SciexWiffFile::isWiff(SCIEX_WIFF_TEST_DATA))
  MSExperiment exp;
  SciexWiffFile().load(SCIEX_WIFF_TEST_DATA, exp);
  TEST_FALSE(exp.empty())
  TEST_EQUAL(exp.getSourceFiles().size(), 1)
  TEST_EQUAL(exp.getSourceFiles().empty() ? std::string() : exp.getSourceFiles()[0].getNativeIDTypeAccession(), "MS:1000770")

  std::size_t ms1 = 0, ms2 = 0, other_level = 0, not_centroid = 0, ms2_without_precursor = 0, bad_id = 0;
  std::size_t rt_decreasing = 0, rt_not_finite = 0, id_not_increasing = 0;
  double last_rt = -1.0;
  Int last_scan = -1;
  for (const MSSpectrum& s : exp)
  {
    if (s.getMSLevel() == 1) ++ms1;
    else if (s.getMSLevel() == 2) ++ms2;
    else ++other_level;
    not_centroid += s.getType() != SpectrumSettings::SpectrumType::CENTROID;
    if (s.getMSLevel() == 2)
    {
      ms2_without_precursor += s.getPrecursors().empty() || s.getPrecursors()[0].getIsolationWindowLowerOffset()
                                 + s.getPrecursors()[0].getIsolationWindowUpperOffset() <= 0.0;
    }
    // "sample=1 period=1 cycle=<c> experiment=<e>", which the WIFF native ID parser turns into c * 1000 + e
    const Int scan = s.getNativeID().starts_with("sample=1 period=1 cycle=")
                       ? SpectrumNativeIDParser::extractScanNumber(s.getNativeID(), "MS:1000770")
                       : -1;
    bad_id += scan <= 0;
    id_not_increasing += scan <= last_scan;
    last_scan = scan;
    rt_not_finite += !std::isfinite(s.getRT());
    rt_decreasing += !(s.getRT() >= last_rt); // also counts a NaN RT
    if (std::isfinite(s.getRT())) last_rt = s.getRT();
  }
  TEST_TRUE(ms1 > 0)
  TEST_TRUE(ms2 > 0) // SWATH MS2
  TEST_EQUAL(other_level, 0)
  TEST_EQUAL(not_centroid, 0)
  TEST_EQUAL(ms2_without_precursor, 0)
  TEST_EQUAL(bad_id, 0)
  TEST_EQUAL(id_not_increasing, 0)
  TEST_EQUAL(rt_not_finite, 0)
  TEST_EQUAL(rt_decreasing, 0)
  std::cerr << "real run: " << exp.size() << " spectra, " << ms1 << " MS1, " << ms2 << " MS2" << std::endl;
}
END_SECTION
#endif // SCIEX_WIFF_TEST_DATA

// ------------------------------------------------------------------------------------------------
// andes sciex_matches_reference_mzml_when_env_provided: a real run against its SCIEX-converted mzML
// (e.g. PXD030304 run 190115_9131_004HL_007L9). Configure with SCIEX_WIFF_TEST_DATA=<run>.wiff and
// SCIEX_WIFF_MZML_TEST_DATA=<run>.mzML (centroided, as written by the SCIEX converter / msconvert).
// ------------------------------------------------------------------------------------------------

#if defined(SCIEX_WIFF_TEST_DATA) && defined(SCIEX_WIFF_MZML_TEST_DATA)
START_SECTION([EXTRA] load(): matches the reference mzML)
{
  // Lowest Pearson correlation of log intensities between matched native and converted-mzML peaks. The native reader
  // reports each peak's trapezoid profile area and the SCIEX converter writes its own centroid intensity, so the two
  // are not expected to agree exactly: on PXD030304 run 190115_9131_004HL_007L9 the whole-run value is 0.911, with
  // 99.5 % of the reference peaks having a native peak within 40 ppm and a median error of 0.09 ppm.
  const double MIN_LOG_INTENSITY_R = 0.90;

  MSExperiment native, reference;
  SciexWiffFile().load(SCIEX_WIFF_TEST_DATA, native);
  MzMLFile().load(SCIEX_WIFF_MZML_TEST_DATA, reference);
  TEST_FALSE(native.empty())

  auto cycleOf = [](const std::string& id) -> int
  {
    const std::size_t pos = id.find("cycle=");
    return pos == std::string::npos ? -1 : std::atoi(id.c_str() + pos + 6);
  };
  std::map<std::string, const MSSpectrum*> native_by_id;
  int last_cycle = -1;
  std::size_t native_ms1 = 0, reference_ms1 = 0;
  for (const MSSpectrum& s : native)
  {
    native_by_id[s.getNativeID()] = &s;
    last_cycle = std::max(last_cycle, cycleOf(s.getNativeID()));
    native_ms1 += s.getMSLevel() == 1;
  }
  std::set<std::string> reference_ids;
  std::size_t missing = 0;
  for (const MSSpectrum& s : reference)
  {
    reference_ids.insert(s.getNativeID());
    missing += native_by_id.count(s.getNativeID()) == 0;
    reference_ms1 += s.getMSLevel() == 1;
  }
  // every reference spectrum is read natively; the native-only ones are in the final, incomplete cycle
  TEST_EQUAL(missing, 0)
  std::size_t extra_outside_last_cycle = 0, extra = 0;
  for (const MSSpectrum& s : native)
  {
    if (reference_ids.count(s.getNativeID()) == 0)
    {
      ++extra;
      extra_outside_last_cycle += cycleOf(s.getNativeID()) != last_cycle;
    }
  }
  TEST_EQUAL(extra_outside_last_cycle, 0)
  TEST_TRUE(native_ms1 > 0)
  TEST_TRUE(native_ms1 >= reference_ms1 && native_ms1 - reference_ms1 <= 1)
  std::cerr << "spectra native " << native.size() << " reference " << reference.size() << "; " << extra
            << " native only, all in the final cycle " << last_cycle << std::endl;

  // Both directions are measured: the share of the reference (vendor) peaks that have a native peak within 40 ppm
  // (recall of the native reader, asserted), and the share of the native peaks that have a reference peak within 40 ppm
  // (precision; printed only, as no bound has been measured on a vendor mzML yet). The native centroider drops isolated
  // single TDC samples (MIN_CLUSTER_POINTS; about 42 % of the MS2 detector counts on 007L9), so the intensity-weighted
  // recall shows whether reference signal is lost.
  struct Agreement
  {
    std::size_t total = 0, matched = 0, within_1ppm = 0, within_5ppm = 0, within_20ppm = 0;
    double total_intensity = 0.0, matched_intensity = 0.0;            // reference peaks
    std::size_t native_total = 0, native_matched = 0, native_within_5ppm = 0; // native peaks
  };
  Agreement by_level[2];
  std::vector<std::pair<double, double>> log_pairs;
  std::vector<double> ppms;
  std::size_t rt_mismatch = 0, precursor_mismatch = 0;
  for (const MSSpectrum& m : reference)
  {
    const auto it = native_by_id.find(m.getNativeID());
    if (it == native_by_id.end()) continue;
    const MSSpectrum& w = *it->second;
    rt_mismatch += !std::isfinite(w.getRT()) || !std::isfinite(m.getRT()) || !(std::fabs(w.getRT() - m.getRT()) < 1e-6);
    if (m.getMSLevel() >= 2)
    {
      const double ref_mz = m.getPrecursors().empty() ? 0.0 : m.getPrecursors()[0].getMZ();
      const double nat_mz = w.getPrecursors().empty() ? 0.0 : w.getPrecursors()[0].getMZ();
      precursor_mismatch += std::fabs(nat_mz - ref_mz) >= 1e-6;
    }
    Agreement& a = by_level[m.getMSLevel() == 1 ? 0 : 1];
    for (const Peak1D& q : w)
    {
      ++a.native_total;
      if (m.empty()) continue;
      const Peak1D& p = m[m.findNearest(q.getMZ())];
      const double ppm = std::fabs(q.getMZ() - p.getMZ()) / q.getMZ() * 1e6;
      a.native_matched += ppm <= 40.0;
      a.native_within_5ppm += ppm <= 5.0;
    }
    for (const Peak1D& p : m)
    {
      ++a.total;
      a.total_intensity += p.getIntensity();
      if (w.empty()) continue;
      const Peak1D& q = w[w.findNearest(p.getMZ())];
      const double ppm = std::fabs(q.getMZ() - p.getMZ()) / p.getMZ() * 1e6;
      if (ppm > 40.0) continue;
      ++a.matched;
      a.matched_intensity += p.getIntensity();
      a.within_1ppm += ppm <= 1.0;
      a.within_5ppm += ppm <= 5.0;
      a.within_20ppm += ppm <= 20.0;
      ppms.push_back(ppm);
      if (p.getIntensity() > 0.0f && q.getIntensity() > 0.0f)
      {
        log_pairs.emplace_back(std::log(double(p.getIntensity())), std::log(double(q.getIntensity())));
      }
    }
  }
  TEST_EQUAL(rt_mismatch, 0)
  TEST_EQUAL(precursor_mismatch, 0)
  const char* names[2] = {"MS1", "MS2"};
  std::size_t matched = 0, total = 0;
  for (int l = 0; l < 2; ++l)
  {
    const Agreement& a = by_level[l];
    const double denom = std::max<std::size_t>(a.total, 1) / 100.0;
    const double native_denom = std::max<std::size_t>(a.native_total, 1) / 100.0;
    std::cerr << names[l] << ": vendor peaks recovered by native: of " << a.total << " reference peaks, nearest native peak within 40 ppm "
              << a.matched / denom << "%, <=1 ppm " << a.within_1ppm / denom << "%, <=5 ppm " << a.within_5ppm / denom << "%, <=20 ppm "
              << a.within_20ppm / denom << "%; reference intensity recovered within 40 ppm "
              << 100.0 * a.matched_intensity / std::max(a.total_intensity, 1e-300) << "%" << std::endl;
    std::cerr << names[l] << ": native peaks present in vendor: of " << a.native_total << " native peaks, nearest reference peak within 40 ppm "
              << a.native_matched / native_denom << "%, <=5 ppm " << a.native_within_5ppm / native_denom << "%" << std::endl;
    matched += a.matched;
    total += a.total;
  }
  TEST_TRUE(!ppms.empty() && !log_pairs.empty())
  if (!ppms.empty() && !log_pairs.empty())
  {
    std::sort(ppms.begin(), ppms.end());
    const double median_ppm = ppms[ppms.size() / 2];
    const double n = static_cast<double>(log_pairs.size());
    double mean_x = 0.0, mean_y = 0.0;
    for (const auto& [x, y] : log_pairs)
    {
      mean_x += x;
      mean_y += y;
    }
    mean_x /= n;
    mean_y /= n;
    double cov = 0.0, vx = 0.0, vy = 0.0;
    for (const auto& [x, y] : log_pairs)
    {
      cov += (x - mean_x) * (y - mean_y);
      vx += (x - mean_x) * (x - mean_x);
      vy += (y - mean_y) * (y - mean_y);
    }
    const double pearson_log = cov / std::sqrt(vx * vy);
    std::cerr << "whole-run equivalence: matched=" << matched << "/" << total << " median |ppm|=" << median_ppm
              << " log-int r=" << pearson_log << std::endl;
    TEST_TRUE(double(matched) / double(total) >= 0.99)
    TEST_TRUE(median_ppm < 1.0)
    TEST_TRUE(pearson_log >= MIN_LOG_INTENSITY_R)
  }
}
END_SECTION
#endif // SCIEX_WIFF_TEST_DATA && SCIEX_WIFF_MZML_TEST_DATA

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
END_TEST

#else // WITH_SCIEX_WIFF

// Minimal test when the SCIEX .wiff reader is not built
#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

START_TEST(SciexWiffFile, "$Id$")
// No tests when WITH_SCIEX_WIFF is off
END_TEST

#endif // WITH_SCIEX_WIFF
