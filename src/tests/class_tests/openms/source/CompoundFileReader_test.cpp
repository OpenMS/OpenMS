// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

///////////////////////////
#include <OpenMS/FORMAT/CompoundFileReader.h>
///////////////////////////

#include <OpenMS/CompoundFileTestWriter.h>
#include <OpenMS/CONCEPT/Exception.h>

#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iterator>
#include <map>
#include <string>
#include <vector>

using namespace OpenMS;
using namespace OpenMS::Internal;

namespace
{
  /// deterministic pseudo-random content
  std::vector<std::uint8_t> makeData(std::size_t n, std::uint32_t seed)
  {
    std::vector<std::uint8_t> v(n);
    std::uint32_t x = seed * 2654435761u + 1;
    for (auto& b : v)
    {
      x ^= x << 13;
      x ^= x >> 17;
      x ^= x << 5;
      b = static_cast<std::uint8_t>(x);
    }
    return v;
  }

  std::vector<std::uint8_t> slurp(const std::string& path)
  {
    std::ifstream f(path, std::ios::binary);
    return std::vector<std::uint8_t>(std::istreambuf_iterator<char>(f), std::istreambuf_iterator<char>());
  }

  void dump(const std::string& path, const std::vector<std::uint8_t>& data)
  {
    std::ofstream f(path, std::ios::binary | std::ios::trunc);
    f.write(reinterpret_cast<const char*>(data.data()), static_cast<std::streamsize>(data.size()));
  }

  std::uint32_t get32(const std::vector<std::uint8_t>& d, std::size_t off)
  {
    return std::uint32_t(d[off]) | (std::uint32_t(d[off + 1]) << 8) | (std::uint32_t(d[off + 2]) << 16) | (std::uint32_t(d[off + 3]) << 24);
  }

  void put32(std::vector<std::uint8_t>& d, std::size_t off, std::uint32_t v)
  {
    for (int i = 0; i < 4; ++i) d[off + i] = static_cast<std::uint8_t>(v >> (8 * i));
  }

  /// streams of all interesting sizes (empty, mini, mini/regular boundary, several FAT sectors), nested storages
  std::map<std::string, std::vector<std::uint8_t>> makeStreams(std::uint32_t seed)
  {
    std::map<std::string, std::vector<std::uint8_t>> m;
    m["/SampleSubtree/Sample1/Idx"] = makeData(333, seed + 1);
    m["/SampleSubtree/Sample1/TDCInfo"] = makeData(40, seed + 2);
    m["/SampleSubtree/Sample1/TOFCalibrationData"] = makeData(4096, seed + 3);   // exactly the cutoff: regular FAT
    m["/MethodSubtree/Method1/DeviceMethod0/SWATHMethod"] = makeData(4095, seed + 4); // largest mini stream
    m["/MethodSubtree/Method1/DeviceMethod0/Period0/PeriodStream"] = makeData(0, seed + 5);
    m["/MethodSubtree/Method1/Empty"] = {};
    m["/Big"] = makeData(600 * 1024 + 17, seed + 6); // several FAT sectors (v3) of FAT
    m["/a/b/c/d/e"] = makeData(64, seed + 7);
    m["/zz"] = makeData(1, seed + 8);
    m["/AA"] = makeData(65, seed + 9);
    for (int k = 0; k < 12; ++k) m["/Many/n" + std::string(k % 4 + 1, char('a' + k))] = makeData(10 * k + 3, seed + 20 + k);
    return m;
  }

  std::string writeFile(unsigned version, const std::map<std::string, std::vector<std::uint8_t>>& streams, const std::string& path)
  {
    Test::CompoundFileTestWriter w(version);
    for (const auto& [p, d] : streams) w.addStream(p, d);
    w.write(path);
    return path;
  }

  /// true if every stream reads back identically, also with lower-case paths without leading '/'
  bool roundTripOK(const CompoundFileReader& r, const std::map<std::string, std::vector<std::uint8_t>>& streams)
  {
    for (const auto& [p, d] : streams)
    {
      if (!r.hasStream(p) || r.readStream(p) != d) return false;
      std::string lower = p.substr(1);
      std::transform(lower.begin(), lower.end(), lower.begin(), [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
      if (!r.hasStream(lower)) return false;
      const auto opt = r.tryReadStream(lower);
      if (!opt || *opt != d) return false;
    }
    return true;
  }
}

START_TEST(CompoundFileReader, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

const auto streams = makeStreams(1);
std::string v3_file, v4_file;
NEW_TMP_FILE(v3_file)
NEW_TMP_FILE(v4_file)
writeFile(3, streams, v3_file);
writeFile(4, streams, v4_file);

START_SECTION(static bool hasSignature(const std::string& path) noexcept)
{
  TEST_EQUAL(CompoundFileReader::hasSignature(v3_file), true)
  TEST_EQUAL(CompoundFileReader::hasSignature(v4_file), true)
  TEST_EQUAL(CompoundFileReader::hasSignature(OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML")), false)
  TEST_EQUAL(CompoundFileReader::hasSignature("/this/file/does/not/exist.wiff"), false)
  std::string short_file;
  NEW_TMP_FILE(short_file)
  dump(short_file, {0xD0, 0xCF, 0x11});
  TEST_EQUAL(CompoundFileReader::hasSignature(short_file), false)
}
END_SECTION

CompoundFileReader* ptr = nullptr;
CompoundFileReader* null_ptr = nullptr;
START_SECTION(explicit CompoundFileReader(const std::string& path))
{
  ptr = new CompoundFileReader(v3_file);
  TEST_NOT_EQUAL(ptr, null_ptr)
  TEST_EXCEPTION(Exception::FileNotFound, CompoundFileReader("/this/file/does/not/exist.wiff"))
}
END_SECTION

START_SECTION(~CompoundFileReader())
{
  delete ptr;
}
END_SECTION

START_SECTION(CompoundFileReader(CompoundFileReader&&) noexcept)
{
  CompoundFileReader a(v3_file);
  CompoundFileReader b(std::move(a));
  TEST_EQUAL(b.hasStream("/Big"), true)
}
END_SECTION

START_SECTION(CompoundFileReader& operator=(CompoundFileReader&&) noexcept)
{
  CompoundFileReader a(v3_file);
  CompoundFileReader b(v4_file);
  b = std::move(a);
  TEST_EQUAL(b.readStream("/zz") == streams.at("/zz"), true)
}
END_SECTION

START_SECTION(bool hasStream(const std::string& path) const)
{
  CompoundFileReader r(v3_file);
  TEST_EQUAL(r.hasStream("/SampleSubtree/Sample1/Idx"), true)
  TEST_EQUAL(r.hasStream("SampleSubtree/Sample1/Idx"), true)       // leading '/' optional
  TEST_EQUAL(r.hasStream("/samplesubtree/SAMPLE1/idx"), true)      // case-insensitive
  TEST_EQUAL(r.hasStream("//SampleSubtree//Sample1/Idx/"), true)   // empty components ignored
  TEST_EQUAL(r.hasStream("/SampleSubtree/Sample1"), false)         // storage, not a stream
  TEST_EQUAL(r.hasStream("/SampleSubtree/Sample2/Idx"), false)
  TEST_EQUAL(r.hasStream("/Idx"), false)
  TEST_EQUAL(r.hasStream(""), false)
  TEST_EQUAL(r.hasStream("/"), false)
}
END_SECTION

START_SECTION(std::vector<std::uint8_t> readStream(const std::string& path) const)
{
  // version 3 (512-byte sectors) and 4 (4096-byte sectors); mini and regular streams, nested storages
  CompoundFileReader r3(v3_file);
  TEST_EQUAL(roundTripOK(r3, streams), true)
  CompoundFileReader r4(v4_file);
  TEST_EQUAL(roundTripOK(r4, streams), true)
  TEST_EQUAL(r3.readStream("/MethodSubtree/Method1/Empty").size(), 0)
  TEST_EQUAL(r3.readStream("/Big").size(), 600 * 1024 + 17)

  TEST_EXCEPTION(Exception::ElementNotFound, r3.readStream("/does/not/exist"))
  TEST_EXCEPTION(Exception::ElementNotFound, r3.readStream("/SampleSubtree")) // a storage

  // a final sector that is cut short in the file is fine as long as the stream's bytes are present
  std::string trunc_file;
  NEW_TMP_FILE(trunc_file)
  const auto data = makeData(10000, 5);
  writeFile(3, {{"/x", data}}, trunc_file);
  auto bytes = slurp(trunc_file);
  bytes.resize(bytes.size() - (512 - 10000 % 512)); // the regular stream is the last thing in the file
  dump(trunc_file, bytes);
  CompoundFileReader rt(trunc_file);
  TEST_EQUAL(rt.readStream("/x") == data, true)
  // ... but not if stream bytes are missing
  bytes.pop_back();
  dump(trunc_file, bytes);
  CompoundFileReader rt2(trunc_file);
  TEST_EXCEPTION(Exception::ParseError, rt2.readStream("/x"))
}
END_SECTION

START_SECTION(std::optional<std::vector<std::uint8_t>> tryReadStream(const std::string& path) const)
{
  CompoundFileReader r(v4_file);
  TEST_EQUAL(r.tryReadStream("/does/not/exist").has_value(), false)
  TEST_EQUAL(r.tryReadStream("/MethodSubtree/Method1").has_value(), false) // a storage
  const auto opt = r.tryReadStream("/methodsubtree/method1/devicemethod0/swathmethod");
  TEST_EQUAL(opt.has_value(), true)
  TEST_EQUAL(*opt == streams.at("/MethodSubtree/Method1/DeviceMethod0/SWATHMethod"), true)
  const auto empty = r.tryReadStream("/MethodSubtree/Method1/Empty");
  TEST_EQUAL(empty.has_value(), true)
  TEST_EQUAL(empty->size(), 0)
}
END_SECTION

START_SECTION(std::vector<std::string> listStreams() const)
{
  CompoundFileReader r(v3_file);
  const std::vector<std::string> list = r.listStreams();
  TEST_EQUAL(list.size(), streams.size())
  std::vector<std::string> expected;
  for (const auto& kv : streams) expected.push_back(kv.first);
  std::sort(expected.begin(), expected.end());
  TEST_EQUAL(list == expected, true) // original case, sorted
  TEST_EQUAL(list.front(), "/AA")
}
END_SECTION

START_SECTION([EXTRA] DIFAT extension sectors (more than 109 FAT sectors))
{
  // v3: one FAT sector maps 128 sectors (64 KiB), so > 109 FAT sectors need > ~7 MB of data
  std::string difat_file;
  NEW_TMP_FILE(difat_file)
  const std::map<std::string, std::vector<std::uint8_t>> big{{"/Huge/blob", makeData(7500000, 77)}, {"/Huge/small", makeData(100, 78)}};
  writeFile(3, big, difat_file);
  const auto bytes = slurp(difat_file);
  TEST_EQUAL(get32(bytes, 0x2C) > 109, true) // number of FAT sectors
  TEST_EQUAL(get32(bytes, 0x48), 1)          // number of DIFAT sectors
  CompoundFileReader r(difat_file);
  TEST_EQUAL(roundTripOK(r, big), true)
}
END_SECTION

START_SECTION([EXTRA] malformed files)
{
  std::string base_file;
  NEW_TMP_FILE(base_file)
  writeFile(3, {{"/a", makeData(10, 9)}, {"/b", makeData(8000, 10)}}, base_file);
  const auto good = slurp(base_file);
  std::string bad_file;
  NEW_TMP_FILE(bad_file)

  // bad signature
  auto bytes = good;
  bytes[0] = 0;
  dump(bad_file, bytes);
  TEST_EQUAL(CompoundFileReader::hasSignature(bad_file), false)
  TEST_EXCEPTION(Exception::ParseError, CompoundFileReader{bad_file})

  // truncated header
  bytes = good;
  bytes.resize(100);
  dump(bad_file, bytes);
  TEST_EXCEPTION(Exception::ParseError, CompoundFileReader{bad_file})

  // unsupported mini stream cutoff (8192)
  bytes = good;
  put32(bytes, 0x38, 8192);
  dump(bad_file, bytes);
  TEST_EXCEPTION(Exception::ParseError, CompoundFileReader{bad_file})

  // version 4 with 512-byte sectors
  bytes = good;
  bytes[0x1A] = 4;
  dump(bad_file, bytes);
  TEST_EXCEPTION(Exception::ParseError, CompoundFileReader{bad_file})

  // more FAT sectors declared than the file can hold
  bytes = good;
  put32(bytes, 0x2C, 0x7FFFFFFF);
  dump(bad_file, bytes);
  TEST_EXCEPTION(Exception::ParseError, CompoundFileReader{bad_file})

  // directory cycle: entry 1 points to itself as left sibling
  const std::size_t dir_entry1 = (std::size_t(get32(good, 0x30)) + 1) * 512 + 128;
  bytes = good;
  put32(bytes, dir_entry1 + 0x44, 1);
  dump(bad_file, bytes);
  TEST_EXCEPTION(Exception::ParseError, CompoundFileReader{bad_file})

  // directory link out of range
  bytes = good;
  put32(bytes, dir_entry1 + 0x48, 1000);
  dump(bad_file, bytes);
  TEST_EXCEPTION(Exception::ParseError, CompoundFileReader{bad_file})

  // v3: the upper 32 bits of the stream size are ignored
  bytes = good;
  put32(bytes, dir_entry1 + 0x7C, 0x12AB00CD);
  dump(bad_file, bytes);
  {
    CompoundFileReader r(bad_file);
    TEST_EQUAL(r.readStream("/a") == makeData(10, 9), true)
  }

  // mini stream entry larger than the mini stream
  bytes = good;
  put32(bytes, dir_entry1 + 0x78, 4000);
  dump(bad_file, bytes);
  {
    CompoundFileReader r(bad_file);
    TEST_EXCEPTION(Exception::ParseError, r.readStream("/a"))
  }

  // FAT chain problems in the regular stream "/b" (16 sectors, the last ones in the file)
  const std::uint32_t first_b = static_cast<std::uint32_t>(good.size() / 512 - 1 - 16);
  const std::size_t fat_entry = 512 + 4 * std::size_t(first_b); // FAT sector 0 is sector 0 in the writer's layout
  TEST_EQUAL(get32(good, fat_entry), first_b + 1)
  {
    bytes = good;
    put32(bytes, fat_entry, first_b); // self-loop
    dump(bad_file, bytes);
    CompoundFileReader r(bad_file);
    TEST_EXCEPTION(Exception::ParseError, r.readStream("/b"))
    TEST_EQUAL(r.readStream("/a") == makeData(10, 9), true) // other streams still readable
  }
  {
    bytes = good;
    put32(bytes, fat_entry, 0xFFFFFFFEu); // ENDOFCHAIN too early
    dump(bad_file, bytes);
    CompoundFileReader r(bad_file);
    TEST_EXCEPTION(Exception::ParseError, r.readStream("/b"))
  }
  {
    bytes = good;
    put32(bytes, fat_entry, 0xFFFFFFFFu); // FREESECT inside a chain
    dump(bad_file, bytes);
    CompoundFileReader r(bad_file);
    TEST_EXCEPTION(Exception::ParseError, r.readStream("/b"))
  }
  {
    // stream size larger than the file
    bytes = good;
    put32(bytes, dir_entry1 + 128 + 0x78, 0x7FFFFFFF);
    dump(bad_file, bytes);
    CompoundFileReader r(bad_file);
    TEST_EXCEPTION(Exception::ParseError, r.readStream("/b"))
  }

  // random corruption of the metadata must only ever raise ParseError (no crash, no hang)
  std::uint32_t x = 12345;
  bool only_parse_errors = true;
  for (int it = 0; it < 300; ++it)
  {
    bytes = good;
    for (int k = 0; k < 4; ++k)
    {
      x ^= x << 13; x ^= x >> 17; x ^= x << 5;
      bytes[x % 2048] ^= static_cast<std::uint8_t>(x >> 24 | 1);
    }
    dump(bad_file, bytes);
    try
    {
      CompoundFileReader r(bad_file);
      for (const std::string& p : r.listStreams())
      {
        try { r.readStream(p); } catch (const Exception::ParseError&) {}
      }
    }
    catch (const Exception::ParseError&) {}
    catch (...) { only_parse_errors = false; }
  }
  TEST_EQUAL(only_parse_errors, true)
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
END_TEST
