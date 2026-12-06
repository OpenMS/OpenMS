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
#include <stdexcept>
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

  /// message of the Exception::ParseError thrown when opening @p path ("" if none is thrown, "<other>" for other exceptions)
  std::string parseErrorOnOpen(const std::string& path)
  {
    try
    {
      CompoundFileReader r(path);
    }
    catch (const Exception::ParseError& e)
    {
      return e.what();
    }
    catch (...)
    {
      return "<other>";
    }
    return "";
  }

  /**
    Hand-made v4 file (4096-byte sectors) whose FAT describes chains far longer than the file:
    sector 0 holds a directory with just the root entry (FAT: ENDOFCHAIN), sectors 1..109 are the 109 FAT
    sectors (listed in the header DIFAT). Their 109 * 1024 entries form the chain 1 -> 2 -> 3 -> ... -> 111615,
    while the file only holds sectors 0..109. A reader that follows that chain without checking it against the
    file size would allocate about 450 MB (sectors * 4096 bytes) before noticing.
  */
  std::vector<std::uint8_t> makeLongChainFile(std::uint32_t first_dir, std::uint32_t first_minifat, std::uint32_t num_minifat)
  {
    const std::size_t S = 4096;
    const std::uint32_t n_fat = 109;
    std::vector<std::uint8_t> f((1 + 1 + n_fat) * S, 0);
    const std::uint8_t sig[8] = {0xD0, 0xCF, 0x11, 0xE0, 0xA1, 0xB1, 0x1A, 0xE1};
    std::copy(sig, sig + 8, f.begin());
    f[0x18] = 0x3E;
    f[0x1A] = 4;                         // major version 4
    f[0x1C] = 0xFE; f[0x1D] = 0xFF;      // byte order mark
    f[0x1E] = 12;                        // sector shift
    f[0x20] = 6;                         // mini sector shift
    put32(f, 0x28, 1);                   // number of directory sectors
    put32(f, 0x2C, n_fat);
    put32(f, 0x30, first_dir);
    put32(f, 0x38, 4096);                // mini stream cutoff
    put32(f, 0x3C, first_minifat);
    put32(f, 0x40, num_minifat);
    put32(f, 0x44, 0xFFFFFFFEu);         // no DIFAT sectors
    put32(f, 0x48, 0);
    for (std::uint32_t i = 0; i < 109; ++i) put32(f, 0x4C + 4 * i, i + 1);
    // FAT
    const std::size_t n_entries = n_fat * (S / 4);
    for (std::size_t k = 0; k < n_entries; ++k)
    {
      const std::uint32_t v = (k == 0 || k + 1 == n_entries) ? 0xFFFFFFFEu : static_cast<std::uint32_t>(k + 1);
      put32(f, (2 + k / (S / 4)) * S + 4 * (k % (S / 4)), v);
    }
    // directory in sector 0: root entry, the rest unused
    const std::size_t dir = S;
    const std::string root = "Root Entry";
    for (std::size_t i = 0; i < root.size(); ++i) f[dir + 2 * i] = static_cast<std::uint8_t>(root[i]);
    f[dir + 0x40] = static_cast<std::uint8_t>(2 * (root.size() + 1));
    f[dir + 0x42] = 5; // root storage
    f[dir + 0x43] = 1; // black
    for (std::size_t e = 0; e < S / 128; ++e)
    {
      put32(f, dir + 128 * e + 0x44, 0xFFFFFFFFu);
      put32(f, dir + 128 * e + 0x48, 0xFFFFFFFFu);
      put32(f, dir + 128 * e + 0x4C, 0xFFFFFFFFu);
    }
    put32(f, dir + 0x74, 0xFFFFFFFEu); // no mini stream
    return f;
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
  if (opt) TEST_EQUAL(*opt == streams.at("/MethodSubtree/Method1/DeviceMethod0/SWATHMethod"), true)
  const auto empty = r.tryReadStream("/MethodSubtree/Method1/Empty");
  TEST_EQUAL(empty.has_value(), true)
  if (empty) TEST_EQUAL(empty->size(), 0)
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

  // duplicate names that differ only in case (invalid): only the stream that a lookup returns is listed
  std::string dup_file;
  NEW_TMP_FILE(dup_file)
  const auto data_x = makeData(10, 31), data_y = makeData(20, 32);
  writeFile(3, {{"/A/x", data_x}, {"/A/y", data_y}}, dup_file);
  auto bytes = slurp(dup_file);
  const std::size_t dir = (std::size_t(get32(bytes, 0x30)) + 1) * 512;
  // entries: 0 root, 1 "A", 2 "x", 3 "y" (numbered in order of creation); rename "y" to "X"
  TEST_EQUAL(bytes[dir + 3 * 128], 'y')
  bytes[dir + 3 * 128] = 'X';
  dump(dup_file, bytes);
  CompoundFileReader rd(dup_file);
  const std::vector<std::string> dup_list = rd.listStreams();
  TEST_EQUAL(dup_list.size(), 1)
  if (dup_list.size() == 1)
  {
    TEST_EQUAL(dup_list[0] == "/A/x" || dup_list[0] == "/A/X", true)
    // the listed spelling is the one whose data a lookup returns
    TEST_EQUAL(rd.readStream(dup_list[0]) == (dup_list[0] == "/A/x" ? data_x : data_y), true)
  }
  TEST_EQUAL(rd.readStream("/A/x") == rd.readStream("/A/X"), true)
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

  // MiniFAT: the header declares more MiniFAT sectors than the chain holds (the writer's chain has one sector)
  TEST_EQUAL(get32(good, 0x40), 1)
  bytes = good;
  put32(bytes, 0x40, 2);
  dump(bad_file, bytes);
  TEST_EQUAL(parseErrorOnOpen(bad_file).find("sector chain ends before the end") != std::string::npos, true)
  // ... or a nonzero count without a MiniFAT chain
  bytes = good;
  put32(bytes, 0x3C, 0xFFFFFFFEu);
  dump(bad_file, bytes);
  TEST_EQUAL(parseErrorOnOpen(bad_file).find("MiniFAT sectors but no MiniFAT chain") != std::string::npos, true)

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

START_SECTION([EXTRA] test writer rejects invalid names)
{
  Test::CompoundFileTestWriter w(3);
  const std::vector<std::uint8_t> d{1, 2, 3};
  TEST_EXCEPTION(std::invalid_argument, w.addStream("/Run/A:B", d))
  TEST_EXCEPTION(std::invalid_argument, w.addStream("/Run/A\\B", d))
  TEST_EXCEPTION(std::invalid_argument, w.addStream("/Ru!n/AB", d))
  TEST_EXCEPTION(std::invalid_argument, w.addStream("/" + std::string(32, 'a'), d))
  TEST_EXCEPTION(std::invalid_argument, w.addStream("/", d))
  w.addStream("/Run/AB", d);
  TEST_EXCEPTION(std::invalid_argument, w.addStream("/run/ab", d)) // case-insensitive collision
}
END_SECTION

START_SECTION([EXTRA] sector chains longer than the file)
{
  // all chains are bounded by the number of sectors in the file: a forged FAT chain that runs far beyond
  // the end of the file is rejected while it is walked, before anything is allocated for it
  std::string chain_file;
  NEW_TMP_FILE(chain_file)

  // sanity check: the hand-made file is valid with a one-sector directory and no MiniFAT
  dump(chain_file, makeLongChainFile(0, 0xFFFFFFFEu, 0));
  TEST_EQUAL(parseErrorOnOpen(chain_file), "")
  {
    CompoundFileReader r(chain_file);
    TEST_EQUAL(r.listStreams().size(), 0)
  }

  // the MiniFAT walk stops after the declared number of MiniFAT sectors (2 here), so the long chain behind it is never followed
  dump(chain_file, makeLongChainFile(0, 1, 2));
  TEST_EQUAL(parseErrorOnOpen(chain_file), "")

  // directory chain 1 -> 2 -> ... -> 111615 (file holds sectors 0..109)
  dump(chain_file, makeLongChainFile(1, 0xFFFFFFFEu, 0));
  std::string msg = parseErrorOnOpen(chain_file);
  TEST_EQUAL(msg.find("sector id 110 lies beyond the end of the file") != std::string::npos, true)

  // a forged MiniFAT sector count larger than the file is rejected before the chain is walked
  dump(chain_file, makeLongChainFile(0, 1, 0x7FFFFFFFu));
  msg = parseErrorOnOpen(chain_file);
  TEST_EQUAL(msg.find("sector chain is longer than the file") != std::string::npos, true)
  // a MiniFAT sector count that fits the file but runs past its last sector
  dump(chain_file, makeLongChainFile(0, 1, 110));
  msg = parseErrorOnOpen(chain_file);
  TEST_EQUAL(msg.find("sector id 110 lies beyond the end of the file") != std::string::npos, true)

  // v3 file from the writer: the regular stream "/b" (16 sectors, the last ones in the file) is made to
  // continue beyond the end of the file
  std::string base_file;
  NEW_TMP_FILE(base_file)
  writeFile(3, {{"/a", makeData(10, 9)}, {"/b", makeData(8000, 10)}}, base_file);
  auto bytes = slurp(base_file);
  const std::uint32_t n_sectors = static_cast<std::uint32_t>(bytes.size() / 512 - 1);
  const std::uint32_t first_b = n_sectors - 16;
  put32(bytes, 512 + 4 * std::size_t(first_b + 3), n_sectors + 5); // 4th sector of "/b" -> beyond EOF (still covered by the FAT)
  dump(chain_file, bytes);
  {
    CompoundFileReader r(chain_file);
    TEST_EXCEPTION(Exception::ParseError, r.readStream("/b"))
    TEST_EQUAL(r.readStream("/a") == makeData(10, 9), true)
  }
}
END_SECTION

START_SECTION([EXTRA] directory paths much longer than the file)
{
  // A chain of 64 nested storages (the maximum depth) whose names are 31 non-ASCII characters (93 UTF-8 bytes)
  // each, so every entry below it has a path of about 6 KB for a 128-byte directory entry.
  std::string deep;
  for (int level = 0; level < 64; ++level)
  {
    deep += "/";
    for (int c = 0; c < 31; ++c) deep += "\xE2\x82\xAC"; // U+20AC
  }
  std::string deep_file;
  NEW_TMP_FILE(deep_file)

  // a few streams below the chain: well within the bound, readable
  std::map<std::string, std::vector<std::uint8_t>> few;
  for (int k = 0; k < 10; ++k) few[deep + "/s" + std::to_string(k)] = makeData(5, 40 + k);
  writeFile(3, few, deep_file);
  {
    CompoundFileReader r(deep_file);
    TEST_EQUAL(r.listStreams().size(), 10)
    TEST_EQUAL(roundTripOK(r, few), true)
  }

  // 400 empty streams below the chain: about 2.4 MB of paths for a file of about 60 KB (bound: 16 x file size + 1 MiB)
  std::map<std::string, std::vector<std::uint8_t>> many;
  for (int k = 0; k < 400; ++k) many[deep + "/s" + std::to_string(k)] = {};
  writeFile(3, many, deep_file);
  TEST_EQUAL(slurp(deep_file).size() < 100 * 1024, true)
  TEST_EQUAL(parseErrorOnOpen(deep_file).find("directory paths too long") != std::string::npos, true)
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
END_TEST
