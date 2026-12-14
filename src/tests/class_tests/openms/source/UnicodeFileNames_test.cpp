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

// Regression test for https://github.com/OpenMS/OpenMS/issues/11043:
// file names in a std::string are UTF-8. On Windows, every narrow-string file API interprets
// them in the ANSI code page, so names with characters outside it (e.g. Chinese) could not be
// opened. This test reads and writes files whose directory AND file names contain CJK and
// Latin-1 characters (plus a space) through the public OpenMS APIs. On Linux/macOS (where paths
// are bytes) it is a regression guard; on Windows the class tests run without the UTF-8
// application manifest, so it really exercises the library's conversions.
//
// The non-ASCII characters are spelled as escapes in u8"" literals, so this source file stays
// ASCII and needs no /utf-8 on MSVC.

#include <OpenMS/SYSTEM/File.h>
#include <OpenMS/SYSTEM/PathUtils.h>
#include <OpenMS/SYSTEM/TempFiles.h>
#include <OpenMS/FORMAT/ExperimentalDesignFile.h>
#include <OpenMS/FORMAT/FASTAFile.h>
#include <OpenMS/FORMAT/FeatureMapArrowIO.h>
#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/FORMAT/FileTypes.h>
#include <OpenMS/FORMAT/MzIdentMLFile.h>
#include <OpenMS/FORMAT/MzMLFile.h>
#include <OpenMS/FORMAT/MzQC.h>
#include <OpenMS/FORMAT/MzQCFile.h>
#include <OpenMS/FORMAT/ParamXMLFile.h>
#include <OpenMS/FORMAT/SqMassFile.h>
#include <OpenMS/FORMAT/TextFile.h>
#include <OpenMS/FORMAT/ZipArchiveFile.h>
#include <OpenMS/DATASTRUCTURES/Param.h>
#include <OpenMS/KERNEL/Feature.h>
#include <OpenMS/KERNEL/FeatureMap.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/KERNEL/MSSpectrum.h>
#include <OpenMS/METADATA/ExperimentalDesign.h>
#include <OpenMS/METADATA/PeptideIdentificationList.h>
#include <OpenMS/METADATA/ProteinIdentification.h>

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <memory>
#include <string>
#include <system_error>
#include <vector>

#ifdef OPENMS_WINDOWSPLATFORM
#  ifndef NOMINMAX
#    define NOMINMAX
#  endif
#  ifndef WIN32_LEAN_AND_MEAN
#    define WIN32_LEAN_AND_MEAN
#  endif
#  include <windows.h>
#endif

using namespace OpenMS;
using namespace std;

namespace
{
#ifdef OPENMS_WINDOWSPLATFORM
  /// the ANSI code page of the system locale, e.g. 1252 (asked from Windows in another way than the code under test does)
  unsigned int systemAnsiCodePage()
  {
    DWORD code_page = 0;
    GetLocaleInfoW(LOCALE_SYSTEM_DEFAULT, LOCALE_IDEFAULTANSICODEPAGE | LOCALE_RETURN_NUMBER,
                   reinterpret_cast<LPWSTR>(&code_page), sizeof(code_page) / sizeof(wchar_t));
    return code_page;
  }
#endif

  /// UTF-8 literal (u8"...", char8_t since C++20) as a std::string holding the same bytes
  std::string utf8(const char8_t* s)
  {
    return std::string(reinterpret_cast<const char*>(s));
  }

  /// "liu yi ge shi" (CJK), a space and "aou" with umlauts (Latin-1)
  const std::string uni_ = utf8(u8"\u516d\u4e00\u4e2a\u8bd5 \u00e4\u00f6\u00fc");

  // The test works in one fixed directory in its working directory (where NEW_TMP_FILE puts its files, too).
  // The directory is deleted recursively (leftovers of an aborted run, and at the end), so its name is a
  // single literal, not composed from other variables, and removeTestDir() deletes nothing else.
  const std::string dir_prefix = "UnicodeFileNames_test.tmp_";
  const std::string dir_name = utf8(u8"UnicodeFileNames_test.tmp_\u516d\u4e00\u4e2a\u8bd5 \u00e4\u00f6\u00fc");
  // the same directory as an absolute path with '/' separators
  const std::string dir = from_path_generic(std::filesystem::current_path() / to_path(dir_name));

  /// recursively delete <cwd>/<dir_name> (and nothing else)
  void removeTestDir()
  {
    // guard against edits of dir_name: it must stay a plain name below the working directory
    if (dir_name.size() <= dir_prefix.size() || dir_name.compare(0, dir_prefix.size(), dir_prefix) != 0
        || dir_name.find_first_of("/\\") != std::string::npos || dir_name.find("..") != std::string::npos)
    {
      return;
    }
    std::error_code ec;
    std::filesystem::remove_all(std::filesystem::current_path() / to_path(dir_name), ec);
  }

  /// a small experiment with one MS1 spectrum
  PeakMap smallExperiment()
  {
    PeakMap exp;
    MSSpectrum spec;
    spec.setRT(12.5);
    spec.setMSLevel(1);
    spec.setNativeID("scan=1");
    for (int i = 1; i <= 5; ++i)
    {
      spec.push_back(Peak1D(100.0 * i, static_cast<float>(10 * i)));
    }
    exp.addSpectrum(spec);
    return exp;
  }

  /// the full content of a file (opened via to_path, independent of the code under test)
  std::string slurp(const std::string& file)
  {
    std::ifstream is(to_path(file), std::ios::in | std::ios::binary);
    return std::string(std::istreambuf_iterator<char>(is), std::istreambuf_iterator<char>());
  }

  /// copy a file with std::filesystem (setup only, independent of File::copy)
  bool fsCopy(const std::string& from, const std::string& to)
  {
    std::error_code ec;
    std::filesystem::copy_file(to_path(from), to_path(to), std::filesystem::copy_options::overwrite_existing, ec);
    return !ec;
  }
}

START_TEST(UnicodeFileNames, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

removeTestDir(); // leftovers of an earlier, aborted run

// file names inside 'dir' that contain non-ASCII characters themselves
const std::string fn_txt = dir + "/" + utf8(u8"\u6587\u672c \u00e4.txt");
const std::string fn_mzml = dir + "/" + utf8(u8"\u8c31\u56fe \u00f6.mzML");
const std::string fn_gz = dir + "/" + utf8(u8"\u538b\u7f29 \u00fc.mzML.gz");
const std::string fn_bz2 = dir + "/" + utf8(u8"\u538b\u7f29 \u00fc.mzML.bz2");
const std::string fn_fasta = dir + "/" + utf8(u8"\u86cb\u767d \u00e4.fasta");
const std::string fn_ini = dir + "/" + utf8(u8"\u53c2\u6570 \u00f6.ini");
const std::string fn_sqmass = dir + "/" + utf8(u8"\u6570\u636e \u00fc.sqMass");
const std::string fn_sqmass_copy = dir + "/" + utf8(u8"\u6570\u636e \u00e4\u00f6\u00fc copy.sqMass");
const std::string dir_parquet = dir + "/" + utf8(u8"\u7279\u5f81 \u00e4.fmd");

START_SECTION([EXTRA] setup: create a directory with a non-ASCII name)
{
  TEST_EQUAL(dir.size() > dir_name.size(), true)
  TEST_EQUAL(dir.find(uni_) != std::string::npos, true) // the name survived the path round-trip
  std::error_code ec;
  std::filesystem::create_directories(to_path(dir), ec);
  TEST_EQUAL(bool(ec), false)
  TEST_EQUAL(std::filesystem::is_directory(to_path(dir)), true)
}
END_SECTION

START_SECTION([EXTRA] File: exists / readable / writable / empty / fileSize / isDirectory)
{
  TEST_EQUAL(File::exists(dir), true)
  TEST_EQUAL(File::isDirectory(dir), true)
  TEST_EQUAL(File::readable(dir), true)
  TEST_EQUAL(File::writable(dir), true)

  const std::string fn = dir + "/" + utf8(u8"\u4e00 \u00e4.bin");
  TEST_EQUAL(File::exists(fn), false)
  TEST_EQUAL(File::writable(fn), true) // a new file can be created there
  {
    std::ofstream os(to_path(fn), std::ios::out | std::ios::binary);
    os << "0123456789";
  }
  TEST_EQUAL(File::exists(fn), true)
  TEST_EQUAL(File::isDirectory(fn), false)
  TEST_EQUAL(File::readable(fn), true)
  TEST_EQUAL(File::writable(fn), true)
  TEST_EQUAL(File::empty(fn), false)
  TEST_EQUAL(File::fileSize(fn), 10)
  TEST_EQUAL(File::getModificationTime(fn) > 0, true)

  const std::string fn_empty = dir + "/" + utf8(u8"\u7a7a \u00f6.bin");
  {
    std::ofstream os(to_path(fn_empty), std::ios::out | std::ios::binary);
  }
  TEST_EQUAL(File::exists(fn_empty), true)
  TEST_EQUAL(File::empty(fn_empty), true)
  TEST_EQUAL(File::fileSize(fn_empty), 0)

  TEST_EQUAL(File::remove(fn), true)
  TEST_EQUAL(File::remove(fn_empty), true)
  TEST_EQUAL(File::exists(fn), false)
  TEST_EQUAL(File::exists(fn_empty), false)
}
END_SECTION

START_SECTION([EXTRA] File: absolutePath / path / basename / stemName / extension)
{
  const std::string name = utf8(u8"\u516d\u4e00 \u00e4\u00f6\u00fc.mzML");
  const std::string fn = dir + "/" + name;
  // 'dir' is absolute already (and in generic form), so absolutePath() must return it byte-wise unchanged
  TEST_STRING_EQUAL(File::absolutePath(fn), fn)
  TEST_STRING_EQUAL(File::absolutePath(dir), dir)
  TEST_STRING_EQUAL(File::path(fn), dir)
  TEST_STRING_EQUAL(File::basename(fn), name)
  TEST_STRING_EQUAL(File::stemName(fn), utf8(u8"\u516d\u4e00 \u00e4\u00f6\u00fc"))
  TEST_STRING_EQUAL(File::extension(fn), ".mzML")

  // a relative name is resolved against the current directory, keeping the non-ASCII part intact
  const std::string rel = File::absolutePath(name);
  TEST_STRING_EQUAL(File::basename(rel), name)
  TEST_STRING_EQUAL(rel, from_path_generic(std::filesystem::current_path() / to_path(name)))
}
END_SECTION

START_SECTION([EXTRA] File: makeDir / fileList / rename / copy / copyDirRecursively / remove / removeDirRecursively)
{
  const std::string sub = dir + "/" + utf8(u8"\u5b50\u76ee\u5f55 \u00fc/\u4e8c \u00e4");
  TEST_EQUAL(File::makeDir(sub), true)
  TEST_EQUAL(File::isDirectory(sub), true)

  const std::string a = sub + "/" + utf8(u8"\u7532 \u00e4.txt");
  const std::string b = sub + "/" + utf8(u8"\u4e59 \u00f6.txt");
  const std::string c = sub + "/" + utf8(u8"\u4e19 \u00fc.txt");
  {
    std::ofstream os(to_path(a), std::ios::out | std::ios::binary);
    os << "content";
  }

  // rename a -> b
  TEST_EQUAL(File::rename(a, b), true)
  TEST_EQUAL(File::exists(a), false)
  TEST_EQUAL(File::exists(b), true)
  TEST_STRING_EQUAL(slurp(b), "content")

  // copy b -> c
  TEST_EQUAL(File::copy(b, c), true)
  TEST_EQUAL(File::exists(b), true)
  TEST_STRING_EQUAL(slurp(c), "content")

  // listing returns the UTF-8 names
  StringList files;
  TEST_EQUAL(File::fileList(sub, "*.txt", files), true)
  std::sort(files.begin(), files.end());
  std::vector<std::string> expected{File::basename(b), File::basename(c)};
  std::sort(expected.begin(), expected.end());
  TEST_EQUAL(files.size(), 2)
  ABORT_IF(files.size() != 2)
  TEST_STRING_EQUAL(files[0], expected[0])
  TEST_STRING_EQUAL(files[1], expected[1])

  // find() in a non-ASCII directory returns the UTF-8 path
  TEST_STRING_EQUAL(File::basename(File::find(File::basename(c), {sub})), File::basename(c))

  // copy the whole tree
  const std::string tree_from = dir + "/" + utf8(u8"\u5b50\u76ee\u5f55 \u00fc");
  const std::string tree_to = dir + "/" + utf8(u8"\u590d\u5236 \u00f6");
  TEST_EQUAL(File::copyDirRecursively(tree_from, tree_to), true)
  TEST_EQUAL(File::exists(tree_to + "/" + utf8(u8"\u4e8c \u00e4") + "/" + File::basename(c)), true)

  // remove
  TEST_EQUAL(File::remove(c), true)
  TEST_EQUAL(File::exists(c), false)
  TEST_EQUAL(File::removeDirRecursively(tree_from), true)
  TEST_EQUAL(File::exists(tree_from), false)
  TEST_EQUAL(File::removeDirRecursively(tree_to), true)
  TEST_EQUAL(File::exists(tree_to), false)
}
END_SECTION

START_SECTION([EXTRA] TextFile: store and load)
{
  TextFile tf;
  tf.addLine("first line");
  tf.addLine(uni_); // non-ASCII content, too
  tf.addLine("last line");
  tf.store(fn_txt);
  TEST_EQUAL(File::exists(fn_txt), true)

  TextFile tf2;
  tf2.load(fn_txt, true);
  std::vector<std::string> lines(tf2.begin(), tf2.end());
  TEST_EQUAL(lines.size(), 3)
  ABORT_IF(lines.size() != 3)
  TEST_STRING_EQUAL(lines[0], "first line")
  TEST_STRING_EQUAL(lines[1], uni_)
  TEST_STRING_EQUAL(lines[2], "last line")

  TextFile tf3(fn_txt, true);
  TEST_EQUAL(tf3.end() - tf3.begin(), 3)
}
END_SECTION

START_SECTION([EXTRA] MzMLFile: store and load)
{
  const PeakMap exp = smallExperiment();
  MzMLFile().store(fn_mzml, exp);
  TEST_EQUAL(File::exists(fn_mzml), true)
  TEST_EQUAL(File::empty(fn_mzml), false)

  PeakMap exp2;
  MzMLFile().load(fn_mzml, exp2);
  TEST_EQUAL(exp2.size(), 1)
  ABORT_IF(exp2.size() != 1)
  TEST_EQUAL(exp2[0].size(), 5)
  TEST_REAL_SIMILAR(exp2[0].getRT(), 12.5)
  TEST_REAL_SIMILAR(exp2[0][4].getMZ(), 500.0)
  TEST_REAL_SIMILAR(exp2[0][4].getIntensity(), 50.0)
}
END_SECTION

START_SECTION([EXTRA] FileHandler: getType / loadExperiment / storeExperiment / computeFileHash)
{
  TEST_EQUAL(FileHandler::getTypeByFileName(fn_mzml), FileTypes::MZML)
  TEST_EQUAL(FileHandler::getTypeByContent(fn_mzml), FileTypes::MZML)
  TEST_EQUAL(FileHandler::getType(fn_mzml), FileTypes::MZML)

  // load with rewritten source file: name and checksum come from the (non-ASCII) file itself
  PeakMap exp;
  FileHandler().loadExperiment(fn_mzml, exp, {}, ProgressLogger::NONE, true, true);
  TEST_EQUAL(exp.size(), 1)
  TEST_EQUAL(exp[0].size(), 5)
  TEST_EQUAL(exp.getSourceFiles().size(), 1)
  ABORT_IF(exp.getSourceFiles().size() != 1)
  TEST_STRING_EQUAL(exp.getSourceFiles()[0].getNameOfFile(), File::basename(fn_mzml))
  TEST_EQUAL(exp.getSourceFiles()[0].getChecksum().empty(), false)

  // the hash of the non-ASCII copy equals the hash of an ASCII-named copy
  std::string ascii_copy;
  NEW_TMP_FILE_EXT(ascii_copy, ".mzML")
  TEST_EQUAL(fsCopy(fn_mzml, ascii_copy), true)
  TEST_STRING_EQUAL(FileHandler::computeFileHash(fn_mzml), FileHandler::computeFileHash(ascii_copy))

  const std::string fn_out = dir + "/" + utf8(u8"\u8f93\u51fa \u00e4\u00f6\u00fc.mzML");
  FileHandler().storeExperiment(fn_out, exp);
  TEST_EQUAL(File::exists(fn_out), true)
  PeakMap exp2;
  FileHandler().loadExperiment(fn_out, exp2);
  TEST_EQUAL(exp2.size(), 1)
  ABORT_IF(exp2.size() != 1)
  TEST_EQUAL(exp2[0].size(), 5)
  TEST_EQUAL(File::remove(fn_out), true)
}
END_SECTION

START_SECTION([EXTRA] MzMLFile / FileHandler: load gzip and bzip2 compressed files)
{
  PeakMap exp_plain;
  MzMLFile().load(OPENMS_GET_TEST_DATA_PATH("MzMLFile_6_uncompressed.mzML"), exp_plain);
  TEST_EQUAL(exp_plain.empty(), false)

  TEST_EQUAL(fsCopy(OPENMS_GET_TEST_DATA_PATH("MzMLFile_6_uncompressed.mzML.gz"), fn_gz), true)
  TEST_EQUAL(fsCopy(OPENMS_GET_TEST_DATA_PATH("MzMLFile_6_uncompressed.mzML.bz2"), fn_bz2), true)

  // gzip
  PeakMap exp_gz;
  MzMLFile().load(fn_gz, exp_gz);
  TEST_EQUAL(exp_gz.size(), exp_plain.size())
  ABORT_IF(exp_gz.size() != exp_plain.size())
  for (Size s = 0; s < exp_plain.size(); ++s)
  {
    TEST_EQUAL(exp_gz[s].size(), exp_plain[s].size())
  }
  PeakMap exp_gz2;
  FileHandler().loadExperiment(fn_gz, exp_gz2);
  TEST_EQUAL(exp_gz2.size(), exp_plain.size())

  // bzip2
  PeakMap exp_bz2;
  MzMLFile().load(fn_bz2, exp_bz2);
  TEST_EQUAL(exp_bz2.size(), exp_plain.size())
  ABORT_IF(exp_bz2.size() != exp_plain.size())
  for (Size s = 0; s < exp_plain.size(); ++s)
  {
    TEST_EQUAL(exp_bz2[s].size(), exp_plain[s].size())
  }
  PeakMap exp_bz22;
  FileHandler().loadExperiment(fn_bz2, exp_bz22);
  TEST_EQUAL(exp_bz22.size(), exp_plain.size())

  // compressed writing (gzip) to a non-ASCII name, then reading back
  const std::string fn_gz_out = dir + "/" + utf8(u8"\u5199 \u00e4.mzML.gz");
  MzMLFile().store(fn_gz_out, exp_plain);
  const std::string magic = slurp(fn_gz_out).substr(0, 2);
  TEST_EQUAL(magic.size(), 2)
  ABORT_IF(magic.size() != 2)
  TEST_EQUAL(static_cast<int>(static_cast<unsigned char>(magic[0])), 0x1f)
  TEST_EQUAL(static_cast<int>(static_cast<unsigned char>(magic[1])), 0x8b)
  PeakMap exp_gz_out;
  MzMLFile().load(fn_gz_out, exp_gz_out);
  TEST_EQUAL(exp_gz_out.size(), exp_plain.size())
}
END_SECTION

START_SECTION([EXTRA] FASTAFile: store and load)
{
  std::vector<FASTAFile::FASTAEntry> entries;
  entries.emplace_back("P1", "first protein", "PEPTIDEK");
  entries.emplace_back("P2", "second protein", "ACDEFGHIKLMNPQRSTVWY");
  FASTAFile().store(fn_fasta, entries);
  TEST_EQUAL(File::exists(fn_fasta), true)

  std::vector<FASTAFile::FASTAEntry> loaded;
  FASTAFile().load(fn_fasta, loaded);
  TEST_EQUAL(loaded.size(), 2)
  ABORT_IF(loaded.size() != 2)
  TEST_STRING_EQUAL(loaded[0].identifier, "P1")
  TEST_STRING_EQUAL(loaded[0].sequence, "PEPTIDEK")
  TEST_STRING_EQUAL(loaded[1].identifier, "P2")
  TEST_STRING_EQUAL(loaded[1].sequence, "ACDEFGHIKLMNPQRSTVWY")
}
END_SECTION

START_SECTION([EXTRA] ParamXMLFile: store and load)
{
  Param p;
  p.setValue("int", 5, "an int");
  p.setValue("str", "value", "a string");
  ParamXMLFile().store(fn_ini, p);
  TEST_EQUAL(File::exists(fn_ini), true)

  Param p2;
  ParamXMLFile().load(fn_ini, p2);
  TEST_EQUAL(int(p2.getValue("int")), 5)
  TEST_STRING_EQUAL(p2.getValue("str").toString(), "value")
  // Only the file name is non-ASCII here. Non-ASCII parameter VALUES do not survive a round trip yet:
  // ParamXMLFile writes UTF-8 but declares encoding="ISO-8859-1" (a separate issue from #11043).
}
END_SECTION

START_SECTION([EXTRA] SqMassFile (SQLite): load / store / load)
{
  TEST_EQUAL(fsCopy(OPENMS_GET_TEST_DATA_PATH("SqliteMassFile_1.sqMass"), fn_sqmass), true)
  PeakMap exp_ref;
  SqMassFile().load(OPENMS_GET_TEST_DATA_PATH("SqliteMassFile_1.sqMass"), exp_ref);

  PeakMap exp;
  SqMassFile().load(fn_sqmass, exp);
  TEST_EQUAL(exp.getNrSpectra(), exp_ref.getNrSpectra())
  TEST_EQUAL(exp.getNrChromatograms(), exp_ref.getNrChromatograms())
  TEST_EQUAL(exp.getNrSpectra() + exp.getNrChromatograms() > 0, true)

  SqMassFile().store(fn_sqmass_copy, exp);
  TEST_EQUAL(File::exists(fn_sqmass_copy), true)
  PeakMap exp2;
  SqMassFile().load(fn_sqmass_copy, exp2);
  TEST_EQUAL(exp2.getNrSpectra(), exp_ref.getNrSpectra())
  TEST_EQUAL(exp2.getNrChromatograms(), exp_ref.getNrChromatograms())
}
END_SECTION

START_SECTION([EXTRA] FeatureMapArrowIO (Parquet): exportToParquet and importFromParquet)
{
  FeatureMap fm;
  Feature f;
  f.setRT(100.0);
  f.setMZ(500.25);
  f.setIntensity(1000.0f);
  f.setCharge(2);
  f.setUniqueId(1);
  fm.push_back(f);
  fm.setUniqueId(2);

  TEST_EQUAL(FeatureMapArrowIO::exportToParquet(fm, dir_parquet), true)
  TEST_EQUAL(File::isDirectory(dir_parquet), true)

  FeatureMap fm2;
  TEST_EQUAL(FeatureMapArrowIO::importFromParquet(dir_parquet, fm2), true)
  TEST_EQUAL(fm2.size(), 1)
  ABORT_IF(fm2.size() != 1)
  TEST_REAL_SIMILAR(fm2[0].getRT(), 100.0)
  TEST_REAL_SIMILAR(fm2[0].getMZ(), 500.25)
  TEST_EQUAL(fm2[0].getCharge(), 2)
}
END_SECTION

START_SECTION([EXTRA] MzIdentMLFile: load / store / load)
{
  const std::string fn_mzid = dir + "/" + utf8(u8"\u9274\u5b9a \u00e4.mzid");
  const std::string fn_mzid_copy = dir + "/" + utf8(u8"\u9274\u5b9a \u00f6 copy.mzid");
  TEST_EQUAL(fsCopy(OPENMS_GET_TEST_DATA_PATH("MzIdentMLFile_msgf_mini.mzid"), fn_mzid), true)

  std::vector<ProteinIdentification> proteins;
  PeptideIdentificationList peptides;
  MzIdentMLFile().load(fn_mzid, proteins, peptides);
  TEST_EQUAL(proteins.empty(), false)
  TEST_EQUAL(peptides.empty(), false)

  MzIdentMLFile().store(fn_mzid_copy, proteins, peptides);
  TEST_EQUAL(File::exists(fn_mzid_copy), true)
  std::vector<ProteinIdentification> proteins_copy;
  PeptideIdentificationList peptides_copy;
  MzIdentMLFile().load(fn_mzid_copy, proteins_copy, peptides_copy);
  TEST_EQUAL(proteins_copy.size(), proteins.size())
  TEST_EQUAL(peptides_copy.size(), peptides.size())
}
END_SECTION

START_SECTION([EXTRA] MzQCFile: load / store / load)
{
  const std::string fn_mzqc = dir + "/" + utf8(u8"\u8d28\u91cf \u00e4.mzQC");
  const std::string fn_mzqc_copy = dir + "/" + utf8(u8"\u8d28\u91cf \u00f6 copy.mzQC");
  TEST_EQUAL(fsCopy(OPENMS_GET_TEST_DATA_PATH("MzQCFile_intro_run.mzQC"), fn_mzqc), true)

  MzQC mzqc;
  MzQCFile().load(fn_mzqc, mzqc);
  TEST_EQUAL(mzqc.run_qualities.size(), 1)

  MzQCFile().store(fn_mzqc_copy, mzqc); // written to a temporary file next to it, which is then renamed
  TEST_EQUAL(File::exists(fn_mzqc_copy), true)
  MzQC mzqc_copy;
  MzQCFile().load(fn_mzqc_copy, mzqc_copy);
  TEST_EQUAL(mzqc_copy.run_qualities.size(), 1)
  TEST_STRING_EQUAL(mzqc_copy.description, mzqc.description)
}
END_SECTION

START_SECTION([EXTRA] ZipArchiveFile: zipDirectory / listEntries / unzipDirectory)
{
  // a directory with one file, both with non-ASCII names, packed into an archive with a non-ASCII name
  const std::string zip_source_dir = dir + "/" + utf8(u8"\u538b\u7f29 \u00e4");
  const std::string entry_name = utf8(u8"\u6587\u4ef6 \u00f6.txt");
  const std::string fn_zip = dir + "/" + utf8(u8"\u538b\u7f29 \u00fc.zip");
  TEST_EQUAL(File::makeDir(zip_source_dir), true)
  {
    std::ofstream os(to_path(zip_source_dir + "/" + entry_name), std::ios::binary);
    os << "zipped content";
  }
  ZipArchiveFile::zipDirectory(zip_source_dir, fn_zip);
  TEST_EQUAL(File::exists(fn_zip), true)

  const std::vector<std::string> entries = ZipArchiveFile::listEntries(fn_zip);
  TEST_EQUAL(entries.size(), 1)
  ABORT_IF(entries.size() != 1)
  TEST_STRING_EQUAL(entries[0], entry_name)

  std::unique_ptr<TempDir> unpack_dir;
  const std::string unpacked = ZipArchiveFile::unzipDirectory(fn_zip, unpack_dir);
  TEST_EQUAL(unpack_dir != nullptr, true)
  const std::string fn_unpacked = unpacked + "/" + entry_name;
  TEST_EQUAL(File::exists(fn_unpacked), true)
  std::ifstream is(to_path(fn_unpacked), std::ios::binary);
  std::string content;
  std::getline(is, content);
  TEST_STRING_EQUAL(content, "zipped content")
}
END_SECTION

START_SECTION([EXTRA] PathUtils::forExternalProgram / to_path: file names in the code page of the system)
{
  // ASCII names are the same in every code page
  TEST_STRING_EQUAL(PathUtils::forExternalProgram("C:/data/file 1.mzML"), "C:/data/file 1.mzML")
  TEST_STRING_EQUAL(PathUtils::forExternalProgram(""), "")

  // Thai, Hebrew and CJK characters: no ANSI code page has all of them, so the name stays UTF-8 everywhere
  const std::string mixed = utf8(u8"\u0e01\u05d0\u516d.txt");
  TEST_STRING_EQUAL(PathUtils::forExternalProgram(mixed), mixed)

  // "Mueller_aou" with umlauts: in the code page of the system on Windows (if it has them), UTF-8 elsewhere.
  // Both name the same file, also for OpenMS: it reads a name that is not UTF-8 in that code page.
  const std::string latin = utf8(u8"UnicodeFileNames_test_M\u00fcller_\u00e4\u00f6\u00fc.txt");
  const std::string latin_external = PathUtils::forExternalProgram(latin);
  TEST_EQUAL(to_path(latin_external) == to_path(latin), true)
  {
    std::ofstream os(to_path(latin));
    os << "content";
  }
  TEST_EQUAL(File::exists(latin), true)
  TEST_EQUAL(File::exists(latin_external), true)
  TEST_EQUAL(File::remove(latin), true)
#ifdef OPENMS_WINDOWSPLATFORM
  if (systemAnsiCodePage() == 1252) // Western European, e.g. on the CI machines
  {
    const std::string latin_1252 = "UnicodeFileNames_test_M\xFCller_\xE4\xF6\xFC.txt";
    TEST_STRING_EQUAL(latin_external, latin_1252)
    TEST_EQUAL(to_path(latin_1252) == to_path(latin), true)
  }
#else
  TEST_STRING_EQUAL(latin_external, latin)
#endif

  // bytes that are a file name in no encoding: no exception
  TEST_EQUAL(File::exists("UnicodeFileNames_test_\xFF\xFE\x81.txt"), false)
}
END_SECTION

START_SECTION([EXTRA] ExperimentalDesignFile: spectra file names of a design saved in the code page of the system)
{
  // "Probe_Mueller" with an umlaut exists next to the design; "Fehlt_Groesse" with umlaut and sharp s does not exist
  const std::string spectra_name = utf8(u8"Probe_M\u00fcller.mzML");
  const std::string missing_name = utf8(u8"Fehlt_Gr\u00f6\u00dfe.mzML");
  const std::string fn_spectra = dir + "/" + spectra_name;
  {
    std::ofstream os(to_path(fn_spectra));
    os << "content";
  }
  // The names as another program saves the design (e.g. Excel, as tab delimited text): on Windows in the ANSI
  // code page of the system (if that has the characters), as UTF-8 elsewhere.
  const std::string spectra_name_saved = PathUtils::forExternalProgram(spectra_name);
  const std::string missing_name_saved = PathUtils::forExternalProgram(missing_name);
#ifdef OPENMS_WINDOWSPLATFORM
  if (systemAnsiCodePage() == 1252) // Western European, e.g. on the CI machines
  {
    TEST_STRING_EQUAL(spectra_name_saved, "Probe_M\xFCller.mzML")
    TEST_STRING_EQUAL(missing_name_saved, "Fehlt_Gr\xF6\xDF" "e.mzML")
  }
#endif
  const std::string fn_design = dir + "/" + utf8(u8"\u8bbe\u8ba1 \u00e4.tsv");
  {
    std::ofstream os(to_path(fn_design), std::ios::binary);
    os << "Fraction_Group\tFraction\tSpectra_Filepath\tLabel\tSample\n"
       << "1\t1\t" << spectra_name_saved << "\t1\t1\n"
       << "2\t1\t" << missing_name_saved << "\t1\t2\n";
  }

  const ExperimentalDesign design = ExperimentalDesignFile::load(fn_design, false);
  const ExperimentalDesign::MSFileSection& files = design.getMSFileSection();
  TEST_EQUAL(files.size(), 2)
  ABORT_IF(files.size() != 2)
  // the file next to the design (in a directory with a non-ASCII name) is found ...
  TEST_EQUAL(File::exists(files[0].path), true)
  TEST_EQUAL(to_path(files[0].path) == to_path(fn_spectra), true)
  // ... and both names are UTF-8, as the tools compare them with the names of their input files
  TEST_STRING_EQUAL(File::basename(files[0].path), spectra_name)
  TEST_STRING_EQUAL(files[1].path, missing_name)

  // with required spectra files, the missing one is reported
  TEST_EXCEPTION(Exception::ParseError, ExperimentalDesignFile::load(fn_design, true))
}
END_SECTION

START_SECTION([EXTRA] cleanup)
{
  TEST_EQUAL(File::removeDirRecursively(dir), true)
  TEST_EQUAL(File::exists(dir), false)
  removeTestDir(); // in case the above failed
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
END_TEST
