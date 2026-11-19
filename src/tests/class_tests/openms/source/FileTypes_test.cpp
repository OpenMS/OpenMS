// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Stephan Aiche, Andreas Bertsch, Marc Sturm, Chris Bielow $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

///////////////////////////

#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/FORMAT/FileTypes.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>

#include <map>
#include <string>
#include <vector>


///////////////////////////

START_TEST(FileHandler, "Id")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

using namespace OpenMS;
using namespace std;

START_SECTION((static std::string typeToName(Type type)))
{
  TEST_EQUAL(FileTypes::typeToName(FileTypes::UNKNOWN), "unknown");
  TEST_EQUAL(FileTypes::typeToName(FileTypes::DTA), "dta");
  TEST_EQUAL(FileTypes::typeToName(FileTypes::DTA2D), "dta2d");
  TEST_EQUAL(FileTypes::typeToName(FileTypes::MZDATA), "mzData");
  TEST_EQUAL(FileTypes::typeToName(FileTypes::MZXML), "mzXML");
  TEST_EQUAL(FileTypes::typeToName(FileTypes::MZML), "mzML");
  TEST_EQUAL(FileTypes::typeToName(FileTypes::FEATUREXML), "featureXML");
  TEST_EQUAL(FileTypes::typeToName(FileTypes::IDXML), "idXML");
  TEST_EQUAL(FileTypes::typeToName(FileTypes::CONSENSUSXML), "consensusXML");
  TEST_EQUAL(FileTypes::typeToName(FileTypes::TRANSFORMATIONXML), "trafoXML");
  TEST_EQUAL(FileTypes::typeToName(FileTypes::INI), "ini");
  TEST_EQUAL(FileTypes::typeToName(FileTypes::TOPPAS), "toppas");
  TEST_EQUAL(FileTypes::typeToName(FileTypes::PNG), "png");
  TEST_EQUAL(FileTypes::typeToName(FileTypes::TXT), "txt");
  TEST_EQUAL(FileTypes::typeToName(FileTypes::CSV), "csv");
  TEST_EQUAL(FileTypes::typeToName(FileTypes::MZTAB), "mzTab");

  // try them all, just to make sure they are all there
  for (int i = 0; i < (int)FileTypes::SIZE_OF_TYPE; ++i)
  {
    TEST_EQUAL(FileTypes::nameToType(FileTypes::typeToName(FileTypes::Type(i))), FileTypes::Type(i));
  }
}
END_SECTION

START_SECTION((static Type nameToType(const std::string& name)))
  TEST_EQUAL(FileTypes::typeToDescription(FileTypes::DTA2D), "dta2d raw data file");
  TEST_EQUAL(FileTypes::typeToDescription(FileTypes::UNKNOWN), "unknown file extension");
END_SECTION


START_SECTION((static Type nameToType(const std::string& name)))
{
  TEST_EQUAL(FileTypes::UNKNOWN, FileTypes::nameToType("unknown"));
  TEST_EQUAL(FileTypes::DTA, FileTypes::nameToType("dta"));
  TEST_EQUAL(FileTypes::DTA2D, FileTypes::nameToType("dta2d"));
  TEST_EQUAL(FileTypes::MZDATA, FileTypes::nameToType("mzData"));
  TEST_EQUAL(FileTypes::MZXML, FileTypes::nameToType("mzXML"));
  TEST_EQUAL(FileTypes::FEATUREXML, FileTypes::nameToType("featureXML"));
  TEST_EQUAL(FileTypes::IDXML, FileTypes::nameToType("idXmL")); // case-insensitivity
  TEST_EQUAL(FileTypes::CONSENSUSXML, FileTypes::nameToType("consensusXML"));
  TEST_EQUAL(FileTypes::MGF, FileTypes::nameToType("mgf"));
  TEST_EQUAL(FileTypes::INI, FileTypes::nameToType("ini"));
  TEST_EQUAL(FileTypes::TOPPAS, FileTypes::nameToType("toppas"));
  TEST_EQUAL(FileTypes::TRANSFORMATIONXML, FileTypes::nameToType("trafoXML"));
  TEST_EQUAL(FileTypes::MZML, FileTypes::nameToType("mzML"));
  TEST_EQUAL(FileTypes::IMZML, FileTypes::nameToType("imzML"));
  TEST_EQUAL(FileTypes::MS2, FileTypes::nameToType("ms2"));
  TEST_EQUAL(FileTypes::PEPXML, FileTypes::nameToType("pepXML"));
  TEST_EQUAL(FileTypes::PROTXML, FileTypes::nameToType("protXML"));
  TEST_EQUAL(FileTypes::MZIDENTML, FileTypes::nameToType("mzid"));
  TEST_EQUAL(FileTypes::GELML, FileTypes::nameToType("gelML"));
  TEST_EQUAL(FileTypes::TRAML, FileTypes::nameToType("traML"));
  TEST_EQUAL(FileTypes::MSP, FileTypes::nameToType("msp"));
  TEST_EQUAL(FileTypes::OMSSAXML, FileTypes::nameToType("omssaXML"));
  TEST_EQUAL(FileTypes::PNG, FileTypes::nameToType("png"));
  TEST_EQUAL(FileTypes::XMASS, FileTypes::nameToType("fid"));
  TEST_EQUAL(FileTypes::TSV, FileTypes::nameToType("tsv"));
  TEST_EQUAL(FileTypes::PEPLIST, FileTypes::nameToType("peplist"));
  TEST_EQUAL(FileTypes::HARDKLOER, FileTypes::nameToType("hardkloer"));
  TEST_EQUAL(FileTypes::KROENIK, FileTypes::nameToType("kroenik"));
  TEST_EQUAL(FileTypes::FASTA, FileTypes::nameToType("fasta"));
  TEST_EQUAL(FileTypes::PEFF, FileTypes::nameToType("peff"));
  TEST_EQUAL(FileTypes::EDTA, FileTypes::nameToType("edta"));
  TEST_EQUAL(FileTypes::CSV, FileTypes::nameToType("csv"));
  TEST_EQUAL(FileTypes::TXT, FileTypes::nameToType("txt"));
  TEST_EQUAL(FileTypes::PARQUET, FileTypes::nameToType("parquet"));
  TEST_EQUAL(FileTypes::PARQUET, FileTypes::nameToType("pqt")); // Test alternate extension
  TEST_EQUAL(FileTypes::nameToType("idparquet"), FileTypes::IDPARQUET);
  TEST_EQUAL(FileTypes::nameToType("IDPARQUET"), FileTypes::IDPARQUET);
  TEST_STRING_EQUAL(FileTypes::typeToName(FileTypes::IDPARQUET), "idparquet");
  TEST_EQUAL(FileTypes::nameToType("featureparquet"), FileTypes::FEATUREPARQUET);
  TEST_EQUAL(FileTypes::nameToType("FEATUREPARQUET"), FileTypes::FEATUREPARQUET);
  TEST_STRING_EQUAL(FileTypes::typeToName(FileTypes::FEATUREPARQUET), "featureparquet");
  TEST_EQUAL(FileTypes::nameToType("consensusparquet"), FileTypes::CONSENSUSPARQUET);
  TEST_EQUAL(FileTypes::nameToType("CONSENSUSPARQUET"), FileTypes::CONSENSUSPARQUET);
  TEST_STRING_EQUAL(FileTypes::typeToName(FileTypes::CONSENSUSPARQUET), "consensusparquet");
  TEST_EQUAL(FileTypes::nameToType("xipm"), FileTypes::PEAKMAPPARQUET);
  TEST_STRING_EQUAL(FileTypes::typeToName(FileTypes::PEAKMAPPARQUET), "xipm");
  TEST_EQUAL(FileTypes::typeToName(FileTypes::BRUKER_TDF), "d");
  TEST_EQUAL(FileTypes::BRUKER_TDF, FileTypes::nameToType("d"));
  TEST_STRING_EQUAL(FileTypes::typeToName(FileTypes::WIFF), "wiff");
  TEST_EQUAL(FileTypes::WIFF, FileTypes::nameToType("wiff"));
  TEST_EQUAL(FileTypes::WIFF, FileTypes::nameToType("WIFF"));
  TEST_STRING_EQUAL(FileTypes::typeToDescription(FileTypes::WIFF), "SCIEX WIFF (TripleTOF) raw data file");
  TEST_STRING_EQUAL(FileTypes::typeToMZML(FileTypes::WIFF), "ABI WIFF format");
  // the .wiff.scan companion is not a type of its own
  TEST_EQUAL(FileTypes::UNKNOWN, FileTypes::nameToType("wiff.scan"));

  TEST_EQUAL(FileTypes::UNKNOWN, FileTypes::nameToType("somethingunknown"));

  // registered aliases resolve to the same type as the preferred extension, case-insensitively
  TEST_EQUAL(FileTypes::FASTA, FileTypes::nameToType("fa"));
  TEST_EQUAL(FileTypes::FASTA, FileTypes::nameToType("faa"));
  TEST_EQUAL(FileTypes::FASTA, FileTypes::nameToType("FaA"));
  TEST_EQUAL(FileTypes::PEPXML, FileTypes::nameToType("pep.xml"));
  TEST_EQUAL(FileTypes::PEPXML, FileTypes::nameToType("PEP.XML"));
  TEST_EQUAL(FileTypes::PROTXML, FileTypes::nameToType("prot.xml"));
  TEST_EQUAL(FileTypes::PARQUET, FileTypes::nameToType("PQT"));
  // CSV and TSV stay distinct types; having aliases does not merge formats
  TEST_NOT_EQUAL(FileTypes::nameToType("csv"), FileTypes::nameToType("tsv"));
}
END_SECTION

START_SECTION((static std::vector<std::string> typeToExtensions(Type type)))
{
  // preferred extension first, aliases after
  TEST_EQUAL(FileTypes::typeToExtensions(FileTypes::FASTA) == std::vector<std::string>({"fasta", "fa", "faa"}), true);
  TEST_EQUAL(FileTypes::typeToExtensions(FileTypes::PEPXML) == std::vector<std::string>({"pepXML", "pep.xml"}), true);
  TEST_EQUAL(FileTypes::typeToExtensions(FileTypes::PROTXML) == std::vector<std::string>({"protXML", "prot.xml"}), true);
  TEST_EQUAL(FileTypes::typeToExtensions(FileTypes::PARQUET) == std::vector<std::string>({"parquet", "pqt"}), true);
  // a type without aliases yields just its preferred extension
  TEST_EQUAL(FileTypes::typeToExtensions(FileTypes::MZML) == std::vector<std::string>({"mzML"}), true);

  // every type is covered, the first entry always matches typeToName(), and every extension round-trips
  for (int i = 0; i < (int)FileTypes::SIZE_OF_TYPE; ++i)
  {
    const FileTypes::Type type = FileTypes::Type(i);
    const std::vector<std::string> exts = FileTypes::typeToExtensions(type);
    TEST_EQUAL(exts.empty(), false);
    TEST_STRING_EQUAL(exts.front(), FileTypes::typeToName(type));
    for (const auto& ext : exts)
    {
      TEST_EQUAL(FileTypes::nameToType(ext), type);
    }
  }

  // no extension may be claimed by two types, otherwise filename matching would be ambiguous
  std::map<std::string, FileTypes::Type> seen;
  for (int i = 0; i < (int)FileTypes::SIZE_OF_TYPE; ++i)
  {
    for (const auto& ext : FileTypes::typeToExtensions(FileTypes::Type(i)))
    {
      const std::string key = StringUtils::toLowered(ext);
      TEST_EQUAL(seen.find(key) == seen.end(), true);
      if (seen.find(key) != seen.end())
      {
        std::cerr << "extension '" << ext << "' is claimed by two types" << std::endl;
      }
      seen[key] = FileTypes::Type(i);
    }
  }
}
END_SECTION

START_SECTION(([EXTRA] isDirectoryType))
{
  TEST_TRUE(FileTypes::isDirectoryType(FileTypes::IDPARQUET));
  TEST_TRUE(FileTypes::isDirectoryType(FileTypes::FEATUREPARQUET));
  TEST_TRUE(FileTypes::isDirectoryType(FileTypes::CONSENSUSPARQUET));
  TEST_TRUE(FileTypes::isDirectoryType(FileTypes::BRUKER_TDF));
  TEST_FALSE(FileTypes::isDirectoryType(FileTypes::IDXML));
  TEST_FALSE(FileTypes::isDirectoryType(FileTypes::PARQUET));
  TEST_FALSE(FileTypes::isDirectoryType(FileTypes::WIFF));
  TEST_FALSE(FileTypes::isDirectoryType(FileTypes::UNKNOWN));
}
END_SECTION

START_SECTION([EXTRA] FileTypes::FileTypeList)
  FileTypeList list({ FileTypes::MZML, FileTypes::BZ2 });
  TEST_EQUAL(list.contains(FileTypes::MZML), true);
  TEST_EQUAL(list.contains(FileTypes::BZ2), true);
  TEST_EQUAL(list.contains(FileTypes::MZDATA), false);

  TEST_EQUAL(list.toFileDialogFilter(FilterLayout::BOTH, true), "all readable files (*.mzML *.bz2);;mzML raw data file (*.mzML);;bzip2 compressed file (*.bz2);;all files (*)")
  TEST_EQUAL(list.toFileDialogFilter(FilterLayout::COMPACT, true), "all readable files (*.mzML *.bz2);;all files (*)")
  TEST_EQUAL(list.toFileDialogFilter(FilterLayout::ONE_BY_ONE, true), "mzML raw data file (*.mzML);;bzip2 compressed file (*.bz2);;all files (*)")
  TEST_EQUAL(list.toFileDialogFilter(FilterLayout::BOTH, false), "all readable files (*.mzML *.bz2);;mzML raw data file (*.mzML);;bzip2 compressed file (*.bz2)")

  // testing Type FileTypeList::fromFileDialogFilter(const std::string& filter, const Type fallback = Type::UNKNOWN) const
  TEST_EQUAL(list.fromFileDialogFilter("all readable files (*.mzML *.bz2)"), FileTypes::UNKNOWN);
  TEST_EQUAL(list.fromFileDialogFilter("all files (*)"), FileTypes::UNKNOWN);
  TEST_EQUAL(list.fromFileDialogFilter("mzML raw data file (*.mzML)"), FileTypes::MZML);
  TEST_EQUAL(list.fromFileDialogFilter("bzip2 compressed file (*.bz2)"), FileTypes::BZ2);
  TEST_EXCEPTION(Exception::ElementNotFound, list.fromFileDialogFilter("not a valid filter"));
  // with default
  TEST_EQUAL(list.fromFileDialogFilter("all readable files (*.mzML *.bz2)", FileTypes::CONSENSUSXML), FileTypes::CONSENSUSXML);
  TEST_EQUAL(list.fromFileDialogFilter("all files (*)", FileTypes::CONSENSUSXML), FileTypes::CONSENSUSXML);
  TEST_EQUAL(list.fromFileDialogFilter("mzML raw data file (*.mzML)", FileTypes::CONSENSUSXML), FileTypes::MZML);
  TEST_EQUAL(list.fromFileDialogFilter("bzip2 compressed file (*.bz2)", FileTypes::CONSENSUSXML), FileTypes::BZ2);
  TEST_EXCEPTION(Exception::ElementNotFound, list.fromFileDialogFilter("not a valid filter", FileTypes::CONSENSUSXML));

  END_SECTION

START_SECTION((static bool sameFormat(const std::string& lhs, const std::string& rhs)))
{
  // a preferred extension and its aliases denote the same format, in either order, any case
  TEST_TRUE(FileTypes::sameFormat("fasta", "fa"))
  TEST_TRUE(FileTypes::sameFormat("fa", "fasta"))
  TEST_TRUE(FileTypes::sameFormat("FaA", "FASTA"))
  TEST_TRUE(FileTypes::sameFormat("pep.xml", "pepXML"))
  TEST_TRUE(FileTypes::sameFormat("pqt", "parquet"))
  TEST_TRUE(FileTypes::sameFormat("mzML", "mzml"))

  // distinct formats stay distinct, even when they share an extension family
  TEST_FALSE(FileTypes::sameFormat("csv", "tsv"))
  TEST_FALSE(FileTypes::sameFormat("fasta", "mzML"))
  TEST_FALSE(FileTypes::sameFormat("pepXML", "protXML"))
  TEST_FALSE(FileTypes::sameFormat("pep.xml", "xml"))

  // two unrecognized extensions must not collapse into equal-because-both-UNKNOWN
  TEST_FALSE(FileTypes::sameFormat("customA", "customB"))
  TEST_FALSE(FileTypes::sameFormat("customA", "fasta"))
  // but a custom extension still matches its own spelling, case-insensitively
  TEST_TRUE(FileTypes::sameFormat("customA", "customA"))
  TEST_TRUE(FileTypes::sameFormat("customA", "CUSTOMA"))
}
END_SECTION

START_SECTION((file dialog filters list every accepted extension))
{
  // ONE_BY_ONE: each type gets one filter naming all its extensions, preferred first
  const FileTypeList fasta_only({FileTypes::FASTA});
  const std::string one = fasta_only.toFileDialogFilter(FilterLayout::ONE_BY_ONE, false);
  TEST_STRING_EQUAL(one, "FASTA file (*.fasta *.fa *.faa)")

  // COMPACT: the combined filter lists them too
  const std::string compact = fasta_only.toFileDialogFilter(FilterLayout::COMPACT, false);
  TEST_STRING_EQUAL(compact, "all readable files (*.fasta *.fa *.faa)")

  // a type without aliases is unchanged
  const FileTypeList mzml_only({FileTypes::MZML});
  TEST_STRING_EQUAL(mzml_only.toFileDialogFilter(FilterLayout::ONE_BY_ONE, false), "mzML raw data file (*.mzML)")

  // the filter must round-trip back to its type, or save dialogs cannot resolve the chosen filter
  const FileTypeList several({FileTypes::FASTA, FileTypes::MZML, FileTypes::PEPXML});
  for (const auto& t : several.getTypes())
  {
    const std::string filter = FileTypes::typeToDescription(t) + " (*." + ListUtils::concatenate(FileTypes::typeToExtensions(t), " *.") + ")";
    TEST_EQUAL(several.fromFileDialogFilter(filter), t)
  }

  // 'all files (*)' stays ambiguous and yields the fallback
  TEST_EQUAL(several.fromFileDialogFilter("all files (*)", FileTypes::MZML), FileTypes::MZML)
}
END_SECTION

START_SECTION((static bool supportsCompressedReading(Type type, Type compression)))
{
  // XML-based readers decompress transparently through XMLFile/CompressedInputSource, all three containers
  for (auto comp : {FileTypes::GZ, FileTypes::BZ2, FileTypes::ZIP})
  {
    TEST_TRUE(FileTypes::supportsCompressedReading(FileTypes::MZML, comp))
    TEST_TRUE(FileTypes::supportsCompressedReading(FileTypes::FEATUREXML, comp))
    TEST_TRUE(FileTypes::supportsCompressedReading(FileTypes::IDXML, comp))
    TEST_TRUE(FileTypes::supportsCompressedReading(FileTypes::PEPXML, comp))
    // generic '.xml' is read through UniProtXMLFile; UniPEFF declares 'xml' and documents '.xml.gz'
    TEST_TRUE(FileTypes::supportsCompressedReading(FileTypes::XML, comp))

    // non-XML readers do not: a '.mgf.gz' resolves to MGF by name but nothing can read it
    TEST_FALSE(FileTypes::supportsCompressedReading(FileTypes::MGF, comp))
    TEST_FALSE(FileTypes::supportsCompressedReading(FileTypes::MSP, comp))
    TEST_FALSE(FileTypes::supportsCompressedReading(FileTypes::FASTA, comp))
    TEST_FALSE(FileTypes::supportsCompressedReading(FileTypes::CSV, comp))
    TEST_FALSE(FileTypes::supportsCompressedReading(FileTypes::PARQUET, comp))
    TEST_FALSE(FileTypes::supportsCompressedReading(FileTypes::UNKNOWN, comp))
  }

  // Bruker and Thermo are the exceptions: their readers unpack '.d.zip' and '.raw.zip' but have no gzip/bzip2 path
  for (auto type : {FileTypes::BRUKER_TDF, FileTypes::RAW})
  {
    TEST_TRUE(FileTypes::supportsCompressedReading(type, FileTypes::ZIP))
    TEST_FALSE(FileTypes::supportsCompressedReading(type, FileTypes::GZ))
    TEST_FALSE(FileTypes::supportsCompressedReading(type, FileTypes::BZ2))
  }

  // SCIEX .wiff needs its .wiff.scan next to it, so no compressed form is read
  for (auto comp : {FileTypes::ZIP, FileTypes::GZ, FileTypes::BZ2})
  {
    TEST_FALSE(FileTypes::supportsCompressedReading(FileTypes::WIFF, comp))
  }

  // a non-compression type is never a container
  TEST_FALSE(FileTypes::supportsCompressedReading(FileTypes::MZML, FileTypes::MZML))
  TEST_FALSE(FileTypes::supportsCompressedReading(FileTypes::MZML, FileTypes::UNKNOWN))
}
END_SECTION

START_SECTION((static bool supportsCompressedWriting(Type type, Type compression)))
{
  // XMLFile::save_ writes gzip and bzip2 for the formats it stores, but no ZIP archive
  for (auto type : {FileTypes::MZML, FileTypes::MZXML, FileTypes::MZDATA, FileTypes::FEATUREXML, FileTypes::CONSENSUSXML,
                    FileTypes::TRAML, FileTypes::MZIDENTML, FileTypes::XQUESTXML})
  {
    TEST_TRUE(FileTypes::supportsCompressedWriting(type, FileTypes::GZ))
    TEST_TRUE(FileTypes::supportsCompressedWriting(type, FileTypes::BZ2))
    TEST_FALSE(FileTypes::supportsCompressedWriting(type, FileTypes::ZIP))
  }

  // readable compressed, but written through a plain stream: a compressed name would hold plain text
  for (auto comp : {FileTypes::GZ, FileTypes::BZ2, FileTypes::ZIP})
  {
    TEST_FALSE(FileTypes::supportsCompressedWriting(FileTypes::IDXML, comp))
    TEST_FALSE(FileTypes::supportsCompressedWriting(FileTypes::TRANSFORMATIONXML, comp))
    TEST_FALSE(FileTypes::supportsCompressedWriting(FileTypes::PEPXML, comp))
    TEST_FALSE(FileTypes::supportsCompressedWriting(FileTypes::INI, comp))
    TEST_FALSE(FileTypes::supportsCompressedWriting(FileTypes::MGF, comp))
    TEST_FALSE(FileTypes::supportsCompressedWriting(FileTypes::TSV, comp))
    TEST_FALSE(FileTypes::supportsCompressedWriting(FileTypes::PEFF, comp))
    TEST_FALSE(FileTypes::supportsCompressedWriting(FileTypes::IDPARQUET, comp))
    TEST_FALSE(FileTypes::supportsCompressedWriting(FileTypes::UNKNOWN, comp))
  }

  // an OSWPQ bundle is always written as a ZIP archive, so '.oswpq.zip' is fine and '.oswpq.gz' is not
  TEST_TRUE(FileTypes::supportsCompressedWriting(FileTypes::OSWPQ, FileTypes::ZIP))
  TEST_FALSE(FileTypes::supportsCompressedWriting(FileTypes::OSWPQ, FileTypes::GZ))
  TEST_FALSE(FileTypes::supportsCompressedWriting(FileTypes::OSWPQ, FileTypes::BZ2))

  // a non-compression type is never a container
  TEST_FALSE(FileTypes::supportsCompressedWriting(FileTypes::MZML, FileTypes::MZML))
  TEST_FALSE(FileTypes::supportsCompressedWriting(FileTypes::MZML, FileTypes::UNKNOWN))
}
END_SECTION

  START_SECTION(static FileTypes::FileTypeList typesWithProperties(const std::vector<FileProperties>& features))
  {
    std::vector<FileTypes::FileProperties> f;
    f.push_back(FileTypes::FileProperties::READABLE);
    FileTypeList g = FileTypeList::typesWithProperties(f);
    TEST_EQUAL(g.contains(FileTypes::PEAKMAPPARQUET), true);
    TEST_EQUAL(g.contains(FileTypes::WIFF), true);
    TEST_EQUAL(g.getTypes().size(), 52); // YAML is WRITEABLE-only, so the readable count includes xipm, mzPeak and SCIEX WIFF
    // Test that empty filter returns the full list, equal to the list of known file types
    TEST_EQUAL(FileTypeList::typesWithProperties({}).size(),static_cast<size_t>(FileTypes::Type::SIZE_OF_TYPE));
    // Check that we don't have duplicate Types in our type_with_annotation__
    vector<FileTypes::Type> vec = FileTypeList::typesWithProperties({});
    sort(vec.begin(),vec.end());
    auto it = std::unique(vec.begin(), vec.end());
    TEST_TRUE(it ==vec.end());
  }
  END_SECTION

END_TEST
