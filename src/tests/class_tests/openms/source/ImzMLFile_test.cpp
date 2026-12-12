// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Aditya Sarna, Patrick Boschmann $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/FORMAT/ImzMLFile.h>
#include <OpenMS/FORMAT/MzMLFile.h>
#include <OpenMS/IONMOBILITY/IMDataConverter.h>
#include <OpenMS/IONMOBILITY/IMTypes.h>
#include <OpenMS/KERNEL/OnDiscImzMLExperiment.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/KERNEL/MSSpectrum.h>
#include <OpenMS/KERNEL/Peak1D.h>
#include <OpenMS/IMAGING/MSImagingExperiment.h>
#include <OpenMS/IMAGING/MSImagingGeometry.h>
#include <OpenMS/IMAGING/MSImagingRegion.h>
#include <OpenMS/IMAGING/IonImage.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/FORMAT/OPTIONS/PeakFileOptions.h>
#include <OpenMS/METADATA/Instrument.h>
#include <OpenMS/DATASTRUCTURES/DRange.h>

#include <fstream>
#include <iterator>
#include <limits>
#include <cstdio>
#include <sstream>

using namespace OpenMS;
using namespace std;

namespace
{
  MSExperiment loadImzMLExperiment_(const std::string& path,
                                    const PeakFileOptions& opts = PeakFileOptions())
  {
    ImzMLFile f;
    f.setOptions(opts);
    MSImagingExperiment img;
    f.load(path, img);
    return img.getMSExperiment();
  }

  MSSpectrum makePixelSpectrum_(Int x, Int y, double mz, float intensity)
  {
    MSSpectrum spec;
    spec.push_back(Peak1D(mz, intensity));
    spec.setMetaValue("coordinate_x", x);
    spec.setMetaValue("coordinate_y", y);
    spec.setMetaValue("coordinate_z", 1);
    return spec;
  }

  void writeMissingPixelCoordImzML_(const std::string& imzml_path)
  {
    std::string ibd_path = imzml_path;
    std::string lower = imzml_path;
    StringUtils::toLower(lower);
    if (StringUtils::hasSuffix(lower, ".imzml"))
    {
      ibd_path = imzml_path.substr(0, imzml_path.size() - 6) + ".ibd";
    }
    else
    {
      ibd_path = imzml_path + ".ibd";
    }

    std::ofstream ibd(ibd_path.c_str(), std::ios::binary);
    if (!ibd.good())
    {
      throw Exception::UnableToCreateFile(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, ibd_path);
    }

    std::ofstream xml(imzml_path.c_str());
    if (!xml.good())
    {
      throw Exception::UnableToCreateFile(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, imzml_path);
    }
    xml << "<?xml version=\"1.0\" encoding=\"utf-8\"?>\n"
        << "<mzML xmlns=\"http://psi.hupo.org/ms/mzml\" version=\"1.1.0\">\n"
        << "  <cvList count=\"2\">\n"
        << "    <cv id=\"MS\" fullName=\"MS\" version=\"1.0\" URI=\"\"/>\n"
        << "    <cv id=\"IMS\" fullName=\"Imaging MS Ontology\" version=\"1.1.0\" URI=\"\"/>\n"
        << "  </cvList>\n"
        << "  <fileDescription><fileContent>\n"
        << "    <cvParam accession=\"IMS:1000030\" name=\"continuous\" value=\"\"/>\n"
        << "  </fileContent></fileDescription>\n"
        << "  <referenceableParamGroupList count=\"1\">\n"
        << "    <referenceableParamGroup id=\"mzArray\">\n"
        << "      <cvParam accession=\"MS:1000514\" name=\"m/z array\" value=\"\"/>\n"
        << "    </referenceableParamGroup>\n"
        << "  </referenceableParamGroupList>\n"
        << "  <softwareList count=\"1\"><software id=\"sw1\" version=\"1\">\n"
        << "    <cvParam accession=\"MS:1000799\" name=\"custom unreleased software tool\" value=\"test\"/>\n"
        << "  </software></softwareList>\n"
        << "  <instrumentConfigurationList count=\"1\">\n"
        << "    <instrumentConfiguration id=\"IC1\">\n"
        << "      <cvParam accession=\"MS:1000031\" name=\"instrument model\" value=\"test\"/>\n"
        << "    </instrumentConfiguration>\n"
        << "  </instrumentConfigurationList>\n"
        << "  <dataProcessingList count=\"1\">\n"
        << "    <dataProcessing id=\"dp1\"><processingMethod order=\"1\" softwareRef=\"sw1\">\n"
        << "      <cvParam accession=\"MS:1000544\" name=\"Conversion to imzML\" value=\"\"/>\n"
        << "    </processingMethod></dataProcessing>\n"
        << "  </dataProcessingList>\n"
        << "  <run defaultInstrumentConfigurationRef=\"IC1\">\n"
        << "    <spectrumList count=\"1\" defaultDataProcessingRef=\"dp1\">\n"
        << "      <spectrum index=\"0\" id=\"spectrum=1\" defaultArrayLength=\"0\">\n"
        << "        <scanList count=\"1\">\n"
        << "          <scan instrumentConfigurationRef=\"IC1\"/>\n"
        << "        </scanList>\n"
        << "        <binaryDataArrayList count=\"0\"/>\n"
        << "      </spectrum>\n"
        << "    </spectrumList>\n"
        << "  </run>\n"
        << "</mzML>\n";
  }

  void writeDuplicatePixelImzML_(const std::string& imzml_path)
  {
    std::string ibd_path = imzml_path;
    std::string lower = imzml_path;
    StringUtils::toLower(lower);
    if (StringUtils::hasSuffix(lower, ".imzml"))
    {
      ibd_path = imzml_path.substr(0, imzml_path.size() - 6) + ".ibd";
    }
    else
    {
      ibd_path = imzml_path + ".ibd";
    }

    std::ofstream ibd(ibd_path.c_str(), std::ios::binary);
    if (!ibd.good())
    {
      throw Exception::UnableToCreateFile(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, ibd_path);
    }

    auto writeSpectrum = [](std::ofstream& xml, Size index, uint32_t x, uint32_t y)
    {
      xml << "      <spectrum index=\"" << index << "\" id=\"spectrum=" << (index + 1)
          << "\" defaultArrayLength=\"0\">\n"
          << "        <scanList count=\"1\">\n"
          << "          <scan instrumentConfigurationRef=\"IC1\">\n"
          << "            <cvParam accession=\"IMS:1000050\" name=\"position x\" value=\"" << x << "\"/>\n"
          << "            <cvParam accession=\"IMS:1000051\" name=\"position y\" value=\"" << y << "\"/>\n"
          << "            <cvParam accession=\"IMS:1000052\" name=\"position z\" value=\"1\"/>\n"
          << "          </scan>\n"
          << "        </scanList>\n"
          << "        <binaryDataArrayList count=\"0\"/>\n"
          << "      </spectrum>\n";
    };

    std::ofstream xml(imzml_path.c_str());
    if (!xml.good())
    {
      throw Exception::UnableToCreateFile(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, imzml_path);
    }
    xml << "<?xml version=\"1.0\" encoding=\"utf-8\"?>\n"
        << "<mzML xmlns=\"http://psi.hupo.org/ms/mzml\" version=\"1.1.0\">\n"
        << "  <cvList count=\"2\">\n"
        << "    <cv id=\"MS\" fullName=\"MS\" version=\"1.0\" URI=\"\"/>\n"
        << "    <cv id=\"IMS\" fullName=\"Imaging MS Ontology\" version=\"1.1.0\" URI=\"\"/>\n"
        << "  </cvList>\n"
        << "  <fileDescription><fileContent>\n"
        << "    <cvParam accession=\"IMS:1000030\" name=\"continuous\" value=\"\"/>\n"
        << "  </fileContent></fileDescription>\n"
        << "  <referenceableParamGroupList count=\"1\">\n"
        << "    <referenceableParamGroup id=\"mzArray\">\n"
        << "      <cvParam accession=\"MS:1000514\" name=\"m/z array\" value=\"\"/>\n"
        << "    </referenceableParamGroup>\n"
        << "  </referenceableParamGroupList>\n"
        << "  <softwareList count=\"1\"><software id=\"sw1\" version=\"1\">\n"
        << "    <cvParam accession=\"MS:1000799\" name=\"custom unreleased software tool\" value=\"test\"/>\n"
        << "  </software></softwareList>\n"
        << "  <instrumentConfigurationList count=\"1\">\n"
        << "    <instrumentConfiguration id=\"IC1\">\n"
        << "      <cvParam accession=\"MS:1000031\" name=\"instrument model\" value=\"test\"/>\n"
        << "    </instrumentConfiguration>\n"
        << "  </instrumentConfigurationList>\n"
        << "  <dataProcessingList count=\"1\">\n"
        << "    <dataProcessing id=\"dp1\"><processingMethod order=\"1\" softwareRef=\"sw1\">\n"
        << "      <cvParam accession=\"MS:1000544\" name=\"Conversion to imzML\" value=\"\"/>\n"
        << "    </processingMethod></dataProcessing>\n"
        << "  </dataProcessingList>\n"
        << "  <run defaultInstrumentConfigurationRef=\"IC1\">\n"
        << "    <spectrumList count=\"2\" defaultDataProcessingRef=\"dp1\">\n";
    writeSpectrum(xml, 0, 1, 1);
    writeSpectrum(xml, 1, 1, 1);
    xml << "    </spectrumList>\n"
        << "  </run>\n"
        << "</mzML>\n";
  }

  /// Insert a compression cvParam into the mzArray and intensityArray groups.
  bool injectCompressionOnMzIntGroups_(const std::string& imzml_path,
                                       const std::string& accession,
                                       const std::string& name)
  {
    std::ifstream in(imzml_path.c_str());
    std::string content((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    in.close();
    const std::string line = "\t\t\t<cvParam cvRef=\"MS\" accession=\"" + accession + "\" name=\"" + name + "\"/>\n";
    auto inject = [&](const std::string& id) -> bool {
      const std::string open = "<referenceableParamGroup id=\"" + id + "\">";
      const std::string::size_type start = content.find(open);
      if (start == std::string::npos)
      {
        return false;
      }
      const std::string::size_type end = content.find("</referenceableParamGroup>", start);
      if (end == std::string::npos)
      {
        return false;
      }
      content.insert(end, line);
      return true;
    };
    if (!inject("intensityArray") || !inject("mzArray"))
    {
      return false;
    }
    std::ofstream out(imzml_path.c_str(), std::ios::trunc);
    out << content;
    return out.good();
  }

  /// Insert MS:1000574 into the mzArray and intensityArray referenceableParamGroups
  /// of a stored imzML so loaders see zlib-compressed external m/z / intensity.
  bool injectZlibCompressionOnMzIntGroups_(const std::string& imzml_path)
  {
    return injectCompressionOnMzIntGroups_(imzml_path, "MS:1000574", "zlib compression");
  }

  bool mutateNamedBinaryDataArray_(const std::string& imzml_path,
                                   const std::string& accession,
                                   const std::string& from,
                                   const std::string& to)
  {
    std::ifstream in(imzml_path.c_str());
    std::string content((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    in.close();
    const std::string::size_type acc_pos = content.find(accession);
    if (acc_pos == std::string::npos)
    {
      return false;
    }
    const std::string::size_type bda_start = content.rfind("<binaryDataArray", acc_pos);
    const std::string::size_type bda_end = content.find("</binaryDataArray>", acc_pos);
    if (bda_start == std::string::npos || bda_end == std::string::npos)
    {
      return false;
    }
    std::string block = content.substr(bda_start, bda_end - bda_start);
    const std::string::size_type at = block.find(from);
    if (at == std::string::npos)
    {
      return false;
    }
    block.replace(at, from.size(), to);
    content.replace(bda_start, bda_end - bda_start, block);
    std::ofstream out(imzml_path.c_str(), std::ios::trunc);
    out << content;
    return out.good();
  }

  bool setNamedAuxImsLength_(const std::string& imzml_path, const std::string& accession, const std::string& new_len)
  {
    std::ifstream in(imzml_path.c_str());
    std::string content((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    in.close();
    const std::string::size_type acc_pos = content.find(accession);
    if (acc_pos == std::string::npos)
    {
      return false;
    }
    const std::string::size_type bda_start = content.rfind("<binaryDataArray", acc_pos);
    const std::string::size_type bda_end = content.find("</binaryDataArray>", acc_pos);
    if (bda_start == std::string::npos || bda_end == std::string::npos)
    {
      return false;
    }
    std::string block = content.substr(bda_start, bda_end - bda_start);
    const std::string::size_type len_acc = block.find("accession=\"IMS:1000103\"");
    if (len_acc == std::string::npos)
    {
      return false;
    }
    const std::string::size_type value_pos = block.find("value=\"", len_acc);
    const std::string::size_type value_end = (value_pos == std::string::npos) ? std::string::npos : block.find('"', value_pos + 7);
    if (value_pos == std::string::npos || value_end == std::string::npos)
    {
      return false;
    }
    block.replace(value_pos, value_end - value_pos, "value=\"" + new_len);
    content.replace(bda_start, bda_end - bda_start, block);
    std::ofstream out(imzml_path.c_str(), std::ios::trunc);
    out << content;
    return out.good();
  }

  /// Mark the binaryDataArray that carries @p accession as zlib-compressed with
  /// IMS:1000103 length 0, so OnDisc must reject it even though there is no payload.
  bool makeNamedAuxCompressedAndEmpty_(const std::string& imzml_path, const std::string& accession)
  {
    std::ifstream in(imzml_path.c_str());
    std::string content((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    in.close();
    const std::string::size_type acc_pos = content.find(accession);
    if (acc_pos == std::string::npos)
    {
      return false;
    }
    const std::string::size_type bda_start = content.rfind("<binaryDataArray", acc_pos);
    const std::string::size_type bda_end = content.find("</binaryDataArray>", acc_pos);
    if (bda_start == std::string::npos || bda_end == std::string::npos)
    {
      return false;
    }
    std::string block = content.substr(bda_start, bda_end - bda_start);
    const std::string no_comp = "accession=\"MS:1000576\" name=\"no compression\"";
    const std::string zlib = "accession=\"MS:1000574\" name=\"zlib compression\"";
    const std::string::size_type nc = block.find(no_comp);
    if (nc == std::string::npos)
    {
      return false;
    }
    block.replace(nc, no_comp.size(), zlib);

    const std::string::size_type len_acc = block.find("accession=\"IMS:1000103\"");
    if (len_acc == std::string::npos)
    {
      return false;
    }
    const std::string::size_type value_pos = block.find("value=\"", len_acc);
    const std::string::size_type value_end = (value_pos == std::string::npos) ? std::string::npos : block.find('"', value_pos + 7);
    if (value_pos == std::string::npos || value_end == std::string::npos)
    {
      return false;
    }
    block.replace(value_pos, value_end - value_pos, "value=\"0");
    content.replace(bda_start, bda_end - bda_start, block);
    std::ofstream out(imzml_path.c_str(), std::ios::trunc);
    out << content;
    return out.good();
  }

  std::string ibdPathFor_(const std::string& imzml_path)
  {
    std::string lower = imzml_path;
    StringUtils::toLower(lower);
    if (StringUtils::hasSuffix(lower, ".imzml"))
    {
      return imzml_path.substr(0, imzml_path.size() - 6) + ".ibd";
    }
    return imzml_path + ".ibd";
  }
} // namespace

START_TEST(ImzMLFile, "$Id$")

const std::string imzml_path = std::string(OPENMS_GET_TEST_DATA_PATH("ImzMLFile_1_Example_Continuous.imzML"));
const std::string imzml_processed_path = std::string(OPENMS_GET_TEST_DATA_PATH("ImzMLFile_2_Example_Processed.imzML"));


START_SECTION(void load(const std::string& filename, MSExperiment& exp))
{
  MSExperiment exp = loadImzMLExperiment_(imzml_path);

  TEST_EQUAL(exp.getNrSpectra() > 0, true)
  if (!exp.empty())
  {
    TEST_EQUAL(exp[0].size() > 0, true)
    TEST_TRUE(exp[0].metaValueExists("coordinate_x") && exp[0].metaValueExists("coordinate_y"))
    if (exp[0].metaValueExists("coordinate_x"))
    {
      TEST_EQUAL(exp[0].getMetaValue("coordinate_x"), 1)
      TEST_EQUAL(exp[0].getMetaValue("coordinate_y"), 1)
    }
  }
}
END_SECTION


START_SECTION(OnDiscImzMLExperiment random access)
{
  OnDiscImzMLExperiment od;
  od.open(imzml_path);

  TEST_EQUAL(od.getNrSpectra() > 0, true)

  if (od.getNrSpectra() > 0)
  {
    MSSpectrum s = od.getSpectrum(0);
    TEST_EQUAL(s.size() > 0, true)

    const auto& e0 = od.getIndex(0);
    MSSpectrum sc = od.getSpectrumAtCoord(e0.x, e0.y, e0.z);
    TEST_EQUAL(sc.size() > 0, true)
  }
}
END_SECTION


START_SECTION(const MSImagingGeometry& getGeometry() const)
{
  OnDiscImzMLExperiment od;
  od.open(imzml_path);

  const MSImagingGeometry& geom = od.getGeometry();
  // The on-disc geometry must match the dataset grid and (for an all-z==1 fixture)
  // map every spectrum to a pixel.
  TEST_EQUAL(geom.getWidth(), od.gridWidth())
  TEST_EQUAL(geom.getHeight(), od.gridHeight())
  TEST_EQUAL(geom.getNumberOfPixels(), od.getNrSpectra())

  // The 0-based geometry lookup must agree with the 1-based getSpectrumAtCoord().
  const auto& e0 = od.getIndex(0);
  TEST_EQUAL(geom.hasPixel(e0.x - 1, e0.y - 1), true)
  TEST_EQUAL(geom.getSpectrumIndex(e0.x - 1, e0.y - 1), 0)
}
END_SECTION


START_SECTION([EXTRA] OnDiscImzMLExperiment::open resets the geometry in place)
{
  // A geometry reference taken before a re-open must stay valid and describe the re-opened dataset.
  OnDiscImzMLExperiment od;
  od.open(imzml_path);
  MSImagingGeometry& geom = od.getGeometry();
  const Size n_pixels = geom.getNumberOfPixels();
  geom.addRegion(MSImagingRegion::rectangle(1, "roi", 0, 0, 0, 0));
  TEST_EQUAL(od.getGeometry().getNumberOfRegions(), 1)

  od.open(imzml_path);
  TEST_EQUAL(&od.getGeometry() == &geom, true)
  TEST_EQUAL(geom.getNumberOfPixels(), n_pixels)
  TEST_EQUAL(geom.getNumberOfRegions(), 0) // user regions belong to the previous open()

  od.close();
  TEST_EQUAL(&od.getGeometry() == &geom, true)
  TEST_EQUAL(geom.getNumberOfPixels(), 0)
}
END_SECTION


START_SECTION([EXTRA] OnDiscImzMLExperiment::open leaves the object closed and empty when it fails)
{
  OnDiscImzMLExperiment od;
  od.open(imzml_path);
  const MSImagingGeometry& geom = od.getGeometry();
  TEST_EQUAL(od.getNrSpectra() > 0, true)

  TEST_EXCEPTION(Exception::FileNotFound, od.open(imzml_path, "/nonexistent/missing.ibd"))
  TEST_EQUAL(od.isOpen(), false)
  TEST_EQUAL(od.getNrSpectra(), 0)
  TEST_EQUAL(&od.getGeometry() == &geom, true)
  TEST_EQUAL(geom.getNumberOfPixels(), 0)
}
END_SECTION


START_SECTION(IonImage extractIonImage(double mz, double tolerance_ppm) const)
{
  // The on-disc extraction must match the in-memory MSImagingExperiment path bit-for-bit:
  // both walk the same shared geometry and sum the same decoded peaks, the on-disc path just
  // reads each pixel's spectrum from the .ibd lazily instead of holding the dataset in memory.
  MSImagingExperiment img;
  ImzMLFile().load(imzml_path, img);

  OnDiscImzMLExperiment od;
  od.open(imzml_path);

  // Pick a real m/z present in the data (first peak of pixel 0) and a wide tolerance window.
  const MSSpectrum first = od.getSpectrum(0);
  TEST_EQUAL(first.empty(), false)
  const double mz = first[0].getMZ();
  const double tol_ppm = 1000.0;

  IonImage mem = img.extractIonImage(mz, tol_ppm);
  IonImage disc = od.extractIonImage(mz, tol_ppm);

  TEST_EQUAL(disc.getWidth(), mem.getWidth())
  TEST_EQUAL(disc.getHeight(), mem.getHeight())

  bool masks_match = true;
  for (UInt y = 0; y < mem.getHeight(); ++y)
  {
    for (UInt x = 0; x < mem.getWidth(); ++x)
    {
      if (mem.hasPixel(x, y) != disc.hasPixel(x, y))
      {
        masks_match = false;
      }
      if (mem.hasPixel(x, y) && disc.hasPixel(x, y))
      {
        TEST_REAL_SIMILAR(disc.getIntensity(x, y), mem.getIntensity(x, y))
      }
    }
  }
  TEST_EQUAL(masks_match, true)

  // Invalid arguments must throw.
  TEST_EXCEPTION(Exception::InvalidValue, od.extractIonImage(-1.0, tol_ppm))
  TEST_EXCEPTION(Exception::InvalidValue, od.extractIonImage(mz, -1.0))
}
END_SECTION


START_SECTION([EXTRA] OnDiscImzMLExperiment::open honours an explicit .ibd path override)
{
  // Copy the processed .imzML to a temp path whose *inferred* .ibd does NOT exist, then
  // open() pointing at the real .ibd via the override. This fails unless the override is
  // threaded through to the index load + UUID check (regression guard for the case where
  // the inferred sibling is missing/stale and the override is the file actually read).
  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML")
  {
    std::ifstream src(imzml_processed_path.c_str(), std::ios::binary);
    std::ofstream dst(tmp_imzml.c_str(), std::ios::binary);
    dst << src.rdbuf();
  }
  const std::string real_ibd = imzml_processed_path.substr(0, imzml_processed_path.size() - 6) + ".ibd";

  OnDiscImzMLExperiment od;
  od.open(tmp_imzml, real_ibd);
  TEST_EQUAL(od.getNrSpectra() > 0, true)
  if (od.getNrSpectra() > 0)
  {
    TEST_EQUAL(od.getSpectrum(0).size() > 0, true)
  }
}
END_SECTION


START_SECTION(void load(const std::string& filename, Interfaces::IMSDataConsumer& consumer))
{
  struct CountConsumer : public Interfaces::IMSDataConsumer
  {
    Size count {0};
    void setExpectedSize(Size, Size) override {}
    void setExperimentalSettings(const ExperimentalSettings&) override {}
    void consumeChromatogram(MSChromatogram&) override {}
    void consumeSpectrum(MSSpectrum&) override { ++count; }
  } consumer;

  ImzMLFile f;
  f.load(imzml_path, consumer);
  TEST_EQUAL(consumer.count > 0, true)
}
END_SECTION


START_SECTION(void load Example_Processed imzML)
{
  MSExperiment exp = loadImzMLExperiment_(imzml_processed_path);
  TEST_EQUAL(exp.getNrSpectra() > 0, true)
  if (!exp.empty())
  {
    TEST_EQUAL(exp[0].size() > 0, true)
  }
}
END_SECTION


START_SECTION(dataset metadata mirrored on MSExperiment after load)
{
  auto checkGridMeta_ = [](const MSExperiment& exp)
  {
    TEST_EQUAL(static_cast<UInt>(exp.getMetaValue("imzml:max_count_x")), 3)
    TEST_EQUAL(static_cast<UInt>(exp.getMetaValue("imzml:max_count_y")), 3)
    TEST_EQUAL(static_cast<UInt>(exp.getMetaValue("imzml:max_count_z")), 1)
    TEST_REAL_SIMILAR(static_cast<double>(exp.getMetaValue("imzml:pixel_size_x")), 100.0)
    TEST_REAL_SIMILAR(static_cast<double>(exp.getMetaValue("imzml:pixel_size_y")), 100.0)
    TEST_REAL_SIMILAR(static_cast<double>(exp.getMetaValue("imzml:max_dim_x")), 300.0)
    TEST_REAL_SIMILAR(static_cast<double>(exp.getMetaValue("imzml:max_dim_y")), 300.0)
    TEST_EQUAL(exp.metaValueExists("imzml:ibd_path"), true)
  };

  auto checkMatchesIndexMeta_ = [](const MSExperiment& exp, const ImzMLMeta& meta)
  {
    TEST_EQUAL(OpenMS::StringConversions::toString(exp.getMetaValue("imzml:imaging_mode")), meta.imaging_mode)
    TEST_EQUAL(static_cast<UInt>(exp.getMetaValue("imzml:max_count_x")), meta.max_count_x)
    TEST_EQUAL(static_cast<UInt>(exp.getMetaValue("imzml:max_count_y")), meta.max_count_y)
    TEST_EQUAL(static_cast<UInt>(exp.getMetaValue("imzml:max_count_z")), meta.max_count_z)
    TEST_EQUAL(OpenMS::StringConversions::toString(exp.getMetaValue("imzml:uuid")), meta.uuid)
    if (!meta.ibd_md5.empty())
    {
      TEST_EQUAL(OpenMS::StringConversions::toString(exp.getMetaValue("imzml:ibd_md5")), meta.ibd_md5)
    }
    if (!meta.ibd_sha1.empty())
    {
      TEST_EQUAL(OpenMS::StringConversions::toString(exp.getMetaValue("imzml:ibd_sha1")), meta.ibd_sha1)
    }
    if (!meta.scan_pattern.empty())
    {
      TEST_EQUAL(OpenMS::StringConversions::toString(exp.getMetaValue("imzml:scan_pattern")), meta.scan_pattern)
    }
    if (!meta.scan_direction.empty())
    {
      TEST_EQUAL(OpenMS::StringConversions::toString(exp.getMetaValue("imzml:scan_direction")), meta.scan_direction)
    }
    if (!meta.line_scan_direction.empty())
    {
      TEST_EQUAL(OpenMS::StringConversions::toString(exp.getMetaValue("imzml:line_scan_direction")), meta.line_scan_direction)
    }
    if (!meta.polarity.empty())
    {
      TEST_EQUAL(OpenMS::StringConversions::toString(exp.getMetaValue("imzml:polarity")), meta.polarity)
    }
  };

  // Continuous reference file: shared m/z axis, MD5 checksum, float32 arrays.
  {
    MSExperiment exp = loadImzMLExperiment_(imzml_path);

    TEST_EQUAL(OpenMS::StringConversions::toString(exp.getMetaValue("imzml:imaging_mode")), std::string("continuous"))
    checkGridMeta_(exp);
    TEST_EQUAL(OpenMS::StringConversions::toString(exp.getMetaValue("imzml:uuid")), std::string("12345678-1234-1234-1234-123456789012"))
    TEST_EQUAL(OpenMS::StringConversions::toString(exp.getMetaValue("imzml:ibd_md5")), std::string("4b5dd9fa84fafc955cfdd301f9ed55d7"))
    TEST_EQUAL(exp.metaValueExists("imzml:ibd_sha1"), false)
    TEST_EQUAL(OpenMS::StringConversions::toString(exp.getMetaValue("imzml:mz_data_type")), std::string("float32"))
    TEST_EQUAL(OpenMS::StringConversions::toString(exp.getMetaValue("imzml:int_data_type")), std::string("float32"))

    ImzMLMeta meta;
    std::vector<ImzMLSpectrumIndex> index;
    MSExperiment index_spectra;
    ImzMLFile().loadSpectraIndex(imzml_path, meta, index, index_spectra);
    checkMatchesIndexMeta_(exp, meta);
    TEST_EQUAL(index.size(), exp.getNrSpectra())

    TEST_EQUAL(exp[0].metaValueExists("coordinate_x"), true)
    TEST_EQUAL(exp[0].getMetaValue("coordinate_x"), 1)
    TEST_EQUAL(exp[0].getMetaValue("coordinate_y"), 1)
    TEST_EQUAL(exp[0].getMetaValue("coordinate_z"), 1)
    TEST_REAL_SIMILAR(exp[0][0].getMZ(), 100.0)
  }

  // Processed reference file: per-spectrum m/z, SHA-1, acquisition geometry terms.
  {
    MSExperiment exp = loadImzMLExperiment_(imzml_processed_path);

    TEST_EQUAL(OpenMS::StringConversions::toString(exp.getMetaValue("imzml:imaging_mode")), std::string("processed"))
    checkGridMeta_(exp);
    TEST_EQUAL(OpenMS::StringConversions::toString(exp.getMetaValue("imzml:uuid")), std::string("9d501bdc53444916b7e97e795b02c856"))
    TEST_EQUAL(OpenMS::StringConversions::toString(exp.getMetaValue("imzml:ibd_sha1")), std::string("7e8fdb93053915d3edb51b70aa0619ac209964df"))
    TEST_EQUAL(exp.metaValueExists("imzml:ibd_md5"), false)
    TEST_EQUAL(OpenMS::StringConversions::toString(exp.getMetaValue("imzml:scan_pattern")), std::string("top down"))
    TEST_EQUAL(OpenMS::StringConversions::toString(exp.getMetaValue("imzml:scan_direction")), std::string("horizontal"))
    TEST_EQUAL(OpenMS::StringConversions::toString(exp.getMetaValue("imzml:line_scan_direction")), std::string("left-right"))
    TEST_EQUAL(OpenMS::StringConversions::toString(exp.getMetaValue("imzml:polarity")), std::string("negative"))
    TEST_EQUAL(OpenMS::StringConversions::toString(exp.getMetaValue("imzml:mz_data_type")), std::string("float32"))
    TEST_EQUAL(OpenMS::StringConversions::toString(exp.getMetaValue("imzml:int_data_type")), std::string("float32"))

    ImzMLMeta meta;
    std::vector<ImzMLSpectrumIndex> index;
    MSExperiment index_spectra;
    ImzMLFile().loadSpectraIndex(imzml_processed_path, meta, index, index_spectra);
    checkMatchesIndexMeta_(exp, meta);
    TEST_EQUAL(index.size(), exp.getNrSpectra())

    TEST_EQUAL(exp[0].getMetaValue("coordinate_x"), 1)
    TEST_EQUAL(exp[0].getMetaValue("coordinate_y"), 1)
    TEST_REAL_SIMILAR(exp[0][0].getMZ(), 100.083336)
  }
}
END_SECTION


START_SECTION(void load(const std::string& filename, MSImagingExperiment& exp))
{
  MSImagingExperiment imaging;
  ImzMLFile f;
  f.load(imzml_path, imaging);

  TEST_EQUAL(imaging.getNumberOfSpectra() > 0, true)
  TEST_EQUAL(imaging.getGeometry().getWidth(), 3)
  TEST_EQUAL(imaging.getGeometry().getHeight(), 3)
  TEST_EQUAL(imaging.hasPixel(0, 0), true)
  if (imaging.hasPixel(0, 0))
  {
    TEST_EQUAL(imaging.getSpectrum(0, 0).size() > 0, true)
  }
  TEST_EQUAL(imaging.hasPixel(2, 2), true)
  if (imaging.hasPixel(2, 2))
  {
    TEST_EQUAL(imaging.getSpectrum(2, 2).size() > 0, true)
  }
}
END_SECTION


START_SECTION(void buildImagingGeometry(const MSExperiment& exp, MSImagingGeometry& geom))
{
  MSExperiment exp = loadImzMLExperiment_(imzml_path);

  MSImagingGeometry geom;
  ImzMLFile::buildImagingGeometry(exp, geom);
  TEST_EQUAL(geom.getNumberOfPixels(), exp.getNrSpectra())
  if (geom.getNumberOfPixels() > 0)
  {
    TEST_EQUAL(geom.getSpectrumIndex(0, 0), 0)
  }

  // only pixel size x known: x is kept, y stays unknown
  exp.removeMetaValue("imzml:pixel_size_y");
  ImzMLFile::buildImagingGeometry(exp, geom);
  TEST_REAL_SIMILAR(geom.getPixelSizeX(), 100.0)
  TEST_REAL_SIMILAR(geom.getPixelSizeY(), -1.0)
}
END_SECTION


START_SECTION(static void buildImagingGeometry(const std::vector<ImzMLSpectrumIndex>& index, const ImzMLMeta& meta, MSImagingGeometry& geom))
{
  // Source-of-truth builder: geometry is derived straight from a parsed index with NO
  // MSExperiment and NO imzml:* MetaValues anywhere (as the loaders now use it).
  std::vector<ImzMLSpectrumIndex> index(4);
  index[0].x = 1; index[0].y = 1; // 1-based imzML coords
  index[1].x = 2; index[1].y = 1;
  index[2].x = 1; index[2].y = 2;
  index[3].x = 2; index[3].y = 2;

  ImzMLMeta meta;
  meta.max_count_x = 2;
  meta.max_count_y = 2;
  meta.pixel_size_x = 25.0;
  meta.pixel_size_y = 25.0;

  MSImagingGeometry geom;
  ImzMLFile::buildImagingGeometry(index, meta, geom);

  TEST_EQUAL(geom.getNumberOfPixels(), 4)
  TEST_EQUAL(geom.getWidth(), 2)
  TEST_EQUAL(geom.getHeight(), 2)
  TEST_REAL_SIMILAR(geom.getPixelSizeX(), 25.0)
  TEST_EQUAL(geom.hasPixel(0, 0), true) // (1,1) -> (0,0)
  TEST_EQUAL(geom.getSpectrumIndex(0, 0), 0)
  TEST_EQUAL(geom.hasPixel(1, 1), true) // (2,2) -> (1,1)
  TEST_EQUAL(geom.getSpectrumIndex(1, 1), 3)
}
END_SECTION


START_SECTION(void store round-trip continuous imzML)
{
  MSExperiment original = loadImzMLExperiment_(imzml_path);

  ImzMLFile f;
  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  f.store(tmp_imzml, original);

  MSExperiment reloaded = loadImzMLExperiment_(tmp_imzml);

  TEST_EQUAL(reloaded.getNrSpectra(), original.getNrSpectra())
  if (!original.empty() && !reloaded.empty())
  {
    TEST_EQUAL(reloaded[0].size(), original[0].size())
    TEST_REAL_SIMILAR(reloaded[0][0].getMZ(), original[0][0].getMZ())
    TEST_REAL_SIMILAR(reloaded[0][0].getIntensity(), original[0][0].getIntensity())
  }
  TEST_EQUAL(reloaded.metaValueExists("imzml:imaging_mode"), true)
  TEST_EQUAL(reloaded.getMetaValue("imzml:imaging_mode"), "continuous")
  TEST_EQUAL(reloaded.metaValueExists("imzml:ibd_md5"), true)
  TEST_NOT_EQUAL(OpenMS::StringConversions::toString(reloaded.getMetaValue("imzml:ibd_md5")).empty(), true)
}
END_SECTION


START_SECTION(void store(const std::string& filename, const MSImagingExperiment& exp))
{
  // Geometry-driven store: build an MSImagingExperiment whose spectra carry NO coordinate_x/y
  // MetaValues (an experiment built by hand, as here) — only the geometry holds the
  // coordinates — and verify store derives them from the geometry and they round-trip.
  MSExperiment ms;
  for (int i = 0; i < 4; ++i)
  {
    MSSpectrum s;
    Peak1D p;
    p.setMZ(100.0 + i);
    p.setIntensity(10.0 * (i + 1));
    s.push_back(p);
    ms.addSpectrum(s);
  }
  TEST_EQUAL(ms[0].metaValueExists("coordinate_x"), false) // no per-spectrum coordinates anywhere

  MSImagingGeometry geom;
  geom.setDimensions(2, 2);
  geom.setPixelSize(25.0, 30.0, "nanometer"); // non-default unit must round-trip via unitAccession
  geom.addPixel(0, 0, 0);
  geom.addPixel(1, 0, 1);
  geom.addPixel(0, 1, 2);
  geom.addPixel(1, 1, 3);

  MSImagingExperiment img;
  img.setMSExperiment(ms);
  img.setGeometry(geom);

  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  ImzMLFile().store(tmp_imzml, img); // must NOT throw despite missing coordinate_x/y MetaValues

  // rewrite the stored file with the unit of one pixel size cvParam replaced (both are written in nanometer)
  std::string stored;
  {
    std::ifstream in(tmp_imzml.c_str());
    stored.assign(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
  }
  auto storeWithUnit = [&](const std::string& pixel_size_acc, const std::string& unit_attrs)
  {
    std::string content = stored;
    const std::string nm_attrs = "unitAccession=\"UO:0000018\" unitName=\"nanometer\"";
    const std::string::size_type pos = content.find(nm_attrs, content.find("accession=\"" + pixel_size_acc + "\""));
    TEST_NOT_EQUAL(pos, std::string::npos)
    if (pos != std::string::npos) { content.replace(pos, nm_attrs.size(), unit_attrs); }
    std::ofstream out(tmp_imzml.c_str(), std::ios::trunc);
    out << content;
  };

  // x and y in different units: y (read after x) is converted into the unit of x
  storeWithUnit("IMS:1000047", "unitAccession=\"UO:0000017\" unitName=\"micrometer\"");
  MSImagingExperiment reloaded;
  ImzMLFile().load(tmp_imzml, reloaded);
  TEST_EQUAL(reloaded.getMSExperiment().getNrSpectra(), 4)
  TEST_EQUAL(reloaded.getGeometry().getNumberOfPixels(), 4)
  TEST_EQUAL(reloaded.getGeometry().getWidth(), 2)
  TEST_EQUAL(reloaded.getGeometry().getHeight(), 2)
  TEST_EQUAL(reloaded.getGeometry().hasPixel(0, 0), true)
  TEST_EQUAL(reloaded.getGeometry().hasPixel(1, 1), true)
  TEST_REAL_SIMILAR(reloaded.getGeometry().getPixelSizeX(), 25.0)
  TEST_REAL_SIMILAR(reloaded.getGeometry().getPixelSizeY(), 30000.0) // 30 micrometer
  TEST_EQUAL(reloaded.getGeometry().getPixelSizeUnit(), "nanometer")

  // unsupported unit: pixel size x is left unknown, y is kept
  storeWithUnit("IMS:1000046", "unitAccession=\"UO:0000010\" unitName=\"second\"");
  MSImagingExperiment reloaded_unknown;
  ImzMLFile().load(tmp_imzml, reloaded_unknown);
  TEST_REAL_SIMILAR(reloaded_unknown.getGeometry().getPixelSizeX(), -1.0)
  TEST_REAL_SIMILAR(reloaded_unknown.getGeometry().getPixelSizeY(), 30.0)
  TEST_EQUAL(reloaded_unknown.getGeometry().getPixelSizeUnit(), "nanometer")

  // pixel size y given in an unsupported unit stays unknown; x is only used for y if IMS:1000047 is absent
  storeWithUnit("IMS:1000047", "unitAccession=\"UO:0000010\" unitName=\"second\"");
  ImzMLMeta meta_unknown_y;
  std::vector<ImzMLSpectrumIndex> index_unknown_y;
  MSExperiment index_spectra_unknown_y;
  ImzMLFile().loadSpectraIndex(tmp_imzml, meta_unknown_y, index_unknown_y, index_spectra_unknown_y);
  TEST_REAL_SIMILAR(meta_unknown_y.pixel_size_x, 25.0)
  TEST_REAL_SIMILAR(meta_unknown_y.pixel_size_y, -1.0)
  MSImagingExperiment reloaded_unknown_y;
  ImzMLFile().load(tmp_imzml, reloaded_unknown_y);
  TEST_REAL_SIMILAR(reloaded_unknown_y.getGeometry().getPixelSizeX(), 25.0)
  TEST_REAL_SIMILAR(reloaded_unknown_y.getGeometry().getPixelSizeY(), -1.0)

  // storing x only: imzML cannot mark y as unknown, so readers use x for y (warned on store)
  std::string tmp_x_only;
  NEW_TMP_FILE_EXT(tmp_x_only, ".imzML");
  ImzMLFile().store(tmp_x_only, reloaded_unknown_y);
  MSImagingExperiment reloaded_x_only;
  ImzMLFile().load(tmp_x_only, reloaded_x_only);
  TEST_REAL_SIMILAR(reloaded_x_only.getGeometry().getPixelSizeX(), 25.0)
  TEST_REAL_SIMILAR(reloaded_x_only.getGeometry().getPixelSizeY(), 25.0)

  // unknown geometry pixel size: pixel size MetaValues copied from the previous load are not written
  MSImagingGeometry geom_unknown = reloaded.getGeometry();
  geom_unknown.setPixelSize(-1, -1, "unknown");
  reloaded.setGeometry(geom_unknown);
  std::string tmp_stale;
  NEW_TMP_FILE_EXT(tmp_stale, ".imzML");
  ImzMLFile().store(tmp_stale, reloaded);
  MSImagingExperiment reloaded_stale;
  ImzMLFile().load(tmp_stale, reloaded_stale);
  TEST_REAL_SIMILAR(reloaded_stale.getGeometry().getPixelSizeX(), -1.0)
  TEST_REAL_SIMILAR(reloaded_stale.getGeometry().getPixelSizeY(), -1.0)
  TEST_EQUAL(reloaded_stale.getMSExperiment().metaValueExists("imzml:pixel_size_x"), false)
}
END_SECTION


START_SECTION(void store round-trip processed imzML)
{
  MSExperiment original = loadImzMLExperiment_(imzml_processed_path);

  ImzMLFile f;
  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  f.store(tmp_imzml, original);

  MSExperiment reloaded = loadImzMLExperiment_(tmp_imzml);

  TEST_EQUAL(reloaded.getNrSpectra(), original.getNrSpectra())
  if (!original.empty() && !reloaded.empty())
  {
    TEST_EQUAL(reloaded[0].size(), original[0].size())
    TEST_REAL_SIMILAR(reloaded[0][0].getMZ(), original[0][0].getMZ())
  }
  TEST_EQUAL(reloaded.getMetaValue("imzml:imaging_mode"), "processed")
}
END_SECTION


START_SECTION([EXTRA] store round-trip of the MALDI spot (spotID))
{
  // The reader (MzMLHandler) keeps the spotID attribute as the MetaValue maldi_spot_id; the writer used to drop it
  MSExperiment original;
  MSSpectrum spot = makePixelSpectrum_(1, 1, 100.0, 10.0f);
  spot.setMetaValue("maldi_spot_id", "R00X001Y001\tline\rbreak\nnext <&>");
  original.addSpectrum(spot);
  original.addSpectrum(makePixelSpectrum_(2, 1, 100.0, 20.0f));

  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  ImzMLFile().store(tmp_imzml, original);
  std::ifstream is(tmp_imzml);
  const std::string out((std::istreambuf_iterator<char>(is)), std::istreambuf_iterator<char>());
  is.close();
  TEST_TRUE(StringUtils::hasSubstring(out, "spotID=\"R00X001Y001&#x9;line&#xD;break&#xA;next &lt;&amp;&gt;\""))
  TEST_TRUE(out.find("spotID=") == out.rfind("spotID=")) // only for the spectrum with a spot
  std::ostringstream errors;
  TEST_TRUE(ImzMLFile().isValid(tmp_imzml, errors)) // spotID is an attribute of <spectrum> in the mzML 1.1 schema

  const MSExperiment reloaded = loadImzMLExperiment_(tmp_imzml);
  TEST_EQUAL(reloaded.size(), 2)
  if (reloaded.size() == 2)
  {
    TEST_STRING_EQUAL(reloaded[0].getMetaValue("maldi_spot_id").toString(), "R00X001Y001\tline\rbreak\nnext <&>")
    TEST_FALSE(reloaded[1].metaValueExists("maldi_spot_id"))
  }

  // NEW_TMP_FILE_EXT only tracks the .imzML, so drop the companion .ibd file
  remove((tmp_imzml.substr(0, tmp_imzml.size() - 6) + ".ibd").c_str());
}
END_SECTION


START_SECTION(void store round-trip FloatDataArray ion mobility and non-standard)
{
  // PSI MS:1003006 ion mobility plus a free-text MS:1000786 array.
  MSExperiment original;
  MSSpectrum s = makePixelSpectrum_(1, 1, 100.0, 10.0f);
  s.push_back(Peak1D(200.0, 20.0f));

  MSSpectrum::FloatDataArray im;
  im.setName("mean inverse reduced ion mobility array");
  im.push_back(0.85f);
  im.push_back(1.15f);
  s.getFloatDataArrays().push_back(im);

  MSSpectrum::FloatDataArray custom;
  custom.setName("my custom SNR");
  custom.push_back(3.0f);
  custom.push_back(4.5f);
  s.getFloatDataArrays().push_back(custom);

  original.addSpectrum(s);
  original.setMetaValue("imzml:imaging_mode", "processed");

  ImzMLFile f;
  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  f.store(tmp_imzml, original);

  // Writer must emit the ontology accession for IM and MS:1000786 for the custom name.
  {
    std::ifstream xml(tmp_imzml.c_str());
    std::string content((std::istreambuf_iterator<char>(xml)), std::istreambuf_iterator<char>());
    TEST_TRUE(content.find("MS:1003006") != std::string::npos)
    TEST_TRUE(content.find("mean inverse reduced ion mobility array") != std::string::npos)
    TEST_TRUE(content.find("MS:1002814") != std::string::npos) // 1/K0 unit on IM array
    TEST_TRUE(content.find("MS:1000786") != std::string::npos)
    TEST_TRUE(content.find("my custom SNR") != std::string::npos)
    TEST_TRUE(content.find("binaryDataArrayList count=\"4\"") != std::string::npos)
  }

  MSExperiment reloaded = loadImzMLExperiment_(tmp_imzml);
  TEST_EQUAL(reloaded.getNrSpectra(), 1)
  TEST_EQUAL(reloaded[0].size(), 2)
  TEST_EQUAL(reloaded[0].getFloatDataArrays().size(), 2)

  const auto& fda = reloaded[0].getFloatDataArrays();
  Size im_idx = fda.size();
  Size custom_idx = fda.size();
  for (Size i = 0; i < fda.size(); ++i)
  {
    if (fda[i].getName() == "mean inverse reduced ion mobility array")
    {
      im_idx = i;
    }
    if (fda[i].getName() == "my custom SNR")
    {
      custom_idx = i;
    }
  }
  TEST_NOT_EQUAL(im_idx, fda.size())
  TEST_NOT_EQUAL(custom_idx, fda.size())
  TEST_EQUAL(fda[im_idx].size(), 2)
  TEST_REAL_SIMILAR(fda[im_idx][0], 0.85)
  TEST_REAL_SIMILAR(fda[im_idx][1], 1.15)
  TEST_EQUAL(fda[custom_idx].size(), 2)
  TEST_REAL_SIMILAR(fda[custom_idx][0], 3.0)
  TEST_REAL_SIMILAR(fda[custom_idx][1], 4.5)

  // Viewer contract: containsIMData() + IM_PROFILE + correct 1/K0 unit for the PSI IM array.
  TEST_TRUE(reloaded[0].containsIMData())
  TEST_TRUE(reloaded[0].getIMPeakType() == IMPeakType::IM_PROFILE)
  DriftTimeUnit im_unit = DriftTimeUnit::NONE;
  TEST_TRUE(IMDataConverter::getIMUnit(fda[im_idx], im_unit))
  TEST_TRUE(im_unit == DriftTimeUnit::VSSC)
  TEST_TRUE(fda[im_idx].metaValueExists("unit_accession"))
  TEST_EQUAL(OpenMS::StringConversions::toString(fda[im_idx].getMetaValue("unit_accession")), std::string("MS:1002814"))

  // On-disc path must expose the same IM + custom FloatDataArrays (index + lazy decode).
  OnDiscImzMLExperiment od;
  od.open(tmp_imzml);
  TEST_EQUAL(od.getNrSpectra(), 1)
  TEST_EQUAL(od.getIndex(0).aux.size(), 2)
  TEST_FALSE(od.getIndex(0).mz_compressed)
  TEST_FALSE(od.getIndex(0).int_compressed)
  MSSpectrum od_spec = od.getSpectrum(0);
  TEST_TRUE(od_spec.containsIMData())
  TEST_TRUE(od_spec.getIMPeakType() == IMPeakType::IM_PROFILE)
  TEST_EQUAL(od_spec.getFloatDataArrays().size(), 2)
  const auto& od_fda = od_spec.getFloatDataArrays();
  Size od_im_idx = od_fda.size();
  Size od_custom_idx = od_fda.size();
  for (Size i = 0; i < od_fda.size(); ++i)
  {
    if (od_fda[i].getName() == "mean inverse reduced ion mobility array")
    {
      od_im_idx = i;
    }
    if (od_fda[i].getName() == "my custom SNR")
    {
      od_custom_idx = i;
    }
  }
  TEST_NOT_EQUAL(od_im_idx, od_fda.size())
  TEST_NOT_EQUAL(od_custom_idx, od_fda.size())
  TEST_EQUAL(od_fda[od_im_idx].size(), 2)
  TEST_REAL_SIMILAR(od_fda[od_im_idx][0], 0.85)
  TEST_REAL_SIMILAR(od_fda[od_im_idx][1], 1.15)
  TEST_EQUAL(od_fda[od_custom_idx].size(), 2)
  TEST_REAL_SIMILAR(od_fda[od_custom_idx][0], 3.0)
  TEST_REAL_SIMILAR(od_fda[od_custom_idx][1], 4.5)
  TEST_TRUE(od_fda[od_im_idx].metaValueExists("unit_accession"))
  TEST_EQUAL(OpenMS::StringConversions::toString(od_fda[od_im_idx].getMetaValue("unit_accession")), std::string("MS:1002814"))
  bool found_im_unit = false;
  for (const auto& a : od.getIndex(0).aux)
  {
    if (a.name == "mean inverse reduced ion mobility array")
    {
      TEST_EQUAL(a.unit_accession, std::string("MS:1002814"))
      found_im_unit = true;
    }
  }
  TEST_TRUE(found_im_unit)
}
END_SECTION


START_SECTION(bool isValid(const std::string& filename, std::ostream& os))
{
  MSExperiment exp = loadImzMLExperiment_(imzml_path);

  ImzMLFile f;
  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  f.store(tmp_imzml, exp);

  std::ostringstream os;
  TEST_EQUAL(f.isValid(tmp_imzml, os), true)
}
END_SECTION


START_SECTION(void store rejects missing pixel coordinates)
{
  MSExperiment exp;
  MSSpectrum spec;
  spec.push_back(Peak1D(100.0, 1000.0));
  exp.addSpectrum(spec);

  ImzMLFile f;
  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  TEST_EXCEPTION(Exception::MissingInformation, f.store(tmp_imzml, exp))
}
END_SECTION


START_SECTION(void store tolerates duplicate pixel coordinates by default)
{
  // The reader accepts duplicate coordinates by default, so the writer must too:
  // a dataset that loads has to be storable again without an unswitchable error.
  MSExperiment exp;
  exp.addSpectrum(makePixelSpectrum_(1, 1, 100.0, 1000.0));
  exp.addSpectrum(makePixelSpectrum_(1, 1, 101.0, 900.0));

  ImzMLFile f;
  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  f.store(tmp_imzml, exp);

  // Both spectra are written out; only the first claims the shared pixel on re-read.
  MSImagingExperiment img;
  f.load(tmp_imzml, img);
  TEST_EQUAL(img.getMSExperiment().getNrSpectra(), 2u)
  TEST_EQUAL(img.getGeometry().getNumberOfPixels(), 1u)
  TEST_EQUAL(img.getGeometry().getSpectrumIndex(0, 0), 0u)

  // The imaging overload must round-trip the same dataset: the duplicate spectrum is not
  // in the geometry, but it is still written out with its coordinates.
  std::string tmp_imzml2;
  NEW_TMP_FILE_EXT(tmp_imzml2, ".imzML");
  f.store(tmp_imzml2, img);

  MSImagingExperiment img2;
  f.load(tmp_imzml2, img2);
  TEST_EQUAL(img2.getMSExperiment().getNrSpectra(), 2u)
  TEST_EQUAL(img2.getGeometry().getNumberOfPixels(), 1u)
  for (Size i = 0; i < 2; ++i)
  {
    const MSSpectrum& s = img2.getMSExperiment()[i];
    TEST_EQUAL(s.metaValueExists("coordinate_x"), true)
    TEST_EQUAL(s.metaValueExists("coordinate_y"), true)
    TEST_EQUAL((Int)s.getMetaValue("coordinate_x"), 1)
    TEST_EQUAL((Int)s.getMetaValue("coordinate_y"), 1)
  }

  // NEW_TMP_FILE_EXT only tracks the .imzML, so drop both companion .ibd files.
  for (const std::string& written : {tmp_imzml, tmp_imzml2})
  {
    std::string ibd_path = written;
    std::string lower = written;
    StringUtils::toLower(lower);
    if (StringUtils::hasSuffix(lower, ".imzml"))
    {
      ibd_path = written.substr(0, written.size() - 6) + ".ibd";
    }
    remove(ibd_path.c_str());
  }
}
END_SECTION


START_SECTION(void store rejects incompatible continuous mode)
{
  MSExperiment exp;
  exp.setMetaValue("imzml:imaging_mode", "continuous");
  exp.addSpectrum(makePixelSpectrum_(1, 1, 100.0, 1000.0));
  exp.addSpectrum(makePixelSpectrum_(2, 1, 200.0, 800.0));

  ImzMLFile f;
  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  TEST_EXCEPTION(Exception::InvalidParameter, f.store(tmp_imzml, exp))
}
END_SECTION


START_SECTION(void buildImagingGeometry tolerates duplicate pixels by default)
{
  // Must agree with the loaders: an experiment that loaded fine cannot fail here.
  MSExperiment exp;
  exp.addSpectrum(makePixelSpectrum_(1, 1, 100.0, 1000.0));
  exp.addSpectrum(makePixelSpectrum_(1, 1, 101.0, 900.0));
  exp.addSpectrum(makePixelSpectrum_(2, 1, 102.0, 800.0));

  MSImagingGeometry geom;
  ImzMLFile::buildImagingGeometry(exp, geom);
  TEST_EQUAL(geom.getNumberOfPixels(), 2u)
  TEST_EQUAL(geom.getSpectrumIndex(0, 0), 0u) // first spectrum keeps the shared pixel
  TEST_EQUAL(geom.getSpectrumIndex(1, 0), 2u)
}
END_SECTION


START_SECTION(void load and OnDisc reject zlib-compressed external m/z and intensity)
{
  MSExperiment exp;
  exp.addSpectrum(makePixelSpectrum_(1, 1, 100.0, 1000.0));

  ImzMLFile f;
  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  f.store(tmp_imzml, exp);
  TEST_TRUE(injectZlibCompressionOnMzIntGroups_(tmp_imzml))

  MSImagingExperiment img;
  TEST_EXCEPTION(Exception::ParseError, f.load(tmp_imzml, img))

  OnDiscImzMLExperiment od;
  od.open(tmp_imzml);
  TEST_TRUE(od.getIndex(0).mz_compressed)
  TEST_TRUE(od.getIndex(0).int_compressed)
  TEST_EXCEPTION(Exception::ParseError, od.getSpectrum(0))
  od.close();

  remove(ibdPathFor_(tmp_imzml).c_str());
}
END_SECTION


START_SECTION(void store writes a single allowed unit for PSI-MS aux arrays)
{
  MSExperiment original;
  MSSpectrum s = makePixelSpectrum_(1, 1, 100.0, 10.0f);

  MSSpectrum::FloatDataArray pressure;
  pressure.setName("pressure array");
  pressure.push_back(101325.0f);
  s.getFloatDataArrays().push_back(pressure);

  // Two allowed units (ms and s): writer must not pick one arbitrarily.
  MSSpectrum::FloatDataArray raw_im;
  raw_im.setName("raw ion mobility array");
  raw_im.push_back(12.5f);
  s.getFloatDataArrays().push_back(raw_im);

  original.addSpectrum(s);

  ImzMLFile f;
  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  f.store(tmp_imzml, original);

  std::ifstream xml(tmp_imzml.c_str());
  std::string content((std::istreambuf_iterator<char>(xml)), std::istreambuf_iterator<char>());
  TEST_TRUE(content.find("MS:1000821") != std::string::npos)
  TEST_TRUE(content.find("pressure array") != std::string::npos)
  TEST_TRUE(content.find("unitAccession=\"UO:0000110\"") != std::string::npos)
  TEST_TRUE(content.find("unitName=\"pascal\"") != std::string::npos)
  TEST_TRUE(content.find("unitCvRef=\"UO\"") != std::string::npos)

  const std::string::size_type raw_pos = content.find("MS:1003007");
  TEST_NOT_EQUAL(raw_pos, std::string::npos)
  const std::string::size_type tag_start = content.rfind("<cvParam", raw_pos);
  const std::string::size_type tag_end = content.find("/>", raw_pos);
  TEST_NOT_EQUAL(tag_start, std::string::npos)
  TEST_NOT_EQUAL(tag_end, std::string::npos)
  const std::string raw_tag = content.substr(tag_start, tag_end - tag_start);
  TEST_TRUE(raw_tag.find("unitAccession") == std::string::npos)
}
END_SECTION


START_SECTION(OnDiscImzMLExperiment rejects compressed zero-length aux arrays)
{
  MSExperiment exp;
  MSSpectrum s = makePixelSpectrum_(1, 1, 100.0, 10.0f);
  MSSpectrum::FloatDataArray im;
  im.setName("mean inverse reduced ion mobility array");
  im.push_back(0.85f);
  s.getFloatDataArrays().push_back(im);
  exp.addSpectrum(s);

  ImzMLFile f;
  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  f.store(tmp_imzml, exp);
  TEST_TRUE(makeNamedAuxCompressedAndEmpty_(tmp_imzml, "MS:1003006"))

  OnDiscImzMLExperiment od;
  od.open(tmp_imzml);
  TEST_EQUAL(od.getIndex(0).aux.size(), 1)
  TEST_TRUE(od.getIndex(0).aux[0].compressed)
  TEST_EQUAL(od.getIndex(0).aux[0].length, 0)
  TEST_EXCEPTION(Exception::ParseError, od.getSpectrum(0))
  od.close();
  remove(ibdPathFor_(tmp_imzml).c_str());
}
END_SECTION


START_SECTION(void load rejects spectrum missing pixel coordinates)
{
  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  writeMissingPixelCoordImzML_(tmp_imzml);

  ImzMLFile f;
  MSImagingExperiment img;
  TEST_EXCEPTION(Exception::ParseError, f.load(tmp_imzml, img))

  std::string ibd_path = tmp_imzml;
  std::string lower = tmp_imzml;
  StringUtils::toLower(lower);
  if (StringUtils::hasSuffix(lower, ".imzml"))
  {
    ibd_path = tmp_imzml.substr(0, tmp_imzml.size() - 6) + ".ibd";
  }
  remove(ibd_path.c_str());
}
END_SECTION


START_SECTION(void load tolerates duplicate pixel coordinates by default)
{
  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  writeDuplicatePixelImzML_(tmp_imzml);

  ImzMLFile f;
  MSImagingExperiment img;
  f.load(tmp_imzml, img);

  // Both spectra are loaded and reachable by index, but the shared pixel (1,1) maps to
  // the first of them only.
  TEST_EQUAL(img.getMSExperiment().getNrSpectra(), 2u)
  TEST_EQUAL(img.getGeometry().getNumberOfPixels(), 1u)
  TEST_EQUAL(img.getGeometry().getSpectrumIndex(0, 0), 0u)

  std::string ibd_path = tmp_imzml;
  std::string lower = tmp_imzml;
  StringUtils::toLower(lower);
  if (StringUtils::hasSuffix(lower, ".imzml"))
  {
    ibd_path = tmp_imzml.substr(0, tmp_imzml.size() - 6) + ".ibd";
  }
  remove(ibd_path.c_str());
}
END_SECTION


START_SECTION(OnDiscImzMLExperiment tolerates duplicate pixel coordinates by default)
{
  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  writeDuplicatePixelImzML_(tmp_imzml);

  OnDiscImzMLExperiment od;
  od.open(tmp_imzml);

  TEST_EQUAL(od.size(), 2u)
  TEST_EQUAL(od.getGeometry().getNumberOfPixels(), 1u)
  TEST_EQUAL(od.getGeometry().getSpectrumIndex(0, 0), 0u)

  std::string ibd_path = tmp_imzml;
  std::string lower = tmp_imzml;
  StringUtils::toLower(lower);
  if (StringUtils::hasSuffix(lower, ".imzml"))
  {
    ibd_path = tmp_imzml.substr(0, tmp_imzml.size() - 6) + ".ibd";
  }
  remove(ibd_path.c_str());
}
END_SECTION


START_SECTION(void store applies PeakFileOptions m/z range filter)
{
  MSExperiment original = loadImzMLExperiment_(imzml_path);
  ImzMLFile f;
  TEST_EQUAL(original.getNrSpectra() > 0, true)
  if (original.getNrSpectra() > 0 && !original[0].empty())
  {
    const Size full_peaks = original[0].size();
    const double lo_mz = original[0][0].getMZ();
    const double hi_mz = original[0][full_peaks - 1].getMZ();
    const double mid_mz = (lo_mz + hi_mz) / 2.0;

    PeakFileOptions opts;
    opts.setMZRange(DRange<1>(lo_mz, mid_mz));
    f.setOptions(opts);

    std::string tmp_imzml;
    NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
    f.store(tmp_imzml, original);

    MSExperiment filtered = loadImzMLExperiment_(tmp_imzml);
    TEST_EQUAL(filtered.getNrSpectra(), original.getNrSpectra())
    TEST_EQUAL(filtered[0].size() < full_peaks, true)
    TEST_EQUAL(filtered[0][0].getMZ() >= lo_mz, true)
    TEST_EQUAL(filtered[0].back().getMZ() <= mid_mz, true)
  }
}
END_SECTION


START_SECTION(void store honors PeakFileOptions binary precision)
{
  MSExperiment original = loadImzMLExperiment_(imzml_path);
  ImzMLFile f;

  PeakFileOptions opts;
  opts.setMz32Bit(false);
  opts.setIntensity32Bit(false);
  f.setOptions(opts);

  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  f.store(tmp_imzml, original);

  ImzMLMeta meta;
  std::vector<ImzMLSpectrumIndex> index;
  MSExperiment index_spectra;
  ImzMLFile().loadSpectraIndex(tmp_imzml, meta, index, index_spectra);
  TEST_EQUAL(index.empty(), false)
  TEST_EQUAL(index[0].mz_type, ImzMLSpectrumIndex::DataType::FLOAT64)
  TEST_EQUAL(index[0].int_type, ImzMLSpectrumIndex::DataType::FLOAT64)
}
END_SECTION


START_SECTION(void store metadata round-trip)
{
  MSExperiment original = loadImzMLExperiment_(imzml_path);
  ImzMLFile f;

  original.setMetaValue("imzml:scan_pattern", "top down");
  original.setMetaValue("imzml:scan_direction", "flyback");
  original.setMetaValue("imzml:line_scan_direction", "left-right");
  original.setMetaValue("imzml:polarity", "positive");
  Instrument inst = original.getInstrument();
  inst.setModel("Test MSI Instrument");
  original.setInstrument(inst);
  if (!original.empty())
  {
    original[0].setMetaValue("scan_start_time", 12.34);
    original[0].setMSLevel(1);
  }

  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  f.store(tmp_imzml, original);

  MSExperiment reloaded = loadImzMLExperiment_(tmp_imzml);
  TEST_EQUAL(OpenMS::StringConversions::toString(reloaded.getMetaValue("imzml:scan_pattern")), std::string("top down"))
  TEST_EQUAL(OpenMS::StringConversions::toString(reloaded.getMetaValue("imzml:scan_direction")), std::string("flyback"))
  TEST_EQUAL(OpenMS::StringConversions::toString(reloaded.getMetaValue("imzml:line_scan_direction")), std::string("left-right"))
  TEST_EQUAL(OpenMS::StringConversions::toString(reloaded.getMetaValue("imzml:polarity")), std::string("positive"))
  TEST_EQUAL(reloaded.metaValueExists("imzml:ibd_sha1"), true)
  TEST_NOT_EQUAL(OpenMS::StringConversions::toString(reloaded.getMetaValue("imzml:ibd_sha1")).empty(), true)
  TEST_REAL_SIMILAR(static_cast<double>(reloaded.getMetaValue("imzml:max_dim_x")), 300.0)
  TEST_REAL_SIMILAR(static_cast<double>(reloaded.getMetaValue("imzml:max_dim_y")), 300.0)
  if (!reloaded.empty())
  {
    // the stored scan start time comes back as scan_start_time, RT stays unset
    TEST_REAL_SIMILAR(reloaded[0].getRT(), -1.0)
    TEST_REAL_SIMILAR(static_cast<double>(reloaded[0].getMetaValue("scan_start_time")), 12.34)
    TEST_EQUAL(reloaded[0].getMSLevel(), 1)
  }
}
END_SECTION

START_SECTION([EXTRA] store writes the other meta values of the experiment as userParams of the run)
{
  // e.g. the calibration record of a Bruker run (BrukerTimsFile), which mzML keeps the same way. The imzml:* values are
  // cvParams of the file, not userParams.
  MSExperiment original = loadImzMLExperiment_(imzml_path);
  original.setMetaValue("bruker_mz_calibration", "calibration state 2 (DataAnalysis)");
  original.setMetaValue("an integer", 7);
  original.setMetaValue("a double", 0.25);
  original.setMetaValue("imzml:scan_pattern", "top down");

  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  ImzMLFile().store(tmp_imzml, original);

  MSExperiment reloaded = loadImzMLExperiment_(tmp_imzml);
  TEST_STRING_EQUAL(reloaded.getMetaValue("bruker_mz_calibration").toString(), "calibration state 2 (DataAnalysis)")
  TEST_EQUAL(static_cast<Int>(reloaded.getMetaValue("an integer")), 7)
  TEST_REAL_SIMILAR(static_cast<double>(reloaded.getMetaValue("a double")), 0.25)
  TEST_STRING_EQUAL(reloaded.getMetaValue("imzml:scan_pattern").toString(), "top down")

  std::ifstream in(tmp_imzml.c_str());
  const std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
  TEST_TRUE(text.find("<userParam name=\"bruker_mz_calibration\" type=\"xsd:string\" "
                      "value=\"calibration state 2 (DataAnalysis)\"/>") != std::string::npos)
  TEST_EQUAL(text.find("<userParam name=\"imzml:"), std::string::npos)
  TEST_TRUE(ImzMLFile().isValid(tmp_imzml, std::cerr))
}
END_SECTION


START_SECTION(IonImage extractIonImage(double mz, double tolerance_ppm, Size region_id) const)
{
  // On-disc region extraction must produce the same result as in-memory for the same region.
  // This covers the 3-arg overload of OnDiscImzMLExperiment which was previously untested.
  MSImagingExperiment img;
  ImzMLFile().load(imzml_path, img);

  OnDiscImzMLExperiment od;
  od.open(imzml_path);

  const MSSpectrum first = od.getSpectrum(0);
  TEST_EQUAL(first.empty(), false)
  const double mz      = first[0].getMZ();
  const double tol_ppm = 1000.0;

  // Add the same region (single-pixel rectangle at origin) to both geometries,
  // then compare the extracted images pixel-for-pixel.
  const MSImagingRegion region = MSImagingRegion::rectangle(1, "roi", 0, 0, 0, 0);
  img.getGeometry().addRegion(region);
  od.getGeometry().addRegion(region);

  IonImage mem  = img.extractIonImage(mz, tol_ppm, 1);
  IonImage disc = od.extractIonImage(mz, tol_ppm, 1);

  TEST_EQUAL(disc.getWidth(),  mem.getWidth())
  TEST_EQUAL(disc.getHeight(), mem.getHeight())

  bool masks_match = true;
  bool compared_region_pixel = false;
  for (UInt y = 0; y < mem.getHeight(); ++y)
  {
    for (UInt x = 0; x < mem.getWidth(); ++x)
    {
      if (mem.hasPixel(x, y) != disc.hasPixel(x, y)) { masks_match = false; }
      if (mem.hasPixel(x, y) && disc.hasPixel(x, y))
      {
        compared_region_pixel = true;
        TEST_REAL_SIMILAR(disc.getIntensity(x, y), mem.getIntensity(x, y))
      }
    }
  }
  TEST_EQUAL(masks_match, true)
  TEST_TRUE(compared_region_pixel)

  // Unknown region id must throw.
  TEST_EXCEPTION(Exception::ElementNotFound, od.extractIonImage(mz, tol_ppm, 99))
}
END_SECTION


START_SECTION(void load sorts external peaks when getSortSpectraByMZ is true)
{
  MSSpectrum s{{131.0, 1310.0f}, {121.0, 1210.0f}};
  s.setMetaValue("coordinate_x", 1);
  s.setMetaValue("coordinate_y", 1);
  s.setMetaValue("coordinate_z", 1);
  MSSpectrum::FloatDataArray im;
  im.setName("mean inverse reduced ion mobility array");
  im.push_back(1.31f);
  im.push_back(1.21f);
  s.getFloatDataArrays().push_back(im);
  MSExperiment original;
  original.addSpectrum(s);
  original.setMetaValue("imzml:imaging_mode", "processed");

  ImzMLFile f;
  PeakFileOptions store_opts;
  store_opts.setSortSpectraByMZ(false);
  f.setOptions(store_opts);
  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  f.store(tmp_imzml, original);

  MSImagingExperiment img;
  ImzMLFile loader;
  loader.load(tmp_imzml, img);
  const MSSpectrum& mem = img.getMSExperiment()[0];
  TEST_TRUE(mem.isSorted())
  TEST_REAL_SIMILAR(mem[0].getMZ(), 121.0)
  TEST_REAL_SIMILAR(mem[1].getMZ(), 131.0)
  TEST_EQUAL(mem.getFloatDataArrays().size(), 1)
  TEST_REAL_SIMILAR(mem.getFloatDataArrays()[0][0], 1.21)
  TEST_REAL_SIMILAR(mem.getFloatDataArrays()[0][1], 1.31)

  OnDiscImzMLExperiment od;
  od.open(tmp_imzml);
  const MSSpectrum disc = od.getSpectrum(0);
  TEST_TRUE(disc.isSorted())
  TEST_REAL_SIMILAR(disc[0].getMZ(), 121.0)
  TEST_REAL_SIMILAR(disc[1].getMZ(), 131.0)

  const IonImage mem_img = img.extractIonImage(131.0, 10.0);
  const IonImage disc_img = od.extractIonImage(131.0, 10.0);
  TEST_REAL_SIMILAR(mem_img.getIntensity(0, 0), 1310.0)
  TEST_REAL_SIMILAR(disc_img.getIntensity(0, 0), 1310.0)
  od.close();
  remove(ibdPathFor_(tmp_imzml).c_str());
}
END_SECTION


START_SECTION(void load and OnDisc reject numpress-compressed external m/z)
{
  MSExperiment exp;
  exp.addSpectrum(makePixelSpectrum_(1, 1, 100.0, 1000.0f));
  ImzMLFile f;
  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  f.store(tmp_imzml, exp);
  TEST_TRUE(injectCompressionOnMzIntGroups_(tmp_imzml, "MS:1002312", "MS-Numpress linear prediction compression"))

  MSImagingExperiment img;
  TEST_EXCEPTION(Exception::ParseError, f.load(tmp_imzml, img))

  OnDiscImzMLExperiment od;
  od.open(tmp_imzml);
  TEST_TRUE(od.getIndex(0).mz_compressed)
  TEST_EXCEPTION(Exception::ParseError, od.getSpectrum(0))
  od.close();
  remove(ibdPathFor_(tmp_imzml).c_str());
}
END_SECTION


START_SECTION(void load skips one bad aux length and still returns all spectra)
{
  MSExperiment original;
  for (Int x = 1; x <= 4; ++x)
  {
    MSSpectrum s = makePixelSpectrum_(x, 1, 100.0 + x, 10.0f * x);
    MSSpectrum::FloatDataArray im;
    im.setName("mean inverse reduced ion mobility array");
    im.push_back(0.8f + 0.01f * x);
    s.getFloatDataArrays().push_back(im);
    original.addSpectrum(s);
  }
  original.setMetaValue("imzml:imaging_mode", "processed");

  ImzMLFile f;
  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  f.store(tmp_imzml, original);
  TEST_TRUE(setNamedAuxImsLength_(tmp_imzml, "MS:1003006", "999999"))

  MSExperiment mem = loadImzMLExperiment_(tmp_imzml);
  TEST_EQUAL(mem.getNrSpectra(), 4)
  TEST_FALSE(mem[0].containsIMData())
  TEST_EQUAL(mem[0].getFloatDataArrays().size(), 0)
  TEST_TRUE(mem[1].containsIMData())
  TEST_TRUE(mem[2].containsIMData())
  TEST_TRUE(mem[3].containsIMData())

  OnDiscImzMLExperiment od;
  od.open(tmp_imzml);
  TEST_EQUAL(od.getNrSpectra(), 4)
  TEST_FALSE(od.getSpectrum(0).containsIMData())
  TEST_TRUE(od.getSpectrum(1).containsIMData())
  od.close();
  remove(ibdPathFor_(tmp_imzml).c_str());
}
END_SECTION


START_SECTION(void load and OnDisc drop zero-length aux without a ghost IM array)
{
  MSExperiment original;
  MSSpectrum s = makePixelSpectrum_(1, 1, 100.0, 10.0f);
  MSSpectrum::FloatDataArray im;
  im.setName("mean inverse reduced ion mobility array");
  im.push_back(0.85f);
  s.getFloatDataArrays().push_back(im);
  original.addSpectrum(s);
  original.setMetaValue("imzml:imaging_mode", "processed");

  ImzMLFile f;
  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  f.store(tmp_imzml, original);
  TEST_TRUE(setNamedAuxImsLength_(tmp_imzml, "MS:1003006", "0"))

  MSExperiment mem = loadImzMLExperiment_(tmp_imzml);
  TEST_EQUAL(mem[0].getFloatDataArrays().size(), 0)
  TEST_FALSE(mem[0].containsIMData())
  TEST_TRUE(mem[0].getIMPeakType() == IMPeakType::UNKNOWN)

  OnDiscImzMLExperiment od;
  od.open(tmp_imzml);
  const MSSpectrum disc = od.getSpectrum(0);
  TEST_EQUAL(disc.getFloatDataArrays().size(), 0)
  TEST_FALSE(disc.containsIMData())
  TEST_TRUE(disc.getIMPeakType() == IMPeakType::UNKNOWN)
  od.close();
  remove(ibdPathFor_(tmp_imzml).c_str());
}
END_SECTION


START_SECTION(void store skips unnamed FloatDataArray)
{
  MSExperiment original;
  MSSpectrum s = makePixelSpectrum_(1, 1, 100.0, 10.0f);
  MSSpectrum::FloatDataArray unnamed;
  unnamed.push_back(1.0f);
  s.getFloatDataArrays().push_back(unnamed);
  original.addSpectrum(s);

  ImzMLFile f;
  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  f.store(tmp_imzml, original);

  std::ifstream xml(tmp_imzml.c_str());
  std::string content((std::istreambuf_iterator<char>(xml)), std::istreambuf_iterator<char>());
  TEST_TRUE(content.find("binaryDataArrayList count=\"2\"") != std::string::npos)
  TEST_TRUE(content.find("MS:1000786") == std::string::npos)

  MSExperiment mem = loadImzMLExperiment_(tmp_imzml);
  TEST_EQUAL(mem[0].getFloatDataArrays().size(), 0)
  OnDiscImzMLExperiment od;
  od.open(tmp_imzml);
  TEST_EQUAL(od.getIndex(0).aux.size(), 0)
  od.close();
  remove(ibdPathFor_(tmp_imzml).c_str());
}
END_SECTION


START_SECTION(void load drops phantom IntegerDataArray for integer-typed aux)
{
  MSExperiment original;
  MSSpectrum s = makePixelSpectrum_(1, 1, 100.0, 10.0f);
  MSSpectrum::FloatDataArray im;
  im.setName("mean inverse reduced ion mobility array");
  im.push_back(0.85f);
  s.getFloatDataArrays().push_back(im);
  original.addSpectrum(s);
  original.setMetaValue("imzml:imaging_mode", "processed");

  ImzMLFile f;
  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  f.store(tmp_imzml, original);
  TEST_TRUE(mutateNamedBinaryDataArray_(tmp_imzml, "MS:1003006",
                                        "accession=\"MS:1000521\" name=\"32-bit float\"",
                                        "accession=\"MS:1000519\" name=\"32-bit integer\""))

  MSExperiment mem = loadImzMLExperiment_(tmp_imzml);
  TEST_EQUAL(mem[0].getIntegerDataArrays().size(), 0)
  TEST_EQUAL(mem[0].getFloatDataArrays().size(), 1)
  OnDiscImzMLExperiment od;
  od.open(tmp_imzml);
  TEST_EQUAL(od.getSpectrum(0).getIntegerDataArrays().size(), 0)
  TEST_EQUAL(od.getSpectrum(0).getFloatDataArrays().size(), 1)
  od.close();
  remove(ibdPathFor_(tmp_imzml).c_str());
}
END_SECTION


START_SECTION(void load and OnDisc drop inline aux when peaks are external)
{
  MSExperiment original;
  MSSpectrum s = makePixelSpectrum_(1, 1, 100.0, 10.0f);
  MSSpectrum::FloatDataArray im;
  im.setName("mean inverse reduced ion mobility array");
  im.push_back(0.85f);
  s.getFloatDataArrays().push_back(im);
  original.addSpectrum(s);
  original.setMetaValue("imzml:imaging_mode", "processed");

  ImzMLFile f;
  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  f.store(tmp_imzml, original);
  TEST_TRUE(mutateNamedBinaryDataArray_(tmp_imzml, "MS:1003006",
                                        "accession=\"IMS:1000101\"",
                                        "accession=\"IMS:1000000\""))

  MSExperiment mem = loadImzMLExperiment_(tmp_imzml);
  TEST_EQUAL(mem[0].getFloatDataArrays().size(), 0)
  TEST_FALSE(mem[0].containsIMData())
  OnDiscImzMLExperiment od;
  od.open(tmp_imzml);
  TEST_EQUAL(od.getIndex(0).aux.size(), 0)
  TEST_EQUAL(od.getSpectrum(0).getFloatDataArrays().size(), 0)
  od.close();
  remove(ibdPathFor_(tmp_imzml).c_str());
}
END_SECTION


START_SECTION(void store writes MS:1000576 on mz and intensity referenceableParamGroups)
{
  MSExperiment original;
  original.addSpectrum(makePixelSpectrum_(1, 1, 100.0, 10.0f));
  ImzMLFile f;
  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  f.store(tmp_imzml, original);

  std::ifstream xml(tmp_imzml.c_str());
  std::string content((std::istreambuf_iterator<char>(xml)), std::istreambuf_iterator<char>());
  auto group_has_no_compression = [&](const std::string& id) {
    const std::string open = "<referenceableParamGroup id=\"" + id + "\">";
    const std::string::size_type start = content.find(open);
    const std::string::size_type end = content.find("</referenceableParamGroup>", start);
    if (start == std::string::npos || end == std::string::npos)
    {
      return false;
    }
    const std::string group = content.substr(start, end - start);
    return group.find("MS:1000576") != std::string::npos;
  };
  TEST_TRUE(group_has_no_compression("mzArray"))
  TEST_TRUE(group_has_no_compression("intensityArray"))
  remove(ibdPathFor_(tmp_imzml).c_str());
}
END_SECTION


START_SECTION(void store skips FloatDataArrays named after the peak arrays)
{
  // "m/z array" / "intensity array" resolve to MS:1000514 / MS:1000515, so writing them
  // as aux arrays would overwrite the real peak metadata on read (last cvParam wins).
  MSExperiment original;
  MSSpectrum s = makePixelSpectrum_(1, 1, 100.0, 10.0f);
  s.push_back(Peak1D(200.0, 20.0f));

  MSSpectrum::FloatDataArray shadow_mz;
  shadow_mz.setName("m/z array");
  shadow_mz.push_back(999.0f);
  shadow_mz.push_back(998.0f);
  s.getFloatDataArrays().push_back(shadow_mz);

  MSSpectrum::FloatDataArray shadow_int;
  shadow_int.setName("intensity array");
  shadow_int.push_back(1.0f);
  shadow_int.push_back(2.0f);
  s.getFloatDataArrays().push_back(shadow_int);

  original.addSpectrum(s);
  original.setMetaValue("imzml:imaging_mode", "processed");

  ImzMLFile f;
  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  f.store(tmp_imzml, original);

  std::ifstream xml(tmp_imzml.c_str());
  std::string content((std::istreambuf_iterator<char>(xml)), std::istreambuf_iterator<char>());
  TEST_TRUE(content.find("binaryDataArrayList count=\"2\"") != std::string::npos)

  MSExperiment mem = loadImzMLExperiment_(tmp_imzml);
  TEST_EQUAL(mem.getNrSpectra(), 1)
  TEST_EQUAL(mem[0].size(), 2)
  TEST_REAL_SIMILAR(mem[0][0].getMZ(), 100.0)
  TEST_REAL_SIMILAR(mem[0][1].getMZ(), 200.0)
  TEST_REAL_SIMILAR(mem[0][0].getIntensity(), 10.0)
  TEST_REAL_SIMILAR(mem[0][1].getIntensity(), 20.0)
  TEST_EQUAL(mem[0].getFloatDataArrays().size(), 0)

  OnDiscImzMLExperiment od;
  od.open(tmp_imzml);
  TEST_EQUAL(od.getIndex(0).aux.size(), 0)
  const MSSpectrum disc = od.getSpectrum(0);
  TEST_EQUAL(disc.size(), 2)
  TEST_REAL_SIMILAR(disc[0].getMZ(), 100.0)
  TEST_REAL_SIMILAR(disc[1].getMZ(), 200.0)
  od.close();
  remove(ibdPathFor_(tmp_imzml).c_str());
}
END_SECTION


START_SECTION(void store drops integer and string data arrays)
{
  // imzML has no external representation for per-peak integer/string arrays, so they
  // are dropped (with a warning) instead of failing the store. FloatDataArrays on the
  // same spectrum must still round-trip.
  MSExperiment original;
  MSSpectrum s = makePixelSpectrum_(1, 1, 100.0, 10.0f);
  MSSpectrum::FloatDataArray im;
  im.setName("mean inverse reduced ion mobility array");
  im.push_back(0.85f);
  s.getFloatDataArrays().push_back(im);
  MSSpectrum::IntegerDataArray charges;
  charges.setName("charge array");
  charges.push_back(2);
  s.getIntegerDataArrays().push_back(charges);
  MSSpectrum::StringDataArray labels;
  labels.setName("annotation array");
  labels.push_back("peak0");
  s.getStringDataArrays().push_back(labels);
  original.addSpectrum(s);
  original.setMetaValue("imzml:imaging_mode", "processed");

  ImzMLFile f;
  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  f.store(tmp_imzml, original);

  MSExperiment mem = loadImzMLExperiment_(tmp_imzml);
  TEST_EQUAL(mem[0].size(), 1)
  TEST_REAL_SIMILAR(mem[0][0].getMZ(), 100.0)
  TEST_EQUAL(mem[0].getIntegerDataArrays().size(), 0)
  TEST_EQUAL(mem[0].getStringDataArrays().size(), 0)
  TEST_EQUAL(mem[0].getFloatDataArrays().size(), 1)
  TEST_EQUAL(mem[0].getFloatDataArrays()[0].getName(), "mean inverse reduced ion mobility array")
  TEST_REAL_SIMILAR(mem[0].getFloatDataArrays()[0][0], 0.85)

  OnDiscImzMLExperiment od;
  od.open(tmp_imzml);
  const MSSpectrum disc = od.getSpectrum(0);
  TEST_EQUAL(disc.getIntegerDataArrays().size(), 0)
  TEST_EQUAL(disc.getStringDataArrays().size(), 0)
  TEST_EQUAL(disc.getFloatDataArrays().size(), 1)
  od.close();
  remove(ibdPathFor_(tmp_imzml).c_str());
}
END_SECTION


START_SECTION(void load and OnDisc skip aux array without a supported binary data type)
{
  MSExperiment original;
  MSSpectrum s = makePixelSpectrum_(1, 1, 100.0, 10.0f);
  MSSpectrum::FloatDataArray im;
  im.setName("mean inverse reduced ion mobility array");
  im.push_back(0.85f);
  s.getFloatDataArrays().push_back(im);
  original.addSpectrum(s);
  original.setMetaValue("imzml:imaging_mode", "processed");

  ImzMLFile f;
  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  f.store(tmp_imzml, original);
  // MS:1000520 (obsolete '16-bit float') is not a type either loader can decode
  TEST_TRUE(mutateNamedBinaryDataArray_(tmp_imzml, "MS:1003006",
                                        "accession=\"MS:1000521\" name=\"32-bit float\"",
                                        "accession=\"MS:1000520\" name=\"16-bit float\""))

  // One undecodable aux array must not abort the load: peaks still come through.
  MSExperiment mem = loadImzMLExperiment_(tmp_imzml);
  TEST_EQUAL(mem.getNrSpectra(), 1)
  TEST_EQUAL(mem[0].size(), 1)
  TEST_REAL_SIMILAR(mem[0][0].getMZ(), 100.0)
  TEST_EQUAL(mem[0].getFloatDataArrays().size(), 0)
  TEST_FALSE(mem[0].containsIMData())

  OnDiscImzMLExperiment od;
  od.open(tmp_imzml);
  TEST_EQUAL(od.getIndex(0).aux.size(), 1)
  TEST_TRUE(od.getIndex(0).aux[0].type == ImzMLSpectrumIndex::DataType::UNKNOWN)
  const MSSpectrum disc = od.getSpectrum(0);
  TEST_EQUAL(disc.size(), 1)
  TEST_EQUAL(disc.getFloatDataArrays().size(), 0)
  TEST_FALSE(disc.containsIMData())
  od.close();
  remove(ibdPathFor_(tmp_imzml).c_str());
}
END_SECTION

START_SECTION(Malformed imzML reports parser errors on full and index-only reads)
{
  MSExperiment exp;
  exp.addSpectrum(makePixelSpectrum_(1, 1, 100.0, 1000.0));
  ImzMLFile file;
  std::string filename;
  NEW_TMP_FILE_EXT(filename, ".imzML")
  file.store(filename, exp);
  std::string xml;
  { std::ifstream input(filename, std::ios::binary); xml.assign(std::istreambuf_iterator<char>(input), {}); }
  const auto close = xml.rfind("</mzML>");
  TEST_TRUE(close != std::string::npos)
  if (close != std::string::npos)
  {
    xml.replace(close, 7, "</broken>");
    { std::ofstream output(filename, std::ios::binary); output << xml; }
    MSImagingExperiment image;
    TEST_EXCEPTION(Exception::ParseError, file.load(filename, image))
    ImzMLMeta meta;
    std::vector<ImzMLSpectrumIndex> index;
    MSExperiment index_spectra;
    TEST_EXCEPTION(Exception::ParseError, file.loadSpectraIndex(filename, meta, index, index_spectra))
  }
  remove(ibdPathFor_(filename).c_str());
}
END_SECTION
START_SECTION(Namespace-invalid imzML is rejected on full and index-only reads)
{
  MSExperiment exp;
  exp.addSpectrum(makePixelSpectrum_(1, 1, 100.0, 1000.0));
  ImzMLFile file;
  std::string filename;
  NEW_TMP_FILE_EXT(filename, ".imzML")
  file.store(filename, exp);
  std::string original;
  { std::ifstream input(filename, std::ios::binary); original.assign(std::istreambuf_iterator<char>(input), {}); }
  const auto root = original.find("<mzML");
  TEST_TRUE(root != std::string::npos)
  if (root != std::string::npos)
  {
    for (const std::string attributes : {
        " ghost:flag='1'",
        " xmlns:a='urn:same' xmlns:b='urn:same' a:value='1' b:value='2'",
        " xmlns:xml='urn:wrong'"})
    {
      std::string xml = original;
      xml.insert(root + 5, attributes);
      { std::ofstream output(filename, std::ios::binary); output << xml; }
      MSImagingExperiment image;
      TEST_EXCEPTION(Exception::ParseError, file.load(filename, image))
      ImzMLMeta meta;
      std::vector<ImzMLSpectrumIndex> index;
      MSExperiment index_spectra;
      TEST_EXCEPTION(Exception::ParseError, file.loadSpectraIndex(filename, meta, index, index_spectra))
    }
  }
  remove(ibdPathFor_(filename).c_str());
}
END_SECTION
START_SECTION([EXTRA] in-memory and on-disc and metadata-only loads give the same spectrum metadata with RT -1)
{
  // four pixels: scan start times 12.34 s / 13.5 s / none / -1 s, MS level 1, ion mobility
  // on the second (declared centroided below) and the fourth (profile, nothing declared)
  MSExperiment original;
  for (Int x = 1; x <= 4; ++x)
  {
    MSSpectrum s = makePixelSpectrum_(x, 1, 100.0 + x, 10.0f * x);
    s.push_back(Peak1D(200.0 + x, 20.0f));
    s.setMSLevel(1);
    if (x == 2 || x == 4)
    {
      MSSpectrum::FloatDataArray im;
      im.setName("mean inverse reduced ion mobility array");
      im.push_back(0.85f);
      im.push_back(1.15f);
      s.getFloatDataArrays().push_back(im);
    }
    original.addSpectrum(s);
  }
  original[0].setMetaValue("scan_start_time", 12.34);
  original[1].setMetaValue("scan_start_time", 13.5);
  original[1].setRT(99.0); // an RT the caller sets is written and wins over the MetaValue
  original[3].setMetaValue("scan_start_time", -0.5); // negative: no time, not written
  original.setMetaValue("imzml:imaging_mode", "processed");

  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  ImzMLFile().store(tmp_imzml, original);

  // the writer omits "scan start time" for the pixel without one, and cannot write the
  // IM peak type: declare the ion mobility pixel (x = 2) IM centroided (MS:1003441) by hand.
  // Also add a userParam to the m/z array of pixel x = 1, which loads as a spectrum MetaValue.
  {
    std::ifstream in(tmp_imzml.c_str());
    std::string xml((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    in.close();
    Size n_sst = 0;
    for (Size p = xml.find("accession=\"MS:1000016\""); p != std::string::npos; p = xml.find("accession=\"MS:1000016\"", p + 1))
    {
      ++n_sst;
    }
    TEST_EQUAL(n_sst, 2)
    const Size px = xml.find("accession=\"IMS:1000050\" name=\"position x\" value=\"2\"");
    const Size level = xml.find("accession=\"MS:1000511\"", xml.rfind("<spectrum ", px));
    const Size eol = xml.find('\n', level) + 1;
    xml.insert(eol, "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1003441\" name=\"ion mobility centroid frame\"/>\n");
    const Size px1 = xml.find("accession=\"IMS:1000050\" name=\"position x\" value=\"1\"");
    // a per-pixel peak summary: metadata like any other, kept on every load path
    const Size level1 = xml.find("accession=\"MS:1000511\"", xml.rfind("<spectrum ", px1));
    xml.insert(xml.find('\n', level1) + 1, "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000285\" name=\"total ion current\" value=\"30.0\"/>\n");
    const Size mz_array = xml.find("ref=\"mzArray\"", xml.find("<binaryDataArray ", px1));
    const Size mz_eol = xml.find('\n', mz_array) + 1;
    xml.insert(mz_eol, "\t\t\t\t\t\t<userParam name=\"mz_array_note\" type=\"xsd:string\" value=\"calibrated\"/>\n");
    // ... and to the ion mobility array of pixel x = 4, which stays on that FloatDataArray
    const Size px4 = xml.find("accession=\"IMS:1000050\" name=\"position x\" value=\"4\"");
    const Size im_array = xml.find("accession=\"MS:1003006\"", px4);
    const Size im_eol = xml.find('\n', im_array) + 1;
    xml.insert(im_eol, "\t\t\t\t\t<userParam name=\"im_array_note\" type=\"xsd:string\" value=\"tims\"/>\n");
    // the -1 placeholder that OpenMS <= 3.6 wrote for a pixel without a time
    const Size px4_line = xml.rfind('\n', xml.find("accession=\"IMS:1000050\" name=\"position x\" value=\"4\"")) + 1;
    xml.insert(px4_line, "\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000016\" name=\"scan start time\" value=\"-1\" "
                         "unitAccession=\"UO:0000010\" unitName=\"second\" unitCvRef=\"UO\"/>\n");
    std::ofstream out(tmp_imzml.c_str());
    out << xml;
  }

  // in-memory: RT unset, scan start time kept as MetaValue (seconds)
  MSExperiment ram = loadImzMLExperiment_(tmp_imzml);
  TEST_EQUAL(ram.getNrSpectra(), 4)
  for (Size i = 0; i < ram.getNrSpectra(); ++i)
  {
    TEST_REAL_SIMILAR(ram[i].getRT(), -1.0)
  }
  TEST_REAL_SIMILAR(static_cast<double>(ram[0].getMetaValue("scan_start_time")), 12.34)
  TEST_REAL_SIMILAR(static_cast<double>(ram[1].getMetaValue("scan_start_time")), 99.0)
  TEST_FALSE(ram[2].metaValueExists("scan_start_time"))
  TEST_FALSE(ram[3].metaValueExists("scan_start_time")) // the negative placeholder is no time
  TEST_EQUAL(ram[0].getMetaValue("mz_array_note"), "calibrated")
  TEST_REAL_SIMILAR(static_cast<double>(ram[0].getMetaValue("total ion current")), 30.0)
  TEST_TRUE(ram[1].containsIMData())
  TEST_TRUE(ram[1].getIMPeakType() == IMPeakType::IM_CENTROIDED)
  TEST_TRUE(ram[3].containsIMData())
  TEST_TRUE(ram[3].getIMPeakType() == IMPeakType::IM_PROFILE)
  TEST_EQUAL(ram[3].getFloatDataArrays().size(), 1)
  TEST_EQUAL(ram[3].getFloatDataArrays()[0].getMetaValue("im_array_note"), "tims")
  TEST_TRUE(ram[0].getIMPeakType() == IMPeakType::UNKNOWN)

  // on-disc: every spectrum and the dataset settings equal the in-memory load
  OnDiscImzMLExperiment od;
  od.open(tmp_imzml);
  TEST_EQUAL(od.getNrSpectra(), ram.getNrSpectra())
  for (Size i = 0; i < ram.getNrSpectra(); ++i)
  {
    // MSSpectrum::operator== ignores the IM peak type and IM format: compare them explicitly
    const MSSpectrum od_spec = od.getSpectrum(i);
    TEST_TRUE(od_spec == ram[i])
    TEST_TRUE(od_spec.getIMPeakType() == ram[i].getIMPeakType())
    TEST_TRUE(od_spec.getIMFormat() == ram[i].getIMFormat())
    TEST_TRUE(od_spec.getFloatDataArrays() == ram[i].getFloatDataArrays()) // incl. the array metadata
  }
  TEST_TRUE(od.getExperimentalSettings() == static_cast<const ExperimentalSettings&>(ram))
  od.close(); // releases the .ibd (and all parsed state) before the files are removed
  TEST_EQUAL(od.getNrSpectra(), 0)

  // skip_metadata keeps no spectrum metadata: peaks, arrays and coordinates only
  OnDiscImzMLExperiment od_skip;
  od_skip.open(tmp_imzml, "", true);
  TEST_EQUAL(od_skip.getNrSpectra(), ram.getNrSpectra())
  const MSSpectrum skip0 = od_skip.getSpectrum(0);
  TEST_EQUAL(skip0.size(), ram[0].size())
  TEST_REAL_SIMILAR(skip0[0].getMZ(), ram[0][0].getMZ())
  TEST_EQUAL(static_cast<Int>(skip0.getMetaValue("imzml:x")), 1)
  TEST_FALSE(skip0.metaValueExists("mz_array_note"))
  TEST_TRUE(od_skip.getSpectrum(3).containsIMData())
  // the declared IM peak type is metadata: UNKNOWN, not a guessed IM_PROFILE, for the
  // IM-centroided pixel
  const MSSpectrum skip1 = od_skip.getSpectrum(1);
  TEST_TRUE(skip1.containsIMData())
  TEST_TRUE(skip1.getIMPeakType() == IMPeakType::UNKNOWN)
  TEST_TRUE(od_skip.getExperimentalSettings() == ExperimentalSettings())
  od_skip.close();

  // metadata only: same spectra and settings, without peaks or .ibd reads; data arrays are
  // empty but keep their metadata
  PeakFileOptions opts;
  opts.setMetadataOnly(true);
  ImzMLFile md_file;
  md_file.setOptions(opts);
  MSImagingExperiment md;
  md_file.load(tmp_imzml, md);
  TEST_EQUAL(md.getNumberOfSpectra(), ram.getNrSpectra())
  TEST_EQUAL(md.getGeometry().getNumberOfPixels(), 4)
  for (Size i = 0; i < ram.getNrSpectra(); ++i)
  {
    MSSpectrum m = md.getMSExperiment()[i];
    TEST_TRUE(m.empty())
    for (const auto& a : m.getFloatDataArrays())
    {
      TEST_TRUE(a.empty())
    }
    ImzMLSpectrumRules::pruneEmptyDataArrays(m);
    MSSpectrum ref = ram[i];
    ref.clear(false);                 // drop peaks and arrays, keep metadata (incl. the IM peak type)
    TEST_TRUE(m == ref)
    TEST_TRUE(m.getIMPeakType() == ref.getIMPeakType())
  }
  TEST_TRUE(static_cast<const ExperimentalSettings&>(md.getMSExperiment()) == static_cast<const ExperimentalSettings&>(ram))
  // the ion mobility array of pixel x = 4 is there, empty, with its metadata
  TEST_EQUAL(md.getMSExperiment()[3].getFloatDataArrays().size(), 1)
  TEST_EQUAL(md.getMSExperiment()[3].getFloatDataArrays()[0].getName(), ram[3].getFloatDataArrays()[0].getName())
  TEST_EQUAL(md.getMSExperiment()[3].getFloatDataArrays()[0].getMetaValue("im_array_note"), "tims")

  // setFillData(false) is metadata only as well
  PeakFileOptions no_fill_opts;
  no_fill_opts.setFillData(false);
  ImzMLFile no_fill_file;
  no_fill_file.setOptions(no_fill_opts);
  MSImagingExperiment no_fill;
  no_fill_file.load(tmp_imzml, no_fill);
  TEST_EQUAL(no_fill.getNumberOfSpectra(), 4)
  TEST_TRUE(no_fill.getMSExperiment()[0].empty())

  // loadSpectraIndex ignores a metadata-only setting instead of returning nothing; its
  // spectra equal the in-memory load apart from peaks and with empty data arrays
  ImzMLMeta idx_meta;
  std::vector<ImzMLSpectrumIndex> idx;
  MSExperiment idx_spectra;
  md_file.loadSpectraIndex(tmp_imzml, idx_meta, idx, idx_spectra);
  TEST_EQUAL(idx.size(), 4)
  TEST_EQUAL(idx_spectra.getNrSpectra(), 4)
  TEST_EQUAL(idx[3].aux.size(), 1)
  for (Size i = 0; i < ram.getNrSpectra(); ++i)
  {
    MSSpectrum idx_spec = idx_spectra[i];
    TEST_TRUE(idx_spec.empty())
    for (const auto& a : idx_spec.getFloatDataArrays())
    {
      TEST_TRUE(a.empty())
    }
    ImzMLSpectrumRules::pruneEmptyDataArrays(idx_spec);
    MSSpectrum ref = ram[i];
    ref.clear(false);
    TEST_TRUE(idx_spec == ref)
    TEST_TRUE(idx_spec.getIMPeakType() == ref.getIMPeakType())
  }

  // store-time RT filter uses the scan start time of loaded spectra (RT is -1 after a load)
  // and, like the load filter, keeps the pixels without a time
  ImzMLFile rt_file;
  PeakFileOptions rt_opts;
  rt_opts.setRTRange(DRange<1>(10.0, 13.0));
  rt_file.setOptions(rt_opts);
  std::string tmp_rt;
  NEW_TMP_FILE_EXT(tmp_rt, ".imzML");
  rt_file.store(tmp_rt, ram);
  MSExperiment rt_kept = loadImzMLExperiment_(tmp_rt);
  TEST_EQUAL(rt_kept.getNrSpectra(), 3)
  TEST_REAL_SIMILAR(static_cast<double>(rt_kept[0].getMetaValue("scan_start_time")), 12.34)
  TEST_FALSE(rt_kept[1].metaValueExists("scan_start_time"))
  TEST_FALSE(rt_kept[2].metaValueExists("scan_start_time"))
  remove(tmp_rt.c_str());
  remove(ibdPathFor_(tmp_rt).c_str());

  // a non-numeric scan_start_time counts as no time instead of making store throw
  MSExperiment string_time = ram;
  string_time[0].setMetaValue("scan_start_time", "12.3");
  std::string tmp_str;
  NEW_TMP_FILE_EXT(tmp_str, ".imzML");
  ImzMLFile().store(tmp_str, string_time);
  MSExperiment string_time_loaded = loadImzMLExperiment_(tmp_str);
  TEST_EQUAL(string_time_loaded.getNrSpectra(), 4)
  TEST_FALSE(string_time_loaded[0].metaValueExists("scan_start_time"))
  remove(tmp_str.c_str());
  remove(ibdPathFor_(tmp_str).c_str());

  // a non-finite scan_start_time counts as no time instead of writing 'inf'
  MSExperiment inf_time = ram;
  inf_time[0].setMetaValue("scan_start_time", std::numeric_limits<double>::infinity());
  std::string tmp_inf;
  NEW_TMP_FILE_EXT(tmp_inf, ".imzML");
  ImzMLFile().store(tmp_inf, inf_time);
  MSExperiment inf_time_loaded = loadImzMLExperiment_(tmp_inf);
  TEST_EQUAL(inf_time_loaded.getNrSpectra(), 4)
  TEST_FALSE(inf_time_loaded[0].metaValueExists("scan_start_time"))
  remove(tmp_inf.c_str());
  remove(ibdPathFor_(tmp_inf).c_str());

  // export to mzML writes the scan start time, not RT -1
  std::string tmp_mzml;
  NEW_TMP_FILE_EXT(tmp_mzml, ".mzML");
  MzMLFile().store(tmp_mzml, ram);
  MSExperiment mzml;
  MzMLFile().load(tmp_mzml, mzml);
  TEST_EQUAL(mzml.getNrSpectra(), 4)
  TEST_REAL_SIMILAR(mzml[0].getRT(), 12.34)
  TEST_REAL_SIMILAR(mzml[1].getRT(), 99.0)
  TEST_REAL_SIMILAR(mzml[2].getRT(), -1.0)
  TEST_REAL_SIMILAR(mzml[3].getRT(), -1.0)
  for (Size i = 0; i < mzml.getNrSpectra(); ++i)
  { // written as MS:1000016 only, not also as a userParam
    TEST_FALSE(mzml[i].metaValueExists("scan_start_time"))
  }
  // a spectrum with an RT keeps a userParam scan_start_time (e.g. from another tool)
  MSExperiment with_rt;
  with_rt.addSpectrum(ram[0]);
  with_rt[0].setRT(5.0);
  with_rt[0].setMetaValue("scan_start_time", 7.0);
  std::string tmp_mzml_rt;
  NEW_TMP_FILE_EXT(tmp_mzml_rt, ".mzML");
  MzMLFile().store(tmp_mzml_rt, with_rt);
  MSExperiment with_rt_loaded;
  MzMLFile().load(tmp_mzml_rt, with_rt_loaded);
  TEST_REAL_SIMILAR(with_rt_loaded[0].getRT(), 5.0)
  TEST_REAL_SIMILAR(static_cast<double>(with_rt_loaded[0].getMetaValue("scan_start_time")), 7.0)
  remove(tmp_mzml_rt.c_str());
  remove(tmp_mzml.c_str());

  // metadata only does not need the .ibd
  remove(ibdPathFor_(tmp_imzml).c_str());
  MSImagingExperiment md_no_ibd;
  md_file.load(tmp_imzml, md_no_ibd);
  TEST_EQUAL(md_no_ibd.getNumberOfSpectra(), 4)
  TEST_TRUE(md_no_ibd.getMSExperiment()[0] == md.getMSExperiment()[0])

  remove(tmp_imzml.c_str());
}
END_SECTION

END_TEST
