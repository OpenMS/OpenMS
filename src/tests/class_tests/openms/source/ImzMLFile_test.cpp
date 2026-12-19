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
#include <OpenMS/SYSTEM/File.h>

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
  /// IMS:1000103 length 0, so the decoder must reject it even though there is no payload.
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


START_SECTION(IonImage extractIonImage(double mz, double tolerance_ppm) const)
{
  // In-memory half; the comparison with the on-disc extraction returns with the on-disc class (step 4).
  MSImagingExperiment img;
  ImzMLFile().load(imzml_path, img);

  // Pick a real m/z present in the data (first peak of spectrum 0) and a wide tolerance window.
  const MSSpectrum& first = img.getMSExperiment()[0];
  TEST_EQUAL(first.empty(), false)
  const double mz = first[0].getMZ();
  const double tol_ppm = 1000.0;

  IonImage mem = img.extractIonImage(mz, tol_ppm);
  TEST_EQUAL(mem.getWidth(), img.getGeometry().getRasterStamp().width)
  TEST_EQUAL(mem.getHeight(), img.getGeometry().getRasterStamp().height)

  // every cell equals the sum computed by hand from the loaded spectra; cells without a pixel are 0 and unmasked
  const double dm = mz * tol_ppm * 1e-6;
  for (UInt y = 0; y < mem.getHeight(); ++y)
  {
    for (UInt x = 0; x < mem.getWidth(); ++x)
    {
      const std::optional<SpectrumIndex> k = img.getGeometry().find(PixelCoord{x, y});
      TEST_EQUAL(mem.hasPixel(x, y), k.has_value())
      double expected = 0.0;
      if (k)
      {
        for (const Peak1D& p : img.getMSExperiment()[k->value()])
        {
          if (p.getMZ() >= mz - dm && p.getMZ() <= mz + dm) expected += p.getIntensity();
        }
      }
      TEST_REAL_SIMILAR(mem.getIntensity(x, y), expected)
    }
  }
  TEST_EQUAL(mem.getIntensity(0, 0) > 0.0, true)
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

  TEST_EQUAL(imaging.getNrSpectra() > 0, true)
  TEST_EQUAL(imaging.getGeometry().getWidth(), 3)
  TEST_EQUAL(imaging.getGeometry().getHeight(), 3)
  TEST_EQUAL(imaging.getGeometry().find(PixelCoord{0, 0}).has_value(), true)
  if (const std::optional<MSSpectrum> s = imaging.getSpectrum(PixelCoord{0, 0}))
  {
    TEST_EQUAL(s->size() > 0, true)
  }
  TEST_EQUAL(imaging.getGeometry().find(PixelCoord{2, 2}).has_value(), true)
  if (const std::optional<MSSpectrum> s = imaging.getSpectrum(PixelCoord{2, 2}))
  {
    TEST_EQUAL(s->size() > 0, true)
  }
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

  const std::vector<MSImagingGeometry::Pixel> pixels {{0, 0, SpectrumIndex(0)}, {1, 0, SpectrumIndex(1)},
                                                      {0, 1, SpectrumIndex(2)}, {1, 1, SpectrumIndex(3)}};
  // non-default unit must round-trip via unitAccession
  MSImagingExperiment img(ms, MSImagingGeometry::fromPixels(pixels, PixelSize{25.0, 30.0, "nanometer"}, PixelCoord{2, 2}));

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
  TEST_EQUAL(reloaded.getGeometry().find(PixelCoord{0, 0}).has_value(), true)
  TEST_EQUAL(reloaded.getGeometry().find(PixelCoord{1, 1}).has_value(), true)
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
  reloaded.setGeometry(reloaded.getGeometry().withPixelSize(-1, -1, "unknown"));
  std::string tmp_stale;
  NEW_TMP_FILE_EXT(tmp_stale, ".imzML");
  ImzMLFile().store(tmp_stale, reloaded);
  MSImagingExperiment reloaded_stale;
  ImzMLFile().load(tmp_stale, reloaded_stale);
  TEST_REAL_SIMILAR(reloaded_stale.getGeometry().getPixelSizeX(), -1.0)
  TEST_REAL_SIMILAR(reloaded_stale.getGeometry().getPixelSizeY(), -1.0)
  TEST_EQUAL(reloaded_stale.getMSExperiment().metaValueExists("imzml:pixel_size_x"), false)

  // a very negative origin: file coordinates INT_MIN and INT_MIN + 1 are written as 1 and 2, on x and on y
  const Int int_min = std::numeric_limits<Int>::min();
  const Int int_max = std::numeric_limits<Int>::max();
  for (const bool on_y : {false, true})
  {
    MSExperiment neg_spectra;
    neg_spectra.addSpectrum(makePixelSpectrum_(7, 7, 100.0, 10.0f)); // the geometry overwrites the coordinate keys
    neg_spectra.addSpectrum(makePixelSpectrum_(7, 7, 101.0, 20.0f));
    const std::vector<CoordinateRecord> neg_records = on_y
      ? std::vector<CoordinateRecord>{{FileCoord{5, int_min, 1}, SpectrumIndex(0)}, {FileCoord{5, int_min + 1, 1}, SpectrumIndex(1)}}
      : std::vector<CoordinateRecord>{{FileCoord{int_min, 5, 1}, SpectrumIndex(0)}, {FileCoord{int_min + 1, 5, 1}, SpectrumIndex(1)}};
    const MSImagingExperiment neg_img(std::move(neg_spectra), MSImagingGeometry::fromCoordinates(neg_records, BuildOptions{}));
    std::string tmp_neg;
    NEW_TMP_FILE_EXT(tmp_neg, ".imzML");
    ImzMLFile().store(tmp_neg, neg_img);
    MSImagingExperiment neg_reloaded;
    ImzMLFile().load(tmp_neg, neg_reloaded);
    const std::string shifted_key = on_y ? "coordinate_y" : "coordinate_x";
    const std::string kept_key = on_y ? "coordinate_x" : "coordinate_y";
    TEST_EQUAL(neg_reloaded.getMSExperiment()[0].getMetaValue(shifted_key), 1)
    TEST_EQUAL(neg_reloaded.getMSExperiment()[1].getMetaValue(shifted_key), 2)
    TEST_EQUAL(neg_reloaded.getMSExperiment()[0].getMetaValue(kept_key), 5) // an axis starting at 1 or above is not shifted
    const MSImagingGeometry& neg_geom = neg_reloaded.getGeometry();
    TEST_TRUE(neg_geom.getRasterStamp() == (on_y ? RasterStamp{1, 2, 5, 1, 1} : RasterStamp{2, 1, 1, 5, 1}))
    TEST_TRUE(neg_geom.find(PixelCoord{0, 0}) == SpectrumIndex(0))
    TEST_TRUE(neg_geom.find(on_y ? PixelCoord{0, 1} : PixelCoord{1, 0}) == SpectrumIndex(1))
  }

  // Spectrum 0 owns a pixel at file x 0, spectrum 1 owns none and keeps its coordinate keys: the shift is taken
  // over both, without a raster spanning them
  auto farApartExperiment = [&](Int far_x)
  {
    MSExperiment far_spectra;
    far_spectra.addSpectrum(makePixelSpectrum_(7, 7, 100.0, 10.0f));
    far_spectra.addSpectrum(makePixelSpectrum_(far_x, 1, 101.0, 20.0f));
    const std::vector<CoordinateRecord> far_records{{FileCoord{0, 1, 1}, SpectrumIndex(0)}};
    return MSImagingExperiment(std::move(far_spectra), MSImagingGeometry::fromCoordinates(far_records, BuildOptions{}));
  };

  // x from 0 to INT_MAX would be written as 1 to INT_MAX + 1: rejected before any file is created
  std::string tmp_too_wide;
  NEW_TMP_FILE_EXT(tmp_too_wide, ".imzML");
  File::remove(tmp_too_wide); // a file left by an earlier run must not decide the File::exists() checks below
  File::remove(ibdPathFor_(tmp_too_wide));
  TEST_EXCEPTION_WITH_MESSAGE(Exception::InvalidValue, ImzMLFile().store(tmp_too_wide, farApartExperiment(int_max)),
    "the value 'smallest 0, largest 2147483647, shift 1' was used but is not valid; imzML export: coordinate_x "
    "shifted to start at 1 exceeds the largest imzML coordinate 2147483647")
  TEST_EQUAL(File::exists(tmp_too_wide), false)
  TEST_EQUAL(File::exists(tmp_too_wide.substr(0, tmp_too_wide.size() - 6) + ".ibd"), false)

  // x from 0 to INT_MAX - 1 is written as 1 to INT_MAX; read back without building the INT_MAX wide raster
  std::string tmp_widest;
  NEW_TMP_FILE_EXT(tmp_widest, ".imzML");
  ImzMLFile().store(tmp_widest, farApartExperiment(int_max - 1));
  ImzMLMeta widest_meta;
  std::vector<ImzMLSpectrumIndex> widest_index;
  MSExperiment widest_spectra;
  ImzMLFile().loadSpectraIndex(tmp_widest, widest_meta, widest_index, widest_spectra);
  TEST_EQUAL(widest_index.size(), 2u)
  TEST_EQUAL(widest_index[0].x, 1u)
  TEST_EQUAL(widest_index[1].x, static_cast<uint32_t>(int_max))
  TEST_EQUAL(widest_meta.max_count_x, static_cast<uint32_t>(int_max))

  // an axis that is not shifted is checked as well: spectrum 1 owns no pixel and keeps x = 4294967301 as an Int64,
  // which would be written as 5
  MSExperiment unshifted_spectra;
  unshifted_spectra.addSpectrum(makePixelSpectrum_(7, 7, 100.0, 10.0f));
  MSSpectrum no_pixel = makePixelSpectrum_(1, 1, 101.0, 20.0f);
  no_pixel.setMetaValue("coordinate_x", 4294967301LL);
  unshifted_spectra.addSpectrum(no_pixel);
  const std::vector<CoordinateRecord> unshifted_records{{FileCoord{1, 1, 1}, SpectrumIndex(0)}};
  const MSImagingExperiment unshifted(std::move(unshifted_spectra), MSImagingGeometry::fromCoordinates(unshifted_records, BuildOptions{}));
  std::string tmp_unshifted;
  NEW_TMP_FILE_EXT(tmp_unshifted, ".imzML");
  File::remove(tmp_unshifted); // a file left by an earlier run must not decide the File::exists() checks below
  File::remove(ibdPathFor_(tmp_unshifted));
  TEST_EXCEPTION_WITH_MESSAGE(Exception::InvalidValue, ImzMLFile().store(tmp_unshifted, unshifted),
    "the value 'smallest 1, largest 4294967301' was used but is not valid; imzML export: coordinate_x "
    "exceeds the largest imzML coordinate 2147483647")
  TEST_EQUAL(File::exists(tmp_unshifted), false)
  TEST_EQUAL(File::exists(ibdPathFor_(tmp_unshifted)), false)
}
END_SECTION


START_SECTION([EXTRA] store(MSImagingExperiment): the shift and the range check use the written spectra only)
{
  // an MS1 spectrum that owns the pixel at file (1, 1, 1) and an MS2 spectrum without a pixel at coordinate_x = ms2_x
  auto ms1AndMs2 = [](Int64 ms2_x)
  {
    MSExperiment spectra;
    spectra.addSpectrum(makePixelSpectrum_(7, 7, 100.0, 10.0f));
    MSSpectrum ms2 = makePixelSpectrum_(1, 1, 200.0, 20.0f);
    ms2.setMSLevel(2);
    ms2.setMetaValue("coordinate_x", ms2_x);
    spectra.addSpectrum(ms2);
    const std::vector<CoordinateRecord> records{{FileCoord{1, 1, 1}, SpectrumIndex(0)}};
    return MSImagingExperiment(std::move(spectra), MSImagingGeometry::fromCoordinates(records, BuildOptions{}));
  };
  auto writtenIndex = [](const std::string& path)
  {
    ImzMLMeta meta;
    std::vector<ImzMLSpectrumIndex> index;
    MSExperiment index_spectra;
    ImzMLFile().loadSpectraIndex(path, meta, index, index_spectra);
    return index;
  };
  PeakFileOptions ms1_only;
  ms1_only.setMSLevels({1});
  ImzMLFile ms1_file;
  ms1_file.setOptions(ms1_only);

  // excluded by the store options: the MS2 spectrum at x = 0 does not shift the MS1 spectrum
  std::string tmp_excluded_0;
  NEW_TMP_FILE_EXT(tmp_excluded_0, ".imzML");
  ms1_file.store(tmp_excluded_0, ms1AndMs2(0));
  const std::vector<ImzMLSpectrumIndex> excluded_0 = writtenIndex(tmp_excluded_0);
  TEST_EQUAL(excluded_0.size(), 1)
  TEST_EQUAL(excluded_0[0].x, 1u)

  // excluded by the store options: the MS2 spectrum above INT_MAX does not make the store throw
  std::string tmp_excluded_big;
  NEW_TMP_FILE_EXT(tmp_excluded_big, ".imzML");
  ms1_file.store(tmp_excluded_big, ms1AndMs2(2147483648LL));
  const std::vector<ImzMLSpectrumIndex> excluded_big = writtenIndex(tmp_excluded_big);
  TEST_EQUAL(excluded_big.size(), 1)
  TEST_EQUAL(excluded_big[0].x, 1u)

  // written: the MS2 spectrum at x = 0 shifts the x axis by 1
  std::string tmp_written_0;
  NEW_TMP_FILE_EXT(tmp_written_0, ".imzML");
  ImzMLFile().store(tmp_written_0, ms1AndMs2(0));
  const std::vector<ImzMLSpectrumIndex> written_0 = writtenIndex(tmp_written_0);
  TEST_EQUAL(written_0.size(), 2)
  TEST_EQUAL(written_0[0].x, 2u)
  TEST_EQUAL(written_0[1].x, 1u)

  // written: the MS2 spectrum above INT_MAX makes the store throw
  std::string tmp_written_big;
  NEW_TMP_FILE_EXT(tmp_written_big, ".imzML");
  TEST_EXCEPTION(Exception::InvalidValue, ImzMLFile().store(tmp_written_big, ms1AndMs2(2147483648LL)))

  // geometry on file plane z = 0; two spectra without a pixel, one without coordinate_z and one
  // with coordinate_z = 1: the writer writes both on plane 1, so both move to plane 2 with the shift of z
  MSExperiment z_spectra;
  z_spectra.addSpectrum(makePixelSpectrum_(7, 7, 100.0, 10.0f));
  MSSpectrum no_z = makePixelSpectrum_(5, 5, 100.0, 20.0f);
  no_z.removeMetaValue("coordinate_z");
  z_spectra.addSpectrum(no_z);
  z_spectra.addSpectrum(makePixelSpectrum_(6, 5, 100.0, 30.0f));
  const std::vector<CoordinateRecord> z_records{{FileCoord{1, 1, 0}, SpectrumIndex(0)}};
  std::string tmp_z;
  NEW_TMP_FILE_EXT(tmp_z, ".imzML");
  ImzMLFile().store(tmp_z, MSImagingExperiment(std::move(z_spectra), MSImagingGeometry::fromCoordinates(z_records, BuildOptions{})));
  const std::vector<ImzMLSpectrumIndex> z_index = writtenIndex(tmp_z);
  TEST_EQUAL(z_index.size(), 3)
  TEST_EQUAL(z_index[0].z, 1u)
  TEST_EQUAL(z_index[1].z, 2u)
  TEST_EQUAL(z_index[2].z, 2u)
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
  TEST_TRUE(img.getGeometry().find(PixelCoord{0, 0}) == SpectrumIndex(0))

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


START_SECTION(void load rejects zlib-compressed external m/z and intensity)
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

  // a coordinate above INT_MAX (valid as unsigned 32-bit) is rejected instead of wrapping to a negative pixel
  std::string big_imzml;
  NEW_TMP_FILE_EXT(big_imzml, ".imzML");
  writeDuplicatePixelImzML_(big_imzml);
  {
    std::ifstream in(big_imzml.c_str());
    std::string content((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    in.close();
    const std::string from = "name=\"position x\" value=\"1\"";
    const std::string::size_type at = content.find(from);
    TEST_NOT_EQUAL(at, std::string::npos)
    content.replace(at, from.size(), "name=\"position x\" value=\"3000000000\"");
    std::ofstream out(big_imzml.c_str(), std::ios::trunc);
    out << content;
  }
  const std::string big_message = "pixel coordinate 3000000000 of spectrum 0 (3000000000,1,1) exceeds the largest "
                                  "supported coordinate 2147483647 in: " + big_imzml;
  TEST_EXCEPTION_WITH_MESSAGE(Exception::ParseError, f.load(big_imzml, img), big_message)
  // the streaming and the index-only load reject it the same way
  struct NullConsumer : public Interfaces::IMSDataConsumer
  {
    void setExpectedSize(Size, Size) override {}
    void setExperimentalSettings(const ExperimentalSettings&) override {}
    void consumeChromatogram(MSChromatogram&) override {}
    void consumeSpectrum(MSSpectrum&) override {}
  } null_consumer;
  TEST_EXCEPTION_WITH_MESSAGE(Exception::ParseError, f.load(big_imzml, null_consumer), big_message)
  ImzMLMeta big_meta;
  std::vector<ImzMLSpectrumIndex> big_index;
  MSExperiment big_spectra;
  TEST_EXCEPTION_WITH_MESSAGE(Exception::ParseError, f.loadSpectraIndex(big_imzml, big_meta, big_index, big_spectra), big_message)
  remove(ibdPathFor_(big_imzml).c_str());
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
  TEST_TRUE(img.getGeometry().find(PixelCoord{0, 0}) == SpectrumIndex(0))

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

  const IonImage mem_img = img.extractIonImage(131.0, 10.0);
  TEST_REAL_SIMILAR(mem_img.getIntensity(0, 0), 1310.0)
  remove(ibdPathFor_(tmp_imzml).c_str());
}
END_SECTION


START_SECTION(void load rejects numpress-compressed external m/z)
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
  remove(ibdPathFor_(tmp_imzml).c_str());
}
END_SECTION


START_SECTION(void load drops zero-length aux without a ghost IM array)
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
  remove(ibdPathFor_(tmp_imzml).c_str());
}
END_SECTION


START_SECTION(void load drops inline aux when peaks are external)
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
  remove(ibdPathFor_(tmp_imzml).c_str());
}
END_SECTION


START_SECTION(void load skips aux array without a supported binary data type)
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
START_SECTION([EXTRA] in-memory and metadata-only loads give the same spectrum metadata with RT -1)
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

  // metadata only: same spectra and settings, without peaks or .ibd reads; data arrays are
  // empty but keep their metadata
  PeakFileOptions opts;
  opts.setMetadataOnly(true);
  ImzMLFile md_file;
  md_file.setOptions(opts);
  MSImagingExperiment md;
  md_file.load(tmp_imzml, md);
  TEST_EQUAL(md.getNrSpectra(), ram.getNrSpectra())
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
  TEST_EQUAL(no_fill.getNrSpectra(), 4)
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

  // metadata only needs the .ibd as well: an imzML without it is malformed
  remove(ibdPathFor_(tmp_imzml).c_str());
  MSImagingExperiment md_no_ibd;
  TEST_EXCEPTION(Exception::FileNotFound, md_file.load(tmp_imzml, md_no_ibd))

  remove(tmp_imzml.c_str());
}
END_SECTION


START_SECTION([EXTRA] load: bounding-box raster with the minimum coordinate as origin on the lowest z plane)
{
  // pixels at x 5..6, y 7..8 on plane z = 2, and one spectrum on plane z = 3
  MSExperiment exp;
  auto add = [&exp](Int x, Int y, Int z, double mz)
  {
    MSSpectrum s = makePixelSpectrum_(x, y, mz, 100.0f);
    s.setMetaValue("coordinate_z", z);
    exp.addSpectrum(s);
  };
  add(5, 7, 2, 100.0);
  add(6, 7, 2, 101.0);
  add(6, 8, 2, 102.0);
  add(5, 7, 3, 103.0);
  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  ImzMLFile().store(tmp_imzml, exp);

  MSImagingExperiment img;
  ImzMLFile().load(tmp_imzml, img);
  TEST_EQUAL(img.getMSExperiment().getNrSpectra(), 4)
  const MSImagingGeometry& geom = img.getGeometry();
  const RasterStamp stamp = geom.getRasterStamp();
  TEST_EQUAL(stamp.width, 2)
  TEST_EQUAL(stamp.height, 2)
  TEST_EQUAL(stamp.origin_x, 5)
  TEST_EQUAL(stamp.origin_y, 7)
  TEST_EQUAL(stamp.z, 2)
  TEST_EQUAL(geom.getPixels().size(), 3)
  TEST_TRUE(geom.find(PixelCoord{0, 0}) == SpectrumIndex(0))
  TEST_TRUE(geom.find(PixelCoord{1, 0}) == SpectrumIndex(1))
  TEST_TRUE(geom.find(PixelCoord{1, 1}) == SpectrumIndex(2))
  TEST_FALSE(geom.find(PixelCoord{0, 1}).has_value())
  TEST_FALSE(geom.getPixelOfSpectrum(SpectrumIndex(3)).has_value()) // the other plane
  // the geometry reports the file coordinates of every pixel
  for (const MSImagingGeometry::Pixel& p : geom.getPixels())
  {
    const FileCoord c = geom.toFile(PixelCoord{p.x, p.y});
    const MSSpectrum& spec = img.getMSExperiment()[p.spectrum_index.value()];
    TEST_EQUAL(c.x, static_cast<Int>(spec.getMetaValue("coordinate_x")))
    TEST_EQUAL(c.y, static_cast<Int>(spec.getMetaValue("coordinate_y")))
    TEST_EQUAL(c.z, static_cast<Int>(spec.getMetaValue("coordinate_z")))
  }

  // the bundled example: 1-based coordinates on plane 1
  MSImagingExperiment example;
  ImzMLFile().load(imzml_path, example);
  const MSImagingGeometry& example_geom = example.getGeometry();
  TEST_TRUE(example_geom.getRasterStamp() == (RasterStamp{3, 3, 1, 1, 1}))
  TEST_EQUAL(example_geom.getPixels().size(), 9)
  for (const MSImagingGeometry::Pixel& p : example_geom.getPixels())
  {
    const FileCoord c = example_geom.toFile(PixelCoord{p.x, p.y});
    const MSSpectrum& spec = example.getMSExperiment()[p.spectrum_index.value()];
    TEST_EQUAL(c.x, static_cast<Int>(spec.getMetaValue("coordinate_x")))
    TEST_EQUAL(c.y, static_cast<Int>(spec.getMetaValue("coordinate_y")))
    TEST_EQUAL(c.z, static_cast<Int>(spec.getMetaValue("coordinate_z")))
  }
  remove(ibdPathFor_(tmp_imzml).c_str());
}
END_SECTION


START_SECTION([EXTRA] load: a pixel outside the declared grid becomes a pixel)
{
  MSExperiment exp;
  exp.addSpectrum(makePixelSpectrum_(1, 1, 100.0, 10.0f));
  exp.addSpectrum(makePixelSpectrum_(4, 1, 101.0, 20.0f));
  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  ImzMLFile().store(tmp_imzml, exp);

  // declare a grid of 2 x 1 pixels, smaller than the coordinate x = 4 the file contains
  {
    std::ifstream in(tmp_imzml.c_str());
    std::string xml((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    in.close();
    const std::string::size_type acc = xml.find("accession=\"IMS:1000042\"");
    TEST_NOT_EQUAL(acc, std::string::npos)
    const std::string::size_type value = xml.find("value=\"4\"", acc);
    TEST_NOT_EQUAL(value, std::string::npos)
    xml.replace(value, 9, "value=\"2\"");
    std::ofstream out(tmp_imzml.c_str(), std::ios::trunc);
    out << xml;
  }

  MSImagingExperiment img;
  ImzMLFile().load(tmp_imzml, img);
  TEST_EQUAL(static_cast<UInt>(img.getMSExperiment().getMetaValue("imzml:max_count_x")), 4) // the bounding box of the file
  const MSImagingGeometry& geom = img.getGeometry();
  TEST_EQUAL(geom.getRasterStamp().width, 4)
  TEST_EQUAL(geom.getRasterStamp().height, 1)
  TEST_EQUAL(geom.getPixels().size(), 2)
  TEST_TRUE(geom.find(PixelCoord{3, 0}) == SpectrumIndex(1))
  remove(ibdPathFor_(tmp_imzml).c_str());
}
END_SECTION


START_SECTION([EXTRA] load: an MS-level filter and a retention-time range keep every spectrum)
{
  // four pixels: MS1 at 10 s, MS2 at 20 s with an ion mobility array, MS1 without a time, MS1 at 30 s
  MSExperiment original;
  for (Int i = 0; i < 4; ++i)
  {
    MSSpectrum s = makePixelSpectrum_(1 + i % 2, 1 + i / 2, 100.0 + i, 10.0f * (i + 1));
    s.setMSLevel(i == 1 ? 2 : 1);
    s.setNativeID("spectrum=" + StringUtils::toStr(i + 1));
    MSSpectrum::FloatDataArray im;
    im.setName("mean inverse reduced ion mobility array");
    im.push_back(0.8f);
    s.getFloatDataArrays().push_back(im);
    original.addSpectrum(s);
  }
  original[0].setMetaValue("scan_start_time", 10.0);
  original[1].setMetaValue("scan_start_time", 20.0);
  original[3].setMetaValue("scan_start_time", 30.0);
  original.setMetaValue("imzml:imaging_mode", "processed");
  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  ImzMLFile().store(tmp_imzml, original);

  MSImagingExperiment all;
  ImzMLFile().load(tmp_imzml, all);
  TEST_EQUAL(all.getMSExperiment().getNrSpectra(), 4)

  // the filtered spectrum equals the unfiltered one without peaks and data arrays, plus the flag
  auto emptied = [&all](Size i)
  {
    MSSpectrum ref = all.getMSExperiment()[i];
    ref.clear(false);
    ref.setMetaValue("filtered_by_load_option", true);
    return ref;
  };

  // MS-level filter: the MS2 spectrum is kept empty and owns no pixel; the raster does not change
  {
    PeakFileOptions opts;
    opts.setMSLevels({1});
    ImzMLFile f;
    f.setOptions(opts);
    MSImagingExperiment img;
    f.load(tmp_imzml, img);
    const MSExperiment& exp = img.getMSExperiment();
    TEST_EQUAL(exp.getNrSpectra(), 4)
    TEST_TRUE(exp[1].empty())
    TEST_TRUE(exp[1].getFloatDataArrays().empty())
    TEST_TRUE(exp[1].metaValueExists("filtered_by_load_option"))
    TEST_TRUE(exp[1] == emptied(1))
    TEST_EQUAL(exp[1].getNativeID(), "spectrum=2")
    TEST_EQUAL(exp[1].getMSLevel(), 2)
    TEST_REAL_SIMILAR(static_cast<double>(exp[1].getMetaValue("scan_start_time")), 20.0)
    for (Size i : {0, 2, 3})
    {
      TEST_FALSE(exp[i].metaValueExists("filtered_by_load_option"))
      TEST_TRUE(exp[i] == all.getMSExperiment()[i])
    }
    TEST_TRUE(img.getGeometry().getRasterStamp() == all.getGeometry().getRasterStamp())
    TEST_EQUAL(img.getGeometry().getPixels().size(), 3)
    TEST_FALSE(img.getGeometry().find(PixelCoord{1, 0}).has_value())
    TEST_FALSE(img.getGeometry().getPixelOfSpectrum(SpectrumIndex(1)).has_value())
  }

  // retention-time range: the spectra outside are kept empty, the one without a time is kept as it is
  {
    PeakFileOptions opts;
    opts.setRTRange(DRange<1>(DPosition<1>(5.0), DPosition<1>(15.0)));
    ImzMLFile f;
    f.setOptions(opts);
    MSImagingExperiment img;
    f.load(tmp_imzml, img);
    const MSExperiment& exp = img.getMSExperiment();
    TEST_EQUAL(exp.getNrSpectra(), 4)
    TEST_TRUE(exp[0] == all.getMSExperiment()[0])
    TEST_TRUE(exp[1] == emptied(1))
    TEST_TRUE(exp[2] == all.getMSExperiment()[2]) // no scan time: kept
    TEST_FALSE(exp[2].empty())
    TEST_TRUE(exp[3] == emptied(3))
    TEST_TRUE(img.getGeometry().getRasterStamp() == all.getGeometry().getRasterStamp())
    TEST_EQUAL(img.getGeometry().getPixels().size(), 2)
  }

  // the streaming load still drops the filtered spectra
  {
    struct CountConsumer : public Interfaces::IMSDataConsumer
    {
      Size count {0};
      void setExpectedSize(Size, Size) override {}
      void setExperimentalSettings(const ExperimentalSettings&) override {}
      void consumeChromatogram(MSChromatogram&) override {}
      void consumeSpectrum(MSSpectrum& s) override
      {
        TEST_FALSE(s.metaValueExists("filtered_by_load_option"))
        ++count;
      }
    } consumer;
    PeakFileOptions opts;
    opts.setMSLevels({1});
    ImzMLFile f;
    f.setOptions(opts);
    f.load(tmp_imzml, consumer);
    TEST_EQUAL(consumer.count, 3)
  }

  // loading a file with fewer spectra into an experiment that holds more
  {
    MSImagingExperiment img;
    ImzMLFile().load(imzml_path, img);
    TEST_EQUAL(img.getMSExperiment().getNrSpectra(), 9)
    ImzMLFile().load(tmp_imzml, img);
    TEST_EQUAL(img.getMSExperiment().getNrSpectra(), 4)
    TEST_EQUAL(img.getGeometry().getPixels().size(), 4)
  }
  remove(ibdPathFor_(tmp_imzml).c_str());
}
END_SECTION


START_SECTION([EXTRA] load: with two spectra at one pixel an MS-level filter that empties the first gives the pixel to the second)
{
  MSExperiment original;
  MSSpectrum first = makePixelSpectrum_(1, 1, 100.0, 10.0f);
  first.setMSLevel(2);
  original.addSpectrum(first);
  MSSpectrum second = makePixelSpectrum_(1, 1, 101.0, 20.0f);
  second.setMSLevel(1);
  original.addSpectrum(second);
  MSSpectrum third = makePixelSpectrum_(2, 1, 102.0, 30.0f);
  third.setMSLevel(1);
  original.addSpectrum(third);
  original.setMetaValue("imzml:imaging_mode", "processed");
  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  ImzMLFile().store(tmp_imzml, original);

  MSImagingExperiment all;
  ImzMLFile().load(tmp_imzml, all);
  TEST_TRUE(all.getGeometry().find(PixelCoord{0, 0}) == SpectrumIndex(0))

  PeakFileOptions opts;
  opts.setMSLevels({1});
  ImzMLFile f;
  f.setOptions(opts);
  MSImagingExperiment img;
  f.load(tmp_imzml, img);
  TEST_EQUAL(img.getMSExperiment().getNrSpectra(), 3)
  TEST_TRUE(img.getGeometry().find(PixelCoord{0, 0}) == SpectrumIndex(1))
  TEST_TRUE(img.getGeometry().find(PixelCoord{1, 0}) == SpectrumIndex(2))
  TEST_TRUE(img.getGeometry().getRasterStamp() == all.getGeometry().getRasterStamp())
  remove(ibdPathFor_(tmp_imzml).c_str());
}
END_SECTION


START_SECTION([EXTRA] store: a spectrum emptied by a load option and replaced through a setter is written with its peaks)
{
  MSExperiment original;
  const std::vector<std::pair<Int, Int>> coords {{1, 1}, {2, 1}, {1, 2}, {2, 2}};
  for (Size i = 0; i < coords.size(); ++i)
  {
    MSSpectrum s = makePixelSpectrum_(coords[i].first, coords[i].second, 100.0 + i, 10.0f);
    s.setMSLevel(i == 1 ? 2 : 1);
    original.addSpectrum(s);
  }
  original.setMetaValue("imzml:imaging_mode", "processed");
  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  ImzMLFile().store(tmp_imzml, original);

  PeakFileOptions opts;
  opts.setMSLevels({1});
  ImzMLFile filtering;
  filtering.setOptions(opts);

  // by pixel: a copy of the emptied spectrum 1 with a peak replaces the spectrum at pixel (0, 0)
  {
    MSImagingExperiment img;
    filtering.load(tmp_imzml, img);
    MSSpectrum s = img.getMSExperiment()[1];
    s.push_back(Peak1D(500.0, 30.0f));
    img.setSpectrum(PixelCoord{0, 0}, s);
    std::string out;
    NEW_TMP_FILE_EXT(out, ".imzML");
    ImzMLFile().store(out, img);

    MSImagingExperiment back;
    ImzMLFile().load(out, back);
    TEST_EQUAL(back.getMSExperiment().getNrSpectra(), 3) // spectrum 1 is still emptied and not written
    ABORT_IF(back.getMSExperiment().getNrSpectra() == 0)
    const MSSpectrum& s0 = back.getMSExperiment()[0];
    ABORT_IF(s0.empty())
    TEST_REAL_SIMILAR(s0[0].getMZ(), 500.0)
    TEST_EQUAL(static_cast<Int>(s0.getMetaValue("coordinate_x")), 1)
    TEST_EQUAL(static_cast<Int>(s0.getMetaValue("coordinate_y")), 1)
    remove(ibdPathFor_(out).c_str());
  }

  // by index: spectrum 1 is replaced by an edited copy of itself (claim 2) or by a newly built spectrum without keys
  // (claim 1); the edited copy comes first, as the store of claim 1 throws where the coordinate keys are lost
  for (const bool edited_copy : {true, false})
  {
    MSImagingExperiment img;
    filtering.load(tmp_imzml, img);
    TEST_TRUE(img.getMSExperiment()[1].metaValueExists("filtered_by_load_option"))
    MSSpectrum s = edited_copy ? img.getMSExperiment()[1] : MSSpectrum();
    s.push_back(Peak1D(500.0, 30.0f));
    img.setSpectrum(SpectrumIndex(1), s);
    std::string out;
    NEW_TMP_FILE_EXT(out, ".imzML");
    ImzMLFile().store(out, img);

    MSImagingExperiment back;
    ImzMLFile().load(out, back);
    TEST_EQUAL(back.getMSExperiment().getNrSpectra(), 4)
    ABORT_IF(back.getMSExperiment().getNrSpectra() < 2)
    const MSSpectrum& s1 = back.getMSExperiment()[1];
    TEST_EQUAL(s1.size(), 1)
    ABORT_IF(s1.empty())
    TEST_REAL_SIMILAR(s1[0].getMZ(), 500.0)
    TEST_EQUAL(static_cast<Int>(s1.getMetaValue("coordinate_x")), 2)
    TEST_EQUAL(static_cast<Int>(s1.getMetaValue("coordinate_y")), 1)
    TEST_TRUE(back.getGeometry().find(PixelCoord{1, 0}) == SpectrumIndex(1))
    remove(ibdPathFor_(out).c_str());
  }
  remove(ibdPathFor_(tmp_imzml).c_str());
}
END_SECTION


START_SECTION([EXTRA] load: an MS-level filter on a file that names no MS level empties every spectrum)
{
  // the bundled continuous example names no MS level: its spectra count as level 1
  PeakFileOptions opts;
  opts.setMSLevels({2});
  ImzMLFile f;
  f.setOptions(opts);
  MSImagingExperiment img;
  f.load(imzml_path, img);
  const MSExperiment& exp = img.getMSExperiment();
  TEST_EQUAL(exp.getNrSpectra(), 9)
  for (Size i = 0; i < exp.getNrSpectra(); ++i)
  {
    TEST_TRUE(exp[i].empty())
    TEST_TRUE(exp[i].metaValueExists("filtered_by_load_option"))
    TEST_TRUE(exp[i].metaValueExists("coordinate_x"))
  }
  TEST_TRUE(img.getGeometry().getRasterStamp() == (RasterStamp{3, 3, 1, 1, 1}))
  TEST_EQUAL(img.getGeometry().getPixels().size(), 0)
}
END_SECTION


START_SECTION([EXTRA] load: a precursor range keeps every spectrum in both precursor modes)
{
  // spectrum 0: MS1 without a precursor; spectrum 1: MS2 with isolation window target 400 and selected
  // ion 401; spectrum 2: MS2 with the selected ion 500 only
  const std::string precursors_path = OPENMS_GET_TEST_DATA_PATH("ImzMLFile_3_Precursors.imzML");
  auto filteredOf = [](bool selected_ion, double lo, double hi, const std::string& path)
  {
    PeakFileOptions opts;
    opts.setPrecursorMZSelectedIon(selected_ion);
    opts.setPrecursorMZRange(DRange<1>(DPosition<1>(lo), DPosition<1>(hi)));
    ImzMLFile f;
    f.setOptions(opts);
    MSImagingExperiment img;
    f.load(path, img);
    std::vector<bool> filtered;
    for (const MSSpectrum& s : img.getMSExperiment())
    {
      filtered.push_back(s.metaValueExists("filtered_by_load_option"));
      TEST_EQUAL(s.empty(), filtered.back())
      TEST_EQUAL(s.getPrecursors().size(), s.getMSLevel() == 2 ? 1u : 0u) // the metadata stays
    }
    return filtered;
  };

  // target mode: the isolation window target is tested; spectrum 2 has none and is never filtered
  TEST_TRUE(filteredOf(false, 399.0, 400.5, precursors_path) == std::vector<bool>({false, false, false}))
  TEST_TRUE(filteredOf(false, 450.0, 600.0, precursors_path) == std::vector<bool>({false, true, false}))
  TEST_TRUE(filteredOf(false, 0.0, 10.0, precursors_path) == std::vector<bool>({false, true, false}))
  // selected-ion mode: the selected ion is tested
  TEST_TRUE(filteredOf(true, 450.0, 600.0, precursors_path) == std::vector<bool>({false, true, false}))
  TEST_TRUE(filteredOf(true, 400.5, 401.5, precursors_path) == std::vector<bool>({false, false, true}))

  // a copy whose spectrum 2 has the selected ion m/z inf: every spectrum is kept without a range set by the caller
  std::string inf_path;
  NEW_TMP_FILE_EXT(inf_path, ".imzML");
  {
    std::ifstream in(precursors_path.c_str());
    std::string content((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    const std::string from = "name=\"selected ion m/z\" value=\"500.0\"";
    const std::string::size_type at = content.find(from);
    TEST_NOT_EQUAL(at, std::string::npos)
    content.replace(at, from.size(), "name=\"selected ion m/z\" value=\"inf\"");
    std::ofstream(inf_path.c_str(), std::ios::trunc) << content;
    std::ifstream ibd_in(ibdPathFor_(precursors_path).c_str(), std::ios::binary);
    std::ofstream(ibdPathFor_(inf_path).c_str(), std::ios::binary | std::ios::trunc) << ibd_in.rdbuf();
  }
  MSImagingExperiment inf_img;
  ImzMLFile().load(inf_path, inf_img);
  TEST_EQUAL(inf_img.getMSExperiment().getNrSpectra(), 3)
  TEST_EQUAL(inf_img.getGeometry().getNumberOfPixels(), 3)
  TEST_TRUE(inf_img.getMSExperiment().getSpectra().back().getPrecursors()[0].getMZ() == std::numeric_limits<double>::infinity())
  for (const MSSpectrum& s : inf_img.getMSExperiment())
  {
    TEST_FALSE(s.metaValueExists("filtered_by_load_option"))
    TEST_FALSE(s.empty())
  }
  // with a range set, it is kept and isFiltered decides: in selected-ion mode inf is tested and lies outside
  // every range (DRange::encloses is half-open), so it is filtered; in target mode it is not tested
  TEST_TRUE(filteredOf(true, 450.0, 600.0, inf_path) == std::vector<bool>({false, true, true}))
  TEST_TRUE(filteredOf(false, 450.0, 600.0, inf_path) == std::vector<bool>({false, true, false}))
  remove(ibdPathFor_(inf_path).c_str());
}
END_SECTION


START_SECTION([EXTRA] store writes the original file coordinates)
{
  // a file whose coordinates start at 50 is written back with coordinates starting at 50
  MSExperiment exp;
  exp.addSpectrum(makePixelSpectrum_(50, 60, 100.0, 10.0f));
  exp.addSpectrum(makePixelSpectrum_(51, 60, 101.0, 20.0f));
  exp.addSpectrum(makePixelSpectrum_(50, 61, 102.0, 30.0f));
  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  ImzMLFile().store(tmp_imzml, exp);

  MSImagingExperiment img;
  ImzMLFile().load(tmp_imzml, img);
  std::string tmp_again;
  NEW_TMP_FILE_EXT(tmp_again, ".imzML");
  ImzMLFile().store(tmp_again, img);
  MSImagingExperiment again;
  ImzMLFile().load(tmp_again, again);
  TEST_EQUAL(again.getMSExperiment().getNrSpectra(), 3)
  TEST_EQUAL(static_cast<Int>(again.getMSExperiment()[0].getMetaValue("coordinate_x")), 50)
  TEST_EQUAL(static_cast<Int>(again.getMSExperiment()[0].getMetaValue("coordinate_y")), 60)
  TEST_EQUAL(static_cast<Int>(again.getMSExperiment()[1].getMetaValue("coordinate_x")), 51)
  TEST_EQUAL(again.getGeometry().getRasterStamp().origin_x, 50)
  TEST_EQUAL(again.getGeometry().getRasterStamp().origin_y, 60)
  TEST_TRUE(again.getGeometry().getRasterStamp() == img.getGeometry().getRasterStamp())

  remove(ibdPathFor_(tmp_imzml).c_str());
  remove(ibdPathFor_(tmp_again).c_str());
}
END_SECTION


START_SECTION([EXTRA] store leaves out the spectra a load option emptied)
{
  // a continuous file (one shared m/z axis) with MS1 and MS2 spectra
  MSExperiment original;
  original.setMetaValue("imzml:imaging_mode", "continuous");
  for (Int i = 0; i < 4; ++i)
  {
    MSSpectrum s = makePixelSpectrum_(1 + i, 1, 100.0, 10.0f * (i + 1));
    s.push_back(Peak1D(200.0, 5.0f));
    s.setMSLevel(i % 2 == 0 ? 1 : 2);
    original.addSpectrum(s);
  }
  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  ImzMLFile().store(tmp_imzml, original);

  PeakFileOptions opts;
  opts.setMSLevels({1});
  ImzMLFile f;
  f.setOptions(opts);
  MSImagingExperiment img;
  f.load(tmp_imzml, img);
  TEST_EQUAL(img.getMSExperiment().getNrSpectra(), 4)

  std::string tmp_stored;
  NEW_TMP_FILE_EXT(tmp_stored, ".imzML");
  ImzMLFile().store(tmp_stored, img); // the emptied spectra would not fit the shared m/z axis
  MSImagingExperiment reloaded;
  ImzMLFile().load(tmp_stored, reloaded);
  const MSExperiment& exp = reloaded.getMSExperiment();
  TEST_EQUAL(exp.getMetaValue("imzml:imaging_mode"), "continuous")
  TEST_EQUAL(exp.getNrSpectra(), 2)
  for (Size i = 0; i < exp.getNrSpectra(); ++i)
  {
    TEST_EQUAL(exp[i].getMSLevel(), 1)
    TEST_EQUAL(exp[i].size(), 2)
    TEST_FALSE(exp[i].metaValueExists("filtered_by_load_option"))
  }
  TEST_EQUAL(static_cast<Int>(exp[1].getMetaValue("coordinate_x")), 3)

  // the MSExperiment overload, with a new ImzMLFile (without the load options), leaves them out as well
  std::string tmp_stored_exp;
  NEW_TMP_FILE_EXT(tmp_stored_exp, ".imzML");
  ImzMLFile().store(tmp_stored_exp, img.getMSExperiment());
  MSImagingExperiment reloaded_exp;
  ImzMLFile().load(tmp_stored_exp, reloaded_exp);
  TEST_EQUAL(reloaded_exp.getMSExperiment().getMetaValue("imzml:imaging_mode"), "continuous")
  TEST_EQUAL(reloaded_exp.getMSExperiment().getNrSpectra(), 2)
  TEST_EQUAL(reloaded_exp.getGeometry().getNumberOfPixels(), 2)
  for (const MSSpectrum& s : reloaded_exp.getMSExperiment())
  {
    TEST_EQUAL(s.getMSLevel(), 1)
    TEST_EQUAL(s.size(), 2)
  }

  // a processed file (one m/z axis per spectrum): the same store writes no empty spectra
  MSExperiment processed;
  for (Int i = 0; i < 4; ++i)
  {
    MSSpectrum s = makePixelSpectrum_(1 + i, 1, 100.0 + i, 10.0f);
    s.setMSLevel(i % 2 == 0 ? 1 : 2);
    processed.addSpectrum(s);
  }
  std::string tmp_processed;
  NEW_TMP_FILE_EXT(tmp_processed, ".imzML");
  ImzMLFile().store(tmp_processed, processed);
  MSImagingExperiment img_processed;
  f.load(tmp_processed, img_processed);
  std::string tmp_processed_stored;
  NEW_TMP_FILE_EXT(tmp_processed_stored, ".imzML");
  ImzMLFile().store(tmp_processed_stored, img_processed.getMSExperiment());
  MSImagingExperiment reloaded_processed;
  ImzMLFile().load(tmp_processed_stored, reloaded_processed);
  TEST_EQUAL(reloaded_processed.getMSExperiment().getMetaValue("imzml:imaging_mode"), "processed")
  TEST_EQUAL(reloaded_processed.getMSExperiment().getNrSpectra(), 2)
  TEST_EQUAL(reloaded_processed.getGeometry().getNumberOfPixels(), 2)
  for (const MSSpectrum& s : reloaded_processed.getMSExperiment())
  {
    TEST_EQUAL(s.getMSLevel(), 1)
    TEST_EQUAL(s.size(), 1)
  }

  remove(ibdPathFor_(tmp_imzml).c_str());
  remove(ibdPathFor_(tmp_stored).c_str());
  remove(ibdPathFor_(tmp_stored_exp).c_str());
  remove(ibdPathFor_(tmp_processed).c_str());
  remove(ibdPathFor_(tmp_processed_stored).c_str());
}
END_SECTION


START_SECTION([EXTRA] load rejects m/z and intensity arrays without IMS:1000101 (external data))
{
  // spectrum 1 has one peak, spectrum 2 none (external arrays of length 0)
  MSExperiment exp;
  exp.addSpectrum(makePixelSpectrum_(1, 1, 100.0, 10.0f));
  MSSpectrum no_peaks = makePixelSpectrum_(2, 1, 100.0, 10.0f);
  no_peaks.clear(false);
  exp.addSpectrum(no_peaks);
  std::string stored;
  NEW_TMP_FILE_EXT(stored, ".imzML");
  ImzMLFile().store(stored, exp);
  std::ifstream in(stored.c_str());
  const std::string content((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
  // writes text as an .imzML at path, next to a copy of the stored .ibd
  auto writeCopy = [&](const std::string& path, const std::string& text)
  {
    std::ofstream(path.c_str(), std::ios::trunc) << text;
    std::ifstream ibd_in(ibdPathFor_(stored).c_str(), std::ios::binary);
    std::ofstream(ibdPathFor_(path).c_str(), std::ios::binary | std::ios::trunc) << ibd_in.rdbuf();
  };
  const std::string external = "<cvParam cvRef=\"IMS\" accession=\"IMS:1000101\" name=\"external data\" value=\"true\"/>";
  auto message = [](const std::string& array, const std::string& path)
  {
    return "imzML spectrum 'spectrum=1' at pixel (1,1,1) has an " + array + " array without IMS:1000101 (external data); "
           "imzML requires the m/z and intensity arrays in the .ibd in: " + path;
  };
  // spectrum 1 with its m/z array (or only its intensity array) inline: the term IMS:1000101 is removed from the
  // referenceable parameter group and the values go into <binary> (100.0 as little-endian 64-bit float, 10.0 as
  // little-endian 32-bit float)
  auto inlineArrays = [&](bool mz_too)
  {
    std::string text = content;
    const std::string::size_type first = text.find(external);
    TEST_NOT_EQUAL(first, std::string::npos)
    const std::string::size_type second = text.find(external, first + 1);
    TEST_NOT_EQUAL(second, std::string::npos)
    text.erase(second, external.size()); // intensityArray group
    if (mz_too)
    {
      text.erase(first, external.size()); // mzArray group
    }
    std::string::size_type at = text.find("<binary/>");
    if (mz_too)
    {
      text.replace(at, 9, "<binary>AAAAAAAAWUA=</binary>");
    }
    at = text.find("<binary/>", at + 9);
    text.replace(at, 9, "<binary>AAAgQQ==</binary>");
    return text;
  };

  std::string inline_mz;
  NEW_TMP_FILE_EXT(inline_mz, ".imzML");
  writeCopy(inline_mz, inlineArrays(true));
  const std::string message_mz = message("m/z", inline_mz);
  MSImagingExperiment img;
  TEST_EXCEPTION_WITH_MESSAGE(Exception::ParseError, ImzMLFile().load(inline_mz, img), message_mz)
  struct NullConsumer : public Interfaces::IMSDataConsumer
  {
    void setExpectedSize(Size, Size) override {}
    void setExperimentalSettings(const ExperimentalSettings&) override {}
    void consumeChromatogram(MSChromatogram&) override {}
    void consumeSpectrum(MSSpectrum&) override {}
  } null_consumer;
  TEST_EXCEPTION_WITH_MESSAGE(Exception::ParseError, ImzMLFile().load(inline_mz, null_consumer), message_mz)
  ImzMLMeta meta;
  std::vector<ImzMLSpectrumIndex> index;
  MSExperiment spectra;
  TEST_EXCEPTION_WITH_MESSAGE(Exception::ParseError, ImzMLFile().loadSpectraIndex(inline_mz, meta, index, spectra, "", true), message_mz)
  // also a metadata-only load
  PeakFileOptions metadata_only;
  metadata_only.setMetadataOnly(true);
  ImzMLFile f_metadata;
  f_metadata.setOptions(metadata_only);
  TEST_EXCEPTION_WITH_MESSAGE(Exception::ParseError, f_metadata.load(inline_mz, img), message_mz)

  // only the intensity array inline
  std::string inline_int;
  NEW_TMP_FILE_EXT(inline_int, ".imzML");
  writeCopy(inline_int, inlineArrays(false));
  TEST_EXCEPTION_WITH_MESSAGE(Exception::ParseError, ImzMLFile().load(inline_int, img), message("intensity", inline_int))

  // inline arrays on a spectrum that the options filter out (MS level 2, options MS level 1): also the streaming load
  // and the index without keep_filtered, which skip that spectrum, throw
  std::string inline_ms2;
  NEW_TMP_FILE_EXT(inline_ms2, ".imzML");
  {
    std::string text = inlineArrays(true);
    const std::string ms1 = "name=\"ms level\" value=\"1\"";
    text.replace(text.find(ms1), ms1.size(), "name=\"ms level\" value=\"2\"");
    writeCopy(inline_ms2, text);
  }
  PeakFileOptions ms1_only;
  ms1_only.setMSLevels({1});
  ImzMLFile f_ms1;
  f_ms1.setOptions(ms1_only);
  TEST_EXCEPTION_WITH_MESSAGE(Exception::ParseError, f_ms1.load(inline_ms2, null_consumer), message("m/z", inline_ms2))
  TEST_EXCEPTION_WITH_MESSAGE(Exception::ParseError, f_ms1.loadSpectraIndex(inline_ms2, meta, index, spectra, "", false),
                              message("m/z", inline_ms2))

  // IMS:1000101 missing from both groups while the arrays keep their .ibd offset and length and an empty <binary/>
  std::string not_external;
  NEW_TMP_FILE_EXT(not_external, ".imzML");
  {
    std::string text = content;
    for (std::string::size_type at = text.find(external); at != std::string::npos; at = text.find(external))
    {
      text.erase(at, external.size());
    }
    writeCopy(not_external, text);
  }
  TEST_EXCEPTION_WITH_MESSAGE(Exception::ParseError, ImzMLFile().load(not_external, img), message("m/z", not_external))
  TEST_EXCEPTION_WITH_MESSAGE(Exception::ParseError, ImzMLFile().loadSpectraIndex(not_external, meta, index, spectra, "", true),
                              message("m/z", not_external))

  // a spectrum with external arrays of length 0, or without any data array, loads as a pixel without peaks
  std::string no_arrays;
  NEW_TMP_FILE_EXT(no_arrays, ".imzML");
  {
    std::string text = content;
    const std::string::size_type start = text.find("<binaryDataArrayList", text.find("id=\"spectrum=2\""));
    const std::string::size_type end = text.find("</binaryDataArrayList>", start) + std::string("</binaryDataArrayList>").size();
    text.erase(start, end - start);
    writeCopy(no_arrays, text);
  }
  for (const std::string& path : {stored, no_arrays})
  {
    MSImagingExperiment loaded;
    ImzMLFile().load(path, loaded);
    TEST_EQUAL(loaded.getMSExperiment().getNrSpectra(), 2)
    TEST_EQUAL(loaded.getGeometry().getNumberOfPixels(), 2)
    TEST_EQUAL(loaded.getMSExperiment()[0].size(), 1)
    TEST_EQUAL(loaded.getMSExperiment()[1].size(), 0)
  }

  for (const std::string& path : {stored, inline_mz, inline_int, inline_ms2, not_external, no_arrays})
  {
    remove(ibdPathFor_(path).c_str());
  }
}
END_SECTION


START_SECTION([EXTRA] a userParam filtered_by_load_option in the file does not mark a spectrum)
{
  MSExperiment exp;
  exp.addSpectrum(makePixelSpectrum_(1, 1, 100.0, 10.0f));
  exp.addSpectrum(makePixelSpectrum_(2, 1, 101.0, 20.0f));
  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  ImzMLFile().store(tmp_imzml, exp);
  {
    std::ifstream in(tmp_imzml.c_str());
    std::string content((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    in.close();
    const std::string::size_type at = content.find("<scanList"); // in spectrum 1
    TEST_NOT_EQUAL(at, std::string::npos)
    content.insert(at, "<userParam name=\"filtered_by_load_option\" value=\"true\"/>\n");
    std::ofstream(tmp_imzml.c_str(), std::ios::trunc) << content;
  }

  MSImagingExperiment img;
  ImzMLFile().load(tmp_imzml, img);
  const MSSpectrum& first = img.getMSExperiment()[0];
  TEST_FALSE(first.metaValueExists("filtered_by_load_option"))
  TEST_EQUAL(first.size(), 1)
  TEST_EQUAL(img.getGeometry().getNumberOfPixels(), 2)
  TEST_TRUE(img.getGeometry().find(PixelCoord{0, 0}) == SpectrumIndex(0))

  remove(ibdPathFor_(tmp_imzml).c_str());
}
END_SECTION

START_SECTION([EXTRA] a userParam scan_start_time in the file is not a scan start time)
{
  MSExperiment exp;
  exp.addSpectrum(makePixelSpectrum_(1, 1, 100.0, 10.0f));
  exp.addSpectrum(makePixelSpectrum_(2, 1, 101.0, 20.0f));
  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  ImzMLFile().store(tmp_imzml, exp);
  {
    std::ifstream in(tmp_imzml.c_str());
    std::string content((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    in.close();
    TEST_EQUAL(content.find("MS:1000016"), std::string::npos)
    const std::string::size_type at = content.find("<scanList"); // in spectrum 1, which has no MS:1000016
    TEST_NOT_EQUAL(at, std::string::npos)
    content.insert(at, "<userParam name=\"scan_start_time\" type=\"xsd:double\" value=\"8\"/>\n");
    std::ofstream(tmp_imzml.c_str(), std::ios::trunc) << content;
  }

  // the key is not set, and an RT range keeps the spectrum as one without a time
  ImzMLFile f;
  f.getOptions().setRTRange(DRange<1>(DPosition<1>(10.0), DPosition<1>(20.0)));
  MSImagingExperiment img;
  f.load(tmp_imzml, img);
  const MSSpectrum& first = img.getMSExperiment()[0];
  TEST_FALSE(first.metaValueExists("scan_start_time"))
  TEST_FALSE(first.metaValueExists("filtered_by_load_option"))
  TEST_EQUAL(first.size(), 1)

  remove(ibdPathFor_(tmp_imzml).c_str());
}
END_SECTION

END_TEST
