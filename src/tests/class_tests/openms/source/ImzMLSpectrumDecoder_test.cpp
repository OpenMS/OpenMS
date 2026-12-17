// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Aditya Sarna, Patrick Boschmann $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

///////////////////////////

#include <OpenMS/FORMAT/HANDLERS/ImzMLSpectrumDecoder.h>

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/FORMAT/ImzMLFile.h>
#include <OpenMS/FORMAT/OPTIONS/PeakFileOptions.h>
#include <OpenMS/IMAGING/MSImagingExperiment.h>
#include <OpenMS/IONMOBILITY/IMDataConverter.h>
#include <OpenMS/IONMOBILITY/IMTypes.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/KERNEL/MSSpectrum.h>
#include <OpenMS/KERNEL/Peak1D.h>
#include <OpenMS/SYSTEM/PathUtils.h>

#include <cstdio>
#include <fstream>
#include <iterator>
#include <sstream>

using namespace OpenMS;
using namespace std;
using Internal::ImzMLSpectrumDecoder;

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

  /// Insert a compression cvParam into the mzArray and intensityArray groups.
  bool injectCompressionOnMzIntGroups_(const std::string& imzml_path,
                                       const std::string& accession,
                                       const std::string& name,
                                       bool inject_mz = true,
                                       bool inject_intensity = true)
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
    if ((inject_intensity && !inject("intensityArray")) || (inject_mz && !inject("mzArray")))
    {
      return false;
    }
    std::ofstream out(imzml_path.c_str(), std::ios::trunc);
    out << content;
    return out.good();
  }

  /// Insert MS:1000574 into the mzArray and intensityArray referenceableParamGroups
  /// of a stored imzML so loaders see zlib-compressed external m/z / intensity.
  bool injectZlibCompressionOnMzIntGroups_(const std::string& imzml_path, bool inject_mz = true, bool inject_intensity = true)
  {
    return injectCompressionOnMzIntGroups_(imzml_path, "MS:1000574", "zlib compression", inject_mz, inject_intensity);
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

  /// Decodes spectrum @p i with a handle of its own, as one thread of a caller would.
  MSSpectrum decodeOne_(const ImzMLSpectrumDecoder& decoder, Size i,
                        ImzMLSpectrumDecoder::Arrays arrays = ImzMLSpectrumDecoder::Arrays::All)
  {
    FILE* ibd = PathUtils::fopen(decoder.getIbdPath(), "rb");
    if (ibd == nullptr)
    {
      throw Exception::FileNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, decoder.getIbdPath());
    }
    try
    {
      MSSpectrum s = decoder.decode(ibd, i, arrays);
      std::fclose(ibd);
      return s;
    }
    catch (...)
    {
      std::fclose(ibd);
      throw;
    }
  }

  Size countOf_(const std::string& text, const std::string& what)
  {
    Size n = 0;
    for (std::string::size_type p = text.find(what); p != std::string::npos; p = text.find(what, p + 1))
    {
      ++n;
    }
    return n;
  }
} // namespace

START_TEST(ImzMLSpectrumDecoder, "$Id$")

const std::string imzml_path = std::string(OPENMS_GET_TEST_DATA_PATH("ImzMLFile_1_Example_Continuous.imzML"));
const std::string imzml_processed_path = std::string(OPENMS_GET_TEST_DATA_PATH("ImzMLFile_2_Example_Processed.imzML"));

START_SECTION(static ImzMLSpectrumDecoder open(const std::string& imzml_path, const PeakFileOptions& options, const std::string& ibd_path_override = ""))
{
  const ImzMLSpectrumDecoder decoder = ImzMLSpectrumDecoder::open(imzml_path, PeakFileOptions());
  TEST_EQUAL(decoder.size(), 9)
  TEST_EQUAL(decoder.getIndex().size(), 9)
  TEST_EQUAL(decoder.getMeta().imaging_mode, "continuous")
  TEST_EQUAL(decoder.getIbdPath(), ibdPathFor_(imzml_path))
  TEST_EQUAL(decoder.getExperimentalSettings().getMetaValue("imzml:imaging_mode"), "continuous")
  TEST_EQUAL(decoder.getSpectrumMetadata(0).empty(), true)
  TEST_EQUAL(static_cast<Int>(decoder.getSpectrumMetadata(0).getMetaValue("coordinate_x")), 1)
  TEST_EXCEPTION(Exception::IndexOverflow, decoder.getSpectrumMetadata(9))

  // a pixel coordinate above INT_MAX (valid as unsigned 32-bit) is rejected, as by the loads of ImzMLFile
  std::string big_imzml;
  NEW_TMP_FILE_EXT(big_imzml, ".imzML")
  {
    std::ifstream in(imzml_path.c_str());
    std::string content((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    const std::string from = "name=\"position x\" value=\"1\"";
    const std::string::size_type at = content.find(from);
    TEST_NOT_EQUAL(at, std::string::npos)
    content.replace(at, from.size(), "name=\"position x\" value=\"3000000000\"");
    std::ofstream out(big_imzml.c_str(), std::ios::trunc);
    out << content;
  }
  TEST_EXCEPTION_WITH_MESSAGE(Exception::ParseError, ImzMLSpectrumDecoder::open(big_imzml, PeakFileOptions(), ibdPathFor_(imzml_path)),
    "pixel coordinate 3000000000 of spectrum 0 (3000000000,1,1) exceeds the largest supported coordinate 2147483647 in: " + big_imzml)
}
END_SECTION


START_SECTION(MSSpectrum decode(FILE* ibd, Size i, Arrays arrays = Arrays::All) const)
{
  // random access by spectrum index
  const ImzMLSpectrumDecoder decoder = ImzMLSpectrumDecoder::open(imzml_path, PeakFileOptions());
  TEST_EQUAL(decoder.size() > 0, true)
  if (decoder.size() > 0)
  {
    MSSpectrum s = decodeOne_(decoder, 0);
    TEST_EQUAL(s.size() > 0, true)
    const ImzMLSpectrumIndex& e0 = decoder.getIndex()[0];
    TEST_EQUAL(static_cast<Int>(s.getMetaValue("coordinate_x")), static_cast<Int>(e0.x))
    TEST_EQUAL(static_cast<Int>(s.getMetaValue("coordinate_y")), static_cast<Int>(e0.y))
    const MSSpectrum last = decodeOne_(decoder, decoder.size() - 1);
    TEST_EQUAL(last.size() > 0, true)
  }
  TEST_EXCEPTION(Exception::IndexOverflow, decodeOne_(decoder, decoder.size()))
}
END_SECTION


START_SECTION([EXTRA] open honours an explicit .ibd path override)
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

  const ImzMLSpectrumDecoder decoder = ImzMLSpectrumDecoder::open(tmp_imzml, PeakFileOptions(), real_ibd);
  TEST_EQUAL(decoder.getIbdPath(), real_ibd)
  TEST_EQUAL(decoder.size() > 0, true)
  if (decoder.size() > 0)
  {
    TEST_EQUAL(decodeOne_(decoder, 0).size() > 0, true)
  }
}
END_SECTION


START_SECTION([EXTRA] open rejects an imzML without its .ibd also with a metadata-only option)
{
  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML")
  {
    std::ifstream src(imzml_path.c_str(), std::ios::binary);
    std::ofstream dst(tmp_imzml.c_str(), std::ios::binary);
    dst << src.rdbuf();
  }
  TEST_EXCEPTION(Exception::FileNotFound, ImzMLSpectrumDecoder::open(tmp_imzml, PeakFileOptions()))
  PeakFileOptions metadata_only;
  metadata_only.setMetadataOnly(true);
  TEST_EXCEPTION(Exception::FileNotFound, ImzMLSpectrumDecoder::open(tmp_imzml, metadata_only))
  // an explicit path that does not exist; open() is a factory, so a failed open leaves no object behind
  TEST_EXCEPTION(Exception::FileNotFound, ImzMLSpectrumDecoder::open(imzml_path, PeakFileOptions(), "/nonexistent/missing.ibd"))
}
END_SECTION


START_SECTION([EXTRA] an MS-level filter keeps every spectrum in the index and flags the filtered metadata)
{
  // the bundled continuous example names no MS level: every spectrum counts as level 1
  PeakFileOptions ms2_only;
  ms2_only.setMSLevels({2});
  const ImzMLSpectrumDecoder decoder = ImzMLSpectrumDecoder::open(imzml_path, ms2_only);
  TEST_EQUAL(decoder.size(), 9)
  TEST_EQUAL(decoder.getIndex().size(), 9)
  for (Size i = 0; i < decoder.size(); ++i)
  {
    const MSSpectrum& meta = decoder.getSpectrumMetadata(i);
    TEST_TRUE(meta.metaValueExists("filtered_by_load_option"))
    TEST_TRUE(meta.empty())
    TEST_TRUE(meta.getFloatDataArrays().empty())
    TEST_TRUE(meta.metaValueExists("coordinate_x"))
  }
  // a filtered spectrum is returned as stored, without reading the .ibd
  const MSSpectrum filtered = decodeOne_(decoder, 0);
  TEST_TRUE(filtered.empty())
  TEST_TRUE(filtered.metaValueExists("filtered_by_load_option"))

  PeakFileOptions ms1_only;
  ms1_only.setMSLevels({1});
  const ImzMLSpectrumDecoder unfiltered = ImzMLSpectrumDecoder::open(imzml_path, ms1_only);
  TEST_EQUAL(unfiltered.size(), 9)
  TEST_FALSE(unfiltered.getSpectrumMetadata(0).metaValueExists("filtered_by_load_option"))
  TEST_EQUAL(decodeOne_(unfiltered, 0).size() > 0, true)
}
END_SECTION


START_SECTION([EXTRA] decode rejects zlib-compressed external m/z and intensity)
{
  MSExperiment exp;
  exp.addSpectrum(makePixelSpectrum_(1, 1, 100.0, 1000.0));

  ImzMLFile f;
  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  f.store(tmp_imzml, exp);
  TEST_TRUE(injectZlibCompressionOnMzIntGroups_(tmp_imzml))

  {
    const ImzMLSpectrumDecoder decoder = ImzMLSpectrumDecoder::open(tmp_imzml, PeakFileOptions());
    TEST_TRUE(decoder.getIndex()[0].mz_compressed)
    TEST_TRUE(decoder.getIndex()[0].int_compressed)
    TEST_EXCEPTION(Exception::ParseError, decodeOne_(decoder, 0))
  }

  remove(ibdPathFor_(tmp_imzml).c_str());

  for (const bool mz_only : {true, false})
  {
    std::string tmp_one;
    NEW_TMP_FILE_EXT(tmp_one, ".imzML");
    f.store(tmp_one, exp);
    TEST_TRUE(injectZlibCompressionOnMzIntGroups_(tmp_one, mz_only, !mz_only))
    const ImzMLSpectrumDecoder decoder = ImzMLSpectrumDecoder::open(tmp_one, PeakFileOptions());
    TEST_EQUAL(decoder.getIndex()[0].mz_compressed, mz_only)
    TEST_EQUAL(decoder.getIndex()[0].int_compressed, !mz_only)
    TEST_EXCEPTION(Exception::ParseError, decodeOne_(decoder, 0))
    remove(ibdPathFor_(tmp_one).c_str());
  }
}
END_SECTION


START_SECTION([EXTRA] decode rejects compressed zero-length aux arrays)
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

  {
    const ImzMLSpectrumDecoder decoder = ImzMLSpectrumDecoder::open(tmp_imzml, PeakFileOptions());
    TEST_EQUAL(decoder.getIndex()[0].aux.size(), 1)
    TEST_TRUE(decoder.getIndex()[0].aux[0].compressed)
    TEST_EQUAL(decoder.getIndex()[0].aux[0].length, 0)
    TEST_EXCEPTION(Exception::ParseError, decodeOne_(decoder, 0))
  }
  remove(ibdPathFor_(tmp_imzml).c_str());
}
END_SECTION


START_SECTION([EXTRA] open does not report a compressed aux array of wrong length as skipped)
{
  MSExperiment exp;
  MSSpectrum s = makePixelSpectrum_(1, 1, 100.0, 10.0f);
  MSSpectrum::FloatDataArray im;
  im.setName("mean inverse reduced ion mobility array");
  im.push_back(0.85f);
  s.getFloatDataArrays().push_back(im);
  exp.addSpectrum(s);

  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  ImzMLFile().store(tmp_imzml, exp);
  TEST_TRUE(makeNamedAuxCompressedAndEmpty_(tmp_imzml, "MS:1003006"))
  TEST_TRUE(setNamedAuxImsLength_(tmp_imzml, "MS:1003006", "2")) // one peak

  {
    std::ostringstream warnings;
    OPENMS_LOG_WARN.insert(warnings);
    const ImzMLSpectrumDecoder decoder = ImzMLSpectrumDecoder::open(tmp_imzml, PeakFileOptions());
    OPENMS_LOG_WARN.flush();
    OPENMS_LOG_WARN.remove(warnings);

    TEST_TRUE(decoder.getIndex()[0].aux[0].compressed)
    TEST_EQUAL(decoder.getIndex()[0].aux[0].length, 2)
    TEST_EQUAL(countOf_(warnings.str(), "Skipping auxiliary array"), 0)
    TEST_EXCEPTION(Exception::ParseError, decodeOne_(decoder, 0, ImzMLSpectrumDecoder::Arrays::All))
  }
  remove(ibdPathFor_(tmp_imzml).c_str());
}
END_SECTION


START_SECTION([EXTRA] decode rejects numpress-compressed external m/z)
{
  MSExperiment exp;
  exp.addSpectrum(makePixelSpectrum_(1, 1, 100.0, 1000.0f));
  ImzMLFile f;
  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  f.store(tmp_imzml, exp);
  TEST_TRUE(injectCompressionOnMzIntGroups_(tmp_imzml, "MS:1002312", "MS-Numpress linear prediction compression"))

  {
    const ImzMLSpectrumDecoder decoder = ImzMLSpectrumDecoder::open(tmp_imzml, PeakFileOptions());
    TEST_TRUE(decoder.getIndex()[0].mz_compressed)
    TEST_EXCEPTION(Exception::ParseError, decodeOne_(decoder, 0))
  }
  remove(ibdPathFor_(tmp_imzml).c_str());
}
END_SECTION


START_SECTION([EXTRA] store round-trip FloatDataArray ion mobility and non-standard)
{
  // PSI MS:1003006 ion mobility plus a free-text MS:1000786 array (in-memory half in ImzMLFile_test)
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

  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  ImzMLFile().store(tmp_imzml, original);

  // The decoder must expose the same IM + custom FloatDataArrays (index + lazy decode).
  const ImzMLSpectrumDecoder decoder = ImzMLSpectrumDecoder::open(tmp_imzml, PeakFileOptions());
  TEST_EQUAL(decoder.size(), 1)
  TEST_EQUAL(decoder.getIndex()[0].aux.size(), 2)
  TEST_FALSE(decoder.getIndex()[0].mz_compressed)
  TEST_FALSE(decoder.getIndex()[0].int_compressed)
  MSSpectrum od_spec = decodeOne_(decoder, 0);
  od_spec.sortByPosition(); // the old on-disc class sorted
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
  for (const auto& a : decoder.getIndex()[0].aux)
  {
    if (a.name == "mean inverse reduced ion mobility array")
    {
      TEST_EQUAL(a.unit_accession, std::string("MS:1002814"))
      found_im_unit = true;
    }
  }
  TEST_TRUE(found_im_unit)

  // the array selection: no auxiliary array, the ion mobility array only, every array; the IM peak
  // type is the one stored at parse time for every selection
  const MSSpectrum peaks_only = decodeOne_(decoder, 0, ImzMLSpectrumDecoder::Arrays::PeaksOnly);
  TEST_EQUAL(peaks_only.size(), 2)
  TEST_EQUAL(peaks_only.getFloatDataArrays().size(), 0)
  TEST_TRUE(peaks_only.getIMPeakType() == IMPeakType::IM_PROFILE)
  const MSSpectrum with_mobility = decodeOne_(decoder, 0, ImzMLSpectrumDecoder::Arrays::PeaksAndMobility);
  TEST_EQUAL(with_mobility.getFloatDataArrays().size(), 1)
  TEST_TRUE(with_mobility.containsIMData())
  remove(ibdPathFor_(tmp_imzml).c_str());
}
END_SECTION


START_SECTION([EXTRA] one bad aux length: open warns once and decode does not warn)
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

  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  ImzMLFile().store(tmp_imzml, original);
  TEST_TRUE(setNamedAuxImsLength_(tmp_imzml, "MS:1003006", "999999"))

  {
    std::ostringstream warnings;
    OPENMS_LOG_WARN.insert(warnings);
    const ImzMLSpectrumDecoder decoder = ImzMLSpectrumDecoder::open(tmp_imzml, PeakFileOptions());
    OPENMS_LOG_WARN.flush();
    const Size after_open = countOf_(warnings.str(), "Skipping auxiliary array");
    const MSSpectrum bad = decodeOne_(decoder, 0);
    const MSSpectrum good = decodeOne_(decoder, 1);
    OPENMS_LOG_WARN.flush();
    const std::string all = warnings.str();
    OPENMS_LOG_WARN.remove(warnings);

    TEST_EQUAL(after_open, 1)
    TEST_EQUAL(countOf_(all, "Skipping auxiliary array"), 1)
    TEST_EQUAL(decoder.size(), 4)
    TEST_FALSE(bad.containsIMData())
    TEST_TRUE(good.containsIMData())
  }
  remove(ibdPathFor_(tmp_imzml).c_str());
}
END_SECTION


START_SECTION([EXTRA] decode drops zero-length aux without a ghost IM array)
{
  MSExperiment original;
  MSSpectrum s = makePixelSpectrum_(1, 1, 100.0, 10.0f);
  MSSpectrum::FloatDataArray im;
  im.setName("mean inverse reduced ion mobility array");
  im.push_back(0.85f);
  s.getFloatDataArrays().push_back(im);
  original.addSpectrum(s);
  original.setMetaValue("imzml:imaging_mode", "processed");

  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  ImzMLFile().store(tmp_imzml, original);
  TEST_TRUE(setNamedAuxImsLength_(tmp_imzml, "MS:1003006", "0"))

  {
    const ImzMLSpectrumDecoder decoder = ImzMLSpectrumDecoder::open(tmp_imzml, PeakFileOptions());
    const MSSpectrum disc = decodeOne_(decoder, 0);
    TEST_EQUAL(disc.getFloatDataArrays().size(), 0)
    TEST_FALSE(disc.containsIMData())
    TEST_TRUE(disc.getIMPeakType() == IMPeakType::UNKNOWN)
  }
  remove(ibdPathFor_(tmp_imzml).c_str());
}
END_SECTION


START_SECTION([EXTRA] the index has no unnamed FloatDataArray)
{
  MSExperiment original;
  MSSpectrum s = makePixelSpectrum_(1, 1, 100.0, 10.0f);
  MSSpectrum::FloatDataArray unnamed;
  unnamed.push_back(1.0f);
  s.getFloatDataArrays().push_back(unnamed);
  original.addSpectrum(s);

  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  ImzMLFile().store(tmp_imzml, original);

  {
    const ImzMLSpectrumDecoder decoder = ImzMLSpectrumDecoder::open(tmp_imzml, PeakFileOptions());
    TEST_EQUAL(decoder.getIndex()[0].aux.size(), 0)
  }
  remove(ibdPathFor_(tmp_imzml).c_str());
}
END_SECTION


START_SECTION([EXTRA] decode drops phantom IntegerDataArray for integer-typed aux)
{
  MSExperiment original;
  MSSpectrum s = makePixelSpectrum_(1, 1, 100.0, 10.0f);
  MSSpectrum::FloatDataArray im;
  im.setName("mean inverse reduced ion mobility array");
  im.push_back(0.85f);
  s.getFloatDataArrays().push_back(im);
  original.addSpectrum(s);
  original.setMetaValue("imzml:imaging_mode", "processed");

  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  ImzMLFile().store(tmp_imzml, original);
  TEST_TRUE(mutateNamedBinaryDataArray_(tmp_imzml, "MS:1003006",
                                        "accession=\"MS:1000521\" name=\"32-bit float\"",
                                        "accession=\"MS:1000519\" name=\"32-bit integer\""))

  {
    const ImzMLSpectrumDecoder decoder = ImzMLSpectrumDecoder::open(tmp_imzml, PeakFileOptions());
    const MSSpectrum disc = decodeOne_(decoder, 0);
    TEST_EQUAL(disc.getIntegerDataArrays().size(), 0)
    TEST_EQUAL(disc.getFloatDataArrays().size(), 1)
  }
  remove(ibdPathFor_(tmp_imzml).c_str());
}
END_SECTION


START_SECTION([EXTRA] decode drops inline aux when peaks are external)
{
  MSExperiment original;
  MSSpectrum s = makePixelSpectrum_(1, 1, 100.0, 10.0f);
  MSSpectrum::FloatDataArray im;
  im.setName("mean inverse reduced ion mobility array");
  im.push_back(0.85f);
  s.getFloatDataArrays().push_back(im);
  original.addSpectrum(s);
  original.setMetaValue("imzml:imaging_mode", "processed");

  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  ImzMLFile().store(tmp_imzml, original);
  TEST_TRUE(mutateNamedBinaryDataArray_(tmp_imzml, "MS:1003006",
                                        "accession=\"IMS:1000101\"",
                                        "accession=\"IMS:1000000\""))

  {
    const ImzMLSpectrumDecoder decoder = ImzMLSpectrumDecoder::open(tmp_imzml, PeakFileOptions());
    TEST_EQUAL(decoder.getIndex()[0].aux.size(), 0)
    TEST_EQUAL(decodeOne_(decoder, 0).getFloatDataArrays().size(), 0)
  }
  remove(ibdPathFor_(tmp_imzml).c_str());
}
END_SECTION


START_SECTION([EXTRA] decode skips FloatDataArrays named after the peak arrays)
{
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

  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  ImzMLFile().store(tmp_imzml, original);

  {
    const ImzMLSpectrumDecoder decoder = ImzMLSpectrumDecoder::open(tmp_imzml, PeakFileOptions());
    TEST_EQUAL(decoder.getIndex()[0].aux.size(), 0)
    MSSpectrum disc = decodeOne_(decoder, 0);
    disc.sortByPosition(); // the old on-disc class sorted
    TEST_EQUAL(disc.size(), 2)
    TEST_REAL_SIMILAR(disc[0].getMZ(), 100.0)
    TEST_REAL_SIMILAR(disc[1].getMZ(), 200.0)
  }
  remove(ibdPathFor_(tmp_imzml).c_str());
}
END_SECTION


START_SECTION([EXTRA] decode gives no integer and string data arrays)
{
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

  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  ImzMLFile().store(tmp_imzml, original);

  {
    const ImzMLSpectrumDecoder decoder = ImzMLSpectrumDecoder::open(tmp_imzml, PeakFileOptions());
    const MSSpectrum disc = decodeOne_(decoder, 0);
    TEST_EQUAL(disc.getIntegerDataArrays().size(), 0)
    TEST_EQUAL(disc.getStringDataArrays().size(), 0)
    TEST_EQUAL(disc.getFloatDataArrays().size(), 1)
  }
  remove(ibdPathFor_(tmp_imzml).c_str());
}
END_SECTION


START_SECTION([EXTRA] decode skips aux array without a supported binary data type)
{
  MSExperiment original;
  MSSpectrum s = makePixelSpectrum_(1, 1, 100.0, 10.0f);
  MSSpectrum::FloatDataArray im;
  im.setName("mean inverse reduced ion mobility array");
  im.push_back(0.85f);
  s.getFloatDataArrays().push_back(im);
  original.addSpectrum(s);
  original.setMetaValue("imzml:imaging_mode", "processed");

  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML");
  ImzMLFile().store(tmp_imzml, original);
  // MS:1000520 (obsolete '16-bit float') is not a type either loader can decode
  TEST_TRUE(mutateNamedBinaryDataArray_(tmp_imzml, "MS:1003006",
                                        "accession=\"MS:1000521\" name=\"32-bit float\"",
                                        "accession=\"MS:1000520\" name=\"16-bit float\""))

  {
    const ImzMLSpectrumDecoder decoder = ImzMLSpectrumDecoder::open(tmp_imzml, PeakFileOptions());
    TEST_EQUAL(decoder.getIndex()[0].aux.size(), 1)
    TEST_TRUE(decoder.getIndex()[0].aux[0].type == ImzMLSpectrumIndex::DataType::UNKNOWN)
    const MSSpectrum disc = decodeOne_(decoder, 0);
    TEST_EQUAL(disc.size(), 1)
    TEST_EQUAL(disc.getFloatDataArrays().size(), 0)
    TEST_FALSE(disc.containsIMData())
  }
  remove(ibdPathFor_(tmp_imzml).c_str());
}
END_SECTION


START_SECTION([EXTRA] decoder and in-memory load give the same spectrum metadata with RT -1)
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

  MSExperiment ram = loadImzMLExperiment_(tmp_imzml);
  TEST_EQUAL(ram.getNrSpectra(), 4)

  {
    // every spectrum and the dataset settings equal the in-memory load
    const ImzMLSpectrumDecoder decoder = ImzMLSpectrumDecoder::open(tmp_imzml, PeakFileOptions());
    TEST_EQUAL(decoder.size(), ram.getNrSpectra())
    for (Size i = 0; i < ram.getNrSpectra(); ++i)
    {
      // MSSpectrum::operator== ignores the IM peak type and IM format: compare them explicitly
      MSSpectrum od_spec = decodeOne_(decoder, i);
      od_spec.sortByPosition(); // the old on-disc class sorted
      TEST_REAL_SIMILAR(od_spec.getRT(), -1.0)
      TEST_TRUE(od_spec == ram[i])
      TEST_TRUE(od_spec.getIMPeakType() == ram[i].getIMPeakType())
      TEST_TRUE(od_spec.getIMFormat() == ram[i].getIMFormat())
      TEST_TRUE(od_spec.getFloatDataArrays() == ram[i].getFloatDataArrays()) // incl. the array metadata
    }
    TEST_TRUE(decoder.getExperimentalSettings() == static_cast<const ExperimentalSettings&>(ram))
  }

  remove(ibdPathFor_(tmp_imzml).c_str());
  remove(tmp_imzml.c_str());
}
END_SECTION


START_SECTION([EXTRA] open rejects m/z and intensity arrays without IMS:1000101 (external data))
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

  // spectrum 1 with both arrays inline: the term IMS:1000101 is removed from both referenceable parameter groups
  // and the values go into <binary> (100.0 as little-endian 64-bit float, 10.0 as little-endian 32-bit float)
  std::string inline_text = content;
  const std::string external = "<cvParam cvRef=\"IMS\" accession=\"IMS:1000101\" name=\"external data\" value=\"true\"/>";
  for (int k = 0; k < 2; ++k)
  {
    const std::string::size_type at = inline_text.find(external);
    TEST_NOT_EQUAL(at, std::string::npos)
    inline_text.erase(at, external.size());
  }
  // the same without inline values: the arrays keep their .ibd offset and length and an empty <binary/>
  const std::string not_external_text = inline_text;
  for (const std::string b64 : {"AAAAAAAAWUA=", "AAAgQQ=="})
  {
    const std::string::size_type at = inline_text.find("<binary/>");
    TEST_NOT_EQUAL(at, std::string::npos)
    inline_text.replace(at, 9, "<binary>" + b64 + "</binary>");
  }
  // spectrum 2 without any data array
  std::string no_arrays_text = content;
  const std::string::size_type start = no_arrays_text.find("<binaryDataArrayList", no_arrays_text.find("id=\"spectrum=2\""));
  const std::string list_end = "</binaryDataArrayList>";
  no_arrays_text.erase(start, no_arrays_text.find(list_end, start) + list_end.size() - start);

  std::string inline_path;
  NEW_TMP_FILE_EXT(inline_path, ".imzML");
  std::string no_arrays_path;
  NEW_TMP_FILE_EXT(no_arrays_path, ".imzML");
  std::string not_external_path;
  NEW_TMP_FILE_EXT(not_external_path, ".imzML");
  for (const auto& [path, text] : {std::make_pair(inline_path, inline_text), std::make_pair(no_arrays_path, no_arrays_text),
                                   std::make_pair(not_external_path, not_external_text)})
  {
    std::ofstream(path.c_str(), std::ios::trunc) << text;
    std::ifstream ibd_in(ibdPathFor_(stored).c_str(), std::ios::binary);
    std::ofstream(ibdPathFor_(path).c_str(), std::ios::binary | std::ios::trunc) << ibd_in.rdbuf();
  }

  // the error comes at open, also with a metadata-only option
  auto message = [](const std::string& path)
  {
    return "imzML spectrum 'spectrum=1' at pixel (1,1,1) has an m/z array without IMS:1000101 (external data); "
           "imzML requires the m/z and intensity arrays in the .ibd in: " + path;
  };
  PeakFileOptions metadata_only;
  metadata_only.setMetadataOnly(true);
  for (const std::string& path : {inline_path, not_external_path})
  {
    TEST_EXCEPTION_WITH_MESSAGE(Exception::ParseError, ImzMLSpectrumDecoder::open(path, PeakFileOptions()), message(path))
    TEST_EXCEPTION_WITH_MESSAGE(Exception::ParseError, ImzMLSpectrumDecoder::open(path, metadata_only), message(path))
  }

  // a spectrum with external arrays of length 0, or without any data array, decodes without peaks
  for (const std::string& path : {stored, no_arrays_path})
  {
    const ImzMLSpectrumDecoder decoder = ImzMLSpectrumDecoder::open(path, PeakFileOptions());
    TEST_EQUAL(decoder.size(), 2)
    TEST_EQUAL(decodeOne_(decoder, 0).size(), 1)
    TEST_EQUAL(decodeOne_(decoder, 1).size(), 0)
  }

  for (const std::string& path : {stored, inline_path, no_arrays_path, not_external_path})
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

  const ImzMLSpectrumDecoder decoder = ImzMLSpectrumDecoder::open(tmp_imzml, PeakFileOptions());
  TEST_FALSE(decoder.getSpectrumMetadata(0).metaValueExists("filtered_by_load_option"))
  const MSSpectrum first = decodeOne_(decoder, 0);
  TEST_FALSE(first.metaValueExists("filtered_by_load_option"))
  TEST_EQUAL(first.size(), 1)

  remove(ibdPathFor_(tmp_imzml).c_str());
}
END_SECTION

END_TEST
