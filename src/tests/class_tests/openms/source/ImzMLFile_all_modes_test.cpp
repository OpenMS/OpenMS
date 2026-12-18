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
#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/FORMAT/FileTypes.h>
#include <OpenMS/FORMAT/ImzMLFile.h>
#include <OpenMS/FORMAT/HANDLERS/ImzMLHandlerHelper.h>
#include <OpenMS/FORMAT/HANDLERS/ImzMLSpectrumDecoder.h>
#include <OpenMS/IMAGING/MSImagingExperiment.h>
#include <OpenMS/IMAGING/MSImagingGeometry.h>
#include <OpenMS/INTERFACES/IMSDataConsumer.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/KERNEL/MSSpectrum.h>
#include <OpenMS/SYSTEM/PathUtils.h>

#include <cstdio>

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

  const Size k_continuous_spectra = 9;
  const UInt k_grid = 3;

  Size findSpectrumIndexByImzMLCoord_(const MSExperiment& exp, Int x, Int y)
  {
    for (Size i = 0; i < exp.getNrSpectra(); ++i)
    {
      const MSSpectrum& s = exp[i];
      if (s.metaValueExists("coordinate_x") && s.metaValueExists("coordinate_y")
          && static_cast<Int>(s.getMetaValue("coordinate_x")) == x
          && static_cast<Int>(s.getMetaValue("coordinate_y")) == y)
      {
        return i;
      }
    }
    throw Exception::ElementNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                     "(" + OpenMS::StringConversions::toString(x) + "," + OpenMS::StringConversions::toString(y) + ")");
  }
} // namespace

START_TEST(ImzMLFile_all_modes, "$Id$")

const std::string continuous_path = std::string(OPENMS_GET_TEST_DATA_PATH("ImzMLFile_1_Example_Continuous.imzML"));
const std::string processed_path = std::string(OPENMS_GET_TEST_DATA_PATH("ImzMLFile_2_Example_Processed.imzML"));

/////////////////////////////////////////////////////////////
START_SECTION(mode 1: full load into MSExperiment)
{
  MSExperiment exp = loadImzMLExperiment_(continuous_path);

  TEST_EQUAL(exp.getNrSpectra(), k_continuous_spectra)
  TEST_EQUAL(exp.metaValueExists("imzml:imaging_mode"), true)
  TEST_EQUAL(OpenMS::StringConversions::toString(exp.getMetaValue("imzml:imaging_mode")), std::string("continuous"))
  TEST_EQUAL(static_cast<UInt>(exp.getMetaValue("imzml:max_count_x")), k_grid)
  TEST_EQUAL(static_cast<UInt>(exp.getMetaValue("imzml:max_count_y")), k_grid)
  if (!exp.empty())
  {
    TEST_EQUAL(exp[0].size() > 0, true)
    TEST_EQUAL(static_cast<Int>(exp[0].getMetaValue("coordinate_x")), 1)
    TEST_EQUAL(static_cast<Int>(exp[0].getMetaValue("coordinate_y")), 1)
  }
}
END_SECTION

/////////////////////////////////////////////////////////////
START_SECTION(mode 2: FileHandler and FileTypes)
{
  TEST_EQUAL(FileHandler::getTypeByFileName(continuous_path), FileTypes::IMZML)
  TEST_EQUAL(FileHandler::getTypeByContent(continuous_path), FileTypes::IMZML)

  MSExperiment exp;
  FileHandler fh;
  TEST_EXCEPTION(Exception::InvalidFileType, fh.loadExperiment(continuous_path, exp))
}
END_SECTION

/////////////////////////////////////////////////////////////
START_SECTION(mode 3: streaming IMSDataConsumer)
{
  struct CollectConsumer : public Interfaces::IMSDataConsumer
  {
    Size count {0};
    Size first_size {0};
    void setExpectedSize(Size, Size) override {}
    void setExperimentalSettings(const ExperimentalSettings&) override {}
    void consumeChromatogram(MSChromatogram&) override {}
    void consumeSpectrum(MSSpectrum& s) override
    {
      if (count == 0)
      {
        first_size = s.size();
      }
      ++count;
    }
  } consumer;

  ImzMLFile().load(continuous_path, consumer);
  TEST_EQUAL(consumer.count, k_continuous_spectra)
  TEST_EQUAL(consumer.first_size > 0, true)
}
END_SECTION

/////////////////////////////////////////////////////////////
START_SECTION(mode 4: loadSpectraIndex for on-disc access)
{
  ImzMLMeta meta;
  std::vector<ImzMLSpectrumIndex> index;
  MSExperiment index_spectra;
  ImzMLFile().loadSpectraIndex(continuous_path, meta, index, index_spectra);

  TEST_EQUAL(index.size(), k_continuous_spectra)
  TEST_EQUAL(meta.imaging_mode, "continuous")
  TEST_EQUAL(meta.max_count_x, k_grid)
  TEST_EQUAL(meta.max_count_y, k_grid)
  if (!index.empty())
  {
    TEST_EQUAL(index[0].x, 1)
    TEST_EQUAL(index[0].y, 1)
    TEST_EQUAL(index[0].mz_length > 0, true)
  }

  // spectrum metadata in index order: the full load's spectra without peaks
  MSExperiment full = loadImzMLExperiment_(continuous_path);
  TEST_EQUAL(index_spectra.getNrSpectra(), index.size())
  for (Size i = 0; i < index_spectra.getNrSpectra(); ++i)
  {
    TEST_TRUE(index_spectra[i].empty())
    MSSpectrum ref = full[i];
    ref.clear(false);
    TEST_TRUE(index_spectra[i] == ref)
  }
  TEST_TRUE(static_cast<const ExperimentalSettings&>(index_spectra) == static_cast<const ExperimentalSettings&>(full))
}
END_SECTION

/////////////////////////////////////////////////////////////
START_SECTION(mode 5: ImzMLSpectrumDecoder random access)
{
  const Internal::ImzMLSpectrumDecoder decoder = Internal::ImzMLSpectrumDecoder::open(continuous_path, PeakFileOptions());

  TEST_EQUAL(decoder.size(), k_continuous_spectra)
  TEST_EQUAL(decoder.getMeta().max_count_x, k_grid)
  TEST_EQUAL(decoder.getMeta().max_count_y, k_grid)
  TEST_EQUAL(decoder.getMeta().imaging_mode, "continuous")

  FILE* ibd = PathUtils::fopen(decoder.getIbdPath(), "rb");
  TEST_TRUE(ibd != nullptr)
  if (ibd != nullptr && decoder.size() > 0)
  {
    MSSpectrum by_index = decoder.decode(ibd, 0);
    by_index.sortByPosition(); // the old on-disc class sorted
    TEST_EQUAL(by_index.size() > 0, true)

    // the same spectrum through the full load, located by its file coordinate
    const MSExperiment full = loadImzMLExperiment_(continuous_path);
    const ImzMLSpectrumIndex& e0 = decoder.getIndex()[0];
    const MSSpectrum& by_coord = full[findSpectrumIndexByImzMLCoord_(full, static_cast<Int>(e0.x), static_cast<Int>(e0.y))];
    TEST_EQUAL(by_coord.size(), by_index.size())
    TEST_TRUE(by_coord == by_index)
  }
  if (ibd != nullptr) { std::fclose(ibd); }
}
END_SECTION

/////////////////////////////////////////////////////////////
START_SECTION(mode 6: MSImagingExperiment in-memory pixel lookup)
{
  MSImagingExperiment imaging;
  ImzMLFile().load(continuous_path, imaging);

  TEST_EQUAL(imaging.getNrSpectra(), k_continuous_spectra)
  TEST_EQUAL(imaging.getGeometry().getNumberOfPixels(), k_continuous_spectra)
  TEST_EQUAL(imaging.getGeometry().getWidth(), k_grid)
  TEST_EQUAL(imaging.getGeometry().getHeight(), k_grid)
  TEST_EQUAL(imaging.getGeometry().find(PixelCoord{0, 0}).has_value(), true)
  TEST_EQUAL(imaging.getGeometry().find(PixelCoord{2, 2}).has_value(), true)
  if (const std::optional<MSSpectrum> s = imaging.getSpectrum(PixelCoord{0, 0}))
  {
    TEST_EQUAL(s->size() > 0, true)
  }
  if (const std::optional<MSSpectrum> s = imaging.getSpectrum(PixelCoord{2, 2}))
  {
    TEST_EQUAL(s->size() > 0, true)
  }
}
END_SECTION

/////////////////////////////////////////////////////////////
START_SECTION(cross-mode consistency: full load vs decoder vs RAM lookup)
{
  MSExperiment exp = loadImzMLExperiment_(continuous_path);

  MSImagingExperiment imaging;
  ImzMLFile().load(continuous_path, imaging);

  const Internal::ImzMLSpectrumDecoder decoder = Internal::ImzMLSpectrumDecoder::open(continuous_path, PeakFileOptions());
  FILE* ibd = PathUtils::fopen(decoder.getIbdPath(), "rb");
  TEST_TRUE(ibd != nullptr)

  const Int px = 2;
  const Int py = 3;
  const Size idx = findSpectrumIndexByImzMLCoord_(exp, px, py); // the decoder's index is in file order, as exp
  const MSSpectrum& ref = exp[idx];
  const Size full_size = ref.size();
  const MSSpectrum ram = imaging.getSpectrum(PixelCoord{static_cast<UInt>(px - 1), static_cast<UInt>(py - 1)}).value();
  MSSpectrum disc = decoder.decode(ibd, idx);
  disc.sortByPosition(); // the old on-disc class sorted
  std::fclose(ibd);

  TEST_EQUAL(full_size > 0, true)
  TEST_EQUAL(ram.size(), full_size)
  TEST_TRUE(ram == ref)
  TEST_EQUAL(disc.size(), full_size)
  TEST_TRUE(disc == ref)
}
END_SECTION

/////////////////////////////////////////////////////////////
START_SECTION(processed imzML encoding)
{
  MSExperiment exp = loadImzMLExperiment_(processed_path);

  TEST_EQUAL(exp.getNrSpectra() > 0, true)
  TEST_EQUAL(OpenMS::StringConversions::toString(exp.getMetaValue("imzml:imaging_mode")), std::string("processed"))
  if (!exp.empty())
  {
    TEST_EQUAL(exp[0].size() > 0, true)
  }

  const Internal::ImzMLSpectrumDecoder decoder = Internal::ImzMLSpectrumDecoder::open(processed_path, PeakFileOptions());
  TEST_EQUAL(decoder.getMeta().imaging_mode, "processed")
  TEST_EQUAL(decoder.size(), exp.getNrSpectra())
  FILE* ibd = PathUtils::fopen(decoder.getIbdPath(), "rb");
  TEST_TRUE(ibd != nullptr)
  if (ibd != nullptr && decoder.size() > 0)
  {
    MSSpectrum disc = decoder.decode(ibd, 0);
    disc.sortByPosition(); // the old on-disc class sorted
    TEST_EQUAL(disc.size() > 0, true)
    TEST_TRUE(disc == exp[0])
  }
  if (ibd != nullptr) { std::fclose(ibd); }
}
END_SECTION

END_TEST
