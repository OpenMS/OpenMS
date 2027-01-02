// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
// 
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg$
// $Authors: Stephan Aiche$
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/TestFileValidation.h>
#include <OpenMS/test_config.h>

///////////////////////////
#include <OpenMS/ANALYSIS/QUANTITATION/IsobaricNormalizer.h>
///////////////////////////

#include <OpenMS/ANALYSIS/QUANTITATION/ItraqFourPlexQuantitationMethod.h>

#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/FORMAT/ConsensusXMLFile.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <sstream>
#include <string>
#include <vector>

using namespace OpenMS;
using namespace std;

START_TEST(IsobaricNormalizer, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

IsobaricNormalizer* ptr = nullptr;
IsobaricNormalizer* null_ptr = nullptr;

// 
ItraqFourPlexQuantitationMethod quant_meth;

START_SECTION((IsobaricNormalizer(const IsobaricQuantitationMethod *const quant_method)))
{
	ptr = new IsobaricNormalizer(&quant_meth);
	TEST_NOT_EQUAL(ptr, null_ptr)
}
END_SECTION

START_SECTION(~IsobaricNormalizer())
{
	delete ptr;
}
END_SECTION

START_SECTION((IsobaricNormalizer(const IsobaricNormalizer &other)))
{
  IsobaricNormalizer normalizer(&quant_meth);
  IsobaricNormalizer * normalizer2 = new IsobaricNormalizer(normalizer);
  
	TEST_NOT_EQUAL(normalizer2, null_ptr)  
  delete normalizer2;
	
  // equality cannot be checked
  NOT_TESTABLE
}
END_SECTION

START_SECTION((IsobaricNormalizer& operator=(const IsobaricNormalizer &rhs)))
{
  IsobaricNormalizer normalizer(&quant_meth);
  IsobaricNormalizer normalizer2(&quant_meth);
  
  normalizer2 = normalizer;
  
  // equality cannot be checked
  NOT_TESTABLE
}
END_SECTION

START_SECTION((void normalize(ConsensusMap &consensus_map)))
{
  IsobaricNormalizer normalizer(&quant_meth);
    
	ConsensusXMLFile cm_file;
	ConsensusMap cm_in;
	cm_file.load(OPENMS_GET_TEST_DATA_PATH("IsobaricNormalizer.consensusXML"),cm_in);

  normalizer.normalize(cm_in);

	std::string cm_file_out;
	NEW_TMP_FILE(cm_file_out);
	cm_file.store(cm_file_out,cm_in);

	WHITELIST("<?xml-stylesheet");
	TEST_FILE_SIMILAR(cm_file_out,OPENMS_GET_TEST_DATA_PATH("IsobaricNormalizer_out.consensusXML"));
}
END_SECTION

START_SECTION([EXTRA] void normalize(ConsensusMap &consensus_map) with map indices that do not start at 0)
{
  // The channels of a later file of a multi-file experiment (as in IsobaricWorkflow) do not start at
  // map index 0. The reference channel used to be looked up by its map index in the per-channel
  // vectors, which read out of bounds for such a map.
  ConsensusMap cm_expected;
  ConsensusXMLFile().load(OPENMS_GET_TEST_DATA_PATH("IsobaricNormalizer.consensusXML"), cm_expected);
  IsobaricNormalizer(&quant_meth).normalize(cm_expected);

  ConsensusMap cm_in;
  ConsensusXMLFile().load(OPENMS_GET_TEST_DATA_PATH("IsobaricNormalizer.consensusXML"), cm_in);
  const Size offset = 4;
  ConsensusMap cm_shifted = cm_in;
  cm_shifted.getColumnHeaders().clear();
  for (const auto& [index, header] : cm_in.getColumnHeaders())
  {
    cm_shifted.getColumnHeaders()[index + offset] = header;
  }
  for (ConsensusFeature& cf : cm_shifted)
  {
    ConsensusFeature::HandleSetType handles = cf.getFeatures();
    cf.clear();
    for (FeatureHandle handle : handles)
    {
      handle.setMapIndex(handle.getMapIndex() + offset);
      cf.insert(handle);
    }
  }

  IsobaricNormalizer(&quant_meth).normalize(cm_shifted);

  TEST_EQUAL(cm_shifted.size(), cm_expected.size())
  for (Size i = 0; i < cm_expected.size(); ++i)
  {
    TEST_EQUAL(cm_shifted[i].size(), cm_expected[i].size())
    auto it_shifted = cm_shifted[i].begin();
    for (auto it = cm_expected[i].begin(); it != cm_expected[i].end(); ++it, ++it_shifted)
    {
      TEST_EQUAL(it_shifted->getMapIndex(), it->getMapIndex() + offset)
      TEST_REAL_SIMILAR(it_shifted->getIntensity(), it->getIntensity())
    }
  }
}
END_SECTION

START_SECTION([EXTRA] void normalize(ConsensusMap &consensus_map) with a channel without signal)
{
  // An unused channel has a median ratio of 0 to the reference channel. Dividing by that turned its
  // intensities into NaN; the channel is now left as it is. The other channels are normalized as usual.
  ConsensusMap cm_expected;
  ConsensusXMLFile().load(OPENMS_GET_TEST_DATA_PATH("IsobaricNormalizer.consensusXML"), cm_expected);
  IsobaricNormalizer(&quant_meth).normalize(cm_expected);

  const Size empty_map = 3;
  ConsensusMap cm_empty;
  ConsensusXMLFile().load(OPENMS_GET_TEST_DATA_PATH("IsobaricNormalizer.consensusXML"), cm_empty);
  for (ConsensusFeature& cf : cm_empty)
  {
    ConsensusFeature::HandleSetType handles = cf.getFeatures();
    cf.clear();
    for (FeatureHandle handle : handles)
    {
      if (handle.getMapIndex() == empty_map)
      {
        handle.setIntensity(0);
      }
      cf.insert(handle);
    }
  }

  IsobaricNormalizer(&quant_meth).normalize(cm_empty);

  TEST_EQUAL(cm_empty.size(), cm_expected.size())
  for (Size i = 0; i < cm_expected.size(); ++i)
  {
    auto it_empty = cm_empty[i].begin();
    for (auto it = cm_expected[i].begin(); it != cm_expected[i].end(); ++it, ++it_empty)
    {
      if (it->getMapIndex() == empty_map)
      {
        TEST_EQUAL(it_empty->getIntensity(), 0)
      }
      else
      {
        TEST_REAL_SIMILAR(it_empty->getIntensity(), it->getIntensity())
      }
    }
  }
}
END_SECTION

START_SECTION([EXTRA] void normalize(ConsensusMap &consensus_map) with a reference channel without signal)
{
  // Without signal in the reference channel, the ratio of every other channel is the stand-in for x/0
  // (the largest float). Dividing by that turned all intensities into (almost) 0, without a warning.
  // The channels are now left as they are, the reference channel too (it was set to 1 before).
  const Size ref_map = 0; // channel 114, the default reference of iTRAQ 4-plex
  ConsensusMap cm_in;
  ConsensusXMLFile().load(OPENMS_GET_TEST_DATA_PATH("IsobaricNormalizer.consensusXML"), cm_in);
  for (ConsensusFeature& cf : cm_in)
  {
    ConsensusFeature::HandleSetType handles = cf.getFeatures();
    cf.clear();
    for (FeatureHandle handle : handles)
    {
      if (handle.getMapIndex() == ref_map)
      {
        handle.setIntensity(0);
      }
      cf.insert(handle);
    }
  }
  ConsensusMap cm_normalized = cm_in;

  IsobaricNormalizer(&quant_meth).normalize(cm_normalized);

  for (Size i = 0; i < cm_in.size(); ++i)
  {
    auto it_normalized = cm_normalized[i].begin();
    for (auto it = cm_in[i].begin(); it != cm_in[i].end(); ++it, ++it_normalized)
    {
      if (it->getMapIndex() == ref_map)
      {
        TEST_EQUAL(it_normalized->getIntensity(), 0)
      }
      else
      {
        TEST_REAL_SIMILAR(it_normalized->getIntensity(), it->getIntensity())
      }
    }
  }
}
END_SECTION

START_SECTION([EXTRA] void normalize(ConsensusMap &consensus_map): every channel divided by its median ratio to the reference channel)
{
  // The reference channel keeps its intensities (it was set to 1, off the scale of the other channels); every other
  // channel is divided by the median of its ratios to the reference channel (recomputed here; without signal in the
  // reference channel, a channel with signal has an infinite ratio, and one without has none).
  const Size ref_map = 0; // channel 114, the default reference of iTRAQ 4-plex
  ConsensusMap cm_in;
  ConsensusXMLFile().load(OPENMS_GET_TEST_DATA_PATH("IsobaricNormalizer.consensusXML"), cm_in);
  std::map<Size, std::vector<double>> ratios;
  for (const ConsensusFeature& cf : cm_in)
  {
    double ref = 0;
    for (const FeatureHandle& handle : cf) { if (handle.getMapIndex() == ref_map) { ref = handle.getIntensity(); } }
    for (const FeatureHandle& handle : cf)
    {
      if (ref > 0) { ratios[handle.getMapIndex()].push_back(handle.getIntensity() / ref); }
      else if (handle.getIntensity() > 0) { ratios[handle.getMapIndex()].push_back(std::numeric_limits<double>::infinity()); }
    }
  }
  std::map<Size, double> factors;
  for (auto& [map, values] : ratios)
  {
    std::sort(values.begin(), values.end());
    factors[map] = values[values.size() / 2];
    // no usable median ratio: the channel is left as it is
    if (factors[map] == 0 || std::isinf(factors[map])) { factors[map] = 1.0; }
  }
  TEST_REAL_SIMILAR(factors[ref_map], 1.0)

  ConsensusMap cm_normalized = cm_in;
  IsobaricNormalizer(&quant_meth).normalize(cm_normalized);
  for (Size i = 0; i < cm_in.size(); ++i)
  {
    auto it_normalized = cm_normalized[i].begin();
    for (auto it = cm_in[i].begin(); it != cm_in[i].end(); ++it, ++it_normalized)
    {
      TEST_REAL_SIMILAR(it_normalized->getIntensity(), it->getIntensity() / factors[it->getMapIndex()])
    }
    // the intensity of the feature is the sum of its normalized channels (it kept the sum before the normalization)
    double total = 0;
    for (const FeatureHandle& handle : cm_normalized[i]) { total += handle.getIntensity(); }
    TEST_REAL_SIMILAR(cm_normalized[i].getIntensity(), total)
  }
}
END_SECTION

START_SECTION([EXTRA] void normalize(ConsensusMap &consensus_map): intensities that are small but not zero up to rounding)
{
  // The other side of the threshold of the next section: a reference channel of 1e-6 times the highest intensity of
  // the feature is signal, not a remainder, and gives ratios (here of about 1e6, which the median picks). All
  // intensities are also scaled by 1e-12 (the highest ones become about 1e-8): the threshold is relative to the
  // feature, not absolute. The intensities are compared relatively: they are far below the default absolute tolerance.
  TOLERANCE_ABSOLUTE(1e-30)
  const Size ref_map = 0; // channel 114, the default reference of iTRAQ 4-plex
  ConsensusMap cm_in;
  ConsensusXMLFile().load(OPENMS_GET_TEST_DATA_PATH("IsobaricNormalizer.consensusXML"), cm_in);
  for (Size i = 0; i < cm_in.size(); ++i)
  {
    ConsensusFeature& cf = cm_in[i];
    ConsensusFeature::HandleSetType handles = cf.getFeatures();
    double max_intensity = 0;
    for (const FeatureHandle& handle : handles) { max_intensity = std::max(max_intensity, double(handle.getIntensity())); }
    cf.clear();
    for (FeatureHandle handle : handles)
    {
      if (handle.getMapIndex() == ref_map && i % 4 != 0) { handle.setIntensity(max_intensity * 1e-6); }
      handle.setIntensity(handle.getIntensity() * 1e-12);
      cf.insert(handle);
    }
  }
  std::map<Size, std::vector<double>> ratios;
  for (const ConsensusFeature& cf : cm_in)
  {
    double ref = 0;
    for (const FeatureHandle& handle : cf) { if (handle.getMapIndex() == ref_map) { ref = handle.getIntensity(); } }
    for (const FeatureHandle& handle : cf)
    {
      if (ref > 0) { ratios[handle.getMapIndex()].push_back(handle.getIntensity() / ref); }
      else if (handle.getIntensity() > 0) { ratios[handle.getMapIndex()].push_back(std::numeric_limits<double>::infinity()); }
    }
  }
  std::map<Size, double> factors;
  Size large_factors = 0;
  for (auto& [map, values] : ratios)
  {
    std::sort(values.begin(), values.end());
    factors[map] = values[values.size() / 2];
    if (factors[map] == 0 || std::isinf(factors[map])) { factors[map] = 1.0; }
    if (factors[map] > 1e3) { ++large_factors; }
  }
  TEST_NOT_EQUAL(large_factors, 0) // the small reference intensities made it into the median

  ConsensusMap cm_normalized = cm_in;
  IsobaricNormalizer(&quant_meth).normalize(cm_normalized);
  for (Size i = 0; i < cm_in.size(); ++i)
  {
    auto it_normalized = cm_normalized[i].begin();
    for (auto it = cm_in[i].begin(); it != cm_in[i].end(); ++it, ++it_normalized)
    {
      TEST_REAL_SIMILAR(it_normalized->getIntensity(), it->getIntensity() / factors[it->getMapIndex()])
    }
  }  TOLERANCE_ABSOLUTE(1e-5) // the default
}
END_SECTION

START_SECTION([EXTRA] void normalize(ConsensusMap &consensus_map): intensities that are zero up to rounding)
{
  // The isotope correction (NNLS) leaves remainders such as 1e-13 instead of 0. In most features here, the reference
  // channel (map 0) is such a remainder, and so is channel map 3. As ratios, they gave about 1e17 and 1e-17: the
  // median picked them, and the channels were divided by them. Counted as zero, they leave both channels without a
  // usable median ratio, so the channels are left as they are.
  ConsensusMap cm_in;
  ConsensusXMLFile().load(OPENMS_GET_TEST_DATA_PATH("IsobaricNormalizer.consensusXML"), cm_in);
  for (Size i = 0; i < cm_in.size(); ++i)
  {
    ConsensusFeature& cf = cm_in[i];
    ConsensusFeature::HandleSetType handles = cf.getFeatures();
    cf.clear();
    for (FeatureHandle handle : handles)
    {
      if (handle.getMapIndex() == 0 && i % 4 != 0) { handle.setIntensity(4.3e-13); }
      if (handle.getMapIndex() == 3) { handle.setIntensity(5.9e-16); }
      cf.insert(handle);
    }
  }
  ConsensusMap cm_normalized = cm_in;
  IsobaricNormalizer(&quant_meth).normalize(cm_normalized);
  for (Size i = 0; i < cm_in.size(); ++i)
  {
    auto it_normalized = cm_normalized[i].begin();
    for (auto it = cm_in[i].begin(); it != cm_in[i].end(); ++it, ++it_normalized)
    {
      TEST_REAL_SIMILAR(it_normalized->getIntensity(), it->getIntensity())
    }
  }
}
END_SECTION

START_SECTION([EXTRA] void normalize(ConsensusMap &consensus_map) with the virtual reference)
{
  // With the virtual reference, every channel is divided by the median of its ratios to the mean of all channels of
  // each feature (recomputed here), the reference channel too. The reference channel is not needed: in the second
  // round it has no signal at all, which leaves every channel as it is with Reference::CHANNEL (see above), while the
  // virtual reference normalizes the others. The empty channel has a median ratio of 0 and is left as it is.
  const Size ref_map = 0; // channel 114, the default reference of iTRAQ 4-plex
  for (bool empty_reference_channel : {false, true})
  {
    ConsensusMap cm_in;
    ConsensusXMLFile().load(OPENMS_GET_TEST_DATA_PATH("IsobaricNormalizer.consensusXML"), cm_in);
    if (empty_reference_channel)
    {
      for (ConsensusFeature& cf : cm_in)
      {
        ConsensusFeature::HandleSetType handles = cf.getFeatures();
        cf.clear();
        for (FeatureHandle handle : handles)
        {
          if (handle.getMapIndex() == ref_map) { handle.setIntensity(0); }
          cf.insert(handle);
        }
      }
    }
    std::map<Size, std::vector<double>> ratios;
    for (const ConsensusFeature& cf : cm_in)
    {
      double mean = 0;
      for (const FeatureHandle& handle : cf) { mean += handle.getIntensity(); }
      mean /= cf.size();
      if (mean <= 0) { continue; }
      for (const FeatureHandle& handle : cf) { ratios[handle.getMapIndex()].push_back(handle.getIntensity() / mean); }
    }
    std::map<Size, double> factors;
    for (auto& [map, values] : ratios)
    {
      std::sort(values.begin(), values.end());
      factors[map] = values[values.size() / 2];
      if (factors[map] == 0) { factors[map] = 1.0; } // no usable median ratio: the channel is left as it is
    }
    TEST_EQUAL(factors.size(), 4)
    if (empty_reference_channel) { TEST_REAL_SIMILAR(factors[ref_map], 1.0) }
    else { TEST_NOT_EQUAL(factors[ref_map], 1.0) }

    ConsensusMap cm_normalized = cm_in;
    IsobaricNormalizer(&quant_meth, IsobaricNormalizer::Reference::VIRTUAL).normalize(cm_normalized);
    for (Size i = 0; i < cm_in.size(); ++i)
    {
      auto it_normalized = cm_normalized[i].begin();
      for (auto it = cm_in[i].begin(); it != cm_in[i].end(); ++it, ++it_normalized)
      {
        TEST_REAL_SIMILAR(it_normalized->getIntensity(), it->getIntensity() / factors[it->getMapIndex()])
      }
    }
  }
}
END_SECTION

START_SECTION([EXTRA] void normalize(ConsensusMap &consensus_map) with the virtual reference and a feature without the reference channel)
{
  // A feature without the reference channel is skipped with Reference::CHANNEL (neither counted nor normalized). The
  // virtual reference needs no particular channel: such a feature is normalized like the others.
  const Size ref_map = 0;
  ConsensusMap cm_in;
  ConsensusXMLFile().load(OPENMS_GET_TEST_DATA_PATH("IsobaricNormalizer.consensusXML"), cm_in);
  {
    ConsensusFeature& cf = cm_in[0];
    ConsensusFeature::HandleSetType handles = cf.getFeatures();
    cf.clear();
    for (const FeatureHandle& handle : handles)
    {
      if (handle.getMapIndex() != ref_map) { cf.insert(handle); }
    }
  }
  TEST_EQUAL(cm_in[0].size(), 3)

  ConsensusMap cm_channel = cm_in;
  IsobaricNormalizer(&quant_meth).normalize(cm_channel);
  auto it_channel = cm_channel[0].begin();
  for (auto it = cm_in[0].begin(); it != cm_in[0].end(); ++it, ++it_channel)
  {
    TEST_EQUAL(it_channel->getIntensity(), it->getIntensity()) // skipped
  }

  ConsensusMap cm_virtual = cm_in;
  IsobaricNormalizer(&quant_meth, IsobaricNormalizer::Reference::VIRTUAL).normalize(cm_virtual);
  Size changed = 0;
  auto it_virtual = cm_virtual[0].begin();
  for (auto it = cm_in[0].begin(); it != cm_in[0].end(); ++it, ++it_virtual)
  {
    if (it->getIntensity() > 0 && it_virtual->getIntensity() != it->getIntensity()) { ++changed; }
  }
  TEST_NOT_EQUAL(changed, 0) // normalized
}
END_SECTION

START_SECTION([EXTRA] IsobaricNormalizer copy and assignment keep the virtual reference)
{
  ConsensusMap cm_in;
  ConsensusXMLFile().load(OPENMS_GET_TEST_DATA_PATH("IsobaricNormalizer.consensusXML"), cm_in);
  ConsensusMap cm_expected = cm_in;
  IsobaricNormalizer normalizer(&quant_meth, IsobaricNormalizer::Reference::VIRTUAL);
  normalizer.normalize(cm_expected);

  IsobaricNormalizer copy(normalizer);
  ConsensusMap cm_copy = cm_in;
  copy.normalize(cm_copy);
  IsobaricNormalizer assigned(&quant_meth);
  assigned = normalizer;
  ConsensusMap cm_assigned = cm_in;
  assigned.normalize(cm_assigned);
  for (Size i = 0; i < cm_expected.size(); ++i)
  {
    auto it_copy = cm_copy[i].begin();
    auto it_assigned = cm_assigned[i].begin();
    for (auto it = cm_expected[i].begin(); it != cm_expected[i].end(); ++it, ++it_copy, ++it_assigned)
    {
      TEST_REAL_SIMILAR(it_copy->getIntensity(), it->getIntensity())
      TEST_REAL_SIMILAR(it_assigned->getIntensity(), it->getIntensity())
    }
  }
}
END_SECTION

START_SECTION([EXTRA] computeNormalizationFactors_ reports median deviation and handles zero median reference)
{
  const auto make_fourplex_map = [](const std::vector<std::vector<Peak2D::IntensityType>>& rows)
  {
    ConsensusMap cm;
    for (Size ch = 0; ch < 4; ++ch)
    {
      ConsensusMap::ColumnHeader header;
      header.setMetaValue("channel_name", std::to_string(114 + ch));
      cm.getColumnHeaders()[ch] = header;
    }
    for (Size r = 0; r < rows.size(); ++r)
    {
      ConsensusFeature cf;
      for (Size ch = 0; ch < rows[r].size(); ++ch)
      {
        Peak2D peak;
        peak.setIntensity(rows[r][ch]);
        cf.insert(FeatureHandle(ch, peak, r));
      }
      cm.push_back(cf);
    }
    return cm;
  };

  struct LogCaptureGuard
  {
    std::ostringstream oss;
    bool active = true;
    LogCaptureGuard() { getGlobalLogInfo().insert(oss); }
    std::string str()
    {
      if (active)
      {
        getGlobalLogInfo().remove(oss);
        active = false;
      }
      return oss.str();
    }
    ~LogCaptureGuard()
    {
      if (active) { getGlobalLogInfo().remove(oss); }
    }
  };

  // Ratios for channels 115..117 are [1, 2, 4] -> median factor is 2.0, control median is 200/100 = 2.0 -> 0% deviation
  {
    ConsensusMap cm = make_fourplex_map({
      {100.0f, 100.0f, 100.0f, 100.0f},
      {100.0f, 200.0f, 200.0f, 200.0f},
      {100.0f, 400.0f, 400.0f, 400.0f}
    });
    LogCaptureGuard capture;
    IsobaricNormalizer(&quant_meth).normalize(cm);
    const std::string log_text = capture.str();
    TEST_TRUE(log_text.find("has factor 2 (control: 2)") != std::string::npos)
    TEST_TRUE(log_text.find("max ratio deviation of alternative method is 0%") != std::string::npos)
  }

  // Positive reference median with 0/0 observations: keep 0/0 in control intensities so both control distributions match
  {
    ConsensusMap cm = make_fourplex_map({
      {0.0f, 0.0f, 0.0f, 0.0f},
      {0.0f, 0.0f, 0.0f, 0.0f},
      {100.0f, 100.0f, 100.0f, 100.0f},
      {200.0f, 200.0f, 200.0f, 200.0f},
      {300.0f, 300.0f, 300.0f, 300.0f}
    });
    LogCaptureGuard capture;
    IsobaricNormalizer(&quant_meth).normalize(cm);
    const std::string log_text = capture.str();
    TEST_TRUE(log_text.find("has factor 1 (control: 1)") != std::string::npos)
    TEST_TRUE(log_text.find("max ratio deviation of alternative method is 0%") != std::string::npos)
  }

  // Median reference intensity is 0 while channel 115 still has a valid ratio -> must not divide by zero (nan/inf)
  {
    ConsensusMap cm = make_fourplex_map({
      {0.0f, 0.0f, 100.0f, 100.0f},
      {0.0f, 0.0f, 100.0f, 100.0f},
      {100.0f, 200.0f, 100.0f, 100.0f}
    });
    LogCaptureGuard capture;
    IsobaricNormalizer(&quant_meth).normalize(cm);
    const std::string log_text = capture.str();
    std::string log_lower = log_text;
    std::transform(log_lower.begin(), log_lower.end(), log_lower.begin(), ::tolower);
    TEST_TRUE(log_text.find("control: n/a, median reference intensity is 0") != std::string::npos)
    TEST_TRUE(log_lower.find("nan") == std::string::npos)
    TEST_TRUE(log_lower.find("inf") == std::string::npos)
  }
}
END_SECTION

START_SECTION([EXTRA] normalize rejects invalid column headers without mutation)
{
  const auto check_unchanged = [](const ConsensusMap& actual, const ConsensusMap& expected)
  {
    TEST_EQUAL(actual.size(), expected.size())
    for (Size i = 0; i < expected.size(); ++i)
    {
      TEST_EQUAL(actual[i].size(), expected[i].size())
      auto it_actual = actual[i].begin();
      for (auto it = expected[i].begin(); it != expected[i].end(); ++it, ++it_actual)
      {
        TEST_EQUAL(it_actual->getIntensity(), it->getIntensity())
      }
    }
  };

  // Completely empty map stays a no-op
  {
    ConsensusMap cm_empty;
    IsobaricNormalizer(&quant_meth).normalize(cm_empty);
    TEST_TRUE(cm_empty.empty())
  }

  // Non-empty map without column headers throws
  {
    ConsensusMap cm;
    cm.push_back(ConsensusFeature());
    TEST_EXCEPTION(Exception::IllegalArgument, IsobaricNormalizer(&quant_meth).normalize(cm))
  }

  // Duplicate channel_name within <= N headers throws for both Reference::CHANNEL and Reference::VIRTUAL
  {
    ConsensusMap cm;
    for (Size ch = 0; ch < 2; ++ch)
    {
      ConsensusMap::ColumnHeader header;
      header.setMetaValue("channel_name", "114");
      cm.getColumnHeaders()[ch] = header;
    }
    ConsensusFeature cf;
    Peak2D p0, p1;
    p0.setIntensity(100.0f);
    p1.setIntensity(200.0f);
    cf.insert(FeatureHandle(0, p0, 0));
    cf.insert(FeatureHandle(1, p1, 0));
    cm.push_back(cf);
    const ConsensusMap cm_orig = cm;
    TEST_EXCEPTION(Exception::IllegalArgument, IsobaricNormalizer(&quant_meth).normalize(cm))
    check_unchanged(cm, cm_orig);
    TEST_EXCEPTION(Exception::IllegalArgument, IsobaricNormalizer(&quant_meth, IsobaricNormalizer::Reference::VIRTUAL).normalize(cm))
    check_unchanged(cm, cm_orig);
  }

  // Missing channel_name meta value throws
  {
    ConsensusMap cm;
    ConsensusMap::ColumnHeader h0;
    h0.setMetaValue("channel_name", "114");
    cm.getColumnHeaders()[0] = h0;
    cm.getColumnHeaders()[1] = ConsensusMap::ColumnHeader();
    ConsensusFeature cf;
    Peak2D p0, p1;
    p0.setIntensity(100.0f);
    p1.setIntensity(200.0f);
    cf.insert(FeatureHandle(0, p0, 0));
    cf.insert(FeatureHandle(1, p1, 0));
    cm.push_back(cf);
    const ConsensusMap cm_orig = cm;
    TEST_EXCEPTION(Exception::IllegalArgument, IsobaricNormalizer(&quant_meth).normalize(cm))
    check_unchanged(cm, cm_orig);
    TEST_EXCEPTION(Exception::IllegalArgument, IsobaricNormalizer(&quant_meth, IsobaricNormalizer::Reference::VIRTUAL).normalize(cm))
    check_unchanged(cm, cm_orig);
  }

  // Unknown channel_name throws
  {
    ConsensusMap cm;
    ConsensusMap::ColumnHeader h0, h1;
    h0.setMetaValue("channel_name", "114");
    h1.setMetaValue("channel_name", "999");
    cm.getColumnHeaders()[0] = h0;
    cm.getColumnHeaders()[1] = h1;
    ConsensusFeature cf;
    Peak2D p0, p1;
    p0.setIntensity(100.0f);
    p1.setIntensity(200.0f);
    cf.insert(FeatureHandle(0, p0, 0));
    cf.insert(FeatureHandle(1, p1, 0));
    cm.push_back(cf);
    const ConsensusMap cm_orig = cm;
    TEST_EXCEPTION(Exception::IllegalArgument, IsobaricNormalizer(&quant_meth).normalize(cm))
    check_unchanged(cm, cm_orig);
    TEST_EXCEPTION(Exception::IllegalArgument, IsobaricNormalizer(&quant_meth, IsobaricNormalizer::Reference::VIRTUAL).normalize(cm))
    check_unchanged(cm, cm_orig);
  }

  // Missing reference channel header throws for Reference::CHANNEL, succeeds for Reference::VIRTUAL
  {
    ConsensusMap cm;
    ConsensusMap::ColumnHeader h0, h1;
    h0.setMetaValue("channel_name", "115");
    h1.setMetaValue("channel_name", "116");
    cm.getColumnHeaders()[0] = h0;
    cm.getColumnHeaders()[1] = h1;
    ConsensusFeature cf;
    Peak2D p0, p1;
    p0.setIntensity(100.0f);
    p1.setIntensity(200.0f);
    cf.insert(FeatureHandle(0, p0, 0));
    cf.insert(FeatureHandle(1, p1, 0));
    cm.push_back(cf);
    const ConsensusMap cm_orig = cm;

    IsobaricNormalizer normalizer(&quant_meth);
    TEST_EXCEPTION(Exception::IllegalArgument, normalizer.normalize(cm))
    check_unchanged(cm, cm_orig);

    // Reusing the same normalizer instance on a valid map works without stale state
    ConsensusMap cm_valid;
    ConsensusXMLFile().load(OPENMS_GET_TEST_DATA_PATH("IsobaricNormalizer.consensusXML"), cm_valid);
    normalizer.normalize(cm_valid);
    TEST_FALSE(cm_valid.empty())

    // Virtual reference does not require the reference channel header
    IsobaricNormalizer(&quant_meth, IsobaricNormalizer::Reference::VIRTUAL).normalize(cm);
    for (const FeatureHandle& handle : cm[0])
    {
      TEST_REAL_SIMILAR(handle.getIntensity(), 150.0f)
    }
  }
}
END_SECTION

START_SECTION([EXTRA] normalize finds the reference channel if channel_name is stored as an integer)
{
  // consensusXML files of older OpenMS versions store iTRAQ channel names as integers (type="int")
  ConsensusMap cm;
  for (Size ch = 0; ch < 4; ++ch)
  {
    ConsensusMap::ColumnHeader header;
    header.setMetaValue("channel_name", static_cast<Int>(114 + ch));
    cm.getColumnHeaders()[ch] = header;
  }
  const std::vector<std::vector<Peak2D::IntensityType>> rows = {{100.0f, 200.0f, 50.0f, 400.0f}, {200.0f, 400.0f, 100.0f, 800.0f}};
  for (Size r = 0; r < rows.size(); ++r)
  {
    ConsensusFeature cf;
    for (Size ch = 0; ch < 4; ++ch)
    {
      Peak2D peak;
      peak.setIntensity(rows[r][ch]);
      cf.insert(FeatureHandle(ch, peak, r));
    }
    cm.push_back(cf);
  }

  // the median ratios to channel 114 are 1, 2, 0.5 and 4
  IsobaricNormalizer(&quant_meth).normalize(cm);
  for (const FeatureHandle& handle : cm[0]) { TEST_REAL_SIMILAR(handle.getIntensity(), 100.0) }
  for (const FeatureHandle& handle : cm[1]) { TEST_REAL_SIMILAR(handle.getIntensity(), 200.0) }
}
END_SECTION

START_SECTION([EXTRA] constructor rejects null quantitation method)
{
  TEST_EXCEPTION(Exception::IllegalArgument, IsobaricNormalizer(nullptr))
}
END_SECTION

START_SECTION([EXTRA] normalize rejects multi-plex headers and unmapped feature handles without mutation)
{
  // Multi-plex map (8 headers on 4-plex method) must throw instead of indexing out of bounds
  {
    ConsensusMap cm;
    ConsensusFeature cf;
    for (Size idx = 0; idx < 8; ++idx)
    {
      ConsensusMap::ColumnHeader header;
      header.setMetaValue("channel_name", std::to_string(114 + (idx % 4)));
      cm.getColumnHeaders()[idx] = header;
      Peak2D peak;
      peak.setIntensity(100.0f * static_cast<Peak2D::IntensityType>(idx + 1));
      cf.insert(FeatureHandle(idx, peak, 0));
    }
    cm.push_back(cf);
    const ConsensusMap cm_orig = cm;

    TEST_EXCEPTION(Exception::IllegalArgument, IsobaricNormalizer(&quant_meth).normalize(cm))
    TEST_EQUAL(cm[0].begin()->getIntensity(), cm_orig[0].begin()->getIntensity())
    TEST_EXCEPTION(Exception::IllegalArgument, IsobaricNormalizer(&quant_meth, IsobaricNormalizer::Reference::VIRTUAL).normalize(cm))
    TEST_EQUAL(cm[0].begin()->getIntensity(), cm_orig[0].begin()->getIntensity())
  }

  // FeatureHandle with map_index missing from ColumnHeaders must throw instead of dereferencing end()
  {
    ConsensusMap cm;
    for (Size ch = 0; ch < 4; ++ch)
    {
      ConsensusMap::ColumnHeader header;
      header.setMetaValue("channel_name", std::to_string(114 + ch));
      cm.getColumnHeaders()[ch] = header;
    }
    ConsensusFeature cf;
    Peak2D peak;
    peak.setIntensity(100.0f);
    cf.insert(FeatureHandle(0, peak, 0));
    cf.insert(FeatureHandle(4, peak, 1));
    cm.push_back(cf);
    const ConsensusMap cm_orig = cm;

    TEST_EXCEPTION(Exception::IllegalArgument, IsobaricNormalizer(&quant_meth).normalize(cm))
    TEST_EQUAL(cm[0].begin()->getIntensity(), cm_orig[0].begin()->getIntensity())
    TEST_EXCEPTION(Exception::IllegalArgument, IsobaricNormalizer(&quant_meth, IsobaricNormalizer::Reference::VIRTUAL).normalize(cm))
    TEST_EQUAL(cm[0].begin()->getIntensity(), cm_orig[0].begin()->getIntensity())
  }
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
/// check the temporary files written above against their XML schema (types without a validator are skipped)
VALIDATE_TMP_FILES

END_TEST
