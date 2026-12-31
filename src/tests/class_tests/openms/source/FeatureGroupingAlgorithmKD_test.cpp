// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Johannes Veit $
// $Authors: Johannes Veit $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

#include <OpenMS/ANALYSIS/MAPMATCHING/FeatureGroupingAlgorithmKD.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/KERNEL/ConsensusMap.h>
#include <OpenMS/KERNEL/FeatureMap.h>
#include <OpenMS/METADATA/ID/IdentificationDataConverter.h>

#include <algorithm>
#include <cmath>

using namespace OpenMS;
using namespace std;

START_TEST(FeatureGroupingAlgorithmKD, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

FeatureGroupingAlgorithmKD* ptr = nullptr;
FeatureGroupingAlgorithmKD* nullPointer = nullptr;
START_SECTION((FeatureGroupingAlgorithmKD()))
  ptr = new FeatureGroupingAlgorithmKD();
  TEST_NOT_EQUAL(ptr, nullPointer)
END_SECTION

START_SECTION((virtual ~FeatureGroupingAlgorithmKD()))
  delete ptr;
END_SECTION

START_SECTION((virtual void group(const std::vector<FeatureMap>& maps, ConsensusMap& out)))
  // This is tested in the tool
  NOT_TESTABLE;
END_SECTION

START_SECTION((virtual void group(const std::vector<ConsensusMap>& maps, ConsensusMap& out)))
  // This is tested in the tool
  NOT_TESTABLE;
END_SECTION

START_SECTION((group() with two empty FeatureMaps does not crash))
{
  // Regression test: two input maps with no features yield an empty mass range.
  // Previously group_() dereferenced the empty mass range (front()/back()/size()-1)
  // -> crash/UB. After the fix an early guard runs postprocess_() and returns.
  FeatureGroupingAlgorithmKD algo;
  std::vector<FeatureMap> maps(2); // two feature-empty maps
  // metadata carried by the (feature-empty) maps must NOT be silently dropped by the
  // empty-input early return: postprocess_() still transfers protein / unassigned IDs.
  MapPeptideIdentifications ids;
  ProteinIdentification prot;
  prot.setIdentifier("run0");
  ids.proteins.push_back(prot);
  PeptideIdentification upep;
  upep.setIdentifier("run0");
  upep.setScoreType("score");
  ids.unassigned.push_back(upep);
  IdentificationDataConverter::importMapIdentifications(maps[0], ids);

  ConsensusMap out;
  algo.group(maps, out);
  TEST_EQUAL(out.size(), 0)
  const auto grouped = IdentificationDataConverter::exportMapIdentifications(out);
  TEST_EQUAL(grouped.proteins.size(), 1)
  TEST_EQUAL(grouped.unassigned.size(), 1)
}
END_SECTION

START_SECTION((group() ranks link partners by their warped RTs))
{
  // Map 1 is shifted by +40 s relative to map 0. 60 compounds give clean anchors
  // for the internal LOWESS warp. For 10 more compounds, map 1 also contains a decoy
  // at the unshifted RT (and almost the same m/z). Both the true partner and the
  // decoy fall into the link window, so the RT distance decides between them:
  // after warping, the true partner is the closer one; on the original RTs the
  // decoy would be.
  FeatureGroupingAlgorithmKD algo;
  Param p = algo.getParameters();
  p.setValue("mz_unit", "Da");
  p.setValue("link:mz_tol", 0.01);
  p.setValue("link:rt_tol", 60.0);
  p.setValue("warp:enabled", "true");
  p.setValue("warp:mz_tol", 0.01);
  p.setValue("warp:rt_tol", 100.0);
  algo.setParameters(p);

  const Size n_anchor = 60;
  const Size n_decoy = 10;
  std::vector<FeatureMap> maps(2);
  for (Size i = 0; i < n_anchor + n_decoy; ++i)
  {
    const double mz = 200.0 + 10.0 * i;
    const double rt = 100.0 + 30.0 * i;
    Feature f0;
    f0.setMZ(mz);
    f0.setRT(rt);
    f0.setIntensity(1e5);
    f0.setUniqueId(1000 + i);
    maps[0].push_back(f0);
    Feature f1; // true partner, shifted by +40 s
    f1.setMZ(mz);
    f1.setRT(rt + 40.0);
    f1.setIntensity(1e5);
    f1.setUniqueId(2000 + i);
    maps[1].push_back(f1);
    if (i >= n_anchor)
    {
      Feature decoy; // at the unshifted RT
      decoy.setMZ(mz + 0.001);
      decoy.setRT(rt);
      decoy.setIntensity(1e5);
      decoy.setUniqueId(3000 + i);
      maps[1].push_back(decoy);
    }
  }

  ConsensusMap out;
  algo.group(maps, out);

  Size n_true = 0;
  Size n_decoy_linked = 0;
  for (const ConsensusFeature& cf : out)
  {
    UInt64 id0 = 0;
    UInt64 id1 = 0;
    for (const FeatureHandle& fh : cf.getFeatures())
    {
      if (fh.getMapIndex() == 0)
      {
        id0 = fh.getUniqueId();
      }
      else
      {
        id1 = fh.getUniqueId();
      }
    }
    if (id0 >= 1000 + n_anchor && id0 < 2000) // compounds that have a decoy
    {
      if (id1 == id0 + 1000)
      {
        ++n_true;
      }
      else if (id1 == id0 + 2000)
      {
        ++n_decoy_linked;
      }
    }
  }
  TEST_EQUAL(n_true, n_decoy)
  TEST_EQUAL(n_decoy_linked, 0)
}
END_SECTION

START_SECTION((group() follows curved RT drift with the default LOWESS settings))
{
  // Map 1 drifts by 40 s * sin(...) relative to map 0, with three periods over the
  // gradient. Compounds near the extremes of the drift also have a decoy in map 1 at
  // the unshifted RT. A warp that follows the drift makes the true partner the closer
  // one. A fixed span of 2/3 smooths the drift almost flat, so the decoy is closer.
  const Size n_comp = 200;
  const double amp = 40.0;
  const double period = 2000.0;
  std::vector<FeatureMap> maps(2);
  std::vector<bool> has_decoy(n_comp, false);
  for (Size i = 0; i < n_comp; ++i)
  {
    const double mz = 200.0 + 10.0 * i;
    const double rt = 100.0 + 30.0 * i;
    const double s = std::sin(2.0 * Constants::PI * (rt - 100.0) / period);
    Feature f0;
    f0.setMZ(mz);
    f0.setRT(rt);
    f0.setIntensity(1e5);
    f0.setUniqueId(1000 + i);
    maps[0].push_back(f0);
    Feature f1; // true partner
    f1.setMZ(mz);
    f1.setRT(rt + amp * s);
    f1.setIntensity(1e5);
    f1.setUniqueId(2000 + i);
    maps[1].push_back(f1);
    if (std::fabs(s) > 0.98)
    {
      has_decoy[i] = true;
      Feature decoy; // at the unshifted RT
      decoy.setMZ(mz + 0.001);
      decoy.setRT(rt);
      decoy.setIntensity(1e5);
      decoy.setUniqueId(3000 + i);
      maps[1].push_back(decoy);
    }
  }
  const Size n_decoy = std::count(has_decoy.begin(), has_decoy.end(), true);
  TEST_EQUAL(n_decoy >= 6, true)

  // returns (true partners linked, decoys linked) for the compounds with a decoy
  auto run = [&](const std::string& auto_span)
  {
    FeatureGroupingAlgorithmKD algo;
    Param p = algo.getParameters();
    p.setValue("mz_unit", "Da");
    p.setValue("link:mz_tol", 0.01);
    p.setValue("link:rt_tol", 60.0);
    p.setValue("warp:enabled", "true");
    p.setValue("warp:mz_tol", 0.01);
    p.setValue("warp:rt_tol", 100.0);
    if (!auto_span.empty())
    {
      p.setValue("LOWESS:auto_span", auto_span);
    }
    algo.setParameters(p);
    ConsensusMap out;
    algo.group(maps, out);
    std::pair<Size, Size> counts(0, 0);
    for (const ConsensusFeature& cf : out)
    {
      UInt64 id0 = 0;
      UInt64 id1 = 0;
      for (const FeatureHandle& fh : cf.getFeatures())
      {
        if (fh.getMapIndex() == 0)
        {
          id0 = fh.getUniqueId();
        }
        else
        {
          id1 = fh.getUniqueId();
        }
      }
      if (id0 < 1000 || id0 >= 1000 + n_comp || !has_decoy[id0 - 1000])
      {
        continue;
      }
      if (id1 == id0 + 1000)
      {
        ++counts.first;
      }
      else if (id1 == id0 + 2000)
      {
        ++counts.second;
      }
    }
    return counts;
  };

  // default parameters (LOWESS:auto_span true)
  TEST_EQUAL(FeatureGroupingAlgorithmKD().getParameters().getValue("LOWESS:auto_span"), "true")
  std::pair<Size, Size> res = run("");
  TEST_EQUAL(res.first, n_decoy)
  TEST_EQUAL(res.second, 0)

  // fixed span 2/3: decoys win (shows that the scenario depends on the span)
  res = run("false");
  TEST_EQUAL(res.second > n_decoy / 2, true)
}
END_SECTION

START_SECTION((group() with anchors at repeated RTs (default LOWESS settings)))
{
  // Anchor pairs (distinct m/z) that share RTs, as features from the same scan do: n_low at RT 100, n_high at RT 200,
  // and one at RT 300. The RT warp is fitted on all anchors, which have three distinct RTs. Selecting the span must
  // cope with cross-validation folds (n = 50: leave-one-out) and the subsample for maps with more than 5000 anchors
  // (n = 5001) that lack the only anchor at RT 300.
  auto run = [](Size n_low, Size n_high)
  {
    std::vector<FeatureMap> maps(2);
    const Size n = n_low + n_high + 1;
    for (Size i = 0; i < n; ++i)
    {
      const double rt = (i < n_low) ? 100.0 : ((i < n_low + n_high) ? 200.0 : 300.0);
      for (Size m = 0; m < 2; ++m)
      {
        Feature f;
        f.setMZ(200.0 + 1.0 * i);
        f.setRT(rt + 5.0 * m);
        f.setIntensity(1e5);
        f.setUniqueId(1000000 * (m + 1) + i);
        maps[m].push_back(f);
      }
    }
    FeatureGroupingAlgorithmKD algo;
    Param p = algo.getParameters();
    p.setValue("mz_unit", "Da");
    p.setValue("link:mz_tol", 0.01);
    p.setValue("warp:mz_tol", 0.01);
    algo.setParameters(p);
    ConsensusMap out;
    algo.group(maps, out);
    Size n_pairs = 0;
    for (const ConsensusFeature& cf : out)
    {
      n_pairs += (cf.size() == 2);
    }
    return std::make_pair(n, n_pairs);
  };
  std::pair<Size, Size> res = run(25, 24); // 50 anchors
  TEST_EQUAL(res.second, res.first)
  res = run(2500, 2500); // 5001 anchors
  TEST_EQUAL(res.second, res.first)
  // 5001 anchors; the 5000-point subsample would skip the only anchor at RT 200 (two distinct RTs left), so the span
  // is selected on all points
  res = run(4999, 1);
  TEST_EQUAL(res.second, res.first)
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

END_TEST
