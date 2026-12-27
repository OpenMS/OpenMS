// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Julianus Pfeuffer $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/FORMAT/ArrowTableStream.h>
#include <OpenMS/KERNEL/FeatureMap.h>

#include <arrow/c/abi.h>

using namespace OpenMS;

START_TEST(ArrowTableStream, "$Id$")

START_SECTION((An unconsumed stream is released exactly once))
  int releases = 0;
  {
    auto stream = ArrowTableStream::allocate();
    stream->private_data = &releases;
    stream->release = [](ArrowArrayStream* self)
    {
      ++*static_cast<int*>(self->private_data);
      self->release = nullptr;
    };
  }
  TEST_EQUAL(releases, 1)
END_SECTION

START_SECTION((An exported stream survives its source and is consumed only once))
  auto stream = []
  {
    FeatureMap map;
    Feature feature;
    feature.setRT(25.0);
    feature.setMZ(500.0);
    feature.ensureUniqueId();
    map.push_back(feature);
    return ArrowTableStream::exportFeatures(map);
  }();
  FeatureMap imported;
  TEST_TRUE(ArrowTableStream::importFeatures(stream.get(), imported))
  TEST_EQUAL(imported.size(), 1)
  TEST_REAL_SIMILAR(imported[0].getRT(), 25.0)
  TEST_EXCEPTION(Exception::ConversionError, ArrowTableStream::importFeatures(stream.get(), imported))
END_SECTION

END_TEST
