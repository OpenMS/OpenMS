// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------

// A class test of an external project, written like the class tests of OpenMS and built
// against the class-test framework of the installed package (find_package(OpenMS
// COMPONENTS TestFramework), linking OpenMS::OpenMSTestSupport).

#include <OpenMS/CONCEPT/ClassTest.h>

///////////////////////////
#include "ExampleLibraryFile.h"

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CONCEPT/UniqueIdGenerator.h>
///////////////////////////

using namespace OpenMS;
using namespace OpenMSExternal;

START_TEST(ExampleLibraryFile, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

START_SECTION((OpenMS::OpenMSTestSupport seeds the UniqueIdGenerator))
{
  // OpenMS::OpenMSTestSupport compiles the OpenMS test setup into this executable; it
  // seeds the UniqueIdGenerator with a fixed value at static initialization. Then the
  // first id drawn here is the one that seed gives first. Without the setup the
  // generator is seeded from the time, and the two differ.
  const UInt64 first = UniqueIdGenerator::getUniqueId();
  UniqueIdGenerator::setSeed(2453440375);
  TEST_EQUAL(first, UniqueIdGenerator::getUniqueId())
}
END_SECTION

START_SECTION((static std::string printSomething()))
{
  TEST_EQUAL(ExampleLibraryFile::printSomething(), "this is the external library.")
  // FuzzyStringComparator, part of the framework library
  TEST_STRING_SIMILAR(ExampleLibraryFile::printSomething(), "this is the external library.")
}
END_SECTION

START_SECTION((elementary tests of the framework))
{
  TOLERANCE_ABSOLUTE(0.01)
  TEST_REAL_SIMILAR(1.0, 1.001)
  TEST_EXCEPTION(Exception::InvalidValue,
                 throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                               "expected", "value"))
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
END_TEST
