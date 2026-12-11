// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

///////////////////////////
#include <OpenMS/DATASTRUCTURES/RegularExpression.h>

#include <stdexcept>
///////////////////////////

START_TEST(RegularExpression, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

using namespace OpenMS;

START_SECTION((RegularExpression()))
{
  RegularExpression re;
  TEST_EQUAL(re.empty(), true)
  TEST_STRING_EQUAL(re.str(), "")
  // matches like the pattern ""
  std::string match = "unchanged";
  TEST_EQUAL(re.search("abc", &match), true)
  TEST_STRING_EQUAL(match, "")
}
END_SECTION

START_SECTION((explicit RegularExpression(const std::string& pattern)))
{
  RegularExpression empty_pattern("");
  TEST_EQUAL(empty_pattern.empty(), false) // a compiled "" is not empty
  TEST_STRING_EQUAL(empty_pattern.str(), "")

  RegularExpression re("b+");
  TEST_EQUAL(re.empty(), false)
  TEST_STRING_EQUAL(re.str(), "b+")

  TEST_EXCEPTION(std::runtime_error, RegularExpression("("))
}
END_SECTION

START_SECTION((void assign(const std::string& pattern)))
{
  RegularExpression re("a");
  RegularExpression copy = re;
  re.assign("b");
  TEST_STRING_EQUAL(re.str(), "b")
  TEST_STRING_EQUAL(copy.str(), "a") // copies keep the old expression

  // a failed assign() leaves the expression unchanged
  TEST_EXCEPTION(std::runtime_error, re.assign("("))
  TEST_STRING_EQUAL(re.str(), "b")
  TEST_EQUAL(re.empty(), false)
}
END_SECTION

START_SECTION((std::string str() const))
{
  NOT_TESTABLE // tested above
}
END_SECTION

START_SECTION((bool empty() const))
{
  NOT_TESTABLE // tested above
}
END_SECTION

START_SECTION((bool search(const std::string& text, std::string* first_match = nullptr) const))
{
  RegularExpression re("b+");
  TEST_EQUAL(re.search("abbbc"), true)
  TEST_EQUAL(re.search("ac"), false)
  std::string match;
  TEST_EQUAL(re.search("abbbcbb", &match), true)
  TEST_STRING_EQUAL(match, "bbb")
  TEST_EQUAL(re.search("ac", &match), false)
  TEST_STRING_EQUAL(match, "") // cleared when nothing matches
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
END_TEST
