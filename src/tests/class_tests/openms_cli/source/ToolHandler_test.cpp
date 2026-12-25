// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow $
// $Authors: Chris Bielow $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>
#include <OpenMS/SYSTEM/File.h>
#include <OpenMS/openms_data_path.h>

///////////////////////////
#include <OpenMS/APPLICATIONS/ToolHandler.h>
///////////////////////////

#include <cstdlib>

using namespace OpenMS;
using namespace std;

START_TEST(ToolHandler, "$Id$")

// The registry is read once per process, on the first lookup, and also from the directories
// named by these environment variables. Remove them before that, so registry files of a
// developer's environment (e.g. those of the GUI layer) do not change what this test sees.
for (const char* var : {"OPENMS_TOOL_REGISTRY_PATH", "OPENMS_TTD_INTERNAL_PATH"})
{
#ifdef OPENMS_WINDOWSPLATFORM
  _putenv_s(var, "");
#else
  unsetenv(var);
#endif
}

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

ToolHandler* ptr = nullptr;
ToolHandler* null_ptr = nullptr;
START_SECTION(ToolHandler())
{
	ptr = new ToolHandler();
	TEST_NOT_EQUAL(ptr, null_ptr)
}
END_SECTION

START_SECTION(~ToolHandler())
{
	delete ptr;
}
END_SECTION

START_SECTION((static ToolListType getTOPPToolList()))
{
  ToolListType list = ToolHandler::getTOPPToolList();

#if OPENMS_TEST_BUILD_TOPP_TOOLS
  // A tools-enabled build must provide its tool registry.
  TEST_TRUE(list.size() > 30)
  TEST_TRUE(!list.empty())
// The key and the description's own name are the same thing:
// the name the registry entry declares.
  auto decoy = list.find("DecoyDatabase");
  TEST_TRUE(decoy != list.end())
  if (decoy != list.end())
  {
    TEST_EQUAL(decoy->second.name, "DecoyDatabase")
  }

  auto qc = list.find("QCCalculator");
  TEST_TRUE(qc != list.end())
  if (qc != list.end())
  {
    TEST_EQUAL(qc->second.name, "QCCalculator")
  }

 // The TOPP tools of the GUI layer (ImageCreator, ExecutePipeline)
// are built and registered by OpenMS-TOPP-GUI in a registry file
// of its own, never by this build.
TEST_TRUE(list.find("ImageCreator") == list.end())
TEST_TRUE(list.find("ExecutePipeline") == list.end())
// A tool behind a build option is listed only by a build
// that has the option enabled.
#ifdef WITH_WNETALIGN
  TEST_TRUE(list.find("FeatureLinkerWNet") != list.end())
#else
  TEST_TRUE(list.find("FeatureLinkerWNet") == list.end())
#endif

#else
  // This build must not generate a TOPP registry, but an
  // existing installation may still provide one.
  TEST_TRUE(!File::exists(
    std::string(OPENMS_BUILD_TOOL_REGISTRY_PATH) + "/OpenMS.tsv"))

  for (const auto& [name, description] : list)
  {
    TEST_EQUAL(name, description.name)
    TEST_TRUE(!description.category.empty())
  }
#endif
}
END_SECTION

START_SECTION((static const ToolListType& getTOPPToolListRef()))
{
  const ToolListType& list = ToolHandler::getTOPPToolListRef();

  TEST_EQUAL(list.size(), ToolHandler::getTOPPToolList().size())

#if OPENMS_TEST_BUILD_TOPP_TOOLS
  TEST_TRUE(list.find("DecoyDatabase") != list.end())
#endif

  // The registry is served from the process-wide cache.
  TEST_EQUAL(&list, &ToolHandler::getTOPPToolListRef())
}
END_SECTION

START_SECTION((static StringList getTypes(const std::string &toolname)))
{
  TEST_EQUAL(ToolHandler::getTypes("IsobaricAnalyzer").empty(), true);
  TEST_EQUAL(ToolHandler::getTypes("IDMapper").empty(), true);
  // An unknown tool has no types rather than being an error: a tool that is not in this
  // installation's registry still has to be able to write its own CTD/CWL description
  // (TOPPBase::handleWriteCommands_ asks for the types to know how many files to write).
  TEST_EQUAL(ToolHandler::getTypes("DOESNOTEXIST").empty(), true);
}
END_SECTION

START_SECTION((static std::string getToolRegistryPath()))
{
  TEST_NOT_EQUAL(ToolHandler::getToolRegistryPath(), std::string())
}
END_SECTION

START_SECTION((static std::string getCategory(const std::string &toolname)))
{
#if OPENMS_TEST_BUILD_TOPP_TOOLS
  TEST_EQUAL(ToolHandler::getCategory("IDFilter"),
             "File Filtering, Extraction and Merging")
#else
  const auto& list = ToolHandler::getTOPPToolListRef();
  auto it = list.find("IDFilter");

  const std::string expected_category =
    it == list.end() ? std::string{} : it->second.category;

  TEST_EQUAL(ToolHandler::getCategory("IDFilter"), expected_category)
#endif

  TEST_EQUAL(ToolHandler::getCategory("DOESNOTEXIST"), "")
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
END_TEST
