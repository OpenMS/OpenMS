// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------

// A registered TOPP tool of an external project: declared with openms_topp_tool() of the
// installed CMake package (OpenMSToolMacros.cmake), registered by the registry
// openms_write_tool_registry() wrote from that declaration. TOPPBase refuses a tool that
// ToolHandler does not list, so the tool starts only when the registry is read; it then
// checks what ToolHandler reports for it.

#include <OpenMS/APPLICATIONS/TOPPBase.h>
#include <OpenMS/APPLICATIONS/ToolHandler.h>

#include <iostream>
#include <string>

using namespace OpenMS;

/// A registered TOPP tool that checks its own registration.
class TOPPExternalRegisteredTool : public TOPPBase
{
public:
  /// A registered TOPP tool: TOPPBase checks that ToolHandler lists it.
  TOPPExternalRegisteredTool() :
    TOPPBase("TestExternalCodeTool", "Registered tool of an external project built against the installed OpenMS_CLI library.")
  {
  }

protected:
  /// Declares the expected category, '-category'.
  void registerOptionsAndFlags_() override
  {
    registerStringOption_("category", "<name>", "", "The category the tool is declared with", true);
  }

  /// Compares the registration with the declaration.
  ExitCodes main_(int, const char**) override
  {
    const std::string expected = getStringOption_("category");
    const auto& tools = ToolHandler::getTOPPToolListRef();
    if (tools.find(toolName_()) == tools.end())
    {
      std::cerr << toolName_() << " is not listed by ToolHandler" << std::endl;
      return INTERNAL_ERROR;
    }
    const std::string category = ToolHandler::getCategory(toolName_());
    if (category != expected)
    {
      std::cerr << toolName_() << " is registered in the category '" << category << "', declared with '" << expected << "'" << std::endl;
      return INTERNAL_ERROR;
    }
    std::cout << toolName_() << " is registered in the category " << category << std::endl;
    return EXECUTION_OK;
  }
};

/// Runs the tool through TOPPBase::main(), like every TOPP tool does.
int main(int argc, const char** argv)
{
  TOPPExternalRegisteredTool tool;
  return tool.main(argc, argv);
}
