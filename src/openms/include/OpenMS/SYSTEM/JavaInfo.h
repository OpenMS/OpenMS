// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg, Chris Bielow $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/config.h>

#include <string>

namespace OpenMS
{
  /**
    @brief Detect Java and retrieve information.

    Similar classes exist for other external tools, e.g. PythonInfo .

    @ingroup System
  */
  class OPENMS_DLLAPI JavaInfo
  {
public:
    /**
      @brief Determine if Java is installed and reachable

      The call fails if either Java is not installed or if a relative location is given and Java is not on the search PATH.

      @param[in] java_executable Path to Java executable. Can be absolute, relative or just a filename
      @param[in] verbose_on_error On error, should an error message be printed to OPENMS_LOG_ERROR?
      @return Returns false if Java executable can not be called; true if Java executable can be executed
    **/
    static bool canRun(const std::string& java_executable, bool verbose_on_error = true);

    /**
      @brief The JVM option that makes UTF-8 the default charset of the Java program: @c -Dfile.encoding=UTF-8

      OpenMS hands file names to a Java tool as UTF-8, also inside the configuration files it writes for the tool.
      Up to Java 17, a Java program reads such a file in the charset of the system (on Windows, the ANSI code page)
      unless it is told otherwise, so a name with e.g. an umlaut would not be found. Since Java 18, UTF-8 is the
      default, and the option changes nothing.

      Pass it to the JVM before @c -jar or @c -cp.
    **/
    static std::string utf8Option();
  };

}

