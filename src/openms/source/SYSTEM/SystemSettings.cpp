// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow $
// $Authors: Andreas Bertsch, Chris Bielow, Marc Sturm $
// --------------------------------------------------------------------------

#include <OpenMS/SYSTEM/SystemSettings.h>
#include <OpenMS/SYSTEM/File.h>
#include <OpenMS/SYSTEM/PathUtils.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/CONCEPT/VersionInfo.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/DATASTRUCTURES/Param.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/FORMAT/ParamXMLFile.h>

#include <cstdlib>
#include <filesystem>
#include <string>
#include <vector>

namespace fs = std::filesystem;

namespace OpenMS
{
  std::string SystemSettings::getTempDirectory()
  {
    Param p = getSystemParameters();
    std::string dir;
    if (const auto env = PathUtils::getEnv("OPENMS_TMPDIR"))
    {
      dir = *env;
    }
    else if (p.exists("temp_dir") && !StringUtils::trimmed(p.getValue("temp_dir").toString()).empty())
    {
      dir = p.getValue("temp_dir").toString();
    }
    else
    {
      dir = from_path_generic(fs::temp_directory_path());
    }
    return dir;
  }

  /// The current OpenMS user data path (for result files)
  std::string SystemSettings::getUserDirectory()
  {
    Param p = getSystemParameters();
    std::string dir;
    if (const auto env = PathUtils::getEnv("OPENMS_HOME_PATH"))
    {
      dir = *env;
    }
    else if (p.exists("home_dir") && !StringUtils::trimmed(p.getValue("home_dir").toString()).empty())
    {
      dir = p.getValue("home_dir").toString();
    }
    else
    {
#ifdef OPENMS_WINDOWSPLATFORM
      const auto home = PathUtils::getEnv("USERPROFILE");
#else
      const auto home = PathUtils::getEnv("HOME");
#endif
      dir = home ? *home : std::string(".");
      StringUtils::substitute(dir, '\\', '/');
    }
    StringUtils::ensureLastChar(dir, '/');
    return dir;
  }

  std::string SystemSettings::findDatabase(const std::string& db_name)
  {
    Param sys_p = getSystemParameters();
    std::string full_db_name;
    try
    {
      full_db_name = File::find(db_name, ListUtils::toStringList<std::string>(sys_p.getValue("id_db_dir")));
      OPENMS_LOG_INFO << "Augmenting database name '" << db_name << "' with path given in 'OpenMS.ini:id_db_dir'. Full name is now: '" << full_db_name << "'\n";
    }
    catch (Exception::FileNotFound& e)
    {
      OPENMS_LOG_ERROR << "Input database '" + db_name + "' not found (" << e.what() << "). Make sure it exists (and check 'OpenMS.ini:id_db_dir' if you used relative paths. Aborting!\n";
      throw;
    }

    return full_db_name;
  }

  std::string SystemSettings::getOpenMSHomePath()
  {
    std::string home_path;
    // set path where OpenMS.ini is found from environment or use default
    if (const auto env = PathUtils::getEnv("OPENMS_HOME_PATH"))
    {
      home_path = *env;
    }
    else
    {
#ifdef OPENMS_WINDOWSPLATFORM
      const auto home = PathUtils::getEnv("USERPROFILE");
#else
      const auto home = PathUtils::getEnv("HOME");
#endif
      home_path = home ? *home : std::string(".");
      StringUtils::substitute(home_path, '\\', '/');
    }
    return home_path;
  }

  std::string SystemSettings::getOpenMSConfigDir()
  {
    // Comply with https://specifications.freedesktop.org/basedir-spec/basedir-spec-latest.html on unix identifying systems.
    // This is the single source of truth for the per-user config dir (OpenMS.ini, update-check .ver files, ...).
    #ifdef __unix__
      if (const auto xdg = PathUtils::getEnv("XDG_CONFIG_HOME"))
      {
        return *xdg + "/OpenMS";
      }
      return SystemSettings::getOpenMSHomePath() + "/.config/OpenMS";
    #else
      return SystemSettings::getOpenMSHomePath() + "/.OpenMS";
    #endif
  }

  Param SystemSettings::getSystemParameters()
  {
    std::string filename = SystemSettings::getOpenMSConfigDir() + "/OpenMS.ini";

    // the file is optional and never written by OpenMS, so a hand-written one may set only some entries
    Param p = getSystemParameterDefaults_();
    if (File::readable(filename))
    {
      Param p_file;
      ParamXMLFile paramFile;
      paramFile.load(filename, p_file);
      // the file's values replace the defaults (unknown entries are kept); a value of the wrong type,
      // e.g. 'id_db_dir' as a single string instead of a list, is reported and the default kept
      p.update(p_file, false, true, false, false, OPENMS_LOG_WARN);
    }
    // a 'version' in the file has no meaning (the file is never rewritten); report the running version
    p.setValue("version", VersionInfo::getVersion());
    return p;
  }

  Param SystemSettings::getSystemParameterDefaults_()
  {
    Param p;
    p.setValue("version", VersionInfo::getVersion());
    p.setValue("home_dir", ""); // only active when user enters something in this value
    p.setValue("temp_dir", ""); // only active when user enters something in this value
    p.setValue("id_db_dir", std::vector<std::string>(),
               std::string("Default directory for FASTA and psq files used as databased for id engines. ") + \
               "This allows you to specify just the filename of the DB in the " + \
               "respective TOPP tool, and the database will be searched in the directories specified here " + \
               ""); // only active when user enters something in this value
    p.setValue("threads", 1);

    return p;
  }

} // namespace OpenMS
