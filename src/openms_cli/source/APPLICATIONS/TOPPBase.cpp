// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Marc Sturm, Clemens Groepl, Johannes Junker, Stephan Aiche, Chris Bielow $
// --------------------------------------------------------------------------

#include <OpenMS/APPLICATIONS/TOPPBase.h>

#include <OpenMS/APPLICATIONS/ConsoleUtils.h>
#include <OpenMS/APPLICATIONS/ParameterInformation.h>
#include <OpenMS/APPLICATIONS/ToolHandler.h>

#include <OpenMS/CONCEPT/Colorizer.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/CONCEPT/UniqueIdGenerator.h>
#include <OpenMS/CONCEPT/VersionInfo.h>

#include <OpenMS/DATASTRUCTURES/Date.h>
#include <OpenMS/DATASTRUCTURES/DateTime.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/DATASTRUCTURES/Param.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/DATASTRUCTURES/ListUtilsIO.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/DATASTRUCTURES/StringListUtils.h>

#include <OpenMS/FORMAT/DATAACCESS/S3InputSource.h>
#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/FORMAT/FileNameUtils.h>
#include <OpenMS/FORMAT/FileTypes.h>
#include <OpenMS/FORMAT/IndentedStream.h>
#include <OpenMS/FORMAT/ParamCTDFile.h>
#include <OpenMS/FORMAT/ParamCWLFile.h>
#include <OpenMS/FORMAT/ParamJSONFile.h>
#include <OpenMS/FORMAT/ParamXMLFile.h>

#include <OpenMS/KERNEL/FeatureMap.h>
#include <OpenMS/KERNEL/ConsensusMap.h>
#include <OpenMS/KERNEL/MSExperiment.h>

#include <OpenMS/SYSTEM/File.h>
#include <OpenMS/SYSTEM/SystemSettings.h>
#include <OpenMS/SYSTEM/StopWatch.h>
#include <OpenMS/SYSTEM/SysInfo.h>
#include <OpenMS/SYSTEM/UpdateCheck.h>

#include <OpenMS/SYSTEM/PathUtils.h>

#include <algorithm>
#include <cctype>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <list>
#include <memory>
#include <optional>
#include <sstream>
#include <unordered_set>
#include <vector>

// OpenMP support
#ifdef _OPENMP
#include <omp.h>
#endif

#ifdef OPENMS_WINDOWSPLATFORM
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <shellapi.h> // CommandLineToArgvW(), see utf8CommandLine()
#include <cstdlib>    // __argc, __argv
#undef min
#undef max
#else
#include <dlfcn.h> // dlsym(), see limitOpenBLASThreads()
#endif

#include <cmath>

using namespace std;

namespace OpenMS
{

  namespace
  {
    /// OpenBLAS (a dependency of the LP solver's libCoinUtils) starts a thread per core when it is loaded, and these
    /// threads spin for about 0.1 s before they sleep: 7 CPU-s in a process that may use 64 cores, taken from the
    /// threads of the tool. No TOPP tool needs BLAS with several threads: unless OPENBLAS_NUM_THREADS or
    /// GOTO_NUM_THREADS says otherwise, set OpenBLAS to one thread and stop the threads it started (should it be
    /// called with more threads after all, it starts them again). Looked up at run time: nothing happens without
    /// OpenBLAS or with a BLAS of another kind.
    void limitOpenBLASThreads()
    {
#ifndef OPENMS_WINDOWSPLATFORM
      if (getenv("OPENBLAS_NUM_THREADS") != nullptr || getenv("GOTO_NUM_THREADS") != nullptr) { return; }
      if (auto set_threads = reinterpret_cast<void (*)(int)>(dlsym(RTLD_DEFAULT, "openblas_set_num_threads")))
      {
        set_threads(1);
        if (auto shutdown = reinterpret_cast<int (*)()>(dlsym(RTLD_DEFAULT, "blas_thread_shutdown_"))) { shutdown(); }
      }
#endif
    }

    /// The command line of the process as UTF-8 strings, and the argv-style array pointing into them.
    struct Utf8Arguments
    {
      std::vector<std::string> args;
      std::vector<const char*> argv; ///< args as C strings, followed by nullptr (like the argv of main())
    };

    /**
      @brief The process's command line as UTF-8, where the narrow argv of main() may have lost characters.

      On Windows, the C runtime builds the narrow argv of main() from the UTF-16 command line in the
      process code page (usually an ANSI code page). Characters outside that code page, e.g. Chinese
      characters in a file name, turn into '?' before OpenMS sees them (issue #11043). The tools carry an
      application manifest that makes UTF-8 the process code page (Windows 10 1903+); where that is not
      in effect, the arguments are taken from the UTF-16 command line instead and converted to UTF-8,
      which is how OpenMS treats file names internally (see to_path()).

      Only the process's own argv (that of main()) is replaced: TOPPBase::main() may also be given an
      argument list built in code. If the C runtime and CommandLineToArgvW() do not split the command
      line into the same number of arguments, or an argument has no UTF-8 form, argv is kept as well.

      @return The UTF-8 arguments, or std::nullopt if @p argv is to be used as it is (always on other platforms)
    */
    std::optional<Utf8Arguments> utf8CommandLine(int argc, const char** argv)
    {
#ifdef OPENMS_WINDOWSPLATFORM
      if (GetACP() == CP_UTF8) { return std::nullopt; } // the narrow argv is UTF-8 already
      if (argc != __argc || argv != const_cast<const char**>(__argv)) { return std::nullopt; }
      int wargc = 0;
      LPWSTR* wargv = CommandLineToArgvW(GetCommandLineW(), &wargc);
      if (wargv == nullptr) { return std::nullopt; }
      std::optional<Utf8Arguments> result;
      if (wargc == argc)
      {
        try
        {
          result.emplace();
          result->args.reserve(wargc);
          for (int i = 0; i < wargc; ++i)
          {
            result->args.push_back(from_path(std::filesystem::path(wargv[i]))); // UTF-16 -> UTF-8
          }
          for (const std::string& arg : result->args)
          {
            result->argv.push_back(arg.c_str());
          }
          result->argv.push_back(nullptr);
        }
        catch (const std::exception&)
        {
          result.reset(); // e.g. an unpaired surrogate, which has no UTF-8 form: keep argv
        }
      }
      LocalFree(wargv);
      return result;
#else
      (void)argc;
      (void)argv;
      return std::nullopt;
#endif
    }

    /**
      @brief Switches the Windows console to UTF-8 output for its lifetime, and back afterwards.

      OpenMS strings (file names included) are UTF-8; a console in an ANSI or OEM code page would show
      their non-ASCII characters garbled. The previous code page is restored so that the console a tool
      was started from is left as it was. Does nothing on other platforms, or without a console.
    */
    class ConsoleUtf8Output
    {
    public:
      ConsoleUtf8Output()
      {
#ifdef OPENMS_WINDOWSPLATFORM
        const UINT current = GetConsoleOutputCP(); // 0 without a console
        if (current != 0 && current != CP_UTF8 && SetConsoleOutputCP(CP_UTF8))
        {
          previous_ = current;
        }
#endif
      }

      ~ConsoleUtf8Output()
      {
#ifdef OPENMS_WINDOWSPLATFORM
        if (previous_ != 0)
        {
          std::cout.flush();
          std::cerr.flush();
          SetConsoleOutputCP(previous_);
        }
#endif
      }

      ConsoleUtf8Output(const ConsoleUtf8Output&) = delete;
      ConsoleUtf8Output& operator=(const ConsoleUtf8Output&) = delete;

    private:
#ifdef OPENMS_WINDOWSPLATFORM
      UINT previous_ = 0; ///< code page to restore, 0 if nothing was changed
#endif
    };

    /// Does any entry of @p valid_strings denote the same format as @p type?
    /// Compared by type, so a tool declaring 'fasta' accepts 'db.fa' and one declaring 'fa' accepts 'db.fasta'.
    /// Entries that are not known formats keep their exact spelling, so a custom extension only matches itself.
    bool formatAccepted(const StringList& valid_strings, FileTypes::Type type)
    {
      const std::string type_name = FileTypes::typeToName(type);
      for (const auto& vs : valid_strings)
      {
        if (FileTypes::sameFormat(vs, type_name)) return true;
      }
      return false;
    }

    /// Is @p filename's compression suffix, if any, one the reader for @p type can actually handle?
    /// getType() sees through '.gz'/'.bz2'/'.zip', so without this a 'spectra.mgf.gz' passes validation
    /// and then fails inside the reader. TOPPAS applies the same rule to its edges.
    bool compressionSupported(const std::string& filename, FileTypes::Type type)
    {
      const FileTypes::Type compression = FileNameUtils::compressionType(filename);
      return compression == FileTypes::UNKNOWN || FileTypes::supportsCompressedReading(type, compression);
    }

    /// The output counterpart of compressionSupported(): refuses an output name whose compression suffix
    /// the writer for its format does not produce. Only XMLFile compresses, with gzip or bzip2 (see
    /// FileTypes::supportsCompressedWriting); any other writer would store plain data under the compressed
    /// name. A name whose inner format is unknown is left to the tool, like an unknown extension.
    void checkOutputCompression(const std::string& filename, const std::string& param_name)
    {
      const FileTypes::Type compression = FileNameUtils::compressionType(filename);
      if (compression == FileTypes::UNKNOWN) return;
      const FileTypes::Type type = FileNameUtils::getTypeByFileName(filename);
      if (type == FileTypes::UNKNOWN || FileTypes::supportsCompressedWriting(type, compression)) return;

      const std::string suffix = filename.substr(filename.rfind('.'));
      const std::string format = FileTypes::typeToName(type);
      const std::string hint = FileTypes::supportsCompressedWriting(type, FileTypes::GZ)
        ? "OpenMS compresses " + format + " with gzip or bzip2 only: use '.gz' or '.bz2' instead."
        : "OpenMS cannot write " + format + " compressed: remove the '" + suffix + "' suffix, and compress the file afterwards if needed.";
      throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
        "Output file '" + filename + "' (parameter '-" + param_name + "') ends in '" + suffix +
        "', but it would be written uncompressed. " + hint);
    }

    /// Expand declared formats to every accepted extension, as '*.ext' patterns for INI/CTD metadata.
    /// 'fasta' becomes {*.fasta, *.fa, *.faa}; an unrecognized custom extension is passed through as-is.
    /// Order is stable (declaration order, preferred extension before its aliases) and duplicates are dropped.
    StringList expandFormatsForMetadata(const StringList& valid_strings)
    {
      StringList out;
      StringList seen; // upper-cased, so we neither repeat nor re-case a pattern
      auto add = [&out, &seen](const std::string& ext) {
        const std::string key = StringUtils::toUppered(ext);
        if (ListUtils::contains(seen, key)) return;
        seen.push_back(key);
        out.push_back("*." + ext);
      };
      for (const auto& vs : valid_strings)
      {
        add(vs); // the tool's own spelling first, so a declared '*.FASTA' stays '*.FASTA'
        const FileTypes::Type type = FileTypes::nameToType(vs);
        if (type == FileTypes::UNKNOWN) continue; // custom extension: nothing to expand
        for (const auto& ext : FileTypes::typeToExtensions(type)) add(ext);
      }
      return out;
    }

    /// Accepted extensions for help text, without the '*.' prefix that INI/CTD use.
    /// Mirrors expandFormatsForMetadata so that --help, the CTD and validation all say the same thing.
    StringList expandFormatsForHelp(const StringList& valid_strings)
    {
      StringList out;
      for (const auto& pattern : expandFormatsForMetadata(valid_strings))
      {
        out.push_back(StringUtils::substr(pattern, 2)); // drop the leading '*.'
      }
      return out;
    }

    /// Declared formats as '*.ext' patterns, with no alias expansion.
    /// Used for output parameters: the preferred extension must stay the single canonical choice, both
    /// because it is what OpenMS writes and because TOPPAS derives an output file's suffix from a
    /// single-entry restriction (TOPPASToolVertex).
    StringList canonicalFormatsForMetadata(const StringList& valid_strings)
    {
      StringList out;
      for (const auto& vs : valid_strings) out.push_back("*." + vs);
      return out;
    }
  }


  using namespace Exception;

  std::string TOPPBase::topp_ini_file_ = SystemSettings::getOpenMSHomePath() + "/.TOPP.ini";
  const Citation TOPPBase::cite_openms
    = {"Pfeuffer, J., Bielow, C., Wein, S. et al.", "OpenMS 3 enables reproducible analysis of large-scale mass spectrometry data",
       "Nat Methods (2024)", "10.1038/s41592-024-02197-7"};


  void TOPPBase::setMaxNumberOfThreads(int
#ifdef _OPENMP
                                       num_threads // to avoid the unused warning we enable this
                                                   // argument only if openmp is available
#endif
                                       )
  {
#ifdef _OPENMP
    if (num_threads <= 0)
    {
      // all cores: the physical ones, without their hardware threads (SMT), which seldom make the tools faster but
      // double the threads that compete for the cores. With OpenMP places (OMP_PLACES, OMP_PROC_BIND), the runtime
      // may have bound this thread to the first one already: the cores of all places.
      std::vector<int> cpus;
#if _OPENMP >= 201511 // OpenMP 4.5: places
      for (int place = 0; place < omp_get_num_places(); ++place)
      {
        std::vector<int> ids(static_cast<Size>(std::max(0, omp_get_place_num_procs(place))));
        omp_get_place_proc_ids(place, ids.data());
        cpus.insert(cpus.end(), ids.begin(), ids.end());
      }
#endif
      num_threads = std::clamp(static_cast<int>(SysInfo::getAvailablePhysicalCores(cpus)), 1, std::max(1, omp_get_num_procs()));
    }
    omp_set_num_threads(num_threads);
#endif
  }

  std::string TOPPBase::getToolPrefix() const
  {
    // The "1" is a fixed level of the INI/CTD/TOPPAS file format (formerly a user-selectable
    // instance number). It is kept so existing parameter files and their consumers keep working.
    return tool_name_ + ":1:";
  }

  TOPPBase::TOPPBase(const std::string& tool_name, const std::string& tool_description, const std::vector<Citation>& citations, bool toolhandler_test) :
    tool_name_(tool_name),
    tool_description_(tool_description),
    citations_(citations),
    toolhandler_test_(toolhandler_test),
    log_type_(ProgressLogger::NONE),
    test_mode_(false),
    debug_level_(-1)
  {
    // always allocate the log stream (unopened); writing to it before '-log' opens it is a no-op
    log_ = std::make_unique<std::ofstream>();

    version_ = VersionInfo::getVersion();
    verboseVersion_ = version_ + " " + VersionInfo::getTime();

    // if the revision info is meaningful, show it as well
    if (!VersionInfo::getRevision().empty() && VersionInfo::getRevision() != "exported")
    {
      verboseVersion_ +=std::string(", Revision: ") + VersionInfo::getRevision() + "";
    }

    // can be disabled to allow unit tests
    if (toolhandler_test_)
    {
      // check that this tool is in the registry
      const ToolListType& tools = ToolHandler::getTOPPToolListRef();
      if (!tools.count(tool_name_))
      {
        if (tools.empty())
        {
          // Not this tool's fault: no registry file was found at all, so no tool would pass
          // this check. Saying "register your tool" here would send the reader off to edit a
          // list that is not the problem.
          throw Exception::InvalidValue(__FILE__,
                                        __LINE__,
                                        OPENMS_PRETTY_FUNCTION,
                                        std::string("The TOPP tool registry at '" + ToolHandler::getToolRegistryPath() +
                                                    "' is empty or unreadable, so no tool can be looked up. This installation is incomplete: it needs the *.tsv files of the 'share' component (or, for OpenMS installed in layers, of the component that installs the tools)."),
                                        tool_name_);
        }
        // Three ways out, because a tool reaching this point can be any of three things: part
        // of OpenMS, built elsewhere against an OpenMS installation, or not meant to be a
        // registered tool at all. Naming only the first sends the author of an external tool
        // to edit a file that is not theirs.
        throw Exception::InvalidValue(__FILE__,
                                      __LINE__,
                                      OPENMS_PRETTY_FUNCTION,
                                      std::string("The tool '" + tool_name_ + "' is not in the TOPP tool registry at '" + ToolHandler::getToolRegistryPath() +
                                                  "'. If it is part of OpenMS, declare it with openms_topp_tool() in src/topp/executables.cmake, which both builds it and generates its entry. "
                                                  "If it is built outside OpenMS, register it by installing a tab-separated '<tool name>\\t<category>' line in a *.tsv file of that directory, "
                                                  "or in a directory named by the OPENMS_TOOL_REGISTRY_PATH environment variable; no OpenMS rebuild is needed. "
                                                  "If it is not meant to be a registered TOPP tool at all, pass toolhandler_test = false to the TOPPBase constructor."),
                                      tool_name_);
      }
    }
  }

  TOPPBase::~TOPPBase()
  {
    // delete log file if empty
    const std::string& topplog = getParam_("log").toString();
    if (!topplog.empty() && File::empty(topplog))
    {
      File::remove(topplog);
    }
  }

  TOPPBase::ExitCodes TOPPBase::main(int argc, const char** argv)
  {
    limitOpenBLASThreads(); // as early as possible: its threads spin from the start of the process

    // UTF-8 console output and UTF-8 arguments on Windows (see the helpers for details)
    const ConsoleUtf8Output console_utf8; // restores the console's code page on every return path
    const std::optional<Utf8Arguments> utf8_args = utf8CommandLine(argc, argv);
    if (utf8_args)
    {
      argv = const_cast<const char**>(utf8_args->argv.data());
    }

#ifdef _WIN32
    // Shut down S3 (if the tool read an s3:// URI) when the tool is done, however it ends: on Windows, OpenMS cannot do
    // it at exit (see S3InputSource::finalize()). Elsewhere, OpenMS does it at exit. S3 that was set up before the tool
    // ran belongs to the caller and is left alone. S3 cannot be set up again: on Windows, once a tool that read S3 URIs
    // has ended, later tools in the same process cannot (a TOPP executable runs one tool).
    struct S3Finalizer
    {
      bool owned = !S3InputSource::isInitialized();
      ~S3Finalizer()
      {
        if (owned) { S3InputSource::finalize(); }
      }
    } s3_finalizer;
#endif
    //----------------------------------------------------------
    //parse command line
    //----------------------------------------------------------

    // register values from derived TOPP tool
    registerOptionsAndFlags_();
    addEmptyLine_();
    // common section for all tools
    if (ToolHandler::getTOPPToolListRef().count(tool_name_))
      addText_("Common TOPP options:");
    else
      addText_("Common UTIL options:");
    registerStringOption_("ini", "<file>", "", "Use the given TOPP INI file", false);
    registerStringOption_("log", "<file>", "", "Name of log file (created only when specified)", false, true);
    registerIntOption_("debug", "<n>", 0, "Sets the debug level", false, true);
    registerIntOption_("threads", "<n>", 1, "Sets the number of threads allowed to be used by the TOPP tool (0 = all available cores)", false);
    registerStringOption_("write_ini", "<file>", "", "Writes the default configuration file", false);
    registerStringOption_("write_ctd", "<out_dir>", "", "Writes the common tool description file(s) (Toolname(s).ctd) to <out_dir>", false, true);
    registerStringOption_("write_nested_cwl", "<out_dir>", "", "Writes the Common Workflow Language file(s) (Toolname(s).cwl) to <out_dir>", false, true);
    registerStringOption_("write_cwl", "<out_dir>", "", "Writes the Common Workflow Language file(s) (Toolname(s).cwl) to <out_dir>, but enforce a flat parameter hierarchy", false, true);
    registerStringOption_("write_nested_json", "<out_dir>", "", "Writes the default configuration file", false, true);
    registerStringOption_("write_json", "<out_dir>", "", "Writes the default configuration file, but compatible to the flat hierarchy", false, true);
    registerFlag_("no_progress", "Disables progress logging to command line", true);
    registerFlag_("force", "Overrides tool-specific checks", true);
    registerFlag_("test", "Enables the test mode (needed for internal use only)", true);
    registerFlag_("-help", "Shows options");
    registerFlag_("-helphelp", "Shows all options (including advanced)", false);

    // The parser logs debug messages; keep them out of the console until '-debug' is known,
    // even if an earlier tool in this process enabled debug output.
    setConsoleDebugLogging(false);

    // parse command line parameters:
    try
    {
      param_cmdline_ = parseCommandLine_(argc, argv);
    }
    catch (Exception::BaseException& e)
    {
      writeLogError_("Invalid parameter values (" + std::string(e.getName()) + "): " + std::string(e.what()) + ". Aborting!");
      printUsage_();
      return ILLEGAL_PARAMETERS;
    }

    // for now command line is all we have, final assembly will follow below
    param_ = param_cmdline_;

    // assign ini location
    *const_cast<std::string*>(&ini_location_) = this->getToolPrefix();
    writeDebug_(std::string("Ini_location: ") + getIniLocation_(), 1);

    // set debug level
    debug_level_ = getParamAsInt_("debug", 0);
    setConsoleDebugLogging(debug_level_ > 0);
    writeDebug_("Debug level: " + StringUtils::toStr(debug_level_), 1);

    // print command line to console
    StringList args;
    for (int i = 0; i < argc; ++i)
    {
      std::string arg_str = argv[i];
      if (StringUtils::has(arg_str, ' '))
      {
        StringUtils::quote(arg_str); // surround with quotes if argument contains a space
        args.push_back(arg_str);
      }
      else
      {
        args.push_back(arg_str);
      }
    }
    writeDebug_(std::string(" >> ") + ListUtils::concatenate(args, " "), 1);


    // test if no options were given
    if (argc == 1)
    {
      printUsage_();
      writeLogError_("No options given. Aborting!");
      return ILLEGAL_PARAMETERS;
    }

    // '--help' given (a flag may carry an explicit value, so '--help false' must not print the help)
    auto flag_given = [this](const std::string& name) { return param_cmdline_.exists(name) && param_cmdline_.getValue(name) == "true"; };
    if (flag_given("-help") || flag_given("-helphelp"))
    {
      printUsage_();
      return EXECUTION_OK;
    }

    // test if unknown options were given
    if (param_cmdline_.exists("unknown"))
    {
      writeLogError_(std::string("Unknown option(s) '") + getParamAsString_("unknown") + "' given. Aborting!");
      printUsage_();
      return ILLEGAL_PARAMETERS;
    }

    // test if unknown text argument were given (we do not use them)
    if (param_cmdline_.exists("misc"))
    {
      writeLogError_(std::string("Trailing text argument(s) '") + getParamAsString_("misc") + "' given. Aborting!");
      printUsage_();
      return ILLEGAL_PARAMETERS;
    }

    ExitCodes result;
    try
    {
      //-------------------------------------------------------------
      // store configuration or tool description files
      //-------------------------------------------------------------

      // handle '-write_*' commands (writes INI/CTD/CWL/JSON tool descriptions and exits)
      if (auto rc = handleWriteCommands_())
      {
        return *rc;
      }


      //-------------------------------------------------------------
      // load INI file
      //-------------------------------------------------------------
      {
        std::string value_ini;

        if (param_cmdline_.exists("ini"))
        {
          value_ini = param_cmdline_.getValue("ini").toString();
          writeDebug_("INI file: " + value_ini, 1);
          writeDebug_("INI location: " + getIniLocation_(), 1);

          if (FileHandler::getTypeByFileName(value_ini) == FileTypes::Type::JSON)
          {
            writeDebug_("Assuming INI is a cwl file", 1);
            // The JSON file doesn't carry any information about the parameter tree structure.
            // We prepopulate the param object with the default values, so we have information
            // about the tree when parsing the JSON file.
            param_inifile_ = getDefaultParameters_();
            if (!ParamJSONFile::load(value_ini, param_inifile_))
            {
              return ILLEGAL_PARAMETERS;
            }

          } else {
            ParamXMLFile().load(value_ini, param_inifile_);
          }
          checkIfIniParametersAreApplicable_(param_inifile_);

          // dissect loaded INI parameters
          param_instance_ = param_inifile_.copy(getIniLocation_(), true);
          writeDebug_("Parameters from tool section:", param_instance_, 2);
          param_common_tool_ = param_inifile_.copy("common:" + tool_name_ + ":", true);
          writeDebug_("Parameters from common section with tool name:", param_common_tool_, 2);
          param_common_ = param_inifile_.copy("common:", true);
          // the tool-specific part of the common section was extracted above (param_common_tool_);
          // if left here, its entries would be merged as '<ToolName>:<key>', which the tool's parameter
          // tree does not know, and Param::update() would reject the whole INI file
          param_common_.removeAll(tool_name_ + ":");
          writeDebug_("Parameters from common section without tool name:", param_common_, 2);

          // set type on command line if given in .ini file
          if (param_inifile_.exists(getIniLocation_() + "type") && !param_cmdline_.exists("type"))
            param_cmdline_.setValue("type", param_inifile_.getValue(getIniLocation_() + "type"));
        }

        // construct the set of final parameters as they will be available in the main_ method
        Param finalParam;

        // 1. the CMD parameters
        writeDebug_("Initialize final param with cmd line:", param_cmdline_, 2);
        finalParam = param_cmdline_;

        // 2. the tool section values from the ini-file
        writeDebug_("Merging tool section into param:", param_instance_, 2);
        finalParam.merge(param_instance_);

        // 3. the tools data from the common section
        writeDebug_("Merging common section with tool name into param:", param_common_tool_, 2);
        finalParam.merge(param_common_tool_);

        // 4. everything else from the common section
        writeDebug_("Merging common section without tool name into param:", param_common_, 2);
        finalParam.merge(param_common_);


        finalParam.remove("ini"); // not contained in default params; remove to avoid "unknown param" in update()
        finalParam.remove("-help"); // dito; only present here when given with an explicit 'false'
        finalParam.remove("-helphelp");

        // finally: augment default values with INI/CLI values
        // note the copy(getIniLocation_(),..) as we want the param tree without the
        // "ToolName:1:" prefix
        param_ = this->getDefaultParameters_().copy(getIniLocation_(), true);
        if (!param_.update(finalParam, false, false, true, true, getGlobalLogWarn()))
        {
          OPENMS_LOG_ERROR << "Parameters passed to '" << this->tool_name_ << "' are invalid. To prevent usage of wrong defaults, please update/fix the parameters!" << std::endl;
          return ILLEGAL_PARAMETERS;
        }

        if (finalParam.exists("type"))
        {
          param_.setValue("type", finalParam.getValue("type"));
        }

        // check if all parameters are registered and have the correct type
        checkParam_(param_instance_, value_ini, getIniLocation_());
        checkParam_(param_common_tool_, value_ini, "common:" + tool_name_ + "::");
        checkParam_(param_common_, value_ini, "common:");

        // check if the version of the parameters file matches the version of this tool
        // the parameters and values are all ok, but there might be more valid values now or new parameters which are currently not visible in the outdated INI
        std::string file_version;
        if (param_inifile_.exists(tool_name_ + ":version"))
        {
          file_version = param_inifile_.getValue(tool_name_ + ":version").toString();
          if (file_version != version_)
          {
            writeLogInfo_(std::string("Warning: Parameters file version (") + file_version + ") does not match the version of this tool (" + version_ + ").\n"
                      "Your current parameters are still valid, but there might be new valid values or even new parameters. Upgrading the INI might be useful.");
          }
        }
      }

      // 'test' flag is set
      if (getFlag_("test"))
      {
        test_mode_ = true;

        // initialize the random generator as early as possible!
        UniqueIdGenerator::setSeed(19991231235959);
      }

      // enable / disable collection of usage statistics by build variable
  #ifdef ENABLE_UPDATE_CHECK
      // disable collection of usage statistics if environment variable is present
      char* disable_usage = getenv("OPENMS_DISABLE_UPDATE_CHECK");

      // only perform check if variable is not set or explicitly enabled by setting it to "OFF"
      if (!test_mode_ && (disable_usage == nullptr || strcmp(disable_usage, "OFF") == 0))
      {
        UpdateCheck::run(tool_name_, version_, debug_level_);
      }
  #endif

      //-------------------------------------------------------------
      // debug level
      //-------------------------------------------------------------
      debug_level_ = getParamAsInt_("debug", 0);
      setConsoleDebugLogging(debug_level_ > 0);
      writeDebug_("Debug level (after ini file): " + StringUtils::toStr(debug_level_), 1);

      //-------------------------------------------------------------
      //progress logging
      //-------------------------------------------------------------
      if (!getFlag_("no_progress"))
      {
        log_type_ = ProgressLogger::CMD;
      }

      //----------------------------------------------------------
      //threads
      //----------------------------------------------------------
      TOPPBase::setMaxNumberOfThreads(getParamAsInt_("threads", 1));

      //----------------------------------------------------------
      //main
      //----------------------------------------------------------
      StopWatch sw;
      sw.start();
      result = main_(argc, argv);
      sw.stop();
      // useful for benchmarking and for execution on clusters with schedulers
      std::string mem_usage;
      {
        size_t mem_virtual(0);
        SysInfo::getProcessPeakMemoryConsumption(mem_virtual);
        if (mem_virtual != 0) mem_usage =std::string("; Peak Memory Usage: ") + (mem_virtual / 1024) + " MB";
      }
      OPENMS_LOG_INFO << this->tool_name_ << " took " << sw.toString() << mem_usage << "." << std::endl;
    } // end try{}
    //----------------------------------------------------------
    //error handling
    //----------------------------------------------------------
    // Errors caused by the user
    catch (UnableToCreateFile& e)
    {
      writeLogError_(std::string("Error: Unable to write file (") + e.what() + ")");
      writeDebug_(std::string("Error occurred in line ") + e.getLine() + " of file " + e.getFile() + " (in function: " + e.getFunction() + ")!", 1);
      return CANNOT_WRITE_OUTPUT_FILE;
    }
    catch (FileNotFound& e)
    {
      writeLogError_(std::string("Error: File not found (") + e.what() + ")");
      writeDebug_(std::string("Error occurred in line ") + e.getLine() + " of file " + e.getFile() + " (in function: " + e.getFunction() + ") !", 1);
      return INPUT_FILE_NOT_FOUND;
    }
    catch (ExternalExecutableNotFound& e)
    {
      writeLogError_(std::string("Error: Executable not found (") + e.what() + ")");
      writeDebug_(std::string("Error occurred in line ") + e.getLine() + " of file " + e.getFile() + " (in function: " + e.getFunction() + ") !", 1);
      return EXTERNAL_PROGRAM_NOTFOUND;
    }
    catch (FileNotReadable& e)
    {
      writeLogError_(std::string("Error: File not readable (") + e.what() + ")");
      writeDebug_(std::string("Error occurred in line ") + e.getLine() + " of file " + e.getFile() + " (in function: " + e.getFunction() + ") !", 1);
      return INPUT_FILE_NOT_READABLE;
    }
    catch (FileEmpty& e)
    {
      writeLogError_(std::string("Error: File empty (") + e.what() + ")");
      writeDebug_(std::string("Error occurred in line ") + e.getLine() + " of file " + e.getFile() + " (in function: " + e.getFunction() + ") !", 1);
      return INPUT_FILE_EMPTY;
    }
    catch (ParseError& e)
    {
      writeLogError_(std::string("Error: Unable to read file (") + e.what() + ")");
      writeDebug_(std::string("Error occurred in line ") + e.getLine() + " of file " + e.getFile() + " (in function: " + e.getFunction() + ") !", 1);
      return INPUT_FILE_CORRUPT;
    }
    catch (RequiredParameterNotGiven& e)
    {
      std::string what = e.what();
      if (!StringUtils::hasPrefix(what, "'"))
        what = "'" + what + "'";
      writeLogError_(std::string("Error: The required parameter ") + what + " was not given or is empty!");
      writeDebug_(std::string("Error occurred in line ") + e.getLine() + " of file " + e.getFile() + " (in function: " + e.getFunction() + ") !", 1);
      return MISSING_PARAMETERS;
    }
    catch (InvalidParameter& e)
    {
      writeLogError_(std::string("Invalid parameter: ") + e.what());
      writeDebug_(std::string("Error occurred in line ") + e.getLine() + " of file " + e.getFile() + " (in function: " + e.getFunction() + ") !", 1);
      return ILLEGAL_PARAMETERS;
    }
    catch (IncompatibleScores& e)
    {
      writeLogError_("Error: Incompatible scores (" + e.getReason() + ")");
      writeDebug_(std::string("Error occurred in line ") + e.getLine() + " of file " + e.getFile() + " (in function: " + e.getFunction() + ") !", 1);
      return INCOMPATIBLE_INPUT_DATA;
    }
    // Internal errors because of wrong use of this class
    catch (UnregisteredParameter& e)
    {
      writeLogError_(std::string("Internal error: Request for unregistered parameter '") + e.what() + "'");
      writeDebug_(std::string("Error occurred in line ") + e.getLine() + " of file " + e.getFile() + " (in function: " + e.getFunction() + ") !", 1);
      return INTERNAL_ERROR;
    }
    catch (WrongParameterType& e)
    {
      writeLogError_(std::string("Internal error: Request for parameter with wrong type '") + e.what() + "'");
      writeDebug_(std::string("Error occurred in line ") + e.getLine() + " of file " + e.getFile() + " (in function: " + e.getFunction() + ") !", 1);
      return INTERNAL_ERROR;
    }
    // All other errors
    catch (BaseException& e)
    {
      writeLogError_(std::string("Error: Unexpected internal error (") + e.what() + ")");
      writeDebug_(std::string("Error occurred in line ") + e.getLine() + " of file " + e.getFile() + " (in function: " + e.getFunction() + ") !", 1);
      return UNKNOWN_ERROR;
    }
    // Standard library and third-party exceptions: report them instead of letting them reach std::terminate
    catch (std::exception& e)
    {
      writeLogError_(std::string("Error: Unexpected internal error (") + e.what() + ")");
      return UNKNOWN_ERROR;
    }
    log_->close();

    return result;
  }


  // NOTE: runExternalProcess_() lives in TOPPExternalToolBase (split out so the
  // external-process adapter + its ExternalProcess include leave the TOPPBase core).



  const std::string& TOPPBase::toolName_() const
  {
    return tool_name_;
  }

  DataProcessing TOPPBase::getProcessingInfo_(DataProcessing::ProcessingAction action) const
  {
    std::set<DataProcessing::ProcessingAction> actions;
    actions.insert(action);

    return getProcessingInfo_(actions);
  }

  DataProcessing TOPPBase::getProcessingInfo_(const std::set<DataProcessing::ProcessingAction>& actions) const
  {
    DataProcessing p;
    //actions
    p.setProcessingActions(actions);
    //software
    p.getSoftware().setName(tool_name_);

    if (test_mode_)
    {
      //version
      p.getSoftware().setVersion("version_string");

      //time
      DateTime date_time;
      date_time.set("1999-12-31 23:59:59");
      p.setCompletionTime(date_time);

      //parameters
      p.setMetaValue("parameter: mode", "test_mode");
    }
    else
    {
      //version
      p.getSoftware().setVersion(version_);
      //time
      p.setCompletionTime(DateTime::now());
      //parameters
      const Param& param = getParam_();
      for (Param::ParamIterator it = param.begin(); it != param.end(); ++it)
      {
        p.setMetaValue(std::string("parameter: " + it.getName()), it->value);
      }
    }

    return p;
  }

  void TOPPBase::addDataProcessing_(ConsensusMap& map, const DataProcessing& dp) const
  {
    map.getDataProcessing().push_back(dp);

    //remove absolute map paths
    if (test_mode_)
    {
      for (Size d = 0; d < map.getColumnHeaders().size(); ++d)
      {
        map.getColumnHeaders()[d].filename = File::basename(map.getColumnHeaders()[d].filename);
      }
    }
  }

  void TOPPBase::addDataProcessing_(FeatureMap& map, const DataProcessing& dp) const
  {
    map.getDataProcessing().push_back(dp);
  }

  ///Data processing setter for peak maps

  void TOPPBase::addDataProcessing_(PeakMap& map, const DataProcessing& dp) const
  {
    std::shared_ptr< DataProcessing > dp_(new DataProcessing(dp));
    for (Size i = 0; i < map.size(); ++i)
    {
      map[i].getDataProcessing().push_back(dp_);
    }
    for (Size i = 0; i < map.getNrChromatograms(); ++i)
    {
      map.getChromatogram(i).getDataProcessing().push_back(dp_);
    }
  }

  std::string TOPPBase::getDocumentationURL() const
  {
    VersionInfo::VersionDetails ver = VersionInfo::getVersionStruct();
    std::string tool_prefix = "TOPP_";
    // it is only empty if the GIT_BRANCH inferred or set during CMake config was release/* or master
    // see https://github.com/OpenMS/OpenMS/blob/develop/CMakeLists.txt#L122
    if (ver.pre_release_identifier.empty())
    {
      std::string release_version =StringUtils::toStr(ver.version_major) + "." + StringUtils::toStr(ver.version_minor) + "." + StringUtils::toStr(ver.version_patch);
      return std::string("https://www.openms.de/doxygen/release/") + release_version + "/html/"+ tool_prefix + tool_name_ + ".html";
    }
    else
    {
      // the documentation of the newest nightly: nightly/<date>/ folders with a 'latest'
      // link to the newest (release.yml); nightly/html/ is a stale copy of an older layout
      return std::string("https://www.openms.de/doxygen/nightly/latest/html/") + tool_prefix + tool_name_ + ".html";
    }
  }



  //---------------------------------------------------------------------------
  // (merged back from former TOPPBaseUsage translation unit)
  //---------------------------------------------------------------------------


  void TOPPBase::printUsage_()
  {
    // show advanced options?
    bool verbose = getFlag_("-helphelp");
    std::string docurl = getDocumentationURL();

    IndentedStream is(cerr, 0, 10);
    // common output
    is << "\n"
       << invert(tool_name_) << " -- " << tool_description_ << "\n"
       << bright("Full documentation: ") << underline(docurl)  // the space is needed, otherwise the remaining line will be underlined on Windows..
       << "\n"
       << bright("Version: ") << verboseVersion_ << "\n"
       << bright("To cite OpenMS:\n") << " + " << is.indent(3) << cite_openms.toString()
       << is.indent(0) << "\n";
    if (!citations_.empty())
    {
      is << bright() << "To cite " << tool_name_ << ':' << bright().undo() << is.indent(0) << "\n";
      for (const Citation& c : citations_)
        is << " + " << is.indent(3) << c.toString() << is.indent(0) << "\n";
    }
    is << is.indent(0) << "\n";
    is << invert("Usage:") << "\n" // line break needs to be separate, to avoid colored trailing whitespaces
       << "  " << bright(tool_name_) << " <options>" << "\n"
       << "\n";

    // print warning regarding not shown parameters
    if (!subsections_.empty() && !verbose)
    {
      is << "This tool has algorithm parameters that are not shown here! Please check the ini file for a detailed description or use the --helphelp option\n\n";
    }


    if (verbose)
    {
      // add all subsection parameters to the command line
      try
      {
        Param p = getSubsectionDefaults_();
        registerFullParam_(p);
      }
      catch (BaseException& /*e*/)
      {
        writeDebug_("Failed to add subsection parameters", 1);
      }
    }

    is << bright("Options") << " (" << green("mandatory options marked with '*'") << "):\n";

    // determine max length of parameters (including argument) for indentation
    UInt max_size = 0;
    for (const auto& par : parameters_)
    {
      if (!par.advanced || verbose)
      {
        max_size = max((UInt)max_size, (UInt)(par.name.size() + par.argument.size() + par.required));
      }
    }

    //offset of the descriptions
    UInt offset = 6 + max_size;
    //keep track of the current subsection we are in, to display the subsection help when a new section starts
    std::string current_TOPP_subsection;

    // PRINT parameters && description, restrictions and default
    for (vector<ParameterInformation>::const_iterator it = parameters_.begin(); it != parameters_.end(); ++it)
    {
      if (it->advanced && !verbose)
      {
        continue;
      }

      // new subsection?
      std::string subsection = getSubsection_(it->name);
      if (!subsection.empty() && current_TOPP_subsection != subsection)
      {
        current_TOPP_subsection = subsection;
        map<std::string, std::string>::const_iterator subsec_it = subsections_TOPP_.find(current_TOPP_subsection);
        if (subsec_it == subsections_TOPP_.end())
        {
          throw ElementNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "'" + current_TOPP_subsection + "' (TOPP subsection not registered)");
        }
        is << "\n"; // print newline for new subsection

        std::string subsection_description = subsec_it->second;
        if (subsection_description.length() == 0)
        {
          subsection_description = current_TOPP_subsection;
        }

        is << subsection_description << ":\n"; // print subsection description
      }
      else if (subsection.empty() && !current_TOPP_subsection.empty()) // subsection ended and normal parameters start again
      {
        current_TOPP_subsection = "";
        is << "\n"; // print newline to separate ending subsection
      }

      //NAME + ARGUMENT
      std::string str_tmp = "  -";
      str_tmp += it->name + " " + it->argument;
      if (it->required)
        str_tmp += '*';
      if (it->type == ParameterInformation::NEWLINE)
        str_tmp = "";

      //OFFSET
      StringUtils::fillRight(str_tmp, ' ', offset);
      if (it->type == ParameterInformation::TEXT)
        str_tmp = "";

      //DESCRIPTION
      std::string desc_tmp = it->description; StringUtils::firstToUpper(desc_tmp);
      //DEFAULT
      StringList addons;
      switch (it->type)
      {
      case ParameterInformation::STRING:
      case ParameterInformation::DOUBLE:
      case ParameterInformation::INT:
      case ParameterInformation::STRINGLIST:
      case ParameterInformation::INTLIST:
      case ParameterInformation::DOUBLELIST:
      {
        std::string tmp_s = it->default_value.toString(); StringUtils::substitute(tmp_s, std::string(", "), std::string(" "));
        if (!tmp_s.empty() && tmp_s != "[]")
        {
          addons.push_back(std::string("default: '") + tmp_s + "'");
        }
      }
      break;

      default:
        break;
      }

      //RESTRICTIONS
      StringList restrictions;
      switch (it->type)
      {
      case ParameterInformation::STRING:
      case ParameterInformation::INPUT_FILE:
      case ParameterInformation::OUTPUT_FILE:
      case ParameterInformation::OUTPUT_PREFIX:
      case ParameterInformation::OUTPUT_DIR:
      case ParameterInformation::STRINGLIST:
      case ParameterInformation::INPUT_FILE_LIST:
      case ParameterInformation::OUTPUT_FILE_LIST:
        if (!it->valid_strings.empty())
        {
          const bool is_input_file = (it->type == ParameterInformation::INPUT_FILE
                                   || it->type == ParameterInformation::INPUT_FILE_LIST);
          // Input parameters accept every registered alias, and the INI/CTD advertise them, so --help
          // has to name them too; otherwise the same tool tells the user two different things.
          // Outputs list only the preferred extension, which is the one OpenMS writes.
          StringList copy = is_input_file ? expandFormatsForHelp(it->valid_strings) : it->valid_strings;
          for (auto& str : copy)
          {
            StringUtils::quote(str, '\'');
          }

          std::string add;
          if (it->type == ParameterInformation::INPUT_FILE
            || it->type == ParameterInformation::OUTPUT_FILE
            || it->type == ParameterInformation::OUTPUT_PREFIX
            || it->type == ParameterInformation::OUTPUT_DIR
            || it->type == ParameterInformation::INPUT_FILE_LIST
            || it->type == ParameterInformation::OUTPUT_FILE_LIST)
            add = " formats";

          restrictions.push_back("valid" + add + ": " + ListUtils::concatenate(copy, ", ")); // concatenate restrictions by comma
        }
        break;

      case ParameterInformation::INT:
      case ParameterInformation::INTLIST:
        if (it->min_int != -std::numeric_limits<Int>::max())
        {
          restrictions.push_back(std::string("min: '") + it->min_int + "'");
        }
        if (it->max_int != std::numeric_limits<Int>::max())
        {
          restrictions.push_back(std::string("max: '") + it->max_int + "'");
        }
        break;

      case ParameterInformation::DOUBLE:
      case ParameterInformation::DOUBLELIST:
        if (it->min_float != -std::numeric_limits<double>::max())
        {
          restrictions.push_back(std::string("min: '") + it->min_float + "'");
        }
        if (it->max_float != std::numeric_limits<double>::max())
        {
          restrictions.push_back(std::string("max: '") + it->max_float + "'");
        }
        break;

      default:
        break;
      }

      string addon_concat;
      //add DEFAULT and RESTRICTIONS
      if (!addons.empty())
      {
        addon_concat =std::string(" (") + ListUtils::concatenate(addons, " ") + ")";
      }
      string restrict_concat;
      // add DEFAULT and RESTRICTIONS
      if (!restrictions.empty())
      {
        restrict_concat =std::string(" (") + ListUtils::concatenate(restrictions, " ") + ")";
      }

      if (it->type == ParameterInformation::TEXT)
      {
        is << str_tmp << desc_tmp; // no indentation for text
      }
      else
      {
        is << is.indent(offset);
        if (it->required)
          is << green(str_tmp);
        else
          is << str_tmp;
        is << desc_tmp << cyan(addon_concat) << magenta(restrict_concat);
        is << is.indent(0);
      }

      is << "\n";
    }


    // SUBSECTION's at the end
    if (!subsections_.empty() && !verbose)
    {
      //determine indentation of description
      UInt indent = 0;
      for (map<std::string, std::string>::const_iterator it = subsections_.begin(); it != subsections_.end(); ++it)
      {
        indent = max((UInt)it->first.size(), indent);
      }
      indent += 6;

      //output
      is << "\n"
         << "The following configuration subsections are valid:\n";
      for (map<std::string, std::string>::const_iterator it = subsections_.begin(); it != subsections_.end(); ++it)
      {
        std::string tmp =std::string(" - ") + it->first;
        StringUtils::fillRight(tmp, ' ', indent);
        is << ConsoleUtils::breakString(tmp + it->second, indent, 10);
        is << "\n";
      }
      is << "\n"
         << "You can write an example INI file using the '-write_ini' option.\n"
         << "Documentation of subsection parameters can be found in the doxygen documentation or the INIFileEditor.\n"
         << "For more information, please consult the online documentation for this tool:\n"
         << "  - " << underline(docurl) << "\n";
    }
    is << endl;
  }


  //---------------------------------------------------------------------------
  // (merged back from former TOPPBaseRegistration translation unit)
  //---------------------------------------------------------------------------


  ParameterInformation TOPPBase::paramEntryToParameterInformation_(const Param::ParamEntry& entry, const std::string& argument, const std::string& full_name) const
  {
    std::string name = full_name.empty() ? entry.name : full_name;
    bool advanced = entry.tags.count("advanced");
    // special case for flags:
    if ((entry.value.valueType() == ParamValue::STRING_VALUE) &&
        /*entry.tags.count("flag") && */ // This would avoid autoconversion from true/false std::string Params when they default to false
        (entry.value == "false") && // This is the current default
        (entry.valid_strings.size() == 2) &&
        (entry.valid_strings[0] == "true") && (entry.valid_strings[1] == "false"))
    {
      return ParameterInformation(name, ParameterInformation::FLAG, "", "", entry.description, false, advanced);
    }

    const bool input_file = entry.tags.count(TAG_INPUT_FILE);
    const bool output_file = entry.tags.count(TAG_OUTPUT_FILE);
    const bool output_prefix = entry.tags.count(TAG_OUTPUT_PREFIX);
    const bool output_dir = entry.tags.count(TAG_OUTPUT_DIR);
    assert(input_file + output_file + output_prefix + output_dir <= 1); // at most one of these should be true (or none)
    enum ParameterInformation::ParameterTypes type = ParameterInformation::NONE;
    switch (entry.value.valueType())
    {
    case ParamValue::STRING_VALUE:
      if (input_file)
        type = ParameterInformation::INPUT_FILE;
      else if (output_file)
        type = ParameterInformation::OUTPUT_FILE;
      else if (output_prefix)
        type = ParameterInformation::OUTPUT_PREFIX;
      else if (output_dir)
        type = ParameterInformation::OUTPUT_DIR;
      else
        type = ParameterInformation::STRING;
      break;

    case ParamValue::INT_VALUE:
      type = ParameterInformation::INT;
      break;

    case ParamValue::DOUBLE_VALUE:
      type = ParameterInformation::DOUBLE;
      break;

    case ParamValue::STRING_LIST:
      if (input_file)
        type = ParameterInformation::INPUT_FILE_LIST;
      else if (output_file)
        type = ParameterInformation::OUTPUT_FILE_LIST;
      else
        type = ParameterInformation::STRINGLIST;
      break;

    case ParamValue::INT_LIST:
      type = ParameterInformation::INTLIST;
      break;

    case ParamValue::DOUBLE_LIST:
      type = ParameterInformation::DOUBLELIST;
      break;

    case ParamValue::EMPTY_VALUE:
      type = ParameterInformation::NONE;
      break;
    }
    bool required = entry.tags.count("required");
    ParameterInformation param(name, type, argument, entry.value, entry.description, required, advanced);
    param.valid_strings = ListUtils::toStringList<std::string>(entry.valid_strings);
    // here, we rely on the fact that defaults (meaning "not set") are the same for both:
    param.min_int = entry.min_int;
    param.max_int = entry.max_int;
    param.min_float = entry.min_float;
    param.max_float = entry.max_float;
    return param;
  }

  std::string TOPPBase::getParamArgument_(const Param::ParamEntry& entry) const
  {
    std::string argument;
    switch (entry.value.valueType())
    {
    case ParamValue::STRING_VALUE:
      if (entry.valid_strings.empty())
        argument = "<text>"; // name?
      else
        argument = "<choice>";
      break;

    case ParamValue::INT_VALUE:
      argument = "<number>"; // integer?
      break;

    case ParamValue::DOUBLE_VALUE:
      argument = "<value>"; // float?
      break;

    case ParamValue::STRING_LIST:
      argument = "<list>";
      break;

    case ParamValue::INT_LIST:
      argument = "<numbers>";
      break;

    case ParamValue::DOUBLE_LIST:
      argument = "<values>";
      break;

    case ParamValue::EMPTY_VALUE:
      argument = "";
      break;
    }
    return argument;
  }

  std::vector<ParameterInformation> TOPPBase::paramToParameterInformation_(const Param& param) const
  {
    std::vector<ParameterInformation> parameter_information;
    for (Param::ParamIterator it = param.begin(); it != param.end(); ++it)
    {
      std::string full_name = it.getName();
      // make up a value for "argument":
      std::string argument = getParamArgument_(*it);
      // transform to ParameterInformation and register
      parameter_information.push_back(paramEntryToParameterInformation_(*it, argument, full_name));
    }
    return parameter_information;
  }

  void TOPPBase::registerParamSubsectionsAsTOPPSubsections_(const Param& param)
  {
    for (Param::ParamIterator it = param.begin(); it != param.end(); ++it)
    {
      std::string full_name = it.getName();
      std::string subsection = getSubsection_(full_name);
      if (!subsection.empty() && (!subsections_TOPP_.contains(subsection)))
      {
        subsections_TOPP_[subsection] = param.getSectionDescription(subsection);
      }
    }
  }

  void TOPPBase::registerFullParam_(const Param& param)
  {
    // register subsections
    registerParamSubsectionsAsTOPPSubsections_(param);

    // add the actual parameters
    std::vector<ParameterInformation> parameter_information = paramToParameterInformation_(param);
    parameters_.insert(parameters_.end(), parameter_information.begin(), parameter_information.end());
  }

  void TOPPBase::registerStringOption_(const std::string& name, const std::string& argument, const std::string& default_value, const std::string& description, bool required, bool advanced)
  {
    if (required && !default_value.empty())
      throw InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Registering a required StringOption param (" + name + ") with a non-empty default is forbidden!", default_value);
    parameters_.emplace_back(name, ParameterInformation::STRING, argument, default_value, description, required, advanced);
  }

  ParameterInformation& TOPPBase::getParameterByName_(const std::string& name)
  {
    typedef std::vector<ParameterInformation>::iterator TParamInfoIterator;
    //search the right parameter
    for (TParamInfoIterator it = parameters_.begin(); it != parameters_.end(); ++it)
    {
      if (it->name == name)
        return *it;
    }

    //parameter not found
    throw UnregisteredParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, name);
  }

  void TOPPBase::setValidStrings_(const std::string& name, const std::string vstrings[], int count)
  {
    std::vector<std::string> vec;
    vec.assign(vstrings, vstrings + count);
    setValidStrings_(name, vec);
  }

  void TOPPBase::setValidStrings_(const std::string& name, const std::vector<std::string>& strings)
  {
    //check for commas
    for (Size i = 0; i < strings.size(); ++i)
    {
      if (StringUtils::has(strings[i], ','))
      {
        throw InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Comma characters in Param string restrictions are not allowed!");
      }
    }

    // get the matching parameter
    ParameterInformation& p = getParameterByName_(name);

    //check if the type matches
    if (p.type != ParameterInformation::STRING && p.type != ParameterInformation::STRINGLIST)
    {
      throw ElementNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, name);
    }

    const StringList& valids = strings;
    StringList defaults;

    if (p.type == ParameterInformation::STRING)
      defaults.emplace_back(p.default_value.toString());
    else
      defaults = ListUtils::toStringList<std::string>(p.default_value);

    for (Size j = 0; j < defaults.size(); ++j) // allow the empty string even if not in restrictions
    {
      if (!defaults[j].empty() && !ListUtils::contains(valids, defaults[j]))
      {
        throw InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "TO THE DEVELOPER: The TOPP tool option '" + name + "' with default value " + std::string(p.default_value) + " does not meet restrictions!");
      }
    }
    p.valid_strings = strings;
  }

  void TOPPBase::setValidFormats_(const std::string& name, const std::vector<std::string>& formats, const bool force_OpenMS_format)
  {
    // check if formats are known
    if (force_OpenMS_format)
    {
      for (const auto& f : formats)
      {
        if (f != "fid")
        {
          auto ft = FileHandler::getTypeByFileName(std::string(".") + f);
          if (ft == FileTypes::UNKNOWN)
          {
            throw InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "The file format '" + f + "' is invalid!");
          }
        }
      }
    }

    ParameterInformation& p = getParameterByName_(name);

    // check if the type matches
    if (p.type != ParameterInformation::INPUT_FILE
       && p.type != ParameterInformation::OUTPUT_FILE
       && p.type != ParameterInformation::INPUT_FILE_LIST
       && p.type != ParameterInformation::OUTPUT_FILE_LIST
       && p.type != ParameterInformation::OUTPUT_PREFIX)
      // && p.type != ParameterInformation::OUTPUT_DIR ) // output dir is not a file format, hence does not support restricting the format
    {
      throw Exception::WrongParameterType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, name);
    }

    if (!p.valid_strings.empty())
    {
      throw Exception::Precondition(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Internal error: Valid formats are already set for '" + name + "'. Please check for typos!");
    }
    p.valid_strings = formats;
  }

  void TOPPBase::setMinInt_(const std::string& name, Int min)
  {
    ParameterInformation& p = getParameterByName_(name);

    // check if the type matches
    if (p.type != ParameterInformation::INT && p.type != ParameterInformation::INTLIST)
    {
      throw ElementNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, name);
    }

    IntList defaults;
    if (p.type == ParameterInformation::INT)
      defaults.push_back(Int(p.default_value));
    else
      defaults = p.default_value;
    for (Size j = 0; j < defaults.size(); ++j)
    {
      if (defaults[j] < min)
      {
        throw InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "TO THE DEVELOPER: The TOPPS tool option '" + name + "' with default value " + std::string(p.default_value) + " does not meet restrictions!");
      }
    }
    p.min_int = min;
  }

  void TOPPBase::setMaxInt_(const std::string& name, Int max)
  {
    ParameterInformation& p = getParameterByName_(name);

    //check if the type matches
    if (p.type != ParameterInformation::INT && p.type != ParameterInformation::INTLIST)
    {
      throw ElementNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, name);
    }
    IntList defaults;
    if (p.type == ParameterInformation::INT)
      defaults.push_back(Int(p.default_value));
    else
      defaults = p.default_value;
    for (Size j = 0; j < defaults.size(); ++j)
    {
      if (defaults[j] > max)
      {
        throw InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "TO THE DEVELOPER: The TOPPS tool option '" + name + "' with default value " + std::string(p.default_value) + " does not meet restrictions!");
      }
    }
    p.max_int = max;
  }

  void TOPPBase::setMinFloat_(const std::string& name, double min)
  {
    ParameterInformation& p = getParameterByName_(name);

    //check if the type matches
    if (p.type != ParameterInformation::DOUBLE && p.type != ParameterInformation::DOUBLELIST)
    {
      throw ElementNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, name);
    }
    DoubleList defaults;
    if (p.type == ParameterInformation::DOUBLE)
      defaults.push_back(double(p.default_value));
    else
      defaults = p.default_value;
    for (Size j = 0; j < defaults.size(); ++j)
    {
      if (defaults[j] < min)
      {
        throw InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "TO THE DEVELOPER: The TOPPS tool option '" + name + "' with default value " + std::string(p.default_value) + " does not meet restrictions!");
      }
    }
    p.min_float = min;
  }

  void TOPPBase::setMaxFloat_(const std::string& name, double max)
  {
    ParameterInformation& p = getParameterByName_(name);

    //check if the type matches
    if (p.type != ParameterInformation::DOUBLE && p.type != ParameterInformation::DOUBLELIST)
    {
      throw ElementNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, name);
    }
    DoubleList defaults;
    if (p.type == ParameterInformation::DOUBLE)
      defaults.push_back(double(p.default_value));
    else
      defaults = p.default_value;
    for (Size j = 0; j < defaults.size(); ++j)
    {
      if (defaults[j] > max)
      {
        throw InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "TO THE DEVELOPER: The TOPPS tool option '" + name + "' with default value " + std::string(p.default_value) + " does not meet restrictions!");
      }
    }
    p.max_float = max;
  }

  void TOPPBase::registerInputFile_(const std::string& name, const std::string& argument, const std::string& default_value, const std::string& description, bool required, bool advanced, const StringList& tags)
  {
    int count_conflicting_tags = (ListUtils::contains(tags, "skipexists") + ListUtils::contains(tags, "is_executable"));
    if (count_conflicting_tags >= 2)
    {
      throw Exception::WrongParameterType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "'skipexists' and 'is_executable' cannot be combined");
    }
    if (required && !default_value.empty() && count_conflicting_tags == 0)
      throw InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Registering a required InputFile param (" + name + ") with a non-empty default is forbidden!", default_value);
    parameters_.emplace_back(name, ParameterInformation::INPUT_FILE, argument, default_value, description, required, advanced, tags);
  }

  void TOPPBase::registerOutputFile_(const std::string& name, const std::string& argument, const std::string& default_value, const std::string& description, bool required, bool advanced)
  {
    if (required && !default_value.empty())
      throw InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Registering a required OutputFile param (" + name + ") with a non-empty default is forbidden!", default_value);
    parameters_.emplace_back(name, ParameterInformation::OUTPUT_FILE, argument, default_value, description, required, advanced);
  }

  void TOPPBase::registerOutputPrefix_(const std::string& name, const std::string& argument, const std::string& default_value, const std::string& description, bool required, bool advanced)
  {
    if (required && !default_value.empty())
      throw InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Registering a required OutputPrefix param (" + name + ") with a non-empty default is forbidden!", default_value);
    parameters_.emplace_back(name, ParameterInformation::OUTPUT_PREFIX, argument, default_value, description, required, advanced);
  }
  
  void TOPPBase::registerOutputDir_(const std::string& name, const std::string& argument, const std::string& default_value, const std::string& description, bool required, bool advanced)
  {
    if (required && !default_value.empty())
      throw InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Registering a required OutputDir param (" + name + ") with a non-empty default is forbidden!", default_value);
    parameters_.emplace_back(name, ParameterInformation::OUTPUT_DIR, argument, default_value, description, required, advanced);
  }

  void TOPPBase::registerDoubleOption_(const std::string& name, const std::string& argument, double default_value, const std::string& description, bool required, bool advanced)
  {
    if (required)
    {
      throw InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Registering a double param (" + name + ") as 'required' is forbidden (there is no value to indicate it is missing)!",StringUtils::toStr(default_value));
    }
    parameters_.emplace_back(name, ParameterInformation::DOUBLE, argument, default_value, description, required, advanced);
  }

  void TOPPBase::registerIntOption_(const std::string& name, const std::string& argument, Int default_value, const std::string& description, bool required, bool advanced)
  {
    if (required)
    {
      throw InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Registering an Int param (" + name + ") as 'required' is forbidden (there is no value to indicate it is missing)!",StringUtils::toStr(default_value));
    }
    parameters_.emplace_back(name, ParameterInformation::INT, argument, default_value, description, required, advanced);
  }

  void TOPPBase::registerOutputFileList_(const std::string& name, const std::string& argument, const StringList& default_value, const std::string& description, bool required, bool advanced)
  {
    if (required && !default_value.empty())
      throw InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Registering a required OutputFileList param (" + name + ") with a non-empty default is forbidden!", ListUtils::concatenate(default_value, ","));
    parameters_.emplace_back(name, ParameterInformation::OUTPUT_FILE_LIST, argument, ListUtils::create<std::string>(default_value), description, required, advanced);
  }

  void TOPPBase::registerInputFileList_(const std::string& name, const std::string& argument, const StringList& default_value, const std::string& description, bool required, bool advanced, const StringList& tags)
  {
    int count_conflicting_tags = (ListUtils::contains(tags, "skipexists") + ListUtils::contains(tags, "is_executable"));
    if (count_conflicting_tags >= 2)
    {
      throw Exception::WrongParameterType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "'skipexists' and 'is_executable' cannot be combined");
    }
    if (required && !default_value.empty() && count_conflicting_tags == 0)
      throw InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Registering a required InputFileList param (" + name + ") with a non-empty default is forbidden!", ListUtils::concatenate(default_value, ","));
    parameters_.emplace_back(name, ParameterInformation::INPUT_FILE_LIST, argument, ListUtils::create<std::string>(default_value), description, required, advanced, tags);
  }

  void TOPPBase::registerStringList_(const std::string& name, const std::string& argument, const StringList& default_value, const std::string& description, bool required, bool advanced)
  {
    if (required && !default_value.empty())
      throw InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Registering a required StringList param (" + name + ") with a non-empty default is forbidden!", ListUtils::concatenate(default_value, ","));
    parameters_.emplace_back(name, ParameterInformation::STRINGLIST, argument, ListUtils::create<std::string>(default_value), description, required, advanced);
  }

  void TOPPBase::registerIntList_(const std::string& name, const std::string& argument, const IntList& default_value, const std::string& description, bool required, bool advanced)
  {
    stringstream ss;
    ss << default_value;
    if (required && !default_value.empty())
      throw InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Registering a required IntList param (" + name + ") with a non-empty default is forbidden!",ss.str());
    parameters_.emplace_back(name, ParameterInformation::INTLIST, argument, default_value, description, required, advanced);
  }

  void TOPPBase::registerDoubleList_(const std::string& name, const std::string& argument, const DoubleList& default_value, const std::string& description, bool required, bool advanced)
  {
    stringstream ss;
    ss << default_value;
    if (required && !default_value.empty())
      throw InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Registering a required DoubleList param (" + name + ") with a non-empty default is forbidden!",ss.str());
    parameters_.emplace_back(name, ParameterInformation::DOUBLELIST, argument, default_value, description, required, advanced);
  }

  void TOPPBase::registerFlag_(const std::string& name, const std::string& description, bool advanced)
  {
    parameters_.emplace_back(name, ParameterInformation::FLAG, "", "", description, false, advanced);
  }

  void TOPPBase::addEmptyLine_()
  {
    parameters_.emplace_back("", ParameterInformation::NEWLINE, "", "", "", false, false);
  }

  void TOPPBase::addText_(const std::string& text)
  {
    parameters_.emplace_back("", ParameterInformation::TEXT, "", "", text, false, false);
  }

  const ParameterInformation& TOPPBase::findEntry_(const std::string& name) const
  {
    vector<ParameterInformation>::const_iterator it = parameters_.begin();
    while (it != parameters_.end() && it->name != name)
    {
      ++it;
    }
    if (it == parameters_.end())
    {
      throw UnregisteredParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, name);
    }
    return *it;
  }

  void TOPPBase::registerSubsection_(const std::string& name, const std::string& description)
  {
    subsections_[name] = description;
  }

  void TOPPBase::registerTOPPSubsection_(const std::string& name, const std::string& description)
  {
    subsections_TOPP_[name] = description;
  }


  //---------------------------------------------------------------------------
  // (merged back from former TOPPBaseParams translation unit)
  //---------------------------------------------------------------------------


  std::string TOPPBase::getStringOption_(const std::string& name) const
  {
    const ParameterInformation& p = findEntry_(name);
    if (p.type != ParameterInformation::STRING
      && p.type != ParameterInformation::INPUT_FILE
      && p.type != ParameterInformation::OUTPUT_FILE
      && p.type != ParameterInformation::OUTPUT_PREFIX)
    {
      throw WrongParameterType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, name);
    }
    if (p.required && (getParam_(name).isEmpty() || getParam_(name) == ""))
    {
      std::string message = "'" + name + "'";
      if (!p.valid_strings.empty())
      {
        message += " [valid: " + ListUtils::concatenate(p.valid_strings, ", ") + "]";
      }
      throw RequiredParameterNotGiven(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, message);
    }
    std::string tmp = getParamAsString_(name, p.default_value.toString());
    writeDebug_(std::string("Value of string option '") + name + "': " + tmp, 1);

    // if required or set by user, do some validity checks
    if (p.required || !tmp.empty())
    {
      fileParamValidityCheck_(tmp, name, p);
    }

    return tmp;
  }

  std::string TOPPBase::getOutputDirOption(const std::string& name) const
  {
    const ParameterInformation& p = findEntry_(name);
    if (p.type != ParameterInformation::OUTPUT_DIR)
    {
      throw WrongParameterType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, name);
    }
    if (p.required && (getParam_(name).isEmpty() || getParam_(name) == ""))
    {
      std::string message = "'" + name + "'";
      if (! p.valid_strings.empty()) { message += " [valid: " + ListUtils::concatenate(p.valid_strings, ", ") + "]"; }
      throw RequiredParameterNotGiven(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, message);
    }
    std::string tmp = getParamAsString_(name, p.default_value.toString());
    writeDebug_(std::string("Value of string(outdir) option '") + name + "': " + tmp, 1);

    // create directory if it does not exist
    File::makeDir(tmp);

    return tmp;
  }

  double TOPPBase::getDoubleOption_(const std::string& name) const
  {
    const ParameterInformation& p = findEntry_(name);
    if (p.type != ParameterInformation::DOUBLE)
    {
      throw WrongParameterType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, name);
    }
    if (p.required && getParam_(name).isEmpty())
    {
      throw RequiredParameterNotGiven(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, name);
    }
    double tmp = getParamAsDouble_(name, (double)p.default_value);
    if (p.required && std::isnan(tmp))
    {
      throw RequiredParameterNotGiven(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, name);
    }
    writeDebug_(std::string("Value of double option '") + name + "': " + StringUtils::toStr(tmp), 1);

    //check if in valid range
    if (p.required || (!getParam_(name).isEmpty() && tmp != (double)p.default_value))
    {
      if (tmp < p.min_float || tmp > p.max_float)
      {
        throw InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,std::string("Invalid value '") + tmp + "' for float parameter '" + name + "' given. Out of valid range: '" + p.min_float + "'-'" + p.max_float + "'.");
      }
    }

    return tmp;
  }

  Int TOPPBase::getIntOption_(const std::string& name) const
  {
    const ParameterInformation& p = findEntry_(name);
    if (p.type != ParameterInformation::INT)
    {
      throw WrongParameterType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, name);
    }
    if (p.required && getParam_(name).isEmpty())
    {
      throw RequiredParameterNotGiven(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, name);
    }
    Int tmp = getParamAsInt_(name, (Int)p.default_value);
    // not checking if NAN here (as done with double, as NAN is not supported for Int)
    writeDebug_(std::string("Value of int option '") + name + "': " + StringUtils::toStr(tmp), 1);

    //check if in valid range
    if (p.required || (!getParam_(name).isEmpty() && tmp != (Int)p.default_value))
    {
      if (tmp < p.min_int || tmp > p.max_int)
      {
        throw InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,std::string("Invalid value '") + tmp + "' for integer parameter '" + name + "' given. Out of valid range: '" + p.min_int + "'-'" + p.max_int + "'.");
      }
    }

    return tmp;
  }

  void TOPPBase::fileParamValidityCheck_(const StringList& param_value, const std::string& param_name, const ParameterInformation& p) const
  {
    // check if all input files are readable
    if (p.type == ParameterInformation::INPUT_FILE_LIST)
    {
      for (const std::string& value : param_value)
      {
        // A remote location (tag 'remote') is no file to look for; the tool's reader reports if it cannot be read.
        const bool remote = ListUtils::contains(p.tags, "remote") && FileHandler::isRemote(value);
        if (!remote && !ListUtils::contains(p.tags, "skipexists")) inputFileReadable_(value, param_name);

        // check restrictions
        if (p.valid_strings.empty()) continue;

        // determine file type as string (of a remote location: from its name)
        FileTypes::Type f_type = FileHandler::getType(value);
        // the name for the messages and the compression suffix: a URL without credentials and query
        const std::string t = FileHandler::displayName(value);
        // unknown ending is 'ok'
        if (f_type == FileTypes::UNKNOWN)
        {
          writeLogWarn_("Warning: Could not determine format of input file '" + t + "'!");
        }
        else if (!compressionSupported(t, f_type))
        {
          throw InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                 "Input file '" + t + "' is compressed, but the reader for format '" +
                                 FileTypes::typeToName(f_type) + "' cannot decompress it. Please decompress it first.");
        }
        else if (!formatAccepted(p.valid_strings, f_type))
        {
            // No tool reads .oms any more: say how to convert it instead of listing the formats.
            if (f_type == FileTypes::OMS)
            {
              throw InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Input file '" + t + "': " + FileHandler::unsupportedOMSMessage());
            }
            throw InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                   "Input file '" + t + "' has invalid format '" +
                                   FileTypes::typeToName(f_type) +
                                   "'. Valid formats are: '" + ListUtils::concatenate(p.valid_strings, "','") +
                                   "'.");
        }
      }
    }
    else if (p.type == ParameterInformation::OUTPUT_FILE_LIST)
    {
      for (const std::string& t : param_value) checkOutputCompression(t, param_name);
    }
  }

  bool TOPPBase::findExecutable_(std::string& executable) const
  {
    return File::findExecutable(executable);
  }

  void TOPPBase::fileParamValidityCheck_(std::string& param_value, const std::string& param_name, const ParameterInformation& p) const
  {
    // check if files are readable/writable
    if (p.type == ParameterInformation::INPUT_FILE)
    {
      if (ListUtils::contains(p.tags, "is_executable"))
      { // will update to absolute path
        if (findExecutable_(param_value))
        {
          writeDebug_("Input file resolved to '" + param_value + "'", 2);
        }
        else
        {
          writeLogWarn_("Input file '" + param_value + "' could not be found (by searching on PATH). "
                        "Either provide a full filepath via the '-" +
                          param_name + "' option or fix your PATH environment !" +
                    (p.required ? "" : " Since this file is not strictly required, you might also pass the empty string \"\" as "
                    "argument to prevent its usage (this might limit the usability of the tool)."));
          throw ExternalExecutableNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, param_value);
        }
      }
      // A remote location (tag 'remote') is no file to look for; the tool's reader reports if it cannot be read.
      const bool remote = ListUtils::contains(p.tags, "remote") && FileHandler::isRemote(param_value);
      if (!remote && !ListUtils::contains(p.tags, "skipexists")) inputFileReadable_(param_value, param_name);
    }
    else if (p.type == ParameterInformation::OUTPUT_FILE)
    {
      outputFileWritable_(param_value, param_name);
    }
    else if (p.type == ParameterInformation::OUTPUT_PREFIX)
    {
      outputFileWritable_(param_value + "_0", param_name); // only test one file
    }

    // check restrictions
    if (p.valid_strings.empty())
    {
      if (p.type == ParameterInformation::OUTPUT_FILE) checkOutputCompression(param_value, param_name);
      return;
    }

    switch (p.type)
    {
      case ParameterInformation::STRING:
        if (!ListUtils::contains(p.valid_strings, param_value))
        {
          throw InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
            std::string("Invalid value '") + param_value + "' for string parameter '" + param_name + "' given. Valid strings are: '" +
            ListUtils::concatenate(p.valid_strings, "', '") + "'.");
        }
        break;

      case ParameterInformation::INPUT_FILE:
      {
        // determine file type as string (of a remote location: from its name)
        FileTypes::Type f_type = FileHandler::getType(param_value);
        // the name for the messages and the compression suffix: a URL without credentials and query
        const std::string name = FileHandler::displayName(param_value);
        // unknown ending is 'ok'
        if (f_type == FileTypes::UNKNOWN)
        {
          writeLogWarn_("Warning: Could not determine format of input file '" + name + "'!");
        }
        else if (!compressionSupported(name, f_type))
        {
          throw InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                 "Input file '" + name + "' is compressed, but the reader for format '" +
                                 FileTypes::typeToName(f_type) + "' cannot decompress it. Please decompress it first.");
        }
        else if (!formatAccepted(p.valid_strings, f_type))
        {
            // No tool reads .oms any more: say how to convert it instead of listing the formats.
            if (f_type == FileTypes::OMS)
            {
              throw InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Input file '" + name + "': " + FileHandler::unsupportedOMSMessage());
            }
            throw InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                   "Input file '" + name + "' has invalid format '" +
                                   FileTypes::typeToName(f_type) +
                                   "'. Valid formats are: '" + ListUtils::concatenate(p.valid_strings, "','") +
                                   "'.");
        }
        break;
      }

      case ParameterInformation::OUTPUT_FILE:
      {
        // determine file type as string
        FileTypes::Type f_type = FileHandler::getTypeByFileName(param_value);
        // Wrong ending, unknown is is ok.
        if (f_type != FileTypes::UNKNOWN && !formatAccepted(p.valid_strings, f_type))
        {
          // No tool writes .oms any more: say which formats replace it instead of listing the extensions.
          if (f_type == FileTypes::OMS)
          {
            throw InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Output file '" + param_value + "': " + FileHandler::unsupportedOMSMessage());
          }
          throw InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
            std::string("Invalid output file extension for file '") + param_value + "'. Valid file extensions are: '" +
            ListUtils::concatenate(p.valid_strings, "','") + "'.");
        }
        checkOutputCompression(param_value, param_name);
        break;
      }
      case ParameterInformation::OUTPUT_PREFIX: /* no file extension check for out prefixes */
        break;
      default: /*nothing */
        break;
    }
  }

  StringList TOPPBase::getStringList_(const std::string& name) const
  {
    const ParameterInformation& p = findEntry_(name);
    if (p.type != ParameterInformation::STRINGLIST
      && p.type != ParameterInformation::INPUT_FILE_LIST
      && p.type != ParameterInformation::OUTPUT_FILE_LIST)
    {
      throw WrongParameterType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, name);
    }
    if (p.required && getParam_(name).isEmpty())
    {
      throw RequiredParameterNotGiven(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, name);
    }
    StringList tmp_list = getParamAsStringList_(name, ListUtils::toStringList<std::string>(p.default_value));
    if (p.required && tmp_list.empty())
    {
      throw RequiredParameterNotGiven(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, name);
    }

    for (std::string& tmp : tmp_list)
    {
      writeDebug_(std::string("Value of string option '") + name + "': " + tmp, 1);
    }

    // if required or set by user, do some validity checks
    if (p.required || (!getParam_(name).isEmpty() && tmp_list != ListUtils::toStringList<std::string>(p.default_value)))
    {
      fileParamValidityCheck_(tmp_list, name, p);
    }

    return tmp_list;
  }

  DoubleList TOPPBase::getDoubleList_(const std::string& name) const
  {
    const ParameterInformation& p = findEntry_(name);
    if (p.type != ParameterInformation::DOUBLELIST)
    {
      throw WrongParameterType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, name);
    }
    if (p.required && getParam_(name).isEmpty())
    {
      throw RequiredParameterNotGiven(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, name);
    }
    DoubleList tmp_list = getParamAsDoubleList_(name, p.default_value);
    if (p.required && tmp_list.empty())
    {
      throw RequiredParameterNotGiven(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, name);
    }

    for (DoubleList::iterator it = tmp_list.begin(); it < tmp_list.end(); ++it)
    {
      double tmp = *it;
      writeDebug_(std::string("Value of string option '") + name + "': " + StringUtils::toStr(tmp), 1);

      //check if in valid range
      if (p.required || (!getParam_(name).isEmpty() && tmp_list != p.default_value))
      {
        if (tmp < p.min_float || tmp > p.max_float)
        {
          throw InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,std::string("Invalid value '") + tmp + "' for float parameter '" + name + "' given. Out of valid range: '" + p.min_float + "'-'" + p.max_float + "'.");
        }
      }
    }
    return tmp_list;
  }

  IntList TOPPBase::getIntList_(const std::string& name) const
  {
    const ParameterInformation& p = findEntry_(name);
    if (p.type != ParameterInformation::INTLIST)
    {
      throw WrongParameterType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, name);
    }
    if (p.required && getParam_(name).isEmpty())
    {
      throw RequiredParameterNotGiven(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, name);
    }
    IntList tmp_list = getParamAsIntList_(name, p.default_value);
    if (p.required && tmp_list.empty())
    {
      throw RequiredParameterNotGiven(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, name);
    }

    for (const Int tmp : tmp_list)
    {
      writeDebug_(std::string("Value of string option '") + name + "': " + StringUtils::toStr(tmp), 1);

      //check if in valid range
      if (p.required || (!getParam_(name).isEmpty() && tmp_list != p.default_value))
      {
        if (tmp < p.min_int || tmp > p.max_int)
        {
          throw InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,std::string("Invalid value '") + tmp + "' for integer parameter '" + name + "' given. Out of valid range: '" + p.min_int + "'-'" + p.max_int + "'.");
        }
      }
    }
    return tmp_list;
  }

  bool TOPPBase::getFlag_(const std::string& name) const
  {
    const ParameterInformation& p = findEntry_(name);
    if (p.type != ParameterInformation::FLAG)
    {
      throw WrongParameterType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, name);
    }
    bool tmp = getParamAsBool_(name);
    writeDebug_(std::string("Value of string option '") + name + "': " + StringUtils::toStr(tmp), 1);
    return tmp;
  }

  std::string TOPPBase::getParamAsString_(const std::string& key, const std::string& default_value) const
  {
    const ParamValue& tmp = getParam_(key);
    if (!tmp.isEmpty())
    {
      return tmp.toString();
    }
    else
    {
      return default_value;
    }
  }

  Int TOPPBase::getParamAsInt_(const std::string& key, Int default_value) const
  {
    const ParamValue& tmp = getParam_(key);
    if (!tmp.isEmpty())
    {
      if (tmp.valueType() == ParamValue::INT_VALUE)
      {
        return (Int)tmp;
      }
      throw WrongParameterType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, key);
    }
    else
    {
      return default_value;
    }
  }

  double TOPPBase::getParamAsDouble_(const std::string& key, double default_value) const
  {
    const ParamValue& tmp = getParam_(key);
    if (!tmp.isEmpty())
    {
      if (tmp.valueType() == ParamValue::DOUBLE_VALUE)
      {
        return (double)tmp;
      }
      throw WrongParameterType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, key);
    }
    else
    {
      return default_value;
    }
  }

  StringList TOPPBase::getParamAsStringList_(const std::string& key, const StringList& default_value) const
  {
    const ParamValue& tmp = getParam_(key);
    if (!tmp.isEmpty())
    {
      return ListUtils::toStringList<std::string>(tmp);
    }
    else
    {
      return default_value;
    }
  }

  IntList TOPPBase::getParamAsIntList_(const std::string& key, const IntList& default_value) const
  {
    const ParamValue& tmp = getParam_(key);
    if (!tmp.isEmpty())
    {
      if (tmp.valueType() == ParamValue::INT_LIST)
      {
        return tmp;
      }
      throw WrongParameterType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, key);
    }
    else
    {
      return default_value;
    }
  }

  DoubleList TOPPBase::getParamAsDoubleList_(const std::string& key, const DoubleList& default_value) const
  {
    const ParamValue& tmp = getParam_(key);
    if (!tmp.isEmpty())
    {
      if (tmp.valueType() == ParamValue::DOUBLE_LIST)
      {
        return tmp;
      }
      throw WrongParameterType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, key);
    }
    else
    {
      return default_value;
    }
  }

  bool TOPPBase::getParamAsBool_(const std::string& key) const
  {
    ParamValue tmp = getParam_(key);
    if (tmp.valueType() == ParamValue::EMPTY_VALUE)
    {
      return false;
    }
    else if (tmp.valueType() == ParamValue::STRING_VALUE)
    {
      if ((std::string)tmp == "false")
      {
        return false;
      }
      else if ((std::string)tmp == "true")
      {
        return true;
      }
    }
    throw InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, std::string("Invalid value '") + tmp.toString() + "' for flag parameter '" + key + "'. Valid values are 'true' and 'false' only.");
  }

  ParamValue const& TOPPBase::getParam_(const std::string& key) const
  {
    if (param_.exists(key))
    {
      return param_.getValue(key);
    }
    else
    {
      // if look up fails everywhere, return EMPTY
      writeDebug_(std::string("Parameter '") + key + std::string("' not found."), 1);
      return ParamValue::EMPTY;
    }
  }

  Param const& TOPPBase::getParam_() const
  {
    return param_;
  }

  std::string TOPPBase::getSubsection_(const std::string& name) const
  {
    size_t pos = name.find_last_of(':');
    if (pos == std::string::npos)
      return ""; // delimiter not found

    return StringUtils::substr(name, 0, pos);
  }


  void TOPPBase::checkParam_(const Param& param, const std::string& filename, const std::string& location) const
  {
    //cout << endl << "--"<< location<< "--" << endl << param << endl << endl;
    for (Param::ParamIterator it = param.begin(); it != param.end(); ++it)
    {
      // subsections (do not check content, but warn if not registered)
      std::string subsection = getSubsection_(it.getName());
      if (!subsection.empty() && !subsections_TOPP_.contains(subsection)) // not found in TOPP subsections
      {
        // for multi-level subsections, check only the first level:
        if (!subsections_.contains(StringUtils::substr(subsection, 0, subsection.find(':')))) // not found in normal subsections
        {
          if (!(location == "common::" && subsection == tool_name_))
          {
            writeLogWarn_("Warning: Unknown subsection '" + subsection + "' in '" + filename + "' (location '" + location + "')!");
          }
        }
        continue;
      }
      // normal parameter: check its value type
      // if no such parameter is registered an exception is thrown
      try
      {
        //check type
        switch (findEntry_(it.getName()).type)
        {
        case ParameterInformation::STRING:
        case ParameterInformation::INPUT_FILE:
        case ParameterInformation::OUTPUT_FILE:
        case ParameterInformation::OUTPUT_PREFIX:
        case ParameterInformation::FLAG:
          if (it->value.valueType() != ParamValue::STRING_VALUE)
          {
            writeLogWarn_("Warning: Wrong parameter type of '" + location + it.getName() + "' in '" + filename + "'. Type should be 'string'!");
          }
          break;

        case ParameterInformation::DOUBLE:
          if (it->value.valueType() != ParamValue::DOUBLE_VALUE)
          {
            writeLogWarn_("Warning: Wrong  parameter type of '" + location + it.getName() + "' in '" + filename + "'. Type should be 'double'!");
          }
          break;

        case ParameterInformation::INT:
          if (it->value.valueType() != ParamValue::INT_VALUE)
          {
            writeLogWarn_("Warning: Wrong parameter type of '" + location + it.getName() + "' in '" + filename + "'. Type should be 'int'!");
          }
          break;

        case ParameterInformation::STRINGLIST:
        case ParameterInformation::INPUT_FILE_LIST:
        case ParameterInformation::OUTPUT_FILE_LIST:
          if (it->value.valueType() != ParamValue::STRING_LIST)
          {
            writeLogWarn_("Warning: Wrong parameter type of '" + location + it.getName() + "' in '" + filename + "'. Type should be 'string list'!");
          }
          break;

        case ParameterInformation::INTLIST:
          if (it->value.valueType() != ParamValue::INT_LIST)
          {
            writeLogWarn_("Warning: Wrong parameter type of '" + location + it.getName() + "' in '" + filename + "'. Type should be 'int list'!");
          }
          break;

        case ParameterInformation::DOUBLELIST:
          if (it->value.valueType() != ParamValue::DOUBLE_LIST)
          {
            writeLogWarn_("Warning: Wrong parameter type of '" + location + it.getName() + "' in '" + filename + "'. Type should be 'double list'!");
          }
          break;

        default:
          break;
        }
      }
      catch (UnregisteredParameter&)
      {
        writeLogWarn_("Warning: Unknown parameter '" + location + it.getName() + "' in '" + filename + "'!");
      }
    }
  }

  void TOPPBase::checkIfIniParametersAreApplicable_(const Param& ini_params)
  {
    Param tool_params = ini_params.copy(getIniLocation_());
    if (tool_params.empty())
    {
      // the ini file does not contain a section for our tool -> warn the user
      writeLogWarn_(std::string("Warning: The provided INI file does not contain any parameters specific for this tool (expected in '") + getIniLocation_() +
                             "'). Please check your .ini file. The default parameters for this tool will be applied.");
    }
  }

  void TOPPBase::inputFileReadable_(const std::string& filename, const std::string& param_name) const
  {
    writeDebug_("Checking input file '" + filename + "'", 2);

    // prepare error message
    std::string message;
    if (param_name.empty())
      message = "Cannot read input file!\n";
    else
      message = "Cannot read input file given from parameter '-" + param_name + "'!\n";

    // check file existence
    if (!File::exists(filename))
    {
      OPENMS_LOG_ERROR << message;
      throw FileNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename);
    }
    if (!File::readable(filename))
    {
      OPENMS_LOG_ERROR << message;
      throw FileNotReadable(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename);
    }
    if (!File::isDirectory(filename) && File::empty(filename))
    {
      OPENMS_LOG_ERROR << message;
      throw FileEmpty(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename);
    }
  }

  void TOPPBase::outputFileWritable_(const std::string& filename, const std::string& param_name) const
  {
    writeDebug_("Checking output file '" + filename + "'", 2);

    // prepare error message
    std::string message;
    if (param_name.empty())
      message = "Cannot write output file!\n";
    else
      message = "Cannot write output file given from parameter '-" + param_name + "'!\n";

    if (!File::writable(filename))
    {
      OPENMS_LOG_ERROR << message;
      throw UnableToCreateFile(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename);
    }
  }


  bool TOPPBase::parseRange_(const std::string& text, double& low, double& high) const
  {
    // The documented range syntax is "[min]:[max]"; the ':' separator is mandatory.
    // Without it the input is malformed: since StringUtils::prefix/suffix(.,':') now
    // return the whole string when the delimiter is absent, a colon-less "400" would
    // otherwise be silently misread as the degenerate range 400:400. Fail loudly instead.
    if (text.find(':') == std::string::npos)
    {
      throw Exception::ConversionError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                       "Invalid range '" + text + "': expected format '[min]:[max]' (the ':' separator is missing)");
    }

    bool any_set = false;
    try
    {
      std::string tmp = StringUtils::prefix(text, ':');
      if (!tmp.empty())
      {
        low = StringUtils::toDouble(tmp);
        any_set = true;
      }

      tmp = StringUtils::suffix(text, ':');
      if (!tmp.empty())
      {
        high = StringUtils::toDouble(tmp);
        any_set = true;
      }
    }
    catch (Exception::ConversionError&)
    {
      throw Exception::ConversionError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                       "Could not convert string '" + text +
                                       "' to a range of floating point values");
    }
    return any_set;
  }

  bool TOPPBase::parseRange_(const std::string& text, Int& low, Int& high) const
  {
    // The documented range syntax is "[min]:[max]"; the ':' separator is mandatory.
    // Without it the input is malformed: since StringUtils::prefix/suffix(.,':') now
    // return the whole string when the delimiter is absent, a colon-less "400" would
    // otherwise be silently misread as the degenerate range 400:400. Fail loudly instead.
    if (text.find(':') == std::string::npos)
    {
      throw Exception::ConversionError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                       "Invalid range '" + text + "': expected format '[min]:[max]' (the ':' separator is missing)");
    }

    bool any_set = false;
    try
    {
      std::string tmp = StringUtils::prefix(text, ':');
      if (!tmp.empty())
      {
        low = StringUtils::toInt32(tmp);
        any_set = true;
      }

      tmp = StringUtils::suffix(text, ':');
      if (!tmp.empty())
      {
        high = StringUtils::toInt32(tmp);
        any_set = true;
      }
    }
    catch (Exception::ConversionError&)
    {
      throw Exception::ConversionError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                       "Could not convert string '" + text +
                                       "' to a range of integer values");
    }
    return any_set;
  }

  Param TOPPBase::getSubsectionDefaults_(const std::string& /*section*/) const
  {
    throw NotImplemented(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION);
  }

  Param TOPPBase::getDefaultParameters_() const
  {
    Param tmp;
    std::string loc = this->getToolPrefix();
    //parameters
    for (vector<ParameterInformation>::const_iterator it = parameters_.begin(); it != parameters_.end(); ++it)
    {
      if (std::unordered_set<std::string>{"ini", "-help", "-helphelp", "write_ini", "write_ctd", "write_cwl", "write_nested_cwl", "write_json", "write_nested_json"}.count(it->name) > 0) // do not store these params in ini file
      {
        continue;
      }
      std::string name = loc + it->name;
      std::vector<std::string> tags;
      if (it->advanced)
      {
        tags.emplace_back("advanced");
      }
      if (it->required)
      {
        tags.emplace_back("required");
      }

      if (it->type == ParameterInformation::INPUT_FILE || it->type == ParameterInformation::INPUT_FILE_LIST)
      {
        tags.emplace_back(TAG_INPUT_FILE);
      }

      if (it->type == ParameterInformation::INPUT_FILE && std::find(it->tags.begin(), it->tags.end(), "is_executable") != it->tags.end())
      {
        tags.emplace_back("is_executable");
      }

      if (it->type == ParameterInformation::OUTPUT_FILE || it->type == ParameterInformation::OUTPUT_FILE_LIST) { tags.emplace_back(TAG_OUTPUT_FILE); }
      if (it->type == ParameterInformation::OUTPUT_PREFIX) { tags.emplace_back(TAG_OUTPUT_PREFIX); }
      if (it->type == ParameterInformation::OUTPUT_DIR) { tags.emplace_back(TAG_OUTPUT_DIR); }

      switch (it->type)
      {
      case ParameterInformation::STRING:
        tmp.setValue(name, it->default_value.toString(), it->description, tags);
        if (!it->valid_strings.empty())
        {
          tmp.setValidStrings(name, ListUtils::create<std::string>(it->valid_strings));
        }
        break;

      case ParameterInformation::INPUT_FILE:
        tmp.setValue(name, it->default_value.toString(), it->description, tags);
        if (!it->valid_strings.empty())
        { // inputs advertise every extension they accept, so a '.fa' is offered alongside '.fasta'
          tmp.setValidStrings(name, expandFormatsForMetadata(it->valid_strings));
        }
        break;

      case ParameterInformation::OUTPUT_FILE:
      case ParameterInformation::OUTPUT_PREFIX:
      case ParameterInformation::OUTPUT_DIR:
        tmp.setValue(name, it->default_value.toString(), it->description, tags);
        if (!it->valid_strings.empty())
        { // outputs keep the canonical extension: it is what we write, and TOPPAS derives the
          // output suffix from a single-entry restriction
          tmp.setValidStrings(name, canonicalFormatsForMetadata(it->valid_strings));
        }
        break;

      case ParameterInformation::DOUBLE:
        tmp.setValue(name, it->default_value, it->description, tags);
        tmp.setMinFloat(name, it->min_float);
        tmp.setMaxFloat(name, it->max_float);
        break;

      case ParameterInformation::INT:
        tmp.setValue(name, (Int)it->default_value, it->description, tags);
        tmp.setMinInt(name, it->min_int);
        tmp.setMaxInt(name, it->max_int);
        break;

      case ParameterInformation::FLAG:
        tmp.setValue(name, "false", it->description, tags);
        tmp.setValidStrings(name, {"true","false"});
        break;

      case ParameterInformation::INPUT_FILE_LIST:
        tmp.setValue(name, it->default_value, it->description, tags);
        if (!it->valid_strings.empty())
        {
          tmp.setValidStrings(name, expandFormatsForMetadata(it->valid_strings));
        }
        break;

      case ParameterInformation::OUTPUT_FILE_LIST:
        tmp.setValue(name, it->default_value, it->description, tags);
        if (!it->valid_strings.empty())
        {
          tmp.setValidStrings(name, canonicalFormatsForMetadata(it->valid_strings));
        }
        break;

      case ParameterInformation::STRINGLIST:
        tmp.setValue(name, it->default_value, it->description, tags);
        if (!it->valid_strings.empty())
        {
          tmp.setValidStrings(name, ListUtils::create<std::string>(it->valid_strings));
        }
        break;

      case ParameterInformation::INTLIST:
        tmp.setValue(name, it->default_value, it->description, tags);
        if (it->min_int != -std::numeric_limits<Int>::max())
        {
          tmp.setMinInt(name, it->min_int);
        }
        if (it->max_int != std::numeric_limits<Int>::max())
        {
          tmp.setMaxInt(name, it->max_int);
        }
        break;

      case ParameterInformation::DOUBLELIST:
        tmp.setValue(name, it->default_value, it->description, tags);
        if (it->min_float != -std::numeric_limits<double>::max())
        {
          tmp.setMinFloat(name, it->min_float);
        }
        if (it->max_float != std::numeric_limits<double>::max())
        {
          tmp.setMaxFloat(name, it->max_float);
        }
        break;

      default:
        break;
      }
    }

    //subsections intrinsic to TOPP tool (i.e. a command line param with a ':')
    for (map<std::string, std::string>::const_iterator it = subsections_TOPP_.begin(); it != subsections_TOPP_.end(); ++it)
    {
      tmp.setSectionDescription(loc + it->first, it->second);
    }

    // set tool version
    tmp.setValue(tool_name_ + ":version", version_, "Version of the tool that generated this parameters file.", {"advanced"});

    // Descriptions
    tmp.setSectionDescription(tool_name_, tool_description_);
    tmp.setSectionDescription(tool_name_ + ":1", "Instance '1' section for '" + tool_name_ + "'");

    // add type (as default type is "", but .ini file should have it)
    if (param_cmdline_.exists("type"))
      tmp.setValue(loc + "type", param_cmdline_.getValue("type"));

    // Subsections
    Param sub_sections = getSubsectionDefaults_();
    if (!sub_sections.empty())
    {
      tmp.insert(loc, sub_sections);
    }

    // 2nd stage, use TOPP tool defaults from home (if existing)
    Param tool_user_defaults(getToolUserDefaults_(tool_name_));
    tmp.update(tool_user_defaults);

    // 3rd stage, use OpenMS.ini from library to override settings
    // -> currently disabled as we cannot write back those values to the params

    return tmp;
  }

  Param TOPPBase::getSubsectionDefaults_() const
  {
    Param tmp;

    // Subsections
    for (map<std::string, std::string>::const_iterator it = subsections_.begin(); it != subsections_.end(); ++it)
    {
      Param tmp2 = getSubsectionDefaults_(it->first);
      if (!tmp2.empty())
      {
        tmp.insert(it->first + ":", tmp2);
        tmp.setSectionDescription(it->first, it->second);
      }
    }

    return tmp;
  }

  Param TOPPBase::getToolUserDefaults_(const std::string& tool_name) const
  {
    Param p;
    std::string ini_name(SystemSettings::getUserDirectory() + "/" + tool_name + ".ini");
    if (File::readable(ini_name))
    {
      ParamXMLFile paramFile;
      paramFile.load(ini_name, p);
    }
    return p;
  }

  namespace
  {
    /// True if the valid strings are exactly "true" and "false" (either order), i.e. the option is a boolean
    /// given as a string. Mirrors Param::ParamEntry::isBool() for a registration's restrictions.
    bool isBoolRestriction_(const StringList& valid_strings)
    {
      return valid_strings.size() == 2 &&
             ((valid_strings[0] == "true" && valid_strings[1] == "false") ||
              (valid_strings[0] == "false" && valid_strings[1] == "true"));
    }
  }

  Param TOPPBase::parseCommandLine_(const int argc, const char** argv, const std::string& misc, const std::string& unknown)
  {
    // current state:
    // 'parameters_' contains all commandline params which were registered using 'registerOptionsAndFlags_()' + the common ones (-write_ini etc)
    // .. they are empty/default at this point
    // We now fetch the (so-far unknown) subsection parameters (since they can be addressed on command line as well)
    std::vector<ParameterInformation> param_defs = parameters_;
    try
    {
      // the parameters from the subsections (appended; on name collision they override, matching the previous map-build order)
      std::vector<ParameterInformation> subsection_param = paramToParameterInformation_(getSubsectionDefaults_());
      param_defs.insert(param_defs.end(), subsection_param.begin(), subsection_param.end());
    }
    catch (BaseException& e)
    { // this only happens if 'type' is not given or invalid (then we do not have subsection params) -- enough to issue a warning
      writeLogWarn_(std::string("Warning: Unable to fetch subsection parameters! Addressing subsection parameters will not work for this tool (did you forget to specify '-type'?)."));
      writeDebug_(std::string("Error occurred in line ") + e.getLine() + " of file " + e.getFile() + " (in function: " + e.getFunction() + ")!", 1);
    }

    Param cmd_params;

    // prepare map of parameters (addressable as "-name" on the command line):
    typedef map<std::string, vector<ParameterInformation>::const_iterator> ParamMap;
    ParamMap param_map;
    for (vector<ParameterInformation>::const_iterator it = param_defs.begin(); it != param_defs.end(); ++it)
    {
      param_map["-" + it->name] = it;
    }

    // list to store "misc"/"unknown" items:
    map<std::string, std::vector<std::string> > misc_unknown;

    list<std::string> queue; // queue for arguments
                        // we parse the arguments in reverse order, so that we have arguments already when we encounter the option that uses them!
    for (int i = argc - 1; i > 0; --i)
    {
      std::string arg = argv[i];
      // options start with "-" or "--" followed by a letter:
      bool is_option = (arg.size() >= 2) && (arg[0] == '-') && (isalpha(arg[1]) || ((arg[1] == '-') && (arg.size() >= 3) &&  isalpha(arg[2])));
      if (is_option) // process content of the queue
      {
        ParamMap::iterator pos = param_map.find(arg);
        if (pos != param_map.end()) // parameter is defined
        {
          ParamValue value;
          if (pos->second->type == ParameterInformation::FLAG) // flag
          {
            value = "true";
            if (!queue.empty())
            {
              // A flag may be followed by exactly one explicit boolean value: '-flag false' is the only way to
              // override a flag enabled in an INI file or by an earlier '-flag' (e.g. in appended workflow
              // arguments), see #10116. Anything else after a flag is a user error (see #5345).
              if (queue.size() == 1 && (queue.front() == "true" || queue.front() == "false"))
              {
                value = queue.front();
                queue.pop_front();
              }
              else
              {
                // Collect the trailing arguments for the error message
                std::string trailing_args;
                for (list<std::string>::const_iterator it = queue.begin(); it != queue.end(); ++it)
                {
                  if (it != queue.begin()) trailing_args += " ";
                  trailing_args += *it;
                }
                throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                  std::string("Command line error: Trailing arguments after flag '") + arg + "': " + trailing_args);
              }
            }
          }
          else // option with argument(s)
          {
            switch (pos->second->type)
            {
            case ParameterInformation::STRING:
            case ParameterInformation::INPUT_FILE:
            case ParameterInformation::OUTPUT_FILE:
            case ParameterInformation::OUTPUT_PREFIX:
            case ParameterInformation::OUTPUT_DIR:
              if (queue.empty())
              {
                // A boolean string option (restricted to 'true'/'false') given without a value means 'true',
                // like a flag (see #10116). Any other option keeps the empty string and is rejected later if
                // its restrictions do not allow it.
                if (pos->second->type == ParameterInformation::STRING && isBoolRestriction_(pos->second->valid_strings))
                  value = std::string("true");
                else
                  value = std::string();
              }
              else
                value = queue.front();
              break;

            case ParameterInformation::INT:
              if (!queue.empty())
                value = StringUtils::toInt32(queue.front());
              break;

            case ParameterInformation::DOUBLE:
              if (!queue.empty())
                value = StringUtils::toDouble(queue.front());
              break;

            case ParameterInformation::INPUT_FILE_LIST:
            case ParameterInformation::OUTPUT_FILE_LIST:
            case ParameterInformation::STRINGLIST:
            {
              vector<std::string> arg_list(queue.begin(), queue.end());
              value = arg_list;
              queue.clear();
              break;
            }

            case ParameterInformation::INTLIST:
            {
              IntList arg_list;
              for (list<std::string>::iterator it = queue.begin(); it != queue.end(); ++it)
              {
                arg_list.push_back(StringUtils::toInt32(*it));
              }
              value = arg_list;
              queue.clear();
              break;
            }

            case ParameterInformation::DOUBLELIST:
            {
              DoubleList arg_list;
              for (list<std::string>::iterator it = queue.begin(); it != queue.end(); ++it)
              {
                arg_list.push_back(StringUtils::toDouble(*it));
              }
              value = arg_list;
              queue.clear();
              break;
            }

            default:
              break;
            }
            if (!queue.empty())
              queue.pop_front(); // argument was already used
          }
          {
            std::ostringstream shown; // (a remote location without credentials, as in writeDebug_())
            shown << value;
            OPENMS_LOG_DEBUG << "Command line: setting parameter value: '" << pos->second->name << "' to '" << FileHandler::displayText(shown.str()) << "'" << std::endl;
          }

          // Check for duplicate parameters
          // Note: This is intentionally allowed to support nextflow workflows where ${ext.args}
          // can be appended to command lines to allow users to override default arguments.
          // Since we parse in reverse order, we only keep the first occurrence we encounter,
          // which is the LAST occurrence on the command line.
          if (cmd_params.exists(pos->second->name))
          {
            const ParamValue& existing_value = cmd_params.getValue(pos->second->name);
            writeLogWarn_(std::string("Warning: Duplicate parameter '") + arg + "' given. Using last occurrence with value '" + std::string(existing_value.toString()) + "' (ignoring '" + std::string(value.toString()) + "').");
          }
          else
          {
            cmd_params.setValue(pos->second->name, value);
          }
        }
        else // unknown argument -> append to "unknown" list
        {
          misc_unknown[unknown].push_back(arg);
        }
        // rest of the queue is just text -> insert into "misc" list:
        std::vector<std::string>& misc_list = misc_unknown[misc];
        misc_list.insert(misc_list.begin(), queue.begin(), queue.end());
        queue.clear();
      }
      else // more arguments
      {
        queue.push_front(arg); // order in the queue is not reversed!
      }
    }
    // remaining items in the queue are leading text arguments:
    std::vector<std::string>& misc_list = misc_unknown[misc];
    misc_list.insert(misc_list.begin(), queue.begin(), queue.end());

    // store "misc"/"unknown" items, if there were any:
    for (map<std::string, std::vector<std::string> >::iterator it = misc_unknown.begin();
         it != misc_unknown.end(); ++it)
    {
      if (it->second.empty())
        continue;

      if (!cmd_params.exists(it->first))
      {
        cmd_params.setValue(it->first, it->second);
      }
      else
      {
        std::vector<std::string> new_value = cmd_params.getValue(it->first);
        new_value.insert(new_value.end(), it->second.begin(), it->second.end());
        cmd_params.setValue(it->first, new_value);
      }
    }

    return cmd_params;
  }


  //---------------------------------------------------------------------------
  // (merged back from former TOPPBaseLogging translation unit)
  //---------------------------------------------------------------------------
  // separator line for a debug Param block (used by both the console and the log file)
  static const char* LOG_SEPARATOR = " - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - ";

  void TOPPBase::enableLogging_() const
  {
    if (log_->is_open() || !param_.exists("log")) return;

    std::string log_destination = param_.getValue("log").toString();
    if (log_destination.empty()) return;
    log_->open(to_path(log_destination), std::ofstream::out | std::ofstream::app);
    if (debug_level_ >= 1)
    {
      cout << "Writing to '" << log_destination << '\'' << "\n";
      *log_ << DateTime::now().get() << ' ' << getIniLocation_() << ": " << "Writing to '" << log_destination << '\'' << "\n";
    }
  }

  void TOPPBase::writeLogInfo_(const std::string& text) const
  {
    OPENMS_LOG_INFO << text << endl;
    enableLogging_();
    *log_ << DateTime::now().get() << ' ' << getIniLocation_() << ": " << text << endl;
  }

  void TOPPBase::writeLogWarn_(const std::string& text) const
  {
    OPENMS_LOG_WARN << text << endl;
    enableLogging_();
    *log_ << DateTime::now().get() << ' ' << getIniLocation_() << ": " << text << endl;
  }

  void TOPPBase::writeLogError_(const std::string& text) const
  {
    OPENMS_LOG_ERROR << text << endl;
    enableLogging_();
    *log_ << DateTime::now().get() << ' ' << getIniLocation_() << ": " << text << endl;
  }

  void TOPPBase::writeDebug_(const std::string& text, UInt min_level) const
  {
    if (debug_level_ >= (Int)min_level)
    {
      // the command line and option values can hold remote locations with credentials (tag 'remote')
      const std::string redacted = FileHandler::displayText(text);
      OPENMS_LOG_DEBUG << redacted << endl;
      enableLogging_();
      *log_ << DateTime::now().get() << ' ' << getIniLocation_() << ": " << redacted << endl;
    }
  }

  void TOPPBase::writeDebug_(const std::string& text, const Param& param, UInt min_level) const
  {
    if (debug_level_ >= (Int)min_level)
    {
      std::ostringstream values;
      values << param;
      const std::string redacted = FileHandler::displayText(values.str()); // see above
      OPENMS_LOG_DEBUG << LOG_SEPARATOR << '\n'
                << DateTime::now().get() << ' ' << getIniLocation_() << " " << text << '\n'
                << redacted
                << LOG_SEPARATOR << endl;
      enableLogging_();
      *log_ << LOG_SEPARATOR << '\n'
            << DateTime::now().get() << ' ' << getIniLocation_() << " " << text << '\n'
            << redacted
            << LOG_SEPARATOR << endl;
    }
  }


  //---------------------------------------------------------------------------
  // (merged back from former TOPPBaseWriters translation unit)
  //---------------------------------------------------------------------------


  std::optional<TOPPBase::ExitCodes> TOPPBase::handleWriteCommands_()
  {
      // Local helper: write a tool-description file (CTD/CWL/JSON) - one per registered tool type.
      // Kept local (not a TOPPBase member) since it is only ever used here. The generic lambda is
      // instantiated for each Param*File writer passed below.
      auto writeToolDescription = [this](auto& writer, const std::string& write_type, const std::string& fileExtension)
      {
        std::string out_dir_str = std::string(param_cmdline_.getValue(write_type).toString());
        if (out_dir_str.empty())
        {
          out_dir_str = from_path_generic(std::filesystem::current_path());
        }
        StringList type_list = ToolHandler::getTypes(tool_name_);
        if (type_list.empty())
          type_list.push_back(""); // no type for most tools

        for (Size i = 0; i < type_list.size(); ++i)
        {
          // check file is writable
          std::string write_file = out_dir_str + "/" + tool_name_ + type_list[i] + fileExtension.c_str();
          outputFileWritable_(write_file, write_type);

          // set type on command line, so that getDefaultParameters_() does not fail (as it calls getSubSectionDefaults() of tool)
          if (!type_list[i].empty())
            param_cmdline_.setValue("type", type_list[i]);
          Param default_params = getDefaultParameters_();

          // add type to ini file
          if (!type_list[i].empty())
            default_params.setValue(this->ini_location_ + "type", type_list[i]);

          // fill program category and docurl
          std::string docurl = getDocumentationURL();
          // Empty for a name the registry does not hold, which is only the case for something that
          // is not a TOPP tool and therefore passed toolhandler_test = false.
          std::string category = ToolHandler::getCategory(tool_name_);

          // collect citation information
          std::vector<std::string> citation_dois;
          citation_dois.reserve(citations_.size() + 1);
          citation_dois.push_back(cite_openms.doi);
          for (auto& citation : citations_)
          {
            citation_dois.push_back(citation.doi);
          }

          // fill tool information
          ToolInfo toolInfo{};
          toolInfo.version_     = version_;
          toolInfo.name_        = tool_name_;
          toolInfo.docurl_      = docurl;
          toolInfo.category_    = category;
          toolInfo.description_ = tool_description_;
          toolInfo.citations_   = citation_dois;

          // this will write the actual data to disk
          writer.store(write_file, default_params, toolInfo);
        }
      };

      // '-write_ini' given
      if (param_cmdline_.exists("write_ini"))
      {
        std::string write_ini_file = param_cmdline_.getValue("write_ini").toString();
        outputFileWritable_(write_ini_file, "write_ini");
        Param default_params = getDefaultParameters_();

        // check if augmentation with -ini param is needed
        ParamValue in_ini;
        if (param_cmdline_.exists("ini"))
        {
          in_ini = param_cmdline_.getValue("ini");
          Param ini_params;
          const std::string in_ini_path = in_ini.toString();
          if (FileHandler::getTypeByFileName(in_ini_path) == FileTypes::Type::JSON)
          {
            // The JSON file doesn't carry any information about the parameter tree structure.
            // We hand an additional parameter object with the default values, so we have information
            // about the tree when parsing the JSON file.
            ini_params = getDefaultParameters_();
            if (!ParamJSONFile::load(in_ini_path, ini_params))
            {
              return ILLEGAL_PARAMETERS;
            }
          } else {
            ParamXMLFile().load(in_ini_path, ini_params);
          }

          // check if ini parameters are applicable to this tool
          checkIfIniParametersAreApplicable_(ini_params);
          // update default params with outdated params given in -ini and be verbose
          default_params.update(ini_params, false);
        }
        ParamXMLFile paramFile{};
        paramFile.store(write_ini_file, default_params);
        return EXECUTION_OK;
      }

      // '-write_ctd' given
      if (param_cmdline_.exists("write_ctd"))
      {
        ParamCTDFile paramFile{};
        writeToolDescription(paramFile, "write_ctd", ".ctd");
        return EXECUTION_OK;
      }

      // CWL needs TDL, which is not part of a default build: report it instead of writing anything
      if ((param_cmdline_.exists("write_nested_cwl") || param_cmdline_.exists("write_cwl")) && !ParamCWLFile::isSupported())
      {
        writeLogError_("Error: Writing CWL files is not supported by this build of OpenMS. Rebuild OpenMS with -DENABLE_TDL=ON to enable '-write_cwl' and '-write_nested_cwl'.");
        return ILLEGAL_PARAMETERS;
      }

      // '-write_nested_cwl' given
      if (param_cmdline_.exists("write_nested_cwl"))
      {
        ParamCWLFile paramFile{};
        writeToolDescription(paramFile, "write_nested_cwl", ".cwl");
        return EXECUTION_OK;
      }

      // '-write_cwl' (flat) given
      if (param_cmdline_.exists("write_cwl"))
      {
        ParamCWLFile paramFile{};
        paramFile.flatHierarchy = true;
        writeToolDescription(paramFile, "write_cwl", ".cwl");
        return EXECUTION_OK;
      }

      // '-write_json' given
      if (param_cmdline_.exists("write_nested_json"))
      {
        ParamJSONFile paramFile{};
        writeToolDescription(paramFile, "write_nested_json", ".json");
        return EXECUTION_OK;
      }

      // '-write_flat_json' given
      if (param_cmdline_.exists("write_json"))
      {
        ParamJSONFile paramFile{};
        paramFile.flatHierarchy = true;
        writeToolDescription(paramFile, "write_json", ".json");
        return EXECUTION_OK;
      }

    return std::nullopt;
  }



} // namespace OpenMS
