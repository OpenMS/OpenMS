// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Marc Sturm, Clemens Groepl, Stephan Aiche $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/TestFileValidation.h>
#include <OpenMS/test_config.h>

///////////////////////////
#include <OpenMS/APPLICATIONS/TOPPBase.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/CONCEPT/VersionInfo.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/DATASTRUCTURES/ListUtilsIO.h>
#include <OpenMS/FORMAT/ParamXMLFile.h>
#include <OpenMS/FORMAT/TextFile.h>
#include <OpenMS/KERNEL/ConsensusMap.h>
#include <OpenMS/KERNEL/FeatureMap.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/SYSTEM/File.h>
#include <OpenMS/SYSTEM/PathUtils.h>
#include <cstdlib>
#include <sstream>
#include <thread>
#include <utility>
#include <vector>

#ifdef OPENMS_WINDOWSPLATFORM
#  ifndef NOMINMAX
#    define NOMINMAX
#  endif
#  ifndef WIN32_LEAN_AND_MEAN
#    define WIN32_LEAN_AND_MEAN
#  endif
#  include <windows.h>
#endif
///////////////////////////

using namespace OpenMS;
using namespace std;

#ifdef OPENMS_WINDOWSPLATFORM
/// the ANSI code page of the system locale, e.g. 1252 (asked from Windows in another way than the code under test does)
static unsigned int systemAnsiCodePage()
{
  DWORD code_page = 0;
  GetLocaleInfoW(LOCALE_SYSTEM_DEFAULT, LOCALE_IDEFAULTANSICODEPAGE | LOCALE_RETURN_NUMBER,
                 reinterpret_cast<LPWSTR>(&code_page), sizeof(code_page) / sizeof(wchar_t));
  return code_page;
}

/// The build number of Windows, 0 if unknown. Asked from the kernel, since GetVersionEx() reports Windows 8 to a
/// program without a compatibility manifest.
static unsigned long windowsBuildNumber()
{
  using RtlGetVersionFunction = LONG(WINAPI*)(OSVERSIONINFOW*);
  const HMODULE ntdll = GetModuleHandleW(L"ntdll.dll");
  const FARPROC address = (ntdll != nullptr) ? GetProcAddress(ntdll, "RtlGetVersion") : nullptr;
  if (address == nullptr)
  {
    return 0;
  }
  OSVERSIONINFOW version{};
  version.dwOSVersionInfoSize = sizeof(version);
  return (reinterpret_cast<RtlGetVersionFunction>(address)(&version) == 0) ? version.dwBuildNumber : 0;
}
#endif

//test class with optional parameters
class TOPPBaseTest
  : public TOPPBase
{
  public:
    /// return value of main() for the command line given in the constructor
    ExitCodes exit_code;

    TOPPBaseTest()
      : TOPPBase("TOPPBaseTest", "A test class", {}, false)
    {
      char* var = (char*)("OPENMS_DISABLE_UPDATE_CHECK=ON");
#ifdef OPENMS_WINDOWSPLATFORM
      _putenv(var);
#else
      putenv(var);
#endif
      exit_code = main(0,nullptr);
    }

    TOPPBaseTest(int argc ,const char** argv)
      : TOPPBase("TOPPBaseTest", "A test class", {}, false)
    {
      char* var = (char*)("OPENMS_DISABLE_UPDATE_CHECK=ON");
#ifdef OPENMS_WINDOWSPLATFORM
      _putenv(var);
#else
      putenv(var);
#endif
      exit_code = main(argc,argv);
    }

    void registerOptionsAndFlags_() override
    {
      registerStringOption_("stringoption","<string>","string default","string description",false);
      registerIntOption_("intoption","<int>",4711,"int description",false);
      registerDoubleOption_("doubleoption","<double>",0.4711,"double description",false);
      registerIntList_("intlist","<intlist>",ListUtils::create<Int>("1,2,3,4"),"intlist description",false);
      registerDoubleList_("doublelist","<doublelist>", ListUtils::create<double>("0.4711,1.022,4.0"),"doubelist description",false);
      registerStringList_("stringlist","<stringlist>", ListUtils::create<std::string>("abc,def,ghi,jkl"),"stringlist description",false);
      registerFlag_("flag","flag description");

      //for testing write_ini parameter (and with it setDefaults)
      registerStringList_("stringlist2","<stringlist>", ListUtils::create<std::string>("hopla,dude"),"stringlist with restrictions",false);
      vector<std::string> rest;
      rest.push_back("hopla");
      rest.push_back("dude");
      setValidStrings_("stringlist2",rest);

      registerIntList_("intlist2","<int>",ListUtils::create<Int>("3,4,5"),"intlist with restrictions",false);
      setMinInt_("intlist2",2);
      setMaxInt_("intlist2",6);

      registerDoubleList_("doublelist2","<double>", ListUtils::create<double>("1.2,2.33"),"doublelist with restrictions",false);
      setMinFloat_("doublelist2",0.2);
      setMaxFloat_("doublelist2",5.4);
    }

    std::string getStringOption(const std::string& name) const
    {
      return getStringOption_(name);
    }

    double getDoubleOption(const std::string& name) const
    {
      return getDoubleOption_(name);
    }

    Int getIntOption(const std::string& name) const
    {
      return getIntOption_(name);
    }

    StringList getStringList(const std::string& name) const
    {
      return getStringList_(name);
    }

    IntList getIntList(const std::string& name) const
    {
      return getIntList_(name);
    }

    DoubleList getDoubleList(const std::string& name) const
    {
      return getDoubleList_(name);
    }

    Param const& getParam() const
    {
      return getParam_();
    }

    bool getFlag(const std::string& name) const
    {
      return getFlag_(name);
    }

    ExitCodes main_(int /*argc*/ , const char** /*argv*/) override
    {
      return EXECUTION_OK;
    }

    std::string const& getIniLocation() const
    {
      return getIniLocation_();
    }

    void inputFileReadable(const std::string& filename, const std::string& param_name) const
    {
      inputFileReadable_(filename, param_name);
    }

    void outputFileWritable(const std::string& filename, const std::string& param_name) const
    {
      outputFileWritable_(filename, param_name);
    }

    void addDataProcessing(PeakMap& map, DataProcessing::ProcessingAction action)
    {
    	DataProcessing dp = getProcessingInfo_(action);

      addDataProcessing_(map, dp);

      //additionally test FeatureMap and ConsensusMap
      FeatureMap f_map;
      addDataProcessing_(f_map, dp);

      ConsensusMap c_map;
      addDataProcessing_(c_map, dp);
    }

    bool parseRange(const std::string& text, double& low, double& high) const
    {
      return parseRange_(text, low, high);
    }

};

// Emit library debug messages independently of TOPPBase::writeDebug_'s level check.
class TOPPBaseDebugTest : public TOPPBase
{
public:
  TOPPBaseDebugTest(): TOPPBase("TOPPBaseDebugTest", "A test class for debug logging", {}, false)
  {
  }

  void registerOptionsAndFlags_() override
  {
  }

  ExitCodes main_(int, const char**) override
  {
    OPENMS_LOG_DEBUG << "main-thread debug marker" << std::endl;
    std::thread([] { OPENMS_LOG_DEBUG << "worker-thread debug marker" << std::endl; }).join();
    return EXECUTION_OK;
  }
};

// Test class for no-optional parameters
class TOPPBaseTestNOP
  : public TOPPBase
{
  public:
    TOPPBaseTestNOP()
      : TOPPBase("TOPPBaseTestNOP", "A test class with non-optional parameters", {}, false)
    {
      char* var = (char*)("OPENMS_DISABLE_UPDATE_CHECK=ON");
#ifdef OPENMS_WINDOWSPLATFORM
      _putenv(var);
#else
      putenv(var);
#endif
      main(0,nullptr);
    }

    TOPPBaseTestNOP(int argc , const char** argv)
      : TOPPBase("TOPPBaseTestNOP", "A test class with non-optional parameters", {}, false)
    {
      char* var = (char*)("OPENMS_DISABLE_UPDATE_CHECK=ON");
#ifdef OPENMS_WINDOWSPLATFORM
      _putenv(var);
#else
      putenv(var);
#endif
      main(argc,argv);
    }

    void registerOptionsAndFlags_() override
    {
      registerStringOption_("stringoption","<string>","","string description");
      registerIntOption_("intoption","<int>",0,"int description",false);
      registerDoubleOption_("doubleoption","<double>", -1.0,"double description", false);
      registerFlag_("flag","flag description");
      registerStringList_("stringlist","<stringlist>", ListUtils::create<std::string>(""),"stringlist description");
      registerIntList_("intlist","<intlist>",ListUtils::create<Int>(""),"intlist description");
      registerDoubleList_("doublelist","<doublelist>", ListUtils::create<double>(""),"doubelist description");
    }

    std::string getStringOption(const std::string& name) const
    {
      return getStringOption_(name);
    }

    double getDoubleOption(const std::string& name) const
    {
      return getDoubleOption_(name);
    }

    Int getIntOption(const std::string& name) const
    {
      return getIntOption_(name);
    }

    StringList getStringList(const std::string& name) const
    {
      return getStringList_(name);
    }
        IntList getIntList(const std::string& name) const
    {
      return getIntList_(name);
    }

    DoubleList getDoubleList(const std::string& name) const
    {
      return getDoubleList_(name);
    }

    ExitCodes main_(int /*argc*/ , const char** /*argv*/) override
    {
      return EXECUTION_OK;
    }
};

// Test class for the checks on output file names: outputs with and without a format restriction, and a list
class TOPPBaseTestOutputs
  : public TOPPBase
{
  public:
    TOPPBaseTestOutputs(int argc, const char** argv)
      : TOPPBase("TOPPBaseTestOutputs", "A test class with output file parameters", {}, false)
    {
      char* var = (char*)("OPENMS_DISABLE_UPDATE_CHECK=ON");
#ifdef OPENMS_WINDOWSPLATFORM
      _putenv(var);
#else
      putenv(var);
#endif
      main(argc, argv);
    }

    void registerOptionsAndFlags_() override
    {
      registerOutputFile_("out", "<file>", "", "output file with a format restriction", false);
      setValidFormats_("out", {"mzML", "idXML", "oswpq"});
      registerOutputFile_("out_any", "<file>", "", "output file without a format restriction", false);
      registerOutputFileList_("out_list", "<files>", StringList(), "output file list", false);
      setValidFormats_("out_list", {"featureXML", "consensusXML", "trafoXML"});
    }

    std::string getStringOption(const std::string& name) const
    {
      return getStringOption_(name);
    }

    StringList getStringList(const std::string& name) const
    {
      return getStringList_(name);
    }

    ExitCodes main_(int /*argc*/ , const char** /*argv*/) override
    {
      return EXECUTION_OK;
    }
};

// Test class for input files that may be remote locations (tag 'remote'), and one that may not
class TOPPBaseTestRemoteInputs
  : public TOPPBase
{
  public:
    TOPPBaseTestRemoteInputs(int argc, const char** argv)
      : TOPPBase("TOPPBaseTestRemoteInputs", "A test class with input file parameters", {}, false)
    {
      char* var = (char*)("OPENMS_DISABLE_UPDATE_CHECK=ON");
#ifdef OPENMS_WINDOWSPLATFORM
      _putenv(var);
#else
      putenv(var);
#endif
      main(argc, argv);
    }

    void registerOptionsAndFlags_() override
    {
      registerInputFileList_("in", "<files>", StringList(), "input files or remote locations", false, false, {"remote"});
      setValidFormats_("in", {"mzML"});
      registerInputFile_("in_single", "<file>", "", "input file or remote location", false, false, {"remote"});
      setValidFormats_("in_single", {"mzML"});
      registerInputFile_("in_local", "<file>", "", "input file", false);
      setValidFormats_("in_local", {"mzML"});
    }

    std::string getStringOption(const std::string& name) const
    {
      return getStringOption_(name);
    }

    StringList getStringList(const std::string& name) const
    {
      return getStringList_(name);
    }

    ExitCodes main_(int /*argc*/ , const char** /*argv*/) override
    {
      return EXECUTION_OK;
    }
};

// Test class for parameters derived from a Param object
class TOPPBaseTestParam: public TOPPBase
{
  public:
    TOPPBaseTestParam(const Param& param):
			TOPPBase("TOPPBaseTestParam", "A test class with parameters derived from Param", {}, false), test_param_(param)
    {
      static char* var = (char *)("OPENMS_DISABLE_UPDATE_CHECK=ON");
#ifdef OPENMS_WINDOWSPLATFORM
      _putenv(var);
#else
      putenv(var);
#endif
      main(0, nullptr);
    }

    void registerOptionsAndFlags_() override
    {
      registerFullParam_(test_param_);
    }

    ExitCodes main_(int /*argc*/ , const char** /*argv*/) override
    {
      return EXECUTION_OK;
    }

    const Param& getParam() const
    {
      return getParam_();
    }

  private:
    Param test_param_;
};

//test class with optional parameters
class TOPPBaseCmdParseTest
  : public TOPPBase
{

public:
  TOPPBaseCmdParseTest()
    : TOPPBase("TOPPBaseCmdParseTest", "A test class to test parts of the cmd parser functionality", {}, false)
  {}

  void registerOptionsAndFlags_() override
  {
  }

  ExitCodes run(int argc , const char** argv)
  {
    static char* var = (char *)("OPENMS_DISABLE_UPDATE_CHECK=ON");
#ifdef OPENMS_WINDOWSPLATFORM
      _putenv(var);
#else
      putenv(var);
#endif
    return main(argc, argv);
  }

  ExitCodes main_(int /*argc*/ , const char** /*argv*/) override
  {
    static char* var = (char *)("OPENMS_DISABLE_UPDATE_CHECK=ON");
#ifdef OPENMS_WINDOWSPLATFORM
      _putenv(var);
#else
      putenv(var);
#endif
    return EXECUTION_OK;
  }
};

//test class with boolean string options (restricted to true/false) next to a real flag
class TOPPBaseBoolOptionTest
  : public TOPPBase
{
public:
  TOPPBaseBoolOptionTest()
    : TOPPBase("TOPPBaseBoolOptionTest", "A test class for boolean string options", {}, false)
  {}
  void registerOptionsAndFlags_() override
  {
    registerStringOption_("boolopt", "<bool>", "false", "boolean string option", false);
    setValidStrings_("boolopt", {"true", "false"});
    registerStringOption_("boolopt_reversed", "<bool>", "true", "boolean string option with reversed restrictions", false);
    setValidStrings_("boolopt_reversed", {"false", "true"});
    registerStringOption_("tristate", "<mode>", "auto", "string option with a third allowed value", false);
    setValidStrings_("tristate", {"auto", "true", "false"});
    registerFlag_("flag", "flag description");
  }
  ExitCodes run(int argc, const char** argv)
  {
    static char* var = (char *)("OPENMS_DISABLE_UPDATE_CHECK=ON");
#ifdef OPENMS_WINDOWSPLATFORM
      _putenv(var);
#else
      putenv(var);
#endif
    return main(argc, argv);
  }
  std::string getStringOption(const std::string& name) const
  {
    return getStringOption_(name);
  }
  Param const& getParam() const
  {
    return getParam_();
  }
  ExitCodes main_(int /*argc*/, const char** /*argv*/) override
  {
    return EXECUTION_OK;
  }
};

//test class with optional parameters
class TOPPBaseCmdParseSubsectionsTest
: public TOPPBase
{

public:
  TOPPBaseCmdParseSubsectionsTest()
  : TOPPBase("TOPPBaseCmdParseSubsectionsTest", "A test class to test parts of the cmd parser functionality", {}, false)
  {}

  void registerOptionsAndFlags_() override
  {
    registerStringOption_("stringoption","<string>","","string description");
    registerSubsection_("algorithm", "Algorithm parameters section");
    registerSubsection_("other", "Other parameters section");
  }

  Param getSubsectionDefaults_(const std::string & section) const override
  {
    Param p;
    if (section == "algorithm")
    {
      p.setValue("param1", "param1_value", "param1_description");
      p.setValue("param2", "param2_value", "param2_description");
    }
    else // "other"
    {
      p.setValue("param3", "param3_value", "param3_description");
      p.setValue("param4", "param4_value", "param4_description");
      p.setValue("flagparam", "false", "this will be a flag");
      p.setValidStrings("flagparam", {"true","false"});
      p.setValue("nonflagparam", "true", "this will be a string param with true/false");
      p.setValidStrings("nonflagparam", {"true","false"});
    }
    return p;
  }

  ExitCodes run(int argc , const char** argv)
  {
    static char* var = (char *)("OPENMS_DISABLE_UPDATE_CHECK=ON");
#ifdef OPENMS_WINDOWSPLATFORM
      _putenv(var);
#else
      putenv(var);
#endif
    return main(argc, argv);
  }

  ExitCodes main_(int /*argc*/ , const char** /*argv*/) override
  {
    return EXECUTION_OK;
  }

  std::string getStringOption(std::string name)
  {
    return getStringOption_(name);
  }

  Param getParam()
  {
    return getParam_();
  }
};

/////////////////////////////////////////////////////////////

  START_TEST(TOPPBase, "$Id$");

/////////////////////////////////////////////////////////////

TOPPBaseTest* ptr = nullptr;
TOPPBaseTest* nullPointer = nullptr;
START_SECTION(TOPPBase(const std::string& name, const std::string& description, const std::vector<Citation>& citations = {}, bool toolhandler_test = true))
	ptr = new TOPPBaseTest();
	TEST_NOT_EQUAL(ptr, nullPointer)
END_SECTION

START_SECTION((virtual ~TOPPBase()))
	delete ptr;
END_SECTION

START_SECTION((ExitCodes main(int argc, const char**argv)))
	NOT_TESTABLE
	// is tested implicitly in all tests
END_SECTION

//parts to build command lines
const char* a1 ="TOPPBaseTest";
const char* a3 ="-ini";
const char* a5 ="-instance"; // removed option; must be rejected as unknown
const char* a6 ="6";
// needed to get the correct pathes
char* a7;
std::string temp_a7(OPENMS_GET_TEST_DATA_PATH("TOPPBase_toolcommon.ini"));
a7 = new char[temp_a7.size() + 1];
strcpy(a7, temp_a7.c_str());
//
char* a8;
std::string temp_a8(OPENMS_GET_TEST_DATA_PATH("TOPPBase_common.ini"));
a8 = new char[temp_a8.size() + 1];
strcpy(a8, temp_a8.c_str());
//
char* a4;
std::string temp_a4(OPENMS_GET_TEST_DATA_PATH("TOPPBase_toolcommon_only.ini"));
a4 = new char[temp_a4.size() + 1];
strcpy(a4, temp_a4.c_str());
//
const char* a9 ="5";
const char* a10 ="-stringoption";
const char* a11 ="-flag";
const char* a12 ="commandline";
const char* a13 ="4.5";
const char* a14 ="-intoption";
const char* a15 ="-doubleoption";
const char* a16 ="4711";
const char* a17 ="-stringlist";
const char* a18 ="-intlist";
const char* a19 ="-doublelist";
const char* a20 ="0.411";
const char* a21 = "-write_ini";
const char* test = "-test";

START_SECTION(([EXTRA]std::string const& getIniLocation_() const))
	//default
	TOPPBaseTest tmp;
	TEST_EQUAL(tmp.getIniLocation(),"TOPPBaseTest:1:")
	//the former '-instance' option is gone: the location is fixed and the option is rejected as unknown
	const char* instance_cl[3] = {a1, a5, a9}; //command line: "TOPPBaseTest -instance 5"
	TOPPBaseTest tmp2(3,instance_cl);
	TEST_EQUAL(tmp2.getIniLocation(),"TOPPBaseTest:1:")
	TEST_EQUAL(tmp2.exit_code, TOPPBase::ILLEGAL_PARAMETERS)
END_SECTION


START_SECTION(([EXTRA]std::string getStringOption_(const std::string& name) const))
	//default
	TOPPBaseTest tmp;
	TEST_EQUAL(tmp.getStringOption("stringoption"),"string default");
	//command line
	const char* string_cl[3] = {a1, a10, a12}; //command line: "TOPPBaseTest -stringoption commandline"
	TOPPBaseTest tmp2(3,string_cl);
	TEST_EQUAL(tmp2.getStringOption("stringoption"),"commandline");

	//command line (when there is a ini file value too)
	const char* both_cl[5] = {a1, a10, a12, a3, a7}; //command line: "TOPPBaseTest -stringoption commandline -ini data/TOPPBase_toolcommon.ini"
	TOPPBaseTest tmp3(5,both_cl);
	TEST_EQUAL(tmp3.exit_code, TOPPBase::EXECUTION_OK)
	TEST_EQUAL(tmp3.getStringOption("stringoption"), "commandline");

	//ini file: tool section ("TOPPBaseTest:1:") wins over both common sections
	const char* common_cl[3] = {a1, a3, a7}; //command line: "TOPPBaseTest -ini data/TOPPBase_toolcommon.ini"
	TOPPBaseTest tmp4(3,common_cl);
	TEST_EQUAL(tmp4.exit_code, TOPPBase::EXECUTION_OK)
	TEST_EQUAL(tmp4.getStringOption("stringoption"), "instance1");

	//ini file: tool common section ("common:TOPPBaseTest:") wins over the plain common section
	const char* common6_cl[3] = {a1, a3, a4}; //command line: "TOPPBaseTest -ini data/TOPPBase_toolcommon_only.ini"
	TOPPBaseTest tmp6(3,common6_cl);
	TEST_EQUAL(tmp6.exit_code, TOPPBase::EXECUTION_OK)
	TEST_EQUAL(tmp6.getStringOption("stringoption"), "toolcommon");

	//ini file: common section
	const char* common7_cl[3] = {a1, a3, a8}; //command line: "TOPPBaseTest -ini data/TOPPBase_common.ini"
	TOPPBaseTest tmp7(3,common7_cl);
	TEST_EQUAL(tmp7.exit_code, TOPPBase::EXECUTION_OK)
	TEST_EQUAL(tmp7.getStringOption("stringoption"), "common");

	TEST_EXCEPTION(Exception::WrongParameterType,tmp2.getStringOption("doubleoption"));
	TEST_EXCEPTION(Exception::UnregisteredParameter,tmp2.getStringOption("imleeewenit"));

	//missing required parameters
	const char* string_cl2[2] = {a1, a11}; // TOPPBaseTest -flag
	TOPPBaseTestNOP tmp8(2,string_cl2);
	TEST_EXCEPTION(Exception::RequiredParameterNotGiven,tmp8.getStringOption("stringoption"));

	//test option write_ini
	std::string filename;
	NEW_TMP_FILE(filename);
	const char* f_name = filename.c_str();
	const char* write_ini[3]={a1, a21, f_name};

	TOPPBaseTest tmp9(3, write_ini);
	Param p1, p2;
  ParamXMLFile paramFile;
	paramFile.load(filename, p1);
	//remove id pool (the path is dependent on the installation path)
	p1.remove("TOPPBaseTest:1:id_pool");

	//every parameter except for help, ini, write_ini and write_ctd/cwl/json
	//toolname : TOPPBaseTest
	p2.setValue("TOPPBaseTest:version",VersionInfo::getVersion());
	p2.setValue("TOPPBaseTest:1:stringoption","string default","string description");
	p2.setValue("TOPPBaseTest:1:intoption",4711,"int description");
	p2.setValue("TOPPBaseTest:1:doubleoption",0.4711,"double description");
	p2.setValue("TOPPBaseTest:1:intlist",ListUtils::create<Int>("1,2,3,4"),"intlist description");
	p2.setValue("TOPPBaseTest:1:doublelist", ListUtils::create<double>("0.4711,1.022,4.0"),"doubelist description");
	p2.setValue("TOPPBaseTest:1:stringlist", std::vector<std::string>{"abc","def","ghi","jkl"},"stringlist description");
	p2.setValue("TOPPBaseTest:1:flag","false","flag description");
  p2.setValue("TOPPBaseTest:1:log","","Name of log file (created only when specified)");
	p2.setValue("TOPPBaseTest:1:debug",0,"Sets the debug level");
	p2.setValue("TOPPBaseTest:1:threads",1, "Sets the number of threads allowed to be used by the TOPP tool (0 = all available cores)");
	p2.setValue("TOPPBaseTest:1:no_progress","false","Disables progress logging to command line");
	p2.setValue("TOPPBaseTest:1:force","false","Overwrite tool specific checks.");
	p2.setValue("TOPPBaseTest:1:test","false","Enables the test mode (needed for software testing only)");
	//with restriction
  p2.setValue("TOPPBaseTest:1:stringlist2", std::vector<std::string>{"hopla","dude"},"stringlist with restrictions");
	vector<std::string> rest = {"hopla","dude"};
	std::string stringlist2 = "TOPPBaseTest:1:stringlist2";
	p2.setValidStrings(stringlist2,rest);
	std::string intlist2 = "TOPPBaseTest:1:intlist2";
	std::string doublelist2 = "TOPPBaseTest:1:doublelist2";
	p2.setValue(intlist2,ListUtils::create<Int>("3,4,5"),"intlist with restriction");
	p2.setMinInt(intlist2,2);
	p2.setMaxInt(intlist2,6);
	p2.setValue(doublelist2, ListUtils::create<double>("1.2,2.33"),"doubelist with restrictions");
	p2.setMinFloat(doublelist2,0.2);
	p2.setMaxFloat(doublelist2,5.4);
	TEST_EQUAL(p1,p2)
	WHITELIST("version")
	TEST_FILE_SIMILAR(filename, OPENMS_GET_TEST_DATA_PATH("TOPPBase_test_write_ini_out.ini"))

  std::string filename2;
  NEW_TMP_FILE(filename2);
  const char* f_name2 = filename2.c_str();
  const char* b = "TOPPBaseCmdParseSubsectionsTest";
  const char* write_ini2[3]={b, a21, f_name2};
  TOPPBaseCmdParseSubsectionsTest tmp10{};
	tmp10.run(3, write_ini2);
  TEST_FILE_SIMILAR(filename2, OPENMS_GET_TEST_DATA_PATH("TOPPBase_test_write_ini_subsec_out.ini"))
END_SECTION

START_SECTION(([EXTRA]std::string getIntOption_(const std::string& name) const))
	//default
	TOPPBaseTest tmp;
	TEST_EQUAL(tmp.getIntOption("intoption"),4711);
	//command line
	const char* string_cl[3] = {a1, a14, a6}; //command line: "TOPPBaseTest -intoption 6"
	TOPPBaseTest tmp2(3,string_cl);
	TEST_EQUAL(tmp2.getIntOption("intoption"),6);

	TEST_EXCEPTION(Exception::WrongParameterType,tmp2.getIntOption("doubleoption"));
	TEST_EXCEPTION(Exception::UnregisteredParameter,tmp2.getIntOption("imleeewenit"));

	//missing required parameters
	//-> not testable, as ints cannot be made 'required' (no NAN supported)
END_SECTION

START_SECTION(([EXTRA]std::string getDoubleOption_(const std::string& name) const))
	//default
	TOPPBaseTest tmp;
	TEST_REAL_SIMILAR(tmp.getDoubleOption("doubleoption"),0.4711);
	//command line
	const char* string_cl[3] = {a1, a15, a13}; //command line: "TOPPBaseTest -doubleoption 4.5"
	TOPPBaseTest tmp2(3,string_cl);
	TEST_REAL_SIMILAR(tmp2.getDoubleOption("doubleoption"),4.5);

	TEST_EXCEPTION(Exception::WrongParameterType,tmp2.getDoubleOption("intoption"));
	TEST_EXCEPTION(Exception::UnregisteredParameter,tmp2.getDoubleOption("imleeewenit"));
END_SECTION

START_SECTION(([EXTRA] std::string getIntList_(const std::string& name) const))
	//default
	TOPPBaseTest tmp;
	TEST_EQUAL(tmp.getIntList("intlist") == ListUtils::create<Int>("1,2,3,4"), true)
	//command line
	const char* string_cl[5]={a1, a18, a6 ,a9 ,a16}; //commandline: "TOPPBaseTest -intlist 6 5 4711"
	TOPPBaseTest tmp2(5, string_cl);
	TEST_EQUAL(tmp2.getIntList("intlist") == ListUtils::create<Int>("6,5,4711"), true)

	const char* string_cl1[3]={a1, a18, a6}; //commandline: "TOPPBaseTest -intlist 6"
	TOPPBaseTest tmp3(3, string_cl1);
	TEST_EQUAL(tmp3.getIntList("intlist") == ListUtils::create<Int>("6"), true)

	TEST_EXCEPTION(Exception::WrongParameterType,tmp2.getIntList("intoption"));
	TEST_EXCEPTION(Exception::UnregisteredParameter,tmp2.getIntList("imleeewenit"));

	//missing required parameters
	const char* string_cl2[2] = {a1, a11};
	TOPPBaseTestNOP tmp4(2,string_cl2);
	TEST_EXCEPTION(Exception::RequiredParameterNotGiven,tmp4.getIntList("intlist"));
END_SECTION

START_SECTION(([EXTRA] std::string getDoubleList_(const std::string& name) const))
	//default
	TOPPBaseTest tmp;
	TEST_EQUAL(tmp.getDoubleList("doublelist") == ListUtils::create<double>("0.4711,1.022,4.0"), true)
	//command line
	const char* string_cl[3]={a1, a19, a20}; //commandline:"TOPPBaseTest -doublelist 0.411"
	TOPPBaseTest tmp2(3, string_cl);
	TEST_EQUAL(tmp2.getDoubleList("doublelist") == ListUtils::create<double>("0.411"), true)
	const char* a210 = "4.0";
	const char* string_cl2[5]={a1, a19, a20, a13, a210};//commandline :"TOPPBaseTest -doublelist 0.411 4.5 4.0
	TOPPBaseTest tmp3(5,string_cl2);
	TEST_EQUAL(tmp3.getDoubleList("doublelist") == ListUtils::create<double>("0.411,4.5,4.0"), true)

	const char* string_cl21[4]={a1,a19,a20,a13};//commandline :"TOPPBaseTest -doublelist 0.411 4.5
	TOPPBaseTest tmp31(4,string_cl21);
	TEST_EQUAL(tmp31.getDoubleList("doublelist") == ListUtils::create<double>("0.411,4.5"), true)

	TEST_EXCEPTION(Exception::WrongParameterType,tmp2.getDoubleList("intoption"));
	TEST_EXCEPTION(Exception::UnregisteredParameter,tmp2.getDoubleList("imleeewenit"));
	//missing required parameters
	const char* string_cl3[2] = {a1, a11};
	TOPPBaseTestNOP tmp4(2,string_cl3);
	TEST_EXCEPTION(Exception::RequiredParameterNotGiven,tmp4.getDoubleList("doublelist"));
END_SECTION

START_SECTION(([EXTRA] std::string getStringList_(const std::string& name) const))
	//default
	TOPPBaseTest tmp;
	TEST_EQUAL(tmp.getStringList("stringlist") == ListUtils::create<std::string>("abc,def,ghi,jkl"), true)
	//command line
	const char* string_cl[3]={a1,a17,a12};	//commandline: "TOPPBaseTest -stringlist conmandline"
	TOPPBaseTest tmp2(3, string_cl);
	TEST_EQUAL(tmp2.getStringList("stringlist") == ListUtils::create<std::string>("commandline"), true)

	const char* string_cl2[5]={a1,a17,a12,a7, a8};	//commandline: "TOPPBaseTest -stringlist conmandline data/TOPPBase_toolcommon.ini data/TOPPBase_common.ini"
	TOPPBaseTest tmp3(5, string_cl2);
	StringList tmp_stringlist;
	tmp_stringlist << "commandline";
	tmp_stringlist << OPENMS_GET_TEST_DATA_PATH("TOPPBase_toolcommon.ini");
	tmp_stringlist << OPENMS_GET_TEST_DATA_PATH("TOPPBase_common.ini");
	TEST_EQUAL(tmp3.getStringList("stringlist"),tmp_stringlist);

	TEST_EXCEPTION(Exception::WrongParameterType,tmp2.getStringList("intoption"));
	TEST_EXCEPTION(Exception::UnregisteredParameter,tmp2.getStringList("imleeewenit"));

	//missing required parameters
	const char* string_cl3[2] = {a1, a11};
	TOPPBaseTestNOP tmp4(2,string_cl3);
	TEST_EXCEPTION(Exception::RequiredParameterNotGiven,tmp4.getStringList("stringlist"));

END_SECTION

START_SECTION(([EXTRA]bool getFlag_(const std::string& name) const))
	//default
	TOPPBaseTest tmp;
	TEST_EQUAL(tmp.getFlag("flag"),false);
	//command line
	const char* flag_cl[2] = {a1, a11}; //command line: "TOPPBaseTest -flag"
	TOPPBaseTest tmp2(2,flag_cl);
	TEST_EQUAL(tmp2.getFlag("flag"),true);

	TEST_EXCEPTION(Exception::WrongParameterType,tmp2.getFlag("doubleoption"));
	TEST_EXCEPTION(Exception::UnregisteredParameter,tmp2.getFlag("imleeewenit"));
END_SECTION

START_SECTION(([EXTRA]void inputFileReadable_(const std::string& filename, const std::string& param_name) const))
	TOPPBaseTest tmp;
	TEST_EXCEPTION(Exception::FileNotFound, tmp.inputFileReadable("/this/file/does/not/exist.txt", "someparam"));
	TEST_EXCEPTION(Exception::FileEmpty, tmp.inputFileReadable(OPENMS_GET_TEST_DATA_PATH("TOPPBase_empty.txt"), "someparam"));
	tmp.inputFileReadable(OPENMS_GET_TEST_DATA_PATH("TOPPBase_common.ini"), "ini");
END_SECTION

START_SECTION(([EXTRA] input files with the tag 'remote' may be remote locations))
{
	// not looked for as files, and returned as given (with credentials and query)
	const char* remote_cl[6] = {"TOPPBaseTestRemoteInputs", "-in", "s3://key:secret@bucket/data/run1.mzML?region=eu-central-1",
	                            "https://example.org/data/run2.mzML.gz", "-in_single", "s3://bucket/run3.mzML"};
	TOPPBaseTestRemoteInputs remote(6, remote_cl);
	const StringList in = remote.getStringList("in");
	TEST_EQUAL(in.size(), 2)
	TEST_STRING_EQUAL(in[0], "s3://key:secret@bucket/data/run1.mzML?region=eu-central-1")
	TEST_STRING_EQUAL(in[1], "https://example.org/data/run2.mzML.gz")
	TEST_STRING_EQUAL(remote.getStringOption("in_single"), "s3://bucket/run3.mzML")

	// the format is that of the name, without the query
	const char* format_cl[5] = {"TOPPBaseTestRemoteInputs", "-in", "s3://bucket/run.mzXML?file=run.mzML", "-in_single", "https://example.org/run.featureXML"};
	TOPPBaseTestRemoteInputs format(5, format_cl);
	TEST_EXCEPTION(Exception::InvalidParameter, format.getStringList("in"))
	TEST_EXCEPTION(Exception::InvalidParameter, format.getStringOption("in_single"))

	// a local file is checked as before, and so is a remote location for a parameter without the tag
	const char* local_cl[7] = {"TOPPBaseTestRemoteInputs", "-in", "/this/file/does/not/exist.mzML", "-in_single", "/this/file/does/not/exist.mzML",
	                           "-in_local", "s3://bucket/run.mzML"};
	TOPPBaseTestRemoteInputs local(7, local_cl);
	TEST_EXCEPTION(Exception::FileNotFound, local.getStringList("in"))
	TEST_EXCEPTION(Exception::FileNotFound, local.getStringOption("in_single"))
	TEST_EXCEPTION(Exception::FileNotFound, local.getStringOption("in_local"))
}
END_SECTION

START_SECTION(([EXTRA] the debug output names remote inputs without credentials and query))
{
	// -debug echoes the command line and the option values (also into the -log file): a remote location (tag 'remote')
	// is shown without user info and query, which can hold credentials
	std::string log_file;
	NEW_TMP_FILE(log_file);
	const char* cl[10] = {"TOPPBaseTestRemoteInputs", "-in", "s3://key:secret@bucket/data/run1.mzML?region=eu-central-1",
	                      "-in_single", "https://example.org/run2.mzML?X-Amz-Signature=signature", "-debug", "2", "-log", log_file.c_str(), nullptr};
	TOPPBaseTestRemoteInputs remote(9, cl);
	TEST_STRING_EQUAL(remote.getStringList("in")[0], "s3://key:secret@bucket/data/run1.mzML?region=eu-central-1") // the readers get it as given
	TextFile tf(log_file);
	std::string content;
	for (TextFile::ConstIterator it = tf.begin(); it != tf.end(); ++it) { content += *it + "\n"; }
	TEST_TRUE(content.find("s3://bucket/data/run1.mzML") != std::string::npos)
	TEST_TRUE(content.find("https://example.org/run2.mzML") != std::string::npos)
	TEST_EQUAL(content.find("secret"), std::string::npos)
	TEST_EQUAL(content.find("signature"), std::string::npos)
}
END_SECTION

START_SECTION(([EXTRA]void outputFileWritable_(const std::string& filename, const std::string& param_name) const))
	TEST_EXCEPTION(Exception::UnableToCreateFile,TOPPBaseTest().outputFileWritable("/this/file/cannot/be/written/does_not_exists.txt","someparam"));

	std::string filename;
	NEW_TMP_FILE(filename);
	TOPPBaseTest().outputFileWritable(filename, "");
	//Actually writing something to the file is not necessary, but on Mac all tmp files are called 'source_<line>.tmp'.
	//So we have to make sure the file is empty. Otherwise the test might fail...
	TextFile dummy;
  dummy.addLine("");dummy.addLine("");dummy.addLine("");dummy.addLine("");dummy.addLine("");
	dummy.store(filename);
END_SECTION

START_SECTION(([EXTRA] output file names whose compression suffix the writer does not produce are refused))
{
  // only the suffixes matter here; the base name just has to be writable
  std::string base;
  NEW_TMP_FILE(base);
  const char* tool = "TOPPBaseTestOutputs";

  // XMLFile writes gzip and bzip2 (suffix in any letter case); an OSWPQ bundle is always a ZIP archive
  for (const std::string& name : {base + ".mzML.gz", base + ".mzML.bz2", base + ".mzML.GZ", base + ".mzML", base + ".oswpq.zip"})
  {
    const char* cl[3] = {tool, "-out", name.c_str()};
    TOPPBaseTestOutputs t(3, cl);
    TEST_STRING_EQUAL(t.getStringOption("out"), name)
  }

  // plain writers, ZIP for an XMLFile format, and anything but ZIP for an OSWPQ bundle
  for (const std::string& name : {base + ".idXML.gz", base + ".idXML.BZ2", base + ".idXML.zip", base + ".mzML.zip", base + ".oswpq.gz"})
  {
    const char* cl[3] = {tool, "-out", name.c_str()};
    TOPPBaseTestOutputs t(3, cl);
    TEST_EXCEPTION(Exception::InvalidParameter, t.getStringOption("out"))
  }

  // the message names the file, the parameter and what to do
  {
    const std::string name = base + ".idXML.gz";
    const char* cl[3] = {tool, "-out", name.c_str()};
    TOPPBaseTestOutputs t(3, cl);
    TEST_EXCEPTION_WITH_MESSAGE(Exception::InvalidParameter, t.getStringOption("out"),
      "Output file '" + name + "' (parameter '-out') ends in '.gz', but it would be written uncompressed. "
      "OpenMS cannot write idXML compressed: remove the '.gz' suffix, and compress the file afterwards if needed.")
  }
  {
    const std::string name = base + ".mzML.zip";
    const char* cl[3] = {tool, "-out", name.c_str()};
    TOPPBaseTestOutputs t(3, cl);
    TEST_EXCEPTION_WITH_MESSAGE(Exception::InvalidParameter, t.getStringOption("out"),
      "Output file '" + name + "' (parameter '-out') ends in '.zip', but it would be written uncompressed. "
      "OpenMS compresses mzML with gzip or bzip2 only: use '.gz' or '.bz2' instead.")
  }

  // without a format restriction, a known format is still checked; an unknown one is left to the tool
  {
    const std::string name = base + ".tsv.gz";
    const char* cl[3] = {tool, "-out_any", name.c_str()};
    TOPPBaseTestOutputs t(3, cl);
    TEST_EXCEPTION(Exception::InvalidParameter, t.getStringOption("out_any"))
  }
  {
    const std::string name = base + ".gz";
    const char* cl[3] = {tool, "-out_any", name.c_str()};
    TOPPBaseTestOutputs t(3, cl);
    TEST_STRING_EQUAL(t.getStringOption("out_any"), name)
  }

  // every entry of an output file list is checked
  {
    const std::string a = base + "_a.featureXML.gz", b = base + "_b.consensusXML.bz2";
    const char* cl[4] = {tool, "-out_list", a.c_str(), b.c_str()};
    TOPPBaseTestOutputs t(4, cl);
    TEST_EQUAL(t.getStringList("out_list").size(), 2)
  }
  {
    const std::string a = base + "_a.featureXML", b = base + "_b.trafoXML.bz2";
    const char* cl[4] = {tool, "-out_list", a.c_str(), b.c_str()};
    TOPPBaseTestOutputs t(4, cl);
    TEST_EXCEPTION(Exception::InvalidParameter, t.getStringList("out_list"))
  }
}
END_SECTION

START_SECTION(([EXTRA]void parseRange_(const std::string& text, double& low, double& high) const))
{
	TOPPBaseTest topp;
	double a = -1.0;
	double b = -1.0;

	std::string s = ":";
	bool result = topp.parseRange(s, a, b);
	TEST_REAL_SIMILAR(a, -1.0);
	TEST_REAL_SIMILAR(b, -1.0);
  TEST_EQUAL(result, false);

	s = "4.5:";
	result = topp.parseRange(s, a, b);
	TEST_REAL_SIMILAR(a, 4.5);
	TEST_REAL_SIMILAR(b, -1.0);
  TEST_EQUAL(result, true);

	s = ":5.5";
	result = topp.parseRange(s, a, b);
	TEST_REAL_SIMILAR(a, 4.5);
	TEST_REAL_SIMILAR(b, 5.5);
  TEST_EQUAL(result, true);

	s = "6.5:7.5";
	result = topp.parseRange(s, a, b);
	TEST_REAL_SIMILAR(a, 6.5);
	TEST_REAL_SIMILAR(b, 7.5);
  TEST_EQUAL(result, true);

  // a colon-less range string is malformed (documented format is "[min]:[max]") and must
  // fail loudly, not be silently interpreted as the degenerate range value:value
  s = "400";
  TEST_EXCEPTION(Exception::ConversionError, topp.parseRange(s, a, b));
}
END_SECTION

// NOTE: runExternalProcess_() moved to TOPPExternalToolBase; its test lives in
// TOPPExternalToolBase_test.cpp.

START_SECTION(([EXTRA] data processing methods))
	PeakMap exp;
	exp.resize(2);

	TOPPBaseTest topp;
	topp.addDataProcessing(exp, DataProcessing::ALIGNMENT);

	for (Size i=0; i<exp.size(); ++i)
	{
		TEST_EQUAL(exp[i].getDataProcessing().size(),1)
		TEST_EQUAL(exp[i].getDataProcessing()[0]->getSoftware().getName(),"TOPPBaseTest")
		TEST_NOT_EQUAL(exp[i].getDataProcessing()[0]->getSoftware().getVersion(),"1.1")
		TEST_EQUAL(exp[i].getDataProcessing()[0]->getCompletionTime().isValid(),true)
		TEST_EQUAL(exp[i].getDataProcessing()[0]->getProcessingActions().size(),1)
		TEST_EQUAL(*(exp[i].getDataProcessing()[0]->getProcessingActions().begin()),DataProcessing::ALIGNMENT)
	}
END_SECTION

START_SECTION(([EXTRA] const Param& getParam_()))
{
	Param test_param;
	test_param.setValue("param_int", 123, "param int description");
	test_param.setValue("param_double", -4.56, "param double description");
	test_param.setValue("param_string", "test", "param string description");
	test_param.setValue("param_stringlist", std::vector<std::string>{"this","is","a","test"}, "param stringlist description");
	test_param.setValue("param_intlist", ListUtils::create<Int>("7,-8,9"), "param intlist description");
	test_param.setValue("param_doublelist", ListUtils::create<double>("123,-4.56,0.789"), "param doublelist description");
	test_param.setValue("param_flag", "true", "param flag description");
	test_param.setValidStrings("param_flag", {"true","false"});

	TOPPBaseTestParam temp(test_param);
	Param result = temp.getParam(); // contains "test_param" + some default stuff
	for (Param::ParamIterator it = test_param.begin(); it != test_param.end(); ++it)
	{
		TEST_EQUAL(*it == result.getEntry(it.getName()), true);
	}
}
END_SECTION

START_SECTION((static void setMaxNumberOfThreads(int num_threads)))
{
  // this is a helper function that is only working if openmp is active
  // due to bugs in the different OpenMP implementations it is not realy
  // testable
  NOT_TESTABLE
}
END_SECTION

START_SECTION(([EXTRA] misc options on command line))
{
  // misc text option
  const char* string_cl[3] = {a1, a12, test}; //command line: "TOPPBaseTest commandline"
  TOPPBaseCmdParseTest tmp1;
  TOPPBase::ExitCodes ec1 = tmp1.run(3,string_cl);
  TEST_EQUAL(ec1, TOPPBase::ILLEGAL_PARAMETERS)

  // unknown option
  TOPPBaseCmdParseTest tmp2;
  const char* string_cl_2[4] = {a1, a10, a12, test}; //command line: "TOPPBaseTest -stringoption commandline"
  TOPPBase::ExitCodes ec2 = tmp1.run(4,string_cl_2);
  TEST_EQUAL(ec2, TOPPBase::ILLEGAL_PARAMETERS)
}
END_SECTION

const char* a22 = "-algorithm:param1";
const char* a23 = "-algorithm:param2";
const char* a24 = "-other:param3";
const char* a25 = "-other:param4";
const char* a26 = "val1";
const char* a27 = "val2";
const char* a28 = "val3";
const char* a29 = "val4";
std::string temp_a30(OPENMS_GET_TEST_DATA_PATH("TOPPBaseCmdParseSubsectionsTest.ini"));
const char* a30 = temp_a30.c_str();

START_SECTION(([EXTRA] test subsection parameters))
{
  const char* string_cl_1[4] = {a1, a10, a12, test}; //command line: "TOPPBaseTest -stringoption commandline"
  TOPPBaseCmdParseSubsectionsTest tmp1;
  TOPPBase::ExitCodes ec1 = tmp1.run(4, string_cl_1);
  TEST_EQUAL(ec1, TOPPBase::EXECUTION_OK)
  TEST_EQUAL(tmp1.getStringOption("stringoption"), "commandline");
  TEST_EQUAL(tmp1.getParam().getValue("algorithm:param1"), "param1_value");
  TEST_EQUAL(tmp1.getParam().getValue("algorithm:param2"), "param2_value");
  TEST_EQUAL(tmp1.getParam().getValue("other:param3"), "param3_value");
  TEST_EQUAL(tmp1.getParam().getValue("other:param4"), "param4_value");

  // overwrite from cmd
  const char* string_cl_2[12] = {a1, a10, a12, a22, a26, a23, a27, a24, a28, a25, a29, test}; //command line: "TOPPBaseTest -algorithm:param1 val1 -algorithm:param2 val2 -algorithm:param3 val3 -algorithm:param4 val4 -stringoption commandline"
  TOPPBaseCmdParseSubsectionsTest tmp2;
  TOPPBase::ExitCodes ec2 = tmp2.run(12, string_cl_2);
  TEST_EQUAL(ec2, TOPPBase::EXECUTION_OK)
  TEST_EQUAL(tmp2.getStringOption("stringoption"), "commandline");
  TEST_EQUAL(tmp2.getParam().getValue("algorithm:param1"), "val1");
  TEST_EQUAL(tmp2.getParam().getValue("algorithm:param2"), "val2");
  TEST_EQUAL(tmp2.getParam().getValue("other:param3"), "val3");
  TEST_EQUAL(tmp2.getParam().getValue("other:param4"), "val4");

  // overwrite ini values from cmd
  const char* string_cl_3[10] = {a1, a3, a30, a22, a26, a25, a29, a10, a12, test }; //command line: "TOPPBaseTest -ini TOPPBaseCmdParseSubsectionsTest.ini -algorithm:param1 val1 -algorithm:param4 val4"
  TOPPBaseCmdParseSubsectionsTest tmp3;
  TOPPBase::ExitCodes ec3 = tmp3.run(10, string_cl_3);
  TEST_EQUAL(ec3, TOPPBase::EXECUTION_OK)
  TEST_EQUAL(tmp3.getStringOption("stringoption"), "commandline");
  TEST_EQUAL(tmp3.getParam().getValue("algorithm:param1"), "val1");
  TEST_EQUAL(tmp3.getParam().getValue("algorithm:param2"), "param2_ini_value");
  TEST_EQUAL(tmp3.getParam().getValue("other:param3"), "param3_ini_value");
  TEST_EQUAL(tmp3.getParam().getValue("other:param4"), "val4");
}
END_SECTION

START_SECTION(([EXTRA] test duplicate parameters))
{
  // Test duplicate parameters - last value should win with warning
  const char* string_cl_dup[5] = {a1, a10, a12, a10, a16}; //command line: "TOPPBaseTest -stringoption commandline -stringoption 4711"
  TOPPBaseTest tmp_dup;
  TOPPBase::ExitCodes ec_dup = tmp_dup.main(5, string_cl_dup);
  TEST_EQUAL(ec_dup, TOPPBase::EXECUTION_OK)
  // Last value should be used
  TEST_EQUAL(tmp_dup.getStringOption("stringoption"), "4711");
  
  // Test duplicate int option
  const char* string_cl_dup2[5] = {a1, a14, a9, a14, a16}; //command line: "TOPPBaseTest -intoption 5 -intoption 4711"
  TOPPBaseTest tmp_dup2;
  TOPPBase::ExitCodes ec_dup2 = tmp_dup2.main(5, string_cl_dup2);
  TEST_EQUAL(ec_dup2, TOPPBase::EXECUTION_OK)
  // Last value should be used
  TEST_EQUAL(tmp_dup2.getIntOption("intoption"), 4711);
  
  // Test duplicate double option
  const char* string_cl_dup3[5] = {a1, a15, a20, a15, a13}; //command line: "TOPPBaseTest -doubleoption 0.411 -doubleoption 4.5"
  TOPPBaseTest tmp_dup3;
  TOPPBase::ExitCodes ec_dup3 = tmp_dup3.main(5, string_cl_dup3);
  TEST_EQUAL(ec_dup3, TOPPBase::EXECUTION_OK)
  // Last value should be used
  TEST_REAL_SIMILAR(tmp_dup3.getDoubleOption("doubleoption"), 4.5);
}
END_SECTION

START_SECTION(([EXTRA] test flag with trailing arguments))
{
  // Test flag with trailing argument - should cause error
  const char* string_cl_flag[4] = {a1, a11, a12, test}; //command line: "TOPPBaseTest -flag commandline -test"
  TOPPBaseTest tmp_flag;
  TOPPBase::ExitCodes ec_flag = tmp_flag.main(4, string_cl_flag);
  TEST_EQUAL(ec_flag, TOPPBase::ILLEGAL_PARAMETERS)

  // Test flag with multiple trailing arguments
  const char* string_cl_flag2[6] = {a1, a11, a12, a16, a13, test}; //command line: "TOPPBaseTest -flag commandline 4711 4.5 -test"
  TOPPBaseTest tmp_flag2;
  TOPPBase::ExitCodes ec_flag2 = tmp_flag2.main(6, string_cl_flag2);
  TEST_EQUAL(ec_flag2, TOPPBase::ILLEGAL_PARAMETERS)
}
END_SECTION

START_SECTION(([EXTRA] flags accept an explicit true/false value))
{
  std::string temp_flag_ini(OPENMS_GET_TEST_DATA_PATH("TOPPBase_flag_true.ini"));
  const char* flag_ini = temp_flag_ini.c_str();
  const char* val_true = "true";
  const char* val_false = "false";

  // -flag true
  const char* cl1[4] = {a1, a11, val_true, test}; //command line: "TOPPBaseTest -flag true -test"
  TOPPBaseTest t1;
  TEST_EQUAL(t1.main(4, cl1), TOPPBase::EXECUTION_OK)
  TEST_EQUAL(t1.getFlag("flag"), true)

  // -flag false
  const char* cl2[4] = {a1, a11, val_false, test}; //command line: "TOPPBaseTest -flag false -test"
  TOPPBaseTest t2;
  TEST_EQUAL(t2.main(4, cl2), TOPPBase::EXECUTION_OK)
  TEST_EQUAL(t2.getFlag("flag"), false)

  // duplicates: the last occurrence wins in both directions
  const char* cl3[5] = {a1, a11, val_false, a11, test}; //command line: "TOPPBaseTest -flag false -flag -test"
  TOPPBaseTest t3;
  TEST_EQUAL(t3.main(5, cl3), TOPPBase::EXECUTION_OK)
  TEST_EQUAL(t3.getFlag("flag"), true)
  const char* cl4[5] = {a1, a11, a11, val_false, test}; //command line: "TOPPBaseTest -flag -flag false -test"
  TOPPBaseTest t4;
  TEST_EQUAL(t4.main(5, cl4), TOPPBase::EXECUTION_OK)
  TEST_EQUAL(t4.getFlag("flag"), false)

  // a flag enabled in an INI file ...
  const char* cl5[4] = {a1, a3, flag_ini, test}; //command line: "TOPPBaseTest -ini TOPPBase_flag_true.ini -test"
  TOPPBaseTest t5;
  TEST_EQUAL(t5.main(4, cl5), TOPPBase::EXECUTION_OK)
  TEST_EQUAL(t5.getFlag("flag"), true)
  // ... is overridden by '-flag false' on the command line
  const char* cl6[6] = {a1, a3, flag_ini, a11, val_false, test}; //command line: "TOPPBaseTest -ini TOPPBase_flag_true.ini -flag false -test"
  TOPPBaseTest t6;
  TEST_EQUAL(t6.main(6, cl6), TOPPBase::EXECUTION_OK)
  TEST_EQUAL(t6.getFlag("flag"), false)

  // only the literal 'true'/'false' is accepted, and only a single token
  const char* val_upper = "TRUE";
  const char* cl7[4] = {a1, a11, val_upper, test}; //command line: "TOPPBaseTest -flag TRUE -test"
  TOPPBaseTest t7;
  TEST_EQUAL(t7.main(4, cl7), TOPPBase::ILLEGAL_PARAMETERS)
  const char* cl8[5] = {a1, a11, val_true, a12, test}; //command line: "TOPPBaseTest -flag true commandline -test"
  TOPPBaseTest t8;
  TEST_EQUAL(t8.main(5, cl8), TOPPBase::ILLEGAL_PARAMETERS)

  // a value meant for a different parameter is still caught (the mistake fixed in #9850, where a
  // '-Search:decoys auto' was copied from a tool that registers 'decoys' with a third allowed value)
  const char* val_auto = "auto";
  const char* cl9[4] = {a1, a11, val_auto, test}; //command line: "TOPPBaseTest -flag auto -test"
  TOPPBaseTest t9;
  TEST_EQUAL(t9.main(4, cl9), TOPPBase::ILLEGAL_PARAMETERS)

  // a negative number is not an option (no letter follows the '-'), so it reaches the flag as a
  // trailing argument; it must not be mistaken for an explicit boolean
  const char* val_negative = "-5.5";
  const char* cl10[4] = {a1, a11, val_negative, test}; //command line: "TOPPBaseTest -flag -5.5 -test"
  TOPPBaseTest t10;
  TEST_EQUAL(t10.main(4, cl10), TOPPBase::ILLEGAL_PARAMETERS)

  // two flags in a row: the value belongs to the flag it follows, the preceding one stays bare.
  // The two flags must end up with different values, otherwise the assertion would also hold for a
  // parser that wrongly gave the value to '-flag'.
  const char* no_progress = "-no_progress";
  const char* cl11[5] = {a1, a11, no_progress, val_false, test}; //command line: "TOPPBaseTest -flag -no_progress false -test"
  TOPPBaseTest t11;
  TEST_EQUAL(t11.main(5, cl11), TOPPBase::EXECUTION_OK)
  TEST_EQUAL(t11.getFlag("flag"), true)
  TEST_EQUAL(t11.getFlag("no_progress"), false)
}
END_SECTION

START_SECTION(([EXTRA] boolean string options may be given without a value))
{
  const char* tool = "TOPPBaseBoolOptionTest";
  const char* boolopt = "-boolopt";
  const char* boolopt_reversed = "-boolopt_reversed";
  const char* tristate = "-tristate";
  const char* val_false = "false";

  // not given: default
  const char* cl0[2] = {tool, test};
  TOPPBaseBoolOptionTest t0;
  TEST_EQUAL(t0.run(2, cl0), TOPPBase::EXECUTION_OK)
  TEST_EQUAL(t0.getStringOption("boolopt"), "false")

  // bare option means 'true'
  const char* cl1[3] = {tool, boolopt, test}; //command line: "TOPPBaseBoolOptionTest -boolopt -test"
  TOPPBaseBoolOptionTest t1;
  TEST_EQUAL(t1.run(3, cl1), TOPPBase::EXECUTION_OK)
  TEST_EQUAL(t1.getStringOption("boolopt"), "true")

  // ... also as the last argument
  const char* cl2[3] = {tool, test, boolopt}; //command line: "TOPPBaseBoolOptionTest -test -boolopt"
  TOPPBaseBoolOptionTest t2;
  TEST_EQUAL(t2.run(3, cl2), TOPPBase::EXECUTION_OK)
  TEST_EQUAL(t2.getStringOption("boolopt"), "true")

  // an explicit value still works
  const char* cl3[4] = {tool, boolopt, val_false, test}; //command line: "TOPPBaseBoolOptionTest -boolopt false -test"
  TOPPBaseBoolOptionTest t3;
  TEST_EQUAL(t3.run(4, cl3), TOPPBase::EXECUTION_OK)
  TEST_EQUAL(t3.getStringOption("boolopt"), "false")

  // reversed restriction order is boolean as well
  const char* cl4[4] = {tool, boolopt_reversed, val_false, test}; //command line: "TOPPBaseBoolOptionTest -boolopt_reversed false -test"
  TOPPBaseBoolOptionTest t4;
  TEST_EQUAL(t4.run(4, cl4), TOPPBase::EXECUTION_OK)
  TEST_EQUAL(t4.getStringOption("boolopt_reversed"), "false")
  const char* cl5[3] = {tool, boolopt_reversed, test}; //command line: "TOPPBaseBoolOptionTest -boolopt_reversed -test"
  TOPPBaseBoolOptionTest t5;
  TEST_EQUAL(t5.run(3, cl5), TOPPBase::EXECUTION_OK)
  TEST_EQUAL(t5.getStringOption("boolopt_reversed"), "true")

  // an option with a third allowed value is not boolean: the bare form is still rejected
  const char* cl6[3] = {tool, tristate, test}; //command line: "TOPPBaseBoolOptionTest -tristate -test"
  TOPPBaseBoolOptionTest t6;
  TEST_EQUAL(t6.run(3, cl6), TOPPBase::ILLEGAL_PARAMETERS)

  // an explicitly empty value is not the bare form and stays invalid
  const char* val_empty = "";
  const char* cl7[4] = {tool, boolopt, val_empty, test}; //command line: "TOPPBaseBoolOptionTest -boolopt '' -test"
  TOPPBaseBoolOptionTest t7;
  TEST_EQUAL(t7.run(4, cl7), TOPPBase::ILLEGAL_PARAMETERS)
}
END_SECTION

START_SECTION(([EXTRA] --help with an explicit false does not print the help))
{
  const char* tool = "TOPPBaseBoolOptionTest";
  const char* help = "--help";
  const char* val_false = "false";

  // '--help' stops before the parameters are evaluated
  const char* cl1[3] = {tool, help, test}; //command line: "TOPPBaseBoolOptionTest --help -test"
  TOPPBaseBoolOptionTest t1;
  TEST_EQUAL(t1.run(3, cl1), TOPPBase::EXECUTION_OK)
  TEST_EQUAL(t1.getParam().exists("boolopt"), false)

  // '--help false' runs the tool normally
  const char* cl2[4] = {tool, help, val_false, test}; //command line: "TOPPBaseBoolOptionTest --help false -test"
  TOPPBaseBoolOptionTest t2;
  TEST_EQUAL(t2.run(4, cl2), TOPPBase::EXECUTION_OK)
  TEST_EQUAL(t2.getParam().exists("boolopt"), true)
}
END_SECTION

START_SECTION(([EXTRA] -log writes a log file))
{
  // Characterize the '-log' behaviour (protects the TOPPLogger composition refactor):
  // running with '-log <file> -debug 1' must create a non-empty log file whose
  // lines carry the tool's ini-location prefix (written by writeDebug_/writeLog*_).
  std::string logfilename;
  NEW_TMP_FILE(logfilename);
  const char* lf = logfilename.c_str();
  const char* log_opt = "-log";
  const char* dbg_opt = "-debug";
  const char* dbg_val = "1";
  const char* log_cl[5] = {a1, log_opt, lf, dbg_opt, dbg_val}; // "TOPPBaseTest -log <file> -debug 1"
  TOPPBaseTest tmp_log(5, log_cl);

  TextFile tf(logfilename);
  std::string content;
  for (TextFile::ConstIterator it = tf.begin(); it != tf.end(); ++it) { content += *it + "\n"; }
  TEST_FALSE(content.empty())
  TEST_TRUE(content.find("TOPPBaseTest:1:") != std::string::npos)
}
END_SECTION

START_SECTION(([EXTRA] debug logging honors command line and INI settings))
{
  // Initialize this thread's debug logger before '-debug' is known, as the command line parser does.
  getGlobalLogDebug().remove(cout);
  getThreadLocalLogDebug().remove(cout);

  auto runAndCapture = [](int argc, const char** argv) {
    std::ostringstream captured;
    struct CoutGuard
    {
      std::streambuf* previous;
      ~CoutGuard()
      { cout.rdbuf(previous); }
    } guard {cout.rdbuf(captured.rdbuf())};
    TOPPBaseDebugTest tool;
    auto exit_code = tool.main(argc, argv);
    return std::make_pair(exit_code, captured.str());
  };

  const char* plain[] = {"TOPPBaseDebugTest", "-test"};
  auto disabled = runAndCapture(2, plain);
  TEST_EQUAL(disabled.first, TOPPBase::EXECUTION_OK)
  TEST_TRUE(disabled.second.find("debug marker") == std::string::npos)

  const char* debug[] = {"TOPPBaseDebugTest", "-debug", "10", "-test"};
  auto enabled = runAndCapture(4, debug);
  TEST_EQUAL(enabled.first, TOPPBase::EXECUTION_OK)
  TEST_TRUE(enabled.second.find("main-thread debug marker") != std::string::npos)
  TEST_TRUE(enabled.second.find("worker-thread debug marker") != std::string::npos)
  TEST_TRUE(enabled.second.find("Debug level: 10") != std::string::npos)

  // A second tool in the same process must not inherit the first tool's console debug output,
  // including the parser's debug messages that precede the '-debug' evaluation.
  disabled = runAndCapture(2, plain);
  TEST_EQUAL(disabled.first, TOPPBase::EXECUTION_OK)
  TEST_TRUE(disabled.second.find("debug marker") == std::string::npos)
  TEST_TRUE(disabled.second.find("Command line: setting parameter value") == std::string::npos)

  std::string ini_filename;
  NEW_TMP_FILE(ini_filename)
  Param ini;
  ini.setValue("TOPPBaseDebugTest:1:debug", 10);
  ParamXMLFile().store(ini_filename, ini);
  const char* from_ini[] = {"TOPPBaseDebugTest", "-ini", ini_filename.c_str(), "-test"};
  enabled = runAndCapture(4, from_ini);
  TEST_EQUAL(enabled.first, TOPPBase::EXECUTION_OK)
  TEST_TRUE(enabled.second.find("Debug level (after ini file): 10") != std::string::npos)
  TEST_TRUE(enabled.second.find("main-thread debug marker") != std::string::npos)
  TEST_TRUE(enabled.second.find("worker-thread debug marker") != std::string::npos)

  // Explicit command-line values take precedence over the INI's debug level.
  const char* override_ini[] = {"TOPPBaseDebugTest", "-ini", ini_filename.c_str(), "-debug", "0", "-test"};
  disabled = runAndCapture(6, override_ini);
  TEST_EQUAL(disabled.first, TOPPBase::EXECUTION_OK)
  TEST_TRUE(disabled.second.find("debug marker") == std::string::npos)
}
END_SECTION

START_SECTION(([EXTRA] file names in the code page of the system, with the UTF-8 application manifest))
{
  // On Windows, this test is built with the UTF-8 application manifest of the TOPP tools (it links OpenMS_CLI):
  // UTF-8 is the code page of the process, but not the one in which other programs read file names, or in
  // which a text file with file names was saved.
#ifdef OPENMS_WINDOWSPLATFORM
  // The manifest is in effect (it is embedded and Windows accepts it), which the tests of the tools cannot tell:
  // they also pass if the command line is converted. Windows before 10 version 1903 (build 18362) ignores it.
  if (windowsBuildNumber() >= 18362)
  {
    TEST_EQUAL(GetACP(), CP_UTF8)
  }
#endif
  // "Mueller_aou" with umlauts:
  const std::string latin = "TOPPBase_test_M\xC3\xBCller_\xC3\xA4\xC3\xB6\xC3\xBC.txt"; // UTF-8
  const std::string latin_external = PathUtils::forExternalProgram(latin);
  TEST_EQUAL(to_path(latin_external) == to_path(latin), true) // both name the same file
#ifdef OPENMS_WINDOWSPLATFORM
  if (systemAnsiCodePage() == 1252) // Western European, e.g. on the CI machines
  {
    const std::string latin_1252 = "TOPPBase_test_M\xFCller_\xE4\xF6\xFC.txt";
    TEST_STRING_EQUAL(latin_external, latin_1252)
    TEST_EQUAL(to_path(latin_1252) == to_path(latin), true)
  }
#else
  TEST_STRING_EQUAL(latin_external, latin)
#endif
  // bytes that are a file name in no encoding: no exception
  TEST_EQUAL(File::exists("TOPPBase_test_\xFF\xFE\x81.txt"), false)
}
END_SECTION

START_SECTION(([EXTRA] Citation::toString()))
{
  Citation c = {"Surname I", "A title", "Journal. 2024; 1:2-3", "10.1000/xyz"};
  TEST_EQUAL(c.toString(), "Surname I. A title. Journal. 2024; 1:2-3. doi:10.1000/xyz.")
}
END_SECTION

delete [] a7;
delete [] a8;

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
/// check the temporary files written above against their XML schema (types without a validator are skipped)
VALIDATE_TMP_FILES

END_TEST



