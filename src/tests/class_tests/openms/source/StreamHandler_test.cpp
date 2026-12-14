// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg$
// $Authors: Stephan Aiche$
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/DATASTRUCTURES/TypeAliases.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/test_config.h>

///////////////////////////
#include <OpenMS/CONCEPT/StreamHandler.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/SYSTEM/TempFiles.h>
///////////////////////////

#include <filesystem>
#include <sstream>

using namespace OpenMS;
using namespace std;

START_TEST(StreamHandler, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

StreamHandler* ptr = nullptr;
StreamHandler* nullPointer = nullptr;
START_SECTION(StreamHandler())
{
	ptr = new StreamHandler();
	TEST_NOT_EQUAL(ptr, nullPointer)
}
END_SECTION

START_SECTION(~StreamHandler())
{
	delete ptr;
}
END_SECTION

// main instance for the test
StreamHandler handler;

START_SECTION((Int registerStream(StreamType const type, const std::string &stream_name)))
{
  std::string filename;
  NEW_TMP_FILE(filename)

  handler.registerStream(StreamHandler::FILE, filename);

  handler.getStream(StreamHandler::FILE, filename) << "This is a test!" << endl;

  ostream & s = handler.getStream(StreamHandler::FILE, filename);

  s << "And another test!" << endl;

  TEST_FILE_EQUAL(filename.c_str(), OPENMS_GET_TEST_DATA_PATH("StreamHandler_test.txt"))

  // if you try to register a stream with the same name, but a different type
  // an Exception should be thrown
  TEST_EXCEPTION_WITH_MESSAGE(Exception::IllegalArgument, handler.registerStream(StreamHandler::STRING, filename), "This stream was already registered with a different type.")

  // a file that cannot be opened is reported and not registered (#11154)
  const std::string unwritable = "/nonexistent_dir_openms_test/sub/StreamHandler_test.log";
  TEST_EQUAL(handler.registerStream(StreamHandler::FILE, unwritable), 0)
  TEST_EQUAL(handler.hasStream(StreamHandler::FILE, unwritable), false)
}
END_SECTION

START_SECTION((void unregisterStream(StreamType const type, const std::string &stream_name)))
{
  std::string filename;
  NEW_TMP_FILE(filename)

  // this one was registered twice
  handler.registerStream(StreamHandler::FILE, filename);
  handler.registerStream(StreamHandler::FILE, filename);

  // one unregister .. it should still be available
  handler.unregisterStream(StreamHandler::FILE, filename);

  handler.getStream(StreamHandler::FILE, filename);

  // now it should be gone
  handler.unregisterStream(StreamHandler::FILE, filename);

  TEST_EXCEPTION(Exception::ElementNotFound, handler.unregisterStream(StreamHandler::FILE, filename))
}
END_SECTION

START_SECTION((ostream& getStream(StreamType const type, const std::string &stream_name)))
{
  std::string file2;
  NEW_TMP_FILE(file2);

  handler.registerStream(StreamHandler::FILE, file2);
  handler.getStream(StreamHandler::FILE, file2) << "This is a test!" << endl;

  ostream & file_stream = handler.getStream(StreamHandler::FILE, file2);
  file_stream << "And another test!" << endl;

  TEST_FILE_EQUAL(file2.c_str(), OPENMS_GET_TEST_DATA_PATH("StreamHandler_test.txt"))

  // now we test this with stringstreams
  handler.registerStream(StreamHandler::STRING, "getStream_testing_stream");
  handler.getStream(StreamHandler::STRING, "getStream_testing_stream") << "This is a test!" << endl;

  ostream & string_stream = handler.getStream(StreamHandler::STRING, "getStream_testing_stream");
  string_stream << "And another test!" << endl;

  ostringstream & ostr = static_cast<ostringstream&>(handler.getStream(StreamHandler::STRING, "getStream_testing_stream"));
  std::string output(ostr.str());
  StringList results;
  StringUtils::trim(output); StringUtils::split(output, '\n', results);

  TEST_EQUAL(results.size(), 2)
  TEST_EQUAL(results[0], "This is a test!")
  TEST_EQUAL(results[1], "And another test!")
}
END_SECTION

START_SECTION((bool hasStream(const StreamType type, const std::string &stream_name)))
{
  handler.registerStream(StreamHandler::STRING, "this_is_a_test_stream");

  TEST_EQUAL(handler.hasStream(StreamHandler::STRING, "this_is_a_test_stream"), true)
  TEST_EQUAL(handler.hasStream(StreamHandler::FILE, "this_is_a_test_stream"), false)
  TEST_EQUAL(handler.hasStream(StreamHandler::STRING, "this_is_not_the_same_stream"), false)
}
END_SECTION

START_SECTION(([EXTRA] a stream is removed from the global log streams before it is deleted))
{
  std::ostream* deleted = nullptr;
  {
    StreamHandler local_handler;
    local_handler.registerStream(StreamHandler::STRING, "attached_to_the_debug_log");
    std::ostream& attached = local_handler.getStream(StreamHandler::STRING, "attached_to_the_debug_log");
    getGlobalLogDebug().insert(attached);
    OPENMS_LOG_DEBUG_NOFILE << "while attached" << std::endl;
    TEST_TRUE(static_cast<std::ostringstream&>(attached).str().find("while attached") != std::string::npos)
    deleted = &attached;
  } // deletes the stream
  TEST_FALSE(getGlobalLogDebug().hasStream(*deleted)) // compares addresses only
  OPENMS_LOG_DEBUG_NOFILE << "after the handler" << std::endl; // wrote to the deleted stream before
}
END_SECTION

#ifndef OPENMS_WINDOWSPLATFORM // Windows cannot remove the current working directory
START_SECTION(([EXTRA] a stream that cannot be created leaves the registry unchanged))
{
  namespace fs = std::filesystem;
  TempDir tmp; // unique directory, removed at the end of the section
  struct RestoreCwd // restores the working directory before TempDir is removed, also if a check throws
  {
    fs::path cwd = fs::current_path();
    ~RestoreCwd() { std::error_code ec; fs::current_path(cwd, ec); }
  } restore_cwd;
  const fs::path removed_dir = fs::path(tmp.getPath()) / "removed_cwd";
  const std::string name = "StreamHandler_test_relative.log"; // resolving a relative path needs the working directory

  StreamHandler local_handler;
  fs::create_directory(removed_dir);
  fs::current_path(removed_dir);
  fs::remove(removed_dir);
  bool threw = false;
  try
  {
    local_handler.registerStream(StreamHandler::FILE, name); // File::absolutePath() throws where getcwd() fails
  }
  catch (const std::exception&)
  {
    threw = true;
  }
  fs::current_path(tmp.getPath());
  if (!threw) // the platform resolved the path anyway
  {
    local_handler.unregisterStream(StreamHandler::FILE, name);
  }
  TEST_FALSE(local_handler.hasStream(StreamHandler::FILE, name))

  // registering the same name again works (the file is created inside tmp)
  TEST_EQUAL(local_handler.registerStream(StreamHandler::FILE, name), 1)
  TEST_TRUE(local_handler.hasStream(StreamHandler::FILE, name))
  local_handler.unregisterStream(StreamHandler::FILE, name);
}
END_SECTION
#endif

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
END_TEST
