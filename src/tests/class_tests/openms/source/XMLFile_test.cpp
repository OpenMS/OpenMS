// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Marc Sturm $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/DATASTRUCTURES/DataValue.h>
#include <OpenMS/test_config.h>

///////////////////////////

#include <OpenMS/FORMAT/XMLFile.h>
#include <OpenMS/FORMAT/HANDLERS/XMLHandler.h>
#include <OpenMS/SYSTEM/File.h>

#include <random>

#ifndef _WIN32
#include <csignal>
#include <sys/resource.h>
#endif

///////////////////////////

namespace
{
  // writes size bytes that hardly compress
  struct RandomTextHandler : public OpenMS::Internal::XMLHandler
  {
    explicit RandomTextHandler(OpenMS::Size size) : XMLHandler("", ""), size(size) {}
    void writeTo(std::ostream& os) override
    {
      std::mt19937 random(1);
      for (OpenMS::Size i = 0; i < size; ++i) os.put(static_cast<char>('!' + random() % 90));
    }
    OpenMS::Size size;
  };

  struct SavingXMLFile : public OpenMS::Internal::XMLFile
  {
    using XMLFile::save_;
  };
}

START_TEST(XMLFile, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

using namespace OpenMS;
using namespace OpenMS::Internal;
using namespace std;

XMLFile* ptr = nullptr;
XMLFile* nullPointer = nullptr;

START_SECTION(XMLFile())
	ptr = new XMLFile();
  TEST_NOT_EQUAL(ptr,nullPointer)
END_SECTION

START_SECTION(~XMLFile())
	delete ptr;
END_SECTION

START_SECTION(XMLFile(const std::string &schema_location, const std::string &version))
	NOT_TESTABLE
END_SECTION

START_SECTION(bool isValid(const std::string &filename,  std::ostream& os = std::cerr) )
	XMLFile f("","");
	TEST_EXCEPTION(Exception::NotImplemented, f.isValid("", std::cerr))
END_SECTION

START_SECTION(const std::string& getVersion() const)
	XMLFile f("","1.567");
	TEST_EQUAL( f.getVersion(),"1.567")
END_SECTION


START_SECTION(([EXTRA] std::string writeXMLEscape(const std::string& to_escape)))
  std::string s1("nothing_to_escape. Just a regular string...");
  std::string s2("This string contains an ampersand, &, which must be escaped.");
  std::string s3("This string also contains characters which is not allowed, and must be escaped; the characters are '>' and \"<\"");

  TEST_STRING_EQUAL(XMLHandler::writeXMLEscape(s1), "nothing_to_escape. Just a regular string...")
  TEST_STRING_EQUAL(XMLHandler::writeXMLEscape(s2), "This string contains an ampersand, &amp;, which must be escaped.")
  TEST_STRING_EQUAL(XMLHandler::writeXMLEscape(s3), "This string also contains characters which is not allowed, and must be escaped; the characters are &apos;&gt;&apos; and &quot;&lt;&quot;");
END_SECTION

START_SECTION(static DataValue fromXSDString(const std::string& type, const std::string& value))
{
  TEST_EQUAL((Int64)XMLHandler::fromXSDString("xsd:int", "2147483647"), 2147483647)
  TEST_EQUAL((Int64)XMLHandler::fromXSDString("xsd:long", "9223372036854775807"), 9223372036854775807)
  TEST_EQUAL((double)XMLHandler::fromXSDString("xsd:decimal", "123.45"), 123.45)
  TEST_EQUAL((Int64)XMLHandler::fromXSDString("xsd:unsignedLong", "9223372036854775807"), 9223372036854775807)

  // input exceeds valid range
  TEST_EXCEPTION(Exception::ConversionError, XMLHandler::fromXSDString("xsd:int", "2147483648"))           // +1 larger than 2^31-1
  TEST_EXCEPTION(Exception::ConversionError, XMLHandler::fromXSDString("xsd:long", "9223372036854775808")) // +1 larger than 2^63-1

  // things we SHOULD support, but don't, due to using a signed 64bit type in DataValue
  TEST_EXCEPTION(Exception::ConversionError, XMLHandler::fromXSDString("xsd:unsignedLong", "9223372036854775808")) // +1 larger than 2^63-1; 'xsd:unsignedLong' up to 2^64-1

  // things which are really hard to support (arbitrarily large numbers)
  TEST_EXCEPTION(Exception::ConversionError, XMLHandler::fromXSDString("xsd:integer", "9223372036854775808")) // +1 larger than 2^63-1; 'xsd:integer' can be any number... hard to support :)
  TEST_EXCEPTION(Exception::ConversionError,
                 XMLHandler::fromXSDString("xsd:negativeInteger", "-9223372036854775809")) // -1 smaller than 2^63; 'xsd:negativeInteger' can be any negative number... hard to support :)
}
END_SECTION

START_SECTION([EXTRA] save_ - a file that cannot be written completely is reported)
{
#ifndef _WIN32
  // a limit of the file size makes the writes fail like a full disk does
  rlimit old_limit;
  ABORT_IF(getrlimit(RLIMIT_FSIZE, &old_limit) != 0)
  rlimit limit = old_limit;
  limit.rlim_cur = 16384;
  const auto old_handler = std::signal(SIGXFSZ, SIG_IGN);
  for (const std::string suffix : {"", ".gz", ".bz2"})
  {
    // 24000 bytes fit into the buffers of the compressed formats: only writing these at the end fails
    for (const Size size : {200000, 24000})
    {
      std::string file;
      NEW_TMP_FILE_EXT(file, ".xml" + suffix)
      RandomTextHandler handler(size);
      bool reported = false;
      setrlimit(RLIMIT_FSIZE, &limit);
      try
      {
        SavingXMLFile().save_(file, &handler);
      }
      catch (const Exception::UnableToCreateFile&)
      {
        reported = true;
      }
      setrlimit(RLIMIT_FSIZE, &old_limit);
      STATUS(size << " bytes to *.xml" << suffix)
      TEST_TRUE(reported)
      std::remove(file.c_str()); // partial, not to be validated

      SavingXMLFile().save_(file, &handler); // without the limit
      TEST_TRUE(File::exists(file))
      std::remove(file.c_str());
    }
  }
  std::signal(SIGXFSZ, old_handler);
#else
  NOT_TESTABLE
#endif
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

END_TEST
