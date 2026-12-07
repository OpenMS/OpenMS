
#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>
#include <string>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>

#include <OpenMS/FORMAT/HANDLERS/XMLHandler.h>
#include <OpenMS/FORMAT/HANDLERS/MzMLHandler.h>
#include <OpenMS/FORMAT/MzMLFile.h>
#include <OpenMS/FORMAT/XMLFile.h>

class StringManager_test : public OpenMS::Internal::StringManager
{
public:
  StringManager_test() = default;
  ~StringManager_test() = default;

  static void compress64(const char16_t* input_it, char* output_it)
  {
    StringManager::compress64_(input_it, output_it);
  }
};

using namespace OpenMS::Internal;





namespace
{
  struct CharacterSpy : OpenMS::Internal::XMLHandler
  {
    CharacterSpy() : XMLHandler("memory", "1.0") {}
    std::u16string text;
    void onCharacters(const char16_t* chars, OpenMS::Size length) override { text.append(chars, length); }
  };

  struct BufferReader : OpenMS::Internal::XMLFile
  {
    using XMLFile::parseBuffer_;
  };

  struct MzMLCharacterSpy : OpenMS::Internal::MzMLHandler
  {
    MzMLCharacterSpy(OpenMS::MSExperiment& experiment, const OpenMS::ProgressLogger& logger) :
      MzMLHandler(experiment, "memory", "1.1.0", logger) {}
    std::u16string text;
    void onStartElement(const char16_t*, const OpenMS::Internal::XMLAttributes&) override {}
    void onEndElement(const char16_t*) override {}
    void onCharacters(const char16_t* chars, OpenMS::Size length) override { text.append(chars, length); }
    void prepareBinary(bool fill)
    {
      options_.setFillData(fill);
      open_tags_.assign(1, "binary");
      bin_data_.clear();
      bin_data_.emplace_back();
    }
    void appendUTF16(const char16_t* chars, OpenMS::Size length) { MzMLHandler::onCharacters(chars, length); }
    const std::string& payload() const { return bin_data_.back().base64; }
  };
}

START_TEST(StringManager, "$Id$")


const char16_t russianHello[] = {
    0x041F, 0x0440, 0x0438, 0x0432, 0x0435, 0x0442, 0x043C,
    0x0438, 0x0440,0x0000 // "Привет мир" (Hello World in Russian)
};
size_t r_length = StringManager::strLength(russianHello);

const char16_t ascii[] = {
    0x0048,0x0065,0x006C,0x006C,0x006F,0x002C,0x0057,0x006F,
    0x0072,0x006C,0x0064,0x0021, 0x0000};
size_t a_length = StringManager::strLength(ascii);

const char16_t mixed[] = {
    0x0048, 0x0065,0x0432, 0x0435, 0x0442, 0x043C, 0x006F,
    0x0072,0x006C,0x0064, 0x0021, 0x0000 };
size_t m_length = StringManager::strLength(mixed);

const char16_t empty[] = {0};
size_t e_length = StringManager::strLength(empty);

const char16_t upperBoundary [] = {0x00FF,0x00FF,0x0000};
size_t u_length = StringManager::strLength(upperBoundary);

bool isAscii = false;

START_SECTION(isASCII(const char16_t * chars, const size_t length))
  isAscii = StringManager::isASCII(ascii,a_length);
  TEST_TRUE(isAscii)

  isAscii = StringManager::isASCII(russianHello,r_length);
  TEST_FALSE(isAscii)

  isAscii  = StringManager::isASCII(mixed,m_length);
  TEST_FALSE(isAscii)

  isAscii = StringManager::isASCII(empty,e_length);
  TEST_TRUE(isAscii)

  // U+00FF is Latin-1, not ASCII: it needs the UTF-8 transcoding path
  isAscii = StringManager::isASCII(upperBoundary,u_length);
  TEST_FALSE(isAscii)
END_SECTION

const char16_t eight_block_negative[] = {0x0148,0x0165,0x016C,0x016C,0x016F,0x012C,0x0157,0x016F};

const char16_t eight_block[] = {0x0048,0x0065,0x006C,0x006C,0x006F,0x002C,0x0057,0x006F};

const char16_t eight_block_mixed[] ={0x0042,0x0045,0x004C,0x0041,0x0142,0x0145,0x014C,0x0141};

const char16_t eight_block_kadabra[] = {
    0x004B, // K
    0x0041, // A
    0x0044, // D
    0x0041, // A
    0x0042, // B
    0x0052, // R
    0x0041, // A
    0x0021  // !
};

START_SECTION(compress64 (const char16_t* input_it, char* output_it))
    std::string o1_str(8,'\0');
    StringManager_test::compress64(eight_block,o1_str.data());
    std::string res1_str = "Hello,Wo";
    TEST_STRING_EQUAL(o1_str,res1_str);


    std::string o2_str(8,'\0');
    StringManager_test::compress64(eight_block_negative,o2_str.data());
    std::string res2_str = res1_str;
    TEST_STRING_EQUAL(o2_str, res2_str);


    std::string o3_str(8,'\0');
    StringManager_test::compress64(eight_block_mixed,o3_str.data());
    std::string res3_str = {0x42,0x45,0x4C,0x41,0x42,0x45,0x4C,0x41};
    TEST_STRING_EQUAL(o3_str, res3_str);

    std::string o4_str(12,'\0');
    o4_str [0]  ='A';
    o4_str [1]  ='B';
    o4_str [2]  ='R';
    o4_str [3]  ='A';

    StringManager_test::compress64(eight_block_kadabra,((o4_str.data())+4));
    std::string res4_str = "ABRAKADABRA!";
    TEST_STRING_EQUAL(o4_str, res4_str);

END_SECTION

//Tests Number of Chars not Dividable by 8
std::string o5_str;
std::string res5_str = "Hello,World!";

//Checks how the Function handles Data thats already stored in Output string
std::string o6_str = "Gruess Gott und ";
std::string res6_str = "Gruess Gott und Hello,World!";

std::string o7_str;
std::string res7_str;


START_SECTION(appendASCII(const char16_t * chars, const size_t length, String & result))

    StringManager::appendASCII(ascii,a_length,o5_str);
    TEST_STRING_EQUAL(o5_str, res5_str);

    StringManager::appendASCII(ascii,a_length,o6_str);
    TEST_STRING_EQUAL(o6_str, res6_str);

    StringManager::appendASCII(empty,e_length,o7_str);
    TEST_STRING_EQUAL(o7_str, res7_str);


END_SECTION
char16_t* nullPointer = nullptr;
START_SECTION(strLength(const char16_t* input_ptr))
    int o_length = StringManager::strLength(ascii);
    TEST_EQUAL(o_length, a_length);
    o_length = StringManager::strLength(empty);
    TEST_EQUAL(o_length, e_length);
    o_length = StringManager::strLength(upperBoundary);
    TEST_EQUAL(o_length, u_length);
    o_length = StringManager::strLength(nullPointer);
    TEST_EQUAL(o_length, 0);
END_SECTION

START_SECTION((UTF8 fast-path default preserves existing UTF16 virtual callbacks))
  CharacterSpy handler;
  TEST_FALSE(handler.tryOnCharactersUTF8("plain", 5))
  TEST_FALSE(handler.tryOnCharactersUTF8("β🧬", std::string("β🧬").size()))
  TEST_TRUE(handler.text.empty())
  BufferReader reader;
  reader.parseBuffer_("<root>β🧬 &amp;</root>", &handler);
  TEST_EQUAL(handler.text == u"β🧬 &", true)
END_SECTION

START_SECTION((MzML UTF8 opt-in preserves a derived handler UTF16 override))
  OpenMS::MSExperiment experiment;
  OpenMS::ProgressLogger logger;
  OpenMS::Internal::MzMLHandler exact(experiment, "memory", "1.1.0", logger);
  TEST_TRUE(exact.tryOnCharactersUTF8(nullptr, 0))
  TEST_TRUE(exact.tryOnCharactersUTF8("plain", 5))
  // Outside <binary>, onCharacters drops all text: it is consumed without conversion.
  TEST_TRUE(exact.tryOnCharactersUTF8("β🧬", std::string("β🧬").size()))
  MzMLCharacterSpy derived(experiment, logger);
  TEST_FALSE(derived.tryOnCharactersUTF8("plain", 5))
  TEST_FALSE(derived.tryOnCharactersUTF8("β🧬", std::string("β🧬").size()))
  BufferReader reader;
  reader.parseBuffer_("<root>plain β🧬</root>", &derived);
  TEST_EQUAL(derived.text == u"plain β🧬", true)
END_SECTION

START_SECTION((Metadata-only UTF16 callbacks do not retain discarded base64 payloads))
  OpenMS::MSExperiment experiment;
  OpenMS::ProgressLogger logger;
  MzMLCharacterSpy handler(experiment, logger);
  handler.prepareBinary(false);
  handler.appendUTF16(u"AAAAAAAAAAA=", 12);
  TEST_TRUE(handler.payload().empty())
  handler.prepareBinary(true);
  handler.appendUTF16(u"AAAAAAAAAAA=", 12);
  TEST_STRING_EQUAL(handler.payload(), "AAAAAAAAAAA=")
END_SECTION

START_SECTION((Skipping binary accumulation preserves mzML spectrum and chromatogram metadata))
  OpenMS::MSExperiment full, metadata;
  OpenMS::MzMLFile file;
  const std::string path = OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML");
  file.load(path, full);
  auto options = file.getOptions();
  options.setFillData(false);
  file.setOptions(options);
  file.load(path, metadata);
  TEST_EQUAL(full.size(), metadata.size())
  TEST_EQUAL(full.getChromatograms().size(), metadata.getChromatograms().size())
  for (OpenMS::Size i = 0; i < metadata.size(); ++i)
  {
    TEST_TRUE(metadata[i].empty())
    TEST_EQUAL(metadata[i].getRT(), full[i].getRT())
    TEST_EQUAL(metadata[i].getMSLevel(), full[i].getMSLevel())
    TEST_STRING_EQUAL(metadata[i].getNativeID(), full[i].getNativeID())
    TEST_EQUAL(metadata[i].getPrecursors() == full[i].getPrecursors(), true)
    TEST_EQUAL(metadata[i].getProducts() == full[i].getProducts(), true)
  }
  for (OpenMS::Size i = 0; i < metadata.getChromatograms().size(); ++i)
  {
    TEST_TRUE(metadata.getChromatograms()[i].empty())
    TEST_STRING_EQUAL(metadata.getChromatograms()[i].getNativeID(), full.getChromatograms()[i].getNativeID())
    TEST_EQUAL(metadata.getChromatograms()[i].getPrecursor() == full.getChromatograms()[i].getPrecursor(), true)
    TEST_EQUAL(metadata.getChromatograms()[i].getProduct() == full.getChromatograms()[i].getProduct(), true)
  }
END_SECTION

START_SECTION((static std::string writeXMLEscapeASCII(const std::string& to_escape)))
{
  auto utf8 = [](const char8_t* s) { return std::string(reinterpret_cast<const char*>(s)); };
  // ASCII: same as writeXMLEscape()
  TEST_STRING_EQUAL(XMLHandler::writeXMLEscapeASCII("a<b>&\"c'"), XMLHandler::writeXMLEscape("a<b>&\"c'"))
  // 2-, 3- and 4-byte sequences become decimal character references
  TEST_STRING_EQUAL(XMLHandler::writeXMLEscapeASCII(utf8(u8"\u00e4<\u8c31 \U0001F600")), "&#228;&lt;&#35889; &#128512;")
  // U+FFFD and U+10000 are valid XML characters
  TEST_STRING_EQUAL(XMLHandler::writeXMLEscapeASCII(utf8(u8"\uFFFD\U00010000")), "&#65533;&#65536;")
  // the noncharacters U+FFFE and U+FFFF are not allowed in XML => replacement character U+FFFD
  TEST_STRING_EQUAL(XMLHandler::writeXMLEscapeASCII("x\xEF\xBF\xBEy\xEF\xBF\xBFz"), "x&#65533;y&#65533;z")
  // malformed bytes are copied unchanged
  TEST_STRING_EQUAL(XMLHandler::writeXMLEscapeASCII("a\xFF" "b"), "a\xFF" "b")
}
END_SECTION

END_TEST




