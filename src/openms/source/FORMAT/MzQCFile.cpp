// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Axel Walter $
// $Authors: Axel Walter $
// --------------------------------------------------------------------------

#include <OpenMS/FORMAT/MzQCFile.h>
#include <OpenMS/FORMAT/ControlledVocabulary.h>
#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/METADATA/PeptideIdentificationList.h>
#include <OpenMS/METADATA/ProteinIdentification.h>
#include <OpenMS/KERNEL/FeatureMap.h>
#include <OpenMS/SYSTEM/File.h>
#include <OpenMS/DATASTRUCTURES/DateTime.h>
#include <OpenMS/CONCEPT/VersionInfo.h>
#include <OpenMS/QC/TIC.h>
#include <OpenMS/QC/SpectrumCount.h>
#include <OpenMS/QC/FeatureSummary.h>
#include <OpenMS/QC/IdentificationSummary.h>
#include <OpenMS/SYSTEM/PathUtils.h>
#include <nlohmann/json.hpp>
#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <initializer_list>
#include <limits>
#include <map>
#include <sstream>
#include <string_view>
#include <unordered_map>
#include <unordered_set>

using namespace std;

namespace OpenMS
{
  namespace
  {
    using OrderedJSON = nlohmann::ordered_json;

    const std::array<std::string, 3> NON_FINITE_TOKENS = {"-Infinity", "Infinity", "NaN"};

    /*
      The mzQC specification recommends the bare JavaScript tokens NaN, Infinity and -Infinity for non-finite numbers,
      which JSON (and nlohmann::json) does not allow. Before parsing, they are replaced by strings made of a marker and
      the token; after writing, these strings become bare tokens again. The marker starts with control characters and
      ends with a number (the nonce). If a document holds a string or member name equal to a marked token (counted after
      parsing, or before writing), the work is repeated with the next nonce, so a literal string is never taken for a
      number nor written as one.
    */
    class NonFiniteCodec
    {
    public:
      explicit NonFiniteCodec(Size nonce) :
          mark_("\x01\x02mzQC" + std::to_string(nonce) + ":"), mark_json_("\\u0001\\u0002mzQC" + std::to_string(nonce) + ":")
      {
      }

      // Replaces the bare tokens outside of JSON strings by marked strings; @p count is set to the number replaced
      std::string quote(const std::string& text, Size& count) const
      {
        std::string out;
        out.reserve(text.size());
        count = 0;
        bool in_string = false;
        for (Size i = 0; i < text.size(); ++i)
        {
          const char c = text[i];
          if (in_string)
          {
            out += c;
            if (c == '\\' && i + 1 < text.size())
            {
              out += text[++i]; // escaped character, e.g. \"
            }
            else if (c == '"')
            {
              in_string = false;
            }
            continue;
          }
          if (c == '"')
          {
            in_string = true;
            out += c;
            continue;
          }
          bool replaced = false;
          if (c == 'N' || c == 'I' || c == '-')
          {
            for (const auto& token : NON_FINITE_TOKENS)
            {
              if (text.compare(i, token.size(), token) != 0) continue;
              // a token followed by ':' would be a member name, which must be a string: left as it is, the parser rejects it
              Size next = i + token.size();
              while (next < text.size() && (text[next] == ' ' || text[next] == '\t' || text[next] == '\n' || text[next] == '\r')) ++next;
              if (next < text.size() && text[next] == ':') break;
              out += "\"" + mark_json_ + token + "\"";
              i += token.size() - 1;
              replaced = true;
              ++count;
              break;
            }
          }
          if (!replaced) out += c;
        }
        return out;
      }

      // Turns the marked strings in JSON text (as written by nlohmann::json) back into bare tokens
      std::string unquote(const std::string& text) const
      {
        const std::string prefix = "\"" + mark_json_;
        std::string out;
        out.reserve(text.size());
        Size done = 0;
        for (Size pos = text.find(prefix); pos != std::string::npos; pos = text.find(prefix, pos + 1))
        {
          for (const auto& token : NON_FINITE_TOKENS)
          {
            if (text.compare(pos + prefix.size(), token.size() + 1, token + "\"") == 0)
            {
              out.append(text, done, pos - done);
              out += token;
              done = pos + prefix.size() + token.size() + 1;
              pos = done - 1;
              break;
            }
          }
        }
        out.append(text, done, std::string::npos);
        return out;
      }

      // Is @p s a marked non-finite number? If so, @p d is set to it.
      bool isNonFinite(const std::string& s, double& d) const
      {
        if (s.compare(0, mark_.size(), mark_) != 0) return false;
        const std::string_view token(s.data() + mark_.size(), s.size() - mark_.size());
        if (token == "NaN") d = std::numeric_limits<double>::quiet_NaN();
        else if (token == "Infinity") d = std::numeric_limits<double>::infinity();
        else if (token == "-Infinity") d = -std::numeric_limits<double>::infinity();
        else return false;
        return true;
      }

      // A double as JSON (non-finite numbers as marked strings)
      OrderedJSON toJSON(double d) const
      {
        if (std::isnan(d)) return mark_ + "NaN";
        if (std::isinf(d)) return mark_ + (d > 0 ? "Infinity" : "-Infinity");
        return d;
      }

      // The number of strings and member names in @p j that are marked tokens
      Size countMarked(const OrderedJSON& j) const
      {
        double d;
        if (j.is_string()) return isNonFinite(j.get_ref<const std::string&>(), d) ? 1 : 0;
        Size count = 0;
        if (j.is_object())
        {
          for (const auto& item : j.items()) count += (isNonFinite(item.key(), d) ? 1 : 0) + countMarked(item.value());
        }
        else if (j.is_array())
        {
          for (const auto& e : j) count += countMarked(e);
        }
        return count;
      }

    private:
      std::string mark_;      // the marker as parsed
      std::string mark_json_; // the marker as JSON text (as nlohmann::json writes it)
    };

    /*
      Builds an ordered_json document in time linear in the number of members of an object. (The parser of
      ordered_json searches all members of an object on every insertion, which takes minutes for objects with 10^5
      members, as QC reports have.) A member name given twice keeps the position of the first and the last value, as
      with that parser.
    */
    class OrderedJSONBuilder : public nlohmann::json_sax<OrderedJSON>
    {
    public:
      explicit OrderedJSONBuilder(OrderedJSON& root) :
          root_(root)
      {
      }

      bool null() override
      {
        return add(OrderedJSON(nullptr));
      }
      bool boolean(bool v) override
      {
        return add(OrderedJSON(v));
      }
      bool number_integer(number_integer_t v) override
      {
        return add(OrderedJSON(v));
      }
      bool number_unsigned(number_unsigned_t v) override
      {
        return add(OrderedJSON(v));
      }
      bool number_float(number_float_t v, const string_t& /* text */) override
      {
        return add(OrderedJSON(v));
      }
      bool string(string_t& v) override
      {
        return add(OrderedJSON(std::move(v)));
      }
      bool binary(binary_t& /* v */) override
      {
        return false; // does not occur in JSON text
      }
      bool start_object(std::size_t /* elements */) override
      {
        stack_.push_back(insert(OrderedJSON::object()));
        names_.emplace_back();
        return true;
      }
      bool key(string_t& name) override
      {
        name_ = std::move(name);
        return true;
      }
      bool end_object() override
      {
        stack_.pop_back();
        names_.pop_back();
        return true;
      }
      bool start_array(std::size_t /* elements */) override
      {
        stack_.push_back(insert(OrderedJSON::array()));
        names_.emplace_back();
        return true;
      }
      bool end_array() override
      {
        stack_.pop_back();
        names_.pop_back();
        return true;
      }
      bool parse_error(std::size_t /* position */, const std::string& /* last_token */, const nlohmann::detail::exception& e) override
      {
        error_ = e.what();
        return false;
      }

      const std::string& error() const
      {
        return error_;
      }

    private:
      bool add(OrderedJSON&& v)
      {
        insert(std::move(v));
        return true;
      }

      // Adds @p v to the innermost open array or object (or makes it the root); returns where it is stored
      OrderedJSON* insert(OrderedJSON&& v)
      {
        if (stack_.empty())
        {
          root_ = std::move(v);
          return &root_;
        }
        OrderedJSON& parent = *stack_.back();
        if (parent.is_array())
        {
          auto& elements = parent.get_ref<OrderedJSON::array_t&>();
          elements.push_back(std::move(v));
          return &elements.back();
        }
        auto& members = parent.get_ref<OrderedJSON::object_t&>();
        auto& index = names_.back();
        const auto known = index.find(name_);
        if (known != index.end())
        {
          auto member = members.begin() + known->second;
          member->second = std::move(v);
          return &member->second;
        }
        index.emplace(name_, members.size());
        members.emplace_back(name_, std::move(v));
        return &members.back().second;
      }

      OrderedJSON& root_;
      std::vector<OrderedJSON*> stack_;                       // open arrays and objects, innermost last
      std::vector<std::unordered_map<std::string, Size>> names_; // member names of the open objects (empty for arrays)
      std::string name_;                                      // name of the next member
      std::string error_;
    };

    // Parses JSON text into @p root; on a syntax error, returns false and sets @p error to the parser's diagnostic
    bool parseJSON(const std::string& text, OrderedJSON& root, std::string& error)
    {
      OrderedJSONBuilder builder(root);
      if (OrderedJSON::sax_parse(text, &builder)) return true;
      error = builder.error();
      return false;
    }

    // nonces tried before giving up (a document would need strings equal to all the markers tried)
    const Size MAX_NONCE = 100;

    // A member name as JSON pointer token (RFC 6901: ~ as ~0, / as ~1)
    std::string pointerToken(const std::string& key)
    {
      std::string token;
      for (const char c : key)
      {
        if (c == '~') token += "~0";
        else if (c == '/') token += "~1";
        else token += c;
      }
      return token;
    }

    // Kind of a JSON scalar as held in a DataValue
    enum class Kind
    {
      STRING,
      INT,
      DOUBLE,
      OTHER // not a string or number (boolean, null, object, array)
    };

    Kind kindOf(const OrderedJSON& j, const NonFiniteCodec& codec)
    {
      double d;
      if (j.is_string()) return codec.isNonFinite(j.get_ref<const std::string&>(), d) ? Kind::DOUBLE : Kind::STRING;
      if (j.is_number_unsigned())
      {
        // integers beyond the range of a signed 64 bit integer are held as double
        return j.get<std::uint64_t>() > static_cast<std::uint64_t>(std::numeric_limits<std::int64_t>::max()) ? Kind::DOUBLE : Kind::INT;
      }
      if (j.is_number_integer()) return Kind::INT;
      if (j.is_number_float()) return Kind::DOUBLE;
      return Kind::OTHER;
    }

    double toDouble(const OrderedJSON& j, const NonFiniteCodec& codec)
    {
      double d;
      if (j.is_string() && codec.isNonFinite(j.get_ref<const std::string&>(), d)) return d;
      return j.get<double>();
    }

    DataValue scalarValue(const OrderedJSON& j, Kind kind, const NonFiniteCodec& codec)
    {
      if (kind == Kind::STRING) return DataValue(j.get<std::string>());
      if (kind == Kind::INT) return DataValue(j.get<std::int64_t>());
      return DataValue(toDouble(j, codec));
    }

    // Determines the list type (STRING_LIST, INT_LIST or DOUBLE_LIST) that holds all elements added
    struct ListType
    {
      explicit ListType(const NonFiniteCodec& c) :
          codec(c)
      {
      }

      const NonFiniteCodec& codec;
      bool other = false;
      bool has_string = false;
      bool has_number = false;
      bool all_int = true; // all numbers are integers that fit into an IntList

      void add(const OrderedJSON& e)
      {
        const Kind kind = kindOf(e, codec);
        if (kind == Kind::OTHER) other = true;
        else if (kind == Kind::STRING) has_string = true;
        else
        {
          has_number = true;
          if (kind == Kind::DOUBLE) all_int = false;
          else
          {
            const std::int64_t v = e.get<std::int64_t>();
            if (v < std::numeric_limits<Int>::min() || v > std::numeric_limits<Int>::max()) all_int = false;
          }
        }
      }

      // the list type, or EMPTY_VALUE if the elements do not form a list of one type (an empty list is a DOUBLE_LIST)
      DataValue::DataType type() const
      {
        if (other || (has_string && has_number)) return DataValue::EMPTY_VALUE;
        if (has_string) return DataValue::STRING_LIST;
        if (has_number && all_int) return DataValue::INT_LIST;
        return DataValue::DOUBLE_LIST;
      }
    };

    // Converts the JSON array @p array to a list of type @p type (as determined by ListType)
    DataValue listValue(const OrderedJSON& array, DataValue::DataType type, const NonFiniteCodec& codec)
    {
      if (type == DataValue::STRING_LIST)
      {
        StringList list;
        for (const auto& e : array) list.push_back(e.get<std::string>());
        return DataValue(list);
      }
      if (type == DataValue::INT_LIST)
      {
        IntList list;
        for (const auto& e : array) list.push_back(static_cast<Int>(e.get<std::int64_t>()));
        return DataValue(list);
      }
      DoubleList list;
      for (const auto& e : array) list.push_back(toDouble(e, codec));
      return DataValue(list);
    }

    /*
      Reads mzQC JSON into an MzQC object and checks it against the mzQC 1.0.0 schema. Problems are reported as
      Exception::ParseError when reading a file, and as Exception::InvalidParameter when checking data before storing it.
      Paths in messages are JSON pointers.
    */
    class Reader
    {
    public:
      Reader(const std::string& filename, bool storing, const NonFiniteCodec& codec) :
          filename_(filename), storing_(storing), codec_(codec)
      {
      }

      void read(const OrderedJSON& root, MzQC& mzqc) const
      {
        checkMembers(root, "", {"mzQC"});
        const OrderedJSON& doc = *member(root, "", "mzQC", true);
        const std::string path = "/mzQC";
        checkMembers(doc, path,
                     {"version", "creationDate", "description", "contactName", "contactAddress", "runQualities", "setQualities",
                      "controlledVocabularies"});
        MzQC result;
        result.version = string(doc, path, "version", true);
        checkVersion(result.version, path + "/version");
        result.creation_date = string(doc, path, "creationDate", true);
        result.description = string(doc, path, "description", false);
        result.contact_name = string(doc, path, "contactName", false);
        result.contact_address = string(doc, path, "contactAddress", false);
        const OrderedJSON* runs = array(doc, path, "runQualities", false);
        const OrderedJSON* sets = array(doc, path, "setQualities", false);
        const OrderedJSON* cvs = array(doc, path, "controlledVocabularies", true);
        if (runs == nullptr && sets == nullptr) fail(path, "missing required member 'runQualities' or 'setQualities' (one of them is required)");
        if (runs != nullptr)
        {
          for (Size i = 0; i < runs->size(); ++i) result.run_qualities.push_back(quality((*runs)[i], path + "/runQualities/" + std::to_string(i)));
        }
        if (sets != nullptr)
        {
          for (Size i = 0; i < sets->size(); ++i) result.set_qualities.push_back(quality((*sets)[i], path + "/setQualities/" + std::to_string(i)));
        }
        for (Size i = 0; i < cvs->size(); ++i)
        {
          result.controlled_vocabularies.push_back(controlledVocabulary((*cvs)[i], path + "/controlledVocabularies/" + std::to_string(i)));
        }
        mzqc = std::move(result);
      }

    private:
      [[noreturn]] void fail(const std::string& path, const std::string& reason) const
      {
        const std::string where = (path.empty() ? "/" : path) + ": " + reason;
        if (storing_)
        {
          throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Invalid mzQC data for '" + filename_ + "': " + where);
        }
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename_, "Invalid mzQC file: " + where);
      }

      // Checks that @p j is an object and, unless @p allowed is empty, that it has no other members than @p allowed
      void checkMembers(const OrderedJSON& j, const std::string& path, std::initializer_list<std::string_view> allowed) const
      {
        if (!j.is_object()) fail(path, std::string("expected an object, found ") + j.type_name());
        if (allowed.size() == 0) return;
        for (const auto& item : j.items())
        {
          bool known = false;
          for (const auto& name : allowed) known = known || (item.key() == name);
          if (!known) fail(path + "/" + pointerToken(item.key()), "unknown member (the mzQC 1.0.0 schema does not allow it here)");
        }
      }

      // The member @p key of the object @p obj, or nullptr if it is absent and not required
      const OrderedJSON* member(const OrderedJSON& obj, const std::string& path, const char* key, bool required) const
      {
        const auto it = obj.find(key);
        if (it == obj.end())
        {
          if (required) fail(path, std::string("missing required member '") + key + "'");
          return nullptr;
        }
        return &*it;
      }

      // The string member @p key, or an empty string if it is absent and not required
      std::string string(const OrderedJSON& obj, const std::string& path, const char* key, bool required) const
      {
        const OrderedJSON* j = member(obj, path, key, required);
        if (j == nullptr) return "";
        double d;
        if (!j->is_string()) fail(path + "/" + key, std::string("expected a string, found ") + j->type_name());
        if (codec_.isNonFinite(j->get_ref<const std::string&>(), d)) fail(path + "/" + key, "expected a string, found number (NaN or Infinity)");
        return j->get<std::string>();
      }

      // The array member @p key with at least one element, or nullptr if it is absent and not required
      const OrderedJSON* array(const OrderedJSON& obj, const std::string& path, const char* key, bool required) const
      {
        const OrderedJSON* j = member(obj, path, key, required);
        if (j == nullptr) return nullptr;
        if (!j->is_array()) fail(path + "/" + key, std::string("expected an array, found ") + j->type_name());
        if (j->empty()) fail(path + "/" + key, "empty array (at least one element is required)");
        return j;
      }

      // version: three dot-separated numbers (schema pattern ^\d+\.\d+\.\d+$), major version 1
      void checkVersion(const std::string& version, const std::string& path) const
      {
        Size parts = 0;
        bool valid = !version.empty();
        bool digit_seen = false;
        for (const char c : version)
        {
          if (c == '.')
          {
            valid = valid && digit_seen;
            digit_seen = false;
            ++parts;
          }
          else if (c >= '0' && c <= '9') digit_seen = true;
          else valid = false;
        }
        if (!valid || !digit_seen || parts != 2) fail(path, "'" + version + "' is not a version of the form MAJOR.MINOR.PATCH");
        const std::string major = version.substr(0, version.find('.'));
        if (major.find_first_not_of('0') == std::string::npos || major.substr(major.find_first_not_of('0')) != "1")
        {
          fail(path, "mzQC version " + version + " is not supported (only 1.x.x)");
        }
      }

      // accession: schema pattern ^[A-Z]+:[A-Z0-9]+$ (e.g. MS:4000059, legacy QC:4000059, UO:0000189)
      void checkAccession(const std::string& accession, const std::string& path) const
      {
        const Size colon = accession.find(':');
        bool valid = colon != std::string::npos && colon > 0 && colon + 1 < accession.size();
        for (Size i = 0; valid && i < accession.size(); ++i)
        {
          const char c = accession[i];
          if (i < colon) valid = c >= 'A' && c <= 'Z';
          else if (i > colon) valid = (c >= 'A' && c <= 'Z') || (c >= '0' && c <= '9');
        }
        if (!valid) fail(path, "'" + accession + "' is not an accession of the form PREFIX:ID (e.g. MS:4000059)");
      }

      MzQC::Quality quality(const OrderedJSON& j, const std::string& path) const
      {
        checkMembers(j, path, {"metadata", "qualityMetrics"});
        MzQC::Quality q;
        q.metadata = metadata(*member(j, path, "metadata", true), path + "/metadata");
        const OrderedJSON& metrics = *array(j, path, "qualityMetrics", true);
        for (Size i = 0; i < metrics.size(); ++i) q.quality_metrics.push_back(qualityMetric(metrics[i], path + "/qualityMetrics/" + std::to_string(i)));
        return q;
      }

      MzQC::Metadata metadata(const OrderedJSON& j, const std::string& path) const
      {
        checkMembers(j, path, {"label", "inputFiles", "analysisSoftware", "cvParameters"});
        MzQC::Metadata md;
        md.label = string(j, path, "label", true);
        const OrderedJSON& files = *array(j, path, "inputFiles", true);
        for (Size i = 0; i < files.size(); ++i) md.input_files.push_back(inputFile(files[i], path + "/inputFiles/" + std::to_string(i)));
        const OrderedJSON& software = *array(j, path, "analysisSoftware", true);
        for (Size i = 0; i < software.size(); ++i)
        {
          md.analysis_software.push_back(analysisSoftware(software[i], path + "/analysisSoftware/" + std::to_string(i)));
        }
        if (const OrderedJSON* params = array(j, path, "cvParameters", false))
        {
          for (Size i = 0; i < params->size(); ++i) md.cv_parameters.push_back(cvParameter((*params)[i], path + "/cvParameters/" + std::to_string(i)));
        }
        return md;
      }

      MzQC::InputFile inputFile(const OrderedJSON& j, const std::string& path) const
      {
        checkMembers(j, path, {"name", "location", "fileFormat", "fileProperties"});
        MzQC::InputFile file;
        file.name = string(j, path, "name", true);
        file.location = string(j, path, "location", true);
        file.file_format = cvParameter(*member(j, path, "fileFormat", true), path + "/fileFormat");
        if (const OrderedJSON* properties = array(j, path, "fileProperties", false))
        {
          for (Size i = 0; i < properties->size(); ++i)
          {
            file.file_properties.push_back(cvParameter((*properties)[i], path + "/fileProperties/" + std::to_string(i)));
          }
        }
        return file;
      }

      MzQC::AnalysisSoftware analysisSoftware(const OrderedJSON& j, const std::string& path) const
      {
        MzQC::AnalysisSoftware software;
        static_cast<MzQC::CVParameter&>(software) = cvParameter(j, path);
        software.version = string(j, path, "version", true);
        software.uri = string(j, path, "uri", false); // optional (specification 1.0.0, section 6.13; HUPO-PSI/mzQC#316)
        return software;
      }

      MzQC::QualityMetric qualityMetric(const OrderedJSON& j, const std::string& path) const
      {
        MzQC::QualityMetric metric;
        static_cast<MzQC::CVParameter&>(metric) = cvParameter(j, path);
        if (const OrderedJSON* unit = member(j, path, "unit", false))
        {
          if (unit->is_array())
          {
            if (unit->empty()) fail(path + "/unit", "empty array (at least one element is required)");
            for (Size i = 0; i < unit->size(); ++i) metric.units.push_back(cvParameter((*unit)[i], path + "/unit/" + std::to_string(i)));
          }
          else if (unit->is_object())
          {
            metric.units.push_back(cvParameter(*unit, path + "/unit"));
          }
          else
          {
            fail(path + "/unit", std::string("expected an object or an array, found ") + unit->type_name());
          }
        }
        return metric;
      }

      // A cvParameter; members other than accession, name, description and value are not read (the schema allows them)
      MzQC::CVParameter cvParameter(const OrderedJSON& j, const std::string& path) const
      {
        checkMembers(j, path, {});
        MzQC::CVParameter p;
        p.accession = string(j, path, "accession", true);
        checkAccession(p.accession, path + "/accession");
        p.name = string(j, path, "name", true);
        p.description = string(j, path, "description", false);
        if (const OrderedJSON* v = member(j, path, "value", false)) value(*v, path + "/value", p);
        return p;
      }

      // Converts a value according to its shape (see MzQC::ValueType)
      void value(const OrderedJSON& v, const std::string& /* path */, MzQC::CVParameter& p) const
      {
        if (v.is_array())
        {
          bool rows = !v.empty();
          ListType all(codec_);
          for (const auto& e : v)
          {
            rows = rows && e.is_array();
            if (e.is_array())
            {
              for (const auto& x : e) all.add(x);
            }
          }
          if (rows) // an array of arrays: a matrix (rows of equal length, values of one type)
          {
            // whether a value is a matrix is defined by its CV term, not by its shape: rows of different length or of
            // mixed types (valid mzQC for other terms) are kept as JSON text
            for (Size i = 1; i < v.size(); ++i)
            {
              if (v[i].size() != v[0].size()) return other(v, p);
            }
            if (all.type() == DataValue::EMPTY_VALUE) return other(v, p);
            for (const auto& row : v) p.matrix.push_back(listValue(row, all.type(), codec_));
            p.value_type = MzQC::ValueType::MATRIX;
            return;
          }
          ListType type(codec_);
          for (const auto& e : v) type.add(e);
          if (type.type() == DataValue::EMPTY_VALUE) return other(v, p);
          p.value = listValue(v, type.type(), codec_);
          p.value_type = MzQC::ValueType::N_TUPLE;
          return;
        }
        if (v.is_object()) // an object of arrays: a table (columns of equal length, values of one type per column)
        {
          bool columns = !v.empty();
          for (const auto& column : v.items()) columns = columns && column.value().is_array();
          if (!columns) return other(v, p);
          // whether a value is a table is defined by its CV term, not by its shape: columns of different length or of
          // mixed types (valid mzQC for other terms) are kept as JSON text
          const Size rows = v.begin().value().size();
          for (const auto& column : v.items())
          {
            if (column.value().size() != rows) return other(v, p);
          }
          std::vector<std::pair<std::string, DataValue>> table;
          for (const auto& column : v.items())
          {
            ListType type(codec_);
            for (const auto& e : column.value()) type.add(e);
            if (type.type() == DataValue::EMPTY_VALUE) return other(v, p);
            table.emplace_back(column.key(), listValue(column.value(), type.type(), codec_));
          }
          p.table = std::move(table);
          p.value_type = MzQC::ValueType::TABLE;
          return;
        }
        const Kind kind = kindOf(v, codec_);
        if (kind == Kind::OTHER) return other(v, p);
        p.value = scalarValue(v, kind, codec_);
        p.value_type = MzQC::ValueType::SINGLE_VALUE;
      }

      // Keeps a value that is no single value, n-tuple, table or matrix as JSON text
      void other(const OrderedJSON& v, MzQC::CVParameter& p) const
      {
        p.json = codec_.unquote(v.dump(-1, ' ', false, OrderedJSON::error_handler_t::replace));
        p.value_type = MzQC::ValueType::OTHER;
      }

      MzQC::ControlledVocabulary controlledVocabulary(const OrderedJSON& j, const std::string& path) const
      {
        checkMembers(j, path, {"name", "uri", "version"});
        MzQC::ControlledVocabulary cv;
        cv.name = string(j, path, "name", true);
        cv.uri = string(j, path, "uri", true);
        cv.version = string(j, path, "version", false);
        return cv;
      }

      const std::string& filename_;
      bool storing_;
      const NonFiniteCodec& codec_;
    };

    // Writes MzQC objects as mzQC JSON. Inconsistent values are reported as Exception::InvalidParameter; everything else is
    // checked by reading the result with Reader.
    class Writer
    {
    public:
      Writer(const std::string& filename, const NonFiniteCodec& codec) :
          filename_(filename), codec_(codec)
      {
      }

      // the number of marked tokens written (non-finite doubles, and bare tokens in OTHER values)
      Size nonFiniteCount() const
      {
        return non_finite_;
      }

      OrderedJSON write(const MzQC& mzqc) const
      {
        OrderedJSON doc = OrderedJSON::object();
        doc["version"] = mzqc.version;
        doc["creationDate"] = mzqc.creation_date.empty() ? DateTime::nowUTC().toString() + "Z" : mzqc.creation_date;
        if (!mzqc.contact_name.empty()) doc["contactName"] = mzqc.contact_name;
        if (!mzqc.contact_address.empty()) doc["contactAddress"] = mzqc.contact_address;
        if (!mzqc.description.empty()) doc["description"] = mzqc.description;
        if (!mzqc.run_qualities.empty()) doc["runQualities"] = qualities(mzqc.run_qualities, "/mzQC/runQualities");
        if (!mzqc.set_qualities.empty()) doc["setQualities"] = qualities(mzqc.set_qualities, "/mzQC/setQualities");
        doc["controlledVocabularies"] = OrderedJSON::array();
        for (const auto& cv : mzqc.controlled_vocabularies)
        {
          OrderedJSON j = {{"name", cv.name}, {"uri", cv.uri}};
          if (!cv.version.empty()) j["version"] = cv.version;
          doc["controlledVocabularies"].push_back(j);
        }
        OrderedJSON root;
        root["mzQC"] = doc;
        return root;
      }

    private:
      [[noreturn]] void fail(const std::string& path, const std::string& reason) const
      {
        throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Invalid mzQC data for '" + filename_ + "': " + path + ": " + reason);
      }

      OrderedJSON qualities(const std::vector<MzQC::Quality>& qualities, const std::string& path) const
      {
        OrderedJSON out = OrderedJSON::array();
        for (Size i = 0; i < qualities.size(); ++i)
        {
          const MzQC::Quality& q = qualities[i];
          const std::string qpath = path + "/" + std::to_string(i);
          const MzQC::Metadata& md = q.metadata;
          OrderedJSON metadata = OrderedJSON::object();
          metadata["label"] = md.label;
          metadata["inputFiles"] = OrderedJSON::array();
          for (Size f = 0; f < md.input_files.size(); ++f)
          {
            const MzQC::InputFile& file = md.input_files[f];
            const std::string fpath = qpath + "/metadata/inputFiles/" + std::to_string(f);
            OrderedJSON j = {{"name", file.name}, {"location", file.location}};
            j["fileFormat"] = cvParameter(file.file_format, fpath + "/fileFormat");
            if (!file.file_properties.empty()) j["fileProperties"] = cvParameters(file.file_properties, fpath + "/fileProperties");
            metadata["inputFiles"].push_back(j);
          }
          metadata["analysisSoftware"] = OrderedJSON::array();
          for (Size a = 0; a < md.analysis_software.size(); ++a)
          {
            const MzQC::AnalysisSoftware& software = md.analysis_software[a];
            OrderedJSON j = cvParameter(software, qpath + "/metadata/analysisSoftware/" + std::to_string(a));
            j["version"] = software.version;
            if (!software.uri.empty()) j["uri"] = software.uri;
            metadata["analysisSoftware"].push_back(j);
          }
          if (!md.cv_parameters.empty()) metadata["cvParameters"] = cvParameters(md.cv_parameters, qpath + "/metadata/cvParameters");
          OrderedJSON metrics = OrderedJSON::array();
          for (Size m = 0; m < q.quality_metrics.size(); ++m)
          {
            const MzQC::QualityMetric& metric = q.quality_metrics[m];
            const std::string mpath = qpath + "/qualityMetrics/" + std::to_string(m);
            OrderedJSON j = cvParameter(metric, mpath);
            if (metric.units.size() == 1 && metric.value_type != MzQC::ValueType::TABLE) j["unit"] = cvParameter(metric.units[0], mpath + "/unit");
            else if (!metric.units.empty()) j["unit"] = cvParameters(metric.units, mpath + "/unit");
            metrics.push_back(j);
          }
          OrderedJSON quality = OrderedJSON::object();
          quality["metadata"] = metadata;
          quality["qualityMetrics"] = metrics;
          out.push_back(quality);
        }
        return out;
      }

      OrderedJSON cvParameters(const std::vector<MzQC::CVParameter>& params, const std::string& path) const
      {
        OrderedJSON out = OrderedJSON::array();
        for (Size i = 0; i < params.size(); ++i) out.push_back(cvParameter(params[i], path + "/" + std::to_string(i)));
        return out;
      }

      OrderedJSON cvParameter(const MzQC::CVParameter& p, const std::string& path) const
      {
        OrderedJSON j = {{"accession", p.accession}, {"name", p.name}};
        if (!p.description.empty()) j["description"] = p.description;
        checkValueMembers(p, path);
        if (p.value_type != MzQC::ValueType::NONE) j["value"] = value(p, path + "/value");
        return j;
      }

      // The members that do not hold the value (according to value_type) must be empty: a value set without its type
      // would otherwise be lost.
      void checkValueMembers(const MzQC::CVParameter& p, const std::string& path) const
      {
        using VT = MzQC::ValueType;
        const bool uses_value = p.value_type == VT::SINGLE_VALUE || p.value_type == VT::N_TUPLE;
        if (!uses_value && !p.value.isEmpty()) fail(path, p.accession + ": 'value' is set, but value_type is not SINGLE_VALUE or N_TUPLE (see setValue())");
        if (p.value_type != VT::TABLE && !p.table.empty()) fail(path, p.accession + ": 'table' is set, but value_type is not TABLE");
        if (p.value_type != VT::MATRIX && !p.matrix.empty()) fail(path, p.accession + ": 'matrix' is set, but value_type is not MATRIX");
        if (p.value_type != VT::OTHER && !p.json.empty()) fail(path, p.accession + ": 'json' is set, but value_type is not OTHER");
      }

      OrderedJSON value(const MzQC::CVParameter& p, const std::string& path) const
      {
        switch (p.value_type)
        {
          case MzQC::ValueType::SINGLE_VALUE:
          {
            const auto type = p.value.valueType();
            if (type == DataValue::STRING_VALUE) return std::string(p.value);
            if (type == DataValue::INT_VALUE) return static_cast<long long>(p.value);
            if (type == DataValue::DOUBLE_VALUE) return doubleToJSON(static_cast<double>(p.value));
            fail(path, p.accession + ": a single value must be a string or a number, found " + DataValue::NamesOfDataType[type]);
          }
          case MzQC::ValueType::N_TUPLE:
            return list(p.value, path);
          case MzQC::ValueType::TABLE:
          {
            if (p.table.empty()) fail(path, p.accession + ": a table needs at least one column");
            OrderedJSON out = OrderedJSON::object();
            auto& members = out.get_ref<OrderedJSON::object_t&>();
            std::unordered_set<std::string> names;
            for (const auto& column : p.table)
            {
              const std::string cpath = path + "/" + pointerToken(column.first);
              if (!names.insert(column.first).second) fail(path, p.accession + ": duplicate table column '" + column.first + "'");
              members.emplace_back(column.first, list(column.second, cpath));
              // columns of different length would be read back as JSON text (ValueType::OTHER)
              const Size rows = members.front().second.size();
              if (members.back().second.size() != rows)
              {
                fail(cpath, p.accession + ": table columns differ in length (" + std::to_string(members.back().second.size()) + " values, '"
                              + p.table.front().first + "' has " + std::to_string(rows) + ")");
              }
            }
            return out;
          }
          case MzQC::ValueType::MATRIX:
          {
            if (p.matrix.empty()) fail(path, p.accession + ": a matrix needs at least one row");
            OrderedJSON out = OrderedJSON::array();
            for (Size i = 0; i < p.matrix.size(); ++i)
            {
              // rows of different list types would be read back as one type (or as JSON text)
              if (p.matrix[i].valueType() != p.matrix[0].valueType())
              {
                fail(path + "/" + std::to_string(i), p.accession + ": all matrix rows need the same list type (row 0 is "
                                                       + DataValue::NamesOfDataType[p.matrix[0].valueType()] + ", this row "
                                                       + DataValue::NamesOfDataType[p.matrix[i].valueType()] + ")");
              }
              out.push_back(list(p.matrix[i], path + "/" + std::to_string(i)));
              // rows of different length would be read back as JSON text (ValueType::OTHER)
              if (out.back().size() != out.front().size())
              {
                fail(path + "/" + std::to_string(i), p.accession + ": matrix rows differ in length (" + std::to_string(out.back().size())
                                                       + " values, row 0 has " + std::to_string(out.front().size()) + ")");
              }
            }
            return out;
          }
          case MzQC::ValueType::OTHER:
          {
            Size count = 0;
            OrderedJSON v;
            std::string error;
            if (!parseJSON(codec_.quote(p.json, count), v, error)) fail(path, p.accession + ": 'json' is not valid JSON (" + error + ")");
            non_finite_ += count;
            return v;
          }
          default:
            return OrderedJSON();
        }
      }

      OrderedJSON list(const DataValue& v, const std::string& path) const
      {
        OrderedJSON out = OrderedJSON::array();
        switch (v.valueType())
        {
          case DataValue::STRING_LIST:
            for (const auto& s : v.toStringList()) out.push_back(s);
            break;
          case DataValue::INT_LIST:
            for (const auto i : v.toIntList()) out.push_back(i);
            break;
          case DataValue::DOUBLE_LIST:
            for (const auto d : v.toDoubleList()) out.push_back(doubleToJSON(d));
            break;
          default:
            fail(path, std::string("expected a list (STRING_LIST, INT_LIST or DOUBLE_LIST), found ") + DataValue::NamesOfDataType[v.valueType()]);
        }
        return out;
      }

      // A double as JSON (non-finite numbers as marked strings, counted)
      OrderedJSON doubleToJSON(double d) const
      {
        if (!std::isfinite(d)) ++non_finite_;
        return codec_.toJSON(d);
      }

      const std::string& filename_;
      const NonFiniteCodec& codec_;
      mutable Size non_finite_ = 0;
    };
  } // namespace

  void MzQCFile::load(const std::string& filename, MzQC& mzqc) const
  {
    if (!File::exists(filename))
    {
      throw Exception::FileNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename);
    }
    std::ifstream is(to_path(filename), std::ios::binary);
    if (File::isDirectory(filename) || !File::readable(filename) || !is)
    {
      throw Exception::FileNotReadable(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename);
    }
    std::stringstream text;
    text << is.rdbuf();

    for (Size nonce = 0; nonce < MAX_NONCE; ++nonce)
    {
      const NonFiniteCodec codec(nonce);
      Size quoted = 0;
      OrderedJSON root;
      std::string error;
      if (!parseJSON(codec.quote(text.str(), quoted), root, error))
      {
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, "Invalid JSON: " + error);
      }
      // a string of the file that equals a marked token: try the next marker
      if (codec.countMarked(root) != quoted) continue;
      Reader(filename, false, codec).read(root, mzqc);
      return;
    }
    throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, "Invalid mzQC file: strings collide with every internal marker for NaN");
  }

  void MzQCFile::store(const std::string& filename, const MzQC& mzqc) const
  {
    std::string text;
    for (Size nonce = 0; nonce <= MAX_NONCE; ++nonce)
    {
      if (nonce == MAX_NONCE)
      {
        throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                          "Invalid mzQC data for '" + filename + "': strings collide with every internal marker for NaN");
      }
      const NonFiniteCodec codec(nonce);
      Writer writer(filename, codec);
      const OrderedJSON root = writer.write(mzqc);
      // a string of the data that equals a marked token: try the next marker
      if (codec.countMarked(root) != writer.nonFiniteCount()) continue;
      // check the result by the rules used for reading, so that every file written can be read
      MzQC check;
      Reader(filename, true, codec).read(root, check);
      try
      {
        text = codec.unquote(root.dump(2, ' ', false, OrderedJSON::error_handler_t::strict)) + "\n";
      }
      catch (const OrderedJSON::exception& e)
      {
        throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                          "Invalid mzQC data for '" + filename + "': a string is not valid UTF-8 (" + e.what() + ")");
      }
      break;
    }

    // write a temporary file next to the destination and replace the destination only once it is complete
    const std::string tmp = filename + "." + File::getUniqueName(false) + ".tmp";
    std::ofstream os(to_path(tmp), std::ios::binary);
    if (!os)
    {
      throw Exception::UnableToCreateFile(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename);
    }
    os << text;
    os.close();
    if (os.fail())
    {
      File::remove(tmp);
      throw Exception::UnableToCreateFile(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename);
    }
    std::error_code ec;
    std::filesystem::rename(to_path(tmp), to_path(filename), ec); // replaces an existing file in one step on POSIX
    if (ec && !File::rename(tmp, filename, true, false))
    {
      File::remove(tmp);
      throw Exception::UnableToCreateFile(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, ec.message());
    }
  }

  void MzQCFile::store(const std::string& input_file,
                       const std::string& output_file,
                       const MSExperiment& exp,
                       const std::string& contact_name,
                       const std::string& contact_address,
                       const std::string& description,
                       const std::string& label,
                       const FeatureMap& feature_map,
                       vector<ProteinIdentification>& prot_ids,
                       PeptideIdentificationList& pep_ids) const
  {
    // --------------------------------------------------------------------
    // preparing output stream, quality metrics json object, CV, status
    // and initialize QC metric classes
    // --------------------------------------------------------------------
    ofstream os(to_path(output_file));
    if (!os)
    {
      throw Exception::UnableToCreateFile(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, output_file);
    }

    using json = nlohmann::ordered_json;
    json quality_metrics = {};

    ControlledVocabulary cv;
    cv.loadFromOBO("PSI-MS", File::find("/CV/psi-ms.obo"));
    cv.loadFromOBO("QC", File::find("/CV/qc-cv.obo"));

    QCBase::Status status;
    if (!input_file.empty())
    {
      status |= QCBase::Requires::RAWMZML;
    }
    if (!feature_map.empty())
    {
      status |= QCBase::Requires::PREFDRFEAT;
    }
    if (!prot_ids.empty() && !pep_ids.empty())
    {
      status |= QCBase::Requires::ID;
    }

    TIC tic;
    SpectrumCount spectrum_count;
    FeatureSummary feature_summary;
    IdentificationSummary identification_summary;

    // ---------------------------------------------------------------
    // function to add quality metrics to quality_metrics
    // ---------------------------------------------------------------
    auto addMetric = [&cv, &quality_metrics](const std::string& accession, const auto& value) -> void
      {
        json qm;
        qm["accession"] = accession.c_str();
        if (cv.exists(accession)) 
        {
          qm["name"] = cv.getTerm(accession).name.c_str();
        } 
        else
        {
          cout << accession << " not found in CV." << endl;
          return;
        }
        qm["value"] = value;
        quality_metrics.push_back(qm);
      };

    // ---------------------------------------------------------------
    // collecting quality metrics
    // ---------------------------------------------------------------

    if (spectrum_count.isRunnable(status))
    {
      auto counts = spectrum_count.compute(exp);
      // Number of MS1 spectra
      addMetric("QC:4000059", counts[1]);
      // Number of MS2 spectra
      addMetric("QC:4000060", counts[2]);
    }
    // Number of chromatograms"
    addMetric("QC:4000135", exp.getChromatograms().size());
    // Run time (RT duration)
    addMetric("QC:4000053", UInt(exp.spectrumRanges().getMaxRT() - exp.spectrumRanges().getMinRT()));
    // MZ acquisition range
    addMetric("QC:4000138", tuple<UInt,UInt>{exp.spectrumRanges().getMinMZ(), exp.spectrumRanges().getMaxMZ()});
    // TICs
    if (tic.isRunnable(status))
    {
      // complete TIC (all ms levels) with area
      auto result = tic.compute(exp, 0, 0);
      if (!result.intensities.empty())
      {
        json chrom;
        chrom["Relative intensity"] = result.relative_intensities;
        chrom["Retention time"] = result.retention_times;
        // Total ion current chromatogram
        addMetric("QC:4000067", chrom);
        // Area under TIC
        addMetric("QC:4000077", result.area);
      }
      // MS1
      result = tic.compute(exp,0,1);
      if (!result.intensities.empty())
      {
        json chrom;
        chrom["Relative intensity"] = result.relative_intensities;
        chrom["Retention time"] = result.retention_times;
        // MS1 Total ion current chromatogram
        addMetric("QC:4000069", chrom);
        // MS1 signal jump (10x) count
        addMetric("QC:4000172", result.jump);
        // MS1 signal fall (10x) count
        addMetric("QC:4000173", result.fall);
      }
      // MS2
      result = tic.compute(exp, 0, 2);
      if (!result.intensities.empty())
      {
        json chrom;
        chrom["Relative intensity"] = result.relative_intensities;
        chrom["Retention time"] = result.retention_times;
        // MS2 Total ion current chromatogram
        addMetric("QC:4000070", chrom);
      }
    }
    // Metabolomics: Detected compounds from featureXML file
    if (feature_summary.isRunnable(status))
    {
      auto result = feature_summary.compute(feature_map);
      // Detected compounds
      addMetric("QC:4000257", result.feature_count);
      // Retention time mean shift (sec)
      if (result.rt_shift_mean != 0)
      {
        addMetric("QC:4000262", result.rt_shift_mean);
      }   
    }
    // peptides and proteins from idXML file
    if (identification_summary.isRunnable(status))
    {
      auto result = identification_summary.compute(prot_ids, pep_ids);
      // Total number of PSM
      addMetric("QC:4000186", result.peptide_spectrum_matches);
      // Number of identified peptides at given FDR threshold
      addMetric("QC:4000187", make_tuple(result.unique_peptides.count, result.unique_peptides.fdr_threshold));
      // Identified peptide lengths - mean
      addMetric("QC:4000214", result.peptide_length_mean);
      // Missed cleavages - mean
      addMetric("QC:4000209", result.missed_cleavages_mean);
      // Number of identified proteins at given FDR threshold
      addMetric("QC:4000185", make_tuple(result.unique_proteins.count, result.unique_proteins.fdr_threshold));
      // Identification score mean (of protein hits)
      addMetric("QC:4000204", result.protein_hit_scores_mean);
    }

    // ---------------------------------------------------------------
    // writing mzQC file
    // ---------------------------------------------------------------
    json out;
    // required: creationDate, version
    DateTime currentTime = DateTime::now();
    out["mzQC"]["creationDate"] = currentTime.toString().c_str();
    out["mzQC"]["version"] = "1.0.0";

    // optional: contact_name, contact_address, description
    if (!contact_name.empty()) 
    {
      out["mzQC"]["contactName"] = contact_name.c_str();
    }
    if (!contact_address.empty()) 
    {
      out["mzQC"]["contactAddress"] = contact_address.c_str();
    }
    if (!description.empty()) 
    {
      out["mzQC"]["description"] = description.c_str();
    }
    // get OpenMS version for runQualities
    VersionInfo::VersionDetails version = VersionInfo::getVersionStruct();
    out["mzQC"]["runQualities"] =
    {
      {
        {"metadata",
          {
            {"label", label.c_str()},
            {"inputFiles",
              {
                {
                  {"location", File::absolutePath(input_file).c_str()},
                  {"name", File::basename(input_file).c_str()},
                  {"fileFormat",
                    {
                      {"accession", "MS:10000584"},
                      {"name", "mzML format"}
                    }
                  },
                  {"fileProperties",
                    {
                      {
                        {"accession", "MS:1000747"},
                        {"name", "completion time"},
                        {"value",std::string(exp.getDateTime().getDate() + "T" + exp.getDateTime().getTime()).c_str()}
                      },
                      {
                        {"accession", "MS:1000569"},
                        {"name", "SHA-1"},
                        {"value",std::string(FileHandler::computeFileHash(input_file)).c_str()}
                      },
                      {
                        {"accession", "MS:1000031"},
                        {"name", "instrument model"},
                        {"value",std::string(exp.getInstrument().getName()).c_str()}
                      }
                    }
                  }
                }
              }
            },
            {"analysisSoftware",
              {
                {
                  {"accession", "MS:1009001" }, // create new qc-cv for QCCalculator: MS:1009001 quality control metrics generating software
                  {"name", "QCCalculator"},
                  {"version", (StringUtils::toStr(version.version_major)+"."+StringUtils::toStr(version.version_minor)+"."+StringUtils::toStr(version.version_patch)).c_str()},
                  {"uri", "https://www.openms.de"}
                }
              }
            }
          }
        },
        {"qualityMetrics", quality_metrics}
      }
    };

    out["mzQC"]["controlledVocabularies"] = 
    {
        {
          {"name", "Proteomics Standards Initiative Quality Control Ontology"},
          {"uri", "https://raw.githubusercontent.com/HUPO-PSI/mzQC/master/cv/qc-cv.obo"},
          {"version", "0.1.2"},
        },
        {
          {"name", "Proteomics Standards Initiative Mass Spectrometry Ontology"},
          {"uri", "http://purl.obolibrary.org/obo/ms/psi-ms.obo"},
          {"version", "4.2.2"}
        }
    };
    os << out.dump(2);
  }

}
