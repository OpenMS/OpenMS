// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
// $Maintainer: Timo Sachsenberg $
#include "IdentificationDataFileSupport.h"

#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/METADATA/MetaInfoRegistry.h>
#include <OpenMS/SYSTEM/PathUtils.h>
#include <algorithm>
#include <array>
#include <arrow/util/future.h>
#include <bit>
#include <chrono>
#include <limits>
#include <numeric>
#include <set>
#include <thread>

namespace OpenMS::Internal::IdentificationDataIO
{
Options::Options(const IdentificationDataFile::Options& options): IdentificationDataFile::Options(options)
{
  validateOptions(options);
  if (threads > 1) executor = value(arrow::internal::ThreadPool::Make(static_cast<int>(threads)));
}
[[noreturn]] void invalid(const std::string& message)
{ throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Invalid native identification data", message); }
const std::set<std::string> BUNDLE_FILES {"manifest.json",  "queries.parquet",  "matches.parquet", "database_sequences.parquet",
                                          "inputs.parquet", "proteins.parquet", "groups.parquet"};
std::error_code renameWithRetry(const std::filesystem::path& from, const std::filesystem::path& to)
{
  std::error_code ec;
  for (int attempt = 0; attempt < 5; ++attempt)
  {
    std::filesystem::rename(from, to, ec);
    if (! ec) return ec;
    std::this_thread::sleep_for(std::chrono::milliseconds(50 * (attempt + 1)));
  }
  return ec;
}
void discardPreviousBundle(const std::filesystem::path& previous, const std::filesystem::path& current, const std::set<std::string>& files)
{
  namespace fs = std::filesystem;
  // Best effort without exceptions: the new bundle is already published.
  std::error_code ec;
  std::vector<fs::path> entries;
  for (fs::directory_iterator it(previous, ec), end; ! ec && it != end; it.increment(ec))
    entries.push_back(it->path());
  for (const auto& entry : entries)
  {
    if (files.contains(from_path(entry.filename()))) fs::remove(entry, ec); // not recursive
    else if (const auto kept = current / entry.filename(); ! fs::exists(fs::symlink_status(kept, ec)))
      renameWithRetry(entry, kept);
  }
  fs::remove(previous, ec);
  if (fs::exists(previous, ec))
    OPENMS_LOG_WARN << "Kept the files in '" << from_path(previous) << "' that are not part of the replaced bundle '" << from_path(current) << "'"
                    << std::endl;
}
void validateText(const std::string& input)
{
  // Strict UTF-8: reject overlong encodings, surrogate code points and values above U+10FFFF.
  const auto* bytes = reinterpret_cast<const unsigned char*>(input.data());
  for (Size i = 0; i < input.size();)
  {
    unsigned char lead = bytes[i++];
    if (lead < 0x80) continue;
    unsigned count;
    UInt32 code;
    if (lead >= 0xc2 && lead <= 0xdf)
    {
      count = 1;
      code = lead & 0x1f;
    }
    else if (lead >= 0xe0 && lead <= 0xef)
    {
      count = 2;
      code = lead & 0x0f;
    }
    else if (lead >= 0xf0 && lead <= 0xf4)
    {
      count = 3;
      code = lead & 0x07;
    }
    else
      invalid("Text is not valid UTF-8");
    if (count > input.size() - i) invalid("Truncated UTF-8 text");
    for (unsigned n = 0; n < count; ++n)
    {
      unsigned char part = bytes[i++];
      if ((part & 0xc0) != 0x80) invalid("Invalid UTF-8 continuation");
      code = (code << 6) | (part & 0x3f);
    }
    if ((count == 2 && code < 0x800) || (count == 3 && code < 0x10000) || (code >= 0xd800 && code <= 0xdfff) || code > 0x10ffff)
      invalid("Invalid UTF-8 code point");
  }
}
void validateJsonText(const Json& json)
{
  std::vector<const Json*> pending {&json};
  while (! pending.empty())
  {
    const Json* item = pending.back();
    pending.pop_back();
    if (item->is_string()) validateText(item->get_ref<const std::string&>());
    else if (item->is_object())
      for (auto it = item->begin(); it != item->end(); ++it)
      {
        validateText(it.key());
        pending.push_back(&it.value());
      }
    else if (item->is_array())
      for (const auto& child : *item)
        pending.push_back(&child);
  }
}
void validateOptions(const IdentificationDataFile::Options& options)
{
  if (! options.batch_rows || ! options.row_group_rows || ! options.batch_bytes || ! options.row_group_bytes || ! options.max_record_bytes)
    invalid("Buffer limits must be positive");
  if (options.batch_rows > static_cast<Size>(std::numeric_limits<int64_t>::max())
      || options.row_group_rows > static_cast<Size>(std::numeric_limits<int64_t>::max()))
    invalid("Row limit exceeds int64 range");
  if (! options.threads || options.threads > static_cast<Size>(std::numeric_limits<int>::max()))
    invalid("Thread count must be positive and fit in int");
}
std::filesystem::path tablePath(const std::filesystem::path& root, const std::string& relative)
{
  validateText(relative);
  if (relative.find('\0') != std::string::npos) invalid("NUL is not permitted in table paths");
  const std::filesystem::path name = to_path(relative);
  if (name.empty() || name.is_absolute()) invalid("Expected a relative table path");
  for (const auto& component : name)
    if (component == ".." || component == ".") invalid("Invalid table path component");
  return root / name;
}
void appendText(arrow::ArrayBuilder& builder, const std::string& input)
{
  validateText(input);
  append<arrow::StringBuilder>(builder, input);
}
std::string text(const arrow::Array& array, int64_t row)
{
  if (array.IsNull(row)) invalid("Unexpected null text");
  if (array.type_id() == arrow::Type::DICTIONARY)
  {
    const auto& keys = static_cast<const arrow::DictionaryArray&>(array);
    return static_cast<const arrow::StringArray&>(*keys.dictionary()).GetString(keys.GetValueIndex(row));
  }
  return static_cast<const arrow::StringArray&>(array).GetString(row);
}
std::shared_ptr<arrow::DataType> keyType()
{ return arrow::dictionary(arrow::int32(), arrow::utf8()); }
bool isKeyType(const arrow::DataType& type)
{
  return type.id() == arrow::Type::STRING
         || (type.id() == arrow::Type::DICTIONARY && static_cast<const arrow::DictionaryType&>(type).value_type()->id() == arrow::Type::STRING);
}
void appendKey(arrow::ArrayBuilder& builder, const std::string& key)
{
  validateText(key);
  check(static_cast<arrow::StringDictionary32Builder&>(builder).Append(key));
}
std::string partitionColumn(const std::string& table)
{
  if (table == "queries" || table == "matches" || table == "database_sequences") return "run_uuid";
  if (table == "inputs" || table == "proteins" || table == "groups") return "inference_identifier";
  invalid("Unknown shared table: " + table);
}
namespace
{
  /// Field-by-field comparison; key columns may be plain or dictionary-encoded strings.
  bool sameSchema(const arrow::Schema& expected, const arrow::Schema& actual)
  {
    if (expected.num_fields() != actual.num_fields()) return false;
    for (int i = 0; i < expected.num_fields(); ++i)
    {
      const auto& wanted = *expected.field(i);
      const auto& found = *actual.field(i);
      const bool key = wanted.type()->Equals(*keyType()) && isKeyType(*found.type());
      if (wanted.name() != found.name() || wanted.nullable() != found.nullable() || ! (key || wanted.type()->Equals(*found.type())))
        return false;
    }
    return true;
  }
  /// Every row of a table slice must belong to the slice's run or inference result.
  void requireOwner(const arrow::Array& keys, const std::string& owner)
  {
    const auto* message = "Table slice contains a different run/result partition";
    if (keys.null_count()) invalid(message);
    if (keys.type_id() == arrow::Type::DICTIONARY)
    {
      const auto& encoded = static_cast<const arrow::DictionaryArray&>(keys);
      const auto& values = static_cast<const arrow::StringArray&>(*encoded.dictionary());
      std::vector<char> owned(static_cast<Size>(values.length()));
      for (int64_t i = 0; i < values.length(); ++i)
        owned[static_cast<Size>(i)] = ! values.IsNull(i) && values.GetView(i) == owner;
      for (int64_t row = 0; row < encoded.length(); ++row)
        if (! owned[static_cast<Size>(encoded.GetValueIndex(row))]) invalid(message);
      return;
    }
    const auto& values = static_cast<const arrow::StringArray&>(keys);
    for (int64_t row = 0; row < values.length(); ++row)
      if (values.GetView(row) != owner) invalid(message);
  }
} // namespace
UInt32 Dictionary::add(UInt registry_index, const DataValue& item)
{
  Key key {registry_index, item.valueType(), item.getUnitType(), item.getUnit()};
  auto pos = ids_.find(key);
  if (pos != ids_.end()) return pos->second;
  if (values_.size() >= std::numeric_limits<UInt32>::max()) invalid("Metadata descriptor ID space exhausted");
  const auto name = MetaInfoInterface::metaRegistry().getName(registry_index);
  validateText(name);
  UInt32 id = static_cast<UInt32>(values_.size());
  ids_.emplace(std::move(key), id);
  values_.push_back({name, item.valueType(), item.getUnitType(), item.getUnit(), registry_index});
  return id;
}
UInt32 Dictionary::find(UInt registry_index, const DataValue& item) const
{
  auto pos = ids_.find({registry_index, item.valueType(), item.getUnitType(), item.getUnit()});
  if (pos == ids_.end()) invalid("Metadata descriptor not registered before table writing");
  return pos->second;
}
void Dictionary::collect(const MetaInfoInterface& metadata)
{
  for (auto entry = metadata.metaBegin(); entry != metadata.metaEnd(); ++entry)
    add(entry->first, entry->second);
}
Json Dictionary::toJson() const
{
  Json out = Json::array();
  for (const auto& d : values_)
    out.push_back(toJson(d));
  return out;
}
Json Dictionary::toJson(const Descriptor& d)
{ return {{"name", d.name}, {"type", d.type}, {"unit_type", d.unit_type}, {"unit", d.unit}}; }
Dictionary::Descriptor Dictionary::parse(const Json& d)
{
  const auto type = integer<unsigned>(d.at("type"));
  const auto unit_type = integer<unsigned>(d.at("unit_type"));
  if (type >= DataValue::SIZE_OF_DATATYPE || unit_type > DataValue::OTHER) invalid("Unknown metadata type or unit ontology");
  Descriptor desc {d.at("name").get<std::string>(), static_cast<DataValue::DataType>(type), static_cast<DataValue::UnitType>(unit_type),
                   integer<Int32>(d.at("unit"))};
  validateText(desc.name);
  return desc;
}
void Dictionary::load(const Json& descriptors)
{
  if (! descriptors.is_array()) invalid("Metadata dictionary must be an array");
  ids_.clear();
  values_.clear();
  for (const auto& d : descriptors)
  {
    auto desc = parse(d);
    desc.registry_index = MetaInfoInterface::metaRegistry().registerName(desc.name);
    Key key {desc.registry_index, desc.type, desc.unit_type, desc.unit};
    if (ids_.contains(key)) invalid("Duplicate metadata descriptor");
    if (values_.size() >= std::numeric_limits<UInt32>::max()) invalid("Too many metadata descriptors");
    ids_.emplace(std::move(key), static_cast<UInt32>(values_.size()));
    values_.push_back(std::move(desc));
  }
}
const Dictionary::Descriptor* Dictionary::find(const std::string& name, DataValue::DataType type, DataValue::UnitType unit_type, Int32 unit) const
{
  for (const auto& d : values_)
    if (d.name == name && d.type == type && d.unit_type == unit_type && d.unit == unit) return &d;
  return nullptr;
}
const Dictionary::Descriptor& Dictionary::at(UInt32 index) const
{
  if (index >= values_.size()) invalid("Unknown metadata descriptor ID");
  return values_[index];
}
std::shared_ptr<arrow::DataType> metadataType()
{
  return arrow::list(arrow::field("item",
                                  arrow::struct_({arrow::field("descriptor", arrow::uint32(), false), arrow::field("string_value", arrow::utf8()),
                                                  arrow::field("int_value", arrow::int64()), arrow::field("double_bits", arrow::uint64()),
                                                  arrow::field("string_list", arrow::list(arrow::field("item", arrow::utf8(), false))),
                                                  arrow::field("int_list", arrow::list(arrow::field("item", arrow::int64(), false))),
                                                  arrow::field("double_list_bits", arrow::list(arrow::field("item", arrow::uint64(), false)))}),
                                  false));
}
namespace
{
  /// Appends one entry of the generic metadata list; returns its payload bytes.
  Size appendEntry(arrow::StructBuilder& entry, UInt32 descriptor, const DataValue& item)
  {
    Size bytes = 32;
    check(entry.Append());
    append<arrow::UInt32Builder>(*entry.field_builder(0), descriptor);
    const int active = item.valueType() == DataValue::EMPTY_VALUE ? 0 : static_cast<int>(item.valueType()) + 1;
    for (int field = 1; field < 7; ++field)
    {
      auto& child = *entry.field_builder(field);
      if (field != active)
      {
        check(child.AppendNull());
        continue;
      }
      switch (item.valueType())
      {
        case DataValue::STRING_VALUE: {
          const auto text = static_cast<std::string>(item);
          bytes += text.size();
          appendText(child, text);
          break;
        }
        case DataValue::INT_VALUE:
          append<arrow::Int64Builder>(child, static_cast<int64_t>(item));
          break;
        case DataValue::DOUBLE_VALUE:
          append<arrow::UInt64Builder>(child, std::bit_cast<UInt64>(static_cast<double>(item)));
          break;
        case DataValue::STRING_LIST: {
          auto& values = static_cast<arrow::ListBuilder&>(child);
          check(values.Append());
          for (const auto& v : item.toStringList())
          {
            bytes += v.size() + 8;
            appendText(*values.value_builder(), v);
          }
          break;
        }
        case DataValue::INT_LIST: {
          auto& values = static_cast<arrow::ListBuilder&>(child);
          check(values.Append());
          for (const auto v : item.toIntList())
          {
            bytes += 8;
            append<arrow::Int64Builder>(*values.value_builder(), v);
          }
          break;
        }
        case DataValue::DOUBLE_LIST: {
          auto& values = static_cast<arrow::ListBuilder&>(child);
          check(values.Append());
          for (const auto v : item.toDoubleList())
          {
            bytes += 8;
            append<arrow::UInt64Builder>(*values.value_builder(), std::bit_cast<UInt64>(v));
          }
          break;
        }
        default:
          invalid("Unsupported metadata value type");
      }
    }
    return bytes;
  }
  /// Appends a value to a typed metadata column; returns its payload bytes.
  Size appendTyped(arrow::ArrayBuilder& builder, const DataValue& item)
  {
    switch (item.valueType())
    {
      case DataValue::STRING_VALUE: {
        const auto text = static_cast<std::string>(item);
        appendText(builder, text);
        return 32 + text.size();
      }
      case DataValue::INT_VALUE:
        append<arrow::Int64Builder>(builder, static_cast<int64_t>(item));
        return 32;
      case DataValue::DOUBLE_VALUE:
        append<arrow::DoubleBuilder>(builder, static_cast<double>(item));
        return 32;
      default:
        invalid("Unsupported typed metadata value");
    }
  }
  bool scalar(DataValue::DataType type)
  { return type == DataValue::STRING_VALUE || type == DataValue::INT_VALUE || type == DataValue::DOUBLE_VALUE; }
  std::shared_ptr<arrow::DataType> scalarType(DataValue::DataType type)
  {
    switch (type)
    {
      case DataValue::STRING_VALUE:
        return arrow::utf8();
      case DataValue::INT_VALUE:
        return arrow::int64();
      case DataValue::DOUBLE_VALUE:
        return arrow::float64();
      default:
        invalid("Typed metadata columns hold strings, integers or floating-point values");
    }
  }
  /// A metadata integer as the model holds it.
  long long metadataInteger(int64_t value)
  {
    if (value < std::numeric_limits<SignedSize>::min() || value > std::numeric_limits<SignedSize>::max())
      invalid("Metadata integer exceeds platform range");
    return static_cast<long long>(value);
  }
} // namespace
Size appendMetadata(arrow::ArrayBuilder& builder, const MetaInfoInterface& metadata, const Dictionary& dictionary)
{
  auto& list = static_cast<arrow::ListBuilder&>(builder);
  auto& entry = *static_cast<arrow::StructBuilder*>(list.value_builder());
  check(list.Append());
  Size bytes = 0;
  for (auto it = metadata.metaBegin(); it != metadata.metaEnd(); ++it)
    bytes += appendEntry(entry, dictionary.find(it->first, it->second), it->second);
  return bytes;
}
MetadataWriter::MetadataWriter(arrow::ArrayBuilder& list, std::vector<arrow::ArrayBuilder*> typed, const MetadataColumns& columns, Dictionary& dictionary):
    list_(&list),
    typed_(std::move(typed)),
    columns_(&columns),
    dictionary_(&dictionary),
    slots_(typed_.size(), nullptr),
    listed_(typed_.size(), 0)
{
  if (typed_.size() != columns.size()) invalid("Typed metadata builders do not match their columns");
}
Size MetadataWriter::append(const MetaInfoInterface& metadata)
{
  auto& list = static_cast<arrow::ListBuilder&>(*list_);
  auto& entry = *static_cast<arrow::StructBuilder*>(list.value_builder());
  check(list.Append());
  Size bytes = 0;
  for (auto it = metadata.metaBegin(); it != metadata.metaEnd(); ++it)
  {
    const Size column = columns_->find(it->first, it->second);
    if (column == MetadataColumns::npos)
    {
      bytes += appendEntry(entry, dictionary_->add(it->first, it->second), it->second);
      continue;
    }
    slots_[column] = &it->second;
    // The dictionary lists every descriptor of the run in the order of first occurrence (see MetadataColumns).
    if (! listed_[column])
    {
      dictionary_->add(it->first, it->second);
      listed_[column] = 1;
    }
  }
  for (Size column = 0; column < typed_.size(); ++column)
  {
    if (! slots_[column])
    {
      check(typed_[column]->AppendNull());
      continue;
    }
    bytes += appendTyped(*typed_[column], *slots_[column]);
    slots_[column] = nullptr;
  }
  return bytes;
}
MetadataReader::MetadataReader(const arrow::Array& list, std::vector<const arrow::Array*> typed, const MetadataColumns* columns):
    list_(&static_cast<const arrow::ListArray&>(list)),
    typed_(std::move(typed)),
    columns_(columns)
{
  if (typed_.size() != (columns_ ? columns_->size() : 0)) invalid("Typed metadata arrays do not match their columns");
  const auto& entries = static_cast<const arrow::StructArray&>(*list_->values());
  for (int f = 0; f < 7; ++f)
    fields_[f] = entries.field(f).get();
  for (int f = 4; f < 7; ++f)
    items_[f - 4] = static_cast<const arrow::ListArray&>(*fields_[f]).values().get();
}
Size MetadataReader::read(int64_t row, MetaInfoInterface& metadata, const Dictionary& dictionary) const
{
  if (list_->IsNull(row)) invalid("Null metadata list");
  const auto& entries = *list_->values();
  const int64_t first = list_->value_offset(row), end = first + list_->value_length(row);
  Size count = static_cast<Size>(end - first);
  for (const auto* typed : typed_)
    count += typed && ! typed->IsNull(row);
  if (! count) return 0;
  // Entries are collected with room for exactly these entries, then moved: values set one by one into a
  // container without that room would leave it with spare capacity.
  MetaInfoInterface values;
  values.reserveMetaValues(count);
  Size bytes = 0;
  for (int64_t i = first; i < end; ++i)
  {
    if (entries.IsNull(i)) invalid("Null metadata entry");
    const auto& descriptor = dictionary.at(number<arrow::UInt32Array>(*fields_[0], i));
    if (values.metaValueExists(descriptor.registry_index)) invalid("Duplicate metadata name in record");
    int active = descriptor.type == DataValue::EMPTY_VALUE ? 0 : static_cast<int>(descriptor.type) + 1;
    for (int f = 1; f < 7; ++f)
      if (fields_[f]->IsNull(i) == (f == active)) invalid("Metadata value does not match its descriptor type");
    bytes += 32;
    DataValue item;
    switch (descriptor.type)
    {
      case DataValue::STRING_VALUE: {
        auto value = text(*fields_[1], i);
        bytes += value.size();
        item = std::move(value);
        break;
      }
      case DataValue::INT_VALUE:
        item = metadataInteger(number<arrow::Int64Array>(*fields_[2], i));
        break;
      case DataValue::DOUBLE_VALUE:
        item = std::bit_cast<double>(number<arrow::UInt64Array>(*fields_[3], i));
        break;
      case DataValue::STRING_LIST: {
        const auto& values = static_cast<const arrow::ListArray&>(*fields_[4]);
        StringList target;
        for (int64_t n = values.value_offset(i), end = n + values.value_length(i); n < end; ++n)
        {
          target.push_back(text(*items_[0], n));
          bytes += target.back().size() + 8;
        }
        item = target;
        break;
      }
      case DataValue::INT_LIST: {
        const auto& values = static_cast<const arrow::ListArray&>(*fields_[5]);
        IntList target;
        for (int64_t n = values.value_offset(i), end = n + values.value_length(i); n < end; ++n)
        {
          const int64_t v = number<arrow::Int64Array>(*items_[1], n);
          if (v < std::numeric_limits<Int>::min() || v > std::numeric_limits<Int>::max()) invalid("Integer-list entry exceeds model range");
          target.push_back(static_cast<Int>(v));
        }
        bytes += target.size() * 8;
        item = target;
        break;
      }
      case DataValue::DOUBLE_LIST: {
        const auto& values = static_cast<const arrow::ListArray&>(*fields_[6]);
        DoubleList target;
        for (int64_t n = values.value_offset(i), end = n + values.value_length(i); n < end; ++n)
          target.push_back(std::bit_cast<double>(number<arrow::UInt64Array>(*items_[2], n)));
        bytes += target.size() * 8;
        item = target;
        break;
      }
      case DataValue::EMPTY_VALUE:
        break;
      default:
        invalid("Unsupported metadata value type");
    }
    item.setUnitType(descriptor.unit_type);
    item.setUnit(descriptor.unit);
    values.setMetaValue(descriptor.registry_index, item);
  }
  for (Size column = 0; column < typed_.size(); ++column)
  {
    const auto* typed = typed_[column];
    if (! typed || typed->IsNull(row)) continue;
    if (! columns_->resolved(column)) invalid("A typed metadata value has no descriptor in the metadata descriptors of its run");
    const auto& descriptor = columns_->descriptor(column);
    if (values.metaValueExists(descriptor.registry_index)) invalid("Duplicate metadata name in record");
    bytes += 32;
    DataValue item;
    switch (descriptor.type)
    {
      case DataValue::STRING_VALUE: {
        auto value = text(*typed, row);
        bytes += value.size();
        item = std::move(value);
        break;
      }
      case DataValue::INT_VALUE:
        item = metadataInteger(number<arrow::Int64Array>(*typed, row));
        break;
      case DataValue::DOUBLE_VALUE:
        item = number<arrow::DoubleArray>(*typed, row);
        break;
      default:
        invalid("Unsupported typed metadata value");
    }
    item.setUnitType(descriptor.unit_type);
    item.setUnit(descriptor.unit);
    values.setMetaValue(descriptor.registry_index, item);
  }
  if (metadata.isMetaEmpty()) metadata = std::move(values);
  else
    metadata.addMetaValues(values);
  return bytes;
}
void readMetadata(const arrow::Array& array, int64_t row, MetaInfoInterface& metadata, const Dictionary& dictionary)
{ MetadataReader(array).read(row, metadata, dictionary); }
Size metadataBytes(const MetaInfoInterface& metadata)
{
  Size size = 0;
  for (auto entry = metadata.metaBegin(); entry != metadata.metaEnd(); ++entry)
  {
    const auto& item = entry->second;
    size += 32;
    switch (item.valueType())
    {
      case DataValue::STRING_VALUE:
        size += static_cast<std::string>(item).size();
        break;
      case DataValue::STRING_LIST:
        for (const auto& s : item.toStringList())
          size += s.size() + 8;
        break;
      case DataValue::INT_LIST:
        size += item.toIntList().size() * 8;
        break;
      case DataValue::DOUBLE_LIST:
        size += item.toDoubleList().size() * 8;
        break;
      default:
        break;
    }
  }
  return size;
}
Json metadataJson(const MetaInfoInterface& metadata)
{
  Json out = Json::array();
  std::vector<std::string> names;
  metadata.getKeys(names);
  for (const auto& name : names)
  {
    validateText(name);
    const auto& v = metadata.getMetaValue(name);
    Json data;
    switch (v.valueType())
    {
      case DataValue::STRING_VALUE: {
        auto s = static_cast<std::string>(v);
        validateText(s);
        data = s;
        break;
      }
      case DataValue::INT_VALUE:
        data = static_cast<int64_t>(v);
        break;
      case DataValue::DOUBLE_VALUE:
        data = std::bit_cast<UInt64>(static_cast<double>(v));
        break;
      case DataValue::STRING_LIST: {
        auto strings = v.toStringList();
        for (const auto& s : strings)
          validateText(s);
        data = strings;
        break;
      }
      case DataValue::INT_LIST:
        data = v.toIntList();
        break;
      case DataValue::DOUBLE_LIST: {
        data = Json::array();
        for (double d : v.toDoubleList())
          data.push_back(std::bit_cast<UInt64>(d));
        break;
      }
      case DataValue::EMPTY_VALUE:
        break;
      default:
        invalid("Unsupported metadata value type");
    }
    out.push_back({{"name", name}, {"type", v.valueType()}, {"unit_type", v.getUnitType()}, {"unit", v.getUnit()}, {"value", std::move(data)}});
  }
  return out;
}
void readMetadataJson(const Json& json, MetaInfoInterface& metadata)
{
  if (! json.is_array()) invalid("Configuration metadata must be an array");
  std::set<std::string> names;
  for (const auto& entry : json)
  {
    const auto name = entry.at("name").get<std::string>();
    validateText(name);
    if (! names.insert(name).second) invalid("Duplicate configuration metadata key");
    const auto type = integer<unsigned>(entry.at("type"));
    const auto unit_type = integer<unsigned>(entry.at("unit_type"));
    if (unit_type > DataValue::OTHER) invalid("Unknown unit ontology");
    const auto& payload = entry.at("value");
    DataValue v;
    switch (type)
    {
      case DataValue::STRING_VALUE: {
        auto s = payload.get<std::string>();
        validateText(s);
        v = s;
        break;
      }
      case DataValue::INT_VALUE:
        v = static_cast<long long>(integer<int64_t>(payload));
        break;
      case DataValue::DOUBLE_VALUE:
        v = std::bit_cast<double>(integer<UInt64>(payload));
        break;
      case DataValue::STRING_LIST: {
        auto strings = payload.get<StringList>();
        for (const auto& s : strings)
          validateText(s);
        v = strings;
        break;
      }
      case DataValue::INT_LIST: {
        if (! payload.is_array()) invalid("Expected integer list");
        IntList values;
        for (const auto& i : payload)
          values.push_back(integer<Int>(i));
        v = values;
        break;
      }
      case DataValue::DOUBLE_LIST: {
        if (! payload.is_array()) invalid("Expected floating-point list");
        DoubleList values;
        for (const auto& d : payload)
          values.push_back(std::bit_cast<double>(integer<UInt64>(d)));
        v = values;
        break;
      }
      case DataValue::EMPTY_VALUE:
        if (! payload.is_null()) invalid("EMPTY_VALUE has a payload");
        break;
      default:
        invalid("Unknown configuration metadata type");
    }
    v.setUnitType(static_cast<DataValue::UnitType>(unit_type));
    v.setUnit(integer<Int32>(entry.at("unit")));
    metadata.setMetaValue(name, v);
  }
}
Json scoreJson(const ID::ScoreDefinition& s)
{
  return {{"name", s.name},
          {"accession", s.accession},
          {"higher_better", s.higher_better},
          {"scope", s.scope},
          {"software", s.software},
          {"software_version", s.software_version},
          {"parameters", metadataJson(s.parameters)},
          {"calibration", s.calibration},
          {"aggregation", s.aggregation}};
}
ID::ScoreDefinition readScoreJson(const Json& j)
{
  ID::ScoreDefinition s;
  s.name = j.at("name").get<std::string>();
  s.accession = j.at("accession").get<std::string>();
  s.higher_better = j.at("higher_better").get<bool>();
  unsigned scope = integer<unsigned>(j.at("scope"));
  if (scope > static_cast<unsigned>(ID::ScoreScope::OTHER)) invalid("Unknown score scope");
  s.scope = static_cast<ID::ScoreScope>(scope);
  s.software = j.at("software").get<std::string>();
  s.software_version = j.at("software_version").get<std::string>();
  readMetadataJson(j.at("parameters"), s.parameters);
  s.calibration = j.at("calibration").get<std::string>();
  s.aggregation = j.at("aggregation").get<std::string>();
  return s;
}

namespace
{
  /// Lower-case ASCII letters and digits; every run of other characters becomes one '_'.
  std::string columnWord(const std::string& text)
  {
    std::string word;
    for (const char c : text)
    {
      const char lower = (c >= 'A' && c <= 'Z') ? static_cast<char>(c - 'A' + 'a') : c;
      if ((lower >= 'a' && lower <= 'z') || (lower >= '0' && lower <= '9')) word += lower;
      else if (! word.empty() && word.back() != '_') word += '_';
    }
    if (! word.empty() && word.back() == '_') word.pop_back();
    return word;
  }
} // namespace
std::vector<std::string> scoreColumns(const std::vector<ID::ScoreDefinition>& scores)
{
  std::vector<std::string> names;
  for (const auto& score : scores)
  {
    const auto word = columnWord(score.name);
    names.push_back(word.empty() ? "score" : "score_" + word);
  }
  std::map<std::string, Size> counts;
  for (const auto& name : names)
    ++counts[name];
  for (Size i = 0; i < names.size(); ++i)
  {
    const auto producer = columnWord(scores[i].software);
    if (counts[names[i]] > 1 && ! producer.empty()) names[i] += "_" + producer;
  }
  std::set<std::string> used;
  for (auto& name : names)
  {
    auto unique = name;
    for (Size suffix = 2; ! used.insert(unique).second; ++suffix)
      unique = name + "_" + std::to_string(suffix);
    name = std::move(unique);
  }
  return names;
}

void MetadataColumns::count(const MetaInfoInterface& metadata)
{
  ++records_;
  for (auto entry = metadata.metaBegin(); entry != metadata.metaEnd(); ++entry)
  {
    const auto& item = entry->second;
    if (scalar(item.valueType())) ++counts_[Key {entry->first, item.valueType(), item.getUnitType(), item.getUnit()}];
  }
}
void MetadataColumns::choose()
{
  constexpr Size max_columns = 256;
  std::vector<std::pair<Size, Key>> frequent;
  for (const auto& [key, count] : counts_)
    if (count >= (records_ + 9) / 10) frequent.emplace_back(count, key);
  // the most frequent; equally frequent ones in key order
  std::stable_sort(frequent.begin(), frequent.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
  if (frequent.size() > max_columns) frequent.resize(max_columns);
  columns_.clear();
  for (const auto& [count, key] : frequent)
  {
    const auto& [index, type, unit_type, unit] = key;
    Column column;
    column.descriptor = {MetaInfoInterface::metaRegistry().getName(index), static_cast<DataValue::DataType>(type),
                         static_cast<DataValue::UnitType>(unit_type), unit, index};
    column.resolved = true;
    validateText(column.descriptor.name);
    columns_.push_back(std::move(column));
  }
  std::sort(columns_.begin(), columns_.end(), [](const Column& a, const Column& b) {
    const auto& x = a.descriptor;
    const auto& y = b.descriptor;
    return std::tie(x.name, x.type, x.unit_type, x.unit) < std::tie(y.name, y.type, y.unit_type, y.unit);
  });
  // Named as score columns; a name shared by several types or units is numbered.
  std::set<std::string> used;
  for (auto& column : columns_)
  {
    const auto word = columnWord(column.descriptor.name);
    const std::string name = word.empty() ? "meta" : "meta_" + word;
    column.name = name;
    for (Size suffix = 2; ! used.insert(column.name).second; ++suffix)
      column.name = name + "_" + std::to_string(suffix);
  }
  counts_.clear();
  records_ = 0;
  index_();
}
Json MetadataColumns::toJson() const
{
  Json out = Json::array();
  for (const auto& column : columns_)
  {
    const auto& d = column.descriptor;
    out.push_back({{"column", column.name}, {"name", d.name}, {"type", d.type}, {"unit_type", d.unit_type}, {"unit", d.unit}});
  }
  return out;
}
void MetadataColumns::load(const Json& columns)
{
  if (! columns.is_array()) invalid("Typed metadata columns must be an array");
  columns_.clear();
  for (const auto& entry : columns)
  {
    Column column;
    column.name = entry.at("column").get<std::string>();
    auto& d = column.descriptor;
    d.name = entry.at("name").get<std::string>();
    validateText(column.name);
    validateText(d.name);
    if (column.name.empty()) invalid("Empty typed metadata column name");
    const auto type = integer<unsigned>(entry.at("type"));
    const auto unit_type = integer<unsigned>(entry.at("unit_type"));
    if (type >= DataValue::SIZE_OF_DATATYPE || ! scalar(static_cast<DataValue::DataType>(type)) || unit_type > DataValue::OTHER)
      invalid("Typed metadata columns hold strings, integers or floating-point values of a known unit ontology");
    d.type = static_cast<DataValue::DataType>(type);
    d.unit_type = static_cast<DataValue::UnitType>(unit_type);
    d.unit = integer<Int32>(entry.at("unit"));
    columns_.push_back(std::move(column));
  }
  // Descriptors (name, type and unit) are unique, so no record can hold two columns of one descriptor.
  std::vector<std::tuple<std::string, unsigned, unsigned, Int32>> keys;
  for (const auto& column : columns_)
    keys.emplace_back(column.descriptor.name, column.descriptor.type, column.descriptor.unit_type, column.descriptor.unit);
  std::sort(keys.begin(), keys.end());
  if (std::adjacent_find(keys.begin(), keys.end()) != keys.end()) invalid("Duplicate typed metadata column descriptor");
  index_();
}
MetadataColumns MetadataColumns::resolve(const Dictionary& run) const
{
  MetadataColumns resolved = *this;
  for (auto& column : resolved.columns_)
  {
    auto& d = column.descriptor;
    const auto* listed = run.find(d.name, d.type, d.unit_type, d.unit);
    column.resolved = listed != nullptr;
    d.registry_index = listed ? listed->registry_index : 0;
  }
  resolved.index_();
  return resolved;
}
void MetadataColumns::index_()
{
  index_entries_.clear();
  for (Size column = 0; column < columns_.size(); ++column)
  {
    if (! columns_[column].resolved) continue;
    const auto& d = columns_[column].descriptor;
    index_entries_.emplace_back(Key {d.registry_index, d.type, d.unit_type, d.unit}, column);
  }
  std::sort(index_entries_.begin(), index_entries_.end());
  for (Size i = 1; i < index_entries_.size(); ++i)
    if (index_entries_[i].first == index_entries_[i - 1].first) invalid("Duplicate typed metadata column descriptor");
}
Size MetadataColumns::find(UInt registry_index, const DataValue& value) const
{
  if (index_entries_.empty()) return npos;
  const Key key {registry_index, value.valueType(), value.getUnitType(), value.getUnit()};
  const auto found = std::lower_bound(index_entries_.begin(), index_entries_.end(), key, [](const auto& entry, const Key& k) { return entry.first < k; });
  return found != index_entries_.end() && found->first == key ? found->second : npos;
}
std::vector<std::shared_ptr<arrow::Field>> MetadataColumns::fields() const
{
  std::vector<std::shared_ptr<arrow::Field>> fields;
  for (const auto& column : columns_)
    fields.push_back(arrow::field(column.name, scalarType(column.descriptor.type)));
  return fields;
}

TableWriter::TableWriter(const std::filesystem::path& path, std::shared_ptr<arrow::Schema> schema, const Options& options):
    schema_(std::move(schema)),
    options_(options)
{
  validateOptions(options_);
  if (options.output)
  {
    delegate_ = &options.output->acquire(path, schema_, options);
    physical_path_ = delegate_->physical_path_;
    start_ = delegate_->rows();
    partition_ = options.partition;
    validateText(partition_);
    return;
  }
  sink_ = value(arrow::io::FileOutputStream::Open(from_path(path)));
  parquet::WriterProperties::Builder properties_builder;
  properties_builder.compression(parquet::Compression::ZSTD);
  // Column and offset indexes let readers such as DuckDB skip pages, e.g. of other runs or out-of-range scores.
  properties_builder.enable_write_page_index();
  properties_builder.max_row_group_length(static_cast<int64_t>(options_.row_group_rows));
  // Floating-point dictionary equality can collapse -0/+0. Plain encoding keeps the
  // original bits while finite analytical columns remain directly queryable doubles.
  const auto preserve_float_bits = [&](const auto& self, const std::shared_ptr<arrow::DataType>& type, const std::string& path) -> void {
    if (type->id() == arrow::Type::DOUBLE || type->id() == arrow::Type::FLOAT) properties_builder.disable_dictionary(path);
    else if (type->id() == arrow::Type::STRUCT)
      for (const auto& field : type->fields())
        self(self, field->type(), path + "." + field->name());
    else if (type->id() == arrow::Type::LIST)
    {
      const auto& list = static_cast<const arrow::ListType&>(*type);
      self(self, list.value_type(), path + ".list.element");
      self(self, list.value_type(), path + ".list.item");
    }
  };
  for (const auto& field : schema_->fields())
    preserve_float_bits(preserve_float_bits, field->type(), field->name());
  auto properties = properties_builder.build();
  auto arrow_properties
    = parquet::ArrowWriterProperties::Builder().store_schema()->set_use_threads(options_.threads > 1)->set_executor(options_.executor.get())->build();
  writer_ = value(parquet::arrow::FileWriter::Open(*schema_, arrow::default_memory_pool(), sink_, properties, arrow_properties));
  for (const auto& field : schema_->fields())
  {
    // Key columns get a builder with exactly the declared int32 indices (see appendKey).
    if (field->type()->Equals(*keyType())) builders_.push_back(std::make_unique<arrow::StringDictionary32Builder>(arrow::default_memory_pool()));
    else builders_.push_back(value(arrow::MakeBuilder(field->type(), arrow::default_memory_pool())));
  }
}
TableWriter::~TableWriter() = default;
void TableWriter::finishRow(Size bytes)
{
  if (logical_closed_) invalid("Appending to a closed table slice");
  if (delegate_)
  {
    check(static_cast<arrow::StringDictionary32Builder&>(delegate_->column(schema_->num_fields())).Append(partition_));
    delegate_->finishRow(bytes + sizeof(Int32));
    ++total_;
    return;
  }
  if (bytes > options_.max_record_bytes) invalid("A record exceeds max_record_bytes");
  ++buffered_;
  ++total_;
  bytes_ += bytes;
  if (buffered_ >= options_.row_group_rows || bytes_ >= options_.row_group_bytes) flush_();
}
void TableWriter::flush_()
{
  if (! buffered_) return;
  std::vector<std::shared_ptr<arrow::Array>> arrays;
  for (auto& builder : builders_)
    arrays.push_back(value(builder->Finish()));
  auto batch = arrow::RecordBatch::Make(schema_, static_cast<int64_t>(buffered_), arrays);
  // The builders check types and nesting and appendText() every string, so a structural check suffices here.
  check(batch->Validate());
  if (options_.threads > 1)
  {
    // Parallel column encoding is supported by buffered row groups, not WriteTable.
    // This call waits for column work before builders are reused. Only the caller
    // thread operates the file writer; its workers use the operation's own pool.
    check(writer_->NewBufferedRowGroup());
    check(writer_->WriteRecordBatch(*batch));
  }
  else
  {
    auto table = value(arrow::Table::FromRecordBatches({batch}));
    check(writer_->WriteTable(*table, static_cast<int64_t>(buffered_)));
  }
  buffered_ = 0;
  bytes_ = 0;
}
void TableWriter::close()
{
  if (delegate_) { logical_closed_ = true; return; }
  if (! writer_) return;
  flush_();
  check(writer_->Close());
  writer_.reset();
  check(sink_->Close());
  sink_.reset();
}
Json TableWriter::reference() const
{
  return {{"path", physical_path_}, {"start", start_}, {"count", total_}, {"partition", partition_}};
}
TableWriter& WritePool::acquire(const std::filesystem::path& logical, const std::shared_ptr<arrow::Schema>& schema, const Options& options)
{
  const auto stem = from_path(logical.stem());
  auto physical = value(schema->AddField(schema->num_fields(), arrow::field(partitionColumn(stem), keyType(), false)));
  auto& writer = writers_[stem];
  if (writer && ! writer->schema_->Equals(*physical, false)) invalid("Conflicting schema for shared table: " + stem);
  if (!writer)
  {
    const auto filename = stem + ".parquet";
    Options standalone(options);
    standalone.output.reset();
    standalone.input.reset();
    writer = std::make_unique<TableWriter>(root_ / filename, physical, standalone);
    writer->physical_path_ = filename;
  }
  return *writer;
}
void WritePool::close()
{
  for (auto& [key, writer] : writers_) writer->close();
}
ReadPool::Entry::~Entry()
{
  reader.reset();
  if (source) (void) source->Close(); // nothing was written, so there is nothing to report
}
std::shared_ptr<ReadPool::Entry> ReadPool::open(const std::filesystem::path& path)
{
  // Bound cached decoded groups and open files.
  if (!files_.contains(from_path(path)) && files_.size() >= 16)
  {
    for (auto it = files_.begin(); it != files_.end() && files_.size() >= 16;)
    {
      if (it->second.use_count() == 1) it = files_.erase(it);
      else ++it;
    }
  }
  auto& entry = files_[from_path(path)];
  if (!entry)
  {
    entry = std::make_shared<Entry>();
    entry->source = value(arrow::io::ReadableFile::Open(from_path(path)));
    entry->reader = value(parquet::arrow::OpenFile(entry->source, arrow::default_memory_pool()));
    check(entry->reader->GetSchema(&entry->schema));
    const auto metadata = entry->reader->parquet_reader()->metadata();
    entry->starts.push_back(0);
    for (int i = 0; i < metadata->num_row_groups(); ++i)
    {
      // Row ranges come from file metadata; reject values that cannot describe real rows.
      const int64_t rows = metadata->RowGroup(i)->num_rows();
      if (rows < 0 || static_cast<UInt64>(rows) > std::numeric_limits<UInt64>::max() - entry->starts.back())
        invalid("Invalid Parquet row group size");
      entry->starts.push_back(entry->starts.back() + static_cast<UInt64>(rows));
    }
  }
  return entry;
}
TableReader::TableReader(const std::filesystem::path& root,
                         const Json& reference,
                         const std::shared_ptr<arrow::Schema>& expected,
                         const Options& options,
                         const std::vector<std::string>& columns):
    options_(options),
    expected_(expected),
    columns_(expected->num_fields(), nullptr)
{
  validateOptions(options);
  auto pool = options.input ? options.input : std::make_shared<ReadPool>();
  entry_ = pool->open(tablePath(root, reference.at("path").get<std::string>()));
  entry_->reader->set_use_threads(options_.threads > 1);
  start_ = integer<UInt64>(reference.at("start"));
  total_rows_ = integer<UInt64>(reference.at("count"));
  partition_ = reference.at("partition").get<std::string>();
  if (start_ > entry_->starts.back() || total_rows_ > entry_->starts.back() - start_) invalid("Table slice outside physical row range");
  end_ = start_ + total_rows_;
  id_column_ = partitionColumn(from_path(tablePath(root, reference.at("path").get<std::string>()).stem()));
  if (! sameSchema(*value(expected->AddField(expected->num_fields(), arrow::field(id_column_, keyType(), false))), *entry_->schema))
    invalid("Unexpected shared table schema");
  std::set<std::string> selected(columns.begin(), columns.end());
  for (const auto& name : selected)
    if (expected->GetFieldIndex(name) < 0) invalid("Unknown projected field " + name);
  selected.insert(id_column_);
  const auto* parquet_schema = entry_->reader->parquet_reader()->metadata()->schema();
  for (int i = 0; i < parquet_schema->num_columns(); ++i)
    if (columns.empty() || selected.contains(parquet_schema->Column(i)->path()->ToDotVector().front())) leaves_.push_back(i);
  if (total_rows_)
  {
    auto first = std::upper_bound(entry_->starts.begin(), entry_->starts.end(), start_);
    for (Size i = static_cast<Size>(first - entry_->starts.begin() - 1); i + 1 < entry_->starts.size() && entry_->starts[i] < end_; ++i)
      if (entry_->starts[i + 1] > entry_->starts[i]) groups_.push_back(static_cast<int>(i)); // zero-row groups hold no slice rows
  }
}
bool TableReader::next()
{
  ++row_;
  while (!batch_ || row_ >= batch_->num_rows())
  {
    if (batches_)
    {
      check(batches_->ReadNext(&batch_));
      row_ = 0;
      if (batch_ && batch_->num_rows())
      {
        bindColumns_();
        return true;
      }
      batches_.reset();
    }
    if (next_group_ == groups_.size()) return false;
    const int group = groups_[next_group_++];
    if (entry_->cached_group != group || entry_->cached_leaves != leaves_)
    {
      if (options_.threads > 1)
      {
        // The generator accepts an explicit executor, unlike ReadRowGroup. Consume
        // exactly one row group, with no readahead, to preserve the bounded cache.
        auto generate = value(entry_->reader->GetRecordBatchGenerator(entry_->reader, {group}, leaves_, options_.executor.get(), 0));
        std::vector<std::shared_ptr<arrow::RecordBatch>> decoded;
        while (auto batch = value(generate().result()))
          decoded.push_back(std::move(batch));
        entry_->cached_table = value(arrow::Table::FromRecordBatches(decoded));
      }
      else
      {
#if ARROW_VERSION_MAJOR >= 24
        entry_->cached_table = value(entry_->reader->ReadRowGroup(group, leaves_));
#else
        check(entry_->reader->ReadRowGroup(group, leaves_, &entry_->cached_table));
#endif
      }
      check(entry_->cached_table->ValidateFull());
      // Slicing beyond the decoded length aborts inside Arrow; the metadata must match the data.
      if (static_cast<UInt64>(entry_->cached_table->num_rows()) != entry_->starts[group + 1] - entry_->starts[group])
      {
        entry_->cached_table.reset();
        entry_->cached_group = -1;
        invalid("Parquet row group length disagrees with its metadata");
      }
      entry_->cached_group = group;
      entry_->cached_leaves = leaves_;
    }
    const auto start = std::max(start_, entry_->starts[group]);
    const auto end = std::min(end_, entry_->starts[group + 1]);
    table_ = entry_->cached_table->Slice(start - entry_->starts[group], end - start);
    // Validate the ownership column even for projections that omit payloads.
    for (const auto& chunk : table_->GetColumnByName(id_column_)->chunks())
      requireOwner(*chunk, partition_);
    batches_ = std::make_unique<arrow::TableBatchReader>(table_);
    Size batch_rows = options_.batch_rows;
    const auto metadata = entry_->reader->parquet_reader()->metadata()->RowGroup(group);
    long double bytes = 0;
    for (int leaf : leaves_) bytes += metadata->ColumnChunk(leaf)->total_uncompressed_size();
    if (bytes > 0 && metadata->num_rows() > 0)
      batch_rows = std::min(batch_rows, std::max<Size>(1, static_cast<Size>(static_cast<long double>(options_.batch_bytes) * metadata->num_rows() / bytes)));
    batches_->set_chunksize(static_cast<int64_t>(batch_rows));
  }
  return true;
}
bool TableReader::nextBatch()
{
  if (batch_) row_ = batch_->num_rows() - 1;
  return next();
}
void TableReader::bindColumns_()
{
  // Resolve projections and struct fields once per batch, not once per field of every PSM.
  ++batch_count_;
  children_.resize(columns_.size());
  for (int i = 0; i < expected_->num_fields(); ++i)
  {
    const int index = batch_->schema()->GetFieldIndex(expected_->field(i)->name());
    columns_[i] = index < 0 ? nullptr : batch_->column(index).get();
    auto& children = children_[i];
    children.clear();
    if (! columns_[i]) continue;
    const arrow::Array* items = columns_[i];
    if (items->type_id() == arrow::Type::LIST) items = static_cast<const arrow::ListArray&>(*items).values().get();
    if (items->type_id() != arrow::Type::STRUCT) continue;
    const auto& entries = static_cast<const arrow::StructArray&>(*items);
    for (int f = 0; f < entries.num_fields(); ++f)
      children.push_back(entries.field(f).get());
  }
}
const arrow::Array& TableReader::column(Size index) const
{
  const auto* array = columns_.at(index);
  if (! array) invalid("Requested unprojected column " + expected_->field(static_cast<int>(index))->name());
  return *array;
}
const arrow::Array& TableReader::column(const std::string& name) const
{
  auto array = batch_->GetColumnByName(name);
  if (! array) invalid("Requested unprojected column " + name);
  return *array;
}
bool TableReader::hasColumn(const std::string& name) const
{ return batch_ && batch_->schema()->GetFieldIndex(name) >= 0; }
Size BoundMetadata::read(const TableReader& reader, MetaInfoInterface& metadata, const Dictionary& dictionary)
{
  if (! reader.hasColumn(column_)) return 0;
  if (batch_ != reader.batch())
  {
    std::vector<const arrow::Array*> typed;
    if (typed_)
      for (Size i = 0; i < typed_->size(); ++i)
        typed.push_back(reader.hasColumn(column_ + 1 + i) ? &reader.column(column_ + 1 + i) : nullptr);
    reader_ = MetadataReader(reader.column(column_), std::move(typed), typed_);
    batch_ = reader.batch();
  }
  return reader_.read(reader.row(), metadata, dictionary);
}
} // namespace OpenMS::Internal::IdentificationDataIO
