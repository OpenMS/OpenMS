// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------
#pragma once

// The benchmarks exchange Arrow data with libOpenMS through the Arrow C data and stream interfaces
// (https://arrow.apache.org/docs/format/CDataInterface.html), as pyOpenMS does, so that they need no
// Arrow library of their own: all Arrow C++ code stays in libOpenMS. The structures are those of the
// specification, guarded as it prescribes.

#include <algorithm>
#include <cerrno>
#include <cstdint>
#include <cstring>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#ifndef ARROW_C_DATA_INTERFACE
#define ARROW_C_DATA_INTERFACE
#define ARROW_FLAG_DICTIONARY_ORDERED 1
#define ARROW_FLAG_NULLABLE 2
#define ARROW_FLAG_MAP_KEYS_SORTED 4
struct ArrowSchema
{
  const char* format;
  const char* name;
  const char* metadata;
  int64_t flags;
  int64_t n_children;
  struct ArrowSchema** children;
  struct ArrowSchema* dictionary;
  void (*release)(struct ArrowSchema*);
  void* private_data;
};
struct ArrowArray
{
  int64_t length;
  int64_t null_count;
  int64_t offset;
  int64_t n_buffers;
  int64_t n_children;
  const void** buffers;
  struct ArrowArray** children;
  struct ArrowArray* dictionary;
  void (*release)(struct ArrowArray*);
  void* private_data;
};
#endif
#ifndef ARROW_C_STREAM_INTERFACE
#define ARROW_C_STREAM_INTERFACE
struct ArrowArrayStream
{
  int (*get_schema)(struct ArrowArrayStream*, struct ArrowSchema* out);
  int (*get_next)(struct ArrowArrayStream*, struct ArrowArray* out);
  const char* (*get_last_error)(struct ArrowArrayStream*);
  void (*release)(struct ArrowArrayStream*);
  void* private_data;
};
#endif

namespace ArrowC
{
/// A schema or array received from a producer; released when it goes out of scope.
struct Schema
{
  ArrowSchema value {};
  Schema() = default;
  Schema(const Schema&) = delete;
  Schema& operator=(const Schema&) = delete;
  ~Schema()
  {
    if (value.release) value.release(&value);
  }
};
struct Batch
{
  ArrowArray value {};
  Batch() = default;
  Batch(const Batch&) = delete;
  Batch& operator=(const Batch&) = delete;
  ~Batch()
  {
    if (value.release) value.release(&value);
  }
};

inline void check(ArrowArrayStream& stream, int code)
{
  if (! code) return;
  const char* message = stream.get_last_error ? stream.get_last_error(&stream) : nullptr;
  throw std::runtime_error("Arrow stream error: " + std::string(message ? message : std::to_string(code)));
}
inline void schema(ArrowArrayStream& stream, Schema& out)
{ check(stream, stream.get_schema(&stream, &out.value)); }
/// The next batch (a struct array, one child per column); false at the end of the stream.
inline bool next(ArrowArrayStream& stream, Batch& out)
{
  if (out.value.release) out.value.release(&out.value);
  check(stream, stream.get_next(&stream, &out.value));
  return out.value.release != nullptr;
}

/// The index of the top-level column @p name.
inline int64_t column(const ArrowSchema& schema, const std::string& name)
{
  for (int64_t i = 0; i < schema.n_children; ++i)
    if (name == schema.children[i]->name) return i;
  throw std::runtime_error("Missing Arrow column " + name);
}
inline void requireFormat(const ArrowSchema& schema, int64_t column, const char* format)
{
  if (std::strcmp(schema.children[column]->format, format) != 0)
    throw std::runtime_error(std::string("Unexpected Arrow type of column ") + schema.children[column]->name + ": " + schema.children[column]->format);
}

/// Row @p row of a column of a batch, as an index into the column's buffers: the offsets of the batch (a struct
/// array) and of its child add up.
inline int64_t position(const ArrowArray& batch, const ArrowArray& column, int64_t row)
{ return batch.offset + column.offset + row; }
inline bool valid(const ArrowArray& batch, const ArrowArray& column, int64_t row)
{
  const auto* bits = static_cast<const uint8_t*>(column.buffers[0]);
  if (! bits || column.null_count == 0) return true;
  const auto i = position(batch, column, row);
  return (bits[i >> 3] >> (i & 7)) & 1;
}
template<class T>
T value(const ArrowArray& batch, const ArrowArray& column, int64_t row)
{ return static_cast<const T*>(column.buffers[1])[position(batch, column, row)]; }

/// Entry @p i of a utf8 array (e.g. the dictionary of a dictionary-encoded column).
inline std::string text(const ArrowArray& strings, int64_t i)
{
  const auto* offsets = static_cast<const int32_t*>(strings.buffers[1]) + strings.offset;
  const auto* data = static_cast<const char*>(strings.buffers[2]);
  return std::string(data + offsets[i], data + offsets[i + 1]);
}

/// The run UUID of row @p row of a dictionary-encoded run_uuid column (any integer index type).
inline std::string dictionaryText(const ArrowSchema& field, const ArrowArray& batch, const ArrowArray& column, int64_t row)
{
  if (! column.dictionary) throw std::runtime_error(std::string("Column ") + field.name + " is not dictionary-encoded");
  int64_t index = 0;
  switch (field.format[0])
  {
    case 'c': index = value<int8_t>(batch, column, row); break;
    case 'C': index = value<uint8_t>(batch, column, row); break;
    case 's': index = value<int16_t>(batch, column, row); break;
    case 'S': index = value<uint16_t>(batch, column, row); break;
    case 'i': index = value<int32_t>(batch, column, row); break;
    case 'I': index = value<uint32_t>(batch, column, row); break;
    case 'l': index = value<int64_t>(batch, column, row); break;
    case 'L': index = static_cast<int64_t>(value<uint64_t>(batch, column, row)); break;
    default: throw std::runtime_error(std::string("Unexpected dictionary index type ") + field.format);
  }
  return text(*column.dictionary, index);
}

/// The value of key @p key in the metadata of a schema (empty if there is none): int32 count, then length-prefixed
/// keys and values, in native byte order.
inline std::string metadata(const ArrowSchema& schema, const std::string& key)
{
  if (! schema.metadata) return {};
  const char* p = schema.metadata;
  const auto read = [&p] {
    int32_t n;
    std::memcpy(&n, p, sizeof n);
    p += sizeof n;
    return n;
  };
  for (int32_t pairs = read(); pairs > 0; --pairs)
  {
    const int32_t key_length = read();
    const std::string found(p, p + key_length);
    p += key_length;
    const int32_t value_length = read();
    if (found == key) return std::string(p, p + value_length);
    p += value_length;
  }
  return {};
}

/// Columns of a patch for IdentificationDataArrow::applyPatch(): the keys run_uuid (dictionary-encoded) and match_id,
/// and one float64 value column. No value is null.
struct KeyedValues
{
  std::string value_column;
  std::vector<std::string> dictionary; ///< Run UUIDs
  std::vector<int32_t> runs;           ///< Per row, the index of its run UUID in dictionary
  std::vector<uint64_t> match_ids;
  std::vector<double> values;
};

namespace Detail
{
  /// The values of a stream with the dictionary as a utf8 array, shared by the stream and its batches.
  struct Shared
  {
    KeyedValues columns;
    std::vector<int32_t> offsets {0};
    std::string characters;
  };
  // Children and dictionaries belong to their parent, whose release callback frees them.
  inline void releaseOwnedSchema(ArrowSchema* schema)
  { schema->release = nullptr; }
  inline void releaseOwnedArray(ArrowArray* array)
  { array->release = nullptr; }

  struct SchemaData
  {
    std::string value_column;
    ArrowSchema children[3] {};
    ArrowSchema* pointers[3] {};
    ArrowSchema dictionary {};
  };
  inline void releaseSchema(ArrowSchema* schema)
  {
    auto* data = static_cast<SchemaData*>(schema->private_data);
    delete data;
    schema->release = nullptr;
  }
  inline void field(ArrowSchema& out, const char* format, const char* name, ArrowSchema* dictionary)
  {
    out = {format, name, nullptr, 0, 0, nullptr, dictionary, releaseOwnedSchema, nullptr};
  }
  inline void exportSchema(const Shared& shared, ArrowSchema* out)
  {
    auto* data = new SchemaData;
    data->value_column = shared.columns.value_column;
    field(data->dictionary, "u", "", nullptr);
    field(data->children[0], "i", "run_uuid", &data->dictionary);
    field(data->children[1], "L", "match_id", nullptr);
    field(data->children[2], "g", data->value_column.c_str(), nullptr);
    for (int i = 0; i < 3; ++i)
      data->pointers[i] = &data->children[i];
    *out = {"+s", "", nullptr, 0, 3, data->pointers, nullptr, releaseSchema, data};
  }

  struct BatchData
  {
    std::shared_ptr<const Shared> shared;
    ArrowArray children[3] {};
    ArrowArray* pointers[3] {};
    ArrowArray dictionary {};
    const void* parent_buffers[1] {nullptr};
    const void* child_buffers[3][2] {};
    const void* dictionary_buffers[3] {};
  };
  inline void releaseBatch(ArrowArray* array)
  {
    delete static_cast<BatchData*>(array->private_data);
    array->release = nullptr;
  }
  /// Rows [@p begin, @p end) as a struct array; the buffers point into the shared columns.
  inline void exportBatch(const std::shared_ptr<const Shared>& shared, int64_t begin, int64_t end, ArrowArray* out)
  {
    auto* data = new BatchData;
    data->shared = shared;
    const auto& columns = shared->columns;
    const int64_t rows = end - begin;
    data->dictionary_buffers[1] = shared->offsets.data();
    data->dictionary_buffers[2] = shared->characters.data();
    data->dictionary = {static_cast<int64_t>(columns.dictionary.size()), 0, 0, 3, 0, data->dictionary_buffers, nullptr, nullptr, releaseOwnedArray, nullptr};
    const void* values[3] = {columns.runs.data() + begin, columns.match_ids.data() + begin, columns.values.data() + begin};
    for (int i = 0; i < 3; ++i)
    {
      data->child_buffers[i][1] = values[i];
      data->children[i] = {rows, 0, 0, 2, 0, data->child_buffers[i], nullptr, i == 0 ? &data->dictionary : nullptr, releaseOwnedArray, nullptr};
      data->pointers[i] = &data->children[i];
    }
    *out = {rows, 0, 0, 1, 3, data->parent_buffers, data->pointers, nullptr, releaseBatch, data};
  }

  struct StreamData
  {
    std::shared_ptr<const Shared> shared;
    int64_t batch_rows = 0;
    int64_t next = 0;
    std::string error;
  };
  inline int getSchema(ArrowArrayStream* stream, ArrowSchema* out)
  {
    auto* data = static_cast<StreamData*>(stream->private_data);
    try
    {
      exportSchema(*data->shared, out);
      return 0;
    }
    catch (const std::exception& error)
    {
      data->error = error.what();
      return ENOMEM;
    }
  }
  inline int getNext(ArrowArrayStream* stream, ArrowArray* out)
  {
    auto* data = static_cast<StreamData*>(stream->private_data);
    const auto rows = static_cast<int64_t>(data->shared->columns.runs.size());
    if (data->next >= rows)
    {
      out->release = nullptr; // end of the stream
      return 0;
    }
    try
    {
      const auto end = std::min(rows, data->next + data->batch_rows);
      exportBatch(data->shared, data->next, end, out);
      data->next = end;
      return 0;
    }
    catch (const std::exception& error)
    {
      data->error = error.what();
      return ENOMEM;
    }
  }
  inline const char* lastError(ArrowArrayStream* stream)
  {
    const auto& error = static_cast<StreamData*>(stream->private_data)->error;
    return error.empty() ? nullptr : error.c_str();
  }
  inline void releaseStream(ArrowArrayStream* stream)
  {
    delete static_cast<StreamData*>(stream->private_data);
    stream->release = nullptr;
  }
} // namespace Detail

/// Exports @p columns into the empty stream @p out as batches of up to @p batch_rows rows; the stream owns the values.
inline void exportStream(KeyedValues columns, int64_t batch_rows, ArrowArrayStream* out)
{
  if (columns.match_ids.size() != columns.runs.size() || columns.values.size() != columns.runs.size())
    throw std::invalid_argument("Patch columns differ in length");
  auto shared = std::make_shared<Detail::Shared>();
  shared->columns = std::move(columns);
  for (const auto& uuid : shared->columns.dictionary)
  {
    shared->characters += uuid;
    shared->offsets.push_back(static_cast<int32_t>(shared->characters.size()));
  }
  auto* data = new Detail::StreamData {std::move(shared), batch_rows, 0, {}};
  *out = {Detail::getSchema, Detail::getNext, Detail::lastError, Detail::releaseStream, data};
}
} // namespace ArrowC
