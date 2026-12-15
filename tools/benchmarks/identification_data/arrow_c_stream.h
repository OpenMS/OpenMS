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

#include <cstdint>
#include <cstring>
#include <stdexcept>
#include <string>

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
} // namespace ArrowC
