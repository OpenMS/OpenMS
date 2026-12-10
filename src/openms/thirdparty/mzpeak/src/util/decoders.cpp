/*

This file is part of the mzpeak project.  It is subject to the license
specified in the LICENSE file which can be found in the top-level
directory of this repository.

*/

#include "mzpeak/util/decoders.h"
#include "mzpeak/util/numpress.h"

namespace MzPeak::Util::Decoders {

/******************************************************************************/
std::size_t guess_array_length(const Schema::Column& column,
                               const std::shared_ptr<arrow::Array>& ary)
{
  std::optional<Numpress::Type> numpress = column.second->possibly_numpress();

  auto count = [&numpress](int64_t length) -> std::size_t {
    if (numpress.has_value()) {
      return Numpress::decoding_space_needed(length, numpress.value());
    } else {
      return static_cast<std::size_t>(length);
    }
  };

  // The length value_slice() would give each element, without building the
  // slice (OpenMS local change: an ArrayData and an Array per chunk).
  auto for_list = [&]<typename T>(const std::shared_ptr<T>& list) -> std::size_t {
    std::size_t size = {};
    const int64_t values = list->values()->length();

    for (int64_t index : std::views::iota(0, list->length())) {
      if (list->IsValid(index)) {
        const int64_t offset = list->value_offset(index);
        if (offset >= 0 && offset <= values) {
          size += count(std::min<int64_t>(values - offset, list->value_length(index)));
        } else {
          size += count(list->value_slice(index)->length());
        }
      }
    }

    return size;
  };

  auto type = ary->type_id();

  if (type == arrow::Type::LIST) {
    return for_list(std::static_pointer_cast<arrow::ListArray>(ary));
  } else if (type == arrow::Type::FIXED_SIZE_LIST) {
    return for_list(std::static_pointer_cast<arrow::FixedSizeListArray>(ary));
  } else if (type == arrow::Type::LARGE_LIST) {
    return for_list(std::static_pointer_cast<arrow::LargeListArray>(ary));
  } else if (type == arrow::Type::LIST_VIEW) {
    return for_list(std::static_pointer_cast<arrow::ListViewArray>(ary));
  } else if (type == arrow::Type::LARGE_LIST_VIEW) {
    return for_list(std::static_pointer_cast<arrow::LargeListViewArray>(ary));
  } else {
    return count(ary->length());
  }
}

} // namespace MzPeak::Util::Decoders
