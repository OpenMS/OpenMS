// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Mathias Walzer $
// $Authors: $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/CONCEPT/Colorizer.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CONCEPT/Macros.h>
#include <OpenMS/CONCEPT/Types.h>
#include <OpenMS/config.h>
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <utility>

namespace OpenMS
{

/**
  @brief A two-dimensional distance matrix, similar to OpenMS::Matrix

  Similar to OpenMS::Matrix, but contains only elements above the main
  diagonal, hence translating access with operator(,) for elements of above
  the main diagonal to corresponding elements below the main diagonal and
  returning 0 for requested elements in the main diagonal, since
  self-distance is assumed to be 0. Keeps track of the minimal element in the
  Matrix with OpenMS::DistanceMatrix::min_element_ if only for setting a
  value OpenMS::DistanceMatrix::setValue is used. Other
  OpenMS::DistanceMatrix altering methods may require a manual update by call
  of OpenMS::DistanceMatrix::updateMinElement, see the respective methods
  documentation.

  @ingroup Datastructures
*/
template<typename Value>
class DistanceMatrix
{
public:
  ///@name STL compliance type definitions
  //@{
  typedef Value value_type;
  //@}

  ///@name OpenMS compliance type definitions
  //@{
  typedef Size SizeType;
  typedef value_type ValueType;
  //@}

  /** @brief default constructor

  */
  DistanceMatrix() = default;

  /**
    @brief detailed constructor

    @param[in] dimensionsize the number of rows (and therewith cols)
    @param[in] value DistanceMatrix will be filled with this element (main diagonal will still "hold" only zeros)
    @throw Exception::OutOfMemory if requested dimensionsize is to big to fit into memory
  */
  DistanceMatrix(SizeType dimensionsize, Value value = Value())
  {
    reset_(dimensionsize, value);
  }

  /**
    @brief copy constructor

    @param[in] source  this DistanceMatrix will be copied
    @throw Exception::OutOfMemory if requested dimensionsize is to big to fit into memory
  */
  DistanceMatrix(const DistanceMatrix& source):
      min_element_(source.min_element_)
  {
    allocate_(source.dimensionsize_);
    for (SizeType i = 1; i < dimensionsize_; ++i)
    {
      std::copy(source.matrix_[i], source.matrix_[i] + i, matrix_[i]);
    }
  }

  /// destructor
  ~DistanceMatrix()
  {
    clear();
  }

  /**
    @brief gets a value at a given position (read only):

    @param[in] i the i-th row
    @param[in] j the j-th col
  */
  const ValueType operator()(SizeType i, SizeType j) const
  {
    return getValue(i, j);
  }

  /**
    @brief gets a value at a given position (read only):

    @param[in] i the i-th row
    @param[in] j the j-th col
  */
  ValueType operator()(SizeType i, SizeType j)
  {
    return getValue(i, j);
  }

  /**
    @brief gets a value at a given position:

    @param[in] i the i-th row
    @param[in] j the j-th col
    @throw Exception::OutOfRange if given coordinates are out of range
  */
  const ValueType getValue(SizeType i, SizeType j) const
  {
    // elements on main diagonal are not stored and assumed to be 0
    if (!normalizeIndices_(i, j)) { return 0; }
    return matrix_[i][j];
  }

  /**
    @brief gets a value at a given position:

    @param[in] i the i-th row
    @param[in] j the j-th col
    @throw Exception::OutOfRange if given coordinates are out of range
  */
  ValueType getValue(SizeType i, SizeType j)
  {
    return std::as_const(*this).getValue(i, j);
  }

  /**
    @brief sets a value at a given position:

    @param[in] i the i-th row
    @param[in] j the j-th col
    @param[in] value the set-value
    @throw Exception::OutOfRange if given coordinates are out of range
  */
  void setValue(SizeType i, SizeType j, ValueType value)
  {
    // elements on main diagonal are not stored and assumed to be 0
    if (!normalizeIndices_(i, j)) { return; }
    // Writing any cell other than the current minimum can only introduce a new (smaller)
    // minimum (issue #9488, DATA-24). Overwriting the minimum cell with a larger value
    // invalidates it and requires a full rescan.
    // Compare against the stored minimum in place (no local copy), so ValueType only needs to be copy-assignable.
    if (i != min_element_.first || j != min_element_.second)
    {
      matrix_[i][j] = value;
      if (value < matrix_[min_element_.first][min_element_.second]) { min_element_ = std::make_pair(i, j); }
    }
    else
    {
      const bool min_increases = !(value <= matrix_[i][j]);
      matrix_[i][j] = value;
      if (min_increases) { updateMinElement(); }
    }
  }

  /**
    @brief sets a value at a given position:

    @param[in] i the i-th row
    @param[in] j the j-th col
    @param[in] value the set-value
    @throw Exception::OutOfRange if given coordinates are out of range

    possible invalidation of min_element_ - make sure to update before further usage of matrix
  */
  void setValueQuick(SizeType i, SizeType j, ValueType value)
  {
    // elements on main diagonal are not stored and assumed to be 0
    if (normalizeIndices_(i, j)) { matrix_[i][j] = value; }
  }

  /// reset all
  void clear()
  {
    for (SizeType i = 1; i < init_size_; i++)
    {
      delete[] matrix_[i];
    }
    delete[] matrix_;
    matrix_ = nullptr;
    min_element_ = std::make_pair(0, 0);
    dimensionsize_ = 0;
    init_size_ = 0;
  }

  /**
    @brief resizing the container

    @param[in] dimensionsize the desired number of rows (and therewith cols)
    @param[in] value which the matrix will be filled with
    @throw Exception::OutOfMemory thrown if size of DistanceMatrix requested does not fit into memory

    invalidates all content
  */
  void resize(SizeType dimensionsize, Value value = Value())
  {
    reset_(dimensionsize, value);
  }

  /**
    @brief reduces DistanceMatrix by one dimension. first the jth row, then jth column

    @param[in] j the jth row (and therewith also jth col) to be removed
    @throw Exception::OutOfRange if @p j is grater than the greatest row number

    May invalidates min_element_, make sure to update min_element_ if necessary before used
  */
  void reduce(SizeType j)
  {
    if (j >= dimensionsize_) { throw Exception::OutOfRange(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION); }
    // delete row j and therefor overwrite with row j+1 and iterate like this to last row
    for (SizeType i = j + 1; i < dimensionsize_; ++i)
    {
      // left out in the copy is each rows jth element, pointer working here as iterators just fine
      std::copy(matrix_[i] + j + 1, matrix_[i] + i, std::copy(matrix_[i], matrix_[i] + j, matrix_[i - 1]));
    }
    // last row is freed and the pointer set to NULL (outer array's size is not changed)
    --dimensionsize_;
    delete[] matrix_[dimensionsize_];
    matrix_[dimensionsize_] = nullptr;
  }

  /// gives the number of rows (i.e. number of columns)
  SizeType dimensionsize() const
  {
    return dimensionsize_;
  }

  /**
    @brief keep track of the actual minimum element after altering the matrix

    @throw Exception::OutOfRange thrown if there is no element to access
  */
  void updateMinElement()
  {
    min_element_ = std::make_pair(1, 0);
    if (dimensionsize_ < 1) { throw Exception::OutOfRange(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION); }
    for (SizeType r = 2; r < dimensionsize_; ++r)
    {
      const ValueType* row_min = std::min_element(matrix_[r], matrix_[r] + r);
      if (*row_min < matrix_[min_element_.first][min_element_.second]) { min_element_ = std::make_pair(r, row_min - matrix_[r]); }
    }
  }

  /**
    @brief Equality comparator.

    Matrices of different sizes always compare unequal (returns false).
  */
  bool operator==(DistanceMatrix<ValueType> const& rhs) const
  {
    if (dimensionsize_ != rhs.dimensionsize_) { return false; }
    for (Size i = 1; i < dimensionsize_; ++i)
    {
      if (!std::equal(matrix_[i], matrix_[i] + i, rhs.matrix_[i])) { return false; }
    }
    return true;
  }

  /**
    @brief Indexpair of minimal element

    @throw Exception::OutOfRange thrown if there is no element to access
  */
  std::pair<SizeType, SizeType> getMinElementCoordinates() const
  {
    if (dimensionsize_ == 0) { throw Exception::OutOfRange(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION); }
    return min_element_;
  }

protected:
  /// sparse element not to be included in base container
  ValueType** matrix_ = nullptr;
  /// number of actually stored rows
  SizeType init_size_ = 0; // actual size of outer array
  /// number of accessibly stored rows (i.e. number of columns)
  SizeType dimensionsize_ = 0; // number of virtual elements: ((dimensionsize-1)*(dimensionsize))/2
  /// index of minimal element(i.e. number in underlying SparseVector)
  std::pair<SizeType, SizeType> min_element_{0, 0};

private:
  /// not assignable
  DistanceMatrix& operator=(const DistanceMatrix& rhs) = delete;

  /// allocates @p n rows (row i holds i elements; row 0 stays empty) without initializing their values
  void allocate_(SizeType n)
  {
    matrix_ = new ValueType*[n](); // value-initialized, i.e. all row pointers start as nullptr
    init_size_ = n;
    dimensionsize_ = n;
    for (SizeType i = 1; i < n; ++i)
    {
      matrix_[i] = new ValueType[i];
    }
  }

  /// frees all content, then allocates @p n rows filled with @p value (@p value is taken by reference so Value need not be copy-constructible)
  void reset_(SizeType n, const Value& value)
  {
    clear();
    allocate_(n);
    for (SizeType i = 1; i < dimensionsize_; ++i)
    {
      std::fill_n(matrix_[i], i, value);
    }
    min_element_ = std::make_pair(1, 0);
  }

  /**
    @brief Validates (i, j) and maps it into the stored lower triangle (i > j).

    @throw Exception::OutOfRange if given coordinates are out of range
    @return false for elements on the main diagonal (not stored, assumed to be 0)
  */
  bool normalizeIndices_(SizeType& i, SizeType& j) const
  {
    if (i >= dimensionsize_ || j >= dimensionsize_) { throw Exception::OutOfRange(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION); }
    if (i == j) { return false; }
    if (i < j) { std::swap(i, j); }
    return true;
  }

}; // class DistanceMatrix

/**
  @brief Print the contents to a stream (and colors the diagonal, if the stream is cout/cerr)

  @relatesalso DistanceMatrix
*/
template<typename Value>
std::ostream& operator<<(std::ostream& os, const DistanceMatrix<Value>& matrix)
{
  using SizeType = typename DistanceMatrix<Value>::SizeType;

  // we need to print a square matrix. So we set the width
  //std::ios_base::fmtflags flag_backup = os.setf(std::ios::scientific); // 'scientific' messes with the width; don't do it
  std::streamsize precision_backup = os.precision(6); // we could go with `writtenDigits<Value>(Value())`, but it becomes unreadable...
  auto width_backup = os.width(8);

  for (SizeType i = 0; i < matrix.dimensionsize(); ++i)
  {
    for (SizeType j = 0; j < matrix.dimensionsize(); ++j)
    {
      if (i == j)
      { // color the diagonal in red (conditional, see Colorizer)
        os << red(matrix(i, j)) << '\t';
      }
      else 
      {
        os << matrix(i, j) << '\t';
      }
    }
    os << '\n';
  }
  //os.flags(flag_backup);
  os.precision(precision_backup);
  os.width(width_backup);
  return os;
}

} // namespace OpenMS
