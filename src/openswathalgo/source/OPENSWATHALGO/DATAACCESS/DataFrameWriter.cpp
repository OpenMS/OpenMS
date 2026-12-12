// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Witold Wolski $
// --------------------------------------------------------------------------

#include <OpenMS/OPENSWATHALGO/DATAACCESS/DataFrameWriter.h>

#include <filesystem>
#include <iostream>
#include <iomanip>
#include <string>
#include <system_error>

namespace OpenSwath
{
  namespace
  {
    // UTF-8 file name -> path, as OpenMS::to_path() does (OpenMS/SYSTEM/PathUtils.h is not available to
    // OpenSwathAlgo). std::filesystem::path(std::string) would use the ANSI code page on Windows.
    std::filesystem::path toPath(const std::string& s)
    {
#ifdef _WIN32
      try
      {
        return std::filesystem::path(std::u8string(reinterpret_cast<const char8_t*>(s.data()), s.size()));
      }
      catch (const std::system_error&)
      {
        // not valid UTF-8 (e.g. a name in the ANSI code page): let Windows use the current code page
        return std::filesystem::path(s);
      }
#else
      return std::filesystem::path(std::u8string(reinterpret_cast<const char8_t*>(s.data()), s.size()));
#endif
    }
  }

  IDataFrameWriter::~IDataFrameWriter()
  {
  }

  DataMatrix::DataMatrix() :
    colnames_(), rownames_(), store_()
  {
  }

  void DataMatrix::store(const std::string& rowname,
                         const std::vector<double>& values)
  {
    rownames_.push_back(rowname);
    store_.push_back(values);
  }

  void DataMatrix::colnames(const std::vector<std::string>& colnames)
  {
    colnames_ = colnames;
  }

  CSVWriter::CSVWriter(std::string filename) :
    sep_("\t"), eol_("\n")
  {
    file_stream_.open(toPath(filename));
  }

  void CSVWriter::store(const std::string& rowname,
                        const std::vector<double>& values)
  {
    file_stream_ << rowname;
    file_stream_ << sep_;
    std::size_t ncol = values.size();
    for (size_t i = 0; i < ncol; ++i)
    {
      file_stream_ << std::setprecision(5) << values[i];
      if (i < (ncol - 1))
      {
        file_stream_ << sep_;
      }
    }
    file_stream_ << eol_; //append line-end
  }

  CSVWriter::~CSVWriter()
  {
    file_stream_.flush();
    file_stream_.close();
    std::cout << "have flushed and closed the file stream" << std::endl;
  }

  void CSVWriter::colnames(const std::vector<std::string>& colnames)
  {
    std::size_t ncol = colnames.size();
    for (size_t i = 0; i < ncol; ++i)
    {
      file_stream_ << colnames[i];
      if (i < (ncol - 1))
      {
        file_stream_ << sep_;
      }
    }
    file_stream_ << eol_; //append line-end
  }

} // namespace OpenSwath
