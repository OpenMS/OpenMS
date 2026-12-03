// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Hannes Roest $
// $Authors: Hannes Roest $
// --------------------------------------------------------------------------

#include <OpenMS/FORMAT/SqliteConnector_impl.h>

#include <OpenMS/CONCEPT/Exception.h>

#include <cstring> // for strcmp
#include <iostream>

namespace OpenMS
{
  SqliteConnector::SqliteConnector(const std::string& filename, const SqlOpenMode mode)
  {
    openDatabase_(filename, mode);
  }

  SqliteConnector::~SqliteConnector()
  {
    int rc = sqlite3_close_v2(static_cast<sqlite3*>(db_));
    if (rc != SQLITE_OK)
    {
      std::cout << " Encountered error in ~SqliteConnector: " << rc << std::endl;
    }
  }

  void SqliteConnector::openDatabase_(const std::string& filename, const SqlOpenMode mode)
  {
    // Open database
    int flags = 0;
    switch (mode)
    {
      case SqlOpenMode::READ_ONLY:
        flags = SQLITE_OPEN_READONLY;
        break;
      case SqlOpenMode::READWRITE:
        flags = SQLITE_OPEN_READWRITE;
        break;
      case SqlOpenMode::READWRITE_OR_CREATE:
        flags = SQLITE_OPEN_READWRITE | SQLITE_OPEN_CREATE;
        break;
    }
    sqlite3* db = nullptr;
    int rc = sqlite3_open_v2(filename.c_str(), &db, flags, nullptr);
    db_ = db;
    if (rc)
    {
      throw Exception::SqlOperationFailed(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Could not open sqlite db '" + filename + "' in mode " + StringUtils::toStr(int(mode)));
    }
  }

  bool SqliteConnector::tableExists(const std::string& tablename)
  {
    return Internal::SqliteHelper::tableExists(static_cast<sqlite3*>(db_), tablename);
  }

  bool SqliteConnector::columnExists(const std::string& tablename, const std::string& colname)
  {
    return Internal::SqliteHelper::columnExists(static_cast<sqlite3*>(db_), tablename, colname);
  }

  void SqliteConnector::executeStatement(const std::string& statement)
  {
    Internal::SqliteHelper::executeStatement(static_cast<sqlite3*>(db_), statement);
  }

  void SqliteConnector::executeBindStatement(const std::string& prepare_statement, const std::vector<std::string>& data)
  {
    Internal::SqliteHelper::executeBindStatement(static_cast<sqlite3*>(db_), prepare_statement, data);
  }

  Size SqliteConnector::countTableRows(const std::string& table_name)
  {
    sqlite3* db = static_cast<sqlite3*>(db_);
    sqlite3_stmt* stmt;
    std::string select_runs = "SELECT count(*) FROM " + table_name + ";";
    Internal::SqliteHelper::prepareStatement(db, &stmt, select_runs);
    sqlite3_step(stmt);
    if (sqlite3_column_type(stmt, 0) == SQLITE_NULL)
    {
      throw Exception::SqlOperationFailed(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Could not retrieve " + table_name + " table count!");
    }
    Size res = sqlite3_column_int64(stmt, 0);
    sqlite3_finalize(stmt);
    return res;
  }

  namespace Internal::SqliteHelper
    {
      bool columnExists(sqlite3 *db, const std::string& tablename, const std::string& colname)
      {
        bool found = false;

        sqlite3_stmt* xcntstmt;
        prepareStatement(db, &xcntstmt, "PRAGMA table_info(" + tablename + ")");

        // Go through all columns and check whether the required column exists
        sqlite3_step(xcntstmt);
        while (sqlite3_column_type(xcntstmt, 0) != SQLITE_NULL)
        {
          if (strcmp(colname.c_str(), reinterpret_cast<const char*>(sqlite3_column_text(xcntstmt, 1))) == 0)
          {
            found = true;
            break;
          }
          sqlite3_step(xcntstmt);
        }
        sqlite3_finalize(xcntstmt);

        return found;
      }

      bool tableExists(sqlite3 *db, const std::string& tablename)
      {
        sqlite3_stmt* stmt;
        prepareStatement(db, &stmt, "SELECT 1 FROM sqlite_master WHERE type='table' AND name='" + tablename + "';");

        sqlite3_step(stmt);
        // if we get a row back, the table exists:
        bool found = (sqlite3_column_type(stmt, 0) != SQLITE_NULL);
        sqlite3_finalize(stmt);

        return found;
      }

      void executeStatement(sqlite3 *db, const std::string& statement)
      {
        char *zErrMsg = nullptr;
        int rc = sqlite3_exec(db, statement.c_str(), nullptr /* callback */, nullptr, &zErrMsg);
        if (rc != SQLITE_OK)
        {
          std::string error(zErrMsg);
          std::cerr << "Error message after sqlite3_exec" << std::endl;
          std::cerr << "Prepared statement " << statement << std::endl;
          sqlite3_free(zErrMsg);
          throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, error);
        }
      }

      void prepareStatement(sqlite3 *db, sqlite3_stmt** stmt, const std::string& prepare_statement)
      {
        int rc = sqlite3_prepare_v2(db, prepare_statement.c_str(), (int)prepare_statement.size(), stmt, nullptr);
        if (rc != SQLITE_OK)
        {
          std::cerr << "Error message after sqlite3_prepare_v2" << std::endl;
          std::cerr << "Prepared statement " << prepare_statement << std::endl;
          throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, sqlite3_errmsg(db));
        }
      }

      void executeBindStatement(sqlite3 *db, const std::string& prepare_statement, const std::vector<std::string>& data)
      {
        int rc;
        sqlite3_stmt *stmt = nullptr;
        prepareStatement(db, &stmt, prepare_statement);
        for (Size k = 0; k < data.size(); k++)
        {
          // Fifth argument is a destructor for the blob.
          // SQLITE_STATIC because the statement is finalized
          // before the buffer is freed:
          rc = sqlite3_bind_blob(stmt, k+1, data[k].c_str(), (int)data[k].size(), SQLITE_STATIC);
          if (rc != SQLITE_OK)
          {
            std::cerr << "SQL error after sqlite3_bind_blob at iteration " << k << std::endl;
            std::cerr << "Prepared statement " << prepare_statement << std::endl;
            // TODO this is a mem-leak (missing sqlite3_finalize())
            throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, sqlite3_errmsg(db));
          }
        }

        rc = sqlite3_step(stmt);
        if (rc != SQLITE_DONE)
        {
          std::cerr << "SQL error after sqlite3_step" << std::endl;
          std::cerr << "Prepared statement " << prepare_statement << std::endl;
          // TODO this is a mem-leak (missing sqlite3_finalize())
          throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, sqlite3_errmsg(db));
        }

        // free memory
        sqlite3_finalize(stmt);
      }

      template <> bool extractValue<double>(double* dst, sqlite3_stmt* stmt, int pos) //explicit specialization
      {
        if (sqlite3_column_type(stmt, pos) != SQLITE_NULL)
        {
          *dst = sqlite3_column_double(stmt, pos);
          return true;
        }
        return false;
      }

      template <> bool extractValue<int>(Int32* dst, sqlite3_stmt* stmt, int pos) //explicit specialization
      {
        if (sqlite3_column_type(stmt, pos) != SQLITE_NULL)
        {
          *dst = sqlite3_column_int(stmt, pos); // sqlite3_column_int returns 32bit integers
          return true;
        }
        return false;
      }
      template <> bool extractValue<Int64>(Int64* dst, sqlite3_stmt* stmt, int pos) //explicit specialization
      {
        if (sqlite3_column_type(stmt, pos) != SQLITE_NULL)
        {
          *dst = sqlite3_column_int64(stmt, pos);
          return true;
        }
        return false;
      }

      template <> bool extractValue<std::string>(std::string* dst, sqlite3_stmt* stmt, int pos) //explicit specialization
      {
        if (sqlite3_column_type(stmt, pos) != SQLITE_NULL)
        {
          *dst = std::string(reinterpret_cast<const char*>(sqlite3_column_text(stmt, pos)));
          return true;
        }

        return false;
      }

      SqlState nextRow(sqlite3_stmt* stmt, SqlState current)
      {
        if (current != SqlState::SQL_ROW)
        { // querying a new row after the last invocation gave 'SQL_DONE' might loop around
          // to the first entry and give an infinite loop!!!
          throw Exception::SqlOperationFailed(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Sql operation requested on SQL_DONE/SQL_ERROR state. This should never happen. Please file a bug report!");
        }
        int rc = sqlite3_step(stmt);
        if (rc == SQLITE_ROW)
        {
          return SqlState::SQL_ROW;
        }
        if (rc == SQLITE_DONE)
        {
          return SqlState::SQL_DONE;
        }
        if (rc == SQLITE_ERROR)
        {
          throw Exception::SqlOperationFailed(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Sql operation failed with SQLITE_ERROR!");
        }
        if (rc == SQLITE_BUSY)
        {
          throw Exception::SqlOperationFailed(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Sql operation failed with SQLITE_BUSY!");
        }
        if (rc == SQLITE_MISUSE)
        {
          throw Exception::SqlOperationFailed(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Sql operation failed with SQLITE_MISUSE!");
        }
        throw Exception::SqlOperationFailed(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Sql operation failed with unexpected error code!");
      }

      /// Special case: store integer in a string data value
      bool extractValueIntStr(std::string* dst, sqlite3_stmt* stmt, int pos)
      {
        if (sqlite3_column_type(stmt, pos) == SQLITE_INTEGER)
        {
          *dst = StringUtils::toStr(sqlite3_column_int(stmt, pos));
          return true;
        }
        return false;
      }

      double extractDouble(sqlite3_stmt* stmt, int pos)
      {
        double res;
        if (!extractValue<double>(&res, stmt, pos))
        {
          throw Exception::SqlOperationFailed(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Conversion of column " + StringUtils::toStr(pos) + " to double failed");
        }
        return res;
      }

      float extractFloat(sqlite3_stmt* stmt, int pos)
      {
        double res; // there is no sqlite3_column_float.. so we extract double and convert
        if (!extractValue<double>(&res, stmt, pos))
        {
          throw Exception::SqlOperationFailed(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Conversion of column " + StringUtils::toStr(pos) + " to double/float failed");
        }
        return (float)res;
      }

      int extractInt(sqlite3_stmt* stmt, int pos)
      {
        int res;
        if (!extractValue<int>(&res, stmt, pos))
        {
          throw Exception::SqlOperationFailed(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Conversion of column " + StringUtils::toStr(pos) + " to int failed");
        }
        return res;
      }

      Int64 extractInt64(sqlite3_stmt* stmt, int pos)
      {
        Int64 res;
        if (!extractValue<Int64>(&res, stmt, pos))
        {
          throw Exception::SqlOperationFailed(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Conversion of column " + StringUtils::toStr(pos) + " to Int64 failed");
        }
        return res;
      }

      std::string extractString(sqlite3_stmt* stmt, int pos)
      {
        std::string res;
        if (!extractValue<std::string>(&res, stmt, pos))
        {
          throw Exception::SqlOperationFailed(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Conversion of column " + StringUtils::toStr(pos) + " to std::string failed");
        }
        return res;
      }

      char extractChar(sqlite3_stmt* stmt, int pos)
      {
        return extractString(stmt, pos)[0];
      }

      bool extractBool(sqlite3_stmt* stmt, int pos)
      {
        return extractInt(stmt, pos) != 0;
      }

    }

  SqliteQuery::SqliteQuery(SqliteConnector& connection, const std::string& sql) :
    db_(Internal::SqliteHelper::getNativeHandle(connection))
  {
    sqlite3_stmt* stmt = nullptr;
    Internal::SqliteHelper::prepareStatement(static_cast<sqlite3*>(db_), &stmt, sql);
    stmt_ = stmt;
  }

  SqliteQuery::~SqliteQuery()
  {
    sqlite3_finalize(static_cast<sqlite3_stmt*>(stmt_));
  }

  bool SqliteQuery::next()
  {
    if (done_)
    {
      throw Exception::SqlOperationFailed(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "SqliteQuery::next() called after the last row");
    }
    const int rc = sqlite3_step(static_cast<sqlite3_stmt*>(stmt_));
    if (rc == SQLITE_ROW) { return true; }
    done_ = true;
    if (rc == SQLITE_DONE) { return false; }
    throw Exception::SqlOperationFailed(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                        std::string("Sql operation failed: ") + sqlite3_errmsg(static_cast<sqlite3*>(db_)));
  }

  int SqliteQuery::columnCount() const
  {
    return sqlite3_column_count(static_cast<sqlite3_stmt*>(stmt_));
  }

  bool SqliteQuery::isNull(int column) const
  {
    return sqlite3_column_type(static_cast<sqlite3_stmt*>(stmt_), column) == SQLITE_NULL;
  }

  double SqliteQuery::getDouble(int column) const
  {
    return sqlite3_column_double(static_cast<sqlite3_stmt*>(stmt_), column);
  }

  Int64 SqliteQuery::getInt64(int column) const
  {
    return sqlite3_column_int64(static_cast<sqlite3_stmt*>(stmt_), column);
  }

  std::string_view SqliteQuery::getText(int column) const
  {
    auto* stmt = static_cast<sqlite3_stmt*>(stmt_);
    // sqlite3_column_text() first, then sqlite3_column_bytes(): the order SQLite documents for a converted value
    const auto* text = reinterpret_cast<const char*>(sqlite3_column_text(stmt, column));
    if (text == nullptr)
    {
      // NULL, or SQLite could not convert the value (e.g. out of memory)
      if (sqlite3_column_type(stmt, column) != SQLITE_NULL)
      {
        throw Exception::SqlOperationFailed(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                            std::string("Conversion of column ") + std::to_string(column) + " to text failed: " +
                                            sqlite3_errmsg(static_cast<sqlite3*>(db_)));
      }
      return {};
    }
    return {text, static_cast<std::size_t>(sqlite3_column_bytes(stmt, column))};
  }
}
