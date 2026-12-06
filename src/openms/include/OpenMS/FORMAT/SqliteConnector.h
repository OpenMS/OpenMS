// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Hannes Roest $
// $Authors: Hannes Roest $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/KERNEL/StandardTypes.h>
#include <OpenMS/CONCEPT/Exception.h>

#include <string>
#include <string_view>
#include <vector>

namespace OpenMS
{
  namespace Internal
  {
    /// Grants the non-installed SqliteConnector_impl.h access to the native handle
    /// without exposing any SQLite type in this installed header (see below).
    struct SqliteConnectorFriend;
  }

  /**
    @brief File adapter for Sqlite files

    This class contains certain helper functions to deal with Sqlite files.

    @note This is the public, SQLite-free interface. The raw SQLite C API
    (`sqlite3*`/`sqlite3_stmt*` handling and the @c Internal::SqliteHelper
    statement helpers) lives in the non-installed implementation header
    <OpenMS/FORMAT/SqliteConnector_impl.h>, which must only be included from
    .cpp files inside libOpenMS. Keeping the SQLite types out of this header is
    what allows SQLite to be a fully private dependency of OpenMS.

    @ingroup FileIO
  */
  class OPENMS_DLLAPI SqliteConnector
  {
  public:

    /// how an sqlite db should be opened
    enum class SqlOpenMode
    {
      READ_ONLY,  ///< the DB must exist and is read-only
#ifndef READONLY
      READONLY = READ_ONLY, ///< compatibility alias for READ_ONLY
#endif
      READWRITE, ///< the DB is readable and writable, but must exist when opening it
      READWRITE_OR_CREATE ///< the DB readable and writable and is created new if not present already
    };

    /// Default constructor
    SqliteConnector() = delete;

    /// Constructor which opens a connection to @p filename
    /// @throws Exception::SqlOperationFailed if the file does not exist/cannot be created (depending on @p mode)
    explicit SqliteConnector(const std::string& filename, const SqlOpenMode mode = SqlOpenMode::READWRITE_OR_CREATE);

    /// Destructor
    ~SqliteConnector();

    /**
      @brief Checks whether the given table exists

      @p tablename The name of the table to be checked

      @returns Whether the table exists or not
    */
    bool tableExists(const std::string& tablename);

    /// Counts the number of entries in SQL table @p table_name
    /// @throws Exception::IllegalArgument if the table is unknown (the SQL statement cannot be prepared)
    /// @throws Exception::SqlOperationFailed if the count query fails or yields a NULL count
    Size countTableRows(const std::string& table_name);

    /**
      @brief Checks whether the given table contains a certain column

      @p tablename The name of the table (needs to exist)
      @p colname The name of the column to be checked

      @returns Whether the column exists or not
    */
    bool columnExists(const std::string& tablename, const std::string& colname);

    /**
      @brief Executes a given SQL statement (insert statement)

      This is useful for writing a single row of data

      @p statement The SQL statement

      @exception Exception::IllegalArgument is thrown if the SQL command fails.
    */
    void executeStatement(const std::string& statement);

    /**
      @brief Executes raw data SQL statements (insert statements)

      This is useful for a case where raw data should be inserted into sqlite
      databases, and the raw data needs to be passed separately as it cannot be
      part of a true SQL statement

        INSERT INTO TBL (ID, DATA) VALUES (100, ?1), (101, ?2), (102, ?3)"

      See also https://www.sqlite.org/c3ref/bind_blob.html

      @p prepare_statement The SQL statement
      @p data The data to bind

      @exception Exception::IllegalArgument is thrown if the SQL command fails.
    */
    void executeBindStatement(const std::string& prepare_statement, const std::vector<std::string>& data);

  protected:

    /**
      @brief Opens a new SQLite database

      @param[in] filename Filename of the database
      @param[in] mode See SqlOpenMode

      @note Call this only once!
    */
    void openDatabase_(const std::string& filename, const SqlOpenMode mode);

    /// Opaque native SQLite handle (really an sqlite3*), stored as void* so that this
    /// installed header names no SQLite type. The raw handle is only reachable from the
    /// non-installed SqliteConnector_impl.h via Internal::SqliteConnectorFriend.
    void* db_ = nullptr;

    friend struct Internal::SqliteConnectorFriend;
  };

  /**
    @brief The result rows of one SQL statement on a SqliteConnector, read without SQLite types

    For callers outside libOpenMS (TOPP tools) that read a table SQLite stores, e.g. a PQP, row by row. The
    statement is prepared by the constructor. next() steps to each row, and the getters read a column of the
    current row (0-based, in the order of the SELECT).

    @code
    SqliteConnector db("library.pqp", SqliteConnector::SqlOpenMode::READ_ONLY);
    SqliteQuery query(db, "SELECT ID, TRAML_ID FROM PRECURSOR;");
    while (query.next()) { Int64 id = query.getInt64(0); std::string traml(query.getText(1)); }
    @endcode
  */
  class OPENMS_DLLAPI SqliteQuery
  {
  public:
    /// Prepares @p sql on @p connection, which must stay open as long as the query
    /// @throws Exception::IllegalArgument if SQLite cannot prepare the statement
    SqliteQuery(SqliteConnector& connection, const std::string& sql);

    /// Finalizes the statement
    ~SqliteQuery();

    SqliteQuery(const SqliteQuery&) = delete;
    SqliteQuery& operator=(const SqliteQuery&) = delete;

    /// Steps to the next row. False: no row is left, and next() must not be called again.
    /// @throws Exception::SqlOperationFailed if SQLite reports an error, or when called after the query is done
    bool next();

    /// The number of columns of a row
    int columnCount() const;

    /// Whether @p column of the current row is NULL
    bool isNull(int column) const;

    /// @p column of the current row as a double (0 for NULL, as SQLite converts it)
    double getDouble(int column) const;

    /// @p column of the current row as a 64-bit integer (0 for NULL, as SQLite converts it)
    Int64 getInt64(int column) const;

    /// @p column of the current row as text (empty for NULL). The text stays valid until the next call of next().
    std::string_view getText(int column) const;

  private:
    void* db_ = nullptr;   ///< Opaque native handle (really an sqlite3*) of the connection
    void* stmt_ = nullptr; ///< Opaque native statement (really an sqlite3_stmt*)
    bool done_ = false;    ///< next() returned false
  };

} // namespace OpenMS
