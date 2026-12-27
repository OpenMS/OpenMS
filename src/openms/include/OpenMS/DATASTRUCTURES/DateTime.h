// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Nico Pfeifer $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/CONCEPT/Types.h>
#include <OpenMS/CONCEPT/HashUtils.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/OpenMSConfig.h>

#include <functional>
#include <string>

namespace OpenMS
{

  /**
      @brief DateTime Class.

      This class implements date handling.
      Import and export to/from both string and integers is possible.

      @ingroup Datastructures
  */
  class OPENMS_DLLAPI DateTime
  {
public:

    /**
        @brief Default constructor

        Fills the object with an undefined date: 00/00/0000
    */
    DateTime();

    /// Copy constructor
    DateTime(const DateTime& date) = default;

    /// Move constructor
    DateTime(DateTime&&) noexcept = default;

    /// Assignment operator
    DateTime& operator=(const DateTime& source) = default;

    /// Move assignment operator
    DateTime& operator=(DateTime&&) & noexcept = default;

    /// Destructor
    ~DateTime() = default;

    /// equal operator
    bool operator==(const DateTime& rhs) const;

    /// not-equal operator
    bool operator!=(const DateTime& rhs) const;

    /// less operator
    bool operator<(const DateTime& rhs) const;

    /**
        @brief sets date from a string

        Reads both English, German and iso/ansi date formats: 'MM/dd/yyyy', 'dd.MM.yyyy' or 'yyyy-MM-dd'

        @exception Exception::ParseError
    */
    void setDate(const std::string& date);

    /**
        @brief sets time from a string

        Reads time format: 'hh:mm:ss'

        @exception Exception::ParseError
    */
    void setTime(const std::string& date);

    /**
        @brief sets data from three integers

        Give the numbers in the following order: month, day and year.

        @exception Exception::ParseError
    */
    void setDate(UInt month, UInt day, UInt year);

    /**
        @brief sets time from three integers

        Give the numbers in the following order: hour, minute and second.

        @exception Exception::ParseError
    */
    void setTime(UInt hour, UInt minute, UInt second);

    /**
        @brief sets data from six integers

        Give the numbers in the following order: month, day, year, hour, minute, second.

        @exception Exception::ParseError
    */
    void set(UInt month, UInt day, UInt year, UInt hour, UInt minute, UInt second);

    /**
        @brief Fills the arguments with the date and the time

        Give the numbers in the following order: month, day and year, hour minute, second.
    */
    void get(UInt& month, UInt& day, UInt& year, UInt& hour, UInt& minute, UInt& second) const;

    /**
        @brief Fills the arguments with the date

        Give the numbers in the following order: month, day and year.
    */
    void getDate(UInt& month, UInt& day, UInt& year) const;

    /**
        @brief Returns the date as string

        The format of the string is yyyy-MM-dd
    */
    std::string getDate() const;

    /**
        @brief Fills the arguments with the time

        The arguments are all UInts and the order is hour minute second
    */
    void getTime(UInt& hour, UInt& minute, UInt& second) const;

    /// add @p s seconds to date time
    DateTime& addSecs(int s);

    /**
        @brief Returns the time as string

        The format of the string is hh:mm:ss
    */
    std::string getTime() const;

    /// Returns the current date and time
    static DateTime now();

    /// Returns the current date and time in UTC
    static DateTime nowUTC();

    /// Returns true if the date time is valid
    bool isValid() const;

    /// return true if the date and time is null
    bool isNull() const;

    /// Sets the undefined date: 00/00/0000 00:00:00
    void clear();

    /**
       @brief Returns a string representation of the DateTime object (empty if it is not valid).
       @param[in] format "yyyy-MM-ddThh:mm:ss" corresponds to ISO 8601 and should be preferred.

       @exception Exception::InvalidValue if @p format is not one of the supported formats
    */
    std::string toString(const std::string& format = "yyyy-MM-ddThh:mm:ss") const;

    /**
       @brief Creates a DateTime object from string representation (an invalid one if parsing fails).
       @param[in] date The date (and time) string to parse
       @param[in] format "yyyy-MM-ddThh:mm:ss" corresponds to ISO 8601 and should be preferred.
                  With "yyyy-MM-ddThh:mm:ss.zzz", the fraction of a second may have any number of digits; more than 3
                  are truncated to milliseconds.
    */
    static DateTime fromString(const std::string& date, const std::string& format = "yyyy-MM-ddThh:mm:ss");

      /**
          @brief Returns a string representation of the date and time

          The format of the string will be yyyy-MM-dd hh:mm:ss
      */
      std::string get() const;

      /**
        @brief Sets date and time

        The following formats are supported:
        - MM/dd/yyyy hh:mm:ss
        - dd.MM.yyyy hh:mm:ss
        - yyyy-MM-dd hh:mm:ss
        - yyyy-MM-ddThh:mm:ss[.zzz] (ISO 8601 format; a time zone suffix starting with '+' is ignored)
        - yyyy-MM-ddZ (ISO 8601 format)
        - yyyy-MM-dd+hh:mm (ISO 8601 format)

        Fractional seconds are kept as milliseconds: shorter fractions are scaled (".5" is 500 ms), longer ones
        are truncated (".1234567" is 123 ms). A digit must follow the '.'.

        @exception Exception::ParseError
      */
      void set(const std::string& date);

    private:
      struct Fields {
        int year = 0, month = 0, day = 0;
        int hour = 0, minute = 0, second = 0, millisecond = 0;
        bool valid = false;
      } fields_;
  };

} // namespace OpenMS

// Hash function specialization for DateTime
namespace std
{
  template<>
  struct hash<OpenMS::DateTime>
  {
    std::size_t operator()(const OpenMS::DateTime& dt) const noexcept
    {
      // Hash the date/time components including milliseconds to match operator==
      std::string datetime_str = dt.toString("yyyy-MM-ddThh:mm:ss.zzz");
      return OpenMS::fnv1a_hash_string(datetime_str);
    }
  };
} // namespace std
