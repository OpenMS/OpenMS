// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Nico Pfeifer $
// --------------------------------------------------------------------------

#include <OpenMS/DATASTRUCTURES/DateTime.h>
#include <OpenMS/DATASTRUCTURES/Date.h>

#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/CONCEPT/Exception.h>

#include <algorithm>
#include <cctype>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <ctime>
#include <tuple>

using namespace std;

namespace OpenMS
{
  // helper: validate time fields
  static bool isValidTime_(int hour, int minute, int second)
  {
    return hour >= 0 && hour <= 23 && minute >= 0 && minute <= 59 && second >= 0 && second <= 59;
  }

  // helper: convert a time_t to broken-down UTC or local time
  static struct tm toTm_(time_t tt, bool utc)
  {
    struct tm result{};
#ifdef _WIN32
    if (utc) _gmtime64_s(&result, &tt);
    else localtime_s(&result, &tt);
#else
    if (utc) gmtime_r(&tt, &result);
    else localtime_r(&tt, &result);
#endif
    return result;
  }

  // helper: add seconds to the (naive, timezone-less) date and time fields.
  // timegm (POSIX) / _mkgmtime (MSVC) treat the fields as UTC, so no timezone or DST rules apply.
  static void addSecsToFields_(int& year, int& month, int& day,
                               int& hour, int& minute, int& second, int secs)
  {
    struct tm t{};
    t.tm_year = year - 1900;
    t.tm_mon = month - 1;
    t.tm_mday = day;
    t.tm_hour = hour;
    t.tm_min = minute;
    t.tm_sec = second;

#ifdef _WIN32
    time_t tt = _mkgmtime(&t);
#else
    time_t tt = timegm(&t);
#endif

    const struct tm result = toTm_(tt + secs, true);
    year = result.tm_year + 1900;
    month = result.tm_mon + 1;
    day = result.tm_mday;
    hour = result.tm_hour;
    minute = result.tm_min;
    second = result.tm_sec;
  }

  // helper: scale the parsed fractional seconds to milliseconds by the number of digits after the
  // first '.' in @p s, e.g. ".4" -> 400, ".46" -> 460, ".468" -> 468.
  // @p millisecond holds at most the first 3 fraction digits (parsed with "%3d"), so longer fractions
  // are truncated to milliseconds, e.g. ".1234567" -> 123.
  // Returns -1 if no digit follows the '.' directly ("%3d" would have skipped whitespace or read a sign).
  static int normalizeMillis_(const std::string& s, int millisecond)
  {
    int frac_digits = 0;
    for (size_t i = s.find('.') + 1; i < s.size() && std::isdigit(static_cast<unsigned char>(s[i])); ++i) ++frac_digits;
    if (frac_digits == 0) return -1;
    for (int i = std::min(frac_digits, 3); i < 3; ++i) millisecond *= 10;
    return millisecond;
  }

  // helper: parse 3-letter month abbreviation to month number (1-12), returns 0 on failure
  static int parseMonthAbbrev_(const char* s)
  {
    static const char* months[] = {
      "Jan", "Feb", "Mar", "Apr", "May", "Jun",
      "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"
    };
    for (int i = 0; i < 12; ++i)
    {
      if (strncmp(s, months[i], 3) == 0)
      {
        return i + 1;
      }
    }
    return 0;
  }

  DateTime::DateTime() = default;

  bool DateTime::operator==(const DateTime& rhs) const
  {
    return std::tie(fields_.year, fields_.month, fields_.day,
                    fields_.hour, fields_.minute, fields_.second, fields_.millisecond, fields_.valid)
        == std::tie(rhs.fields_.year, rhs.fields_.month, rhs.fields_.day,
                    rhs.fields_.hour, rhs.fields_.minute, rhs.fields_.second, rhs.fields_.millisecond, rhs.fields_.valid);
  }

  bool DateTime::operator!=(const DateTime& rhs) const
  {
    return !(*this == rhs);
  }

  bool DateTime::operator<(const DateTime& rhs) const
  {
    return std::tie(fields_.year, fields_.month, fields_.day,
                    fields_.hour, fields_.minute, fields_.second, fields_.millisecond)
         < std::tie(rhs.fields_.year, rhs.fields_.month, rhs.fields_.day,
                    rhs.fields_.hour, rhs.fields_.minute, rhs.fields_.second, rhs.fields_.millisecond);
  }

  bool DateTime::isValid() const
  {
    return fields_.valid;
  }

  std::string DateTime::toString(const std::string& format) const
  {
    if (!fields_.valid) return std::string();

    char buf[64];

    if (format == "yyyy-MM-ddThh:mm:ss")
    {
      snprintf(buf, sizeof(buf), "%04d-%02d-%02dT%02d:%02d:%02d",
               fields_.year, fields_.month, fields_.day,
               fields_.hour, fields_.minute, fields_.second);
    }
    else if (format == "yyyy-MM-ddThh:mm:ss.zzz")
    {
      snprintf(buf, sizeof(buf), "%04d-%02d-%02dT%02d:%02d:%02d.%03d",
               fields_.year, fields_.month, fields_.day,
               fields_.hour, fields_.minute, fields_.second, fields_.millisecond);
    }
    else if (format == "yyyy-MM-dd hh:mm:ss")
    {
      snprintf(buf, sizeof(buf), "%04d-%02d-%02d %02d:%02d:%02d",
               fields_.year, fields_.month, fields_.day,
               fields_.hour, fields_.minute, fields_.second);
    }
    else if (format == "yyyy-MM-dd+hh:mm")
    {
      snprintf(buf, sizeof(buf), "%04d-%02d-%02d+%02d:%02d",
               fields_.year, fields_.month, fields_.day,
               fields_.hour, fields_.minute);
    }
    else if (format == "yyyy-MM-ddThh:mm:ssZ")
    {
      snprintf(buf, sizeof(buf), "%04d-%02d-%02dT%02d:%02d:%02dZ",
               fields_.year, fields_.month, fields_.day,
               fields_.hour, fields_.minute, fields_.second);
    }
    else if (format == "yyyy-MM-dd")
    {
      snprintf(buf, sizeof(buf), "%04d-%02d-%02d",
               fields_.year, fields_.month, fields_.day);
    }
    else if (format == "hh:mm:ss")
    {
      snprintf(buf, sizeof(buf), "%02d:%02d:%02d",
               fields_.hour, fields_.minute, fields_.second);
    }
    else
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                    "Unknown DateTime format string", format);
    }

    return std::string(buf);
  }

  void DateTime::set(const std::string& date)
  {
    clear();

    int year = 0, month = 0, day = 0, hour = 0, minute = 0, second = 0, millisecond = 0;
    bool parsed = false;

    if (StringUtils::has(date, '.') && !StringUtils::has(date, 'T'))
    {
      // German format: dd.MM.yyyy hh:mm:ss
      parsed = sscanf(date.c_str(), "%d.%d.%d %d:%d:%d", &day, &month, &year, &hour, &minute, &second) == 6;
    }
    else if (StringUtils::has(date, '/'))
    {
      // US format: MM/dd/yyyy hh:mm:ss
      parsed = sscanf(date.c_str(), "%d/%d/%d %d:%d:%d", &month, &day, &year, &hour, &minute, &second) == 6;
    }
    else if (StringUtils::has(date, '-'))
    {
      if (StringUtils::has(date, 'T'))
      {
        // ISO 8601: yyyy-MM-ddThh:mm:ss[.zzz], a timezone suffix starting with '+' is discarded
        const std::string iso = StringUtils::has(date, '+') ? StringUtils::prefix(date, '+') : date;
        if (StringUtils::has(iso, '.'))
        {
          parsed = sscanf(iso.c_str(), "%d-%d-%dT%d:%d:%d.%3d", &year, &month, &day, &hour, &minute, &second, &millisecond) == 7; // ms: first 3 digits
          if (parsed)
          {
            millisecond = normalizeMillis_(iso, millisecond);
            parsed = millisecond >= 0;
          }
        }
        else
        {
          parsed = sscanf(iso.c_str(), "%d-%d-%dT%d:%d:%d", &year, &month, &day, &hour, &minute, &second) == 6;
        }
      }
      else if (StringUtils::has(date, 'Z'))
      {
        // Legacy literal: yyyy-MM-ddZ  (Z is discarded, NOT UTC), nothing may follow the Z
        parsed = sscanf(date.c_str(), "%d-%d-%dZ", &year, &month, &day) == 3 && date.find('Z') + 1 == date.size();
      }
      else if (StringUtils::has(date, '+'))
      {
        // Legacy literal: yyyy-MM-dd+hh:mm  (+ is separator, NOT timezone)
        parsed = sscanf(date.c_str(), "%d-%d-%d+%d:%d", &year, &month, &day, &hour, &minute) == 5;
      }
      else
      {
        // ISO with space: yyyy-MM-dd hh:mm:ss
        parsed = sscanf(date.c_str(), "%d-%d-%d %d:%d:%d", &year, &month, &day, &hour, &minute, &second) == 6;
      }
    }

    // Fallback: Legacy protXML format "ddd MMM d YYYY" e.g. "Tue Jul 13 2004"
    // or "ddd MMM dd hh:mm:ss yyyy" e.g. "Thu Dec 14 11:45:26 2006"
    if (!parsed)
    {
      // separate variables: a failed attempt must not leave partial values in the output fields
      char day_name[4] = {};
      char month_name[4] = {};
      int d2 = 0, h2 = 0, m2 = 0, s2 = 0, y2 = 0;
      const bool with_time = sscanf(date.c_str(), "%3s %3s %d %d:%d:%d %d", day_name, month_name, &d2, &h2, &m2, &s2, &y2) == 7;
      if (with_time || sscanf(date.c_str(), "%3s %3s %d %d", day_name, month_name, &d2, &y2) == 4)
      {
        if (int mon = parseMonthAbbrev_(month_name); mon > 0)
        {
          year = y2; month = mon; day = d2;
          if (with_time)
          {
            hour = h2; minute = m2; second = s2;
          }
          parsed = true;
        }
      }
    }

    if (!parsed || !Date::isValidDate(year, month, day) || !isValidTime_(hour, minute, second))
    {
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, date, "Invalid date time string");
    }

    fields_ = Fields{year, month, day, hour, minute, second, millisecond, true};
  }

  void DateTime::set(UInt month, UInt day, UInt year, UInt hour, UInt minute, UInt second)
  {
    if (!Date::isValidDate((int)year, (int)month, (int)day) || !isValidTime_((int)hour, (int)minute, (int)second))
    {
      std::string date_time =StringUtils::toStr(year) + "-" + StringUtils::toStr(month) + "-" + StringUtils::toStr(day)
                         + " " + StringUtils::toStr(hour) + ":" + StringUtils::toStr(minute) + ":" + StringUtils::toStr(second);
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, date_time, "Invalid date time");
    }

    fields_ = Fields{(int)year, (int)month, (int)day, (int)hour, (int)minute, (int)second, 0, true};
  }

  // helper: the current date and time (UTC or local) with its millisecond part
  static struct tm currentTm_(bool utc, int& millisecond)
  {
    const auto tp = chrono::system_clock::now();
    const auto whole_seconds = chrono::floor<chrono::seconds>(tp);
    millisecond = static_cast<int>(chrono::duration_cast<chrono::milliseconds>(tp - whole_seconds).count());
    return toTm_(chrono::system_clock::to_time_t(whole_seconds), utc);
  }

  DateTime DateTime::now()
  {
    int ms = 0;
    const struct tm t = currentTm_(false, ms);
    DateTime d;
    d.fields_ = Fields{t.tm_year + 1900, t.tm_mon + 1, t.tm_mday, t.tm_hour, t.tm_min, t.tm_sec, ms, true};
    return d;
  }

  DateTime DateTime::nowUTC()
  {
    int ms = 0;
    const struct tm t = currentTm_(true, ms);
    DateTime d;
    d.fields_ = Fields{t.tm_year + 1900, t.tm_mon + 1, t.tm_mday, t.tm_hour, t.tm_min, t.tm_sec, ms, true};
    return d;
  }

  std::string DateTime::get() const
  {
    if (fields_.valid)
    {
      return toString("yyyy-MM-dd hh:mm:ss");
    }
    return "0000-00-00 00:00:00";
  }

  void DateTime::get(UInt& month, UInt& day, UInt& year,
                     UInt& hour, UInt& minute, UInt& second) const
  {
    year = fields_.year;
    month = fields_.month;
    day = fields_.day;
    hour = fields_.hour;
    minute = fields_.minute;
    second = fields_.second;
  }

  void DateTime::clear()
  {
    fields_ = Fields{};
  }

  void DateTime::setDate(const std::string& date)
  {
    int year = 0, month = 0, day = 0;
    bool parsed = false;

    if (StringUtils::has(date, '-'))
    {
      parsed = sscanf(date.c_str(), "%d-%d-%d", &year, &month, &day) == 3;
    }
    else if (StringUtils::has(date, '.'))
    {
      parsed = sscanf(date.c_str(), "%d.%d.%d", &day, &month, &year) == 3;
    }
    else if (StringUtils::has(date, '/'))
    {
      parsed = sscanf(date.c_str(), "%d/%d/%d", &month, &day, &year) == 3;
    }

    if (!parsed || !Date::isValidDate(year, month, day))
    {
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, date, "Could not set date");
    }

    fields_.year = year;
    fields_.month = month;
    fields_.day = day;
    fields_.valid = true;
  }

  void DateTime::setTime(const std::string& time)
  {
    int hour = 0, minute = 0, second = 0;

    if (sscanf(time.c_str(), "%d:%d:%d", &hour, &minute, &second) != 3 || !isValidTime_(hour, minute, second))
    {
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, time, "Could not set time");
    }

    fields_.hour = hour;
    fields_.minute = minute;
    fields_.second = second;
    // If we're setting time on a previously null DateTime, mark as valid
    // (matches Qt behavior where setTime on a null QDateTime makes it valid with date 0)
    fields_.valid = true;
  }

  void DateTime::setDate(UInt month, UInt day, UInt year)
  {
    if (!Date::isValidDate((int)year, (int)month, (int)day))
    {
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                  StringUtils::toStr(year) + "-" + StringUtils::toStr(month) + "-" + StringUtils::toStr(day), "Could not set date");
    }

    fields_.year = (int)year;
    fields_.month = (int)month;
    fields_.day = (int)day;
    fields_.valid = true;
  }

  void DateTime::setTime(UInt hour, UInt minute, UInt second)
  {
    if (!isValidTime_((int)hour, (int)minute, (int)second))
    {
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                  StringUtils::toStr(hour) + ":" + StringUtils::toStr(minute) + ":" + StringUtils::toStr(second), "Could not set time");
    }

    fields_.hour = (int)hour;
    fields_.minute = (int)minute;
    fields_.second = (int)second;
    fields_.valid = true;
  }

  void DateTime::getDate(UInt& month, UInt& day, UInt& year) const
  {
    month = fields_.month;
    day = fields_.day;
    year = fields_.year;
  }

  std::string DateTime::getDate() const
  {
    if (fields_.valid)
    {
      return toString("yyyy-MM-dd");
    }
    return "0000-00-00";
  }

  void DateTime::getTime(UInt& hour, UInt& minute, UInt& second) const
  {
    hour = fields_.hour;
    minute = fields_.minute;
    second = fields_.second;
  }

  std::string DateTime::getTime() const
  {
    if (fields_.valid)
    {
      return toString("hh:mm:ss");
    }
    return "00:00:00";
  }

  DateTime& DateTime::addSecs(int s)
  {
    addSecsToFields_(fields_.year, fields_.month, fields_.day,
                     fields_.hour, fields_.minute, fields_.second, s);
    return *this;
  }

  bool DateTime::isNull() const
  {
    return !fields_.valid;
  }

  // static
  DateTime DateTime::fromString(const std::string& date, const std::string& format)
  {
    DateTime d;
    int year = 0, month = 0, day = 0, hour = 0, minute = 0, second = 0, millisecond = 0;
    bool parsed = false; // stays false for an unknown format
    bool time_only = false;

    if (format == "yyyy-MM-ddThh:mm:ss")
    {
      parsed = sscanf(date.c_str(), "%d-%d-%dT%d:%d:%d", &year, &month, &day, &hour, &minute, &second) == 6;
    }
    else if (format == "yyyy-MM-ddThh:mm:ss.zzz")
    {
      parsed = sscanf(date.c_str(), "%d-%d-%dT%d:%d:%d.%3d", &year, &month, &day, &hour, &minute, &second, &millisecond) == 7; // ms: first 3 digits
      if (parsed)
      {
        millisecond = normalizeMillis_(date, millisecond);
        parsed = millisecond >= 0;
      }
    }
    else if (format == "yyyy-MM-dd hh:mm:ss")
    {
      parsed = sscanf(date.c_str(), "%d-%d-%d %d:%d:%d", &year, &month, &day, &hour, &minute, &second) == 6;
    }
    else if (format == "yyyy-MM-dd+hh:mm")
    {
      parsed = sscanf(date.c_str(), "%d-%d-%d+%d:%d", &year, &month, &day, &hour, &minute) == 5;
    }
    else if (format == "yyyy-MM-ddThh:mm:ssZ")
    {
      parsed = sscanf(date.c_str(), "%d-%d-%dT%d:%d:%dZ", &year, &month, &day, &hour, &minute, &second) == 6;
    }
    else if (format == "yyyy-MM-dd")
    {
      parsed = sscanf(date.c_str(), "%d-%d-%d", &year, &month, &day) == 3;
    }
    else if (format == "hh:mm:ss")
    {
      parsed = sscanf(date.c_str(), "%d:%d:%d", &hour, &minute, &second) == 3;
      time_only = true;
    }

    if (!parsed || (!time_only && !Date::isValidDate(year, month, day)) || !isValidTime_(hour, minute, second))
    {
      return d; // invalid
    }

    d.fields_ = Fields{year, month, day, hour, minute, second, millisecond, true};
    return d;
  }

} // namespace OpenMS
