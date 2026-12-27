// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Authors: Ruben Grünberg $
// --------------------------------------------------------------------------

#include <OpenMS/DATASTRUCTURES/ParamValue.h>

#include <OpenMS/DATASTRUCTURES/StringUtils.h>

#include <OpenMS/CONCEPT/Exception.h>
#include <ostream>

namespace OpenMS
{
  const ParamValue ParamValue::EMPTY;

  // default ctor
  ParamValue::ParamValue() :
    value_type_(EMPTY_VALUE)
  {
  }

  // destructor
  ParamValue::~ParamValue()
  {
    clear_();
  }

  //-------------------------------------------------------------------
  //    ctor for all supported types a ParamValue object can hold
  //--------------------------------------------------------------------
  ParamValue::ParamValue(double p) :
    value_type_(DOUBLE_VALUE)
  {
    data_.dou_ = p;
  }

  ParamValue::ParamValue(long double p) : ParamValue(static_cast<double>(p)) {}
  ParamValue::ParamValue(float p) : ParamValue(static_cast<double>(p)) {}

  ParamValue::ParamValue(long long p) :
    value_type_(INT_VALUE)
  {
    data_.ssize_ = p;
  }

  ParamValue::ParamValue(short int p) : ParamValue(static_cast<long long>(p)) {}
  ParamValue::ParamValue(unsigned short int p) : ParamValue(static_cast<long long>(p)) {}
  ParamValue::ParamValue(int p) : ParamValue(static_cast<long long>(p)) {}
  ParamValue::ParamValue(unsigned int p) : ParamValue(static_cast<long long>(p)) {}
  ParamValue::ParamValue(long int p) : ParamValue(static_cast<long long>(p)) {}
  ParamValue::ParamValue(unsigned long int p) : ParamValue(static_cast<long long>(p)) {}
  ParamValue::ParamValue(unsigned long long p) : ParamValue(static_cast<long long>(p)) {}

  ParamValue::ParamValue(const char* p) :
    value_type_(STRING_VALUE)
  {
    data_.str_ = new std::string(p);
  }

  ParamValue::ParamValue(const std::string& p) :
    value_type_(STRING_VALUE)
  {
    data_.str_ = new std::string(p);
  }

  ParamValue::ParamValue(const std::vector<std::string>& p) :
    value_type_(STRING_LIST)
  {
    data_.str_list_ = new std::vector<std::string>(p);
  }

  ParamValue::ParamValue(const std::vector<int>& p) :
    value_type_(INT_LIST)
  {
    data_.int_list_ = new std::vector<int>(p);
  }

  ParamValue::ParamValue(const std::vector<double>& p) :
    value_type_(DOUBLE_LIST)
  {
    data_.dou_list_ = new std::vector<double>(p);
  }

  //--------------------------------------------------------------------
  //                   copy and move constructors
  //--------------------------------------------------------------------
  ParamValue::ParamValue(const ParamValue& p) :
    value_type_(p.value_type_)
  {
    switch (value_type_) 
    {
    case STRING_VALUE:
        data_.str_ = new std::string(*p.data_.str_);
    break;
    case STRING_LIST:
        data_.str_list_ = new std::vector<std::string>(*p.data_.str_list_);
    break;
    case INT_LIST:
        data_.int_list_ = new std::vector<int>(*p.data_.int_list_);
    break;
    case DOUBLE_LIST:
        data_.dou_list_ = new std::vector<double>(*p.data_.dou_list_);
    break;
    default:
        data_ = p.data_;
    break;
    }
  }

  ParamValue::ParamValue(ParamValue&& rhs) noexcept :
    value_type_(rhs.value_type_),
    data_(rhs.data_)
  {
    // clean up rhs, take ownership of data_
    // NOTE: value_type_ == EMPTY_VALUE implies data_ is empty and can be reset
    rhs.value_type_ = EMPTY_VALUE;
  }

  void ParamValue::clear_() noexcept
  {
    switch (value_type_) 
    {
      case STRING_VALUE:
        delete data_.str_;
      break;
      case STRING_LIST:
        delete data_.str_list_;
      break;
      case INT_LIST:
        delete data_.int_list_;
      break;
      case DOUBLE_LIST:
        delete data_.dou_list_;
      break;
      default:
      break;
    }
    value_type_ = EMPTY_VALUE;
  }

  //--------------------------------------------------------------------
  //                    copy and move assignment operators
  //--------------------------------------------------------------------
  ParamValue& ParamValue::operator=(const ParamValue& p)
  {
    if (this != &p)
    {
      *this = ParamValue(p);
    }
    return *this;
  }

  /// Move assignment operator
  ParamValue& ParamValue::operator=(ParamValue&& rhs) noexcept
  {
    // Check for self-assignment
    if (this == &rhs)
    {
      return *this;
    }

    // clean up *this
    clear_();

    // assign values to *this
    data_ = rhs.data_;
    value_type_ = rhs.value_type_;
    // clean up rhs 
    rhs.value_type_ = EMPTY_VALUE;

    return *this;
  }

  //--------------------------------------------------------------------
  //                assignment conversion operator
  //--------------------------------------------------------------------

  ParamValue& ParamValue::operator=(const char* arg) { return *this = ParamValue(arg); }
  ParamValue& ParamValue::operator=(const std::string& arg) { return *this = ParamValue(arg); }
  ParamValue& ParamValue::operator=(const std::vector<std::string>& arg) { return *this = ParamValue(arg); }
  ParamValue& ParamValue::operator=(const std::vector<int>& arg) { return *this = ParamValue(arg); }
  ParamValue& ParamValue::operator=(const std::vector<double>& arg) { return *this = ParamValue(arg); }
  ParamValue& ParamValue::operator=(const long double arg) { return *this = ParamValue(arg); }
  ParamValue& ParamValue::operator=(const double arg) { return *this = ParamValue(arg); }
  ParamValue& ParamValue::operator=(const float arg) { return *this = ParamValue(arg); }
  ParamValue& ParamValue::operator=(const short int arg) { return *this = ParamValue(arg); }
  ParamValue& ParamValue::operator=(const unsigned short int arg) { return *this = ParamValue(arg); }
  ParamValue& ParamValue::operator=(const int arg) { return *this = ParamValue(arg); }
  ParamValue& ParamValue::operator=(const unsigned arg) { return *this = ParamValue(arg); }
  ParamValue& ParamValue::operator=(const long int arg) { return *this = ParamValue(arg); }
  ParamValue& ParamValue::operator=(const unsigned long arg) { return *this = ParamValue(arg); }
  ParamValue& ParamValue::operator=(const long long arg) { return *this = ParamValue(arg); }
  ParamValue& ParamValue::operator=(const unsigned long long arg) { return *this = ParamValue(arg); }

  //---------------------------------------------------------------------------
  //                      Conversion operators
  //----------------------------------------------------------------------------
  ParamValue::operator long double() const
  {
    if (value_type_ != DOUBLE_VALUE && value_type_ != INT_VALUE)
    {
      throw Exception::ConversionError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Could not convert non-numeric ParamValue to long double");
    }
    if (value_type_ == INT_VALUE)
    {
      return (long double)(data_.ssize_);
    }
    return data_.dou_;
  }

  ParamValue::operator double() const
  {
    if (value_type_ != DOUBLE_VALUE && value_type_ != INT_VALUE)
    {
      throw Exception::ConversionError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Could not convert non-numeric ParamValue to double");
    }
    if (value_type_ == INT_VALUE)
    {
      return double(data_.ssize_);
    }
    return data_.dou_;
  }

  ParamValue::operator float() const
  {
    if (value_type_ != DOUBLE_VALUE && value_type_ != INT_VALUE)
    {
      throw Exception::ConversionError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Could not convert non-numeric ParamValue to float");
    }
    if (value_type_ == INT_VALUE)
    {
      return float(data_.ssize_);
    }
    return data_.dou_;
  }

  ParamValue::operator short int() const
  {
    if (value_type_ != INT_VALUE)
    {
      throw Exception::ConversionError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Could not convert non-integer ParamValue to short int");
    }
    return data_.ssize_;
  }

  ParamValue::operator unsigned short int() const
  {
    if (value_type_ != INT_VALUE)
    {
      throw Exception::ConversionError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Could not convert non-integer ParamValue to UInt");
    }
    if (data_.ssize_ < 0)
    {
      throw Exception::ConversionError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Could not convert negative integer ParamValue to unsigned short int");
    }
    return data_.ssize_;
  }

  ParamValue::operator int() const
  {
    if (value_type_ != INT_VALUE)
    {
      throw Exception::ConversionError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Could not convert non-integer ParamValue to int");
    }
    return data_.ssize_;
  }

  ParamValue::operator unsigned int() const
  {
    if (value_type_ != INT_VALUE)
    {
      throw Exception::ConversionError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Could not convert non-integer ParamValue to unsigned int");
    }
    if (data_.ssize_ < 0)
    {
      throw Exception::ConversionError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Could not convert negative integer ParamValue to unsigned int");
    }
    return data_.ssize_;
  }

  ParamValue::operator long int() const
  {
    if (value_type_ != INT_VALUE)
    {
      throw Exception::ConversionError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Could not convert non-integer ParamValue to long int");
    }
    return data_.ssize_;
  }

  ParamValue::operator unsigned long int() const
  {
    if (value_type_ != INT_VALUE)
    {
      throw Exception::ConversionError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Could not convert non-integer ParamValue to unsigned long int");
    }
    if (data_.ssize_ < 0)
    {
      throw Exception::ConversionError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Could not convert negative integer ParamValue to unsigned long int");
    }
    return data_.ssize_;
  }

  ParamValue::operator long long() const
  {
    if (value_type_ != INT_VALUE)
    {
      throw Exception::ConversionError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Could not convert non-integer ParamValue to Int");
    }
    return data_.ssize_;
  }

  ParamValue::operator unsigned long long() const
  {
    if (value_type_ != INT_VALUE)
    {
      throw Exception::ConversionError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Could not convert non-integer ParamValue to UInt");
    }
    if (data_.ssize_ < 0)
    {
      throw Exception::ConversionError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Could not convert negative integer ParamValue to UInt");
    }
    return data_.ssize_;
  }

  ParamValue::operator std::string() const
  {
    if (value_type_ != STRING_VALUE)
    {
      throw Exception::ConversionError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Could not convert non-string ParamValue to string");
    }
    return *(data_.str_);
  }

  ParamValue::operator std::vector<std::string>() const
  {
    return toStringVector();
  }

  ParamValue::operator std::vector<int>() const
  {
    return toIntVector();
  }

  ParamValue::operator std::vector<double>() const
  {
    return toDoubleVector();
  }

  // Convert ParamValues to char*
  const char* ParamValue::toChar() const
  {
    switch (value_type_)
    {
    case STRING_VALUE:
        return data_.str_->c_str();
    case EMPTY_VALUE:
        return nullptr;
    default:
        throw Exception::ConversionError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Could not convert non-string ParamValue to char*");
    }
  }

  namespace
  {
    /// Returns @p list as "[e1, e2, ...]", formatting each element with @p format
    template <typename T, typename Format>
    std::string listToString(const std::vector<T>& list, Format format)
    {
      std::string str = "[";
      for (auto it = list.begin(); it != list.end(); ++it)
      {
        if (it != list.begin())
        {
          str += ", ";
        }
        str += format(*it);
      }
      str += "]";
      return str;
    }

    /// Streams @p list as "[e1, e2, ...]" to @p os, using the stream's own formatting for each element
    template <typename T>
    void listToStream(std::ostream& os, const std::vector<T>& list)
    {
      os << "[";
      for (auto it = list.begin(); it != list.end(); ++it)
      {
        if (it != list.begin())
        {
          os << ", ";
        }
        os << *it;
      }
      os << "]";
    }
  }

  std::string ParamValue::toString(bool full_precision) const 
  {
    switch (value_type_) 
    {
    case EMPTY_VALUE:
        return "";
    case STRING_VALUE:
        return *data_.str_;
    case INT_VALUE:
        return std::to_string(data_.ssize_);
    case DOUBLE_VALUE:
        return doubleToString(data_.dou_, full_precision);
    case STRING_LIST:
        return listToString(*data_.str_list_, [](const std::string& s) -> const std::string& { return s; });
    case INT_LIST:
        return listToString(*data_.int_list_, [](int i) { return std::to_string(i); });
    case DOUBLE_LIST:
        return listToString(*data_.dou_list_, [full_precision](double d) { return doubleToString(d, full_precision); });
    default:
        throw Exception::ConversionError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Could not convert ParamValue to String");
    }
  }

  std::vector<std::string> ParamValue::toStringVector() const 
  {
    if (value_type_ != STRING_LIST)
    {
      throw Exception::ConversionError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Could not convert non-std::vector<std::string> ParamValue to std::vector<std::string>");
    }
    return *(data_.str_list_);
  }

  std::vector<int> ParamValue::toIntVector() const
  {
    if (value_type_ != INT_LIST)
    {
      throw Exception::ConversionError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Could not convert non-std::vector<int> ParamValue to std::vector<int>");
    }
    return *(data_.int_list_);
  }

  std::vector<double> ParamValue::toDoubleVector() const {
    if (value_type_ != DOUBLE_LIST)
    {
      throw Exception::ConversionError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Could not convert non-std::vector<double> ParamValue to std::vector<double>");
    }
    return *(data_.dou_list_);
  }

  bool ParamValue::toBool() const
  {
    if (value_type_ != STRING_VALUE)
    {
      throw Exception::ConversionError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Could not convert non-string ParamValue to bool.");
    }
    if (!(*(data_.str_) == "true" || *(data_.str_) == "false"))
    {
      throw Exception::ConversionError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Could not convert '" + *(data_.str_) + "' to bool. Valid stings are 'true' and 'false'.");
    }

    return *(data_.str_) == "true";
  }

  // ----------------- Comparator ----------------------

  bool operator==(const ParamValue& a, const  ParamValue& b)
  {
    if (a.value_type_ == b.value_type_)
    {
      switch (a.value_type_)
      {
      case ParamValue::EMPTY_VALUE:
          return true;
      case ParamValue::STRING_VALUE:
          return *(a.data_.str_) == *(b.data_.str_);
      case ParamValue::STRING_LIST:
          return *(a.data_.str_list_) == *(b.data_.str_list_);
      case ParamValue::INT_LIST:
          return *(a.data_.int_list_) == *(b.data_.int_list_);
      case ParamValue::DOUBLE_LIST:
          return *(a.data_.dou_list_) == *(b.data_.dou_list_);
      case ParamValue::INT_VALUE:
          return a.data_.ssize_ == b.data_.ssize_;
      case ParamValue::DOUBLE_VALUE:
          return a.data_.dou_ == b.data_.dou_;
      }
    }
    return false;
  }

  bool operator<(const ParamValue& a, const  ParamValue& b)
  {
    if (a.value_type_ == b.value_type_)
    {
      switch (a.value_type_)
      {
      case ParamValue::EMPTY_VALUE:
          return false;
      case ParamValue::STRING_VALUE:
          return *(a.data_.str_) < *(b.data_.str_);
      case ParamValue::STRING_LIST:
          return a.data_.str_list_->size() < b.data_.str_list_->size();
      case ParamValue::INT_LIST:
          return a.data_.int_list_->size() < b.data_.int_list_->size();
      case ParamValue::DOUBLE_LIST:
          return a.data_.dou_list_->size() < b.data_.dou_list_->size();
      case ParamValue::INT_VALUE:
          return a.data_.ssize_ < b.data_.ssize_;
      case ParamValue::DOUBLE_VALUE:
          return a.data_.dou_ < b.data_.dou_;
      }
    }
    return false;
  }

  bool operator>(const ParamValue& a, const ParamValue& b)
  {
    return b < a;
  }

  bool operator!=(const ParamValue& a, const ParamValue& b)
  {
    return !(a == b);
  }

  // ----------------- Output operator ----------------------

  /// for doubles or lists of doubles, you get full precision. Use ParamValue::toString(false) if you only need low precision
  std::ostream& operator<<(std::ostream& os, const ParamValue& p)
  {
    switch (p.value_type_)
    {
    case ParamValue::STRING_VALUE:
        os << *(p.data_.str_);
    break;
    case ParamValue::STRING_LIST:
        listToStream(os, *p.data_.str_list_);
    break;
    case ParamValue::INT_LIST:
        listToStream(os, *p.data_.int_list_);
    break;
    case ParamValue::DOUBLE_LIST:
        listToStream(os, *p.data_.dou_list_);
    break;
    case ParamValue::INT_VALUE:
        os << p.data_.ssize_;
    break;
    case ParamValue::DOUBLE_VALUE:
        os << p.data_.dou_;
    break;
    case ParamValue::EMPTY_VALUE:
    break;
    }
    return os;
  }

  std::string ParamValue::doubleToString(double value, bool full_precision)
  {
    return StringUtils::toStr(value, full_precision);
  }

} //namespace
