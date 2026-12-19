// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Oliver Kohlbacher $
// $Authors: Oliver Kohlbacher $
// --------------------------------------------------------------------------

#include <OpenMS/FORMAT/MzQC.h>

#include <OpenMS/CONCEPT/Exception.h>

#include <cmath>

namespace OpenMS
{
  namespace
  {
    // doubles compare exactly, NaN equals NaN
    bool sameDouble(double a, double b)
    {
      return a == b || (std::isnan(a) && std::isnan(b));
    }

    // DataValue::operator== with exact doubles (it compares doubles with a tolerance and NaN unequal to itself)
    bool sameValue(const DataValue& a, const DataValue& b)
    {
      if (a.valueType() != b.valueType() || a.getUnitType() != b.getUnitType() || a.getUnit() != b.getUnit()) return false;
      if (a.valueType() == DataValue::DOUBLE_VALUE) return sameDouble(static_cast<double>(a), static_cast<double>(b));
      if (a.valueType() == DataValue::DOUBLE_LIST)
      {
        const DoubleList x = a.toDoubleList();
        const DoubleList y = b.toDoubleList();
        if (x.size() != y.size()) return false;
        for (Size i = 0; i < x.size(); ++i)
        {
          if (!sameDouble(x[i], y[i])) return false;
        }
        return true;
      }
      return a == b;
    }
  } // namespace

  bool MzQC::CVParameter::operator==(const CVParameter& rhs) const
  {
    if (accession != rhs.accession || name != rhs.name || description != rhs.description || value_type != rhs.value_type || json != rhs.json
        || !sameValue(value, rhs.value) || table.size() != rhs.table.size() || matrix.size() != rhs.matrix.size())
    {
      return false;
    }
    for (Size i = 0; i < table.size(); ++i)
    {
      if (table[i].first != rhs.table[i].first || !sameValue(table[i].second, rhs.table[i].second)) return false;
    }
    for (Size i = 0; i < matrix.size(); ++i)
    {
      if (!sameValue(matrix[i], rhs.matrix[i])) return false;
    }
    return true;
  }

  void MzQC::CVParameter::setValue(const DataValue& value_to_set)
  {
    const DataValue v = value_to_set; // a copy: the argument may be an element of table or matrix
    table.clear();
    matrix.clear();
    json.clear();
    value = v;
    switch (v.valueType())
    {
      case DataValue::STRING_VALUE:
      case DataValue::INT_VALUE:
      case DataValue::DOUBLE_VALUE:
        value_type = ValueType::SINGLE_VALUE;
        break;
      case DataValue::STRING_LIST:
      case DataValue::INT_LIST:
      case DataValue::DOUBLE_LIST:
        value_type = ValueType::N_TUPLE;
        break;
      default:
        value_type = ValueType::NONE;
        value = DataValue();
    }
  }

  const DataValue& MzQC::CVParameter::getColumn(const std::string& key) const
  {
    if (value_type == ValueType::TABLE)
    {
      for (const auto& column : table)
      {
        if (column.first == key) return column.second;
      }
    }
    throw Exception::ElementNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "table column '" + key + "' of " + accession);
  }

  bool MzQC::Quality::hasMetric(const std::string& accession) const
  {
    for (const auto& metric : quality_metrics)
    {
      if (metric.accession == accession) return true;
    }
    return false;
  }

  const MzQC::QualityMetric& MzQC::Quality::getMetric(const std::string& accession) const
  {
    for (const auto& metric : quality_metrics)
    {
      if (metric.accession == accession) return metric;
    }
    throw Exception::ElementNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "quality metric " + accession + " of '" + metadata.label + "'");
  }
} // namespace OpenMS
