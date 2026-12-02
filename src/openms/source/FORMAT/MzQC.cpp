// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Oliver Kohlbacher $
// $Authors: Oliver Kohlbacher $
// --------------------------------------------------------------------------

#include <OpenMS/FORMAT/MzQC.h>

#include <OpenMS/CONCEPT/Exception.h>

namespace OpenMS
{
  void MzQC::CVParameter::setValue(const DataValue& v)
  {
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
