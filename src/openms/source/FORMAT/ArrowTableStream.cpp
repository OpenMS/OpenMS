// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Julianus Pfeuffer $
// --------------------------------------------------------------------------

#include <OpenMS/FORMAT/ArrowTableStream.h>

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/FORMAT/ConsensusMapArrowIO.h>
#include <OpenMS/FORMAT/FeatureMapArrowIO.h>
#include <OpenMS/FORMAT/IdentificationDataArrow.h>
#include <OpenMS/FORMAT/ProteinIdentificationArrowIO.h>
#include <OpenMS/METADATA/ID/IdentificationDataConverter.h>

#include <arrow/c/abi.h>
#include <arrow/c/bridge.h>
#include <arrow/record_batch.h>
#include <arrow/table.h>

namespace OpenMS
{
  namespace
  {
    std::shared_ptr<arrow::Table> importTable(::ArrowArrayStream* stream)
    {
      if (!stream || !stream->release)
      {
        throw Exception::ConversionError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                         "Expected an unconsumed Arrow C stream");
      }

      auto reader = arrow::ImportRecordBatchReader(stream);
      if (!reader.ok())
      {
        throw Exception::ConversionError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                         "Failed to import Arrow stream: " + reader.status().ToString());
      }
      auto table = (*reader)->ToTable();
      if (!table.ok())
      {
        throw Exception::ConversionError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                         "Failed to read Arrow stream: " + table.status().ToString());
      }
      return *std::move(table);
    }
  }

  ArrowTableStream::Ptr ArrowTableStream::allocate()
  {
    return Ptr(new ::ArrowArrayStream{}, destroy);
  }

  void ArrowTableStream::destroy(::ArrowArrayStream* stream) noexcept
  {
    if (stream && stream->release)
    {
      stream->release(stream);
    }
    delete stream;
  }

  ArrowTableStream::Ptr ArrowTableStream::exportTable_(const std::shared_ptr<arrow::Table>& table)
  {
    if (!table)
    {
      throw Exception::ConversionError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                       "Arrow export did not produce a table");
    }
    auto stream = allocate();
    auto status = arrow::ExportRecordBatchReader(std::make_shared<arrow::TableBatchReader>(table), stream.get());
    if (!status.ok())
    {
      throw Exception::ConversionError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                       "Failed to export Arrow stream: " + status.ToString());
    }
    return stream;
  }

  ArrowTableStream::Ptr ArrowTableStream::exportFeatures(const FeatureMap& map)
  {
    return exportTable_(FeatureMapArrowIO::exportFeaturesToArrow(map));
  }

  ArrowTableStream::Ptr ArrowTableStream::exportPSMs(const FeatureMap& map)
  {
    return exportTable_(FeatureMapArrowIO::exportPSMsToArrow(map));
  }

  ArrowTableStream::Ptr ArrowTableStream::exportFeatures(const ConsensusMap& map)
  {
    return exportTable_(ConsensusMapArrowIO::exportFeaturesToArrow(map));
  }

  ArrowTableStream::Ptr ArrowTableStream::exportPSMs(const ConsensusMap& map)
  {
    return exportTable_(ConsensusMapArrowIO::exportPSMsToArrow(map));
  }

  ArrowTableStream::Ptr ArrowTableStream::exportProteins(const std::vector<ProteinIdentification>& ids)
  {
    return exportTable_(ProteinIdentificationArrowIO::exportProteinsToArrow(ids));
  }

  ArrowTableStream::Ptr ArrowTableStream::exportProteinGroups(const std::vector<ProteinIdentification>& ids)
  {
    return exportTable_(ProteinIdentificationArrowIO::exportProteinGroupsToArrow(ids));
  }

  ArrowTableStream::Ptr ArrowTableStream::exportSearchParams(const std::vector<ProteinIdentification>& ids)
  {
    return exportTable_(ProteinIdentificationArrowIO::exportSearchParamsToArrow(ids));
  }

  ArrowTableStream::Ptr ArrowTableStream::exportMatches(const IdentificationData& data)
  {
    return exportTable_(IdentificationDataArrow::matchTable(data));
  }

  ArrowTableStream::Ptr ArrowTableStream::exportMatches(const IdentificationData& data, const IdentificationDataFile::Projection& projection)
  {
    return exportTable_(IdentificationDataArrow::matchTable(data, projection));
  }

  bool ArrowTableStream::importFeatures(::ArrowArrayStream* stream, FeatureMap& map)
  {
    return FeatureMapArrowIO::importFeaturesFromArrow(importTable(stream), map);
  }

  bool ArrowTableStream::importPSMs(::ArrowArrayStream* stream, FeatureMap& map)
  {
    const auto table = importTable(stream);
    // added to the identifications of the map, as peptide identifications
    auto identifications = IdentificationDataConverter::exportMapIdentifications(map);
    if (!FeatureMapArrowIO::importPSMsFromArrow(table, map, identifications))
    {
      return false;
    }
    IdentificationDataConverter::importMapIdentifications(map, identifications);
    return true;
  }

  bool ArrowTableStream::importFeatures(::ArrowArrayStream* stream, ConsensusMap& map)
  {
    return ConsensusMapArrowIO::importFeaturesFromArrow(importTable(stream), map);
  }

  bool ArrowTableStream::importPSMs(::ArrowArrayStream* stream, ConsensusMap& map)
  {
    const auto table = importTable(stream);
    // added to the identifications of the map, as peptide identifications
    auto identifications = IdentificationDataConverter::exportMapIdentifications(map);
    if (!ConsensusMapArrowIO::importPSMsFromArrow(table, map, identifications))
    {
      return false;
    }
    IdentificationDataConverter::importMapIdentifications(map, identifications);
    return true;
  }

  bool ArrowTableStream::importProteins(::ArrowArrayStream* stream, std::vector<ProteinIdentification>& ids)
  {
    return ProteinIdentificationArrowIO::importProteinsFromArrow(importTable(stream), ids);
  }

  bool ArrowTableStream::importProteinGroups(::ArrowArrayStream* stream, std::vector<ProteinIdentification>& ids)
  {
    return ProteinIdentificationArrowIO::importProteinGroupsFromArrow(importTable(stream), ids);
  }

  bool ArrowTableStream::importSearchParams(::ArrowArrayStream* stream, std::vector<ProteinIdentification>& ids)
  {
    return ProteinIdentificationArrowIO::importSearchParamsFromArrow(importTable(stream), ids);
  }
}
