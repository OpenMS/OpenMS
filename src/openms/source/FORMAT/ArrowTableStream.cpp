// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Julianus Pfeuffer $
// --------------------------------------------------------------------------

#include <OpenMS/FORMAT/ArrowTableStream.h>

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/FORMAT/ArrowSchemaRegistry.h>
#include <OpenMS/FORMAT/ConsensusMapArrowIO.h>
#include <OpenMS/FORMAT/FeatureMapArrowIO.h>
#include <OpenMS/FORMAT/ProteinIdentificationArrowIO.h>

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

    template <typename Destination>
    bool importRows(::ArrowArrayStream* stream, Destination& destination,
                    bool (*convert)(const std::shared_ptr<arrow::Table>&, Destination&),
                    std::shared_ptr<arrow::Schema> (*expected_schema)())
    {
      auto table = importTable(stream);
      if (table->num_rows() != 0)
      {
        return convert(table, destination);
      }

      // Without rows, validate the exported schema and leave the destination untouched.
      const auto validation = ArrowSchemaValidation::validate(table, expected_schema(), ArrowSchemaValidation::Mode::Extensible);
      if (!validation.valid)
      {
        OPENMS_LOG_ERROR << "Incompatible empty Arrow table: " << validation.toString() << '\n';
      }
      return validation.valid;
    }

    std::shared_ptr<arrow::Schema> mapPSMSchema(const char* id_column)
    {
      auto fields = PSMSchema::schema()->fields();
      fields.insert(fields.begin(), arrow::field(id_column, arrow::int64()));
      return arrow::schema(std::move(fields));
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

  bool ArrowTableStream::importFeatures(::ArrowArrayStream* stream, FeatureMap& map)
  {
    return importRows(stream, map, FeatureMapArrowIO::importFeaturesFromArrow, FeatureSchema::schema);
  }

  bool ArrowTableStream::importPSMs(::ArrowArrayStream* stream, FeatureMap& map)
  {
    return importRows(stream, map, FeatureMapArrowIO::importPSMsFromArrow,
                      [] { return mapPSMSchema("feature_unique_id"); });
  }

  bool ArrowTableStream::importFeatures(::ArrowArrayStream* stream, ConsensusMap& map)
  {
    return importRows(stream, map, ConsensusMapArrowIO::importFeaturesFromArrow, ConsensusFeatureSchema::schema);
  }

  bool ArrowTableStream::importPSMs(::ArrowArrayStream* stream, ConsensusMap& map)
  {
    return importRows(stream, map, ConsensusMapArrowIO::importPSMsFromArrow,
                      [] { return mapPSMSchema("consensus_feature_unique_id"); });
  }

  bool ArrowTableStream::importProteins(::ArrowArrayStream* stream, std::vector<ProteinIdentification>& ids)
  {
    return importRows(stream, ids, ProteinIdentificationArrowIO::importProteinsFromArrow, ProteinSchema::schema);
  }

  bool ArrowTableStream::importProteinGroups(::ArrowArrayStream* stream, std::vector<ProteinIdentification>& ids)
  {
    return importRows(stream, ids, ProteinIdentificationArrowIO::importProteinGroupsFromArrow, ProteinGroupSchema::schema);
  }

  bool ArrowTableStream::importSearchParams(::ArrowArrayStream* stream, std::vector<ProteinIdentification>& ids)
  {
    return importRows(stream, ids, ProteinIdentificationArrowIO::importSearchParamsFromArrow, SearchParamsSchema::schema);
  }
}
