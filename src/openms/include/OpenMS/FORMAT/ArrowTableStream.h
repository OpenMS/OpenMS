// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Julianus Pfeuffer $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/config.h>
#include <OpenMS/FORMAT/IdentificationDataFile.h>

#include <memory>
#include <vector>

struct ArrowArrayStream;

namespace arrow
{
  class Table;
}

namespace OpenMS
{
  class ConsensusMap;
  class FeatureMap;
  class MSExperiment;
  class ProteinIdentification;
  struct ArrowChromatogramExportConfig;
  struct ArrowSpectraExportConfig;

  /**
    @brief Exchange tables with another Arrow runtime through the Arrow C Stream Interface.

    All Arrow C++ operations stay in libOpenMS. An exported stream keeps its
    buffers alive independently of the source OpenMS object. Empty exports have a
    schema but no batches. Imports consume the stream (not its storage), including
    when schema validation returns false or reading fails. The caller must not
    reuse the consumed stream. Buffers remain owned by the producer's release
    callbacks.

    Imports add or update data in the destination. Empty tables succeed without
    modifying the destination if required columns are present and recognized
    columns have compatible types and nullability. Columns are matched by name.

    @throws Exception::ConversionError if a stream is already consumed or cannot be read,
      or if an export cannot be produced

    @ingroup FileIO
  */
  class ArrowTableStream
  {
  public:
    /// Owning handle for the C struct; releases an unconsumed stream before freeing its storage.
    using Ptr = std::unique_ptr<::ArrowArrayStream, void (*)(::ArrowArrayStream*) noexcept>;

    /// Allocate an empty, zero-initialized stream for a producer that writes into caller-owned storage.
    static OPENMS_DLLAPI Ptr allocate();

    /**
      @brief Release and free a stream allocated by OpenMS.

      @param[in] stream Stream storage allocated by allocate() or an export method
    */
    static OPENMS_DLLAPI void destroy(::ArrowArrayStream* stream) noexcept;

    /// Export spectra with the requested layout and filters.
    static OPENMS_DLLAPI Ptr exportSpectra(const MSExperiment& experiment, const ArrowSpectraExportConfig& config);
    /// Export chromatograms with the requested layout and filters.
    static OPENMS_DLLAPI Ptr exportChromatograms(const MSExperiment& experiment, const ArrowChromatogramExportConfig& config);

    /// Export feature or PSM rows from a feature map.
    static OPENMS_DLLAPI Ptr exportFeatures(const FeatureMap& map);
    static OPENMS_DLLAPI Ptr exportPSMs(const FeatureMap& map);
    /// Export consensus feature or PSM rows from a consensus map.
    static OPENMS_DLLAPI Ptr exportFeatures(const ConsensusMap& map);
    static OPENMS_DLLAPI Ptr exportPSMs(const ConsensusMap& map);
    /// Export protein hits, groups, or search parameters, respectively.
    static OPENMS_DLLAPI Ptr exportProteins(const std::vector<ProteinIdentification>& ids);
    static OPENMS_DLLAPI Ptr exportProteinGroups(const std::vector<ProteinIdentification>& ids);
    static OPENMS_DLLAPI Ptr exportSearchParams(const std::vector<ProteinIdentification>& ids);
    /// Export one row per match of identification data (see IdentificationDataArrow::matchTable()).
    static OPENMS_DLLAPI Ptr exportMatches(const IdentificationData& data);
    /// Export only the columns of @p projection (and the key columns); the other columns are not built.
    static OPENMS_DLLAPI Ptr exportMatches(const IdentificationData& data, const IdentificationDataFile::Projection& projection);

    /**
      @brief Append feature rows to a feature map.

      @param[in,out] stream Stream to consume
      @param[in,out] map Map to append to
      @return Whether the import succeeded
    */
    static OPENMS_DLLAPI bool importFeatures(::ArrowArrayStream* stream, FeatureMap& map);
    /**
      @brief Add the PSMs to the identification data of a feature map.

      They are added as peptide identifications are (see IdentificationDataConverter::importMapIdentifications()),
      linked to the features they reference and to the protein identification runs they name.

      @param[in,out] stream Stream to consume
      @param[in,out] map Map containing the features referenced by the PSMs
      @return Whether the import succeeded
    */
    static OPENMS_DLLAPI bool importPSMs(::ArrowArrayStream* stream, FeatureMap& map);
    /**
      @brief Append consensus feature rows to a consensus map.

      @param[in,out] stream Stream to consume
      @param[in,out] map Map to append to
      @return Whether the import succeeded
    */
    static OPENMS_DLLAPI bool importFeatures(::ArrowArrayStream* stream, ConsensusMap& map);
    /**
      @brief Add the PSMs to the identification data of a consensus map.

      They are added as peptide identifications are (see IdentificationDataConverter::importMapIdentifications()),
      linked to the consensus features they reference and to the protein identification runs they name.

      @param[in,out] stream Stream to consume
      @param[in,out] map Map containing the consensus features referenced by the PSMs
      @return Whether the import succeeded
    */
    static OPENMS_DLLAPI bool importPSMs(::ArrowArrayStream* stream, ConsensusMap& map);
    /**
      @brief Add protein hits to matching identification runs, creating runs as needed.

      @param[in,out] stream Stream to consume
      @param[in,out] ids Protein identification runs to update
      @return Whether the import succeeded
    */
    static OPENMS_DLLAPI bool importProteins(::ArrowArrayStream* stream, std::vector<ProteinIdentification>& ids);
    /**
      @brief Add protein groups to matching identification runs, creating runs as needed.

      @param[in,out] stream Stream to consume
      @param[in,out] ids Protein identification runs to update
      @return Whether the import succeeded
    */
    static OPENMS_DLLAPI bool importProteinGroups(::ArrowArrayStream* stream, std::vector<ProteinIdentification>& ids);
    /**
      @brief Append identification runs constructed from search parameters.

      @param[in,out] stream Stream to consume
      @param[in,out] ids Protein identification runs to append to
      @return Whether the import succeeded
    */
    static OPENMS_DLLAPI bool importSearchParams(::ArrowArrayStream* stream, std::vector<ProteinIdentification>& ids);

  private:
    static Ptr exportTable_(const std::shared_ptr<arrow::Table>& table);
  };
}
