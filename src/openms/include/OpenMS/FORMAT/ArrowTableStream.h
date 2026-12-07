// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Julianus Pfeuffer $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/config.h>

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
    buffers alive independently of the source OpenMS object. Import consumes the
    stream (not its storage) and buffers remain owned by the producer's release
    callbacks. Malformed streams or failed conversions throw
    Exception::ConversionError; import methods return false for incompatible tables.

    @ingroup FileIO
  */
  class ArrowTableStream
  {
  public:
    /// Owning handle for the C struct; releases an unconsumed stream before freeing its storage.
    using Ptr = std::unique_ptr<::ArrowArrayStream, void (*)(::ArrowArrayStream*) noexcept>;

    /// Allocate an empty, zero-initialized stream for a producer that writes into caller-owned storage.
    static OPENMS_DLLAPI Ptr allocate();

    /// Release and free a stream allocated by OpenMS.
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

    /// Consume the stream and populate feature or PSM rows in the destination map.
    static OPENMS_DLLAPI bool importFeatures(::ArrowArrayStream* stream, FeatureMap& map);
    static OPENMS_DLLAPI bool importPSMs(::ArrowArrayStream* stream, FeatureMap& map);
    /// Consume the stream and populate consensus feature or PSM rows in the destination map.
    static OPENMS_DLLAPI bool importFeatures(::ArrowArrayStream* stream, ConsensusMap& map);
    static OPENMS_DLLAPI bool importPSMs(::ArrowArrayStream* stream, ConsensusMap& map);
    /// Consume the stream and populate protein hits, groups, or search parameters, respectively.
    static OPENMS_DLLAPI bool importProteins(::ArrowArrayStream* stream, std::vector<ProteinIdentification>& ids);
    static OPENMS_DLLAPI bool importProteinGroups(::ArrowArrayStream* stream, std::vector<ProteinIdentification>& ids);
    static OPENMS_DLLAPI bool importSearchParams(::ArrowArrayStream* stream, std::vector<ProteinIdentification>& ids);

  private:
    static Ptr exportTable_(const std::shared_ptr<arrow::Table>& table);
  };
}
