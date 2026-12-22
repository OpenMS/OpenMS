// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------
#pragma once

#include <OpenMS/METADATA/ID/IdentificationData.h>
#include <OpenMS/METADATA/PeptideIdentificationList.h>

namespace OpenMS
{
class FeatureMap;
class ConsensusMap;

/**
  @brief Explicit conversions between owning identifications and established peptide/protein values.

  Imports reject heterogeneous primary PSM score definitions; normalize them first. Export
  rejects unrepresentable information by default. ALLOW returns a loss report instead of
  silently discarding information. No inference freshness is inferred from current matches.
  @ingroup Metadata
*/
class OPENMS_DLLAPI IdentificationDataAdapter
{
public:
  /// REJECT, not STRICT: <windows.h> defines STRICT as a macro
  enum class LossPolicy
  {
    REJECT,
    ALLOW
  };
  enum class MissingLinkPolicy
  {
    REJECT,
    PRUNE
  };
  struct OPENMS_DLLAPI ExportOptions
  {
    LossPolicy loss_policy = LossPolicy::REJECT;
    bool include_inference = true;
    std::optional<std::string> inference_result;
  };
  using QueryReference = IdentificationData::QueryReference;
  struct OPENMS_DLLAPI ImportResult
  {
    IdentificationData data;
    std::vector<QueryReference> queries; ///< In the original peptide-identification order.
  };
  struct OPENMS_DLLAPI LegacyResult
  {
    std::vector<ProteinIdentification> proteins;
    PeptideIdentificationList peptides;
    std::vector<QueryReference> queries; ///< Parallel to peptides.
    std::vector<std::string> losses;
  };
  struct OPENMS_DLLAPI FeatureAssociation
  {
    bool unassigned = false;
    std::vector<Size> feature_path; ///< Top-level index followed by subordinate indices.
    QueryReference query;
    std::vector<IdentificationData::MatchId> matches;
  };
  struct OPENMS_DLLAPI FeatureImportResult
  {
    IdentificationData data;
    std::vector<FeatureAssociation> associations;
  };

  /**
    @brief Import with exact observation mappings, including identifications with no hits.

    A run takes the score type of the first peptide identification of its legacy protein run; identifications of
    other score types get runs of their own (written into that protein run by export). An identification without hits
    whose score type is not empty and is that of no identification with hits of its protein run joins the run of that
    protein run instead (a run of its own would declare a score that the one score schema of the data rejects); its
    score type stays metadata of the identification ("identification:legacy_score_type",
    "identification:legacy_higher_score_better"), which export restores while it has no matches. Only identifications
    with hits declare scores, so the run of a protein run without hits is scoreless.
  */
  static ImportResult importLegacy(const std::vector<ProteinIdentification>& proteins, const PeptideIdentificationList& peptides);
  /// Convenience import without the optional legacy-order mapping.
  static IdentificationData fromLegacy(const std::vector<ProteinIdentification>& proteins, const PeptideIdentificationList& peptides);
  /// Strict export with automatic selection only when an inference result is unambiguous.
  static LegacyResult toLegacy(const IdentificationData& data);
  static LegacyResult toLegacy(const IdentificationData& data, const ExportOptions& options);
  /// Explicit chemical materialization using the run's retained custom modification definitions.
  static PeptideHit materializePeptide(const IdentificationData::Run& run, const IdentificationData::Match& match, IdentificationData::ScoreId score);
  /// Collect live associations while retaining map values outside the identification model.
  static FeatureImportResult fromFeatureMap(const FeatureMap& map);
  static FeatureImportResult fromConsensusMap(const ConsensusMap& map);
  /// Prune deleted candidate links, or throw without changing any associations.
  static Size reconcileAssociations(const IdentificationData& data, std::vector<FeatureAssociation>& associations, MissingLinkPolicy policy);
  /// Replace identification annotations only; retain measured features, channels and intensities.
  static std::vector<std::string> applyToFeatureMap(const IdentificationData& data,
                                                    const std::vector<FeatureAssociation>& associations,
                                                    FeatureMap& map,
                                                    const ExportOptions& options,
                                                    MissingLinkPolicy policy);
  static std::vector<std::string> applyToConsensusMap(const IdentificationData& data,
                                                      const std::vector<FeatureAssociation>& associations,
                                                      ConsensusMap& map,
                                                      const ExportOptions& options,
                                                      MissingLinkPolicy policy);

  /**
    @brief Run settings from a legacy protein run: search engine and version, date, search parameters and metadata

    The protein values of the legacy run belong to an inference result, its identifier is the run name, its
    files ('spectra_data') are the sources of the run and its database (db, db_version and taxonomy of the
    search parameters, see databaseFromLegacy()) is a database of the run, so none of them are settings.
  */
  static IdentificationData::RunSettings settingsFromLegacy(const ProteinIdentification& proteins);
  /// The database that legacy search parameters name.
  static IdentificationData::Database databaseFromLegacy(const SearchParameters& search);
  /**
    @brief A legacy protein run without proteins, identifier and files, from the settings and the first database of @p run

    If import kept a legacy protein run without an inference result although its score type was not that of the
    PSMs (e.g. empty, or the search engine score after rescoring), the settings metadata
    'identification:legacy_protein_score_type' and 'identification:legacy_protein_higher_score_better' hold it,
    and the result takes them as its score type and direction.
  */
  static ProteinIdentification settingsToLegacy(const IdentificationData::Run& run);
  /**
    @brief The protein hits of an inference result, completed from the database sequences of its input runs

    An import keeps a protein's sequence, description and metadata once, in the database sequences of its run;
    the hits of its inference result hold the inference values (score, rank, coverage, modifications) and the
    target/decoy state. The completed hits add what a hit does not have itself from the database sequence of its
    qualified accession, as the legacy protein run had it.
  */
  static std::vector<ProteinHit> proteinHits(const IdentificationData& data, const IdentificationData::InferenceResult& result);

  /**
    @name Legacy file lists

    A legacy protein run lists its files in 'spectra_data', and its peptide identifications point into
    that list with the meta value 'id_merge_index'. Natively, the sources of a run are that list, so the
    position of a source is the legacy index and identifications need no index of their own. A source
    without a path stands for a file that is not known.
  */
  //@{
  /// Add one source per legacy file to @p run, in order, including files without identifications and repeated files.
  static void addLegacySources(IdentificationData::Run& run, const StringList& files);
  /**
    @brief The source of a legacy peptide identification in a run set up by addLegacySources() for @p n_files files

    This is the source at its 'id_merge_index', or the only file of a single-file run. Otherwise its file
    is not known, and the result is the first source without a path, which is added if there is none.

    @throw Exception::InvalidParameter if 'id_merge_index' is not an index into the @p n_files files
  */
  static IdentificationData::SourceId legacySource(IdentificationData::Run& run, Size n_files, const PeptideIdentification& item);
  /**
    @brief The score of @p hit, a hit of @p item

    @throw Exception::InvalidParameter naming the identification if the score is not finite, as identification data holds
    finite scores only (NaN is the missing value of its score columns)
  */
  static double legacyScore(const PeptideIdentification& item, const PeptideHit& hit);
  /// The legacy file list of @p run: the paths of its sources that name a file, in order.
  static StringList legacyFiles(const IdentificationData::Run& run);
  //@}
};
} // namespace OpenMS
