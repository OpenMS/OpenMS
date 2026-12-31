// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------
#include <OpenMS/CHEMISTRY/ModificationsDB.h>
#include <OpenMS/CHEMISTRY/ResidueModification.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/FORMAT/ModificationDefinitionIO.h>
#include <OpenMS/KERNEL/ConsensusMap.h>
#include <OpenMS/KERNEL/FeatureMap.h>
#include <OpenMS/METADATA/ID/IdentificationDataAdapter.h>
#include <OpenMS/METADATA/ProteinRunReferences.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <tuple>
#include <type_traits>
#include <unordered_map>
#include <unordered_set>

namespace OpenMS
{
namespace
{
  using ID = IdentificationData;
  using Adapter = IdentificationDataAdapter;

  [[noreturn]] void invalid(const std::string& message)
  { throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, message); }

  /// Settings metadata naming the legacy protein run of a run that import split off (e.g. "search:score_1").
  const std::string LEGACY_RUN = "identification:legacy_run";
  /// Settings metadata with the score type and direction ("true"/"false") of a legacy protein run that is kept
  /// without an inference result, if they are not those of the run's primary score (see settingsToLegacy()).
  const std::string LEGACY_PROTEIN_SCORE_TYPE = "identification:legacy_protein_score_type";
  const std::string LEGACY_PROTEIN_HIGHER_BETTER = "identification:legacy_protein_higher_score_better";
  /// Metadata with the score type and direction ("true"/"false") of a legacy peptide identification without hits that
  /// import put into a run of another score (see importLegacy())
  const std::string LEGACY_SCORE_TYPE = "identification:legacy_score_type";
  const std::string LEGACY_HIGHER_BETTER = "identification:legacy_higher_score_better";

  /// Add the database of a legacy search to @p run, if the search names one.
  void addLegacyDatabase(ID::Run& run, const SearchParameters& search)
  {
    const auto database = Adapter::databaseFromLegacy(search);
    if (database != ID::Database {}) run.addDatabase(database);
  }

  /// The database of a legacy run (which has at most one); an unknown database if its search names none.
  ID::DatabaseId legacyDatabase(ID::Run& run)
  { return run.getDatabases().empty() ? run.addDatabase(ID::Database {}) : run.getDatabaseId(0); }

  void loss(Adapter::LegacyResult& result, const Adapter::ExportOptions& options, const std::string& message)
  {
    if (options.loss_policy == Adapter::LossPolicy::REJECT) invalid(message);
    if (std::find(result.losses.begin(), result.losses.end(), message) == result.losses.end()) result.losses.push_back(message);
  }

  /// The legacy meta value of a target/decoy state, as PeptideHit and ProteinHit write it ("" if unknown).
  std::string targetDecoyText(ID::TargetDecoy value)
  {
    switch (value)
    {
      case ID::TargetDecoy::TARGET:
        return "target";
      case ID::TargetDecoy::DECOY:
        return "decoy";
      case ID::TargetDecoy::BOTH:
        return "target+decoy";
      default:
        return "";
    }
  }
  /// Remove a legacy meta value that a field of the owning model holds, so it is not stored twice. Export writes the
  /// field back as @p restored; a value it would write differently (other spelling or value type) is kept.
  void dropRestoredMetaValue(MetaInfoInterface& metadata, const std::string& name, const std::string& restored)
  {
    if (restored.empty() || ! metadata.metaValueExists(name)) return;
    const auto& value = metadata.getMetaValue(name);
    if (value.valueType() == DataValue::STRING_VALUE && value.toString() == restored) metadata.removeMetaValue(name);
  }
  /// The target/decoy state of a legacy peptide or protein hit, read from 'target_decoy' as PeptideHit and ProteinHit
  /// read it, but without throwing: a value they do not know (e.g. an empty one) is UNKNOWN and stays metadata.
  ID::TargetDecoy legacyTargetDecoy(const MetaInfoInterface& hit, bool protein)
  {
    if (! hit.metaValueExists("target_decoy")) return ID::TargetDecoy::UNKNOWN;
    const auto text = StringUtils::toLowered(hit.getMetaValue("target_decoy").toString());
    if (text == "target") return ID::TargetDecoy::TARGET;
    if (text == "decoy") return ID::TargetDecoy::DECOY;
    if (! protein && text == "target+decoy") return ID::TargetDecoy::BOTH;
    return ID::TargetDecoy::UNKNOWN;
  }

  void registerDefinitions(const ProteinIdentification::SearchParameters& parameters)
  {
    const auto& key = Constants::UserParam::MODIFICATION_DEFINITIONS;
    if (! parameters.metaValueExists(key)) return;
    const auto* db = ModificationsDB::getInstance();
    std::vector<ResidueModification> definitions;
    for (const auto& text : ResidueModification::splitDefinitionRecords(parameters.getMetaValue(key).toString()))
    {
      auto definition = ResidueModification::fromDefinitionString(text);
      if (db->has(definition.getFullId()))
      {
        const auto* old = db->getModification(definition.getFullId());
        if (old->getDiffFormula() != definition.getDiffFormula() || old->getDiffMonoMass() != definition.getDiffMonoMass()
            || old->getDiffAverageMass() != definition.getDiffAverageMass() || old->getOrigin() != definition.getOrigin()
            || old->getTermSpecificity() != definition.getTermSpecificity()
            || old->getNeutralLossDiffFormulas() != definition.getNeutralLossDiffFormulas())
        {
          invalid("Conflicting custom modification definition: " + definition.getFullId());
        }
      }
      definitions.push_back(std::move(definition));
    }
    // Validate every definition before registering any of them. The legacy helper logs
    // malformed definitions and continues; explicit materialization must fail instead.
    for (const auto& definition : definitions)
      db->registerDefinition(definition);
  }

  PeptideHit peptide(const ID::Run& run, const ID::Match& match, ID::ScoreId score)
  {
    if (run.getMoleculeKind() != ID::MoleculeKind::PEPTIDE || match.encoding != ID::Encoding::AA_SEQUENCE)
      invalid("Legacy peptide conversion requires AASequence-encoded peptide matches");
    // Bound access reads the match's dense scores directly instead of building the run's lookup index.
    const auto value = run.bindScore(score)(match);
    if (! value) invalid("Cannot materialize a peptide without the selected score");
    PeptideHit hit;
    static_cast<MetaInfoInterface&>(hit) = match;
    hit.setSequence(AASequence::fromString(match.representation));
    hit.setCharge(match.charge);
    hit.setScore(*value);
    hit.setPeakAnnotations(match.peak_annotations);
    std::vector<PeptideEvidence> evidence;
    for (const auto& item : match.sequence_evidence)
    {
      const auto max_position = static_cast<UInt32>(std::numeric_limits<Int>::max());
      if ((item.start && *item.start > max_position) || (item.end && *item.end > max_position))
        invalid("Sequence evidence cannot be represented by legacy peptide coordinates");
      evidence.emplace_back(item.accession, item.start ? static_cast<Int>(*item.start) : PeptideEvidence::UNKNOWN_POSITION,
                            item.end ? static_cast<Int>(*item.end) : PeptideEvidence::UNKNOWN_POSITION,
                            item.before ? item.before : PeptideEvidence::UNKNOWN_AA, item.after ? item.after : PeptideEvidence::UNKNOWN_AA);
    }
    hit.setPeptideEvidences(evidence);
    if (legacyTargetDecoy(hit, false) != match.target_decoy)
    {
      switch (match.target_decoy)
      {
        case ID::TargetDecoy::TARGET:
          hit.setTargetDecoyType(PeptideHit::TargetDecoyType::TARGET);
          break;
        case ID::TargetDecoy::DECOY:
          hit.setTargetDecoyType(PeptideHit::TargetDecoyType::DECOY);
          break;
        case ID::TargetDecoy::BOTH:
          hit.setTargetDecoyType(PeptideHit::TargetDecoyType::TARGET_DECOY);
          break;
        default:
          hit.setTargetDecoyType(PeptideHit::TargetDecoyType::UNKNOWN);
          break;
      }
    }
    return hit;
  }

  const ID::InferenceResult* selectInference(const ID& data, const ID::Run& run, const Adapter::ExportOptions& options)
  {
    if (! options.include_inference) return nullptr;
    const ID::InferenceResult* selected = nullptr;
    for (const auto& result : data.getInferenceResults())
    {
      if (options.inference_result && result.identifier != *options.inference_result) continue;
      const bool applies
        = std::any_of(result.inputs.begin(), result.inputs.end(), [&](const auto& input) { return input.run_uuid == run.getUuid(); });
      if (! applies) continue;
      if (selected) invalid("Multiple inference results apply to run " + run.getIdentifier() + "; select a result explicitly");
      selected = &result;
    }
    return selected;
  }

  ProteinIdentification legacyProteins(const ID::Run& run, Adapter::LegacyResult& result, const Adapter::ExportOptions& options)
  {
    auto proteins = Adapter::settingsToLegacy(run);
    if (run.getDatabases().size() > 1) loss(result, options, "Legacy export can name only one database per run: " + run.getIdentifier());
    proteins.setIdentifier(proteins.metaValueExists(LEGACY_RUN) ? proteins.getMetaValue(LEGACY_RUN).toString() : run.getIdentifier());
    proteins.removeMetaValue(LEGACY_RUN);
    // Without an inference result, the legacy run takes the primary score as its score type, as search engines write it,
    // unless import recorded another one.
    if (run.getPrimaryScore() && ! run.getSettings().metaValueExists(LEGACY_PROTEIN_SCORE_TYPE))
    {
      proteins.setScoreType(Adapter::legacyScoreType(run.getScoreDefinition(*run.getPrimaryScore())));
      proteins.setHigherScoreBetter(run.getScoreDefinition(*run.getPrimaryScore()).higher_better);
    }
    const auto files = Adapter::legacyFiles(run);
    if (! files.empty()) proteins.setPrimaryMSRunPath(files);
    if (run.getDatabaseSequences())
    {
      for (const auto& sequence : *run.getDatabaseSequences())
        if (sequence.target_decoy == ID::TargetDecoy::BOTH)
          loss(result, options, "Legacy proteins cannot represent a combined target/decoy database sequence");
      proteins.setHits(Adapter::proteinHits(run));
    }
    return proteins;
  }

  // Inference score definitions have no legacy field. They travel as prefixed metadata of the
  // legacy protein run, and import removes them again.
  const std::string INFERENCE_SCORE_PREFIX = "identification:inference:";

  void writeScoreDefinition(MetaInfoInterface& target, const std::string& role, const ID::ScoreDefinition& definition)
  {
    const auto prefix = INFERENCE_SCORE_PREFIX + role + ":";
    target.setMetaValue(prefix + "name", definition.name);
    target.setMetaValue(prefix + "higher_better", definition.higher_better ? "true" : "false");
    target.setMetaValue(prefix + "scope", static_cast<Int>(definition.scope));
    for (const auto& [field, value] : {std::pair {"accession", &definition.accession},
                                       std::pair {"software", &definition.software},
                                       std::pair {"software_version", &definition.software_version},
                                       std::pair {"calibration", &definition.calibration},
                                       std::pair {"aggregation", &definition.aggregation}})
      if (! value->empty()) target.setMetaValue(prefix + field, *value);
    std::vector<std::string> keys;
    definition.parameters.getKeys(keys);
    for (const auto& key : keys)
      target.setMetaValue(prefix + "parameter:" + key, definition.parameters.getMetaValue(key));
  }

  std::optional<ID::ScoreDefinition> takeScoreDefinition(MetaInfoInterface& source, const std::string& role)
  {
    const auto prefix = INFERENCE_SCORE_PREFIX + role + ":";
    std::vector<std::string> keys;
    source.getKeys(keys);
    std::erase_if(keys, [&](const auto& key) { return ! key.starts_with(prefix); });
    if (keys.empty()) return std::nullopt;
    if (! source.metaValueExists(prefix + "name")) invalid("Incomplete legacy inference score definition: " + role);
    ID::ScoreDefinition definition;
    for (const auto& key : keys)
    {
      const auto field = key.substr(prefix.size());
      const auto& value = source.getMetaValue(key);
      if (field.starts_with("parameter:"))
        definition.parameters.setMetaValue(field.substr(std::string("parameter:").size()), value);
      else if (field == "higher_better")
      {
        if (value.toString() != "true" && value.toString() != "false") invalid("Invalid legacy inference score direction: " + key);
        definition.higher_better = value.toString() == "true";
      }
      else if (field == "scope")
      {
        const Int scope = value.valueType() == DataValue::INT_VALUE ? static_cast<Int>(value) : -1;
        if (scope < 0 || scope > static_cast<Int>(ID::ScoreScope::OTHER)) invalid("Invalid legacy inference score scope: " + key);
        definition.scope = static_cast<ID::ScoreScope>(scope);
      }
      else if (field == "name") definition.name = value.toString();
      else if (field == "accession") definition.accession = value.toString();
      else if (field == "software") definition.software = value.toString();
      else if (field == "software_version") definition.software_version = value.toString();
      else if (field == "calibration") definition.calibration = value.toString();
      else if (field == "aggregation") definition.aggregation = value.toString();
      else invalid("Unknown legacy inference score field: " + key);
      source.removeMetaValue(key);
    }
    return definition;
  }

  /// The identifier of the legacy protein run that @p run was imported from (runs split off by import name it).
  std::string legacyRunName(const ID::Run& run)
  {
    const auto& settings = run.getSettings();
    return settings.metaValueExists(LEGACY_RUN) ? settings.getMetaValue(LEGACY_RUN).toString() : run.getIdentifier();
  }

  /// The legacy protein run of an inference result. In the legacy model, inference over several runs
  /// works on one merged protein run (as IDMerger or ProteinInference create it), whose PSMs locate
  /// their file through id_merge_index.
  struct LegacyInference
  {
    ProteinIdentification proteins;
    std::map<std::string, Size> file_offsets; ///< Run UUID of each joined run -> index of its first primary MS file.
  };

  LegacyInference legacyInference(const ID& data, const ID::InferenceResult& inference, Adapter::LegacyResult& result,
                                  const Adapter::ExportOptions& options)
  {
    LegacyInference merged {inference.proteins, {}};
    merged.proteins.setHits(Adapter::proteinHits(data, inference));
    if (merged.proteins.getIdentifier().empty()) merged.proteins.setIdentifier(inference.identifier);
    StringList files;
    Size file_groups = 0; ///< Joined runs with files of their own in the merged list
    std::vector<const ID::Run*> joined;
    const ID::InferenceInput* first_input = nullptr;
    for (const auto& input : inference.inputs)
    {
      const auto* run = data.findRunByUuid(input.run_uuid);
      // Inputs that are no longer part of the dataset contribute no PSMs.
      if (! run || run->getMoleculeKind() != ID::MoleculeKind::PEPTIDE || merged.file_offsets.contains(run->getUuid())) continue;
      if (first_input)
      {
        // A run only joins if its PSMs keep their search settings; otherwise it stays a separate protein run.
        const auto& reference = joined.front()->getSettings();
        const auto& settings = run->getSettings();
        const auto reference_search = Adapter::settingsToLegacy(*joined.front()).getSearchParameters();
        const auto search = Adapter::settingsToLegacy(*run).getSearchParameters();
        if (settings.software != reference.software || settings.software_version != reference.software_version
            || ! search.mergeable(reference_search, options.experiment_type))
        {
          loss(result, options,
               "Pooled inference input run " + run->getIdentifier() + " cannot share a legacy protein run with " + joined.front()->getIdentifier()
                 + "; it is exported without the inference result " + inference.identifier);
          continue;
        }
        if (search != reference_search)
          loss(result, options,
               "Pooled inference input run " + run->getIdentifier() + " differs in search settings from " + joined.front()->getIdentifier()
                 + "; the merged legacy protein run keeps those of " + joined.front()->getIdentifier());
        if (input.score != first_input->score)
          loss(result, options, "Legacy export cannot represent different input scores of the pooled inference result " + inference.identifier);
      }
      else
      {
        first_input = &input;
        if (input.score) writeScoreDefinition(merged.proteins, "input_score", *input.score);
      }
      // Runs that import split off one legacy run (identifications of another score type) have its files: they
      // share them instead of repeating them.
      const auto run_files = Adapter::legacyFiles(*run);
      const auto split = std::find_if(joined.begin(), joined.end(), [&](const ID::Run* other) {
        return legacyRunName(*other) == legacyRunName(*run) && Adapter::legacyFiles(*other) == run_files;
      });
      if (split != joined.end()) merged.file_offsets[run->getUuid()] = merged.file_offsets.at((*split)->getUuid());
      else
      {
        merged.file_offsets[run->getUuid()] = files.size();
        files.insert(files.end(), run_files.begin(), run_files.end());
        ++file_groups;
      }
      joined.push_back(run);
    }
    if (file_groups > 1)
    {
      for (const auto* run : joined)
        if (Adapter::legacyFiles(*run).empty())
          loss(result, options,
               "Pooled inference input run " + run->getIdentifier() + " has no primary MS file that identifies its PSMs in the merged legacy protein run");
    }
    // (no files: no list, see ProteinIdentification::setPrimaryMSRunPath())
    merged.proteins.setPrimaryMSRunPath(files);
    if (inference.protein_score) writeScoreDefinition(merged.proteins, "protein_score", *inference.protein_score);
    if (inference.group_score) writeScoreDefinition(merged.proteins, "group_score", *inference.group_score);
    // Legacy proteins are identified by accession within the protein run's database.
    for (const auto& [alias, identity] : inference.qualified_accessions)
      if (alias != identity.accession || identity.database != merged.proteins.getSearchParameters().db)
        loss(result, options, "Legacy export cannot represent proteins of several databases in the inference result " + inference.identifier);
    return merged;
  }

  /// A query of a dataset at its position: the run and source that own it.
  struct QueryPosition
  {
    Size run;    ///< Index of the run in the dataset
    Size source; ///< Index of the source in the run
    const ID::Identification* query;
  };

  /**
    The queries of a dataset, numbered run by run, to find them by reference. Maps with references as keys compare
    the UUIDs of runs in every step, and findRunByUuid() tries one run after the other: too slow for each query of a
    dataset with many runs, e.g. the identifications of many linked maps.
  */
  class QueryIndex
  {
  public:
    struct Entry
    {
      Size run; ///< Index of the run in the dataset
      const ID::Identification* query;
    };

    explicit QueryIndex(const ID& data)
    {
      for (const auto& run : data.getRuns())
      {
        runs_.emplace(run.getUuid(), numbers_.size());
        auto& numbers = numbers_.emplace_back();
        for (const auto& source : run.getSources())
          for (const auto& query : source.identifications)
          {
            numbers.emplace(query.getId().value, entries_.size());
            entries_.push_back({numbers_.size() - 1, &query});
          }
      }
    }
    std::optional<Size> findRun(const std::string& uuid) const
    {
      const auto run = runs_.find(uuid);
      return run == runs_.end() ? std::nullopt : std::optional<Size>(run->second);
    }
    std::optional<Size> find(const ID::QueryReference& reference) const
    {
      const auto run = findRun(reference.run_uuid);
      if (! run) return std::nullopt;
      const auto number = numbers_[*run].find(reference.query.value);
      return number == numbers_[*run].end() ? std::nullopt : std::optional<Size>(number->second);
    }
    /// The number of a query of the dataset, given the index of its run
    Size number(Size run, ID::QueryId query) const
    {
      return numbers_[run].at(query.value);
    }
    const Entry& operator[](Size number) const
    {
      return entries_[number];
    }
    Size size() const
    {
      return entries_.size();
    }

  private:
    std::unordered_map<std::string, Size> runs_;
    std::vector<std::unordered_map<UInt64, Size>> numbers_; ///< Query ID to number, for each run
    std::vector<Entry> entries_;
  };

  struct ReconciledAssociations
  {
    std::vector<Adapter::FeatureAssociation> associations;
    std::vector<Size> queries; ///< Number of the query of each association
    Size removed = 0;          ///< Links removed
  };

  /// The associations that the queries of @p index have (see reconcileAssociations())
  ReconciledAssociations
  reconcile(const QueryIndex& index, const std::vector<Adapter::FeatureAssociation>& associations, Adapter::MissingLinkPolicy policy)
  {
    ReconciledAssociations result;
    result.associations.reserve(associations.size());
    result.queries.reserve(associations.size());
    for (const auto& association : associations)
    {
      const auto number = index.find(association.query);
      if (! number)
      {
        if (policy == Adapter::MissingLinkPolicy::REJECT) invalid("Feature association references a removed query");
        result.removed += std::max<Size>(1, association.matches.size());
        continue;
      }
      const auto& matches = index[*number].query->getMatches();
      auto retained = association;
      retained.matches.clear();
      for (const auto match : association.matches)
      {
        const bool live = std::any_of(matches.begin(), matches.end(), [&](const auto& item) { return item.getId() == match; });
        if (live) retained.matches.push_back(match);
        else
        {
          if (policy == Adapter::MissingLinkPolicy::REJECT) invalid("Feature association references a removed or foreign candidate");
          ++result.removed;
        }
      }
      result.associations.push_back(std::move(retained));
      result.queries.push_back(*number);
    }
    return result;
  }

  /**
    The queries of @p data in the order in which export writes them: by query ID across all runs if no ID occurs in
    two runs, as after an import, which numbers the queries in their legacy order; otherwise run by run (runs that
    were created independently, e.g. merged), the queries of each run by ID. Either way the queries of a run follow
    their IDs across its sources, i.e. the order in which they were added.
  */
  std::vector<QueryPosition> queryOrder(const ID& data)
  {
    std::vector<QueryPosition> order;
    for (Size r = 0; r < data.getRuns().size(); ++r)
    {
      const auto& sources = data.getRuns()[r].getSources();
      for (Size s = 0; s < sources.size(); ++s)
        for (const auto& query : sources[s].identifications)
          order.push_back({r, s, &query});
    }
    std::stable_sort(order.begin(), order.end(), [](const auto& a, const auto& b) { return a.query->getId() < b.query->getId(); });
    const bool shared_ids = std::adjacent_find(order.begin(), order.end(), [](const auto& a, const auto& b) {
                              return a.query->getId() == b.query->getId();
                            }) != order.end();
    if (shared_ids)
      std::sort(order.begin(), order.end(),
                [](const auto& a, const auto& b) { return std::make_pair(a.run, a.query->getId()) < std::make_pair(b.run, b.query->getId()); });
    return order;
  }

  std::vector<Adapter::FeatureAssociation> makeAssociations(const Adapter::ImportResult& imported, std::vector<Adapter::FeatureAssociation> locations)
  {
    for (Size i = 0; i < locations.size(); ++i)
    {
      locations[i].query = imported.queries[i];
      const auto* run = imported.data.findRunByUuid(locations[i].query.run_uuid);
      for (const auto& match : run->getIdentification(locations[i].query.query).getMatches())
        locations[i].matches.push_back(match.getId());
    }
    return locations;
  }

  /// Whether export rebuilds the legacy protein run @p original exactly from the settings and database sequences
  /// of @p run, so that an inference result holding @p original would only repeat them.
  bool rebuildsLegacyProteins(const ID::Run& run, const ProteinIdentification& original)
  {
    Adapter::LegacyResult scratch;
    Adapter::ExportOptions options;
    options.loss_policy = Adapter::LossPolicy::ALLOW;
    const auto rebuilt = legacyProteins(run, scratch, options);
    return scratch.losses.empty() && rebuilt == original;
  }

  /**
    Whether @p run represents the legacy protein run @p original without an inference result. The score type
    of a protein run without protein scores is often empty, or still that of the search engine after PSM
    rescoring; if that is all export cannot rebuild, it is recorded in the run settings.
  */
  bool representsLegacyProteins(ID::Run& run, const ProteinIdentification& original)
  {
    if (rebuildsLegacyProteins(run, original)) return true;
    const auto previous = run.getSettings();
    auto settings = previous;
    settings.setMetaValue(LEGACY_PROTEIN_SCORE_TYPE, original.getScoreType());
    settings.setMetaValue(LEGACY_PROTEIN_HIGHER_BETTER, original.isHigherScoreBetter() ? "true" : "false");
    run.setSettings(settings);
    if (rebuildsLegacyProteins(run, original)) return true;
    run.setSettings(previous);
    return false;
  }

  /// @p item, exported from the @p query of @p association, with the hits of the matches of the association only
  PeptideIdentification linkedPeptide(const ID::Identification& query, PeptideIdentification item, const Adapter::FeatureAssociation& association)
  {
    auto& hits = item.getHits();
    if (hits.size() != query.getMatches().size()) invalid("Lossy candidate export cannot be used for feature associations");
    std::set<ID::MatchId> retained(association.matches.begin(), association.matches.end());
    std::vector<PeptideHit> linked;
    linked.reserve(retained.size());
    for (Size i = 0; i < query.getMatches().size(); ++i)
    {
      if (retained.contains(query.getMatches()[i].getId())) linked.push_back(std::move(hits[i]));
    }
    item.setHits(std::move(linked));
    return item;
  }
} // namespace

IdentificationDataAdapter::ImportResult IdentificationDataAdapter::importLegacy(const std::vector<ProteinIdentification>& proteins,
                                                                                const PeptideIdentificationList& peptides)
{
  ImportResult result;
  auto definitions = ModificationDefinitionIO::collect(proteins, peptides);
  std::map<std::string, ProteinIdentification> originals;
  std::map<std::string, Size> file_counts;
  std::map<std::string, bool> catalogues;
  struct InferenceScores
  {
    std::optional<ID::ScoreDefinition> protein, group, input;
  };
  std::map<std::string, InferenceScores> inference_scores;
  for (auto protein : proteins)
  {
    if (originals.contains(protein.getIdentifier())) invalid("Duplicate legacy protein run identifier: " + protein.getIdentifier());
    // Score definitions of an exported inference result belong to that result, not to the run.
    inference_scores[protein.getIdentifier()] = {takeScoreDefinition(protein, "protein_score"), takeScoreDefinition(protein, "group_score"),
                                                 takeScoreDefinition(protein, "input_score")};
    auto params = protein.getSearchParameters();
    ModificationDefinitionIO::attach(params, definitions[protein.getIdentifier()]);
    protein.setSearchParameters(params);
    file_counts[protein.getIdentifier()] = protein.nrPrimaryMSRunPaths();
    // Database sequences need distinct accessions. A protein list with empty or repeated accessions (which legacy
    // runs allow) has no catalogue; its inference result keeps the complete protein hits instead.
    std::set<std::string> accessions;
    catalogues[protein.getIdentifier()] = std::all_of(protein.getHits().begin(), protein.getHits().end(), [&](const ProteinHit& hit) {
      return ! hit.getAccession().empty() && accessions.insert(hit.getAccession()).second;
    });
    originals.emplace(protein.getIdentifier(), std::move(protein));
  }
  using Contract = std::tuple<std::string, std::string, bool>;
  std::map<Contract, std::string> contracts;
  std::map<std::string, std::vector<std::string>> input_runs;
  std::set<std::string> used_names;
  for (const auto& [name, original] : originals)
    used_names.insert(name);

  // The scores of the identifications with hits, per protein run
  std::map<std::string, std::set<std::pair<std::string, bool>>> hit_scores;
  for (const auto& item : peptides)
    if (! item.getHits().empty()) hit_scores[item.getIdentifier()].emplace(item.getScoreType(), item.isHigherScoreBetter());

  auto create_run = [&](const Contract& contract) -> ID::Run& {
    const auto& original_id = std::get<0>(contract);
    const auto original = originals.find(original_id);
    if (original == originals.end()) invalid(ProteinRunReferences::missingRunMessage(original_id));
    auto found = contracts.find(contract);
    if (found != contracts.end()) return result.data.getRun(found->second);
    std::string name = original_id;
    if (! input_runs[original_id].empty())
    {
      Size suffix = 1;
      do
      {
        name = original_id + ":score_" + std::to_string(suffix++);
      } while (used_names.contains(name));
    }
    used_names.insert(name);
    auto& run = result.data.addRun(name);
    const auto& configuration = original->second;
    auto settings = settingsFromLegacy(configuration);
    if (name != original_id) settings.setMetaValue(LEGACY_RUN, original_id);
    run.setSettings(settings);
    // The files of the legacy run become the sources of the run.
    StringList files;
    configuration.getPrimaryMSRunPath(files);
    addLegacySources(run, files);
    // The database of the legacy run's search becomes the database of the run.
    addLegacyDatabase(run, configuration.getSearchParameters());
    std::vector<ID::DatabaseSequence> sequences;
    for (const auto& hit : catalogues.at(original_id) ? original->second.getHits() : std::vector<ProteinHit> {})
    {
      ID::DatabaseSequence sequence;
      static_cast<MetaInfoInterface&>(sequence) = hit;
      sequence.database = legacyDatabase(run);
      sequence.accession = hit.getAccession();
      sequence.sequence = hit.getSequence();
      sequence.description = hit.getDescription();
      // ProteinHit keeps its description as the meta value "Description"; the field holds it.
      dropRestoredMetaValue(sequence, "Description", sequence.description);
      sequence.target_decoy = legacyTargetDecoy(hit, true);
      dropRestoredMetaValue(sequence, "target_decoy", targetDecoyText(sequence.target_decoy));
      sequences.push_back(std::move(sequence));
    }
    if (catalogues.at(original_id)) run.setDatabaseSequences(std::move(sequences));
    ID::ScoreDefinition definition;
    definition.name = std::get<1>(contract);
    definition.higher_better = std::get<2>(contract);
    // Several tools of OpenMS 3.6 wrote hits without a score type; they keep their scores under a neutral name.
    if (definition.name.empty())
      if (const auto hits = hit_scores.find(original_id); hits != hit_scores.end() && hits->second.contains({"", definition.higher_better}))
        definition.name = UNNAMED_SCORE;
    // A derived score belongs to the tool that recorded itself as its producer, not to the search engine.
    std::tie(definition.software, definition.software_version) = configuration.getScoreSoftware(definition.name);
    if (! definition.name.empty())
    {
      const auto score = run.addScore(definition);
      run.setPrimaryScore(score);
    }
    contracts.emplace(contract, name);
    input_runs[original_id].push_back(name);
    return run;
  };

  // The runs follow the legacy protein runs, so export lists the protein runs in their original order. A run
  // takes the score of the first identification that refers to it; identifications with other scores get runs of their own.
  // An identification without hits scores nothing, so only identifications with hits declare scores: an identification
  // without hits whose score type is not empty and that of no identification with hits of its protein run (e.g. a
  // spectrum without identification for which a tool reported another score, or any identification of a protein run
  // without hits, such as a file in which nothing was identified) joins the run of its protein run, and keeps its score
  // type as metadata, which export restores. A run of its own would declare a score (with the software and version of
  // its protein run) that the one score schema of the data may reject, although no value needs it. The run of a
  // protein run without hits is therefore scoreless.
  const auto own_score = [&](const PeptideIdentification& item) {
    if (! item.getHits().empty() || item.getScoreType().empty()) return true;
    const auto found = hit_scores.find(item.getIdentifier());
    return found != hit_scores.end() && found->second.contains({item.getScoreType(), item.isHigherScoreBetter()});
  };
  std::map<std::string, Contract> first_contracts;
  for (const auto& item : peptides)
    if (own_score(item)) first_contracts.try_emplace(item.getIdentifier(), Contract {item.getIdentifier(), item.getScoreType(), item.isHigherScoreBetter()});
  // (only protein runs without hits whose identifications all have a score type lack one now)
  for (const auto& item : peptides)
    first_contracts.try_emplace(item.getIdentifier(), Contract {item.getIdentifier(), "", true});
  for (const auto& protein : proteins)
  {
    // Protein-only runs are legitimate and remain representable after an empty search.
    const auto first = first_contracts.find(protein.getIdentifier());
    create_run(first == first_contracts.end() ? Contract {protein.getIdentifier(), "", true} : first->second);
  }

  for (Size index = 0; index < peptides.size(); ++index)
  {
    const auto& item = peptides[index];
    const bool own = own_score(item);
    auto& run = create_run(own ? Contract {item.getIdentifier(), item.getScoreType(), item.isHigherScoreBetter()} : first_contracts.at(item.getIdentifier()));
    // Multiple files without an explicit index leave the file unknown. Neither basename
    // matching nor consensus map indices resolve this.
    const auto source = legacySource(run, file_counts.at(item.getIdentifier()), item);
    ID::Observation observation;
    static_cast<MetaInfoInterface&>(observation) = item;
    // The source is the file, so export writes the index into the legacy file list of a run with several files;
    // in a single-file run, where export writes none, an index (which can only name that file) stays metadata.
    if (file_counts.at(item.getIdentifier()) > 1) observation.removeMetaValue(Constants::UserParam::ID_MERGE_INDEX);
    observation.data_id = item.getSpectrumReference();
    dropRestoredMetaValue(observation, Constants::UserParam::SPECTRUM_REFERENCE, observation.data_id);
    if (! own)
    {
      observation.setMetaValue(LEGACY_SCORE_TYPE, item.getScoreType());
      observation.setMetaValue(LEGACY_HIGHER_BETTER, item.isHigherScoreBetter() ? "true" : "false");
    }
    if (item.hasRT()) observation.rt = item.getRT();
    if (item.hasMZ()) observation.mz = item.getMZ();
    // Query IDs follow the legacy order across all runs, so export restores that order (see queryOrder()).
    auto query = run.importIdentification(source, ID::QueryId {index + 1}, std::move(observation));
    result.queries.push_back({run.getUuid(), query});
    for (const auto& hit : item.getHits())
    {
      ID::MatchData match;
      static_cast<MetaInfoInterface&>(match) = hit;
      match.representation = hit.getSequence().toString();
      match.charge = hit.getCharge();
      match.target_decoy = legacyTargetDecoy(hit, false);
      dropRestoredMetaValue(match, "target_decoy", targetDecoyText(match.target_decoy));
      match.peak_annotations = hit.getPeakAnnotations();
      for (const auto& item_evidence : hit.getPeptideEvidences())
      {
        ID::SequenceEvidence evidence;
        evidence.database = legacyDatabase(run);
        evidence.accession = item_evidence.getProteinAccession();
        if (item_evidence.getStart() != PeptideEvidence::UNKNOWN_POSITION)
        {
          if (item_evidence.getStart() < 0) invalid("Unsupported negative sequence evidence start");
          evidence.start = static_cast<UInt32>(item_evidence.getStart());
        }
        if (item_evidence.getEnd() != PeptideEvidence::UNKNOWN_POSITION)
        {
          if (item_evidence.getEnd() < 0) invalid("Unsupported negative sequence evidence end");
          evidence.end = static_cast<UInt32>(item_evidence.getEnd());
        }
        evidence.before = item_evidence.getAABefore();
        evidence.after = item_evidence.getAAAfter();
        match.sequence_evidence.push_back(std::move(evidence));
      }
      run.addMatch(query, match, {legacyScore(item, hit)});
    }
  }
  std::vector<ProteinHit> empty_hits;
  for (const auto& protein : proteins)
  {
    const auto& name = protein.getIdentifier();
    const auto& original = originals.at(name);
    // Search engines list the proteins of their matches, with no inference: if export rebuilds that list from
    // the run's database sequences, the run needs no inference result. (A protein run without peptide
    // identifications keeps one.)
    const auto& scores = inference_scores[name];
    if (first_contracts.contains(name) && input_runs[name].size() == 1 && ! scores.protein && ! scores.group && ! scores.input
        && representsLegacyProteins(result.data.getRun(input_runs[name].front()), original))
      continue;
    ID::InferenceResult inference;
    inference.identifier = "legacy:" + name;
    inference.proteins = original;
    // The files of the inference result are those of its input runs.
    inference.proteins.removeMetaValue("spectra_data");
    // The run's database sequences hold sequence, description and metadata of the proteins; the hits keep their
    // inference values and target/decoy state (protein FDR reads it), and export completes them (proteinHits()).
    for (auto& hit : catalogues.at(name) ? inference.proteins.getHits() : empty_hits)
    {
      hit.setSequence("");
      hit.setDescription("");
      const auto state = hit.metaValueExists("target_decoy") ? std::optional<DataValue>(hit.getMetaValue("target_decoy")) : std::nullopt;
      hit.clearMetaInfo();
      if (state) hit.setMetaValue("target_decoy", *state);
    }
    inference.protein_score = inference_scores[name].protein;
    inference.group_score = inference_scores[name].group;
    for (const auto& hit : original.getHits())
      if (! hit.getAccession().empty()) inference.qualified_accessions[hit.getAccession()] = {original.getSearchParameters().db, hit.getAccession()};
    for (const auto& run_name : input_runs[name])
    {
      const auto& run = result.data.getRun(run_name);
      ID::InferenceInput input;
      input.run_identifier = run_name;
      input.run_uuid = run.getUuid();
      input.selection = "Imported legacy run-level provenance";
      input.score = inference_scores[name].input;
      inference.inputs.push_back(std::move(input));
    }
    result.data.addInferenceResult(inference);
  }
  // Queries and candidates were appended one by one.
  std::vector<std::string> names;
  for (const auto& run : result.data.getRuns())
    names.push_back(run.getIdentifier());
  for (const auto& name : names)
    result.data.getRun(name).shrinkToFit();
  result.data.validate();
  return result;
}

namespace
{
  /// replacePrimaryScore(), keeping the previous score as the meta value @p previous_name (unless null) of the matches
  void replacePrimary(ID& data, const ID::ScoreDefinition& definition, const std::function<double(const ID::Run&, const ID::Match&, double)>& value,
                      const std::string* previous_name, bool keep_different)
  {
    const auto previous = data.getPrimaryScoreDefinition();
    if (! previous) return;
    std::vector<std::string> names;
    for (const auto& run : data.getRuns())
      if (! run.getScoreDefinitions().empty() || run.getNumberOfMatches()) names.push_back(run.getIdentifier());
    for (const auto& name : names)
    {
      auto& run = data.getRun(name);
      IdentificationDataAdapter::keepLegacyProteinScoreType(run);
      // Values first: adding a score invalidates bound views.
      std::vector<std::tuple<ID::MatchId, double, double>> values;
      values.reserve(run.getNumberOfMatches());
      const auto current = run.bindScore(*run.getPrimaryScore());
      for (const auto& source : run.getSources())
        for (const auto& query : source.identifications)
          for (const auto& match : query.getMatches())
          {
            const double old = *current(match);
            values.emplace_back(match.getId(), old, value(run, match, old));
          }
      const auto score = run.addScore(definition);
      for (const auto& [id, old, replacement] : values)
        run.setScore(id, score, replacement);
      if (previous_name == nullptr) continue;
      for (const auto& [id, old, replacement] : values)
      {
        ID::MatchData match = run.getMatch(id);
        const DataValue& existing = match.getMetaValue(*previous_name);
        if (keep_different && ! existing.isEmpty())
        {
          // The relative tolerance of IDScoreSwitcherAlgorithm
          if (std::fabs((double(existing) - old) * 2.0 / (double(existing) + old)) > 1e-6) match.setMetaValue(*previous_name + "~", old);
        }
        else
        {
          match.setMetaValue(*previous_name, old);
        }
        run.replaceMatch(id, match);
      }
    }
    data.setPrimaryScore(definition);
    if (! (*previous == definition)) data.removeScore(*previous);
  }
} // namespace

void IdentificationDataAdapter::replacePrimaryScore(ID& data, const ID::ScoreDefinition& definition,
                                                    const std::function<double(const ID::Run&, const ID::Match&, double)>& value,
                                                    const std::string& previous_suffix, bool keep_different, const std::string& previous_meta)
{
  const auto previous = data.getPrimaryScoreDefinition();
  if (! previous) return;
  const std::string previous_name = previous_meta.empty() ? legacyScoreType(*previous) + previous_suffix : previous_meta;
  // An invalid meta value name throws here, before any run gets the new score (as in FalseDiscoveryRate::apply()).
  MetaInfoInterface::metaRegistry().registerName(previous_name);
  if (keep_different) MetaInfoInterface::metaRegistry().registerName(previous_name + "~");
  replacePrimary(data, definition, value, &previous_name, keep_different);
}

void IdentificationDataAdapter::replacePrimaryScore(ID& data, const ID::ScoreDefinition& definition,
                                                    const std::function<double(const ID::Run&, const ID::Match&, double)>& value)
{
  replacePrimary(data, definition, value, nullptr, false);
}

std::string IdentificationDataAdapter::legacyIdentifier(const ID::Run& run)
{
  return run.getSettings().metaValueExists(LEGACY_RUN) ? run.getSettings().getMetaValue(LEGACY_RUN).toString() : run.getIdentifier();
}

ID::Run& IdentificationDataAdapter::unscoredRun(ID& data, const std::string& identifier)
{
  auto& run = data.getRun(identifier);
  if (! run.getPrimaryScore() || legacyScoreType(run.getScoreDefinition(*run.getPrimaryScore())).empty()) return run;
  const auto legacy = legacyIdentifier(run);
  const auto settings_of = [](const ID::Run& item) {
    auto settings = item.getSettings();
    settings.removeMetaValue(LEGACY_RUN);
    return settings;
  };
  const auto files_of = [](const ID::Run& item) {
    std::vector<ID::SourceFile> files;
    for (const auto& source : item.getSources())
      files.push_back(source.file);
    return files;
  };
  for (const auto& other : data.getRuns())
  {
    if (! other.getScoreDefinitions().empty() || other.getMoleculeKind() != run.getMoleculeKind() || legacyIdentifier(other) != legacy) continue;
    if (settings_of(other) == settings_of(run) && files_of(other) == files_of(run) && other.getDatabases() == run.getDatabases()
        && other.getDatabaseSequences() == run.getDatabaseSequences())
      return data.getRun(other.getIdentifier());
  }
  // A new run, named as import names the runs of another score type
  std::string name;
  Size suffix = 1;
  do
  {
    name = legacy + ":score_" + std::to_string(suffix++);
  } while (std::any_of(data.getRuns().begin(), data.getRuns().end(), [&](const ID::Run& item) { return item.getIdentifier() == name; }));
  // Runs are not moved when one is added, so 'run' stays valid.
  auto& added = data.addRun(name, run.getMoleculeKind());
  auto settings = run.getSettings();
  settings.setMetaValue(LEGACY_RUN, legacy);
  added.setSettings(settings);
  for (const auto& file : files_of(run))
    added.addSource(file);
  for (const auto& database : run.getDatabases())
    added.addDatabase(database);
  added.setDatabaseSequences(run.getDatabaseSequences());
  // Export writes the legacy protein run of an inference result that both runs are inputs of once.
  auto results = data.getInferenceResults();
  bool input = false;
  for (auto& result : results)
  {
    const auto found = std::find_if(result.inputs.begin(), result.inputs.end(), [&](const auto& item) { return item.run_uuid == run.getUuid(); });
    if (found == result.inputs.end()) continue;
    auto added_input = *found;
    added_input.run_identifier = added.getIdentifier();
    added_input.run_uuid = added.getUuid();
    result.inputs.push_back(std::move(added_input));
    input = true;
  }
  if (input)
  {
    data.clearInferenceResults();
    for (auto& result : results)
      data.addInferenceResult(std::move(result));
  }
  return added;
}

void IdentificationDataAdapter::keepLegacyProteinScoreType(ID::Run& run)
{
  if (! run.getPrimaryScore() || run.getSettings().metaValueExists(LEGACY_PROTEIN_SCORE_TYPE)) return;
  const auto& definition = run.getScoreDefinition(*run.getPrimaryScore());
  auto settings = run.getSettings();
  settings.setMetaValue(LEGACY_PROTEIN_SCORE_TYPE, definition.name);
  settings.setMetaValue(LEGACY_PROTEIN_HIGHER_BETTER, definition.higher_better ? "true" : "false");
  run.setSettings(settings);
}

void IdentificationDataAdapter::setLegacyProteinScoreType(ID::Run& run, const std::string& score_type, bool higher_better)
{
  auto settings = run.getSettings();
  settings.setMetaValue(LEGACY_PROTEIN_SCORE_TYPE, score_type);
  settings.setMetaValue(LEGACY_PROTEIN_HIGHER_BETTER, higher_better ? "true" : "false");
  run.setSettings(settings);
}

bool IdentificationDataAdapter::recordsLegacyProteinScoreType(const ID::Run& run)
{
  return run.getSettings().metaValueExists(LEGACY_PROTEIN_SCORE_TYPE);
}

ID::RunSettings IdentificationDataAdapter::settingsFromLegacy(const ProteinIdentification& proteins)
{
  ID::RunSettings settings;
  static_cast<MetaInfoInterface&>(settings) = proteins;
  // The files are the sources of the run (an empty list names none, see ProteinIdentification::setPrimaryMSRunPath()).
  settings.removeMetaValue("spectra_data");
  settings.software = proteins.getSearchEngine();
  settings.software_version = proteins.getSearchEngineVersion();
  settings.date = proteins.getDateTime();
  settings.search = proteins.getSearchParameters();
  settings.search.db.clear();
  settings.search.db_version.clear();
  settings.search.taxonomy.clear();
  return settings;
}

ID::Database IdentificationDataAdapter::databaseFromLegacy(const SearchParameters& search)
{
  ID::Database database;
  database.path = search.db;
  database.version = search.db_version;
  database.taxonomy = search.taxonomy;
  return database;
}

ProteinIdentification IdentificationDataAdapter::settingsToLegacy(const ID::Run& run)
{
  const auto& settings = run.getSettings();
  ProteinIdentification proteins;
  static_cast<MetaInfoInterface&>(proteins) = settings;
  proteins.setSearchEngine(settings.software);
  proteins.setSearchEngineVersion(settings.software_version);
  proteins.setDateTime(settings.date);
  auto search = settings.search;
  if (! run.getDatabases().empty())
  {
    const auto& database = run.getDatabases().front();
    search.db = database.path;
    search.db_version = database.version;
    search.taxonomy = database.taxonomy;
  }
  proteins.setSearchParameters(search);
  // The score type of a legacy protein run that import kept without an inference result
  if (proteins.metaValueExists(LEGACY_PROTEIN_SCORE_TYPE))
  {
    proteins.setScoreType(proteins.getMetaValue(LEGACY_PROTEIN_SCORE_TYPE).toString());
    proteins.removeMetaValue(LEGACY_PROTEIN_SCORE_TYPE);
  }
  if (proteins.metaValueExists(LEGACY_PROTEIN_HIGHER_BETTER))
  {
    proteins.setHigherScoreBetter(proteins.getMetaValue(LEGACY_PROTEIN_HIGHER_BETTER).toString() != "false");
    proteins.removeMetaValue(LEGACY_PROTEIN_HIGHER_BETTER);
  }
  return proteins;
}

std::vector<ProteinHit> IdentificationDataAdapter::proteinHits(const ID& data, const ID::InferenceResult& result)
{
  std::map<ID::QualifiedAccession, const ID::DatabaseSequence*> catalog;
  for (const auto& input : result.inputs)
  {
    const auto* run = data.findRunByUuid(input.run_uuid);
    if (! run || ! run->getDatabaseSequences()) continue;
    for (const auto& sequence : *run->getDatabaseSequences())
      catalog.try_emplace(run->qualify(sequence.database, sequence.accession), &sequence);
  }
  auto hits = result.proteins.getHits();
  if (catalog.empty()) return hits;
  for (auto& hit : hits)
  {
    const auto identity = result.qualified_accessions.find(hit.getAccession());
    if (identity == result.qualified_accessions.end()) continue;
    const auto found = catalog.find(identity->second);
    if (found == catalog.end()) continue;
    const auto& sequence = *found->second;
    if (hit.getSequence().empty()) hit.setSequence(sequence.sequence);
    // ProteinHit stores the description as metadata; an empty one is not written.
    if (hit.getDescription().empty() && ! sequence.description.empty()) hit.setDescription(sequence.description);
    std::vector<std::string> keys;
    sequence.getKeys(keys);
    for (const auto& key : keys)
      if (! hit.metaValueExists(key)) hit.setMetaValue(key, sequence.getMetaValue(key));
  }
  return hits;
}

ProteinIdentification IdentificationDataAdapter::proteinRun(const ID::Run& run)
{
  LegacyResult scratch;
  ExportOptions options;
  options.loss_policy = LossPolicy::ALLOW;
  return legacyProteins(run, scratch, options);
}

std::optional<ID::InferenceResult> IdentificationDataAdapter::pooledInferenceResult(const ID& data)
{
  const ID::InferenceResult* pooling = nullptr;
  const ID::Run* single_run = nullptr;
  Size uncovered = 0;
  for (const auto& run : data.getRuns())
  {
    if (run.getMoleculeKind() != ID::MoleculeKind::PEPTIDE) continue;
    const ID::InferenceResult* covering = nullptr;
    for (const auto& result : data.getInferenceResults())
    {
      for (const auto& input : result.inputs)
      {
        if (input.run_uuid != run.getUuid() || covering == &result) continue;
        if (covering != nullptr)
        {
          throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Several inference results cover run '" + run.getIdentifier() + "'");
        }
        covering = &result;
      }
    }
    if (covering == nullptr)
    {
      ++uncovered;
      single_run = &run;
    }
    else if (pooling != nullptr && pooling != covering)
    {
      uncovered = 2; // several protein runs
    }
    else
    {
      pooling = covering;
    }
  }
  if ((pooling != nullptr && uncovered > 0) || uncovered > 1)
  {
    throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                      "Protein inference over a consensus map needs its identifications in one protein run. "
                                      "Merge the runs first (ConsensusMapMergerAlgorithm::mergeAllIDRuns()).");
  }
  ID::InferenceResult result;
  if (pooling != nullptr)
  {
    result = *pooling;
    result.proteins.setHits(proteinHits(data, *pooling));
    // as export names the protein run of an inference result
    if (result.proteins.getIdentifier().empty()) result.proteins.setIdentifier(result.identifier);
  }
  else if (single_run != nullptr)
  {
    result.proteins = proteinRun(*single_run);
    result.identifier = result.proteins.getIdentifier();
    result.inputs.push_back({single_run->getIdentifier(), single_run->getUuid(), std::nullopt, ""});
  }
  else
  {
    return std::nullopt;
  }
  return result;
}

void IdentificationDataAdapter::storeInferenceResult(ID& data, const ID::InferenceResult& result)
{
  std::set<std::string> covered;
  for (const auto& input : result.inputs) covered.insert(input.run_uuid);
  std::vector<ID::InferenceResult> kept;
  for (const auto& existing : data.getInferenceResults())
  {
    if (std::none_of(existing.inputs.begin(), existing.inputs.end(), [&](const auto& input) { return covered.contains(input.run_uuid); }))
    {
      kept.push_back(existing);
    }
  }
  data.clearInferenceResults();
  for (auto& existing : kept) data.addInferenceResult(std::move(existing));
  data.addInferenceResult(result);
}

void IdentificationDataAdapter::editPooledProteins(ID& data, const std::function<void(ProteinIdentification&)>& edit)
{
  auto result = pooledInferenceResult(data);
  if (! result) throw Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "No peptide identifications to edit the proteins of");
  edit(result->proteins);
  if (result->protein_score && result->protein_score->name != result->proteins.getScoreType()) result->protein_score.reset();
  storeInferenceResult(data, *result);
}

void IdentificationDataAdapter::editInferenceResults(ID& data, const std::function<void(ProteinIdentification&)>& edit)
{
  auto results = data.getInferenceResults();
  for (auto& result : results)
  {
    edit(result.proteins);
    if (result.protein_score && result.protein_score->name != result.proteins.getScoreType()) result.protein_score.reset();
  }
  data.clearInferenceResults();
  for (auto& result : results) data.addInferenceResult(std::move(result));
}

std::vector<ProteinHit> IdentificationDataAdapter::proteinHits(const ID::Run& run)
{
  std::vector<ProteinHit> hits;
  if (! run.getDatabaseSequences()) return hits;
  for (const auto& sequence : *run.getDatabaseSequences())
  {
    ProteinHit hit;
    static_cast<MetaInfoInterface&>(hit) = sequence;
    hit.setAccession(sequence.accession);
    hit.setSequence(sequence.sequence);
    // ProteinHit stores the description as metadata; an empty one is not written.
    if (! sequence.description.empty()) hit.setDescription(sequence.description);
    // (legacy proteins cannot represent a combined target/decoy state)
    if (sequence.target_decoy != ID::TargetDecoy::BOTH)
    {
      const auto state = sequence.target_decoy == ID::TargetDecoy::TARGET  ? ProteinHit::TargetDecoyType::TARGET
                         : sequence.target_decoy == ID::TargetDecoy::DECOY ? ProteinHit::TargetDecoyType::DECOY
                                                                           : ProteinHit::TargetDecoyType::UNKNOWN;
      if (legacyTargetDecoy(hit, true) != sequence.target_decoy) hit.setTargetDecoyType(state);
    }
    hits.push_back(std::move(hit));
  }
  return hits;
}

void IdentificationDataAdapter::addLegacySources(ID::Run& run, const StringList& files)
{
  for (const auto& file : files)
  {
    ID::SourceFile source;
    source.path = file;
    run.addSource(source);
  }
}

ID::SourceId IdentificationDataAdapter::legacySource(ID::Run& run, Size n_files, const PeptideIdentification& item)
{
  if (item.metaValueExists(Constants::UserParam::ID_MERGE_INDEX))
  {
    const auto& value = item.getMetaValue(Constants::UserParam::ID_MERGE_INDEX);
    if (value.valueType() != DataValue::INT_VALUE) invalid("id_merge_index must be an integer");
    const auto index = static_cast<Int64>(value);
    if (index < 0 || static_cast<UInt64>(index) >= n_files) invalid("id_merge_index is outside the file list of its run");
    return run.getSourceId(static_cast<UInt32>(index));
  }
  if (n_files == 1) return run.getSourceId(0);
  const auto& sources = run.getSources();
  const auto unknown = std::find_if(sources.begin(), sources.end(), [](const auto& source) { return source.file.path.empty(); });
  if (unknown != sources.end()) return unknown->id;
  return run.addSource(ID::SourceFile {});
}

double IdentificationDataAdapter::legacyScore(const PeptideIdentification& item, const PeptideHit& hit)
{
  if (std::isfinite(hit.getScore())) return hit.getScore();
  std::string message = "The score '" + item.getScoreType() + "' of a hit is not finite (" + StringUtils::toStr(hit.getScore()) + "): spectrum '"
                        + item.getSpectrumReference() + "'";
  if (item.hasRT()) message += ", RT " + StringUtils::toStr(item.getRT());
  if (item.hasMZ()) message += ", m/z " + StringUtils::toStr(item.getMZ());
  message += hit.metaValueExists("label") ? ", hit '" + hit.getMetaValue("label").toString() + "'" : ", hit '" + hit.getSequence().toString() + "'";
  invalid(message + ". Identification data (and its format .idparquet) holds finite scores only; remove such hits, or write idXML.");
}

const std::string IdentificationDataAdapter::UNNAMED_SCORE = "unnamed score";
std::string IdentificationDataAdapter::legacyScoreType(const ID::ScoreDefinition& definition)
{ return definition.name == UNNAMED_SCORE ? "" : definition.name; }

StringList IdentificationDataAdapter::legacyFiles(const ID::Run& run)
{
  StringList files;
  for (const auto& source : run.getSources())
    if (! source.file.path.empty()) files.push_back(source.file.path);
  return files;
}

IdentificationData IdentificationDataAdapter::fromLegacy(const std::vector<ProteinIdentification>& proteins,
                                                         const PeptideIdentificationList& peptides)
{ return importLegacy(proteins, peptides).data; }

PeptideHit IdentificationDataAdapter::materializePeptide(const ID::Run& run, const ID::Match& match, ID::ScoreId score)
{
  registerDefinitions(run.getSettings().search);
  return peptide(run, match, score);
}

IdentificationDataAdapter::LegacyResult IdentificationDataAdapter::toLegacy(const ID& data)
{ return toLegacy(data, ExportOptions {}); }

IdentificationDataAdapter::LegacyResult IdentificationDataAdapter::toLegacy(const ID& data, const ExportOptions& options)
{
  data.validate();
  LegacyResult result;
  if (options.inference_result && ! options.include_inference) invalid("An inference result was selected while inference export is disabled");
  if (options.inference_result && std::none_of(data.getInferenceResults().begin(), data.getInferenceResults().end(), [&](const auto& item) {
        return item.identifier == *options.inference_result;
      }))
    invalid("Selected inference result does not exist");
  std::set<std::string> handled_inference;
  std::map<const ID::InferenceResult*, LegacyInference> legacy_inference;
  std::map<std::string, Size> protein_indices;
  // How the identifications of an exported run refer to its legacy protein run.
  struct RunExport
  {
    std::string identifier;  ///< Of the legacy protein run
    std::string database;    ///< Of the legacy protein run
    std::optional<ID::ScoreId> primary;
    bool merge_index = false; ///< Whether the legacy protein run has several files, which PSMs refer to by id_merge_index
    /// Per source: the index of its file in the legacy file list (in a merged protein run, after the files of
    /// the runs before), or none for a source without a path.
    std::vector<std::optional<Size>> files;
  };
  std::vector<std::optional<RunExport>> exports(data.getRuns().size());
  for (Size run_index = 0; run_index < data.getRuns().size(); ++run_index)
  {
    const auto& run = data.getRuns()[run_index];
    if (run.getMoleculeKind() != ID::MoleculeKind::PEPTIDE)
    {
      loss(result, options, "Legacy peptide/protein export cannot represent non-peptide run " + run.getIdentifier());
      continue;
    }
    // A legacy run has the path, version and taxonomy of its database (see settingsToLegacy()), but no metadata of it.
    for (const auto& database : run.getDatabases())
      if (! database.isMetaEmpty()) loss(result, options, "Legacy export cannot retain database metadata: " + run.getIdentifier());
    const LegacyInference* shared = nullptr;
    if (const auto* inference = selectInference(data, run, options))
    {
      auto found = legacy_inference.find(inference);
      if (found == legacy_inference.end()) found = legacy_inference.emplace(inference, legacyInference(data, *inference, result, options)).first;
      if (found->second.file_offsets.contains(run.getUuid()))
      {
        shared = &found->second;
        handled_inference.insert(inference->identifier);
      }
    }
    auto proteins = shared ? shared->proteins : legacyProteins(run, result, options);
    if (proteins.getIdentifier().empty()) proteins.setIdentifier(run.getIdentifier());
    // The files of the legacy protein run. In a merged protein run, those of this run start at file_offset.
    StringList legacy_paths;
    proteins.getPrimaryMSRunPath(legacy_paths);
    const Size file_offset = shared ? shared->file_offsets.at(run.getUuid()) : 0;
    const auto primary = run.getPrimaryScore();
    if (primary)
    {
      // Record a producer other than the search engine so the score definition survives the round trip.
      const auto& definition = run.getScoreDefinition(*primary);
      if (! definition.name.empty() && ! definition.software.empty()
          && std::make_pair(definition.software, definition.software_version) != proteins.getScoreSoftware(definition.name))
        proteins.setScoreSoftware(definition.name, definition.software, definition.software_version);
    }
    const auto found = protein_indices.find(proteins.getIdentifier());
    if (found == protein_indices.end())
    {
      protein_indices[proteins.getIdentifier()] = result.proteins.size();
      result.proteins.push_back(proteins);
    }
    else if (result.proteins[found->second] != proteins)
    {
      // Same legacy identifier is only shared when its complete original payload agrees. Otherwise (e.g. runs of
      // two bundles merged after a split, which kept the identifier of their original run) the run is exported
      // under its own name: a legacy identifier only links peptide to protein identifications, so nothing is lost.
      std::string identifier = run.getIdentifier();
      while (protein_indices.contains(identifier))
        identifier += ":export";
      proteins.setIdentifier(identifier);
      protein_indices[identifier] = result.proteins.size();
      result.proteins.push_back(proteins);
    }
    if (! primary && run.getNumberOfMatches())
    {
      loss(result, options, "Run has matches but no primary score: " + run.getIdentifier());
      continue;
    }
    if (run.getScoreDefinitions().size() > 1)
      loss(result, options, "Legacy export cannot retain complete secondary score definitions: " + run.getIdentifier());
    if (primary)
    {
      const auto& definition = run.getScoreDefinition(*primary);
      // A score without a recorded producer (e.g. one of legacy rescoring) takes the legacy default, the search engine.
      if (! definition.accession.empty() || definition.scope != ID::ScoreScope::MATCH || ! definition.calibration.empty()
          || ! definition.aggregation.empty() || ! definition.parameters.isMetaEmpty()
          || (! definition.software.empty()
              && std::make_pair(definition.software, definition.software_version) != proteins.getScoreSoftware(definition.name)))
        loss(result, options, "Legacy export cannot retain the complete primary score definition: " + run.getIdentifier());
    }
    registerDefinitions(run.getSettings().search);
    // A source with a path is the next file of the run's legacy file list; its identifications point
    // to it with id_merge_index if the legacy run has several files.
    RunExport exported {proteins.getIdentifier(), proteins.getSearchParameters().db, primary, legacy_paths.size() > 1, {}};
    Size file_index = 0;
    for (const auto& source : run.getSources())
    {
      const bool known = ! source.file.path.empty();
      if (! source.file.isMetaEmpty()) loss(result, options, "Legacy export cannot retain source-level metadata: " + run.getIdentifier());
      if (! source.file.identifier.empty()) loss(result, options, "Legacy export cannot retain source identifiers: " + run.getIdentifier());
      if (! known && legacy_paths.size() == 1)
        loss(result, options, "An unknown source cannot be represented in a legacy run with exactly one known source: " + run.getIdentifier());
      exported.files.push_back(known ? std::optional<Size>(file_offset + file_index++) : std::nullopt);
    }
    exports[run_index] = std::move(exported);
  }
  // The identifications in the order of their IDs, which is their legacy order after an import (see queryOrder()).
  const auto order = options.include_peptides ? queryOrder(data) : std::vector<QueryPosition> {};
  for (const auto& position : order)
  {
    if (! exports[position.run]) continue;
    const auto& run = data.getRuns()[position.run];
    const auto& exported = *exports[position.run];
    const auto& primary = exported.primary;
    const auto& query = *position.query;
    PeptideIdentification item;
    static_cast<MetaInfoInterface&>(item) = query;
    item.setIdentifier(exported.identifier);
    if (primary)
    {
      item.setScoreType(legacyScoreType(run.getScoreDefinition(*primary)));
      item.setHigherScoreBetter(run.getScoreDefinition(*primary).higher_better);
    }
    // the score type of an identification without hits in a run of another score (see importLegacy())
    if (item.metaValueExists(LEGACY_SCORE_TYPE))
    {
      if (query.getMatches().empty())
      {
        item.setScoreType(item.getMetaValue(LEGACY_SCORE_TYPE).toString());
        item.setHigherScoreBetter(item.getMetaValue(LEGACY_HIGHER_BETTER).toString() != "false");
      }
      item.removeMetaValue(LEGACY_SCORE_TYPE);
      item.removeMetaValue(LEGACY_HIGHER_BETTER);
    }
    if (query.rt) item.setRT(*query.rt);
    if (query.mz) item.setMZ(*query.mz);
    if (! query.data_id.empty()) item.setSpectrumReference(query.data_id);
    // The source decides the file: a run with several files writes the index of its file, and an index in the
    // metadata (e.g. of a single-file run) stays only if it names that file.
    const auto& file = exported.files[position.source];
    if (exported.merge_index || ! file
        || (item.metaValueExists(Constants::UserParam::ID_MERGE_INDEX)
            && (item.getMetaValue(Constants::UserParam::ID_MERGE_INDEX).valueType() != DataValue::INT_VALUE
                || static_cast<Int64>(item.getMetaValue(Constants::UserParam::ID_MERGE_INDEX)) != static_cast<Int64>(*file))))
      item.removeMetaValue(Constants::UserParam::ID_MERGE_INDEX);
    if (file && exported.merge_index) item.setMetaValue(Constants::UserParam::ID_MERGE_INDEX, static_cast<Int64>(*file));
    if (query.getSelectedMatch()) loss(result, options, "Legacy export cannot preserve an explicit selected candidate: " + run.getIdentifier());
    for (const auto& match : query.getMatches())
    {
      if (match.calculated_mz || ! match.details.value_or_default().empty())
        loss(result, options, "Legacy export cannot preserve all molecular/ion fields: " + run.getIdentifier());
      for (const auto& evidence : match.sequence_evidence)
      {
        if (run.getDatabase(evidence.database).path != exported.database)
          loss(result, options, "Legacy export cannot represent the database of sequence evidence: " + run.getIdentifier());
      }
      if (match.encoding != ID::Encoding::AA_SEQUENCE)
      {
        loss(result, options, "Legacy export cannot materialize the molecular encoding: " + run.getIdentifier());
        continue;
      }
      auto hit = peptide(run, match, *primary);
      const auto scores = run.getScores(match);
      for (Size score = 0; score < run.getScoreDefinitions().size(); ++score)
      {
        if (score == primary->value || ! scores[score]) continue;
        const auto& name = run.getScoreDefinitions()[score].name;
        if (hit.metaValueExists(name) && hit.getMetaValue(name) != DataValue(*scores[score]))
          loss(result, options, "Secondary score collides with existing metadata: " + name);
        else
          hit.setMetaValue(name, *scores[score]);
      }
      item.insertHit(std::move(hit));
    }
    result.queries.push_back({run.getUuid(), query.getId()});
    result.peptides.push_back(std::move(item));
  }
  if (options.include_inference)
  {
    for (const auto& inference : data.getInferenceResults())
    {
      if (options.inference_result && inference.identifier != *options.inference_result) continue;
      if (! handled_inference.contains(inference.identifier))
        loss(result, options, "Inference result has no representable input run: " + inference.identifier);
    }
  }
  return result;
}

namespace
{
  template<class Map>
  std::vector<IdentificationDataAdapter::FeatureAssociation> mapAssociations(const Map& map)
  {
    using ID = IdentificationData;
    using Adapter = IdentificationDataAdapter;
    const auto& data = map.getIdentificationData();
    data.validate();
    const QueryIndex index(data);
    // The matches are numbered in the order of the queries: a match by its run and ID, and the first match of each query.
    struct MatchPosition
    {
      Size query, number;
    };
    std::vector<std::unordered_map<UInt64, MatchPosition>> matches(data.getRuns().size());
    std::vector<Size> first_match;
    first_match.reserve(index.size());
    Size match_count = 0;
    // Runs that share identification IDs (combined data, e.g. linked maps) order like the unassigned ones (see queryOrder()).
    bool shared_ids = false;
    {
      std::unordered_set<UInt64> ids;
      for (Size number = 0; number < index.size(); ++number)
      {
        const auto& [run, query] = index[number];
        shared_ids = ! ids.insert(query->getId().value).second || shared_ids;
        first_match.push_back(match_count);
        for (const auto& match : query->getMatches())
          matches[run].emplace(match.getId().value, MatchPosition {number, match_count++});
      }
    }
    std::vector<bool> assigned_queries(index.size()), assigned_matches(match_count);
    std::vector<Adapter::FeatureAssociation> associations;
    const auto collect = [&](const auto& self, const auto& feature, std::vector<Size> path) -> void {
      std::map<Size, std::vector<ID::MatchId>> linked;
      for (const auto& query : feature.getIDQueries())
      {
        const auto number = index.find(query);
        if (! number) invalid("Feature association refers to a missing query");
        linked[*number];
      }
      for (const auto& match : feature.getIDMatches())
      {
        const auto run = index.findRun(match.run_uuid);
        if (! run || ! matches[*run].contains(match.match.value)) invalid("Feature association refers to a missing match");
        const auto& position = matches[*run].at(match.match.value);
        linked[position.query].push_back(match.match);
        assigned_matches[position.number] = true;
      }
      // The identifications of a feature in the order of their IDs, then of their runs: the legacy order of an import;
      // by run, then ID, if runs share IDs.
      std::vector<std::pair<Size, std::vector<ID::MatchId>>> ordered(linked.begin(), linked.end());
      std::sort(ordered.begin(), ordered.end(), [&](const auto& a, const auto& b) {
        const auto &left = index[a.first], &right = index[b.first];
        if (shared_ids) return std::make_pair(left.run, left.query->getId()) < std::make_pair(right.run, right.query->getId());
        return std::make_pair(left.query->getId(), left.run) < std::make_pair(right.query->getId(), right.run);
      });
      for (auto& [number, linked_matches] : ordered)
      {
        Adapter::FeatureAssociation association;
        association.feature_path = path;
        association.query = {data.getRuns()[index[number].run].getUuid(), index[number].query->getId()};
        association.matches = std::move(linked_matches);
        associations.push_back(std::move(association));
        assigned_queries[number] = true;
      }
      if constexpr (std::is_same_v<std::remove_cvref_t<decltype(feature)>, Feature>)
        for (Size i = 0; i < feature.getSubordinates().size(); ++i)
        {
          auto child = path;
          child.push_back(i);
          self(self, feature.getSubordinates()[i], std::move(child));
        }
    };
    for (Size i = 0; i < map.size(); ++i)
      collect(collect, map[i], {i});
    for (const auto& position : queryOrder(data))
    {
      const auto& query = *position.query;
      const Size number = index.number(position.run, query.getId());
      Adapter::FeatureAssociation unassigned;
      unassigned.unassigned = true;
      unassigned.query = {data.getRuns()[position.run].getUuid(), query.getId()};
      for (Size i = 0; i < query.getMatches().size(); ++i)
        if (! assigned_matches[first_match[number] + i]) unassigned.matches.push_back(query.getMatches()[i].getId());
      if (! unassigned.matches.empty() || (! assigned_queries[number] && query.getMatches().empty()))
        associations.push_back(std::move(unassigned));
    }
    return associations;
  }
} // namespace

IdentificationDataAdapter::FeatureImportResult IdentificationDataAdapter::importLegacyMap(const std::vector<ProteinIdentification>& proteins,
                                                                                          const PeptideIdentificationList& peptides,
                                                                                          std::vector<FeatureAssociation> locations)
{
  if (locations.size() != peptides.size()) invalid("Every peptide identification needs its location in the map");
  auto imported = importLegacy(proteins, peptides);
  auto associations = makeAssociations(imported, std::move(locations));
  return {std::move(imported.data), std::move(associations)};
}

std::vector<IdentificationDataAdapter::FeatureAssociation> IdentificationDataAdapter::getAssociations(const FeatureMap& map)
{
  return mapAssociations(map);
}

std::vector<IdentificationDataAdapter::FeatureAssociation> IdentificationDataAdapter::getAssociations(const ConsensusMap& map)
{
  return mapAssociations(map);
}

IdentificationDataAdapter::FeatureImportResult IdentificationDataAdapter::fromFeatureMap(const FeatureMap& map)
{
  return {map.getIdentificationData(), getAssociations(map)};
}

IdentificationDataAdapter::FeatureImportResult IdentificationDataAdapter::fromConsensusMap(const ConsensusMap& map)
{
  return {map.getIdentificationData(), getAssociations(map)};
}

Size IdentificationDataAdapter::reconcileAssociations(const ID& data, std::vector<FeatureAssociation>& associations, MissingLinkPolicy policy)
{
  auto reconciled = reconcile(QueryIndex(data), associations, policy);
  associations.swap(reconciled.associations);
  return reconciled.removed;
}

IdentificationDataAdapter::LegacyMapResult IdentificationDataAdapter::toLegacyMap(const ID& data,
                                                                                  const std::vector<FeatureAssociation>& associations,
                                                                                  const ExportOptions& options,
                                                                                  MissingLinkPolicy policy)
{
  const QueryIndex index(data);
  auto links = reconcile(index, associations, policy);
  auto converted = toLegacy(data, options);
  std::vector<std::optional<Size>> exported(index.size()); // peptide identification of each query
  for (Size i = 0; i < converted.queries.size(); ++i)
    exported[index.find(converted.queries[i]).value()] = i;
  std::vector<Size> uses(converted.peptides.size(), 0);
  for (const Size query : links.queries)
  {
    if (! exported[query]) invalid("Associated query is not representable as a legacy peptide identification");
    ++uses[*exported[query]];
  }
  LegacyMapResult result;
  result.peptides.reserve(links.associations.size());
  for (Size i = 0; i < links.associations.size(); ++i)
  {
    auto& association = links.associations[i];
    const auto& query = *index[links.queries[i]].query;
    const Size position = *exported[links.queries[i]];
    // The last association of a query takes the peptide identification, the others copy it.
    auto& peptide = converted.peptides[position];
    auto item = --uses[position] == 0 ? linkedPeptide(query, std::move(peptide), association) : linkedPeptide(query, peptide, association);
    result.peptides.emplace_back(std::move(association), std::move(item));
  }
  result.proteins = std::move(converted.proteins);
  result.losses = std::move(converted.losses);
  return result;
}

} // namespace OpenMS
