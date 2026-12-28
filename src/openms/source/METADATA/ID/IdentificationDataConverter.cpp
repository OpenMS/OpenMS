// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Hendrik Weisser $
// $Authors: Hendrik Weisser $
// --------------------------------------------------------------------------

#include <OpenMS/CHEMISTRY/AdductInfo.h>
#include <OpenMS/CHEMISTRY/EmpiricalFormula.h>
#include <OpenMS/CHEMISTRY/NASequence.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/CONCEPT/UniqueIdGenerator.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/KERNEL/ConsensusMap.h>
#include <OpenMS/KERNEL/FeatureMap.h>
#include <OpenMS/METADATA/ID/IdentificationDataConverter.h>
#include <algorithm>
#include <set>
#include <cmath>
#include <limits>
#include <tuple>
#include <type_traits>
namespace OpenMS
{
namespace
{
  using ID = IdentificationData;
  using Adapter = IdentificationDataAdapter;
  [[noreturn]] void invalid(const std::string& message)
  { throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, message); }
  Adapter::ExportOptions legacyOptions()
  {
    Adapter::ExportOptions options;
    options.loss_policy = Adapter::LossPolicy::ALLOW;
    return options;
  }
  /// The options to export the identifications of @p map
  Adapter::ExportOptions legacyOptions(const FeatureMap&)
  { return legacyOptions(); }
  Adapter::ExportOptions legacyOptions(const ConsensusMap& map)
  {
    auto options = legacyOptions();
    options.experiment_type = map.getExperimentType();
    return options;
  }
  void reportLegacyLosses(const std::vector<std::string>& losses)
  {
    for (const auto& message : losses)
      OPENMS_LOG_WARN << "IdentificationDataConverter: " << message << "; use native persistence to retain this information." << std::endl;
  }
  /// The database of a legacy run (which has at most one); an unknown database if its search names none.
  ID::DatabaseId legacyDatabase(ID::Run& run)
  { return run.getDatabases().empty() ? run.addDatabase(ID::Database {}) : run.getDatabaseId(0); }
  /// Remove a legacy meta value that a field holds and export writes back as @p restored (as IdentificationDataAdapter
  /// does); a value that export would write differently (other spelling or value type) is kept.
  void dropRestoredMetaValue(MetaInfoInterface& metadata, const std::string& name, const std::string& restored)
  {
    if (restored.empty() || ! metadata.metaValueExists(name)) return;
    const auto& value = metadata.getMetaValue(name);
    if (value.valueType() == DataValue::STRING_VALUE && value.toString() == restored) metadata.removeMetaValue(name);
  }
  /// Whether @p hit is one of AccurateMassSearch of OpenMS 3.6: a compound without a sequence and without the meta values
  /// "molecule_type" and "label", named by the database entries in "identifier"
  bool isUnlabeledCompound(const PeptideHit& hit)
  { return hit.getSequence().empty() && hit.metaValueExists("identifier") && ! hit.metaValueExists("molecule_type"); }
  /// The database entries that AccurateMassSearch lists for a hit (meta value "identifier")
  StringList compoundIdentifiers(const PeptideHit& hit)
  {
    if (! hit.metaValueExists("identifier")) return {};
    const auto& value = hit.getMetaValue("identifier");
    return value.valueType() == DataValue::STRING_LIST ? value.toStringList() : StringList {value.toString()};
  }
  /// Whether peptide identifications include hits that are no peptides, so that the peptide import cannot hold them
  bool hasOtherMolecules(const PeptideIdentificationList& peptides)
  {
    return std::any_of(peptides.begin(), peptides.end(), [](const auto& query) {
      return std::any_of(query.getHits().begin(), query.getHits().end(),
                         [](const auto& hit) { return hit.metaValueExists("molecule_type") || isUnlabeledCompound(hit); });
    });
  }
  /**
    The molecule details of a compound hit in the convention of AccurateMassSearch, which OpenMS 3.6 also wrote for compound
    runs: name, formula and adduct are the meta values "description", "chemical_formula" and "adduct". They fill the details
    that no identification:* value gives, normalised as AccurateMassSearch does (canonical formula, parsed adduct). The meta
    values stay, as AccurateMassSearch keeps them next to the details. A formula or adduct that does not parse, and an adduct
    whose charge is not that of the hit, stay metadata only. 3.6 wrote string lists without escaping commas, so a name with
    commas comes back as several elements; they are joined again. A hit of AccurateMassSearch's legacy annotation stands
    for all database entries of its formula and adduct ("identifier", or the identifier_* values) and lists one name per
    entry; with several entries it names no single compound, so it gets no name (formula and adduct are those of all).
  */
  void importCompoundMetaValues(const PeptideHit& hit, ID::MatchData& match)
  {
    const Size entries = std::max(match.details.value_or_default().identifiers.size(), compoundIdentifiers(hit).size());
    if (entries <= 1 && ! hit.metaValueExists("identification:name") && hit.metaValueExists("description"))
    {
      const auto& value = hit.getMetaValue("description");
      std::string name;
      if (value.valueType() == DataValue::STRING_LIST) name = ListUtils::concatenate(value.toStringList(), ",");
      else if (value.valueType() == DataValue::STRING_VALUE) name = value.toString();
      if (! name.empty()) match.details.emplace().name = name;
    }
    if (! hit.metaValueExists("identification:formula") && hit.metaValueExists("chemical_formula"))
    {
      try
      {
        match.details.emplace().formula = EmpiricalFormula(hit.getMetaValue("chemical_formula").toString()).toString();
      }
      catch (const Exception::BaseException&)
      {
      }
    }
    if (! hit.metaValueExists("identification:adduct_formula") && hit.metaValueExists("adduct"))
    {
      try
      {
        auto adduct = AdductInfo::parseAdductString(hit.getMetaValue("adduct").toString());
        if (adduct.getCharge() == match.charge) match.details.emplace().adduct = std::move(adduct);
      }
      catch (const Exception::BaseException&)
      {
      }
    }
  }
  std::string targetDecoyText(ID::TargetDecoy value)
  {
    return value == ID::TargetDecoy::TARGET ? "target" : value == ID::TargetDecoy::DECOY ? "decoy" : value == ID::TargetDecoy::BOTH ? "target+decoy" : "";
  }

  Adapter::ImportResult importGeneric(const std::vector<ProteinIdentification>& proteins, const PeptideIdentificationList& peptides)
  {
    ID imported;
    std::vector<ID::QueryReference> imported_queries;
    std::map<std::string, const ProteinIdentification*> processing;
    for (const auto& protein : proteins)
      if (! processing.emplace(protein.getIdentifier(), &protein).second) invalid("Duplicate input run identifier");
    std::map<std::pair<std::string, ID::MoleculeKind>, ID::Run*> runs;
    const auto hit_kind = [](const PeptideHit& hit) {
      if (! hit.metaValueExists("molecule_type")) return isUnlabeledCompound(hit) ? ID::MoleculeKind::COMPOUND : ID::MoleculeKind::PEPTIDE;
      const auto value = hit.getMetaValue("molecule_type").toString();
      if (value == "RNA") return ID::MoleculeKind::OLIGONUCLEOTIDE;
      if (value == "compound") return ID::MoleculeKind::COMPOUND;
      invalid("Unsupported idXML molecule_type: " + value);
    };
    // The kind and the score type of a run are those of its first identification with hits: one without hits scores nothing.
    using RunKey = std::pair<std::string, ID::MoleculeKind>;
    // (hits with a molecule type but without a score type are those of a run without scores, as exportIDs() writes them)
    const auto score_type_of = [](const auto& item) {
      const bool unnamed = item.getScoreType().empty() && ! item.getHits().front().metaValueExists("molecule_type");
      const std::string name = unnamed ? Adapter::UNNAMED_SCORE : item.getScoreType();
      return std::make_pair(name, name.empty() || item.isHigherScoreBetter());
    };
    std::map<std::string, ID::MoleculeKind> kinds;
    std::map<RunKey, std::pair<std::string, bool>> score_types;
    for (const auto& item : peptides)
      if (! item.getHits().empty())
      {
        const auto kind = hit_kind(item.getHits().front());
        kinds.try_emplace(item.getIdentifier(), kind);
        score_types.try_emplace({item.getIdentifier(), kind}, score_type_of(item));
      }
    for (const auto& item : peptides)
    {
      const auto original = processing.find(item.getIdentifier());
      if (original == processing.end()) invalid("Missing protein run for identification");
      const auto known_kind = kinds.find(item.getIdentifier());
      const auto kind = ! item.getHits().empty()    ? hit_kind(item.getHits().front())
                        : known_kind != kinds.end() ? known_kind->second
                                                    : ID::MoleculeKind::PEPTIDE;
      if (std::any_of(item.getHits().begin(), item.getHits().end(), [&](const auto& hit) { return hit_kind(hit) != kind; }))
        invalid("Mixed molecular kinds in one idXML identification");
      const RunKey key {item.getIdentifier(), kind};
      const auto score_type = score_types.find(key); // none if no identification of the run has hits; the run is scoreless then
      if (! item.getHits().empty() && score_type->second != score_type_of(item))
        invalid("Inconsistent idXML PSM score contract: run '" + item.getIdentifier() + "' has hits with the score types '" + score_type->second.first
                + "' and '" + item.getScoreType() + "'");
      auto found = runs.find(key);
      if (found == runs.end())
      {
        auto name = item.getIdentifier();
        if (std::any_of(imported.getRuns().begin(), imported.getRuns().end(), [&](const auto& run) { return run.getIdentifier() == name; }))
          name += ":kind_" + std::to_string(static_cast<int>(kind));
        auto& run = imported.addRun(name, kind);
        auto metadata = *original->second;
        metadata.setIdentifier(name);
        run.setSettings(Adapter::settingsFromLegacy(metadata));
        // The files of the legacy run become the sources of the run.
        StringList files;
        metadata.getPrimaryMSRunPath(files);
        Adapter::addLegacySources(run, files);
        // The database of the legacy run's search becomes the database of the run.
        const auto database = Adapter::databaseFromLegacy(metadata.getSearchParameters());
        if (database != ID::Database {}) run.addDatabase(database);
        std::vector<ID::DatabaseSequence> sequences;
        // Database sequences need distinct accessions. A protein list with empty or repeated accessions (which legacy
        // runs allow) has none, as in IdentificationDataAdapter; its inference result keeps the protein hits.
        std::set<std::string> accessions;
        const bool catalogue = std::all_of(metadata.getHits().begin(), metadata.getHits().end(), [&](const ProteinHit& hit) {
          return ! hit.getAccession().empty() && accessions.insert(hit.getAccession()).second;
        });
        for (const auto& hit : catalogue ? metadata.getHits() : std::vector<ProteinHit> {})
        {
          ID::DatabaseSequence sequence;
          static_cast<MetaInfoInterface&>(sequence) = hit;
          sequence.database = legacyDatabase(run);
          sequence.accession = hit.getAccession();
          sequence.sequence = hit.getSequence();
          sequence.description = hit.getDescription();
          dropRestoredMetaValue(sequence, "Description", sequence.description);
          if (hit.getCoverage() >= 0) sequence.setMetaValue("coverage", hit.getCoverage() / 100.0);
          sequence.target_decoy = hit.getTargetDecoyType() == ProteinHit::TargetDecoyType::DECOY    ? ID::TargetDecoy::DECOY
                                  : hit.getTargetDecoyType() == ProteinHit::TargetDecoyType::TARGET ? ID::TargetDecoy::TARGET
                                                                                                    : ID::TargetDecoy::UNKNOWN;
          dropRestoredMetaValue(sequence, "target_decoy", targetDecoyText(sequence.target_decoy));
          sequences.push_back(std::move(sequence));
        }
        if (! sequences.empty()) run.setDatabaseSequences(std::move(sequences));
        if (score_type != score_types.end() && ! score_type->second.first.empty())
        {
          ID::ScoreDefinition definition;
          std::tie(definition.name, definition.higher_better) = score_type->second;
          std::tie(definition.software, definition.software_version) = metadata.getScoreSoftware(definition.name);
          run.setPrimaryScore(run.addScore(definition));
        }
        found = runs.emplace(key, &run).first;
      }
      auto& run = *found->second;
      ID::Observation observation;
      static_cast<MetaInfoInterface&>(observation) = item;
      // The source is the file, so the index into the legacy file list is not kept.
      observation.removeMetaValue("id_merge_index");
      observation.data_id = item.getSpectrumReference();
      dropRestoredMetaValue(observation, Constants::UserParam::SPECTRUM_REFERENCE, observation.data_id);
      if (item.hasRT()) observation.rt = item.getRT();
      if (item.hasMZ()) observation.mz = item.getMZ();
      const auto source = Adapter::legacySource(run, original->second->nrPrimaryMSRunPaths(), item);
      const auto query = run.addIdentification(source, observation);
      imported_queries.push_back({run.getUuid(), query});
      for (const auto& hit : item.getHits())
      {
        ID::MatchData match;
        static_cast<MetaInfoInterface&>(match) = hit;
        match.charge = hit.getCharge();
        match.peak_annotations = hit.getPeakAnnotations();
        if (kind == ID::MoleculeKind::PEPTIDE) match.representation = hit.getSequence().toString();
        else
        {
          if (hit.metaValueExists("label")) match.representation = hit.getMetaValue("label").toString();
          else if (isUnlabeledCompound(hit) && ! compoundIdentifiers(hit).empty())
            match.representation = compoundIdentifiers(hit).front(); // as AccurateMassSearch names it now
          else
            invalid("RNA/compound idXML identification has no label");
          match.encoding = kind == ID::MoleculeKind::OLIGONUCLEOTIDE ? ID::Encoding::NA_SEQUENCE : ID::Encoding::DATABASE_ID;
          if (hit.metaValueExists("identification:encoding"))
            match.encoding = static_cast<ID::Encoding>(static_cast<int>(hit.getMetaValue("identification:encoding")));
        }
        if (hit.metaValueExists("identification:identifier_databases"))
        {
          const auto databases = hit.getMetaValue("identification:identifier_databases").toStringList();
          const auto accessions = hit.getMetaValue("identification:identifier_accessions").toStringList();
          if (databases.size() != accessions.size()) invalid("Mismatched compound identifier columns");
          for (Size i = 0; i < databases.size(); ++i)
            match.details.emplace().identifiers.push_back({databases[i], accessions[i]});
        }
        if (hit.metaValueExists("identification:formula")) match.details.emplace().formula = hit.getMetaValue("identification:formula").toString();
        if (hit.metaValueExists("identification:name")) match.details.emplace().name = hit.getMetaValue("identification:name").toString();
        if (hit.metaValueExists("identification:calculated_mz"))
          match.calculated_mz = static_cast<double>(hit.getMetaValue("identification:calculated_mz"));
        if (hit.metaValueExists("identification:adduct_formula"))
          match.details.emplace().adduct
            = AdductInfo(hit.getMetaValue("adduct").toString(), EmpiricalFormula(hit.getMetaValue("identification:adduct_formula").toString()),
                         match.charge, static_cast<int>(hit.getMetaValue("identification:adduct_multiplier")));
        if (kind == ID::MoleculeKind::COMPOUND) importCompoundMetaValues(hit, match);
        if (hit.getTargetDecoyType() == PeptideHit::TargetDecoyType::TARGET) match.target_decoy = ID::TargetDecoy::TARGET;
        else if (hit.getTargetDecoyType() == PeptideHit::TargetDecoyType::DECOY)
          match.target_decoy = ID::TargetDecoy::DECOY;
        else if (hit.getTargetDecoyType() == PeptideHit::TargetDecoyType::TARGET_DECOY)
          match.target_decoy = ID::TargetDecoy::BOTH;
        dropRestoredMetaValue(match, "target_decoy", targetDecoyText(match.target_decoy));
        for (const auto& old : hit.getPeptideEvidences())
        {
          ID::SequenceEvidence evidence;
          evidence.database = legacyDatabase(run);
          evidence.accession = old.getProteinAccession();
          if (old.getStart() >= 0) evidence.start = old.getStart();
          if (old.getEnd() >= 0) evidence.end = old.getEnd();
          evidence.before = old.getAABefore();
          evidence.after = old.getAAAfter();
          match.sequence_evidence.push_back(std::move(evidence));
        }
        run.addMatch(query, match,
                     run.getPrimaryScore() ? std::vector<std::optional<double>> {Adapter::legacyScore(item, hit)}
                                           : std::vector<std::optional<double>> {});
      }
    }
    // Reuse the checked protein adapter for inference and protein-only input runs.
    auto protein_data = Adapter::fromLegacy(proteins, {});
    for (const auto& protein : proteins)
      if (std::none_of(runs.begin(), runs.end(), [&](const auto& entry) { return entry.first.first == protein.getIdentifier(); }))
        imported.merge(Adapter::fromLegacy({protein}, {}));
    for (auto inference : protein_data.getInferenceResults())
    {
      // These runs carry no database sequences: keep the complete protein hits in the inference result.
      inference.proteins.setHits(Adapter::proteinHits(protein_data, inference));
      std::vector<ID::InferenceInput> inputs;
      for (const auto& input : inference.inputs)
      {
        bool found = false;
        for (const auto& [key, run] : runs)
          if (key.first == input.run_identifier)
          {
            auto replacement = input;
            replacement.run_identifier = run->getIdentifier();
            replacement.run_uuid = run->getUuid();
            inputs.push_back(std::move(replacement));
            found = true;
          }
        if (! found) continue; // Already included by the protein-only merge above.
      }
      if (! inputs.empty())
      {
        inference.inputs = std::move(inputs);
        imported.addInferenceResult(std::move(inference));
      }
    }
    // Queries and candidates were appended one by one.
    for (const auto& [key, run] : runs)
      run->shrinkToFit();
    imported.validate();
    return {std::move(imported), std::move(imported_queries)};
  }
  /// Import peptide identifications with their locations in a map (parallel to @p queries); compound and RNA
  /// identifications (meta value "molecule_type") as importIDs() imports them
  Adapter::FeatureImportResult importLocations(const std::vector<ProteinIdentification>& proteins, const PeptideIdentificationList& queries,
                                               std::vector<Adapter::FeatureAssociation> associations)
  {
    if (! hasOtherMolecules(queries)) return Adapter::importLegacyMap(proteins, queries, std::move(associations));
    auto imported = importGeneric(proteins, queries);
    for (Size i = 0; i < associations.size(); ++i)
    {
      auto& association = associations[i];
      association.query = imported.queries.at(i);
      const auto& run = *imported.data.findRunByUuid(association.query.run_uuid);
      for (const auto& match : run.getIdentification(association.query.query).getMatches())
        association.matches.push_back(match.getId());
    }
    return Adapter::FeatureImportResult {std::move(imported.data), std::move(associations)};
  }

  /// Replace the links of the features of @p map (and their subordinates) by the associations; an invalid path throws
  /// before anything changes
  template<class Map>
  void applyLinks(Map& map, const std::vector<Adapter::FeatureAssociation>& associations)
  {
    std::vector<BaseFeature*> features;
    features.reserve(associations.size());
    for (const auto& association : associations)
    {
      if (association.unassigned)
      {
        features.push_back(nullptr);
        continue;
      }
      if (association.feature_path.empty() || association.feature_path[0] >= map.size()) invalid("Invalid feature association path");
      auto* feature = &map[association.feature_path[0]];
      if constexpr (std::is_same_v<Map, FeatureMap>)
      {
        for (Size i = 1; i < association.feature_path.size(); ++i)
        {
          if (association.feature_path[i] >= feature->getSubordinates().size()) invalid("Invalid feature association path");
          feature = &feature->getSubordinates()[association.feature_path[i]];
        }
      }
      else if (association.feature_path.size() != 1)
        invalid("Invalid consensus association path");
      features.push_back(feature);
    }
    const auto clear = [&](const auto& self, auto& feature) -> void {
      feature.getIDMatches().clear();
      feature.getIDQueries().clear();
      if constexpr (std::is_same_v<std::remove_cvref_t<decltype(feature)>, Feature>)
        for (auto& child : feature.getSubordinates())
          self(self, child);
    };
    for (auto& feature : map)
      clear(clear, feature);
    for (Size i = 0; i < associations.size(); ++i)
    {
      if (features[i] == nullptr) continue;
      features[i]->addIDQuery(associations[i].query);
      for (auto match : associations[i].matches)
        features[i]->addIDMatch({associations[i].query.run_uuid, match});
    }
  }

  /// The peptide identifications of the associations of a map's identification data (@p converted), in their order;
  /// compound and RNA runs as exportIDs() exports them
  std::vector<std::pair<Adapter::FeatureAssociation, PeptideIdentification>> exportLocations(const Adapter::FeatureImportResult& converted,
                                                                                              std::vector<ProteinIdentification>& proteins,
                                                                                              const Adapter::ExportOptions& options)
  {
    const bool generic = std::any_of(converted.data.getRuns().begin(), converted.data.getRuns().end(),
                                     [](const auto& run) { return run.getMoleculeKind() != ID::MoleculeKind::PEPTIDE; });
    if (! generic)
    {
      auto exported = Adapter::toLegacyMap(converted.data, converted.associations, options, Adapter::MissingLinkPolicy::REJECT);
      reportLegacyLosses(exported.losses);
      proteins = std::move(exported.proteins);
      return std::move(exported.peptides);
    }
    PeptideIdentificationList queries;
    proteins.clear();
    IdentificationDataConverter::exportIDs(converted.data, proteins, queries, true);
    std::map<ID::QueryReference, Size> indices;
    Size index = 0;
    for (const auto& run : converted.data.getRuns())
      for (const auto& source : run.getSources())
        for (const auto& query : source.identifications)
          indices[{run.getUuid(), query.getId()}] = index++;
    std::vector<std::pair<Adapter::FeatureAssociation, PeptideIdentification>> result;
    result.reserve(converted.associations.size());
    for (const auto& association : converted.associations)
    {
      auto query = queries.at(indices.at(association.query));
      const auto& run = *converted.data.findRunByUuid(association.query.run_uuid);
      const auto& matches = run.getIdentification(association.query.query).getMatches();
      std::vector<PeptideHit> hits;
      for (Size i = 0; i < matches.size(); ++i)
        if (std::find(association.matches.begin(), association.matches.end(), matches[i].getId()) != association.matches.end())
          hits.push_back(query.getHits().at(i));
      query.setHits(hits);
      result.emplace_back(association, std::move(query));
    }
    return result;
  }

} // namespace
void IdentificationDataConverter::importIDs(ID& data, const std::vector<ProteinIdentification>& proteins, const PeptideIdentificationList& peptides)
{
  auto imported = hasOtherMolecules(peptides) ? importGeneric(proteins, peptides).data : Adapter::fromLegacy(proteins, peptides);
  // Into an empty dataset, the import is the result: merging would copy it.
  if (data.empty()) data.swap(imported);
  else data.merge(imported);
}

void IdentificationDataConverter::exportIDs(const ID& data,
                                            std::vector<ProteinIdentification>& proteins,
                                            PeptideIdentificationList& peptides,
                                            bool export_ids_wo_scores)
{
  reportLegacyLosses(exportIDs(data, proteins, peptides, Adapter::LossPolicy::ALLOW, export_ids_wo_scores));
}

std::vector<std::string> IdentificationDataConverter::exportIDs(const ID& data,
                                                               std::vector<ProteinIdentification>& proteins,
                                                               PeptideIdentificationList& peptides,
                                                               Adapter::LossPolicy policy,
                                                               bool export_ids_wo_scores)
{
  data.validate();
  if (std::all_of(data.getRuns().begin(), data.getRuns().end(), [](const auto& run) { return run.getMoleculeKind() == ID::MoleculeKind::PEPTIDE; }))
  {
    Adapter::ExportOptions options;
    options.loss_policy = policy;
    auto converted = Adapter::toLegacy(data, options);
    proteins.insert(proteins.end(), converted.proteins.begin(), converted.proteins.end());
    peptides.insert(peptides.end(), converted.peptides.begin(), converted.peptides.end());
    return std::move(converted.losses);
  }
  // idXML has no RNA/compound sequence type. Preserve the historical label convention
  // explicitly; native persistence retains the full molecular and ion representation.
  // What the convention cannot hold is a loss, with the messages of IdentificationDataAdapter::toLegacy().
  std::vector<std::string> losses;
  const auto loss = [&](const std::string& message) {
    if (policy == Adapter::LossPolicy::REJECT) invalid(message);
    if (std::find(losses.begin(), losses.end(), message) == losses.end()) losses.push_back(message);
  };
  for (const auto& inference : data.getInferenceResults())
  {
    // Every input run gets the inference result as its legacy protein run, which import reads back once per run.
    const auto inputs = std::count_if(inference.inputs.begin(), inference.inputs.end(), [&](const auto& input) { return data.findRunByUuid(input.run_uuid); });
    if (inputs == 0) loss("Inference result has no representable input run: " + inference.identifier);
    if (inputs > 1) loss("Legacy export of oligonucleotide or compound runs cannot represent an inference result over several runs: " + inference.identifier);
    if (inference.protein_score || inference.group_score
        || std::any_of(inference.inputs.begin(), inference.inputs.end(), [](const auto& input) { return input.score.has_value(); }))
      loss("Legacy export of oligonucleotide or compound runs cannot retain the score definitions of the inference result " + inference.identifier);
  }
  // Hits with a molecule type but without a score type are those of a run without scores (see importGeneric()), so the
  // unnamed score of an oligonucleotide or compound run is exported by its name.
  const auto score_type = [](const ID::Run& run) {
    const auto& definition = run.getScoreDefinition(*run.getPrimaryScore());
    return run.getMoleculeKind() == ID::MoleculeKind::PEPTIDE ? Adapter::legacyScoreType(definition) : definition.name;
  };
  std::vector<ProteinIdentification> added_proteins;
  PeptideIdentificationList added_peptides;
  for (const auto& run : data.getRuns())
  {
    auto processing = Adapter::settingsToLegacy(run);
    processing.setIdentifier(run.getIdentifier());
    if (run.getDatabases().size() > 1) loss("Legacy export can name only one database per run: " + run.getIdentifier());
    // A legacy run has the path, version and taxonomy of its database (see settingsToLegacy()), but no metadata of it.
    for (const auto& database : run.getDatabases())
      if (! database.isMetaEmpty()) loss("Legacy export cannot retain database metadata: " + run.getIdentifier());
    if (! run.getPrimaryScore() && run.getNumberOfMatches()) loss("Run has matches but no primary score: " + run.getIdentifier());
    if (run.getScoreDefinitions().size() > 1) loss("Legacy export cannot retain complete secondary score definitions: " + run.getIdentifier());
    // Without an inference result, the legacy run takes the primary score as its score type, as search engines write it,
    // unless the run records another one (see IdentificationDataAdapter::settingsToLegacy())
    if (run.getPrimaryScore() && ! Adapter::recordsLegacyProteinScoreType(run))
    {
      processing.setScoreType(score_type(run));
      processing.setHigherScoreBetter(run.getScoreDefinition(*run.getPrimaryScore()).higher_better);
    }
    std::vector<ProteinHit> database_sequences;
    if (run.getDatabaseSequences())
      for (const auto& sequence : *run.getDatabaseSequences())
      {
        ProteinHit hit;
        static_cast<MetaInfoInterface&>(hit) = sequence;
        hit.setAccession(sequence.accession);
        hit.setSequence(sequence.sequence);
        // ProteinHit keeps its description as metadata, which is absent unless set.
        if (! sequence.description.empty() || hit.metaValueExists("Description")) hit.setDescription(sequence.description);
        if (sequence.metaValueExists("coverage"))
        {
          // the coverage attribute represents it
          hit.setCoverage(static_cast<double>(sequence.getMetaValue("coverage")) * 100.0);
          hit.removeMetaValue("coverage");
        }
        if (sequence.target_decoy == ID::TargetDecoy::BOTH) loss("Legacy proteins cannot represent a combined target/decoy database sequence");
        hit.setTargetDecoyType(sequence.target_decoy == ID::TargetDecoy::DECOY    ? ProteinHit::TargetDecoyType::DECOY
                               : sequence.target_decoy == ID::TargetDecoy::TARGET ? ProteinHit::TargetDecoyType::TARGET
                                                                                  : ProteinHit::TargetDecoyType::UNKNOWN);
        database_sequences.push_back(std::move(hit));
      }
    processing.setHits(database_sequences);
    bool inferred = false;
    for (const auto& inference : data.getInferenceResults())
      if (std::any_of(inference.inputs.begin(), inference.inputs.end(), [&](const auto& input) { return input.run_uuid == run.getUuid(); }))
      {
        if (inferred) loss("Legacy export can represent only one inference result per run: " + run.getIdentifier());
        inferred = true;
        processing.setHits(Adapter::proteinHits(data, inference));
        // The hits take the metadata of their database sequences, whose coverage is the coverage attribute (see above).
        for (auto& hit : processing.getHits())
          if (hit.metaValueExists("coverage"))
          {
            if (hit.getCoverage() == ProteinHit::COVERAGE_UNKNOWN) hit.setCoverage(static_cast<double>(hit.getMetaValue("coverage")) * 100.0);
            hit.removeMetaValue("coverage");
          }
        processing.setScoreType(inference.proteins.getScoreType());
        processing.setHigherScoreBetter(inference.proteins.isHigherScoreBetter());
        processing.getProteinGroups() = inference.proteins.getProteinGroups();
        processing.getIndistinguishableProteins() = inference.proteins.getIndistinguishableProteins();
      }
    const auto files = Adapter::legacyFiles(run);
    if (! files.empty()) processing.setPrimaryMSRunPath(files);
    if (run.getPrimaryScore())
    {
      // Record a producer other than the search engine so the score definition survives the round trip.
      const auto& definition = run.getScoreDefinition(*run.getPrimaryScore());
      if (! definition.name.empty() && ! definition.software.empty()
          && std::make_pair(definition.software, definition.software_version) != processing.getScoreSoftware(definition.name))
        processing.setScoreSoftware(definition.name, definition.software, definition.software_version);
      if (! definition.accession.empty() || definition.scope != ID::ScoreScope::MATCH || ! definition.calibration.empty()
          || ! definition.aggregation.empty() || ! definition.parameters.isMetaEmpty()
          || std::make_pair(definition.software, definition.software_version) != processing.getScoreSoftware(definition.name))
        loss("Legacy export cannot retain the complete primary score definition: " + run.getIdentifier());
    }
    added_proteins.push_back(std::move(processing));
    // A source with a path is the next file of the legacy file list (see IdentificationDataAdapter::legacyFiles).
    Size file_index = 0;
    for (const auto& source : run.getSources())
    {
      const bool known = ! source.file.path.empty();
      if (! source.file.isMetaEmpty()) loss("Legacy export cannot retain source-level metadata: " + run.getIdentifier());
      if (! source.file.identifier.empty()) loss("Legacy export cannot retain source identifiers: " + run.getIdentifier());
      if (! known && files.size() == 1)
        loss("An unknown source cannot be represented in a legacy run with exactly one known source: " + run.getIdentifier());
      for (const auto& query : source.identifications)
      {
        if (query.getSelectedMatch()) loss("Legacy export cannot preserve an explicit selected candidate: " + run.getIdentifier());
        PeptideIdentification item;
        static_cast<MetaInfoInterface&>(item) = query;
        item.setIdentifier(run.getIdentifier());
        // An empty data ID is no spectrum reference (as in IdentificationDataAdapter).
        if (! query.data_id.empty()) item.setSpectrumReference(query.data_id);
        item.removeMetaValue("id_merge_index");
        if (known && files.size() > 1) item.setMetaValue("id_merge_index", static_cast<Int64>(file_index));
        if (query.rt) item.setRT(*query.rt);
        if (query.mz) item.setMZ(*query.mz);
        if (run.getPrimaryScore())
        {
          item.setScoreType(score_type(run));
          item.setHigherScoreBetter(run.getScoreDefinition(*run.getPrimaryScore()).higher_better);
        }
        for (const auto& match : query.getMatches())
        {
          const auto scores = run.getScores(match);
          const auto score = run.getPrimaryScore() ? scores.at(run.getPrimaryScore()->value) : std::nullopt;
          if (! score && run.getPrimaryScore()) loss("Legacy export cannot represent a match without the primary score: " + run.getIdentifier());
          if (! score && ! export_ids_wo_scores) continue;
          PeptideHit hit;
          static_cast<MetaInfoInterface&>(hit) = match;
          if (match.encoding == ID::Encoding::AA_SEQUENCE) hit.setSequence(AASequence::fromString(match.representation));
          else
          {
            hit.setMetaValue("label", match.representation);
            hit.setMetaValue("molecule_type", run.getMoleculeKind() == ID::MoleculeKind::OLIGONUCLEOTIDE ? "RNA" : "compound");
          }
          hit.setCharge(match.charge);
          hit.setScore(score.value_or(0));
          hit.setPeakAnnotations(match.peak_annotations);
          exportSequenceEvidence(match.sequence_evidence, hit);
          const auto& details = match.details.value_or_default();
          if (details.adduct)
          {
            hit.setMetaValue("adduct", details.adduct->getName());
            hit.setMetaValue("identification:adduct_formula", details.adduct->getEmpiricalFormula().toString());
            hit.setMetaValue("identification:adduct_multiplier", static_cast<int>(details.adduct->getMolMultiplier()));
          }
          hit.setMetaValue("identification:encoding", static_cast<int>(match.encoding));
          if (! details.identifiers.empty())
          {
            StringList databases, accessions;
            for (const auto& identity : details.identifiers)
            {
              databases.push_back(identity.database);
              accessions.push_back(identity.accession);
            }
            hit.setMetaValue("identification:identifier_databases", databases);
            hit.setMetaValue("identification:identifier_accessions", accessions);
          }
          if (details.formula) hit.setMetaValue("identification:formula", *details.formula);
          if (! details.name.empty()) hit.setMetaValue("identification:name", details.name);
          if (match.calculated_mz) hit.setMetaValue("identification:calculated_mz", *match.calculated_mz);
          if (match.target_decoy != ID::TargetDecoy::UNKNOWN)
            hit.setMetaValue("target_decoy", match.target_decoy == ID::TargetDecoy::DECOY  ? "decoy"
                                             : match.target_decoy == ID::TargetDecoy::BOTH ? "target+decoy"
                                                                                           : "target");
          for (Size i = 0; i < run.getScoreDefinitions().size() && i < scores.size(); ++i)
            if (scores[i] && (! run.getPrimaryScore() || i != run.getPrimaryScore()->value))
            {
              const auto& name = run.getScoreDefinitions()[i].name;
              if (hit.metaValueExists(name) && hit.getMetaValue(name) != DataValue(*scores[i]))
                loss("Secondary score collides with existing metadata: " + name);
              hit.setMetaValue(name, *scores[i]);
            }
          item.insertHit(hit);
        }
        if (! item.getHits().empty() || query.getMatches().empty()) added_peptides.push_back(std::move(item));
      }
      if (known) ++file_index;
    }
  }
  proteins.insert(proteins.end(), added_proteins.begin(), added_proteins.end());
  peptides.insert(peptides.end(), added_peptides.begin(), added_peptides.end());
  return losses;
}

ID::DatabaseId IdentificationDataConverter::importSequences(ID::Run& run, const ID::Database& database, const std::vector<FASTAFile::FASTAEntry>& fasta,
                                                             const std::string& decoy_pattern)
{
  const auto database_id = run.addDatabase(database);
  auto sequences = run.getDatabaseSequences().value_or(std::vector<ID::DatabaseSequence> {});
  // An entry may be listed more than once, e.g. in concatenated FASTA files; the first one is kept.
  std::map<std::string, Size> known;
  for (Size i = 0; i < sequences.size(); ++i)
    if (sequences[i].database == database_id) known.emplace(sequences[i].accession, i);
  for (const auto& entry : fasta)
  {
    if (const auto [existing, added] = known.emplace(entry.identifier, sequences.size()); ! added)
    {
      if (sequences[existing->second].sequence != entry.sequence)
        invalid("The FASTA database has entries with the identifier '" + entry.identifier + "' and different sequences");
      continue;
    }
    ID::DatabaseSequence sequence;
    sequence.database = database_id;
    sequence.accession = entry.identifier;
    sequence.sequence = entry.sequence;
    sequence.description = entry.description;
    sequence.target_decoy
      = ! decoy_pattern.empty() && entry.identifier.find(decoy_pattern) != std::string::npos ? ID::TargetDecoy::DECOY : ID::TargetDecoy::TARGET;
    sequences.push_back(std::move(sequence));
  }
  run.setDatabaseSequences(std::move(sequences));
  return database_id;
}
void IdentificationDataConverter::exportSequenceEvidence(const std::vector<ID::SequenceEvidence>& sequence_evidence, PeptideHit& hit)
{
  std::vector<PeptideEvidence> evidence;
  for (const auto& item : sequence_evidence)
  {
    if ((item.start && *item.start > static_cast<UInt32>(std::numeric_limits<Int>::max()))
        || (item.end && *item.end > static_cast<UInt32>(std::numeric_limits<Int>::max())))
      invalid("Sequence evidence exceeds legacy coordinate limits");
    evidence.emplace_back(item.accession, item.start ? static_cast<Int>(*item.start) : PeptideEvidence::UNKNOWN_POSITION,
                          item.end ? static_cast<Int>(*item.end) : PeptideEvidence::UNKNOWN_POSITION,
                          item.before ? item.before : PeptideEvidence::UNKNOWN_AA, item.after ? item.after : PeptideEvidence::UNKNOWN_AA);
  }
  hit.setPeptideEvidences(evidence);
}
namespace
{
  template<class Map>
  IdentificationDataConverter::MapPeptideIdentifications exportIdentifications(const Map& map)
  {
    IdentificationDataConverter::MapPeptideIdentifications result;
    if (map.getIdentificationData().empty()) return result;
    const auto converted = [&]() {
      if constexpr (std::is_same_v<Map, FeatureMap>) return Adapter::fromFeatureMap(map);
      else
        return Adapter::fromConsensusMap(map);
    }();
    for (auto& [association, peptide] : exportLocations(converted, result.proteins, legacyOptions(map)))
    {
      if (association.unassigned) result.unassigned.push_back(std::move(peptide));
      else
        result.features[association.feature_path].push_back(std::move(peptide));
    }
    return result;
  }

  template<class Map>
  void importIdentifications(Map& map, const IdentificationDataConverter::MapPeptideIdentifications& identifications)
  {
    PeptideIdentificationList queries;
    std::vector<Adapter::FeatureAssociation> associations;
    for (const auto& [path, peptides] : identifications.features)
    {
      if (path.empty()) invalid("Invalid feature association path");
      for (const auto& peptide : peptides)
      {
        queries.push_back(peptide);
        Adapter::FeatureAssociation association;
        association.feature_path = path;
        associations.push_back(std::move(association));
      }
    }
    for (const auto& peptide : identifications.unassigned)
    {
      queries.push_back(peptide);
      Adapter::FeatureAssociation association;
      association.unassigned = true;
      associations.push_back(std::move(association));
    }
    auto converted = importLocations(identifications.proteins, queries, std::move(associations));
    applyLinks(map, converted.associations);
    map.getIdentificationData() = std::move(converted.data);
  }

  template<class Map>
  void importFileIdentifications(Map& map, const IdentificationDataConverter::MapPeptideIdentifications& identifications, const std::string& filename)
  {
    try
    {
      importIdentifications(map, identifications);
    }
    catch (const Exception::IncompatibleScores& e)
    {
      throw Exception::IncompatibleScores(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                          "'" + filename + "' has identifications with different scores. " + e.getReason());
    }
    catch (const Exception::BaseException& e)
    {
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, std::string("The identifications cannot be loaded: ") + e.what());
    }
  }
} // namespace

IdentificationDataConverter::MapPeptideIdentifications IdentificationDataConverter::exportMapIdentifications(const FeatureMap& map)
{ return exportIdentifications(map); }
IdentificationDataConverter::MapPeptideIdentifications IdentificationDataConverter::exportMapIdentifications(const ConsensusMap& map)
{ return exportIdentifications(map); }
void IdentificationDataConverter::importMapIdentifications(FeatureMap& map, const MapPeptideIdentifications& identifications)
{ importIdentifications(map, identifications); }
void IdentificationDataConverter::importMapIdentifications(ConsensusMap& map, const MapPeptideIdentifications& identifications)
{ importIdentifications(map, identifications); }
void IdentificationDataConverter::importMapIdentifications(FeatureMap& map, const MapPeptideIdentifications& identifications, const std::string& filename)
{ importFileIdentifications(map, identifications, filename); }
void IdentificationDataConverter::importMapIdentifications(ConsensusMap& map, const MapPeptideIdentifications& identifications, const std::string& filename)
{ importFileIdentifications(map, identifications, filename); }

namespace
{
  /// The protein runs of @p map as export writes them, without exporting its peptide identifications
  template<class Map>
  std::vector<ProteinIdentification> proteinRuns(const Map& map)
  {
    if (map.getIdentificationData().empty()) return {};
    auto options = legacyOptions(map);
    options.include_peptides = false;
    return Adapter::toLegacy(map.getIdentificationData(), options).proteins;
  }
}
std::vector<ProteinIdentification> IdentificationDataConverter::proteinIdentifications(const FeatureMap& map)
{
  return proteinRuns(map);
}
std::vector<ProteinIdentification> IdentificationDataConverter::proteinIdentifications(const ConsensusMap& map)
{
  return proteinRuns(map);
}
namespace
{
  template<class Map>
  bool distinctRuns(Map& map, std::set<std::string>& taken)
  {
    auto& data = map.getIdentificationData();
    std::set<std::string> own;
    for (const auto& run : data.getRuns())
      own.insert(run.getUuid());
    std::map<std::string, std::string> renewed;
    for (const auto& uuid : own)
    {
      if (! taken.contains(uuid)) continue;
      auto fresh = UniqueIdGenerator::getUUID();
      while (taken.contains(fresh) || own.contains(fresh))
        fresh = UniqueIdGenerator::getUUID();
      renewed.emplace(uuid, fresh);
      own.insert(fresh);
    }
    if (renewed.empty())
    {
      taken.insert(own.begin(), own.end());
      return false;
    }
    const auto uuid = [&](const std::string& current) -> const std::string& {
      const auto found = renewed.find(current);
      return found == renewed.end() ? current : found->second;
    };
    ID result;
    for (const auto& run : data.getRuns())
    {
      auto copy = run;
      if (renewed.contains(run.getUuid())) copy.restoreIdentity(uuid(run.getUuid()), copy.getNextQueryId(), copy.getNextMatchId());
      taken.insert(copy.getUuid());
      result.addRun(std::move(copy));
    }
    for (auto inference : data.getInferenceResults())
    {
      for (auto& input : inference.inputs)
        input.run_uuid = uuid(input.run_uuid);
      result.addInferenceResult(std::move(inference));
    }
    data = std::move(result);
    const auto relink = [&](const auto& self, auto& feature) -> void {
      std::set<ID::QueryReference> queries;
      for (const auto& query : feature.getIDQueries())
        queries.insert({uuid(query.run_uuid), query.query});
      feature.getIDQueries() = std::move(queries);
      std::set<ID::MatchReference> matches;
      for (const auto& match : feature.getIDMatches())
        matches.insert({uuid(match.run_uuid), match.match});
      feature.getIDMatches() = std::move(matches);
      if constexpr (std::is_same_v<std::remove_cvref_t<decltype(feature)>, Feature>)
        for (auto& subordinate : feature.getSubordinates())
          self(self, subordinate);
    };
    for (auto& feature : map)
      relink(relink, feature);
    return true;
  }
  template<class Map>
  const std::vector<Map>& distinctMaps(const std::vector<Map>& maps, std::vector<Map>& converted)
  {
    // Decide first, so that maps are only copied if one changes.
    std::set<std::string> taken;
    bool change = false;
    for (const auto& map : maps)
    {
      for (const auto& run : map.getIdentificationData().getRuns())
        if (! taken.insert(run.getUuid()).second) change = true;
    }
    if (! change) return maps;
    converted.clear();
    converted.reserve(maps.size());
    taken.clear();
    for (const auto& map : maps)
    {
      converted.push_back(map);
      distinctRuns(converted.back(), taken);
    }
    return converted;
  }
} // namespace

void IdentificationDataConverter::appendFeatures(FeatureMap& target, const FeatureMap& source)
{
  // per run of the source: the run of the target and the new IDs (none if the run was added as it is)
  std::map<std::string, std::pair<std::string, std::optional<ID::Run::AppendResult>>> appended;
  auto& data = target.getIdentificationData();
  for (const auto& run : source.getIdentificationData().getRuns())
  {
    const auto existing = std::find_if(data.getRuns().begin(), data.getRuns().end(),
                                       [&](const ID::Run& item) { return item.getIdentifier() == run.getIdentifier(); });
    if (existing == data.getRuns().end())
    {
      ID part;
      part.addRun(ID::Run(run));
      data.merge(part);
      appended[run.getUuid()] = {run.getUuid(), std::nullopt};
    }
    else
    {
      appended[run.getUuid()] = {existing->getUuid(), data.getRun(run.getIdentifier()).append(run)};
    }
  }
  const auto relink = [&](const auto& self, Feature& feature) -> void {
    std::set<ID::QueryReference> queries;
    for (const auto& query : feature.getIDQueries())
    {
      const auto& [uuid, ids] = appended.at(query.run_uuid);
      queries.insert({uuid, ids ? ids->queries.at(query.query) : query.query});
    }
    std::set<ID::MatchReference> matches;
    for (const auto& match : feature.getIDMatches())
    {
      const auto& [uuid, ids] = appended.at(match.run_uuid);
      matches.insert({uuid, ids ? ids->matches.at(match.match) : match.match});
    }
    feature.getIDQueries() = std::move(queries);
    feature.getIDMatches() = std::move(matches);
    for (auto& child : feature.getSubordinates())
      self(self, child);
  };
  for (const Feature& feature : source)
  {
    target.push_back(feature);
    relink(relink, target.back());
  }
}

bool IdentificationDataConverter::makeRunsDistinct(FeatureMap& map, std::set<std::string>& taken)
{ return distinctRuns(map, taken); }
bool IdentificationDataConverter::makeRunsDistinct(ConsensusMap& map, std::set<std::string>& taken)
{ return distinctRuns(map, taken); }
const std::vector<FeatureMap>& IdentificationDataConverter::withDistinctRuns(const std::vector<FeatureMap>& maps, std::vector<FeatureMap>& converted)
{ return distinctMaps(maps, converted); }
const std::vector<ConsensusMap>& IdentificationDataConverter::withDistinctRuns(const std::vector<ConsensusMap>& maps, std::vector<ConsensusMap>& converted)
{ return distinctMaps(maps, converted); }

MzTab IdentificationDataConverter::exportMzTab(const ID& data, const std::set<std::string>& observation_meta_keys,
                                               const std::set<std::string>& match_meta_keys)
{
  data.validate();
  if (std::all_of(data.getRuns().begin(), data.getRuns().end(), [](const auto& run) { return run.getMoleculeKind() == ID::MoleculeKind::PEPTIDE; }))
  {
    auto converted = Adapter::toLegacy(data, legacyOptions());
    reportLegacyLosses(converted.losses);
    return MzTab::exportIdentificationsToMzTab(converted.proteins, converted.peptides, "", false, true, true);
  }
  MzTab result;
  MzTabMetaData metadata;
  MzTabNucleicAcidSectionRows nucleic_acids;
  MzTabOligonucleotideSectionRows oligos;
  MzTabOSMSectionRows matches;
  Size file = 0, software = 0;
  std::map<std::string, Size> ms_run_of_file; // a file listed more than once keeps one ms_run
  std::set<std::tuple<std::string, ID::QualifiedAccession, std::optional<UInt32>, std::optional<UInt32>>> seen;
  std::set<std::string> fixed_mods, variable_mods; // searched, in all runs
  for (const auto& run : data.getRuns())
  {
    if (run.getMoleculeKind() != ID::MoleculeKind::OLIGONUCLEOTIDE)
      invalid("Use mzTab-M for compounds; mixed peptide/RNA export requires separate outputs");
    const auto& settings = run.getSettings();
    fixed_mods.insert(settings.search.fixed_modifications.begin(), settings.search.fixed_modifications.end());
    variable_mods.insert(settings.search.variable_modifications.begin(), settings.search.variable_modifications.end());
    MzTabSoftwareMetaData sw;
    sw.software.setName(settings.software);
    sw.software.setValue(settings.software_version);
    metadata.software[++software] = sw;
    for (Size i = 0; i < run.getScoreDefinitions().size(); ++i)
    {
      const auto& score = run.getScoreDefinitions()[i];
      MzTabParameter definition;
      definition.setName(score.name);
      definition.setAccession(score.accession);
      if (const auto colon = score.accession.find(':'); colon != std::string::npos) definition.setCVLabel(score.accession.substr(0, colon));
      metadata.osm_search_engine_score[i + 1] = definition;
    }
    if (run.getDatabaseSequences())
      for (const auto& sequence : *run.getDatabaseSequences())
      {
        MzTabNucleicAcidSectionRow row;
        row.accession.set(sequence.accession);
        row.description.set(sequence.description);
        MzTabParameter engine;
        engine.setName(settings.software);
        engine.setValue(settings.software_version);
        row.search_engine.set({engine});
        if (sequence.metaValueExists("coverage")) row.coverage.set(static_cast<double>(sequence.getMetaValue("coverage")));
        row.opt_.push_back({"opt_sequence", MzTabString(sequence.sequence)});
        nucleic_acids.push_back(std::move(row));
      }
    for (const auto& source : run.getSources())
    {
      const auto& path = source.file.path;
      auto ms_run = path.empty() ? ms_run_of_file.end() : ms_run_of_file.find(path);
      if (ms_run == ms_run_of_file.end())
      {
        MzTabMSRunMetaData input;
        input.location.set(path);
        metadata.ms_run[++file] = input;
        if (! path.empty()) ms_run = ms_run_of_file.emplace(path, file).first;
      }
      const Size ms_run_index = ms_run == ms_run_of_file.end() ? file : ms_run->second;
      for (const auto& query : source.identifications)
        for (const auto& match : query.getMatches())
        {
          MzTabOSMSectionRow row;
          row.sequence.set(match.representation);
          row.charge.set(match.charge);
          if (query.rt)
          {
            MzTabDouble rt;
            rt.set(*query.rt);
            row.retention_time.set({rt});
          }
          if (query.mz) row.exp_mass_to_charge.set(*query.mz);
          if (match.calculated_mz) row.calc_mass_to_charge.set(*match.calculated_mz);
          else if (match.charge)
          {
            // as NucleicAcidSearchEngine computes it: the adduct of a match is that of the ion
            const auto sequence = NASequence::fromString(match.representation);
            const AdductInfo* adduct = match.details && match.details->adduct ? &*match.details->adduct : nullptr;
            row.calc_mass_to_charge.set(adduct ? adduct->getMZ(sequence.getMonoWeight())
                                               : sequence.getMonoWeight(NASequence::Full, match.charge) / std::abs(match.charge));
          }
          row.spectra_ref.setMSFile(ms_run_index);
          row.spectra_ref.setSpecRef(query.data_id);
          const auto scores = run.getScores(match);
          for (Size i = 0; i < scores.size(); ++i)
            if (scores[i]) row.search_engine_score[i + 1].set(*scores[i]);
          MzTabParameter engine;
          engine.setName(settings.software);
          engine.setValue(settings.software_version);
          row.search_engine.set({engine});
          // only the metadata the caller selected, in the format's generic columns; the adduct is a field of the match
          MetaInfoInterface optional_meta;
          std::set<std::string> optional_keys = observation_meta_keys;
          optional_keys.insert(match_meta_keys.begin(), match_meta_keys.end());
          for (const auto& key : observation_meta_keys)
            if (query.metaValueExists(key)) optional_meta.setMetaValue(key, query.getMetaValue(key));
          for (const auto& key : match_meta_keys)
            if (match.metaValueExists(key)) optional_meta.setMetaValue(key, match.getMetaValue(key));
          if (match.details && match.details->adduct)
          {
            optional_keys.insert("adduct");
            optional_meta.setMetaValue("adduct", match.details->adduct->getName());
          }
          MzTab::addMetaInfoToOptionalColumns(optional_keys, row.opt_, "global", optional_meta);
          matches.push_back(std::move(row));
          for (const auto& evidence : match.sequence_evidence)
          {
            if (! seen.emplace(match.representation, run.qualify(evidence.database, evidence.accession), evidence.start, evidence.end).second) continue;
            MzTabOligonucleotideSectionRow oligo;
            oligo.sequence.set(match.representation);
            oligo.accession.set(evidence.accession);
            std::set<std::pair<UInt32, std::string>> sequences;
            for (const auto& item : match.sequence_evidence)
              sequences.emplace(item.database.value, item.accession);
            oligo.unique.set(sequences.size() == 1);
            MzTabParameter engine;
            engine.setName(settings.software);
            engine.setValue(settings.software_version);
            oligo.search_engine.set({engine});
            oligo.pre.set(evidence.before == '[' ? std::string("-") : std::string(evidence.before ? 1 : 0, evidence.before));
            oligo.post.set(evidence.after == ']' ? std::string("-") : std::string(evidence.after ? 1 : 0, evidence.after));
            if (evidence.start) oligo.start.set(*evidence.start + 1);
            if (evidence.end) oligo.end.set(*evidence.end + 1);
            oligos.push_back(std::move(oligo));
          }
          if (match.sequence_evidence.empty() && seen.emplace(match.representation, ID::QualifiedAccession {}, std::nullopt, std::nullopt).second)
          {
            MzTabOligonucleotideSectionRow oligo;
            oligo.sequence.set(match.representation);
            oligos.push_back(std::move(oligo));
          }
        }
    }
  }
  for (const auto& [mods, section] : {std::pair {&fixed_mods, &metadata.fixed_mod}, std::pair {&variable_mods, &metadata.variable_mod}})
    for (const auto& mod : *mods)
    {
      MzTabModificationMetaData mod_meta;
      mod_meta.modification.setName(mod);
      (*section)[section->size() + 1] = mod_meta;
    }
  // MzTabFile writes the scores a row has: a declared score that a match lacks (e.g. the q-value that FDR leaves
  // unset for a tied match) is null, so that every row has the columns of the header
  for (auto& row : matches)
    for (const auto& column : metadata.osm_search_engine_score)
      row.search_engine_score.try_emplace(column.first);
  result.setMetaData(metadata);
  result.setNucleicAcidSectionRows(nucleic_acids);
  result.setOligonucleotideSectionRows(oligos);
  result.setOSMSectionRows(matches);
  return result;
}
} // namespace OpenMS
