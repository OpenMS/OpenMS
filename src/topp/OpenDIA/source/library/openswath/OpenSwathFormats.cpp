// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#include <library/openswath/OpenSwathFormats.h>

#include <OpenMS/ANALYSIS/OPENSWATH/OpenSwathLibraryIDNormalizer.h>
#include <OpenMS/ANALYSIS/OPENSWATH/TransitionPQPFile.h>
#include <OpenMS/ANALYSIS/OPENSWATH/TransitionTSVFile.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/FORMAT/FileTypes.h>
#include <OpenMS/SYSTEM/PathUtils.h>

#include <algorithm>
#include <array>
#include <exception>
#include <set>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace OpenMS::OpenDIA
{
  namespace
  {
    // The PQP reader/writer records and the OpenDIA assay records have the same fields.
    template <typename To, typename From>
    void moveCompoundMetadata(To& to, From& from)
    {
      to.id = std::move(from.id);
      to.sequence = std::move(from.sequence);
      to.charge = from.charge;
      to.rt = from.rt;
      to.rt_start = from.rt_start;
      to.rt_end = from.rt_end;
      to.drift_time = from.drift_time;
      to.protein_refs = std::move(from.protein_refs);
      to.peptide_group_label = std::move(from.peptide_group_label);
      to.gene_name = std::move(from.gene_name);
      to.sum_formula = std::move(from.sum_formula);
      to.compound_name = std::move(from.compound_name);
      to.label_type = std::move(from.label_type);
      to.smiles = std::move(from.smiles);
      to.adducts = std::move(from.adducts);
      to.modifications.reserve(from.modifications.size());
      for (const auto& mod : from.modifications) to.modifications.push_back({mod.location, mod.unimod_id});
    }

    template <typename To, typename From>
    void moveTransitionMetadata(To& to, From& from)
    {
      to.transition_name = std::move(from.transition_name);
      to.peptide_ref = std::move(from.peptide_ref);
      to.library_intensity = from.library_intensity;
      to.product_mz = from.product_mz;
      to.precursor_mz = from.precursor_mz;
      to.precursor_im = from.precursor_im;
      to.fragment_charge = from.fragment_charge;
      to.fragment_nr = from.fragment_nr;
      to.peptidoforms = std::move(from.peptidoforms);
    }

    Preparation::Assays fromPQP(OpenSwath::LightTargetedExperiment&& source)
    {
      Preparation::Assays result;
      result.compounds.reserve(source.compounds.size());
      result.transitions.reserve(source.transitions.size());
      result.proteins.reserve(source.proteins.size());
      for (auto& c : source.compounds)
      {
        Preparation::Compound compound;
        moveCompoundMetadata(compound, c);
        result.compounds.push_back(std::move(compound));
      }
      for (auto& t : source.transitions)
      {
        Preparation::Transition transition;
        moveTransitionMetadata(transition, t);
        transition.fragment_type = t.getFragmentType();
        transition.decoy = t.getDecoy();
        transition.detecting = t.isDetectingTransition();
        transition.quantifying = t.isQuantifyingTransition();
        transition.identifying = t.isIdentifyingTransition();
        result.transitions.push_back(std::move(transition));
      }
      for (auto& p : source.proteins)
        result.proteins.push_back({std::move(p.id), std::move(p.sequence), std::move(p.uniprot_id)});
      return result;
    }

    OpenSwath::LightTargetedExperiment toPQP(Preparation::Assays&& source)
    {
      OpenSwath::LightTargetedExperiment result;
      result.compounds.reserve(source.compounds.size());
      result.transitions.reserve(source.transitions.size());
      result.proteins.reserve(source.proteins.size());
      for (auto& c : source.compounds)
      {
        OpenSwath::LightCompound compound;
        moveCompoundMetadata(compound, c);
        result.compounds.push_back(std::move(compound));
      }
      for (auto& t : source.transitions)
      {
        OpenSwath::LightTransition transition;
        moveTransitionMetadata(transition, t);
        transition.setFragmentType(t.fragment_type);
        transition.setDecoy(t.decoy);
        transition.setDetectingTransition(t.detecting);
        transition.setQuantifyingTransition(t.quantifying);
        transition.setIdentifyingTransition(t.identifying);
        result.transitions.push_back(std::move(transition));
      }
      for (auto& p : source.proteins)
      {
        OpenSwath::LightProtein protein;
        protein.id = std::move(p.id);
        protein.sequence = std::move(p.sequence);
        protein.uniprot_id = std::move(p.uniprot_id);
        result.proteins.push_back(std::move(protein));
      }
      return result;
    }
  } // namespace

  Library readTSVLibrary(const std::string& tsv, std::size_t stable_order_limit)
  {
    OpenSwath::LightTargetedExperiment exp;
    TransitionTSVFile().convertTSVToTargetedExperiment(tsv.c_str(), FileTypes::TSV, exp);
    const auto source = OpenSwathLibraryIDNormalizer::normalizeSourceIDs(exp);
    std::unordered_map<std::string, const OpenSwath::LightCompound*> compound_of;
    for (const auto& c : exp.compounds) compound_of.emplace(c.id, &c);
    std::unordered_map<std::string, bool> decoy_of;
    for (const auto& t : exp.transitions) decoy_of.emplace(t.peptide_ref, t.getDecoy());
    Library lib;
    for (const auto& t : exp.transitions)
    {
      if (!t.isDetectingTransition()) continue;
      LibraryTransition out;
      out.transition_name = t.transition_name;
      out.peptide_ref = t.peptide_ref;
      out.library_intensity = t.library_intensity;
      out.product_mz = t.product_mz;
      out.precursor_mz = t.precursor_mz;
      out.precursor_im = compound_of.at(t.peptide_ref)->drift_time;
      out.fragment_charge = t.fragment_charge;
      out.fragment_nr = t.fragment_nr;
      out.fragment_type = normaliseFragmentType(t.getFragmentType());
      out.decoy = decoy_of.at(t.peptide_ref);
      lib.transitions.push_back(std::move(out));
    }
    // The PQP reader's order: up to the limit its ORDER BY (precursor m/z, product m/z, library RT, transition ID,
    // precursor ID, integers in the PQP), above it TRANSITION.ID.
    const bool stable = lib.transitions.size() <= stable_order_limit;
    using Key = std::tuple<double, double, double, long long, long long>;
    std::vector<std::pair<Key, std::size_t>> order;
    order.reserve(lib.transitions.size());
    for (std::size_t i = 0; i < lib.transitions.size(); ++i)
    {
      const auto& t = lib.transitions[i];
      const long long id = std::stoll(t.transition_name);
      order.emplace_back(stable ? Key{t.precursor_mz, t.product_mz, compound_of.at(t.peptide_ref)->rt, id, std::stoll(t.peptide_ref)} : Key{0.0, 0.0, 0.0, id, 0}, i);
    }
    std::sort(order.begin(), order.end());
    std::vector<LibraryTransition> sorted;
    sorted.reserve(order.size());
    for (const auto& entry : order) sorted.push_back(std::move(lib.transitions[entry.second]));
    lib.transitions = std::move(sorted);
    // Compounds in the order of their first fragment, TRAML IDs in PRECURSOR (canonical ID) order, as the PQP reader gives them.
    std::unordered_set<std::string> seen;
    for (const auto& t : lib.transitions)
    {
      if (!seen.insert(t.peptide_ref).second) continue;
      const auto& c = *compound_of.at(t.peptide_ref);
      LibraryCompound out;
      out.id = c.id;
      out.rt = c.rt;
      out.drift_time = c.drift_time;
      out.charge = c.charge;
      out.sequence = c.sequence;
      out.protein_refs = c.protein_refs;
      lib.compounds.push_back(std::move(out));
    }
    for (const auto& c : exp.compounds) lib.traml_ids.emplace_back(c.id, source.precursor_canonical_to_source.at(c.id));
    return lib;
  }

  std::string tsvParquetLibrary(const std::string& tsv, const std::string& fallback_dir, const std::function<void(const std::string&)>& log)
  {
    const auto say = [&](const std::string& line) { if (log) log(line); };
    const std::array<std::string, 2> copies{tsv + ".opendia.parquet",
                                            from_path(to_path(fallback_dir) / to_path(from_path(to_path(tsv).filename()) + ".opendia.parquet"))};
    const LibrarySourceKey key = librarySourceKey(tsv);
    for (const auto& copy : copies)
    {
      if (!isCurrentParquetCopy(copy, key, TSV_READER_VERSION)) continue;
      say("Library: reading " + copy + " (Parquet copy of " + tsv + ")");
      return copy;
    }
    const Library lib = readTSVLibrary(tsv);
    for (const auto& copy : copies)
    {
      try
      {
        writeParquetCopy(lib, copy, tsv, key, TSV_READER_VERSION);
        say("Library: wrote Parquet copy " + copy + " of " + tsv + "; later runs read it while the TSV keeps its size and modification time");
        return copy;
      }
      catch (const std::exception& e)
      {
        say("Library: no Parquet copy written to " + copy + " (" + e.what() + ")");
      }
    }
    throw Exception::FileNotWritable(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, copies.back());
  }

  PQPTargets readPQPTargets(const std::string& pqp, const std::string& scratch_pqp)
  {
    PQPTargets result;
    OpenSwath::LightTargetedExperiment targets;
    {
      OpenSwath::LightTargetedExperiment all;
      TransitionPQPFile().convertPQPToTargetedExperiment(pqp.c_str(), all);
      std::set<std::string> decoy_ids;
      for (const auto& t : all.transitions)
      {
        if (t.getDecoy()) decoy_ids.insert(t.peptide_ref);
      }
      for (auto& c : all.compounds)
      {
        if (!decoy_ids.contains(c.id)) targets.compounds.push_back(std::move(c));
      }
      for (auto& t : all.transitions)
      {
        if (!t.getDecoy()) targets.transitions.push_back(std::move(t));
      }
      std::set<std::string> used;
      for (const auto& c : targets.compounds) used.insert(c.protein_refs.begin(), c.protein_refs.end());
      for (auto& p : all.proteins)
      {
        if (used.contains(p.id)) targets.proteins.push_back(std::move(p));
      }
      result.decoys_dropped = decoy_ids.size();
      result.target_precursors = targets.compounds.size();
    }
    TransitionPQPFile().convertLightTargetedExperimentToPQP(scratch_pqp.c_str(), targets);
    targets = OpenSwath::LightTargetedExperiment();
    // Preserve the canonical-ID and numeric round trip of the previous preparation path.
    TransitionPQPFile().convertPQPToTargetedExperiment(scratch_pqp.c_str(), targets);
    result.assays = fromPQP(std::move(targets));
    return result;
  }

  void writePQPAssays(Preparation::Assays&& assays, const std::string& pqp)
  {
    auto experiment = toPQP(std::move(assays));
    TransitionPQPFile().convertLightTargetedExperimentToPQP(pqp.c_str(), experiment);
  }
} // namespace OpenMS::OpenDIA
