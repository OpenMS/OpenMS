// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------
#include <library/preparation/AssayPrediction.h>
#include <library/preparation/DecoySequences.h>
#include <library/preparation/Preparation.h>

#include <OpenMS/ANALYSIS/OPENSWATH/MRMDecoy.h>
#include <OpenMS/ANALYSIS/OPENSWATH/OpenSwathLibraryPreparation.h>
#include <OpenMS/ANALYSIS/OPENSWATH/TransitionPQPFile.h>
#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/config.h>
#ifdef WITH_ONNX
#include <OpenMS/ANALYSIS/OPENSWATH/PeptDeepLibraryPredictor.h>
#endif
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <iterator>
#include <map>
#include <set>
#include <stdexcept>

using namespace OpenMS;
namespace P = OpenMS::OpenDIA::Preparation;

namespace
{
  void require(bool condition, const std::string& message)
  {
    if (!condition) throw std::runtime_error("Preparation parity: " + message);
  }

  // Explicit field lists deliberately do not use the light records' ID-only equality operators.
#define COMPOUND_FIELDS(X) X(drift_time) X(rt) X(rt_start) X(rt_end) X(charge) X(sequence) X(protein_refs) X(peptide_group_label) X(gene_name) X(id) X(sum_formula) X(compound_name) X(label_type) X(smiles) X(adducts)
#define TRANSITION_FIELDS(X) X(transition_name) X(peptide_ref) X(library_intensity) X(product_mz) X(precursor_mz) X(precursor_im) X(fragment_charge) X(fragment_nr) X(peptidoforms)
#define PROTEIN_FIELDS(X) X(id) X(sequence) X(uniprot_id)

  P::Assays owned(const OpenSwath::LightTargetedExperiment& input)
  {
    P::Assays result;
    for (const auto& s : input.compounds)
    {
      P::Compound d;
#define COPY(field) d.field = s.field;
      COMPOUND_FIELDS(COPY)
      for (const auto& m : s.modifications) d.modifications.push_back({m.location, m.unimod_id});
      result.compounds.push_back(std::move(d));
    }
    for (const auto& s : input.transitions)
    {
      P::Transition d;
      TRANSITION_FIELDS(COPY)
      d.fragment_type = s.getFragmentType();
      d.decoy = s.getDecoy();
      d.detecting = s.isDetectingTransition();
      d.quantifying = s.isQuantifyingTransition();
      d.identifying = s.isIdentifyingTransition();
      result.transitions.push_back(std::move(d));
    }
    for (const auto& s : input.proteins)
    {
      P::Protein d;
      PROTEIN_FIELDS(COPY)
      result.proteins.push_back(std::move(d));
    }
#undef COPY
    return result;
  }

  OpenSwath::LightTargetedExperiment light(const P::Assays& input)
  {
    OpenSwath::LightTargetedExperiment result;
    for (const auto& s : input.compounds)
    {
      OpenSwath::LightCompound d;
#define COPY(field) d.field = s.field;
      COMPOUND_FIELDS(COPY)
      for (const auto& m : s.modifications) d.modifications.push_back({m.location, m.unimod_id});
      result.compounds.push_back(std::move(d));
    }
    for (const auto& s : input.transitions)
    {
      OpenSwath::LightTransition d;
      TRANSITION_FIELDS(COPY)
      d.setFragmentType(s.fragment_type);
      d.setDecoy(s.decoy);
      d.setDetectingTransition(s.detecting);
      d.setQuantifyingTransition(s.quantifying);
      d.setIdentifyingTransition(s.identifying);
      result.transitions.push_back(std::move(d));
    }
    for (const auto& s : input.proteins)
    {
      OpenSwath::LightProtein d;
      PROTEIN_FIELDS(COPY)
      result.proteins.push_back(std::move(d));
    }
#undef COPY
    return result;
  }

  template <typename T> bool same(const T& a, const T& b) { return a == b; }
  bool same(double a, double b) { return a == b || (std::isnan(a) && std::isnan(b)); }

  void equal(const P::Assays& a, const P::Assays& b, const std::string& context)
  {
    require(a.compounds.size() == b.compounds.size(), context + " compound count");
    require(a.transitions.size() == b.transitions.size(), context + " transition count");
    require(a.proteins.size() == b.proteins.size(), context + " protein count");
#define CHECK(field) require(same(x.field, y.field), context + " " + std::to_string(i) + " " #field);
    for (size_t i = 0; i < a.compounds.size(); ++i)
    {
      const auto& x = a.compounds[i];
      const auto& y = b.compounds[i];
      COMPOUND_FIELDS(CHECK)
      CHECK(modifications)
    }
    for (size_t i = 0; i < a.transitions.size(); ++i)
    {
      const auto& x = a.transitions[i];
      const auto& y = b.transitions[i];
      TRANSITION_FIELDS(CHECK)
      CHECK(fragment_type) CHECK(decoy) CHECK(detecting) CHECK(quantifying) CHECK(identifying)
    }
    for (size_t i = 0; i < a.proteins.size(); ++i)
    {
      const auto& x = a.proteins[i];
      const auto& y = b.proteins[i];
      PROTEIN_FIELDS(CHECK)
    }
#undef CHECK
  }
#undef COMPOUND_FIELDS
#undef TRANSITION_FIELDS
#undef PROTEIN_FIELDS

  P::Assays oracle(const P::Assays& targets)
  {
    MRMDecoy generator;
    generator.setLogType(ProgressLogger::NONE);
    OpenSwath::LightTargetedExperiment decoys;
    generator.generateDecoysLight(light(targets), decoys, "pseudo-reverse", 1.0, true, "DECOY_",
                                  30, 0.5, 0.0, 20.0, 0.025, {"b", "y"}, {1, 2, 3, 4}, false, false, -4, 1);
    decoys.transitions.clear();
    return owned(decoys);
  }

  void add(P::Assays& assays, const std::string& id, const std::string& sequence, int charge = 2,
           std::vector<P::Modification> mods = {})
  {
    P::Compound c;
    c.id = id;
    c.sequence = sequence;
    c.charge = charge;
    c.modifications = std::move(mods);
    c.protein_refs = {"P2", "P1"};
    c.rt = 123.25;
    c.rt_start = 120.0;
    c.rt_end = 130.0;
    c.drift_time = 1.125;
    c.peptide_group_label = "group_" + id;
    c.gene_name = "GENE";
    c.label_type = "light";
    assays.compounds.push_back(c);
    const auto peptide = AASequence::fromString(sequence);
    P::Transition t;
    t.transition_name = id + "_y3";
    t.peptide_ref = id;
    t.precursor_mz = peptide.getMZ(charge);
    t.product_mz = peptide.getSuffix(3).getMonoWeight(Residue::YIon, 1);
    t.library_intensity = 42.5;
    t.precursor_im = c.drift_time;
    t.fragment_type = "y";
    t.fragment_nr = 3;
    t.fragment_charge = 1;
    t.peptidoforms = {sequence};
    t.identifying = true;
    t.quantifying = false;
    assays.transitions.push_back(t);
  }

  bool contains(const P::Assays& a, const std::string& id)
  {
    return std::any_of(a.compounds.begin(), a.compounds.end(), [&](const auto& c) { return c.id == "DECOY_" + id; });
  }

  void sequenceTests()
  {
    P::Assays targets;
    targets.proteins = {{"P2", "SECOND", "U2"}, {"unused", "UNUSED", "U0"}, {"P1", "FIRST", "U1"}};
    add(targets, "lysine", "PEPTIDEK");
    add(targets, "arginine", "GILGFVFTLR");
    add(targets, "nontryptic", "ACDEFGHI");
    add(targets, "internal", "AC(UniMod:4)DM(UniMod:35)EFGK", 2, {{1, 4}, {3, 35}});
    add(targets, "nterm", "(UniMod:1)PEPTIDEK", 2, {{-1, 1}});
    add(targets, "cterm", "PEPTIDEK.(UniMod:2)", 2, {{8, 2}});
    add(targets, "lastres", "PEPTIDEK(UniMod:259)", 2, {{7, 259}});
    add(targets, "charge3", "PEPTIDEK", 3);
    add(targets, "invalid", "AGHPEPTIDER");
    targets.transitions.back().product_mz = 1.0;
    add(targets, "filtered", "ASDFGHK");
    auto ignored = targets.transitions.back();
    ignored.product_mz = 1.0;
    ignored.detecting = false;
    ignored.transition_name += "_nondetecting";
    targets.transitions.push_back(ignored);
    ignored.detecting = true;
    ignored.decoy = true;
    ignored.transition_name += "_decoy";
    targets.transitions.push_back(ignored);
    // The first duplicate reserves its sequence before its invalid annotation rejects it.
    add(targets, "reserve_bad", "VAGHPEPTIDER");
    targets.transitions.back().product_mz = 1.0;
    add(targets, "reserve_later", "VAGHPEPTIDER");
    const auto actual = P::decoySequences(targets);
    equal(actual, oracle(targets), "sequence eligibility, metadata and order");
    equal(owned(light(targets)), targets, "test converter roundtrip");
    require(actual.transitions.empty(), "sequence stage must not retain transitions");
    for (const auto& id : {"lysine", "arginine", "nontryptic", "internal", "charge3", "filtered"})
      require(contains(actual, id), std::string("eligible fixture missing: ") + id);
    for (const auto& id : {"nterm", "cterm", "lastres", "invalid", "reserve_bad", "reserve_later"})
      require(!contains(actual, id), std::string("excluded fixture survived: ") + id);
    equal(P::decoySequences({}), oracle({}), "empty input");

    P::Assays collision;
    collision.proteins = targets.proteins;
    add(collision, "original", "PEPTIDEK");
    add(collision, "existing_target", "EDITPEPR");
    add(collision, "other_charge", "PEPTIDEK", 3);
    const auto collision_result = P::decoySequences(collision);
    // OpenDIA is stricter than the legacy generator here: the PQP peptide table is keyed by sequence alone, so a decoy
    // never shares a sequence with a target of any charge. Apart from that rule the result matches the legacy oracle.
    auto expected_collision = oracle(collision);
    std::erase_if(expected_collision.compounds, [](const auto& c) { return c.id == "DECOY_other_charge"; });
    // Decoy proteins remain only while a kept decoy references them.
    std::erase_if(expected_collision.proteins, [&](const auto& protein)
    {
      return std::none_of(expected_collision.compounds.begin(), expected_collision.compounds.end(), [&](const auto& c)
      { return std::find(c.protein_refs.begin(), c.protein_refs.end(), protein.id) != c.protein_refs.end(); });
    });
    equal(collision_result, expected_collision, "target collision covers every charge");
    require(!contains(collision_result, "original"), "decoy colliding with a target survived");
    require(!contains(collision_result, "other_charge"), "decoy sharing a target sequence at another charge survived");
    require(contains(oracle(collision), "other_charge"), "legacy oracle keeps the cross-charge collision");

    // Decoys of different target peptides must not share a sequence: both targets below pseudo-reverse
    // to AAAAAAAQ at different charges. Charge variants of one target still share their decoy sequence.
    P::Assays cross_target;
    cross_target.proteins = targets.proteins;
    add(cross_target, "first_target", "AAAAAAAD", 2);
    add(cross_target, "second_target", "AAAAAAAW", 3);
    add(cross_target, "first_target_z3", "AAAAAAAD", 3);
    const auto legacy_cross = oracle(cross_target);
    require(contains(legacy_cross, "first_target") && contains(legacy_cross, "second_target"),
            "legacy oracle keeps both cross-target decoys");
    const auto cross_result = P::decoySequences(cross_target);
    require(contains(cross_result, "first_target") && contains(cross_result, "first_target_z3"),
            "same-target charge variants keep their shared decoy sequence");
    require(!contains(cross_result, "second_target"), "decoy of a different target reused a decoy sequence");
  }

  void fragmentChargeCapTests()
  {
    auto addPeptide = [](P::Assays& assays, const std::string& id, int charge)
    {
      P::Compound c;
      c.id = id;
      c.sequence = "PEPTIDER";
      c.charge = charge;
      assays.compounds.push_back(std::move(c));
    };
    auto addTransition = [](P::Assays& assays, const std::string& ref, const std::string& type,
                            int frag_charge, bool decoy = false, bool detecting = true)
    {
      P::Transition t;
      t.peptide_ref = ref;
      t.fragment_type = type;
      t.fragment_charge = frag_charge;
      t.fragment_nr = 3;
      t.decoy = decoy;
      t.detecting = detecting;
      assays.transitions.push_back(std::move(t));
    };

    // Non-b/y ions (a^2, immonium), unsupported fragment charges (b^3, or b^2 on z=1),
    // non-detecting transitions, and decoys must not raise the cap.
    {
      P::Assays assays;
      addPeptide(assays, "p1", 1);
      addPeptide(assays, "p2", 2);
      addPeptide(assays, "p3", 3);
      for (int i = 0; i < 10; ++i) addTransition(assays, "p1", "y", 1);
      for (int i = 0; i < 5; ++i) addTransition(assays, "p1", "b", 2);
      for (int i = 0; i < 10; ++i) addTransition(assays, "p2", "y", 1);
      for (int i = 0; i < 5; ++i) addTransition(assays, "p2", "a", 2);
      for (int i = 0; i < 5; ++i) addTransition(assays, "p2", "i", 2);
      for (int i = 0; i < 5; ++i) addTransition(assays, "p2", "b", 3);
      for (int i = 0; i < 5; ++i) addTransition(assays, "p2", "y", 2, false, false);
      for (int i = 0; i < 5; ++i) addTransition(assays, "p2", "y", 2, true, true);
      for (int i = 0; i < 10; ++i) addTransition(assays, "p3", "b", 1);
      for (int i = 0; i < 5; ++i) addTransition(assays, "p3", "y", 3);

      const auto caps = P::libraryFragmentChargeCaps(assays);
      require(caps.at(1) == 1 && P::decoyFragmentChargeCap(caps, 1) == 1,
              "z=1 unsupported b^2 must not raise cap");
      require(caps.at(2) == 1 && P::decoyFragmentChargeCap(caps, 2) == 1,
              "a^2, immonium, unsupported charge, non-detecting, and decoy transitions must not raise z=2 cap");
      require(caps.at(3) == 1 && P::decoyFragmentChargeCap(caps, 3) == 1,
              "z=3 unsupported y^3 must not raise cap");
    }

    // Strictly below 1% threshold (1 / 101 < 1%): cap remains 1.
    {
      P::Assays assays;
      addPeptide(assays, "p2", 2);
      for (int i = 0; i < 100; ++i) addTransition(assays, "p2", "y", 1);
      addTransition(assays, "p2", "b", 2);

      const auto caps = P::libraryFragmentChargeCaps(assays);
      require(caps.at(2) == 1 && P::decoyFragmentChargeCap(caps, 2) == 1,
              "2+ share below 1% (1/101) must keep cap at 1");
    }

    // Exactly at 1% threshold (1 / 100 == 1%): cap becomes 2, even when non-b/y ions are present.
    {
      P::Assays assays;
      addPeptide(assays, "p2", 2);
      for (int i = 0; i < 99; ++i) addTransition(assays, "p2", "y", 1);
      addTransition(assays, "p2", "y", 2);
      for (int i = 0; i < 50; ++i) addTransition(assays, "p2", "a", 1);
      for (int i = 0; i < 50; ++i) addTransition(assays, "p2", "i", 1);

      const auto caps = P::libraryFragmentChargeCaps(assays);
      require(caps.at(2) == 2 && P::decoyFragmentChargeCap(caps, 2) == 2,
              "2+ share at exactly 1% (1/100) of supported b/y transitions must raise cap to 2");
    }

    // No annotated supported b/y fragment charges: omitted from map and falls back to max(1, min(2, z - 1)).
    {
      P::Assays assays;
      for (int z = 1; z <= 4; ++z)
      {
        const std::string id = "p" + std::to_string(z);
        addPeptide(assays, id, z);
        addTransition(assays, id, "y", 0);
        addTransition(assays, id, "b", -1);
      }
      addTransition(assays, "p2", "a", 2);
      addTransition(assays, "p2", "i", 2);

      const auto caps = P::libraryFragmentChargeCaps(assays);
      require(caps.empty(), "unannotated or non-b/y-only library must produce no derived caps");
      require(P::decoyFragmentChargeCap(caps, 1) == 1, "unannotated fallback for z=1 must be 1");
      require(P::decoyFragmentChargeCap(caps, 2) == 1, "unannotated fallback for z=2 must be 1");
      require(P::decoyFragmentChargeCap(caps, 3) == 2, "unannotated fallback for z=3 must be 2");
      require(P::decoyFragmentChargeCap(caps, 4) == 2, "unannotated fallback for z=4 must be 2");
    }
  }

#ifdef WITH_ONNX
  void predictionTests(const std::filesystem::path& scratch, const std::string& models, bool predict_ccs)
  {
    std::filesystem::create_directories(scratch);
    PeptDeepLibraryPredictor::Config old_config;
    P::AssayPredictor::Config config;
    if (!models.empty())
    {
      old_config.rt_model_path = config.rt_model_path = (std::filesystem::path(models) / "peptdeep_rt_dynamic.onnx").string();
      old_config.ccs_model_path = config.ccs_model_path = (std::filesystem::path(models) / "peptdeep_ccs_dynamic.onnx").string();
      old_config.ms2_model_path = config.ms2_model_path = (std::filesystem::path(models) / "peptdeep_ms2_dynamic.onnx").string();
    }
    old_config.batch_size = config.batch_size = 500;
    old_config.predict_ccs = config.predict_ccs = predict_ccs;
    old_config.intra_op_threads = config.intra_op_threads = 4;
    std::vector<PeptDeepLibraryPrecursor> old_inputs;
    std::vector<P::PredictionInput> inputs;
    const std::vector<std::string> sequences = {"PEPTIDEK", "GILGFVFTLR", "ACDEFGHIK", "VAGHPEPTIDER", "DASDFGHK", "LGGNEQVTR", "M(UniMod:35)PEPTIDER", "AC(UniMod:4)DEFGK", "VLGHPEPTIDER", "AGFAGDDAPR", "DLGEEHFK", "TVTAMDVVYALK"};
    for (const auto& sequence : sequences)
    {
      for (int charge : {2, 3})
      {
        const std::string id = "fixture_" + std::to_string(inputs.size());
        const auto peptide = AASequence::fromString(sequence);
        old_inputs.push_back({peptide, id, charge, 30.0f, 0, {"P1", "P2"}});
        inputs.push_back({peptide, id, charge, 30.0f, 0, {"P1", "P2"}});
      }
    }
    PeptDeepLibraryPredictor legacy(old_config);
    P::AssayPredictor predictor(config);
    auto targets = legacy.predict(old_inputs);
    equal(predictor.predict(inputs), owned(targets), "predictor exact fields");
    if (!predict_ccs)
    {
      for (const auto& c : targets.compounds) require(c.drift_time == -1.0, "CCS-disabled compound mobility");
      for (const auto& t : targets.transitions) require(t.precursor_im == -1.0, "CCS-disabled transition mobility");
    }
    // Terminal modifications exercise predictor metadata, but are intentionally absent
    // from the generator fixture because pseudo-reversal rejects terminal modifications.
    std::vector<PeptDeepLibraryPrecursor> terminal_old;
    std::vector<P::PredictionInput> terminal_inputs;
    for (const auto& sequence : {"(UniMod:1)PEPTIDEK", "PEPTIDEK.(UniMod:2)", "PEPTIDEK(UniMod:259)"})
    {
      const auto peptide = AASequence::fromString(sequence);
      const std::string id = "terminal_" + std::to_string(terminal_inputs.size());
      terminal_old.push_back({peptide, id, 2, 30.0f, 0, {"P1", "P2"}});
      terminal_inputs.push_back({peptide, id, 2, 30.0f, 0, {"P1", "P2"}});
    }
    // Singly charged precursors: no charge 2 fragments (peptdeep masks them), as in PeptDeepLibraryPredictor.
    std::vector<PeptDeepLibraryPrecursor> singly_old;
    std::vector<P::PredictionInput> singly_inputs;
    for (const auto& sequence : {"PEPTIDEK", "LGGNEQVTR", "QYDGRPLEEGIAR"})
    {
      const auto peptide = AASequence::fromString(sequence);
      const std::string id = "singly_" + std::to_string(singly_inputs.size());
      singly_old.push_back({peptide, id, 1, 30.0f, 0, {"P1"}});
      singly_inputs.push_back({peptide, id, 1, 30.0f, 0, {"P1"}});
    }
    const auto singly_expected = owned(legacy.predict(singly_old));
    equal(predictor.predict(singly_inputs), singly_expected, "charge-1 predictor exact fields");
    require(!singly_expected.transitions.empty(), "charge-1 predictor transitions");
    for (const auto& t : singly_expected.transitions) require(t.fragment_charge == 1, "charge-1 precursor fragment charge");
    const auto terminal_expected = owned(legacy.predict(terminal_old));
    equal(predictor.predict(terminal_inputs), terminal_expected, "terminal-mod predictor exact fields");
    require(terminal_expected.compounds[0].modifications == std::vector<P::Modification>{{-1, 1}},
            "N-terminal predictor modification location");
    require(terminal_expected.compounds[1].modifications == std::vector<P::Modification>{{8, 2}},
            "C-terminal predictor modification location");
    require(terminal_expected.compounds[2].modifications == std::vector<P::Modification>{{7, 259}},
            "last-residue predictor modification location");
    if (!predict_ccs)
    {
      // What reaches the library. The input library holds singly charged targets with their charge 1 fragments
      // only, as a real library would (predicted here with PeptDeepLibraryPredictor, which masks charge 2).
      // predictDecoys() then predicts every decoy sequence with AssayPredictor and keeps the top k of those
      // predicted transitions (k and the m/z range come from the target): charge 2 rows that AssayPredictor
      // emitted for a singly charged decoy would be kept wherever they are intense.
      std::vector<PeptDeepLibraryPrecursor> singly_targets;
      for (const auto& sequence : sequences)
      {
        singly_targets.push_back({AASequence::fromString(sequence), "singly_target_" + std::to_string(singly_targets.size()), 1,
                                  30.0f, 0, {"P1", "P2"}});
      }
      for (const auto& sequence : {"QYDGRPLEEGIAR", "EGDPNLGVIAETLTEHGTR", "SAMPLERPEPTIDEK", "ELVISLIVESK", "TESTPEPTIDER",
                                   "GFTVSGNLTK", "IADPEHLVK", "LNGGKPVDEK"})
      {
        singly_targets.push_back({AASequence::fromString(sequence), "singly_target_" + std::to_string(singly_targets.size()), 1,
                                  30.0f, 0, {"P3", "P4"}});
      }
      auto singly_library = legacy.predict(singly_targets);
      std::vector<OpenSwath::LightTransition> singly_selected;
      for (const auto& compound : singly_library.compounds)
      {
        std::vector<OpenSwath::LightTransition> candidates;
        for (const auto& transition : singly_library.transitions)
        {
          if (transition.peptide_ref == compound.id && transition.fragment_nr >= 2 && transition.product_mz >= 200.0 &&
              transition.product_mz <= 2000.0)
          {
            candidates.push_back(transition);
          }
        }
        std::stable_sort(candidates.begin(), candidates.end(), [](const auto& a, const auto& b)
        {
          return a.library_intensity > b.library_intensity;
        });
        candidates.resize(std::min<size_t>(candidates.size(), 6));
        singly_selected.insert(singly_selected.end(), candidates.begin(), candidates.end());
      }
      for (const auto& t : singly_selected) require(t.fragment_charge == 1, "charge-1 library fragment charge");
      singly_library.transitions = std::move(singly_selected);
      const auto singly_path = (scratch / "preparation_singly.pqp").string();
      std::filesystem::remove(singly_path);
      TransitionPQPFile singly_writer;
      singly_writer.setLogType(ProgressLogger::NONE);
      singly_writer.convertLightTargetedExperimentToPQP(singly_path.c_str(), singly_library);
      OpenSwath::LightTargetedExperiment singly_canonical;
      singly_writer.convertPQPToTargetedExperiment(singly_path.c_str(), singly_canonical);
      P::PredictionOptions singly_options;
      singly_options.model_directory = models;
      singly_options.threads = 4;
      singly_options.log_type = ProgressLogger::NONE;
      const auto singly_result = P::predictDecoys(owned(singly_canonical), singly_options);
      size_t decoy_transitions = 0, doubly = 0;
      for (const auto& t : singly_result.transitions)
      {
        if (!t.decoy) continue;
        ++decoy_transitions;
        doubly += t.fragment_charge == 2;
      }
      std::cout << "charge-1 decoys: " << decoy_transitions << " transitions, " << doubly << " of fragment charge 2" << std::endl;
      require(decoy_transitions > 0, "charge-1 decoys have transitions");
      require(doubly == 0, "charge-1 decoys keep no charge 2 fragments");
    }
    // A library assay is a selected subset, not the predictor's exhaustive channel grid.
    // In particular, b1 is not annotatable by the historical MRM ion series. The no-IM
    // fixture requests six fragments to also exercise retention of short decoy assays.
    const auto raw_targets = predict_ccs ? OpenSwath::LightTargetedExperiment{} : targets;
    const size_t fragment_count = predict_ccs ? 3 : 6;
    std::vector<OpenSwath::LightTransition> selected;
    for (const auto& compound : targets.compounds)
    {
      std::vector<OpenSwath::LightTransition> candidates;
      for (const auto& transition : targets.transitions)
      {
        const int target_max_charge = std::max(1, std::min(2, compound.charge - 1));
        if (transition.peptide_ref == compound.id && transition.fragment_charge <= target_max_charge &&
            transition.fragment_nr >= 2 && transition.product_mz >= 350.0 && transition.product_mz <= 2000.0)
        {
          candidates.push_back(transition);
        }
      }
      std::stable_sort(candidates.begin(), candidates.end(), [](const auto& a, const auto& b)
      {
        return a.library_intensity > b.library_intensity;
      });
      require(candidates.size() >= fragment_count, "prediction fixture has too few usable fragments");
      candidates.resize(fragment_count);
      selected.insert(selected.end(), candidates.begin(), candidates.end());
    }
    targets.transitions = std::move(selected);
    size_t fasta_z2_target_doubly = 0, fasta_z3_target_doubly = 0;
    for (const auto& transition : targets.transitions)
    {
      const auto it = std::find_if(targets.compounds.begin(), targets.compounds.end(),
                                   [&](const auto& c) { return c.id == transition.peptide_ref; });
      require(it != targets.compounds.end(), "FASTA fixture transition references unknown compound");
      if (it->charge == 2) fasta_z2_target_doubly += transition.fragment_charge == 2;
      if (it->charge == 3) fasta_z3_target_doubly += transition.fragment_charge == 2;
    }
    require(fasta_z2_target_doubly == 0, "FASTA fixture charge-2 targets keep only charge 1 fragments");
    require(fasta_z3_target_doubly > 0, "FASTA fixture charge-3 targets exercise charge 2 fragments");
    // Generate the input anew on every invocation and read it back to canonicalize PQP IDs.
    const auto input_path = (scratch / "preparation_targets.pqp").string();
    const auto old_path = (scratch / "preparation_legacy.pqp").string();
    const auto new_path = (scratch / "preparation_owned.pqp").string();
    for (const auto& path : {input_path, old_path, new_path}) std::filesystem::remove(path);
    TransitionPQPFile writer;
    writer.setLogType(ProgressLogger::NONE);
    writer.convertLightTargetedExperimentToPQP(input_path.c_str(), targets);
    OpenSwath::LightTargetedExperiment canonical;
    writer.convertPQPToTargetedExperiment(input_path.c_str(), canonical);
    const auto sequence_decoys = oracle(owned(canonical));
    require(sequence_decoys.compounds.size() * 5 >= canonical.compounds.size() * 4,
            "fixture annotation eligibility below 80%: " + std::to_string(sequence_decoys.compounds.size()) +
            "/" + std::to_string(canonical.compounds.size()));
    OpenSwathLibraryPreparation preparation;
    preparation.setLogType(ProgressLogger::NONE);
    OpenSwathLibraryPreparation::DecoyGeneratorParameters options;
    options.method = "pseudo-reverse";
    options.predict_decoys = true;
    options.predict_keep_short = true;
    options.predict_threads = 4;
    options.predict_model_directory = models;
    preparation.generateDecoys(input_path, FileTypes::PQP, old_path, FileTypes::PQP, options);
    P::PredictionOptions prediction_options;
    prediction_options.model_directory = models;
    prediction_options.threads = 4;
    prediction_options.log_type = ProgressLogger::NONE;
    const auto result = P::predictDecoys(owned(canonical), prediction_options);
    if (!predict_ccs)
    {
      size_t short_assays = 0;
      for (const auto& compound : result.compounds)
      {
        size_t fragments = 0;
        for (const auto& transition : result.transitions)
        {
          fragments += transition.decoy && transition.peptide_ref == compound.id;
        }
        short_assays += fragments > 0 && fragments < fragment_count;
      }
      require(short_assays > 0, "no-IM fixture did not exercise keep-short decoy policy");
    }
    writer.convertLightTargetedExperimentToPQP(new_path.c_str(), light(result));
    OpenSwath::LightTargetedExperiment legacy_canonical, owned_canonical;
    writer.convertPQPToTargetedExperiment(old_path.c_str(), legacy_canonical);
    writer.convertPQPToTargetedExperiment(new_path.c_str(), owned_canonical);
    const auto legacy_out = owned(legacy_canonical);
    const auto owned_out = owned(owned_canonical);

    auto compoundCharge = [](const P::Assays& assays, const std::string& id) -> int
    {
      for (const auto& compound : assays.compounds)
      {
        if (compound.id == id) return compound.charge;
      }
      throw std::runtime_error("Preparation parity: transition references unknown compound " + id);
    };

    // Compare everything except charge-2 decoy transitions, where OpenDIA derives the per-charge
    // fragment-charge cap from the target library (1+ only for z=2 on this FASTA-rule fixture)
    // before top-k selection while legacy OpenSwathLibraryPreparation does not.
    P::Assays legacy_non_z2_decoy, owned_non_z2_decoy;
    legacy_non_z2_decoy.compounds = legacy_out.compounds;
    legacy_non_z2_decoy.proteins = legacy_out.proteins;
    owned_non_z2_decoy.compounds = owned_out.compounds;
    owned_non_z2_decoy.proteins = owned_out.proteins;
    size_t legacy_z2_doubly = 0, owned_z2_transitions = 0, owned_z2_doubly = 0, owned_z3_doubly = 0;
    std::set<std::string> legacy_z2_decoys, legacy_z2_had_doubly;
    std::map<std::string, size_t> owned_z2_counts;
    for (const auto& transition : legacy_out.transitions)
    {
      const int z = compoundCharge(legacy_out, transition.peptide_ref);
      if (transition.decoy && z == 2)
      {
        legacy_z2_decoys.insert(transition.peptide_ref);
        if (transition.fragment_charge == 2)
        {
          ++legacy_z2_doubly;
          legacy_z2_had_doubly.insert(transition.peptide_ref);
        }
      }
      else
      {
        legacy_non_z2_decoy.transitions.push_back(transition);
      }
    }
    for (const auto& transition : owned_out.transitions)
    {
      const int z = compoundCharge(owned_out, transition.peptide_ref);
      if (transition.decoy && z == 2)
      {
        ++owned_z2_transitions;
        ++owned_z2_counts[transition.peptide_ref];
        owned_z2_doubly += transition.fragment_charge == 2;
        require(transition.fragment_charge == 1, "charge-2 decoys keep only charge 1 fragments");
      }
      else
      {
        if (transition.decoy && z == 3) owned_z3_doubly += transition.fragment_charge == 2;
        owned_non_z2_decoy.transitions.push_back(transition);
      }
    }
    equal(legacy_non_z2_decoy, owned_non_z2_decoy, "legacy parity outside charge-2 decoys");
    std::cout << "charge-2 decoys (predict_ccs=" << predict_ccs << "): " << owned_z2_transitions
              << " transitions, " << owned_z2_doubly << " of fragment charge 2 (legacy: "
              << legacy_z2_doubly << ")" << std::endl;
    require(legacy_z2_doubly > 0, "fixture does not exercise legacy charge-2 decoy fragment_charge 2");
    require(owned_z2_transitions > 0, "charge-2 decoys have transitions");
    require(owned_z2_doubly == 0, "charge-2 decoys keep no charge 2 fragments");
    require(owned_z3_doubly > 0, "charge-3 decoys still keep charge 2 fragments");
    require(!legacy_z2_decoys.empty(), "fixture has charge-2 decoy compounds");
    require(owned_z2_counts.size() == legacy_z2_decoys.size(),
            "charge-2 decoy compound count mismatch between legacy and owned outputs");
    for (const auto& decoy_id : legacy_z2_decoys)
    {
      const auto it = owned_z2_counts.find(decoy_id);
      const size_t count = it == owned_z2_counts.end() ? 0 : it->second;
      require(count >= 1 && count <= fragment_count,
              "charge-2 decoy kept transition count out of [1, fragment_count]");
    }
    // Verify charge filtering runs before top-k truncation by checking that charge-2 decoys whose
    // legacy top-k included a 2+ fragment backfill to k with 1+ fragments when k=3.
    if (predict_ccs)
    {
      for (const auto& decoy_id : legacy_z2_had_doubly)
      {
        const auto it = owned_z2_counts.find(decoy_id);
        const size_t count = it == owned_z2_counts.end() ? 0 : it->second;
        require(count == fragment_count, "charge-2 decoy did not backfill to target fragment count");
      }
    }

    if (predict_ccs)
    {
      // Exercise both terms of the default coverage gate, without weakening its threshold.
      for (const bool protein_failure : {false, true})
      {
        auto failure_targets = owned(canonical);
        const std::string kind = protein_failure ? "protein" : "compound";
        if (protein_failure)
        {
          failure_targets.proteins.push_back({"excluded_compound_protein", "EXCLUDED", "EXCLUDED"});
          failure_targets.compounds.front().protein_refs.push_back("excluded_compound_protein");
          for (auto& transition : failure_targets.transitions)
          {
            const auto it = std::find_if(failure_targets.compounds.begin(), failure_targets.compounds.end(),
              [&](const auto& c) { return c.id == transition.peptide_ref; });
            // PQP protein mappings are peptide-level, shared by both precursor charges.
            if (it != failure_targets.compounds.end() && it->sequence == failure_targets.compounds.front().sequence)
            {
              transition.product_mz = 1.0;
            }
          }
        }
        else
        {
          for (auto& transition : failure_targets.transitions)
          {
            // Reject a third of the compounds at annotation, keeping enough other targets
            // for instrument/NCE estimation and making the failure specifically coverage.
            const auto it = std::find_if(failure_targets.compounds.begin(), failure_targets.compounds.end(),
              [&](const auto& c) { return c.id == transition.peptide_ref; });
            if (std::distance(failure_targets.compounds.begin(), it) < 8) transition.product_mz = 1.0;
          }
        }
        const auto failure_input = (scratch / ("coverage_" + kind + "_targets.pqp")).string();
        const auto failure_output = (scratch / ("coverage_" + kind + "_legacy.pqp")).string();
        std::filesystem::remove(failure_input);
        std::filesystem::remove(failure_output);
        writer.convertLightTargetedExperimentToPQP(failure_input.c_str(), light(failure_targets));
        OpenSwath::LightTargetedExperiment failure_canonical;
        writer.convertPQPToTargetedExperiment(failure_input.c_str(), failure_canonical);
        require(failure_canonical.proteins.size() == failure_targets.proteins.size(), "coverage fixture lost proteins");
        const auto eligible = oracle(owned(failure_canonical));
        require((eligible.compounds.size() * 5 >= failure_canonical.compounds.size() * 4) == protein_failure,
                "coverage fixture does not isolate the intended compound/protein gate");
        require((eligible.proteins.size() * 5 < failure_canonical.proteins.size() * 4) == protein_failure,
                "coverage fixture does not isolate the intended protein gate");
        auto coverageFailure = [&](auto&& action, const std::string& implementation, const std::string& expected)
        {
          bool threw = false;
          try
          {
            action();
          }
          catch (const Exception::IllegalArgument& error)
          {
            const std::string message = error.getMessage();
            require(message.find(expected) != std::string::npos,
                    implementation + " threw a different IllegalArgument: " + message);
            threw = true;
          }
          require(threw, implementation + " failed to reject low " + kind + " coverage");
        };
        coverageFailure([&]
        {
          preparation.generateDecoys(failure_input, FileTypes::PQP, failure_output, FileTypes::PQP, options);
        }, "legacy", "below the threshold of 80");
        // The owned gates have distinct messages, so this confirms which final gate rejected the input
        // (prediction can drop compounds after the sequence-stage precheck above).
        coverageFailure([&]
        {
          P::predictDecoys(owned(failure_canonical), prediction_options);
        }, "owned", protein_failure ? "decoys for proteins is below the threshold of 80"
                                    : "decoys for compounds/peptides is below the threshold of 80");
      }
    }

    if (!predict_ccs)
    {
      // Mixed library (1+ and 2+ fragments on charge-2 targets): charge-2 decoys should keep 2+ fragments.
      auto mixed_targets = raw_targets;
      std::vector<OpenSwath::LightTransition> mixed_selected;
      for (const auto& compound : mixed_targets.compounds)
      {
        std::vector<OpenSwath::LightTransition> candidates;
        for (const auto& transition : mixed_targets.transitions)
        {
          if (transition.peptide_ref == compound.id && transition.fragment_charge <= 2 &&
              transition.fragment_nr >= 2 && transition.product_mz >= 350.0 && transition.product_mz <= 2000.0)
          {
            candidates.push_back(transition);
          }
        }
        std::stable_sort(candidates.begin(), candidates.end(), [](const auto& a, const auto& b)
        {
          return a.library_intensity > b.library_intensity;
        });
        require(candidates.size() >= fragment_count, "mixed fixture has too few usable fragments");
        candidates.resize(fragment_count);
        mixed_selected.insert(mixed_selected.end(), candidates.begin(), candidates.end());
      }
      mixed_targets.transitions = std::move(mixed_selected);
      const auto mixed_path = (scratch / "preparation_mixed_targets.pqp").string();
      std::filesystem::remove(mixed_path);
      writer.convertLightTargetedExperimentToPQP(mixed_path.c_str(), mixed_targets);
      OpenSwath::LightTargetedExperiment mixed_canonical;
      writer.convertPQPToTargetedExperiment(mixed_path.c_str(), mixed_canonical);
      const auto mixed_result = P::predictDecoys(owned(mixed_canonical), prediction_options);
      size_t mixed_z2_target_doubly = 0, mixed_z2_decoy_doubly = 0;
      for (const auto& transition : mixed_result.transitions)
      {
        const int z = compoundCharge(mixed_result, transition.peptide_ref);
        if (z != 2 || transition.fragment_charge != 2) continue;
        if (transition.decoy) ++mixed_z2_decoy_doubly;
        else ++mixed_z2_target_doubly;
      }
      std::cout << "mixed charge-2 library: " << mixed_z2_target_doubly << " target 2+ transitions, "
                << mixed_z2_decoy_doubly << " decoy 2+ transitions" << std::endl;
      require(mixed_z2_target_doubly > 0, "mixed fixture charge-2 targets exercise charge 2 fragments");
      require(mixed_z2_decoy_doubly > 0, "mixed fixture charge-2 decoys retain charge 2 fragments");
    }
  }
#endif
}

int main(int argc, char** argv)
{
  try
  {
    require(argc >= 2, "usage: Preparation_test SCRATCH [--prediction [MODEL_DIRECTORY]]");
    std::filesystem::create_directories(argv[1]);
    sequenceTests();
    fragmentChargeCapTests();
    if (argc > 2)
    {
      require(std::string(argv[2]) == "--prediction", "unknown option");
#ifdef WITH_ONNX
      predictionTests(argv[1], argc > 3 ? argv[3] : "", true);
      predictionTests(std::filesystem::path(argv[1]) / "no_im", argc > 3 ? argv[3] : "", false);
#else
      throw std::runtime_error("Preparation parity: --prediction requires WITH_ONNX");
#endif
    }
    std::cout << "Preparation parity passed\n";
    return 0;
  }
  catch (const std::exception& error)
  {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
