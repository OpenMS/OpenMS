// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------
// FASTA library: candidate enumeration, the shared decoy rule, fragment rules, the calibration panel,
// pair selection and, with WITH_ONNX, the survey and final library round trip.
#include <library/Library.h>
#include <library/preparation/DecoySequences.h>
#include <library/preparation/FastaLibrary.h>
#include <workflow/FastaWorkflow.h>
#include <workflow/Workflow.h>

#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/CHEMISTRY/Residue.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/config.h>
#include <OpenMS/SYSTEM/SysInfo.h>

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace OpenMS;
namespace P = OpenMS::OpenDIA::Preparation;
namespace fs = std::filesystem;

namespace
{
  void require(bool condition, const std::string& message)
  {
    if (!condition) throw std::runtime_error(message);
  }

  bool near(double a, double b, double tolerance = 1e-6) { return std::fabs(a - b) <= tolerance; }

  std::string writeFasta(const fs::path& dir)
  {
    const auto path = dir / "test.fasta";
    std::ofstream out(path);
    // P1 and P2 share SAMPLEPEPTIDEK; P2 has a C (fixed mod) and an M (variable mod); P3 has a non-standard residue.
    out << ">sp|P00001|ONE_HUMAN first\nMKSAMPLEPEPTIDEKAGHVLLCDERSTWYK\n";
    out << ">sp|P00002|TWO_HUMAN second\nSAMPLEPEPTIDEKQQMVNPGTLLRAC\n";
    out << ">tr|Q00003|THREE_HUMAN third\nGGGXGGGGGKAAAAAAAAR\n";
    return path.string();
  }

  void decoyRuleTests()
  {
    // The shared rule: reverse all but the last residue, modifications move along, K <-> R.
    std::string s = "PEPCTIDEK";
    std::vector<P::Modification> mods{{3, 4}};
    require(P::pseudoReverse(s, mods), "decoy for a residue modification");
    require(s == "EDITCPEPR", "pseudo-reverse sequence: " + s);
    require(mods.size() == 1 && mods[0].location == 4, "modification follows its residue");
    require(P::uniModSequence(s, mods) == "EDITC(UniMod:4)PEPR", "UniMod notation");
    std::string t = "PEPTIDEK";
    std::vector<P::Modification> last{{7, 259}}, nterm{{-1, 1}}, cterm{{8, 2}};
    require(!P::pseudoReverse(t, last) && t == "PEPTIDEK", "last-residue modification has no decoy, input unchanged");
    require(!P::pseudoReverse(t, nterm), "N-terminal modification has no decoy");
    require(!P::pseudoReverse(t, cterm), "C-terminal modification has no decoy");
    std::string other = "ACDEFGHI";
    std::vector<P::Modification> none;
    require(P::pseudoReverse(other, none) && other.substr(0, 7) == "HGFEDCA", "non-tryptic C terminus is replaced");

    // decoySequences uses the same rule (no transitions: sequence stage only).
    P::Assays targets;
    P::Compound c;
    c.id = "t";
    c.sequence = "PEPC(UniMod:4)TIDEK";
    c.charge = 2;
    c.modifications = {{3, 4}};
    targets.compounds.push_back(c);
    const auto decoys = P::decoySequences(targets);
    require(decoys.compounds.size() == 1 && decoys.compounds[0].sequence == "EDITC(UniMod:4)PEPR", "decoySequences uses the shared rule");
  }

  void ladderTests()
  {
    const auto peptide = AASequence::fromString("PEPC(Carbamidomethyl)TIDEK");
    const P::IonLadder ladder(peptide);
    for (int z = 1; z <= 3; ++z) require(near(ladder.precursor(z), peptide.getMZ(z)), "precursor m/z");
    for (std::size_t o = 1; o < peptide.size(); ++o)
    {
      for (int z = 1; z <= 2; ++z)
      {
        require(near(ladder.ion('b', o, z), peptide.getPrefix(o).getMZ(z, Residue::BIon)), "b ion m/z");
        require(near(ladder.ion('y', o, z), peptide.getSuffix(o).getMZ(z, Residue::YIon)), "y ion m/z");
      }
    }
  }

  void fragmentRuleTests()
  {
    // Predicted fragments: 8 channels per cleavage; z <= max(1, min(2, z_prec - 1)); ordinal >= 3; top N by intensity.
    const std::size_t n = 10;
    const P::IonLadder ladder(AASequence::fromString("AAAAAAAAAK"));
    std::vector<float> ms2((n - 1) * 8, 0.0f);
    for (std::size_t row = 0; row + 1 < n; ++row)
    {
      ms2[row * 8 + 0] = 0.1f * static_cast<float>(row + 1);  // b z1
      ms2[row * 8 + 1] = 0.9f;                                 // b z2
      ms2[row * 8 + 2] = 0.2f * static_cast<float>(row + 1);  // y z1
      ms2[row * 8 + 4] = 5.0f;                                 // modloss: never used
    }
    const auto z2 = P::predictedFragments(ladder, 2, ms2, 0.0, 1e9, 99);
    require(std::all_of(z2.begin(), z2.end(), [](const auto& f) { return f.charge == 1 && f.ordinal >= 3 && f.intensity > 0.0f; }),
            "charge-2 precursor: singly charged fragments of ordinal >= 3");
    require(z2.size() == 2 * 7, "b3..b9 and y3..y9 at z = 1");
    require(std::is_sorted(z2.begin(), z2.end(), [](const auto& a, const auto& b) { return a.intensity > b.intensity; }), "intensity order");
    const auto z3 = P::predictedFragments(ladder, 3, ms2, 0.0, 1e9, 99);
    require(std::any_of(z3.begin(), z3.end(), [](const auto& f) { return f.charge == 2; }), "charge-3 precursor admits z = 2 fragments");
    require(P::predictedFragments(ladder, 3, ms2, 0.0, 1e9, 4).size() == 4, "top-N cut");
    bool threw = false;
    try { P::predictedFragments(ladder, 2, std::vector<float>(3), 0.0, 1e9, 6); }
    catch (const Exception::InvalidValue&) { threw = true; }
    require(threw, "wrong MS2 size is rejected");
  }

  void candidateTests(const fs::path& dir)
  {
    const auto fasta = writeFasta(dir);
    P::CandidateOptions o;
    o.min_length = 6;
    o.min_charge = 2;
    o.max_charge = 3;
    o.min_mz = 300.0;
    o.max_mz = 1500.0;
    const auto set = P::enumerateCandidates(fasta, o);
    require(set.proteins_read == 3, "proteins read");
    require(set.skipped_residues >= 1, "non-standard residue skipped");
    require(set.precursors.size() % 2 == 0 && set.pairs() > 0, "complete pairs");
    std::set<std::string> targets, decoys;
    for (std::size_t k = 0; k < set.pairs(); ++k)
    {
      const auto& t = set.precursors[2 * k];
      const auto& d = set.precursors[2 * k + 1];
      const auto& tf = set.peptidoforms[t.peptidoform];
      const auto& df = set.peptidoforms[d.peptidoform];
      require(!tf.decoy && df.decoy && t.charge == d.charge, "pair layout: target, decoy, same charge");
      require(t.mz >= o.min_mz && t.mz <= o.max_mz, "target m/z in range");
      require(set.tramlId(2 * k + 1) == "DECOY_" + set.tramlId(2 * k), "TRAML_IDs pair by name");
      // The decoy is the shared rule applied to the target.
      const auto parsed = AASequence::fromString(tf.sequence);
      std::string reversed = parsed.toUnmodifiedString();
      std::vector<P::Modification> mods;
      for (Size i = 0; i < parsed.size(); ++i)
        if (parsed[i].isModified()) mods.push_back({static_cast<int>(i), parsed[i].getModification()->getUniModRecordId()});
      require(P::pseudoReverse(reversed, mods) && P::uniModSequence(reversed, mods) == df.sequence, "decoy is the shared rule");
      targets.insert(tf.sequence);
      decoys.insert(df.sequence);
      require(tf.sequence.find("C") == std::string::npos || tf.sequence.find("C(UniMod:4)") != std::string::npos, "fixed carbamidomethyl");
      for (const auto& p : set.protein_sets[df.proteins]) require(p.rfind("DECOY_", 0) == 0, "decoy proteins are DECOY_");
    }
    for (const auto& d : decoys) require(!targets.count(d), "no decoy equals a target");
    // Shared peptide lists both proteins; accessions are parsed from sp|...| headers.
    bool shared = false, oxidised = false;
    for (std::size_t k = 0; k < set.pairs(); ++k)
    {
      const auto& f = set.peptidoforms[set.precursors[2 * k].peptidoform];
      if (f.sequence == "SAMPLEPEPTIDEK")
      {
        const auto& proteins = set.protein_sets[f.proteins];
        shared = proteins == std::vector<std::string>{"P00001", "P00002"};
        require(f.missed_cleavages == 0, "no missed cleavage");
      }
      oxidised = oxidised || f.sequence.find("M(UniMod:35)") != std::string::npos;
    }
    require(shared, "shared peptide maps to both proteins");
    require(oxidised, "variable oxidation enumerated");
    require(P::missedCleavages("Trypsin/P", "AAKAAR") == 1 && P::missedCleavages("Trypsin/P", "AAAAR") == 0, "missed cleavages");

    // Terminal modifications are rejected up front.
    P::CandidateOptions bad = o;
    bad.variable_mods = {"Acetyl (N-term)"};
    bool threw = false;
    try { P::enumerateCandidates(fasta, bad); }
    catch (const Exception::InvalidValue&) { threw = true; }
    require(threw, "terminal modification rejected");

    // A ';' in an accession would split it in the joined protein lists: rejected with a clear error.
    {
      const auto semicolon = (dir / "semicolon.fasta").string();
      std::ofstream(semicolon) << ">P;1 protein\nSAMPLEPEPTIDEK\n";
      threw = false;
      try { P::enumerateCandidates(semicolon, o); }
      catch (const Exception::InvalidValue& e) { threw = std::string(e.what()).find("';'") != std::string::npos; }
      require(threw, "accession with ';' rejected");
    }
    // A length range without 5 b/y fragments of ordinal >= 3 gives no calibration panel: rejected before prediction.
    {
      P::CandidateOptions short_range = o;
      short_range.min_length = 4;
      short_range.max_length = 5;
      short_range.max_charge = 2;
      threw = false;
      try { P::enumerateCandidates(fasta, short_range); }
      catch (const Exception::InvalidValue&) { threw = true; }
      require(threw, "length range without panel fragments rejected");
      short_range.max_charge = 3;  // b3, b4, y3, y4 at z = 1 and 2: 8 fragments
      P::enumerateCandidates(fasta, short_range);
    }
    // GGGGGGA and GGGGGGP give the same decoy GGGGGGH. GGGGGGA (first) has no precursor in range: it reserves nothing.
    {
      const auto shared_decoy = (dir / "shared_decoy.fasta").string();
      std::ofstream(shared_decoy) << ">A1\nGGGGGGA\n>A2\nGGGGGGP\n";
      P::CandidateOptions one = o;
      one.min_length = 7;
      one.max_length = 7;
      one.min_charge = 1;
      one.max_charge = 1;
      one.min_mz = 450.0;
      one.max_mz = 470.0;
      const auto pair = P::enumerateCandidates(shared_decoy, one);
      require(pair.pairs() == 1 && pair.dropped_collision == 0, "out-of-range target reserves no decoy");
      require(pair.peptidoforms[pair.precursors[0].peptidoform].sequence == "GGGGGGP", "the in-range target keeps its decoy");
    }
  }

  void panelAndSelectionTests()
  {
    // The final panel needs 5 of the top 6 fragments, at least min_count, and the final library must hold at least 5.
    {
      P::FragmentOptions f;
      f.count = 12;
      f.min_count = 3;
      require(!P::panelFragmentsOk(4, f) && P::panelFragmentsOk(5, f) && P::panelFragmentsOk(6, f), "panelFragmentsOk counts survey fragments");
      f.min_count = 6;
      require(!P::panelFragmentsOk(5, f) && P::panelFragmentsOk(6, f), "panelFragmentsOk needs min_count final fragments");
      f.min_count = 8;
      require(!P::panelFragmentsOk(7, f) && P::panelFragmentsOk(8, f), "panelFragmentsOk counts side-file fragments for min_count");
      f.min_count = 3;
      f.count = 4;
      require(!P::panelFragmentsOk(6, f), "panelFragmentsOk needs 5 final fragments");
    }
    // selectPanelPairs: only eligible pairs, by statistic, also pairs with statistic 0 to fill the panel.
    {
      const std::vector<double> statistic{0.9, 0.0, 0.5, 0.0, 0.8, 0.0};
      const std::vector<std::uint64_t> tie{6, 5, 4, 3, 2, 1};
      const std::vector<bool> eligible{false, true, true, true, true, false};
      require(P::selectPanelPairs(statistic, tie, eligible, 2) == std::vector<std::uint32_t>{2, 4}, "selectPanelPairs takes the best eligible pairs");
      require(P::selectPanelPairs(statistic, tie, eligible, 3) == std::vector<std::uint32_t>{2, 3, 4},
              "selectPanelPairs fills with eligible statistic-0 pairs (ties by tie)");
      require(P::selectPanelPairs(statistic, tie, eligible, 9) == std::vector<std::uint32_t>{1, 2, 3, 4}, "selectPanelPairs keeps only eligible pairs");
    }
    P::CandidateSet set;
    // 10 pairs: even k eligible (charge 2, unmodified, no missed cleavage, length 10); RT descending in k.
    for (std::uint32_t k = 0; k < 10; ++k)
    {
      P::Peptidoform t, d;
      t.sequence = "AAAAAAAAAK";
      t.length = 10;
      t.rt = 100.0f - static_cast<float>(k);
      t.variable_mods = k % 2;
      d = t;
      d.decoy = true;
      set.peptidoforms.push_back(t);
      set.peptidoforms.push_back(d);
      set.precursors.push_back({2 * k, 500.0, -1.0f, 2});
      set.precursors.push_back({2 * k + 1, 500.0, -1.0f, 2});
    }
    const auto panel = P::calibrationPanel(set, 3);
    require(panel.size() == 3, "panel size");
    // Eligible sorted by RT: 8, 6, 4, 2, 0 -> stride picks i * 5 / 3 = 0, 1, 3 -> 8, 6, 2.
    require(panel == std::vector<std::uint32_t>({8, 6, 2}), "panel at an even RT stride");
    require(P::calibrationPanel(set, 100).size() == 5, "panel capped at the eligible pairs");
    {
      // 3 preferred pairs (charge 2, length 10) and 4 others (charge 3, or length 25): the others fill a panel below 50 pairs.
      P::CandidateSet mixed;
      for (std::uint32_t k = 0; k < 7; ++k)
      {
        P::Peptidoform t, d;
        t.sequence = "AAAAAAAAAK";
        t.length = k == 6 ? 25 : 10;
        t.rt = static_cast<float>(k);
        d = t;
        d.decoy = true;
        mixed.peptidoforms.push_back(t);
        mixed.peptidoforms.push_back(d);
        const std::int8_t z = (k < 3 || k == 6) ? 2 : 3;
        mixed.precursors.push_back({2 * k, 500.0, -1.0f, z});
        mixed.precursors.push_back({2 * k + 1, 500.0, -1.0f, z});
      }
      require(P::calibrationPanel(mixed, 2) == std::vector<std::uint32_t>({0, 1}), "a sufficient preferred panel is not supplemented");
      require(P::calibrationPanel(mixed, 100) == std::vector<std::uint32_t>({0, 1, 2, 3, 4, 5, 6}), "other charges and lengths fill the panel");
      require(P::calibrationPanel(mixed, 5).size() == 5, "supplement up to the requested size");
      for (auto& p : mixed.precursors) p.charge = 3;
      require(P::calibrationPanel(mixed, 100).size() == 7, "a charge range without charge 2 still gives a panel");
    }
    {
      // acceptPanel: 60 preferred pairs, a 50-pair panel. A pair that fails the fragment check is replaced after the check.
      P::CandidateSet many;
      for (std::uint32_t k = 0; k < 60; ++k)
      {
        P::Peptidoform t, d;
        t.sequence = "AAAAAAAAAK";
        t.length = 10;
        t.rt = static_cast<float>(k);
        d = t;
        d.decoy = true;
        many.peptidoforms.push_back(t);
        many.peptidoforms.push_back(d);
        many.precursors.push_back({2 * k, 500.0, -1.0f, 2});
        many.precursors.push_back({2 * k + 1, 500.0, -1.0f, 2});
      }
      const auto full = P::calibrationPanel(many, 50);
      require(full.size() == 50, "50-pair panel");
      const auto all_pass = [](const std::vector<std::uint32_t>& b) { return std::vector<bool>(b.size(), true); };
      require(P::acceptPanel(many, full, all_pass) == full, "a passing panel is unchanged");
      const std::uint32_t failing = full[0];
      std::size_t calls = 0;
      const auto one_fails = [&](const std::vector<std::uint32_t>& b)
      {
        ++calls;
        std::vector<bool> ok(b.size());
        for (std::size_t i = 0; i < b.size(); ++i) ok[i] = b[i] != failing;
        return ok;
      };
      const auto accepted = P::acceptPanel(many, full, one_fails);
      require(accepted.size() == 50 && calls == 2, "the panel is supplemented after the fragment check");
      require(std::find(accepted.begin(), accepted.end(), failing) == accepted.end(), "the failing pair is not a panel pair");
      require(std::is_sorted(accepted.begin(), accepted.end()), "supplemented panel in RT order");
      const auto none_pass = [](const std::vector<std::uint32_t>& b) { return std::vector<bool>(b.size(), false); };
      require(P::acceptPanel(many, full, none_pass).empty(), "no passing pair gives an empty panel");
    }

    const std::vector<double> s{0.0, 2.0, 1.0, 2.0, 3.0};
    const std::vector<std::uint64_t> tie{0, 7, 0, 5, 0};
    require(P::selectPairs(s, tie, 0) == std::vector<std::uint32_t>({0, 1, 2, 3, 4}), "K = 0 keeps every pair");
    require(P::selectPairs(s, tie, 2) == std::vector<std::uint32_t>({3, 4}), "top K, ties by hash");
    require(P::selectPairs(s, tie, 10) == std::vector<std::uint32_t>({1, 2, 3, 4}), "S = 0 pairs are never kept");
    // pooledStatistic: sibling max over the same modified sequence, plus 0.5 x the protein's top-3 mean; absent pairs
    // (empty sequence) stay 0.
    {
      const std::vector<double> st{1.0, 3.0, 0.0, 2.0, 5.0};
      const std::vector<std::string> seq{"PEPTIDEK", "PEPTIDEK", "OTHERK", "THIRDK", ""};
      const std::vector<std::vector<std::string>> prot{{"A"}, {"A"}, {"A", "B"}, {"B"}, {"A"}};
      const auto pooled = P::pooledStatistic(st, seq, prot, 0.5);
      // protein A: top-3 of {1, 3, 0} = 4/3; B: {0, 2} = 1.
      require(std::abs(pooled[0] - (3.0 + 0.5 * 4.0 / 3.0)) < 1e-12 && std::abs(pooled[1] - pooled[0]) < 1e-12, "siblings share the max");
      require(std::abs(pooled[2] - (0.0 + 0.5 * 4.0 / 3.0)) < 1e-12, "a pair takes its best protein");
      require(std::abs(pooled[3] - (2.0 + 0.5 * 1.0)) < 1e-12 && pooled[4] == 0.0, "absent pairs stay 0");
    }
  }

  void writerTests(const fs::path& dir)
  {
    const auto path = (dir / "writer.parquet").string();
    {
      OpenDIA::ParquetLibraryWriter writer(path, {{"test.key", "1"}});
      const std::vector<std::string> proteins{"P1"}, decoy_proteins{"DECOY_P1"};
      OpenDIA::ParquetLibraryWriter::Precursor p;
      p.id = "0";
      p.traml_id = "PEPTIDEK/2";
      p.sequence = "PEPTIDEK";
      p.mz = 465.0;
      p.rt = 1234.5;
      p.charge = 2;
      p.proteins = &proteins;
      writer.add(p, {{"0", 300.0, 0.5, "y", 3, 1}, {"1", 400.0, 1.0, "y", 4, 1}, {"2", 500.0, 0.25, "b", 4, 1}});
      p.id = "1";
      p.traml_id = "DECOY_PEPTIDEK/2";
      p.sequence = "EDITPEPR";
      p.decoy = true;
      p.proteins = &decoy_proteins;
      writer.add(p, {{"100", 310.0, 1.0, "y", 3, 1}, {"101", 410.0, 0.5, "y", 4, 1}, {"102", 510.0, 0.25, "b", 4, 1}});
      require(!fs::exists(path), "file appears only on close");
      writer.close();
    }
    const auto lib = OpenDIA::readParquetLibrary(path);
    require(lib.compounds.size() == 2 && lib.transitions.size() == 6, "writer round trip sizes");
    require(lib.traml_ids[1].second == "DECOY_PEPTIDEK/2", "TRAML_ID round trip");
    require(lib.transitions[3].decoy && lib.transitions[3].peptide_ref == "1", "decoy flag round trip");
    require(OpenDIA::readParquetLibraryMetadata(path).at("test.key") == "1", "footer metadata");
    const auto analysis = OpenDIA::AnalysisLibrary::read(path);
    require(analysis.pairs == 1 && analysis.calibration_pairs.size() == 1, "analysis library pairs the written library");
    {
      OpenDIA::ParquetLibraryWriter abandoned((dir / "abandoned.parquet").string());
    }
    for (const auto& e : fs::directory_iterator(dir))
      require(e.path().filename().string().find(".tmp") == std::string::npos, "abandoned writer leaves no temporary file");
  }

#ifdef WITH_ONNX
  void predictionTests(const fs::path& dir)
  {
    // Every field of every fragment and precursor of a Parquet library, in library order.
    const auto dump = [](const std::string& path)
    {
      struct Dump final : OpenDIA::LibraryVisitor
      {
        std::ostringstream out;
        void reset() override { out.str(""); }
        void fragment(const OpenDIA::FragmentView& f, const OpenDIA::PrecursorView& c) override
        {
          out.precision(17);
          out << f.precursor_id << ' ' << f.transition_id << ' ' << f.fragment_type << ' ' << f.precursor_mz << ' ' << f.product_mz << ' '
              << f.library_intensity << ' ' << f.precursor_im << ' ' << int(f.fragment_charge) << ' ' << f.fragment_nr << ' ' << f.decoy << ' '
              << c.id << ' ' << c.sequence << ' ' << c.rt << ' ' << c.drift_time << ' ' << c.charge;
          for (const auto p : *c.proteins) out << ' ' << p;
          out << '\n';
        }
      } d;
      OpenDIA::visitParquetLibrary(path, d);
      return d.out.str();
    };
    fs::create_directories(dir);
    const auto fasta = writeFasta(dir);
    P::CandidateOptions o;
    o.min_length = 6;
    o.min_mz = 300.0;
    o.max_mz = 1500.0;
    auto set = P::enumerateCandidates(fasta, o);
    P::PredictionSettings settings;
    settings.predict_im = true;
    settings.instrument = "timsTOF";
    settings.threads = 2;
    P::predictCoordinates(set, settings);
    for (const auto& p : set.precursors) require(p.im > 0.3f && p.im < 2.0f, "predicted 1/K0");
    for (const auto& f : set.peptidoforms) require(std::isfinite(f.rt), "predicted RT");
    P::FragmentOptions fragments;
    const auto panel = P::calibrationPanel(set, 2);
    const auto survey = (dir / "survey.parquet").string();
    P::writeSurveyLibrary(set, panel, settings, fragments, survey, {});
    const std::size_t lead = P::surveyPanelPrecursors(survey);
    require(lead % 2 == 0 && lead <= 2 * panel.size(), "panel precursors lead the survey library");
    const auto survey_lib = OpenDIA::readParquetLibrary(survey);
    std::map<std::string, std::size_t> per_precursor;
    for (const auto& t : survey_lib.transitions) ++per_precursor[t.peptide_ref];
    // The survey library has the top SEARCH_FRAGMENTS (searched by the survey); the side file has the next ones up to
    // the final library's count, so the final library predicts nothing again.
    require(P::surveyFragments(fragments) == fragments.count && fragments.count > P::SEARCH_FRAGMENTS, "survey fragments");
    for (const auto& [id, count] : per_precursor) require(count <= P::SEARCH_FRAGMENTS, "at most SEARCH_FRAGMENTS survey fragments");
    std::map<std::uint64_t, std::size_t> extra_of;
    OpenDIA::visitFragmentStore(P::surveyExtraPath(survey), [&](const OpenDIA::StoredFragment& f)
    {
      ++extra_of[f.precursor];
      require(f.type == 'b' || f.type == 'y', "stored fragment type");
    });
    require(!extra_of.empty(), "the side file has fragments");
    for (const auto& [precursor, n] : extra_of)
    {
      require(per_precursor.at(std::to_string(precursor)) == P::SEARCH_FRAGMENTS, "side file only past a full survey precursor");
      require(n <= fragments.count - P::SEARCH_FRAGMENTS, "side file at most count - SEARCH_FRAGMENTS");
    }

    const auto library = (dir / "final.parquet").string(), search = (dir / "final.search.parquet").string();
    const auto stats = P::writeFinalLibrary(survey, [](std::size_t k) { return k % 2 == 0; }, settings, fragments, library, search, {});
    require(stats.pairs_out > 0 && stats.pairs_out <= stats.pairs_in, "final library pairs");
    const auto final_lib = OpenDIA::readParquetLibrary(library);
    const auto search_lib = OpenDIA::readParquetLibrary(search);
    require(final_lib.compounds.size() == 2 * stats.pairs_out && search_lib.compounds.size() == final_lib.compounds.size(), "same precursors");
    // Kept panel pairs lead the final library, and its footer counts them.
    std::set<std::string> survey_panel;
    for (std::size_t i = 0; i < lead; ++i) survey_panel.insert(survey_lib.compounds[i].id);
    std::size_t kept_panel = 0;
    for (const auto& id : survey_panel) kept_panel += std::stoull(id) / 2 % 2 == 0;
    require(kept_panel > 0, "the test keeps a panel pair");
    require(P::surveyPanelPrecursors(library) == kept_panel && P::surveyPanelPrecursors(search) == kept_panel &&
            stats.panel_pairs * 2 == kept_panel, "final panel count");
    for (std::size_t i = 0; i < final_lib.compounds.size(); ++i)
      require((i < kept_panel) == (survey_panel.count(final_lib.compounds[i].id) == 1), "kept panel pairs lead the final library");
    std::map<std::string, std::size_t> fragments_of;
    for (const auto& t : final_lib.transitions)
    {
      ++fragments_of[t.peptide_ref];
      require(std::stoull(t.peptide_ref) / 2 % 2 == 0, "only kept pairs");
      require(t.fragment_nr >= 3 && t.product_mz >= fragments.min_mz && t.product_mz <= fragments.max_mz, "fragment rules");
    }
    for (const auto& [id, count] : fragments_of) require(count >= 3 && count <= 12, "3 to 12 fragments");
    const auto analysis = OpenDIA::AnalysisLibrary::read(search, library);
    require(analysis.pairs == stats.pairs_out && analysis.calibration_pairs.size() == stats.pairs_out, "analysis pairs");

    // K = 0 without a survey library: the same final and search libraries as the survey route keeping every pair.
    const auto via_survey = (dir / "all.parquet").string(), via_survey_search = (dir / "all.search.parquet").string();
    const auto direct = (dir / "direct.parquet").string(), direct_search = (dir / "direct.search.parquet").string();
    const auto all = P::writeFinalLibrary(survey, [](std::size_t) { return true; }, settings, fragments, via_survey, via_survey_search, {});
    const auto none = P::writeFinalLibrary(set, panel, settings, fragments, direct, direct_search, {});
    require(all.pairs_out == none.pairs_out && all.panel_pairs == none.panel_pairs && all.fragments == none.fragments, "direct route stats");
    require(dump(via_survey) == dump(direct) && dump(via_survey_search) == dump(direct_search), "direct route libraries");
    require(P::surveyPanelPrecursors(direct) == P::surveyPanelPrecursors(via_survey), "direct route panel footer");
  }
#endif

  /// The survey's run order: a permutation that depends only on the file names.
  void fragmentStoreTests(const fs::path& dir)
  {
    const auto path = (dir / "store.parquet").string();
    const std::size_t n = (std::size_t(1) << 20) + 3;  // one full row group (flush at ROW_GROUP rows) and a partial one
    const auto at = [](std::size_t i)
    {
      return OpenDIA::StoredFragment{i / 6, 100.0 + 0.001 * double(i), double(i % 97), i % 2 ? 'b' : 'y',
                                     static_cast<std::int16_t>(3 + i % 20), static_cast<std::int8_t>(1 + i % 2)};
    };
    {
      OpenDIA::FragmentStoreWriter w(path);
      for (std::size_t i = 0; i < n; ++i) w.add(at(i));
      require(w.fragments() == n, "fragment store count");
      w.close();
    }
    std::size_t i = 0;
    OpenDIA::visitFragmentStore(path, [&](const OpenDIA::StoredFragment& f)
    {
      const auto e = at(i++);
      require(f.precursor == e.precursor && f.product_mz == e.product_mz && f.intensity == e.intensity && f.type == e.type &&
              f.ordinal == e.ordinal && f.charge == e.charge, "fragment store row");
    });
    require(i == n, "fragment store rows across row groups");
    {
      OpenDIA::FragmentStoreWriter w((dir / "empty_store.parquet").string());
      w.close();
    }
    std::size_t rows = 0;
    OpenDIA::visitFragmentStore((dir / "empty_store.parquet").string(), [&](const OpenDIA::StoredFragment&) { ++rows; });
    require(rows == 0, "an empty store keeps its schema");
    {
      OpenDIA::FragmentStoreWriter w((dir / "abandoned_store.parquet").string());
      w.add(at(0));
    }
    require(!fs::exists(dir / "abandoned_store.parquet"), "an abandoned store leaves no file");
  }

  void surveyRunsTests()
  {
    const std::vector<std::string> runs{"/a/x1.d", "/a/x2.d", "/b/x3.raw", "/b/x4.raw", "/c/x5.mzML"};
    const auto order = OpenDIA::surveyOrder(runs);
    std::vector<std::size_t> called, failed;
    const auto survey = [&](const std::set<std::size_t>& bad, std::size_t wanted)
    {
      called.clear();
      failed.clear();
      return OpenDIA::surveyRuns(runs, wanted, [&](std::size_t r)
      {
        called.push_back(r);
        if (bad.count(r)) throw OpenDIA::RunDataError("no anchors in run " + std::to_string(r));
      },
      [&](std::size_t r, const OpenDIA::RunDataError&) { failed.push_back(r); });
    };
    require(survey({}, 2) == 2 && called == std::vector<std::size_t>(order.begin(), order.begin() + 2), "takes exactly the wanted runs in survey order");
    require(survey({}, 0) == 5 && called == order, "0 takes every run");
    require(survey({}, 9) == 5 && called == order, "more wanted than runs takes every run");
    // A failed run is replaced by the next one in survey order.
    require(survey({order[1]}, 2) == 2 && called == std::vector<std::size_t>(order.begin(), order.begin() + 3) &&
            failed == std::vector<std::size_t>{order[1]}, "a RunDataError run is replaced by the next");
    // Not enough good runs: every run is tried, the good ones count.
    require(survey({order[0], order[2], order[3], order[4]}, 2) == 1 && called == order, "too few good runs");
    bool thrown = false;
    try
    {
      survey({0, 1, 2, 3, 4}, 2);
    }
    catch (const OpenDIA::RunDataError& error)
    {
      // The error of the last run in survey order, not of the first.
      thrown = std::string(error.what()) == "no anchors in run " + std::to_string(order.back());
    }
    require(thrown && failed == order, "no surveyable run rethrows the last error");
    thrown = false;
    try
    {
      OpenDIA::surveyRuns(runs, 2, [](std::size_t) { throw std::logic_error("bug"); }, [](std::size_t, const OpenDIA::RunDataError&) {});
    }
    catch (const std::logic_error&)
    {
      thrown = true;
    }
    require(thrown, "other errors stop the survey");
  }

  void surveyOrderTests()
  {
    const std::vector<std::string> runs{"/a/x1.d", "/a/x2.d", "/b/x3.raw", "/b/x4.raw", "/c/x5.mzML"};
    const auto order = OpenDIA::surveyOrder(runs);
    std::vector<std::size_t> sorted = order;
    std::sort(sorted.begin(), sorted.end());
    require(sorted == std::vector<std::size_t>({0, 1, 2, 3, 4}), "survey order is a permutation");
    // Other directories and another input order: the same file names in the same survey order.
    const std::vector<std::string> moved{"/z/x5.mzML", "/z/x4.raw", "/z/x3.raw", "/z/x2.d", "/z/x1.d"};
    const auto moved_order = OpenDIA::surveyOrder(moved);
    for (std::size_t i = 0; i < order.size(); ++i)
      require(std::filesystem::path(runs[order[i]]).filename() == std::filesystem::path(moved[moved_order[i]]).filename(),
              "survey order depends on the file names only");
    require(OpenDIA::surveyOrder({}).empty(), "no runs, no order");
    // A trailing separator does not change the name: directory runs keep their file-name order.
    require(OpenDIA::surveyOrder({"/a/x1.d/", "/a/x2.d/"}) == OpenDIA::surveyOrder({"/a/x1.d", "/a/x2.d"}) &&
            OpenDIA::surveyOrder({"/a/x2.d/", "/a/x1.d/"}) == OpenDIA::surveyOrder({"/a/x2.d", "/a/x1.d"}),
            "a trailing separator changes the survey order");
  }

  /// A library of precursors with the IDs @p ids and @p own fragments each (m/z 100 * precursor + fragment, transition
  /// IDs from 0 on), with the annotation "own" if @p annotated.
  OpenDIA::AnalysisLibrary extraFragmentsLibrary(const std::vector<std::string>& ids, const std::vector<std::size_t>& own, bool annotated)
  {
    OpenDIA::AnalysisLibrary lib;
    if (annotated) lib.annotation_names = {"own"};
    lib.fragment_offset.push_back(0);
    for (std::uint32_t i = 0; i < ids.size(); ++i)
    {
      OpenDIA::AnalysisLibrary::Precursor p;
      p.id = lib.index.emplace(ids[i] + "#" + std::to_string(i), i).first->first;  // the index owns the IDs
      p.id = p.id.substr(0, ids[i].size());
      lib.precursors.push_back(p);
      for (std::size_t f = 0; f < own[i]; ++f)
      {
        lib.fragments.push_back({100.0 * i + double(f), 1.0 + double(f), static_cast<std::int64_t>(lib.fragments.size())});
        if (annotated) lib.fragment_annotation.push_back(0);
      }
      lib.fragment_offset.push_back(lib.fragments.size());
    }
    return lib;
  }

  void addSurveyExtraFragmentsTests(const fs::path& dir)
  {
    using OpenDIA::StoredFragment;
    const std::int64_t first_transition = std::int64_t(1) << 50;
    // Side-file rows of a precursor are not together and not in library order. Precursor 5 and 1000 are not in the
    // library. Two library precursors have the ID 2: the later one gets the fragments.
    const std::vector<StoredFragment> rows = {
      {3, 301.0, 9.0, 'y', 7, 1}, {0, 1.0, 8.0, 'b', 3, 1},  {5, 501.0, 7.0, 'y', 4, 1}, {3, 302.0, 6.0, 'b', 3, 1},
      {2, 201.0, 5.0, 'y', 7, 1}, {1000, 9.0, 4.0, 'y', 3, 1}, {0, 2.0, 3.0, 'y', 7, 1},  {3, 303.0, 2.0, 'y', 9, 2}};
    const std::vector<std::string> ids = {"3", "2", "0", "7", "2"};  // precursor 7 has no side-file fragment
    const std::vector<std::size_t> own = {2, 1, 0, 3, 0};
    const auto survey = (dir / "extra_survey.parquet").string();
    {
      OpenDIA::FragmentStoreWriter w(P::surveyExtraPath(survey));
      for (const auto& r : rows) w.add(r);
      w.close();
    }
    for (const bool annotated : {true, false})
    {
      auto lib = extraFragmentsLibrary(ids, own, annotated);
      const auto before = extraFragmentsLibrary(ids, own, annotated);
      OpenDIA::addSurveyExtraFragments(lib, survey);
      // Independent oracle: the fragments of each precursor from the rows, one precursor at a time.
      std::map<std::uint64_t, std::uint32_t> last_of;
      for (std::uint32_t i = 0; i < ids.size(); ++i) last_of[std::stoull(ids[i])] = i;
      std::vector<std::string> names = before.annotation_names;
      std::vector<std::int64_t> transition(rows.size(), -1);
      std::vector<std::uint32_t> name_of(rows.size(), UINT32_MAX);
      std::int64_t next = first_transition;
      for (std::size_t r = 0; r < rows.size(); ++r)
      {
        if (!last_of.count(rows[r].precursor)) continue;
        transition[r] = next++;
        const auto name = OpenDIA::fragmentAnnotation(std::string_view(&rows[r].type, 1), rows[r].ordinal, rows[r].charge);
        const auto at = std::find(names.begin(), names.end(), name);
        name_of[r] = static_cast<std::uint32_t>(at - names.begin());
        if (at == names.end()) names.push_back(name);
      }
      require(lib.annotation_names == names && names.size() == before.annotation_names.size() + 3, "added annotation names in file order, each once");
      require(lib.fragment_offset.size() == ids.size() + 1 && lib.fragment_offset[0] == 0, "offsets of every precursor");
      require(lib.fragment_annotation.size() == lib.fragments.size(), "annotations parallel to the fragments");
      std::size_t at = 0;
      for (std::uint32_t i = 0; i < ids.size(); ++i)
      {
        for (std::size_t f = before.fragment_offset[i]; f < before.fragment_offset[i + 1]; ++f, ++at)
        {
          require(at < lib.fragments.size() && lib.fragments[at].product_mz == before.fragments[f].product_mz &&
                  lib.fragments[at].library_intensity == before.fragments[f].library_intensity &&
                  lib.fragments[at].transition == before.fragments[f].transition, "own fragments first, unchanged");
          require(lib.fragment_annotation[at] == (annotated ? 0u : UINT32_MAX), "own annotations kept, UINT32_MAX without");
        }
        for (std::size_t r = 0; r < rows.size(); ++r)
        {
          if (!last_of.count(rows[r].precursor) || last_of[rows[r].precursor] != i) continue;
          require(at < lib.fragments.size() && lib.fragments[at].product_mz == rows[r].product_mz &&
                  lib.fragments[at].library_intensity == rows[r].intensity && lib.fragments[at].transition == transition[r],
                  "side-file fragments after the own ones, in file order, transition IDs from 2^50 in file order");
          require(lib.fragment_annotation[at] == name_of[r], "side-file fragment annotation");
          ++at;
        }
        require(lib.fragment_offset[i + 1] == at, "offset after each precursor");
      }
      require(at == lib.fragments.size() && at == before.fragments.size() + 6, "every fragment of a library precursor, no other");
      require(lib.fragments.capacity() == lib.fragments.size(), "fragments in one allocation of the final size");
    }
    // No side-file fragment at all, and a library without precursors.
    {
      OpenDIA::FragmentStoreWriter w(P::surveyExtraPath((dir / "extra_none.parquet").string()));
      w.close();
    }
    auto lib = extraFragmentsLibrary(ids, own, true);
    OpenDIA::addSurveyExtraFragments(lib, (dir / "extra_none.parquet").string());
    const auto same = extraFragmentsLibrary(ids, own, true);
    require(lib.fragment_offset == same.fragment_offset && lib.fragment_annotation == same.fragment_annotation &&
            lib.annotation_names == same.annotation_names && lib.fragments.size() == same.fragments.size(), "an empty side file changes nothing");
    OpenDIA::AnalysisLibrary empty;
    empty.fragment_offset = {0};
    OpenDIA::addSurveyExtraFragments(empty, survey);
    require(empty.fragments.empty() && empty.fragment_offset == std::vector<std::uint64_t>{0}, "a library without precursors");
    // A precursor ID that is no precursor number.
    bool thrown = false;
    auto large = extraFragmentsLibrary({"4294967295"}, {1}, true);
    try { OpenDIA::addSurveyExtraFragments(large, survey); }
    catch (const Exception::InvalidValue&) { thrown = true; }
    require(thrown && large.fragments.size() == 1, "a precursor ID of 2^32 - 1 or more is refused, the library unchanged");
  }
}

int main(int argc, char** argv)
{
  try
  {
    require(argc >= 2, "usage: FastaLibrary_test SCRATCH");
    // Only a child of argv[1] that is unique to this run is written and removed.
    const fs::path dir = fs::path(argv[1]) / ("OpenDIAFastaLibrary_test." + std::to_string(SysInfo::getProcessId()) + "." +
                                              std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    fs::create_directories(dir);
    decoyRuleTests();
    ladderTests();
    fragmentRuleTests();
    candidateTests(dir);
    panelAndSelectionTests();
    surveyOrderTests();
    surveyRunsTests();
    fragmentStoreTests(dir);
    addSurveyExtraFragmentsTests(dir);
    writerTests(dir);
#ifdef WITH_ONNX
    predictionTests(dir / "prediction");
#endif
    fs::remove_all(dir);
    std::cout << "FASTA library tests passed\n";
    return 0;
  }
  catch (const std::exception& error)
  {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
