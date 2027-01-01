// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------
#include <library/preparation/FastaLibrary.h>
#include <library/preparation/PredictionStore.h>
#include <common/ParallelError.h>

#include <library/Library.h>
#include <library/preparation/DecoySequences.h>

#include <OpenMS/CHEMISTRY/ModifiedPeptideGenerator.h>
#include <OpenMS/CHEMISTRY/ProteaseDigestion.h>
#include <OpenMS/CHEMISTRY/Residue.h>
#include <OpenMS/CHEMISTRY/ResidueModification.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/FORMAT/FASTAFile.h>
#include <OpenMS/SYSTEM/File.h>
#include <OpenMS/config.h>
#include <OpenMS/openms_data_path.h>

#ifdef WITH_ONNX
#include <OpenMS/IONMOBILITY/IMTypes.h>
#include <OpenMS/ML/PEPTDEEP/PeptDeepCCSInference.h>
#include <OpenMS/ML/PEPTDEEP/PeptDeepMS2Inference.h>
#include <OpenMS/ML/PEPTDEEP/PeptDeepRTInference.h>
#include <OpenMS/ML/PEPTDEEP/PeptDeepUtils.h>
#endif

#include <algorithm>
#include <array>
#include <charconv>
#include <chrono>
#include <cmath>
#include <exception>
#include <future>
#include <map>
#include <mutex>
#include <numeric>
#include <optional>
#include <unordered_map>
#include <unordered_set>

namespace OpenMS::OpenDIA::Preparation
{
  namespace
  {
    using Log = std::function<void(const std::string&)>;

    void say(const Log& log, const std::string& line)
    {
      if (log) log(line);
    }

#ifdef WITH_ONNX
    /// The store namespace of the model at @p model; none (not read) without a store.
    PredStore::Namespace storeNamespace(const PredictionSettings& settings, const std::string& model)
    {
      return settings.store.empty() ? PredStore::Namespace{} : PredStore::namespaceOf(model);
    }

    /// A prediction store log line: statistics with the prefix "FASTA ", warnings unchanged (shown by default).
    void sayStore(const Log& log, const std::string& line)
    {
      say(log, line.rfind("WARNING:", 0) == 0 ? line : "FASTA " + line);
    }
#endif

    double since(std::chrono::steady_clock::time_point t)
    {
      return std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count();
    }

    /// body(i) for i in [0, n) on @p threads OpenMP threads; the first exception is rethrown after the loop.
    template <typename Body>
    void parallelFor(std::size_t n, int threads, const Body& body)
    {
      ParallelError failure;
#pragma omp parallel for schedule(dynamic, 256) num_threads(std::max(1, threads)) if (n > 1024 && threads > 1)
      for (std::ptrdiff_t i = 0; i < static_cast<std::ptrdiff_t>(n); ++i)
      {
        try
        {
          body(static_cast<std::size_t>(i));
        }
        catch (...)
        {
          failure.capture();
        }
      }
      failure.rethrow();
    }

    [[noreturn]] void invalid(const std::string& message, const std::string& value)
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, message, value);
    }

    [[noreturn]] void needsOnnx()
    {
      throw Exception::Precondition(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                    "A FASTA library needs an OpenMS build configured with WITH_ONNX=ON (PeptDeep).");
    }

    bool standardResidues(std::string_view s)
    {
      return std::all_of(s.begin(), s.end(), [](char c) { return std::string_view("ACDEFGHIKLMNPQRSTVWY").find(c) != std::string_view::npos; });
    }

    /// "sp|P12345|NAME_HUMAN" -> "P12345"; any other identifier as is.
    std::string accession(const std::string& identifier)
    {
      const auto a = identifier.find('|');
      if (a == std::string::npos) return identifier;
      const auto b = identifier.find('|', a + 1);
      const std::string db = identifier.substr(0, a);
      if (b == std::string::npos || (db != "sp" && db != "tr")) return identifier;
      return identifier.substr(a + 1, b - a - 1);
    }

    ModifiedPeptideGenerator::MapToResidueType modifications(const std::vector<std::string>& names)
    {
      StringList list(names.begin(), names.end());
      const auto map = ModifiedPeptideGenerator::getModifications(list);
      for (const auto& [mod, residue] : map.val)
      {
        if (mod->getTermSpecificity() != ResidueModification::ANYWHERE || residue == nullptr)
          invalid("Terminal modifications are not supported (their peptides get no pseudo-reversed decoy)", mod->getFullId());
        if (mod->getUniModRecordId() <= 0 || mod->getDiffFormula().isEmpty())
          invalid("Modifications need a UniMod ID and a formula (PeptDeep encodes them by composition)", mod->getFullId());
      }
      return map;
    }

    std::vector<Modification> residueModifications(const AASequence& peptide)
    {
      std::vector<Modification> mods;
      for (Size i = 0; i < peptide.size(); ++i)
      {
        if (peptide[i].isModified()) mods.push_back({static_cast<int>(i), peptide[i].getModification()->getUniModRecordId()});
      }
      return mods;
    }

    constexpr const char* PANEL_KEY = "opendia.fasta.panel_precursors";
    constexpr std::size_t PANEL_FRAGMENTS = 6;
    constexpr std::size_t PANEL_MIN_FRAGMENTS = 5;  ///< CalibrationOptions::strict_min_fragments.
    constexpr std::size_t PANEL_MIN_PAIRS = 50;  ///< The calibration's minimum panel size.

    /// Tiers of unmodified pairs without missed cleavages:
    ///   1. charge 2, length 7-20 (preferred)
    ///   2. other charges, length 7-20 (the full panel when tier 1 is empty: then tier 2 is empty)
    ///   3. other lengths (fill only a panel below PANEL_MIN_PAIRS)
    std::array<std::vector<std::uint32_t>, 3> panelTiers(const CandidateSet& candidates)
    {
      std::array<std::vector<std::uint32_t>, 3> tiers;
      for (std::uint32_t k = 0; k < candidates.pairs(); ++k)
      {
        const auto& p = candidates.precursors[2 * k];
        const auto& f = candidates.peptidoforms[p.peptidoform];
        if (f.variable_mods != 0 || f.missed_cleavages != 0) continue;
        const bool length_ok = f.length >= 7 && f.length <= 20;
        tiers[length_ok && p.charge == 2 ? 0 : length_ok ? 1 : 2].push_back(k);
      }
      if (tiers[0].empty()) tiers[0].swap(tiers[1]);
      return tiers;
    }

    /// Pair order by target RT (ties: pair index).
    auto byTargetRT(const CandidateSet& candidates)
    {
      return [&candidates](std::uint32_t a, std::uint32_t b)
      {
        const float ra = candidates.peptidoforms[candidates.precursors[2 * a].peptidoform].rt;
        const float rb = candidates.peptidoforms[candidates.precursors[2 * b].peptidoform].rt;
        return ra != rb ? ra < rb : a < b;
      };
    }

#ifdef WITH_ONNX
    /// The MS2 model with its prediction store session (new predictions are written when it ends).
    struct MS2Source
    {
      MS2Source(const PredictionSettings& settings, const Log& log) :
        model(modelPath(settings, "peptdeep_ms2_dynamic.onnx"), settings.threads),
        store(settings.store, storeNamespace(settings, modelPath(settings, "peptdeep_ms2_dynamic.onnx")), std::max(1, settings.threads),
              [log](const std::string& l) { sayStore(log, l); })
      {
      }
      PeptDeepMS2Inference model;
      PredStore::MS2Store store;
    };

    /// PeptDeep MS2 for a batch of (sequence, charge), with one setting, through the prediction store (values in its
    /// 16-bit code also when predicted here, so a library does not depend on what the store held).
    std::vector<std::vector<float>> predictMS2(MS2Source& source, const std::vector<std::string>& sequences,
                                               const std::vector<int>& charges, const PredictionSettings& settings)
    {
      std::vector<std::string> peptides(sequences.size());
      parallelFor(sequences.size(), settings.threads, [&](std::size_t i) { peptides[i] = AASequence::fromString(sequences[i]).toString(); });
      const std::int64_t instrument = ML::instrumentIndex(settings.instrument);
      auto out = source.store.fetch(sequences.size(),
        [&](std::size_t i) { return PredStore::key(peptides[i], charges[i], settings.nce, instrument); },
        [&](const std::vector<std::size_t>& idx)
        {
          std::vector<std::string> p;
          std::vector<float> z;
          for (const auto i : idx) p.push_back(peptides[i]), z.push_back(static_cast<float>(charges[i]));
          return source.model.predictMS2(p, z, std::vector<float>(idx.size(), settings.nce), std::vector<std::int64_t>(idx.size(), instrument));
        });
      if (out.size() != sequences.size()) invalid("PeptDeep returned an unexpected number of MS2 predictions", std::to_string(out.size()));
      return out;
    }
#endif
  }

  std::string CandidateSet::tramlId(std::size_t precursor) const
  {
    const auto& p = precursors[precursor];
    const auto& target = precursors[precursor & ~std::size_t{1}];
    std::string id = peptidoforms[target.peptidoform].sequence + "/" + std::to_string(p.charge);
    return (precursor & 1) ? "DECOY_" + id : id;
  }

  int missedCleavages(const std::string& enzyme, const std::string& unmodified)
  {
    ProteaseDigestion digestion;
    digestion.setEnzyme(enzyme);
    digestion.setMissedCleavages(0);
    std::vector<std::pair<Size, Size>> out;
    digestion.digestUnmodified(unmodified, out, 1, 0);
    return out.empty() ? 0 : static_cast<int>(out.size()) - 1;
  }

  CandidateSet enumerateCandidates(const std::string& fasta, const CandidateOptions& options, const Log& log)
  {
    const auto start = std::chrono::steady_clock::now();
    if (options.min_length < 2 || options.max_length < options.min_length || options.max_length > 60)
      invalid("Peptide lengths must satisfy 2 <= min <= max <= 60", std::to_string(options.min_length) + "-" + std::to_string(options.max_length));
    if (options.min_charge < 1 || options.max_charge < options.min_charge || options.max_charge > 10)
      invalid("Precursor charges must satisfy 1 <= min <= max <= 10", std::to_string(options.min_charge) + "-" + std::to_string(options.max_charge));
    {
      // The longest peptide has b and y ions of ordinal 3 to length - 1, at up to min(2, charge - 1) fragment charges.
      // A calibration panel member needs PANEL_MIN_FRAGMENTS of them.
      const std::size_t ordinals = static_cast<std::size_t>(std::max(0, options.max_length - 3));
      const std::size_t fragment_charges = static_cast<std::size_t>(std::clamp(options.max_charge - 1, 1, 2));
      if (2 * ordinals * fragment_charges < PANEL_MIN_FRAGMENTS)
        invalid("The maximum peptide length gives no calibration panel (5 b/y fragments of ordinal >= 3 per precursor). Increase it.",
                std::to_string(options.max_length));
    }
    const auto fixed = modifications(options.fixed_mods);
    const auto variable = modifications(options.variable_mods);

    CandidateSet set;
    // Distinct peptides in order of first appearance, with the proteins they occur in.
    std::vector<std::string> peptides;
    std::vector<std::vector<std::uint32_t>> peptide_proteins;
    std::vector<std::string> proteins;
    {
      ProteaseDigestion digestion;
      digestion.setEnzyme(options.enzyme);
      digestion.setMissedCleavages(static_cast<Size>(options.missed_cleavages));
      std::unordered_map<std::string, std::uint32_t> index;
      std::unordered_set<std::string> skipped;
      FASTAFile file;
      file.readStart(fasta);
      FASTAFile::FASTAEntry entry;
      std::vector<std::string_view> products;
      while (file.readNext(entry))
      {
        const auto protein = static_cast<std::uint32_t>(proteins.size());
        proteins.push_back(accession(entry.identifier));
        // Protein lists are joined with ';' (Workflow, Quantification): an accession with ';' would split into several proteins.
        if (proteins.back().find(';') != std::string::npos)
          invalid("FASTA protein accessions must not contain ';'", proteins.back());
        products.clear();
        digestion.digestUnmodified(entry.sequence, products, static_cast<Size>(options.min_length), static_cast<Size>(options.max_length));
        for (const auto product : products)
        {
          if (!standardResidues(product))
          {
            skipped.emplace(product);
            continue;
          }
          auto [it, inserted] = index.try_emplace(std::string(product), static_cast<std::uint32_t>(peptides.size()));
          if (inserted)
          {
            peptides.emplace_back(product);
            peptide_proteins.emplace_back();
          }
          auto& list = peptide_proteins[it->second];
          if (list.empty() || list.back() != protein) list.push_back(protein);
        }
      }
      set.proteins_read = proteins.size();
      set.skipped_residues = skipped.size();
    }
    say(log, "FASTA: proteins=" + std::to_string(proteins.size()) + " peptides=" + std::to_string(peptides.size()) +
             " skipped_nonstandard=" + std::to_string(set.skipped_residues) + " seconds=" + std::to_string(since(start)));

    // Target peptidoforms (all of them first, so a decoy colliding with any target is detected).
    struct Target
    {
      std::uint32_t peptide;
      std::string sequence;
      std::vector<Modification> mods;
      std::uint8_t variable;
    };
    std::vector<Target> targets;
    std::unordered_set<std::string> target_sequences;
    for (std::uint32_t i = 0; i < peptides.size(); ++i)
    {
      AASequence base = AASequence::fromString(peptides[i]);
      ModifiedPeptideGenerator::applyFixedModifications(fixed, base);
      const auto fixed_count = residueModifications(base).size();
      std::vector<AASequence> forms;
      ModifiedPeptideGenerator::applyVariableModifications(variable, base, static_cast<Size>(options.max_variable_mods), forms, true);
      for (const auto& form : forms)
      {
        Target t{i, {}, residueModifications(form), 0};
        t.variable = static_cast<std::uint8_t>(t.mods.size() - fixed_count);
        t.sequence = uniModSequence(peptides[i], t.mods);
        if (target_sequences.insert(t.sequence).second) targets.push_back(std::move(t));
      }
    }

    // Protein sets (targets and DECOY_ sets), deduplicated.
    std::map<std::vector<std::uint32_t>, std::uint32_t> target_set, decoy_set;
    const auto protein_set = [&](const std::vector<std::uint32_t>& members, bool decoy)
    {
      auto& sets = decoy ? decoy_set : target_set;
      auto [it, inserted] = sets.try_emplace(members, static_cast<std::uint32_t>(set.protein_sets.size()));
      if (inserted)
      {
        std::vector<std::string> names;
        for (const auto m : members) names.push_back(decoy ? "DECOY_" + proteins[m] : proteins[m]);
        set.protein_sets.push_back(std::move(names));
      }
      return it->second;
    };

    ProteaseDigestion cleavage;
    cleavage.setEnzyme(options.enzyme);
    cleavage.setMissedCleavages(0);
    std::unordered_set<std::string> decoy_sequences;
    std::vector<bool> peptide_used(peptides.size(), false);
    std::vector<std::pair<Size, Size>> sites;
    for (auto& t : targets)
    {
      std::string reversed = peptides[t.peptide];
      std::vector<Modification> mods = t.mods;
      if (!pseudoReverse(reversed, mods))
      {
        ++set.dropped_no_decoy;
        continue;
      }
      std::string decoy = uniModSequence(reversed, mods);
      const AASequence target_peptide = AASequence::fromString(t.sequence);
      const IonLadder ladder(target_peptide);
      // A target without a precursor in the m/z range contributes no pair: it must not reserve its decoy sequence.
      bool admissible = false;
      for (int z = options.min_charge; z <= options.max_charge && !admissible; ++z)
      {
        const double mz = ladder.precursor(z);
        admissible = mz >= options.min_mz && mz <= options.max_mz;
      }
      if (!admissible) continue;
      if (target_sequences.count(decoy) || !decoy_sequences.insert(decoy).second)
      {
        ++set.dropped_collision;
        continue;
      }
      sites.clear();
      cleavage.digestUnmodified(peptides[t.peptide], sites, 1, 0);
      Peptidoform tp, dp;
      tp.sequence = std::move(t.sequence);
      tp.proteins = protein_set(peptide_proteins[t.peptide], false);
      tp.missed_cleavages = static_cast<std::uint8_t>(sites.empty() ? 0 : sites.size() - 1);
      tp.variable_mods = t.variable;
      tp.length = static_cast<std::uint8_t>(peptides[t.peptide].size());
      dp = tp;
      dp.sequence = std::move(decoy);
      dp.proteins = protein_set(peptide_proteins[t.peptide], true);
      dp.decoy = true;
      const IonLadder decoy_ladder(AASequence::fromString(dp.sequence));
      const auto tpi = static_cast<std::uint32_t>(set.peptidoforms.size());
      set.peptidoforms.push_back(std::move(tp));
      set.peptidoforms.push_back(std::move(dp));
      peptide_used[t.peptide] = true;
      for (int z = options.min_charge; z <= options.max_charge; ++z)
      {
        const double mz = ladder.precursor(z);
        if (mz < options.min_mz || mz > options.max_mz) continue;
        set.precursors.push_back({tpi, mz, -1.0f, static_cast<std::int8_t>(z)});
        set.precursors.push_back({tpi + 1, decoy_ladder.precursor(z), -1.0f, static_cast<std::int8_t>(z)});
      }
    }
    set.target_peptides = static_cast<std::size_t>(std::count(peptide_used.begin(), peptide_used.end(), true));
    say(log, "FASTA candidates: target_peptidoforms=" + std::to_string(targets.size()) + " pairs=" + std::to_string(set.pairs()) +
             " target_peptides=" + std::to_string(set.target_peptides) + " dropped_no_decoy=" + std::to_string(set.dropped_no_decoy) +
             " dropped_collision=" + std::to_string(set.dropped_collision) + " seconds=" + std::to_string(since(start)));
    return set;
  }

  IonLadder::IonLadder(const AASequence& peptide) : cumulative_(peptide.size() + 1, 0.0)
  {
    if (peptide.hasNTerminalModification() || peptide.hasCTerminalModification())
      invalid("Terminal modifications are not supported", peptide.toString());
    for (Size i = 0; i < peptide.size(); ++i) cumulative_[i + 1] = cumulative_[i] + peptide[i].getMonoWeight(Residue::Internal);
  }

  double IonLadder::ion(char type, std::size_t ordinal, int charge) const
  {
    static const double b_adj = Residue::getInternalToBIon().getMonoWeight();
    static const double y_adj = Residue::getInternalToYIon().getMonoWeight();
    const std::size_t n = size();
    const double mass = type == 'b' ? cumulative_[ordinal] + b_adj : cumulative_[n] - cumulative_[n - ordinal] + y_adj;
    return (mass + Constants::PROTON_MASS_U * charge) / charge;
  }

  double IonLadder::precursor(int charge) const
  {
    static const double full = Residue::getInternalToFull().getMonoWeight();
    return (cumulative_.back() + full + Constants::PROTON_MASS_U * charge) / charge;
  }

  std::vector<FragmentIon> predictedFragments(const IonLadder& ladder, int precursor_charge, const std::vector<float>& ms2,
                                              double min_mz, double max_mz, std::size_t count)
  {
    const std::size_t n = ladder.size();
    constexpr std::size_t channels = 8;
    if (n < 2 || ms2.size() != (n - 1) * channels) invalid("Unexpected PeptDeep MS2 output size", std::to_string(ms2.size()));
    const int max_charge = std::max(1, std::min(2, precursor_charge - 1));
    std::vector<FragmentIon> ions;
    for (std::size_t row = 0; row + 1 < n; ++row)
    {
      const std::size_t b = row + 1, y = n - 1 - row;
      const std::pair<char, std::size_t> kinds[4] = {{'b', b}, {'b', b}, {'y', y}, {'y', y}};
      for (std::size_t c = 0; c < 4; ++c)
      {
        const int z = static_cast<int>(c % 2) + 1;
        const auto [type, ordinal] = kinds[c];
        const float intensity = ms2[row * channels + c];
        if (ordinal < 3 || z > max_charge || !(intensity > 0.0f)) continue;
        const double mz = ladder.ion(type, ordinal, z);
        if (mz < min_mz || mz > max_mz) continue;
        ions.push_back({mz, intensity, static_cast<std::int16_t>(ordinal), static_cast<std::int8_t>(z), type});
      }
    }
    std::sort(ions.begin(), ions.end(), [](const FragmentIon& a, const FragmentIon& b)
    {
      return a.intensity != b.intensity ? a.intensity > b.intensity : a.mz < b.mz;
    });
    if (ions.size() > count) ions.resize(count);
    return ions;
  }

  std::vector<std::uint32_t> calibrationPanel(const CandidateSet& candidates, std::size_t count)
  {
    auto [eligible, other_charge, other_length] = panelTiers(candidates);
    const auto by_rt = byTargetRT(candidates);
    // An even RT stride over the sorted list @p from: @p take of them, appended to @p to.
    const auto stride = [&](std::vector<std::uint32_t>& from, std::size_t take, std::vector<std::uint32_t>& to)
    {
      std::sort(from.begin(), from.end(), by_rt);
      take = std::min(take, from.size());
      for (std::size_t i = 0; i < take; ++i) to.push_back(from[i * from.size() / take]);
    };
    std::vector<std::uint32_t> panel;
    stride(eligible, count, panel);
    const std::size_t minimum = std::min(count, PANEL_MIN_PAIRS);
    if (panel.size() < minimum)
    {
      stride(other_charge, minimum - panel.size(), panel);
      if (panel.size() < minimum) stride(other_length, minimum - panel.size(), panel);
      std::sort(panel.begin(), panel.end(), by_rt);
    }
    return panel;
  }

  std::vector<std::uint32_t> acceptPanel(const CandidateSet& candidates, const std::vector<std::uint32_t>& panel,
                                         const std::function<std::vector<bool>(const std::vector<std::uint32_t>&)>& accepts)
  {
    std::vector<std::uint32_t> accepted;
    const auto test = [&](const std::vector<std::uint32_t>& batch)
    {
      if (batch.empty()) return;
      const auto ok = accepts(batch);
      if (ok.size() != batch.size()) invalid("acceptPanel: one flag per pair", std::to_string(ok.size()));
      for (std::size_t i = 0; i < batch.size(); ++i)
        if (ok[i]) accepted.push_back(batch[i]);
    };
    test(panel);
    // Supplement after the fragment check: a panel of exactly 50 pairs that loses one would fail the calibration.
    const std::size_t target = std::min(panel.size(), PANEL_MIN_PAIRS);
    if (accepted.size() >= target) return accepted;
    const std::unordered_set<std::uint32_t> used(panel.begin(), panel.end());
    const auto by_rt = byTargetRT(candidates);
    auto tiers = panelTiers(candidates);
    for (auto& tier : tiers)
    {
      std::erase_if(tier, [&](std::uint32_t k) { return used.count(k) != 0; });
      std::sort(tier.begin(), tier.end(), by_rt);
      while (accepted.size() < target && !tier.empty())
      {
        // An even RT stride over the untested pairs of the tier, as in calibrationPanel.
        const std::size_t take = std::min(target - accepted.size(), tier.size());
        std::vector<bool> taken(tier.size(), false);
        std::vector<std::uint32_t> batch;
        for (std::size_t i = 0; i < take; ++i) taken[i * tier.size() / take] = true;
        std::vector<std::uint32_t> rest;
        for (std::size_t i = 0; i < tier.size(); ++i) (taken[i] ? batch : rest).push_back(tier[i]);
        tier.swap(rest);
        test(batch);
      }
    }
    std::sort(accepted.begin(), accepted.end(), by_rt);
    return accepted;
  }

  namespace
  {
    /// The at most @p keep best of @p pairs, by index: larger statistic first, ties by smaller tie value, then smaller index.
    std::vector<std::uint32_t> keepBest(std::vector<std::uint32_t> pairs, const std::vector<double>& statistic,
                                        const std::vector<std::uint64_t>& tie, std::size_t keep)
    {
      const auto better = [&](std::uint32_t a, std::uint32_t b)
      {
        if (statistic[a] != statistic[b]) return statistic[a] > statistic[b];
        if (tie[a] != tie[b]) return tie[a] < tie[b];
        return a < b;
      };
      if (pairs.size() > keep)
      {
        std::nth_element(pairs.begin(), pairs.begin() + static_cast<std::ptrdiff_t>(keep), pairs.end(), better);
        pairs.resize(keep);
      }
      std::sort(pairs.begin(), pairs.end());
      return pairs;
    }
  }

  std::vector<std::uint32_t> selectPairs(const std::vector<double>& statistic, const std::vector<std::uint64_t>& tie, std::size_t keep)
  {
    std::vector<std::uint32_t> pairs;
    if (keep == 0)
    {
      pairs.resize(statistic.size());
      std::iota(pairs.begin(), pairs.end(), 0u);
      return pairs;
    }
    for (std::uint32_t k = 0; k < statistic.size(); ++k)
      if (statistic[k] > 0.0) pairs.push_back(k);
    return keepBest(std::move(pairs), statistic, tie, keep);
  }

  std::vector<std::uint32_t> selectPanelPairs(const std::vector<double>& statistic, const std::vector<std::uint64_t>& tie,
                                              const std::vector<bool>& eligible, std::size_t keep)
  {
    if (eligible.size() != statistic.size() || tie.size() != statistic.size())
      invalid("selectPanelPairs: one statistic, tie and eligibility per pair", std::to_string(statistic.size()));
    std::vector<std::uint32_t> pairs;
    for (std::uint32_t k = 0; k < statistic.size(); ++k)
      if (eligible[k]) pairs.push_back(k);
    return keepBest(std::move(pairs), statistic, tie, keep);
  }

  std::vector<double> pooledStatistic(const std::vector<double>& statistic, const std::vector<std::string>& sequence,
                                      const std::vector<std::vector<std::string>>& proteins, double protein_weight)
  {
    const std::size_t n = statistic.size();
    if (sequence.size() != n || proteins.size() != n) invalid("pooledStatistic: one sequence and protein list per pair", std::to_string(n));
    std::unordered_map<std::string_view, double> sibling;
    std::unordered_map<std::string_view, std::vector<double>> per_protein;
    for (std::size_t k = 0; k < n; ++k)
    {
      if (sequence[k].empty()) continue;  // pair absent from the survey library
      auto& s = sibling[sequence[k]];
      s = std::max(s, statistic[k]);
      for (const auto& p : proteins[k]) per_protein[p].push_back(statistic[k]);
    }
    std::unordered_map<std::string_view, double> evidence;
    for (auto& [p, v] : per_protein)
    {
      const std::size_t top = std::min<std::size_t>(3, v.size());
      std::partial_sort(v.begin(), v.begin() + static_cast<std::ptrdiff_t>(top), v.end(), std::greater<>());
      double sum = 0.0;
      for (std::size_t i = 0; i < top; ++i) sum += v[i];
      evidence[p] = top ? sum / static_cast<double>(top) : 0.0;
    }
    std::vector<double> out(n, 0.0);
    for (std::size_t k = 0; k < n; ++k)
    {
      if (sequence[k].empty()) continue;
      double e = 0.0;
      for (const auto& p : proteins[k]) e = std::max(e, evidence[p]);
      out[k] = sibling[sequence[k]] + protein_weight * e;
    }
    return out;
  }

  std::string modelPath(const PredictionSettings& settings, const std::string& name)
  {
    if (!settings.model_directory.empty()) return settings.model_directory + "/" + name;
    return File::find("models/" + name, {std::string(OPENMS_BINARY_PATH) + "/share/OpenMS"});
  }

  void predictCoordinates(CandidateSet& candidates, const PredictionSettings& settings, const Log& log)
  {
#ifndef WITH_ONNX
    (void)candidates;
    (void)settings;
    (void)log;
    needsOnnx();
#else
    constexpr std::size_t CHUNK = 200000;
    const int threads = std::max(1, settings.threads);
    const auto store_log = [&log](const std::string& l) { sayStore(log, l); };
    // the sequences as the encoder reads them: the prediction store keys and the model inputs
    std::vector<std::string> norm(candidates.peptidoforms.size());
    parallelFor(norm.size(), threads, [&](std::size_t i) { norm[i] = AASequence::fromString(candidates.peptidoforms[i].sequence).toString(); });
    const auto pick = [&](const std::vector<std::size_t>& idx, auto of)
    {
      std::vector<std::string> out;
      for (const auto i : idx) out.push_back(norm[of(i)]);
      return out;
    };
    auto start = std::chrono::steady_clock::now();
    {
      const std::string mp = modelPath(settings, "peptdeep_rt_dynamic.onnx");
      PeptDeepRTInference model(mp, settings.threads);
      PredStore::fetchScalar(settings.store, PredStore::RT, storeNamespace(settings, mp), candidates.peptidoforms.size(), CHUNK, threads,
        [&](std::size_t i) { return PredStore::key(norm[i]); },
        [&](const std::vector<std::size_t>& idx) { return model.predictRT(pick(idx, [](std::size_t i) { return i; })); },
        [&](std::size_t i, float v) { candidates.peptidoforms[i].rt = 100.0f * v; }, store_log);
    }
    say(log, "FASTA RT: peptidoforms=" + std::to_string(candidates.peptidoforms.size()) + " seconds=" + std::to_string(since(start)));
    if (!settings.predict_im) return;
    start = std::chrono::steady_clock::now();
    const std::string mp = modelPath(settings, "peptdeep_ccs_dynamic.onnx");
    PeptDeepCCSInference model(mp, settings.threads);
    const auto pf = [&](std::size_t i) { return candidates.precursors[i].peptidoform; };
    PredStore::fetchScalar(settings.store, PredStore::CCS, storeNamespace(settings, mp), candidates.precursors.size(), CHUNK, threads,
      [&](std::size_t i) { return PredStore::key(norm[pf(i)], candidates.precursors[i].charge); },
      [&](const std::vector<std::size_t>& idx)
      {
        std::vector<float> charges;
        for (const auto i : idx) charges.push_back(static_cast<float>(candidates.precursors[i].charge));
        return model.predictCCS(pick(idx, pf), charges);
      },
      [&](std::size_t i, float v)
      {
        auto& p = candidates.precursors[i];
        p.im = static_cast<float>(IMTypes::ccsToOneOverK0(v, p.mz, p.charge));
      }, store_log);
    say(log, "FASTA 1/K0: precursors=" + std::to_string(candidates.precursors.size()) + " seconds=" + std::to_string(since(start)));
#endif
  }

  namespace
  {
    ParquetLibraryWriter::Fragment row(std::size_t precursor, std::size_t slot, const FragmentIon& ion)
    {
      ParquetLibraryWriter::Fragment f;
      f.transition_id = std::to_string(precursor * 100 + slot);
      f.product_mz = ion.mz;
      f.intensity = ion.intensity;
      f.type = ion.type == 'b' ? "b" : "y";
      f.ordinal = ion.ordinal;
      f.charge = ion.charge;
      return f;
    }

    std::vector<ParquetLibraryWriter::Fragment> rows(std::size_t precursor, const std::vector<FragmentIon>& ions, std::size_t count)
    {
      const std::size_t n = std::min(count, ions.size());
      std::vector<ParquetLibraryWriter::Fragment> out;
      out.reserve(n);
      for (std::size_t s = 0; s < n; ++s) out.push_back(row(precursor, s, ions[s]));
      return out;
    }

#ifdef WITH_ONNX
    /// The calibration panel pairs (acceptPanel) that keep >= PANEL_MIN_FRAGMENTS of their top PANEL_FRAGMENTS predicted
    /// fragments in both members, as pair indices; @p ions gets the top @p count fragments of accepted pair i at 2 i
    /// and 2 i + 1.
    std::vector<std::uint32_t> acceptedPanel(const CandidateSet& candidates, const std::vector<std::uint32_t>& panel,
                                             const PredictionSettings& settings, const FragmentOptions& fragments, std::size_t count,
                                             std::vector<std::vector<FragmentIon>>& ions, const Log& log)
    {
      MS2Source model(settings, log);
      std::unordered_map<std::uint32_t, std::array<std::vector<FragmentIon>, 2>> kept;
      const auto accepts = [&](const std::vector<std::uint32_t>& batch)
      {
        std::vector<std::string> sequences;
        std::vector<int> charges;
        for (const auto k : batch)
        {
          for (std::size_t m = 0; m < 2; ++m)
          {
            const auto& p = candidates.precursors[2 * k + m];
            sequences.push_back(candidates.peptidoforms[p.peptidoform].sequence);
            charges.push_back(p.charge);
          }
        }
        const auto ms2 = predictMS2(model, sequences, charges, settings);
        std::vector<bool> ok(batch.size(), true);
        for (std::size_t i = 0; i < batch.size(); ++i)
        {
          std::array<std::vector<FragmentIon>, 2> pair_ions;
          for (std::size_t m = 0; m < 2; ++m)
          {
            const IonLadder ladder(AASequence::fromString(sequences[2 * i + m]));
            pair_ions[m] = predictedFragments(ladder, charges[2 * i + m], ms2[2 * i + m], fragments.min_mz, fragments.max_mz,
                                              std::max(count, PANEL_FRAGMENTS));
            // The fragments are sorted most intense first: the top PANEL_FRAGMENTS are a prefix.
            ok[i] = ok[i] && std::min(pair_ions[m].size(), PANEL_FRAGMENTS) >= PANEL_MIN_FRAGMENTS;
            if (pair_ions[m].size() > count) pair_ions[m].resize(count);
          }
          if (ok[i]) kept[batch[i]] = std::move(pair_ions);
        }
        return ok;
      };
      const auto accepted = acceptPanel(candidates, panel, accepts);
      ions.assign(2 * accepted.size(), {});
      for (std::size_t i = 0; i < accepted.size(); ++i)
      {
        auto& pair_ions = kept.at(accepted[i]);
        for (std::size_t m = 0; m < 2; ++m) ions[2 * i + m] = std::move(pair_ions[m]);
      }
      return accepted;
    }

    /// One precursor of the final library before its MS2 prediction.
    struct FinalRecord
    {
      std::size_t id = 0;
      std::string sequence;
      std::vector<std::string> proteins;
      double mz = 0.0, rt = 0.0, im = -1.0;
      int charge = 0;
      bool panel = false;
      std::vector<FragmentIon> ions;  ///< Predicted fragments, most intense first (from the survey library), or none yet.
    };
  }

  /// Shared tail of both writeFinalLibrary overloads: every complete pair of @p records (panel pairs first), with MS2
  /// predicted here if @p predict (K = 0), else with the fragments and m/z of the survey library.
  static FinalLibraryStats writeFinal(std::vector<FinalRecord>& records, bool predict, const PredictionSettings& settings, const FragmentOptions& fragments,
                                      const std::string& path, const std::string& search_path,
                                      const std::vector<std::pair<std::string, std::string>>& metadata, const Log& log,
                                      std::chrono::steady_clock::time_point start);
#else
  }
#endif

  void writeSurveyLibrary(const CandidateSet& candidates, const std::vector<std::uint32_t>& panel, const PredictionSettings& settings,
                          const FragmentOptions& fragments, const std::string& path,
                          const std::vector<std::pair<std::string, std::string>>& metadata, const Log& log)
  {
#ifndef WITH_ONNX
    (void)candidates; (void)panel; (void)settings; (void)fragments; (void)path; (void)metadata; (void)log;
    needsOnnx();
#else
    const auto start = std::chrono::steady_clock::now();
    // The final library's fragments (at least the SEARCH_FRAGMENTS the survey searches), so that the final library
    // reuses this prediction.
    const std::size_t count = surveyFragments(fragments);
    // Panel pairs with predicted fragments; a pair with a member below the calibration's 5 fragments is not a panel pair.
    std::vector<std::vector<FragmentIon>> panel_ions;
    const auto panel_pairs = acceptedPanel(candidates, panel, settings, fragments, count, panel_ions, log);
    std::vector<bool> is_panel(candidates.pairs(), false);
    for (const auto k : panel_pairs) is_panel[k] = true;
    auto meta = metadata;
    meta.emplace_back(PANEL_KEY, std::to_string(2 * panel_pairs.size()));
    ParquetLibraryWriter writer(path, meta);
    // The fragments past the SEARCH_FRAGMENTS the survey searches go to a numeric side file (no strings per row).
    FragmentStoreWriter store(surveyExtraPath(path));
    const auto add = [&](std::size_t precursor, const std::vector<FragmentIon>& ions)
    {
      for (std::size_t s = SEARCH_FRAGMENTS; s < std::min(count, ions.size()); ++s)
        store.add({precursor, ions[s].mz, ions[s].intensity, ions[s].type, ions[s].ordinal, ions[s].charge});
      const auto& p = candidates.precursors[precursor];
      const auto& f = candidates.peptidoforms[p.peptidoform];
      const std::string id = std::to_string(precursor), traml = candidates.tramlId(precursor);
      ParquetLibraryWriter::Precursor out;
      out.id = id;
      out.traml_id = traml;
      out.sequence = f.sequence;
      out.mz = p.mz;
      out.rt = f.rt;
      out.im = p.im;
      out.charge = p.charge;
      out.decoy = f.decoy;
      out.proteins = &candidates.protein_sets[f.proteins];
      writer.add(out, rows(precursor, ions, SEARCH_FRAGMENTS));
    };
    for (std::size_t i = 0; i < panel_pairs.size(); ++i)
    {
      for (std::size_t m = 0; m < 2; ++m) add(2 * panel_pairs[i] + m, panel_ions[2 * i + m]);
    }
    std::size_t dropped = 0;
    {
      // The top count predicted fragments for every pair (same model and rule as the final library), in batches;
      // a pair whose member has none is dropped.
      // The prediction of chunk N + 1 and the progress line of chunk N can log at the same time. One lock keeps the
      // lines apart (the log callback is not safe for concurrent use).
      std::mutex log_mutex;
      const Log chunk_log = [&log, &log_mutex](const std::string& line)
      {
        std::lock_guard<std::mutex> lock(log_mutex);
        say(log, line);
      };
      MS2Source model(settings, chunk_log);
      constexpr std::size_t CHUNK = 50000;  // pairs
      std::vector<std::size_t> todo;
      for (std::size_t k = 0; k < candidates.pairs(); ++k)
        if (!is_panel[k]) todo.push_back(k);
      auto make_chunk = [&](std::size_t begin)
      {
        const std::size_t end = std::min(todo.size(), begin + CHUNK);
        std::vector<std::string> sequences;
        std::vector<int> charges;
        for (std::size_t i = begin; i < end; ++i)
          for (std::size_t m = 0; m < 2; ++m)
          {
            const auto& p = candidates.precursors[2 * todo[i] + m];
            sequences.push_back(candidates.peptidoforms[p.peptidoform].sequence);
            charges.push_back(p.charge);
          }
        // The model is not safe for concurrent use: at most one chunk is predicted at a time.
        return std::async(std::launch::async, [&model, sequences = std::move(sequences), charges = std::move(charges), &settings, &fragments, count]
        {
          const auto ms2 = predictMS2(model, sequences, charges, settings);
          std::vector<std::vector<FragmentIon>> ions(sequences.size());
          parallelFor(sequences.size(), settings.threads, [&](std::size_t j)
          {
            ions[j] = predictedFragments(IonLadder(AASequence::fromString(sequences[j])), charges[j], ms2[j], fragments.min_mz,
                                         fragments.max_mz, count);
          });
          return ions;
        });
      };
      // The writers are serial (rows in pair order): chunk N is written while chunk N + 1 is predicted.
      std::future<std::vector<std::vector<FragmentIon>>> next;
      if (!todo.empty()) next = make_chunk(0);
      for (std::size_t begin = 0; begin < todo.size(); begin += CHUNK)
      {
        const std::size_t end = std::min(todo.size(), begin + CHUNK);
        const auto chunk_ions = next.get();
        if (end < todo.size()) next = make_chunk(end);
        for (std::size_t i = begin; i < end; ++i)
        {
          const std::size_t k = todo[i];
          const auto* ions = &chunk_ions[2 * (i - begin)];
          if (ions[0].empty() || ions[1].empty())
          {
            ++dropped;
            continue;
          }
          for (std::size_t m = 0; m < 2; ++m) add(2 * k + m, ions[m]);
        }
        say(chunk_log, "FASTA survey library: predicted " + std::to_string(end) + "/" + std::to_string(todo.size()) + " pairs, seconds=" +
                 std::to_string(since(start)));
      }
    }
    // The side file first: a survey library under its name always has its side file.
    store.close();
    writer.close();
    say(log, "FASTA survey library: " + path + " precursors=" + std::to_string(writer.precursors()) + " panel_pairs=" +
             std::to_string(panel_pairs.size()) + " dropped_without_fragments=" + std::to_string(dropped) + " seconds=" + std::to_string(since(start)));
#endif
  }

  std::string surveyExtraPath(const std::string& survey)
  {
    return survey + ".fragments.parquet";
  }

  std::size_t surveyFragments(const FragmentOptions& fragments)
  {
    return std::max(fragments.count, SEARCH_FRAGMENTS);
  }

  std::size_t surveyPanelPrecursors(const std::string& path)
  {
    const auto meta = readParquetLibraryMetadata(path);
    const auto it = meta.find(PANEL_KEY);
    return it == meta.end() ? 0 : static_cast<std::size_t>(std::stoull(it->second));
  }

  bool panelFragmentsOk(std::size_t fragments_available, const FragmentOptions& fragments)
  {
    // The final library keeps the top `count` (writeFinalLibrary), and drops a pair below max(1, min_count).
    const std::size_t final_fragments = std::min(fragments_available, fragments.count);
    return std::min(final_fragments, PANEL_FRAGMENTS) >= PANEL_MIN_FRAGMENTS &&
           final_fragments >= std::max<std::size_t>(1, fragments.min_count);
  }

  FinalLibraryStats writeFinalLibrary(const std::string& survey, const std::function<bool(std::size_t)>& keep,
                                      const PredictionSettings& settings, const FragmentOptions& fragments, const std::string& path,
                                      const std::string& search_path, const std::vector<std::pair<std::string, std::string>>& metadata,
                                      const Log& log, const std::function<bool(std::size_t)>& is_panel)
  {
#ifndef WITH_ONNX
    (void)survey; (void)keep; (void)settings; (void)fragments; (void)path; (void)search_path; (void)metadata; (void)log; (void)is_panel;
    needsOnnx();
#else
    if (fragments.count < 1 || fragments.count > 99) invalid("Library fragments per precursor must be in 1-99", std::to_string(fragments.count));
    const auto start = std::chrono::steady_clock::now();
    using Record = FinalRecord;
    // The kept precursors of the survey library (both members of a kept pair), one record each.
    // The panel pairs (the leading survey precursors) that are kept come first in the final library: they are its
    // calibration pairs, as in the survey. The kept set itself is unchanged (keep alone decides).
    const std::size_t lead = surveyPanelPrecursors(survey);
    struct Collector final : LibraryVisitor
    {
      const std::function<bool(std::size_t)>& keep;
      const std::size_t lead;
      const std::size_t ions;  ///< Fragments per precursor in the survey library plus the side file (at most).
      const std::function<bool(std::size_t)>& is_panel;  ///< Panel pairs given by the caller (else the lead).
      std::vector<Record> records;
      std::size_t last = SIZE_MAX, seen = 0;
      Collector(const std::function<bool(std::size_t)>& k, std::size_t l, std::size_t n, const std::function<bool(std::size_t)>& p)
        : keep(k), lead(l), ions(n), is_panel(p) {}
      void reset() override { records.clear(); last = SIZE_MAX; seen = 0; }
      bool kept = false;
      void fragment(const FragmentView& f, const PrecursorView& c) override
      {
        std::size_t id = 0;
        const auto r = std::from_chars(c.id.data(), c.id.data() + c.id.size(), id);
        if (r.ec != std::errc() || r.ptr != c.id.data() + c.id.size()) invalid("FASTA survey library precursor IDs must be decimal", std::string(c.id));
        if (id != last)
        {
          last = id;
          const bool lead_panel = seen++ < lead;
          const bool panel = is_panel ? is_panel(id / 2) : lead_panel;
          kept = keep(id / 2);
          if (!kept) return;
          Record rec;
          rec.panel = panel;
          rec.id = id;
          rec.sequence = c.sequence;
          for (const auto p : *c.proteins) rec.proteins.emplace_back(p);
          rec.mz = f.precursor_mz;
          rec.rt = c.rt;
          rec.im = c.drift_time;
          rec.charge = c.charge;
          rec.ions.reserve(ions);  // Exact size for a full precursor: no push_back growth past it.
          records.push_back(std::move(rec));
        }
        if (!kept) return;
        // The survey library's fragments in its order (most intense first), as writeSurveyLibrary predicted them.
        if (f.fragment_type != "b" && f.fragment_type != "y") invalid("FASTA survey library fragment type must be b or y", std::string(f.fragment_type));
        records.back().ions.push_back({f.product_mz, static_cast<float>(f.library_intensity), f.fragment_nr, f.fragment_charge,
                                       f.fragment_type.front()});
      }
    } collector(keep, lead, surveyFragments(fragments), is_panel);
    // The decoy flag is implied by the ID (odd = decoy).
    visitParquetLibrary(survey, collector);
    // The fragments past the searched ones, from the side file, after those of the survey library (same order as predicted).
    std::vector<std::uint32_t> record_of;
    for (std::uint32_t r = 0; r < collector.records.size(); ++r)
    {
      const std::size_t id = collector.records[r].id;
      if (id >= record_of.size()) record_of.resize(id + 1, UINT32_MAX);
      record_of[id] = r;
    }
    visitFragmentStore(surveyExtraPath(survey), [&](const StoredFragment& f)
    {
      if (f.precursor >= record_of.size() || record_of[f.precursor] == UINT32_MAX) return;
      if (f.type != 'b' && f.type != 'y') invalid("FASTA survey fragment store type must be b or y", std::string(1, f.type));
      collector.records[record_of[f.precursor]].ions.push_back({f.product_mz, static_cast<float>(f.intensity), f.ordinal, f.charge, f.type});
    });
    if (is_panel)
    {
      // A caller panel pair is a panel pair only if both members keep >= PANEL_MIN_FRAGMENTS final fragments (the
      // calibration skips the others, and a member below min_count would leave the panel).
      for (auto& rec : collector.records)
      {
        if (!rec.panel) continue;
        const std::size_t partner = rec.id ^ 1u;
        const bool ok = partner < record_of.size() && record_of[partner] != UINT32_MAX && panelFragmentsOk(rec.ions.size(), fragments) &&
                        panelFragmentsOk(collector.records[record_of[partner]].ions.size(), fragments);
        if (!ok) rec.panel = false;
      }
    }
    return writeFinal(collector.records, false, settings, fragments, path, search_path, metadata, log, start);
#endif
  }

  FinalLibraryStats writeFinalLibrary(const CandidateSet& candidates, const std::vector<std::uint32_t>& panel,
                                      const PredictionSettings& settings, const FragmentOptions& fragments, const std::string& path,
                                      const std::string& search_path, const std::vector<std::pair<std::string, std::string>>& metadata,
                                      const Log& log)
  {
#ifndef WITH_ONNX
    (void)candidates; (void)panel; (void)settings; (void)fragments; (void)path; (void)search_path; (void)metadata; (void)log;
    needsOnnx();
#else
    if (fragments.count < 1 || fragments.count > 99) invalid("Library fragments per precursor must be in 1-99", std::to_string(fragments.count));
    const auto start = std::chrono::steady_clock::now();
    // Every pair, without a survey library (K = 0): the records the survey library would carry, with the same panel rule.
    std::vector<std::vector<FragmentIon>> panel_ions;
    std::vector<bool> is_panel(candidates.pairs(), false);
    for (const auto k : acceptedPanel(candidates, panel, settings, fragments, PANEL_FRAGMENTS, panel_ions, log)) is_panel[k] = true;
    std::vector<FinalRecord> records;
    records.reserve(candidates.precursors.size());
    for (std::size_t id = 0; id < candidates.precursors.size(); ++id)
    {
      const auto& p = candidates.precursors[id];
      const auto& f = candidates.peptidoforms[p.peptidoform];
      FinalRecord rec;
      rec.id = id;
      rec.panel = is_panel[id / 2];
      rec.sequence = f.sequence;
      rec.proteins = candidates.protein_sets[f.proteins];
      rec.rt = f.rt;
      rec.im = p.im;
      rec.charge = p.charge;
      records.push_back(std::move(rec));
    }
    say(log, "FASTA final library: every candidate pair, no survey library (prefilter_pairs = 0)");
    return writeFinal(records, true, settings, fragments, path, search_path, metadata, log, start);
#endif
  }

#ifdef WITH_ONNX
  static FinalLibraryStats writeFinal(std::vector<FinalRecord>& records, bool predict, const PredictionSettings& settings, const FragmentOptions& fragments,
                                      const std::string& path, const std::string& search_path,
                                      const std::vector<std::pair<std::string, std::string>>& metadata, const Log& log,
                                      std::chrono::steady_clock::time_point start)
  {
    using Record = FinalRecord;
    // Panel pairs first (as in the survey library), then by ID.
    std::sort(records.begin(), records.end(), [](const Record& a, const Record& b) { return a.panel != b.panel ? a.panel : a.id < b.id; });
    // Complete pairs only.
    std::vector<Record> pairs;
    pairs.reserve(records.size());
    for (std::size_t i = 0; i + 1 < records.size();)
    {
      if (records[i].id % 2 == 0 && records[i + 1].id == records[i].id + 1)
      {
        pairs.push_back(std::move(records[i]));
        pairs.push_back(std::move(records[i + 1]));
        i += 2;
      }
      else ++i;
    }
    std::vector<Record>().swap(records);
    FinalLibraryStats stats;
    stats.pairs_in = pairs.size() / 2;
    // Panel pairs come first. Each has >= 5 of its top 6 predicted fragments under the same model and m/z range
    // (writeSurveyLibrary), so it always keeps >= 3 here; the loop checks that.
    std::size_t panel_in = 0;
    while (2 * panel_in < pairs.size() && pairs[2 * panel_in].panel) ++panel_in;
    stats.panel_pairs = panel_in;
    say(log, std::string("FASTA final library: ") + (predict ? "predicting MS2 for " : "survey fragments of ") + std::to_string(stats.pairs_in) +
             " pairs (" + std::to_string(panel_in) + " calibration panel pairs first)");
    auto meta = metadata;
    meta.emplace_back(PANEL_KEY, std::to_string(2 * panel_in));
    ParquetLibraryWriter scoring(path, meta), search(search_path, meta);
    std::optional<MS2Source> model;
    if (predict) model.emplace(settings, log);
    constexpr std::size_t CHUNK = 50000;  // precursors (even: pairs stay together)
    std::vector<std::string> sequences;
    std::vector<int> charges;
    for (std::size_t begin = 0; begin < pairs.size(); begin += CHUNK)
    {
      const std::size_t end = std::min(pairs.size(), begin + CHUNK);
      std::vector<std::vector<FragmentIon>> chunk_ions(end - begin);
      if (predict)
      {
        sequences.clear();
        charges.clear();
        for (std::size_t i = begin; i < end; ++i)
        {
          sequences.push_back(pairs[i].sequence);
          charges.push_back(pairs[i].charge);
        }
        const auto ms2 = predictMS2(*model, sequences, charges, settings);
        // Precursor m/z and fragments of the chunk in parallel, rows in pair order.
        parallelFor(end - begin, settings.threads, [&](std::size_t j)
        {
          auto& record = pairs[begin + j];
          const IonLadder ladder(AASequence::fromString(record.sequence));
          record.mz = ladder.precursor(record.charge);
          chunk_ions[j] = predictedFragments(ladder, record.charge, ms2[j], fragments.min_mz, fragments.max_mz, fragments.count);
        });
      }
      else
      {
        // The survey library holds the top surveyFragments() >= count fragments: the top count are a prefix.
        for (std::size_t j = 0; j < end - begin; ++j)
        {
          chunk_ions[j] = std::move(pairs[begin + j].ions);
          if (chunk_ions[j].size() > fragments.count) chunk_ions[j].resize(fragments.count);
        }
      }
      for (std::size_t i = begin; i < end; i += 2)
      {
        const auto* ions = &chunk_ions[i - begin];
        // At least one fragment per member also with min_count 0: the survey route has no pair without fragments either.
        const std::size_t min_count = std::max<std::size_t>(1, fragments.min_count);
        if (ions[0].size() < min_count || ions[1].size() < min_count)
        {
          if (pairs[i].panel)
            invalid("FASTA calibration panel pair lost fragments in the final library (min_count above 5?)", pairs[i].sequence);
          continue;
        }
        for (std::size_t m = 0; m < 2; ++m)
        {
          const auto& r = pairs[i + m];
          const std::string id = std::to_string(r.id);
          // TRAML_ID from the target's sequence, as in the survey library.
          const std::string target_traml = pairs[i].sequence + "/" + std::to_string(pairs[i].charge);
          const std::string traml = m == 0 ? target_traml : "DECOY_" + target_traml;
          ParquetLibraryWriter::Precursor out;
          out.id = id;
          out.traml_id = traml;
          out.sequence = r.sequence;
          out.mz = r.mz;
          out.rt = r.rt;
          out.im = r.im;
          out.charge = r.charge;
          out.decoy = m == 1;
          out.proteins = &r.proteins;
          auto fragment_rows = rows(r.id, ions[m], fragments.count);
          scoring.add(out, fragment_rows);
          if (fragment_rows.size() > SEARCH_FRAGMENTS) fragment_rows.resize(SEARCH_FRAGMENTS);
          search.add(out, fragment_rows);
        }
        ++stats.pairs_out;
      }
      say(log, "FASTA final library: " + std::to_string(end / 2) + "/" + std::to_string(stats.pairs_in) + " pairs written, seconds=" +
               std::to_string(since(start)));
    }
    stats.fragments = scoring.fragments();
    scoring.close();
    search.close();
    say(log, "FASTA final library: " + path + " pairs=" + std::to_string(stats.pairs_out) + " (dropped below " +
             std::to_string(fragments.min_count) + " fragments: " + std::to_string(stats.pairs_in - stats.pairs_out) + ") fragments=" +
             std::to_string(stats.fragments) + " seconds=" + std::to_string(since(start)));
    return stats;
  }
#endif
}
