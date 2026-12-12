// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#include <ipf/Peptidoforms.h>

#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/CHEMISTRY/ModificationsDB.h>
#include <OpenMS/CHEMISTRY/Residue.h>
#include <OpenMS/CHEMISTRY/ResidueModification.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/CONCEPT/Exception.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <map>
#include <utility>

namespace OpenMS::OpenDIA::IPF
{
  namespace
  {
    [[noreturn]] void invalid(const std::string& message, const std::string& value)
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, message, value);
    }

    std::string modTag(const ResidueModification* mod)
    {
      if (mod == nullptr) return {};
      if (mod->getUniModRecordId() > 0) return "(UniMod:" + std::to_string(mod->getUniModRecordId()) + ")";
      return ResidueModification::getDiffMonoMassWithBracket(mod->getDiffMonoMass());
    }

    bool within(double a, double b, double ppm) { return std::fabs(a - b) <= std::max(a, b) * ppm * 1e-6; }
  }

  double PeptidoformEnumerator::Group::lossOf(char residue) const
  {
    const auto at = residues.find(residue);
    return at == std::string::npos ? decoy_loss : loss[at];
  }

  struct PeptidoformEnumerator::Enumeration
  {
    struct Entry
    {
      double mz = 0.0;
      std::uint32_t hypothesis = 0;
      char type = 'y';
      std::uint16_t ordinal = 0;
      std::int8_t charge = 1;
      bool loss = false;
    };
    std::string key;
    std::vector<std::string> tokens;  ///< Per residue, without inferable modifications.
    std::string n_term, c_term;       ///< Terminal tokens (".(UniMod:1)", ...).
    std::vector<std::vector<std::pair<std::uint16_t, std::uint16_t>>> placements;  ///< (position, group), ascending.
    std::size_t total = 0;            ///< Placements, counted up to max_alternatives + 1.
    std::size_t library = SIZE_MAX;
    std::vector<Entry> entries;       ///< Ions of the stored placements.
  };

  PeptidoformEnumerator::PeptidoformEnumerator(PeptidoformOptions options) : options_(std::move(options))
  {
    if (options_.max_alternatives < 1 || options_.max_alternatives > 64)
      invalid("ipf max_alternatives must be in 1..64", std::to_string(options_.max_alternatives));
    if (!(options_.merge_ppm >= 0.0) || !(options_.min_mz < options_.max_mz)) invalid("Invalid ipf ion settings", "");
    const ModificationsDB* db = ModificationsDB::getInstance();
    for (const std::string& spec : options_.modifications)
    {
      const auto open = spec.rfind('('), close = spec.rfind(')');
      if (open == std::string::npos || close == std::string::npos || close < open + 2)
        invalid("An inferable modification must be given as 'Name (RESIDUES)'", spec);
      std::string name = spec.substr(0, open);
      while (!name.empty() && name.back() == ' ') name.pop_back();
      const std::string residues = spec.substr(open + 1, close - open - 1);
      for (char residue : residues)
      {
        const ResidueModification* mod = db->getModification(name, std::string(1, residue), ResidueModification::ANYWHERE);
        if (mod->getUniModRecordId() <= 0) invalid("Inferable modifications need a UniMod ID", spec);
        double loss = 0.0;
        for (double l : mod->getNeutralLossMonoMasses())
          if (l > 0.0) { loss = l; break; }
        auto it = std::find_if(groups_.begin(), groups_.end(), [&](const Group& g) { return g.unimod == mod->getUniModRecordId(); });
        if (it == groups_.end())
        {
          groups_.push_back(Group{mod->getUniModRecordId(), mod->getDiffMonoMass(), modTag(mod), {}, {}, 0.0});
          it = groups_.end() - 1;
        }
        if (it->residues.find(residue) != std::string::npos) continue;
        it->residues += residue;
        it->loss.push_back(loss);
        it->decoy_loss = std::max(it->decoy_loss, loss);
      }
    }
  }

  PeptidoformEnumerator::Enumeration PeptidoformEnumerator::enumerate_(const std::string& modified_sequence, int charge,
                                                                       bool all_placements_if_too_many) const
  {
    const std::vector<Group>& groups = groups_;
    AASequence peptide = AASequence::fromString(modified_sequence);
    const std::size_t n = peptide.size();
    Enumeration e;
    std::vector<std::size_t> counts(groups.size(), 0);
    std::vector<std::pair<std::uint16_t, std::uint16_t>> library_sites;
    std::vector<bool> other_mod(n, false);
    for (std::size_t i = 0; i < n; ++i)
    {
      if (!peptide[i].isModified()) continue;
      const ResidueModification* mod = peptide[i].getModification();
      const char residue = peptide[i].getOneLetterCode()[0];
      bool inferable = false;
      for (std::size_t g = 0; g < groups.size(); ++g)
        if (mod->getUniModRecordId() == groups[g].unimod && groups[g].residues.find(residue) != std::string::npos)
        {
          ++counts[g];
          library_sites.emplace_back(static_cast<std::uint16_t>(i), static_cast<std::uint16_t>(g));
          inferable = true;
          break;
        }
      if (inferable)
        peptide.setModification(i, std::string());
      else
        other_mod[i] = true;
    }

    // Tokens and masses of the base sequence.
    std::vector<double> cumulative(n + 1, 0.0);
    e.tokens.resize(n);
    for (std::size_t i = 0; i < n; ++i)
    {
      cumulative[i + 1] = cumulative[i] + peptide[i].getMonoWeight(Residue::Internal);
      e.tokens[i] = peptide[i].getOneLetterCode() + (peptide[i].isModified() ? modTag(peptide[i].getModification()) : std::string());
    }
    const double n_delta = peptide.hasNTerminalModification() ? peptide.getNTerminalModification()->getDiffMonoMass() : 0.0;
    const double c_delta = peptide.hasCTerminalModification() ? peptide.getCTerminalModification()->getDiffMonoMass() : 0.0;
    if (peptide.hasNTerminalModification()) e.n_term = "." + modTag(peptide.getNTerminalModification());
    if (peptide.hasCTerminalModification()) e.c_term = "." + modTag(peptide.getCTerminalModification());

    std::string base;
    for (const auto& t : e.tokens) base += t;
    e.key = e.n_term + base + e.c_term + "|";
    for (std::size_t g = 0; g < groups.size(); ++g)
      if (counts[g]) e.key += std::to_string(groups[g].unimod) + "x" + std::to_string(counts[g]) + ",";
    e.key += "/" + std::to_string(charge);

    // Allowed positions per group.
    std::vector<std::vector<std::uint16_t>> allowed(groups.size());
    for (std::size_t g = 0; g < groups.size(); ++g)
      for (std::size_t i = 0; i < n; ++i)
      {
        if (other_mod[i]) continue;
        const char residue = peptide[i].getOneLetterCode()[0];
        if (groups[g].residues.find(residue) != std::string::npos || options_.decoy_residues.find(residue) != std::string::npos)
          allowed[g].push_back(static_cast<std::uint16_t>(i));
      }

    // Placements: group by group, positions ascending, no position twice.
    std::vector<std::pair<std::uint16_t, std::uint16_t>> current;
    std::vector<bool> used(n, false);
    bool storing = true;
    std::function<void(std::size_t, std::size_t, std::size_t)> place = [&](std::size_t g, std::size_t start, std::size_t left)
    {
      if (e.total > options_.max_alternatives) return;  // too many: stop enumerating
      if (g == groups.size())
      {
        ++e.total;
        if (storing)
        {
          auto p = current;
          std::sort(p.begin(), p.end());
          e.placements.push_back(std::move(p));
          if (e.placements.size() > options_.max_alternatives)
          {
            storing = false;
            e.placements.clear();
          }
        }
        return;
      }
      if (left == 0)
      {
        const std::size_t next = g + 1;
        place(next, 0, next < groups.size() ? counts[next] : 0);
        return;
      }
      for (std::size_t k = start; k + left <= allowed[g].size(); ++k)  // only positions that leave room for the other picks
      {
        const std::uint16_t pos = allowed[g][k];
        if (used[pos]) continue;
        used[pos] = true;
        current.emplace_back(pos, static_cast<std::uint16_t>(g));
        place(g, k + 1, left - 1);
        current.pop_back();
        used[pos] = false;
      }
    };
    if (!groups.empty()) place(0, 0, counts[0]);
    std::sort(library_sites.begin(), library_sites.end());
    if (!storing && all_placements_if_too_many) e.placements.push_back(library_sites);
    for (std::size_t h = 0; h < e.placements.size(); ++h)
      if (e.placements[h] == library_sites) e.library = h;

    // Ions of each stored placement.
    static const double b_adj = Residue::getInternalToBIon().getMonoWeight();
    static const double y_adj = Residue::getInternalToYIon().getMonoWeight();
    const int max_charge = std::max(1, std::min(2, charge - 1));
    std::vector<double> prefix_delta(n + 1), prefix_loss(n + 1);
    for (std::size_t h = 0; h < e.placements.size(); ++h)
    {
      std::vector<double> delta(n, 0.0), loss(n, 0.0);
      for (const auto& [pos, g] : e.placements[h])
      {
        delta[pos] = groups[g].delta;
        loss[pos] = groups[g].lossOf(peptide[pos].getOneLetterCode()[0]);
      }
      for (std::size_t i = 0; i < n; ++i)
      {
        prefix_delta[i + 1] = prefix_delta[i] + delta[i];
        prefix_loss[i + 1] = loss[i] > 0.0 ? loss[i] : prefix_loss[i];  // the last lossy site's loss in the prefix
      }
      auto add = [&](double mass, char type, std::size_t ordinal, double loss_mass)
      {
        for (int z = 1; z <= max_charge; ++z)
        {
          const double mz = (mass + Constants::PROTON_MASS_U * z) / z;
          if (mz >= options_.min_mz && mz <= options_.max_mz)
            e.entries.push_back({mz, static_cast<std::uint32_t>(h), type, static_cast<std::uint16_t>(ordinal), static_cast<std::int8_t>(z), false});
          if (options_.neutral_losses && loss_mass > 0.0)
          {
            const double lz = (mass - loss_mass + Constants::PROTON_MASS_U * z) / z;
            if (lz >= options_.min_mz && lz <= options_.max_mz)
              e.entries.push_back({lz, static_cast<std::uint32_t>(h), type, static_cast<std::uint16_t>(ordinal), static_cast<std::int8_t>(z), true});
          }
        }
      };
      for (std::size_t k = 1; k < n; ++k)
      {
        add(cumulative[k] + n_delta + b_adj + prefix_delta[k], 'b', k, prefix_loss[k]);
        // y_k covers residues n-k .. n-1: its loss is any lossy site there.
        double y_loss = 0.0;
        for (std::size_t i = n - k; i < n; ++i)
          if (loss[i] > 0.0) { y_loss = loss[i]; break; }
        add(cumulative[n] - cumulative[n - k] + c_delta + y_adj + (prefix_delta[n] - prefix_delta[n - k]), 'y', k, y_loss);
      }
    }
    std::sort(e.entries.begin(), e.entries.end(), [](const Enumeration::Entry& a, const Enumeration::Entry& b)
              { return a.mz != b.mz ? a.mz < b.mz : a.hypothesis < b.hypothesis; });
    return e;
  }

  IsomerClass PeptidoformEnumerator::build(const std::string& modified_sequence, int charge) const
  {
    Enumeration e = enumerate_(modified_sequence, charge, false);
    IsomerClass c;
    c.key = e.key;
    c.placements = e.total;
    c.library_hypothesis = e.library;
    if (e.placements.empty()) return c;
    for (const auto& p : e.placements)
    {
      Hypothesis h;
      std::vector<std::string> tokens = e.tokens;
      for (const auto& [pos, g] : p)
      {
        h.sites.push_back(pos);
        if (groups_[g].residues.find(tokens[pos][0]) == std::string::npos) h.decoy = true;
        const std::string& tag = groups_[g].tag;
        tokens[pos] += tag;
      }
      h.sequence = e.n_term;
      for (const auto& t : tokens) h.sequence += t;
      h.sequence += e.c_term;
      c.hypotheses.push_back(std::move(h));
    }
    const std::size_t H = c.hypotheses.size();
    if (H < 2) return c;
    const std::uint64_t full = H == 64 ? ~std::uint64_t{0} : ((std::uint64_t{1} << H) - 1);
    // Merge ions within merge_ppm of the first member of a run (sorted by m/z).
    for (std::size_t i = 0; i < e.entries.size();)
    {
      std::size_t j = i;
      std::uint64_t support = 0;
      while (j < e.entries.size() && within(e.entries[i].mz, e.entries[j].mz, options_.merge_ppm))
      {
        support |= std::uint64_t{1} << e.entries[j].hypothesis;
        ++j;
      }
      if (support != 0 && support != full)
      {
        const auto& first = e.entries[i];
        c.ions.push_back({0.5 * (first.mz + e.entries[j - 1].mz), support, first.type, first.ordinal, first.charge, first.loss});
      }
      i = j;
    }
    c.inferable = !c.ions.empty();
    return c;
  }

  std::vector<double> PeptidoformEnumerator::nullIons(const std::string& null_sequence, const std::string& target_sequence,
                                                      int charge, const std::vector<double>& exclude_mz) const
  {
    const Enumeration target = enumerate_(target_sequence, charge, true);
    const Enumeration null = enumerate_(null_sequence, charge, true);
    std::vector<double> blocked = exclude_mz;
    for (const auto& entry : target.entries) blocked.push_back(entry.mz);
    std::sort(blocked.begin(), blocked.end());
    const auto is_blocked = [&](double mz)
    {
      const double half = mz * options_.merge_ppm * 1e-6;
      const auto it = std::lower_bound(blocked.begin(), blocked.end(), mz - half);
      return it != blocked.end() && *it <= mz + half;
    };
    std::vector<double> out;
    for (const auto& entry : null.entries)
    {
      if (is_blocked(entry.mz)) continue;
      if (!out.empty() && within(out.back(), entry.mz, options_.merge_ppm)) continue;
      out.push_back(entry.mz);
    }
    return out;
  }

  std::vector<double> PeptidoformEnumerator::classNullIons(const IsomerClass& target, int charge) const
  {
    // A real (non-decoy) hypothesis is the template: a decoy label may not parse. Its class has the same placements, so
    // the exclusion (every ion of every placement, decoy placements included) is the same.
    const auto real = std::find_if(target.hypotheses.begin(), target.hypotheses.end(), [](const Hypothesis& h) { return !h.decoy; });
    if (real == target.hypotheses.end()) return {};
    // Tokens of that hypothesis: an optional N-terminal ".(...)", residues with their modifications, an optional
    // C-terminal ".(...)".
    const std::string& s = real->sequence;
    std::string n_term, c_term;
    std::vector<std::string> tokens;
    std::size_t i = 0;
    const auto group = [&](std::size_t from)
    {
      std::size_t j = from;
      while (j < s.size() && (s[j] == '(' || s[j] == '['))
      {
        int depth = 0;
        do
        {
          if (s[j] == '(' || s[j] == '[') ++depth;
          else if (s[j] == ')' || s[j] == ']') --depth;
          ++j;
        } while (j < s.size() && depth > 0);
      }
      return j;
    };
    if (i < s.size() && s[i] == '.')
    {
      const std::size_t j = group(i + 1);
      n_term = s.substr(i, j - i);
      i = j;
    }
    while (i < s.size())
    {
      if (s[i] == '.')
      {
        c_term = s.substr(i);
        break;
      }
      const std::size_t j = group(i + 1);
      tokens.push_back(s.substr(i, j - i));
      i = j;
    }
    if (tokens.size() < 2) return {};
    const auto reversal = [&](std::size_t keep_front)
    {
      std::vector<std::string> r = tokens;
      std::reverse(r.begin() + keep_front, r.end() - 1);
      std::string out = n_term;
      for (const auto& t : r) out += t;
      return out + c_term;
    };
    std::vector<double> all;
    try
    {
      all = nullIons(reversal(0), s, charge, {});
    }
    catch (const Exception::BaseException&)
    {
      // A residue-specific N-terminal modification (e.g. UniMod:28 on Q, as ".(UniMod:28)Q" or "Q(UniMod:28)") does not
      // parse on another residue or position: keep the N-terminal residue in place.
      if (tokens.size() < 3) throw;
      all = nullIons(reversal(1), s, charge, {});
    }
    const std::size_t cap = std::max<std::size_t>(8, target.ions.size());
    if (all.size() <= cap) return all;
    std::vector<double> thinned;
    thinned.reserve(cap);
    for (std::size_t k = 0; k < cap; ++k) thinned.push_back(all[k * all.size() / cap]);
    return thinned;
  }
}
