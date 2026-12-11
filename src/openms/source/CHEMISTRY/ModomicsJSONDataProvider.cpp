// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------

#include <OpenMS/CHEMISTRY/ModomicsJSONDataProvider.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/SYSTEM/File.h>
#include <OpenMS/SYSTEM/PathUtils.h>
#include <nlohmann/json.hpp>

#include <fstream>

using namespace std;

namespace OpenMS
{

  namespace // anonymous namespace for file-local helpers
  {

    // All valid JSON ribonucleotides must at minimum have elements defining name, short_name, reference_moiety, and formula
    // @throw Exception::MissingInformation if some of the required info for the entry is missing
    void entryIsWellFormed_(const nlohmann::json::value_type& entry)
    {
      for (const char* key : {"name", "short_name", "reference_moiety", "formula"})
      {
        if (!entry.contains(key))
        {
          std::string msg = std::string("\"") + key + "\" entry missing for ribonucleotide";
          throw Exception::MissingInformation(__FILE__, __LINE__,
                                                  OPENMS_PRETTY_FUNCTION, msg);
        }
      }
    }

    // Return the Empirical formula for the ribo with a base-loss. Ideally we store these in the JSON, otherwise its guessed from the code.
    EmpiricalFormula getBaseLossFormula_(const nlohmann::json::value_type& entry, const std::string& code)
    {
      // If we have an explicitly defined baseloss_formula
      if (auto e = entry.find("baseloss_formula"); e != entry.cend() && !e->is_null())
      {
        return EmpiricalFormula(e->get<std::string>());
      }
      //TODO: Calculate base loss formula from SMILES
      // If we don't have a defined baseloss_formula calculate it from our shortCode
      if (StringUtils::hasPrefix(code, 'd')) // handle deoxyribose, possibly with methyl mod
      {
        return EmpiricalFormula("C5H10O4");
      }
      // mod. attached to the ribose, not base (possibly together with a sulfur: "m*")
      if (StringUtils::hasSuffix(code, 'm') || StringUtils::hasSuffix(code, "m*"))
      {
        return EmpiricalFormula("C6H12O5");
      }
      if (StringUtils::hasSuffix(code, "Ar(p)") || StringUtils::hasSuffix(code, "Gr(p)"))
      {
        return EmpiricalFormula("C10H19O21P");
      }
      return EmpiricalFormula("C5H10O5");
    }

    // Generate an entry from a JSON object. For ambiguous mods (e.g. a methyl group whose
    // localization we can't determine) the alternative codes are filled in as well.
    RibonucleotideEntry parseEntry_(const nlohmann::json::value_type& entry)
    {
      RibonucleotideEntry parsed;
      auto ribo = std::make_unique<Ribonucleotide>();
      ribo->setName(entry.at("name").get<std::string>());
      std::string code = entry.at("short_name").get<std::string>();
      ribo->setCode(code);
      // NewCode doesn't exist any more, we use the same shortname for compatibility
      ribo->setNewCode(code);

      // Handle moiety
      const auto& moieties = entry.at("reference_moiety");
      if (!moieties.is_array())
      {
        std::string msg = "\"reference_moiety\" must be a JSON array";
        throw Exception::InvalidValue(__FILE__, __LINE__,
                                                OPENMS_PRETTY_FUNCTION, msg, moieties.dump());
      }
      if (moieties.size() == 1 && moieties.at(0).get<std::string>().length() == 1)
      {
        ribo->setOrigin(moieties.at(0).get<std::string>()[0]);
        ribo->setTermSpecificity(Ribonucleotide::ANYWHERE); // due to format changes we get the terminal specificity from the moieties, modomics contains base specific terminals, but they can be represented by the wild-card ones
      }
      else if (moieties.size() == 4) // if all moieties are possible it might be a terminal
      {
        ribo->setOrigin('X'); // Use X as any unmodified
        if (StringUtils::hasSuffix(code, "pN"))
        {
          ribo->setTermSpecificity(Ribonucleotide::FIVE_PRIME);
        }
        else if (StringUtils::hasSuffix(code, "p") && StringUtils::hasPrefix(code, "N"))
        {
          ribo->setTermSpecificity(Ribonucleotide::THREE_PRIME);
        }
        else
        {
          ribo->setTermSpecificity(Ribonucleotide::ANYWHERE); //other nonspecific mods
        }
      }
      else
      {
        std::string msg = "we don't support bases with multiple reference moieties or multicharacter moieties.";
        throw Exception::InvalidValue(__FILE__, __LINE__,
                                                OPENMS_PRETTY_FUNCTION, msg, moieties.dump());
      }

      if (entry.contains("abbrev"))
      {
        ribo->setHTMLCode(entry.at("abbrev").get<std::string>()); //This is the single letter unicode representation that only SOME mods have
      }
      ribo->setFormula(EmpiricalFormula(entry.at("formula").get<std::string>()));

      if (auto e = entry.find("mass_avg"); e != entry.cend() && !e->is_null())
      {
        ribo->setAvgMass(e->get<double>());
      }
      if (std::abs(ribo->getAvgMass() - ribo->getFormula().getAverageWeight()) >= 0.01)
      {
        OPENMS_LOG_DEBUG << "Average mass of " << code << " differs substantially from its formula mass.\n";
      }

      if (auto e = entry.find("mass_monoiso"); e != entry.cend() && !e->is_null())
      {
        ribo->setMonoMass(e->get<double>());
        if (std::abs(ribo->getMonoMass() - ribo->getFormula().getMonoWeight()) >= 0.01)
        {
          OPENMS_LOG_DEBUG << "Monoisotopic mass of " << code << " differs substantially from its formula mass.\n";
        }
      }
      else
      {
        OPENMS_LOG_DEBUG << "Monoisotopic mass of " << code << " is not defined. Calculating from formula\n";
        ribo->setMonoMass(ribo->getFormula().getMonoWeight());
      }

      // Handle base loss formula
      ribo->setBaselossFormula(getBaseLossFormula_(entry, code));

      // Handle ambiguities
      if (StringUtils::hasSuffix(code, '?') || StringUtils::hasSuffix(code, "?*")) // ambiguity code -> fill the map
      {
        if (!entry.contains("alternatives"))
        {
          std::string msg = "Ambiguous mod without alternative found in " + code;
          throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, code, msg);
        }
        const auto& alts = entry.at("alternatives");
        if (!alts.is_array() || alts.size() < 2)
        {
          std::string msg = "\"alternatives\" must be an array with at least 2 entries for " + code;
          throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, code, msg);
        }
        parsed.alternative_code_1 = alts.at(0).get<std::string>();
        parsed.alternative_code_2 = alts.at(1).get<std::string>();
      }

      parsed.ribo = std::move(ribo);
      return parsed;
    }

  } // anonymous namespace

  ModomicsJSONDataProvider::ModomicsJSONDataProvider(const std::string& filename)
    : filename_(filename)
  {
  }

  std::vector<RibonucleotideEntry> ModomicsJSONDataProvider::loadRibonucleotides()
  {
    using json = nlohmann::json;

    std::string full_path = File::find(filename_);

    // Open via to_path() to support non-ASCII (UTF-8) paths on Windows (wide-string open)
    std::ifstream file{to_path(full_path)};
    if (!file.is_open())
    {
      throw Exception::FileNotReadable(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, full_path);
    }

    Size line_count = 0;
    json mod_obj;
    try
    {
      mod_obj = json::parse(file);
    }
    catch (nlohmann::json::parse_error& e)
    {
      OPENMS_LOG_ERROR << "Error: Failed to parse Modomics JSON. Reason:\n" << e.what() << endl;
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                   full_path,std::string("JSON parse error: ") + e.what());
    }

    std::vector<RibonucleotideEntry> result;

    for (auto& element : mod_obj)
    {
      line_count++;
      try
      {
        // Throw an exception if we are straight up missing necessary elements of the JSON
        entryIsWellFormed_(element);

        RibonucleotideEntry entry = parseEntry_(element);

        // there are some weird exotic mods in modomics that don't have codes. We ignore them
        if (!entry.ribo->getCode().empty())
        {
          result.push_back(std::move(entry));
        }
      }
      catch (Exception::BaseException& e)
      {
        OPENMS_LOG_ERROR << "Error: Failed to parse input element " << line_count << ". Reason:\n" << e.getName() << " - " << e.what() << "\nSkipping this element." << endl;
      }
      catch (std::exception& e)
      {
        OPENMS_LOG_ERROR << "Error: Failed to parse input element " << line_count << ". Reason:\n" << e.what() << "\nSkipping this element." << endl;
      }
    }

    return result;
  }

} // namespace OpenMS
