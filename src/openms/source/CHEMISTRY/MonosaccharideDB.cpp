// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------

#include <OpenMS/CHEMISTRY/MonosaccharideDB.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/SYSTEM/File.h>
#include <OpenMS/SYSTEM/PathUtils.h>

#include <nlohmann/json.hpp>

#include <fstream>

namespace OpenMS
{
  MonosaccharideDB::MonosaccharideDB()
  {
    loadFromJSON_();
  }

  const MonosaccharideDB* MonosaccharideDB::getInstance()
  {
    // Meyers' singleton - thread safe in C++11 and later. Deliberately never deleted
    // (like ElementDB/ResidueDB) to avoid static destruction order issues at exit.
    static MonosaccharideDB* instance_ = new MonosaccharideDB();
    return instance_;
  }

  void MonosaccharideDB::loadFromJSON_()
  {
    using json = nlohmann::json;

    std::string full_path = File::find("CHEMISTRY/monosaccharides.json");

    OPENMS_LOG_DEBUG << "Loading monosaccharide data from " << full_path << "\n";

    // Open via to_path() to support non-ASCII (UTF-8) paths on Windows (wide-string open)
    std::ifstream file{to_path(full_path)};
    if (!file.is_open())
    {
      throw Exception::FileNotReadable(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, full_path);
    }

    json data;
    try
    {
      data = json::parse(file);
    }
    catch (const json::parse_error& e)
    {
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
        full_path,std::string("JSON parse error: ") + e.what());
    }

    // Check for required structure
    if (!data.contains("monosaccharides"))
    {
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
        full_path, "JSON file missing 'monosaccharides' key");
    }

    const auto& monos = data.at("monosaccharides");

    for (const auto& [symbol, entry] : monos.items())
    {
      // Required fields
      if (!entry.contains("mass"))
      {
        OPENMS_LOG_WARN << "Monosaccharide '" << symbol << "' missing 'mass' field, skipping\n";
        continue;
      }

      Monosaccharide mono;
      mono.symbol = symbol;
      mono.mass = entry["mass"].get<double>();

      // Optional fields with defaults
      mono.name = entry.value("name", symbol);
      mono.formula = entry.value("formula", std::string());

      if (auto syns = entry.find("synonyms"); syns != entry.end() && syns->is_array())
      {
        for (const auto& syn : *syns)
        {
          mono.synonyms.push_back(syn.get<std::string>());
        }
      }

      // std::map nodes are stable, so the lookup index can point into monosaccharides_
      const Monosaccharide& stored = monosaccharides_[symbol] = std::move(mono);
      // Map synonyms and the primary symbol itself to the record for uniform lookup
      for (const std::string& synonym : stored.synonyms)
      {
        lookup_[synonym] = &stored;
      }
      lookup_[symbol] = &stored;
    }

    OPENMS_LOG_DEBUG << "Loaded " << monosaccharides_.size() << " monosaccharides\n";
  }

  bool MonosaccharideDB::hasSymbol(const std::string& symbol) const
  {
    return lookup_.contains(symbol);
  }

  const MonosaccharideDB::Monosaccharide* MonosaccharideDB::getMonosaccharide(const std::string& symbol) const
  {
    auto it = lookup_.find(symbol);
    return it == lookup_.end() ? nullptr : it->second;
  }

  const MonosaccharideDB::Monosaccharide& MonosaccharideDB::getMonosaccharideOrThrow(const std::string& symbol) const
  {
    const Monosaccharide* mono = getMonosaccharide(symbol);
    if (mono == nullptr)
    {
      throw Exception::ElementNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, symbol);
    }
    return *mono;
  }

  std::vector<std::string> MonosaccharideDB::getAllSymbols() const
  {
    std::vector<std::string> symbols;
    symbols.reserve(monosaccharides_.size());
    for (const auto& pair : monosaccharides_)
    {
      symbols.push_back(pair.first);
    }
    return symbols;
  }

  Size MonosaccharideDB::getNumberOfMonosaccharides() const
  {
    return monosaccharides_.size();
  }

} // namespace OpenMS
