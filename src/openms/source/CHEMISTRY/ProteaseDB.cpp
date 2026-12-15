// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Xiao Liang  $
// $Authors: Xiao Liang, Chris Bielow $
// --------------------------------------------------------------------------
//

#include <OpenMS/CHEMISTRY/ProteaseDB.h>
#include <OpenMS/CHEMISTRY/BuiltInProteaseDataProvider.h>
#include <OpenMS/CHEMISTRY/EnzymeXMLDataProvider.h>
#include <OpenMS/SYSTEM/PathUtils.h>
#include <fstream>
using namespace std;

namespace OpenMS
{
  namespace
  {
    /// collect the names of all enzymes in @p enzymes for which @p pred is true
    template<typename Enzymes, typename Pred>
    void collectNames(const Enzymes& enzymes, vector<std::string>& all_names, Pred pred)
    {
      all_names.clear();
      for (const auto* enzyme : enzymes)
      {
        if (pred(*enzyme))
        {
          all_names.push_back(enzyme->getName());
        }
      }
    }
  }

  ProteaseDB::ProteaseDB()
  {
    // Create default providers: built-in enzymes + optional XML file for user overrides
    vector<unique_ptr<DigestionEnzymeDataProvider<DigestionEnzymeProtein>>> providers;
    providers.push_back(make_unique<BuiltInProteaseDataProvider>());
    providers.push_back(make_unique<EnzymeXMLDataProvider<DigestionEnzymeProtein>>("CHEMISTRY/Enzymes.xml", /*optional=*/true));
    loadFromProviders_(providers);
  }

  ProteaseDB::ProteaseDB(vector<unique_ptr<DigestionEnzymeDataProvider<DigestionEnzymeProtein>>> providers)
  {
    loadFromProviders_(providers);
  }

  void ProteaseDB::getAllXTandemNames(vector<std::string>& all_names) const
  {
    collectNames(const_enzymes_, all_names, [](const DigestionEnzymeProtein& e) { return !e.getXTandemID().empty(); });
  }

  void ProteaseDB::getAllCometNames(vector<std::string>& all_names) const
  {
    collectNames(const_enzymes_, all_names, [](const DigestionEnzymeProtein& e) { return e.getCometID() != -1; });
  }

  void ProteaseDB::getAllOMSSANames(vector<std::string>& all_names) const
  {
    collectNames(const_enzymes_, all_names, [](const DigestionEnzymeProtein& e) { return e.getOMSSAID() != -1; });
  }

  void ProteaseDB::getAllMSGFNames(vector<std::string>& all_names) const
  {
    // MS-GF+ starts enzyme numbering at 0
    collectNames(const_enzymes_, all_names, [](const DigestionEnzymeProtein& e) { return e.getMSGFID() != -1; });
  }

  void ProteaseDB::writeTSV(std::string const& filename) const
  {
    std::ofstream ofs(to_path(filename), std::ofstream::out);
    ofs << "OpenMS_AllowedEnzymes" << "\n";
    for (const auto* enzyme : const_enzymes_)
    {
      ofs << enzyme->getName() << "\n";
    }
  }
} // namespace OpenMS
