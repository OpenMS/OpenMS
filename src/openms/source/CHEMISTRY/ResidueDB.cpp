// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Andreas Bertsch, Jang Jang Jin, Timo Sachsenberg$
// --------------------------------------------------------------------------
//

#include <OpenMS/CHEMISTRY/ResidueDB.h>
#include <OpenMS/CHEMISTRY/ResidueModification.h>
#include <OpenMS/CHEMISTRY/ModificationsDB.h>
#include <OpenMS/CHEMISTRY/Residue.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>

#include <iostream>

using namespace std;

namespace OpenMS
{
  ResidueDB::ResidueDB()
  {
    buildResidues_();
  }

  const ResidueDB* ResidueDB::getInstance()
  {
    static ResidueDB* db_ = new ResidueDB(); // Meyers' singleton -> thread safe
    return db_;
  }

  ResidueDB::~ResidueDB()
  {
    // free memory
    for (auto& r : const_residues_) { delete r; }
    for (auto& r : const_modified_residues_) { delete r; }
  }

  const Residue* ResidueDB::getResidue(const std::string& name) const
  {
    if (name.empty())
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "No residue specified.", "");
    }

    const Residue* r{};
    #pragma omp critical (ResidueDB)
    {   
      auto it = residue_names_.find(name);
      if (it != residue_names_.end()) 
      { 
        r = it->second; 
      }
    }

    if (r == nullptr)
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Residue not found: ", name);
    }
    return r;
  }

  const Residue* ResidueDB::getResidue(const unsigned char& one_letter_code) const
  {
    //TODO why does this not throw but the std::string version does??
    //no lock required here because read only and array is initialized in thread-safe constructor
    return residue_by_one_letter_code_[one_letter_code];
  }

  Size ResidueDB::getNumberOfResidues() const
  {
    Size s;
    #pragma omp critical (ResidueDB)
    {
      s = const_residues_.size();
    } 
    return s;
  }

  Size ResidueDB::getNumberOfModifiedResidues() const
  {
    Size s;
    #pragma omp critical (ResidueDB)
    {
      s = const_modified_residues_.size();
    } 
    return s;
  }

  const set<const Residue*> ResidueDB::getResidues(const std::string& residue_set) const
  {
    set<const Residue*> s;
    #pragma omp critical (ResidueDB)
    {
      auto it = residues_by_set_.find(residue_set);
      if (it != residues_by_set_.end())
      {
        s = it->second;
      }
    } 

    if (s.empty()) 
    {
      cout << "Residue set cannot be found: '" + residue_set + "'" << endl;
    }
    return s;
  }

  void ResidueDB::addModifiedResidue_(Residue* r) const
  {
    OPENMS_PRECONDITION(r->isModified(), "addModifiedResidue_ must only be called with modified residues")
    // add modified residue to const_modified_residues_, and residue_mod_names_
    const_modified_residues_.insert(r);
    addModifiedResidueNames_(r);
  }

  const Residue* ResidueDB::findOrCreateModifiedResidue_(const std::string& res_name, const std::map<std::string, const Residue*>* cached_mods,
                                                          const ResidueModification* mod) const
  {
    // check if modified residue is already present in ResidueDB
    if (cached_mods != nullptr)
    {
      const std::string& id = mod->getId().empty() ? mod->getFullId() : mod->getId();
      if (auto inner = cached_mods->find(id); inner != cached_mods->end())
      {
        return inner->second;
      }
    }
    // create and register this modified residue
    Residue* res = new Residue(*residue_names_.at(res_name));
    res->setModification(mod);
    addModifiedResidue_(res);
    return res;
  }

  bool ResidueDB::hasResidue(const std::string& res_name) const
  {
    bool found = false;
    #pragma omp critical (ResidueDB)
    {
      found = residue_names_.contains(res_name);
    }  
    return found;
  }

  bool ResidueDB::hasResidue(const Residue* residue) const
  {
    bool found = false;
    #pragma omp critical (ResidueDB)
    {
      found = (const_residues_.contains(residue) ||
          const_modified_residues_.contains(residue));
    } 
    return found;
  }

  void ResidueDB::buildResidues_()
  {
    // residue sets shared by several residues
    const StringList natural20 = {"All","Natural20","Natural19WithoutI","Natural19WithoutL","Natural19J","AmbiguousWithoutX","Ambiguous","AllNatural"};
    const StringList isoleucine_sets = {"All","Natural20","Natural19WithoutL","Natural19J","AmbiguousWithoutX","Ambiguous","AllNatural"}; // not in Natural19WithoutI
    const StringList leucine_sets = {"All","Natural20","Natural19WithoutI","Natural19J","AmbiguousWithoutX","Ambiguous","AllNatural"}; // not in Natural19WithoutL
    const StringList non_canonical = {"All","AmbiguousWithoutX","Ambiguous","AllNatural"}; // selenocysteine, pyrrolysine
    const StringList ambiguous = {"All","AmbiguousWithoutX","Ambiguous"}; // B, Z, J
    const StringList unknown = {"All","Ambiguous"}; // X

    Residue* alanine = new Residue("Alanine", "Ala", "A", EmpiricalFormula("C3H7NO2"), 2.35, 9.87, -1.00, 0.00, 881.82, 0.00, set<std::string>{"L-Alanine", "alanine",  "Alanin", "alanin", "ALA"});
    insertResidueAndAssociateWithResidueSet_(alanine, natural20);
     
    Residue* cysteine = new Residue("Cysteine", "Cys", "C", EmpiricalFormula("C3H7NO2S"), 1.92, 10.70, 8.18, 0.00, 0.12, 880.99,  set<std::string>{"CYS", "Cystine"});
    insertResidueAndAssociateWithResidueSet_(cysteine, natural20);
    
    Residue* aspartate = new Residue("Aspartate", "Asp", "D", EmpiricalFormula("C4H7NO4"), 1.99, 9.90, 3.90, 784.0, 880.02, -0.63, set<std::string>{"ASP"});
    aspartate->addLossName("water");
    aspartate->addLossFormula(EmpiricalFormula("H2O"));
    insertResidueAndAssociateWithResidueSet_(aspartate, natural20 );
    
    Residue* glutamate = new Residue ( "Glutamate", "Glu", "E", EmpiricalFormula("C5H9NO4"), 2.10, 9.47, 4.07, 790.0, 880.10, -0.39, set<std::string>{"GLU"});
    glutamate->addLossName("water");
    glutamate->addLossFormula(EmpiricalFormula("H2O"));
    glutamate->addNTermLossName("water");
    glutamate->addNTermLossFormula(EmpiricalFormula("H2O"));    
    insertResidueAndAssociateWithResidueSet_(glutamate, natural20 );
    
    Residue* phenylalanine = new Residue ( "Phenylalanine", "Phe", "F", EmpiricalFormula( "C9H11NO2"), 2.20, 9.31, -1.0, 0.00, 881.08, 0.03, set<std::string>{"PHE"});
    insertResidueAndAssociateWithResidueSet_(phenylalanine, natural20 );
    
    Residue* glycine = new Residue ( "Glycine", "Gly", "G", EmpiricalFormula( "C2H5NO2"), 2.35, 9.78, -1.0, 0.00, 881.17, 0.92, set<std::string>{"GLY"} );
    insertResidueAndAssociateWithResidueSet_(glycine, natural20 );
    
    Residue* histidin = new Residue ( "Histidine", "His", "H", EmpiricalFormula( "C6H9N3O2"), 1.80, 9.33, 6.04, 927.84, 881.27, -0.19, set<std::string>{"HIS"});
    insertResidueAndAssociateWithResidueSet_(histidin,  natural20);

    Residue* isoleucine = new Residue ( "Isoleucine", "Ile", "I", EmpiricalFormula( "C6H13NO2"), 2.32, 9.76, -1.0, 0.00, 880.99, -1.17, set<std::string>{"ILE"});
    insertResidueAndAssociateWithResidueSet_(isoleucine, isoleucine_sets);
      
    Residue* lysine = new Residue ( "Lysine", "Lys", "K", EmpiricalFormula( "C6H14N2O2"), 2.16, 9.06, 10.54, 926.74, 880.06, -0.71, set<std::string>{ "LYS"});
    lysine->addLossName("ammonia");
    lysine->addLossFormula(EmpiricalFormula("NH3"));
    insertResidueAndAssociateWithResidueSet_(lysine, natural20 );
	
    Residue* leucine = new Residue ( "Leucine", "Leu", "L", EmpiricalFormula( "C6H13NO2"), 2.33, 9.74, -1.0, 0.00, 881.88, -0.09, set<std::string>{ "LEU"});
    insertResidueAndAssociateWithResidueSet_(leucine, leucine_sets  );
	
    Residue* methionine = new Residue ( "Methionine", "Met", "M", EmpiricalFormula( "C5H11NO2S"), 2.13, 9.28, -1.0, 830.0, 881.38, 0.30, set<std::string>{ "MET"});
    insertResidueAndAssociateWithResidueSet_(methionine, natural20 );
    
    Residue* asparagine = new Residue ( "Asparagine", "Asn", "N", EmpiricalFormula( "C4H8N2O3"), 2.14, 8.72, -1.0, 864.94, 881.18, 1.56, set<std::string>{ "ASN"});
    asparagine->addLossName("ammonia");
    asparagine->addLossFormula(EmpiricalFormula("NH3"));
    insertResidueAndAssociateWithResidueSet_(asparagine, natural20);
	
    Residue* proline = new Residue ( "Proline", "Pro", "P", EmpiricalFormula( "C5H9NO2"), 1.95, 10.64, -1.0, 0.00, 881.25, 11.75, set<std::string>{ "PRO"});
    insertResidueAndAssociateWithResidueSet_(proline, natural20 );
	
    Residue* glutamine = new Residue ( "Glutamine", "Gln", "Q", EmpiricalFormula( "C5H10N2O3"), 2.17, 9.13, -1.0, 865.25, 881.50, 4.10, set<std::string>{ "GLN"});
    glutamine->addLossName("ammonia");
    glutamine->addLossFormula(EmpiricalFormula("NH3"));
    glutamine->addNTermLossName("water");
    glutamine->addNTermLossFormula(EmpiricalFormula("H2O"));
    insertResidueAndAssociateWithResidueSet_(glutamine, natural20 );
	
    Residue* arginine = new Residue ( "Arginine", "Arg", "R", EmpiricalFormula( "C6H14N4O2"), 1.82, 8.99, 12.48, 1000.0, 882.98, 6.28, set<std::string>{ "ARG"});
    arginine->addLossName("ammonia");
    arginine->addLossFormula(EmpiricalFormula("NH3"));
    arginine->addLossName("");
    arginine->addLossFormula(EmpiricalFormula("NHCNH"));
    arginine->addLossName("");
    arginine->addLossFormula(EmpiricalFormula("CONH2"));	  
    insertResidueAndAssociateWithResidueSet_(arginine, natural20 );
	
    Residue* selenocysteine = new Residue ( "Selenocysteine", "Sec", "U", EmpiricalFormula( "C3H7NO2Se"), 0.00, 0.00, 5.73, 0.00, 880.99, 0.12, set<std::string>{ "SEC"});
    insertResidueAndAssociateWithResidueSet_(selenocysteine, non_canonical);
    
    Residue* serine = new Residue ( "Serine", "Ser", "S", EmpiricalFormula( "C3H7NO3"), 2.19, 9.21, -1.0, 775.0, 881.08, 0.98, set<std::string>{ "SER"});
    serine->addLossName("water");
    serine->addLossFormula(EmpiricalFormula("H2O"));
    insertResidueAndAssociateWithResidueSet_(serine, natural20 );
	
    Residue* threonine = new Residue ( "Threonine", "Thr", "T", EmpiricalFormula( "C4H9NO3"), 2.09, 9.10, -1.0, 780.0, 881.14, 1.21, set<std::string>{ "THR"});
    threonine->addLossName("water");
    threonine->addLossFormula(EmpiricalFormula("H2O"));
    insertResidueAndAssociateWithResidueSet_(threonine, natural20 );
	
    Residue* valine = new Residue ( "Valine", "Val", "V", EmpiricalFormula( "C5H11NO2"), 2.39, 9.74, -1.0, 0.0, 881.17, -0.90, set<std::string>{ "VAL"});
    insertResidueAndAssociateWithResidueSet_(valine, natural20 );

    Residue* tryptophan = new Residue ( "Tryptophan", "Trp", "W", EmpiricalFormula( "C11H12N2O2"), 2.46, 9.41, -1.0, 909.53, 881.31, 0.10, set<std::string>{ "TRP"});
    insertResidueAndAssociateWithResidueSet_(tryptophan, natural20 );

    Residue* tyrosine = new Residue ( "Tyrosine", "Tyr", "Y", EmpiricalFormula( "C9H11NO3"), 2.20, 9.21, 10.46, 790.0, 881.20, -0.38, set<std::string>{ "TYR" });
    insertResidueAndAssociateWithResidueSet_(tyrosine, natural20 );

    Residue* pyrrolysine = new Residue ( "Pyrrolysine", "Pyr", "O", EmpiricalFormula( "C12H21N3O3"), 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, set<std::string>{ "PYR"});
    insertResidueAndAssociateWithResidueSet_( pyrrolysine, non_canonical);
	
    Residue* asparagine_aspartate = new Residue ( "Asparagine/Aspartate", "Asx", "B", EmpiricalFormula(""), 0.00, 0.00, -1.0, 0.00, 0.00, 0.00, set<std::string>{ "ASX" });
    insertResidueAndAssociateWithResidueSet_( asparagine_aspartate , ambiguous);
	
    Residue* glutamine_glutamate = new Residue ( "Glutamine/Glutamate", "Glx", "Z", EmpiricalFormula(""), 0.00, 0.00, -1.0, 0.00, 0.00, 0.00, set<std::string>{ "GLX"});
    insertResidueAndAssociateWithResidueSet_(glutamine_glutamate, ambiguous );
	
    Residue* isoleucine_leucine = new Residue ( "Isoleucine/Leucine", "Xle", "J", EmpiricalFormula( "C6H13NO2"), 0.00, 0.00, -1.0, 0.00, 880.99, -1.17, set<std::string>{ "XLE"});
    insertResidueAndAssociateWithResidueSet_( isoleucine_leucine, ambiguous);

    Residue* unspecified_unknown = new Residue ( "Unspecified/Unknown", "Xaa", "X", EmpiricalFormula(""), 0.00, 0.00, -1.0, 0.00, 0.00, 0.00, set<std::string>{ "XAA", "Unk"});
    insertResidueAndAssociateWithResidueSet_(unspecified_unknown, unknown );
  }
  
  void ResidueDB::insertResidueAndAssociateWithResidueSet_(Residue* res_ptr, const StringList& residue_sets)
  {    
    for (const std::string& s : residue_sets)
    {
      res_ptr->addResidueSet(s);
      residue_sets_.insert(s);
    }
        
    for (const std::string& s : res_ptr->getResidueSets())
    {
      residues_by_set_[s].insert(res_ptr);
    }

    const_residues_.insert(res_ptr);
    residue_by_one_letter_code_[static_cast<unsigned char>(res_ptr->getOneLetterCode()[0])] = res_ptr;

    addResidueNames_(res_ptr);
   }

  const set<std::string> ResidueDB::getResidueSets() const
  {
    set<std::string> rs;
    #pragma omp critical (ResidueDB)
    {
      rs = residue_sets_; 
    }
    return rs;
  }

  void ResidueDB::addModifiedResidueNames_(const Residue* r) const
  {
    // all modification names (empty ones are skipped below)
    const ResidueModification* mod = r->getModification();
    vector<std::string> mod_names{mod->getId(), mod->getFullName(), mod->getFullId()}; // ID is only set for user-defined mods
    mod_names.insert(mod_names.end(), mod->getSynonyms().begin(), mod->getSynonyms().end());

    // index the residue under its name and all synonyms, combined with every modification name
    auto addName = [&](const std::string& n)
    {
      if (n.empty()) return;
      for (const std::string& m : mod_names)
      {
        if (m.empty()) continue;
        residue_mod_names_[n][m] = r;
      }
    };
    addName(r->getName());
    for (const std::string& s : r->getSynonyms())
    {
      addName(s);
    }
  }

  void ResidueDB::addResidueNames_(const Residue* r)
  {
    // add name to residue_names_
    residue_names_[r->getName()] = r;

    // add tree letter code to residue_names_
    if (!r->getThreeLetterCode().empty())
    {
      residue_names_[r->getThreeLetterCode()] = r;
    }

    // add one letter code to residue_names_
    if (!r->getOneLetterCode().empty())
    {
      residue_names_[r->getOneLetterCode()] = r;
    }

    // add all synonyms to residue_names_
    for (const std::string& s : r->getSynonyms())
    {
      if (!s.empty())
      {
        residue_names_[s] = r;
      }
    }
  }

  const Residue* ResidueDB::getModifiedResidue(const std::string& modification) const
  {
    // throws if modification is not part of ModificationsDB
    const ResidueModification* mod = ModificationsDB::getInstance()->getModification(modification, "", ResidueModification::ANYWHERE);
    auto r = getResidue(mod->getOrigin());
    return getModifiedResidue(r, mod->getFullId());
  }

  const Residue* ResidueDB::getModifiedResidue(const Residue* residue, const std::string& modification) const
  {
    OPENMS_PRECONDITION(!modification.empty(), "Modification cannot be empty")
    // search if the mod already exists
    const std::string & res_name = residue->getName();
    const Residue* res{};
    bool residue_found(true), mod_found(true);
    #pragma omp critical (ResidueDB)
    {
      // A residue seen before is in residue_mod_names_; an unmodified one only in residue_names_.
      // If the residue itself is unknown, we will throw (see below).
      const auto rm_entry = residue_mod_names_.find(res_name);
      const auto* cached_mods = (rm_entry != residue_mod_names_.end()) ? &rm_entry->second : nullptr;
      residue_found = cached_mods != nullptr || residue_names_.contains(res_name);

      if (residue_found)
      {
        const ResidueModification* mod{};
        try
        {
          static const ModificationsDB* mdb = ModificationsDB::getInstance();
          // terminal modifications have the format "MOD_NAME ([Protein ]{N|C}-term RESIDUE_NAME)"
          ResidueModification::TermSpecificity term = ResidueModification::ANYWHERE;
          if (StringUtils::hasSubstring(modification, "-term "))
          {
            if (StringUtils::hasSubstring(modification, "Protein N-term")) term = ResidueModification::PROTEIN_N_TERM;
            else if (StringUtils::hasSubstring(modification, "Protein C-term")) term = ResidueModification::PROTEIN_C_TERM;
            else if (StringUtils::hasSubstring(modification, "N-term")) term = ResidueModification::N_TERM;
            else if (StringUtils::hasSubstring(modification, "C-term")) term = ResidueModification::C_TERM;
            else term = ResidueModification::NUMBER_OF_TERM_SPECIFICITY; // no lookup, mod stays nullptr
          }
          if (term != ResidueModification::NUMBER_OF_TERM_SPECIFICITY)
          {
            mod = mdb->getModification(modification, residue->getOneLetterCode(), term);
          }
        }
        catch (...)
        {
          mod_found = false;
        }
        // e.g. a name with "-term " but neither N-term nor C-term: no lookup was done
        if (mod == nullptr)
        {
          mod_found = false;
        }

        if (mod_found)
        {
          res = findOrCreateModifiedResidue_(res_name, cached_mods, mod);
        }
      }
    }

    // throwing (uncaught) exceptions needs to happen outside of critical section (see OpenMP reference manual)
    if (!residue_found)
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Residue not found: ", res_name);
    }
    else if (!mod_found)
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Modification not found: ", modification);
    }
    
    return res;
  }

  const Residue* ResidueDB::getModifiedResidue(const Residue* residue, const ResidueModification* mod) const
  {
    OPENMS_PRECONDITION(mod != nullptr, "Mod cannot be nullptr")
    OPENMS_PRECONDITION(mod->getTermSpecificity() == ResidueModification::ANYWHERE, "Mod's term specificity needs to be ANYWHERE to attach it to Residues");
    OPENMS_PRECONDITION(mod->getOrigin() == residue->getOneLetterCode()[0], "Mod's AA origin needs to match residues one-letter-code");
    // search if the mod already exists
    const std::string & res_name = residue->getName();
    const Residue* res{};
    bool residue_found(true);
    #pragma omp critical (ResidueDB)
    {
      // A residue seen before is in residue_mod_names_; an unmodified one only in residue_names_.
      // If the residue itself is unknown, we will throw (see below).
      const auto rm_entry = residue_mod_names_.find(res_name);
      const auto* cached_mods = (rm_entry != residue_mod_names_.end()) ? &rm_entry->second : nullptr;
      residue_found = cached_mods != nullptr || residue_names_.contains(res_name);

      if (residue_found && mod != nullptr)
      {
        res = findOrCreateModifiedResidue_(res_name, cached_mods, mod);
      }
    }

    // throwing (uncaught) exceptions needs to happen outside of critical section (see OpenMP reference manual)
    if (!residue_found)
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Residue not found: ", res_name);
    }
    
    return res;
  }
}
