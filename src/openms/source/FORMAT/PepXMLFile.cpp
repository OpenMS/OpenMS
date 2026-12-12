// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow, Hendrik Weisser $
// $Authors: Chris Bielow, Hendrik Weisser $
// --------------------------------------------------------------------------

#include <boost/regex.hpp>
#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/CHEMISTRY/Residue.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/FORMAT/PepXMLFile.h>
#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/KERNEL/MSExperiment.h>

#include <OpenMS/CHEMISTRY/ElementDB.h>
#include <OpenMS/CHEMISTRY/ModificationsDB.h>
#include <OpenMS/CHEMISTRY/ResidueDB.h>
#include <OpenMS/CHEMISTRY/ProteaseDB.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/SYSTEM/File.h>
#include <OpenMS/METADATA/ProteinRunReferences.h>
#include <OpenMS/SYSTEM/PathUtils.h>

#include <algorithm>
#include <fstream>
#include <initializer_list>

using namespace std;

namespace OpenMS
{
  namespace
  {
    /// "'a', 'b', ..." for error messages (only the first few names are listed)
    std::string quotedList(const std::vector<std::string>& names)
    {
      if (names.empty()) return "none";
      const Size max_listed = 10;
      std::vector<std::string> listed(names.begin(), names.begin() + std::min(names.size(), max_listed));
      std::string result = "'" + ListUtils::concatenate(listed, "', '") + "'";
      if (names.size() > max_listed) result += ", ... (" + StringUtils::toStr(names.size()) + " in total)";
      return result;
    }

    /// Can terminal modification @p mod be at a terminus whose residue is @p residue ('?' for unknown)?
    /// Modifications of a particular terminal residue (e.g. 'Gln->pyro-Glu (N-term Q)') can only be there.
    bool fitsTerminalResidue(const ResidueModification& mod, char residue)
    {
      const char origin = mod.getOrigin();
      return origin == 'X' || origin == '\0' || residue == '?' || origin == residue;
    }

    /// Is a peptide with @p evidences at a protein N-terminus (@p n_term) or C-terminus? 1: yes (according to some
    /// evidence), 0: no (all evidences give the neighbouring residue), -1: unknown.
    /// A preceding 'M' counts as unknown: it may be the initiator methionine, which search engines (e.g. MSFragger)
    /// and OpenMS' PeptideIndexer report as the preceding residue of a protein N-terminal peptide after its removal.
    int atProteinTerminus(const std::vector<PeptideEvidence>& evidences, bool n_term)
    {
      bool unknown = evidences.empty();
      for (const PeptideEvidence& pe : evidences)
      {
        const char aa = n_term ? pe.getAABefore() : pe.getAAAfter();
        if (aa == '-' || aa == (n_term ? PeptideEvidence::N_TERMINAL_AA : PeptideEvidence::C_TERMINAL_AA))
        {
          return 1;
        }
        unknown = unknown || aa == PeptideEvidence::UNKNOWN_AA || (n_term && aa == 'M');
      }
      return unknown ? -1 : 0;
    }

    /// Is @p mod a protein-terminal modification?
    bool isProteinTerminal(const ResidueModification& mod)
    {
      return mod.getTermSpecificity() == ResidueModification::PROTEIN_N_TERM ||
             mod.getTermSpecificity() == ResidueModification::PROTEIN_C_TERM;
    }
  }

  std::string PepXMLFile::AminoAcidModification::toUnimodLikeString() const
  {
    std::string desc;
    if (massdiff_ >= 0)
    {
      desc += "+" + StringUtils::toStr(massdiff_);
    }
    else
    {
      desc +=StringUtils::toStr(massdiff_);
    }

    if (!aminoacid_.empty() || !terminus_.empty())
    {
      desc += " (";
      if (!terminus_.empty())
      {
        if (is_protein_terminus_)
        {
          desc += "Protein ";
        }
        {
          std::string t = terminus_;
          desc += StringUtils::toUpper(t) + "-term";
        }
        if (!aminoacid_.empty())
        {
          desc += " ";
        }
      }
      if (!aminoacid_.empty())
      {
        std::string a = aminoacid_;
        desc += StringUtils::toUpper(a);
      }
      desc += ")";
    }
    return desc;
  }

  const std::string& PepXMLFile::AminoAcidModification::getDescription() const
  {
    return registered_mod_->getFullId();
  }

  bool PepXMLFile::AminoAcidModification::isVariable() const
  {
    return is_variable_;
  }

  double PepXMLFile::AminoAcidModification::getMass() const
  {
    return mass_;
  }

  double PepXMLFile::AminoAcidModification::getMassDiff() const
  {
    return massdiff_;
  }

  const std::string& PepXMLFile::AminoAcidModification::getTerminus() const
  {
    return terminus_;
  }

  const std::string& PepXMLFile::AminoAcidModification::getAminoAcid() const
  {
    return aminoacid_;
  }

  const ResidueModification* PepXMLFile::AminoAcidModification::getRegisteredMod() const
  {
    return registered_mod_;
  }

  const vector<std::string>& PepXMLFile::AminoAcidModification::getErrors() const
  {
    return errors_;
  }

  const ResidueModification*
  PepXMLFile::AminoAcidModification::lookupModInPreferredMods_(const vector<const ResidueModification*>& preferred_mods,
                                                       const std::string& aminoacid,
                                                       double massdiff,
                                                       const std::string& description,
                                                       const ResidueModification::TermSpecificity term_spec,
                                                       double tolerance)
  {
    for (const auto& pref_mod : preferred_mods)
    {
      if (description == pref_mod->getFullId())
      {
        return pref_mod;
      }
    }
    for (const auto& pref_mod : preferred_mods)
    {
      if ((aminoacid.empty() || aminoacid[0] == pref_mod->getOrigin()) &&
      (term_spec == ResidueModification::NUMBER_OF_TERM_SPECIFICITY || term_spec == pref_mod->getTermSpecificity()))
      {
        if (fabs(massdiff - pref_mod->getDiffMonoMass()) < tolerance)
        {
          return pref_mod;
        }
      }
    }
    return nullptr;
  }

  PepXMLFile::AminoAcidModification::AminoAcidModification(
      const std::string& aminoacid, const std::string& massdiff, const std::string& mass,
      std::string variable, const std::string& description, std::string terminus, const std::string& protein_terminus,
      const vector<const ResidueModification*>& preferred_fixed_mods,
      const vector<const ResidueModification*>& preferred_var_mods,
      double tolerance)
  {
    if (aminoacid.empty() && terminus.empty())
    {
      throw Exception::MissingInformation(__FILE__,
                                          __LINE__,
                                          OPENMS_PRETTY_FUNCTION,
                                          "Either terminus or amino acid origin or both needs to be set.");
    }

    aminoacid_ = aminoacid;
    massdiff_ = StringUtils::toDouble(massdiff);
    mass_ = StringUtils::toDouble(mass);
    is_variable_ = StringUtils::toLower(variable) == "y";
    description_ = description;
    registered_mod_ = nullptr;
    terminus_ = StringUtils::toLower(terminus);
    is_protein_terminus_ = false;
    term_spec_ = ResidueModification::NUMBER_OF_TERM_SPECIFICITY;

    if (terminus_ == "nc")
    {
      errors_.emplace_back("Warning: value 'nc' for aminoacid terminus not supported."
                    "The modification will be parsed as an unrestricted modification.");
    }

    if (aminoacid_.size() > 1)
    {
      errors_.emplace_back("Warning: Single modification specified for multiple amino acids. This is not supported."
                           "Please split them into one modification per amino acid. Proceeding with first AA...");
    }

    // BIG NOTE: According to the pepXML schema specification, protein terminus is either "c" or "n" if set.
    // BUT: Many tools will put "Y" or "N" there in conjunction with the terminus attribute.
    // Unfortunately there is an overlap for the letter "n". We will try to handle both based on upper/lower case:
    std::string protein_terminus_lower = protein_terminus;
    protein_terminus_lower = StringUtils::toLower(protein_terminus_lower);

    if (protein_terminus_lower == "y")
    {
      is_protein_terminus_ = true;
    }
    else if (protein_terminus_lower == "c")
    {
      is_protein_terminus_ = true;
      terminus_ = protein_terminus_lower; // protein_terminus takes precedence. I would assume they are the same
    }
    else if (protein_terminus == "n")
    {
      is_protein_terminus_ = true;
      terminus_ = protein_terminus;
    }
    else if (protein_terminus == "N")
    {
      is_protein_terminus_ = false;
    }

    // Now set our internal enum based on the inferred values
    if (terminus_ == "n")
    {
      if (is_protein_terminus_)
      {
        term_spec_ = ResidueModification::PROTEIN_N_TERM;
      }
      else
      {
        term_spec_ = ResidueModification::N_TERM;
      }
    }
    else if (terminus_ == "c")
    {
      if (is_protein_terminus_)
      {
        term_spec_ = ResidueModification::PROTEIN_C_TERM;
      }
      else
      {
        term_spec_ = ResidueModification::C_TERM;
      }
    }

    if (mass_ == massdiff_)
    {
      errors_.emplace_back("Warning: For modification with mass " + mass + ", mass == massdiff. This is wrong. "
       "Please report it to the maintainer of the tool that wrote the pepXML. OpenMS will try to calculate it manually, assuming massdiff is correct.");
      if (term_spec_ == ResidueModification::N_TERM || term_spec_ == ResidueModification::PROTEIN_N_TERM)
      {
        mass_ = massdiff_ + Residue::getInternalToNTerm().getMonoWeight();
      }
      else if (term_spec_ == ResidueModification::C_TERM || term_spec_ == ResidueModification::PROTEIN_C_TERM)
      {
        mass_ = massdiff_ + Residue::getInternalToCTerm().getMonoWeight();
      }
      else
      {
        mass_ = massdiff_ + ResidueDB::getInstance()->getResidue(aminoacid_)->getMonoWeight(Residue::ResidueType::Internal);
      }
    }

    if (isVariable())
    {
      registered_mod_ = lookupModInPreferredMods_(preferred_var_mods, aminoacid_, massdiff_,
                                                  description_, term_spec_, tolerance);
    }
    else
    {
      registered_mod_ = lookupModInPreferredMods_(preferred_fixed_mods, aminoacid_, massdiff_,
                                                  description_, term_spec_, tolerance);
    }
    //TODO push another warning if not found?

    if (registered_mod_ == nullptr)
    {
      // check if the modification is uniquely defined through its description (if given):
      if (!description.empty())
      {
        try
        {
          registered_mod_ = ModificationsDB::getInstance()->getModification(description, aminoacid, term_spec_);
        }
        catch (Exception::BaseException&)
        {
          errors_.emplace_back("Modification '" + description_ + "' of residue '" + aminoacid_ +
                               "' could not be matched. Trying by modification mass.");
        }
      }
      else
      {
        errors_.emplace_back("No modification description given. Trying to define by modification mass.");
      }
    }

    if (registered_mod_ == nullptr)
    {
      //TODO differentiate between integer and non-integer masses like in AASequence?
      // Are there non-integer masses in the header of PepXML?
      std::vector<const ResidueModification*> mods;
      // if terminus was not specified
      if (term_spec_ == ResidueModification::NUMBER_OF_TERM_SPECIFICITY) // try least specific search first
      {
        ModificationsDB::getInstance()->searchModificationsByDiffMonoMassSorted(
            mods, massdiff_, mod_tol_, aminoacid_, ResidueModification::ANYWHERE);
      }
      if (mods.empty())
      {
        // for unknown terminus it looks for everything, otherwise just for the specific terminus
        // TODO we might also need to search for Protein-X-Term in case of X-Term
        //  since some tools seem to forget to annotate
        ModificationsDB::getInstance()->searchModificationsByDiffMonoMassSorted(
            mods, massdiff_, mod_tol_, aminoacid_, term_spec_);
      }
      if (!mods.empty())
      {
        registered_mod_ = mods[0];
        if (mods.size() > 1)
        {
          std::string mod_str = mods[0]->getFullId();
          for (const auto& m : mods)
          {
            mod_str += ", " + m->getFullId();
          }
          errors_.emplace_back("Modification '" + StringUtils::toStr(mass_) + "' is not uniquely defined by the given data. Using '" +
                               mods[0]->getFullId() + "' to represent any of '" + mod_str + "'.");
        }
      }
      // If we could not find a registered mod in our DB, create and register it. This will be used later for lookup in the sequences.
      else if (massdiff_ != 0)
      {
        // r will be nullptr if not found. The next line handles it.
        const Residue* r = ResidueDB::getInstance()->getResidue(aminoacid_[0]);
        //TODO check if it is better to create from mass or massdiff
        registered_mod_ = ResidueModification::createUnknownFromMassString(ResidueModification::getDiffMonoMassString(massdiff_),
                                                                                 massdiff_,
                                                                                 true,
                                                                                 term_spec_,
                                                                                 r);

        //Modification unknown, but trying to continue as we want to be able to read the rest despite
        // of the modifications but warning this will fail downstream
        errors_.emplace_back(
            "Modification '" + StringUtils::toStr(mass_) + "/delta " + StringUtils::toStr(massdiff_) +
            "' is unknown. Resuming with '" + registered_mod_->getFullId() +
            "', which could lead to failures using the data downstream.");
      }
    }
  }

  PepXMLFile::PepXMLFile() :
    XMLHandler("", "1.12"),
    XMLFile("/SCHEMAS/pepXML_v114.xsd", "1.14"),
    proteins_(nullptr),
    peptides_(nullptr),
    lookup_(nullptr),
    scan_map_(),
    analysis_summary_(false),
    keep_native_name_(false),
    search_score_summary_(false),
    preferred_fixed_modifications_({}),
    preferred_variable_modifications_({})
  {
    const ElementDB* db = ElementDB::getInstance();
    hydrogen_ = *db->getElement("Hydrogen");
  }

  const double PepXMLFile::mod_tol_ = 0.002;
  const double PepXMLFile::xtandem_artificial_mod_tol_ = 0.0005; // according to cpp in some old version of xtandem somehow very small fixed modification (electron mass?) gets annotated by X!Tandem. Don't add them as they interfere with other modifications.

  PepXMLFile::~PepXMLFile() = default;

  void PepXMLFile::store(const std::string& filename, std::vector<ProteinIdentification>& protein_ids, PeptideIdentificationList& peptide_ids, const std::string& mz_file, const std::string& mz_name, bool peptideprophet_analyzed, double rt_tolerance)
  {
    // every peptide identification needs its protein identification run: fail before the file is opened
    ProteinRunReferences::check(protein_ids, peptide_ids);

    ofstream f(to_path(filename));
    if (!f)
    {
      throw Exception::UnableToCreateFile(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename);
    }

    std::string search_engine_name;
    ProteinIdentification::SearchParameters search_params;
    if (!protein_ids.empty())
    {
      if (protein_ids.size() > 1)
      {
        warning(STORE, "More than one protein identification defined; only first search parameters are written into pepXML; search engine must be the same.");
      }
      search_params = protein_ids.begin()->getSearchParameters();
      if (protein_ids.begin()->getSearchEngine() == "XTandem")
      {
        search_engine_name = "X! Tandem";
      }
      else if (protein_ids.begin()->getSearchEngine() == "Mascot")
      {
        search_engine_name = "MASCOT";
      }
      else
      {
        search_engine_name = protein_ids.begin()->getSearchEngine();
        //Comet writes "Comet" in pep.xml, so this is ok
      }
    }

    f.precision(writtenDigits<double>(0.0));
    std::string raw_data;
    std::string base_name;
    SpectrumMetaDataLookup lookup;
    lookup.rt_tolerance = rt_tolerance;

    // The mz-File (if given)
    if (!mz_file.empty())
    {
      base_name = File::stemName(mz_file);
      raw_data = FileTypes::typeToName(FileHandler::getTypeByFileName(mz_file));

      PeakMap experiment;
      FileHandler fh;
      fh.loadExperiment(mz_file, experiment, {}, ProgressLogger::NONE, false, false);
      lookup.readSpectra(experiment.getSpectra());
    }
    else
    {
      base_name = File::stemName(filename);
      raw_data = "mzML";
    }
    // mz_name is input from IDFileConverter for 'base_name' attribute, only necessary if different from 'mz_file'.
    if (!mz_name.empty())
    {
      base_name = mz_name;
    }
    if (StringUtils::hasSubstring(base_name, ".")) // spectrum query name is split by dot, otherwise correct charge can not be read.
    {
      replace(base_name.begin(), base_name.end(), '.', '_');
    }

    f << R"(<?xml version="1.0" encoding="UTF-8"?>)" << "\n";
    f << R"(<msms_pipeline_analysis date="2007-12-05T17:49:46" xmlns="http://regis-web.systemsbiology.net/pepXML" xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance" xsi:schemaLocation="http://sashimi.sourceforge.net/schema_revision/pepXML/pepXML_v117.xsd" summary_xml=".xml">)" << "\n";
    // 'search_engine' belongs to 'search_summary' below; 'msms_run_summary' has no such attribute
    f << "<msms_run_summary base_name=\"" << base_name << R"(" raw_data_type="raw" raw_data=".)" << raw_data << "\">" << "\n";
    std::string enzyme_name = search_params.digestion_enzyme.getName();
    f << "\t<sample_enzyme name=\"";
    f << StringUtils::toLower(enzyme_name) << "\">" << "\n";
    std::string cut, no_cut;
    // 'unspecific cleavage' cuts after every residue (RegEx "(?<=[A-Z])"); the regex parsing
    // below would read that as a single-residue rule cutting only after alanine ('A', the first
    // of the two unrelated letters in the character class), which is schema-valid but wrong.
    const bool unspecific_cleavage = (enzyme_name == "unspecific cleavage");
    if (!unspecific_cleavage && !search_params.digestion_enzyme.getRegEx().empty())
    {
      vector<std::string> sub_regex;
      StringUtils::split(search_params.digestion_enzyme.getRegEx(), ")", sub_regex);
      boost::match_results<std::string::const_iterator> results;
      static const boost::regex e("(.*?)([A-Z]+)(.*?)");
      if (boost::regex_match(sub_regex[0], results, e))
      {
        cut = results[2];
      }
      if (sub_regex.size() > 1 && StringUtils::hasSubstring(sub_regex[1], "!P"))
      {
        no_cut = "P";
      }
    }
    // an enzyme without cleavage rules (e.g. the default 'unknown_enzyme', or 'unspecific
    // cleavage', which has no single cleavage residue to express as 'cut') has nothing to cut
    // after; pepXML allows a 'sample_enzyme' without 'specificity', but not an empty 'cut'
    if (!cut.empty())
    {
      f << "\t\t<specificity cut=\"" << cut << "\"";
      if (!no_cut.empty())
      {
        f << " no_cut=\"" << no_cut << "\"";
      }
      f << R"( sense="C"/>)" << "\n";
    }
    f << "\t</sample_enzyme>" << "\n";

    f << "\t<search_summary base_name=\"" << base_name;
    f << "\" search_engine=\"" << search_engine_name;
    f << "\" precursor_mass_type=\"";
    if (search_params.mass_type == ProteinIdentification::PeakMassType::MONOISOTOPIC)
    {
      f << "monoisotopic";
    }
    else
    {
      f << "average";
    }
    f << "\" fragment_mass_type=\"";
    if (search_params.mass_type == ProteinIdentification::PeakMassType::MONOISOTOPIC)
    {
      f << "monoisotopic";
    }
    else
    {
      f << "average";
    }
    f << R"(" out_data_type="" out_data="" search_id="1">)" << "\n";
    f << "\t\t<search_database local_path=\"" << search_params.db << R"(" type="AA"/>)" << "\n";


    // register modifications: those of all peptide hits (all of them are written, not only the best ones),
    // by full ID; the declarations below give their masses and tell fixed from variable ones
    std::map<std::string, const ResidueModification*> aa_mods, n_term_mods, c_term_mods;
    // the modifications found at the sites of each kind ("" for an unmodified site), see 'variableFlag' below
    std::map<char, std::set<std::string>> residue_site_mods;
    std::set<std::string> n_term_site_mods, c_term_site_mods;
    for (const PeptideIdentification& pep : peptide_ids)
    {
      for (const PeptideHit& hit : pep.getHits())
      {
        const AASequence& seq = hit.getSequence();
        if (seq.hasNTerminalModification())
        {
          n_term_mods[seq.getNTerminalModification()->getFullId()] = seq.getNTerminalModification();
        }
        n_term_site_mods.insert(seq.hasNTerminalModification() ? seq.getNTerminalModification()->getFullId() : "");
        if (seq.hasCTerminalModification())
        {
          c_term_mods[seq.getCTerminalModification()->getFullId()] = seq.getCTerminalModification();
        }
        c_term_site_mods.insert(seq.hasCTerminalModification() ? seq.getCTerminalModification()->getFullId() : "");
        for (Size i = 0; i != seq.size(); ++i)
        {
          const std::string& code = seq[i].getOneLetterCode();
          if (seq[i].isModified())
          {
            aa_mods[seq[i].getModification()->getFullId()] = seq[i].getModification();
          }
          if (!code.empty())
          {
            residue_site_mods[code[0]].insert(seq[i].isModified() ? seq[i].getModification()->getFullId() : "");
          }
        }
      }
    }

    // write modifications definitions
    // <aminoacid_modification aminoacid="C" massdiff="+58.01" mass="161.014664" variable="Y" binary="N" description="Carboxymethyl (C)"/>
    // The "variable" attribute tells fixed (static, "N") from variable ("Y") modifications (issue #2096).
    // "N" states that only the modified form of a site occurs in the file, and readers (PepXMLFile::load,
    // LuciPHOr2) put such a modification on every site that a hit leaves unmodified, or take a site that
    // carries another modification for one with the fixed one (LuciPHOr2). A modification is therefore
    // written as fixed only if the search parameters list it as fixed AND it is the only modification found
    // at its sites ('site_mods': all residues of its origin, or all N- or C-termini, in all hits). This
    // fails e.g. for hits of a further search run that did not use the modification (only the first run's
    // search parameters are written). All other modifications are variable, also those that the search
    // parameters do not list at all.
    auto variableFlag = [this, &search_params](const std::string& mod_full_id, const std::set<std::string>& site_mods)
    {
      if (!ListUtils::contains(search_params.fixed_modifications, mod_full_id))
      {
        return "Y";
      }
      if (site_mods.size() != 1)
      {
        warning(STORE, "Fixed modification '" + mod_full_id + "' is missing at some of its sites in the peptide hits (they are unmodified or carry another modification); it is written as a variable modification.");
        return "Y";
      }
      return "N";
    };

    for (const auto& [full_id, mod] : aa_mods)
    {
      // compute mass of modified residue
      EmpiricalFormula ef = ResidueDB::getInstance()->getResidue(mod->getOrigin())->getFormula(Residue::Internal);
      ef += mod->getDiffFormula();

      f << "\t\t"
        << "<aminoacid_modification aminoacid=\"" << mod->getOrigin()
        << "\" massdiff=\"" << precisionWrapper(mod->getDiffMonoMass()) << "\" mass=\""
        << precisionWrapper(ef.getMonoWeight())
        << "\" variable=\"" << variableFlag(full_id, residue_site_mods[mod->getOrigin()])
        << R"(" binary="N" description=")" << full_id << "\"/>"
        << "\n";
    }

    // "mass" is the mass of the modified terminus, as "mod_nterm_mass"/"mod_cterm_mass" of the hits below;
    // "protein_terminus" tells modifications that can only be at a protein terminus
    for (const auto& [full_id, mod] : n_term_mods)
    {
      f << "\t\t"
        << R"(<terminal_modification terminus="n" massdiff=")" << precisionWrapper(mod->getDiffMonoMass())
        << "\" mass=\"" << precisionWrapper(Residue::getInternalToNTerm().getMonoWeight() + mod->getDiffMonoMass())
        << "\" variable=\"" << variableFlag(full_id, n_term_site_mods) << R"(" description=")" << full_id
        << "\" protein_terminus=\"" << (mod->getTermSpecificity() == ResidueModification::PROTEIN_N_TERM ? "n" : "")
        << "\"/>" << "\n";
    }

    for (const auto& [full_id, mod] : c_term_mods)
    {
      f << "\t\t"
        << R"(<terminal_modification terminus="c" massdiff=")" << precisionWrapper(mod->getDiffMonoMass())
        << "\" mass=\"" << precisionWrapper(Residue::getInternalToCTerm().getMonoWeight() + mod->getDiffMonoMass())
        << "\" variable=\"" << variableFlag(full_id, c_term_site_mods) << R"(" description=")" << full_id
        << "\" protein_terminus=\"" << (mod->getTermSpecificity() == ResidueModification::PROTEIN_C_TERM ? "c" : "")
        << "\"/>" << "\n";
    }

    f << "\t</search_summary>" << "\n";
    if (peptideprophet_analyzed)
    {
      f << "\t<analysis_timestamp analysis=\"peptideprophet\" time=\"2007-12-05T17:49:52\" id=\"1\"/>" << "\n";
    }

    // Writes a "search_score" with the value of the first of 'keys' that is set (and not empty) as meta value of 'hit'.
    // Writes nothing if there is none, as an empty "value" attribute cannot be read back (issue #10570).
    auto writeScoreFromMetaValue = [&f](const PeptideHit& hit, const std::string& name, std::initializer_list<const char*> keys)
    {
      for (const char* key : keys)
      {
        const std::string value = hit.getMetaValue(key).toString(); // empty if 'key' is not set
        if (!value.empty())
        {
          f << "\t\t\t<search_score" << " name=\"" << name << "\" value=\"" << value << "\"" << "/>\n";
          return true;
        }
      }
      return false;
    };

    // Scan index and scan number will be reconstructed if no spectrum lookup is possible to retrieve the values.
    // The scan index is generally zero-based and the scan number generally one-based.
    Int count(0);
    for (const PeptideIdentification& pep : peptide_ids)
    {
      if (pep.getHits().empty())
      {
        ++count;
        continue;
      }
      for (const PeptideHit& hit : pep.getHits())
      {
        const PeptideHit& h = hit;
        const AASequence& seq = h.getSequence();
        double precursor_neutral_mass = seq.getMonoWeight();

        int scan_index = count;
        int scan_nr = 0;

        if (lookup.empty())
        {
          if (pep.metaValueExists("RT_index")) // Setting metaValue "RT_index" in XTandemXMLFile in the case of X! Tandem.
          {
            scan_index = (Int)pep.getMetaValue("RT_index");
          }
          scan_nr = scan_index + 1;
        }
        else
        {
          if (pep.metaValueExists("spectrum_reference"))
          {
            //findByNativeID will fall back to RT lookup if none of the regexes registered in lookup can extract a meaningful ID or scan nr
            scan_index = lookup.findByNativeID(pep.getSpectrumReference());
          }
          else
          {
            scan_index = lookup.findByRT(pep.getRT());
          }

          SpectrumMetaDataLookup::SpectrumMetaData meta;
          lookup.getSpectrumMetaData(scan_index, meta);
          scan_nr = meta.scan_number;
        }
        // PeptideProphet requires this format for "spectrum" attribute (otherwise TPP parsing error)
        //  - see also the parser code if iProphet at http://sourceforge.net/p/sashimi/code/HEAD/tree/trunk/trans_proteomic_pipeline/src/Validation/InterProphet/InterProphetParser/InterProphetParser.cxx#l180
        //  strictly required attributes:
        //    - spectrum
        //    - assumed_charge
        //  optional attributes
        //    - retention_time_sec
        //    - swath_assay
        //    - experiment_label

        std::string spectrum_name = base_name + "." + scan_nr + "." + scan_nr + ".";
        if (pep.metaValueExists("pepxml_spectrum_name") && keep_native_name_)
        {
          spectrum_name = StringUtils::toStr(pep.getMetaValue("pepxml_spectrum_name"));
        }

        f << "\t<spectrum_query spectrum=\"" << spectrum_name << h.getCharge() << "\""
          << " start_scan=\"" << scan_nr << "\""
          << " end_scan=\"" << scan_nr << "\""
          << " precursor_neutral_mass=\"" << precisionWrapper(precursor_neutral_mass) << "\""
          << " assumed_charge=\"" << h.getCharge() << "\" index=\"" << scan_index << "\"";

        if (pep.hasRT())
        {
          f << " retention_time_sec=\"" << pep.getRT() << "\" ";
        }

        if (!pep.getExperimentLabel().empty())
        {
          f << " experiment_label=\"" << pep.getExperimentLabel() << "\" ";
        }

        // "swath_assay" is an optional parameter used for SWATH-MS mostly and
        // may be set for a PeptideIdentification
        //   note that according to the parsing rules of TPP, this needs to be
        //   "xxx:yyy" where xxx is any string and yyy is probably an integer
        //   indicating the Swath window
        if (pep.metaValueExists("swath_assay"))
        {
          f << " swath_assay=\"" << pep.getMetaValue("swath_assay") << "\" ";
        }
        // "status" is an attribute that may be target or decoy
        if (pep.metaValueExists("status"))
        {
          f << " status=\"" << pep.getMetaValue("status") << "\" ";
        }

        f << ">\n";
        f << "\t<search_result>" << "\n";

        const vector<PeptideEvidence>& pes = h.getPeptideEvidences();

        // select first one if multiple are present as "leader"
        PeptideEvidence pe;
        if (!h.getPeptideEvidences().empty())
        {
          pe = pes[0];
        }

        f << "\t\t<search_hit hit_rank=\"" << StringUtils::toStr(h.getRank() + 1) << "\" peptide=\"" // rank in pepXML is 1-based, 0-based in OpenMS
          << seq.toUnmodifiedString() << "\" peptide_prev_aa=\""
          << pe.getAABefore() << "\" peptide_next_aa=\"" << pe.getAAAfter()
          << "\" protein=\"";

        f << pe.getProteinAccession();

        f << R"(" num_tot_proteins="1" num_matched_ions="0" tot_num_ions="0" calc_neutral_pep_mass=")" << precisionWrapper(precursor_neutral_mass)
          << R"(" massdiff="0.0" num_tol_term=")";
        Int num_tol_term = 1;
        if ((pe.getAABefore() == 'R' || pe.getAABefore() == 'K') && search_params.digestion_enzyme.getName() == "Trypsin")
        {
          num_tol_term = 2;
        }
        f << num_tol_term;
        f << R"(" num_missed_cleavages="0" is_rejected="0" protein_descr="Protein No. 1">)" << "\n";

        // multiple protein hits: <alternative_protein protein="sp|P0CZ86|GLS24_STRP3" num_tol_term="2" peptide_prev_aa="K" peptide_next_aa="-"/>
        if (pes.size() > 1)
        {
          for (Size k = 1; k != pes.size(); ++k)
          {
            f << "\t\t<alternative_protein protein=\"" << pes[k].getProteinAccession() << "\" num_tol_term=\"" << num_tol_term << "\"";

            if (pes[k].getAABefore() != PeptideEvidence::UNKNOWN_AA)
            {
              f << " peptide_prev_aa=\"" << pes[k].getAABefore() << "\"";
            }

            if (pes[k].getAAAfter() != PeptideEvidence::UNKNOWN_AA)
            {
              f << " peptide_next_aa=\"" << pes[k].getAAAfter() << "\"";
            }
            f << "/>" << "\n";
          }
        }
        if (seq.isModified())
        {
          f << "\t\t\t<modification_info modified_peptide=\""
            << seq.toBracketString() << "\"";

          if (seq.hasNTerminalModification())
          {
            const ResidueModification* mod = seq.getNTerminalModification();
            const double mod_nterm_mass = Residue::getInternalToNTerm().getMonoWeight() + mod->getDiffMonoMass();
            f << " mod_nterm_mass=\"" << precisionWrapper(mod_nterm_mass) << "\"";
          }

          if (seq.hasCTerminalModification())
          {
            const ResidueModification* mod = seq.getCTerminalModification();
            const double mod_cterm_mass = Residue::getInternalToCTerm().getMonoWeight() + mod->getDiffMonoMass();
            f << " mod_cterm_mass=\"" << precisionWrapper(mod_cterm_mass) << "\"";
          }

          f << ">" << "\n";

          for (Size i = 0; i != seq.size(); ++i)
          {
            if (seq[i].isModified())
            {
              const ResidueModification* mod = seq[i].getModification();
              // the modification position is 1-based
              f << "\t\t\t\t<mod_aminoacid_mass position=\"" << (i + 1)
                << "\" mass=\"" <<
                precisionWrapper(mod->getMonoMass() + seq[i].getMonoWeight(Residue::Internal)) << "\"/>" << "\n";
            }
          }

          f << "\t\t\t</modification_info>" << "\n";
        }

        // write out the (optional) search_score_summary that may be associated with peptide prophet results
        bool peptideprophet_written = false;
        if (!h.getAnalysisResults().empty())
        {
          // <analysis_result analysis="peptideprophet">
          //   <peptideprophet_result probability="0.0660" all_ntt_prob="(0.0000,0.0000,0.0660)">
          //     <search_score_summary>
          //       <parameter name="fval" value="0.7114"/>
          //       <parameter name="ntt" value="2"/>
          //       <parameter name="nmc" value="0"/>
          //       <parameter name="massd" value="-0.027"/>
          //       <parameter name="isomassd" value="0"/>
          //     </search_score_summary>
          //   </peptideprophet_result>
          // </analysis_result>

          for (const PeptideHit::PepXMLAnalysisResult& ar_it : h.getAnalysisResults())
          {
            f << "\t\t\t<analysis_result analysis=\"" << ar_it.score_type << "\">" << "\n";

            // get name of next tag
            std::string tagname = "peptideprophet_result";
            if (ar_it.score_type == "peptideprophet")
            {
              peptideprophet_written = true; // remember that we have now already written peptide prophet results
              tagname = "peptideprophet_result";
            }
            else if (ar_it.score_type == "interprophet")
            {
              tagname = "interprophet_result";
            }
            else
            {
              peptideprophet_written = true; // remember that we have now already written peptide prophet results
              warning(STORE, "Analysis type " + ar_it.score_type + " not supported, will use peptideprophet_result.");
            }

            f << "\t\t\t\t<" << tagname <<  " probability=\"" << ar_it.main_score;
            // TODO
            f << "\" all_ntt_prob=\"(" << ar_it.main_score << "," << ar_it.main_score
            << "," << ar_it.main_score << ")\">" << "\n";

            if (!ar_it.sub_scores.empty())
            {
              f << "\t\t\t\t\t<search_score_summary>" << "\n";
              for (std::map<std::string, double>::const_iterator subscore_it = ar_it.sub_scores.begin();
                  subscore_it != ar_it.sub_scores.end(); ++subscore_it)
              {
                f << "\t\t\t\t\t\t<parameter name=\""<< subscore_it->first << "\" value=\"" << subscore_it->second << "\"/>\n";
              }
              f << "\t\t\t\t\t</search_score_summary>" << "\n";
            }
            f << "\t\t\t\t</" << tagname << ">" << "\n";

            f << "\t\t\t</analysis_result>" << "\n";
          }
        }

        // deprecated way of writing out peptide prophet results (only if
        // requested explicitly and if we have not already written out the
        // peptide prophet results above through AnalysisResults
        if (peptideprophet_analyzed && !peptideprophet_written)
        {
          // if (!h.getAnalysisResults().empty()) { WARNING / }
          f << "\t\t\t<analysis_result analysis=\"peptideprophet\">" << "\n";
          f << "\t\t\t<peptideprophet_result probability=\"" << h.getScore()
            << "\" all_ntt_prob=\"(" << h.getScore() << "," << h.getScore()
            << "," << h.getScore() << ")\">" << "\n";

          f << "\t\t\t</peptideprophet_result>" << "\n";
          f << "\t\t\t</analysis_result>" << "\n";
        }
        else
        {
          bool haspep = pep.getScoreType() == "Posterior Error Probability" || pep.getScoreType() == "pep";
          bool percolator = false;
          if (search_engine_name == "X! Tandem")
          {
            // check if score type is XTandem or qvalue/fdr
            if (pep.getScoreType() == "XTandem")
            {
              f << "\t\t\t<search_score" << R"( name="hyperscore" value=")" << h.getScore() << "\"" << "/>\n";
              f << "\t\t\t<search_score" << R"( name="nextscore" value=")";
              if (h.metaValueExists("nextscore"))
              {
                f << h.getMetaValue("nextscore") << "\"" << "/>\n";
              }
              else
              {
                f << h.getScore() << "\"" << "/>\n";
              }
            }
            else if (h.metaValueExists("XTandem_score"))
            {
              f << "\t\t\t<search_score" << R"( name="hyperscore" value=")" << h.getMetaValue("XTandem_score") << "\"" << "/>\n";
              f << "\t\t\t<search_score" << R"( name="nextscore" value=")";
              if (h.metaValueExists("nextscore"))
              {
                f << h.getMetaValue("nextscore") << "\"" << "/>\n";
              }
              else
              {
                f << h.getMetaValue("XTandem_score") << "\"" << "/>\n";
              }
            }
            // "MS:1001330" is set when reading pepXML, "E-Value" when reading X! Tandem XML (e.g. via idXML)
            if (!writeScoreFromMetaValue(h, "expect", {"MS:1001330", "E-Value"}) && pep.getScoreType() == "expect")
            {
              f << "\t\t\t<search_score" << R"( name="expect" value=")" << h.getScore() << "\"" << "/>\n";
            }
          }
          else if (search_engine_name == "Comet")
          {
            writeScoreFromMetaValue(h, "xcorr", {"MS:1002252"}); // name: Comet:xcorr
            writeScoreFromMetaValue(h, "deltacn", {"MS:1002253"}); // name: Comet:deltacn
            writeScoreFromMetaValue(h, "deltacnstar", {"MS:1002254"}); // name: Comet:deltacnstar
            writeScoreFromMetaValue(h, "spscore", {"MS:1002255"}); // name: Comet:spscore
            writeScoreFromMetaValue(h, "sprank", {"MS:1002256"}); // name: Comet:sprank
            writeScoreFromMetaValue(h, "expect", {"MS:1002257"}); // name: Comet:expect
          }
          else if (search_engine_name == "MASCOT")
          {
            writeScoreFromMetaValue(h, "expect", {"MS:1001172", "EValue"}); // name: Mascot:expectation value
            f << "\t\t\t<search_score" << R"( name="ionscore" value=")" << h.getScore() << "\"" << "/>\n";
          }
          else if (search_engine_name == "OMSSA")
          {
            f << "\t\t\t<search_score" << R"( name="expect" value=")" << h.getScore() << "\"" << "/>\n";
          }
          else if (search_engine_name == "MSGFPlus")
          {
            f << "\t\t\t<search_score" << R"( name="expect" value=")" << h.getScore() << "\"" << "/>\n";
          }
          else if (search_engine_name == "Percolator")
          {
            double svm_score = 0.0;
            if (h.metaValueExists("MS:1001492"))
            {
              svm_score = static_cast<double>(h.getMetaValue("MS:1001492"));
              f << "\t\t\t<search_score" << R"( name="Percolator_score" value=")" << svm_score << "\"" << "/>\n";
            }
            else if (h.metaValueExists("Percolator_score"))
            {
              svm_score = static_cast<double>(h.getMetaValue("Percolator_score"));
              f << "\t\t\t<search_score" << R"( name="Percolator_score" value=")" << svm_score << "\"" << "/>\n";
            }

            double qval_score = 0.0;
            if (h.metaValueExists("MS:1001491"))
            {
              qval_score = static_cast<double>(h.getMetaValue("MS:1001491"));
              f << "\t\t\t<search_score" << R"( name="Percolator_qvalue" value=")" << qval_score << "\"" << "/>\n";
            }
            else if (h.metaValueExists("Percolator_qvalue"))
            {
              qval_score = static_cast<double>(h.getMetaValue("Percolator_qvalue"));
              f << "\t\t\t<search_score" << R"( name="Percolator_qvalue" value=")" << qval_score << "\"" << "/>\n";
            }

            double pep_score = 0.0;
            if (h.metaValueExists("MS:1001493"))
            {
              pep_score = static_cast<double>(h.getMetaValue("MS:1001493"));
            }
            else if (h.metaValueExists("Percolator_PEP"))
            {
              pep_score = static_cast<double>(h.getMetaValue("Percolator_PEP"));
            }
            else
            {
              if (!haspep)
              {
                // will be written later
                throw Exception::MissingInformation(__FILE__,__LINE__,OPENMS_PRETTY_FUNCTION,"Percolator PEP score missing for pepXML export of Percolator results.");
              }
            }
            f << "\t\t\t<search_score" << R"( name="Percolator_PEP" value=")" << pep_score << "\"" << "/>\n";

            f << "\t\t\t<analysis_result" << " analysis=\"peptideprophet\">\n";
            f << "\t\t\t\t<peptideprophet_result" << " probability=\"" << 1. - pep_score << "\"";
            f << " all_ntt_prob=\"(0.0000,0.0000," << 1. - pep_score << ")\"/>\n";
            f << "\t\t\t</analysis_result>" << "\n";
            percolator = true;
          } // Anything else
          else
          {
            f << "\t\t\t<search_score" << " name=\"" << pep.getScoreType() << "\" value=\"" << h.getScore() << "\"" << "/>\n";
          }
          // Any search engine with a PEP (e.g. also our IDPEP) except Percolator which has
          // written that part already
          if (haspep && !percolator)
          {
            f << "\t\t\t<search_score" << " name=\"" << pep.getScoreType() << "\" value=\"" << h.getScore() << "\"" << "/>\n";
            double probability = 1.0 - h.getScore();
            f << "\t\t\t<analysis_result" << " analysis=\"peptideprophet\">\n";
            f << "\t\t\t\t<peptideprophet_result" << " probability=\"" << probability << "\"";
            f << " all_ntt_prob=\"(0.0000,0.0000," << probability << ")\"/>\n";
            f << "\t\t\t</analysis_result>" << "\n";
          }
        }
        f << "\t\t</search_hit>" << "\n";
        f << "\t</search_result>" << "\n";
        f << "\t</spectrum_query>" << "\n";
      }
      ++count;
    }
    f << "</msms_run_summary>" << "\n";
    f << "</msms_pipeline_analysis>" << "\n";

    f.close();
  }

  void PepXMLFile::readRTMZCharge_(const Internal::XMLAttributes& attributes)
  {
    double mass = attributeAsDouble_(attributes, "precursor_neutral_mass");
    charge_ = attributeAsInt_(attributes, "assumed_charge");
    mz_ = (mass + hydrogen_mass_ * charge_) / charge_;
    rt_ = 0;
    // assume only one scan, i.e. ignore "end_scan":
    // "start and end_scan" are 1-based. "index" is 0-based
    scannr_ = attributeAsInt_(attributes, "start_scan");
    Int endscan = Int(scannr_); // "end_scan" is required by the schema, but only needed for this check
    optionalAttributeAsInt_(endscan, attributes, "end_scan");
    if (scannr_ != Size(endscan))
    {
      error(LOAD, "endscan not equal to startscan. Merged spectrum queries not supported. Parsing start scan nr. only.");
    }

    bool rt_present = optionalAttributeAsDouble_(rt_, attributes, "retention_time_sec");

    if (!rt_present) // get RT from experiment
    {
      if (lookup_ == nullptr || lookup_->empty())
      {
        // no lookup given, report non-fatal error
        error(LOAD, "Cannot get RT information - no spectra given");
        return;
      }

      Size index = (scannr_ != 0) ? lookup_->findByScanNumber(scannr_) :
        lookup_->findByReference(attributeAsString_(attributes, "spectrum"));
      SpectrumMetaDataLookup::SpectrumMetaData meta;
      lookup_->getSpectrumMetaData(index, meta);
      if (meta.ms_level == 2)
      {
        rt_ = meta.rt;
      }
      else
      {
        error(LOAD, "Cannot get RT information - scan mapping is incorrect");
      }
    }
  }

  bool PepXMLFile::isExperimentOfInterest_(std::string base_name)
  {
    StringUtils::substitute(base_name, '\\', '/'); // same separators as in "exp_name_"
    if (base_name.empty()) return false;
    if (std::find(base_names_.begin(), base_names_.end(), base_name) == base_names_.end())
    {
      base_names_.push_back(base_name);
    }
    // only whole path components may match, otherwise e.g. "LN1" would select both "L_LN1" and "H_LN1":
    if (!StringUtils::hasSuffix(base_name, exp_name_)) return false;
    const Size start = base_name.size() - exp_name_.size();
    if (start > 0 && base_name[start - 1] != '/') return false;
    if (std::find(matched_base_names_.begin(), matched_base_names_.end(), base_name) == matched_base_names_.end())
    {
      matched_base_names_.push_back(base_name);
    }
    return true;
  }

  void PepXMLFile::setParseUnknownScores(bool parse_unknown_scores)
  {
    this->parse_unknown_scores_ = parse_unknown_scores;
  }

  void PepXMLFile::load(const std::string& filename, vector<ProteinIdentification>&
                        proteins, PeptideIdentificationList& peptides,
                        const std::string& experiment_name
                        )
  {
    SpectrumMetaDataLookup lookup;
    load(filename, proteins, peptides, experiment_name, lookup);
  }

  void PepXMLFile::load(const std::string& filename, vector<ProteinIdentification>&
                        proteins, PeptideIdentificationList& peptides,
                        const std::string& experiment_name,
                        const SpectrumMetaDataLookup& lookup)
  {
    // initialize here, since "load" could be called several times:
    exp_name_ = "";
    prot_id_ = "";
    charge_ = 0;
    lookup_ = nullptr; // a previous call may have thrown before resetting it
    peptides.clear();
    peptides_ = &peptides;
    proteins.clear();
    proteins_ = &proteins;
    // assume mass type "average" (in case element "search_summary" is missing):
    hydrogen_mass_ = hydrogen_.getAverageWeight();

    file_ = filename; // filename for error messages in XMLHandler

    if (!experiment_name.empty())
    {
      exp_name_ = FileHandler::stripExtension(experiment_name);
      // TPP writes "base_name" with '/' even on Windows, while users give native paths with '\'
      StringUtils::substitute(exp_name_, '\\', '/');
      lookup_ = &lookup;
    }

    analysis_summary_ = false;
    wrong_experiment_ = false;
    base_names_.clear();
    matched_base_names_.clear();
    // without experiment name, don't care about this:
    checked_base_name_ = exp_name_.empty();

    parse_(filename, this);

    if (!exp_name_.empty() && matched_base_names_.empty())
    {
      fatalError(LOAD, "Found no experiment with name '" + experiment_name + "'. It has to match the end of a run's 'base_name', "
                 "e.g. its file name (IDFileConverter: 'mz_name'). 'base_name's in this file: " + quotedList(base_names_));
    }
    if (matched_base_names_.size() > 1) // e.g. equally named spectra files in different folders
    {
      fatalError(LOAD, "Experiment name '" + experiment_name + "' matches runs with different 'base_name's: " + quotedList(matched_base_names_) +
                 ". Give more of the path to select one of them (IDFileConverter: 'mz_name').");
    }
    // clean up duplicate ProteinHits in each ProteinIdentification separately:
    // (can't use "sort" and "unique" because no "op<" defined for ProteinHit)
    for (ProteinIdentification& prot_it : proteins)
    {
      set<std::string> accessions;
      // modeled after "remove_if" in STL header "algorithm":
      vector<ProteinHit>::iterator first = prot_it.getHits().begin();
      vector<ProteinHit>::iterator result = first;
      for (; first != prot_it.getHits().end(); ++first)
      {
        std::string accession = first->getAccession();
        bool new_element = accessions.insert(accession).second;
        if (new_element) // don't remove
        {
          *result++ = *first;
        }
      }
      prot_it.getHits().erase(result, first);
    }

    // reset members
    exp_name_.clear();
    prot_id_.clear();
    date_.clear();
    proteins_ = nullptr;
    peptides_ = nullptr;
    lookup_ = nullptr;
    scan_map_.clear();
  }

  /*
    NOTE: numbering schemes for multiple searches
    ---------------------------------------------

    pepXML can contain search results for multiple files and for multiple
    searches of those files. We have seen two different variants (both seem to
    be valid pepXML):

    1. One "msms_run_summary" per searched file, containing multiple
    "search_summary" elements (for each search); counting starts at "1" in each
    "msms_run_summary"; produced e.g. by the TPP:

    <msms_run_summary basename="File1">
      <search_summary search_engine="A" search_id="1">
      <search_summary search_engine="B" search_id="2">
    ...
    <msms_run_summary basename="File2">
      <search_summary search_engine="A" search_id="1">
      <search_summary search_engine="B" search_id="2">
    ...

    2. One "msms_run_summary" per search of a file, containing one
    "search_summary" element; counting is sequential across "msms_run_summary"
    sections; produced e.g. by ProteomeDiscoverer:

    <msms_run_summary basename="File1">
      <search_summary search_engine="A" search_id="1">
    ...
    <msms_run_summary basename="File1">
      <search_summary search_engine="B" search_id="2">
    ...

    The "search_id" numbers are necessary to associate search hits with the
    correct search runs. In the parser, we keep track of the search runs per
    "msms_run_summary" in the "current_proteins_" vector. Importantly, this
    means that for variant 2 of the numbering, the "search_id" number may be
    higher than the number of elements in the vector! However, in this case we
    know that the last - and only - element should be the correct one.
  */

  void PepXMLFile::onStartElement(const char16_t* qname, const Internal::XMLAttributes& attributes)
  {
    std::string element = sm_.convert(qname);

    // cout << "Start: " << element << "\n";

    if (element == "msms_run_summary") // parent: "msms_pipeline_analysis"
    {
      std::string base_name;
      optionalAttributeAsString_(base_name, attributes, "base_name");
      current_ms_run_path_.clear();

      if (!exp_name_.empty())
      {
        if (!base_name.empty())
        {
          wrong_experiment_ = !isExperimentOfInterest_(base_name);
          checked_base_name_ = true;
        }
        else // really shouldn't happen, but does for Mascot export to pepXML
        {
          error(LOAD, "'base_name' attribute of 'msms_run_summary' element is empty");
          // continue for now, but check later in 'search_summary':
          wrong_experiment_ = false;
          checked_base_name_ = false;
        }
      }
      if (wrong_experiment_) return;

      // Compose this run's primary MS run path (the actual spectra file) from the
      // 'msms_run_summary' base_name and raw_data extension, e.g. base_name="run1" +
      // raw_data=".mzML" -> "run1.mzML". raw_data already carries a leading dot in TPP/OpenMS
      // exports, so only add one if missing. This is recorded on the ProteinIdentification in
      // 'search_summary'; it is preferred over the search_summary base_name, which may point at
      // the identification result file (e.g. a .pep.xml) rather than the spectra.
      if (!base_name.empty())
      {
        std::string raw_data;
        optionalAttributeAsString_(raw_data, attributes, "raw_data");
        if (!raw_data.empty() && raw_data[0] != '.') { raw_data = "." + raw_data; }
        current_ms_run_path_ = base_name + raw_data;
      }

      // create a ProteinIdentification in case "search_summary" is missing:
      ProteinIdentification protein;
      protein.setDateTime(date_);
      prot_id_ = "unknown_" + date_.getDate();
      enzyme_ = "unknown_enzyme";
      params_.digestion_enzyme = DigestionEnzymeProtein();
      // "prot_id_" will be overwritten if elem. "search_summary" is present
      protein.setIdentifier(prot_id_);
      // Record the spectra file as the run's primary MS run path now, so pepXML files
      // without a "search_summary" still keep run-level provenance. "search_summary" only
      // fills this in when msms_run_summary had none (e.g. Mascot exports, from its base_name).
      if (!current_ms_run_path_.empty())
      {
        protein.setPrimaryMSRunPath(StringList(1, current_ms_run_path_));
      }
      proteins_->push_back(protein);
      current_proteins_.clear();
      current_proteins_.push_back(--proteins_->end());
    }
    else if (element == "analysis_summary") // parent: "msms_pipeline_analysis"
    {
      // this element can contain "search summary" elements, which we only
      // expect as subelements of "msms_run_summary", so skip the whole thing
      analysis_summary_ = true;
    }
    else if (wrong_experiment_ || analysis_summary_)
    {
      // do nothing here (this case exists to prevent parsing of elements for
      // experiments we're not interested in or for analysis summaries)
    }
    // now, elements occurring more frequently are generally closer to the top
    else if (element == "search_score") // parent: "search_hit"
    {
      std::string name = attributeAsString_(attributes, "name");
      double value;

      // TODO: deal with different scores
      if (name == "expect") // X!Tandem, Mascot or MSFragger E-value
      {
        value = attributeAsDouble_(attributes, "value");
        peptide_hit_.setScore(value);
        current_peptide_.setScoreType(name);
        current_peptide_.setHigherScoreBetter(false);
        if (search_engine_ == "Comet")
        {
          peptide_hit_.setMetaValue("MS:1002257", value); // name: Comet:expectation value
        }
        else if (search_engine_ == "X! Tandem" || search_engine_ == "MSFragger") // TODO check if there are separate CVs?
        {
          peptide_hit_.setMetaValue("MS:1001330", value); // name: X\!Tandem:expect
        }
        else if (search_engine_ == "Mascot" || search_engine_ == "MASCOT") // "MASCOT": written by TPP and by PepXMLFile::store
        {
          peptide_hit_.setMetaValue("MS:1001172", value); // name: Mascot:expectation value
        }
        //TODO: there is no (generic) umbrella term for expect val in the CV right now
      }
      else if (name == "mvh") // MyriMatch score
      {
        value = attributeAsDouble_(attributes, "value");
        peptide_hit_.setScore(value);
        current_peptide_.setScoreType(name);
        current_peptide_.setHigherScoreBetter(true);
      }
      // if (name == "hyperscore")
      // { // X!Tandem score
      //   value = attributeAsDouble_(attributes, "value");
      //   peptide_hit_.setScore(value);
      //   current_peptide_.setScoreType(name); // add "X!Tandem" to name?
      //   current_peptide_.setHigherScoreBetter(true);
      // }
      else if (name == "xcorr") // Sequest score
      { // and use the mvh
        value = attributeAsDouble_(attributes, "value");
        if (search_engine_ != "MyriMatch") //MyriMatch has also an xcorr, but we want to ignore it
        {
          peptide_hit_.setScore(value);
          current_peptide_.setScoreType(name); // add "Sequest" to name?
          current_peptide_.setHigherScoreBetter(true);
        }
        if (search_engine_ == "Comet")
        {
          peptide_hit_.setMetaValue("MS:1002252", value); // name: Comet:xcorr
        }
        else
        {
          peptide_hit_.setMetaValue("MS:1001155", value); // name: SEQUEST:xcorr
        }
        //TODO: no other xcorr or generic xcorr in the CV right now, use SEQUEST:xcorr
      }
      else if (name == "fval") // SpectraST score
      {
        value = attributeAsDouble_(attributes, "value");
        peptide_hit_.setScore(value);
        current_peptide_.setScoreType(name);
        current_peptide_.setHigherScoreBetter(true);
        peptide_hit_.setMetaValue("MS:1001419", value); // def: "SpectraST spectrum score.
      }
      else if (name == "hyperscore")
      {
        value = attributeAsDouble_(attributes, "value");
        peptide_hit_.setMetaValue("hyperscore", value);
      }
      else if (name == "nextscore")
      {
        value = attributeAsDouble_(attributes, "value");
        peptide_hit_.setMetaValue("nextscore", value);
      }
      else if (search_engine_ == "Comet")
      {
        if (name == "deltacn")
        {
          value = attributeAsDouble_(attributes, "value");
          peptide_hit_.setMetaValue("MS:1002253", value); // name: Comet:deltacn
          peptide_hit_.setMetaValue("COMET:deltaCn", value);
        }
        else if (name == "spscore")
        {
          value = attributeAsDouble_(attributes, "value");
          peptide_hit_.setMetaValue("MS:1002255", value); // name: Comet:spscore
        }
        else if (name == "sprank")
        {
          value = attributeAsDouble_(attributes, "value");
          peptide_hit_.setMetaValue("MS:1002256", value); // name: Comet:sprank
        }
        else if (name == "deltacnstar")
        {
          value = attributeAsDouble_(attributes, "value");
          peptide_hit_.setMetaValue("MS:1002254", value); // name: Comet:deltacnstar
        }
        else if (name == "lnrSp")
        {
          value = attributeAsDouble_(attributes, "value");
          peptide_hit_.setMetaValue("COMET:lnRankSP", value); // name: COMET:lnRankSP
        }              
        else if (name == "deltLCn")
        {
          value = attributeAsDouble_(attributes, "value");
          peptide_hit_.setMetaValue("COMET:deltaLCn", value); // name: Comet:deltLCn
        }
        else if (name == "lnExpect")
        {
          value = attributeAsDouble_(attributes, "value");
          peptide_hit_.setMetaValue("COMET:lnExpect", value); // name: Comet:lnExpect          
        }
        else if (name == "IonFrac")
        {
          value = attributeAsDouble_(attributes, "value");
          peptide_hit_.setMetaValue("COMET:IonFrac", value); // matched_ions / total_ions
        }
        else if (name == "lnNumSP")
        {
          value = attributeAsDouble_(attributes, "value");
          peptide_hit_.setMetaValue("COMET:lnNumSP", value); // name: Comet:lnNumSP
        }        
      }
      else if (parse_unknown_scores_)
      {
        std::string strvval = attributeAsString_(attributes, "value");
        if(StringUtils::hasSuffix(name, "_ions")) //TODO create a dictionary of which known scores are which type?
        {
          peptide_hit_.setMetaValue(name, attributeAsInt_(attributes, "value")); // e.g. name: Comet:matched_b1_ions
        }
        else
        {
          try
          {
            peptide_hit_.setMetaValue(name, attributeAsDouble_(attributes, "value")); // Any other generic score
          }
          catch (Exception::ConversionError&)
          {
            //TODO warn about non-numeric score? Or even do not catch the conversion error?
            peptide_hit_.setMetaValue(name, attributeAsString_(attributes, "value")); // Any other generic score (fallback String)
          }
          
        }
      }
    }
    else if (element == "search_hit") // parent: "search_result"
    { // creates a new PeptideHit
      current_sequence_ = attributeAsString_(attributes, "peptide");
      current_modifications_.clear();
      PeptideEvidence pe;
      peptide_hit_ = PeptideHit();
      int rank = attributeAsInt_(attributes, "hit_rank");
      peptide_hit_.setRank(rank - 1); // rank is 1-based in pepXML and 0-based in OpenMS
      peptide_hit_.setCharge(charge_); // from parent "spectrum_query" tag
      std::string prev_aa, next_aa;
      if (optionalAttributeAsString_(prev_aa, attributes, "peptide_prev_aa"))
      {
        pe.setAABefore(prev_aa[0]);
      }

      if (optionalAttributeAsString_(next_aa, attributes, "peptide_next_aa"))
      {
        pe.setAAAfter(next_aa[0]);
      }
      if (search_engine_ == "Comet")
      {
        std::string value;
        if (optionalAttributeAsString_(value, attributes, "num_matched_ions"))
        {
          peptide_hit_.setMetaValue("MS:1002258", value); // name: Comet:matched ions

        }
        if (optionalAttributeAsString_(value, attributes, "tot_num_ions"))
        {
          peptide_hit_.setMetaValue("MS:1002259", value); // name: Comet:total ions
        }
        if (optionalAttributeAsString_(value, attributes, "num_matched_peptides"))
        {
          peptide_hit_.setMetaValue("num_matched_peptides", value);
        }
      }

      double pepmassdiff = attributeAsDouble_(attributes, "massdiff");
      peptide_hit_.setMetaValue(Constants::UserParam::ISOTOPE_ERROR, std::lrint(pepmassdiff/Constants::C13C12_MASSDIFF_U));

      std::string protein = attributeAsString_(attributes, "protein");
      StringUtils::trim(protein);
      pe.setProteinAccession(protein);

      ProteinHit hit;
      hit.setAccession(protein);

      if (has_decoys_)
      {
        bool current_prot_is_decoy = StringUtils::hasPrefix(protein, decoy_prefix_);
        auto current_type = peptide_hit_.getTargetDecoyType();
        
        if (current_type == PeptideHit::TargetDecoyType::UNKNOWN)
        {
          // No annotation yet, set based on current protein
          peptide_hit_.setTargetDecoyType(current_prot_is_decoy ?
            PeptideHit::TargetDecoyType::DECOY :
            PeptideHit::TargetDecoyType::TARGET);
        }
        else if ((current_type == PeptideHit::TargetDecoyType::TARGET && current_prot_is_decoy) ||
                 (current_type == PeptideHit::TargetDecoyType::DECOY && !current_prot_is_decoy))
        {
          // Peptide matches both target and decoy proteins
          peptide_hit_.setTargetDecoyType(PeptideHit::TargetDecoyType::TARGET_DECOY);
        }

        hit.setMetaValue("target_decoy", current_prot_is_decoy ? "decoy" : "target");
      }
      peptide_hit_.addPeptideEvidence(pe);

      // depending on the numbering scheme used in the pepXML, "search_id_"
      // may appear to be "out of bounds" - see NOTE above:
      current_proteins_[min(UInt(current_proteins_.size()), search_id_) - 1]->insertHit(hit);
    }
    else if (element == "search_result") // parent: "spectrum_query"
    {
      // creates a new PeptideIdentification
      current_peptide_ = PeptideIdentification();
      current_peptide_.setRT(rt_);
      current_peptide_.setMZ(mz_);
      // Note: the source MS run is recorded on the ProteinIdentification of this run
      // (see "search_summary"); PeptideIdentifications are linked to it via the identifier.

      search_id_ = 1; // default if attr. is missing (ref. to "search_summary")
      optionalAttributeAsUInt_(search_id_, attributes, "search_id");
      // depending on the numbering scheme used in the pepXML, "search_id_"
      // may appear to be "out of bounds" - see NOTE above:
      std::string identifier = current_proteins_[min(UInt(current_proteins_.size()), search_id_) - 1]->getIdentifier();
      current_peptide_.setIdentifier(identifier);

      // set optional attributes
      if (!native_spectrum_name_.empty() && keep_native_name_)
      {
        current_peptide_.setMetaValue("pepxml_spectrum_name", native_spectrum_name_);
      }
      //TODO: we really need something uniform here, like scan number - and not in metainfointerface
      if (SpectrumLookup::isNativeID(native_spectrum_name_))
      {
        current_peptide_.setSpectrumReference( native_spectrum_name_);
      }
      else if (scannr_ != 0)
      {
        current_peptide_.setSpectrumReference("scan=" + StringUtils::toStr(scannr_));
      }
      //TODO else error?
      
        
      if (!experiment_label_.empty())
      {
        current_peptide_.setExperimentLabel(experiment_label_);
      }
      if (!swath_assay_.empty())
      {
        current_peptide_.setMetaValue("swath_assay", swath_assay_);
      }
      if (!status_.empty())
      {
        current_peptide_.setMetaValue("status", status_);
      }
    }
    else if (element == "spectrum_query") // parent: "msms_run_summary"
    {
      // sample:
      // <spectrum_query spectrum="foobar.02552.02552.2" start_scan="2552"
      // end_scan="2552" precursor_neutral_mass="1168.6176" assumed_charge="2"
      // index="10" retention_time_sec="488.652" experiment_label="urine"
      // swath_assay="EIVLTQSPGTL2:9" status="target">

      readRTMZCharge_(attributes); // sets "rt_", "mz_", "charge_"

      // retrieve optional attributes
      native_spectrum_name_ = "";
      experiment_label_ = "";
      swath_assay_ = "";
      status_ = "";
      optionalAttributeAsString_(native_spectrum_name_, attributes, "spectrum"); //TODO store separately? Do we ever need the pepXML internal ref?
      optionalAttributeAsString_(native_spectrum_name_, attributes, "spectrumNativeID"); //some engines write that optional attribute - is preferred to spectrum
      optionalAttributeAsString_(native_spectrum_name_, attributes, "native_id"); //MSFragger specific native ID
      optionalAttributeAsString_(experiment_label_, attributes, "experiment_label");
      optionalAttributeAsString_(swath_assay_, attributes, "swath_assay");
      optionalAttributeAsString_(status_, attributes, "status");
    }
    else if (element == "analysis_result") // parent: "search_hit"
    {
      current_analysis_result_ = PeptideHit::PepXMLAnalysisResult();
      current_analysis_result_.score_type = attributeAsString_(attributes, "analysis");
    }
    else if (element == "search_score_summary")
    {
      search_score_summary_ = true;
    }
    else if (element == "parameter") // parent: "search_score_summary"
    {
      // If we are within a search_score_summary, add the read in values to the current AnalysisResult
      if (search_score_summary_)
      {
        std::string name = attributeAsString_(attributes, "name");
        double value = attributeAsDouble_(attributes, "value");
        current_analysis_result_.sub_scores[name] = value;
      }
      else if (search_summary_)
      {
        std::string name = attributeAsString_(attributes, "name");
        if (name == "fragment_bin_tol")
        {
          double value = attributeAsDouble_(attributes, "value");
          params_.fragment_mass_tolerance = value/2.0;
          params_.fragment_mass_tolerance_ppm = false;
        }
        else if (name == "peptide_mass_tolerance")
        {
          double value = attributeAsDouble_(attributes, "value");
          params_.precursor_mass_tolerance = value;
        }
        // this is quite comet specific, but so is parameter name peptide_mass_units, see comet configuration file documentation
        else if (name == "peptide_mass_units")
        {
          int value = attributeAsInt_(attributes, "value");
          switch (value) {
          case 0: // comet value 0 type amu
              params_.precursor_mass_tolerance_ppm = false;
              break;
          case 1: // comet value 1 type mmu
              params_.precursor_mass_tolerance_ppm = false;
              break;
          case 2: // comet value 1 type ppm
              params_.precursor_mass_tolerance_ppm = true;
              break;
          default:
              break;
          }
        }
        else if (name == "decoy_search")
        {
          has_decoys_ = attributeAsInt_(attributes, "value");
        }
        else if (name == "decoy_prefix")
        {
          decoy_prefix_ = attributeAsString_(attributes, "value");
        }
      }
      else
      {
        // currently not handled
      }
    }
    else if (element == "peptideprophet_result") // parent: "analysis_result" (in "search_hit")
    {
      // PeptideProphet probability overwrites original search score
      // maybe TODO: deal with meta data associated with PeptideProphet search
      double value = attributeAsDouble_(attributes, "probability");
      if (current_peptide_.getScoreType() != "InterProphet probability")
      {
        peptide_hit_.setScore(value);
        current_peptide_.setScoreType("PeptideProphet probability");
        current_peptide_.setHigherScoreBetter(true);
      }
      current_analysis_result_.main_score = value;
      current_analysis_result_.higher_is_better = true;
    }
    else if (element == "interprophet_result") // parent: "analysis_result" (in "search_hit")
    {
      // InterProphet probability overwrites PeptideProphet probability and
      // original search score
      double value = attributeAsDouble_(attributes, "probability");
      peptide_hit_.setScore(value);
      current_peptide_.setScoreType("InterProphet probability");
      current_peptide_.setHigherScoreBetter(true);
      current_analysis_result_.main_score = value;
      current_analysis_result_.higher_is_better = true;
    }
    else if (element == "modification_info") // parent: "search_hit" (in "search result")
    {
      // terminal modifications, given as the mass of the modified terminus
      for (const bool n_term : {true, false})
      {
        double terminus_mass;
        if (!optionalAttributeAsDouble_(terminus_mass, attributes, n_term ? "mod_nterm_mass" : "mod_cterm_mass"))
        {
          continue;
        }
        const std::string terminus = n_term ? "n" : "c";
        const char residue = current_sequence_.empty() ? '?' : (n_term ? current_sequence_.front() : current_sequence_.back());

        // look up the modification in the search_summary by mass (variable ones first); it has to fit the terminal
        // residue. Of a peptide-terminal and a protein-terminal declaration with the same mass (e.g. 'Amidated (C-term)'
        // and 'Amidated (Protein C-term)'), the one that fits the protein terminus evidence of the hit is taken.
        const bool protein_terminus = (atProteinTerminus(peptide_hit_.getPeptideEvidences(), n_term) == 1);
        const AminoAcidModification* header_mod = nullptr; // first match, replaced by the first one of the right kind
        const AminoAcidModification* other_residue_mod = nullptr; // first match with the mass that does not fit the residue
        bool right_kind = false;
        for (const vector<AminoAcidModification>* header_mods : {&variable_modifications_, &fixed_modifications_})
        {
          for (const AminoAcidModification& m : *header_mods)
          {
            if (right_kind || (fabs(terminus_mass - m.getMass()) >= mod_tol_) || m.getTerminus() != terminus)
            {
              continue;
            }
            if (!fitsTerminalResidue(*m.getRegisteredMod(), residue))
            {
              if (other_residue_mod == nullptr) other_residue_mod = &m;
              continue;
            }
            right_kind = (isProteinTerminal(*m.getRegisteredMod()) == protein_terminus);
            if (header_mod == nullptr || right_kind)
            {
              header_mod = &m;
            }
          }
        }
        if (header_mod != nullptr)
        {
          current_modifications_.emplace_back(header_mod->getRegisteredMod(), Size(-1)); // position not needed for terminus
          continue;
        }

        // It was not registered in the pepXML header. Search it in DB by its mass difference to the unmodified
        // terminus, among the modifications of this terminus that fit its residue, and then of the protein terminus.
        const double diff_mass = terminus_mass - (n_term ? Residue::getInternalToNTerm() : Residue::getInternalToCTerm()).getMonoWeight();
        std::vector<const ResidueModification*> mods;
        ModificationsDB::getInstance()->searchModificationsByDiffMonoMass(mods, diff_mass, mod_tol_, std::string(1, residue),
                                                                          n_term ? ResidueModification::N_TERM : ResidueModification::C_TERM);
        if (mods.empty())
        {
          ModificationsDB::getInstance()->searchModificationsByDiffMonoMass(mods, diff_mass, mod_tol_, std::string(1, residue),
                                                                            n_term ? ResidueModification::PROTEIN_N_TERM : ResidueModification::PROTEIN_C_TERM);
        }
        if (!mods.empty())
        {
          current_modifications_.emplace_back(mods[0], Size(-1)); // -1, because position does not matter
        }
        else if (other_residue_mod != nullptr)
        {
          // keep the mass: take the declaration with this mass, although it is meant for another terminal residue
          const ResidueModification* mod = other_residue_mod->getRegisteredMod();
          warning(LOAD, std::string("The ") + (n_term ? "N" : "C") + "-terminal modification with mass " + StringUtils::toStr(terminus_mass) +
                        " of " + current_sequence_ + " fits no modification of its terminal residue; using '" + mod->getFullId() +
                        "' from the search_summary.");
          current_modifications_.emplace_back(mod, Size(-1));
        }
        else
        {
          error(LOAD, std::string("Cannot find ") + (n_term ? "N" : "C") + "-terminal modification with mass " + StringUtils::toStr(terminus_mass) + ".");
        }
        //TODO we should create and register a mod here
      }
    }
    else if (element == "alternative_protein") // parent: "search_hit"
    {
      std::string protein = attributeAsString_(attributes, "protein");
      PeptideEvidence pe;
      pe.setProteinAccession(protein);
      // the residues around the peptide in this protein (used e.g. to tell whether the peptide is at a protein terminus)
      std::string prev_aa, next_aa;
      if (optionalAttributeAsString_(prev_aa, attributes, "peptide_prev_aa") && !prev_aa.empty())
      {
        pe.setAABefore(prev_aa[0]);
      }
      if (optionalAttributeAsString_(next_aa, attributes, "peptide_next_aa") && !next_aa.empty())
      {
        pe.setAAAfter(next_aa[0]);
      }

      ProteinHit hit;
      hit.setAccession(protein);

      if (has_decoys_)
      {
        bool current_prot_is_decoy = StringUtils::hasPrefix(protein, decoy_prefix_);
        auto current_type = peptide_hit_.getTargetDecoyType();
        
        if (current_type == PeptideHit::TargetDecoyType::UNKNOWN)
        {
          // No annotation yet, set based on current protein
          peptide_hit_.setTargetDecoyType(current_prot_is_decoy ?
            PeptideHit::TargetDecoyType::DECOY :
            PeptideHit::TargetDecoyType::TARGET);
        }
        else if ((current_type == PeptideHit::TargetDecoyType::TARGET && current_prot_is_decoy) ||
                 (current_type == PeptideHit::TargetDecoyType::DECOY && !current_prot_is_decoy))
        {
          // Peptide matches both target and decoy proteins
          peptide_hit_.setTargetDecoyType(PeptideHit::TargetDecoyType::TARGET_DECOY);
        }
        
        hit.setTargetDecoyType(current_prot_is_decoy ?
          ProteinHit::TargetDecoyType::DECOY :
          ProteinHit::TargetDecoyType::TARGET);
      }
      peptide_hit_.addPeptideEvidence(pe);

      // depending on the numbering scheme used in the pepXML, "search_id_"
      // may appear to be "out of bounds" - see NOTE above:
      current_proteins_[min(UInt(current_proteins_.size()), search_id_) - 1]->
      insertHit(hit);
    }
    else if (element == "mod_aminoacid_mass") // parent: "modification_info" (in "search_hit")
    {
      // this element should only be used for internal AA mods OR Terminal mods at a specific
      // amino acid (pepXML limitation)
      double modification_mass = attributeAsDouble_(attributes, "mass");
      Size modification_position = attributeAsInt_(attributes, "position");

      // the modification position is 1-based
      std::string origin =StringUtils::toStr(current_sequence_[modification_position - 1]);
      std::string temp_description;

      //TODO can we infer fixed/variable from the static/variable (diffmass) attributes in pepXML?
      // Only in some cases probably, since it is an optional attribute
      bool found = lookupAddFromHeader_(modification_mass, modification_position - 1, fixed_modifications_);

      if (!found)
      {
        found = lookupAddFromHeader_(modification_mass, modification_position - 1, variable_modifications_);
      }

      if (!found)
      {
        // try by PSI mod ID if present
        std::string psimod_id;
        optionalAttributeAsString_(psimod_id, attributes, "id");
        if (!psimod_id.empty())
        {
          try
          {
            current_modifications_.emplace_back(ModificationsDB::getInstance()->getModification(psimod_id, origin), modification_position - 1);
            found = true;
          }
          catch (...) {}
        }

        if (!found)
        {
          // Lookup in our DB
          //TODO also here, maybe the static/variable attribute is better for diffmass if present?
          double diffmass = modification_mass - ResidueDB::getInstance()->getResidue(origin)->getMonoWeight(Residue::Internal);
          vector<const ResidueModification*> mods;
          // try least specific search first:
          ModificationsDB::getInstance()->searchModificationsByDiffMonoMass(mods, diffmass, mod_tol_, origin, ResidueModification::ANYWHERE);
          if (mods.empty())
          {
            if (modification_position == 1)
            {
              ModificationsDB::getInstance()->searchModificationsByDiffMonoMass(mods, diffmass, mod_tol_, origin, ResidueModification::N_TERM);
              if (mods.empty()) ModificationsDB::getInstance()->searchModificationsByDiffMonoMass(mods, diffmass, mod_tol_, origin, ResidueModification::PROTEIN_N_TERM);
            }
            else if (modification_position == current_sequence_.length())
            {
              ModificationsDB::getInstance()->searchModificationsByDiffMonoMass(mods, diffmass, mod_tol_, origin, ResidueModification::C_TERM);
              if (mods.empty()) ModificationsDB::getInstance()->searchModificationsByDiffMonoMass(mods, diffmass, mod_tol_, origin, ResidueModification::PROTEIN_C_TERM);
            }
          }
          if (!mods.empty())
          {
            if (mods.size() > 1)
            {
              warning(LOAD,"Modification '" + StringUtils::toStr(modification_mass) + "' of residue " + std::string(origin) + " at position "
              + StringUtils::toStr(modification_position) + " in '" + current_sequence_ + "' not registered in pepXML header nor uniquely defined in DB." +
              " Using " + mods[0]->getFullId());
            }
            current_modifications_.emplace_back(mods[0], modification_position - 1);
          }
          else
          {
            // still nothing found, register as unknown as last resort
            current_modifications_.emplace_back(
                ResidueModification::createUnknownFromMassString(
                    StringUtils::toStr(modification_mass),
                    modification_mass,
                    false,
                    ResidueModification::ANYWHERE, // since it is at an amino acid it is probably NOT a terminal mod
                    ResidueDB::getInstance()->getResidue(current_sequence_[modification_position - 1])),
                modification_position - 1
            );
          }
        }
      }
    }
    else if (element == "aminoacid_modification" || element == "terminal_modification") // parent: "search_summary"
    {
      std::string description;
      optionalAttributeAsString_(description, attributes, "description");
      std::string massdiff = attributeAsString_(attributes, "massdiff");
      std::string mass = StringUtils::toStr(attributeAsDouble_(attributes, "mass"));
      std::string protein_terminus_entry;
      std::string aminoacid;
      std::string terminus;
      std::string is_variable = attributeAsString_(attributes, "variable");

      if (element == "aminoacid_modification")
      {
        aminoacid = attributeAsString_(attributes, "aminoacid");
        optionalAttributeAsString_(terminus, attributes, "peptide_terminus");
        optionalAttributeAsString_(protein_terminus_entry, attributes, "protein_terminus");
        // can't set term_spec to "ANYWHERE", because terminal mods. may not be registered as such
        // (this is an issue especially with Comet)!
      }
      else //terminal_modification
      {
        // Somehow very small fixed modifications (electron mass?) get annotated by X!Tandem. Don't add them as they interfere with other mods.
        if (fabs(StringUtils::toDouble(massdiff)) < xtandem_artificial_mod_tol_)
        {
          return;
        }

        optionalAttributeAsString_(aminoacid, attributes, "aminoacid");
        terminus = attributeAsString_(attributes, "terminus");
        // WARNING: Many search engines annotate this wrong! This is supposed to be empty or "n" or "c".
        // But many SEs annotate it as "Y" and "N" for Yes and No. We handle this in the AAMod ctor
        protein_terminus_entry = attributeAsString_(attributes, "protein_terminus");
      }

      AminoAcidModification aa_mod{
        aminoacid, massdiff, mass, is_variable, description, terminus, protein_terminus_entry,
        preferred_fixed_modifications_, preferred_variable_modifications_, mod_tol_
      };

      const vector<std::string>& errs = aa_mod.getErrors();
      if (!errs.empty())
      {
        error(LOAD, "Errors during parsing of aminoacid/terminal modification element:");
        for (const auto& e : errs)
        {
          error(LOAD, e);
        }
      }

      if (aa_mod.getRegisteredMod() != nullptr)
      {
        if (aa_mod.isVariable())
        {
          variable_modifications_.push_back(aa_mod);
          params_.variable_modifications.push_back(aa_mod.getDescription());
        }
        else
        {
          fixed_modifications_.push_back(aa_mod);
          params_.fixed_modifications.push_back(aa_mod.getDescription());
        }
      }
    }
    else if (element == "search_summary") // parent: "msms_run_summary"
    { // creates a new ProteinIdentification (usually)
      search_summary_ = true;
      current_base_name_ = "";
      optionalAttributeAsString_(current_base_name_, attributes, "base_name");
      if (!checked_base_name_) // work-around for files exported by Mascot
      {
        if (!isExperimentOfInterest_(current_base_name_)) // wrong experiment after all - roll back changes that were made
        {
          proteins_->pop_back();
          current_proteins_.clear();
          wrong_experiment_ = true;
          return;
        }
      }

      fixed_modifications_.clear();
      variable_modifications_.clear();
      const auto digestion_enzyme = params_.digestion_enzyme;
      params_ = ProteinIdentification::SearchParameters();
      if (ProteaseDB::getInstance()->hasEnzyme(enzyme_))
      {
        params_.digestion_enzyme = *(ProteaseDB::getInstance()->getEnzyme(enzyme_));
      }
      else
      {
        params_.digestion_enzyme = digestion_enzyme;
      }
      std::string mass_type = attributeAsString_(attributes, "precursor_mass_type");
      if (mass_type == "monoisotopic")
      {
        hydrogen_mass_ = hydrogen_.getMonoWeight();
      }
      else
      {
        hydrogen_mass_ = hydrogen_.getAverageWeight();
        if (mass_type != "average")
        {
          error(LOAD, "'precursor_mass_type' attribute of 'search_summary' tag should be 'monoisotopic' or 'average', not '" + mass_type + "' (assuming 'average')");
        }
      }
      // assuming "SearchParameters::mass_type" refers to the fragment mass
      mass_type = attributeAsString_(attributes, "fragment_mass_type");
      if (mass_type == "monoisotopic")
      {
        params_.mass_type = ProteinIdentification::PeakMassType::MONOISOTOPIC;
      }
      else
      {
        if (mass_type == "average")
        {
          params_.mass_type = ProteinIdentification::PeakMassType::AVERAGE;
        }
        else
        {
          error(LOAD, "'fragment_mass_type' attribute of 'search_summary' tag should be 'monoisotopic' or 'average', not '" + mass_type + "'");
        }
      }

      search_engine_ = attributeAsString_(attributes, "search_engine");

      //TODO why do we not store versions?
      if (search_engine_ == "X! Tandem")
      {
        std::string ver;
        optionalAttributeAsString_(ver, attributes, "search_engine_version");
        if (StringUtils::hasPrefix(ver, "MSFragger"))
        {
          search_engine_ = "MSFragger";
        }
      }

      // generate a unique identifier for every search engine run.
      prot_id_ = search_engine_ + "_" + date_.getDate() + "_" + date_.getTime();

      search_id_ = 1;
      optionalAttributeAsUInt_(search_id_, attributes, "search_id");
      vector<ProteinIdentification>::iterator prot_it;
      if (search_id_ <= proteins_->size()) // ProteinIdent. was already created for "msms_run_summary" -> add to it
      {
        prot_it = current_proteins_.back();
      }
      else // create a new ProteinIdentification
      {
        ProteinIdentification protein;
        protein.setDateTime(date_);
        proteins_->push_back(protein);
        prot_it = --proteins_->end();
        prot_id_ = prot_id_ + "_" + search_id_; // make sure the ID is unique
      }
      prot_it->setSearchEngine(search_engine_);
      prot_it->setIdentifier(prot_id_);

      // Record the source MS run (spectra file) on the ProteinIdentification - the "new"
      // mechanism that replaces the removed per-PeptideIdentification base_name. Prefer the
      // spectra path composed in "msms_run_summary" (base_name + raw_data, i.e. the actual
      // mzML/mzXML); fall back to this search_summary's base_name only when the run summary
      // had none (e.g. Mascot exports), since that value can reference the identification
      // result file rather than the spectra. PeptideIdentifications resolve it via their
      // shared identifier (see IdentifierMSRunMapper).
      const std::string& ms_run_path = !current_ms_run_path_.empty() ? current_ms_run_path_ : current_base_name_;
      if (!ms_run_path.empty())
      {
        StringList existing_ms_run_paths;
        prot_it->getPrimaryMSRunPath(existing_ms_run_paths);
        if (existing_ms_run_paths.empty())
        {
          prot_it->setPrimaryMSRunPath(StringList(1, ms_run_path));
        }
      }
    }
    else if (element == "sample_enzyme") // parent: "msms_run_summary"
    { // special case: search parameter that occurs *before* "search_summary"!
      enzyme_ = attributeAsString_(attributes, "name");

      if (enzyme_ == "stricttrypsin") enzyme_ = "Trypsin/P"; // MSFragger synonyme

      if (ProteaseDB::getInstance()->hasEnzyme(enzyme_))
      {
        params_.digestion_enzyme = *(ProteaseDB::getInstance()->getEnzyme(enzyme_));
      }
      else
      {
        params_.digestion_enzyme = DigestionEnzymeProtein();
      }
    }
    else if (element == "specificity" && params_.digestion_enzyme.getName() == "unknown_enzyme") // parent: "sample_enzyme"
    { // special case: search parameter that occurs *before* "search_summary"!
      std::string cut_before = attributeAsString_(attributes, "cut");
      std::string no_cut_after;
      optionalAttributeAsString_(no_cut_after, attributes, "no_cut");
      std::string sense = attributeAsString_(attributes, "sense");
      if (cut_before.empty())
      {
        // No cleavage information (OpenMS writes an empty cut for "unknown_enzyme"): keep "unknown_enzyme",
        // which code checking for a missing enzyme expects, instead of a "user-defined" name that grows
        // with every pepXML write/read pass.
        params_.digestion_enzyme = DigestionEnzymeProtein();
      }
      else
      {
        const std::string enzyme_name = "user-defined," + enzyme_ + "," + cut_before + "," + no_cut_after + "," + sense;
        params_.digestion_enzyme = DigestionEnzymeProtein(DigestionEnzyme(
            enzyme_name, cut_before, no_cut_after, sense));
      }
    }
    else if (element == "enzymatic_search_constraint") // parent: "search_summary"
    {
      ///<enzymatic_search_constraint enzyme="nonspecific" max_num_internal_cleavages="1" min_number_termini="2"/>
      // The search parameters describe the search, so a known enzyme of the search constraint takes precedence over
      // "sample_enzyme" (e.g. Comet: sample_enzyme "nonspecific", search constraint "Formic_Acid"). An unknown name
      // (e.g. "default" from MSFragger) keeps the enzyme of "sample_enzyme".
      enzyme_ = attributeAsString_(attributes, "enzyme");
      if (enzyme_ == "stricttrypsin") enzyme_ = "Trypsin/P"; // MSFragger synonyme

      if (ProteaseDB::getInstance()->hasEnzyme(enzyme_))
      {
        DigestionEnzymeProtein enzyme_to_set = *(ProteaseDB::getInstance()->getEnzyme(enzyme_));
        if (params_.digestion_enzyme.getName() != "unknown_enzyme" && enzyme_to_set != params_.digestion_enzyme)
        {
          error(LOAD, "Enzyme '" + enzyme_to_set.getName() + "' of 'enzymatic_search_constraint' differs from enzyme '"
                      + params_.digestion_enzyme.getName() + "' (e.g. of 'sample_enzyme'). Using '" + enzyme_to_set.getName() + "'.");
        }
        params_.digestion_enzyme = enzyme_to_set;
      }

      // Always add the additional infos (e.g. for enzymatic_search_constraint enzyme="default" like in MSFragger)
      //TODO maybe check for keyword names like "default"?
      //TODO the question is, what to do with the following infos if the enzymes do not match?
      // We always parse and set it for now, to be
      // a) backwards-compatible
      // b) it's the only info we have
      int mc = attributeAsInt_(attributes, "max_num_internal_cleavages");
      params_.missed_cleavages = mc;

      int min_num_termini = attributeAsInt_(attributes, "min_number_termini");
      if (min_num_termini >= 0 && min_num_termini <= 2)
      {
        params_.enzyme_term_specificity = EnzymaticDigestion::Specificity(min_num_termini);
      }
    }
    else if (element == "search_database") // parent: "search_summary"
    {
      params_.db = attributeAsString_(attributes, "local_path");
      if (params_.db.empty())
      {
        optionalAttributeAsString_(params_.db, attributes, "database_name");
      }
    }
    else if (element == "msms_pipeline_analysis") // root
    {
      std::string date = attributeAsString_(attributes, "date");
      // fix for corrupted xs:dateTime format:
      if ((date[4] == ':') && (date[7] == ':') && (date[10] == ':'))
      {
        error(LOAD, "Format of attribute 'date' in tag 'msms_pipeline_analysis' does not comply with standard 'xs:dateTime'");
        date[4] = '-';
        date[7] = '-';
        date[10] = 'T';
      }
      date_ = asDateTime_(date);
    }
  }

  bool PepXMLFile::lookupAddFromHeader_(double modification_mass,
                                        Size modification_position,
                                        vector<AminoAcidModification> const& header_mods)
  {
    bool found = false;
    for (const auto& m : header_mods)
    {
      //TODO do we really want to allow another tolerance to the masses in the header?
      if (fabs(modification_mass - m.getMass()) < mod_tol_)
      {
        if (StringUtils::hasSubstring(m.getAminoAcid(), current_sequence_[modification_position]))
        {
          current_modifications_
              .emplace_back(m.getRegisteredMod(), modification_position); // position not needed for terminus
          found = true;
          break; // only one modification should match, so we can stop the loop here
        }
      }
    }
    return found;
  }

  void PepXMLFile::onEndElement(const char16_t* qname)
  {
    std::string element = sm_.convert(qname);

    // cout << "End: " << element << "\n";

    if (element == "analysis_summary")
    {
      analysis_summary_ = false;
    }
    else if (element == "search_score_summary")
    {
      search_score_summary_ = false;
    }
    else if (element == "analysis_result") // parent: "search_hit"
    {
      peptide_hit_.addAnalysisResults(current_analysis_result_);
    }
    else if (wrong_experiment_ || analysis_summary_)
    {
      // do nothing here (skip all elements that belong to the wrong experiment
      // or to an analysis summary)
    }
    else if (element == "spectrum_query")
    {
      // clear optional attributes
      native_spectrum_name_ = "";
      experiment_label_ = "";
      swath_assay_ = "";
      status_ = "";
    }
    else if (element == "search_hit")
    {
      AASequence temp_aa_sequence = AASequence::fromString(current_sequence_);

      //Note: using our AASequence::fromString on the modified_sequence of
      // the modification_info element is probably not possible since modifications may have special
      // symbols that we would need to save and lookup additionally
      //TODO one might argue that mods from XML attributes are better specified and should be preferred

      // Modifications explicitly annotated at the current search_hit take preference over
      // implicit fixed mods. Explicitly annotated protein-terminal modifications are kept whatever the evidences
      // say about the protein terminus, since some software does not fill "peptide_prev_aa"/"peptide_next_aa" correctly.
      for (const auto& mod : current_modifications_)
      {
        if (mod.first->getTermSpecificity() == ResidueModification::N_TERM ||
            mod.first->getTermSpecificity() == ResidueModification::PROTEIN_N_TERM)
        {
          if (!temp_aa_sequence.hasNTerminalModification())
          {
            temp_aa_sequence.setNTerminalModification(mod.first);
          }
          else
          {
            warning(LOAD, "Multiple N-term mods specified for search_hit with sequence " + current_sequence_
              + " proceeding with first.");
          }
        }
        else if (mod.first->getTermSpecificity() == ResidueModification::C_TERM ||
                 mod.first->getTermSpecificity() == ResidueModification::PROTEIN_C_TERM)
        {
          if (!temp_aa_sequence.hasCTerminalModification())
          {
            temp_aa_sequence.setCTerminalModification(mod.first);
          }
          else
          {
            warning(LOAD, "Multiple C-term mods specified for search_hit with sequence " + current_sequence_
              + " proceeding with first.");
          }
        }
        else // internal
        {
          if (!temp_aa_sequence[mod.second].isModified())
          {
            temp_aa_sequence.setModification(mod.second, mod.first->getFullId());
          }
          else
          {
            warning(LOAD, "Multiple mods for position " + StringUtils::toStr(mod.second)
              + " specified for search_hit with sequence " + current_sequence_ + " proceeding with first.");
          }
        }
      }

      // Now apply implicit fixed modifications at positions where there is no modification yet.
      for (const auto& mod : fixed_modifications_)
      {
        const ResidueModification* fixed_mod = mod.getRegisteredMod();
        const ResidueModification::TermSpecificity term_spec = fixed_mod->getTermSpecificity();
        const bool n_term = (term_spec == ResidueModification::N_TERM || term_spec == ResidueModification::PROTEIN_N_TERM);
        if (n_term || term_spec == ResidueModification::C_TERM || term_spec == ResidueModification::PROTEIN_C_TERM)
        {
          // a modification of a particular terminal residue (e.g. 'Gln->pyro-Glu (N-term Q)') only applies to peptides
          // with it, and a protein-terminal one not to peptides that the evidences place away from that protein terminus
          // (it does apply if the evidences do not tell)
          if (current_sequence_.empty() ||
              !fitsTerminalResidue(*fixed_mod, n_term ? current_sequence_.front() : current_sequence_.back()) ||
              (isProteinTerminal(*fixed_mod) && atProteinTerminus(peptide_hit_.getPeptideEvidences(), n_term) == 0))
          {
            continue;
          }
          const ResidueModification* present = n_term ? temp_aa_sequence.getNTerminalModification() : temp_aa_sequence.getCTerminalModification();
          if (present == nullptr)
          {
            if (n_term)
            {
              temp_aa_sequence.setNTerminalModification(fixed_mod);
            }
            else
            {
              temp_aa_sequence.setCTerminalModification(fixed_mod);
            }
          }
          else if (present->getFullId() != fixed_mod->getFullId())
          {
            warning(LOAD, std::string("The ") + (n_term ? "N" : "C") + "-terminus of " + current_sequence_ + " carries '" + present->getFullId() +
                          "', so the fixed modification '" + fixed_mod->getFullId() + "' from the search_summary is not added.");
          }
        }
        else // go through the sequence and look for unmodified residues that match:
        {
          for (Size s = 0; s < temp_aa_sequence.size(); s++)
          {
            Residue const* r = &temp_aa_sequence[s];
            if (!r->isModified())
            {
              if (StringUtils::hasSubstring(mod.getAminoAcid(), r->getOneLetterCode()))
              {
                // Note: this calls setModification_ on a new Residue which changes its
                // weight to the weight of the modification (set above)
                temp_aa_sequence.setModification(s,
                                                 ResidueDB::getInstance()->getModifiedResidue(r, mod.getRegisteredMod()->getFullId()));
              }
            }
            //TODO else warn as well? Skip for now.
          }
        }
      }

      peptide_hit_.setSequence(temp_aa_sequence);
      current_peptide_.insertHit(peptide_hit_);
    }
    else if (element == "search_result")
    {
      peptides_->push_back(current_peptide_);
    }
    else if (element == "search_summary")
    {
      // In idXML we only store search engine and date as identifier, but to distinguish two identification runs these values must be unique.
      // As a workaround to support multiple runs, we make the date unique by adding one second for every additional identification run.
      UInt hour, minute, second;
      date_.getTime(hour, minute, second);
      hour = (hour + (minute + (second + 1) / 60) / 60) % 24;
      minute = (minute + (second + 1) / 60) % 60;
      second = (second + 1) % 60;
      date_.setTime(hour, minute, second);

      current_proteins_.back()->setSearchParameters(params_);
      search_summary_ = false;

      // A hit gives a terminal modification only as the mass of the modified terminus. Of a peptide-terminal and a
      // protein-terminal declaration with the same mass (e.g. 'Amidated (C-term)' and 'Amidated (Protein C-term)'),
      // hits at a protein terminus get the protein-terminal one (see "modification_info"), even if the software that
      // wrote the file meant the other one. Point that out once per search:
      std::vector<const AminoAcidModification*> terminal_mods;
      for (const vector<AminoAcidModification>* header_mods : {&variable_modifications_, &fixed_modifications_})
      {
        for (const AminoAcidModification& m : *header_mods)
        {
          if (!m.getTerminus().empty()) terminal_mods.push_back(&m);
        }
      }
      for (const AminoAcidModification* peptide_term : terminal_mods)
      {
        const ResidueModification& peptide_mod = *peptide_term->getRegisteredMod();
        if (isProteinTerminal(peptide_mod)) continue;
        for (const AminoAcidModification* protein_term : terminal_mods)
        {
          const ResidueModification& protein_mod = *protein_term->getRegisteredMod();
          if (isProteinTerminal(protein_mod) && protein_term->getTerminus() == peptide_term->getTerminus() &&
              fabs(protein_term->getMass() - peptide_term->getMass()) < mod_tol_ &&
              (fitsTerminalResidue(protein_mod, peptide_mod.getOrigin()) || fitsTerminalResidue(peptide_mod, protein_mod.getOrigin())))
          {
            warning(LOAD, "The search_summary declares '" + peptide_mod.getFullId() + "' and '" + protein_mod.getFullId() +
                          "' with the same mass, which pepXML cannot tell apart in the hits. Hits at a protein terminus are read with '" +
                          protein_mod.getFullId() + "'.");
          }
        }
      }
    }
  }

  void PepXMLFile::setPreferredFixedModifications(const std::vector<const ResidueModification*>& mods)
  {
    preferred_fixed_modifications_ = mods;
  }

  void PepXMLFile::setPreferredVariableModifications(const std::vector<const ResidueModification*>& mods)
  {
    preferred_variable_modifications_ = mods;
  }

  /*std::vector<int> PepXMLFile::getIsotopeErrorsFromIntSetting_(int intSetting)
  {
    static std::vector<std::vector<int>> cometIsoLists_{{},{1},{1,2},{1,2,3},{-8,-4,4,8},{-1,1,2,3}};
    return cometIsoLists_[intSetting];
  }
  */

} // namespace OpenMS
