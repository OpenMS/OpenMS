// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Andreas Bertsch $
// --------------------------------------------------------------------------

#include <OpenMS/FORMAT/MSPFile.h>

#include <OpenMS/CHEMISTRY/ModificationsDB.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/METADATA/PeptideIdentificationList.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/METADATA/AnnotatedMSRun.h>
#include <OpenMS/SYSTEM/File.h>
#include <OpenMS/SYSTEM/PathUtils.h>

#include <cctype>
#include <cmath>
#include <fstream>
#include <regex>
#include <map>

using namespace std;

namespace OpenMS
{
  namespace
  {
    // Find the N- or C-terminal modification 'name' of a peptide with 'residue' at this end. Returns nullptr if it is unknown.
    const ResidueModification* findTerminalModification_(const Residue& residue, bool n_term, const std::string& name)
    {
      bool multiple_matches(false); // unused
      const ModificationsDB* mod_db = ModificationsDB::getInstance();
      // passing the residue excludes e.g. "Oxidation (C-term G)" for a C-terminal M
      const ResidueModification* mod = mod_db->searchModificationsFast(name, multiple_matches, residue.getOneLetterCode(),
        n_term ? ResidueModification::N_TERM : ResidueModification::C_TERM);
      return mod != nullptr ? mod : mod_db->searchModificationsFast(name, multiple_matches, residue.getOneLetterCode(),
        n_term ? ResidueModification::PROTEIN_N_TERM : ResidueModification::PROTEIN_C_TERM);
    }

    // Set modification 'name' of an entry "position,residue,name" in "Mods=". The entry does not tell whether a
    // modification of the first or last residue is a terminal one. store() writes the terminal one first.
    // SpectraST also writes the modification into the peptide, e.g. "C[160]PEPTIDEK" or "Q[111]PEPTIDEK". 'named' is
    // the peptide with these modifications. An entry for one of them replaces it and must not add a second one.
    void setModification_(AASequence& peptide, const AASequence& named, Size position, const std::string& name)
    {
      if (named[position].isModified())
      {
        peptide.setModification(position, name);
        return;
      }

      const Residue& residue = peptide[position];
      // cysteines are alkylated much more often than termini
      const bool alkylated_cysteine = name == "Carbamidomethyl" && residue.getOneLetterCode() == "C" && !residue.isModified();
      if (!alkylated_cysteine && position == 0 && (!peptide.hasNTerminalModification() || named.hasNTerminalModification()))
      {
        if (const ResidueModification* mod = findTerminalModification_(residue, true, name))
        {
          peptide.setNTerminalModification(mod);
          return;
        }
      }
      if (!alkylated_cysteine && position == peptide.size() - 1 && (!peptide.hasCTerminalModification() || named.hasCTerminalModification()))
      {
        if (const ResidueModification* mod = findTerminalModification_(residue, false, name))
        {
          peptide.setCTerminalModification(mod);
          return;
        }
      }
      peptide.setModification(position, name);
    }
  } // namespace

  MSPFile::MSPFile() :
    DefaultParamHandler("MSPFile")
  {
    defaults_.setValue("parse_headers", "false", "Flag whether header information should be parsed an stored for each spectrum");
    vector<std::string> parse_strings{"true","false"};
    defaults_.setValidStrings("parse_headers", parse_strings);
    defaults_.setValue("parse_peakinfo", "true", "Flag whether the peak annotation information should be parsed and stored for each peak");
    defaults_.setValidStrings("parse_peakinfo", parse_strings);
    defaults_.setValue("parse_firstpeakinfo_only", "true", "Flag whether only the first or all peak annotation information should be parsed and stored for each peak.");
    defaults_.setValidStrings("parse_firstpeakinfo_only", parse_strings);
    defaults_.setValue("instrument", "", "If instrument given, only spectra of these type of instrument (Inst= in header) are parsed");
    defaults_.setValidStrings("instrument", {"","it","qtof","toftof"});

    defaultsToParam_();
  }

  MSPFile::MSPFile(const MSPFile & rhs) = default;

  MSPFile & MSPFile::operator=(const MSPFile & rhs)
  {
    if (this != &rhs)
    {
      DefaultParamHandler::operator=(rhs);
    }
    return *this;
  }

  MSPFile::~MSPFile() = default;

  void MSPFile::load(const std::string & filename, PeptideIdentificationList & ids, PeakMap & exp)
  {
    if (!File::exists(filename))
    {
      throw Exception::FileNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename);
    }
    if (!File::readable(filename))
    {
      throw Exception::FileNotReadable(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename);
    }

    // groups everything inside the shortest pair of parentheses
    const std::regex rex(R"(\((.*?)\))");
    // matches 2+ whitespaces or tabs or returns "   ", "\t", "\r"
    // Note: this is a hack because one of the encountered formats has single whitespaces in quotes.
    // TODO choose a format during construction of the class. If we actually knew how to call and define them.
    const std::regex ws_rex(R"(\s{2,}|\t|\r)");

    exp.reset();
    ids.clear(); // replace (not accumulate): mirror exp.reset() so a reused 'ids' vector does not silently grow across calls

    //set DocumentIdentifier
    exp.setLoadedFileType(filename);
    exp.setLoadedFilePath(filename);

    std::string line;
    ifstream is(to_path(filename));

    std::map<std::string, std::string> modname_to_unimod;
    modname_to_unimod["Pyro-glu"] = "Gln->pyro-Glu";
    modname_to_unimod["CAM"] = "Carbamidomethyl";
    modname_to_unimod["AB_old_ICATd8"] = "ICAT-D:2H(8)";
    modname_to_unimod["AB_old_ICATd0"] = "ICAT-D";

    bool parse_headers(param_.getValue("parse_headers").toBool());
    bool parse_peakinfo(param_.getValue("parse_peakinfo").toBool());
    bool parse_firstpeakinfo_only(param_.getValue("parse_firstpeakinfo_only").toBool());
    std::string instrument(StringUtils::toStr(param_.getValue("instrument")));
    bool inst_type_correct(true);
    [[maybe_unused]] bool spectrast_format(false); // TODO: implement usage
    Size spectrum_number = 0;

    PeakSpectrum spec;

    // line number counter
    Size line_number = 0;

    while (getline(is, line))
    {
      ++line_number;

      if (StringUtils::hasPrefix(line, "Name:"))
      {
        spec.clear(true); // new entry, also after one that was skipped because of its instrument
        vector<std::string> split, split2;
        StringUtils::split(line, ' ', split);
        StringUtils::split(split[1], '/', split2);
        std::string peptide = split2[0];
        // in newer NIST versions, the charge is followed by the modification(s) e.g. "_1(0,A,Acetyl)"
        vector<std::string> split3;
        StringUtils::split(split2[1], '_', split3);
        Int charge = StringUtils::toInt32(split3[0]);

        // remove modifications inside the peptide string, since it is also defined in 'Mods=' comment
        peptide = std::regex_replace(peptide, rex, "");
        PeptideIdentification id;
        id.insertHit(PeptideHit(0, 0, charge, AASequence::fromString(peptide)));
        ids.push_back(id);
        inst_type_correct = true;
      }
      else if (StringUtils::hasPrefix(line, "MW:"))
      {
        vector<std::string> split;
        StringUtils::split(line, ' ', split);
        if (split.size() == 2)
        {
          UInt charge = ids.back().getHits().begin()->getCharge();
          spec.getPrecursors().resize(1);
          // "MW:" is the m/z times the charge (NIST, SpectraST), so it already contains the protons
          spec.getPrecursors()[0].setMZ(StringUtils::toDouble(split[1]) / (double)charge);
        }
      }
      else if (StringUtils::hasPrefix(line, "Comment:"))
      {
        // slow, but we need the modifications from the header and the instrument type
        vector<std::string> split;
        StringUtils::split(line, ' ', split);
        for (vector<std::string>::const_iterator it = split.begin(); it != split.end(); ++it)
        {
          if (!inst_type_correct)
          {
            break;
          }
          if (!instrument.empty() && StringUtils::hasPrefix(*it, "Inst="))
          {
            std::string inst_type = StringUtils::suffix(*it, '=');
            if (instrument != inst_type)
            {
              inst_type_correct = false;
              ids.erase(--ids.end());
            }
            break;
          }

          // NIST, SpectraST, MS2PIP and Oktoberfest all write the m/z to "Parent=", but "MW:" is not always m/z times charge:
          // MS2PIP writes the mass of the uncharged peptide, Oktoberfest the m/z. If both agree, keep "MW:", it can have
          // more digits.
          if (StringUtils::hasPrefix(*it, "Parent="))
          {
            std::string parent = StringUtils::suffix(*it, '=');
            StringUtils::trim(parent); // e.g. "\r"
            const char* begin = parent.data();
            const char* const end = begin + parent.size();
            double parent_mz(0);
            if (StringUtils::extractDouble(begin, end, parent_mz) && begin == end && // ignore it if it is not a number ...
                std::isfinite(parent_mz) && parent_mz > 0 && // ... or cannot be an m/z
                (spec.getPrecursors().empty() || std::fabs(spec.getPrecursors()[0].getMZ() - parent_mz) > 0.01))
            {
              spec.getPrecursors().resize(1);
              spec.getPrecursors()[0].setMZ(parent_mz);
            }
          }

          if (StringUtils::hasPrefix(*it, "Mods=") && *it != "Mods=0")
          {
            std::string mods = StringUtils::suffix(*it, '=');
            // e.g. Mods=2/7,K,Carbamyl/22,K,Carbamyl
            vector<std::string> mod_split;
            StringUtils::split(mods, '/', mod_split);
            if (mod_split.size() <= 1) // e.g. Mods=2(0,A,Acetyl)(11,M,Oxidation)
            {
              mod_split.clear();
              mod_split.emplace_back(StringUtils::prefix(mods, '('));
              Size sz = StringUtils::toInt32(mod_split[0]);
              std::smatch sm;
              std::string::const_iterator cit = mods.cbegin();
              // go through all pairs of parentheses
              while (std::regex_search(cit, mods.cend(), sm, rex) && mod_split.size()-1 <= sz)
              {
                if (sm.size() == 2) // 2 = match
                {
                  mod_split.emplace_back(sm[1].str());
                }
                // set cit to after match
                cit = sm[0].second;
              }
            }
            const AASequence named = ids.back().getHits().begin()->getSequence(); // may have modifications from "Name:"
            AASequence peptide = named;
            for (Size i = 1; i <= (UInt)StringUtils::toInt32(mod_split[0]); ++i)
            {
              vector<std::string> single_mod;
              StringUtils::split(mod_split[i], ',', single_mod);

              std::string mod_name = single_mod[2];
              if (modname_to_unimod.contains(mod_name))
              {
                mod_name = modname_to_unimod[mod_name];
              }
              std::string origin  = single_mod[1];
              const Int position = StringUtils::toInt32(single_mod[0]);

              //cerr << "MSP modification: " << origin << " " << mod_name << " " << position << "\n";

              if (position >= 0 && (Size)position < peptide.size())
              {
                setModification_(peptide, named, position, mod_name);
              }
              else if ((position == -1 && named.hasNTerminalModification()) || (position == -2 && named.hasCTerminalModification()))
              {
                // terminal modification written by SpectraST, e.g. "-1,A,Acetyl". The peptide in "Name:" already has it, but
                // the integer mass can be ambiguous: "n[29]" is read as Dimethyl, even if it is Formyl. Use the exact name.
                const bool n_term = position == -1;
                const ResidueModification* mod = findTerminalModification_(peptide[n_term ? 0 : peptide.size() - 1], n_term, mod_name);
                if (mod == nullptr)
                {
                  OPENMS_LOG_WARN << "MSPFile: unknown terminal modification '" << mod_name << "'. Using the integer mass in the name of the peptide.\n";
                }
                else if (n_term)
                {
                  peptide.setNTerminalModification(mod);
                }
                else
                {
                  peptide.setCTerminalModification(mod);
                }
              }
              else
              {
                cerr << "MSPFile: Error: ignoring modification: '" << line << "' in line " << line_number << "\n";
              }
            }
            vector<PeptideHit> hits(ids.back().getHits());
            hits.begin()->setSequence(peptide);
            ids.back().setHits(hits);
          }
        }

        if (parse_headers && inst_type_correct)
        {
          try
          {
            parseHeader_(line, spec);
          }
          catch (const Exception::InvalidMetaValueName& e) // a key of the comment: name the file
          {
            throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, e.what());
          }
        }
      }
      else if (StringUtils::hasPrefix(line, "Num peaks:") || StringUtils::hasPrefix(line, "NumPeaks:"))
      {
        if (StringUtils::hasPrefix(line, "NumPeaks:"))
        {
          spectrast_format = true;
        }

        // Read only the lines of the peaks. The next line can be the "Name:" of the next entry, since not every program
        // writes a blank line between the entries (e.g. Oktoberfest).
        if (!inst_type_correct)
        {
          while (isdigit(is.peek()) && getline(is, line))
          {
            ++line_number;
          }
        }
        else
        {
          PeptideHit& hitToAnnotate = ids.back().getHits()[0];
          vector<PeptideHit::PeakAnnotation> annots;
          while (isdigit(is.peek()) && getline(is, line))
          {
            ++line_number;
            std::sregex_token_iterator iter(line.begin(),
                                            line.end(),
                                            ws_rex,
                                            -1);
            std::sregex_token_iterator end;
            if (iter == end)
            {
              throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                          line, R"(not <mz><tab/spaces><intensity><tab/spaces>"<annotation>"<tab/spaces>"<comment>" in line )" + StringUtils::toStr(line_number));
            }
            Peak1D peak;
            float mz = StringUtils::toFloat(iter->str());
            peak.setMZ(mz);
            ++iter;
            if (iter == end)
            {
              throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                          line, R"(not <mz><tab/spaces><intensity><tab/spaces>"<annotation>"<tab/spaces>"<comment>" in line )" + StringUtils::toStr(line_number));
            }
            float ity = StringUtils::toFloat(iter->str());
            peak.setIntensity(ity);
            ++iter;
            if (parse_peakinfo && iter != end)
            {
              //e.g. "b32-H2O^3/0.11,y19-H2O^2/0.26"
              std::string annot = iter->str();
              if (StringUtils::hasPrefix(annot, "\"")) StringUtils::unquote(annot); // SpectraST does not use quotes
              if (StringUtils::hasPrefix(annot, "?"))  //"? 2/2 0.6" or "?i 2/2 0.6" whatever i means, it will be lost here
              {
                annots.push_back(PeptideHit::PeakAnnotation{"?", 0, mz, ity});
              }
              else
              {
                if (StringUtils::has(annot, ' ')) annot = StringUtils::prefix(annot, ' '); // in case of different format "b8/-0.07,y9-46/-0.01 2/2 32.4" we only need the first part
                StringList splitstr;
                StringUtils::split(annot, ',', splitstr);
                for (auto& str : splitstr)
                {
                  std::string splitstrprefix = StringUtils::prefix(str, '/');
                  // SpectraST, e.g. "[y5^2/0.01]": the closing bracket is already cut off, unless there is no mass difference
                  const bool in_brackets = StringUtils::hasPrefix(splitstrprefix, "[");
                  if (in_brackets && StringUtils::hasSuffix(splitstrprefix, "]")) splitstrprefix.pop_back();
                  int charge = 1;
                  StringList splitstr2;
                  StringUtils::split(splitstrprefix, '^', splitstr2);
                  if (splitstr2.size() > 1)
                  {
                    // isotope peak, e.g. "y9^2i" (SpectraST), "y9^2+i" or "y9^2+2i" (NIST): the isotope is part of the annotation,
                    // as in "y9i", "y9+i" or "y9+2i" without a charge
                    if (StringUtils::hasSuffix(splitstr2[1], "i"))
                    {
                      const Size isotope = splitstr2[1].find_first_not_of("0123456789");
                      splitstr2[0] += splitstr2[1].substr(isotope);
                      splitstr2[1].resize(isotope);
                    }
                    charge = StringUtils::toInt32(splitstr2[1]);
                  }
                  if (in_brackets) splitstr2[0] += ']';
                  annots.push_back(PeptideHit::PeakAnnotation{splitstr2[0], charge, mz, ity});
                  if (parse_firstpeakinfo_only) break;
                }
              }
            }
            else if (parse_peakinfo)
            {
              throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                          line, "Requested reading peak info but no annotation found for line " + StringUtils::toStr(line_number));
            }
            spec.push_back(peak);
          }
          hitToAnnotate.setPeakAnnotations(annots);
          spec.setNativeID(std::string("index=") + spectrum_number);
          exp.addSpectrum(spec);
        }
        spectrum_number++;
      }
    }
  }

  void MSPFile::load(const std::string & filename, AnnotatedMSRun & annot_exp)
  {
    // use existing load function
    PeptideIdentificationList ids;
    MSExperiment exp;
    this->load(filename, ids, exp);

    // Convert to the new data structure (one PeptideIdentification per spectrum)
    annot_exp.setPeptideIdentifications(std::move(ids));
    annot_exp.getMSExperiment() = std::move(exp);
  }

  void MSPFile::parseHeader_(const std::string & header, PeakSpectrum & spec)
  {
    // first header from std_protein of NIST spectra DB
    // Spec=Consensus Pep=Tryptic Fullname=R.AAANFFSASCVPCADQSSFPK.L/2 Mods=0 Parent=1074.480 Inst=it Mz_diff=0.500 Mz_exact=1074.4805 Mz_av=1075.204 Protein="TRFE_BOVIN" Organism="Protein Standard" Se=2^X23:ex=3.1e-008/1.934e-005,td=5.14e+007/2.552e+019,sd=0/0,hs=45.8/5.661,bs=6.3e-021,b2=1.2e-015,bd=5.87e+020^O22:ex=3.24e-005/0.0001075,td=304500/5.909e+297,pr=3.87e-007/1.42e-006,bs=1.65e-301,b2=1.25e-008,bd=1.3e+299 Sample=1/bovine-serotransferrin_cam,23,26 Nreps=23/34 Missing=0.3308/0.0425 Parent_med=1074.88/0.23 Max2med_orig=22.1/9.5 Dotfull=0.618/0.029 Dot_cons=0.728/0.040 Unassign_all=0.161 Unassigned=0.000 Dotbest=0.70 Naa=21 DUScorr=2.3/3.8/0.61 Dottheory=0.86 Pfin=4.3e+010 Probcorr=1 Tfratio=8e+008 Specqual=0.0
    vector<std::string> split;
    StringUtils::split(header, ' ', split);

    for (vector<std::string>::const_iterator it = split.begin(); it != split.end(); ++it)
    {
      vector<std::string> split2;
      std::string tmp = *it;
      StringUtils::trim(tmp);
      StringUtils::split(tmp, '=', split2);
      if (split2.size() == 2)
      {
        spec.setMetaValue(split2[0], split2[1]);
      }
    }
  }

  //TODO adapt store to write new? format
  void MSPFile::store(const std::string & filename, const AnnotatedMSRun & exp) const
  {
    if (!FileHandler::hasValidExtension(filename, FileTypes::MSP))
    {
      throw Exception::UnableToCreateFile(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
          filename, "invalid file extension, expected '" + FileTypes::typeToName(FileTypes::MSP) + "'");
    }

    if (!File::writable(filename))
    {
      throw Exception::FileNotWritable(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename);
    }

    ofstream out(to_path(filename));

    for (auto [spectrum, peptide_id] : exp)
    {
      if (!peptide_id.getHits().empty())
      {
        PeptideHit hit = peptide_id.getHits()[0];
        std::string peptide;
        for (const Residue& pit : hit.getSequence())
        {
          if (pit.isModified() && pit.getOneLetterCode() == "M" &&
              fabs(pit.getModification()->getDiffFormula().getMonoWeight() - 16.0) < 0.01)
          {
            peptide += "M(O)"; // TODO why are we writing specifically only oxidations?
          }
          else
          {
            peptide += pit.getOneLetterCode();
          }
        }
        out << "Name: " << peptide << "/" << hit.getCharge() << "\n";
        // m/z times charge, as in the libraries of NIST and SpectraST
        out << "MW: " << StringUtils::toStr(hit.getSequence().getMonoWeight(Residue::Full, hit.getCharge())) << "\n";
        out << "Comment:";

        // modifications
        // e.g. 2/9,C,Carbamidomethyl/12,C,Carbamidomethyl
        Size num_mods(0);
        vector<std::string> modifications;
        if (hit.getSequence().hasNTerminalModification())
        {
          std::string mod = hit.getSequence().getNTerminalModificationName();
          ++num_mods;
          std::string modification = "0," + hit.getSequence().begin()->getOneLetterCode() + "," + mod;
          modifications.push_back(modification);
        }
        if (hit.getSequence().hasCTerminalModification())
        {
          std::string mod = hit.getSequence().getCTerminalModificationName();
          ++num_mods;
          Size last = hit.getSequence().size() - 1;
          std::string modification = StringUtils::toStr(last) + "," + hit.getSequence()[last].getOneLetterCode() + "," + mod;
          modifications.push_back(modification);
        }

        // @improvement improve writing support (Andreas)
        UInt pos(0);
        for (AASequence::ConstIterator pit = hit.getSequence().begin(); pit != hit.getSequence().end(); ++pit, ++pos)
        {
          if (!pit->isModified())
          {
            continue;
          }

          std::string mod = pit->getModificationName();
          std::string res = pit->getOneLetterCode();
          ++num_mods;
          std::string modification =StringUtils::toStr(pos) + "," + res + "," + mod;
          modifications.push_back(modification);
        }

        std::string mods = StringUtils::concatenate(modifications, "/");
        if (!mods.empty())
        {
          out << " Mods=" << StringUtils::toStr(num_mods)  << "/" << mods;
        }
        else
        {
          out << " Mods=0";
        }
        out << " Inst=it\n";         // @improvement write instrument type, protein...and other information
        out << "Num peaks: " << spectrum.size() << "\n";

        // normalize to 10,000
        PeakSpectrum rich_spec = spectrum;
        double max_int(0);
        for (const Peak1D& sit : rich_spec)
        {
          if (sit.getIntensity() > max_int)
          {
            max_int = sit.getIntensity();
          }
        }

        if (max_int != 0)
        {
          for (Peak1D& sit : rich_spec)
          {
            sit.setIntensity(sit.getIntensity() / max_int * 10000.0);
          }
        }
        else
        {
          cerr << "MSPFile: spectrum contains only zero intensities!" << endl;
        }

        int ion_name = -1;
        for (Size k = 0; k < rich_spec.getStringDataArrays().size(); k++)
        {
          if (rich_spec.getStringDataArrays()[k].getName() == Constants::UserParam::IonNames)
          {
            ion_name = (int)k;
            break;
          }
        }

        Size k = 0;
        for (const Peak1D& sit : rich_spec)
        {
          out << sit.getPosition()[0] << "\t" << sit.getIntensity() << "\t";
          if (ion_name >= 0)
          {
            out << "\"" << rich_spec.getStringDataArrays()[ion_name][k] << "\"";
            k++;
          }
          else
          {
            out << "\"?\"";
          }
          out << "\n";
        }
        out << "\n";
      }
    }
  }

} // namespace OpenMS
