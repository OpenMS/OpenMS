// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Eugen Netz $
// $Authors: Lukas Zimmermann, Eugen Netz $
// --------------------------------------------------------------------------
#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/METADATA/PeptideIdentificationList.h>
#include <OpenMS/METADATA/ProteinIdentification.h>
#include <OpenMS/FORMAT/XQuestResultXMLFile.h>
#include <OpenMS/FORMAT/HANDLERS/XQuestResultXMLHandler.h>
#include <OpenMS/FORMAT/Base64.h>
#include <OpenMS/MATH/MathFunctions.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/SYSTEM/PathUtils.h>
#include <fstream>
#include <OpenMS/ANALYSIS/XLMS/OPXLHelper.h>
#include <OpenMS/METADATA/ProteinRunReferences.h>

namespace OpenMS
{
  XQuestResultXMLFile::XQuestResultXMLFile() :
    XMLFile("/SCHEMAS/xQuest_1_0.xsd", "1.0"),
    n_hits_(-1)
  {
  }
  XQuestResultXMLFile::~XQuestResultXMLFile() = default;

  void XQuestResultXMLFile::load(const std::string & filename,
                                 PeptideIdentificationList & pep_ids,
                                 std::vector< ProteinIdentification > & prot_ids
                                )
  {
   Internal::XQuestResultXMLHandler handler(filename, pep_ids, prot_ids);
   this->parse_(filename, &handler);

   this->n_hits_ = handler.getNumberOfHits();
   this->min_score_ = handler.getMinScore();
   this->max_score_ = handler.getMaxScore();

   // this helper function adds additional explicit "xl_target_decoy" meta values derived from parsed data
   OPXLHelper::addXLTargetDecoyMV(pep_ids);
   // this helper function adds beta peptide accessions
   OPXLHelper::addBetaAccessions(pep_ids);
   // this helper function bases the ranked lists of labeled XLMS searches on each light spectrum instead of pairs
   // the second parameter here should be the maximal number of hits per spectrum,
   // but using the total number of hits we will just keep everything contained in the file
   // (just reassigned to single spectra and re-ranked by score)
   pep_ids = OPXLHelper::combineTopRanksFromPairs(pep_ids, this->n_hits_);
   OPXLHelper::removeBetaPeptideHits(pep_ids);
   OPXLHelper::computeDeltaScores(pep_ids);
  }

  int XQuestResultXMLFile::getNumberOfHits() const
  {
    return this->n_hits_;
  }

  double XQuestResultXMLFile::getMinScore() const
  {
    return this->min_score_;
  }

  double XQuestResultXMLFile::getMaxScore() const
  {
    return this->max_score_;
  }

  void XQuestResultXMLFile::store(const std::string& filename, const std::vector<ProteinIdentification>& poid, const PeptideIdentificationList& peid) const
  {
    if (!FileHandler::hasValidExtension(filename, FileTypes::XQUESTXML))
    {
      throw Exception::UnableToCreateFile(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, "invalid file extension, expected '" + FileTypes::typeToName(FileTypes::XQUESTXML) + "'");
    }

    // every peptide identification needs its protein identification run: fail before the file is opened
    ProteinRunReferences::check(poid, peid);

    Internal::XQuestResultXMLHandler handler(poid, peid, filename, schema_version_);
    save_(filename, &handler);
  }

  // version for labeled linkers
  void XQuestResultXMLFile::writeXQuestXMLSpec(const std::string& out_file, const std::string& base_name, const OPXLDataStructs::PreprocessedPairSpectra& preprocessed_pair_spectra, const std::vector< std::pair<Size, Size> >& spectrum_pairs, const std::vector< std::vector< OPXLDataStructs::CrossLinkSpectrumMatch > >& all_top_csms, const PeakMap& spectra, const bool& test_mode)
  {
    // XML Header
    std::ofstream spec_xml_file;
    OPENMS_LOG_INFO << "Writing spec.xml to " << out_file << std::endl;
    spec_xml_file.open(to_path(out_file), std::ios::trunc); // ios::app = append to file, ios::trunc = overwrites file
    // TODO write actual data
    spec_xml_file << R"(<?xml version="1.0" encoding="UTF-8"?><xquest_spectra author="Eugen Netz" deffile="xquest.def" >)" << '\n';

    // collect indices of spectra, that need to be written out
    std::vector <std::pair <Size, Size> > spectrum_indices;

    for (Size i = 0; i < all_top_csms.size(); ++i)
    {
      if (!all_top_csms[i].empty())
      {
        if (all_top_csms[i][0].scan_index_light < spectra.size() && all_top_csms[i][0].scan_index_heavy < spectra.size())
        {
          spectrum_indices.emplace_back(all_top_csms[i][0].scan_index_light, all_top_csms[i][0].scan_index_heavy );
        }
      }
    }

    // loop over list of indices and write out spectra
    for (Size i = 0; i < spectrum_indices.size(); ++i)
    {
      Size scan_index_light = spectrum_indices[i].first;
      Size scan_index_heavy = spectrum_indices[i].second;
      // TODO more correct alternative
      std::string spectrum_light_name = base_name + ".light." + scan_index_light;
      std::string spectrum_heavy_name = base_name + ".heavy." + scan_index_heavy;
      std::string spectrum_name = spectrum_light_name + std::string("_") + spectrum_heavy_name;

      if (scan_index_light < spectra.size() && scan_index_heavy < spectra.size() && i < preprocessed_pair_spectra.spectra_linear_peaks.size() && i < preprocessed_pair_spectra.spectra_xlink_peaks.size())
      {
        // 4 Spectra resulting from a light/heavy spectra pair.  Write for each spectrum, that is written to xquest.xml (should be all considered pairs, or better only those with at least one sensible Hit, meaning a score was computed)
        spec_xml_file << "<spectrum filename=\"" << spectrum_light_name << ".dta" << R"(" type="light">)" << '\n';
        spec_xml_file << getxQuestBase64EncodedSpectrum_(spectra[scan_index_light],std::string(""), test_mode);
        spec_xml_file << "</spectrum>\n";

        spec_xml_file << "<spectrum filename=\"" << spectrum_heavy_name << ".dta" << R"(" type="heavy">)" << '\n';
        spec_xml_file << getxQuestBase64EncodedSpectrum_(spectra[scan_index_heavy],std::string(""), test_mode);
        spec_xml_file << "</spectrum>\n";

        // the preprocessed pair spectra are sorted by another index
        // because some pairs do not yield any hits worth reporting (e.g. no matching peaks), the index from the spectrum matches or spectrum_indices does not address the right pair anymore
        // use find with the pair of spectrum indices to find the correct index for the preprocessed linear and cross-linked ion spectra
        std::vector<std::pair <Size, Size> >::const_iterator pair_it = std::find(spectrum_pairs.begin(), spectrum_pairs.end(), spectrum_indices[i]);
        Size pair_index = std::distance(spectrum_pairs.begin(), pair_it);

        std::string spectrum_common_name = spectrum_name + std::string("_common.txt");
        spec_xml_file << "<spectrum filename=\"" << spectrum_common_name << R"(" type="common">)" << '\n';
        spec_xml_file << getxQuestBase64EncodedSpectrum_(preprocessed_pair_spectra.spectra_linear_peaks[pair_index], spectrum_light_name + ".dta," + spectrum_heavy_name + ".dta", test_mode);
        spec_xml_file << "</spectrum>\n";

        std::string spectrum_xlink_name = spectrum_name + std::string("_xlinker.txt");
        spec_xml_file << "<spectrum filename=\"" << spectrum_xlink_name << R"(" type="xlinker">)" << '\n';
        spec_xml_file << getxQuestBase64EncodedSpectrum_(preprocessed_pair_spectra.spectra_xlink_peaks[pair_index], spectrum_light_name + ".dta," + spectrum_heavy_name + ".dta", test_mode);
        spec_xml_file << "</spectrum>\n";
      }
    }

    spec_xml_file << "</xquest_spectra>\n";
    spec_xml_file.close();

    return;
  }

  // version for label-free linkers
  void XQuestResultXMLFile::writeXQuestXMLSpec(const std::string& out_file, const std::string& base_name, const std::vector< std::vector< OPXLDataStructs::CrossLinkSpectrumMatch > >& all_top_csms, const PeakMap& spectra, const bool& test_mode)
  {
    // std::string spec_xml_filename = base_name + "_matched.spec.xml";
    // XML Header
    std::ofstream spec_xml_file;
    OPENMS_LOG_INFO << "Writing spec.xml to " << out_file << std::endl;
    spec_xml_file.open(to_path(out_file), std::ios::trunc); // ios::app = append to file, ios::trunc = overwrites file
    // TODO write actual data
    spec_xml_file << R"(<?xml version="1.0" encoding="UTF-8"?><xquest_spectra author="Eugen Netz" deffile="xquest.def" >)" << '\n';

    // collect indices of spectra, that need to be written out
    std::vector <Size> spectrum_indices;

    for (Size i = 0; i < all_top_csms.size(); ++i)
    {
      if (!all_top_csms[i].empty())
      {
        if (all_top_csms[i][0].scan_index_light < spectra.size())
        {
          spectrum_indices.push_back(all_top_csms[i][0].scan_index_light);
        }
      }
    }

    // loop over list of indices and write out spectra
    for (Size i = 0; i < spectrum_indices.size(); ++i)
    {
      std::string spectrum_light_name = base_name + ".light." + spectrum_indices[i];
      std::string spectrum_heavy_name = base_name + ".heavy." + spectrum_indices[i];

      std::string spectrum_name = spectrum_light_name + std::string("_") + spectrum_heavy_name;

      // 4 Spectra resulting from a light/heavy spectra pair.  Write for each spectrum, that is written to xquest.xml (should be all considered pairs, or better only those with at least one sensible Hit, meaning a score was computed)
      spec_xml_file << "<spectrum filename=\"" << spectrum_light_name << ".dta" << R"(" type="light">)" << '\n';
      spec_xml_file << getxQuestBase64EncodedSpectrum_(spectra[spectrum_indices[i]],std::string(""), test_mode);
      spec_xml_file << "</spectrum>\n";

      spec_xml_file << "<spectrum filename=\"" << spectrum_heavy_name << ".dta" << R"(" type="heavy">)" << '\n';
      spec_xml_file << getxQuestBase64EncodedSpectrum_(spectra[spectrum_indices[i]],std::string(""), test_mode);
      spec_xml_file << "</spectrum>\n";

      std::string spectrum_common_name = spectrum_name + std::string("_common.txt");
      spec_xml_file << "<spectrum filename=\"" << spectrum_common_name << R"(" type="common">)" << '\n';
      spec_xml_file << getxQuestBase64EncodedSpectrum_(spectra[spectrum_indices[i]], spectrum_light_name + ".dta," + spectrum_heavy_name + ".dta", test_mode);
      spec_xml_file << "</spectrum>\n";

      std::string spectrum_xlink_name = spectrum_name + std::string("_xlinker.txt");
      spec_xml_file << "<spectrum filename=\"" << spectrum_xlink_name << R"(" type="xlinker">)" << '\n';
      spec_xml_file << getxQuestBase64EncodedSpectrum_(spectra[spectrum_indices[i]], spectrum_light_name + ".dta," + spectrum_heavy_name + ".dta", test_mode);
      spec_xml_file << "</spectrum>\n";
    }

    spec_xml_file << "</xquest_spectra>\n";
    spec_xml_file.close();

    return;
  }

  std::string XQuestResultXMLFile::getxQuestBase64EncodedSpectrum_(const PeakSpectrum& spec, const std::string& header, const bool& test_mode)
  {
    std::vector<std::string> in_strings;
    StringList sl;

    double precursor_mz = 0;
    double precursor_z = 0;
    if (!spec.getPrecursors().empty())
    {
      precursor_mz = Math::roundDecimal(spec.getPrecursors()[0].getMZ(), -6);
      precursor_z = spec.getPrecursors()[0].getCharge();
    }

    // header lines
    if (!header.empty()) // common or xlinker spectrum will be reported
    {
      sl.push_back(header + "\n"); // e.g. GUA1372-S14-A-LRRK2_DSS_1A3.03873.03873.3.dta,GUA1372-S14-A-LRRK2_DSS_1A3.03863.03863.3.dta
      sl.push_back(StringUtils::toStr(precursor_mz) + "\n");
      sl.push_back(StringUtils::toStr(precursor_z) + "\n");
    }
    else // light or heavy spectrum will be reported
    {
      sl.push_back(StringUtils::toStr(precursor_mz) + "\t" + StringUtils::toStr(precursor_z) + "\n");
    }

    PeakSpectrum::IntegerDataArray charges;
    if (!spec.getIntegerDataArrays().empty())
    {
      charges = spec.getIntegerDataArrays()[0];
    }

    // write peaks
    for (Size i = 0; i != spec.size(); ++i)
    {
      std::string s;
      s +=StringUtils::toStr(Math::roundDecimal(spec[i].getMZ(), -6)) + "\t";
      s +=StringUtils::toStr(Math::roundDecimal(spec[i].getIntensity(), -4)) + "\t";

      if (!charges.empty())
      {
        s +=StringUtils::toStr(charges[i]);
      }
      else
      {
        s += "0";
      }

      s += "\n";

      sl.push_back(s);
    }

    std::string out = StringUtils::concatenate(sl, "");
    in_strings.push_back(out);

    if (!test_mode)
    {
      std::string out_encoded;
      Base64().encodeStrings(in_strings, out_encoded, false, false);
      std::string out_wrapped;
      wrap_(out_encoded, 76, out_wrapped);
      return out_wrapped;
    }
    else // skip base64 encoding in test mode
    {
      return out;
    }
  }

  void XQuestResultXMLFile::wrap_(const std::string& input, Size width, std::string& output)
  {
    Size start = 0;

    while (start + width < input.size())
    {
      output += StringUtils::substr(input, start, width) + "\n";
      start += width;
    }

    if (start < input.size())
    {
      output += StringUtils::substr(input, start, input.size() - start) + "\n";
    }
  }
}
