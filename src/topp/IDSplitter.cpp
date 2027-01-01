// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Hendrik Weisser $
// $Authors: Hendrik Weisser $
// --------------------------------------------------------------------------

#include <OpenMS/APPLICATIONS/TOPPBase.h>
#include <OpenMS/CONCEPT/HashUtils.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>

#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/METADATA/PeptideIdentificationList.h>
#include <OpenMS/KERNEL/ConsensusMap.h>
#include <OpenMS/KERNEL/FeatureMap.h>
#include <OpenMS/METADATA/ProteinIdentification.h>
#include <OpenMS/METADATA/PeptideIdentification.h>
#include <OpenMS/METADATA/AnnotatedMSRun.h>

#include <algorithm>
#include <unordered_map>

using namespace OpenMS;
using namespace std;

//-------------------------------------------------------------
//Doxygen docu
//-------------------------------------------------------------

/**
@page TOPP_IDSplitter IDSplitter

@brief Splits protein/peptide identifications off of annotated data files.

This performs the reverse operation as IDMapper.

@note Currently mzIdentML (mzid) is not directly supported as an input/output format of this tool. Convert mzid files to/from idXML using @ref TOPP_IDFileConverter if necessary.

<B>The command line parameters of this tool are:</B>
@verbinclude TOPP_IDSplitter.cli
<B>INI file documentation of this tool:</B>
@htmlinclude TOPP_IDSplitter.html
*/

// We do not want this class to show up in the docu:
/// @cond TOPPCLASSES

class TOPPIDSplitter :
  public TOPPBase
{
public:

  TOPPIDSplitter() :
    TOPPBase("IDSplitter", "Splits protein/peptide identifications off of annotated data files")
  {
  }

protected:

  /// Hash of some members of @p peptide that are equal if two peptide identifications are equal.
  /// Meta values are not used (unlike in std::hash<PeptideIdentification>), since operator== allows for
  /// a small difference between floating point values.
  static Size hashPeptideID_(const PeptideIdentification& peptide)
  {
    Size seed = fnv1a_hash_string(peptide.getIdentifier());
    // all NaNs are considered equal
    hash_combine(seed, peptide.hasRT() ? hash_float(peptide.getRT()) : 0);
    hash_combine(seed, peptide.hasMZ() ? hash_float(peptide.getMZ()) : 0);
    for (const PeptideHit& hit : peptide.getHits())
    {
      hash_combine(seed, std::hash<AASequence>{}(hit.getSequence()));
      hash_combine(seed, hash_float(hit.getScore()));
      hash_combine(seed, hash_int(hit.getCharge()));
    }
    return seed;
  }

  /// Remove duplicates, keeping the first occurrence of each peptide identification (in the original order)
  void removeDuplicates_(PeptideIdentificationList & peptides)
  {
    PeptideIdentificationList unique;
    unordered_map<Size, vector<Size>> hash_to_index; // indices in 'unique'
    for (PeptideIdentification& peptide : peptides)
    {
      vector<Size>& candidates = hash_to_index[hashPeptideID_(peptide)];
      const bool duplicate = any_of(candidates.begin(), candidates.end(),
                                    [&](Size index) { return peptide == unique[index]; });
      if (!duplicate)
      {
        candidates.push_back(unique.size());
        unique.push_back(std::move(peptide));
      }
    }
    peptides.swap(unique);
  }

  void registerOptionsAndFlags_() override
  {
    registerInputFile_("in", "<file>", "", "Input file (data annotated with identifications)");
    setValidFormats_("in", ListUtils::create<std::string>("featureXML,consensusXML"));
    registerOutputFile_("out", "<file>", "", "Output file (data without identifications). Either 'out' or 'id_out' are required. They can be used together.", false);
    setValidFormats_("out", ListUtils::create<std::string>("featureXML,consensusXML"));
    registerOutputFile_("id_out", "<file>", "", "Output file (identifications). Either 'out' or 'id_out' are required. They can be used together.", false);
    setValidFormats_("id_out", ListUtils::create<std::string>("idXML"));
  }

  ExitCodes main_(int, const char **) override
  {
    std::string in = getStringOption_("in"), out = getStringOption_("out"),
           id_out = getStringOption_("id_out");

    if (out.empty() && id_out.empty())
    {
      throw Exception::RequiredParameterNotGiven(__FILE__, __LINE__,
                                                 OPENMS_PRETTY_FUNCTION,
                                                 "out/id_out");
    }

    vector<ProteinIdentification> proteins;
    PeptideIdentificationList peptides;

    FileTypes::Type in_type = FileHandler::getType(in);

    if (in_type == FileTypes::FEATUREXML)
    {
      FeatureMap features;
      FileHandler().loadFeatures(in, features, {FileTypes::FEATUREXML});
      features.getUnassignedPeptideIdentifications().swap(peptides);
      for (FeatureMap::Iterator feat_it = features.begin();
           feat_it != features.end(); ++feat_it)
      {
        peptides.insert(peptides.end(),
                        feat_it->getPeptideIdentifications().begin(),
                        feat_it->getPeptideIdentifications().end());
        feat_it->getPeptideIdentifications().clear();
      }
      features.getProteinIdentifications().swap(proteins);
      if (!out.empty())
      {
        addDataProcessing_(features,
                           getProcessingInfo_(DataProcessing::FILTERING));
        FileHandler().storeFeatures(out, features, {FileTypes::FEATUREXML});
      }
    }
    else         // consensusXML
    {
      ConsensusMap consensus;
      FileHandler().loadConsensusFeatures(in, consensus, {FileTypes::CONSENSUSXML});
      consensus.getUnassignedPeptideIdentifications().swap(peptides);
      for (ConsensusMap::Iterator cons_it = consensus.begin();
           cons_it != consensus.end(); ++cons_it)
      {
        peptides.insert(peptides.end(),
                        cons_it->getPeptideIdentifications().begin(),
                        cons_it->getPeptideIdentifications().end());
        cons_it->getPeptideIdentifications().clear();
      }
      consensus.getProteinIdentifications().swap(proteins);
      if (!out.empty())
      {
        addDataProcessing_(consensus,
                           getProcessingInfo_(DataProcessing::FILTERING));
        FileHandler().storeConsensusFeatures(out, consensus, {FileTypes::CONSENSUSXML});
      }
    }

    if (!id_out.empty())
    {
      // IDMapper can match a peptide ID to several overlapping features,
      // resulting in duplicates
      removeDuplicates_(peptides);
      FileHandler().storeIdentifications(id_out, proteins, peptides, {FileTypes::IDXML});
    }

    return EXECUTION_OK;
  }

};


int main(int argc, const char ** argv)
{
  TOPPIDSplitter tool;
  return tool.main(argc, argv);
}

/// @endcond
