// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Clemens Groepl, Marc Sturm, Mathias Walzer $
// --------------------------------------------------------------------------


#include <OpenMS/FORMAT/HANDLERS/ConsensusXMLHandler.h>

#include <OpenMS/CHEMISTRY/ProteaseDB.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/CONCEPT/UniqueIdGenerator.h>
#include <OpenMS/FORMAT/IdXMLFile.h>
#include <OpenMS/FORMAT/ModificationDefinitionIO.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/METADATA/DataProcessing.h>
#include <OpenMS/SYSTEM/File.h>
#include <OpenMS/METADATA/ProteinRunReferences.h>

#include <algorithm>
#include <cctype>
#include <map>
#include <fstream>
#include <type_traits>

using namespace std;

namespace OpenMS::Internal
{
  ConsensusXMLHandler::ConsensusXMLHandler(ConsensusMap& map, const std::string& filename) :
    XMLHandler("", "1.7"),
    ProgressLogger(),
    act_cons_element_(),
    last_meta_(nullptr)
  {
    consensus_map_ = &map;
    file_ = filename;
    ascii_only_output_ = true; // the document declares ISO-8859-1: write non-ASCII characters as character references
  }

  ConsensusXMLHandler::ConsensusXMLHandler(const ConsensusMap& map, const MapPeptideIdentifications& identifications, const std::string& filename) :
    XMLHandler("", "1.7"),
    ProgressLogger(),
    act_cons_element_(),
    last_meta_(nullptr)
  {
    cconsensus_map_ = &map;
    write_identifications_ = &identifications;
    file_ = filename;
    ascii_only_output_ = true; // the document declares ISO-8859-1: write non-ASCII characters as character references
  }

  ConsensusXMLHandler::~ConsensusXMLHandler() = default;

  PeakFileOptions& ConsensusXMLHandler::getOptions()
  {
    return options_;
  }

  void ConsensusXMLHandler::setOptions(const PeakFileOptions& options)
  {
    options_ = options;
  }

  const PeakFileOptions& ConsensusXMLHandler::getOptions() const
  {
    return options_;
  }

  void ConsensusXMLHandler::onEndElement(const char16_t* qname)
  {
    std::string tag = sm_.convert(qname);
    open_tags_.pop_back();

    if (tag == "consensusElement")
    {
      if ((!options_.hasRTRange() || options_.getRTRange().encloses(act_cons_element_.getRT())) && (!options_.hasMZRange() || options_.getMZRange().encloses(
                                                                                                      act_cons_element_.getMZ())) && (!options_.hasIntensityRange() || options_.getIntensityRange().encloses(act_cons_element_.getIntensity())))
      {
        consensus_map_->push_back(act_cons_element_);
        if (!act_peptides_.empty())
        {
          identifications_.features[{consensus_map_->size() - 1}] = std::move(act_peptides_);
        }
      }
      act_peptides_.clear();
      last_meta_ = nullptr;
    }
    else if (tag == "IdentificationRun")
    {
      // post processing of ProteinGroups (hack)
      getProteinGroups_(prot_id_.getProteinGroups(), "protein_group");
      getProteinGroups_(prot_id_.getIndistinguishableProteins(),
                        "indistinguishable_proteins");
      // older files may contain an empty file list, which names no files
      prot_id_.removeEmptyPrimaryMSRunPaths();
      identifications_.proteins.emplace_back(std::move(prot_id_));
      prot_id_ = ProteinIdentification();
      last_meta_ = nullptr;
    }
    else if (tag == "SearchParameters")
    {
      ModificationDefinitionIO::registerFrom(search_param_); // before any peptide sequence is parsed
      prot_id_.setSearchParameters(search_param_);
      search_param_ = ProteinIdentification::SearchParameters();
    }
    else if (tag == "FixedModification")
    {
      last_meta_ = &search_param_;
    }
    else if (tag == "VariableModification")
    {
      last_meta_ = &search_param_;
    }
    else if (tag == "ProteinHit")
    {
      prot_id_.insertHit(prot_hit_);
      last_meta_ = &prot_id_;
    }
    else if (tag == "PeptideIdentification")
    {
      act_peptides_.emplace_back(std::move(pep_id_));
      pep_id_ = PeptideIdentification();
      last_meta_ = &act_cons_element_;
    }
    else if (tag == "UnassignedPeptideIdentification")
    {
      identifications_.unassigned.emplace_back(std::move(pep_id_));
      pep_id_ = PeptideIdentification();
      last_meta_ = consensus_map_;
    }
    else if (tag == "PeptideHit")
    {
      pep_hit_.setPeptideEvidences(peptide_evidences_);
      pep_id_.insertHit(pep_hit_);
      last_meta_ = &pep_id_;
    }
    else if (tag == "consensusXML")
    {
      endProgress();
    }
  }

  void ConsensusXMLHandler::onCharacters(const char16_t* /*chars*/, Size /*length*/)
  {
  }

  void ConsensusXMLHandler::onStartElement(const char16_t* qname, const XMLAttributes& attributes)
  {
    const std::string& parent_tag = (open_tags_.empty() ? "" : open_tags_.back());
    open_tags_.push_back(sm_.convert(qname));
    const std::string& tag = open_tags_.back();

    std::string tmp_str;
    if (tag == "map")
    {
      setProgress(++progress_);
      Size last_map = attributeAsInt_(attributes, "id");
      last_meta_ = &consensus_map_->getColumnHeaders()[last_map];
      consensus_map_->getColumnHeaders()[last_map].filename = attributeAsString_(attributes, "name");
      std::string unique_id;
      if (XMLHandler::optionalAttributeAsString_(unique_id, attributes, "unique_id"))
      {
        UniqueIdInterface tmp;
        tmp.setUniqueId(unique_id);
        consensus_map_->getColumnHeaders()[last_map].unique_id = tmp.getUniqueId();
      }
      std::string label;
      if (XMLHandler::optionalAttributeAsString_(label, attributes, "label"))
      {
        consensus_map_->getColumnHeaders()[last_map].label = label;
      }
      UInt size;
      if (XMLHandler::optionalAttributeAsUInt_(size, attributes, "size"))
      {
        consensus_map_->getColumnHeaders()[last_map].size = size;
      }
    }
    else if (tag == "consensusElement")
    {
      setProgress(++progress_);
      act_cons_element_ = ConsensusFeature();
      last_meta_ = &act_cons_element_;
      // quality
      if (double quality; optionalAttributeAsDouble_(quality, attributes, "quality"))
      {
        act_cons_element_.setQuality(quality);
      }
      // charge
      if (Int charge; optionalAttributeAsInt_(charge, attributes, "charge"))
      {
        act_cons_element_.setCharge(charge);
      }
      // unique id
      act_cons_element_.setUniqueId(attributeAsString_(attributes, "id"));
      last_meta_ = &act_cons_element_;
    }
    else if (tag == "centroid")
    {
      tmp_str = attributeAsString_(attributes, "rt");
      if (!tmp_str.empty())
      {
        pos_[Peak2D::RT] = asDouble_(tmp_str);
      }

      tmp_str = attributeAsString_(attributes, "mz");
      if (!tmp_str.empty())
      {
        pos_[Peak2D::MZ] = asDouble_(tmp_str);
      }

      tmp_str = attributeAsString_(attributes, "it");
      if (!tmp_str.empty())
      {
        it_ = asDouble_(tmp_str);
      }

    }
    else if (tag == "element")
    {
      FeatureHandle act_index_tuple;
      UniqueIdInterface tmp_unique_id_interface;

      tmp_str = attributeAsString_(attributes, "map");
      if (!tmp_str.empty())
      {
        tmp_unique_id_interface.setUniqueId(tmp_str);
        UInt64 map_index = tmp_unique_id_interface.getUniqueId();

        tmp_str = attributeAsString_(attributes, "id");
        if (!tmp_str.empty())
        {
          tmp_unique_id_interface.setUniqueId(tmp_str);
          UInt64 unique_id = tmp_unique_id_interface.getUniqueId();

          act_index_tuple.setMapIndex(map_index);
          act_index_tuple.setUniqueId(unique_id);

          tmp_str = attributeAsString_(attributes, "rt");
          DPosition<2> pos;
          pos[0] = asDouble_(tmp_str);
          tmp_str = attributeAsString_(attributes, "mz");
          pos[1] = asDouble_(tmp_str);

          act_index_tuple.setPosition(pos);
          act_index_tuple.setIntensity(attributeAsDouble_(attributes, "it"));

          Int charge = 0;
          if (optionalAttributeAsInt_(charge, attributes, "charge"))
          {
            act_index_tuple.setCharge(charge);
          }

          act_cons_element_.insert(std::move(act_index_tuple));
        }
      }
      act_cons_element_.getPosition() = pos_;
      act_cons_element_.setIntensity(it_);
    }
    else if (tag == "consensusXML")
    {
      startProgress(0, 0, "loading consensusXML file");
      progress_ = 0;
      setProgress(++progress_);
      //check file version against schema version
      std::string file_version;
      optionalAttributeAsString_(file_version, attributes, "version");
      if (file_version.empty())
      {
        file_version = "1.0"; //default version is 1.0
      }
      if (StringUtils::toDouble(file_version) > StringUtils::toDouble(version_))
      {
        warning(LOAD, "The XML file (" + file_version + ") is newer than the parser (" + version_ + "). This might lead to undefined program behavior.");
      }
      // handle document id
      std::string document_id;
      if (optionalAttributeAsString_(document_id, attributes, "document_id"))
      {
        consensus_map_->setIdentifier(document_id);
      }
      // handle unique id
      std::string unique_id;
      if (optionalAttributeAsString_(unique_id, attributes, "id"))
      {
        consensus_map_->setUniqueId(unique_id);
      }
      // TODO The next four lines should be removed in OpenMS 1.7 or so!
      if (optionalAttributeAsString_(unique_id, attributes, "unique_id"))
      {
        consensus_map_->setUniqueId(unique_id);
      }
      //handle experiment type
      std::string experiment_type;
      if (optionalAttributeAsString_(experiment_type, attributes, "experiment_type"))
      {
        consensus_map_->setExperimentType(experiment_type);
      }
      last_meta_ = consensus_map_;
    }
    else if (tag == "userParam" || tag == "UserParam") // remain backwards compatible. Correct is "UserParam"
    {
      if (last_meta_ == nullptr)
      {
        fatalError(LOAD,std::string("Unexpected UserParam in tag '") + parent_tag + "'");
      }

      std::string name = attributeAsString_(attributes, "name");
      std::string type = attributeAsString_(attributes, "type");

      if (type == "int")
      {
        last_meta_->setMetaValue(name, attributeAsInt_(attributes, "value"));
      }
      else if (type == "float")
      {
        last_meta_->setMetaValue(name, attributeAsDouble_(attributes, "value"));
      }
      else if (type == "intList")
      {
        last_meta_->setMetaValue(name, attributeAsIntList_(attributes, "value"));
      }
      else if (type == "floatList")
      {
        last_meta_->setMetaValue(name, attributeAsDoubleList_(attributes, "value"));
      }
      else if (type == "stringList")
      {
        last_meta_->setMetaValue(name, attributeAsStringList_(attributes, "value"));
      }
      else if (type == "string")
      {
        last_meta_->setMetaValue(name, (std::string) attributeAsString_(attributes, "value"));
      }
      else
      {
        fatalError(LOAD,std::string("Invalid UserParam type '") + type + "'");
      }
    }
    else if (tag == "IdentificationRun")
    {
      setProgress(++progress_);
      prot_id_.setSearchEngine(attributeAsString_(attributes, "search_engine"));
      prot_id_.setSearchEngineVersion(attributeAsString_(attributes, "search_engine_version"));
      prot_id_.setDateTime(DateTime::fromString(attributeAsString_(attributes, "date")));
      // set identifier
      // always generate a unique id to link a ProteinIdentification and the corresponding PeptideIdentifications
      // , since any FeatureLinker might just carelessly concatenate PepIDs from different FeatureMaps.
      // If these FeatureMaps have identical identifiers (SearchEngine time + type match exactly), then ALL PepIDs would be falsely attributed
      // to a single ProtID...

      std::string id = attributeAsString_(attributes, "id");
      while (true)
      { // loop until the identifier is unique (should be on the first iteration -- very(!) unlikely it will not be unique)
        // Note: technically, it would be preferable to prefix the UID for faster string comparison, but this results in random write-orderings during file store (breaks tests)
        std::string identifier = prot_id_.getSearchEngine() + '_' + attributeAsString_(attributes, "date") + '_' + StringUtils::toStr(UniqueIdGenerator::getUniqueId());

        if (!id_identifier_.contains(id))
        {
          prot_id_.setIdentifier(identifier);
          id_identifier_[id] = identifier;
          break;
        }
      }
    }
    else if (tag == "SearchParameters")
    {
      //load parameters
      search_param_.db = attributeAsString_(attributes, "db");
      search_param_.db_version = attributeAsString_(attributes, "db_version");
      optionalAttributeAsString_(search_param_.taxonomy, attributes, "taxonomy");
      search_param_.charges = attributeAsString_(attributes, "charges");
      optionalAttributeAsUInt_(search_param_.missed_cleavages, attributes, "missed_cleavages");
      search_param_.fragment_mass_tolerance = attributeAsDouble_(attributes, "peak_mass_tolerance");
      std::string peak_unit;
      optionalAttributeAsString_(peak_unit, attributes, "peak_mass_tolerance_ppm");
      search_param_.fragment_mass_tolerance_ppm = peak_unit == "true" ? true : false;
      search_param_.precursor_mass_tolerance = attributeAsDouble_(attributes, "precursor_peak_tolerance");
      std::string precursor_unit;
      optionalAttributeAsString_(precursor_unit, attributes, "precursor_peak_tolerance_ppm");
      search_param_.precursor_mass_tolerance_ppm = precursor_unit == "true" ? true : false;
      //mass type
      std::string mass_type = attributeAsString_(attributes, "mass_type");
      if (mass_type == "monoisotopic")
      {
        search_param_.mass_type = ProteinIdentification::PeakMassType::MONOISOTOPIC;
      }
      else if (mass_type == "average")
      {
        search_param_.mass_type = ProteinIdentification::PeakMassType::AVERAGE;
      }
      //enzyme
      std::string enzyme;
      optionalAttributeAsString_(enzyme, attributes, "enzyme");
      if (ProteaseDB::getInstance()->hasEnzyme(enzyme))
      {
        search_param_.digestion_enzyme = *(ProteaseDB::getInstance()->getEnzyme(enzyme));
      }
      last_meta_ = &search_param_;
    }
    else if (tag == "FixedModification")
    {
      search_param_.fixed_modifications.push_back(attributeAsString_(attributes, "name"));
      //change this line as soon as there is a MetaInfoInterface for modifications (Andreas)
      last_meta_ = nullptr;
    }
    else if (tag == "VariableModification")
    {
      search_param_.variable_modifications.push_back(attributeAsString_(attributes, "name"));
      //change this line as soon as there is a MetaInfoInterface for modifications (Andreas)
      last_meta_ = nullptr;
    }
    else if (tag == "ProteinIdentification")
    {
      prot_id_.setScoreType(attributeAsString_(attributes, "score_type"));

      //optional significance threshold
      double tmp = 0.0;
      optionalAttributeAsDouble_(tmp, attributes, "significance_threshold");
      if (tmp != 0.0)
      {
        prot_id_.setSignificanceThreshold(tmp);
      }

      //score orientation
      prot_id_.setHigherScoreBetter(asBool_(attributeAsString_(attributes, "higher_score_better")));

      last_meta_ = &prot_id_;
    }
    else if (tag == "ProteinHit")
    {
      setProgress(++progress_);
      prot_hit_ = ProteinHit();
      std::string accession = attributeAsString_(attributes, "accession");
      prot_hit_.setAccession(accession);
      prot_hit_.setScore(attributeAsDouble_(attributes, "score"));

      // coverage
      if (double coverage; optionalAttributeAsDouble_(coverage, attributes, "coverage"))
      {
        prot_hit_.setCoverage(coverage);
      }

      //sequence
      std::string tmp;
      optionalAttributeAsString_(tmp, attributes, "sequence");
      prot_hit_.setSequence(tmp);

      last_meta_ = &prot_hit_;

      //insert id and accession to map
      proteinid_to_accession_[attributeAsString_(attributes, "id")] = accession;
      proteinid_to_run_[attributeAsString_(attributes, "id")] = prot_id_.getIdentifier();
    }
    else if (tag == "PeptideIdentification" || tag == "UnassignedPeptideIdentification")
    {
      std::string id = attributeAsString_(attributes, "identification_run_ref");
      const auto run = id_identifier_.find(id);
      if (run == id_identifier_.end())
      {
        fatalError(LOAD, ProteinRunReferences::missingRunMessage(id) + " (identification_run_ref)");
      }
      pep_id_.setIdentifier(run->second);

      pep_id_.setScoreType(attributeAsString_(attributes, "score_type"));

      //optional significance threshold
      double tmp = 0.0;
      optionalAttributeAsDouble_(tmp, attributes, "significance_threshold");
      if (tmp != 0.0) pep_id_.setSignificanceThreshold(tmp);

      //score orientation
      pep_id_.setHigherScoreBetter(asBool_(attributeAsString_(attributes, "higher_score_better")));

      //MZ
      if (double mz; optionalAttributeAsDouble_(mz, attributes, "MZ"))
      {
        pep_id_.setMZ(mz);
      }
      //RT
      if (double rt; optionalAttributeAsDouble_(rt, attributes, "RT"))
      {
        pep_id_.setRT(rt);
      }

      if (std::string ref; optionalAttributeAsString_(ref, attributes, "spectrum_reference"))
      {
        pep_id_.setSpectrumReference( ref);
      }

      last_meta_ = &pep_id_;
    }
    else if (tag == "PeptideHit")
    {
      setProgress(++progress_);
      pep_hit_ = PeptideHit();
      peptide_evidences_ = vector<PeptideEvidence>();
      pep_hit_.setCharge(attributeAsInt_(attributes, "charge"));
      pep_hit_.setScore(attributeAsDouble_(attributes, "score"));
      pep_hit_.setSequence(AASequence::fromString(std::string(attributeAsString_(attributes, "sequence"))));

      //parse optional protein ids to determine accessions
      std::string accession_string;
      if (optionalAttributeAsString_(accession_string, attributes, "protein_refs"))
      {
        StringUtils::trim(accession_string);
        vector<std::string> accessions;
        StringUtils::split(accession_string, ' ', accessions);
        if (!accession_string.empty() && accessions.empty())
        {
          accessions.push_back(std::move(accession_string));
        }

        for (vector<std::string>::const_iterator it = accessions.begin(); it != accessions.end(); ++it)
        {
          std::map<std::string, std::string>::const_iterator it2 = proteinid_to_accession_.find(*it);
          if (it2 != proteinid_to_accession_.end())
          {
            // a peptide hit references the protein hits of its peptide identification's run (no other run's)
            if (proteinid_to_run_[*it] != pep_id_.getIdentifier())
            {
              fatalError(LOAD, std::string("Invalid protein reference '") + *it + "': protein " + it2->second + " is no protein hit of the peptide identification's run");
            }
            PeptideEvidence pe;
            pe.setProteinAccession(it2->second);
            peptide_evidences_.push_back(std::move(pe));
          }
          else
          {
            fatalError(LOAD,std::string("Invalid protein reference '") + *it + "'");
          }
        }
      }

      //aa_before
      std::string tmp; 
      std::vector<std::string> splitted;
      if (optionalAttributeAsString_(tmp, attributes, "aa_before"))
      {
        StringUtils::split(tmp, ' ', splitted);
        for (Size i = 0; i != splitted.size(); ++i)
        { 
          if (peptide_evidences_.size() < i + 1) 
          {
            peptide_evidences_.emplace_back();
          }
          peptide_evidences_[i].setAABefore(splitted[i][0]);
        }
      }

      //aa_after
      if (optionalAttributeAsString_(tmp, attributes, "aa_after"))
      {
        StringUtils::split(tmp, ' ', splitted);
        for (Size i = 0; i != splitted.size(); ++i)
        { 
          if (peptide_evidences_.size() < i + 1) 
          {
            peptide_evidences_.emplace_back();
          }
          peptide_evidences_[i].setAAAfter(splitted[i][0]);
        }
      }

      //start
      if (optionalAttributeAsString_(tmp, attributes, "start"))
      {
        StringUtils::split(tmp, ' ', splitted);
        for (Size i = 0; i != splitted.size(); ++i)
        { 
          if (peptide_evidences_.size() < i + 1) 
          {
            peptide_evidences_.emplace_back();
          }
          peptide_evidences_[i].setStart(StringUtils::toInt32(splitted[i]));
        }
      }

      //end
      if (optionalAttributeAsString_(tmp, attributes, "end"))
      {
        StringUtils::split(tmp, ' ', splitted);
        for (Size i = 0; i != splitted.size(); ++i)
        { 
          if (peptide_evidences_.size() < i + 1) 
          {
            peptide_evidences_.emplace_back();
          }
          peptide_evidences_[i].setEnd(StringUtils::toInt32(splitted[i]));
        }
      }

      last_meta_ = &pep_hit_;
    }
    else if (tag == "dataProcessing")
    {
      setProgress(++progress_);
      DataProcessing tmp;
      tmp.setCompletionTime(asDateTime_(attributeAsString_(attributes, "completion_time")));
      consensus_map_->getDataProcessing().push_back(std::move(tmp));
      last_meta_ = &(consensus_map_->getDataProcessing().back());
    }
    else if (tag == "software" && parent_tag == "dataProcessing")
    {
      consensus_map_->getDataProcessing().back().getSoftware().setName(attributeAsString_(attributes, "name"));
      consensus_map_->getDataProcessing().back().getSoftware().setVersion(attributeAsString_(attributes, "version"));
    }
    else if (tag == "processingAction" && parent_tag == "dataProcessing")
    {
      std::string name = attributeAsString_(attributes, "name");
      for (Size i = 0; i < DataProcessing::SIZE_OF_PROCESSINGACTION; ++i)
      {
        if (name == DataProcessing::NamesOfProcessingAction[i])
        {
          consensus_map_->getDataProcessing().back().getProcessingActions().insert((DataProcessing::ProcessingAction) i);
        }
      }
    }
  }

  void ConsensusXMLHandler::writeTo(std::ostream& os)
  {
    const ConsensusMap& consensus_map = *(cconsensus_map_);

    startProgress(0, 0, "storing consensusXML file");
    progress_ = 0;
    setProgress(++progress_);

    setProgress(++progress_);
    os << "<?xml version=\"1.0\" encoding=\"ISO-8859-1\"?>\n";
    os << "<?xml-stylesheet type=\"text/xsl\" href=\"https://www.openms.de/xml-stylesheet/ConsensusXML.xsl\" ?>\n";

    setProgress(++progress_);
    os << "<consensusXML version=\"" << version_ << "\"";
    // file id
    if (!consensus_map.getIdentifier().empty())
    {
      os << " document_id=\"" << writeXMLEscapeASCII(consensus_map.getIdentifier()) << "\"";
    }
    // unique id
    if (consensus_map.hasValidUniqueId())
    {
      os << " id=\"cm_" << consensus_map.getUniqueId() << "\"";
    }
    if (!consensus_map.getExperimentType().empty())
    {
      os << " experiment_type=\"" << writeXMLEscapeASCII(consensus_map.getExperimentType()) << "\"";
    }
    os
      << " xsi:noNamespaceSchemaLocation=\"https://raw.githubusercontent.com/OpenMS/OpenMS/develop/share/OpenMS/SCHEMAS/ConsensusXML_1_7.xsd\" xmlns:xsi=\"http://www.w3.org/2001/XMLSchema-instance\">\n";

    // user param
    writeUserParam_("UserParam", os, consensus_map, 1);
    setProgress(++progress_);

    // write data processing
    for (Size i = 0; i < consensus_map.getDataProcessing().size(); ++i)
    {
      const DataProcessing& processing = consensus_map.getDataProcessing()[i];
      os << "\t<dataProcessing completion_time=\"" << processing.getCompletionTime().getDate() << 'T' << processing.getCompletionTime().getTime() << "\">\n";
      os << "\t\t<software name=\"" << writeXMLEscapeASCII(processing.getSoftware().getName()) << "\" version=\"" << writeXMLEscapeASCII(processing.getSoftware().getVersion()) << "\" />\n";
      for (set<DataProcessing::ProcessingAction>::const_iterator it = processing.getProcessingActions().begin(); it != processing.getProcessingActions().end(); ++it)
      {
        os << "\t\t<processingAction name=\"" << DataProcessing::NamesOfProcessingAction[*it] << "\" />\n";
      }
      writeUserParam_("UserParam", os, processing, 2);
      os << "\t</dataProcessing>\n";
    }
    setProgress(++progress_);

    // write identification run
    UInt prot_count = 0;

    const MapPeptideIdentifications& identifications = *write_identifications_;
    // throws if protIDs are not unique, i.e. PeptideIDs will be randomly assigned (bad!)
    checkUniqueIdentifiers_(identifications.proteins);

    const auto definitions = ModificationDefinitionIO::collect(identifications.proteins, identifications.peptides());
    for (UInt i = 0; i < identifications.proteins.size(); ++i)
    {
      setProgress(++progress_);
      const ProteinIdentification& current_prot_id = identifications.proteins[i];
      os << "\t<IdentificationRun ";
      os << "id=\"PI_" << i << "\" ";
      identifier_id_[current_prot_id.getIdentifier()] =std::string("PI_") + i;
      os << "date=\"" << current_prot_id.getDateTime().getDate() << "T" << current_prot_id.getDateTime().getTime() << "\" ";
      os << "search_engine=\"" << writeXMLEscapeASCII(current_prot_id.getSearchEngine()) << "\" ";
      os << "search_engine_version=\"" << writeXMLEscapeASCII(current_prot_id.getSearchEngineVersion()) << "\">\n";

      //write search parameters
      ProteinIdentification::SearchParameters search_param = current_prot_id.getSearchParameters();
      if (const auto d = definitions.find(current_prot_id.getIdentifier()); d != definitions.end())
      {
        ModificationDefinitionIO::attach(search_param, d->second);
      }
      os << "\t\t<SearchParameters " << "db=\"" << writeXMLEscapeASCII(search_param.db) << "\" " << "db_version=\"" << writeXMLEscapeASCII(search_param.db_version) << "\" " << "taxonomy=\""
         << writeXMLEscapeASCII(search_param.taxonomy) << "\" ";
      if (search_param.mass_type == ProteinIdentification::PeakMassType::MONOISOTOPIC)
      {
        os << "mass_type=\"monoisotopic\" ";
      }
      else if (search_param.mass_type == ProteinIdentification::PeakMassType::AVERAGE)
      {
        os << "mass_type=\"average\" ";
      }
      os << "charges=\"" << writeXMLEscapeASCII(search_param.charges) << "\" ";
      std::string enzyme_name = search_param.digestion_enzyme.getName();
      os << "enzyme=\"" << writeXMLEscapeASCII(StringUtils::toLower(enzyme_name)) << "\" ";
      std::string precursor_unit = search_param.precursor_mass_tolerance_ppm ? "true" : "false";
      std::string peak_unit = search_param.fragment_mass_tolerance_ppm ? "true" : "false";

      os << "missed_cleavages=\"" << search_param.missed_cleavages << "\" "
         << "precursor_peak_tolerance=\"" << search_param.precursor_mass_tolerance << "\" ";
      os << "precursor_peak_tolerance_ppm=\"" << precursor_unit << "\" ";
      os << "peak_mass_tolerance=\"" << search_param.fragment_mass_tolerance << "\" ";
      os << "peak_mass_tolerance_ppm=\"" << peak_unit << "\" ";
      os << ">\n";

      //modifications
      for (Size j = 0; j != search_param.fixed_modifications.size(); ++j)
      {
        os << "\t\t\t<FixedModification name=\"" << writeXMLEscapeASCII(search_param.fixed_modifications[j]) << "\" />\n";
      }
      for (Size j = 0; j != search_param.variable_modifications.size(); ++j)
      {
        os << "\t\t\t<VariableModification name=\"" << writeXMLEscapeASCII(search_param.variable_modifications[j]) << "\" />\n";
      }

      writeUserParam_("UserParam", os, search_param, 4);

      os << "\t\t</SearchParameters>\n";

      //write protein identifications
      os << "\t\t<ProteinIdentification";
      os << " score_type=\"" << writeXMLEscapeASCII(current_prot_id.getScoreType()) << "\"";
      os << " higher_score_better=\"" << (current_prot_id.isHigherScoreBetter() ? "true" : "false") << "\"";
      os << " significance_threshold=\"" << current_prot_id.getSignificanceThreshold() << "\">\n";

      //TODO @julianus @timo IMPLEMENT PROTEIN GROUP SUPPORT!!
      // write protein hits
      auto& run_accessions = accession_to_id_[current_prot_id.getIdentifier()];
      for (Size j = 0; j < current_prot_id.getHits().size(); ++j)
      {
        os << "\t\t\t<ProteinHit";

        // prot_count
        os << " id=\"PH_" << prot_count << "\"";
        run_accessions[current_prot_id.getHits()[j].getAccession()] = prot_count;
        ++prot_count;

        os << " accession=\"" << writeXMLEscapeASCII(current_prot_id.getHits()[j].getAccession()) << "\"";
        os << " score=\"" << current_prot_id.getHits()[j].getScore() << "\"";
        
        double coverage = current_prot_id.getHits()[j].getCoverage();
        if (coverage != ProteinHit::COVERAGE_UNKNOWN)
        {
          os << " coverage=\"" << coverage << "\"";
        }
        
        os << " sequence=\"" << writeXMLEscapeASCII(current_prot_id.getHits()[j].getSequence()) << "\">\n";

        writeUserParam_("UserParam", os, current_prot_id.getHits()[j], 4);

        os << "\t\t\t</ProteinHit>\n";
      }

      // add ProteinGroup info to metavalues (hack)
      MetaInfoInterface meta = current_prot_id;
      addProteinGroups_(meta, current_prot_id.getProteinGroups(),
                        "protein_group", run_accessions, STORE);
      addProteinGroups_(meta, current_prot_id.getIndistinguishableProteins(),
                        "indistinguishable_proteins", run_accessions, STORE);
      writeUserParam_("UserParam", os, meta, 3);
      os << "\t\t</ProteinIdentification>\n";
      os << "\t</IdentificationRun>\n";
    }

    //write unassigned peptide identifications
    for (const PeptideIdentification& unassigned : identifications.unassigned)
    {
      writePeptideIdentification_(file_, os, unassigned, "UnassignedPeptideIdentification", 1);
    }

    //file descriptions
    const ConsensusMap::ColumnHeaders& description_vector = consensus_map.getColumnHeaders();
    os << "\t<mapList count=\"" << description_vector.size() << "\">\n";
    for (ConsensusMap::ColumnHeaders::const_iterator it = description_vector.begin(); it != description_vector.end(); ++it)
    {
      setProgress(++progress_);
      os << "\t\t<map id=\"" << it->first;
      os << "\" name=\"" << writeXMLEscapeASCII(it->second.filename);
      if (UniqueIdInterface::isValid(it->second.unique_id))
      {
        os << "\" unique_id=\"" << it->second.unique_id;
      }
      os << "\" label=\"" << writeXMLEscapeASCII(it->second.label);
      os << "\" size=\"" << it->second.size << "\">\n";
      writeUserParam_("UserParam", os, it->second, 3);
      os << "\t\t</map>\n";
    }
    os << "\t</mapList>\n";

    // write all consensus elements
    os << "\t<consensusElementList>\n";
    for (Size i = 0; i < consensus_map.size(); ++i)
    {
      setProgress(++progress_);
      // write a consensusElement
      const ConsensusFeature& elem = consensus_map[i];
      os << "\t\t<consensusElement id=\"e_" << elem.getUniqueId() << "\" quality=\"" << precisionWrapper(elem.getQuality()) << "\"";
      if (elem.getCharge() != 0)
      {
        os << " charge=\"" << elem.getCharge() << "\"";
      }
      os << ">\n";
      // write centroid
      os << "\t\t\t<centroid rt=\"" << precisionWrapper(elem.getRT()) << "\" mz=\"" << precisionWrapper(elem.getMZ()) << "\" it=\"" << precisionWrapper(
        elem.getIntensity()) << "\"/>\n";
      // write groupedElementList
      os << "\t\t\t<groupedElementList>\n";
      for (ConsensusFeature::HandleSetType::const_iterator it = elem.begin(); it != elem.end(); ++it)
      {
        os << "\t\t\t\t<element"
              " map=\"" << it->getMapIndex() << "\""
                                                " id=\"" << it->getUniqueId() << "\""
                                                                                 " rt=\"" << precisionWrapper(it->getRT()) << "\""
                                                                                                                              " mz=\"" << precisionWrapper(it->getMZ()) << "\""
                                                                                                                                                                           " it=\"" << precisionWrapper(it->getIntensity()) << "\"";
        if (it->getCharge() != 0)
        {
          os << " charge=\"" << it->getCharge() << "\"";
        }
        os << "/>\n";
      }
      os << "\t\t\t</groupedElementList>\n";

      // write PeptideIdentification
      for (const PeptideIdentification& peptide : identifications.at({i}))
      {
        writePeptideIdentification_(file_, os, peptide, "PeptideIdentification", 3);
      }

      writeUserParam_("UserParam", os, elem, 3);
      os << "\t\t</consensusElement>\n";
    }
    os << "\t</consensusElementList>\n";

    os << "</consensusXML>\n";

    //Clear members
    identifier_id_.clear();
    accession_to_id_.clear();
    endProgress();
  }

  void ConsensusXMLHandler::writePeptideIdentification_(const std::string& filename, std::ostream& os, const PeptideIdentification& id, const std::string& tag_name,
                                                UInt indentation_level)
  {
    std::string indent(indentation_level, '\t');

    if (!identifier_id_.contains(id.getIdentifier()))
    {
      throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, ProteinRunReferences::missingRunMessage(id.getIdentifier()) + " (while writing '" + filename + "')");
    }
    // the protein hits of the run, the only ones its peptide hits may reference (registered with the run)
    const auto& run_proteins = accession_to_id_.at(id.getIdentifier());
    os << indent << "<" << tag_name << " ";
    os << "identification_run_ref=\"" << identifier_id_[id.getIdentifier()] << "\" ";
    os << "score_type=\"" << writeXMLEscapeASCII(id.getScoreType()) << "\" ";
    os << "higher_score_better=\"" << (id.isHigherScoreBetter() ? "true" : "false") << "\" ";
    os << "significance_threshold=\"" << id.getSignificanceThreshold() << "\" ";
    //mz
    if (id.hasMZ())
    {
      os << "MZ=\"" << id.getMZ() << "\" ";
    }
    // rt
    if (id.hasRT())
    {
      os << "RT=\"" << id.getRT() << "\" ";
    }
    // spectrum_reference
    DataValue dv = id.getMetaValue("spectrum_reference");
    if (dv != DataValue::EMPTY)
    {
      os << "spectrum_reference=\"" << writeXMLEscapeASCII(dv.toString()) << "\" ";
    }
    os << ">\n";

    // write peptide hits
    for (Size j = 0; j < id.getHits().size(); ++j)
    {
      os << indent << "\t<PeptideHit";
      os << " score=\"" << id.getHits()[j].getScore() << "\"";
      os << " sequence=\"" << writeXMLEscapeASCII(id.getHits()[j].getSequence().toString()) << "\"";
      os << " charge=\"" << id.getHits()[j].getCharge() << "\"";

      vector<PeptideEvidence> pes = id.getHits()[j].getPeptideEvidences();

      IdXMLFile::createFlankingAAXMLString_(pes, os);
      IdXMLFile::createPositionXMLString_(pes, os);

      std::string accs;
      for (vector<PeptideEvidence>::const_iterator pe = pes.begin(); pe != pes.end(); ++pe)
      {
        if (!accs.empty())
        {
          accs += " ";
        }
        std::string protein_accession = pe->getProteinAccession();

        // empty accessions are not written out (legacy code)
        if (!protein_accession.empty())
        {
          const auto protein = run_proteins.find(protein_accession);
          if (protein == run_proteins.end())
          {
            // a reference to no protein hit cannot be read back (see ProteinRunReferences::checkProteinAccessions())
            throw Exception::ElementNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
              "No accession " + protein_accession + " found in run '" + id.getIdentifier() + "' (while writing '" + filename + "')");
          }
          accs += "PH_";
          accs += StringUtils::toStr(protein->second);
        }
      }

      // don't write protein_refs if no peptide evidences present
      if (!accs.empty())
      {
        os << " protein_refs=\"" << accs << "\"";
      }

      os << ">\n";

      writeUserParam_("UserParam", os, id.getHits()[j], indentation_level + 2);
      os << indent << "\t</PeptideHit>\n";
    }

    // do not write "spectrum_reference" and Constants::UserParam::SIGNIFICANCE_THRESHOLD since it is written as attribute already
    MetaInfoInterface tmp = id;
    tmp.removeMetaValue("spectrum_reference");
    tmp.removeMetaValue(Constants::UserParam::SIGNIFICANCE_THRESHOLD);
    writeUserParam_("UserParam", os, tmp, indentation_level + 1);
    os << indent << "</" << tag_name << ">\n";
  }

  namespace
  {
    /**
      @brief Encoding of ProteinIdentification::ProteinGroup data arrays as UserParam metavalues.

      Protein groups themselves have long been flattened into a single string metavalue per group,
      named "GROUPNAME_INDEX" and holding "probability,PH_0,PH_1,...". Their data arrays - which is
      where PeptideAndProteinQuant stores protein abundances - had no representation at all and were
      dropped on store. This adds one typed list metavalue per data array, named after the group entry
      it belongs to, e.g.

      @code
      <UserParam type="string"    name="indistinguishable_proteins_0"            value="0.98,PH_0,PH_1"/>
      <UserParam type="floatList" name="indistinguishable_proteins_0_fraction_group_level_abundance" value="[1.2,3.4]"/>
      @endcode

      UserParam is already unbounded inside @p ProteinIdentificationType and @p intList / @p floatList /
      @p stringList are already valid UserParam types, so no schema change is needed and older readers
      still load the file.
    */
    struct ProteinGroupQuant
    {
      /**
        PeptideAndProteinQuant lays the non-abundance arrays out in this fixed order. The explicit
        fraction-group/label arrays are the quantified-group marker and are consumed by name; they
        are appended only when present so a round trip cannot invent a marker for legacy data.
      */
      static const StringList& canonicalFloatNames()
      {
        static const StringList names {"psm_count", "distinct_peptides", "file_channel_level_abundance"};
        return names;
      }
      /// Float-array order used by files that still carry the removed sample-abundance grain
      static const StringList& legacyCanonicalFloatNames()
      {
        static const StringList names {"abundances", "psm_count", "distinct_peptides", "file_channel_level_abundance"};
        return names;
      }
      static const StringList& canonicalStringNames()
      {
        static const StringList names {"file_channel_level_filename", "file_level_filename"};
        return names;
      }
      static const StringList& canonicalIntegerNames()
      {
        static const StringList names {"file_channel_level_channel", "file_level_psm_count"};
        return names;
      }

      /// Suffix of the metavalue recording which protein hits the quantities belong to (see addQuantMetaValues())
      static const std::string& refSuffix()
      {
        static const std::string suffix {"_quantified_proteins"};
        return suffix;
      }

      /**
        @brief True if @p array carries no information worth writing out.

        "psm_count" and "distinct_peptides" are empty in every newly quantified group because
        PeptideData::psm_counts is never populated. Legacy groups can still carry zero-filled
        versions of these arrays; writing them would only add columns of zeros. The value check
        makes them start being written automatically once counts are populated.

        Every other non-empty array is written, in particular the three parallel
        fraction-group/label arrays. They are the explicit quantified-group marker and must survive
        even when every abundance is zero. For a legacy group, "abundances" is still preserved as
        data, but it no longer gates mzTab or QPX output.
      */
      template <typename ArrayT>
      static bool isRedundant(const ArrayT& array)
      {
        if (array.empty() || array.getName().empty()) { return true; }
        if constexpr (std::is_arithmetic_v<typename ArrayT::value_type>)
        {
          if (array.getName() != "psm_count" && array.getName() != "distinct_peptides") { return false; }
          return std::all_of(array.begin(), array.end(), [](auto v) { return v == 0; });
        }
        return false;
      }

      /// Writes one typed list metavalue per non-redundant data array of @p group. No-op for groups without any.
      static void addQuantMetaValues(MetaInfoInterface& meta, const ProteinIdentification::ProteinGroup& group,
                                     const std::string& group_key)
      {
        bool wrote_any = false;

        for (const auto& fda : group.getFloatDataArrays())
        {
          if (isRedundant(fda)) { continue; }
          meta.setMetaValue(group_key + "_" + fda.getName(), DoubleList(fda.begin(), fda.end()));
          wrote_any = true;
        }
        for (const auto& ida : group.getIntegerDataArrays())
        {
          if (isRedundant(ida)) { continue; }
          meta.setMetaValue(group_key + "_" + ida.getName(), IntList(ida.begin(), ida.end()));
          wrote_any = true;
        }
        for (const auto& sda : group.getStringDataArrays())
        {
          if (isRedundant(sda)) { continue; }
          meta.setMetaValue(group_key + "_" + sda.getName(), StringList(sda.begin(), sda.end()));
          wrote_any = true;
        }

        // The group index is part of the key, so a tool that filters or renumbers groups without
        // knowing about these params leaves them pointing at the wrong group. Recording the members
        // they were computed for lets the reader notice and discard them instead of mis-attributing.
        //
        // This records ACCESSIONS, not the "PH_<n>" references the group itself is stored with: those
        // are positional indices into the protein hit list, reassigned on every store. Dropping a
        // leading protein hit together with its group shifts the PH_ numbers and the group indices by
        // the same amount, so a PH_-based guard still matches and the check silently passes on exactly
        // the renumbering it exists to catch. Accessions are stable under both.
        if (wrote_any)
        {
          meta.setMetaValue(group_key + refSuffix(), StringList(group.accessions.begin(), group.accessions.end()));
        }
      }

      /**
        @brief Moves every metavalue this encoding owns out of @p meta, in a single pass.

        The caller then works on the returned map. Reading and erasing the entries directly on @p meta
        once per group is quadratic in the group count: MetaInfoInterface is backed by a flat_map, so
        every erase memmoves the tail and every key enumeration allocates one std::string per metavalue.

        Owned means the base entry "GROUPNAME_INDEX" and its quantity entries "GROUPNAME_INDEX_NAME";
        anything else on the ProteinIdentification is left untouched.
      */
      static std::map<std::string, DataValue> extractGroupMetaValues(MetaInfoInterface& meta, const std::string& group_name)
      {
        std::vector<std::string> keys;
        meta.getKeys(keys);

        std::map<std::string, DataValue> owned;
        std::vector<std::pair<std::string, DataValue>> kept;
        kept.reserve(keys.size());
        for (const std::string& key : keys)
        {
          if (isGroupKey(key, group_name)) { owned.emplace(key, meta.getMetaValue(key)); }
          else { kept.emplace_back(key, meta.getMetaValue(key)); }
        }
        if (owned.empty()) { return owned; } // nothing to do - do not disturb the metavalues at all

        // Rebuilding beats erasing one by one. Order is restored exactly: the flat_map is sorted by
        // MetaInfoRegistry index, which is a property of the name and does not change on re-insert.
        meta.clearMetaInfo();
        for (auto& [key, value] : kept) { meta.setMetaValue(key, std::move(value)); }
        return owned;
      }

      /// True if @p key is the base entry or a quantity entry of some group of @p group_name
      static bool isGroupKey(const std::string& key, const std::string& group_name)
      {
        const std::string prefix = group_name + "_";
        if (key.compare(0, prefix.size(), prefix) != 0) { return false; }
        const std::string rest = key.substr(prefix.size());
        const auto sep = rest.find('_');
        const auto digits_end = (sep == std::string::npos) ? rest.size() : sep;
        if (digits_end == 0) { return false; }
        return std::all_of(rest.begin(), rest.begin() + digits_end, [](unsigned char c) { return std::isdigit(c); });
      }

      /**
        @brief Restores the data arrays of @p group from @p owned, consuming the entries it uses.

        @return false if quantities were present but belong to a different set of proteins than @p group
                (they are dropped in that case, and @p group is left without data arrays).
      */
      static bool getQuantMetaValues(std::map<std::string, DataValue>& owned, ProteinIdentification::ProteinGroup& group,
                                     const std::string& group_key)
      {
        const std::string prefix = group_key + "_";
        // the entries of this group are a contiguous run in the ordered map
        auto first = owned.lower_bound(prefix);
        auto last = first;
        while (last != owned.end() && last->first.compare(0, prefix.size(), prefix) == 0) { ++last; }

        auto ref_it = owned.find(group_key + refSuffix());
        if (ref_it == owned.end())
        {
          owned.erase(owned.find(group_key)); // consume the base entry, nothing else to restore
          return true;
        }

        const bool matches = ref_it->second.toStringList() == group.accessions;
        std::map<std::string, DoubleList> floats;
        std::map<std::string, IntList> integers;
        std::map<std::string, StringList> strings;
        if (matches)
        {
          for (auto it = first; it != last; ++it)
          {
            if (it == ref_it) { continue; } // the ownership record, not a data array
            const std::string array_name = it->first.substr(prefix.size());
            switch (it->second.valueType())
            {
              case DataValue::DOUBLE_LIST: floats[array_name] = it->second.toDoubleList(); break;
              case DataValue::INT_LIST: integers[array_name] = it->second.toIntList(); break;
              case DataValue::STRING_LIST: strings[array_name] = it->second.toStringList(); break;
              default: break; // the reference entry itself, or something we did not write
            }
          }
        }
        owned.erase(first, last);
        owned.erase(owned.find(group_key));
        if (!matches) { return false; }

        if (floats.empty() && integers.empty() && strings.empty()) { return true; }

        const bool has_legacy_sample_abundances = floats.contains("abundances");
        fillCanonical(group.getFloatDataArrays(),
                      has_legacy_sample_abundances ? legacyCanonicalFloatNames() : canonicalFloatNames(),
                      floats);
        fillCanonical(group.getIntegerDataArrays(), canonicalIntegerNames(), integers);
        fillCanonical(group.getStringDataArrays(), canonicalStringNames(), strings);

        // Legacy files used sample abundances as the length anchor for two omitted all-zero count
        // arrays. Preserve that old in-memory shape without making new assay-only files depend on it.
        if (has_legacy_sample_abundances)
        {
          const Size n_samples = group.getFloatDataArrays()[0].size();
          for (Size i = 1; i <= 2; ++i)
          {
            if (group.getFloatDataArrays()[i].empty()) { group.getFloatDataArrays()[i].resize(n_samples, 0.0f); }
          }
        }
        return true;
      }

      /// Places each parsed array into its canonical slot, appending any array with an unknown name
      template <typename ArraysT, typename ValuesT>
      static void fillCanonical(ArraysT& arrays, const StringList& canonical_names, const std::map<std::string, ValuesT>& parsed)
      {
        using ArrayT = typename ArraysT::value_type;
        arrays.clear();
        arrays.resize(canonical_names.size());
        for (Size i = 0; i < canonical_names.size(); ++i)
        {
          arrays[i].setName(canonical_names[i]);
          if (auto it = parsed.find(canonical_names[i]); it != parsed.end())
          {
            arrays[i].assign(it->second.begin(), it->second.end());
          }
        }
        for (const auto& [name, values] : parsed)
        {
          if (ListUtils::contains(canonical_names, name)) { continue; }
          ArrayT extra;
          extra.setName(name);
          extra.assign(values.begin(), values.end());
          arrays.push_back(std::move(extra));
        }
      }

      /**
        @brief Removes quantity metavalues so they cannot be re-attached to the wrong group.

        With @p exact_group, only those of the single group entry @p key are removed; otherwise @p key is
        treated as a group name and the entries of all its groups are removed. The base
        "GROUPNAME_INDEX" entries are never touched.
      */
      static void removeQuantMetaValues(MetaInfoInterface& meta, const std::string& key, bool exact_group = false)
      {
        std::vector<std::string> meta_keys;
        meta.getKeys(meta_keys);
        for (const std::string& meta_key : meta_keys)
        {
          if (isQuantKey(meta_key, key, exact_group)) { meta.removeMetaValue(meta_key); }
        }
      }

      /// True if @p meta_key is a quantity entry of group entry (@p exact_group) resp. group name @p key
      static bool isQuantKey(const std::string& meta_key, const std::string& key, bool exact_group)
      {
        const std::string prefix = key + "_";
        if (meta_key.compare(0, prefix.size(), prefix) != 0) { return false; }
        if (exact_group) { return true; }
        // "<group_name>_<index>_<array name>": require the index, so base entries are kept
        const std::string rest = meta_key.substr(prefix.size());
        const auto sep = rest.find('_');
        if (sep == std::string::npos || sep == 0) { return false; }
        return std::all_of(rest.begin(), rest.begin() + sep, [](unsigned char c) { return std::isdigit(c); });
      }
    };
  } // namespace

  void ConsensusXMLHandler::addProteinGroups_(
      MetaInfoInterface& meta, const std::vector<ProteinIdentification::ProteinGroup>& groups,
      const std::string& group_name, const std::unordered_map<string, UInt>& accession_to_id,
      XMLHandler::ActionMode mode)
  {
    // A map that was loaded from a file written by a version that does not know the quantity params
    // carries them along as ordinary metavalues, with indices that no longer match if the groups were
    // filtered or renumbered in between. Drop them all; everything written below is regenerated from
    // the in-memory data arrays.
    ProteinGroupQuant::removeQuantMetaValues(meta, group_name);

    for (Size g = 0; g < groups.size(); ++g)
    {
      std::string name = group_name + "_" + StringUtils::toStr(g);
      if (meta.metaValueExists(name))
      {
        warning(mode,std::string("Metavalue '") + name + "' already exists. Overwriting...");
      }
      std::string accessions;
      for (StringList::const_iterator acc_it = groups[g].accessions.begin();
           acc_it != groups[g].accessions.end(); ++acc_it)
      {
        if (acc_it != groups[g].accessions.begin())
          accessions += ",";
        const auto pos = accession_to_id.find(*acc_it);
        if (pos != accession_to_id.end())
        {
          accessions += "PH_" + StringUtils::toStr(pos->second);
        }
        else
        {
          fatalError(mode,std::string("Invalid protein reference '") + *acc_it + "'");
        }
      }
      std::string value =StringUtils::toStr(groups[g].probability) + "," + accessions;
      meta.setMetaValue(name, value);

      // Quantitative annotations (abundances, per-file/channel values, ...) live in the group's data
      // arrays. Groups that carry none - the normal case outside ProteomicsLFQ/IsobaricWorkflow -
      // produce no additional output here, so such files are written exactly as before.
      ProteinGroupQuant::addQuantMetaValues(meta, groups[g], name);
    }
  }

  void ConsensusXMLHandler::getProteinGroups_(std::vector<ProteinIdentification::ProteinGroup>&
  groups, const std::string& group_name)
  {
    groups.clear();
    if (last_meta_ == nullptr) { return; } // IdentificationRun without any ProteinIdentification

    // Take every metavalue belonging to this group name out of the ProteinIdentification in ONE pass,
    // and work on the copy below. Reading and erasing them per group instead is quadratic in the group
    // count: the backing store is a flat_map, so each erase memmoves the tail, and enumerating the keys
    // materialises one std::string per metavalue every time. With ~8 metavalues per quantified group
    // that took 6.4 s to load 4000 groups, against 70 ms for the same groups without quantities.
    std::map<std::string, DataValue> owned = ProteinGroupQuant::extractGroupMetaValues(*last_meta_, group_name);

    Size g_id = 0;
    std::string current_meta = group_name + "_" + StringUtils::toStr(g_id);
    StringList values;
    for (auto base_it = owned.find(current_meta); base_it != owned.end(); base_it = owned.find(current_meta))
    { // assumes groups have incremental g_IDs
      // convert to proper ProteinGroup
      ProteinIdentification::ProteinGroup g;
      StringUtils::split(StringUtils::toStr(base_it->second), ',', values);
      if (values.size() < 2)
      {
        fatalError(LOAD,std::string("Invalid UserParam for ProteinGroups (not enough values)'"));
      }
      g.probability = StringUtils::toDouble(values[0]);
      for (Size i_ind = 1; i_ind < values.size(); ++i_ind)
      {
        g.accessions.push_back(proteinid_to_accession_[values[i_ind]]);
      }

      // Restore the quantitative data arrays, if this group has any.
      if (!ProteinGroupQuant::getQuantMetaValues(owned, g, current_meta))
      {
        // Deliberately not XMLHandler::warning(): that is routed to OPENMS_LOG_DEBUG in release builds
        // ("suppress warnings in release mode (more happy users)"), which is the right call for parser
        // noise but not for silently dropping a protein's quantities on the floor.
        OPENMS_LOG_WARN << "Warning: while loading '" << file_ << "': the quantitative annotation of "
                        << "protein group '" << current_meta << "' was computed for a different set of "
                        << "proteins and has been discarded. The file was most likely written by this "
                        << "version, then filtered by a tool that renumbers protein groups without "
                        << "knowing about the quantities. Re-run the quantification to restore them."
                        << std::endl;
      }

      groups.push_back(std::move(g));
      current_meta = group_name + "_" + StringUtils::toStr(++g_id);
    }
    // Anything left in `owned` belonged to a group whose base entry is gone - quantities that survived
    // a renumbering elsewhere. They are simply not written back, so they cannot be re-attached to the
    // wrong group on the next store.
  }

} // namespace OpenMS
