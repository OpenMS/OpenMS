// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Marc Sturm, Chris Bielow $
// --------------------------------------------------------------------------

#include <OpenMS/FORMAT/HANDLERS/MzXMLHandler.h>

#include <OpenMS/FORMAT/DATAACCESS/HTTPInputSource.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/INTERFACES/IMSDataConsumer.h>
#include <OpenMS/FORMAT/Base64.h>

#include <atomic>
#include <stack>

namespace OpenMS::Internal
{

    // class holding the byte offsets to '<scan>' tags in the mzXML file; req. to create the index at the end
    struct IndexPos
    {
      Size id_;
      std::ostream::pos_type pos_;
      IndexPos(const Size id, const std::ostream::pos_type pos)
        : id_(id),
        pos_(pos) {}
    };


    //--------------------------------------------------------------------------------

    void writeKeyValue(std::ostream& os, const std::string& key, const DataValue& value)
    {
      os << " " << key << "=\"" << value << "\"";
    }

    /// Constructor for a read-only handler
    MzXMLHandler::MzXMLHandler(MapType& exp, const std::string& filename, const std::string& version, ProgressLogger& logger) :
      XMLHandler(filename, version),
      exp_(&exp),
      cexp_(nullptr),
      nesting_level_(0),
      skip_spectrum_(false),
      spec_write_counter_(1),
      consumer_(nullptr),
      scan_count_(0),
      logger_(logger)
    {
      ascii_only_output_ = true; // write non-ASCII text as character references (document is declared ISO-8859-1)
      init_();
    }

    /// Constructor for a write-only handler
    MzXMLHandler::MzXMLHandler(const MapType& exp, const std::string& filename, const std::string& version, const ProgressLogger& logger) :
      XMLHandler(filename, version),
      exp_(nullptr),
      cexp_(&exp),
      nesting_level_(0),
      skip_spectrum_(false),
      spec_write_counter_(1),
      consumer_(nullptr),
      scan_count_(0),
      logger_(logger)
    {
      ascii_only_output_ = true; // write non-ASCII text as character references (document is declared ISO-8859-1)
      init_();
    }

    /// handler which support partial loading, implement this method
    XMLHandler::LOADDETAIL MzXMLHandler::getLoadDetail() const
    {
      return load_detail_;
    }

    /// handler which support partial loading, implement this method
    void MzXMLHandler::setLoadDetail(const XMLHandler::LOADDETAIL d)
    {
      load_detail_ = d;
    }

    void MzXMLHandler::onStartElement(const char16_t* qname, const XMLAttributes& attributes)
    {
      constexpr char16_t s_value_[] = {'v', 'a', 'l', 'u', 'e', 0};
      constexpr char16_t s_count_[] = {'s', 'c', 'a', 'n', 'C', 'o', 'u', 'n', 't', 0};
      constexpr char16_t s_type_[] = {'t', 'y', 'p', 'e', 0};
      constexpr char16_t s_name_[] = {'n', 'a', 'm', 'e', 0};
      constexpr char16_t s_version_[] = {'v', 'e', 'r', 's', 'i', 'o', 'n', 0};
      constexpr char16_t s_filename_[] = {'f', 'i', 'l', 'e', 'N', 'a', 'm', 'e', 0};
      constexpr char16_t s_filetype_[] = {'f', 'i', 'l', 'e', 'T', 'y', 'p', 'e', 0};
      constexpr char16_t s_filesha1_[] = {'f', 'i', 'l', 'e', 'S', 'h', 'a', '1', 0};
      constexpr char16_t s_completiontime_[] = {'c', 'o', 'm', 'p', 'l', 'e', 't', 'i', 'o', 'n', 'T', 'i', 'm', 'e', 0};
      constexpr char16_t s_precision_[] = {'p', 'r', 'e', 'c', 'i', 's', 'i', 'o', 'n', 0};
      constexpr char16_t s_byteorder_[] = {'b', 'y', 't', 'e', 'O', 'r', 'd', 'e', 'r', 0};
      constexpr char16_t s_contentType_[] = {'c', 'o', 'n', 't', 'e', 'n', 't', 'T', 'y', 'p', 'e', 0};
      constexpr char16_t s_compressionType_[] = {'c', 'o', 'm', 'p', 'r', 'e', 's', 's', 'i', 'o', 'n', 'T', 'y', 'p', 'e', 0};
      constexpr char16_t s_precursorintensity_[] = {'p', 'r', 'e', 'c', 'u', 'r', 's', 'o', 'r', 'I', 'n', 't', 'e', 'n', 's', 'i', 't', 'y', 0};
      constexpr char16_t s_precursorcharge_[] = {'p', 'r', 'e', 'c', 'u', 'r', 's', 'o', 'r', 'C', 'h', 'a', 'r', 'g', 'e', 0};
      constexpr char16_t s_windowwideness_[] = {'w', 'i', 'n', 'd', 'o', 'w', 'W', 'i', 'd', 'e', 'n', 'e', 's', 's', 0};
      constexpr char16_t s_activationMethod_[] = {'a', 'c', 't', 'i', 'v', 'a', 't', 'i', 'o', 'n', 'M', 'e', 't', 'h', 'o', 'd', 0};
      constexpr char16_t s_mslevel_[] = {'m', 's', 'L', 'e', 'v', 'e', 'l', 0};
      constexpr char16_t s_peakscount_[] = {'p', 'e', 'a', 'k', 's', 'C', 'o', 'u', 'n', 't', 0};
      constexpr char16_t s_polarity_[] = {'p', 'o', 'l', 'a', 'r', 'i', 't', 'y', 0};
      constexpr char16_t s_scantype_[] = {'s', 'c', 'a', 'n', 'T', 'y', 'p', 'e', 0};
      constexpr char16_t s_filterline_[] = {'f', 'i', 'l', 't', 'e', 'r', 'L', 'i', 'n', 'e', 0};
      constexpr char16_t s_retentiontime_[] = {'r', 'e', 't', 'e', 'n', 't', 'i', 'o', 'n', 'T', 'i', 'm', 'e', 0};
      constexpr char16_t s_startmz_[] = {'s', 't', 'a', 'r', 't', 'M', 'z', 0};
      constexpr char16_t s_endmz_[] = {'e', 'n', 'd', 'M', 'z', 0};
      constexpr char16_t s_first_[] = {'f', 'i', 'r', 's', 't', 0};
      constexpr char16_t s_last_[] = {'l', 'a', 's', 't', 0};
      constexpr char16_t s_phone_[] = {'p', 'h', 'o', 'n', 'e', 0};
      constexpr char16_t s_email_[] = {'e', 'm', 'a', 'i', 'l', 0};
      constexpr char16_t s_uri_[] = {'U', 'R', 'I', 0};
      constexpr char16_t s_num_[] = {'n', 'u', 'm', 0};
      constexpr char16_t s_intensitycutoff_[] = {'i', 'n', 't', 'e', 'n', 's', 'i', 't', 'y', 'C', 'u', 't', 'o', 'f', 'f', 0};
      constexpr char16_t s_centroided_[] = {'c', 'e', 'n', 't', 'r', 'o', 'i', 'd', 'e', 'd', 0};
      constexpr char16_t s_deisotoped_[] = {'d', 'e', 'i', 's', 'o', 't', 'o', 'p', 'e', 'd', 0};
      constexpr char16_t s_chargedeconvoluted_[] = {'c', 'h', 'a', 'r', 'g', 'e', 'D', 'e', 'c', 'o', 'n', 'v', 'o', 'l', 'u', 't', 'e', 'd', 0};
      OPENMS_PRECONDITION(nesting_level_ >= 0, "Nesting level needs to be zero or more")

      std::string tag = sm_.convert(qname);
      open_tags_.push_back(tag);
      //std::cout << " -- Start -- "<< tag << " -- " << "\n";

      //Skip all tags until the the next scan
      if (skip_spectrum_ && tag != "scan")
      {
        return;
      }
      if (tag == "comment")
      {
        comment_buffer_.clear();
      }
      else if (tag == "msRun")
      {
        Int count = 0;
        optionalAttributeAsInt_(count, attributes, s_count_);
        exp_->reserve(count);
        logger_.startProgress(0, count, "loading mzXML file");
        scan_count_ = 0;
        data_processing_.clear();
        //start and end time are xs:duration. This makes no sense => ignore them
      }
      else if (tag == "parentFile")
      {
        SourceFile sf;
        sf.setNameOfFile(attributeAsString_(attributes, s_filename_));
        sf.setFileType(attributeAsString_(attributes, s_filetype_));
        sf.setChecksum(attributeAsString_(attributes, s_filesha1_), SourceFile::ChecksumType::SHA1);
        exp_->getSourceFiles().push_back(sf);
      }
      else if (tag == "software")
      {
        std::string& parent_tag = *(open_tags_.end() - 2);
        if (parent_tag == "dataProcessing")
        {
          data_processing_.back()->getSoftware().setVersion(attributeAsString_(attributes, s_version_));
          data_processing_.back()->getSoftware().setName(attributeAsString_(attributes, s_name_));
          data_processing_.back()->setMetaValue("#type",std::string(attributeAsString_(attributes, s_type_)));

          std::string time;
          optionalAttributeAsString_(time, attributes, s_completiontime_);
          data_processing_.back()->setCompletionTime(asDateTime_(time));
        }
        else if (parent_tag == "msInstrument")
        {
          exp_->getInstrument().getSoftware().setVersion(attributeAsString_(attributes, s_version_));
          exp_->getInstrument().getSoftware().setName(attributeAsString_(attributes, s_name_));
        }
      }
      else if (tag == "peaks")
      {
        //precision
        spectrum_data_.back().precision_ = "32";
        optionalAttributeAsString_(spectrum_data_.back().precision_, attributes, s_precision_);
        if (spectrum_data_.back().precision_ != "32" && spectrum_data_.back().precision_ != "64")
        {
          error(LOAD,std::string("Invalid precision '") + spectrum_data_.back().precision_ + "' in element 'peaks'");
        }
        //byte order
        std::string byte_order = "network";
        optionalAttributeAsString_(byte_order, attributes, s_byteorder_);
        if (byte_order != "network")
        {
          error(LOAD,std::string("Invalid or missing byte order '") + byte_order + "' in element 'peaks'. Must be 'network'!");
        }
        //pair order
        std::string pair_order = "m/z-int";
        optionalAttributeAsString_(pair_order, attributes, s_contentType_);
        if (pair_order != "m/z-int")
        {
          error(LOAD,std::string("Invalid or missing pair order '") + pair_order + "' in element 'peaks'. Must be 'm/z-int'!");
        }
        //compressionType
        spectrum_data_.back().compressionType_ = "none";
        optionalAttributeAsString_(spectrum_data_.back().compressionType_, attributes, s_compressionType_);
        if (spectrum_data_.back().compressionType_ != "none" && spectrum_data_.back().compressionType_ != "zlib")
        {
          error(LOAD,std::string("Invalid compression type ") + spectrum_data_.back().compressionType_ + "in elements 'peaks'. Must be 'none' or 'zlib'! ");
        }
      }
      else if (tag == "precursorMz")
      {
        // add new precursor
        spectrum_data_.back().spectrum.getPrecursors().emplace_back();
        // intensity
        try
        {
          spectrum_data_.back().spectrum.getPrecursors().back().setIntensity(attributeAsDouble_(attributes, s_precursorintensity_));
        }
        catch (Exception::ParseError& /*e*/)
        {
          error(LOAD, "Mandatory attribute 'precursorIntensity' of tag 'precursorMz' not found! Setting precursor intensity to zero!");
        }
        // charge
        Int charge = 0;
        if (optionalAttributeAsInt_(charge, attributes, s_precursorcharge_))
        {
          spectrum_data_.back().spectrum.getPrecursors().back().setCharge(charge);
        }
        // window bounds (here only the width is stored in both fields - this is corrected when we parse the m/z position)
        double window = 0.0;
        if (optionalAttributeAsDouble_(window, attributes, s_windowwideness_))
        {
          spectrum_data_.back().spectrum.getPrecursors().back().setIsolationWindowLowerOffset(window);
        }
        // parse activation method (CID, ...)
        std::string activation;
        if (optionalAttributeAsString_(activation, attributes, s_activationMethod_))
        {
          auto it = std::find(Precursor::NamesOfActivationMethodShort,
                              Precursor::NamesOfActivationMethodShort + static_cast<size_t>(Precursor::ActivationMethod::SIZE_OF_ACTIVATIONMETHOD),
                              activation);

          if (it != Precursor::NamesOfActivationMethodShort + static_cast<size_t>(Precursor::ActivationMethod::SIZE_OF_ACTIVATIONMETHOD))
          {
            spectrum_data_.back().spectrum.getPrecursors().back().getActivationMethods().insert(Precursor::ActivationMethod(it - Precursor::NamesOfActivationMethodShort));
          }
        }
      }
      else if (tag == "scan")
      {
        skip_spectrum_ = false;
        nesting_level_++;

        if (options_.getMetadataOnly())
        {
          throw EndParsingSoftly(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION);
        }
        // check if the scan is in the desired MS / RT range
        UInt ms_level = attributeAsInt_(attributes, s_mslevel_);
        if (ms_level == 0)
        {
          warning(LOAD,std::string("Invalid 'msLevel' attribute with value '0' in 'scan' element found. Assuming ms level 1!"));
          ms_level = 1;
        }

        //parse retention time and convert it from xs:duration to seconds
        double retention_time = 0.0;
        std::string time_string;
        if (optionalAttributeAsString_(time_string, attributes, s_retentiontime_))
        {
          time_string = StringUtils::suffix(time_string, 'T');
          //std::cout << "Initial trim: " << time_string << "\n";
          if (StringUtils::has(time_string, 'H'))
          {
            retention_time += 3600 * asDouble_(StringUtils::prefix(time_string, 'H'));
            time_string = StringUtils::suffix(time_string, 'H');
            //std::cout << "After H: " << time_string << "\n";
          }
          if (StringUtils::has(time_string, 'M'))
          {
            retention_time += 60 * asDouble_(StringUtils::prefix(time_string, 'M'));
            time_string = StringUtils::suffix(time_string, 'M');
            //std::cout << "After M: " << time_string << "\n";
          }
          if (StringUtils::has(time_string, 'S'))
          {
            retention_time += asDouble_(StringUtils::prefix(time_string, 'S'));
            time_string = StringUtils::suffix(time_string, 'S');
            //std::cout << "After S: " << time_string << "\n";
          }
        }

        logger_.setProgress(scan_count_);
        ++scan_count_;

        if ((options_.hasRTRange() && !options_.getRTRange().encloses(DPosition<1>(retention_time)))
          || (options_.hasMSLevels() && !options_.containsMSLevel(ms_level))
          || load_detail_ == Internal::XMLHandler::LD_RAWCOUNTS)
        {
          // skip this tag
          skip_spectrum_ = true;
          return;
        }

        // Add a new spectrum, initialize and set MS level and RT
        spectrum_data_.resize(spectrum_data_.size() + 1);
        spectrum_data_.back().peak_count_ = 0;

        spectrum_data_.back().spectrum.setMSLevel(ms_level);
        spectrum_data_.back().spectrum.setRT(retention_time);
        spectrum_data_.back().spectrum.setNativeID(std::string("scan=") + attributeAsString_(attributes, s_num_));
        //peak count == twice the scan size
        spectrum_data_.back().peak_count_ = attributeAsInt_(attributes, s_peakscount_);
        spectrum_data_.back().spectrum.reserve(spectrum_data_.back().peak_count_ / 2 + 1);
        spectrum_data_.back().spectrum.setDataProcessing(data_processing_);

        //centroided, chargeDeconvoluted, deisotoped, collisionEnergy are ignored

        //other optional attributes
        ScanWindow window;
        optionalAttributeAsDouble_(window.begin, attributes, s_startmz_);
        optionalAttributeAsDouble_(window.end, attributes, s_endmz_);
        if (window.begin != 0.0 || window.end != 0.0)
        {
          spectrum_data_.back().spectrum.getInstrumentSettings().getScanWindows().push_back(window);
        }

        std::string polarity = "any";
        optionalAttributeAsString_(polarity, attributes, s_polarity_);
        spectrum_data_.back().spectrum.getInstrumentSettings().setPolarity((IonSource::Polarity) cvStringToEnum_(0, polarity, "polarity"));

        // Filter string (see CV term MS:1000512 in mzML)
        std::string filterLine;
        optionalAttributeAsString_(filterLine, attributes, s_filterline_);
        if (!filterLine.empty())
        {
          spectrum_data_.back().spectrum.setMetaValue("filter string", filterLine);
        }

        std::string type;
        optionalAttributeAsString_(type, attributes, s_scantype_);
        if (type.empty())
        {
          //unknown/unset => do nothing here => no warning in the end
        }
        else if (type == "zoom")
        {
          spectrum_data_.back().spectrum.getInstrumentSettings().setZoomScan(true);
          spectrum_data_.back().spectrum.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::MASSSPECTRUM);
        }
        else if (type == "Full")
        {
          if (ms_level > 1)
          {
            spectrum_data_.back().spectrum.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::MSNSPECTRUM);
          }
          else
          {
            spectrum_data_.back().spectrum.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::MASSSPECTRUM);
          }
        }
        else if (type == "SIM")
        {
          spectrum_data_.back().spectrum.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::SIM);
        }
        else if (type == "SRM" || type == "MRM")
        {
          spectrum_data_.back().spectrum.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::SRM);
        }
        else if (type == "CRM")
        {
          spectrum_data_.back().spectrum.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::CRM);
        }
        else if (type == "Q1")
        {
          spectrum_data_.back().spectrum.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::MASSSPECTRUM);
        }
        else if (type == "Q3")
        {
          spectrum_data_.back().spectrum.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::MASSSPECTRUM);
        }
        else if (type == "EMS") //Non-standard type: Enhanced MS (ABI - Sashimi converter)
        {
          spectrum_data_.back().spectrum.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::MASSSPECTRUM);
        }
        else if (type == "EPI") //Non-standard type: Enhanced Product Ion (ABI - Sashimi converter)
        {
          spectrum_data_.back().spectrum.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::MASSSPECTRUM);
          spectrum_data_.back().spectrum.setMSLevel(2);
        }
        else if (type == "ER") // Non-standard type: Enhanced Resolution (ABI - Sashimi converter)
        {
          spectrum_data_.back().spectrum.getInstrumentSettings().setZoomScan(true);
          spectrum_data_.back().spectrum.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::MASSSPECTRUM);
        }
        else
        {
          spectrum_data_.back().spectrum.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::MASSSPECTRUM);
          warning(LOAD,std::string("Unknown scan mode '") + type + "'. Assuming full scan");
        }
      } // END OF <scan>
      else if (tag == "operator")
      {
        exp_->getContacts().resize(1);
        exp_->getContacts().back().setFirstName(attributeAsString_(attributes, s_first_));
        exp_->getContacts().back().setLastName(attributeAsString_(attributes, s_last_));

        std::string tmp;
        optionalAttributeAsString_(tmp, attributes, s_email_);
        exp_->getContacts().back().setEmail(tmp);

        tmp = "";
        optionalAttributeAsString_(tmp, attributes, s_phone_);
        if (!tmp.empty())
        {
          exp_->getContacts().back().setMetaValue("#phone", tmp);
        }

        tmp = "";
        optionalAttributeAsString_(tmp, attributes, s_uri_);
        exp_->getContacts().back().setURL(tmp);
      }
      else if (tag == "msManufacturer")
      {
        exp_->getInstrument().setVendor(attributeAsString_(attributes, s_value_));
      }
      else if (tag == "msModel")
      {
        exp_->getInstrument().setModel(attributeAsString_(attributes, s_value_));
      }
      else if (tag == "msIonisation")
      {
        exp_->getInstrument().getIonSources().resize(1);
        exp_->getInstrument().getIonSources()[0].setIonizationMethod((IonSource::IonizationMethod) cvStringToEnum_(2, attributeAsString_(attributes, s_value_), "msIonization"));
      }
      else if (tag == "msMassAnalyzer")
      {
        exp_->getInstrument().getMassAnalyzers().resize(1);
        exp_->getInstrument().getMassAnalyzers()[0].setType((MassAnalyzer::AnalyzerType) cvStringToEnum_(3, attributeAsString_(attributes, s_value_), "msMassAnalyzer"));
      }
      else if (tag == "msDetector")
      {
        exp_->getInstrument().getIonDetectors().resize(1);
        exp_->getInstrument().getIonDetectors()[0].setType((IonDetector::Type) cvStringToEnum_(4, attributeAsString_(attributes, s_value_), "msDetector"));
      }
      else if (tag == "msResolution")
      {
        exp_->getInstrument().getMassAnalyzers()[0].setResolutionMethod((MassAnalyzer::ResolutionMethod) cvStringToEnum_(5, attributeAsString_(attributes, s_value_), "msResolution"));
      }
      else if (tag == "dataProcessing")
      {
        data_processing_.push_back(DataProcessingPtr(new DataProcessing));

        std::string boolean;
        optionalAttributeAsString_(boolean, attributes, s_deisotoped_);
        if (boolean == "true" || boolean == "1")
        {
          data_processing_.back()->getProcessingActions().insert(DataProcessing::DEISOTOPING);
        }

        boolean = "";
        optionalAttributeAsString_(boolean, attributes, s_chargedeconvoluted_);
        if (boolean == "true" || boolean == "1")
        {
          data_processing_.back()->getProcessingActions().insert(DataProcessing::CHARGE_DECONVOLUTION);
        }

        double cutoff = 0.0;
        optionalAttributeAsDouble_(cutoff, attributes, s_intensitycutoff_);
        if (cutoff != 0.0)
        {
          data_processing_.back()->setMetaValue("#intensity_cutoff", cutoff);
        }

        boolean = "";
        optionalAttributeAsString_(boolean, attributes, s_centroided_);
        if (boolean == "true" || boolean == "1")
        {
          data_processing_.back()->getProcessingActions().insert(DataProcessing::PEAK_PICKING);
        }
      }
      else if (tag == "nameValue")
      {
        std::string name;
        optionalAttributeAsString_(name, attributes, s_name_);
        if (name.empty())
        {
          return;
        }
        std::string value;
        optionalAttributeAsString_(value, attributes, s_value_);

        std::string& parent_tag = *(open_tags_.end() - 2);

        if (parent_tag == "msInstrument")
        {
          exp_->getInstrument().setMetaValue(name, value);
        }
        else if (parent_tag == "scan")
        {
          spectrum_data_.back().spectrum.setMetaValue(name, value);
        }
        else
        {
          std::cout << " Warning: Unexpected tag 'nameValue' in tag '" << parent_tag << "'" << "\n";
        }
      }
      else if (tag == "processingOperation")
      {
        std::string name;
        optionalAttributeAsString_(name, attributes, s_name_);
        if (name.empty())
        {
          return;
        }
        std::string value;
        optionalAttributeAsString_(value, attributes, s_value_);

        data_processing_.back()->setMetaValue(name, value);
      }

      //std::cout << " -- !Start -- " << "\n";
    }

    void MzXMLHandler::onEndElement(const char16_t* qname)
    {
      OPENMS_PRECONDITION(nesting_level_ >= 0, "Nesting level needs to be zero or more")

      //std::cout << " -- End -- " << sm_.convert(qname) << " -- " << "\n";

      static const char16_t* s_mzxml = u"mzXML";
      static const char16_t* s_scan = u"scan";
      static const char16_t* s_comment = u"comment";

      if (equal_(qname, s_comment))
      {
        // store the complete comment, collected from all character chunks (nothing while a spectrum is skipped)
        if (!skip_spectrum_ && !comment_buffer_.empty() && open_tags_.size() >= 2)
        {
          const std::string& parent_tag = *(open_tags_.end() - 2);
          if (parent_tag == "msInstrument")
          {
            exp_->getInstrument().setMetaValue("#comment", comment_buffer_);
          }
          else if (parent_tag == "dataProcessing")
          {
            //this is currently ignored
          }
          else if (parent_tag == "scan")
          {
            spectrum_data_.back().spectrum.setComment(comment_buffer_);
          }
          else if (!StringUtils::trim(comment_buffer_).empty())
          {
            warning(LOAD, std::string("Unhandled comment '") + comment_buffer_ + "' in element '" + open_tags_.back() + "'");
          }
        }
        comment_buffer_.clear();
      }

      open_tags_.pop_back();

      if (equal_(qname, s_mzxml))
      {
        // Flush the remaining data
        populateSpectraWithData_();

        // End of mzXML
        logger_.endProgress();
      }
      else if (equal_(qname, s_scan))
      {
        // End of scan: go up one nesting level
        // Check whether to populate spectra when on highest nesting level
        nesting_level_--;
        OPENMS_PRECONDITION(nesting_level_ >= 0, "Nesting level needs to be zero or more")

        if (nesting_level_ == 0 && spectrum_data_.size() >= options_.getMaxDataPoolSize())
        {
          populateSpectraWithData_();
        }
      }
      //std::cout << " -- End -- " << "\n";
    }

    void MzXMLHandler::onCharacters(const char16_t* chars, Size length)
    {
      //Abort if this spectrum should be skipped
      if (skip_spectrum_)
      {
        return;
      }
      if (open_tags_.back() == "peaks")
      {
        //chars may be split to several chunks => concatenate them
        if (options_.getFillData())
        {
          // Since we convert a Base64 string here, it can only contain plain ASCII
          sm_.appendASCII(chars, length, spectrum_data_.back().char_rest_);
        }
      }
      else if (open_tags_.back() == "offset" || open_tags_.back() == "indexOffset" || open_tags_.back() == "sha1")
      {

      }
      else if (open_tags_.back() == "precursorMz")
      {
        std::string transcoded_chars = sm_.convert(chars);
        double mz_pos = asDouble_(transcoded_chars);
        //precursor m/z
        spectrum_data_.back().spectrum.getPrecursors().back().setMZ(mz_pos);
        //update window bounds - center them around the m/z pos
        double window_width = spectrum_data_.back().spectrum.getPrecursors().back().getIsolationWindowLowerOffset();
        if (window_width != 0.0)
        {
          spectrum_data_.back().spectrum.getPrecursors().back().setIsolationWindowLowerOffset(0.5 * window_width);
          spectrum_data_.back().spectrum.getPrecursors().back().setIsolationWindowUpperOffset(0.5 * window_width);
        }
        // Check if precursor m/z is within specified range
        if (options_.hasPrecursorMZRange() &&
            !options_.getPrecursorMZRange().encloses(DPosition<1>(mz_pos)))
        {
          skip_spectrum_ = true;
          // Remove the spectrum that was already added to spectrum_data_
          spectrum_data_.pop_back();
        }
      }
      else if (open_tags_.back() == "comment")
      {
        // chars may be split into several chunks (e.g. around character references) => collect them;
        // the complete comment is stored at the closing tag (see onEndElement)
        comment_buffer_ += sm_.convert(chars);
      }
      else
      {
        std::string transcoded_chars = sm_.convert(chars);
        if (!StringUtils::trim(transcoded_chars).empty())
        {
          warning(LOAD,std::string("Unhandled character content '") + transcoded_chars + "' in element '" + open_tags_.back() + "'");
        }
      }
    }

    void MzXMLHandler::writeTo(std::ostream& os)
    {
      // determine how many spectra there are (count only those with peaks)
      UInt count_tmp_ = 0;
      for (Size s = 0; s < cexp_->size(); s++)
      {
        const SpectrumType& spec = (*cexp_)[s];
        if (!spec.empty())
        {
          ++count_tmp_;
        }
      }
      if (count_tmp_ == 0) ++count_tmp_;

      logger_.startProgress(0, cexp_->size(), "storing mzXML file");
      double min_rt(0), max_rt(0);
      if (!cexp_->empty())
      {
        min_rt = cexp_->begin()->getRT();
        max_rt = (cexp_->end() - 1)->getRT();
      }
      os << "<?xml version=\"1.0\" encoding=\"ISO-8859-1\"?>\n"
        << "<mzXML xmlns=\"http://sashimi.sourceforge.net/schema_revision/mzXML_3.1\" \n"
        << " xmlns:xsi=\"http://www.w3.org/2001/XMLSchema-instance\" \n"
        << " xsi:schemaLocation=\"http://sashimi.sourceforge.net/schema_revision/mzXML_3.1"
        << " http://sashimi.sourceforge.net/schema_revision/mzXML_3.1/mzXML_idx_3.1.xsd\">\n"
        << "\t<msRun scanCount=\"" << count_tmp_ << "\" startTime=\"PT" << min_rt << "S\" endTime=\"PT" << max_rt << "S\" >\n";

      //----------------------------------------------------------------------------------------
      // parent files
      //----------------------------------------------------------------------------------------
      if (cexp_->getSourceFiles().empty())
      {
        os << "\t\t<parentFile fileName=\"\" fileType=\"processedData\" fileSha1=\"0000000000000000000000000000000000000000\"/>\n";
      }
      else
      {
        for (Size i = 0; i < cexp_->getSourceFiles().size(); ++i)
        {
          const SourceFile& sf = cexp_->getSourceFiles()[i];
          os << "\t\t<parentFile fileName=\"" << writeXMLEscapeASCII(sf.getNameOfFile()) << "\" fileType=\"";
          //file type is an enum in mzXML => search for 'raw' string
          if (StringUtils::hasSubstring(StringUtils::toLowered(std::string(sf.getFileType())), "raw"))
          {
            os << "RAWData";
          }
          else
          {
            os << "processedData";
          }
          //Sha1 checksum must have 40 characters => create a fake if it is unknown
          os << "\" fileSha1=\"";
          if (sf.getChecksum().size() != 40 || sf.getChecksumType() != SourceFile::ChecksumType::SHA1)
          {
            os << "0000000000000000000000000000000000000000";
          }
          else
          {
            os << writeXMLEscapeASCII(sf.getChecksum());
          }
          os << "\"/>\n";
        }
      }

      //----------------------------------------------------------------------------------------
      //instrument
      //----------------------------------------------------------------------------------------
      if (cexp_->getInstrument() != Instrument() || !cexp_->getContacts().empty())
      {
        const Instrument& inst = cexp_->getInstrument();
        // the Instrument Manufacturer is paramount for some downstream tools
        // Since the .getVendor() is usually empty, we infer this via the Acquisition Software, which is unique to Thermo
        std::string manufacturer = inst.getVendor();
        if (options_.getForceMQCompatability() || 
            (manufacturer.empty() && StringUtils::hasSubstring(StringUtils::toLowered(inst.getSoftware().getName()), "xcalibur")))
        { // MaxQuant's internal parameter defaults require either "Thermo Scientific" (MaxQuant 1.2 - 1.5), or "Thermo Finnigan" (MaxQuant 1.3 - 1.5)
          manufacturer = "Thermo Scientific";
          OPENMS_LOG_INFO << "Detected software '" << inst.getSoftware().getName() << "'. Setting <msManufacturer> as '" << manufacturer << "'." << std::endl;
        }
        os << "\t\t<msInstrument>\n"
          << "\t\t\t<msManufacturer category=\"msManufacturer\" value=\"" << writeXMLEscapeASCII(manufacturer) << "\"/>\n"
          << "\t\t\t<msModel category=\"msModel\" value=\"" << writeXMLEscapeASCII(inst.getModel()) << "\"/>\n";

        if (inst.getIonSources().empty() || inst.getIonSources()[0].getIonizationMethod() == IonSource::IonizationMethod::IONMETHODNULL || cv_terms_[2][static_cast<size_t>(inst.getIonSources()[0].getIonizationMethod())].empty())
        { // can be empty for MaxQuant
          os << "\t\t\t<msIonisation category=\"msIonisation\" value=\"\"/>\n";
        }
        else
        {
          os << "\t\t\t<msIonisation category=\"msIonisation\" value=\"" << cv_terms_[2][static_cast<size_t>(inst.getIonSources()[0].getIonizationMethod())] << "\"/>\n";
        }
        
        const std::vector<MassAnalyzer>& analyzers = inst.getMassAnalyzers();
        if (analyzers.empty() || cv_terms_[3][static_cast<size_t>(analyzers[0].getType())].empty())
        { // can be empty for MaxQuant
          os << "\t\t\t<msMassAnalyzer category=\"msMassAnalyzer\" value=\"\"/>\n";
        }
        else
        {
          os << "\t\t\t<msMassAnalyzer category=\"msMassAnalyzer\" value=\"" << cv_terms_[3][static_cast<size_t>(analyzers[0].getType())] << "\"/>\n";
        }

        if (inst.getIonDetectors().empty() || inst.getIonDetectors()[0].getType() == IonDetector::Type::TYPENULL || cv_terms_[4][static_cast<size_t>(inst.getIonDetectors()[0].getType())].empty())
        { // can be empty for MaxQuant
          os << "\t\t\t<msDetector category=\"msDetector\" value=\"\"/>\n";
        }
        else
        {
          os << "\t\t\t<msDetector category=\"msDetector\" value=\"" << cv_terms_[4][static_cast<size_t>(inst.getIonDetectors()[0].getType())] << "\"/>\n";
        }
        os << "\t\t\t<software type=\"acquisition\" name=\"" << writeXMLEscapeASCII(inst.getSoftware().getName()) << "\" version=\"" << writeXMLEscapeASCII(inst.getSoftware().getVersion()) << "\"/>\n";
        if (!(analyzers.empty() || cv_terms_[5][static_cast<size_t>(analyzers[0].getResolutionMethod())].empty()))
        { // must not be empty, otherwise MaxQuant crashes upon loading mzXML
          os << "\t\t\t<msResolution category=\"msResolution\" value=\"" << cv_terms_[5][static_cast<size_t>(analyzers[0].getResolutionMethod())] << "\"/>\n";
        }

        if (!cexp_->getContacts().empty())
        {
          const ContactPerson& cont = cexp_->getContacts()[0];

          os << "\t\t\t<operator first=\"" << writeXMLEscapeASCII(cont.getFirstName()) << "\" last=\"" << writeXMLEscapeASCII(cont.getLastName()) << "\"";

          if (!cont.getEmail().empty())
          {
            os << " email=\"" << writeXMLEscapeASCII(cont.getEmail()) << "\"";
          }

          if (!cont.getURL().empty())
          {
            os << " URI=\"" << writeXMLEscapeASCII(cont.getURL()) << "\"";
          }

          if (cont.metaValueExists("#phone"))
          {
            os << " phone=\"" << writeXMLEscapeASCII(cont.getMetaValue("#phone").toString()) << "\"";
          }

          os << "/>\n";
        }
        writeUserParam_(os, inst, 3);

        if (inst.metaValueExists("#comment"))
        {
          os << "\t\t\t<comment>" << writeXMLEscapeASCII(inst.getMetaValue("#comment")) << "</comment>\n";
        }

        os << "\t\t</msInstrument>\n";
      }

      //----------------------------------------------------------------------------------------
      // data processing (the information of the first spectrum is assigned to the whole file)
      //----------------------------------------------------------------------------------------
      if (cexp_->empty() || (*cexp_)[0].getDataProcessing().empty())
      {
        os << "\t\t<dataProcessing>\n"
          << "\t\t\t<software type=\"processing\" name=\"\" version=\"\"/>\n"
          << "\t\t</dataProcessing>\n";
      }
      else
      {
        for (Size i = 0; i < (*cexp_)[0].getDataProcessing().size(); ++i)
        {
          const DataProcessing& data_processing = *(*cexp_)[0].getDataProcessing()[i].get();
          os << "\t\t<dataProcessing deisotoped=\""
            << data_processing.getProcessingActions().count(DataProcessing::DEISOTOPING)
            << "\" chargeDeconvoluted=\""
            << data_processing.getProcessingActions().count(DataProcessing::CHARGE_DECONVOLUTION)
            << "\" centroided=\""
            << data_processing.getProcessingActions().count(DataProcessing::PEAK_PICKING)
            << "\"";
          if (data_processing.metaValueExists("#intensity_cutoff"))
          {
            os << " intensityCutoff=\"" << writeXMLEscapeASCII(data_processing.getMetaValue("#intensity_cutoff").toString()) << "\"";
          }
          os << ">\n"
            << "\t\t\t<software type=\"";
          if (data_processing.metaValueExists("#type"))
          {
            os << writeXMLEscapeASCII(data_processing.getMetaValue("#type").toString());
          }
          else
          {
            os << "processing";
          }

          os << "\" name=\"" << writeXMLEscapeASCII(data_processing.getSoftware().getName())
            << "\" version=\"" << writeXMLEscapeASCII(data_processing.getSoftware().getVersion());

          if (data_processing.getCompletionTime() != DateTime())
          {
            { std::string ct = data_processing.getCompletionTime().get(); StringUtils::substitute(ct, ' ', 'T'); os << "\" completionTime=\"" << ct; }
          }
          os << "\"/>\n";
          writeUserParam_(os, data_processing, 3, "processingOperation");

          os << "\t\t</dataProcessing>\n";
        }
      }

      // Check if the nativeID of all spectra are numbers or numbers prefixed with 'scan='
      // If not, we need to renumber all spectra.
      bool all_numbers = true;
      bool all_empty = true;
      bool all_prefixed_numbers = true;
      for (Size s = 0; s < cexp_->size(); s++)
      {
        std::string native_id = (*cexp_)[s].getNativeID();
        if (!StringUtils::hasPrefix(native_id, "scan="))
        {
          all_prefixed_numbers = false;
        }
        else
        {
          native_id = StringUtils::substr(native_id, 5);
        }
        try
        {
          StringUtils::toInt32(native_id);
        }
        catch (Exception::ConversionError&)
        {
          all_numbers = false;
          all_prefixed_numbers = false;
          if (!native_id.empty())
          {
            all_empty = false;
          }
        }
      }
      //If we need to renumber and the nativeIDs were not empty, warn the user
      if (!all_numbers && !all_empty)
      {
        warning(STORE, "Not all spectrum native IDs are numbers or correctly prefixed with 'scan='. The spectra are renumbered and the native IDs are lost!");
      }

      std::vector<IndexPos> scan_index_positions;

      // write scans
      std::stack<UInt> open_scans;
      Size spec_index {0};
      for (Size s = 0; s < cexp_->size(); s++)
      {
        logger_.setProgress(s);
        const SpectrumType& spec = (*cexp_)[s];
        
        if (spec.empty() && options_.getForceMQCompatability())
        { // MaxQuant's XML parser cannot deal with empty spectra in mzXML (Error: 'there are multiple root elements'...)
          continue;
        }

        ++spec_index; // do not use 's', since we might have skipped empty spectra
        UInt ms_level = spec.getMSLevel();
        open_scans.push(ms_level);

        Size spectrum_id = spec_index;
        if (all_prefixed_numbers)
        {
          spectrum_id = StringUtils::toInt32(StringUtils::substr(spec.getNativeID(), 5));
        }
        else if (all_numbers)
        {
          spectrum_id = StringUtils::toInt32(spec.getNativeID());
        }

        os << std::string(ms_level + 1, '\t');

        scan_index_positions.emplace_back(spectrum_id, os.tellp()); // remember scan index
        os << "<scan num=\"" << spectrum_id << "\""
          << " msLevel=\"" << ms_level << "\""
          << " peaksCount=\"" << spec.size() << "\""
          << " polarity=\"";
        if (spec.getInstrumentSettings().getPolarity() == IonSource::Polarity::POSITIVE)
        {
          os << "+";
        }
        else if (spec.getInstrumentSettings().getPolarity() == IonSource::Polarity::NEGATIVE)
        {
          os << "-";
        }
        else
        {
          os << "any";
        }
        os << "\"";
        // scan type
        std::string type;
        switch (spec.getInstrumentSettings().getScanMode())
        {
        case InstrumentSettings::ScanMode::UNKNOWN:
          break;
        case InstrumentSettings::ScanMode::MASSSPECTRUM:
        case InstrumentSettings::ScanMode::MS1SPECTRUM:
        case InstrumentSettings::ScanMode::MSNSPECTRUM:
          type = (spec.getInstrumentSettings().getZoomScan() ? "zoom" : "Full");
          break;
        case InstrumentSettings::ScanMode::SIM:
          type = "SIM";
          break;
        case InstrumentSettings::ScanMode::SRM:
          type = "SRM";
          break;
        case InstrumentSettings::ScanMode::CRM:
          type = "CRM";
          break;
        default:
          type = "Full";
          warning(STORE,std::string("Scan type '") + InstrumentSettings::NamesOfScanMode[static_cast<size_t>(spec.getInstrumentSettings().getScanMode())] + "' not supported by mzXML. Using 'Full' scan mode!");
        }
        if (type.empty() && options_.getForceMQCompatability())
        {
          type = "Full";
          warning(STORE,std::string("Scan type unknown. Assuming 'Full' scan mode for MQ compatibility!"));
        }
        if (!type.empty())
        {
          os << " scanType=\""<< type << "\"";
        }
        // filter line
        if (spec.metaValueExists("filter string"))
        {
          os << " filterLine=\"";
          os << writeXMLEscapeASCII(StringUtils::toStr(spec.getMetaValue("filter string")));
          os << "\"";
        }
       
        // retention time
        os << " retentionTime=\"";
        if (spec.getRT() < 0)
        {
          os << "-";
        }
        os << "PT" << std::fabs(spec.getRT()) << "S\"";
        if (!spec.getInstrumentSettings().getScanWindows().empty())
        {
          os << " startMz=\"" << spec.getInstrumentSettings().getScanWindows()[0].begin << "\" endMz=\"" << spec.getInstrumentSettings().getScanWindows()[0].end << "\"";
          if (spec.getInstrumentSettings().getScanWindows().size() > 1)
          {
            warning(STORE, "The MzXML format can store only one scan window for each scan. Only the first one is stored!");
          }
        }

        // convert meta values to tags
        if (!writeAttributeIfExists_(os, spec, "lowest observed m/z", "lowMz") &&
            options_.getForceMQCompatability())
        {
          if (!spec.isSorted()) error(STORE, "Spectrum is not sorted by m/z! Please sort before storing!");
          writeKeyValue(os, "lowMz", spec.empty() ? 0 : spec.begin()->getMZ());
        }
        if (!writeAttributeIfExists_(os, spec, "highest observed m/z", "highMz") &&
            options_.getForceMQCompatability()) 
        {
          if (!spec.isSorted()) error(STORE, "Spectrum is not sorted by m/z! Please sort before storing!");
          writeKeyValue(os, "highMz", spec.empty() ? 0 : spec.rbegin()->getMZ());
        }
        
        if (!writeAttributeIfExists_(os, spec, "base peak m/z", "basePeakMz"))
        { // base peak mz (used by some programs like MAVEN), according to xsd: "m/z of the base peak (most intense peak)"
          auto it = spec.getBasePeak();
          writeKeyValue(os, "basePeakMz", (it != spec.end() ? it->getMZ() : 0.0));
        }

        if (!writeAttributeIfExists_(os, spec, "base peak intensity", "basePeakIntensity") &&
            options_.getForceMQCompatability())
        {
          auto it = spec.getBasePeak();
          writeKeyValue(os, "basePeakIntensity", (it != spec.end() ? it->getIntensity() : 0.0));
        }
        if (!writeAttributeIfExists_(os, spec, "total ion current", "totIonCurrent") &&
            options_.getForceMQCompatability())
        {
          writeKeyValue(os, "totIonCurrent", spec.calculateTIC());
        }

        if (ms_level == 2 &&
            !spec.getPrecursors().empty() &&
            spec.getPrecursors().front().metaValueExists("collision energy"))
        {
          os << " collisionEnergy=\"" << spec.getPrecursors().front().getMetaValue("collision energy") << "\" ";
        }
        // end of "scan" attributes
        os << ">\n";


        for (const auto& precursor : spec.getPrecursors())
        {
          // intensity
          os << std::string(ms_level + 2, '\t') << "<precursorMz precursorIntensity=\"" << (int)precursor.getIntensity() << "\"";
          // charge
          if (precursor.getCharge() != 0)
          {
            os << " precursorCharge=\"" << precursor.getCharge() << "\"";
          }
          // window size
          if (precursor.getIsolationWindowLowerOffset() + precursor.getIsolationWindowUpperOffset() > 0.0)
          {
            os << " windowWideness=\"" << (precursor.getIsolationWindowUpperOffset() + precursor.getIsolationWindowLowerOffset()) << "\"";
          }
          if (!precursor.getActivationMethods().empty())
          { // must not be empty, but technically only ETD, ECD, CID are allowed in mzXML 3.1
            os << " activationMethod=\"" << Precursor::NamesOfActivationMethodShort[static_cast<size_t>(*(precursor.getActivationMethods().begin()))] << "\" ";
          }
          else if (options_.getForceMQCompatability())
          { // a missing activation would make old MQ versions crash...
            OPENMS_LOG_WARN << "Warning: An MS2 scan does not have data on it's activation method. Using 'CID' as fallback!\n";
            os << " activationMethod=\"" << Precursor::NamesOfActivationMethodShort[static_cast<size_t>(Precursor::ActivationMethod::CID)] << "\" ";
          }

          //m/z
          double mz = precursor.getMZ();
          if (!spec.getAcquisitionInfo().empty() &&
            spec.getAcquisitionInfo().begin()->metaValueExists("[Thermo Trailer Extra]Monoisotopic M/Z:"))
          { // this value is usually more accurate; the old ReAdw-converter uses it as well
            mz = spec.getAcquisitionInfo().begin()->getMetaValue("[Thermo Trailer Extra]Monoisotopic M/Z:");
          }
          os << ">" << mz << "</precursorMz>\n";
        }

        // Note: Some parsers require the following line breaks (MaxQuants
        // mzXML reader will fail otherwise! -- don't ask..) while others cannot
        // deal with them (mostly TPP tools such as SpectraST).
        std::string s_peaks;
        if (options_.getForceMQCompatability())
        {
          s_peaks = "<peaks precision=\"32\"\n byteOrder=\"network\"\n contentType=\"m/z-int\"\n compressionType=\"none\"\n compressedLen=\"0\" ";
        }
        else
        {
          s_peaks = R"(<peaks precision="32" byteOrder="network" contentType="m/z-int" compressionType="none" compressedLen="0" )";
        }
        if (options_.getForceMQCompatability() && !StringUtils::has(s_peaks, '\n'))
        { // internal check against inadvertently removing line breaks above!
          fatalError(STORE, "Internal error: <peaks> tag does not contain newlines as required by MaxQuant. Please report this as a bug.", __LINE__, 0);
        }
        os << std::string(ms_level + 2, '\t') << s_peaks;
        if (!spec.empty())
        {
          // for MaxQuant-compatible mzXML, the data type must be 'float', i.e. precision=32 bit. 64bit will crash MaxQuant!
          std::vector<float> tmp;
          tmp.reserve(spec.size() * 2);
          for (const auto& p : spec)
          {
            tmp.push_back(p.getMZ());
            tmp.push_back(p.getIntensity());
          }

          std::string encoded;
          Base64::encode(tmp, Base64::BYTEORDER_BIGENDIAN, encoded);
          os << ">" << encoded << "</peaks>\n";
        }
        else
        {
          os << " xsi:nil=\"true\" />\n";
        }

        writeUserParam_(os, spec, ms_level + 2);
        if (!spec.getComment().empty())
        {
          os << std::string(ms_level + 2, '\t') << "<comment>" << writeXMLEscapeASCII(spec.getComment()) << "</comment>\n";
        }

        //check MS level of next scan and close scans (scans can be nested)
        UInt next_ms_level = 0;
        if (s < cexp_->size() - 1)
        {
          next_ms_level = ((*cexp_)[s + 1]).getMSLevel();
        }
        //std::cout << "scan: " << s << " this: " << ms_level << " next: " << next_ms_level << "\n";
        if (next_ms_level <= ms_level)
        {
          for (Size i = 0; i <= ms_level - next_ms_level && !open_scans.empty(); ++i)
          {
            os << std::string(ms_level - i + 1, '\t') << "</scan>\n";
            open_scans.pop();
          }
        }
      }

      os << "\t</msRun>\n";

      if (options_.getWriteIndex() || options_.getForceMQCompatability())
      { // create scan index (does not take a lot of space and is required for MaxQuant)
        if (!options_.getWriteIndex())
        {
          OPENMS_LOG_INFO << "mzXML: index was not requested, but will be written to maintain MaxQuant compatibility." << std::endl;
        }
        std::ostream::pos_type index_offset = os.tellp();
        os << "<index name = \"scan\" >\n";
        for (Size i = 0; i < scan_index_positions.size(); ++i)
        {
          os << "<offset id = \"" << scan_index_positions[i].id_ << "\" >" << scan_index_positions[i].pos_ << "</offset>\n";
        }
        os << "</index>\n";
        os << "<indexOffset>" << index_offset << "</indexOffset>\n";
      }

      os << "</mzXML>\n";

      logger_.endProgress();
      spec_write_counter_ = 1;
    }

    inline bool MzXMLHandler::writeAttributeIfExists_(std::ostream& os, const MetaInfoInterface& meta, const std::string& metakey, const std::string& attname)
    {
      if (meta.metaValueExists(metakey))
      {
        writeKeyValue(os, attname, meta.getMetaValue(metakey));
        return true;
      }
      return false;
    }


    inline void MzXMLHandler::writeUserParam_(std::ostream& os, const MetaInfoInterface& meta, int indent, const std::string& tag)
    {
      std::vector<std::string> keys; // Vector to hold keys to meta info
      meta.getKeys(keys);

      for (const std::string& key : keys)
      {
        if (key[0] != '#') // internally used meta info start with '#'
        {
          os << std::string(indent, '\t') << "<" << tag << " name=\"" << writeXMLEscapeASCII(key) << "\" value=\"" << writeXMLEscapeASCII(StringUtils::toStr(meta.getMetaValue(key))) << "\"/>\n";
        }
      }
    }

    void MzXMLHandler::doPopulateSpectraWithData_(SpectrumData & spectrum_data)
    {
      typedef SpectrumType::PeakType PeakType;

      //std::cout << "reading scan" << "\n";
      if (spectrum_data.char_rest_.empty()) // no peaks
      {
        return;
      }

      //remove whitespaces from binary data
      //this should not be necessary, but line breaks inside the base64 data are unfortunately no exception
      StringUtils::removeWhitespaces(spectrum_data.char_rest_);

      if (spectrum_data.precision_ == "64")
      {
        std::vector<double> data;
        if (spectrum_data.compressionType_ == "zlib")
        {
          Base64::decode(spectrum_data.char_rest_, Base64::BYTEORDER_BIGENDIAN, data, true);
        }
        else
        {
          Base64::decode(spectrum_data.char_rest_, Base64::BYTEORDER_BIGENDIAN, data);
        }
        spectrum_data.char_rest_ = "";
        PeakType peak;
        assert(data.size() == 2 * spectrum_data.peak_count_);
        //push_back the peaks into the container
        for (Size n = 0; n < (2 * spectrum_data.peak_count_); n += 2)
        {
          // check if peak in in the specified m/z  and intensity range
          if ((!options_.hasMZRange() || options_.getMZRange().encloses(DPosition<1>(data[n])))
             && (!options_.hasIntensityRange() || options_.getIntensityRange().encloses(DPosition<1>(data[n + 1]))))
          {
            peak.setMZ(data[n]);
            peak.setIntensity(data[n + 1]);
            spectrum_data.spectrum.push_back(peak);
          }
        }
      }
      else //precision 32
      {
        std::vector<float> data;
        if (spectrum_data.compressionType_ == "zlib")
        {
          Base64::decode(spectrum_data.char_rest_, Base64::BYTEORDER_BIGENDIAN, data, true);
        }
        else
        {
          Base64::decode(spectrum_data.char_rest_, Base64::BYTEORDER_BIGENDIAN, data);
        }
        spectrum_data.char_rest_ = "";
        PeakType peak;
        assert(data.size() == 2 * spectrum_data.peak_count_);
        //push_back the peaks into the container
        for (Size n = 0; n < (2 * spectrum_data.peak_count_); n += 2)
        {
          if ((!options_.hasMZRange() || options_.getMZRange().encloses(DPosition<1>(data[n])))
             && (!options_.hasIntensityRange() || options_.getIntensityRange().encloses(DPosition<1>(data[n + 1]))))
          {
            peak.setMZ(data[n]);
            peak.setIntensity(data[n + 1]);
            spectrum_data.spectrum.push_back(peak);
          }
        }
      }
    }

    void MzXMLHandler::populateSpectraWithData_()
    {

      // Whether spectrum should be populated with data
      if (options_.getFillData())
      {
        std::atomic<size_t> err_count{0};
#pragma omp parallel for
        for (SignedSize i = 0; i < (SignedSize)spectrum_data_.size(); i++)
        {
          // parallel exception catching and re-throwing business
          if (!err_count) // no need to parse further if already an error was encountered
          {
            try
            {
              doPopulateSpectraWithData_(spectrum_data_[i]);
              if (options_.getSortSpectraByMZ() && !spectrum_data_[i].spectrum.isSorted())
              {
                spectrum_data_[i].spectrum.sortByPosition();
              }
            }
            catch (...)
            {
              ++err_count;
            }
          }
        } // end parallel for
        if (err_count != 0)
        {
          throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, HTTPInputSource::redactURL(file_), "Error during parsing of binary data.");
        }
      }

      // Append all spectra
      for (Size i = 0; i < spectrum_data_.size(); i++)
      {
        if (consumer_ != nullptr)
        {
          consumer_->consumeSpectrum(spectrum_data_[i].spectrum);
          if (options_.getAlwaysAppendData())
          {
            exp_->addSpectrum(std::move(spectrum_data_[i].spectrum));
          }
        }
        else
        {
          exp_->addSpectrum(std::move(spectrum_data_[i].spectrum));
        }
      }

      // Delete batch
      spectrum_data_.clear();
    }

    void MzXMLHandler::init_()
    {
      cv_terms_.resize(6);
      //Polarity
      StringUtils::split("any;+;-", ';', cv_terms_[0]);
      //Scan type
      // is no longer used cv_terms_[1] is empty now

      //Ionization method
      StringUtils::split(";ESI;EI;CI;FAB;;;;;;;;;;;;;APCI;;;NSI;;SELDI;;;MALDI", ';', cv_terms_[2]);
      cv_terms_[2].resize(static_cast<size_t>(IonSource::IonizationMethod::SIZE_OF_IONIZATIONMETHOD));

      //Mass analyzer
      StringUtils::split(";Quadrupole;Quadrupole Ion Trap;;;TOF;Magnetic Sector;FT-ICR;;;;;;FTMS", ';', cv_terms_[3]);
      cv_terms_[3].resize(static_cast<size_t>(MassAnalyzer::AnalyzerType::SIZE_OF_ANALYZERTYPE));

      //Detector
      StringUtils::split(";EMT;;;Faraday Cup;;;;;Channeltron;Daly;Microchannel plate", ';', cv_terms_[4]);
      cv_terms_[4].resize(static_cast<size_t>(IonDetector::Type::SIZE_OF_TYPE));

      //Resolution method
      StringUtils::split(";FWHM;TenPercentValley;Baseline", ';', cv_terms_[5]);
      cv_terms_[5].resize(static_cast<size_t>(MassAnalyzer::ResolutionMethod::SIZE_OF_RESOLUTIONMETHOD));
    }
} //namespace OpenMS //namespace Internal

