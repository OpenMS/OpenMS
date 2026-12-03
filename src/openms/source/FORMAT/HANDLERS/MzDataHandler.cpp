// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Marc Sturm $
// --------------------------------------------------------------------------

#include <OpenMS/FORMAT/HANDLERS/MzDataHandler.h>

#include <OpenMS/FORMAT/Base64.h>
#include <algorithm>
#include <map>

namespace OpenMS::Internal
{
    namespace
    {
      /// Escapes element text like XMLHandler::writeXMLEscapeASCII(), but keeps ' and " (allowed in element text) as they were always written
      std::string writeXMLTextASCII_(const std::string & text)
      {
        std::string escaped = XMLHandler::writeXMLEscapeASCII(text);
        // input quotes are the only source of these references (an input '&' becomes "&amp;")
        if (StringUtils::has(escaped, '&'))
        {
          StringUtils::substitute(escaped, "&apos;", "'");
          StringUtils::substitute(escaped, "&quot;", "\"");
        }
        return escaped;
      }
    }


    MzDataHandler::MzDataHandler(MapType & exp, const std::string & filename, const std::string & version, ProgressLogger & logger) :
      XMLHandler(filename, version),
      exp_(&exp),
      cexp_(nullptr),
      peak_count_(0),
      meta_id_descs_(),
      skip_spectrum_(false),
      logger_(logger)
    {
      // the document declares encoding="ISO-8859-1": write non-ASCII characters as character references
      ascii_only_output_ = true;
      init_();
    }

    MzDataHandler::MzDataHandler(const MapType & exp, const std::string & filename, const std::string & version, const ProgressLogger & logger) :
      XMLHandler(filename, version),
      exp_(nullptr),
      cexp_(&exp),
      peak_count_(0),
      meta_id_descs_(),
      skip_spectrum_(false),
      logger_(logger)
    {
      // the document declares encoding="ISO-8859-1": write non-ASCII characters as character references
      ascii_only_output_ = true;
      init_();
    }

    void MzDataHandler::init_()
    {
      cv_terms_.resize(19);
      // SampleState
      StringUtils::split(";Solid;Liquid;Gas;Solution;Emulsion;Suspension", ';', cv_terms_[0]);
      // IonizationMode
      StringUtils::split(";PositiveIonMode;NegativeIonMode", ';', cv_terms_[1]);
      // ResolutionMethod
      StringUtils::split(";FWHM;TenPercentValley;Baseline", ';', cv_terms_[2]);
      // ResolutionType
      StringUtils::split(";Constant;Proportional", ';', cv_terms_[3]);
      // ScanFunction
      // is no longer used cv_terms_[4] is empty now
      // ScanDirection
      StringUtils::split(";Up;Down", ';', cv_terms_[5]);
      // ScanLaw
      StringUtils::split(";Exponential;Linear;Quadratic", ';', cv_terms_[6]);
      // PeakProcessing
      StringUtils::split(";CentroidMassSpectrum;ContinuumMassSpectrum", ';', cv_terms_[7]);
      // ReflectronState
      StringUtils::split(";On;Off;None", ';', cv_terms_[8]);
      // AcquisitionMode
      StringUtils::split(";PulseCounting;ADC;TDC;TransientRecorder", ';', cv_terms_[9]);
      // IonizationType
      StringUtils::split(";ESI;EI;CI;FAB;TSP;LD;FD;FI;PD;SI;TI;API;ISI;CID;CAD;HN;APCI;APPI;ICP", ';', cv_terms_[10]);
      // InletType
      StringUtils::split(";Direct;Batch;Chromatography;ParticleBeam;MembraneSeparator;OpenSplit;JetSeparator;Septum;Reservoir;MovingBelt;MovingWire;FlowInjectionAnalysis;ElectrosprayInlet;ThermosprayInlet;Infusion;ContinuousFlowFastAtomBombardment;InductivelyCoupledPlasma", ';', cv_terms_[11]);
      // TandemScanningMethod
      // is no longer used cv_terms_[12] is empty now
      // DetectorType
      StringUtils::split(";EM;Photomultiplier;FocalPlaneArray;FaradayCup;ConversionDynodeElectronMultiplier;ConversionDynodePhotomultiplier;Multi-Collector;ChannelElectronMultiplier", ';', cv_terms_[13]);
      // AnalyzerType
      StringUtils::split(";Quadrupole;PaulIonTrap;RadialEjectionLinearIonTrap;AxialEjectionLinearIonTrap;TOF;Sector;FourierTransform;IonStorage", ';', cv_terms_[14]);
      // EnergyUnits
      // is no longer used cv_terms_[15] is empty now
      // ScanMode
      // is no longer used cv_terms_[16] is empty now
      // Polarity
      // is no longer used cv_terms_[17] is empty now
      // ActivationMethod
      StringUtils::split("CID;PSD;PD;SID", ';', cv_terms_[18]);
    }

    void MzDataHandler::onCharacters(const char16_t* chars, Size /*length*/)
    {
      // skip current spectrum
      if (skip_spectrum_)
      {
        return;
      }
      if (!open_tags_.empty() && open_tags_.back() == "data")
      {
        // A <data> element outside any array element (mzArrayBinary, intenArrayBinary,
        // or a supDataArrayBinary's arrayName) never gets a data_to_decode_ slot
        // resized for it; back() on the then-empty vector is undefined behaviour.
        if (!data_to_decode_.empty())
        {
          //chars may be split to several chunks => concatenate them
          data_to_decode_.back() += sm_.convert(chars);
        }
        return;
      }
      // The text of an element can arrive in several chunks (e.g. each character reference
      // like '&#246;' is reported separately) => collect it and process it at the next tag
      char_buffer_ += sm_.convert(chars);
    }

    void MzDataHandler::flushCharacters_()
    {
      if (char_buffer_.empty())
      {
        return;
      }
      std::string transcoded_chars;
      transcoded_chars.swap(char_buffer_);
      if (skip_spectrum_ || open_tags_.empty())
      {
        return;
      }

      //current tag
      const std::string & current_tag = open_tags_.back();

      //determine the parent tag
      std::string parent_tag;
      if (open_tags_.size() > 1)
        parent_tag = *(open_tags_.end() - 2);


      if (current_tag == "sampleName")
      {
        exp_->getSample().setName(transcoded_chars);
      }
      else if (current_tag == "instrumentName")
      {
        exp_->getInstrument().setName(transcoded_chars);
      }
      else if (current_tag == "version")
      {
        data_processing_->getSoftware().setVersion(transcoded_chars);
      }
      else if (current_tag == "institution")
      {
        exp_->getContacts().back().setInstitution(transcoded_chars);
      }
      else if (current_tag == "contactInfo")
      {
        exp_->getContacts().back().setContactInfo(transcoded_chars);
      }
      else if (current_tag == "name" && parent_tag == "contact")
      {
        exp_->getContacts().back().setName(transcoded_chars);
      }
      else if (current_tag == "name" && parent_tag == "software")
      {
        data_processing_->getSoftware().setName(transcoded_chars);
      }
      else if (current_tag == "comments" && parent_tag == "software")
      {
        data_processing_->getSoftware().setMetaValue("comment",transcoded_chars);
      }
      else if (current_tag == "comments" && parent_tag == "spectrumDesc")
      {
        spec_.setComment(transcoded_chars);
      }
      else if (current_tag == "arrayName" && parent_tag == "supDataArrayBinary")
      {
        spec_.getFloatDataArrays().back().setName(transcoded_chars);
      }
      else if (current_tag == "nameOfFile" && parent_tag == "sourceFile")
      {
        exp_->getSourceFiles().back().setNameOfFile(transcoded_chars);
      }
      else if (current_tag == "nameOfFile" && parent_tag == "supSourceFile")
      {
        //ignored
      }
      else if (current_tag == "pathToFile" && parent_tag == "sourceFile")
      {
        exp_->getSourceFiles().back().setPathToFile(transcoded_chars);
      }
      else if (current_tag == "pathToFile" && parent_tag == "supSourceFile")
      {
        //ignored
      }
      else if (current_tag == "fileType" && parent_tag == "sourceFile")
      {
        exp_->getSourceFiles().back().setFileType(transcoded_chars);
      }
      else if (current_tag == "fileType" && parent_tag == "supSourceFile")
      {
        //ignored
      }
      else
      {
        std::string trimmed_transcoded_chars = transcoded_chars;
        StringUtils::trim(trimmed_transcoded_chars);
        if (!trimmed_transcoded_chars.empty())
        {
          warning(LOAD,std::string("Unhandled character content in tag '") + current_tag + "': " + trimmed_transcoded_chars);
        }
      }
    }

    void MzDataHandler::onStartElement(const char16_t* qname, const XMLAttributes& attributes)
    {
      static const char16_t* s_name = u"name";
      static const char16_t* s_accession = u"accession";
      static const char16_t* s_value = u"value";
      static const char16_t* s_id = u"id";
      static const char16_t* s_count = u"count";
      static const char16_t* s_spectrumtype = u"spectrumType";
      static const char16_t* s_methodofcombination = u"methodOfCombination";
      static const char16_t* s_acqnumber = u"acqNumber";
      static const char16_t* s_mslevel = u"msLevel";
      static const char16_t* s_mzrangestart = u"mzRangeStart";
      static const char16_t* s_mzrangestop = u"mzRangeStop";
      static const char16_t* s_supdataarrayref = u"supDataArrayRef";
      static const char16_t* s_precision = u"precision";
      static const char16_t* s_endian = u"endian";
      static const char16_t* s_length = u"length";
      static const char16_t* s_comment = u"comment";
      static const char16_t* s_accessionnumber = u"accessionNumber";

      // the text of the enclosing element up to here
      flushCharacters_();

      std::string tag = sm_.convert(qname);
      open_tags_.push_back(tag);
      //std::cout << "Start: '" << tag << "'" << std::endl;

      //determine the parent tag
      std::string parent_tag;
      if (open_tags_.size() > 1)
      {
        parent_tag = *(open_tags_.end() - 2);
      }
      //do nothing until a new spectrum is reached
      if (tag != "spectrum" && skip_spectrum_)
      {
        return;
      }

      // Do something depending on the tag
      if (tag == "sourceFile")
      {
        exp_->getSourceFiles().emplace_back();
      }
      if (tag == "contact")
      {
        exp_->getContacts().resize(exp_->getContacts().size() + 1);
      }
      else if (tag == "source")
      {
        exp_->getInstrument().getIonSources().resize(1);
      }
      else if (tag == "detector")
      {
        exp_->getInstrument().getIonDetectors().resize(1);
      }
      else if (tag == "analyzer")
      {
        exp_->getInstrument().getMassAnalyzers().resize(exp_->getInstrument().getMassAnalyzers().size() + 1);
      }
      else if (tag == "software")
      {
        data_processing_ = DataProcessingPtr(new DataProcessing);
        std::string completion_time;
        if (optionalAttributeAsString_(completion_time, attributes, "completionTime"))
        {
          data_processing_->setCompletionTime(asDateTime_(completion_time));
        }
      }
      else if (tag == "precursor")
      {
        spec_.getPrecursors().emplace_back();
      }
      else if (tag == "cvParam")
      {
        std::string accession = attributeAsString_(attributes, s_accession);
        std::string value;
        optionalAttributeAsString_(value, attributes, s_value);
        cvParam_(accession, value);
      }
      else if (tag == "supDataDesc")
      {
        std::string comment;
        if (optionalAttributeAsString_(comment, attributes, s_comment))
        {
          meta_id_descs_.back().second.setMetaValue("comment", comment);
        }
      }
      else if (tag == "userParam")
      {
        std::string name = attributeAsString_(attributes, s_name);
        std::string value;
        optionalAttributeAsString_(value, attributes, s_value);

        if (parent_tag == "spectrumInstrument")
        {
          spec_.getInstrumentSettings().setMetaValue(name, value);
        }
        else if (parent_tag == "acquisition")
        {
          spec_.getAcquisitionInfo().back().setMetaValue(name, value);
        }
        else if (parent_tag == "ionSelection")
        {
          spec_.getPrecursors().back().setMetaValue(name, value);
        }
        else if (parent_tag == "activation")
        {
          spec_.getPrecursors().back().setMetaValue(name, value);
        }
        else if (parent_tag == "supDataDesc")
        {
          meta_id_descs_.back().second.setMetaValue(name, value);
        }
        else if (parent_tag == "detector")
        {
          exp_->getInstrument().getIonDetectors().back().setMetaValue(name, value);
        }
        else if (parent_tag == "source")
        {
          exp_->getInstrument().getIonSources().back().setMetaValue(name, value);
        }
        else if (parent_tag == "sampleDescription")
        {
          exp_->getSample().setMetaValue(name, value);
        }
        else if (parent_tag == "analyzer")
        {
          exp_->getInstrument().getMassAnalyzers().back().setMetaValue(name, value);
        }
        else if (parent_tag == "additional")
        {
          exp_->getInstrument().setMetaValue(name, value);
        }
        else if (parent_tag == "processingMethod")
        {
          data_processing_->setMetaValue(name, value);
        }
        else
        {
          warning(LOAD, "Invalid userParam: name=\"" + name + ", value=\"" + value + "\"");
        }
      }
      else if (tag == "supDataArrayBinary")
      {

        //create FloatDataArray
        MapType::SpectrumType::FloatDataArray mda;
        //Assign the right MetaInfoDescription ("supDesc" tag)
        std::string id = attributeAsString_(attributes, s_id);
        for (Size i = 0; i < meta_id_descs_.size(); ++i)
        {
          if (meta_id_descs_[i].first == id)
          {
            mda.MetaInfoDescription::operator=(meta_id_descs_[i].second);
            break;
          }
        }
        //append FloatDataArray
        spec_.getFloatDataArrays().push_back(mda);
      }
      else if (tag == "spectrum")
      {
        spec_ = SpectrumType();
        spec_.setNativeID(std::string("spectrum=") + attributeAsString_(attributes, s_id));
        spec_.getDataProcessing().push_back(data_processing_);
      }
      else if (tag == "spectrumList")
      {
        if (options_.getMetadataOnly())
          throw EndParsingSoftly(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION);
        //std::cout << Date::now() << " Reserving space for spectra" << std::endl;
        UInt count = attributeAsInt_(attributes, s_count);
        exp_->reserve(count);
        logger_.startProgress(0, count, "loading mzData file");
        //std::cout << Date::now() << " done" << std::endl;
      }
      else if (tag == "mzData")
      {
        //handle file id
        exp_->setIdentifier(attributeAsString_(attributes, s_accessionnumber));
      }
      else if (tag == "acqSpecification")
      {
        std::string tmp_type = attributeAsString_(attributes, s_spectrumtype);
        if (tmp_type == "discrete")
        {
          spec_.setType(SpectrumSettings::SpectrumType::CENTROID);
        }
        else if (tmp_type == "continuous")
        {
          spec_.setType(SpectrumSettings::SpectrumType::PROFILE);
        }
        else
        {
          spec_.setType(SpectrumSettings::SpectrumType::UNKNOWN);
          warning(LOAD,std::string("Invalid spectrum type '") + tmp_type + "'.");
        }

        spec_.getAcquisitionInfo().setMethodOfCombination(attributeAsString_(attributes, s_methodofcombination));
      }
      else if (tag == "acquisition")
      {
        spec_.getAcquisitionInfo().insert(spec_.getAcquisitionInfo().end(), Acquisition());
        spec_.getAcquisitionInfo().back().setIdentifier(attributeAsString_(attributes, s_acqnumber));
      }
      else if (tag == "spectrumInstrument" || tag == "acqInstrument")
      {
        spec_.setMSLevel(attributeAsInt_(attributes, s_mslevel));
        ScanWindow window;
        optionalAttributeAsDouble_(window.begin, attributes, s_mzrangestart);
        optionalAttributeAsDouble_(window.end, attributes, s_mzrangestop);
        if (window.begin != 0.0 || window.end != 0.0)
        {
          spec_.getInstrumentSettings().getScanWindows().push_back(window);
        }

        if (options_.hasMSLevels() && !options_.containsMSLevel(spec_.getMSLevel()))
        {
          skip_spectrum_ = true;
        }
      }
      else if (tag == "supDesc")
      {
        meta_id_descs_.emplace_back(attributeAsString_(attributes, s_supdataarrayref), MetaInfoDescription());
      }
      else if (tag == "data")
      {
        // store precision for later
        precisions_.push_back(attributeAsString_(attributes, s_precision));
        endians_.push_back(attributeAsString_(attributes, s_endian));

        //reserve enough space in spectrum
        if (parent_tag == "mzArrayBinary")
        {
          peak_count_ = attributeAsInt_(attributes, s_length);
        }
      }
      else if (tag == "mzArrayBinary")
      {
        data_to_decode_.resize(data_to_decode_.size() + 1);
      }
      else if (tag == "intenArrayBinary")
      {
        data_to_decode_.resize(data_to_decode_.size() + 1);
      }
      else if (tag == "arrayName" && parent_tag == "supDataArrayBinary")
      {
        // Note: name is set in closing tag as it is CDATA
        data_to_decode_.resize(data_to_decode_.size() + 1);
      }
      //std::cout << "end startelement" << std::endl;
    }

    void MzDataHandler::onEndElement(const char16_t* qname)
    {
      static UInt scan_count = 0;

      static const char16_t* s_spectrum = u"spectrum";
      static const char16_t* s_mzdata = u"mzData";

      flushCharacters_();
      open_tags_.pop_back();
      //std::cout << "End: '" << sm_.convert(qname) << "'" << std::endl;

      if (equal_(qname, s_spectrum))
      {
        if (!skip_spectrum_)
        {
          fillData_();
          exp_->addSpectrum(spec_);
        }
        skip_spectrum_ = false;
        logger_.setProgress(++scan_count);
        decoded_list_.clear();
        decoded_double_list_.clear();
        data_to_decode_.clear();
        precisions_.clear();
        endians_.clear();
        meta_id_descs_.clear();
      }
      else if (equal_(qname, s_mzdata))
      {
        logger_.endProgress();
        scan_count = 0;
      }
    }

    void MzDataHandler::fillData_()
    {
      std::vector<float> decoded;
      std::vector<double> decoded_double;

      // Every <data> element pushes one entry onto precisions_/endians_ (in
      // onStartElement), but data_to_decode_ only gets a new slot for a
      // recognized array container (mzArrayBinary, intenArrayBinary, or a
      // supDataArrayBinary's arrayName). A <data> outside any of those desyncs
      // the two, and the loop below indexes precisions_[i] by data_to_decode_'s
      // index -- keep the spectrum without peaks instead of reading the wrong
      // (or, further down, an out-of-range) precision entry.
      if (precisions_.size() != data_to_decode_.size())
      {
        error(LOAD, "Number of binary <data> elements does not match the number of array containers (mzArrayBinary/intenArrayBinary/supDataArrayBinary) -- spectrum kept without peaks.");
        return;
      }

      // data_to_decode is an encoded spectrum, represented as
      // vector of base64-encoded strings:
      // Each string represents one property (e.g. mzData) and decodes
      // to a vector of property values - one value for every peak in the spectrum.
      for (Size i = 0; i < data_to_decode_.size(); ++i)
      {
        //remove whitespaces from binary data
        //this should not be necessary, but line breaks inside the base64 data are unfortunately no exception
        StringUtils::removeWhitespaces(data_to_decode_[i]);

        if (precisions_[i] == "64")         // precision 64 Bit
        {
          if (endians_[i] == "big")
          {
            //std::cout << "nr. " << i << ": decoding as high-precision big endian" << std::endl;
            Base64::decode(data_to_decode_[i], Base64::BYTEORDER_BIGENDIAN, decoded_double);
          }
          else
          {
            //std::cout << "nr. " << i << ": decoding as high-precision little endian" << std::endl;
            Base64::decode(data_to_decode_[i], Base64::BYTEORDER_LITTLEENDIAN, decoded_double);
          }
          // push_back the decoded double data - and an empty one into
          // the single-precision vector, so that we don't mess up the index
          //std::cout << "list size: " << decoded_double.size() << std::endl;
          decoded_double_list_.push_back(decoded_double);
          decoded_list_.emplace_back();
        }
        else                                                // precision 32 Bit
        {
          if (endians_[i] == "big")
          {
            //std::cout << "nr. " << i << ": decoding as low-precision big endian" << std::endl;
            Base64::decode(data_to_decode_[i], Base64::BYTEORDER_BIGENDIAN, decoded);
          }
          else
          {
            //std::cout << "nr. " << i << ": decoding as low-precision little endian" << std::endl;
            Base64::decode(data_to_decode_[i], Base64::BYTEORDER_LITTLEENDIAN, decoded);
          }
          //std::cout << "list size: " << decoded.size() << std::endl;
          decoded_list_.push_back(decoded);
          decoded_double_list_.emplace_back();
        }
      }

      // this works only if MapType::PeakType is a Peak1D or derived from it
      {
        // A spectrum needs both an m/z and an intensity array; with only one (or
        // zero) present, precisions_[0]/[1] below would read out of bounds. This
        // check must run before those reads, not after them.
        if (data_to_decode_.size() < 2)
        {
          if (data_to_decode_.size() == 1)
          {
            warning(LOAD, "Spectrum has only one binary data array (expected both m/z and intensity) -- kept without peaks.");
          }
          return;
        }

        //store what precision is used for intensity and m/z
        // Match the decode loop above exactly (precisions_[i] == "64" decodes as
        // double, anything else as float): testing "== 32" here instead of
        // "!= 64" disagreed with it for any nonstandard precision string, so a
        // spectrum with such a value read an empty double vector (the decode
        // loop filled the float one instead).
        bool mz_precision_64 = (precisions_[0] == "64");
        bool int_precision_64 = (precisions_[1] == "64");

        const size_t peak_count_mz = mz_precision_64 ? decoded_double_list_[0].size() : decoded_list_[0].size();
        const size_t peak_count_int = int_precision_64 ? decoded_double_list_[1].size() : decoded_list_[1].size();
        if (peak_count_mz != peak_count_int)
        {
          error(LOAD,std::string("Length of data array for m/z differs from length of intensity data: ") + peak_count_mz + " vs. " + peak_count_int + " . The first array starts with: '" +
                        data_to_decode_[0].substr(0, 10) + " ...'");
        }
        // Clamp to the shorter of the two -- using only peak_count_mz let the
        // peak loop below read decoded_*_list_[1] (intensity) past its actual
        // length whenever the intensity array was the shorter one.
        const size_t peak_count_safe = std::min(peak_count_mz, peak_count_int);
        if (peak_count_ != peak_count_safe)
        {
          warning(LOAD,std::string("Length of data arrays (m/z and int) differs from value in attribute 'length': ") + peak_count_safe + " vs. " + peak_count_ + ".");
          peak_count_ = peak_count_safe;
        }

        // reserve space for spectrum
        spec_.reserve(peak_count_);

        // reserve space for meta data arrays (peak count)
        for (Size i = 0; i < spec_.getFloatDataArrays().size(); ++i)
        {
          spec_.getFloatDataArrays()[i].reserve(peak_count_);
        }

        // push_back the peaks into the container
        for (Size n = 0; n < peak_count_; ++n)
        {
          double mz = mz_precision_64 ? decoded_double_list_[0][n] : decoded_list_[0][n];
          double intensity = int_precision_64 ? decoded_double_list_[1][n] : decoded_list_[1][n];
          if ((!options_.hasMZRange() || options_.getMZRange().encloses(DPosition<1>(mz)))
             && (!options_.hasIntensityRange() || options_.getIntensityRange().encloses(DPosition<1>(intensity))))
          {
            PeakType tmp;
            tmp.setIntensity(intensity);
            tmp.setMZ(mz);
            spec_.push_back(tmp);
            //load data from meta data arrays
            for (Size i = 0; i < spec_.getFloatDataArrays().size(); ++i)
            {
              // A FloatDataArray is created at the supDataArrayBinary start tag, but
              // only gets a data_to_decode_/precisions_ slot at its arrayName child
              // (and only if the array's own <data> is well-formed). A slot missing
              // entirely, or shorter than peak_count_ (e.g. OpenMS's own writer can
              // emit a FloatDataArray whose length differs from the spectrum), must
              // stop contributing to this array rather than index past its decoded
              // vector -- the array then simply ends up shorter than the spectrum.
              Size slot = 2 + i;
              if (slot >= precisions_.size())
              {
                continue;
              }
              bool array_precision_64 = (precisions_[slot] == "64");
              const size_t array_size = array_precision_64 ? decoded_double_list_[slot].size() : decoded_list_[slot].size();
              if (n >= array_size)
              {
                continue;
              }
              spec_.getFloatDataArrays()[i].push_back(array_precision_64 ? decoded_double_list_[slot][n] : decoded_list_[slot][n]);
            }
          }
        }
      }
    }

    void MzDataHandler::writeTo(std::ostream & os)
    {
      logger_.startProgress(0, cexp_->size(), "storing mzData file");

      os << "<?xml version=\"1.0\" encoding=\"ISO-8859-1\"?>\n"
         << R"(<mzData version="1.05" accessionNumber=")" << writeXMLEscapeASCII(cexp_->getIdentifier()) << "\" xmlns:xsi=\"http://www.w3.org/2001/XMLSchema-instance\" xsi:noNamespaceSchemaLocation=\"http://psidev.sourceforge.net/ms/xml/mzdata/mzdata.xsd\">\n";

      //---------------------------------------------------------------------------------------------------
      //DESCRIPTION
      const Sample & sm = cexp_->getSample();
      os << "\t<description>\n"
         << "\t\t<admin>\n"
         << "\t\t\t<sampleName>"
         << writeXMLTextASCII_(sm.getName())
         << "</sampleName>\n";

      if (! sm.getNumber().empty() || sm.getState() != Sample::SampleState::SAMPLENULL || sm.getMass() || sm.getVolume() || sm.getConcentration() || ! sm.isMetaEmpty())
      {
        os << "\t\t\t<sampleDescription>\n";
        writeCVS_(os, sm.getNumber(), "1000001", "SampleNumber");
        writeCVS_(os, static_cast<UInt>(sm.getState()), 0, "1000003", "SampleState");
        writeCVS_(os, sm.getMass(), "1000004", "SampleMass");
        writeCVS_(os, sm.getVolume(), "1000005", "SampleVolume");
        writeCVS_(os, sm.getConcentration(), "1000006", "SampleConcentration");
        writeUserParam_(os, cexp_->getSample());
        os << "\t\t\t</sampleDescription>\n";
      }

      if (!cexp_->getSourceFiles().empty())
      {
        os << "\t\t\t<sourceFile>\n"
           << "\t\t\t\t<nameOfFile>" << writeXMLTextASCII_(cexp_->getSourceFiles()[0].getNameOfFile()) << "</nameOfFile>\n"
           << "\t\t\t\t<pathToFile>" << writeXMLTextASCII_(cexp_->getSourceFiles()[0].getPathToFile()) << "</pathToFile>\n";
        if (!cexp_->getSourceFiles()[0].getFileType().empty())
          os << "\t\t\t\t<fileType>" << writeXMLTextASCII_(cexp_->getSourceFiles()[0].getFileType()) << "</fileType>\n";
        os << "\t\t\t</sourceFile>\n";
      }
      if (cexp_->getSourceFiles().size() > 1)
      {
        warning(STORE, "The MzData format can store only one source file. Only the first one is stored!");
      }

      for (Size i = 0; i < cexp_->getContacts().size(); ++i)
      {
        os << "\t\t\t<contact>\n"
           << "\t\t\t\t<name>" << writeXMLTextASCII_(cexp_->getContacts()[i].getFirstName()) << " " << writeXMLTextASCII_(cexp_->getContacts()[i].getLastName()) << "</name>\n"
           << "\t\t\t\t<institution>" << writeXMLTextASCII_(cexp_->getContacts()[i].getInstitution()) << "</institution>\n";
        if (!cexp_->getContacts()[i].getContactInfo().empty())
          os << "\t\t\t\t<contactInfo>" << writeXMLTextASCII_(cexp_->getContacts()[i].getContactInfo()) << "</contactInfo>\n";
        os << "\t\t\t</contact>\n";
      }
      //no contacts given => add empty entry as there must be a contact entry
      if (cexp_->getContacts().empty())
      {
        os << "\t\t\t<contact>\n"
           << "\t\t\t\t<name></name>\n"
           << "\t\t\t\t<institution></institution>\n";
        os << "\t\t\t</contact>\n";
      }

      os << "\t\t</admin>\n";
      const Instrument & inst = cexp_->getInstrument();
      os << "\t\t<instrument>\n"
         << "\t\t\t<instrumentName>" << writeXMLTextASCII_(inst.getName()) << "</instrumentName>\n"
         << "\t\t\t<source>\n";
      if (!inst.getIonSources().empty())
      {
        writeCVS_(os, static_cast<UInt>(inst.getIonSources()[0].getInletType()), 11, "1000007", "InletType");
        writeCVS_(os, static_cast<UInt>(inst.getIonSources()[0].getIonizationMethod()), 10, "1000008", "IonizationType");
        writeCVS_(os, static_cast<UInt>(inst.getIonSources()[0].getPolarity()), 1, "1000009", "IonizationMode");
        writeUserParam_(os, inst.getIonSources()[0]);
      }
      if (inst.getIonSources().size() > 1)
      {
        warning(STORE, "The MzData format can store only one ion source. Only the first one is stored!");
      }
      os << "\t\t\t</source>\n";

      //no analyzer given => add empty entry as there must be one entry
      if (inst.getMassAnalyzers().empty())
      {
        os << "\t\t\t<analyzerList count=\"1\">\n"
           << "\t\t\t\t<analyzer>\n"
           << "\t\t\t\t</analyzer>\n";
      }
      else
      {
        os << "\t\t\t<analyzerList count=\"" << inst.getMassAnalyzers().size() << "\">\n";
        for (Size i = 0; i < inst.getMassAnalyzers().size(); ++i)
        {
          os << "\t\t\t\t<analyzer>\n";
          const MassAnalyzer & ana = inst.getMassAnalyzers()[i];
          writeCVS_(os, static_cast<UInt>(ana.getType()), 14, "1000010", "AnalyzerType", 5);
          writeCVS_(os, ana.getResolution(), "1000011", "MassResolution", 5);
          writeCVS_(os, static_cast<UInt>(ana.getResolutionMethod()), 2, "1000012", "ResolutionMethod", 5);
          writeCVS_(os, static_cast<UInt>(ana.getResolutionType()), 3, "1000013", "ResolutionType", 5);
          writeCVS_(os, ana.getAccuracy(), "1000014", "Accuracy", 5);
          writeCVS_(os, ana.getScanRate(), "1000015", "ScanRate", 5);
          writeCVS_(os, ana.getScanTime(), "1000016", "ScanTime", 5);
          writeCVS_(os, static_cast<UInt>(ana.getScanDirection()), 5, "1000018", "ScanDirection", 5);
          writeCVS_(os, static_cast<UInt>(ana.getScanLaw()), 6, "1000019", "ScanLaw", 5);
          writeCVS_(os, static_cast<UInt>(ana.getReflectronState()), 8, "1000021", "ReflectronState", 5);
          writeCVS_(os, ana.getTOFTotalPathLength(), "1000022", "TOFTotalPathLength", 5);
          writeCVS_(os, ana.getIsolationWidth(), "1000023", "IsolationWidth", 5);
          writeCVS_(os, ana.getFinalMSExponent(), "1000024", "FinalMSExponent", 5);
          writeCVS_(os, ana.getMagneticFieldStrength(), "1000025", "MagneticFieldStrength", 5);
          writeUserParam_(os, ana, 5);
          os << "\t\t\t\t</analyzer>\n";
        }
      }
      os << "\t\t\t</analyzerList>\n";

      os << "\t\t\t<detector>\n";
      if (!inst.getIonDetectors().empty())
      {
        writeCVS_(os, static_cast<UInt>(inst.getIonDetectors()[0].getType()), 13, "1000026", "DetectorType");
        writeCVS_(os, static_cast<UInt>(inst.getIonDetectors()[0].getAcquisitionMode()), 9, "1000027", "DetectorAcquisitionMode");
        writeCVS_(os, inst.getIonDetectors()[0].getResolution(), "1000028", "DetectorResolution");
        writeCVS_(os, inst.getIonDetectors()[0].getADCSamplingFrequency(), "1000029", "SamplingFrequency");
        writeUserParam_(os, inst.getIonDetectors()[0]);
      }
      if (inst.getIonDetectors().size() > 1)
      {
        warning(STORE, "The MzData format can store only one ion detector. Only the first one is stored!");
      }
      os << "\t\t\t</detector>\n";
      if (!inst.getVendor().empty() || !inst.getModel().empty() || !inst.getCustomizations().empty())
      {
        os << "\t\t\t<additional>\n";
        writeCVS_(os, inst.getVendor(), "1000030", "Vendor");
        writeCVS_(os, inst.getModel(), "1000031", "Model");
        writeCVS_(os, inst.getCustomizations(), "1000032", "Customization");
        writeUserParam_(os, inst);
        os << "\t\t\t</additional>\n";
      }
      os << "\t\t</instrument>\n";

      //the data processing information of the first spectrum is used for the whole file
      if (cexp_->empty() || (*cexp_)[0].getDataProcessing().empty())
      {
        os << "\t\t<dataProcessing>\n"
           << "\t\t\t<software>\n"
           << "\t\t\t\t<name></name>\n"
           << "\t\t\t\t<version></version>\n"
           << "\t\t\t</software>\n"
           << "\t\t</dataProcessing>\n";
      }
      else
      {
        const DataProcessing & data_processing = * (*cexp_)[0].getDataProcessing()[0].get();
        os << "\t\t<dataProcessing>\n"
           << "\t\t\t<software";
        if (data_processing.getCompletionTime() != DateTime())
        {
          { std::string ct = data_processing.getCompletionTime().get(); StringUtils::substitute(ct, ' ', 'T'); os << " completionTime=\"" << ct << "\""; }
        }
        os << ">\n"
           << "\t\t\t\t<name>" << writeXMLTextASCII_(data_processing.getSoftware().getName()) << "</name>\n"
           << "\t\t\t\t<version>" << writeXMLTextASCII_(data_processing.getSoftware().getVersion()) << "</version>\n";
        os << "\t\t\t</software>\n"
           << "\t\t\t<processingMethod>\n";
        if (data_processing.getProcessingActions().count(DataProcessing::DEISOTOPING) == 1)
        {
          os << "\t\t\t\t<cvParam cvLabel=\"psi\" name=\"Deisotoping\" accession=\"PSI:1000033\" />\n";
        }
        if (data_processing.getProcessingActions().count(DataProcessing::CHARGE_DECONVOLUTION) == 1)
        {
          os << "\t\t\t\t<cvParam cvLabel=\"psi\" name=\"ChargeDeconvolution\" accession=\"PSI:1000034\" />\n";
        }
        if (data_processing.getProcessingActions().count(DataProcessing::PEAK_PICKING) == 1)
        {
          os << "\t\t\t\t<cvParam cvLabel=\"psi\" name=\"Centroid Mass Spectrum\" accession=\"PSI:1000127\"/>\n";
        }
        writeUserParam_(os, data_processing);
        os << "\t\t\t</processingMethod>\n"
           << "\t\t</dataProcessing>\n";
      }
      os << "\t</description>\n";

      //---------------------------------------------------------------------------------------------------
      //ACTUAL DATA
      if (!cexp_->empty())
      {
        //check if the nativeID of all spectra are numbers or numbers prefixed with 'spectrum='
        //If not we need to renumber all spectra.
        bool all_numbers = true;
        bool all_empty = true;
        bool all_prefixed_numbers = true;
        for (Size s = 0; s < cexp_->size(); s++)
        {
          std::string native_id = (*cexp_)[s].getNativeID();
          if (!StringUtils::hasPrefix(native_id, "spectrum="))
          {
            all_prefixed_numbers = false;
          }
          else
          {
            native_id = StringUtils::substr(native_id, 9);
          }
          try
          {
            StringUtils::toInt32(native_id);
          }
          catch (Exception::ConversionError &)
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
          warning(STORE, "Not all spectrum native IDs are numbers or correctly prefixed with 'spectrum='. The spectra are renumbered and the native IDs are lost!");
        }
        //Map to store the last spectrum ID for each MS level (needed to find precursor spectra)
        std::map<Int, Size> level_id;

        os << "\t<spectrumList count=\"" << cexp_->size() << "\">\n";
        for (Size s = 0; s < cexp_->size(); ++s)
        {
          logger_.setProgress(s);
          const SpectrumType & spec = (*cexp_)[s];

          Size spectrum_id = s + 1;
          if (all_prefixed_numbers)
          {
            spectrum_id = StringUtils::toInt32(StringUtils::substr(spec.getNativeID(), 9));
          }
          else if (all_numbers)
          {
            spectrum_id = StringUtils::toInt32(spec.getNativeID());
          }
          os << "\t\t<spectrum id=\"" << spectrum_id << "\">\n"
             << "\t\t\t<spectrumDesc>\n"
             << "\t\t\t\t<spectrumSettings>\n";

          if (!spec.getAcquisitionInfo().empty())
          {
            os << "\t\t\t\t\t<acqSpecification spectrumType=\"";
            if (spec.getType() == SpectrumSettings::SpectrumType::CENTROID)
            {
              os << "discrete";
            }
            else if (spec.getType() == SpectrumSettings::SpectrumType::PROFILE)
            {
              os << "continuous";
            }
            else
            {
              warning(STORE, "Spectrum type is unknown, assuming 'discrete'");
              os << "discrete";
            }

            os << "\" methodOfCombination=\"" << writeXMLEscapeASCII(spec.getAcquisitionInfo().getMethodOfCombination()) << "\""
               << " count=\"" << spec.getAcquisitionInfo().size() << "\">\n";
            for (Size i = 0; i < spec.getAcquisitionInfo().size(); ++i)
            {
              const Acquisition & ac = spec.getAcquisitionInfo()[i];
              Int acq_number = 0;
              try
              {
                if (!ac.getIdentifier().empty())
                {
                  acq_number =  StringUtils::toInt32(ac.getIdentifier());
                }
              }
              catch (...)
              {
                warning(STORE,std::string("Could not convert acquisition identifier '") + ac.getIdentifier() + "' to an integer. Using '0' instead!");
                acq_number = 0;
              }
              os << "\t\t\t\t\t\t<acquisition acqNumber=\"" << acq_number << "\">\n";
              writeUserParam_(os, ac, 7);
              os << "\t\t\t\t\t\t</acquisition>\n";
            }
            os << "\t\t\t\t\t</acqSpecification>\n";
          }

          const InstrumentSettings & iset = spec.getInstrumentSettings();
          os << "\t\t\t\t\t<spectrumInstrument msLevel=\"" << spec.getMSLevel() << "\"";
          level_id[spec.getMSLevel()] = spectrum_id;

          if (!iset.getScanWindows().empty())
          {
            os << " mzRangeStart=\"" << iset.getScanWindows()[0].begin << "\" mzRangeStop=\"" << iset.getScanWindows()[0].end << "\"";
          }
          if (iset.getScanWindows().size() > 1)
          {
            warning(STORE, "The MzData format can store only one scan window for each scan. Only the first one is stored!");
          }
          os << ">\n";

          //scan mode
          switch (iset.getScanMode())
          {
          case InstrumentSettings::ScanMode::UNKNOWN:
            //do nothing here
            break;

          case InstrumentSettings::ScanMode::MASSSPECTRUM:
          case InstrumentSettings::ScanMode::MS1SPECTRUM:
          case InstrumentSettings::ScanMode::MSNSPECTRUM:
            if (iset.getZoomScan())
            {
              os << "\t\t\t\t\t\t<cvParam cvLabel=\"psi\" accession=\"PSI:1000036\" name=\"ScanMode\" value=\"Zoom\"/>\n";
            }
            else
            {
              os << "\t\t\t\t\t\t<cvParam cvLabel=\"psi\" accession=\"PSI:1000036\" name=\"ScanMode\" value=\"MassScan\"/>\n";
            }
            break;

          case InstrumentSettings::ScanMode::SIM:
            os << "\t\t\t\t\t\t<cvParam cvLabel=\"psi\" accession=\"PSI:1000036\" name=\"ScanMode\" value=\"SelectedIonDetection\"/>\n";
            break;

          case InstrumentSettings::ScanMode::SRM:
            os << "\t\t\t\t\t\t<cvParam cvLabel=\"psi\" accession=\"PSI:1000036\" name=\"ScanMode\" value=\"SelectedReactionMonitoring\"/>\n";
            break;

          case InstrumentSettings::ScanMode::CRM:
            os << "\t\t\t\t\t\t<cvParam cvLabel=\"psi\" accession=\"PSI:1000036\" name=\"ScanMode\" value=\"ConsecutiveReactionMonitoring\"/>\n";
            break;

          case InstrumentSettings::ScanMode::CNG:
            os << "\t\t\t\t\t\t<cvParam cvLabel=\"psi\" accession=\"PSI:1000036\" name=\"ScanMode\" value=\"ConstantNeutralGainScan\"/>\n";
            break;

          case InstrumentSettings::ScanMode::CNL:
            os << "\t\t\t\t\t\t<cvParam cvLabel=\"psi\" accession=\"PSI:1000036\" name=\"ScanMode\" value=\"ConstantNeutralLossScan\"/>\n";
            break;

          case InstrumentSettings::ScanMode::PRECURSOR:
            os << "\t\t\t\t\t\t<cvParam cvLabel=\"psi\" accession=\"PSI:1000036\" name=\"ScanMode\" value=\"PrecursorIonScan\"/>\n";
            break;

          case InstrumentSettings::ScanMode::ABSORPTION:
            os << "\t\t\t\t\t\t<cvParam cvLabel=\"psi\" accession=\"PSI:1000036\" name=\"ScanMode\" value=\"PhotodiodeArrayDetector\"/>\n";
            break;

          case InstrumentSettings::ScanMode::EMC:
            os << "\t\t\t\t\t\t<cvParam cvLabel=\"psi\" accession=\"PSI:1000036\" name=\"ScanMode\" value=\"EnhancedMultiplyChargedScan\"/>\n";
            break;

          case InstrumentSettings::ScanMode::TDF:
            os << "\t\t\t\t\t\t<cvParam cvLabel=\"psi\" accession=\"PSI:1000036\" name=\"ScanMode\" value=\"TimeDelayedFragmentationScan\"/>\n";
            break;

          default:
            os << "\t\t\t\t\t\t<cvParam cvLabel=\"psi\" accession=\"PSI:1000036\" name=\"ScanMode\" value=\"MassScan\"/>\n";
            warning(STORE,std::string("Scan mode '") + InstrumentSettings::NamesOfScanMode[static_cast<size_t>(iset.getScanMode())] + "' not supported by mzData. Using 'MassScan' scan mode!");
          }

          //scan polarity
          if (spec.getInstrumentSettings().getPolarity() == IonSource::Polarity::POSITIVE)
          {
            os << std::string(6, '\t') << "<cvParam cvLabel=\"psi\" accession=\"PSI:1000037\" name=\"Polarity\" value=\"Positive\"/>\n";
          }
          else if (spec.getInstrumentSettings().getPolarity() == IonSource::Polarity::NEGATIVE)
          {
            os << std::string(6, '\t') << "<cvParam cvLabel=\"psi\" accession=\"PSI:1000037\" name=\"Polarity\" value=\"Negative\"/>\n";
          }

          //Retention time already in TimeInSeconds
          writeCVS_(os, spec.getRT(), "1000039", "TimeInSeconds", 6);
          writeUserParam_(os, spec.getInstrumentSettings(), 6);
          os << "\t\t\t\t\t</spectrumInstrument>\n\t\t\t\t</spectrumSettings>\n";

          if (!spec.getPrecursors().empty())
          {
            Int precursor_ms_level = spec.getMSLevel() - 1;
            SignedSize precursor_id = -1;
            if (level_id.contains(precursor_ms_level))
            {
              precursor_id = level_id[precursor_ms_level];
            }
            os << "\t\t\t\t<precursorList count=\"" << spec.getPrecursors().size() << "\">\n";
            for (Size i = 0; i < spec.getPrecursors().size(); ++i)
            {
              const Precursor & precursor = spec.getPrecursors()[i];
              os << "\t\t\t\t\t<precursor msLevel=\"" << precursor_ms_level << "\" spectrumRef=\"" << precursor_id << "\">\n";
              os << "\t\t\t\t\t\t<ionSelection>\n";
              if (precursor != Precursor())
              {
                writeCVS_(os, precursor.getMZ(), "1000040", "MassToChargeRatio", 7);
                writeCVS_(os, precursor.getCharge(), "1000041", "ChargeState", 7);
                writeCVS_(os, precursor.getIntensity(), "1000042", "Intensity", 7);
                os << "\t\t\t\t\t\t\t<cvParam cvLabel=\"psi\" accession=\"PSI:1000043\" name=\"IntensityUnit\" value=\"NumberOfCounts\"/>\n";
                writeUserParam_(os, precursor, 7);
              }
              os << "\t\t\t\t\t\t</ionSelection>\n";
              os << "\t\t\t\t\t\t<activation>\n";
              if (precursor != Precursor())
              {
                if (!precursor.getActivationMethods().empty())
                {
                  writeCVS_(os, static_cast<UInt>(*(precursor.getActivationMethods().begin())), 18, "1000044", "ActivationMethod", 7);
                }
                writeCVS_(os, precursor.getActivationEnergy(), "1000045", "CollisionEnergy", 7);
                os << "\t\t\t\t\t\t\t<cvParam cvLabel=\"psi\" accession=\"PSI:1000046\" name=\"EnergyUnit\" value=\"eV\"/>\n";
              }
              os << "\t\t\t\t\t\t</activation>\n";
              os << "\t\t\t\t\t</precursor>\n";
            }
            os << "\t\t\t\t</precursorList>\n";
          }
          os << "\t\t\t</spectrumDesc>\n";

          // write the supplementary data?
          if (options_.getWriteSupplementalData())
          {
            //write meta data array descriptions
            for (Size i = 0; i < spec.getFloatDataArrays().size(); ++i)
            {
              const MetaInfoDescription & desc = spec.getFloatDataArrays()[i];
              os << "\t\t\t<supDesc supDataArrayRef=\"" << (i + 1) << "\">\n";
              if (!desc.isMetaEmpty())
              {
                os << "\t\t\t\t<supDataDesc>\n";
                writeUserParam_(os, desc, 5);
                os << "\t\t\t\t</supDataDesc>\n";
              }
              os << "\t\t\t</supDesc>\n";
            }
          }

          //write m/z and intensity arrays
          data_to_encode_.clear();
          for (Size i = 0; i < spec.size(); i++)
          {
            data_to_encode_.push_back(spec[i].getPosition()[0]);
          }

          writeBinary_(os, spec.size(), "mzArrayBinary");

          // intensity
          data_to_encode_.clear();
          for (Size i = 0; i < spec.size(); i++)
          {
            data_to_encode_.push_back(spec[i].getIntensity());
          }

          writeBinary_(os, spec.size(), "intenArrayBinary");

          // write the supplementary data?
          if (options_.getWriteSupplementalData())
          {
            //write supplemental data arrays
            for (Size i = 0; i < spec.getFloatDataArrays().size(); ++i)
            {
              const MapType::SpectrumType::FloatDataArray & mda = spec.getFloatDataArrays()[i];
              //check if spectrum and meta data array have the same length
              if (mda.size() != spec.size())
              {
                error(LOAD,std::string("Length of meta data array (index:'") + i + "' name:'" + mda.getName() + "') differs from spectrum length. meta data array: " + mda.size() + " / spectrum: " + spec.size() + " .");
              }
              //encode meta data array
              data_to_encode_.clear();
              for (Size j = 0; j < mda.size(); j++)
              {
                data_to_encode_.push_back(mda[j]);
              }
              //write meta data array
              writeBinary_(os, mda.size(), "supDataArrayBinary", mda.getName(), i + 1);
            }
          }

          os << "\t\t</spectrum>\n";
        }
      }
      else
      {
        os << "\t<spectrumList count=\"1\">\n";
        os << "\t\t<spectrum id=\"1\">\n";
        os << "\t\t\t<spectrumDesc>\n";
        os << "\t\t\t\t<spectrumSettings>\n";
        os << "\t\t\t\t\t<spectrumInstrument msLevel=\"1\"/>\n";
        os << "\t\t\t\t</spectrumSettings>\n";
        os << "\t\t\t</spectrumDesc>\n";
        os << "\t\t\t<mzArrayBinary>\n";
        os << "\t\t\t\t<data length=\"0\" endian=\"little\" precision=\"32\"></data>\n";
        os << "\t\t\t</mzArrayBinary>\n";
        os << "\t\t\t<intenArrayBinary>\n";
        os << "\t\t\t\t<data length=\"0\" endian=\"little\" precision=\"32\"></data>\n";
        os << "\t\t\t</intenArrayBinary>\n";
        os << "\t\t</spectrum>\n";
      }
      os << "\t</spectrumList>\n</mzData>\n";

      logger_.endProgress();
    }

    void MzDataHandler::cvParam_(const std::string & accession, const std::string & value)
    {
      std::string error;

      //determine the parent tag
      std::string parent_tag;
      if (open_tags_.size() > 1)
      {
        parent_tag = *(open_tags_.end() - 2);
      }
      if (parent_tag == "spectrumInstrument")
      {
        if (accession == "PSI:1000036")       //Scan Mode
        {
          if (value == "Zoom")
          {
            spec_.getInstrumentSettings().setZoomScan(true);
            spec_.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::MASSSPECTRUM);
          }
          else if (value == "MassScan")
          {
            spec_.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::MASSSPECTRUM);
          }
          else if (value == "SelectedIonDetection")
          {
            spec_.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::SIM);
          }
          else if (value == "SelectedReactionMonitoring")
          {
            spec_.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::SRM);
          }
          else if (value == "ConsecutiveReactionMonitoring")
          {
            spec_.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::CRM);
          }
          else if (value == "ConstantNeutralGainScan")
          {
            spec_.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::CNG);
          }
          else if (value == "ConstantNeutralLossScan")
          {
            spec_.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::CNL);
          }
          else if (value == "ProductIonScan")
          {
            spec_.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::MSNSPECTRUM);
            spec_.setMSLevel(2);
          }
          else if (value == "PrecursorIonScan")
          {
            spec_.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::PRECURSOR);
          }
          else if (value == "EnhancedResolutionScan")
          {
            spec_.getInstrumentSettings().setZoomScan(true);
            spec_.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::MASSSPECTRUM);
          }
          else if (value == "PhotodiodeArrayDetector")
          {
            spec_.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::ABSORPTION);
          }
          else if (value == "EnhancedMultiplyChargedScan")
          {
            spec_.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::EMC);
          }
          else if (value == "TimeDelayedFragmentationScan")
          {
            spec_.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::TDF);
          }
          else
          {
            if (spec_.getMSLevel() >= 2)
            {
              // spec_ is the spectrum currently being parsed -- it is only appended to
              // exp_ at </spectrum>, so for the very first spectrum (or when every
              // earlier spectrum was filtered out by the MS-level option) exp_'s
              // spectrum list is still empty here, and back() on it is undefined
              // behaviour (CPP-171). Set the mode on spec_ itself, as every other
              // branch in this function does.
              spec_.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::MSNSPECTRUM);
            }
            else
            {
              spec_.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::MASSSPECTRUM);
              warning(LOAD,std::string("Unknown scan mode '") + value + "'. Assuming full scan");
            }
          }
        }
        else if (accession == "PSI:1000038")       //Time in minutes
        {
          spec_.setRT(asDouble_(value) * 60);         //Minutes to seconds
          if (options_.hasRTRange() && !options_.getRTRange().encloses(DPosition<1>(spec_.getRT())))
          {
            skip_spectrum_ = true;
          }
        }
        else if (accession == "PSI:1000039")       //Time in seconds
        {
          spec_.setRT(asDouble_(value));
          if (options_.hasRTRange() && !options_.getRTRange().encloses(DPosition<1>(spec_.getRT())))
          {
            skip_spectrum_ = true;
          }
        }
        else if (accession == "PSI:1000037")       //Polarity
        {
          if (value == "Positive" || value == "positive" || value == "+")     //be flexible here, actually only the first one is correct
          {
            spec_.getInstrumentSettings().setPolarity(IonSource::Polarity::POSITIVE);
          }
          else if (value == "Negative" || value == "negative" || value == "-")     //be flexible here, actually only the first one is correct
          {
            spec_.getInstrumentSettings().setPolarity(IonSource::Polarity::NEGATIVE);
          }
          else
          {
            warning(LOAD,std::string("Invalid scan polarity (PSI:1000037) detected: \"") + value + "\". Valid are 'Positive' or 'Negative'.");
          }
        }
        else
        {
          error = "SpectrumDescription.SpectrumSettings.SpectrumInstrument";
        }
      }
      else if (parent_tag == "ionSelection")
      {
        if (accession == "PSI:1000040")       //m/z
        {
          double mz = asDouble_(value);
          spec_.getPrecursors().back().setMZ(mz);
          // Check if precursor m/z is within specified range
          if (options_.hasPrecursorMZRange() &&
              !options_.getPrecursorMZRange().encloses(DPosition<1>(mz)))
          {
            skip_spectrum_ = true;
          }
        }
        else if (accession == "PSI:1000041")       //Charge
        {
          if (spec_.getPrecursors().back().getCharge() != 0)
          {
            warning(LOAD,std::string("Multiple precursor charges detected, expected only one! Ignoring this charge settings! accession=\"") + accession + "\", value=\"" + value + "\"");
            spec_.getPrecursors().back().setCharge(0);
          }
          else
          {
            spec_.getPrecursors().back().setCharge(asInt_(value));
          }
        }
        else if (accession == "PSI:1000042")       //Intensity
        {
          spec_.getPrecursors().back().setIntensity(asDouble_(value));
        }
        else if (accession == "PSI:1000043")       //Intensity unit
        {
          //ignored
        }
        else
        {
          error = "PrecursorList.Precursor.IonSelection.UserParam";
        }
      }
      else if (parent_tag == "activation")
      {
        if (accession == "PSI:1000044")       //activationmethod
        {
          spec_.getPrecursors().back().getActivationMethods().insert((Precursor::ActivationMethod)cvStringToEnum_(18, value, "activation method"));
        }
        else if (accession == "PSI:1000045")       //Energy
        {
          spec_.getPrecursors().back().setActivationEnergy(asDouble_(value));
        }
        else if (accession == "PSI:1000046")       //Energy unit
        {
          //ignored - we assume electronvolt
        }
        else
        {
          error = "PrecursorList.Precursor.Activation.UserParam";
        }
      }
      else if (parent_tag == "supDataDesc")
      {
        //no terms defined in ontology
        error = "supDataDesc.UserParam";
      }
      else if (parent_tag == "acquisition")
      {
        //no terms defined in ontology
        error = "spectrumDesc.spectrumSettings.acquisitionSpecification.acquisition.UserParam";
      }
      else if (parent_tag == "detector")
      {
        if (accession == "PSI:1000026")
        {
          exp_->getInstrument().getIonDetectors().back().setType((IonDetector::Type)cvStringToEnum_(13, value, "detector type"));
        }
        else if (accession == "PSI:1000028")
        {
          exp_->getInstrument().getIonDetectors().back().setResolution(asDouble_(value));
        }
        else if (accession == "PSI:1000029")
        {
          exp_->getInstrument().getIonDetectors().back().setADCSamplingFrequency(asDouble_(value));
        }
        else if (accession == "PSI:1000027")
        {
          exp_->getInstrument().getIonDetectors().back().setAcquisitionMode((IonDetector::AcquisitionMode)cvStringToEnum_(9, value, "acquisition mode"));
        }
        else
        {
          error = "Description.Instrument.Detector.UserParam";
        }
      }
      else if (parent_tag == "source")
      {
        if (accession == "PSI:1000008")
        {
          exp_->getInstrument().getIonSources().back().setIonizationMethod((IonSource::IonizationMethod)cvStringToEnum_(10, value, "ion source"));
        }
        else if (accession == "PSI:1000007")
        {
          exp_->getInstrument().getIonSources().back().setInletType((IonSource::InletType)cvStringToEnum_(11, value, "inlet type"));
        }
        else if (accession == "PSI:1000009")
        {
          exp_->getInstrument().getIonSources().back().setPolarity((IonSource::Polarity)cvStringToEnum_(1, value, "polarity"));
        }
        else
        {
          error = "Description.Instrument.Source.UserParam";
        }
      }
      else if (parent_tag == "sampleDescription")
      {
        if (accession == "PSI:1000001")
        {
          exp_->getSample().setNumber(value);
        }
        else if (accession == "PSI:1000003")
        {
          exp_->getSample().setState((Sample::SampleState)cvStringToEnum_(0, value, "sample state"));
        }
        else if (accession == "PSI:1000004")
        {
          exp_->getSample().setMass(asDouble_(value));
        }
        else if (accession == "PSI:1000005")
        {
          exp_->getSample().setVolume(asDouble_(value));
        }
        else if (accession == "PSI:1000006")
        {
          exp_->getSample().setConcentration(asDouble_(value));
        }
        else
        {
          error = "Description.Admin.SampleDescription.UserParam";
        }
      }
      else if (parent_tag == "analyzer")
      {
        if (accession == "PSI:1000010")
        {
          exp_->getInstrument().getMassAnalyzers().back().setType((MassAnalyzer::AnalyzerType)cvStringToEnum_(14, value, "analyzer type"));
        }
        else if (accession == "PSI:1000011")
        {
          exp_->getInstrument().getMassAnalyzers().back().setResolution(asDouble_(value));
        }
        else if (accession == "PSI:1000012")
        {
          exp_->getInstrument().getMassAnalyzers().back().setResolutionMethod((MassAnalyzer::ResolutionMethod)cvStringToEnum_(2, value, "resolution method"));
        }
        else if (accession == "PSI:1000013")
        {
          exp_->getInstrument().getMassAnalyzers().back().setResolutionType((MassAnalyzer::ResolutionType)cvStringToEnum_(3, value, "resolution type"));
        }
        else if (accession == "PSI:1000014")
        {
          exp_->getInstrument().getMassAnalyzers().back().setAccuracy(asDouble_(value));
        }
        else if (accession == "PSI:1000015")
        {
          exp_->getInstrument().getMassAnalyzers().back().setScanRate(asDouble_(value));
        }
        else if (accession == "PSI:1000016")
        {
          exp_->getInstrument().getMassAnalyzers().back().setScanTime(asDouble_(value));
        }
        else if (accession == "PSI:1000018")
        {
          exp_->getInstrument().getMassAnalyzers().back().setScanDirection((MassAnalyzer::ScanDirection)cvStringToEnum_(5, value, "scan direction"));
        }
        else if (accession == "PSI:1000019")
        {
          exp_->getInstrument().getMassAnalyzers().back().setScanLaw((MassAnalyzer::ScanLaw)cvStringToEnum_(6, value, "scan law"));
        }
        else if (accession == "PSI:1000020")
        {
          // ignored
        }
        else if (accession == "PSI:1000021")
        {
          exp_->getInstrument().getMassAnalyzers().back().setReflectronState((MassAnalyzer::ReflectronState)cvStringToEnum_(8, value, "reflectron state"));
        }
        else if (accession == "PSI:1000022")
        {
          exp_->getInstrument().getMassAnalyzers().back().setTOFTotalPathLength(asDouble_(value));
        }
        else if (accession == "PSI:1000023")
        {
          exp_->getInstrument().getMassAnalyzers().back().setIsolationWidth(asDouble_(value));
        }
        else if (accession == "PSI:1000024")
        {
          exp_->getInstrument().getMassAnalyzers().back().setFinalMSExponent(asInt_(value));
        }
        else if (accession == "PSI:1000025")
        {
          exp_->getInstrument().getMassAnalyzers().back().setMagneticFieldStrength(asDouble_(value));
        }
        else if (accession == "PSI:1000017")
        {
          //ignored
        }
        else
        {
          error = "AnalyzerList.Analyzer.UserParam";
        }
      }
      else if (parent_tag == "additional")
      {
        if (accession == "PSI:1000030")
        {
          exp_->getInstrument().setVendor(value);
        }
        else if (accession == "PSI:1000031")
        {
          exp_->getInstrument().setModel(value);
        }
        else if (accession == "PSI:1000032")
        {
          exp_->getInstrument().setCustomizations(value);
        }
        else
        {
          error = "Description.Instrument.Additional";
        }
      }
      else if (parent_tag == "processingMethod")
      {
        if (accession == "PSI:1000033")
        {
          data_processing_->getProcessingActions().insert(DataProcessing::DEISOTOPING);
        }
        else if (accession == "PSI:1000034")
        {
          data_processing_->getProcessingActions().insert(DataProcessing::CHARGE_DECONVOLUTION);
        }
        else if (accession == "PSI:1000127")
        {
          data_processing_->getProcessingActions().insert(DataProcessing::PEAK_PICKING);
        }
        else if (accession == "PSI:1000035")
        {
          //ignored
        }
        else
        {
          error = "DataProcessing.DataProcessing.UserParam";
        }
      }
      else
      {
        warning(LOAD,std::string("Unexpected cvParam: accession=\"") + accession + "\" value=\"" + value + "\" in tag " + parent_tag);
      }

      if (!error.empty())
      {
        warning(LOAD,std::string("Invalid cvParam: accession=\"") + accession + "\" value=\"" + value + "\" in " + error);
      }
      //std::cout << "End of MzDataHander::cvParam_" << std::endl;
    }

    inline void MzDataHandler::writeCVS_(std::ostream & os, double value, const std::string & acc, const std::string & name, UInt indent) const
    {
      if (value != 0.0)
      {
        os << std::string(indent, '\t') << R"(<cvParam cvLabel="psi" accession="PSI:)" << acc << "\" name=\"" << name << "\" value=\"" << value << "\"/>\n";
      }
    }

    inline void MzDataHandler::writeCVS_(std::ostream & os, const std::string & value, const std::string & acc, const std::string & name, UInt indent) const
    {
      if (!value.empty())
      {
        os << std::string(indent, '\t') << R"(<cvParam cvLabel="psi" accession="PSI:)" << acc << "\" name=\"" << name << "\" value=\"" << writeXMLEscapeASCII(value) << "\"/>\n";
      }
    }

    inline void MzDataHandler::writeCVS_(std::ostream & os, UInt value, UInt map, const std::string & acc, const std::string & name, UInt indent)
    {
      //abort when receiving a wrong map index
      if (map >= cv_terms_.size())
      {
        warning(STORE,std::string("Cannot find map '") + map + "' needed to write CV term '" + name + "' with accession '" + acc + "'.");
        return;
      }
      //abort when receiving a wrong term index
      if (value >= cv_terms_[map].size())
      {
        warning(STORE,std::string("Cannot find value '") + value + "' needed to write CV term '" + name + "' with accession '" + acc + "'.");
        return;
      }
      writeCVS_(os, cv_terms_[map][value], acc, name, indent);
    }

    inline void MzDataHandler::writeUserParam_(std::ostream & os, const MetaInfoInterface & meta, UInt indent)
    {
      std::vector<std::string> keys;
      meta.getKeys(keys);
      for (std::vector<std::string>::const_iterator it = keys.begin(); it != keys.end(); ++it)
      {
        if ((*it)[0] != '#')             // internally used meta info start with '#'
        {
          std::ostringstream value;
          value << meta.getMetaValue(*it);
          os << std::string(indent, '\t') << "<userParam name=\"" << writeXMLEscapeASCII(*it) << "\" value=\"" << writeXMLEscapeASCII(value.str()) << "\"/>\n";
        }
      }
    }

    inline void MzDataHandler::writeBinary_(std::ostream & os, Size size, const std::string & tag, const std::string & name, SignedSize id)
    {
      os << "\t\t\t<" << tag;
      if (tag == "supDataArrayBinary" || tag == "supDataArray")
      {
        os << " id=\"" << id << "\"";
      }
      os << ">\n";
      if (tag == "supDataArrayBinary" || tag == "supDataArray")
      {
        os << "\t\t\t\t<arrayName>" << writeXMLTextASCII_(name) << "</arrayName>\n";
      }

      std::string str;
      Base64::encode(data_to_encode_, Base64::BYTEORDER_LITTLEENDIAN, str);
      data_to_encode_.clear();
      os << "\t\t\t\t<data precision=\"32\" endian=\"little\" length=\""
         << size << "\">"
         << str
         << "</data>\n\t\t\t</" << tag << ">\n";
    }

} // namespace OpenMS //namespace Internal
