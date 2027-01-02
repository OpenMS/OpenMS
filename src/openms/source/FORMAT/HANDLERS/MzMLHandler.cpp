// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Marc Sturm, Chris Bielow, Hannes Roest $
// --------------------------------------------------------------------------

#include <OpenMS/FORMAT/HANDLERS/MzMLHandler.h>

#include <locale>
#include <sstream>
#include <exception>
#include <memory>
#ifdef _OPENMP
#include <omp.h>
#endif

#include <OpenMS/FORMAT/DATAACCESS/HTTPInputSource.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/CONCEPT/VersionInfo.h>
#include <OpenMS/FORMAT/Base64.h>
#include <OpenMS/FORMAT/CVMappingFile.h>
#include <OpenMS/FORMAT/HANDLERS/ImzMLHandlerHelper.h>
#include <OpenMS/FORMAT/MSNumpressCoder.h>
#include <OpenMS/FORMAT/VALIDATORS/MzMLValidator.h>
#include <OpenMS/IMAGING/MSImagingKeys.h>
#include <OpenMS/INTERFACES/IMSDataConsumer.h>
#include <OpenMS/SYSTEM/File.h>

#include <algorithm>
#include <atomic>
#include <map>

#include <typeinfo>

namespace OpenMS::Internal
{
  using namespace std::literals;
    namespace
    {
      /// Number of a PSI-MS accession "MS:nnnnnnn" (seven digits), or -1 for anything else
      int msAccessionNumber(std::string_view accession)
      {
        if (accession.size() != 10 || accession.substr(0, 3) != "MS:"sv) { return -1; }
        int number = 0;
        for (const char digit : accession.substr(3))
        {
          if (digit < '0' || digit > '9') { return -1; }
          number = 10 * number + (digit - '0');
        }
        return number;
      }

      /**
        @brief Escape an attribute value for the mzML writer.

        Non-ASCII UTF-8 text is emitted as numeric character references, which keeps the
        historical ISO-8859-1 declaration valid without losing Unicode metadata. Bytes that
        are not part of a well-formed UTF-8 sequence (e.g. a path in a legacy code page on
        Windows) are passed through unchanged, as the writer always did. Line breaks and
        tabs are escaped so attribute-value normalization does not alter them on reading.
      */
      std::string writeXMLAttribute_(const std::string& value)
      {
        std::string result = XMLHandler::writeXMLEscapeASCII(value);
        StringUtils::substitute(result, "\r", "&#13;");
        StringUtils::substitute(result, "\n", "&#10;");
        StringUtils::substitute(result, "\t", "&#9;");
        return result;
      }

      /// userParam that keeps a mass analyzer type without a PSI-MS "mass analyzer type" term next to the generic term
      constexpr char legacy_analyzer_type_param[] = "legacy mass analyzer type";

      /// PSI-MS no longer lists SWIFT and cyclotron as mass analyzer types, and ion storage (from mzData) never was one
      bool hasLegacyAnalyzerType(const MassAnalyzer& analyzer)
      {
        return analyzer.getType() == MassAnalyzer::AnalyzerType::SWIFT ||
               analyzer.getType() == MassAnalyzer::AnalyzerType::CYCLOTRON ||
               analyzer.getType() == MassAnalyzer::AnalyzerType::IONSTORAGE;
      }
    }


    thread_local ProgressLogger pg_outer; ///< an extra logger for nested logging

    /// Constructor for a read-only handler
    MzMLHandler::MzMLHandler(MapType& exp, const std::string& filename, const std::string& version, const ProgressLogger& logger)
      : MzMLHandler(filename, version, logger)
    {
      exp_ = &exp;
    }

    /// Constructor for a write-only handler
    MzMLHandler::MzMLHandler(const MapType& exp, const std::string& filename, const std::string& version, const ProgressLogger& logger)
      : MzMLHandler(filename, version, logger)
    {
      cexp_ = &exp;
    }

    /// delegated c'tor for the common things
    MzMLHandler::MzMLHandler(const std::string& filename, const std::string& version, const ProgressLogger& logger)
      : XMLHandler(filename, version),
        logger_(logger),
        cv_(ControlledVocabulary::getPSIMSCV())
    {
      CVMappingFile().load(File::find("/MAPPING/ms-mapping.xml"), mapping_);

      // check the version number of the mzML handler
      if (VersionInfo::VersionDetails::create(version_) == VersionInfo::VersionDetails::EMPTY)
      {
        OPENMS_LOG_ERROR << "MzMLHandler was initialized with an invalid version number: " << version_ << std::endl;
      }
      pg_outer = logger; // inherit the logtype etc
    }


    /// Destructor
    MzMLHandler::~MzMLHandler() = default;

    /// Set the peak file options
    void MzMLHandler::setOptions(const PeakFileOptions& opt)
    {
      options_ = opt;
      spectrum_data_.reserve(options_.getMaxDataPoolSize());

      // The skip flag tracks whether the parser is inside a chromatogram being skipped.
      skip_chromatogram_ = false;
      if (!options_.getSkipChromatograms())
      {
        chromatogram_data_.reserve(options_.getMaxDataPoolSize());
      }
    }

    /// Get the peak file options
    PeakFileOptions& MzMLHandler::getOptions()
    {
      return options_;
    }


    /// handler which support partial loading, implement this method
    XMLHandler::LOADDETAIL MzMLHandler::getLoadDetail() const
    {
      return load_detail_;
    }

    /// handler which support partial loading, implement this method
    void MzMLHandler::setLoadDetail(const XMLHandler::LOADDETAIL d)
    {
      load_detail_ = d;
    }

    //@}

    /// Get the spectra and chromatogram counts of a file
    void MzMLHandler::getCounts(Size& spectra_counts, Size& chromatogram_counts)
    {
      if (load_detail_ == XMLHandler::LD_RAWCOUNTS)
      {
        spectra_counts = std::max(scan_count_total_, 0); // default is -1; if no specs were found, report 0
        chromatogram_counts = std::max(chrom_count_total_, 0);
      }
      else
      {
        spectra_counts = scan_count_;
        chromatogram_counts = chromatogram_count_;
      }
    }

    Size MzMLHandler::getSpectraRead() const
    {
      return spectra_read_;
    }

    /// Set the IMSDataConsumer consumer which will consume the read data
    void MzMLHandler::setMSDataConsumer(Interfaces::IMSDataConsumer* consumer)
    {
      consumer_ = consumer;
    }

    bool MzMLHandler::skipSpectrumPeaks_() const
    {
      // (the MS level and spectrum type precede the binary data arrays in mzML; SRM spectra keep their peaks, as they
      // become chromatograms)
      return in_spectrum_list_ && options_.hasSkipPeaksMSLevels() && options_.containsSkipPeaksMSLevel(spec_.getMSLevel())
             && spec_.getInstrumentSettings().getScanMode() != InstrumentSettings::ScanMode::SRM;
    }

    namespace
    {
      /// Whether @p name is that of a sampled noise array (PSI-MS MS:1002743 to MS:1002745), loaded as a spectrum meta value
      bool isSampledNoiseArray(const std::string& name)
      {
        return name == "sampled noise m/z array" || name == "sampled noise intensity array" || name == "sampled noise baseline array";
      }
    }

    bool MzMLHandler::skipBinaryDataArray_() const
    {
      // (the cvParam naming a binary data array precedes its <binary> element)
      return in_spectrum_list_ && options_.getSampledNoise() == PeakFileOptions::SampledNoise::SKIP && !bin_data_.empty()
             && isSampledNoiseArray(bin_data_.back().meta.getName());
    }

    void MzMLHandler::populateSpectraWithData_()
    {

      // Whether spectrum should be populated with data
      if (options_.getFillData())
      {
        std::atomic<int> errCount = 0;
        std::string error_message;
        #pragma omp parallel for
        for (SignedSize i = 0; i < (SignedSize)spectrum_data_.size(); i++)
        {
          // a spectrum of an MS level read without peaks has no data to decode (as in skipSpectrumPeaks_())
          const MSSpectrum& spectrum = spectrum_data_[i].spectrum;
          if (options_.hasSkipPeaksMSLevels() && options_.containsSkipPeaksMSLevel(spectrum.getMSLevel())
              && spectrum.getInstrumentSettings().getScanMode() != InstrumentSettings::ScanMode::SRM) { continue; }
          // parallel exception catching and re-throwing business
          if (!errCount) // no need to parse further if already an error was encountered
          {
          try
          {
            populateSpectraWithData_(spectrum_data_[i].data,
                                      spectrum_data_[i].default_array_length,
                                      options_,
                                      spectrum_data_[i].spectrum);
            if (options_.getSortSpectraByMZ() && !spectrum_data_[i].spectrum.isSorted())
            {
              spectrum_data_[i].spectrum.sortByPosition();
            }
          }

          catch (OpenMS::Exception::BaseException& e)
          {
            #pragma omp critical(MZMLErrorHandling)
            {
              ++errCount;
              error_message = e.what();
            }
          }
          catch (...)
          {
            #pragma omp critical(MZMLErrorHandling)
            {
              ++errCount;
              error_message = "Unknown exception during spectrum data population";
            }
          }
        }
        }
        if (errCount != 0)
        {
          std::cerr << "  Parsing error: '" << error_message  << "'" << std::endl;
          std::cerr << "  You could try to disable sorting spectra while loading." << std::endl;
          throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, HTTPInputSource::redactURL(file_), "Error during parsing of binary data: '" + error_message + "'");
        }
      }

      // Now that binary data arrays have been decoded and materialized into
      // each spectrum's float data arrays, we can reliably check containsIMData().
      // Default any IM spectrum with UNKNOWN peak type to IM_PROFILE.
      for (Size i = 0; i < spectrum_data_.size(); i++)
      {
        auto& spec = spectrum_data_[i].spectrum;
        if (spec.containsIMData() && spec.getIMPeakType() == IMPeakType::UNKNOWN)
        {
          spec.setIMPeakType(IMPeakType::IM_PROFILE);
        }
      }

      // Append all spectra to experiment / consumer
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

    void MzMLHandler::populateChromatogramsWithData_()
    {
      // Whether chromatogram should be populated with data
      if (options_.getFillData())
      {
        size_t errCount = 0;
        std::string error_message;
#ifdef _OPENMP
#pragma omp parallel for
#endif
        for (SignedSize i = 0; i < (SignedSize)chromatogram_data_.size(); i++)
        {
          // parallel exception catching and re-throwing business
          try
          {
            populateChromatogramsWithData_(chromatogram_data_[i].data,
                                           chromatogram_data_[i].default_array_length,
                                           options_,
                                           chromatogram_data_[i].chromatogram);
            if (options_.getSortChromatogramsByRT() && !chromatogram_data_[i].chromatogram.isSorted())
            {
              chromatogram_data_[i].chromatogram.sortByPosition();
            }
          }
          catch (OpenMS::Exception::BaseException& e)
          {
#pragma omp critical
            {
              ++errCount;
              error_message = e.what();
            }
          }
          catch (...)
          {
#pragma omp atomic
            ++errCount;
          }
        }
        if (errCount != 0)
        {
          // throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, file_, "Error during parsing of binary data.");
          std::cerr << "  Parsing error: '" << error_message  << "'" << std::endl;
          std::cerr << "  You could try to disable sorting spectra while loading." << std::endl;
          throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, HTTPInputSource::redactURL(file_), "Error during parsing of binary data: '" + error_message + "'");
        }

      }

      // Append all chromatograms to experiment / consumer
      for (Size i = 0; i < chromatogram_data_.size(); i++)
      {
        if (consumer_ != nullptr)
        {
          consumer_->consumeChromatogram(chromatogram_data_[i].chromatogram);
          if (options_.getAlwaysAppendData())
          {
            exp_->addChromatogram(std::move(chromatogram_data_[i].chromatogram));
          }
        }
        else
        {
          exp_->addChromatogram(std::move(chromatogram_data_[i].chromatogram));
        }
      }

      // Delete batch
      chromatogram_data_.clear();
    }

    void MzMLHandler::populateSpectraWithData_(std::vector<MzMLHandlerHelper::BinaryData>& input_data,
                                               Size& default_arr_length,
                                               const PeakFileOptions& peak_file_options,
                                               SpectrumType& spectrum)
    {
      typedef SpectrumType::PeakType PeakType;

      // the sampled noise is not loaded with SampledNoise::SKIP (its base64 content was not kept, see skipBinaryDataArray_())
      if (options_.getSampledNoise() == PeakFileOptions::SampledNoise::SKIP)
      {
        input_data.erase(std::remove_if(input_data.begin(), input_data.end(),
                                        [](const MzMLHandlerHelper::BinaryData& data) { return isSampledNoiseArray(data.meta.getName()); }),
                         input_data.end());
      }

      // decode all base64 arrays
      MzMLHandlerHelper::decodeBase64Arrays(input_data, options_.getSkipXMLChecks());

      for (auto it = input_data.begin(); it != input_data.end();)
      {
        const std::string name = it->meta.getName();
        if (isSampledNoiseArray(name))
        {
          std::vector<double> values = it->precision == MzMLHandlerHelper::BinaryData::PRE_64 ? it->floats_64 :
            std::vector<double>(it->floats_32.begin(), it->floats_32.end());
          spectrum.setMetaValue(name, values);
          it = input_data.erase(it);
        }
        else ++it;
      }

      //look up the precision and the index of the intensity and m/z array
      bool mz_precision_64 = true;
      bool int_precision_64 = true;
      SignedSize mz_index = -1;
      SignedSize int_index = -1;
      MzMLHandlerHelper::computeDataProperties_(input_data, mz_precision_64, mz_index, "m/z array");
      if (mz_index == -1)
      {
        MzMLHandlerHelper::computeDataProperties_(input_data, mz_precision_64, mz_index, "wavelength array");
        if (mz_index != -1) spectrum.setMetaValue("mzml coordinate array", "wavelength");
      }
      MzMLHandlerHelper::computeDataProperties_(input_data, int_precision_64, int_index, "intensity array");

      //Abort if no m/z or intensity array is present
      if (int_index == -1 || mz_index == -1)
      {
        //if defaultArrayLength > 0 : warn that no m/z or int arrays is present
        if (default_arr_length != 0)
        {
          warning(LOAD,std::string("The m/z or intensity array of spectrum '") + spectrum.getNativeID() + "' is missing and default_arr_length is " + default_arr_length + ".");
        }
        return;
      }

      // Error if intensity or m/z is encoded as int32|64 - they should be float32|64!
      if ((!input_data[mz_index].ints_32.empty()) || (!input_data[mz_index].ints_64.empty()))
      {
        fatalError(LOAD, "Encoding m/z array as integer is not allowed!");
      }
      if ((!input_data[int_index].ints_32.empty()) || (!input_data[int_index].ints_64.empty()))
      {
        fatalError(LOAD, "Encoding intensity array as integer is not allowed!");
      }

      // Warn if the decoded data has a different size than the defaultArrayLength
      Size mz_size = mz_precision_64 ? input_data[mz_index].floats_64.size() : input_data[mz_index].floats_32.size();
      Size int_size = int_precision_64 ? input_data[int_index].floats_64.size() : input_data[int_index].floats_32.size();
      // Check if int-size and mz-size are equal
      if (mz_size != int_size)
      {
        fatalError(LOAD,std::string("The length of m/z and integer values of spectrum '") + spectrum.getNativeID() + "' differ (mz-size: " + mz_size + ", int-size: " + int_size + "! Not reading spectrum!");
      }
      bool repair_array_length = false;
      if (default_arr_length != mz_size)
      {
        warning(LOAD,std::string("The m/z array of spectrum '") + spectrum.getNativeID() + "' has the size " + mz_size + ", but it should have size " + default_arr_length + " (defaultArrayLength).");
        repair_array_length = true;
      }
      if (default_arr_length != int_size)
      {
        warning(LOAD,std::string("The intensity array of spectrum '") + spectrum.getNativeID() + "' has the size " + int_size + ", but it should have size " + default_arr_length + " (defaultArrayLength).");
        repair_array_length = true;
      }
      if (repair_array_length)
      {
        default_arr_length = int_size;
        warning(LOAD,std::string("Fixing faulty defaultArrayLength to ") + default_arr_length + ".");
      }

      // Copy meta data from m/z and intensity binary
      // We don't have this as a separate location => store it in spectrum
      spectrum.addMetaValues(input_data[mz_index].meta);
      spectrum.addMetaValues(input_data[int_index].meta);

      //add the peaks and the meta data to the container (if they pass the restrictions)
      PeakType tmp;
      spectrum.reserve(default_arr_length);

      // Optimized code paths for different scenarios
      bool has_mz_range = peak_file_options.hasMZRange();
      bool has_intensity_range = peak_file_options.hasIntensityRange();
      bool has_metadata = input_data.size() > 2;

      // Pre-identify metadata arrays and create spectrum arrays for efficient access
      struct MetaArrayInfo {
        Size input_index;
        Size spectrum_index;
        MzMLHandlerHelper::BinaryData::DATA_TYPE data_type;
        MzMLHandlerHelper::BinaryData::PRECISION precision;
      };
      std::vector<MetaArrayInfo> meta_arrays;
      meta_arrays.reserve(input_data.size() - 2); // reserve space for all but m/z and intensity arrays
      if (has_metadata)
      {
        Size meta_float_idx = 0, meta_int_idx = 0, meta_string_idx = 0;
        for (Size i = 0; i < input_data.size(); i++)
        {
          if (static_cast<SignedSize>(i) == int_index || static_cast<SignedSize>(i) == mz_index) continue; // Skip m/z and intensity arrays

          MetaArrayInfo info;
          info.input_index = i;
          info.data_type = input_data[i].data_type;
          info.precision = input_data[i].precision;

          if (input_data[i].data_type == MzMLHandlerHelper::BinaryData::DT_FLOAT)
          {
            info.spectrum_index = meta_float_idx++;
            //create new array
            spectrum.getFloatDataArrays().resize(spectrum.getFloatDataArrays().size() + 1);
            //reserve space in the array
            spectrum.getFloatDataArrays().back().reserve(input_data[i].size);
            //copy meta info into MetaInfoDescription
            spectrum.getFloatDataArrays().back().MetaInfoDescription::operator=(input_data[i].meta);
          }
          else if (input_data[i].data_type == MzMLHandlerHelper::BinaryData::DT_INT)
          {
            info.spectrum_index = meta_int_idx++;
            //create new array
            spectrum.getIntegerDataArrays().resize(spectrum.getIntegerDataArrays().size() + 1);
            //reserve space in the array
            spectrum.getIntegerDataArrays().back().reserve(input_data[i].size);
            //copy meta info into MetaInfoDescription
            spectrum.getIntegerDataArrays().back().MetaInfoDescription::operator=(input_data[i].meta);
          }
          else if (input_data[i].data_type == MzMLHandlerHelper::BinaryData::DT_STRING)
          {
            info.spectrum_index = meta_string_idx++;
            //create new array
            spectrum.getStringDataArrays().resize(spectrum.getStringDataArrays().size() + 1);
            //reserve space in the array
            spectrum.getStringDataArrays().back().reserve(input_data[i].decoded_char.size());
            //copy meta info into MetaInfoDescription
            spectrum.getStringDataArrays().back().MetaInfoDescription::operator=(input_data[i].meta);
          }
          meta_arrays.push_back(info);
        }
      }

      // Most common case: no ranges, 64/32 precision, no metadata
      if (mz_precision_64 && !int_precision_64 && !has_metadata && !has_mz_range && !has_intensity_range)
      {
        std::vector<double>::const_iterator mz_it = input_data[mz_index].floats_64.begin();
        std::vector<float>::const_iterator int_it = input_data[int_index].floats_32.begin();
        for (Size n = 0; n < default_arr_length; n++) {
          tmp.setIntensity(*int_it);
          tmp.setMZ(*mz_it);
          ++mz_it;
          ++int_it;
          spectrum.push_back(tmp);
        }
        return;
      }

      // Optimized case: no filtering, but with metadata
      if (!has_mz_range && !has_intensity_range)
      {
        // Copy all peaks first using direct array access
        if (mz_precision_64 && int_precision_64) {
          const auto& mz_data = input_data[mz_index].floats_64;
          const auto& int_data = input_data[int_index].floats_64;
          for (Size n = 0; n < default_arr_length; n++) {
            tmp.setMZ(mz_data[n]);
            tmp.setIntensity(int_data[n]);
            spectrum.push_back(tmp);
          }
        } else if (mz_precision_64 && !int_precision_64) {
          const auto& mz_data = input_data[mz_index].floats_64;
          const auto& int_data = input_data[int_index].floats_32;
          for (Size n = 0; n < default_arr_length; n++) {
            tmp.setMZ(mz_data[n]);
            tmp.setIntensity(int_data[n]);
            spectrum.push_back(tmp);
          }
        } else if (!mz_precision_64 && int_precision_64) {
          const auto& mz_data = input_data[mz_index].floats_32;
          const auto& int_data = input_data[int_index].floats_64;
          for (Size n = 0; n < default_arr_length; n++) {
            tmp.setMZ(mz_data[n]);
            tmp.setIntensity(int_data[n]);
            spectrum.push_back(tmp);
          }
        } else {
          const auto& mz_data = input_data[mz_index].floats_32;
          const auto& int_data = input_data[int_index].floats_32;
          for (Size n = 0; n < default_arr_length; n++) {
            tmp.setMZ(mz_data[n]);
            tmp.setIntensity(int_data[n]);
            spectrum.push_back(tmp);
          }
        }

        // Copy all metadata arrays in bulk
        if (has_metadata) {
          for (const auto& meta : meta_arrays) {
            const auto& data = input_data[meta.input_index];
            Size copy_length = std::min(default_arr_length, data.size);
            // no warning if size mismatched required; done while converting from base64

            if (meta.data_type == MzMLHandlerHelper::BinaryData::DT_FLOAT) {
              auto& target_array = spectrum.getFloatDataArrays()[meta.spectrum_index];
              target_array.reserve(copy_length);
              if (meta.precision == MzMLHandlerHelper::BinaryData::PRE_64) {
                target_array.insert(target_array.end(), data.floats_64.begin(), data.floats_64.begin() + copy_length);
              } else {
                target_array.insert(target_array.end(), data.floats_32.begin(), data.floats_32.begin() + copy_length);
              }
            } else if (meta.data_type == MzMLHandlerHelper::BinaryData::DT_INT) {
              auto& target_array = spectrum.getIntegerDataArrays()[meta.spectrum_index];
              target_array.reserve(copy_length);
              if (meta.precision == MzMLHandlerHelper::BinaryData::PRE_64) {
                target_array.insert(target_array.end(), data.ints_64.begin(), data.ints_64.begin() + copy_length);
              } else {
                target_array.insert(target_array.end(), data.ints_32.begin(), data.ints_32.begin() + copy_length);
              }
            } else if (meta.data_type == MzMLHandlerHelper::BinaryData::DT_STRING) {
              auto& target_array = spectrum.getStringDataArrays()[meta.spectrum_index];
              Size string_copy_length = std::min(copy_length, data.decoded_char.size());
              target_array.reserve(string_copy_length);
              target_array.insert(target_array.end(), data.decoded_char.begin(), data.decoded_char.begin() + string_copy_length);
            }
          }
        }
        return;
      }

      // General case with filtering (rare case - keep simple)
      for (Size n = 0; n < default_arr_length; n++) {
        double mz = mz_precision_64 ? input_data[mz_index].floats_64[n] : input_data[mz_index].floats_32[n];
        double intensity = int_precision_64 ? input_data[int_index].floats_64[n] : input_data[int_index].floats_32[n];

        if ((!has_mz_range || peak_file_options.getMZRange().encloses(DPosition<1>(mz))) &&
            (!has_intensity_range || peak_file_options.getIntensityRange().encloses(DPosition<1>(intensity)))) {

          tmp.setIntensity(intensity);
          tmp.setMZ(mz);
          spectrum.push_back(tmp);

          // Add metadata efficiently for filtered peaks
          if (has_metadata) {
            for (const auto& meta : meta_arrays) {
              const auto& data = input_data[meta.input_index];
              if (n < data.size) {
                if (meta.data_type == MzMLHandlerHelper::BinaryData::DT_FLOAT) {
                  double value = (meta.precision == MzMLHandlerHelper::BinaryData::PRE_64) ?
                                 data.floats_64[n] : data.floats_32[n];
                  spectrum.getFloatDataArrays()[meta.spectrum_index].push_back(value);
                } else if (meta.data_type == MzMLHandlerHelper::BinaryData::DT_INT) {
                  Int64 value = (meta.precision == MzMLHandlerHelper::BinaryData::PRE_64) ?
                                data.ints_64[n] : data.ints_32[n];
                  spectrum.getIntegerDataArrays()[meta.spectrum_index].push_back(value);
                } else if (meta.data_type == MzMLHandlerHelper::BinaryData::DT_STRING) {
                  if (n < data.decoded_char.size()) {
                    spectrum.getStringDataArrays()[meta.spectrum_index].push_back(data.decoded_char[n]);
                  }
                }
              }
            }
          }
        }
      }
    }

    void MzMLHandler::populateChromatogramsWithData_(std::vector<MzMLHandlerHelper::BinaryData>& input_data,
                                                     Size& default_arr_length,
                                                     const PeakFileOptions& peak_file_options,
                                                     ChromatogramType& inp_chromatogram)
    {
      typedef ChromatogramType::PeakType ChromatogramPeakType;

      //decode all base64 arrays
      MzMLHandlerHelper::decodeBase64Arrays(input_data, options_.getSkipXMLChecks());

      for (auto& array : input_data)
      {
        const std::map<std::string, std::string> types = {{"pressure array", "pressure"}, {"flow rate array", "flow"}, {"detector signal", "nonstandard"}};
        const auto it = types.find(array.meta.getName());
        if (it != types.end())
        {
          inp_chromatogram.setMetaValue("mzml intensity array", it->second);
          array.meta.setName("intensity array");
        }
      }

      //look up the precision and the index of the intensity and m/z array
      bool int_precision_64 = true;
      bool rt_precision_64 = true;
      SignedSize int_index = -1;
      SignedSize rt_index = -1;
      MzMLHandlerHelper::computeDataProperties_(input_data, rt_precision_64, rt_index, "time array");
      MzMLHandlerHelper::computeDataProperties_(input_data, int_precision_64, int_index, "intensity array");

      //Abort if no m/z or intensity array is present
      if (int_index == -1 || rt_index == -1)
      {
        //if defaultArrayLength > 0 : warn that no time or int arrays is present
        if (default_arr_length != 0)
        {
          warning(LOAD,std::string("The time or intensity array of chromatogram '") +
              inp_chromatogram.getNativeID() + "' is missing and default_arr_length is " + default_arr_length + ".");
        }
        return;
      }

      // Warn if the decoded data has a different size than the defaultArrayLength
      Size rt_size = rt_precision_64 ? input_data[rt_index].floats_64.size() : input_data[rt_index].floats_32.size();
      Size int_size = int_precision_64 ? input_data[int_index].floats_64.size() : input_data[int_index].floats_32.size();
      // Check if int-size and rt-size are equal
      if (rt_size != int_size)
      {
        fatalError(LOAD,std::string("The length of RT and intensity values of chromatogram '") + inp_chromatogram.getNativeID() + "' differ (rt-size: " + rt_size + ", int-size: " + int_size + "! Not reading chromatogram!");
      }
      bool repair_array_length = false;
      if (default_arr_length != rt_size)
      {
        warning(LOAD,std::string("The base64-decoded rt array of chromatogram '") + inp_chromatogram.getNativeID() + "' has the size " + rt_size + ", but it should have size " + default_arr_length + " (defaultArrayLength).");
        repair_array_length = true;
      }
      if (default_arr_length != int_size)
      {
        warning(LOAD,std::string("The base64-decoded intensity array of chromatogram '") + inp_chromatogram.getNativeID() + "' has the size " + int_size + ", but it should have size " + default_arr_length + " (defaultArrayLength).");
        repair_array_length = true;
      }
      // repair size of array, accessing memory that is beyond int_size will lead to segfaults later
      if (repair_array_length)
      {
        default_arr_length = int_size; // set to length of actual data (int_size and rt_size are equal, s.a.)
        warning(LOAD,std::string("Fixing faulty defaultArrayLength to ") + default_arr_length + ".");
      }

      // Create meta data arrays and reserve enough space for the content
      if (input_data.size() > 2)
      {
        for (Size i = 0; i < input_data.size(); i++)
        {
          if (input_data[i].meta.getName() != "intensity array" && input_data[i].meta.getName() != "time array")
          {
            if (input_data[i].data_type == MzMLHandlerHelper::BinaryData::DT_FLOAT)
            {
              //create new array
              inp_chromatogram.getFloatDataArrays().resize(inp_chromatogram.getFloatDataArrays().size() + 1);
              //reserve space in the array
              inp_chromatogram.getFloatDataArrays().back().reserve(input_data[i].size);
              //copy meta info into MetaInfoDescription
              inp_chromatogram.getFloatDataArrays().back().MetaInfoDescription::operator=(input_data[i].meta);
            }
            else if (input_data[i].data_type == MzMLHandlerHelper::BinaryData::DT_INT)
            {
              //create new array
              inp_chromatogram.getIntegerDataArrays().resize(inp_chromatogram.getIntegerDataArrays().size() + 1);
              //reserve space in the array
              inp_chromatogram.getIntegerDataArrays().back().reserve(input_data[i].size);
              //copy meta info into MetaInfoDescription
              inp_chromatogram.getIntegerDataArrays().back().MetaInfoDescription::operator=(input_data[i].meta);
            }
            else if (input_data[i].data_type == MzMLHandlerHelper::BinaryData::DT_STRING)
            {
              //create new array
              inp_chromatogram.getStringDataArrays().resize(inp_chromatogram.getStringDataArrays().size() + 1);
              //reserve space in the array
              inp_chromatogram.getStringDataArrays().back().reserve(input_data[i].decoded_char.size());
              //copy meta info into MetaInfoDescription
              inp_chromatogram.getStringDataArrays().back().MetaInfoDescription::operator=(input_data[i].meta);
            }
          }
        }
      }

      // Copy meta data from time and intensity binary
      // We don't have this as a separate location => store it directly in spectrum meta data
      for (Size i = 0; i < input_data.size(); i++)
      {
        if (input_data[i].meta.getName() == "time array" || input_data[i].meta.getName() == "intensity array")
        {
          std::vector<UInt> keys;
          input_data[i].meta.getKeys(keys);
          for (Size k = 0; k < keys.size(); ++k)
          {
            inp_chromatogram.setMetaValue(keys[k], input_data[i].meta.getMetaValue(keys[k]));
          }
        }
      }

      // Add the peaks and the meta data to the container (if they pass the restrictions)
      inp_chromatogram.reserve(default_arr_length);
      ChromatogramPeakType tmp;
      for (Size n = 0; n < default_arr_length; n++)
      {
        double rt = rt_precision_64 ? input_data[rt_index].floats_64[n] : input_data[rt_index].floats_32[n];
        double intensity = int_precision_64 ? input_data[int_index].floats_64[n] : input_data[int_index].floats_32[n];
        if ((!peak_file_options.hasRTRange() || peak_file_options.getRTRange().encloses(DPosition<1>(rt)))
           && (!peak_file_options.hasIntensityRange() || peak_file_options.getIntensityRange().encloses(DPosition<1>(intensity))))
        {
          //add peak
          tmp.setIntensity(intensity);
          tmp.setRT(rt);
          inp_chromatogram.push_back(tmp);

          //add meta data
          UInt meta_float_array_index = 0;
          UInt meta_int_array_index = 0;
          UInt meta_string_array_index = 0;
          for (Size i = 0; i < input_data.size(); i++) //loop over all binary data arrays
          {
            if (input_data[i].meta.getName() != "intensity array" && input_data[i].meta.getName() != "time array") // is meta data array?
            {
              if (input_data[i].data_type == MzMLHandlerHelper::BinaryData::DT_FLOAT)
              {
                if (n < input_data[i].size)
                {
                  double value = (input_data[i].precision == MzMLHandlerHelper::BinaryData::PRE_64) ? input_data[i].floats_64[n] : input_data[i].floats_32[n];
                  inp_chromatogram.getFloatDataArrays()[meta_float_array_index].push_back(value);
                }
                ++meta_float_array_index;
              }
              else if (input_data[i].data_type == MzMLHandlerHelper::BinaryData::DT_INT)
              {
                if (n < input_data[i].size)
                {
                  Int64 value = (input_data[i].precision == MzMLHandlerHelper::BinaryData::PRE_64) ? input_data[i].ints_64[n] : input_data[i].ints_32[n];
                  inp_chromatogram.getIntegerDataArrays()[meta_int_array_index].push_back(value);
                }
                ++meta_int_array_index;
              }
              else if (input_data[i].data_type == MzMLHandlerHelper::BinaryData::DT_STRING)
              {
                if (n < input_data[i].decoded_char.size())
                {
                  std::string value = input_data[i].decoded_char[n];
                  inp_chromatogram.getStringDataArrays()[meta_string_array_index].push_back(value);
                }
                ++meta_string_array_index;
              }
            }
          }
        }
      }
    }


    bool MzMLHandler::tryOnCharactersUTF8(const char* chars, Size length)
    {
      // A subclass may override only onCharacters. Leave that dispatch intact
      // unless the subclass explicitly opts in by overriding this new hook.
      if (typeid(*this) != typeid(MzMLHandler)) { return false; }
      // onCharacters only keeps <binary> content of spectra and chromatograms
      // that are loaded. Drop everything else without inspecting it.
      if (skip_spectrum_ || skip_chromatogram_ || !options_.getFillData() || skipSpectrumPeaks_() || open_tags_.empty() || open_tags_.back() != "binary"sv
          || skipBinaryDataArray_())
      {
        return true;
      }
      // Branch-free so that the compiler vectorizes the scan over the payload.
      unsigned char high_bits = 0;
      for (Size i = 0; i < length; ++i) { high_bits |= static_cast<unsigned char>(chars[i]); }
      if (high_bits >= 0x80) { return false; }
      // XML parsers have normalized entities/line endings. Valid base64 is
      // ASCII, so no UTF-8 -> UTF-16 -> ASCII round trip is needed here.
      bin_data_.back().base64.append(chars, length);
      return true;
    }

    void MzMLHandler::onCharacters(const char16_t* chars, Size length)
    {
      // Metadata reads discard binary arrays on closing the spectrum. Avoid
      // constructing their encoded payloads in the first place.
      if (skip_spectrum_ || skip_chromatogram_ || !options_.getFillData() || skipSpectrumPeaks_())
      {
        return;
      }

      const std::string& current_tag = open_tags_.back();

      if (current_tag == "binary"sv)
      {
        if (skipBinaryDataArray_()) { return; }
        // Since we convert a Base64 string here, it can only contain plain ASCII
        sm_.appendASCII(chars, length, bin_data_.back().base64);
      }
      else if (current_tag == "offset"sv || current_tag == "indexListOffset"sv || current_tag == "fileChecksum"sv)
      {
        //do nothing for
        // - index
        // - checksum
        // - binary chromatogram data
      }
      else
      {
        /*std::string transcoded_chars2 = sm_.convert(chars);
        StringUtils::trim(transcoded_chars2);
        if (transcoded_chars2 != "")
        {
          warning(LOAD,std::string("Unhandled character content in tag '") + current_tag + "': " +
              transcoded_chars2);
        }
        */
      }
    }


    void MzMLHandler::onStartElement(const char16_t* qname, const XMLAttributes& attributes)
    {
      startElement_(sm_.convert(qname), attributes);
    }

    bool MzMLHandler::tryOnStartElementUTF8(std::string_view qname, const XMLAttributes& attributes)
    {
      // A subclass may override only onStartElement (see tryOnCharactersUTF8).
      if (typeid(*this) != typeid(MzMLHandler)) { return false; }
      startElement_(qname, attributes);
      return true;
    }

    void MzMLHandler::startElement_(std::string_view tag_name, const XMLAttributes& attributes)
    {
      constexpr char16_t s_count[] = {'c','o','u','n','t', 0};
      constexpr char16_t s_default_array_length[] = { 'd','e','f','a','u','l','t','A','r','r','a','y','L','e','n','g','t','h' , 0};
      constexpr char16_t s_array_length[] = { 'a','r','r','a','y','L','e','n','g','t','h' , 0};
      constexpr char16_t s_accession[] = { 'a','c','c','e','s','s','i','o','n' , 0};
      constexpr char16_t s_name[] = { 'n','a','m','e' , 0};
      constexpr char16_t s_type[] = { 't','y','p','e' , 0};
      constexpr char16_t s_value[] = { 'v','a','l','u','e' , 0};
      constexpr char16_t s_unit_accession[] = { 'u','n','i','t','A','c','c','e','s','s','i','o','n' , 0};
      constexpr char16_t s_id[] = { 'i','d' , 0};
      constexpr char16_t s_ref[] = { 'r','e','f' , 0};
      constexpr char16_t s_version[] = { 'v','e','r','s','i','o','n' , 0};
      constexpr char16_t s_version_mzml[] = { 'm','z','M','L',':','v','e','r','s','i','o','n' , 0};
      constexpr char16_t s_order[] = { 'o','r','d','e','r' , 0};
      constexpr char16_t s_location[] = { 'l','o','c','a','t','i','o','n' , 0};
      constexpr char16_t s_sample_ref[] = { 's','a','m','p','l','e','R','e','f' , 0};
      constexpr char16_t s_software_ref[] = { 's','o','f','t','w','a','r','e','R','e','f' , 0};
      constexpr char16_t s_source_file_ref[] = { 's','o','u','r','c','e','F','i','l','e','R','e','f' , 0};
      constexpr char16_t s_spectrum_ref[] = { 's','p','e','c','t','r','u','m','R','e','f' , 0};
      constexpr char16_t s_default_instrument_configuration_ref[] = { 'd','e','f','a','u','l','t','I','n','s','t','r','u','m','e','n','t','C','o','n','f','i','g','u','r','a','t','i','o','n','R','e','f' , 0};
      constexpr char16_t s_instrument_configuration_ref[] = { 'i','n','s','t','r','u','m','e','n','t','C','o','n','f','i','g','u','r','a','t','i','o','n','R','e','f' , 0};
      constexpr char16_t s_default_data_processing_ref[] = { 'd','e','f','a','u','l','t','D','a','t','a','P','r','o','c','e','s','s','i','n','g','R','e','f' , 0};
      constexpr char16_t s_data_processing_ref[] = { 'd','a','t','a','P','r','o','c','e','s','s','i','n','g','R','e','f' , 0};
      constexpr char16_t s_start_time_stamp[] = { 's','t','a','r','t','T','i','m','e','S','t','a','m','p' , 0};
      constexpr char16_t s_external_spectrum_id[] = { 'e','x','t','e','r','n','a','l','S','p','e','c','t','r','u','m','I','D' , 0};
      // constexpr char16_t s_default_source_file_ref[] = { 'd','e','f','a','u','l','t','S','o','u','r','c','e','F','i','l','e','R','e','f' , 0};
      constexpr char16_t s_scan_settings_ref[] = { 's','c','a','n','S','e','t','t','i','n','g','s','R','e','f' , 0};


      open_tags_.emplace_back(tag_name);
      const std::string& tag = open_tags_.back();

      // do nothing until a spectrum/chromatogram/spectrumList ends
      if (skip_spectrum_ || skip_chromatogram_)
      {
        return;
      }

      // determine parent tag
      const std::string* parent_tag = &tag; // set to some valid string
      if (open_tags_.size() > 1)
      {
        parent_tag = &(*(open_tags_.end() - 2));
      }
      const std::string* parent_parent_tag = &tag; // set to some valid string
      if (open_tags_.size() > 2)
      {
        parent_parent_tag = &(*(open_tags_.end() - 3));
      }

      if (tag == "spectrum"sv)
      {
        // for cppcheck
        constexpr char16_t s_spot_id[] = { 's','p','o','t','I','D', 0 };

        // (the options decide later on whether the spectrum is skipped)
        ++spectra_read_;

        //number of peaks
        spec_ = SpectrumType();
        default_array_length_ = attributeAsInt_(attributes, s_default_array_length);
        //spectrum source file
        std::string source_file_ref;
        if (optionalAttributeAsString_(source_file_ref, attributes, s_source_file_ref))
        {
          if (source_files_.contains(source_file_ref))
          {
            spec_.setSourceFile(source_files_[source_file_ref]);
          }
          else
          {
            OPENMS_LOG_WARN << "Error: unregistered source file reference " << source_file_ref << "." << std::endl;
          }
        }
        //native id
        spec_.setNativeID(attributeAsString_(attributes, s_id));
        //maldi spot id
        std::string maldi_spot_id;
        if (optionalAttributeAsString_(maldi_spot_id, attributes, s_spot_id))
        {
          spec_.setMetaValue("maldi_spot_id", maldi_spot_id);
        }
        //data processing
        std::string data_processing_ref;
        if (optionalAttributeAsString_(data_processing_ref, attributes, s_data_processing_ref))
        {
          spec_.setDataProcessing(processing_[data_processing_ref]);
        }
        else
        {
          spec_.setDataProcessing(processing_[default_processing_]);
        }
      }
      else if (tag == "chromatogram"sv)
      {
        if (options_.getSkipChromatograms() || load_detail_ == XMLHandler::LD_COUNTS_WITHOPTIONS)
        {
          skip_chromatogram_ = true;
          if (load_detail_ == XMLHandler::LD_COUNTS_WITHOPTIONS)
          {
            ++chromatogram_count_;
          }
          return;
        }

        chromatogram_ = ChromatogramType();
        default_array_length_ = attributeAsInt_(attributes, s_default_array_length);
        std::string source_file_ref;
        if (optionalAttributeAsString_(source_file_ref, attributes, s_source_file_ref))
        {
          chromatogram_.setSourceFile(source_files_[source_file_ref]);
        }
        // native id
        chromatogram_.setNativeID(attributeAsString_(attributes, s_id));
        // data processing
        std::string data_processing_ref;
        if (optionalAttributeAsString_(data_processing_ref, attributes, s_data_processing_ref))
        {
          chromatogram_.setDataProcessing(processing_[data_processing_ref]);
        }
        else
        {
          chromatogram_.setDataProcessing(processing_[default_processing_]);
        }
      }
      else if (tag == "spectrumList"sv)
      {
        //default data processing
        default_processing_ = attributeAsString_(attributes, s_default_data_processing_ref);

        //Abort if we need meta data only
        //(parsing ends before </mzML>, so the progress started at <mzML> is ended here, as are the ones below;
        // otherwise the nesting of progress output would grow with every file read this way)
        if (options_.getMetadataOnly())
        {
          pg_outer.endProgress();
          throw EndParsingSoftly(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION);
        }
        scan_count_total_ = attributeAsInt_(attributes, s_count);
        logger_.startProgress(0, scan_count_total_, "loading spectra list");
        in_spectrum_list_ = true;
        // we only want total scan count and chrom count
        if (load_detail_ == XMLHandler::LD_RAWCOUNTS)
        { // in case chromatograms came before spectra, we have all information --> end parsing
          if (chrom_count_total_ != -1)
          {
            logger_.endProgress();
            pg_outer.endProgress();
            throw EndParsingSoftly(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION);
          }
          // or skip the remaining spectra until </spectrumList>
          skip_spectrum_ = true;
        }
        else
        {
          exp_->reserveSpaceSpectra(scan_count_total_);
        }
      }
      else if (tag == "chromatogramList"sv)
      {
        // default data processing
        default_processing_ = attributeAsString_(attributes, s_default_data_processing_ref);

        //Abort if we need meta data only
        if (options_.getMetadataOnly())
        {
          pg_outer.endProgress();
          throw EndParsingSoftly(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION);
        }
        chrom_count_total_ = attributeAsInt_(attributes, s_count);
        logger_.startProgress(0, chrom_count_total_, "loading chromatogram list");
        in_spectrum_list_ = false;

        // we only want total scan count and chrom count
        if (load_detail_ == XMLHandler::LD_RAWCOUNTS)
        { // in case spectra came before chroms, we have all information --> end parsing
          if (scan_count_total_ != -1)
          {
            logger_.endProgress();
            pg_outer.endProgress();
            throw EndParsingSoftly(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION);
          }
          // or skip the remaining chroms until </chromatogramList>
          skip_chromatogram_ = true;
        }
        else if (!options_.getSkipChromatograms())
        {
          exp_->reserveSpaceChromatograms(chrom_count_total_);
        }
      }
      else if (tag == "binaryDataArrayList"sv /* && in_spectrum_list_*/)
      {
        bin_data_.reserve(attributeAsInt_(attributes, s_count));
      }
      else if (tag == "binaryDataArray"sv /* && in_spectrum_list_*/)
      {
        bin_data_.emplace_back();
        bin_data_.back().np_compression = MSNumpressCoder::NONE; // ensure that numpress compression is initially set to none ...
        bin_data_.back().compression = false; // ensure that zlib compression is initially set to none ...
        bin_data_.back().zstd_compression = false; // ... and zstd compression as well

        // array length
        Int array_length = (Int) default_array_length_;
        optionalAttributeAsInt_(array_length, attributes, s_array_length);
        bin_data_.back().size = array_length;

        // data processing
        std::string data_processing_ref;
        if (optionalAttributeAsString_(data_processing_ref, attributes, s_data_processing_ref))
        {
          bin_data_.back().meta.setDataProcessing(processing_[data_processing_ref]);
        }
      }
      else if (tag == "cvParam"sv)
      {
        // The most frequent element: read into reused buffers instead of new strings.
        ParamBuffers_& p = param_buffers_;
        p.value.clear();
        optionalAttributeAsString_(p.value, attributes, s_value);
        p.unit_accession.clear();
        optionalAttributeAsString_(p.unit_accession, attributes, s_unit_accession);
        requiredAttributeAsString_(p.accession, attributes, s_accession);
        requiredAttributeAsString_(p.name, attributes, s_name);
        handleCVParam_(*parent_parent_tag, *parent_tag, p.accession, p.name, p.value, p.unit_accession);
      }
      else if (tag == "userParam"sv)
      {
        ParamBuffers_& p = param_buffers_;
        p.type.clear();
        optionalAttributeAsString_(p.type, attributes, s_type);
        p.value.clear();
        optionalAttributeAsString_(p.value, attributes, s_value);
        p.unit_accession.clear();
        optionalAttributeAsString_(p.unit_accession, attributes, s_unit_accession);
        requiredAttributeAsString_(p.name, attributes, s_name);
        handleUserParam_(*parent_parent_tag, *parent_tag, p.name, p.type, p.value, p.unit_accession);
      }
      else if (tag == "referenceableParamGroup"sv)
      {
        current_id_ = attributeAsString_(attributes, s_id);
      }
      else if (tag == "sourceFile"sv)
      {
        current_id_ = attributeAsString_(attributes, s_id);
        // Name of the source file, without reference to location (either URI or local path). e.g. "control.mzML"
        std::string name_of_file = attributeAsString_(attributes, s_name);

        //URI-formatted location where the file was retrieved.
        std::string path_to_file = attributeAsString_(attributes, s_location);

        // mzML files often deviate from the specification by storing e.g. the full path in the name attribute etc.
        // error: whole path is stored in file name. fix: split into path and file name
        if (path_to_file.empty() && !name_of_file.empty())
        {
          path_to_file = File::path(name_of_file);
          name_of_file = File::basename(name_of_file);
          if (path_to_file == ".")
          {
            path_to_file = "file://./";
          }
        }

        // format URI prefix as in mzML spec.
        if (StringUtils::hasPrefix(path_to_file, "File://"))
        {
          StringUtils::substitute(path_to_file, "File://", "file://");
        }
        if (StringUtils::hasPrefix(path_to_file, "FILE://"))
        {
          StringUtils::substitute(path_to_file, "FILE://", "file://");
        }
        if (StringUtils::hasPrefix(path_to_file, "file:///."))
        {
          StringUtils::substitute(path_to_file, "file:///.", "file://./");
        }

        bool is_relative_path = StringUtils::hasPrefix(path_to_file, "file://./") || StringUtils::hasPrefix(path_to_file, "file://../");

        // ill formed absolute or relative path
        if (!is_relative_path && StringUtils::hasPrefix(path_to_file, "file://") && !StringUtils::hasPrefix(path_to_file, "file:///"))
        {
          warning(LOAD, "Ill formed absolute or relative sourceFile path: " + path_to_file);
        }

        // if possible convert relative path to absolute path
        if (is_relative_path && File::isDirectory(path_to_file))
        {
          std::string normal_path = path_to_file;
          StringUtils::substitute(normal_path, std::string("file://"), std::string("")); // remove URI prefix
          path_to_file = File::toFileURI(normal_path);
        }

        // absolute path to the root: remove additional / otherwise we will get file://// on concatenation
        if (!is_relative_path && path_to_file == "file:///")
        {
          path_to_file = "file://";
        }

        source_files_[current_id_].setNameOfFile(name_of_file);
        source_files_[current_id_].setPathToFile(path_to_file);
      }
      else if (tag == "referenceableParamGroupRef"sv)
      {
        //call handleCVParam_ with the parent tag for each parameter in the group
        std::string ref = attributeAsString_(attributes, s_ref);
        for (Size i = 0; i < ref_param_[ref].size(); ++i)
        {
          handleCVParam_(*parent_parent_tag, *parent_tag, ref_param_[ref][i].accession, ref_param_[ref][i].name, ref_param_[ref][i].value, ref_param_[ref][i].unit_accession);
        }
      }
      else if (tag == "scan"sv)
      {
        Acquisition tmp;
        //source file => meta data
        std::string source_file_ref;
        if (optionalAttributeAsString_(source_file_ref, attributes, s_source_file_ref))
        {
          tmp.setMetaValue("source_file_name", source_files_[source_file_ref].getNameOfFile());
          tmp.setMetaValue("source_file_path", source_files_[source_file_ref].getPathToFile());
        }
        //external spectrum id => meta data
        std::string external_spectrum_id;
        if (optionalAttributeAsString_(external_spectrum_id, attributes, s_external_spectrum_id))
        {
          tmp.setIdentifier(external_spectrum_id);
        }

        //spectrumRef - not really needed

        // Preserve the instrument used for this scan (hybrid instruments may switch analyzers).
        std::string instrument_configuration_ref;
        if (optionalAttributeAsString_(instrument_configuration_ref, attributes, s_instrument_configuration_ref) &&
            instrument_configuration_ref != default_instrument_configuration_ref_)
        {
          tmp.setMetaValue("instrument_configuration_ref", instrument_configuration_ref);
        }

        spec_.getAcquisitionInfo().push_back(std::move(tmp));
      }
      else if (tag == "mzML"sv)
      {
        scan_count_ = 0;
        spectra_read_ = 0;
        chromatogram_count_ = 0;
        scan_count_total_ = -1;
        chrom_count_total_ = -1;


        //check file version against schema version
        std::string file_version;
        if (!(optionalAttributeAsString_(file_version, attributes, s_version) || optionalAttributeAsString_(file_version, attributes, s_version_mzml)) )
        {
          warning(LOAD, "No version attribute in mzML");
        }

        VersionInfo::VersionDetails current_version = VersionInfo::VersionDetails::create(file_version);
        static VersionInfo::VersionDetails mzML_min_version = VersionInfo::VersionDetails::create("1.1.0");

        if (current_version == VersionInfo::VersionDetails::EMPTY)
        {
          warning(LOAD,std::string("Invalid mzML version string '") + file_version + "'. Assuming mzML version " + version_ + "!");
        }
        else
        {
          if (current_version < mzML_min_version)
          {
            fatalError(LOAD,std::string("Only mzML 1.1.0 or higher is supported! This file has version '") + file_version + "'.");
          }
          else if (current_version > VersionInfo::VersionDetails::create(version_))
          {
            warning(LOAD, "The mzML file version (" + file_version + ") is newer than the parser version (" + version_ + "). This might lead to undefined behavior.");
          }
        }

        //handle file accession
        std::string accession;
        if (optionalAttributeAsString_(accession, attributes, s_accession))
        {
          exp_->setIdentifier(accession);
        }
        //handle file id
        std::string id;
        if (optionalAttributeAsString_(id, attributes, s_id))
        {
          exp_->setMetaValue("mzml_id", id);
        }
        pg_outer.startProgress(0, 1, "loading mzML");
      }
      else if (tag == "contact"sv)
      {
        exp_->getContacts().emplace_back();
      }
      else if (tag == "sample"sv)
      {
        current_id_ = attributeAsString_(attributes, s_id);
        std::string name;
        if (optionalAttributeAsString_(name, attributes, s_name))
        {
          samples_[current_id_].setName(name);
        }
      }
      else if (tag == "run"sv)
      {
        //sample
        std::string sample_ref;
        if (optionalAttributeAsString_(sample_ref, attributes, s_sample_ref))
        {
          exp_->setSample(samples_[sample_ref]);
        }
        //instrument
        std::string instrument_ref = attributeAsString_(attributes, s_default_instrument_configuration_ref);
        exp_->setInstrument(instruments_[instrument_ref]);
        exp_->setInstrumentConfigurations(instruments_);
        exp_->getInstrumentConfigurations().erase(instrument_ref);
        default_instrument_configuration_ref_ = instrument_ref;
        //start time
        std::string start_time;
        if (optionalAttributeAsString_(start_time, attributes, s_start_time_stamp))
        {
          exp_->setDateTime(asDateTime_(start_time));
          if (start_time.size() > 19) exp_->setMetaValue("mzml_start_time_stamp", start_time);
        }
        /*
        //defaultSourceFileRef
        std::string default_source_file_ref;
        if (optionalAttributeAsString_(default_source_file_ref, attributes, s_default_source_file_ref))
        {
          exp_->getSourceFiles().push_back(source_files_[default_source_file_ref]);
        }
        */
      }
      else if (tag == "software"sv)
      {
        current_id_ = attributeAsString_(attributes, s_id);
        software_[current_id_].setVersion(attributeAsString_(attributes, s_version));
      }
      else if (tag == "dataProcessing"sv)
      {
        current_id_ = attributeAsString_(attributes, s_id);
      }
      else if (tag == "processingMethod"sv)
      {
        DataProcessingPtr dp(new DataProcessing);
        // See ticket 452: Do NOT remove this try/catch block until foreign
        // software (e.g. ProteoWizard msconvert.exe) produces valid mzML.
        try
        {
          dp->setSoftware(software_[attributeAsString_(attributes, s_software_ref)]);
        }
        catch (Exception::ParseError& /*e*/)
        {
          OPENMS_LOG_ERROR << "Warning: Parsing error, \"processingMethod\" is missing the required attribute \"softwareRef\".\n" <<
          "The software tool which generated this mzML should be fixed. Please notify the maintainers." << std::endl;
        }
        processing_[current_id_].push_back(dp);
        //The order of processing methods is currently ignored
      }
      else if (tag == "instrumentConfiguration"sv)
      {
        current_id_ = attributeAsString_(attributes, s_id);

        //scan settings
        std::string scan_settings_ref;
        if (optionalAttributeAsString_(scan_settings_ref, attributes, s_scan_settings_ref))
        {
          warning(LOAD, "Unhandled attribute 'scanSettingsRef' in 'instrumentConfiguration' tag.");
        }
      }
      else if (tag == "softwareRef"sv)
      {
        //Set the software of the instrument
        instruments_[current_id_].setSoftware(software_[attributeAsString_(attributes, s_ref)]);
      }
      else if (tag == "source"sv)
      {
        instruments_[current_id_].getIonSources().emplace_back();
        instruments_[current_id_].getIonSources().back().setOrder(attributeAsInt_(attributes, s_order));
      }
      else if (tag == "analyzer"sv)
      {
        instruments_[current_id_].getMassAnalyzers().emplace_back();
        instruments_[current_id_].getMassAnalyzers().back().setOrder(attributeAsInt_(attributes, s_order));
      }
      else if (tag == "detector"sv)
      {
        instruments_[current_id_].getIonDetectors().emplace_back();
        instruments_[current_id_].getIonDetectors().back().setOrder(attributeAsInt_(attributes, s_order));
      }
      else if (tag == "precursor"sv)
      {
        if (in_spectrum_list_)
        {
          //initialize
          spec_.getPrecursors().emplace_back();

          //source file => meta data
          std::string source_file_ref;
          if (optionalAttributeAsString_(source_file_ref, attributes, s_source_file_ref))
          {
            spec_.getPrecursors().back().setMetaValue("source_file_name", source_files_[source_file_ref].getNameOfFile());
            spec_.getPrecursors().back().setMetaValue("source_file_path", source_files_[source_file_ref].getPathToFile());
          }
          //external spectrum id => meta data
          std::string external_spectrum_id;
          if (optionalAttributeAsString_(external_spectrum_id, attributes, s_external_spectrum_id))
          {
            spec_.getPrecursors().back().setMetaValue("external_spectrum_id", external_spectrum_id);
          }

          //spectrum_ref => meta data
          std::string spectrum_ref;
          if (optionalAttributeAsString_(spectrum_ref, attributes, s_spectrum_ref))
          {
            spec_.getPrecursors().back().setMetaValue("spectrum_ref",  spectrum_ref);
          }
          //reset selected ion count
          selected_ion_count_ = 0;
        }
        else
        {
          chromatogram_.setPrecursor(Precursor());

          std::string source_file_ref;
          if (optionalAttributeAsString_(source_file_ref, attributes, s_source_file_ref))
          {
            chromatogram_.getPrecursor().setMetaValue("source_file_name", source_files_[source_file_ref].getNameOfFile());
            chromatogram_.getPrecursor().setMetaValue("source_file_path", source_files_[source_file_ref].getPathToFile());
          }

          std::string external_spectrum_id;
          if (optionalAttributeAsString_(external_spectrum_id, attributes, s_external_spectrum_id))
          {
            chromatogram_.getPrecursor().setMetaValue("external_spectrum_id", external_spectrum_id);
          }
          selected_ion_count_ = 0;
        }
      }
      else if (tag == "product"sv)
      {
        //initialize
        if (in_spectrum_list_)
        {
          spec_.getProducts().emplace_back();
        }
        else
        {
          chromatogram_.setProduct(Product());
        }
      }
      else if (tag == "selectedIon"sv)
      {
        //increase selected ion count
        ++selected_ion_count_;
      }
      else if (tag == "selectedIonList"sv)
      {
        //Warn if more than one selected ion is present
        if (attributeAsInt_(attributes, s_count) > 1)
        {
          warning(LOAD, "OpenMS can currently handle only one selection ion per precursor! Only the first ion is loaded!");
        }
      }
      else if (tag == "scanWindow"sv)
      {
        spec_.getInstrumentSettings().getScanWindows().emplace_back();
      }
    }

    void MzMLHandler::onEndElement(const char16_t* qname)
    {
      endElement_(sm_.convert(qname));
    }

    bool MzMLHandler::tryOnEndElementUTF8(std::string_view qname)
    {
      if (typeid(*this) != typeid(MzMLHandler)) { return false; }
      endElement_(qname);
      return true;
    }

    void MzMLHandler::endElement_(std::string_view tag_name)
    {
      open_tags_.pop_back();

      if (tag_name == "spectrum"sv)
      {
        if (!skip_spectrum_)
        {
          // catch errors stemming from confusion about elution time and scan time
          if (!rt_set_ && spec_.metaValueExists("elution time (seconds)"))
          {
            spec_.setRT(spec_.getMetaValue("elution time (seconds)"));
          }
          /* this is too hot (could be SRM as well? -- check!):
          // correct spectrum type if possible (i.e., make it more specific)
          if (spec_.getInstrumentSettings().getScanMode() == InstrumentSettings::ScanMode::MASSSPECTRUM)
          {
          if (spec_.getMSLevel() <= 1) spec_.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::MS1SPECTRUM);
          else                         spec_.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::MSNSPECTRUM);
          }
          */

          // Move current data to (temporary) spectral data object
          const bool fill = options_.getFillData() && !skipSpectrumPeaks_(); // (before spec_ is moved)
          SpectrumData tmp;
          tmp.spectrum = std::move(spec_);
          tmp.default_array_length = default_array_length_;
          if (fill)
          {
            tmp.data = std::move(bin_data_);
          }
          // append current spectral data to buffer
          spectrum_data_.push_back(std::move(tmp));

          if (spectrum_data_.size() >= options_.getMaxDataPoolSize())
          {
            populateSpectraWithData_();
          }
        }

        switch (load_detail_)
        {
          case XMLHandler::LD_ALLDATA:
          case XMLHandler::LD_COUNTS_WITHOPTIONS:
            skip_spectrum_ = false; // don't skip the next spectrum (unless via options later)
            break;
          case XMLHandler::LD_RAWCOUNTS:
            skip_spectrum_ = true; // we always skip spectra; we only need the outer <spectrumList/chromatogramList count=...>
            break;
        }

        rt_set_ = false;
        logger_.nextProgress();
        bin_data_.clear();
        default_array_length_ = 0;
      }
      else if (tag_name == "chromatogram"sv)
      {
        if (!skip_chromatogram_)
        {

          // Move current data to (temporary) spectral data object
          ChromatogramData tmp;
          tmp.default_array_length = default_array_length_;
          tmp.chromatogram = std::move(chromatogram_);
          if (options_.getFillData())
          {
            tmp.data = std::move(bin_data_);
          }
          // append current spectral data to buffer
          chromatogram_data_.push_back(std::move(tmp));

          if (chromatogram_data_.size() >= options_.getMaxDataPoolSize())
          {
            populateChromatogramsWithData_();
          }
        }

        switch (load_detail_)
        {
          case XMLHandler::LD_ALLDATA:
          case XMLHandler::LD_COUNTS_WITHOPTIONS:
            skip_chromatogram_ = false; // don't skip the next chrom
            break;
          case XMLHandler::LD_RAWCOUNTS:
            skip_chromatogram_ = true; // we always skip chroms; we only need the outer <spectrumList/chromatogramList count=...>
            break;
        }

        logger_.nextProgress();
        bin_data_.clear();
        default_array_length_ = 0;
      }
      else if (tag_name == "spectrumList"sv)
      {
        skip_spectrum_ = false; // no more spectra to come, so stop skipping (for the LD_RAWCOUNTS case)
        in_spectrum_list_ = false;
        logger_.endProgress();
      }
      else if (tag_name == "chromatogramList"sv)
      {
        skip_chromatogram_ = false; // no more chromatograms to come, so stop skipping
        in_spectrum_list_ = false;
        logger_.endProgress();
      }
      else if (tag_name == "sourceFileList"sv)
      {
        for (auto const& ref_sourcefile : source_files_)
        {
          auto& sfs = exp_->getSourceFiles();
          // only store source files once
          if (std::find(sfs.begin(), sfs.end(), ref_sourcefile.second) == sfs.end())
          {
            exp_->getSourceFiles().push_back(ref_sourcefile.second);
          }
        }
      }
      else if (tag_name == "mzML"sv)
      {
        ref_param_.clear();
        current_id_ = "";
        source_files_.clear();
        samples_.clear();
        software_.clear();
        instruments_.clear();
        processing_.clear();

        // Flush the remaining data
        populateSpectraWithData_();
        populateChromatogramsWithData_();
        // we cannot query the offset within the file when SAX'ing it, so we can only report I/O at the very end;
        // remote URIs have no local size (File::fileSize() returns -1): no I/O rate then
        const UInt64 size = File::fileSize(file_);
        pg_outer.endProgress(size == static_cast<UInt64>(-1) ? 0 : size);
      }
    }

    void MzMLHandler::requiredAttributeAsString_(std::string& value, const XMLAttributes& attributes, const char16_t* name) const
    {
      if (!attributes.valueUTF8(name, value))
      {
        fatalError(LOAD, std::string("Required attribute '") + sm_.convert(name) + "' not present!");
      }
    }

    void MzMLHandler::handleCVParam_(const std::string& parent_parent_tag,
                                     const std::string& parent_tag,
                                     const std::string& accession,
                                     const std::string& name,
                                     const std::string& value,
                                     const std::string& unit_accession)
    {
      // "MS:" accessions have a fixed width: compare their numbers instead of strings below
      const int ms_accession = msAccessionNumber(accession);

      // the actual value stored in the CVParam
      DataValue termValue = XMLHandler::cvParamToValue(cv_, parent_tag, accession, name, value, unit_accession);

      if (termValue == DataValue::EMPTY) return; // conversion failed (warning message was emitted in cvParamToValue())

      //------------------------- run ----------------------------
      if (parent_tag == "run"sv)
      {
        //MS:1000857 ! run attribute
        if (ms_accession == 1000858) //fraction identifier
        {
          exp_->setFractionIdentifier(value);
        }
        else
        {
          warning(LOAD,std::string("Unhandled cvParam '") + accession + "' in tag '" + parent_tag + "'.");
        }
      }
      //------------------------- binaryDataArray ----------------------------
      else if (parent_tag == "binaryDataArray"sv)
      {
        // precision, compression, units and the array name (shared with MzMLSpectrumDecoder)
        if (!MzMLHandlerHelper::handleBinaryDataArrayCVParam(bin_data_, accession, value, name, unit_accession))
        {
          warning(LOAD,std::string("Unhandled cvParam '") + accession + "' in tag '" + parent_tag + "'.");
        }
      }
      //------------------------- spectrum ----------------------------
      else if (parent_tag == "spectrum"sv)
      {
        //spectrum type
        if (ms_accession == 1000294) //mass spectrum
        {
          spec_.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::MASSSPECTRUM);
        }
        else if (ms_accession == 1000579) //MS1 spectrum
        {
          spec_.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::MS1SPECTRUM);
        }
        else if (ms_accession == 1000580) //MSn spectrum
        {
          spec_.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::MSNSPECTRUM);
        }
        else if (ms_accession == 1000581) //CRM spectrum
        {
          spec_.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::CRM);
        }
        else if (ms_accession == 1000582) //SIM spectrum
        {
          spec_.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::SIM);
        }
        else if (ms_accession == 1000583) //SRM spectrum
        {
          spec_.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::SRM);
        }
        else if (ms_accession == 1000804) //electromagnetic radiation spectrum
        {
          spec_.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::EMR);
        }
        else if (ms_accession == 1000805) //emission spectrum
        {
          spec_.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::EMISSION);
        }
        else if (ms_accession == 1000806) //absorption spectrum
        {
          spec_.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::ABSORPTION);
        }
        else if (ms_accession == 1000325) //constant neutral gain spectrum
        {
          spec_.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::CNG);
        }
        else if (ms_accession == 1000326) //constant neutral loss spectrum
        {
          spec_.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::CNL);
        }
        else if (ms_accession == 1000341) //precursor ion spectrum
        {
          spec_.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::PRECURSOR);
        }
        else if (ms_accession == 1000789) //enhanced multiply charged spectrum
        {
          spec_.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::EMC);
        }
        else if (ms_accession == 1000790) //time-delayed fragmentation spectrum
        {
          spec_.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::TDF);
        }
        //spectrum representation
        else if (ms_accession == 1000127) //centroid spectrum
        {
          spec_.setType(SpectrumSettings::SpectrumType::CENTROID);
        }
        else if (ms_accession == 1000128) //profile spectrum
        {
          spec_.setType(SpectrumSettings::SpectrumType::PROFILE);
        }
        else if (ms_accession == 1000525) //spectrum representation
        {
          spec_.setType(SpectrumSettings::SpectrumType::UNKNOWN);
        }
        else if (ms_accession == 1003441) //ion mobility centroid frame
        {
          spec_.setIMPeakType(IMPeakType::IM_CENTROIDED);
        }
        // spectrum attribute
        else if (ms_accession == 1000511) //ms level
        {
          spec_.setMSLevel(StringUtils::toInt32(value));

          if (options_.hasMSLevels() && !options_.containsMSLevel(spec_.getMSLevel()))
          {
            skip_spectrum_ = true;
          }
          else
          { // MS level is ok
            if (load_detail_ == XMLHandler::LD_COUNTS_WITHOPTIONS)
            { //, and we only want to count
              // , but do not skip the spectrum yet if (load_detail_ == XMLHandler::LD_COUNTS_WITHOPTIONS), since it might be outside the RT range (so should not count)
              //skip_spectrum_ = false; // it is false right now... keep it that way
            }
          }

        }
        else if (ms_accession == 1000497) // deprecated: zoom scan is now a scan attribute
        {
          OPENMS_LOG_DEBUG << "MS:1000497 - zoom scan is now a scan attribute. Reading it for backwards compatibility reasons as spectrum attribute."
                           << " You can make this warning go away by converting this file using FileConverter to a newer version of the PSI ontology."
                           << " Or by using a recent converter that supports the newest PSI ontology."
                           << std::endl;
          spec_.getInstrumentSettings().setZoomScan(true);
        }
        else if (ms_accession == 1000285) //total ion current
        {
          //No member => meta data
          spec_.setMetaValue("total ion current", termValue);
        }
        else if (ms_accession == 1000504) //base peak m/z
        {
          //No member => meta data
          spec_.setMetaValue("base peak m/z", termValue);
        }
        else if (ms_accession == 1000618 || ms_accession == 1000619) // observed wavelength limits
        {
          spec_.setMetaValue(cv_.getTerm(accession).name, termValue);
        }
        else if (ms_accession == 1000505) //base peak intensity
        {
          //No member => meta data
          spec_.setMetaValue("base peak intensity", termValue);
        }
        else if (ms_accession == 1000527) //highest observed m/z
        {
          //No member => meta data
          spec_.setMetaValue("highest observed m/z", termValue);
        }
        else if (ms_accession == 1000528) //lowest observed m/z
        {
          //No member => meta data
          spec_.setMetaValue("lowest observed m/z", termValue);
        }
        else if (ms_accession == 1000618) //highest observed wavelength
        {
          //No member => meta data
          spec_.setMetaValue("highest observed wavelength", termValue);
        }
        else if (ms_accession == 1000619) //lowest observed wavelength
        {
          //No member => meta data
          spec_.setMetaValue("lowest observed wavelength", termValue);
        }
        else if (ms_accession == 1000796) //spectrum title
        {
          //No member => meta data
          spec_.setMetaValue("spectrum title", termValue);
        }
        else if (ms_accession == 1000797) //peak list scans
        {
          //No member => meta data
          spec_.setMetaValue("peak list scans", termValue);
        }
        else if (ms_accession == 1000798) //peak list raw scans
        {
          //No member => meta data
          spec_.setMetaValue("peak list raw scans", termValue);
        }
        else if (ms_accession == 1001581) //FAIMS compensation voltage
        {
          // According to the PSI-MS ontology this term should be stored below the "scan" and not "spectrum" parent.
          // Some pwiz version put this term on the "spectrum" level so we also read it here.
          //TODO CV term is wrongly annotated without an xref data type -> cast to double
          spec_.setDriftTime(StringUtils::toDouble(value));
          spec_.setDriftTimeUnit(DriftTimeUnit::FAIMS_COMPENSATION_VOLTAGE);
        }
        //scan polarity
        else if (ms_accession == 1000129) //negative scan
        {
          spec_.getInstrumentSettings().setPolarity(IonSource::Polarity::NEGATIVE);
        }
        else if (ms_accession == 1000130) //positive scan
        {
          spec_.getInstrumentSettings().setPolarity(IonSource::Polarity::POSITIVE);
        }
        else
          warning(LOAD,std::string("Unhandled cvParam '") + accession + "' in tag '" + parent_tag + "'.");
      }
      //------------------------- scanWindow ----------------------------
      else if (parent_tag == "scanWindow"sv)
      {
        if (!unit_accession.empty() && unit_accession != "MS:1000040"sv) spec_.getInstrumentSettings().getScanWindows().back().setMetaValue("unit_accession", unit_accession);
        if (ms_accession == 1000501) //scan window lower limit
        {
          spec_.getInstrumentSettings().getScanWindows().back().begin = StringUtils::toDouble(value);
        }
        else if (ms_accession == 1000500) //scan window upper limit
        {
          spec_.getInstrumentSettings().getScanWindows().back().end = StringUtils::toDouble(value);
        }
        else
          warning(LOAD,std::string("Unhandled cvParam '") + accession + "' in tag '" + parent_tag + "'.");
      }
      //------------------------- referenceableParamGroup ----------------------------
      else if (parent_tag == "referenceableParamGroup"sv)
      {
        SemanticValidator::CVTerm term;
        term.accession = accession;
        term.name = name;
        term.value = value;
        term.unit_accession = unit_accession;
        ref_param_[current_id_].push_back(std::move(term));
      }
      //------------------------- selectedIon ----------------------------
      else if (parent_tag == "selectedIon"sv)
      {
        //parse only the first selected ion
        if (selected_ion_count_ > 1)
        {
          return;
        }
        if (ms_accession == 1000744) //selected ion m/z
        {
          double this_mz = StringUtils::toDouble(value);
          Precursor& precursor = in_spectrum_list_ ?
            spec_.getPrecursors().back() : chromatogram_.getPrecursor();
          if (this_mz != precursor.getMZ())
          {
            if (options_.getPrecursorMZSelectedIon())
            {
              // overwrite the m/z of the isolation window:
              precursor.setMetaValue("isolation window target m/z",
                                     precursor.getMZ());
              precursor.setMZ(this_mz);
              // Check if precursor m/z is within specified range (when using selected ion m/z)
              if (in_spectrum_list_ && options_.hasPrecursorMZRange() &&
                  !options_.getPrecursorMZRange().encloses(DPosition<1>(this_mz)))
              {
                skip_spectrum_ = true;
              }
            }
            else // keep precursor m/z from isolation window
            {
              precursor.setMetaValue("selected ion m/z", this_mz);
            }
          }
          // don't need to do anything if the two m/z values are the same
        }
        else if (ms_accession == 1000041) //charge state
        {
          if (in_spectrum_list_)
          {
            spec_.getPrecursors().back().setCharge(StringUtils::toInt32(value));
          }
          else
          {
            chromatogram_.getPrecursor().setCharge(StringUtils::toInt32(value));
          }
        }
        else if (ms_accession == 1000042) //peak intensity
        {
          Precursor& precursor = in_spectrum_list_ ? spec_.getPrecursors().back() : chromatogram_.getPrecursor();
          precursor.setIntensity(StringUtils::toDouble(value));
          if (!unit_accession.empty() && unit_accession != "MS:1000132"sv) precursor.setMetaValue("peak intensity unit accession", unit_accession);
        }
        else if (ms_accession == 1000633) //possible charge state
        {
          if (in_spectrum_list_)
          {
            spec_.getPrecursors().back().getPossibleChargeStates().push_back(StringUtils::toInt32(value));
          }
          else
          {
            chromatogram_.getPrecursor().getPossibleChargeStates().push_back(StringUtils::toInt32(value));
          }
        }
        else if (ms_accession == 1002476 || ms_accession == 1002815 || ms_accession == 1001581 || ms_accession == 1002954) //ion mobility drift time, FAIMS CV, or CCS
        {
          // Drift time may be a property of the precursor (in case we are
          // acquiring a fragment ion spectrum) or of the spectrum itself.
          // According to the updated OBO, it can be a precursor or a scan
          // attribute.
          //
          // If we find here, this relates to a particular precursor. We still
          // also store it in MSSpectrum in case a client only checks there.
          // In most cases, there is a single precursor with a single drift
          // time.
          //
          // Note that milliseconds, VSSC, FAIMS CV, and CCS are valid units

          auto unit = DriftTimeUnit::MILLISECOND;
          if (ms_accession == 1002476)
          {
            unit = DriftTimeUnit::MILLISECOND;
          }
          else if (ms_accession == 1002815)
          {
            unit = DriftTimeUnit::VSSC;
          }
          else if (ms_accession == 1001581)
          {
            unit = DriftTimeUnit::FAIMS_COMPENSATION_VOLTAGE;
          }
          else if (ms_accession == 1002954)
          {
            unit = DriftTimeUnit::CCS;
          }

          if (in_spectrum_list_)
          {
            spec_.getPrecursors().back().setDriftTime(StringUtils::toDouble(value));
            spec_.setDriftTime(StringUtils::toDouble(value));
            spec_.setDriftTimeUnit(unit);
            spec_.getPrecursors().back().setDriftTimeUnit(unit);
          }
          else
          {
            chromatogram_.getPrecursor().setDriftTime(StringUtils::toDouble(value));
            chromatogram_.getPrecursor().setDriftTimeUnit(unit);
          }
        }
        else
        {
          warning(LOAD,std::string("Unhandled cvParam '") + accession + "' in tag '" + parent_tag + "'.");
        }
      }
      //------------------------- activation ----------------------------
      else if (parent_tag == "activation"sv)
      {
        //precursor activation attribute
        if (in_spectrum_list_)
        {
          if (ms_accession == 1000245) //charge stripping
          {
            //No member => meta data
            spec_.getPrecursors().back().setMetaValue("charge stripping",std::string("true"));
          }
          else if (ms_accession == 1000045) //collision energy (ev)
          {
            //No member => meta data
            spec_.getPrecursors().back().setMetaValue("collision energy", termValue);
          }
          else if (ms_accession == 1000412) //buffer gas
          {
            //No member => meta data
            spec_.getPrecursors().back().setMetaValue("buffer gas", termValue);
          }
          else if (ms_accession == 1000419) //collision gas
          {
            //No member => meta data
            spec_.getPrecursors().back().setMetaValue("collision gas", termValue);
          }
          else if (ms_accession == 1000509) //activation energy (ev)
          {
            spec_.getPrecursors().back().setActivationEnergy(StringUtils::toDouble(value));
          }
          else if (ms_accession == 1000138) //normalized collision energy (percent)
          {
            //No member => meta data
            spec_.getPrecursors().back().setMetaValue("normalized collision energy", termValue);
          }
          else if (ms_accession == 1000869) //collision gas pressure
          {
            //No member => meta data
            spec_.getPrecursors().back().setMetaValue("collision gas pressure", termValue);
          }
          //dissociation method
          else if (ms_accession == 1000044) //dissociation method
          {
            //nothing to do here
          }
          else if (ms_accession == 1000133) //collision-induced dissociation
          {
            spec_.getPrecursors().back().getActivationMethods().insert(Precursor::ActivationMethod::CID);
          }
          else if (ms_accession == 1000134) //plasma desorption
          {
            spec_.getPrecursors().back().getActivationMethods().insert(Precursor::ActivationMethod::PD);
          }
          else if (ms_accession == 1000135) //post-source decay
          {
            spec_.getPrecursors().back().getActivationMethods().insert(Precursor::ActivationMethod::PSD);
          }
          else if (ms_accession == 1000136) //surface-induced dissociation
          {
            spec_.getPrecursors().back().getActivationMethods().insert(Precursor::ActivationMethod::SID);
          }
          else if (ms_accession == 1000242) //blackbody infrared radiative dissociation
          {
            spec_.getPrecursors().back().getActivationMethods().insert(Precursor::ActivationMethod::BIRD);
          }
          else if (ms_accession == 1000250) //electron capture dissociation
          {
            spec_.getPrecursors().back().getActivationMethods().insert(Precursor::ActivationMethod::ECD);
          }
          else if (ms_accession == 1000262) //infrared multiphoton dissociation
          {
            spec_.getPrecursors().back().getActivationMethods().insert(Precursor::ActivationMethod::IMD);
          }
          else if (ms_accession == 1000282) //sustained off-resonance irradiation
          {
            spec_.getPrecursors().back().getActivationMethods().insert(Precursor::ActivationMethod::SORI);
          }
          else if (ms_accession == 1000422) //beam-type collision-induced dissociation / HCD
          {
            spec_.getPrecursors().back().getActivationMethods().insert(Precursor::ActivationMethod::HCD);
          }
          else if (ms_accession == 1002472) //trap-type collision-induced dissociation
          {
            spec_.getPrecursors().back().getActivationMethods().insert(Precursor::ActivationMethod::TRAP);
          }
          else if (ms_accession == 1002481) //high-energy collision-induced dissociation
          {
            spec_.getPrecursors().back().getActivationMethods().insert(Precursor::ActivationMethod::HCID);
          }
          else if (ms_accession == 1000433) //low-energy collision-induced dissociation
          {
            spec_.getPrecursors().back().getActivationMethods().insert(Precursor::ActivationMethod::LCID);
          }
          else if (ms_accession == 1000435) //photodissociation
          {
            spec_.getPrecursors().back().getActivationMethods().insert(Precursor::ActivationMethod::PHD);
          }
          else if (ms_accession == 1000598) //electron transfer dissociation
          {
            spec_.getPrecursors().back().getActivationMethods().insert(Precursor::ActivationMethod::ETD);
          }
          else if (ms_accession == 1002679 || ms_accession == 1002678 || ms_accession == 1002680)
          {
            // supplemental collision-induced dissociation / supplemental beam-type collision-induced
            // dissociation / supplemental collision energy: keep the terms verbatim for a lossless
            // round trip and also record the combined method (ETciD / EThcD) that downstream
            // consumers expect (see https://github.com/compomics/ThermoRawFileParser/issues/182).
            spec_.getPrecursors().back().setMetaValue(cv_.getTerm(accession).name, termValue);
            if (ms_accession == 1002679)
            {
              spec_.getPrecursors().back().getActivationMethods().insert(Precursor::ActivationMethod::ETciD);
            }
            else if (ms_accession == 1002678)
            {
              spec_.getPrecursors().back().getActivationMethods().insert(Precursor::ActivationMethod::EThcD);
            }
          }
          else if (ms_accession == 1003182) //electron transfer and collision-induced dissociation
          {
            spec_.getPrecursors().back().getActivationMethods().insert(Precursor::ActivationMethod::ETciD);
          }
          else if (ms_accession == 1002631) //electron transfer and higher-energy collision dissociation
          {
            spec_.getPrecursors().back().getActivationMethods().insert(Precursor::ActivationMethod::EThcD);
          }
          else if (ms_accession == 1000599) //pulsed q dissociation
          {
            spec_.getPrecursors().back().getActivationMethods().insert(Precursor::ActivationMethod::PQD);
          }
          else if (ms_accession == 1001880) //in-source collision-induced dissociation
          {
            spec_.getPrecursors().back().getActivationMethods().insert(Precursor::ActivationMethod::INSOURCE);
          }
          else if (ms_accession == 1002000) //LIFT
          {
            spec_.getPrecursors().back().getActivationMethods().insert(Precursor::ActivationMethod::LIFT);
          }
          else if (cv_.isChildOf(accession, "MS:1000044"))
          {
            spec_.getPrecursors().back().setMetaValue(cv_.getTerm(accession).name, termValue);
          }
          else
            warning(LOAD,std::string("Unhandled cvParam '") + accession + "' in tag '" + parent_tag + "'.");
        }
        else
        {
          if (ms_accession == 1000245) //charge stripping
          {
            //No member => meta data
            chromatogram_.getPrecursor().setMetaValue("charge stripping",std::string("true"));
          }
          else if (ms_accession == 1000045) //collision energy (ev)
          {
            //No member => meta data
            chromatogram_.getPrecursor().setMetaValue("collision energy", termValue);
          }
          else if (ms_accession == 1000412) //buffer gas
          {
            //No member => meta data
            chromatogram_.getPrecursor().setMetaValue("buffer gas", termValue);
          }
          else if (ms_accession == 1000419) //collision gas
          {
            //No member => meta data
            chromatogram_.getPrecursor().setMetaValue("collision gas", termValue);
          }
          else if (ms_accession == 1000509) //activation energy (ev)
          {
            chromatogram_.getPrecursor().setActivationEnergy(StringUtils::toDouble(value));
          }
          else if (ms_accession == 1000138) //normalized collision energy (percent)
          {
            //No member => meta data
            chromatogram_.getPrecursor().setMetaValue("normalized collision energy", termValue);
          }
          else if (ms_accession == 1000869) //collision gas pressure
          {
            //No member => meta data
            chromatogram_.getPrecursor().setMetaValue("collision gas pressure", termValue);
          }
          //dissociation method
          else if (ms_accession == 1000044) //dissociation method
          {
            //nothing to do here
          }
          else if (ms_accession == 1000133) //collision-induced dissociation
          {
            chromatogram_.getPrecursor().getActivationMethods().insert(Precursor::ActivationMethod::CID);
          }
          else if (ms_accession == 1000134) //plasma desorption
          {
            chromatogram_.getPrecursor().getActivationMethods().insert(Precursor::ActivationMethod::PD);
          }
          else if (ms_accession == 1000135) //post-source decay
          {
            chromatogram_.getPrecursor().getActivationMethods().insert(Precursor::ActivationMethod::PSD);
          }
          else if (ms_accession == 1000136) //surface-induced dissociation
          {
            chromatogram_.getPrecursor().getActivationMethods().insert(Precursor::ActivationMethod::SID);
          }
          else if (ms_accession == 1000242) //blackbody infrared radiative dissociation
          {
            chromatogram_.getPrecursor().getActivationMethods().insert(Precursor::ActivationMethod::BIRD);
          }
          else if (ms_accession == 1000250) //electron capture dissociation
          {
            chromatogram_.getPrecursor().getActivationMethods().insert(Precursor::ActivationMethod::ECD);
          }
          else if (ms_accession == 1000262) //infrared multiphoton dissociation
          {
            chromatogram_.getPrecursor().getActivationMethods().insert(Precursor::ActivationMethod::IMD);
          }
          else if (ms_accession == 1000282) //sustained off-resonance irradiation
          {
            chromatogram_.getPrecursor().getActivationMethods().insert(Precursor::ActivationMethod::SORI);
          }
          else if (ms_accession == 1000422) //beam-type collision-induced dissociation / HCD
          {
            chromatogram_.getPrecursor().getActivationMethods().insert(Precursor::ActivationMethod::HCD);
          }
          else if (ms_accession == 1002472) //trap-type collision-induced dissociation
          {
            chromatogram_.getPrecursor().getActivationMethods().insert(Precursor::ActivationMethod::TRAP);
          }
          else if (ms_accession == 1002481) //high-energy collision-induced dissociation
          {
            chromatogram_.getPrecursor().getActivationMethods().insert(Precursor::ActivationMethod::HCID);
          }
          else if (ms_accession == 1000433) //low-energy collision-induced dissociation
          {
            chromatogram_.getPrecursor().getActivationMethods().insert(Precursor::ActivationMethod::LCID);
          }
          else if (ms_accession == 1000435) //photodissociation
          {
            chromatogram_.getPrecursor().getActivationMethods().insert(Precursor::ActivationMethod::PHD);
          }
          else if (ms_accession == 1000598) //electron transfer dissociation
          {
            chromatogram_.getPrecursor().getActivationMethods().insert(Precursor::ActivationMethod::ETD);
          }
          else if (ms_accession == 1003182) //electron transfer and collision-induced dissociation
          {
            chromatogram_.getPrecursor().getActivationMethods().insert(Precursor::ActivationMethod::ETciD);
          }
          else if (ms_accession == 1002631) //electron transfer and higher-energy collision dissociation
          {
            chromatogram_.getPrecursor().getActivationMethods().insert(Precursor::ActivationMethod::EThcD);
          }
          else if (ms_accession == 1000599) //pulsed q dissociation
          {
            chromatogram_.getPrecursor().getActivationMethods().insert(Precursor::ActivationMethod::PQD);
          }
          else if (ms_accession == 1001880) //in-source collision-induced dissociation
          {
            chromatogram_.getPrecursor().getActivationMethods().insert(Precursor::ActivationMethod::INSOURCE);
          }
          else if (ms_accession == 1002000) //LIFT
          {
            chromatogram_.getPrecursor().getActivationMethods().insert(Precursor::ActivationMethod::LIFT);
          }
          else
          {
            warning(LOAD,std::string("Unhandled cvParam '") + accession + "' in tag '" + parent_tag + "'.");
          }
        }
      }
      //------------------------- isolationWindow ----------------------------
      else if (parent_tag == "isolationWindow"sv)
      {
        if (parent_parent_tag == "precursor"sv)
        {
          if (ms_accession == 1000827) //isolation window target m/z
          {
            if (in_spectrum_list_)
            {
              spec_.getPrecursors().back().setMZ(StringUtils::toDouble(value));
              // Check if precursor m/z is within specified range (only if not using selected ion m/z as precursor)
              if (!options_.getPrecursorMZSelectedIon() && options_.hasPrecursorMZRange() &&
                  !options_.getPrecursorMZRange().encloses(DPosition<1>(StringUtils::toDouble(value))))
              {
                skip_spectrum_ = true;
              }
            }
            else
            {
              chromatogram_.getPrecursor().setMZ(StringUtils::toDouble(value));
            }
          }
          else if (ms_accession == 1000828) //isolation window lower offset
          {
            double offset_value = StringUtils::toDouble(value);
            if (offset_value >= 0) // Skip negative values (indicate null/invalid)
            {
              if (in_spectrum_list_)
              {
                spec_.getPrecursors().back().setIsolationWindowLowerOffset(offset_value);
              }
              else
              {
                chromatogram_.getPrecursor().setIsolationWindowLowerOffset(offset_value);
              }
            }
          }
          else if (ms_accession == 1000829) //isolation window upper offset
          {
            double offset_value = StringUtils::toDouble(value);
            if (offset_value >= 0) // Skip negative values (indicate null/invalid)
            {
              if (in_spectrum_list_)
              {
                spec_.getPrecursors().back().setIsolationWindowUpperOffset(offset_value);
              }
              else
              {
                chromatogram_.getPrecursor().setIsolationWindowUpperOffset(offset_value);
              }
            }
          }
          else
            warning(LOAD,std::string("Unhandled cvParam '") + accession + "' in tag '" + parent_tag + "'.");
        }
        else if (parent_parent_tag == "product"sv)
        {
          if (ms_accession == 1000827) //isolation window target m/z
          {
            if (in_spectrum_list_)
            {
              spec_.getProducts().back().setMZ(StringUtils::toDouble(value));
            }
            else
            {
              chromatogram_.getProduct().setMZ(StringUtils::toDouble(value));
            }
          }
          else if (ms_accession == 1000829) //isolation window upper offset
          {
            double offset_value = StringUtils::toDouble(value);
            if (offset_value >= 0) // Skip negative values (indicate null/invalid)
            {
              if (in_spectrum_list_)
              {
                spec_.getProducts().back().setIsolationWindowUpperOffset(offset_value);
              }
              else
              {
                chromatogram_.getProduct().setIsolationWindowUpperOffset(offset_value);
              }
            }
          }
          else if (ms_accession == 1000828) //isolation window lower offset
          {
            double offset_value = StringUtils::toDouble(value);
            if (offset_value >= 0) // Skip negative values (indicate null/invalid)
            {
              if (in_spectrum_list_)
              {
                spec_.getProducts().back().setIsolationWindowLowerOffset(offset_value);
              }
              else
              {
                chromatogram_.getProduct().setIsolationWindowLowerOffset(offset_value);
              }
            }
          }
          else
            warning(LOAD,std::string("Unhandled cvParam '") + accession + "' in tag '" + parent_tag + "'.");
        }
      }
      //------------------------- scanList ----------------------------
      else if (parent_tag == "scanList"sv)
      {
        if (cv_.isChildOf(accession, "MS:1000570")) //method of combination as string
        {
          spec_.getAcquisitionInfo().setMethodOfCombination(cv_.getTerm(accession).name);
        }
        else
        {
          warning(LOAD,std::string("Unhandled cvParam '") + accession + "' in tag '" + parent_tag + "'.");
        }
      }
      //------------------------- scan ----------------------------
      else if (parent_tag == "scan"sv)
      {
        //scan attributes
        if (ms_accession == 1000502) //dwell time
        {
          //No member => meta data
          spec_.setMetaValue("dwell time", termValue);
        }
        else if (ms_accession == 1002476 || ms_accession == 1002815 || ms_accession == 1001581 || ms_accession == 1002954) //ion mobility drift time, FAIMS CV, or CCS
        {
          // Drift time may be a property of the precursor (in case we are
          // acquiring a fragment ion spectrum) or of the spectrum itself.
          // According to the updated OBO, it can be a precursor or a scan
          // attribute.
          //
          // If we find it here, it relates to the scan or spectrum itself and
          // not to a particular precursor.
          //
          // Note: this is where pwiz stores the ion mobility for a spectrum

          auto unit = DriftTimeUnit::MILLISECOND;
          if (ms_accession == 1002476)
          {
            unit = DriftTimeUnit::MILLISECOND;
          }
          else if (ms_accession == 1002815)
          {
            unit = DriftTimeUnit::VSSC;
          }
          else if (ms_accession == 1001581)
          {
            unit = DriftTimeUnit::FAIMS_COMPENSATION_VOLTAGE;
          }
          else if (ms_accession == 1002954)
          {
            unit = DriftTimeUnit::CCS;
          }

          spec_.setDriftTime(StringUtils::toDouble(value));
          spec_.setDriftTimeUnit(unit);
        }
        else if (ms_accession == 1000011) //mass resolution
        {
          //No member => meta data
          spec_.setMetaValue("mass resolution", termValue);
        }
        else if (ms_accession == 1000015) //scan rate
        {
          //No member => meta data
          spec_.setMetaValue("scan rate", termValue);
        }
        else if (ms_accession == 1000016) //scan start time
        {
          if (unit_accession == "UO:0000031"sv) //minutes
          {
            spec_.setRT(60.0 * StringUtils::toDouble(value));
          }
          else //seconds
          {
            spec_.setRT(StringUtils::toDouble(value));
          }
          rt_set_ = true;
          if (options_.hasRTRange())
          {
            if (!options_.getRTRange().encloses(DPosition<1>(spec_.getRT())))
            {
              skip_spectrum_ = true;
            }
            else
            { // we are within RT range
              if (load_detail_ == XMLHandler::LD_COUNTS_WITHOPTIONS)
              { //, but we only want to count
                skip_spectrum_ = true;
                ++scan_count_;
              }
            }
          }
          else if (load_detail_ == XMLHandler::LD_COUNTS_WITHOPTIONS)
          { // all RTs are valid, and the MS level of the current spectrum is in our MSLevels (otherwise we would not be here)
            skip_spectrum_ = true;
            ++scan_count_;
          }
        }
        else if (ms_accession == 1000826) //elution time
        {
          if (unit_accession == "UO:0000031"sv) //minutes
          {
            spec_.setMetaValue("elution time (seconds)", 60.0 * StringUtils::toDouble(value));
          }
          else //seconds
          {
            spec_.setMetaValue("elution time (seconds)", StringUtils::toDouble(value));
          }
        }
        else if (ms_accession == 1000512) //filter string
        {
          //No member => meta data
          spec_.setMetaValue("filter string", termValue);
        }
        else if (ms_accession == 1000803) //analyzer scan offset
        {
          //No member => meta data
          spec_.setMetaValue("analyzer scan offset", termValue); // used in SpectraIDViewTab()
        }
        else if (ms_accession == 1000616) //preset scan configuration
        {
          //No member => meta data
          spec_.setMetaValue("preset scan configuration", termValue);
        }
        else if (ms_accession == 1000800) //mass resolving power
        {
          //No member => meta data
          spec_.setMetaValue("mass resolving power", termValue);
        }
        else if (ms_accession == 1000880) //interchannel delay
        {
          //No member => meta data
          spec_.setMetaValue("interchannel delay", termValue);
        }
        //scan direction
        else if (ms_accession == 1000092) //decreasing m/z scan
        {
          //No member => meta data
          spec_.setMetaValue("scan direction",std::string("decreasing"));
        }
        else if (ms_accession == 1000093) //increasing m/z scan
        {
          //No member => meta data
          spec_.setMetaValue("scan direction",std::string("increasing"));
        }
        //scan law
        else if (ms_accession == 1000094) //scan law: exponential
        {
          //No member => meta data
          spec_.setMetaValue("scan law",std::string("exponential"));
        }
        else if (ms_accession == 1000095) //scan law: linear
        {
          //No member => meta data
          spec_.setMetaValue("scan law",std::string("linear"));
        }
        else if (ms_accession == 1000096) //scan law: quadratic
        {
          //No member => meta data
          spec_.setMetaValue("scan law",std::string("quadratic"));
        }
        else if (ms_accession == 1000497) // zoom scan
        {
          spec_.getInstrumentSettings().setZoomScan(true);
        }
        else
        {
          //warning(LOAD,StringUtils::toStr("Unhandled cvParam '") + accession + "' in tag '" + parent_tag + "'."); //of course just pops up with debug flag set ...
          spec_.getAcquisitionInfo().back().setMetaValue(accession, termValue);
        }
      }
      //------------------------- contact ----------------------------
      else if (parent_tag == "contact"sv)
      {
        if (ms_accession == 1000586) //contact name
        {
          exp_->getContacts().back().setName(value);
        }
        else if (ms_accession == 1000587) //contact address
        {
          exp_->getContacts().back().setAddress(value);
        }
        else if (ms_accession == 1000588) //contact URL
        {
          exp_->getContacts().back().setURL(value);
        }
        else if (ms_accession == 1000589) //contact email
        {
          exp_->getContacts().back().setEmail(value);
        }
        else if (ms_accession == 1000590) //contact organization
        {
          exp_->getContacts().back().setInstitution(value);
        }
        else
          warning(LOAD,std::string("Unhandled cvParam '") + accession + "' in tag '" + parent_tag + "'.");
      }
      //------------------------- sourceFile ----------------------------
      else if (parent_tag == "sourceFile"sv)
      {
        if (ms_accession == 1000569) //SHA-1 checksum
        {
          source_files_[current_id_].setChecksum(value, SourceFile::ChecksumType::SHA1);
        }
        else if (ms_accession == 1000568) //MD5 checksum
        {
          source_files_[current_id_].setChecksum(value, SourceFile::ChecksumType::MD5);
        }
        else if (cv_.isChildOf(accession, "MS:1000560")) //source file type as string
        {
          source_files_[current_id_].setFileType(cv_.getTerm(accession).name);
        }
        else if (cv_.isChildOf(accession, "MS:1000767")) //native spectrum identifier format as string
        {
          source_files_[current_id_].setNativeIDType(cv_.getTerm(accession).name);
          source_files_[current_id_].setNativeIDTypeAccession(cv_.getTerm(accession).id);
        }
        else
          warning(LOAD,std::string("Unhandled cvParam '") + accession + "' in tag '" + parent_tag + "'.");
      }
      //------------------------- sample ----------------------------
      else if (parent_tag == "sample"sv)
      {
        if (ms_accession == 1000004) //sample mass (gram)
        {
          samples_[current_id_].setMass(StringUtils::toDouble(value));
        }
        else if (ms_accession == 1000001) //sample number
        {
          samples_[current_id_].setNumber(value);
        }
        else if (ms_accession == 1000005) //sample volume (milliliter)
        {
          samples_[current_id_].setVolume(StringUtils::toDouble(value));
        }
        else if (ms_accession == 1000006) //sample concentration (gram per liter)
        {
          samples_[current_id_].setConcentration(StringUtils::toDouble(value));
        }
        else if (ms_accession == 1000053) //sample batch
        {
          //No member => meta data
          samples_[current_id_].setMetaValue("sample batch", termValue);
        }
        else if (ms_accession == 1000047) //emulsion
        {
          samples_[current_id_].setState(Sample::SampleState::EMULSION);
        }
        else if (ms_accession == 1000048) //gas
        {
          samples_[current_id_].setState(Sample::SampleState::GAS);
        }
        else if (ms_accession == 1000049) //liquid
        {
          samples_[current_id_].setState(Sample::SampleState::LIQUID);
        }
        else if (ms_accession == 1000050) //solid
        {
          samples_[current_id_].setState(Sample::SampleState::SOLID);
        }
        else if (ms_accession == 1000051) //solution
        {
          samples_[current_id_].setState(Sample::SampleState::SOLUTION);
        }
        else if (ms_accession == 1000052) //suspension
        {
          samples_[current_id_].setState(Sample::SampleState::SUSPENSION);
        }
        else if (StringUtils::hasPrefix(accession, "PATO:")) //quality of an object
        {
          //No member => meta data
          samples_[current_id_].setMetaValue(std::string(name), termValue);
        }
        else if (StringUtils::hasPrefix(accession, "GO:")) //cellular_component
        {
          //No member => meta data
          samples_[current_id_].setMetaValue("GO cellular component",std::string(name));
        }
        else if (StringUtils::hasPrefix(accession, "BTO:")) //brenda source tissue ontology
        {
          //No member => meta data
          samples_[current_id_].setMetaValue("brenda source tissue",std::string(name));
        }
        else
          warning(LOAD,std::string("Unhandled cvParam '") + accession + "' in tag '" + parent_tag + "'.");
      }
      //------------------------- instrumentConfiguration ----------------------------
      else if (parent_tag == "instrumentConfiguration"sv)
      {
        //instrument model
        if (ms_accession == 1000031)
        {
          //unknown instrument => nothing to do
        }
        else if (cv_.isChildOf(accession, "MS:1000031")) //instrument name as string
        {
          instruments_[current_id_].setName(cv_.getTerm(accession).name);
        }
        //instrument attribute
        else if (ms_accession == 1000529) //instrument serial number
        {
          //No member => meta data
          instruments_[current_id_].setMetaValue("instrument serial number", termValue);
        }
        else if (ms_accession == 1000032) //customization
        {
          instruments_[current_id_].setCustomizations(value);
        }
        else if (ms_accession == 1000236) //transmission
        {
          //No member => metadata
          instruments_[current_id_].setMetaValue("transmission", termValue);
        }
        //ion optics type
        else if (ms_accession == 1000246) //delayed extraction
        {
          instruments_[current_id_].setIonOptics(Instrument::IonOpticsType::DELAYED_EXTRACTION);
        }
        else if (ms_accession == 1000221) //magnetic deflection
        {
          instruments_[current_id_].setIonOptics(Instrument::IonOpticsType::MAGNETIC_DEFLECTION);
        }
        else if (ms_accession == 1000275) //collision quadrupole
        {
          instruments_[current_id_].setIonOptics(Instrument::IonOpticsType::COLLISION_QUADRUPOLE);
        }
        else if (ms_accession == 1000281) //selected ion flow tube
        {
          instruments_[current_id_].setIonOptics(Instrument::IonOpticsType::SELECTED_ION_FLOW_TUBE);
        }
        else if (ms_accession == 1000286) //time lag focusing
        {
          instruments_[current_id_].setIonOptics(Instrument::IonOpticsType::TIME_LAG_FOCUSING);
        }
        else if (ms_accession == 1000300) //reflectron
        {
          instruments_[current_id_].setIonOptics(Instrument::IonOpticsType::REFLECTRON);
        }
        else if (ms_accession == 1000307) //einzel lens
        {
          instruments_[current_id_].setIonOptics(Instrument::IonOpticsType::EINZEL_LENS);
        }
        else if (ms_accession == 1000309) //first stability region
        {
          instruments_[current_id_].setIonOptics(Instrument::IonOpticsType::FIRST_STABILITY_REGION);
        }
        else if (ms_accession == 1000310) //fringing field
        {
          instruments_[current_id_].setIonOptics(Instrument::IonOpticsType::FRINGING_FIELD);
        }
        else if (ms_accession == 1000311) //kinetic energy analyzer
        {
          instruments_[current_id_].setIonOptics(Instrument::IonOpticsType::KINETIC_ENERGY_ANALYZER);
        }
        else if (ms_accession == 1000320) //static field
        {
          instruments_[current_id_].setIonOptics(Instrument::IonOpticsType::STATIC_FIELD);
        }
        //ion optics attribute
        else if (ms_accession == 1000304) //accelerating voltage
        {
          //No member => metadata
          instruments_[current_id_].setMetaValue("accelerating voltage", termValue);
        }
        else if (ms_accession == 1000216) //field-free region
        {
          //No member => metadata
          instruments_[current_id_].setMetaValue("field-free region",std::string("true"));
        }
        else if (ms_accession == 1000308) //electric field strength
        {
          //No member => metadata
          instruments_[current_id_].setMetaValue("electric field strength", termValue);
        }
        else if (ms_accession == 1000319) //space charge effect
        {
          //No member => metadata
          instruments_[current_id_].setMetaValue("space charge effect",std::string("true"));
        }
        else
          warning(LOAD,std::string("Unhandled cvParam '") + accession + "' in tag '" + parent_tag + "'.");
      }
      else if (parent_tag == "source"sv)
      {
        //inlet type
        if (ms_accession == 1000055) //continuous flow fast atom bombardment
        {
          instruments_[current_id_].getIonSources().back().setInletType(IonSource::InletType::CONTINUOUSFLOWFASTATOMBOMBARDMENT);
        }
        else if (ms_accession == 1000056) //direct inlet
        {
          instruments_[current_id_].getIonSources().back().setInletType(IonSource::InletType::DIRECT);
        }
        else if (ms_accession == 1000057) //electrospray inlet
        {
          instruments_[current_id_].getIonSources().back().setInletType(IonSource::InletType::ELECTROSPRAYINLET);
        }
        else if (ms_accession == 1000058) //flow injection analysis
        {
          instruments_[current_id_].getIonSources().back().setInletType(IonSource::InletType::FLOWINJECTIONANALYSIS);
        }
        else if (ms_accession == 1000059) //inductively coupled plasma
        {
          instruments_[current_id_].getIonSources().back().setInletType(IonSource::InletType::INDUCTIVELYCOUPLEDPLASMA);
        }
        else if (ms_accession == 1000060) //infusion
        {
          instruments_[current_id_].getIonSources().back().setInletType(IonSource::InletType::INFUSION);
        }
        else if (ms_accession == 1000061) //jet separator
        {
          instruments_[current_id_].getIonSources().back().setInletType(IonSource::InletType::JETSEPARATOR);
        }
        else if (ms_accession == 1000062) //membrane separator
        {
          instruments_[current_id_].getIonSources().back().setInletType(IonSource::InletType::MEMBRANESEPARATOR);
        }
        else if (ms_accession == 1000063) //moving belt
        {
          instruments_[current_id_].getIonSources().back().setInletType(IonSource::InletType::MOVINGBELT);
        }
        else if (ms_accession == 1000064) //moving wire
        {
          instruments_[current_id_].getIonSources().back().setInletType(IonSource::InletType::MOVINGWIRE);
        }
        else if (ms_accession == 1000065) //open split
        {
          instruments_[current_id_].getIonSources().back().setInletType(IonSource::InletType::OPENSPLIT);
        }
        else if (ms_accession == 1000066) //particle beam
        {
          instruments_[current_id_].getIonSources().back().setInletType(IonSource::InletType::PARTICLEBEAM);
        }
        else if (ms_accession == 1000067) //reservoir
        {
          instruments_[current_id_].getIonSources().back().setInletType(IonSource::InletType::RESERVOIR);
        }
        else if (ms_accession == 1000068) //septum
        {
          instruments_[current_id_].getIonSources().back().setInletType(IonSource::InletType::SEPTUM);
        }
        else if (ms_accession == 1000069) //thermospray inlet
        {
          instruments_[current_id_].getIonSources().back().setInletType(IonSource::InletType::THERMOSPRAYINLET);
        }
        else if (ms_accession == 1000248) //direct insertion probe
        {
          instruments_[current_id_].getIonSources().back().setInletType(IonSource::InletType::BATCH);
        }
        else if (ms_accession == 1000249) //direct liquid introduction
        {
          instruments_[current_id_].getIonSources().back().setInletType(IonSource::InletType::CHROMATOGRAPHY);
        }
        else if (ms_accession == 1000396) //membrane inlet
        {
          instruments_[current_id_].getIonSources().back().setInletType(IonSource::InletType::MEMBRANE);
        }
        else if (ms_accession == 1000485) //nanospray inlet
        {
          instruments_[current_id_].getIonSources().back().setInletType(IonSource::InletType::NANOSPRAY);
        }
        //ionization type
        else if (ms_accession == 1000071) //chemical ionization
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::CI);
        }
        else if (ms_accession == 1000073) //electrospray ionization
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::ESI);
        }
        else if (ms_accession == 1000074) //fast atom bombardment ionization
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::FAB);
        }
        else if (ms_accession == 1000227) //multiphoton ionization
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::MPI);
        }
        else if (ms_accession == 1000240) //atmospheric pressure ionization
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::API);
        }
        else if (ms_accession == 1000247) //desorption ionization
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::DI);
        }
        else if (ms_accession == 1000255) //flowing afterglow
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::FA);
        }
        else if (ms_accession == 1000258) //field ionization
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::FII);
        }
        else if (ms_accession == 1000259) //glow discharge ionization
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::GD_MS);
        }
        else if (ms_accession == 1000271) //Negative ion chemical ionization
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::NICI);
        }
        else if (ms_accession == 1000272) //neutralization reionization mass spectrometry
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::NRMS);
        }
        else if (ms_accession == 1000273) //photoionization
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::PI);
        }
        else if (ms_accession == 1000274) //pyrolysis mass spectrometry
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::PYMS);
        }
        else if (ms_accession == 1000276) //resonance enhanced multiphoton ionization
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::REMPI);
        }
        else if (ms_accession == 1000380) //adiabatic ionization
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::AI);
        }
        else if (ms_accession == 1000381) //associative ionization
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::ASI);
        }
        else if (ms_accession == 1000383) //autodetachment
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::AD);
        }
        else if (ms_accession == 1000384) //autoionization
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::AUI);
        }
        else if (ms_accession == 1000385) //charge exchange ionization
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::CEI);
        }
        else if (ms_accession == 1000386) //chemi-ionization
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::CHEMI);
        }
        else if (ms_accession == 1000388) //dissociative ionization
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::DISSI);
        }
        else if (ms_accession == 1000389) //electron ionization
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::EI);
        }
        else if (ms_accession == 1000395) //liquid secondary ionization
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::LSI);
        }
        else if (ms_accession == 1000399) //penning ionization
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::PEI);
        }
        else if (ms_accession == 1000400) //plasma desorption ionization
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::PD);
        }
        else if (ms_accession == 1000402) //secondary ionization
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::SI);
        }
        else if (ms_accession == 1000403) //soft ionization
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::SOI);
        }
        else if (ms_accession == 1000404) //spark ionization
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::SPI);
        }
        else if (ms_accession == 1000406) //surface ionization
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::SUI);
        }
        else if (ms_accession == 1000407) //thermal ionization
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::TI);
        }
        else if (ms_accession == 1000408) //vertical ionization
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::VI);
        }
        else if (ms_accession == 1000446) //fast ion bombardment
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::FIB);
        }
        else if (ms_accession == 1000070) //atmospheric pressure chemical ionization
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::APCI);
        }
        else if (ms_accession == 1000239) //atmospheric pressure matrix-assisted laser desorption ionization
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::AP_MALDI);
        }
        else if (ms_accession == 1000382) //atmospheric pressure photoionization
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::APPI);
        }
        else if (ms_accession == 1000075) //matrix-assisted laser desorption ionization
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::MALDI);
        }
        else if (ms_accession == 1000257) //field desorption
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::FD);
        }
        else if (ms_accession == 1000387) //desorption/ionization on silicon
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::SILI);
        }
        else if (ms_accession == 1000393) //laser desorption ionization
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::LD);
        }
        else if (ms_accession == 1000405) //surface-assisted laser desorption ionization
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::SALDI);
        }
        else if (ms_accession == 1000397) //microelectrospray
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::MESI);
        }
        else if (ms_accession == 1000398) //nanoelectrospray
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::NESI);
        }
        else if (ms_accession == 1000278) //surface enhanced laser desorption ionization
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::SELDI);
        }
        else if (ms_accession == 1000279) //surface enhanced neat desorption
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::SEND);
        }
        else if (ms_accession == 1000008) //ionization type (base term)
        {
          instruments_[current_id_].getIonSources().back().setIonizationMethod(IonSource::IonizationMethod::IONMETHODNULL);
        }
        //source attribute
        else if (ms_accession == 1000392) //ionization efficiency
        {
          //No member => meta data
          instruments_[current_id_].getIonSources().back().setMetaValue("ionization efficiency", termValue);
        }
        else if (ms_accession == 1000486) //source potential
        {
          //No member => meta data
          instruments_[current_id_].getIonSources().back().setMetaValue("source potential", termValue);
        }
        else if (ms_accession == 1000875) // declustering potential
        {
          //No member => meta data
          instruments_[current_id_].getIonSources().back().setMetaValue("declustering potential", termValue);
        }
        else if (ms_accession == 1000876) // cone voltage
        {
          //No member => meta data
          instruments_[current_id_].getIonSources().back().setMetaValue("cone voltage", termValue);
        }
        else if (ms_accession == 1000877) // tube lens
        {
          //No member => meta data
          instruments_[current_id_].getIonSources().back().setMetaValue("tube lens", termValue);
        }
        //laser attribute
        else if (ms_accession == 1000843) // wavelength
        {
          //No member => meta data
          instruments_[current_id_].getIonSources().back().setMetaValue("wavelength", termValue);
        }
        else if (ms_accession == 1000844) // focus diameter x
        {
          //No member => meta data
          instruments_[current_id_].getIonSources().back().setMetaValue("focus diameter x", termValue);
        }
        else if (ms_accession == 1000845) // focus diameter y
        {
          //No member => meta data
          instruments_[current_id_].getIonSources().back().setMetaValue("focus diameter y", termValue);
        }
        else if (ms_accession == 1000846) // pulse energy
        {
          //No member => meta data
          instruments_[current_id_].getIonSources().back().setMetaValue("pulse energy", termValue);
        }
        else if (ms_accession == 1000847) // pulse duration
        {
          //No member => meta data
          instruments_[current_id_].getIonSources().back().setMetaValue("pulse duration", termValue);
        }
        else if (ms_accession == 1000848) // attenuation
        {
          //No member => meta data
          instruments_[current_id_].getIonSources().back().setMetaValue("attenuation", termValue);
        }
        else if (ms_accession == 1000849) // impact angle
        {
          //No member => meta data
          instruments_[current_id_].getIonSources().back().setMetaValue("impact angle", termValue);
        }
        //laser type
        else if (ms_accession == 1000850) // gas laser
        {
          //No member => meta data
          instruments_[current_id_].getIonSources().back().setMetaValue("laser type", "gas laser");
        }
        else if (ms_accession == 1000851) // solid-state laser
        {
          //No member => meta data
          instruments_[current_id_].getIonSources().back().setMetaValue("laser type", "solid-state laser");
        }
        else if (ms_accession == 1000852) // dye-laser
        {
          //No member => meta data
          instruments_[current_id_].getIonSources().back().setMetaValue("laser type", "dye-laser");
        }
        else if (ms_accession == 1000853) // free electron laser
        {
          //No member => meta data
          instruments_[current_id_].getIonSources().back().setMetaValue("laser type", "free electron laser");
        }
        //MALDI matrix application
        else if (ms_accession == 1000834) // matrix solution
        {
          //No member => meta data
          instruments_[current_id_].getIonSources().back().setMetaValue("matrix solution", termValue);
        }
        else if (ms_accession == 1000835) // matrix solution concentration
        {
          //No member => meta data
          instruments_[current_id_].getIonSources().back().setMetaValue("matrix solution concentration", termValue);
        }
        // matrix application type
        else if (ms_accession == 1000836) // dried dropplet
        {
          //No member => meta data
          instruments_[current_id_].getIonSources().back().setMetaValue("matrix application type", "dried dropplet");
        }
        else if (ms_accession == 1000837) // printed
        {
          //No member => meta data
          instruments_[current_id_].getIonSources().back().setMetaValue("matrix application type", "printed");
        }
        else if (ms_accession == 1000838) // sprayed
        {
          //No member => meta data
          instruments_[current_id_].getIonSources().back().setMetaValue("matrix application type", "sprayed");
        }
        else if (ms_accession == 1000839) //  precoated plate
        {
          //No member => meta data
          instruments_[current_id_].getIonSources().back().setMetaValue("matrix application type", " precoated plate");
        }
        else if (cv_.isChildOf(accession, "MS:1000008"))
        {
          instruments_[current_id_].getIonSources().back().setMetaValue("ionization accession", accession);
        }
        else
          warning(LOAD,std::string("Unhandled cvParam '") + accession + "' in tag '" + parent_tag + "'.");
      }
      else if (parent_tag == "analyzer"sv)
      {
        //mass analyzer type
        if (ms_accession == 1000079) //fourier transform ion cyclotron resonance
        {
          instruments_[current_id_].getMassAnalyzers().back().setType(MassAnalyzer::AnalyzerType::FOURIERTRANSFORM);
        }
        else if (ms_accession == 1000080) //magnetic sector
        {
          instruments_[current_id_].getMassAnalyzers().back().setType(MassAnalyzer::AnalyzerType::SECTOR);
        }
        else if (ms_accession == 1000081) //quadrupole
        {
          instruments_[current_id_].getMassAnalyzers().back().setType(MassAnalyzer::AnalyzerType::QUADRUPOLE);
        }
        else if (ms_accession == 1000084) //time-of-flight
        {
          instruments_[current_id_].getMassAnalyzers().back().setType(MassAnalyzer::AnalyzerType::TOF);
        }
        else if (ms_accession == 1000254) //electrostatic energy analyzer
        {
          instruments_[current_id_].getMassAnalyzers().back().setType(MassAnalyzer::AnalyzerType::ESA);
        }
        else if (ms_accession == 1000264) //ion trap
        {
          instruments_[current_id_].getMassAnalyzers().back().setType(MassAnalyzer::AnalyzerType::IT);
        }
        else if (ms_accession == 1000284) //stored waveform inverse fourier transform
        {
          instruments_[current_id_].getMassAnalyzers().back().setType(MassAnalyzer::AnalyzerType::SWIFT);
        }
        else if (ms_accession == 1000288) //cyclotron
        {
          instruments_[current_id_].getMassAnalyzers().back().setType(MassAnalyzer::AnalyzerType::CYCLOTRON);
        }
        else if (ms_accession == 1000484) //orbitrap
        {
          instruments_[current_id_].getMassAnalyzers().back().setType(MassAnalyzer::AnalyzerType::ORBITRAP);
        }
        else if (ms_accession == 1000078) //axial ejection linear ion trap
        {
          instruments_[current_id_].getMassAnalyzers().back().setType(MassAnalyzer::AnalyzerType::AXIALEJECTIONLINEARIONTRAP);
        }
        else if (ms_accession == 1000082) //quadrupole ion trap
        {
          instruments_[current_id_].getMassAnalyzers().back().setType(MassAnalyzer::AnalyzerType::PAULIONTRAP);
        }
        else if (ms_accession == 1000083) //radial ejection linear ion trap
        {
          instruments_[current_id_].getMassAnalyzers().back().setType(MassAnalyzer::AnalyzerType::RADIALEJECTIONLINEARIONTRAP);
        }
        else if (ms_accession == 1000291) //linear ion trap
        {
          instruments_[current_id_].getMassAnalyzers().back().setType(MassAnalyzer::AnalyzerType::LIT);
        }
        else if (cv_.isChildOf(accession, "MS:1000443"))
        {
          instruments_[current_id_].getMassAnalyzers().back().setMetaValue("mass analyzer accession", accession);
        }
        else if (ms_accession == 1000443) //mass analyzer type (base term)
        {
          instruments_[current_id_].getMassAnalyzers().back().setType(MassAnalyzer::AnalyzerType::ANALYZERNULL);
        }
        //mass analyzer attribute
        else if (ms_accession == 1000014) //accuracy (ppm)
        {
          instruments_[current_id_].getMassAnalyzers().back().setAccuracy(StringUtils::toDouble(value));
        }
        else if (ms_accession == 1000022) //TOF Total Path Length (meter)
        {
          instruments_[current_id_].getMassAnalyzers().back().setTOFTotalPathLength(StringUtils::toDouble(value));
        }
        else if (ms_accession == 1000024) //final MS exponent
        {
          instruments_[current_id_].getMassAnalyzers().back().setFinalMSExponent(StringUtils::toInt32(value));
        }
        else if (ms_accession == 1000025) //magnetic field strength (tesla)
        {
          instruments_[current_id_].getMassAnalyzers().back().setMagneticFieldStrength(StringUtils::toDouble(value));
        }
        else if (ms_accession == 1000105) //reflectron off
        {
          instruments_[current_id_].getMassAnalyzers().back().setReflectronState(MassAnalyzer::ReflectronState::OFF);
        }
        else if (ms_accession == 1000106) //reflectron on
        {
          instruments_[current_id_].getMassAnalyzers().back().setReflectronState(MassAnalyzer::ReflectronState::ON);
        }
        else
          warning(LOAD,std::string("Unhandled cvParam '") + accession + "' in tag '" + parent_tag + "'.");
      }
      else if (parent_tag == "detector"sv)
      {
        //detector type
        if (ms_accession == 1000107) //channeltron
        {
          instruments_[current_id_].getIonDetectors().back().setType(IonDetector::Type::CHANNELTRON);
        }
        else if (ms_accession == 1000110) //daly detector
        {
          instruments_[current_id_].getIonDetectors().back().setType(IonDetector::Type::DALYDETECTOR);
        }
        else if (ms_accession == 1000112) //faraday cup
        {
          instruments_[current_id_].getIonDetectors().back().setType(IonDetector::Type::FARADAYCUP);
        }
        else if (ms_accession == 1000114) //microchannel plate detector
        {
          instruments_[current_id_].getIonDetectors().back().setType(IonDetector::Type::MICROCHANNELPLATEDETECTOR);
        }
        else if (ms_accession == 1000115) //multi-collector
        {
          instruments_[current_id_].getIonDetectors().back().setType(IonDetector::Type::MULTICOLLECTOR);
        }
        else if (ms_accession == 1000116) //photomultiplier
        {
          instruments_[current_id_].getIonDetectors().back().setType(IonDetector::Type::PHOTOMULTIPLIER);
        }
        else if (ms_accession == 1000253) //electron multiplier
        {
          instruments_[current_id_].getIonDetectors().back().setType(IonDetector::Type::ELECTRONMULTIPLIER);
        }
        else if (ms_accession == 1000345) //array detector
        {
          instruments_[current_id_].getIonDetectors().back().setType(IonDetector::Type::ARRAYDETECTOR);
        }
        else if (ms_accession == 1000346) //conversion dynode
        {
          instruments_[current_id_].getIonDetectors().back().setType(IonDetector::Type::CONVERSIONDYNODE);
        }
        else if (ms_accession == 1000347) //dynode
        {
          instruments_[current_id_].getIonDetectors().back().setType(IonDetector::Type::DYNODE);
        }
        else if (ms_accession == 1000348) //focal plane collector
        {
          instruments_[current_id_].getIonDetectors().back().setType(IonDetector::Type::FOCALPLANECOLLECTOR);
        }
        else if (ms_accession == 1000349) //ion-to-photon detector
        {
          instruments_[current_id_].getIonDetectors().back().setType(IonDetector::Type::IONTOPHOTONDETECTOR);
        }
        else if (ms_accession == 1000350) //point collector
        {
          instruments_[current_id_].getIonDetectors().back().setType(IonDetector::Type::POINTCOLLECTOR);
        }
        else if (ms_accession == 1000351) //postacceleration detector
        {
          instruments_[current_id_].getIonDetectors().back().setType(IonDetector::Type::POSTACCELERATIONDETECTOR);
        }
        else if (ms_accession == 1000621) //photodiode array detector
        {
          instruments_[current_id_].getIonDetectors().back().setType(IonDetector::Type::PHOTODIODEARRAYDETECTOR);
        }
        else if (ms_accession == 1000624) //inductive detector
        {
          instruments_[current_id_].getIonDetectors().back().setType(IonDetector::Type::INDUCTIVEDETECTOR);
        }
        else if (ms_accession == 1000108) //conversion dynode electron multiplier
        {
          instruments_[current_id_].getIonDetectors().back().setType(IonDetector::Type::CONVERSIONDYNODEELECTRONMULTIPLIER);
        }
        else if (ms_accession == 1000109) //conversion dynode photomultiplier
        {
          instruments_[current_id_].getIonDetectors().back().setType(IonDetector::Type::CONVERSIONDYNODEPHOTOMULTIPLIER);
        }
        else if (ms_accession == 1000111) //electron multiplier tube
        {
          instruments_[current_id_].getIonDetectors().back().setType(IonDetector::Type::ELECTRONMULTIPLIERTUBE);
        }
        else if (ms_accession == 1000113) //focal plane array
        {
          instruments_[current_id_].getIonDetectors().back().setType(IonDetector::Type::FOCALPLANEARRAY);
        }
        else if (ms_accession == 1000026) //detector type (base term)
        {
          instruments_[current_id_].getIonDetectors().back().setType(IonDetector::Type::TYPENULL);
        }
        //detector attribute
        else if (ms_accession == 1000028) //detector resolution
        {
          instruments_[current_id_].getIonDetectors().back().setResolution(StringUtils::toDouble(value));
        }
        else if (ms_accession == 1000029) //sampling frequency
        {
          instruments_[current_id_].getIonDetectors().back().setADCSamplingFrequency(StringUtils::toDouble(value));
        }
        //detector acquisition mode
        else if (ms_accession == 1000117) //analog-digital converter
        {
          instruments_[current_id_].getIonDetectors().back().setAcquisitionMode(IonDetector::AcquisitionMode::ADC);
        }
        else if (ms_accession == 1000118) //pulse counting
        {
          instruments_[current_id_].getIonDetectors().back().setAcquisitionMode(IonDetector::AcquisitionMode::PULSECOUNTING);
        }
        else if (ms_accession == 1000119) //time-digital converter
        {
          instruments_[current_id_].getIonDetectors().back().setAcquisitionMode(IonDetector::AcquisitionMode::TDC);
        }
        else if (ms_accession == 1000120) //transient recorder
        {
          instruments_[current_id_].getIonDetectors().back().setAcquisitionMode(IonDetector::AcquisitionMode::TRANSIENTRECORDER);
        }
        else
          warning(LOAD,std::string("Unhandled cvParam '") + accession + "' in tag '" + parent_tag + "'.");
      }
      else if (parent_tag == "processingMethod"sv)
      {
        //data processing parameter
        if (ms_accession == 1000629) //low intensity threshold (ion count)
        {
          processing_[current_id_].back()->setMetaValue("low_intensity_threshold", termValue);
        }
        else if (ms_accession == 1000631) //high intensity threshold (ion count)
        {
          processing_[current_id_].back()->setMetaValue("high_intensity_threshold", termValue);
        }
        else if (ms_accession == 1000787) //inclusive low intensity threshold
        {
          processing_[current_id_].back()->setMetaValue("inclusive_low_intensity_threshold", termValue);
        }
        else if (ms_accession == 1000788) //inclusive high intensity threshold
        {
          processing_[current_id_].back()->setMetaValue("inclusive_high_intensity_threshold", termValue);
        }
        else if (ms_accession == 1000747) //completion time
        {
          processing_[current_id_].back()->setCompletionTime(asDateTime_(value));
        }
        //file format conversion
        else if (ms_accession == 1000530) //file format conversion
        {
          processing_[current_id_].back()->getProcessingActions().insert(DataProcessing::FORMAT_CONVERSION);
        }
        else if (ms_accession == 1000544) //Conversion to mzML
        {
          processing_[current_id_].back()->getProcessingActions().insert(DataProcessing::CONVERSION_MZML);
        }
        else if (ms_accession == 1000545) //Conversion to mzXML
        {
          processing_[current_id_].back()->getProcessingActions().insert(DataProcessing::CONVERSION_MZXML);
        }
        else if (ms_accession == 1000546) //Conversion to mzData
        {
          processing_[current_id_].back()->getProcessingActions().insert(DataProcessing::CONVERSION_MZDATA);
        }
        else if (ms_accession == 1000741) //Conversion to DTA
        {
          processing_[current_id_].back()->getProcessingActions().insert(DataProcessing::CONVERSION_DTA);
        }
        //data processing action
        else if (ms_accession == 1000543) //data processing action
        {
          processing_[current_id_].back()->getProcessingActions().insert(DataProcessing::DATA_PROCESSING);
        }
        else if (ms_accession == 1000033) //deisotoping
        {
          processing_[current_id_].back()->getProcessingActions().insert(DataProcessing::DEISOTOPING);
        }
        else if (ms_accession == 1000034) //charge deconvolution
        {
          processing_[current_id_].back()->getProcessingActions().insert(DataProcessing::CHARGE_DECONVOLUTION);
        }
        else if (ms_accession == 1000035 || cv_.isChildOf(accession, "MS:1000035")) //peak picking (or child terms, we make no difference)
        {
          processing_[current_id_].back()->getProcessingActions().insert(DataProcessing::PEAK_PICKING);
        }
        else if (ms_accession == 1000592 || cv_.isChildOf(accession, "MS:1000592")) //smoothing (or child terms, we make no difference)
        {
          processing_[current_id_].back()->getProcessingActions().insert(DataProcessing::SMOOTHING);
        }
        else if (ms_accession == 1000778 || cv_.isChildOf(accession, "MS:1000778")) //charge state calculation (or child terms, we make no difference)
        {
          processing_[current_id_].back()->getProcessingActions().insert(DataProcessing::CHARGE_CALCULATION);
        }
        else if (ms_accession == 1000780 || cv_.isChildOf(accession, "MS:1000780")) //precursor recalculation (or child terms, we make no difference)
        {
          processing_[current_id_].back()->getProcessingActions().insert(DataProcessing::PRECURSOR_RECALCULATION);
        }
        else if (ms_accession == 1000593) //baseline reduction
        {
          processing_[current_id_].back()->getProcessingActions().insert(DataProcessing::BASELINE_REDUCTION);
        }
        else if (ms_accession == 1000745) //retention time alignment
        {
          processing_[current_id_].back()->getProcessingActions().insert(DataProcessing::ALIGNMENT);
        }
        else if (ms_accession == 1001484) //intensity normalization
        {
          processing_[current_id_].back()->getProcessingActions().insert(DataProcessing::NORMALIZATION);
        }
        else if (ms_accession == 1001485) //m/z calibration
        {
          processing_[current_id_].back()->getProcessingActions().insert(DataProcessing::CALIBRATION);
        }
        else if (ms_accession == 1001486 || cv_.isChildOf(accession, "MS:1001486")) //data filtering (or child terms, we make no difference)
        {
          processing_[current_id_].back()->getProcessingActions().insert(DataProcessing::FILTERING);
        }
        else
          warning(LOAD,std::string("Unhandled cvParam '") + accession + "' in tag '" + parent_tag + "'.");
      }
      else if (parent_tag == "fileContent"sv)
      {
        if (cv_.isChildOf(accession, "MS:1000524")) //data file content
        {
          //ignored
          //exp_->setMetaValue(name, termValue);
        }
        else if (cv_.isChildOf(accession, "MS:1000525")) //spectrum representation
        {
          //ignored
          //exp_->setMetaValue(name, termValue);
        }
        else
          warning(LOAD,std::string("Unhandled cvParam '") + accession + "' in tag '" + parent_tag + "'.");
      }
      else if (parent_tag == "software"sv)
      {
        if (cv_.isChildOf(accession, "MS:1000531")) //software as string
        {
          if (ms_accession == 1000799) //custom unreleased software tool => use value as name
          {
            software_[current_id_].setName(value);
          }
          else //use name as name
          {
            software_[current_id_].setName(name);
          }
        }
        else
        {
          warning(LOAD,std::string("Unhandled cvParam '") + accession + "' in tag '" + parent_tag + "'.");
        }
        //~ software_[current_id_].addCVTerm(   CVTerm (accession, value, const std::string &cv_identifier_ref, const std::string &value, const Unit &unit)   ); TODO somthing like that
      }
      else if (parent_tag == "chromatogram"sv)
      {
        if (ms_accession == 1000810)
        {
          chromatogram_.setChromatogramType(ChromatogramSettings::ChromatogramType::MASS_CHROMATOGRAM);
        }
        else if (ms_accession == 1000235)
        {
          chromatogram_.setChromatogramType(ChromatogramSettings::ChromatogramType::TOTAL_ION_CURRENT_CHROMATOGRAM);
        }
        else if (ms_accession == 1000627)
        {
          chromatogram_.setChromatogramType(ChromatogramSettings::ChromatogramType::SELECTED_ION_CURRENT_CHROMATOGRAM);
        }
        else if (ms_accession == 1000628)
        {
          chromatogram_.setChromatogramType(ChromatogramSettings::ChromatogramType::BASEPEAK_CHROMATOGRAM);
        }
        else if (ms_accession == 1001472)
        {
          chromatogram_.setChromatogramType(ChromatogramSettings::ChromatogramType::SELECTED_ION_MONITORING_CHROMATOGRAM);
        }
        else if (ms_accession == 1001473)
        {
          chromatogram_.setChromatogramType(ChromatogramSettings::ChromatogramType::SELECTED_REACTION_MONITORING_CHROMATOGRAM);
        }
        else if (ms_accession == 1001474)
        {
          chromatogram_.setChromatogramType(ChromatogramSettings::ChromatogramType::SELECTED_REACTION_MONITORING_CHROMATOGRAM);
        }
        else if (ms_accession == 1000811)
        {
          chromatogram_.setChromatogramType(ChromatogramSettings::ChromatogramType::ELECTROMAGNETIC_RADIATION_CHROMATOGRAM);
        }
        else if (ms_accession == 1000812)
        {
          chromatogram_.setChromatogramType(ChromatogramSettings::ChromatogramType::ABSORPTION_CHROMATOGRAM);
        }
        else if (ms_accession == 1000813)
        {
          chromatogram_.setChromatogramType(ChromatogramSettings::ChromatogramType::EMISSION_CHROMATOGRAM);
        }
        else if (ms_accession == 1003019 || ms_accession == 1003020 || ms_accession == 1000626)
        {
          chromatogram_.setMetaValue("chromatogram type accession", accession);
        }
        else if (ms_accession == 1000809)
        {
          chromatogram_.setName(value);
        }
        else
          warning(LOAD,std::string("Unhandled cvParam '") + accession + "' in tag '" + parent_tag + "'.");
      }
      else if (parent_tag == "target"sv)
      {
        //allowed but, not needed
      }
      else
        warning(LOAD,std::string("Unhandled cvParam '") + accession + "' in tag '" + parent_tag + "'.");
    }

    void MzMLHandler::handleUserParam_(const std::string& parent_parent_tag,
                                       const std::string& parent_tag,
                                       const std::string& name,
                                       const std::string& type,
                                       const std::string& value,
                                       const std::string& unit_accession)
    {
      // SampledNoise::SKIP loads no sampled noise, also not as a spectrum userParam of that name (the noise of a spectrum
      // is a meta value of that name, see populateSpectraWithData_()): skipped before its value or unit is converted
      if (parent_tag == "spectrum"sv && options_.getSampledNoise() == PeakFileOptions::SampledNoise::SKIP && isSampledNoiseArray(name))
      {
        return;
      }

      // create a DataValue that contains the data in the right type
      DataValue data_value = fromXSDString(type, value);

      if (!unit_accession.empty())
      {
        if (StringUtils::hasPrefix(unit_accession, "UO:"))
        {
          data_value.setUnit(StringUtils::toInt32(StringUtils::suffix(unit_accession, unit_accession.size() - 3)));
          data_value.setUnitType(DataValue::UnitType::UNIT_ONTOLOGY);
        }
        else if (StringUtils::hasPrefix(unit_accession, "MS:"))
        {
          data_value.setUnit(StringUtils::toInt32(StringUtils::suffix(unit_accession, unit_accession.size() - 3)));
          data_value.setUnitType(DataValue::UnitType::MS_ONTOLOGY);
        }
        else
        {
          warning(LOAD,std::string("Unhandled unit '") + unit_accession + "' in tag '" + parent_tag + "'.");
        }
      }

      //find the right MetaInfoInterface
      if (parent_tag == "run"sv)
      {
        exp_->setMetaValue(name, data_value);
      }
      else if (parent_tag == "instrumentConfiguration"sv)
      {
        instruments_[current_id_].setMetaValue(name, data_value);
      }
      else if (parent_tag == "source"sv)
      {
        instruments_[current_id_].getIonSources().back().setMetaValue(name, data_value);
      }
      else if (parent_tag == "analyzer"sv)
      {
        // restore a mass analyzer type that was written with the generic term (see hasLegacyAnalyzerType)
        MassAnalyzer& analyzer = instruments_[current_id_].getMassAnalyzers().back();
        const StringList type_names = MassAnalyzer::getAllNamesOfAnalyzerType();
        if (name == legacy_analyzer_type_param && std::find(type_names.begin(), type_names.end(), value) != type_names.end())
        {
          analyzer.setType(MassAnalyzer::toAnalyzerType(value));
        }
        else
        {
          analyzer.setMetaValue(name, data_value);
        }
      }
      else if (parent_tag == "detector"sv)
      {
        instruments_[current_id_].getIonDetectors().back().setMetaValue(name, data_value);
      }
      else if (parent_tag == "sample"sv)
      {
        if (name == "comment") { samples_[current_id_].setComment(value); }
        else { samples_[current_id_].setMetaValue(name, data_value); }
      }
      else if (parent_tag == "software"sv)
      {
        software_[current_id_].setMetaValue(name, data_value);
      }
      else if (parent_tag == "contact"sv)
      {
        exp_->getContacts().back().setMetaValue(name, data_value);
      }
      else if (parent_tag == "sourceFile"sv)
      {
        source_files_[current_id_].setMetaValue(name, data_value);
      }
      else if (parent_tag == "binaryDataArray"sv)
      {
        bin_data_.back().meta.setMetaValue(name, data_value);
      }
      else if (parent_tag == "spectrum"sv)
      {
        spec_.setMetaValue(name, data_value);
      }
      else if (parent_tag == "chromatogram"sv)
      {
        chromatogram_.setMetaValue(name, data_value);
      }
      else if (parent_tag == "scanList"sv)
      {
        spec_.getAcquisitionInfo().setMetaValue(name, data_value);
      }
      else if (parent_tag == "scan"sv)
      {
        spec_.getAcquisitionInfo().back().setMetaValue(name, data_value);
      }
      else if (parent_tag == "scanWindow"sv)
      {
        spec_.getInstrumentSettings().getScanWindows().back().setMetaValue(name, data_value);
      }
      else if (parent_tag == "isolationWindow"sv)
      {
        //We don't have this as a separate location => store it in the precursor
        if (parent_parent_tag == "precursor"sv)
        {
          if (in_spectrum_list_)
          {
            spec_.getPrecursors().back().setMetaValue(name, data_value);
          }
          else
          {
            chromatogram_.getPrecursor().setMetaValue(name, data_value);
          }
        }
        else if (parent_parent_tag == "product"sv)
        {
          if (in_spectrum_list_)
          {
            spec_.getProducts().back().setMetaValue(name, data_value);
          }
          else
          {
            chromatogram_.getProduct().setMetaValue(name, data_value);
          }
        }
      }
      else if (parent_tag == "selectedIon"sv)
      {
        //parse only the first selected ion
        if (selected_ion_count_ > 1)
          return;

        //We don't have this as a separate location => store it in the precursor
        if (in_spectrum_list_)
        {
          spec_.getPrecursors().back().setMetaValue(name, data_value);
        }
        else
        {
          chromatogram_.getPrecursor().setMetaValue(name, data_value);
        }
      }
      else if (parent_tag == "activation"sv)
      {
        //We don't have this as a separate location => store it in the precursor
        if (in_spectrum_list_)
        {
          spec_.getPrecursors().back().setMetaValue(name, data_value);
        }
        else
        {
          chromatogram_.getPrecursor().setMetaValue(name, data_value);
        }
      }
      else if (parent_tag == "processingMethod"sv)
      {
        processing_[current_id_].back()->setMetaValue(name, data_value);
      }
      else if (parent_tag == "fileContent"sv)
      {
        //exp_->setMetaValue(name, data_value);
      }
      else
      {
        warning(LOAD,std::string("Unhandled userParam '") + name + "' in tag '" + parent_tag + "'.");
      }
    }

    bool MzMLHandler::validateCV_(const ControlledVocabulary::CVTerm& c, const std::string& path, const Internal::MzMLValidator& validator) const
    {
      // We remember already validated path-term-combinations in cached_terms_
      // This avoids recomputing SemanticValidator::locateTerm() multiple times for the same terms and paths
      // validateCV_() is called very often for the same path-term-combinations, so we save lots of repetitive computations
      // By caching these combinations we save about 99% of the runtime of validateCV_()

      const auto it = cached_terms_.find(std::make_pair(path, c.id));
      if (it != cached_terms_.end())
      {
        return it->second;
      }

      SemanticValidator::CVTerm sc;
      sc.accession = c.id;
      sc.name = c.name;
      sc.has_unit_accession = false;
      sc.has_unit_name = false;

      bool isValid = validator.SemanticValidator::locateTerm(path, sc);
      cached_terms_[std::make_pair(path, c.id)] = isValid;
      return isValid;
    }

    std::string MzMLHandler::writeCV_(const ControlledVocabulary::CVTerm& c, const DataValue& metaValue) const
    {
      std::string cvTerm = "<cvParam cvRef=\"" + StringUtils::prefix(c.id, ':') + "\" accession=\"" + c.id + "\" name=\"" + c.name;
      if (!metaValue.isEmpty())
      {
        cvTerm += "\" value=\"" + writeXMLAttribute_(metaValue.toString());
        if (metaValue.hasUnit())
        {
          //  unitAccession="UO:0000021" unitName="gram" unitCvRef="UO"
          //
          // We need to identify the correct CV term for the *unit* by
          // retrieving the identifier and looking up the term within the
          // correct ontology in our cv_ object.
          char s[8];
          snprintf(s, sizeof(s), "%07d", metaValue.getUnit()); // all CV use 7 digit identifiers padded with zeros
          std::string unitstring =std::string(s);
          if (metaValue.getUnitType() == DataValue::UnitType::UNIT_ONTOLOGY)
          {
            unitstring = "UO:" + unitstring;
          }
          else if (metaValue.getUnitType() == DataValue::UnitType::MS_ONTOLOGY)
          {
            unitstring = "MS:" + unitstring;
          }
          else
          {
            warning(LOAD,std::string("Unhandled unit ontology '") );
          }

          ControlledVocabulary::CVTerm unit = cv_.getTerm(unitstring);
          cvTerm += "\" unitAccession=\"" + unit.id + "\" unitName=\"" + unit.name + "\" unitCvRef=\"" + StringUtils::prefix(unit.id, 2);
        }
      }
      cvTerm += "\"/>\n";
      return cvTerm;
    }

    void MzMLHandler::writeUserParam_(std::ostream& os, const MetaInfoInterface& meta, UInt indent, const std::string& path, const Internal::MzMLValidator& validator, const std::set<std::string>& exclude) const
    {
      std::vector<std::string> cvParams;
      std::vector<std::string> userParams;

      std::vector<std::string> keys;
      meta.getKeys(keys);

      for (std::vector<std::string>::iterator key = keys.begin(); key != keys.end(); ++key)
      {
        if (exclude.contains(*key)) continue; // skip excluded entries

        // special treatment of GO and BTO terms
        // <cvParam cvRef="BTO" accession="BTO:0000199" name="cardiac muscle"/>

        if (*key == "GO cellular component" || *key == "brenda source tissue")
        {
          // the CVTerm info is in the meta value
          const ControlledVocabulary::CVTerm* c = cv_.checkAndGetTermByName(meta.getMetaValue(*key));

          if (c != nullptr)
          {
            // TODO: validate CV, we currently cannot do this as the relations in the BTO and GO are not captured by our CV impl
            cvParams.push_back(writeCV_(*c, DataValue::EMPTY));
          }
        }
        else
        {
          bool writtenAsCVTerm = false;
          const ControlledVocabulary::CVTerm* c = cv_.checkAndGetTermByName(*key);
          if (c == nullptr && cv_.exists(*key))
          {
            c = &cv_.getTerm(*key); // the reader keeps scan terms it has no member for under their accession, e.g. MS:1000927
          }
          if (c != nullptr)
          {
            if (validateCV_(*c, path, validator))
            {
              // write CV
              cvParams.push_back(writeCV_(*c, meta.getMetaValue(*key)));
              writtenAsCVTerm = true;
            }
          }

          // if we could not write it as CVTerm we will store it at least as userParam
          if (!writtenAsCVTerm)
          {
            std::string userParam = "<userParam name=\"" + writeXMLAttribute_(*key) + "\" type=\"";

            const DataValue& d = meta.getMetaValue(*key);
            //determine type
            if (d.valueType() == DataValue::INT_VALUE)
            {
              userParam += "xsd:integer";
            }
            else if (d.valueType() == DataValue::DOUBLE_VALUE)
            {
              userParam += "xsd:double";
            }
            else //string or lists are converted to string
            {
              userParam += "xsd:string";
            }

            userParam += "\" value=\"" + writeXMLAttribute_(d.toString());

            if (d.hasUnit())
            {
              //  unitAccession="UO:0000021" unitName="gram" unitCvRef="UO"
              //
              // We need to identify the correct CV term for the *unit* by
              // retrieving the identifier and looking up the term within the
              // correct ontology in our cv_ object.
              char s[8];
              snprintf(s, sizeof(s), "%07d", d.getUnit()); // all CV use 7 digit identifiers padded with zeros
              std::string unitstring =std::string(s);
              if (d.getUnitType() == DataValue::UnitType::UNIT_ONTOLOGY)
              {
                unitstring = "UO:" + unitstring;
              }
              else if (d.getUnitType() == DataValue::UnitType::MS_ONTOLOGY)
              {
                unitstring = "MS:" + unitstring;
              }
              else
              {
                warning(LOAD,std::string("Unhandled unit ontology '") );
              }

              ControlledVocabulary::CVTerm unit = cv_.getTerm(unitstring);
              userParam += "\" unitAccession=\"" + unit.id + "\" unitName=\"" + unit.name + "\" unitCvRef=\"" + StringUtils::prefix(unit.id, 2);
            }

            userParam += "\"/>\n";


            userParams.push_back(std::move(userParam));
          }
        }
      }

      // write out all the cvParams and userParams in correct order
      for (const auto& p : cvParams)
      {
        os << std::string(indent, '\t') << p;
      }

      for (const auto& p : userParams)
      {
        os << std::string(indent, '\t') << p;
      }
    }

    ControlledVocabulary::CVTerm MzMLHandler::getChildWithName_(const std::string& parent_accession, const std::string& name) const
    {
      ControlledVocabulary::CVTerm res;
      auto searcher = [&res, &name, this] (const std::string& child)
      {
        const ControlledVocabulary::CVTerm& current = this->cv_.getTerm(child);
        if (current.name == name)
        {
          res = current;
          return true;
        }
        return false;
      };
      cv_.iterateAllChildren(parent_accession, searcher);
      return res;
    }

    void MzMLHandler::writeSoftware_(std::ostream& os, const std::string& id, const Software& software, const Internal::MzMLValidator& validator)
    {
      os << "\t\t<software id=\"" << id << "\" version=\"" << writeXMLAttribute_(software.getVersion()) << "\" >\n";
      ControlledVocabulary::CVTerm so_term = getChildWithName_("MS:1000531", software.getName());
      if (so_term.id.empty())
      {
        so_term = getChildWithName_("MS:1000531", software.getName() + " software"); //act of desperation to find the right cv and keep compatible with older cv mzmls
      }
      if (so_term.id.empty())
      {
        so_term = getChildWithName_("MS:1000531", "TOPP " + software.getName()); //act of desperation to find the right cv and keep compatible with older cv mzmls
      }
      if (so_term.id == "MS:1000799")
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000799\" name=\"custom unreleased software tool\" value=\"\" />\n";
      }
      else if (!so_term.id.empty())
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"" << so_term.id << "\" name=\"" << writeXMLAttribute_(so_term.name) << "\" />\n";
      }
      else
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000799\" name=\"custom unreleased software tool\" value=\"" << writeXMLAttribute_(software.getName()) << "\" />\n";
      }
      writeUserParam_(os, software, 3, "/mzML/Software/cvParam/@accession", validator);
      os << "\t\t</software>\n";
    }

    void MzMLHandler::writeSourceFile_(std::ostream& os, const std::string& id, const SourceFile& source_file, const Internal::MzMLValidator& validator)
    {
      os << "\t\t\t<sourceFile id=\"" << id << "\" name=\"" << writeXMLAttribute_(source_file.getNameOfFile()) << "\" location=\"" << writeXMLAttribute_(source_file.getPathToFile()) << "\">\n";
      //checksum
      if (source_file.getChecksumType() == SourceFile::ChecksumType::SHA1)
      {
        os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000569\" name=\"SHA-1\" value=\"" << writeXMLAttribute_(source_file.getChecksum()) << "\" />\n";
      }
      else if (source_file.getChecksumType() == SourceFile::ChecksumType::MD5)
      {
        os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000568\" name=\"MD5\" value=\"" << writeXMLAttribute_(source_file.getChecksum()) << "\" />\n";
      }
      else //FORCED
      {
        os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000569\" name=\"SHA-1\" value=\"\" />\n";
      }
      //file type
      ControlledVocabulary::CVTerm ft_term = getChildWithName_("MS:1000560", source_file.getFileType());
      if (ft_term.id.empty() && StringUtils::hasSuffix(source_file.getFileType(), "file"))
      {
        ft_term = getChildWithName_("MS:1000560", StringUtils::chop(source_file.getFileType(), 4) + "format");   // this is born out of desperation that sourcefile has a string interface for its filetype and not the enum, which could have been easily manipulated to the updated cv
      }
      if (!ft_term.id.empty())
      {
        os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"" << ft_term.id << "\" name=\"" << ft_term.name << "\" />\n";
      }
      else //FORCED
      {
        os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000564\" name=\"PSI mzData format\" />\n";
      }
      //native ID format
      ControlledVocabulary::CVTerm id_term = getChildWithName_("MS:1000767", source_file.getNativeIDType());
      if (!id_term.id.empty())
      {
        os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"" << id_term.id << "\" name=\"" << id_term.name << "\" />\n";
      }
      else //FORCED
      {
        os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000777\" name=\"spectrum identifier nativeID format\" />\n";
      }
      writeUserParam_(os, source_file, 4, "/mzML/fileDescription/sourceFileList/sourceFile/cvParam/@accession", validator);
      os << "\t\t\t</sourceFile>\n";
    }

    void MzMLHandler::writeDataProcessing_(std::ostream& os, const std::string& id, const std::vector< ConstDataProcessingPtr >& dps, const Internal::MzMLValidator& validator)
    {
      os << "\t\t<dataProcessing id=\"" << id << "\">\n";

      //FORCED
      if (dps.empty())
      {
        os << "\t\t\t<processingMethod order=\"0\" softwareRef=\"so_default\">\n";
        os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000544\" name=\"Conversion to mzML\" />\n";
        os << "\t\t\t\t<userParam name=\"warning\" type=\"xsd:string\" value=\"fictional processing method used to fulfill format requirements\" />\n";
        os << "\t\t\t</processingMethod>\n";
      }

      bool written = false;
      for (Size i = 0; i < dps.size(); ++i)
      {
        //data processing action
        os << "\t\t\t<processingMethod order=\"0\" softwareRef=\"so_" << id << "_pm_" << i << "\">\n";
        if (dps[i]->getProcessingActions().count(DataProcessing::DATA_PROCESSING) == 1)
        {
          os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000543\" name=\"data processing action\" />\n";
          written = true;
        }
        if (dps[i]->getProcessingActions().count(DataProcessing::CHARGE_DECONVOLUTION) == 1)
        {
          os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000034\" name=\"charge deconvolution\" />\n";
          written = true;
        }
        if (dps[i]->getProcessingActions().count(DataProcessing::DEISOTOPING) == 1)
        {
          os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000033\" name=\"deisotoping\" />\n";
          written = true;
        }
        if (dps[i]->getProcessingActions().count(DataProcessing::SMOOTHING) == 1)
        {
          os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000592\" name=\"smoothing\" />\n";
          written = true;
        }
        if (dps[i]->getProcessingActions().count(DataProcessing::CHARGE_CALCULATION) == 1)
        {
          os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000778\" name=\"charge state calculation\" />\n";
          written = true;
        }
        if (dps[i]->getProcessingActions().count(DataProcessing::PRECURSOR_RECALCULATION) == 1)
        {
          os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000780\" name=\"precursor recalculation\" />\n";
          written = true;
        }
        if (dps[i]->getProcessingActions().count(DataProcessing::BASELINE_REDUCTION) == 1)
        {
          os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000593\" name=\"baseline reduction\" />\n";
          written = true;
        }
        if (dps[i]->getProcessingActions().count(DataProcessing::PEAK_PICKING) == 1)
        {
          os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000035\" name=\"peak picking\" />\n";
          written = true;
        }
        if (dps[i]->getProcessingActions().count(DataProcessing::ALIGNMENT) == 1)
        {
          os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000745\" name=\"retention time alignment\" />\n";
          written = true;
        }
        if (dps[i]->getProcessingActions().count(DataProcessing::CALIBRATION) == 1)
        {
          os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1001485\" name=\"m/z calibration\" />\n";
          written = true;
        }
        if (dps[i]->getProcessingActions().count(DataProcessing::NORMALIZATION) == 1)
        {
          os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1001484\" name=\"intensity normalization\" />\n";
          written = true;
        }
        if (dps[i]->getProcessingActions().count(DataProcessing::FILTERING) == 1)
        {
          os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1001486\" name=\"data filtering\" />\n";
          written = true;
        }
        //file format conversion
        if (dps[i]->getProcessingActions().count(DataProcessing::FORMAT_CONVERSION) == 1)
        {
          os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000530\" name=\"file format conversion\" />\n";
          written = true;
        }
        if (dps[i]->getProcessingActions().count(DataProcessing::CONVERSION_MZDATA) == 1)
        {
          os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000546\" name=\"Conversion to mzData\" />\n";
          written = true;
        }
        if (dps[i]->getProcessingActions().count(DataProcessing::CONVERSION_MZML) == 1)
        {
          os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000544\" name=\"Conversion to mzML\" />\n";
          written = true;
        }
        if (dps[i]->getProcessingActions().count(DataProcessing::CONVERSION_MZXML) == 1)
        {
          os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000545\" name=\"Conversion to mzXML\" />\n";
          written = true;
        }
        if (dps[i]->getProcessingActions().count(DataProcessing::CONVERSION_DTA) == 1)
        {
          os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000741\" name=\"Conversion to dta\" />\n";
          written = true;
        }
        if (!written)
        {
          os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000543\" name=\"data processing action\" />\n";
        }

        //data processing attribute
        if (dps[i]->getCompletionTime().isValid())
        {
          os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000747\" name=\"completion time\" value=\"" << dps[i]->getCompletionTime().toString("yyyy-MM-dd+hh:mm") << "\" />\n";
        }

        writeUserParam_(os, *(dps[i].get()), 4, "/mzML/dataProcessingList/dataProcessing/processingMethod/cvParam/@accession", validator);
        os << "\t\t\t</processingMethod>\n";
      }

      os << "\t\t</dataProcessing>\n";
    }

    void MzMLHandler::writeInstrument_(std::ostream& os, const std::string& id, const Instrument& in,
                                      const std::string& software_id, const Internal::MzMLValidator& validator)
    {
      os << "\t\t<instrumentConfiguration id=\"" << writeXMLAttribute_(id) << "\">\n";
      ControlledVocabulary::CVTerm in_term = getChildWithName_("MS:1000031", (in.getName().empty() ? in.getModel() : in.getName()));
      if (!in_term.id.empty())
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"" << in_term.id << "\" name=\"" << writeXMLAttribute_(in_term.name) << "\" />\n";
      }
      else
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000031\" name=\"instrument model\" />\n";
      }

      if (!in.getCustomizations().empty())
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000032\" name=\"customization\" value=\"" << writeXMLAttribute_(in.getCustomizations()) << "\" />\n";
      }

      //ion optics
      if (in.getIonOptics() == Instrument::IonOpticsType::MAGNETIC_DEFLECTION)
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000221\" name=\"magnetic deflection\" />\n";
      }
      else if (in.getIonOptics() == Instrument::IonOpticsType::DELAYED_EXTRACTION)
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000246\" name=\"delayed extraction\" />\n";
      }
      else if (in.getIonOptics() == Instrument::IonOpticsType::COLLISION_QUADRUPOLE)
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000275\" name=\"collision quadrupole\" />\n";
      }
      else if (in.getIonOptics() == Instrument::IonOpticsType::SELECTED_ION_FLOW_TUBE)
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000281\" name=\"selected ion flow tube\" />\n";
      }
      else if (in.getIonOptics() == Instrument::IonOpticsType::TIME_LAG_FOCUSING)
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000286\" name=\"time lag focusing\" />\n";
      }
      else if (in.getIonOptics() == Instrument::IonOpticsType::REFLECTRON)
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000300\" name=\"reflectron\" />\n";
      }
      else if (in.getIonOptics() == Instrument::IonOpticsType::EINZEL_LENS)
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000307\" name=\"einzel lens\" />\n";
      }
      else if (in.getIonOptics() == Instrument::IonOpticsType::FIRST_STABILITY_REGION)
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000309\" name=\"first stability region\" />\n";
      }
      else if (in.getIonOptics() == Instrument::IonOpticsType::FRINGING_FIELD)
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000310\" name=\"fringing field\" />\n";
      }
      else if (in.getIonOptics() == Instrument::IonOpticsType::KINETIC_ENERGY_ANALYZER)
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000311\" name=\"kinetic energy analyzer\" />\n";
      }
      else if (in.getIonOptics() == Instrument::IonOpticsType::STATIC_FIELD)
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000320\" name=\"static field\" />\n";
      }

      writeUserParam_(os, in, 3, "/mzML/instrumentConfigurationList/instrumentConfiguration/cvParam/@accession", validator);
      Size component_count = in.getIonSources().size() + in.getMassAnalyzers().size() + in.getIonDetectors().size();
      if (component_count != 0)
      {
        os << "\t\t\t<componentList count=\"" << (std::max)((Size)3, component_count) << "\">\n";
        //--------------------------------------------------------------------------------------------
        // ion source
        //--------------------------------------------------------------------------------------------
        for (Size i = 0; i < in.getIonSources().size(); ++i)
        {
          const IonSource& so = in.getIonSources()[i];
          os << "\t\t\t\t<source order=\"" << so.getOrder() << "\">\n";

          if (so.getInletType() == IonSource::InletType::CONTINUOUSFLOWFASTATOMBOMBARDMENT)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000055\" name=\"continuous flow fast atom bombardment\" />\n";
          }
          else if (so.getInletType() == IonSource::InletType::DIRECT)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000056\" name=\"direct inlet\" />\n";
          }
          else if (so.getInletType() == IonSource::InletType::ELECTROSPRAYINLET)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000057\" name=\"electrospray inlet\" />\n";
          }
          else if (so.getInletType() == IonSource::InletType::FLOWINJECTIONANALYSIS)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000058\" name=\"flow injection analysis\" />\n";
          }
          else if (so.getInletType() == IonSource::InletType::INDUCTIVELYCOUPLEDPLASMA)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000059\" name=\"inductively coupled plasma\" />\n";
          }
          else if (so.getInletType() == IonSource::InletType::INFUSION)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000060\" name=\"infusion\" />\n";
          }
          else if (so.getInletType() == IonSource::InletType::JETSEPARATOR)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000061\" name=\"jet separator\" />\n";
          }
          else if (so.getInletType() == IonSource::InletType::MEMBRANESEPARATOR)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000062\" name=\"membrane separator\" />\n";
          }
          else if (so.getInletType() == IonSource::InletType::MOVINGBELT)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000063\" name=\"moving belt\" />\n";
          }
          else if (so.getInletType() == IonSource::InletType::MOVINGWIRE)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000064\" name=\"moving wire\" />\n";
          }
          else if (so.getInletType() == IonSource::InletType::OPENSPLIT)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000065\" name=\"open split\" />\n";
          }
          else if (so.getInletType() == IonSource::InletType::PARTICLEBEAM)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000066\" name=\"particle beam\" />\n";
          }
          else if (so.getInletType() == IonSource::InletType::RESERVOIR)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000067\" name=\"reservoir\" />\n";
          }
          else if (so.getInletType() == IonSource::InletType::SEPTUM)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000068\" name=\"septum\" />\n";
          }
          else if (so.getInletType() == IonSource::InletType::THERMOSPRAYINLET)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000069\" name=\"thermospray inlet\" />\n";
          }
          else if (so.getInletType() == IonSource::InletType::BATCH)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000248\" name=\"direct insertion probe\" />\n";
          }
          else if (so.getInletType() == IonSource::InletType::CHROMATOGRAPHY)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000249\" name=\"direct liquid introduction\" />\n";
          }
          else if (so.getInletType() == IonSource::InletType::MEMBRANE)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000396\" name=\"membrane inlet\" />\n";
          }
          else if (so.getInletType() == IonSource::InletType::NANOSPRAY)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000485\" name=\"nanospray inlet\" />\n";
          }

          if (so.metaValueExists("ionization accession"))
          {
            os << "\t\t\t\t\t" << cv_.getTerm(so.getMetaValue("ionization accession").toString()).toXMLString("MS") << "\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::APCI)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000070\" name=\"atmospheric pressure chemical ionization\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::CI)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000071\" name=\"chemical ionization\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::ESI)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000073\" name=\"electrospray ionization\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::FAB)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000074\" name=\"fast atom bombardment ionization\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::MALDI)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000075\" name=\"matrix-assisted laser desorption ionization\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::MPI)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000227\" name=\"multiphoton ionization\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::AP_MALDI)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000239\" name=\"atmospheric pressure matrix-assisted laser desorption ionization\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::API)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000240\" name=\"atmospheric pressure ionization\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::DI)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000247\" name=\"desorption ionization\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::FA)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000255\" name=\"flowing afterglow\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::FD)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000257\" name=\"field desorption\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::FII)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000258\" name=\"field ionization\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::GD_MS)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000259\" name=\"glow discharge ionization\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::NICI)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000271\" name=\"Negative ion chemical ionization\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::NRMS)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000272\" name=\"neutralization reionization mass spectrometry\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::PI)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000273\" name=\"photoionization\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::PYMS)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000274\" name=\"pyrolysis mass spectrometry\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::REMPI)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000276\" name=\"resonance enhanced multiphoton ionization\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::SELDI)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000278\" name=\"surface enhanced laser desorption ionization\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::SEND)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000279\" name=\"surface enhanced neat desorption\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::AI)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000380\" name=\"adiabatic ionization\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::ASI)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000381\" name=\"associative ionization\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::APPI)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000382\" name=\"atmospheric pressure photoionization\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::AD)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000383\" name=\"autodetachment\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::AUI)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000384\" name=\"autoionization\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::CEI)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000385\" name=\"charge exchange ionization\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::CHEMI)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000386\" name=\"chemi-ionization\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::SILI)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000387\" name=\"desorption/ionization on silicon\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::DISSI)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000388\" name=\"dissociative ionization\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::EI)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000389\" name=\"electron ionization\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::LD)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000393\" name=\"laser desorption ionization\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::LSI)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000395\" name=\"liquid secondary ionization\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::MESI)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000397\" name=\"microelectrospray\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::NESI)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000398\" name=\"nanoelectrospray\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::PEI)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000399\" name=\"penning ionization\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::PD)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000400\" name=\"plasma desorption ionization\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::SI)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000402\" name=\"secondary ionization\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::SOI)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000403\" name=\"soft ionization\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::SPI)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000404\" name=\"spark ionization\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::SALDI)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000405\" name=\"surface-assisted laser desorption ionization\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::SUI)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000406\" name=\"surface ionization\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::TI)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000407\" name=\"thermal ionization\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::VI)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000408\" name=\"vertical ionization\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::FIB)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000446\" name=\"fast ion bombardment\" />\n";
          }
          else if (so.getIonizationMethod() == IonSource::IonizationMethod::IONMETHODNULL)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000008\" name=\"ionization type\" />\n";
          }

          writeUserParam_(os, so, 5, "/mzML/instrumentConfigurationList/instrumentConfiguration/componentList/source/cvParam/@accession", validator, {"ionization accession"});
          os << "\t\t\t\t</source>\n";
        }
        //FORCED
        if (component_count < 3 && in.getIonSources().empty())
        {
          os << "\t\t\t\t<source order=\"1234\">\n";
          os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000446\" name=\"fast ion bombardment\" />\n";
          os << "\t\t\t\t\t<userParam name=\"warning\" type=\"xsd:string\" value=\"invented ion source, to fulfill mzML schema\" />\n";
          os << "\t\t\t\t</source>\n";
        }
        //--------------------------------------------------------------------------------------------
        // mass analyzer
        //--------------------------------------------------------------------------------------------
        for (Size i = 0; i < in.getMassAnalyzers().size(); ++i)
        {
          const MassAnalyzer& ma = in.getMassAnalyzers()[i];
          os << "\t\t\t\t<analyzer order=\"" << ma.getOrder() << "\">\n";

          os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000014\" name=\"accuracy\" value=\"" << ma.getAccuracy() << "\" unitAccession=\"UO:0000169\" unitName=\"parts per million\" unitCvRef=\"UO\" />\n";
          // @todo: the parameters below are instrument specific and should not be written every time
          os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000022\" name=\"TOF Total Path Length\" value=\"" << ma.getTOFTotalPathLength() << "\" unitAccession=\"UO:0000008\" unitName=\"meter\" unitCvRef=\"UO\" />\n";
          os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000024\" name=\"final MS exponent\" value=\"" << ma.getFinalMSExponent() << "\" />\n";
          os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000025\" name=\"magnetic field strength\" value=\"" << ma.getMagneticFieldStrength() << "\" unitAccession=\"UO:0000228\" unitName=\"tesla\" unitCvRef=\"UO\" />\n";

          if (ma.getReflectronState() == MassAnalyzer::ReflectronState::ON)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000106\" name=\"reflectron on\" />\n";

          }
          else if (ma.getReflectronState() == MassAnalyzer::ReflectronState::OFF)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000105\" name=\"reflectron off\" />\n";
          }

          if (ma.metaValueExists("mass analyzer accession"))
          {
            os << "\t\t\t\t\t" << cv_.getTerm(ma.getMetaValue("mass analyzer accession").toString()).toXMLString("MS") << "\n";
          }
          else if (ma.getType() == MassAnalyzer::AnalyzerType::FOURIERTRANSFORM)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000079\" name=\"fourier transform ion cyclotron resonance\" />\n";
          }
          else if (ma.getType() == MassAnalyzer::AnalyzerType::SECTOR)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000080\" name=\"magnetic sector\" />\n";
          }
          else if (ma.getType() == MassAnalyzer::AnalyzerType::QUADRUPOLE)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000081\" name=\"quadrupole\" />\n";
          }
          else if (ma.getType() == MassAnalyzer::AnalyzerType::TOF)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000084\" name=\"time-of-flight\" />\n";
          }
          else if (ma.getType() == MassAnalyzer::AnalyzerType::ESA)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000254\" name=\"electrostatic energy analyzer\" />\n";
          }
          else if (ma.getType() == MassAnalyzer::AnalyzerType::IT)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000264\" name=\"ion trap\" />\n";
          }
          else if (ma.getType() == MassAnalyzer::AnalyzerType::ORBITRAP)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000484\" name=\"orbitrap\" />\n";
          }
          else if (ma.getType() == MassAnalyzer::AnalyzerType::AXIALEJECTIONLINEARIONTRAP)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000078\" name=\"axial ejection linear ion trap\" />\n";
          }
          else if (ma.getType() == MassAnalyzer::AnalyzerType::PAULIONTRAP)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000082\" name=\"quadrupole ion trap\" />\n";
          }
          else if (ma.getType() == MassAnalyzer::AnalyzerType::RADIALEJECTIONLINEARIONTRAP)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000083\" name=\"radial ejection linear ion trap\" />\n";
          }
          else if (ma.getType() == MassAnalyzer::AnalyzerType::LIT)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000291\" name=\"linear ion trap\" />\n";
          }
          else if (ma.getType() == MassAnalyzer::AnalyzerType::ANALYZERNULL || hasLegacyAnalyzerType(ma))
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000443\" name=\"mass analyzer type\" />\n";
          }

          writeUserParam_(os, ma, 5, "/mzML/instrumentConfigurationList/instrumentConfiguration/componentList/analyzer/cvParam/@accession", validator, {"mass analyzer accession"});
          if (hasLegacyAnalyzerType(ma)) // after all cvParams, as the schema requires
          {
            os << "\t\t\t\t\t<userParam name=\"" << legacy_analyzer_type_param << "\" type=\"xsd:string\" value=\"" << writeXMLAttribute_(MassAnalyzer::analyzerTypeToString(ma.getType())) << "\" />\n";
          }
          os << "\t\t\t\t</analyzer>\n";
        }
        //FORCED
        if (component_count < 3 && in.getMassAnalyzers().empty())
        {
          os << "\t\t\t\t<analyzer order=\"1234\">\n";
          os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000443\" name=\"mass analyzer type\" />\n";
          os << "\t\t\t\t\t<userParam name=\"warning\" type=\"xsd:string\" value=\"invented mass analyzer, to fulfill mzML schema\" />\n";
          os << "\t\t\t\t</analyzer>\n";
        }
        //--------------------------------------------------------------------------------------------
        // ion detector
        //--------------------------------------------------------------------------------------------
        for (Size i = 0; i < in.getIonDetectors().size(); ++i)
        {
          const IonDetector& id = in.getIonDetectors()[i];
          os << "\t\t\t\t<detector order=\"" << id.getOrder() << "\">\n";

          os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000028\" name=\"detector resolution\" value=\"" << id.getResolution() << "\" />\n";
          os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000029\" name=\"sampling frequency\" value=\"" << id.getADCSamplingFrequency() << "\" unitAccession=\"UO:0000106\" unitName=\"hertz\" unitCvRef=\"UO\" />\n";

          if (id.getAcquisitionMode() == IonDetector::AcquisitionMode::ADC)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000117\" name=\"analog-digital converter\" />\n";
          }
          else if (id.getAcquisitionMode() == IonDetector::AcquisitionMode::PULSECOUNTING)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000118\" name=\"pulse counting\" />\n";
          }
          else if (id.getAcquisitionMode() == IonDetector::AcquisitionMode::TDC)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000119\" name=\"time-digital converter\" />\n";
          }
          else if (id.getAcquisitionMode() == IonDetector::AcquisitionMode::TRANSIENTRECORDER)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000120\" name=\"transient recorder\" />\n";
          }

          if (id.getType() == IonDetector::Type::CHANNELTRON)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000107\" name=\"channeltron\" />\n";
          }
          else if (id.getType() == IonDetector::Type::DALYDETECTOR)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000110\" name=\"daly detector\" />\n";
          }
          else if (id.getType() == IonDetector::Type::FARADAYCUP)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000112\" name=\"faraday cup\" />\n";
          }
          else if (id.getType() == IonDetector::Type::MICROCHANNELPLATEDETECTOR)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000114\" name=\"microchannel plate detector\" />\n";
          }
          else if (id.getType() == IonDetector::Type::MULTICOLLECTOR)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000115\" name=\"multi-collector\" />\n";
          }
          else if (id.getType() == IonDetector::Type::PHOTOMULTIPLIER)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000116\" name=\"photomultiplier\" />\n";
          }
          else if (id.getType() == IonDetector::Type::ELECTRONMULTIPLIER)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000253\" name=\"electron multiplier\" />\n";
          }
          else if (id.getType() == IonDetector::Type::ARRAYDETECTOR)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000345\" name=\"array detector\" />\n";
          }
          else if (id.getType() == IonDetector::Type::CONVERSIONDYNODE)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000346\" name=\"conversion dynode\" />\n";
          }
          else if (id.getType() == IonDetector::Type::DYNODE)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000347\" name=\"dynode\" />\n";
          }
          else if (id.getType() == IonDetector::Type::FOCALPLANECOLLECTOR)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000348\" name=\"focal plane collector\" />\n";
          }
          else if (id.getType() == IonDetector::Type::IONTOPHOTONDETECTOR)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000349\" name=\"ion-to-photon detector\" />\n";
          }
          else if (id.getType() == IonDetector::Type::POINTCOLLECTOR)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000350\" name=\"point collector\" />\n";
          }
          else if (id.getType() == IonDetector::Type::POSTACCELERATIONDETECTOR)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000351\" name=\"postacceleration detector\" />\n";
          }
          else if (id.getType() == IonDetector::Type::PHOTODIODEARRAYDETECTOR)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000621\" name=\"photodiode array detector\" />\n";
          }
          else if (id.getType() == IonDetector::Type::INDUCTIVEDETECTOR)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000624\" name=\"inductive detector\" />\n";
          }
          else if (id.getType() == IonDetector::Type::CONVERSIONDYNODEELECTRONMULTIPLIER)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000108\" name=\"conversion dynode electron multiplier\" />\n";
          }
          else if (id.getType() == IonDetector::Type::CONVERSIONDYNODEPHOTOMULTIPLIER)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000109\" name=\"conversion dynode photomultiplier\" />\n";
          }
          else if (id.getType() == IonDetector::Type::ELECTRONMULTIPLIERTUBE)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000111\" name=\"electron multiplier tube\" />\n";
          }
          else if (id.getType() == IonDetector::Type::FOCALPLANEARRAY)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000113\" name=\"focal plane array\" />\n";
          }
          else if (id.getType() == IonDetector::Type::TYPENULL)
          {
            os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000026\" name=\"detector type\" />\n";
          }

          writeUserParam_(os, id, 5, "/mzML/instrumentConfigurationList/instrumentConfiguration/componentList/detector/cvParam/@accession", validator);
          os << "\t\t\t\t</detector>\n";
        }
        //FORCED
        if (component_count < 3 && in.getIonDetectors().empty())
        {
          os << "\t\t\t\t<detector order=\"1234\">\n";
          os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000107\" name=\"channeltron\" />\n";
          os << "\t\t\t\t\t<userParam name=\"warning\" type=\"xsd:string\" value=\"invented ion detector, to fulfill mzML schema\" />\n";
          os << "\t\t\t\t</detector>\n";
        }
        os << "\t\t\t</componentList>\n";
      }
      os << "\t\t\t<softwareRef ref=\"" << writeXMLAttribute_(software_id) << "\" />\n";
      os << "\t\t</instrumentConfiguration>\n";

    }

    void MzMLHandler::writePrecursor_(std::ostream& os, const Precursor& precursor, const Internal::MzMLValidator& validator)
    {
      // optional attributes
      std::string external_spectrum_id =
          precursor.metaValueExists("external_spectrum_id") ?
          " externalSpectrumID=\"" + writeXMLAttribute_(precursor.getMetaValue("external_spectrum_id").toString()) + "\"" :
          "";
      std::string spectrum_ref =
          precursor.metaValueExists("spectrum_ref") ?
          " spectrumRef=\"" + writeXMLAttribute_(precursor.getMetaValue("spectrum_ref").toString()) + "\"":
          "";

      os << "\t\t\t\t\t<precursor" + external_spectrum_id + spectrum_ref + ">\n";
      //--------------------------------------------------------------------------------------------
      //isolation window (optional)
      //--------------------------------------------------------------------------------------------

      // precursor m/z may come from "selected ion":
      double mz = precursor.getMetaValue("isolation window target m/z",
                                         precursor.getMZ());
      // Note that TPP parsers break when the isolation window is written out
      // in mzML files and the precursorMZ gets set to zero.
      if (mz > 0.0 && !options_.getForceTPPCompatability())
      {
        os << "\t\t\t\t\t\t<isolationWindow>\n";
        os << "\t\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000827\" name=\"isolation window target m/z\" value=\"" << mz << "\" unitAccession=\"MS:1000040\" unitName=\"m/z\" unitCvRef=\"MS\" />\n";
        if (precursor.getIsolationWindowLowerOffset() > 0.0 || precursor.metaValueExists("isolation window lower offset"))
        {
          os << "\t\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000828\" name=\"isolation window lower offset\" value=\"" << (precursor.getIsolationWindowLowerOffset() != 0.0 ? precursor.getIsolationWindowLowerOffset() : double(precursor.getMetaValue("isolation window lower offset", 0.0))) << "\" unitAccession=\"MS:1000040\" unitName=\"m/z\" unitCvRef=\"MS\" />\n";
        }
        if (precursor.getIsolationWindowUpperOffset() > 0.0 || precursor.metaValueExists("isolation window upper offset"))
        {
          os << "\t\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000829\" name=\"isolation window upper offset\" value=\"" << (precursor.getIsolationWindowUpperOffset() != 0.0 ? precursor.getIsolationWindowUpperOffset() : double(precursor.getMetaValue("isolation window upper offset", 0.0))) << "\" unitAccession=\"MS:1000040\" unitName=\"m/z\" unitCvRef=\"MS\" />\n";
        }
        os << "\t\t\t\t\t\t</isolationWindow>\n";
      }
      //userParam: no extra object for it => no user parameters

      //--------------------------------------------------------------------------------------------
      //selected ion list (optional)
      //--------------------------------------------------------------------------------------------
      //

      if (options_.getForceTPPCompatability() ||
          precursor.getCharge() != 0 ||
          precursor.getIntensity() > 0.0 ||
          precursor.getDriftTime() >= 0.0 ||
          precursor.getDriftTimeUnit() == DriftTimeUnit::FAIMS_COMPENSATION_VOLTAGE ||
          !precursor.getPossibleChargeStates().empty() ||
          precursor.getMZ() > 0.0)
      {
        // precursor m/z may come from "isolation window":
        mz = precursor.getMetaValue("selected ion m/z",
                                    precursor.getMZ());
        os << "\t\t\t\t\t\t<selectedIonList count=\"1\">\n";
        os << "\t\t\t\t\t\t\t<selectedIon>\n";
        os << "\t\t\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000744\" name=\"selected ion m/z\" value=\"" << mz << "\" unitAccession=\"MS:1000040\" unitName=\"m/z\" unitCvRef=\"MS\" />\n";
        if (options_.getForceTPPCompatability() || precursor.getCharge() != 0)
        {
          os << "\t\t\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000041\" name=\"charge state\" value=\"" << precursor.getCharge() << "\" />\n";
        }
        if (precursor.getIntensity() > 0.0 || precursor.metaValueExists("peak intensity"))
        {
          const auto& unit = cv_.getTerm(precursor.getMetaValue("peak intensity unit accession", "MS:1000132").toString());
          os << "\t\t\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000042\" name=\"peak intensity\" value=\"" << precursor.getIntensity()
             << "\" unitAccession=\"" << unit.id << "\" unitName=\"" << unit.name << "\" unitCvRef=\"" << unit.id.substr(0, unit.id.find(':')) << "\" />\n";
        }
        for (Size j = 0; j < precursor.getPossibleChargeStates().size(); ++j)
        {
          os << "\t\t\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000633\" name=\"possible charge state\" value=\"" << precursor.getPossibleChargeStates()[j] << "\" />\n";
        }

        if (precursor.getDriftTime() != IMTypes::DRIFTTIME_NOT_SET)
        {
          switch (precursor.getDriftTimeUnit())
          {
            default:
              // assume milliseconds, but warn
              warning(STORE,std::string("Precursor drift time unit not set, assume milliseconds"));
              [[fallthrough]];
            case DriftTimeUnit::MILLISECOND:
              os << "\t\t\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1002476\" name=\"ion mobility drift time\" value=\"" << precursor.getDriftTime()
                  << "\" unitAccession=\"UO:0000028\" unitName=\"millisecond\" unitCvRef=\"UO\" />\n";
              break;
            case DriftTimeUnit::VSSC:
              os << "\t\t\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1002815\" name=\"inverse reduced ion mobility\" value=\"" << precursor.getDriftTime()
                  << "\" unitAccession=\"MS:1002814\" unitName=\"volt-second per square centimeter\" unitCvRef=\"MS\" />\n";
              break;
            case DriftTimeUnit::CCS:
              os << "\t\t\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1002954\" name=\"collisional cross sectional area\" value=\"" << precursor.getDriftTime()
                  << "\" unitAccession=\"UO:0000324\" unitName=\"square angstrom\" unitCvRef=\"UO\" />\n";
              break;
            case DriftTimeUnit::FAIMS_COMPENSATION_VOLTAGE: // an ion selection attribute in the PSI-MS CV, read back from <selectedIon>
              os << "\t\t\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1001581\" name=\"FAIMS compensation voltage\" value=\"" << precursor.getDriftTime()
                  << "\" unitAccession=\"UO:0000218\" unitName=\"volt\" unitCvRef=\"UO\" />\n";
              break;
          }
        }
        //userParam: no extra object for it => no user parameters
        os << "\t\t\t\t\t\t\t</selectedIon>\n";
        os << "\t\t\t\t\t\t</selectedIonList>\n";
      }

      //--------------------------------------------------------------------------------------------
      //activation (mandatory)
      //--------------------------------------------------------------------------------------------
      os << "\t\t\t\t\t\t<activation>\n";
#ifdef __clang__
      #pragma clang diagnostic push
      #pragma clang diagnostic ignored "-Wfloat-equal"
#endif
      if (precursor.getActivationEnergy() != 0)
#ifdef __clang__
      #pragma clang diagnostic pop
#endif
      {
        os << "\t\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000509\" name=\"activation energy\" value=\"" << precursor.getActivationEnergy() << "\" unitAccession=\"UO:0000266\" unitName=\"electronvolt\" unitCvRef=\"UO\" />\n";
      }
      if (precursor.getActivationMethods().count(Precursor::ActivationMethod::CID) != 0)
      {
        os << "\t\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000133\" name=\"collision-induced dissociation\" />\n";
      }
      if (precursor.getActivationMethods().count(Precursor::ActivationMethod::PD) != 0)
      {
        os << "\t\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000134\" name=\"plasma desorption\" />\n";
      }
      if (precursor.getActivationMethods().count(Precursor::ActivationMethod::PSD) != 0)
      {
        os << "\t\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000135\" name=\"post-source decay\" />\n";
      }
      if (precursor.getActivationMethods().count(Precursor::ActivationMethod::SID) != 0)
      {
        os << "\t\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000136\" name=\"surface-induced dissociation\" />\n";
      }
      if (precursor.getActivationMethods().count(Precursor::ActivationMethod::BIRD) != 0)
      {
        os << "\t\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000242\" name=\"blackbody infrared radiative dissociation\" />\n";
      }
      if (precursor.getActivationMethods().count(Precursor::ActivationMethod::ECD) != 0)
      {
        os << "\t\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000250\" name=\"electron capture dissociation\" />\n";
      }
      if (precursor.getActivationMethods().count(Precursor::ActivationMethod::IMD) != 0)
      {
        os << "\t\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000262\" name=\"infrared multiphoton dissociation\" />\n";
      }
      if (precursor.getActivationMethods().count(Precursor::ActivationMethod::SORI) != 0)
      {
        os << "\t\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000282\" name=\"sustained off-resonance irradiation\" />\n";
      }
      if (precursor.getActivationMethods().count(Precursor::ActivationMethod::HCID) != 0)
      {
        os << "\t\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1002481\" name=\"higher energy beam-type collision-induced dissociation\" />\n";
      }
      if (precursor.getActivationMethods().count(Precursor::ActivationMethod::HCD) != 0)
      {
        os << "\t\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000422\" name=\"beam-type collision-induced dissociation\" />\n";
      }
      if (precursor.getActivationMethods().count(Precursor::ActivationMethod::TRAP) != 0)
      {
        os << "\t\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1002472\" name=\"trap-type collision-induced dissociation\" />\n";
      }
      if (precursor.getActivationMethods().count(Precursor::ActivationMethod::LCID) != 0)
      {
        os << "\t\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000433\" name=\"low-energy collision-induced dissociation\" />\n";
      }
      if (precursor.getActivationMethods().count(Precursor::ActivationMethod::PHD) != 0)
      {
        os << "\t\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000435\" name=\"photodissociation\" />\n";
      }
      if (precursor.getActivationMethods().count(Precursor::ActivationMethod::ETD) != 0)
      {
        os << "\t\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000598\" name=\"electron transfer dissociation\" />\n";
      }
      // ETciD / EThcD are already expressed by an explicit supplemental activation term (written
      // below as a cvParam from the meta values), so the combined term is only written without one.
      const bool write_etcid = precursor.getActivationMethods().count(Precursor::ActivationMethod::ETciD) != 0 &&
                               !precursor.metaValueExists("supplemental collision-induced dissociation");
      const bool write_ethcd = precursor.getActivationMethods().count(Precursor::ActivationMethod::EThcD) != 0 &&
                               !precursor.metaValueExists("supplemental beam-type collision-induced dissociation");
      if (write_etcid)
      {
        os << "\t\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1003182\" name=\"electron-transfer/collision-induced dissociation\" />\n";
      }
      if (write_ethcd)
      {
        os << "\t\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1002631\" name=\"electron-transfer/higher-energy collision dissociation\" />\n";
      }
      if (precursor.getActivationMethods().count(Precursor::ActivationMethod::PQD) != 0)
      {
        os << "\t\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000599\" name=\"pulsed q dissociation\" />\n";
      }
      if (precursor.getActivationMethods().count(Precursor::ActivationMethod::INSOURCE) != 0)
      {
        os << "\t\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1001880\" name=\"in-source collision-induced dissociation\" />\n";
      }
      if (precursor.getActivationMethods().count(Precursor::ActivationMethod::LIFT) != 0)
      {
        os << "\t\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1002000\" name=\"LIFT\" />\n";
      }
      // mzML requires a dissociation method, but PSI-MS lists the combined terms (MS:1003181) as precursor
      // activation attributes: write the generic term unless another activation method provides one
      if (precursor.getActivationMethods().size() == static_cast<Size>(write_etcid) + static_cast<Size>(write_ethcd))
      {
        os << "\t\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000044\" name=\"dissociation method\" />\n";
      }
      // as "precursor" has no own user param its userParam is stored here;
      // don't write out parameters that are used internally to distinguish
      // between precursor m/z values from different sources:
      writeUserParam_(os, precursor, 7, "/mzML/run/spectrumList/spectrum/precursorList/precursor/activation/cvParam/@accession", validator, {"isolation window target m/z", "selected ion m/z", "external_spectrum_id", "spectrum_ref", "peak intensity unit accession", "peak intensity", "isolation window lower offset", "isolation window upper offset"});
      os << "\t\t\t\t\t\t</activation>\n";
      os << "\t\t\t\t\t</precursor>\n";

    }

    void MzMLHandler::writeProduct_(std::ostream& os, const Product& product, const Internal::MzMLValidator& validator)
    {
      os << "\t\t\t\t\t<product>\n";
      os << "\t\t\t\t\t\t<isolationWindow>\n";
      os << "\t\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000827\" name=\"isolation window target m/z\" value=\"" << product.getMZ() << "\" unitAccession=\"MS:1000040\" unitName=\"m/z\" unitCvRef=\"MS\" />\n";
      if ( product.getIsolationWindowLowerOffset() > 0.0)
      {
          os << "\t\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000828\" name=\"isolation window lower offset\" value=\"" << product.getIsolationWindowLowerOffset() << "\" unitAccession=\"MS:1000040\" unitName=\"m/z\" unitCvRef=\"MS\" />\n";
      }
      if ( product.getIsolationWindowUpperOffset() > 0.0)
      {
          os << "\t\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000829\" name=\"isolation window upper offset\" value=\"" << product.getIsolationWindowUpperOffset() << "\" unitAccession=\"MS:1000040\" unitName=\"m/z\" unitCvRef=\"MS\" />\n";
      }
      writeUserParam_(os, product, 7, "/mzML/run/spectrumList/spectrum/productList/product/isolationWindow/cvParam/@accession", validator);
      os << "\t\t\t\t\t\t</isolationWindow>\n";
      os << "\t\t\t\t\t</product>\n";
    }

    void MzMLHandler::writeTo(std::ostream& os)
    {
      const MapType& exp = *(cexp_);
      logger_.startProgress(0, exp.size() + exp.getChromatograms().size(), "storing mzML file");
      int progress = 0;
      UInt stored_spectra = 0;
      UInt stored_chromatograms = 0;
      Internal::MzMLValidator validator(mapping_, cv_);

      std::vector<std::vector< ConstDataProcessingPtr > > dps;
      //--------------------------------------------------------------------------------------------
      //header
      //--------------------------------------------------------------------------------------------
      writeHeader_(os, exp, dps, validator);

      //--------------------------------------------------------------------------------------------
      // spectra
      //--------------------------------------------------------------------------------------------
      if (!exp.empty())
      {
        // INFO : do not try to be smart and skip empty spectra or
        // chromatograms. There can be very good reasons for this (e.g. if the
        // meta information needs to be stored here but the actual data is
        // stored somewhere else).
        os << "\t\t<spectrumList count=\"" << exp.size() << "\" defaultDataProcessingRef=\"dp_sp_0\">\n";

        // check native ids
        bool renew_native_ids = false;
        for (Size s_idx = 0; s_idx < exp.size(); ++s_idx)
        {
          if (!StringUtils::has(exp[s_idx].getNativeID(), '='))
          {
            renew_native_ids = true;
            break;
          }
        }

        // issue warning if something is wrong
        if (renew_native_ids)
        {
          warning(STORE,std::string("Invalid native IDs detected. Using spectrum identifier nativeID format (spectrum=xsd:nonNegativeInteger) for all spectra."));
        }

        // write actual data
        // Serialising one spectrum is independent of every other; only the concatenation is ordered. Chunks of
        // spectra are encoded in parallel into their own buffers and appended in index order by an ordered loop
        // (writing overlaps encoding), which gives the bytes of the serial loop. (Serial writing is CPU-bound:
        // about 400 MB/s on a filesystem that takes 4 GB/s.)
        //
        // writeSpectrum_() is not reentrant on one handler (it memoises CV-term checks in cached_terms_ and records
        // offsets), so each worker gets its own handler with the same options; the workers share the read-only
        // experiment, dps and validator (locateTerm() only reads). Chunks are cut by an estimate of their text size
        // (4 MB or 256 spectra, whichever comes first; independent of the thread count), and a worker holds one
        // chunk at a time, so the buffered text is about workers x 4 MB, or one spectrum per worker where a single
        // spectrum is larger. (The estimate counts peaks and data arrays; other metadata is taken as 1 kB.)
        {
          const Size n_spec = exp.size();
          std::vector<Size> cut{0};
          {
            const Size max_bytes = Size(4) << 20, max_spectra = 256;
            Size bytes = 0;
            for (Size s_idx = 0; s_idx < n_spec; ++s_idx)
            {
              const SpectrumType& s = exp[s_idx];
              // base64 of a 64-bit value takes < 11 characters, of a string < 2 per character
              Size est = 1024 + 22 * s.size();
              for (const auto& a : s.getFloatDataArrays()) { est += 11 * a.size(); }
              for (const auto& a : s.getIntegerDataArrays()) { est += 11 * a.size(); }
              for (const auto& a : s.getStringDataArrays()) { for (const auto& str : a) { est += 2 * (str.size() + 1); } }
              if (s_idx > cut.back() && (bytes + est > max_bytes || s_idx - cut.back() >= max_spectra))
              {
                cut.push_back(s_idx);   // a large spectrum starts a chunk of its own instead of growing a full one
                bytes = 0;
              }
              bytes += est;
            }
            if (n_spec > cut.back()) { cut.push_back(n_spec); }
          }
          const Size n_chunk = cut.size() - 1;
#ifdef _OPENMP
          const Size n_thr = omp_in_parallel() ? 1 : (Size)std::max(1, omp_get_max_threads());
#else
          const Size n_thr = 1;
#endif
          const Size n_workers = std::min(n_thr, n_chunk);
          if (n_workers <= 1)
          {
            // one thread or one chunk: nothing to overlap, so no buffering
            for (Size s_idx = 0; s_idx < n_spec; ++s_idx)
            {
              logger_.setProgress(progress++);
              writeSpectrum_(os, exp[s_idx], s_idx, validator, renew_native_ids, dps);
              ++stored_spectra;
            }
          }
          else
          {
            std::vector<std::unique_ptr<MzMLHandler>> hs(n_workers);
            for (Size t = 0; t < n_workers; ++t)
            {
              hs[t].reset(new MzMLHandler(exp, file_, version_, logger_));
              hs[t]->options_ = options_;   // the options decide output; they must match exactly
            }
            // The formatting of os, read once: a worker must not read os while another one writes to it.
            const std::locale loc = os.getloc();
            const std::streamsize precision = os.precision();
            const std::ios::fmtflags flags = os.flags();
            const char fill = os.fill();
            std::exception_ptr wr_err;
            std::atomic<bool> failed{false};
            const auto keep_error = [&]()
            {
#pragma omp critical (OPENMS_MzMLHandler_write_error)
              if (!wr_err) { wr_err = std::current_exception(); }
              failed = true;
            };
#pragma omp parallel for ordered schedule(dynamic, 1) num_threads((int)n_workers)
            for (SignedSize c = 0; c < (SignedSize)n_chunk; ++c)
            {
              std::string text;
              std::vector<std::pair<std::string, Int64>> offs;
              bool encoded = false;
              if (!failed)
              {
                // An exception must never escape an OpenMP region: that calls std::terminate.
                try
                {
#ifdef _OPENMP
                  const Size tid = (Size)omp_get_thread_num();
#else
                  const Size tid = 0;
#endif
                  std::ostringstream buf;
                  buf.imbue(loc);   // the formatting of os, or the numbers differ
                  buf.precision(precision);
                  buf.flags(flags);
                  buf.fill(fill);
                  // a failed write to the buffer (out of memory) must throw, not publish a truncated chunk
                  buf.exceptions(std::ios::badbit | std::ios::failbit);
                  for (Size s_idx = cut[c]; s_idx < cut[c + 1]; ++s_idx)
                  {
                    hs[tid]->writeSpectrum_(buf, exp[s_idx], s_idx, validator, renew_native_ids, dps);
                  }
                  text = std::move(buf).str();
                  offs.swap(hs[tid]->spectra_offsets_);   // relative to buf (writeSpectrum_ took buf.tellp())
                  encoded = true;
                }
                catch (...) { keep_error(); }
              }
#pragma omp ordered
              {
                if (encoded && !failed)
                {
                  try
                  {
                    // Rebase to where the chunk lands in the file. A stream without a position (tellp() == -1,
                    // e.g. gzip/bzip2 output) gets the serial loop's value: -1 + 3 for every spectrum.
                    const Int64 base = (Int64)os.tellp();
                    os.write(text.data(), (std::streamsize)text.size());
                    for (const auto& p : offs) { spectra_offsets_.emplace_back(p.first, base < 0 ? base + 3 : base + p.second); }
                    const Size n = cut[c + 1] - cut[c];
                    progress += (int)n;
                    logger_.setProgress(progress);
                    stored_spectra += (UInt)n;
                  }
                  catch (...) { keep_error(); }
                }
              }
            }
            if (wr_err)
            {
              logger_.endProgress();   // the display started above; the endProgress() below is not reached
              std::rethrow_exception(wr_err);
            }
          }
        }
        os << "\t\t</spectrumList>\n";
      }

      //--------------------------------------------------------------------------------------------
      // chromatograms
      //--------------------------------------------------------------------------------------------
      if (!exp.getChromatograms().empty())
      {
        // INFO : do not try to be smart and skip empty spectra or
        // chromatograms. There can be very good reasons for this (e.g. if the
        // meta information needs to be stored here but the actual data is
        // stored somewhere else).
        os << "\t\t<chromatogramList count=\"" << exp.getChromatograms().size() << "\" defaultDataProcessingRef=\"dp_sp_0\">\n";
        for (Size c_idx = 0; c_idx != exp.getChromatograms().size(); ++c_idx)
        {
          logger_.setProgress(progress++);
          const ChromatogramType& chromatogram = exp.getChromatograms()[c_idx];
          writeChromatogram_(os, chromatogram, c_idx, validator);
          ++stored_chromatograms;
        }
        os << "\t\t</chromatogramList>" << "\n";
      }

      MzMLHandlerHelper::writeFooter_(os, options_, spectra_offsets_, chromatograms_offsets_);

      OPENMS_LOG_DEBUG << stored_spectra << " spectra and " << stored_chromatograms << " chromatograms stored.\n";

      logger_.endProgress(os.tellp());
    }

    void MzMLHandler::writeHeader_(std::ostream& os,
                                   const MapType& exp,
                                   std::vector<std::vector< ConstDataProcessingPtr > >& dps,
                                   const Internal::MzMLValidator& validator)
    {
      os << "<?xml version=\"1.0\" encoding=\"ISO-8859-1\"?>\n";

      if (options_.getWriteIndex())
      {
        os << "<indexedmzML xmlns=\"http://psi.hupo.org/ms/mzml\" xmlns:xsi=\"http://www.w3.org/2001/XMLSchema-instance\" xsi:schemaLocation=\"http://psi.hupo.org/ms/mzml http://psidev.info/files/ms/mzML/xsd/mzML1.1.0_idx.xsd\">\n";
      }
      os << R"(<mzML xmlns="http://psi.hupo.org/ms/mzml" xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance" xsi:schemaLocation="http://psi.hupo.org/ms/mzml http://psidev.info/files/ms/mzML/xsd/mzML1.1.0.xsd" accession=")" << writeXMLAttribute_(exp.getIdentifier()) << "\" version=\"" << version_ << "\">\n";
      //--------------------------------------------------------------------------------------------
      // CV list
      //--------------------------------------------------------------------------------------------
      os << "\t<cvList count=\"5\">\n"
         << "\t\t<cv id=\"MS\" fullName=\"Proteomics Standards Initiative Mass Spectrometry Ontology\" URI=\"http://psidev.cvs.sourceforge.net/*checkout*/psidev/psi/psi-ms/mzML/controlledVocabulary/psi-ms.obo\"/>\n"
         << "\t\t<cv id=\"UO\" fullName=\"Unit Ontology\" URI=\"http://obo.cvs.sourceforge.net/obo/obo/ontology/phenotype/unit.obo\"/>\n"
         << "\t\t<cv id=\"BTO\" fullName=\"BrendaTissue545\" version=\"unknown\" URI=\"http://www.brenda-enzymes.info/ontology/tissue/tree/update/update_files/BrendaTissueOBO\"/>\n"
         << "\t\t<cv id=\"GO\" fullName=\"Gene Ontology - Slim Versions\" version=\"unknown\" URI=\"http://www.geneontology.org/GO_slims/goslim_goa.obo\"/>\n"
         << "\t\t<cv id=\"PATO\" fullName=\"Quality ontology\" version=\"unknown\" URI=\"http://obo.cvs.sourceforge.net/*checkout*/obo/obo/ontology/phenotype/quality.obo\"/>\n"
         << "\t</cvList>\n";
      //--------------------------------------------------------------------------------------------
      // file content
      //--------------------------------------------------------------------------------------------
      os << "\t<fileDescription>\n";
      os << "\t\t<fileContent>\n";
      std::map<InstrumentSettings::ScanMode, UInt> file_content;
      for (Size i = 0; i < exp.size(); ++i)
      {
        ++file_content[exp[i].getInstrumentSettings().getScanMode()];
      }
      if (file_content.contains(InstrumentSettings::ScanMode::MASSSPECTRUM))
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000294\" name=\"mass spectrum\" />\n";
      }
      if (file_content.contains(InstrumentSettings::ScanMode::MS1SPECTRUM))
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000579\" name=\"MS1 spectrum\" />\n";
      }
      if (file_content.contains(InstrumentSettings::ScanMode::MSNSPECTRUM))
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000580\" name=\"MSn spectrum\" />\n";
      }
      if (file_content.contains(InstrumentSettings::ScanMode::SIM))
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000582\" name=\"SIM spectrum\" />\n";
      }
      if (file_content.contains(InstrumentSettings::ScanMode::SRM))
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000583\" name=\"SRM spectrum\" />\n";
      }
      if (file_content.contains(InstrumentSettings::ScanMode::CRM))
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000581\" name=\"CRM spectrum\" />\n";
      }
      if (file_content.contains(InstrumentSettings::ScanMode::PRECURSOR))
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000341\" name=\"precursor ion spectrum\" />\n";
      }
      if (file_content.contains(InstrumentSettings::ScanMode::CNG))
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000325\" name=\"constant neutral gain spectrum\" />\n";
      }
      if (file_content.contains(InstrumentSettings::ScanMode::CNL))
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000326\" name=\"constant neutral loss spectrum\" />\n";
      }
      if (file_content.contains(InstrumentSettings::ScanMode::EMR))
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000804\" name=\"electromagnetic radiation spectrum\" />\n";
      }
      if (file_content.contains(InstrumentSettings::ScanMode::EMISSION))
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000805\" name=\"emission spectrum\" />\n";
      }
      if (file_content.contains(InstrumentSettings::ScanMode::ABSORPTION))
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000806\" name=\"absorption spectrum\" />\n";
      }
      if (file_content.contains(InstrumentSettings::ScanMode::EMC))
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000789\" name=\"enhanced multiply charged spectrum\" />\n";
      }
      if (file_content.contains(InstrumentSettings::ScanMode::TDF))
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000790\" name=\"time-delayed fragmentation spectrum\" />\n";
      }
      if (file_content.contains(InstrumentSettings::ScanMode::UNKNOWN) || file_content.empty())
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000294\" name=\"mass spectrum\" />\n";
      }
      // writeUserParam_(os, exp, 3, "/mzML/fileDescription/fileContent/cvParam/@accession", validator);
      os << "\t\t</fileContent>\n";

      //--------------------------------------------------------------------------------------------
      // source file list
      //--------------------------------------------------------------------------------------------
      //find out how many spectra source files need to be written
      UInt sf_sp_count = 0;
      for (Size i = 0; i < exp.size(); ++i)
      {
        if (exp[i].getSourceFile() != SourceFile())
        {
          ++sf_sp_count;
        }
      }
      if (!exp.getSourceFiles().empty() || sf_sp_count > 0)
      {
        os << "\t\t<sourceFileList count=\"" << exp.getSourceFiles().size() + sf_sp_count << "\">\n";

        //write source file of run
        for (Size i = 0; i < exp.getSourceFiles().size(); ++i)
        {
          writeSourceFile_(os,"sf_ru_" + StringUtils::toStr(i), exp.getSourceFiles()[i], validator);
        }

        // write source files of spectra
        if (sf_sp_count > 0)
        {
          const SourceFile sf_default;
          for (Size i = 0; i < exp.size(); ++i)
          {
            if (exp[i].getSourceFile() != sf_default)
            {
              writeSourceFile_(os,std::string("sf_sp_") + i, exp[i].getSourceFile(), validator);
            }
          }
        }

        os << "\t\t</sourceFileList>\n";
      }

      //--------------------------------------------------------------------------------------------
      // contacts
      //--------------------------------------------------------------------------------------------
      for (Size i = 0; i < exp.getContacts().size(); ++i)
      {
        const ContactPerson& cp = exp.getContacts()[i];
        os << "\t\t<contact>\n";
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000586\" name=\"contact name\" value=\"" << writeXMLAttribute_(cp.getLastName()) << ", " << writeXMLAttribute_(cp.getFirstName()) << "\" />\n";
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000590\" name=\"contact affiliation\" value=\"" << writeXMLAttribute_(cp.getInstitution()) << "\" />\n";

        if (!cp.getAddress().empty())
        {
          os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000587\" name=\"contact address\" value=\"" << writeXMLAttribute_(cp.getAddress()) << "\" />\n";
        }
        if (!cp.getURL().empty())
        {
          os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000588\" name=\"contact URL\" value=\"" << writeXMLAttribute_(cp.getURL()) << "\" />\n";
        }
        if (!cp.getEmail().empty())
        {
          os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000589\" name=\"contact email\" value=\"" << writeXMLAttribute_(cp.getEmail()) << "\" />\n";
        }
        if (!cp.getContactInfo().empty())
        {
          os << "\t\t\t<userParam name=\"contact_info\" type=\"xsd:string\" value=\"" << writeXMLAttribute_(cp.getContactInfo()) << "\" />\n";
        }
        writeUserParam_(os, cp, 3, "/mzML/fileDescription/contact/cvParam/@accession", validator);
        os << "\t\t</contact>\n";
      }
      os << "\t</fileDescription>\n";

      //--------------------------------------------------------------------------------------------
      // sample
      //--------------------------------------------------------------------------------------------
      const Sample& sa = exp.getSample();
      os << "\t<sampleList count=\"1\">\n";
      os << "\t\t<sample id=\"sa_0\" name=\"" << writeXMLAttribute_(sa.getName()) << "\">\n";
      if (!sa.getNumber().empty())
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000001\" name=\"sample number\" value=\"" << writeXMLAttribute_(sa.getNumber()) << "\" />\n";
      }
      os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000004\" name=\"sample mass\" value=\"" << sa.getMass() << "\" unitAccession=\"UO:0000021\" unitName=\"gram\" unitCvRef=\"UO\" />\n";
      os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000005\" name=\"sample volume\" value=\"" << sa.getVolume() << "\" unitAccession=\"UO:0000098\" unitName=\"milliliter\" unitCvRef=\"UO\" />\n";
      os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000006\" name=\"sample concentration\" value=\"" << sa.getConcentration() << "\" unitAccession=\"UO:0000175\" unitName=\"gram per liter\" unitCvRef=\"UO\" />\n";
      if (sa.getState() == Sample::SampleState::EMULSION)
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000047\" name=\"emulsion\" />\n";
      }
      else if (sa.getState() == Sample::SampleState::GAS)
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000048\" name=\"gas\" />\n";
      }
      else if (sa.getState() == Sample::SampleState::LIQUID)
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000049\" name=\"liquid\" />\n";
      }
      else if (sa.getState() == Sample::SampleState::SOLID)
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000050\" name=\"solid\" />\n";
      }
      else if (sa.getState() == Sample::SampleState::SOLUTION)
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000051\" name=\"solution\" />\n";
      }
      else if (sa.getState() == Sample::SampleState::SUSPENSION)
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000052\" name=\"suspension\" />\n";
      }
      if (!sa.getComment().empty())
      {
        os << "\t\t\t<userParam name=\"comment\" type=\"xsd:string\" value=\"" << writeXMLAttribute_(sa.getComment()) << "\" />\n";
      }
      writeUserParam_(os, sa, 3, "/mzML/sampleList/sample/cvParam/@accession", validator);
      os << "\t\t</sample>\n";
      os << "\t</sampleList>\n";

      //--------------------------------------------------------------------------------------------
      // Software
      //--------------------------------------------------------------------------------------------

      // instrument software and fallback software is always written (see below)
      Size num_software(2);

      // Create a list of all different data processings: check if the
      // DataProcessing of the current spectra/chromatogram is already present
      // and if not, append it to the dps vector
      for (Size s = 0; s < exp.size(); ++s)
      {
        bool already_present = false;
        for (Size j = 0; j < dps.size(); j++)
        {
          already_present = OpenMS::Helpers::cmpPtrContainer(
              exp[s].getDataProcessing(), dps[j]);
          if (already_present) break;
        }
        if (!already_present)
        {
          dps.push_back(exp[s].getDataProcessing());
          num_software += exp[s].getDataProcessing().size();
        }
      }
      for (Size s = 0; s < exp.getChromatograms().size(); ++s)
      {
        bool already_present = false;
        for (Size j = 0; j < dps.size(); j++)
        {
          already_present = OpenMS::Helpers::cmpPtrContainer(
              exp.getChromatograms()[s].getDataProcessing(), dps[j]);
          if (already_present) break;
        }
        if (!already_present)
        {
          dps.push_back(exp.getChromatograms()[s].getDataProcessing());
          num_software += exp.getChromatograms()[s].getDataProcessing().size();
        }
      }

      // count binary data array software
      Size num_bi_software(0);

      for (Size s = 0; s < exp.size(); ++s)
      {
        for (Size m = 0; m < exp[s].getFloatDataArrays().size(); ++m)
        {
          for (Size i = 0; i < exp[s].getFloatDataArrays()[m].getDataProcessing().size(); ++i)
          {
            ++num_bi_software;
          }
        }
      }

      os << "\t<softwareList count=\"" << num_software + num_bi_software + exp.getInstrumentConfigurations().size() << "\">\n";

      // write instrument software
      writeSoftware_(os, "so_in_0", exp.getInstrument().getSoftware(), validator);
      Size configuration_software_index = 0;
      for (const auto& [id, instrument] : exp.getInstrumentConfigurations())
      {
        writeSoftware_(os, "so_configuration_" + std::to_string(configuration_software_index++), instrument.getSoftware(), validator);
      }

      // write fallback software
      writeSoftware_(os, "so_default", Software(), validator);

      // write the software of the dps
      for (Size s1 = 0; s1 != dps.size(); ++s1)
      {
        for (Size s2 = 0; s2 != dps[s1].size(); ++s2)
        {
          writeSoftware_(os,std::string("so_dp_sp_") + s1 + "_pm_" + s2, dps[s1][s2]->getSoftware(), validator);
        }
      }

      //write data processing (for each binary data array)
      for (Size s = 0; s < exp.size(); ++s)
      {
        for (Size m = 0; m < exp[s].getFloatDataArrays().size(); ++m)
        {
          for (Size i = 0; i < exp[s].getFloatDataArrays()[m].getDataProcessing().size(); ++i)
          {
            writeSoftware_(os,std::string("so_dp_sp_") + s + "_bi_" + m + "_pm_" + i,
                exp[s].getFloatDataArrays()[m].getDataProcessing()[i]->getSoftware(), validator);
          }
        }
      }
      os << "\t</softwareList>\n";

      //--------------------------------------------------------------------------------------------
      // instrument configuration (enclosing ion source, mass analyzer and detector)
      //--------------------------------------------------------------------------------------------
      Size additional_instruments = exp.getInstrumentConfigurations().size();
      os << "\t<instrumentConfigurationList count=\"" << (1 + additional_instruments) << "\">\n";
      std::string default_configuration_id = "ic_0";
      while (exp.getInstrumentConfigurations().count(default_configuration_id)) default_configuration_id += "_";
      writeInstrument_(os, default_configuration_id, exp.getInstrument(), "so_in_0", validator);
      Size configuration_index = 0;
      for (const auto& [id, instrument] : exp.getInstrumentConfigurations())
      {
        writeInstrument_(os, id, instrument, "so_configuration_" + std::to_string(configuration_index++), validator);
      }
      os << "\t</instrumentConfigurationList>\n";

      //--------------------------------------------------------------------------------------------
      // data processing
      //--------------------------------------------------------------------------------------------

      // count number of float data array dps
      Size num_bi_dps(0);
      for (Size s = 0; s < exp.size(); ++s)
      {
        for (Size m = 0; m < exp[s].getFloatDataArrays().size(); ++m)
        {
          ++num_bi_dps;
        }
      }

      os << "\t<dataProcessingList count=\"" << (std::max)((Size)1, dps.size() + num_bi_dps) << "\">\n";

      // default (if experiment is empty and no actual data processing is here)
      if (dps.size() + num_bi_dps == 0)
      {
        std::vector< ConstDataProcessingPtr > dummy;
        writeDataProcessing_(os, "dp_sp_0", dummy, validator);
      }

      for (Size s = 0; s < dps.size(); ++s)
      {
        writeDataProcessing_(os,std::string("dp_sp_") + s, dps[s], validator);
      }

      //for each binary data array
      for (Size s = 0; s < exp.size(); ++s)
      {
        for (Size m = 0; m < exp[s].getFloatDataArrays().size(); ++m)
        {
          // if a DataArray has dataProcessing information, write it, otherwise we assume it has the
          // same processing as the rest of the spectra and use the implicit referencing of mzML
          // to the first entry (which is a dummy if none exists; see above)
          if (!exp[s].getFloatDataArrays()[m].getDataProcessing().empty())
          {
            writeDataProcessing_(os,std::string("dp_sp_") + s + "_bi_" + m,
              exp[s].getFloatDataArrays()[m].getDataProcessing(), validator);
          }
        }
      }

      os << "\t</dataProcessingList>\n";
      //--------------------------------------------------------------------------------------------
      // acquisitionSettings
      //--------------------------------------------------------------------------------------------

      //--------------------------------------------------------------------------------------------
      // run
      //--------------------------------------------------------------------------------------------
      os << "\t<run id=\"ru_0\" defaultInstrumentConfigurationRef=\"" << default_configuration_id << "\" sampleRef=\"sa_0\"";
      if (exp.getDateTime().isValid())
      {
        std::string ts = exp.getDateTime().get();
        StringUtils::substitute(ts, ' ', 'T');
        const std::string original = exp.getMetaValue("mzml_start_time_stamp", "").toString();
        if (original.substr(0, 19) == ts) ts = original;
        os << " startTimeStamp=\"" << writeXMLAttribute_(ts) << "\"";
      }
      if (!exp.getSourceFiles().empty())
      {
        os << " defaultSourceFileRef=\"sf_ru_0\"";
      }
      os << ">\n";

      //run attributes
      if (!exp.getFractionIdentifier().empty())
      {
        os << "\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000858\" name=\"fraction identifier\" value=\"" << writeXMLAttribute_(exp.getFractionIdentifier()) << "\" />\n";
      }

      writeUserParam_(os, exp, 2, "/mzML/run/cvParam/@accession", validator, {"mzml_start_time_stamp"});

    }

    void MzMLHandler::writeSpectrum_(std::ostream& os,
                                     const SpectrumType& spec,
                                     Size s,
                                     const Internal::MzMLValidator& validator,
                                     bool renew_native_ids,
                                     std::vector<std::vector< ConstDataProcessingPtr > >& dps)
    {
      //native id
      std::string native_id = spec.getNativeID();
      if (renew_native_ids)
      {
        native_id =std::string("spectrum=") + s;
      }

      Int64 offset = os.tellp();
      spectra_offsets_.emplace_back(native_id, offset + 3);

      // IMPORTANT make sure the offset (above) corresponds to the start of the <spectrum tag
      os << "\t\t\t<spectrum id=\"" << writeXMLAttribute_(native_id) << "\" index=\"" << s << "\" defaultArrayLength=\"" << spec.size() << "\"";
      if (spec.getSourceFile() != SourceFile())
      {
        os << " sourceFileRef=\"sf_sp_" << s << "\"";
      }
      //the data processing info of the first spectrum is the default
      //if (s==0 || spec.getDataProcessing()!=exp[0].getDataProcessing())
      if (s == 0 || spec.getDataProcessing() != dps[0])
      {
        Size dp_ref_num = s;
        if (s != 0)
        {
          for (Size i = 0; i < dps.size(); ++i)
          {
            if (spec.getDataProcessing() == dps[i])
            {
              dp_ref_num = i;
              break;
            }
          }
        }
        os << " dataProcessingRef=\"dp_sp_" << dp_ref_num << "\"";
      }
      // the MALDI spot, which the reader stores as the MetaValue maldi_spot_id (left out of the userParams below)
      if (spec.metaValueExists("maldi_spot_id"))
      {
        os << " spotID=\"" << writeXMLAttribute_(spec.getMetaValue("maldi_spot_id").toString()) << "\"";
      }
      os << ">\n";

      //spectrum representation
      if (spec.getType() == SpectrumSettings::SpectrumType::CENTROID)
      {
        os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000127\" name=\"centroid spectrum\" />\n";
      }
      else if (spec.getType() == SpectrumSettings::SpectrumType::PROFILE)
      {
        os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000128\" name=\"profile spectrum\" />\n";
      }
      else
      {
        os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000525\" name=\"spectrum representation\" />\n";
      }

      //ion mobility frame representation
      if (spec.getIMPeakType() == IMPeakType::IM_CENTROIDED)
      {
        os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1003441\" name=\"ion mobility centroid frame\" />\n";
      }

      //spectrum attributes
      if (spec.getMSLevel() != 0)
      {
        os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000511\" name=\"ms level\" value=\"" << spec.getMSLevel() << "\" />\n";
      }

      //spectrum type
      if (spec.getInstrumentSettings().getScanMode() == InstrumentSettings::ScanMode::MASSSPECTRUM)
      {
        os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000294\" name=\"mass spectrum\" />\n";
      }
      else if (spec.getInstrumentSettings().getScanMode() == InstrumentSettings::ScanMode::MS1SPECTRUM)
      {
        os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000579\" name=\"MS1 spectrum\" />\n";
      }
      else if (spec.getInstrumentSettings().getScanMode() == InstrumentSettings::ScanMode::MSNSPECTRUM)
      {
        os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000580\" name=\"MSn spectrum\" />\n";
      }
      else if (spec.getInstrumentSettings().getScanMode() == InstrumentSettings::ScanMode::SIM)
      {
        os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000582\" name=\"SIM spectrum\" />\n";
      }
      else if (spec.getInstrumentSettings().getScanMode() == InstrumentSettings::ScanMode::SRM)
      {
        os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000583\" name=\"SRM spectrum\" />\n";
      }
      else if (spec.getInstrumentSettings().getScanMode() == InstrumentSettings::ScanMode::CRM)
      {
        os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000581\" name=\"CRM spectrum\" />\n";
      }
      else if (spec.getInstrumentSettings().getScanMode() == InstrumentSettings::ScanMode::PRECURSOR)
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000341\" name=\"precursor ion spectrum\" />\n";
      }
      else if (spec.getInstrumentSettings().getScanMode() == InstrumentSettings::ScanMode::CNG)
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000325\" name=\"constant neutral gain spectrum\" />\n";
      }
      else if (spec.getInstrumentSettings().getScanMode() == InstrumentSettings::ScanMode::CNL)
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000326\" name=\"constant neutral loss spectrum\" />\n";
      }
      else if (spec.getInstrumentSettings().getScanMode() == InstrumentSettings::ScanMode::EMR)
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000804\" name=\"electromagnetic radiation spectrum\" />\n";
      }
      else if (spec.getInstrumentSettings().getScanMode() == InstrumentSettings::ScanMode::EMISSION)
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000805\" name=\"emission spectrum\" />\n";
      }
      else if (spec.getInstrumentSettings().getScanMode() == InstrumentSettings::ScanMode::ABSORPTION)
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000806\" name=\"absorption spectrum\" />\n";
      }
      else if (spec.getInstrumentSettings().getScanMode() == InstrumentSettings::ScanMode::EMC)
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000789\" name=\"enhanced multiply charged spectrum\" />\n";
      }
      else if (spec.getInstrumentSettings().getScanMode() == InstrumentSettings::ScanMode::TDF)
      {
        os << "\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000790\" name=\"time-delayed fragmentation spectrum\" />\n";
      }
      else   //FORCED
      {
        os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000294\" name=\"mass spectrum\" />\n";
      }

      //scan polarity
      if (spec.getInstrumentSettings().getPolarity() == IonSource::Polarity::NEGATIVE)
      {
        os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000129\" name=\"negative scan\" />\n";
      }
      else if (spec.getInstrumentSettings().getPolarity() == IonSource::Polarity::POSITIVE)
      {
        os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000130\" name=\"positive scan\" />\n";
      }

      // The reader keeps these scan attributes with the spectrum, as MSSpectrum has no member for them (listed in the
      // order in which the reader handles them). mzML allows them only in a scan, so they are left out here and written
      // in the first scan, as CV terms whatever the type of their value (e.g. the vocabulary declares a string for the
      // mass resolving power, which is usually a number): other readers would not find a userParam. A value of the scan
      // itself takes precedence. The terms are given by accession, as a name can belong to several terms (e.g. 'mass
      // resolving power' to MS:1000234 and MS:1000800).
      static const std::vector<std::pair<std::string, std::string>> scan_attributes = {
        {"dwell time", "MS:1000502"}, {"mass resolution", "MS:1000011"}, {"scan rate", "MS:1000015"},
        {"elution time (seconds)", "MS:1000826"}, // stored in seconds, without the unit
        {"filter string", "MS:1000512"}, {"analyzer scan offset", "MS:1000803"}, {"preset scan configuration", "MS:1000616"},
        {"mass resolving power", "MS:1000800"}, {"interchannel delay", "MS:1000880"}};
      static const std::set<std::string> spectrum_exclude = []
      {
        // maldi_spot_id is written as the spotID attribute above
        std::set<std::string> keys = {"mzml coordinate array", "mzml intensity array", "sampled noise m/z array",
                                      "sampled noise intensity array", "sampled noise baseline array", "maldi_spot_id"};
        for (const auto& attribute : scan_attributes) keys.insert(attribute.first);
        return keys;
      }();
      // Imaging spectra (imzML, Bruker imaging) keep RT at -1 and their acquisition time in the MetaValue
      // scan_start_time; that time is written as the scan start time MS:1000016 below instead of -1, and then not
      // again as a userParam. A spectrum with an RT keeps a userParam of that name.
      const double scan_start_time = ImzMLSpectrumRules::scanStartTime(spec);
      static const std::set<std::string> spectrum_exclude_with_time = []
      {
        std::set<std::string> keys = spectrum_exclude;
        keys.insert(MSImagingKeys::SCAN_START_TIME);
        return keys;
      }();
      const bool time_from_meta_value = !(spec.getRT() >= 0.0) && scan_start_time >= 0.0;
      static const std::set<std::string> scan_exclude = []
      {
        std::set<std::string> keys = {"instrument_configuration_ref"};
        for (const auto& attribute : scan_attributes) keys.insert(attribute.first);
        return keys;
      }();
      writeUserParam_(os, spec, 4, "/mzML/run/spectrumList/spectrum/cvParam/@accession", validator,
                      time_from_meta_value ? spectrum_exclude_with_time : spectrum_exclude);
      auto writeScanAttributes = [&](const MetaInfoInterface& scan_meta, bool first_scan)
      {
        for (const auto& [key, accession] : scan_attributes)
        {
          const MetaInfoInterface* source = scan_meta.metaValueExists(key) ? &scan_meta :
                                            (first_scan && spec.metaValueExists(key)) ? &spec : nullptr;
          if (source == nullptr) continue;
          DataValue value = source->getMetaValue(key);
          if (accession == "MS:1000826"sv && !value.hasUnit())
          {
            value.setUnit(10); // UO:0000010 second
            value.setUnitType(DataValue::UnitType::UNIT_ONTOLOGY);
          }
          os << "\t\t\t\t\t\t" << writeCV_(cv_.getTerm(accession), value);
        }
      };
      // ion mobility of the spectrum (FAIMS compensation voltage or drift time), written into the first <scan>
      auto writeSpectrumDriftTime = [&]()
      {
        if (spec.getDriftTimeUnit() == DriftTimeUnit::FAIMS_COMPENSATION_VOLTAGE)
        {
          os << "\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1001581\" name=\"FAIMS compensation voltage\" value=\"" << spec.getDriftTime()
             << "\" unitAccession=\"UO:0000218\" unitName=\"volt\" unitCvRef=\"UO\" />\n";
        }
        else if (spec.getDriftTime() != IMTypes::DRIFTTIME_NOT_SET)// if drift time was never set, don't report it
        {
          if (spec.getDriftTimeUnit() == DriftTimeUnit::MILLISECOND)
          {
            os << "\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1002476\" name=\"ion mobility drift time\" value=\"" << spec.getDriftTime()
               << "\" unitAccession=\"UO:0000028\" unitName=\"millisecond\" unitCvRef=\"UO\" />\n";
          }
          else if (spec.getDriftTimeUnit() == DriftTimeUnit::VSSC)
          {
            os << "\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1002815\" name=\"inverse reduced ion mobility\" value=\"" << spec.getDriftTime()
               << "\" unitAccession=\"MS:1002814\" unitName=\"volt-second per square centimeter\" unitCvRef=\"MS\" />\n";
          }
          else if (spec.getDriftTimeUnit() == DriftTimeUnit::CCS)
          {
            os << "\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1002954\" name=\"collisional cross sectional area\" value=\"" << spec.getDriftTime()
               << "\" unitAccession=\"UO:0000324\" unitName=\"square angstrom\" unitCvRef=\"UO\" />\n";
          }
          else
          {
            // assume milliseconds, but warn
            warning(STORE,std::string("Spectrum drift time unit not set, assume milliseconds"));
            os << "\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1002476\" name=\"ion mobility drift time\" value=\"" << spec.getDriftTime()
               << "\" unitAccession=\"UO:0000028\" unitName=\"millisecond\" unitCvRef=\"UO\" />\n";
          }
        }
      };
      //--------------------------------------------------------------------------------------------
      //scan list
      //--------------------------------------------------------------------------------------------
      os << "\t\t\t\t<scanList count=\"" << (std::max)((Size)1, spec.getAcquisitionInfo().size()) << "\">\n";
      ControlledVocabulary::CVTerm ai_term = getChildWithName_("MS:1000570", spec.getAcquisitionInfo().getMethodOfCombination());
      if (!ai_term.id.empty())
      {
        os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"" << ai_term.id << "\" name=\"" << ai_term.name << "\" />\n";
      }
      else
      {
        os << "\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000795\" name=\"no combination\" />\n";
      }
      writeUserParam_(os, spec.getAcquisitionInfo(), 5, "/mzML/run/spectrumList/spectrum/scanList/cvParam/@accession", validator);

      //--------------------------------------------------------------------------------------------
      //scan
      //--------------------------------------------------------------------------------------------
      for (Size j = 0; j < spec.getAcquisitionInfo().size(); ++j)
      {
        const Acquisition& ac = spec.getAcquisitionInfo()[j];
        os << "\t\t\t\t\t<scan "; // TODO
        if (!ac.getIdentifier().empty())
        {
          os << "externalSpectrumID=\"" << writeXMLAttribute_(ac.getIdentifier()) << "\"";
        }
        if (ac.metaValueExists("instrument_configuration_ref"))
        {
          os << " instrumentConfigurationRef=\"" << writeXMLAttribute_(ac.getMetaValue("instrument_configuration_ref").toString()) << "\"";
        }
        os << ">\n";
        if (j == 0)
        {
          os << "\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000016\" name=\"scan start time\" value=\"" << scan_start_time
             << "\" unitAccession=\"UO:0000010\" unitName=\"second\" unitCvRef=\"UO\" />\n";

          writeSpectrumDriftTime();
        }
        writeScanAttributes(ac, j == 0);
        writeUserParam_(os, ac, 6, "/mzML/run/spectrumList/spectrum/scanList/scan/cvParam/@accession", validator, scan_exclude);

        if (spec.getInstrumentSettings().getZoomScan())
        {
          os << "\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000497\" name=\"zoom scan\" />\n";
        }

        //scan windows
        if (j == 0 && !spec.getInstrumentSettings().getScanWindows().empty())
        {
          os << "\t\t\t\t\t\t<scanWindowList count=\"" << spec.getInstrumentSettings().getScanWindows().size() << "\">\n";
          for (Size k = 0; k < spec.getInstrumentSettings().getScanWindows().size(); ++k)
          {
            os << "\t\t\t\t\t\t\t<scanWindow>\n";
            const auto& unit = cv_.getTerm(spec.getInstrumentSettings().getScanWindows()[k].getMetaValue("unit_accession", "MS:1000040").toString());
            os << "\t\t\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000501\" name=\"scan window lower limit\" value=\"" << spec.getInstrumentSettings().getScanWindows()[k].begin
               << "\" unitAccession=\"" << unit.id << "\" unitName=\"" << unit.name << "\" unitCvRef=\"" << unit.id.substr(0, unit.id.find(':')) << "\" />\n";
            os << "\t\t\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000500\" name=\"scan window upper limit\" value=\"" << spec.getInstrumentSettings().getScanWindows()[k].end
               << "\" unitAccession=\"" << unit.id << "\" unitName=\"" << unit.name << "\" unitCvRef=\"" << unit.id.substr(0, unit.id.find(':')) << "\" />\n";
            writeUserParam_(os, spec.getInstrumentSettings().getScanWindows()[k], 8, "/mzML/run/spectrumList/spectrum/scanList/scan/scanWindowList/scanWindow/cvParam/@accession", validator, {"unit_accession"});
            os << "\t\t\t\t\t\t\t</scanWindow>\n";
          }
          os << "\t\t\t\t\t\t</scanWindowList>\n";
        }
        os << "\t\t\t\t\t</scan>\n";
      }
      //fallback if we have no acquisition information (a dummy scan is created for RT and so on)
      if (spec.getAcquisitionInfo().empty())
      {
        os << "\t\t\t\t\t<scan>\n";
        os << "\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000016\" name=\"scan start time\" value=\"" << scan_start_time << "\" unitAccession=\"UO:0000010\" unitName=\"second\" unitCvRef=\"UO\" />\n";
        writeSpectrumDriftTime();
        writeScanAttributes(Acquisition(), true);

        if (spec.getInstrumentSettings().getZoomScan())
        {
          os << "\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000497\" name=\"zoom scan\" />\n";
        }
        //scan windows
        if (!spec.getInstrumentSettings().getScanWindows().empty())
        {
          os << "\t\t\t\t\t\t<scanWindowList count=\"" << spec.getInstrumentSettings().getScanWindows().size() << "\">\n";
          for (Size j = 0; j < spec.getInstrumentSettings().getScanWindows().size(); ++j)
          {
            os << "\t\t\t\t\t\t\t<scanWindow>\n";
            const auto& unit = cv_.getTerm(spec.getInstrumentSettings().getScanWindows()[j].getMetaValue("unit_accession", "MS:1000040").toString());
            os << "\t\t\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000501\" name=\"scan window lower limit\" value=\"" << spec.getInstrumentSettings().getScanWindows()[j].begin
               << "\" unitAccession=\"" << unit.id << "\" unitName=\"" << unit.name << "\" unitCvRef=\"" << unit.id.substr(0, unit.id.find(':')) << "\" />\n";
            os << "\t\t\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000500\" name=\"scan window upper limit\" value=\"" << spec.getInstrumentSettings().getScanWindows()[j].end
               << "\" unitAccession=\"" << unit.id << "\" unitName=\"" << unit.name << "\" unitCvRef=\"" << unit.id.substr(0, unit.id.find(':')) << "\" />\n";
            writeUserParam_(os, spec.getInstrumentSettings().getScanWindows()[j], 8, "/mzML/run/spectrumList/spectrum/scanList/scan/scanWindowList/scanWindow/cvParam/@accession", validator, {"unit_accession"});
            os << "\t\t\t\t\t\t\t</scanWindow>\n";
          }
          os << "\t\t\t\t\t\t</scanWindowList>\n";
        }
        os << "\t\t\t\t\t</scan>\n";
      }
      os << "\t\t\t\t</scanList>\n";

      //--------------------------------------------------------------------------------------------
      //precursor list
      //--------------------------------------------------------------------------------------------
      if (!spec.getPrecursors().empty())
      {
        os << "\t\t\t\t<precursorList count=\"" << spec.getPrecursors().size() << "\">\n";
        for (Size p = 0; p != spec.getPrecursors().size(); ++p)
        {
          writePrecursor_(os, spec.getPrecursors()[p], validator);
        }
        os << "\t\t\t\t</precursorList>\n";
      }

      //--------------------------------------------------------------------------------------------
      //product list
      //--------------------------------------------------------------------------------------------
      if (!spec.getProducts().empty())
      {
        os << "\t\t\t\t<productList count=\"" << spec.getProducts().size() << "\">\n";
        for (Size p = 0; p < spec.getProducts().size(); ++p)
        {
          writeProduct_(os, spec.getProducts()[p], validator);
        }
        os << "\t\t\t\t</productList>\n";
      }

      //--------------------------------------------------------------------------------------------
      //binary data array list
      //--------------------------------------------------------------------------------------------
      const std::vector<std::string> noise_names = {"sampled noise m/z array", "sampled noise intensity array", "sampled noise baseline array"};
      Size noise_count = 0;
      for (const auto& name : noise_names) noise_count += spec.metaValueExists(name);
      if (spec.size() != 0 || noise_count != 0)
      {
        std::string encoded_string;
        os << "\t\t\t\t<binaryDataArrayList count=\"" << (2 + noise_count + spec.getFloatDataArrays().size() + spec.getStringDataArrays().size() + spec.getIntegerDataArrays().size()) << "\">\n";

        writeContainerData_<SpectrumType>(os, options_, spec, "mz");
        writeContainerData_<SpectrumType>(os, options_, spec, "intensity");
        for (const auto& name : noise_names)
        {
          if (!spec.metaValueExists(name)) continue;
          std::vector<double> values = spec.getMetaValue(name).toDoubleList();
          writeBinaryDataArray_(os, options_, values, false, name);
        }

        std::string compression_term = MzMLHandlerHelper::getCompressionTerm_(options_, options_.getNumpressConfigurationIntensity(), "\t\t\t\t\t\t", false);
        // string arrays are not byte-shuffled (only relevant for zstd compression)
        std::string compression_term_string = MzMLHandlerHelper::getCompressionTerm_(options_, options_.getNumpressConfigurationIntensity(), "\t\t\t\t\t\t", false, false);
        // write float data array
        for (Size m = 0; m < spec.getFloatDataArrays().size(); ++m)
        {
          const SpectrumType::FloatDataArray& array = spec.getFloatDataArrays()[m];
          writeBinaryFloatDataArray_(os, options_, array, s, m, true, validator);
        }
        // write integer data array
        for (Size m = 0; m < spec.getIntegerDataArrays().size(); ++m)
        {
          const SpectrumType::IntegerDataArray& array = spec.getIntegerDataArrays()[m];
          std::vector<Int64> data64_to_encode(array.size());
          for (Size p = 0; p < array.size(); ++p)
          {
            data64_to_encode[p] = array[p];
          }
          MzMLHandlerHelper::encodeNumericArray(data64_to_encode, options_, encoded_string);

          std::string data_processing_ref_string ;
          if (!array.getDataProcessing().empty())
          {
            data_processing_ref_string =std::string("dataProcessingRef=\"dp_sp_") + s + "_bi_" + m + "\"";
          }
          os << "\t\t\t\t\t<binaryDataArray arrayLength=\"" << array.size() << "\" encodedLength=\"" << encoded_string.size() << "\" " << data_processing_ref_string << ">\n";
          os << "\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000522\" name=\"64-bit integer\" />\n";
          os << "\t\t\t\t\t\t" << compression_term << "\n";
          ControlledVocabulary::CVTerm bi_term = getChildWithName_("MS:1000513", array.getName());
          if (!bi_term.id.empty())
          {
            os << "\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"" << bi_term.id << "\" name=\"" << bi_term.name << "\" />\n";
          }
          else
          {
            os << "\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000786\" name=\"non-standard data array\" value=\"" << writeXMLAttribute_(array.getName()) << "\" />\n";
          }
          writeUserParam_(os, array, 6, "/mzML/run/spectrumList/spectrum/binaryDataArrayList/binaryDataArray/cvParam/@accession", validator);
          os << "\t\t\t\t\t\t<binary>" << encoded_string << "</binary>\n";
          os << "\t\t\t\t\t</binaryDataArray>\n";
        }
        // write string data arrays
        for (Size m = 0; m < spec.getStringDataArrays().size(); ++m)
        {
          const SpectrumType::StringDataArray& array = spec.getStringDataArrays()[m];
          std::vector<std::string> data_to_encode;
          data_to_encode.resize(array.size());
          for (Size p = 0; p < array.size(); ++p)
            data_to_encode[p] = array[p];
          MzMLHandlerHelper::encodeStringArray(data_to_encode, options_, encoded_string);
          std::string data_processing_ref_string ;
          if (!array.getDataProcessing().empty())
          {
            data_processing_ref_string =std::string("dataProcessingRef=\"dp_sp_") + s + "_bi_" + m + "\"";
          }
          os << "\t\t\t\t\t<binaryDataArray arrayLength=\"" << array.size() << "\" encodedLength=\"" << encoded_string.size() << "\" " << data_processing_ref_string << ">\n";
          os << "\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1001479\" name=\"null-terminated ASCII string\" />\n";
          os << "\t\t\t\t\t\t" << compression_term_string << "\n";
          os << "\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000786\" name=\"non-standard data array\" value=\"" << writeXMLAttribute_(array.getName()) << "\" />\n";
          writeUserParam_(os, array, 6, "/mzML/run/spectrumList/spectrum/binaryDataArrayList/binaryDataArray/cvParam/@accession", validator);
          os << "\t\t\t\t\t\t<binary>" << encoded_string << "</binary>\n";
          os << "\t\t\t\t\t</binaryDataArray>\n";
        }
        os << "\t\t\t\t</binaryDataArrayList>\n";
      }

      os << "\t\t\t</spectrum>\n";
    }

    template <typename ContainerT>
    void MzMLHandler::writeContainerData_(std::ostream& os, const PeakFileOptions& pf_options_, const ContainerT& container, const std::string& array_type)
    {
      // Intensity is the same for chromatograms and spectra, the second
      // dimension is either "time" or "mz" (both of these are controlled by
      // getMz32Bit)
      const std::string stored_type = container.getMetaValue(array_type == "intensity" ? "mzml intensity array" : "mzml coordinate array", array_type).toString();
      bool is32Bit = array_type == "intensity" ? pf_options_.getIntensity32Bit() : pf_options_.getMz32Bit();
      if (!is32Bit || pf_options_.getNumpressConfigurationMassTime().np_compression != MSNumpressCoder::NONE)
      {
        std::vector<double> data_to_encode(container.size());
        if (array_type == "intensity")
        {
          for (Size p = 0; p < container.size(); ++p)
          {
            data_to_encode[p] = container[p].getIntensity();
          }
        }
        else
        {
          for (Size p = 0; p < container.size(); ++p)
          {
            data_to_encode[p] = container[p].getPos();
          }
        }
        writeBinaryDataArray_(os, pf_options_, data_to_encode, false, stored_type);
      }
      else
      {
        std::vector<float> data_to_encode(container.size());

        if (array_type == "intensity")
        {
          for (Size p = 0; p < container.size(); ++p)
          {
            data_to_encode[p] = container[p].getIntensity();
          }
        }
        else
        {
          for (Size p = 0; p < container.size(); ++p)
          {
            data_to_encode[p] = container[p].getPos();
          }
        }
        writeBinaryDataArray_(os, pf_options_, data_to_encode, true, stored_type);
      }

    }

    template <typename DataType>
    void MzMLHandler::writeBinaryDataArray_(std::ostream& os,
                                            const PeakFileOptions& pf_options_,
                                            std::vector<DataType>& data_to_encode,
                                            bool is32bit,
                                            std::string array_type)
    {
      std::string encoded_string;
      bool no_numpress = true;

      const bool coordinate = array_type == "mz" || array_type == "time" || array_type == "wavelength" || array_type == "sampled noise m/z array";
      const bool noise = array_type.rfind("sampled noise ", 0) == 0;
      // Compute the array-type CV term. The three default arrays keep their historical,
      // byte-identical terms; the additional array types are looked up in the CV.
      std::string cv_term_type;
      if (array_type == "mz")
      {
        cv_term_type = "\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000514\" name=\"m/z array\" unitAccession=\"MS:1000040\" unitName=\"m/z\" unitCvRef=\"MS\" />\n";
      }
      else if (array_type == "time")
      {
        cv_term_type = "\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000595\" name=\"time array\" unitAccession=\"UO:0000010\" unitName=\"second\" unitCvRef=\"MS\" />\n";
      }
      else if (array_type == "intensity")
      {
        cv_term_type = "\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000515\" name=\"intensity array\" unitAccession=\"MS:1000131\" unitName=\"number of detector counts\" unitCvRef=\"MS\"/>\n";
      }
      else
      {
        const std::map<std::string, std::pair<std::string, std::string>> terms = {
          {"wavelength", {"MS:1000617", "UO:0000018"}},
          {"absorption", {"MS:1000515", "UO:0000269"}}, {"pressure", {"MS:1000821", "UO:0000109"}},
          {"flow", {"MS:1000820", "UO:0000270"}}, {"nonstandard", {"MS:1000786", "UO:0000000"}},
          {"sampled noise m/z array", {"MS:1002743", "MS:1000040"}},
          {"sampled noise intensity array", {"MS:1002744", "MS:1000131"}},
          {"sampled noise baseline array", {"MS:1002745", ""}}};
        const auto term = terms.find(array_type);
        if (term == terms.end()) throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Unknown array type", array_type);
        const auto& cv_term = cv_.getTerm(term->second.first);
        cv_term_type = "\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"" + cv_term.id + "\" name=\"" + cv_term.name + "\"";
        if (!term->second.second.empty())
        {
          const auto& unit = cv_.getTerm(term->second.second);
          cv_term_type += " unitAccession=\"" + unit.id + "\" unitName=\"" + unit.name + "\" unitCvRef=\"" + unit.id.substr(0, unit.id.find(':')) + "\"";
        }
        if (array_type == "nonstandard") cv_term_type += " value=\"detector signal\"";
        cv_term_type += " />\n";
      }
      // The independently sampled noise grids can be shorter or longer than the spectrum, so they
      // carry their own arrayLength. The default arrays must not override defaultArrayLength.
      const std::string array_length = noise ? " arrayLength=\"" + std::to_string(data_to_encode.size()) + "\"" : "";
      MSNumpressCoder::NumpressConfig np_config = coordinate ? pf_options_.getNumpressConfigurationMassTime() : pf_options_.getNumpressConfigurationIntensity();
      if (noise) np_config.np_compression = MSNumpressCoder::NONE;
      std::string compression_term = MzMLHandlerHelper::getCompressionTerm_(pf_options_, np_config, "\t\t\t\t\t\t", true);
      std::string compression_term_no_np = MzMLHandlerHelper::getCompressionTerm_(pf_options_, np_config, "\t\t\t\t\t\t", false);

      // Try numpress encoding (if it is enabled) and fall back to regular encoding if it fails
      if (np_config.np_compression != MSNumpressCoder::NONE)
      {
        MzMLHandlerHelper::encodeNumpressArray(data_to_encode, pf_options_, np_config, encoded_string);
        if (!encoded_string.empty())
        {
          // numpress succeeded
          no_numpress = false;
          os << "\t\t\t\t\t<binaryDataArray" << array_length << " encodedLength=\"" << encoded_string.size() << "\">\n";
          os << cv_term_type;
          os << "\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000523\" name=\"64-bit float\" />\n";
        }
      }

      // Regular DataArray without numpress (either 32 or 64 bit encoded)
      if (is32bit && no_numpress)
      {
        compression_term = compression_term_no_np; // select the no-numpress term
        MzMLHandlerHelper::encodeNumericArray(data_to_encode, pf_options_, encoded_string);
        os << "\t\t\t\t\t<binaryDataArray" << array_length << " encodedLength=\"" << encoded_string.size() << "\">\n";
        os << cv_term_type;
        os << "\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000521\" name=\"32-bit float\" />\n";
      }
      else if (!is32bit && no_numpress)
      {
        compression_term = compression_term_no_np; // select the no-numpress term
        MzMLHandlerHelper::encodeNumericArray(data_to_encode, pf_options_, encoded_string);
        os << "\t\t\t\t\t<binaryDataArray" << array_length << " encodedLength=\"" << encoded_string.size() << "\">\n";
        os << cv_term_type;
        os << "\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000523\" name=\"64-bit float\" />\n";
      }

      os << compression_term << "\n";
      os << "\t\t\t\t\t\t<binary>" << encoded_string << "</binary>\n";
      os << "\t\t\t\t\t</binaryDataArray>\n";
    }

    void MzMLHandler::writeBinaryFloatDataArray_(std::ostream& os,
                                                 const PeakFileOptions& pf_options_,
                                                 const OpenMS::DataArrays::FloatDataArray& array,
                                                 const Size spec_chrom_idx,
                                                 const Size array_idx,
                                                 bool isSpectrum,
                                                 const Internal::MzMLValidator& validator)
    {
      std::string encoded_string;
      bool no_numpress = true;
      std::vector<float> data_to_encode = array;
      MetaInfoDescription array_metadata = array;
      // bool is32bit = true;

      // Compute the array-type and the compression CV term
      std::string cv_term_type;
      std::string compression_term;
      std::string compression_term_no_np;
      MSNumpressCoder::NumpressConfig np_config;
      // if (array_type == "float_data")
      {
        // Try and identify whether we have a CV term for this particular array (otherwise write the array name itself)
        ControlledVocabulary::CVTerm bi_term = getChildWithName_("MS:1000513", array.getName()); // name: binary data array

        std::string unit_cv_term ;
        if (array_metadata.metaValueExists("unit_accession"))
        {
          ControlledVocabulary::CVTerm unit = cv_.getTerm(array_metadata.getMetaValue("unit_accession"));
          unit_cv_term = " unitAccession=\"" + unit.id + "\" unitName=\"" + unit.name + "\" unitCvRef=\"" + StringUtils::prefix(unit.id, 2) + "\"";
          array_metadata.removeMetaValue("unit_accession"); // prevent this from being written as userParam
        }

        if (!bi_term.id.empty())
        {
          cv_term_type = "\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"" + bi_term.id + "\" name=\"" + bi_term.name + "\"" + unit_cv_term + " />\n";
        }
        else
        {
          cv_term_type = "\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000786\" name=\"non-standard data array\" value=\"" +
            writeXMLAttribute_(array.getName()) + "\"" + unit_cv_term + " />\n";
        }

        compression_term = MzMLHandlerHelper::getCompressionTerm_(pf_options_, pf_options_.getNumpressConfigurationFloatDataArray(), "\t\t\t\t\t\t", true);
        compression_term_no_np = MzMLHandlerHelper::getCompressionTerm_(pf_options_, pf_options_.getNumpressConfigurationFloatDataArray(), "\t\t\t\t\t\t", false);
        np_config = pf_options_.getNumpressConfigurationFloatDataArray();
      }

      std::string data_processing_ref_string ;
      if (!array.getDataProcessing().empty())
      {
        data_processing_ref_string =std::string("dataProcessingRef=\"dp_sp_") + spec_chrom_idx + "_bi_" + array_idx + "\"";
      }

      // Try numpress encoding (if it is enabled) and fall back to regular encoding if it fails
      if (np_config.np_compression != MSNumpressCoder::NONE)
      {
        MzMLHandlerHelper::encodeNumpressArray(data_to_encode, pf_options_, np_config, encoded_string);
        if (!encoded_string.empty())
        {
          // numpress succeeded
          no_numpress = false;
          os << "\t\t\t\t\t<binaryDataArray arrayLength=\"" << array.size() << "\" encodedLength=\"" << encoded_string.size() << "\" " << data_processing_ref_string << ">\n";
          os << cv_term_type;
          os << "\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000523\" name=\"64-bit float\" />\n";
        }
      }

      // Regular DataArray without numpress (here: only 32 bit encoded)
      if (no_numpress)
      {
        compression_term = compression_term_no_np; // select the no-numpress term
        MzMLHandlerHelper::encodeNumericArray(data_to_encode, pf_options_, encoded_string);
        os << "\t\t\t\t\t<binaryDataArray arrayLength=\"" << array.size() << "\" encodedLength=\"" << encoded_string.size() << "\" " << data_processing_ref_string << ">\n";
        os << cv_term_type;
        os << "\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000521\" name=\"32-bit float\" />\n";
      }

      os << compression_term << "\n";
      if (isSpectrum)
      {
        writeUserParam_(os, array_metadata, 6, "/mzML/run/spectrumList/spectrum/binaryDataArrayList/binaryDataArray/cvParam/@accession", validator);
      }
      else
      {
        writeUserParam_(os, array_metadata, 6, "/mzML/run/chromatogramList/chromatogram/binaryDataArrayList/binaryDataArray/cvParam/@accession", validator);
      }
      os << "\t\t\t\t\t\t<binary>" << encoded_string << "</binary>\n";
      os << "\t\t\t\t\t</binaryDataArray>\n";
    }

    // We only ever need 2 instances for the following functions: one for Spectra / Chromatograms and one for floats / doubles
    template void MzMLHandler::writeContainerData_<SpectrumType>(std::ostream& os,
                                                                 const PeakFileOptions& pf_options_,
                                                                 const SpectrumType& container,
                                                                 const std::string& array_type);

    template void MzMLHandler::writeContainerData_<ChromatogramType>(std::ostream& os,
                                                                     const PeakFileOptions& pf_options_,
                                                                     const ChromatogramType& container,
                                                                     const std::string& array_type);

    template void MzMLHandler::writeBinaryDataArray_<float>(std::ostream& os,
                                                            const PeakFileOptions& pf_options_,
                                                            std::vector<float>& data_to_encode,
                                                            bool is32bit,
                                                            std::string array_type);

    template void MzMLHandler::writeBinaryDataArray_<double>(std::ostream& os,
                                                             const PeakFileOptions& pf_options_,
                                                             std::vector<double>& data_to_encode,
                                                             bool is32bit,
                                                             std::string array_type);

    void MzMLHandler::writeChromatogram_(std::ostream& os,
                                         const ChromatogramType& chromatogram,
                                         Size c,
                                         const Internal::MzMLValidator& validator)
    {
      Int64 offset = os.tellp();
      chromatograms_offsets_.emplace_back(chromatogram.getNativeID(), offset + 3);

      // TODO native id with chromatogram=?? prefix?
      // IMPORTANT make sure the offset (above) corresponds to the start of the <chromatogram tag
      os << "\t\t\t<chromatogram id=\"" << writeXMLAttribute_(chromatogram.getNativeID()) << "\" index=\"" << c << "\" defaultArrayLength=\"" << chromatogram.size() << "\">" << "\n";

      // write cvParams (chromatogram type)
      if (chromatogram.metaValueExists("chromatogram type accession"))
      {
        os << "\t\t\t\t" << cv_.getTerm(chromatogram.getMetaValue("chromatogram type accession").toString()).toXMLString("MS") << "\n";
      }
      else if (chromatogram.getChromatogramType() == ChromatogramSettings::ChromatogramType::MASS_CHROMATOGRAM)
      {
        os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000810\" name=\"ion current chromatogram\" />\n";
      }
      else if (chromatogram.getChromatogramType() == ChromatogramSettings::ChromatogramType::TOTAL_ION_CURRENT_CHROMATOGRAM)
      {
        os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000235\" name=\"total ion current chromatogram\" />\n";
      }
      else if (chromatogram.getChromatogramType() == ChromatogramSettings::ChromatogramType::SELECTED_ION_CURRENT_CHROMATOGRAM)
      {
        os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000627\" name=\"selected ion current chromatogram\" />\n";
      }
      else if (chromatogram.getChromatogramType() == ChromatogramSettings::ChromatogramType::BASEPEAK_CHROMATOGRAM)
      {
        os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000628\" name=\"basepeak chromatogram\" />\n";
      }
      else if (chromatogram.getChromatogramType() == ChromatogramSettings::ChromatogramType::SELECTED_ION_MONITORING_CHROMATOGRAM)
      {
        os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1001472\" name=\"selected ion monitoring chromatogram\" />\n";
      }
      else if (chromatogram.getChromatogramType() == ChromatogramSettings::ChromatogramType::SELECTED_REACTION_MONITORING_CHROMATOGRAM)
      {
        os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1001473\" name=\"selected reaction monitoring chromatogram\" />\n";
      }
      else if (chromatogram.getChromatogramType() == ChromatogramSettings::ChromatogramType::ELECTROMAGNETIC_RADIATION_CHROMATOGRAM)
      {
        os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000811\" name=\"electromagnetic radiation chromatogram\" />\n";
      }
      else if (chromatogram.getChromatogramType() == ChromatogramSettings::ChromatogramType::ABSORPTION_CHROMATOGRAM)
      {
        os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000812\" name=\"absorption chromatogram\" />\n";
      }
      else if (chromatogram.getChromatogramType() == ChromatogramSettings::ChromatogramType::EMISSION_CHROMATOGRAM)
      {
        os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000813\" name=\"emission chromatogram\" />\n";
      }
      else
      {
        // TODO
      }
      if (!chromatogram.getName().empty())
      {
        os << "\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000809\" name=\"chromatogram title\" value=\"" << writeXMLAttribute_(chromatogram.getName()) << "\" />\n";
      }
      writeUserParam_(os, chromatogram, 4, "/mzML/run/chromatogramList/chromatogram/cvParam/@accession", validator,
                      {"mzml intensity array", "mzml coordinate array", "chromatogram type accession"});
      // precursor and product are optional: a chromatogram without them (e.g. a TIC, or the product of an MS1
      // chromatogram) would otherwise get an empty precursor and a product isolation window at m/z 0
      if (chromatogram.getPrecursor() != Precursor())
      {
        writePrecursor_(os, chromatogram.getPrecursor(), validator);
      }
      if (chromatogram.getProduct() != Product())
      {
        writeProduct_(os, chromatogram.getProduct(), validator);
      }

      //--------------------------------------------------------------------------------------------
      //binary data array list
      //--------------------------------------------------------------------------------------------
      std::string compression_term;
      std::string encoded_string;
      os << "\t\t\t\t<binaryDataArrayList count=\"" << (2 + chromatogram.getFloatDataArrays().size() + chromatogram.getStringDataArrays().size() + chromatogram.getIntegerDataArrays().size()) << "\">\n";

      writeContainerData_<ChromatogramType>(os, options_, chromatogram, "time");
      writeContainerData_<ChromatogramType>(os, options_, chromatogram, "intensity");

      compression_term = MzMLHandlerHelper::getCompressionTerm_(options_, options_.getNumpressConfigurationIntensity(), "\t\t\t\t\t\t", false);
      // string arrays are not byte-shuffled (only relevant for zstd compression)
      std::string compression_term_string = MzMLHandlerHelper::getCompressionTerm_(options_, options_.getNumpressConfigurationIntensity(), "\t\t\t\t\t\t", false, false);
      // write float data array
      for (Size m = 0; m < chromatogram.getFloatDataArrays().size(); ++m)
      {
        const ChromatogramType::FloatDataArray& array = chromatogram.getFloatDataArrays()[m];
        writeBinaryFloatDataArray_(os, options_, array, c, m, false, validator);
      }
      //write integer data array
      for (Size m = 0; m < chromatogram.getIntegerDataArrays().size(); ++m)
      {
        const ChromatogramType::IntegerDataArray& array = chromatogram.getIntegerDataArrays()[m];
        std::vector<Int64> data64_to_encode(array.size());
        for (Size p = 0; p < array.size(); ++p)
        {
          data64_to_encode[p] = array[p];
        }
        MzMLHandlerHelper::encodeNumericArray(data64_to_encode, options_, encoded_string);
        std::string data_processing_ref_string ;
        if (!array.getDataProcessing().empty())
        {
          data_processing_ref_string =std::string("dataProcessingRef=\"dp_sp_") + c + "_bi_" + m + "\"";
        }
        os << "\t\t\t\t\t<binaryDataArray arrayLength=\"" << array.size() << "\" encodedLength=\"" << encoded_string.size() << "\" " << data_processing_ref_string << ">\n";
        os << "\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000522\" name=\"64-bit integer\" />\n";
        os << "\t\t\t\t\t\t" << compression_term << "\n";
        ControlledVocabulary::CVTerm bi_term = getChildWithName_("MS:1000513", array.getName());
        if (!bi_term.id.empty())
        {
          os << "\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"" << bi_term.id << "\" name=\"" << bi_term.name << "\" />\n";
        }
        else
        {
          os << "\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000786\" name=\"non-standard data array\" value=\"" << writeXMLAttribute_(array.getName()) << "\" />\n";
        }
        writeUserParam_(os, array, 6, "/mzML/run/chromatogramList/chromatogram/binaryDataArrayList/binaryDataArray/cvParam/@accession", validator);
        os << "\t\t\t\t\t\t<binary>" << encoded_string << "</binary>\n";
        os << "\t\t\t\t\t</binaryDataArray>\n";
      }
      //write string data arrays
      for (Size m = 0; m < chromatogram.getStringDataArrays().size(); ++m)
      {
        const ChromatogramType::StringDataArray& array = chromatogram.getStringDataArrays()[m];
        std::vector<std::string> data_to_encode;
        data_to_encode.resize(array.size());
        for (Size p = 0; p < array.size(); ++p)
        {
          data_to_encode[p] = array[p];
        }
        MzMLHandlerHelper::encodeStringArray(data_to_encode, options_, encoded_string);
        std::string data_processing_ref_string ;
        if (!array.getDataProcessing().empty())
        {
          data_processing_ref_string =std::string("dataProcessingRef=\"dp_sp_") + c + "_bi_" + m + "\"";
        }
        os << "\t\t\t\t\t<binaryDataArray arrayLength=\"" << array.size() << "\" encodedLength=\"" << encoded_string.size() << "\" " << data_processing_ref_string << ">\n";
        os << "\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1001479\" name=\"null-terminated ASCII string\" />\n";
        os << "\t\t\t\t\t\t" << compression_term_string << "\n";
        os << "\t\t\t\t\t\t<cvParam cvRef=\"MS\" accession=\"MS:1000786\" name=\"non-standard data array\" value=\"" << writeXMLAttribute_(array.getName()) << "\" />\n";
        writeUserParam_(os, array, 6, "/mzML/run/chromatogramList/chromatogram/binaryDataArrayList/binaryDataArray/cvParam/@accession", validator);
        os << "\t\t\t\t\t\t<binary>" << encoded_string << "</binary>\n";
        os << "\t\t\t\t\t</binaryDataArray>\n";
      }
      os << "\t\t\t\t</binaryDataArrayList>\n";
      os << "\t\t\t</chromatogram>" << "\n";
    }

} // namespace OpenMS   // namespace Internal
