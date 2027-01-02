// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Hannes Roest $
// $Authors: Hannes Roest $
// --------------------------------------------------------------------------

#include <OpenMS/FORMAT/DATAACCESS/MSDataWritingConsumer.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/FORMAT/FileNameUtils.h>
#include <OpenMS/FORMAT/VALIDATORS/MzMLValidator.h>
// TODO move getVersion to Handler
#include <OpenMS/FORMAT/MzMLFile.h>
#include <OpenMS/SYSTEM/PathUtils.h>

#include <exception>
#include <string>
#include <utility>

namespace OpenMS
{

  MSDataWritingConsumer::MSDataWritingConsumer(const std::string& filename) :
    Internal::MzMLHandler(MapType(), filename, MzMLFile().getVersion(), ProgressLogger()),
    started_writing_(false),
    writing_spectra_(false),
    writing_chromatograms_(false),
    spectra_written_(0),
    chromatograms_written_(0),
    spectra_expected_(0),
    chromatograms_expected_(0),
    add_dataprocessing_(false)
  {
    // Spectra are streamed to a plain file. Unlike MzMLFile::store(), nothing here compresses, so a
    // '.gz', '.bz2' or '.zip' name would label uncompressed mzML as compressed: refuse it instead.
    // (Checked before anything is allocated: the destructor does not run if the constructor throws.)
    if (FileNameUtils::hasCompressionSuffix(filename))
    {
      throw Exception::UnableToCreateFile(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename,
        "The streaming mzML writer (used e.g. by the low-memory modes of TOPP tools) cannot compress. "
        "Remove the '" + filename.substr(filename.rfind('.')) + "' suffix, or compress the file afterwards.");
    }

    validator_ = std::make_unique<Internal::MzMLValidator>(this->mapping_, this->cv_);

    // open file in binary mode to avoid any line ending conversions
    ofs_.open(to_path(filename), std::ios::out | std::ios::binary);
    ofs_.precision(writtenDigits(double()));
  }

  MSDataWritingConsumer::~MSDataWritingConsumer()
  {
    if (!validator_) return; // An explicit finalize() has already reported the result.

    const auto log_error = [this](const char* reason) noexcept
    {
      try
      {
        OPENMS_LOG_ERROR << "Error: the mzML file '" << file_ << "' is incomplete: " << reason << std::endl;
      }
      catch (...) {} // A failing log sink must not throw during destruction.
    };
    try
    {
      doCleanup_();
      // An unused NoopMSDataWritingConsumer may have no output file at all.
      if ((started_writing_ || settings_set_) && ofs_.fail())
      {
        log_error("writing the file failed (e.g. disk full or I/O error)");
      }
    }
    catch (const std::exception& e) { log_error(e.what()); }
    catch (...) { log_error("unknown exception during finalization"); }
  }

  void MSDataWritingConsumer::finalize()
  {
    try
    {
      // One cleanup owns the footer and closes the stream.
      MSDataWritingConsumer::doCleanup_();
    }
    catch (...)
    {
      ofs_.setstate(std::ios::badbit);
      throw;
    }
    if (ofs_.fail())
    {
      throw Exception::UnableToCreateFile(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, file_, "writing the file failed (e.g. disk full or I/O error)");
    }
  }

   void MSDataWritingConsumer::setExperimentalSettings(const ExperimentalSettings& exp)
  {
    settings_ = exp;
    settings_set_ = true;
  }

   void MSDataWritingConsumer::setExpectedSize(Size expectedSpectra, Size expectedChromatograms)
  {
    spectra_expected_ = expectedSpectra;
    chromatograms_expected_ = expectedChromatograms;
  }

   void MSDataWritingConsumer::consumeSpectrum(SpectrumType & s)
  {
    if (!validator_) { throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Cannot write after finalization."); }
    if (writing_chromatograms_)
    {
      throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
          "Cannot write spectra after writing chromatograms.");
    }

    // Process the spectrum 
    SpectrumType scpy = s;
    processSpectrum_(scpy);

    // Add dataprocessing if required
    if (add_dataprocessing_)
    {
      scpy.getDataProcessing().push_back(additional_dataprocessing_);
    }

    if (!started_writing_)
    {
      // This is the first data to be written -> start writing the header
      // We also need to modify the map and add this dummy spectrum in
      // order to write the header correctly
      MapType dummy;
      dummy = settings_;
      dummy.addSpectrum(scpy);

      //--------------------------------------------------------------------
      //header
      //--------------------------------------------------------------------
      Internal::MzMLHandler::writeHeader_(ofs_, dummy, dps_, *validator_);
      started_writing_ = true;
    }
    if (!writing_spectra_)
    {
      // This is the first spectrum, thus write the spectrumList header
      ofs_ << "\t\t<spectrumList count=\"";
      spectra_count_pos_ = ofs_.tellp();
      spectra_count_written_ = spectra_expected_;
      writeSpectrumCount_(spectra_count_written_, 0);
      writing_spectra_ = true;
    }
    bool renew_native_ids = false;
    // TODO writeSpectrum assumes that dps_ has at least one value -> assert
    // this here ...
    Internal::MzMLHandler::writeSpectrum_(ofs_, scpy,
            spectra_written_++, *validator_, renew_native_ids, dps_);
  }

   void MSDataWritingConsumer::consumeChromatogram(ChromatogramType & c)
  {
    if (!validator_) { throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Cannot write after finalization."); }
    // make sure to close an open List tag
    if (writing_spectra_)
    {
      ofs_ << "\t\t</spectrumList>\n";
      writing_spectra_ = false;
    }

    // Create copy and add dataprocessing if required
    ChromatogramType ccpy = c;
    processChromatogram_(ccpy);

    if (add_dataprocessing_)
    {
      ccpy.getDataProcessing().push_back(additional_dataprocessing_);
    }

    if (!started_writing_)
    {
      // this is the first data to be written -> start writing the header
      // We also need to modify the map and add this dummy chromatogram in
      // order to write the header correctly
      MapType dummy;
      dummy = settings_;
      dummy.addChromatogram(ccpy);

      //--------------------------------------------------------------------
      //header (fill also dps_ variable)
      //--------------------------------------------------------------------
      Internal::MzMLHandler::writeHeader_(ofs_, dummy, dps_, *validator_);
      started_writing_ = true;
    }
    if (!writing_chromatograms_)
    {
      ofs_ << "\t\t<chromatogramList count=\"" << chromatograms_expected_ << "\" defaultDataProcessingRef=\"dp_sp_0\">\n";
      writing_chromatograms_ = true;
    }
    Internal::MzMLHandler::writeChromatogram_(ofs_, ccpy,
            chromatograms_written_++, *validator_);
  }

   void MSDataWritingConsumer::addDataProcessing(DataProcessing d)
  {
    additional_dataprocessing_ = DataProcessingPtr( new DataProcessing(std::move(d)) );
    add_dataprocessing_ = true;
  }

   void MSDataWritingConsumer::writeSpectrumCount_(Size count, Size padding)
  {
    ofs_ << count << "\" defaultDataProcessingRef=\"dp_sp_0\"" << std::string(padding, ' ') << ">\n";
  }

   Size MSDataWritingConsumer::getNrSpectraWritten() {return spectra_written_;}

   Size MSDataWritingConsumer::getNrChromatogramsWritten() {return chromatograms_written_;}

   void MSDataWritingConsumer::doCleanup_()
  {
    auto validator = std::move(validator_);
    if (!validator) return;

    //--------------------------------------------------------------------------------------------
    //cleanup
    //--------------------------------------------------------------------------------------------
    // make sure to close an open List tag
    if (writing_spectra_)
    {
      ofs_ << "\t\t</spectrumList>\n";
    }
    else if (writing_chromatograms_)
    {
      ofs_ << "\t\t</chromatogramList>\n";
    }

    // Nothing was consumed, but there is a run to describe (a reader that gave the settings of its input
    // found no spectra to emit): write the document that MzMLFile::store() writes for a run without
    // spectra and chromatograms, not an empty file
    if (!started_writing_ && settings_set_ && ofs_.is_open())
    {
      MapType dummy;
      dummy = settings_;
      Internal::MzMLHandler::writeHeader_(ofs_, dummy, dps_, *validator);
      started_writing_ = true;
    }

    // Only write the footer if we actually did start writing ... 
    if (started_writing_) 
    {
      Internal::MzMLHandlerHelper::writeFooter_(ofs_, options_, spectra_offsets_, chromatograms_offsets_);
    }

    // The count of the spectrumList was written with the first spectrum, as it was expected then. Correct it
    // in place if another number of spectra was written: blanks before the '>' of the tag make up for fewer
    // digits, so nothing behind the tag moves and the offsets of the index stay valid. (setExpectedSize() may
    // have been called again since; what counts is the number in the tag.)
    // (The count of the chromatogramList stays as it was expected.)
    if (spectra_count_pos_ >= 0 && spectra_written_ != spectra_count_written_ && ofs_.good())
    {
      const Size tag_digits = std::to_string(spectra_count_written_).size();
      const Size written_digits = std::to_string(spectra_written_).size();
      if (written_digits <= tag_digits)
      {
        ofs_.seekp(spectra_count_pos_);
        writeSpectrumCount_(spectra_written_, tag_digits - written_digits);
      }
      else
      {
        // does not fit into the tag: the count stays as it was written, as it always did
        OPENMS_LOG_DEBUG << spectra_written_ << " spectra were written to the mzML file, but the count of its spectrumList says "
                         << spectra_count_written_ << ", the number that was expected." << std::endl;
      }
    }
    ofs_.close();
  }

} // namespace OpenMS
