// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Hannes Roest $
// $Authors: Hannes Roest $
// --------------------------------------------------------------------------

#include <OpenMS/FORMAT/HANDLERS/IndexedMzMLHandler.h>

#include "IndexedMzMLRemote.h"
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/FORMAT/DATAACCESS/HTTPInputSource.h>
#include <OpenMS/FORMAT/HANDLERS/IndexedMzMLDecoder.h>
#include <OpenMS/FORMAT/HANDLERS/MzMLSpectrumDecoder.h>
#include <OpenMS/SYSTEM/PathUtils.h>

#include <cstdint>
#include <iostream>
#include <limits>


// #define DEBUG_READER

namespace OpenMS::Internal
{

  void IndexedMzMLHandler::parseFooter_()
  {
    //-------------------------------------------------------------
    // Find offset
    //-------------------------------------------------------------

    index_offset_ = IndexedMzMLDecoder().findIndexListOffset(filename_);
    if (index_offset_ == (std::streampos)-1)
    {
      std::cerr << "IndexedMzMLHandler: Could not find element indexListOffset at the end of "
                << HTTPInputSource::redactURL(filename_)
                << ". Maybe this is not an indexedMzML.\n";
      parsing_success_ = false;
      return;
    }


    // typedef std::vector< std::pair<std::string, std::streampos> > OffsetVector;
    IndexedMzMLDecoder::OffsetVector spectra_offsets, chromatograms_offsets;
    int res = IndexedMzMLDecoder().parseOffsets(filename_, index_offset_, spectra_offsets, chromatograms_offsets);
    for (const auto& off : spectra_offsets)
    {
      spectra_native_ids_.emplace(off.first, spectra_offsets_.size());
      spectra_offsets_.push_back(off.second);
    }
    for (const auto& off : chromatograms_offsets)
    {
      chromatograms_native_ids_.emplace(off.first, chromatograms_offsets_.size());
      chromatograms_offsets_.push_back(off.second);
    }

    spectra_before_chroms_ = true;
    if (!spectra_offsets_.empty() && !chromatograms_offsets_.empty())
    {
      if (spectra_offsets_[0] < chromatograms_offsets_[0])
      {
        spectra_before_chroms_ = true;
      }
      else
      {
        spectra_before_chroms_ = false;
      }
    }

    parsing_success_ = (res == 0);
  }

  IndexedMzMLHandler::IndexedMzMLHandler(const std::string& filename) :
    parsing_success_(false),
    skip_xml_checks_(false) 
  {
    openFile(filename);
  }

  IndexedMzMLHandler::IndexedMzMLHandler() :
    parsing_success_(false),
    skip_xml_checks_(false) 
  {}

  IndexedMzMLHandler::IndexedMzMLHandler(const IndexedMzMLHandler& source) :
    filename_(source.filename_),
    spectra_offsets_(source.spectra_offsets_),
    spectra_native_ids_(source.spectra_native_ids_),
    chromatograms_offsets_(source.chromatograms_offsets_),
    chromatograms_native_ids_(source.chromatograms_native_ids_),
    index_offset_(source.index_offset_),
    spectra_before_chroms_(source.spectra_before_chroms_),
    parsing_success_(source.parsing_success_),
    skip_xml_checks_(source.skip_xml_checks_)
  {
    // Each local reader needs its own file position for parallel access.
    if (source.filestream_.is_open())
    {
      filestream_.open(to_path(filename_), std::ios::binary);
    }
  }

  IndexedMzMLHandler::~IndexedMzMLHandler() = default;

  void IndexedMzMLHandler::openFile(const std::string& filename) 
  {
    if (filestream_.is_open()) // important; otherwise opening again will fail
    {
      filestream_.close();
    }
    // forget the index of the file opened before
    parsing_success_ = false;
    spectra_offsets_.clear();
    spectra_native_ids_.clear();
    chromatograms_offsets_.clear();
    chromatograms_native_ids_.clear();
    filename_ = filename;
    if (!IndexedMzMLRemote::isRemote(filename_))
    {
      filestream_.open(to_path(filename_), std::ios::binary);
    }
    parseFooter_();
  }

  bool IndexedMzMLHandler::getParsingSuccess() const
  {
    return parsing_success_;
  }

  size_t IndexedMzMLHandler::getNrSpectra() const
  {
    return spectra_offsets_.size();
  }

  size_t IndexedMzMLHandler::getNrChromatograms() const
  {
    return chromatograms_offsets_.size();
  }

  std::string IndexedMzMLHandler::readFragment_(std::streampos start, std::streampos end)
  {
    if (start < 0 || end <= start || end > index_offset_)
    {
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                  HTTPInputSource::redactURL(filename_), "Invalid indexed mzML fragment offsets");
    }
    const std::streamoff length = end - start;
    std::string text;
    if (length > std::numeric_limits<std::streamsize>::max() ||
        static_cast<std::uintmax_t>(length) > text.max_size())
    {
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                  HTTPInputSource::redactURL(filename_), "Indexed mzML fragment is too large");
    }
    const auto size = static_cast<Size>(length);
    if (IndexedMzMLRemote::isRemote(filename_))
    {
      if (static_cast<std::streamoff>(end) > std::numeric_limits<Int64>::max())
      {
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                    HTTPInputSource::redactURL(filename_), "Indexed mzML fragment offset is too large");
      }
      text = IndexedMzMLRemote::readRange(filename_, static_cast<Int64>(start), static_cast<Int64>(length));
      if (text.size() == size) { return text; }
    }
    else
    {
      text.resize(size);
      filestream_.clear();
      if (filestream_.seekg(start) && filestream_.read(text.data(), static_cast<std::streamsize>(length)))
      {
        return text;
      }
    }
    throw Exception::IOException(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, HTTPInputSource::redactURL(filename_));
  }

  std::string IndexedMzMLHandler::getChromatogramById_helper_(int id)
  {
    int chromToGet = id;

    if (!parsing_success_)
    {
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, 
          "Parsing was unsuccessful, cannot read file", "");
    }
    if (chromToGet < 0)
    {
      throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, 
          std::string( "id needs to be positive, was " + StringUtils::toStr(id) ));
    }
    if (chromToGet >= (int)getNrChromatograms())
    {
      throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, std::string(
            "id needs to be smaller than the number of spectra, was " + StringUtils::toStr(id) 
            + " maximal allowed is " + StringUtils::toStr(getNrSpectra()) ));
    }

    std::streampos startidx = -1;
    std::streampos endidx = -1;

    if (chromToGet == int(getNrChromatograms() - 1))
    {
      startidx = chromatograms_offsets_[chromToGet];
      if (spectra_offsets_.empty() || spectra_before_chroms_)
      {
        // just take everything until the index starts
        endidx = index_offset_;
      }
      else
      {
        // just take everything until the chromatograms start
        endidx = spectra_offsets_[0];
      }
    }
    else
    {
      startidx = chromatograms_offsets_[chromToGet];
      endidx = chromatograms_offsets_[chromToGet + 1];
    }

    std::string text = readFragment_(startidx, endidx);

#ifdef DEBUG_READER
    // print the full text we just read
    std::cout << text << std::endl;
#endif

    return text;
  }

  std::string IndexedMzMLHandler::getSpectrumById_helper_(int id)
  {
    int spectrumToGet = id;

    if (!parsing_success_)
    {
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, 
          "Parsing was unsuccessful, cannot read file", "");
    }
    if (spectrumToGet < 0)
    {
      throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, 
          std::string( "id needs to be positive, was " + StringUtils::toStr(id) ));
    }
    if (spectrumToGet >= (int)getNrSpectra())
    {
      throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, std::string(
            "id needs to be smaller than the number of spectra, was " + StringUtils::toStr(id) 
            + " maximal allowed is " + StringUtils::toStr(getNrSpectra()) ));
    }

    std::streampos startidx = -1;
    std::streampos endidx = -1;

    if (spectrumToGet == int(getNrSpectra() - 1))
    {
      startidx = spectra_offsets_[spectrumToGet];
      if (chromatograms_offsets_.empty() || !spectra_before_chroms_)
      {
        // just take everything until the index starts
        endidx = index_offset_;
      }
      else
      {
        // just take everything until the chromatograms start
        endidx = chromatograms_offsets_[0];
      }
    }
    else
    {
      startidx = spectra_offsets_[spectrumToGet];
      endidx = spectra_offsets_[spectrumToGet + 1];
    }

    std::string text = readFragment_(startidx, endidx);

#ifdef DEBUG_READER
    // print the full text we just read
    std::cout << text << std::endl;
#endif

    return text;
  }

  OpenMS::Interfaces::SpectrumPtr IndexedMzMLHandler::getSpectrumById(int id)
  {
    OpenMS::Interfaces::SpectrumPtr sptr(new OpenMS::Interfaces::Spectrum);
    std::string text = IndexedMzMLHandler::getSpectrumById_helper_(id);
    MzMLSpectrumDecoder(skip_xml_checks_).domParseSpectrum(text, sptr);
    return sptr;
  }

  const OpenMS::MSSpectrum IndexedMzMLHandler::getMSSpectrumById(int id)
  {
    OpenMS::MSSpectrum s;
    getMSSpectrumById(id, s);
    return s;
  }

  void IndexedMzMLHandler::getMSSpectrumByNativeId(const std::string& id, MSSpectrum& s)
  {
    if (!spectra_native_ids_.contains(id))
    {
      throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, 
          std::string( "Could not find spectrum id " + std::string(id) ));
    }
    getMSSpectrumById(spectra_native_ids_[id], s);
  }

  void IndexedMzMLHandler::getMSSpectrumById(int id, MSSpectrum& s)
  {
    std::string text = IndexedMzMLHandler::getSpectrumById_helper_(id);
    MzMLSpectrumDecoder(skip_xml_checks_).domParseSpectrum(text, s);
    s.updateRanges();
  }

  OpenMS::Interfaces::ChromatogramPtr IndexedMzMLHandler::getChromatogramById(int id)
  {
    OpenMS::Interfaces::ChromatogramPtr cptr(new OpenMS::Interfaces::Chromatogram);
    std::string text = IndexedMzMLHandler::getChromatogramById_helper_(id);
    MzMLSpectrumDecoder(skip_xml_checks_).domParseChromatogram(text, cptr);
    return cptr;
  }

  const OpenMS::MSChromatogram IndexedMzMLHandler::getMSChromatogramById(int id)
  {
    OpenMS::MSChromatogram c;
    getMSChromatogramById(id, c);
    c.updateRanges();
    return c;
  }

  void IndexedMzMLHandler::getMSChromatogramByNativeId(const std::string& id, OpenMS::MSChromatogram& c)
  {
    auto it = chromatograms_native_ids_.find(id);
    if (it == chromatograms_native_ids_.end())
    {
      throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, 
          std::string("Could not find chromatogram id ") + id );
    }
    getMSChromatogramById(it->second, c);
  }

  void IndexedMzMLHandler::getMSChromatogramById(int id, MSChromatogram& c)
  {
    std::string text = IndexedMzMLHandler::getChromatogramById_helper_(id);
    MzMLSpectrumDecoder(skip_xml_checks_).domParseChromatogram(text, c);
    c.updateRanges();
  }

} //namespace OpenMS  //namespace Internal
