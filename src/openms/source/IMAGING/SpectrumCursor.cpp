// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Patrick Boschmann $
// --------------------------------------------------------------------------

#include <OpenMS/IMAGING/SpectrumCursor.h>

#include <OpenMS/CONCEPT/Exception.h>

#include <utility>

namespace OpenMS
{
  SpectrumCursor::Backend::~Backend() = default;

  SpectrumCursor::SpectrumCursor(std::unique_ptr<Backend> backend, Size n_spectra) :
    backend_(std::move(backend)), n_spectra_(n_spectra)
  {
    if (! backend_)
    {
      throw Exception::NullPointer(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION);
    }
  }

  const MSSpectrum& SpectrumCursor::read(SpectrumIndex k) &
  {
    if (! backend_) // moved from
    {
      throw Exception::NullPointer(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION);
    }
    if (k.value() >= n_spectra_)
    {
      throw Exception::IndexOverflow(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, static_cast<SignedSize>(k.value()), n_spectra_);
    }
    return backend_->read(k);
  }

  Size SpectrumCursor::getNrSpectra() const noexcept
  {
    return n_spectra_;
  }

  SpectrumRange::SpectrumRange(SpectrumCursor cursor) : cursor_(std::move(cursor)), n_spectra_(cursor_.getNrSpectra())
  {
  }

  void SpectrumRange::readCurrent_()
  {
    if (index_.value() >= n_spectra_) return;
    try
    {
      current_ = &cursor_.read(index_);
    }
    catch (...)
    {
      // index and entry are not left out of step: the range is at its end
      index_ = SpectrumIndex(n_spectra_);
      current_ = nullptr;
      throw;
    }
  }

  SpectrumRange::iterator SpectrumRange::begin() &
  {
    if (! started_)
    {
      started_ = true;
      readCurrent_();
    }
    return iterator(this);
  }

  SpectrumRange::Entry SpectrumRange::iterator::operator*() const
  {
    return Entry {range_->index_, *range_->current_};
  }

  SpectrumRange::iterator& SpectrumRange::iterator::operator++()
  {
    ++range_->index_;
    range_->readCurrent_();
    return *this;
  }

  bool SpectrumRange::iterator::atEnd_() const noexcept
  {
    return range_ == nullptr || range_->index_.value() >= range_->n_spectra_;
  }

  void SpectrumRange::iterator::operator++(int)
  {
    ++*this;
  }
} // namespace OpenMS
