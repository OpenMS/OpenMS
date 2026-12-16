// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Patrick Boschmann $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/CONCEPT/Types.h>
#include <OpenMS/IMAGING/MSImagingTypes.h>
#include <OpenMS/KERNEL/MSSpectrum.h>

#include <cstddef>
#include <iterator>
#include <memory>

namespace OpenMS
{
  class IMSImagingExperiment;
  class SpectrumRange;

  /**
    @brief Sequential read access to the spectra of an imaging experiment; one per thread.

    A cursor is opened with IMSImagingExperiment::openCursor(). read() returns a reference
    that is valid until the next read() on the same cursor: into storage in memory, into a
    buffer the cursor reuses on disc. Reading from a temporary cursor does not compile.

    An in-memory cursor borrows its experiment: it must not outlive it, and any write to the
    experiment invalidates it.
  */
  class OPENMS_DLLAPI SpectrumCursor final
  {
  public:
    /**
      @brief Where the file position and decode buffers of a cursor live.

      Supplied by a reader or by the in-memory class. Not copyable, so it cannot be sliced.
    */
    struct OPENMS_DLLAPI Backend
    {
      Backend() = default;
      Backend(const Backend&) = delete;
      Backend& operator=(const Backend&) = delete;
      virtual ~Backend();

      /**
        @brief Reads one spectrum.
        @param[in] k Spectrum index; the caller has checked that it is below the number of spectra.
        @return The spectrum, valid until the next read() on this backend.
      */
      virtual const MSSpectrum& read(SpectrumIndex k) = 0;
    };

    SpectrumCursor(SpectrumCursor&&) noexcept = default;
    SpectrumCursor& operator=(SpectrumCursor&&) noexcept = default;
    SpectrumCursor(const SpectrumCursor&) = delete;
    SpectrumCursor& operator=(const SpectrumCursor&) = delete;
    ~SpectrumCursor() = default;

    /**
      @brief Reads spectrum @p k.

      A moved-from cursor must not be read; read() on it throws Exception::NullPointer.
      @param[in] k Spectrum index.
      @return The spectrum, valid until the next read() on this cursor.
      @throws Exception::IndexOverflow if @p k is not below the number of spectra.
      @throws Exception::NullPointer if the cursor was moved from.
    */
    const MSSpectrum& read(SpectrumIndex k) &;
    const MSSpectrum& read(SpectrumIndex k) && = delete;

  private:
    friend class IMSImagingExperiment; // the only code that opens a cursor (openCursor())
    friend class SpectrumRange;        // reads the number of spectra

    /**
      @brief Constructs a cursor over @p n_spectra spectra.
      @param[in] backend   The backend that reads the spectra.
      @param[in] n_spectra Number of spectra; read() rejects an index that is not below it.
      @throws Exception::NullPointer if @p backend is null.
    */
    SpectrumCursor(std::unique_ptr<Backend> backend, Size n_spectra);

    /// @brief The number of spectra the cursor was opened over.
    Size getNrSpectra() const noexcept;

    std::unique_ptr<Backend> backend_;
    Size n_spectra_;
  };

  /**
    @brief A single-pass range of (index, spectrum) in ascending spectrum index, owning one cursor.

    begin() reads the first spectrum; each increment reads the next one, and the entry before
    it is no longer valid. If a read throws, the range is at its end afterwards.

    Returned by IMSImagingExperiment::spectra(). Its iterator points into the range, so the range
    can be neither copied nor moved, and begin() cannot be called on a temporary range.
  */
  class OPENMS_DLLAPI SpectrumRange
  {
  public:
    /// @brief One spectrum of the range; @p spectrum is valid until the iterator is incremented.
    struct Entry
    {
      SpectrumIndex index;
      const MSSpectrum& spectrum;
    };

    /// @brief Input iterator over the range; compares equal to std::default_sentinel_t at the end.
    class OPENMS_DLLAPI iterator
    {
    public:
      using iterator_concept = std::input_iterator_tag;
      using iterator_category = std::input_iterator_tag;
      using value_type = Entry;
      using difference_type = std::ptrdiff_t;
      using reference = Entry;
      using pointer = void;

      iterator() = default;

      /// @brief The current entry.
      Entry operator*() const;

      /// @brief Reads the next spectrum.
      iterator& operator++();

      /// @brief Reads the next spectrum.
      void operator++(int);

      /// @brief True at the end of the range.
      friend bool operator==(const iterator& it, std::default_sentinel_t) noexcept
      {
        return it.atEnd_();
      }

    private:
      friend class SpectrumRange;
      explicit iterator(SpectrumRange* range) noexcept : range_(range) {}
      bool atEnd_() const noexcept;
      SpectrumRange* range_ = nullptr;
    };

    SpectrumRange(const SpectrumRange&) = delete;
    SpectrumRange& operator=(const SpectrumRange&) = delete;
    SpectrumRange(SpectrumRange&&) = delete;
    SpectrumRange& operator=(SpectrumRange&&) = delete;
    ~SpectrumRange() = default;

    /// @brief Reads the first spectrum, on the first call; the range is single-pass.
    iterator begin() &;
    iterator begin() && = delete;

    /// @brief The end of the range.
    std::default_sentinel_t end() const noexcept { return {}; }

  private:
    friend class IMSImagingExperiment; // the only code that makes a range (spectra())

    /**
      @brief A range over every spectrum that @p cursor can read.
      @param[in] cursor The cursor the range reads through (moved in).
    */
    explicit SpectrumRange(SpectrumCursor cursor);

    /// @brief Reads spectrum index_ if it is below n_spectra_; if the read throws, moves to the end and rethrows.
    void readCurrent_();

    SpectrumCursor cursor_;
    Size n_spectra_;
    SpectrumIndex index_;
    const MSSpectrum* current_ = nullptr;
    bool started_ = false;
  };
} // namespace OpenMS
