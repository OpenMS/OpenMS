// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Marc Sturm $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/DATASTRUCTURES/DRange.h>
#include <OpenMS/FORMAT/MSNumpressCoder.h>

#include <vector>

namespace OpenMS
{
  /**
      @brief Options for loading files containing peak data.
  */
  class OPENMS_DLLAPI PeakFileOptions
  {
public:
    ///Default constructor
    PeakFileOptions();
    ///Copy constructor
    PeakFileOptions(const PeakFileOptions &);
    ///Copy assignment
    PeakFileOptions& operator=(const PeakFileOptions&) = default;
    ///Destructor
    ~PeakFileOptions();

    ///@name Meta data and file format option
    //@{
    ///sets whether or not to load only meta data
    void setMetadataOnly(bool only);
    ///returns whether or not to load only meta data
    bool getMetadataOnly() const;

    /// [mzXML only!] Whether to write a scan-index and meta data to indicate a Thermo FTMS/ITMS instrument (required to have parameter control in MQ)
    void setForceMQCompatability(bool forceMQ);
    /// [mzXML only!] Whether to write a scan-index and meta data to indicate a Thermo FTMS/ITMS instrument (required to have parameter control in MQ)
    bool getForceMQCompatability() const;

    /// [mzML only!] Whether to skip writing the \<isolationWindow\> tag so that TPP finds the correct precursor m/z
    void setForceTPPCompatability(bool forceTPP);
    /// [mzML only!] Whether to skip writing the \<isolationWindow\> tag so that TPP finds the correct precursor m/z
    bool getForceTPPCompatability() const;
    //@}

    ///@name Supplemental data option
    //@{
    ///sets whether or not to write supplemental peak data in MzData files
    void setWriteSupplementalData(bool write);
    ///returns whether or not to write supplemental peak data in MzData files
    bool getWriteSupplementalData() const;
    //@}

    ///@name RT range option
    //@{
    ///restricts the range of RT values for peaks to load
    void setRTRange(const DRange<1> & range);
    ///returns @c true if an RT range has been set
    bool hasRTRange() const;
    ///returns the RT range
    const DRange<1> & getRTRange() const;
    //@}

    ///@name m/z range option
    //@{
    ///restricts the range of MZ values for peaks to load
    void setMZRange(const DRange<1> & range);
    ///returns @c true if an MZ range has been set
    bool hasMZRange() const;
    ///returns the MZ range
    const DRange<1> & getMZRange() const;
    //@}

    ///@name Intensity range option
    //@{
    ///restricts the range of intensity values for peaks to load
    void setIntensityRange(const DRange<1> & range);
    ///returns @c true if an intensity range has been set
    bool hasIntensityRange() const;
    ///returns the intensity range
    const DRange<1> & getIntensityRange() const;
    //@}

    ///@name Precursor m/z range option
    //@{
    ///restricts the range of precursor m/z values for MS2+ spectra to load
    void setPrecursorMZRange(const DRange<1> & range);
    ///clears the precursor m/z range: no range is set, and the stored range is reset to its default
    void clearPrecursorMZRange();
    ///returns @c true if a precursor m/z range has been set
    bool hasPrecursorMZRange() const;
    ///returns the precursor m/z range
    const DRange<1> & getPrecursorMZRange() const;
    //@}

    ///@name Ion mobility range option
    //@{
    /**
      @brief Restricts the ion mobility of the data to load, in the unit of the data (e.g. 1/K0 in V·s/cm² for Bruker timsTOF)

      Peaks outside the range are removed from spectra with an ion mobility per peak (an ion mobility float data
      array, see MSSpectrum::containsIMData()); spectra with a single ion mobility (MSSpectrum::getDriftTime()) outside
      it are skipped. Spectra without ion mobility are kept. Applied by FileHandler::loadExperiment() and
      FileHandler::transformExperiment() for all formats; the readers of the formats themselves ignore it.
    */
    void setIMRange(const DRange<1> & range);
    ///returns @c true if an ion mobility range has been set
    bool hasIMRange() const;
    ///returns the ion mobility range
    const DRange<1> & getIMRange() const;
    //@}

    /**
        @name MS levels option

        With this option, MS level filters can be set.

        @note The original spectrum identifiers are stored as the nativeID of the spectrum.
    */
    //@{
    ///sets the desired MS levels for peaks to load
    void setMSLevels(const std::vector<Int> & levels);
    ///adds a desired MS level for peaks to load
    void addMSLevel(int level);
    ///clears the MS levels
    void clearMSLevels();
    ///returns @c true, if MS levels have been set
    bool hasMSLevels() const;
    ///returns @c true, if MS level @p level has been set
    bool containsMSLevel(int level) const;
    ///returns the set MS levels
    const std::vector<Int> & getMSLevels() const;
    //@}

    /**
        @name Skipping the peaks of MS levels

        The spectra of these MS levels are read with their metadata but without their peaks and data arrays, much as
        with setFillData(false) for these levels only (e.g. {1}: MS1 spectra without peaks, MS2 spectra with them). Unlike
        setMSLevels(), which leaves the spectra of other levels out, the spectra stay in the experiment and in file
        order. A spectrum without an MS level counts as MS1. SRM spectra keep their peaks, as they become
        chromatograms. Empty (the default): no level.

        MzMLFile does not decode the skipped peaks. MzPeakFile does not decode or copy them per spectrum, but still
        reads the Parquet row groups that hold them together with peaks it reads (e.g. MS1 and MS2 centroids in one
        table). FileHandler::loadExperiment() honours the option for all formats it loads,
        FileHandler::transformExperiment() for all formats it streams; for the other formats it removes the peaks after
        reading, so metadata derived from the peaks (e.g. the lowest and highest observed m/z) may remain. With an ion
        mobility range, the skipped peaks are decoded for the range and removed after it (so a spectrum is kept or left
        out by its per-peak mobilities, as in a full load). ImzMLFile ignores the option.
    */
    //@{
    ///sets the MS levels whose spectra are read without peaks
    void setSkipPeaksMSLevels(const std::vector<Int> & levels);
    ///returns @c true, if the peaks of at least one MS level are skipped
    bool hasSkipPeaksMSLevels() const;
    ///returns @c true, if the spectra of MS level @p level are read without peaks
    bool containsSkipPeaksMSLevel(int level) const;
    ///returns the MS levels whose spectra are read without peaks
    const std::vector<Int> & getSkipPeaksMSLevels() const;
    //@}

    /**
        @name Compression options

        @note This option is ignored if the format does not support compression
    */
    //@{
    //Sets if data should be compressed when writing
    void setCompression(bool compress);
    /// returns @c true, if data should be compressed when writing
    bool getCompression() const;

    /**
        @brief [mzML only!] Sets whether binary data should be compressed with Zstandard (zstd) instead of zlib when writing

        If enabled, numeric binary data arrays are byte-shuffled and compressed with zstd
        (MS:1003781 "byte-shuffled zstd compression"), string arrays are compressed with zstd
        (MS:1003780 "zstd compression") and numpress-compressed arrays are additionally compressed
        with zstd (MS:1003783 - MS:1003785). This takes precedence over setCompression().

        @note Not all external tools support reading zstd-compressed mzML files yet.
    */
    void setZstdCompression(bool zstd);
    /// returns @c true, if binary data should be compressed with Zstandard (zstd) when writing
    bool getZstdCompression() const;
    //@}

    ///@name lazyload option
    ///sets whether or not to always append the data to the given map (even if a consumer is given)
    void setAlwaysAppendData(bool only);
    ///returns whether or not to always append the data to the given map (even if a consumer is given)
    bool getAlwaysAppendData() const;
    ///sets whether to fill the actual data into the container (spectrum/chromatogram)
    void setFillData(bool only);
    /// returns whether to fill the actual data into the container (spectrum/chromatogram) or leave containers empty
    bool getFillData() const;
    ///sets whether to skip some XML checks and be fast instead
    void setSkipXMLChecks(bool only);
    ///returns whether to skip some XML checks and be fast instead
    bool getSkipXMLChecks() const;

    /// @name sort peaks in spectra / chromatograms by position
    ///sets whether or not to sort peaks in spectra
    void setSortSpectraByMZ(bool sort);
    ///gets whether or not peaks in spectra should be sorted
    bool getSortSpectraByMZ() const;
    ///sets whether or not to sort peaks in chromatograms
    void setSortChromatogramsByRT(bool sort);
    ///gets whether or not peaks in chromatograms should be sorted
    bool getSortChromatogramsByRT() const;

    /**
        @name Precision options

        Note that m/z and RT are controlled with the same flag (for spectra and
        chromatograms) while there is a separate flag for intensity.

        @note This option is ignored if the format does not support multiple precisions
    */
    //@{
    //Sets if mz-data and rt-data should be stored with 32bit or 64bit precision
    void setMz32Bit(bool mz_32_bit);
    //returns @c true, if mz-data and rt-data should be stored with 32bit precision
    bool getMz32Bit() const;
    //Sets if intensity data should be stored with 32bit or 64bit precision
    void setIntensity32Bit(bool int_32_bit);
    //returns @c true, if intensity data should be stored with 32bit precision
    bool getIntensity32Bit() const;
    //@}

    /// Whether to write an index at the end of the file (e.g. indexedmzML file format)
    bool getWriteIndex() const;
    /// Whether to write an index at the end of the file (e.g. indexedmzML file format)
    void setWriteIndex(bool write_index);

    /// Set numpress configuration options for m/z or rt dimension
    MSNumpressCoder::NumpressConfig getNumpressConfigurationMassTime() const;
    /// Get numpress configuration options for m/z or rt dimension
    void setNumpressConfigurationMassTime(MSNumpressCoder::NumpressConfig config);
    /// Set numpress configuration options for intensity dimension
    MSNumpressCoder::NumpressConfig getNumpressConfigurationIntensity() const;
    /// Get numpress configuration options for intensity dimension
    void setNumpressConfigurationIntensity(MSNumpressCoder::NumpressConfig config);
    /// Set numpress configuration options for float data arrays
    MSNumpressCoder::NumpressConfig getNumpressConfigurationFloatDataArray() const;
    /// Get numpress configuration options for float data arrays
    void setNumpressConfigurationFloatDataArray(MSNumpressCoder::NumpressConfig config);

    /**
        @name Data pool size options

        Some file readers and writers can process the data in parallel by
        reading in parts of the file and keeping it in memory and then process
        this partial data in parallel. This parameter specifies how many
        data points (spectra/chromatograms) should be read before parallel
        processing is initiated.
    */
    //@{
    /// Get maximal size of the data pool
    Size getMaxDataPoolSize() const;
    /// Set maximal size of the data pool
    void setMaxDataPoolSize(Size size);
    //@}

    /// [mzML only!] Whether to use the "selected ion m/z" value as the precursor m/z value (alternative: use the "isolation window target m/z" value)
    bool getPrecursorMZSelectedIon() const;

    /// [mzML only!] Set whether to use the "selected ion m/z" value as the precursor m/z value (alternative: use the "isolation window target m/z" value)
    void setPrecursorMZSelectedIon(bool choice);

    /// do these options skip spectra or chromatograms due to RT or MSLevel filters?
    bool hasFilters() const;

    void setSkipChromatograms(bool skip);
    bool getSkipChromatograms() const;

    /// Whether the sampled noise of the spectra is loaded (see setSampledNoise())
    enum class SampledNoise
    {
      FORMAT_DEFAULT, ///< the reader's own default: MzMLFile loads it, FileHandler does not read it from Thermo .raw
      LOAD,           ///< load it (FileHandler reads it from Thermo .raw, too)
      SKIP            ///< do not load it
    };

    /**
        @name Sampled noise of the spectra

        Some spectra carry an independently sampled noise grid: the m/z, the noise amplitude and the baseline
        (PSI-MS MS:1002743 to MS:1002745), e.g. Thermo Orbitrap scans. It is loaded as the spectrum meta values
        "sampled noise m/z array", "sampled noise intensity array" and "sampled noise baseline array" (double lists),
        which IsobaricSpectrumQuantifier uses for the reporter ion signal-to-noise.

        The option is applied while reading: MzMLFile (and FileHandler for mzML) does not decode the noise arrays of
        an mzML with SKIP, and FileHandler reads the noise from a Thermo .raw with LOAD (if OpenMS was built with Thermo
        .raw support; ThermoRawFile::Options::noise_data). Other formats have no sampled noise and ignore the option.
    */
    //@{
    ///sets whether the sampled noise of the spectra is loaded
    void setSampledNoise(SampledNoise sampled_noise);
    ///returns whether the sampled noise of the spectra is loaded
    SampledNoise getSampledNoise() const;
    //@}

private:
    bool metadata_only_ = false;                ///< only load header information, no spectra lists / chromatograms
    bool force_maxquant_compatibility_ = false; ///< for mzXML-writing only: set a fixed vendor (Thermo Scientific), mass analyzer (FTMS)
    bool force_tpp_compatibility_ = false;      ///< for mzML-writing only: work around some bugs in TPP file parsers
    bool write_supplemental_data_ = true;
    bool has_rt_range_ = false;
    bool has_mz_range_ = false;
    bool has_intensity_range_ = false;
    bool has_precursor_mz_range_ = false;
    bool has_im_range_ = false;
    bool mz_32_bit_ = false;
    bool int_32_bit_ = true;
    DRange<1> rt_range_{};
    DRange<1> mz_range_{};
    DRange<1> intensity_range_{};
    DRange<1> precursor_mz_range_{};
    DRange<1> im_range_{};
    std::vector<Int> ms_levels_{};
    std::vector<Int> skip_peaks_ms_levels_{};  ///< MS levels whose spectra are read without peaks
    bool zlib_compression_ = false;
    bool zstd_compression_ = false;
    bool always_append_data_ = false;
    bool skip_xml_checks_ = false;
    bool sort_spectra_by_mz_ = true;
    bool sort_chromatograms_by_rt_ = true;
    bool fill_data_ = true;                     ///< populate spectra/chromatograms with base64 data; spectrum metadata is always loaded
    bool write_index_ = true;
    MSNumpressCoder::NumpressConfig np_config_mz_{};
    MSNumpressCoder::NumpressConfig np_config_int_{};
    MSNumpressCoder::NumpressConfig np_config_fda_{};
    Size maximal_data_pool_size_ = 100;
    bool precursor_mz_selected_ion_ = true;
    bool skip_chromatograms_ = false;
    SampledNoise sampled_noise_ = SampledNoise::FORMAT_DEFAULT;
  };

} // namespace OpenMS

