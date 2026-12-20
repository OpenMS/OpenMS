// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Kyowon Jeong, Jihyung Kim $
// $Authors: Kyowon Jeong, Jihyung Kim $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/ANALYSIS/TOPDOWN/FLASHHelperClasses.h>
#include <OpenMS/CONCEPT/HashUtils.h>
#include <OpenMS/DATASTRUCTURES/Matrix.h>

#include <functional>

namespace OpenMS
{
    /**
  @brief  Class describing a deconvolved mass.
     A mass contains multiple (LogMz) peaks of different charges and isotope indices.
     PeakGroup is the set of such peaks representing a single monoisotopic mass.
     PeakGroup also contains features that define the quality of it. It is used for PeakGroupScoring calculation.
     DeconvolvedSpectrum consists of PeakGroups.
  @ingroup Topdown
    */

  class OPENMS_DLLAPI PeakGroup
  {
    typedef FLASHHelperClasses::LogMzPeak LogMzPeak;
    typedef FLASHHelperClasses::PrecalculatedAveragine PrecalculatedAveragine;

  public:
    /// target decoy type of PeakGroup.
    /// This specifies if a PeakGroup is a target (0), noise decoy (1),or signal decoy (2)
    enum TargetDecoyType
    {
      target = 0,
      noise_decoy,
      signal_decoy,
    };


    /**
      @brief The index of the peak of a spectrum nearest to an m/z, the same as MSSpectrum::findNearest, from a grid over the m/z range of the
      spectrum (built once per spectrum) instead of a binary search. Built only for a spectrum whose m/z values are finite and sorted
      (non-decreasing); for any other spectrum it stays unusable, and recruitAllPeaksInSpectrum calls MSSpectrum::findNearest.
    */
    class OPENMS_DLLAPI NearestPeakIndex
    {
    public:
      /// build the grid for @p spec (unusable if @p spec is empty, or its m/z values are not finite and sorted)
      void build(const MSSpectrum& spec);
      /// whether the grid is usable and was built for a spectrum of the size of @p spec (it must have been built for @p spec)
      bool usableFor(const MSSpectrum& spec) const;
      /// the index of the peak of @p spec nearest to @p mz, as spec.findNearest(mz); only if usableFor(spec)
      Size findNearest(const MSSpectrum& spec, double mz) const;

    private:
      Size size_ = 0;
      bool usable_ = false;
      double first_mz_ = 0, last_mz_ = 0, cells_per_mz_ = 0;
      /// per cell: the first peak whose m/z is not below the start of the cell
      std::vector<Size> first_peaks_;
    };

    /// default constructor
    PeakGroup() = default;

    /**
           @brief Constructor specifying charge range
           @param[in] min_abs_charge min Charge
           @param[in] max_abs_charge max Charge
           @param[in] is_positive whether MS is positive mode
    */
    explicit PeakGroup(int min_abs_charge, int max_abs_charge, bool is_positive);

    /// default destructor
    ~PeakGroup() = default;

    /// copy constructor
    PeakGroup(const PeakGroup&) = default;

    /// move constructor
    PeakGroup(PeakGroup&& other) noexcept = default;

    /// comparison operators
    bool operator<(const PeakGroup& a) const;

    bool operator>(const PeakGroup& a) const;

    bool operator==(const PeakGroup& a) const;

    /// assignment operator
    PeakGroup& operator=(const PeakGroup& t) = default;

    /// move assignment (without it std::sort and vector moves deep-copy every peak vector)
    PeakGroup& operator=(PeakGroup&& t) noexcept = default;

    /**
           @brief add monoisotopic indices of peaks by offset and discard negative isotope peaks. Total intensity is also updated
    */
    void updateMonoMassAndIsotopeIntensities(double tol);

    /**
           @brief Update setQscore. Cosine and SNRs are also updated.
           @param[in] noisy_peaks noisy peaks to calculate setQscore
           @param[in] avg precalculated averagine
           @param[in] min_cos the peak groups with cosine score less than this will have setQscore 0.
           @param[in] tol ppm tolerance
           @param[in] is_low_charge if set, charge fit score calculation becomes less stroct
           @param[in] excluded_masses masses to exclude
           @param[in] is_last if this is set, it means that PeakGroupScoring calculation is at its last iteration. More detailed noise power calculation is activated and mono mass is not recalibrated.
           @return returns isotope offset after isotope cosine calculation
      */
    int updateQscore(const std::vector<LogMzPeak>& noisy_peaks, const FLASHHelperClasses::PrecalculatedAveragine& avg, double min_cos,
                     double tol, bool is_low_charge, const std::vector<double>& excluded_masses, bool is_last = false);

    /**
     * @brief given a monoisotopic mass, recruit raw peaks from the raw input spectrum and add to this peakGroup. This is a bit time-consuming and is done for only a small number of selected
     * high-quality peakgroups.
     * @param[in] spec raw spectrum
     * @param[in] tol ppm tolerance
     * @param[in] avg precalculated averagine
     * @param[in] mono_mass monoisotopic mass
     * @param[in] renew_signal_peaks Whether or not the signal peaks should be renewed during recruitment
     * @return returns the noisy peaks for this peakgroup - i.e., the raw peaks within the range of this peakGroup that are not matched to any istope of this peakGroup mass.
     */
    std::vector<LogMzPeak> recruitAllPeaksInSpectrum(const MSSpectrum& spec, double tol, const FLASHHelperClasses::PrecalculatedAveragine& avg, double mono_mass, bool renew_signal_peaks = true);

    /// as above, but writes the noisy peaks into @p noisy_peaks (cleared first) so callers can reuse its capacity. @p log_mzs, if given,
    /// holds the log m/z of every peak of @p spec (FLASHHelperClasses::getLogMz with this group's polarity), computed once per spectrum.
    /// @p nearest_peaks, if given, is a NearestPeakIndex built for @p spec (the first peak of each charge is looked up there)
    void recruitAllPeaksInSpectrum(const MSSpectrum& spec, double tol, const FLASHHelperClasses::PrecalculatedAveragine& avg, double mono_mass,
                                   std::vector<LogMzPeak>& noisy_peaks, bool renew_signal_peaks = true, const std::vector<double>* log_mzs = nullptr,
                                   const NearestPeakIndex* nearest_peaks = nullptr);

    /**
     * @brief Get noisy peaks for this PeakGroup without modifying any state (const-safe).
     * This is a const alternative to recruitAllPeaksInSpectrum(..., false) for use in output/write functions.
     * @param[in] spec raw spectrum
     * @param[in] tol ppm tolerance
     * @param[in] avg precalculated averagine
     * @return returns the noisy peaks - raw peaks within range that don't match the isotope pattern
     */
    std::vector<LogMzPeak> getNoisyPeaks(const MSSpectrum& spec, double tol, const FLASHHelperClasses::PrecalculatedAveragine& avg) const;

    /// set scan number
    void setScanNumber(int scan_number);

    /// set per abs_charge isotope cosine
    void setChargeIsotopeCosine(int abs_charge, float cos);

    /// set min_abs_charge and max_abs_charge charge range
    void setAbsChargeRange(int min_abs_charge, int max_abs_charge);

    /// set isotope cosine score
    void setIsotopeCosine(float cos);

    /// set representative max_snr_abs_charge
    void setRepAbsCharge(int max_snr_abs_charge);

    /// set monoisotopic mass
    void setMonoisotopicMass(double mono_mass);

    /// set Qscore - for FLASHIda log file parsing
    void setQscore(double qscore);

    /// set charge score - for FLASHIda log file parsing
    void setChargeScore(float charge_score);

    /// set average mass ppm error
    void setAvgPPMError(float error);

    /// set SNR manually - for FLASHIda log file parsing
    void setSNR(float snr);

    /// set charge SNR manually - for FLASHIda log file parsing
    void setChargeSNR(int abs_charge, float c_snr);

    /// set if it is targeted
    void setTargeted();

    /// get scan number
    int getScanNumber() const;

    /// get monoisotopic mass
    double getMonoMass() const;

    /// get intensity
    float getIntensity() const;

    /// Returns the intensity of the most intense charge state
    float getMaxChargeIntensity() const;

    /// get per abs_charge SNR
    float getChargeSNR(int abs_charge) const;

    /// get per abs_charge isotope cosine
    float getChargeIsotopeCosine(int abs_charge) const;

    /// get per abs_charge intenstiy
    float getChargeIntensity(int abs_charge) const;

    /// get mz range that results in max setQscore
    std::tuple<double, double> getRepMzRange() const;

    /// get mz range of the charge
    std::tuple<double, double> getMzRange(int abs_charge) const;

    /// get charge range - the actual charge values
    std::tuple<int, int> getAbsChargeRange() const;

    /// get per isotope intensities
    const std::vector<float>& getIsotopeIntensities() const;

    /// get isotopic cosine score
    float getIsotopeCosine() const;

    /// get representative charge (max SNR)
    int getRepAbsCharge() const;

    /// get charge with maximum intensity
    int getMaxIntensityAbsCharge() const;

    /// get all Q scores
    std::unordered_map<int, float> getAllQscores() const;

    /// get best QScore across all charge states
    float getBestQScore() const;

    /// get charge state with best QScore
    int getBestQScoreCharge() const;

    /**
     * @brief Get the one-dimensional quality score for this peak group.
     *
     * The Q-score represents the confidence/quality of the peak group based on
     * isotope pattern matching, charge state consistency, and signal-to-noise ratio.
     *
     * @return Quality score in range [0, 1], where higher values indicate better quality.
     *         Returns 0.0 if the score has not been calculated (default initialization).
     */
    double getQscore() const;

    /**
     * @brief Get the two-dimensional quality score incorporating feature-level information.
     *
     * The 2D Q-score extends the 1D score by incorporating additional dimensions such as
     * retention time consistency, ion mobility correlation, or MS1-MS2 relationship.
     * This score is typically set after feature tracing/grouping across scans.
     *
     * @return The maximum of the 1D Q-score and the 2D Q-score, in range [0, 1].
     *         If the 2D score has not been set (initialized to -1.0), effectively returns
     *         the 1D Q-score.
     */
    double getQscore2D() const;

    /// get total SNR
    float getSNR() const;

    /// get charge score
    float getChargeScore() const;

    /// get average mass ppm error;
    float getAvgPPMError() const;

    /// get average mass ppm error;
    float getAvgDaError() const;

    /// get if it is positive mode
    bool isPositive() const;

    /// get if it is targeted
    bool isTargeted() const;

    /// get the target decoy type of this
    PeakGroup::TargetDecoyType getTargetDecoyType() const;

    /// for this PeakGroup, specify the target decoy type.
    void setTargetDecoyType(PeakGroup::TargetDecoyType index);

    /**
     * Get q value
     */
    float getQvalue() const;

    /**
     * set peakGroup q value
     */
    void setQvalue(double q);

    /// set distance between consecutive isotopes
    void setIsotopeDaDistance(double d);

    /// get distance between consecutive isotopes
    double getIsotopeDaDistance() const;

    /**
     * @brief set the detection limit of the spectrum in which this peak group is scored: the intensity of the weakest peak of that spectrum.
     * Noise below it cannot be observed, so it floors the per-charge noise power when the charge range is determined (updateChargeRange_).
     * @param[in] intensity detection limit. 0 (default) keeps the former unit-less floor of 1
     */
    void setDetectionLimit(float intensity);

    /**
     * For a precursor peak group: set the bounds of its isolation window, i.e., the heaviest mass and the highest charge (at which the
     * window holds a peak of the mass) among all the target masses in the window
     * @param[in] max_mass the heaviest mass in the window
     * @param[in] max_charge the highest charge in the window
     */
    void setWindowBounds(double max_mass, int max_charge);

    /// get the heaviest mass in the isolation window of this precursor peak group (0 if not set)
    double getWindowMaxMass() const;

    /// get the highest charge in the isolation window of this precursor peak group (0 if not set)
    int getWindowMaxCharge() const;

    /// set if the MSn spectrum of this precursor peak group is deconvolved within the window bounds (the maximum mass and charge over all
    /// the masses in the isolation window) instead of the bounds of this mass alone
    void setUseWindowBounds(bool use);

    /// get if the MSn spectrum of this precursor peak group is deconvolved within the window bounds
    bool useWindowBounds() const;

    /// get minimum neagative isotope index
    int getMinNegativeIsotopeIndex() const;

    /// set index of this peak group
    void setIndex(uint i);

    /**
     * @brief Set the two-dimensional quality score for this peak group.
     *
     * The 2D Q-score incorporates feature-level information such as retention time
     * consistency or ion mobility correlation across multiple scans.
     *
     * @param[in] fqscore The 2D quality score to set, typically in range [0, 1].
     */
    void setQscore2D(double fqscore);

    /**
     * @brief Set the feature index for this peak group.
     *
     * Associates this peak group with a feature (traced isotope pattern across scans).
     *
     * @param[in] findex The feature index to assign to this peak group.
     */
    void setFeatureIndex(uint findex);

    /// get index of this peak group
    uint getIndex() const;
    /**
     * @brief Get the feature index associated with this peak group.
     *
     * The feature index identifies which traced feature (isotope pattern across
     * multiple scans) this peak group belongs to.
     *
     * @return The feature index. Returns 0 if no feature has been assigned
     *         (default initialization).
     */
    uint getFeatureIndex() const;

    /// iterators for the signal LogMz peaks in this PeakGroup
    std::vector<FLASHHelperClasses::LogMzPeak>::const_iterator begin() const noexcept;
    std::vector<FLASHHelperClasses::LogMzPeak>::const_iterator end() const noexcept;

    std::vector<FLASHHelperClasses::LogMzPeak>::iterator begin() noexcept;
    std::vector<FLASHHelperClasses::LogMzPeak>::iterator end() noexcept;

    const FLASHHelperClasses::LogMzPeak& operator[](Size i) const;

    /**
     * @brief Get mass errors for each isotope index in this peak group.
     *
     * Calculates the average mass error for peaks at each isotope index,
     * comparing observed masses to theoretical masses from the averagine model.
     *
     * @param[in] ppm If true (default), returns errors in parts-per-million (ppm).
     *            If false, returns errors in Daltons (Da).
     * @return Vector of average mass errors, one per unique isotope index present
     *         in the peak group. Returns an empty vector if no peaks are present.
     */
    std::vector<float> getMassErrors(bool ppm = true) const;

    /// vector operators for the LogMzPeaks in this PeakGroup
    void push_back(const FLASHHelperClasses::LogMzPeak& pg);
    FLASHHelperClasses::LogMzPeak& back();
    Size size() const noexcept;

    void reserve(Size n);
    bool empty() const;
    void swap(std::vector<FLASHHelperClasses::LogMzPeak>& x);
    void sort();

  private:
    /// the per-charge noise powers of the last scoring iteration, computed when first needed (defined in PeakGroup.cpp)
    struct ChargeNoise_;

    /// update chargefit score and also update per charge intensities here.
    void updateChargeFitScoreAndChargeIntensities_(bool is_low_charge);
    /// update avg ppm error
    void updateAvgMassError_();
    /// average absolute per-isotope mass error (same arithmetic as averaging getMassErrors(ppm))
    float averageAbsMassError_(bool ppm) const;
    /// sort peaks, skipping std::sort when already strictly increasing
    void sortPeaks_();
    /// update avg Da error
    float getPPMError_(const LogMzPeak& p) const;
    /// get Da error of a logMzPeak from the closest isotope
    float getDaError_(const LogMzPeak& p) const;
    /// using signal and total (signal + noise) power, update SNR value. @p lazy_noise: see updatePerChargeInformation_
    void updateSNR_(float mul_factor, ChargeNoise_* lazy_noise = nullptr);
    /// clear peaks
    void clear_();
    /// calculate per isotope intensities. When abs_charge == 0, all peaks are considered
    void getPerIsotopeIntensities_(std::vector<float>& intensities, int& min_isotope_index, int& max_isotope_index, int abs_charge, int min_negative_isotope_index, double tol);
      /// update per charge intensities, noise power, and squared intensities. used for SNR estimation
    /// (with @p is_last and @p lazy_noise, the per-charge noise powers are left to chargeNoisePower_, computed when first read)
    void updatePerChargeInformation_(const std::vector<LogMzPeak>& noisy_peaks, double tol, bool is_last, ChargeNoise_* lazy_noise = nullptr);
    /// update the charge range using the calculated per charge information (per charge SNR with the noise power floored by the detection limit)
    void updateChargeRange_(ChargeNoise_* lazy_noise = nullptr);
    /// the noise power of charge @p z (per_charge_noise_pwr_), first computed here if it is left to @p lazy_noise
    float chargeNoisePower_(int z, ChargeNoise_* lazy_noise);
    /// update per charge cosine values
    void updatePerChargeCos_(const FLASHHelperClasses::PrecalculatedAveragine& avg, double tol);

    /**
     * calculate noisy peak power. The goal of this function is to group noisy peaks that are possibly from the same molecule and sum their intensities before calculate power
     * @param[in] noisy_peaks noisy peaks to calculate power
     * @param[in] signal_peaks signal peaks of this peak group
     * @param[in] charge_count number of charges in the charge range (limits the number of noisy peaks when z is 0)
     * @param[in] z charge (0: all charges)
     * @param[in] tol ppm tolerance
     * @return calculated noise power
     */
    float getNoisePeakPower_(const std::vector<LogMzPeak>& noisy_peaks, const std::vector<LogMzPeak>& signal_peaks, int charge_count, int z, double tol) const;

    /// log Mz peaks
    std::vector<FLASHHelperClasses::LogMzPeak> logMzpeaks_;
    /// negative isotope index peaks
    std::vector<FLASHHelperClasses::LogMzPeak> negative_iso_peaks_;
    /// per charge summed signal squared, noise pwr, SNR, isotope cosine, and intensity vectors
    std::vector<float> per_charge_sum_signal_squared_;
    std::vector<float> per_charge_noise_pwr_;
    std::vector<float> per_charge_cos_;
    std::vector<float> per_charge_int_;
    std::vector<float> per_charge_snr_;
    /// per isotope intensity.
    std::vector<float> per_isotope_int_;
    /// charge range
    int min_abs_charge_ = 0, max_abs_charge_ = -1;
    /// peak group index
    uint index_ = 0;
    /// feature index in which this peak group is included. 0 if not included in any feature
    uint findex_ = 0;
    /// scan number
    int scan_number_ = 0;
    /// is positive or not
    bool is_positive_ = false;
    /// if this peak group has been targeted
    bool is_targeted_ = false;
    /// monoisotopic mass
    double monoisotopic_mass_ = -1.0;
    /// summed intensity
    float intensity_ = 0.f;
    /// index to specify if this peak_group is a target, a noise, or a signal decoy.
    PeakGroup::TargetDecoyType target_decoy_type_ = target;
    /// up to which negative isotope index should be considered for isotope pattern matching.
    /// By considering negative isotopes, one can reduce isotope index error.
    int min_negative_isotope_index_ = -1;

    /// distance between consecutive isotopes. Can be different for decoys
    double iso_da_distance_ = Constants::ISOTOPE_MASSDIFF_55K_U;
    /// detection limit (intensity of the weakest peak) of the spectrum in which this peak group is scored. Floors the per-charge noise power
    float detection_limit_ = 0.f;
    /// scoring variables
    /// the charge for which the charge SNR is maximized
    int max_snr_abs_charge_ = -1;
    /// cosine score between averagine and the observed isotope pattern
    float isotope_cosine_score_ = 0.f;
    /// for a precursor peak group, the heaviest mass and the highest charge among all the target masses in its isolation window
    double window_max_mass_ = 0;
    int window_max_charge_ = 0;
    /// if the MSn spectrum is deconvolved within the window bounds instead of the bounds of this mass
    bool use_window_bounds_ = false;
    /// charge fit score
    float charge_score_ = 0.f;
    /// quality score
    double qscore_ = .0;
    std::unordered_map<int, float>  qscores_;
    /// quality score when considering correlation between masses within the same feature.
    double qscore2D_ = -1.0f;
    float avg_ppm_error_ = 0.f;
    float avg_da_error_ = 0.f;
    /// total SNR
    float snr_ = 0.f;
    /// q value, only active when FDR report is activated.
    float qvalue_ = 1.f;
  };
} // namespace OpenMS

namespace std
{
  /// std::hash specialization for OpenMS::PeakGroup
  /// Hashes all fields used in operator== (monoisotopic mass and intensity)
  template<>
  struct hash<OpenMS::PeakGroup>
  {
    std::size_t operator()(const OpenMS::PeakGroup& pg) const noexcept
    {
      std::size_t seed = OpenMS::hash_float(pg.getMonoMass());
      OpenMS::hash_combine(seed, OpenMS::hash_float(pg.getIntensity()));
      return seed;
    }
  };
} // namespace std