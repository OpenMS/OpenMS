// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Marc Sturm $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/CONCEPT/Types.h>
#include <OpenMS/CONCEPT/HashUtils.h>
#include <OpenMS/METADATA/MetaInfoInterface.h>
#include <OpenMS/DATASTRUCTURES/TypeAliases.h>

#include <functional>

namespace OpenMS
{
  /**
      @brief Description of a mass analyzer (part of a MS Instrument)

      @ingroup Metadata
  */
  class OPENMS_DLLAPI MassAnalyzer :
    public MetaInfoInterface
  {
public:
    /// analyzer type
    enum class AnalyzerType
    {
      ANALYZERNULL,                 ///< Unknown
      QUADRUPOLE,                   ///< Quadrupole
      PAULIONTRAP,                  ///< Quadrupole ion trap / Paul ion trap
      RADIALEJECTIONLINEARIONTRAP,  ///< Radial ejection linear ion trap
      AXIALEJECTIONLINEARIONTRAP,   ///< Axial ejection linear ion trap
      TOF,                          ///< Time-of-flight
      SECTOR,                       ///< Magnetic sector
      FOURIERTRANSFORM,             ///< Fourier transform ion cyclotron resonance mass spectrometer
      IONSTORAGE,                   ///< Ion storage
      ESA,                          ///< Electrostatic energy analyzer
      IT,                           ///< Ion trap
      SWIFT,                        ///< Stored waveform inverse fourier transform
      CYCLOTRON,                    ///< Cyclotron
      ORBITRAP,                     ///< Orbitrap
      LIT,                          ///< Linear ion trap
      SIZE_OF_ANALYZERTYPE
    };
    /// Names of the analyzer types
    static const std::string NamesOfAnalyzerType[static_cast<size_t>(AnalyzerType::SIZE_OF_ANALYZERTYPE)];

    /**
        @brief resolution method

        Which of the available standard measures is used to define whether two peaks are separate
    */
    enum class ResolutionMethod
    {
      RESMETHNULL,                  ///< Unknown
      FWHM,                         ///< Full width at half max
      TENPERCENTVALLEY,             ///< Ten percent valley
      BASELINE,                     ///< Baseline
      SIZE_OF_RESOLUTIONMETHOD
    };
    /// Names of resolution methods
    static const std::string NamesOfResolutionMethod[static_cast<size_t>(ResolutionMethod::SIZE_OF_RESOLUTIONMETHOD)];

    /// Resolution type
    enum class ResolutionType
    {
      RESTYPENULL,              ///< Unknown
      CONSTANT,                 ///< Constant
      PROPORTIONAL,             ///< Proportional
      SIZE_OF_RESOLUTIONTYPE
    };
    /// Names of resolution type
    static const std::string NamesOfResolutionType[static_cast<size_t>(ResolutionType::SIZE_OF_RESOLUTIONTYPE)];

    /// direction of scanning
    enum class ScanDirection
    {
      SCANDIRNULL,              ///< Unknown
      UP,                       ///< Up
      DOWN,                     ///< Down
      SIZE_OF_SCANDIRECTION
    };
    /// Names of direction of scanning
    static const std::string NamesOfScanDirection[static_cast<size_t>(ScanDirection::SIZE_OF_SCANDIRECTION)];

    ///Scan law
    enum class ScanLaw
    {
      SCANLAWNULL,              ///< Unknown
      EXPONENTIAL,              ///< Unknown
      LINEAR,                   ///< Linear
      QUADRATIC,                ///< Quadratic
      SIZE_OF_SCANLAW
    };
    /// Names of scan laws
    static const std::string NamesOfScanLaw[static_cast<size_t>(ScanLaw::SIZE_OF_SCANLAW)];

    ///Reflectron state
    enum class ReflectronState
    {
      REFLSTATENULL,            ///< Unknown
      ON,                       ///< On
      OFF,                      ///< Off
      NONE,                     ///< None
      SIZE_OF_REFLECTRONSTATE
    };
    /// Names of reflectron states
    static const std::string NamesOfReflectronState[static_cast<size_t>(ReflectronState::SIZE_OF_REFLECTRONSTATE)];

    /**
     @brief Returns all analyzer type names known to OpenMS

     @return List of all analyzer type names
    */
    static StringList getAllNamesOfAnalyzerType();

    /**
     @brief Returns all resolution method names known to OpenMS

     @return List of all resolution method names
    */
    static StringList getAllNamesOfResolutionMethod();

    /**
     @brief Returns all resolution type names known to OpenMS

     @return List of all resolution type names
    */
    static StringList getAllNamesOfResolutionType();

    /**
     @brief Returns all scan direction names known to OpenMS

     @return List of all scan direction names
    */
    static StringList getAllNamesOfScanDirection();

    /**
     @brief Returns all scan law names known to OpenMS

     @return List of all scan law names
    */
    static StringList getAllNamesOfScanLaw();

    /**
     @brief Returns all reflectron state names known to OpenMS

     @return List of all reflectron state names
    */
    static StringList getAllNamesOfReflectronState();

    /**
     @brief Convert an AnalyzerType enum to its string representation

     @param[in] type The analyzer type enum value to convert
     @return Reference to the string representation
     @throws Exception::InvalidValue if @p type is SIZE_OF_ANALYZERTYPE
    */
    static const std::string& analyzerTypeToString(AnalyzerType type);

    /**
     @brief Convert a string to an AnalyzerType enum

     @param[in] name The string name to convert
     @return The corresponding AnalyzerType enum value
     @throws Exception::InvalidValue if @p name is not found in NamesOfAnalyzerType[]
    */
    static AnalyzerType toAnalyzerType(const std::string& name);

    /**
     @brief Convert a ResolutionMethod enum to its string representation

     @param[in] method The resolution method enum value to convert
     @return Reference to the string representation
     @throws Exception::InvalidValue if @p method is SIZE_OF_RESOLUTIONMETHOD
    */
    static const std::string& resolutionMethodToString(ResolutionMethod method);

    /**
     @brief Convert a string to a ResolutionMethod enum

     @param[in] name The string name to convert
     @return The corresponding ResolutionMethod enum value
     @throws Exception::InvalidValue if @p name is not found in NamesOfResolutionMethod[]
    */
    static ResolutionMethod toResolutionMethod(const std::string& name);

    /**
     @brief Convert a ResolutionType enum to its string representation

     @param[in] type The resolution type enum value to convert
     @return Reference to the string representation
     @throws Exception::InvalidValue if @p type is SIZE_OF_RESOLUTIONTYPE
    */
    static const std::string& resolutionTypeToString(ResolutionType type);

    /**
     @brief Convert a string to a ResolutionType enum

     @param[in] name The string name to convert
     @return The corresponding ResolutionType enum value
     @throws Exception::InvalidValue if @p name is not found in NamesOfResolutionType[]
    */
    static ResolutionType toResolutionType(const std::string& name);

    /**
     @brief Convert a ScanDirection enum to its string representation

     @param[in] direction The scan direction enum value to convert
     @return Reference to the string representation
     @throws Exception::InvalidValue if @p direction is SIZE_OF_SCANDIRECTION
    */
    static const std::string& scanDirectionToString(ScanDirection direction);

    /**
     @brief Convert a string to a ScanDirection enum

     @param[in] name The string name to convert
     @return The corresponding ScanDirection enum value
     @throws Exception::InvalidValue if @p name is not found in NamesOfScanDirection[]
    */
    static ScanDirection toScanDirection(const std::string& name);

    /**
     @brief Convert a ScanLaw enum to its string representation

     @param[in] law The scan law enum value to convert
     @return Reference to the string representation
     @throws Exception::InvalidValue if @p law is SIZE_OF_SCANLAW
    */
    static const std::string& scanLawToString(ScanLaw law);

    /**
     @brief Convert a string to a ScanLaw enum

     @param[in] name The string name to convert
     @return The corresponding ScanLaw enum value
     @throws Exception::InvalidValue if @p name is not found in NamesOfScanLaw[]
    */
    static ScanLaw toScanLaw(const std::string& name);

    /**
     @brief Convert a ReflectronState enum to its string representation

     @param[in] state The reflectron state enum value to convert
     @return Reference to the string representation
     @throws Exception::InvalidValue if @p state is SIZE_OF_REFLECTRONSTATE
    */
    static const std::string& reflectronStateToString(ReflectronState state);

    /**
     @brief Convert a string to a ReflectronState enum

     @param[in] name The string name to convert
     @return The corresponding ReflectronState enum value
     @throws Exception::InvalidValue if @p name is not found in NamesOfReflectronState[]
    */
    static ReflectronState toReflectronState(const std::string& name);

    /// Constructor
    MassAnalyzer();
    /// Copy constructor
    MassAnalyzer(const MassAnalyzer &) = default;
    /// Move constructor
    MassAnalyzer(MassAnalyzer&&) = default;
    /// Destructor
    ~MassAnalyzer();

    /// Assignment operator
    MassAnalyzer & operator=(const MassAnalyzer&) = default;
    /// Move assignment operator
    MassAnalyzer& operator=(MassAnalyzer&&) & = default;

    /// Equality operator
    bool operator==(const MassAnalyzer & rhs) const;
    /// Equality operator
    bool operator!=(const MassAnalyzer & rhs) const;

    /// returns the analyzer type
    AnalyzerType getType() const;
    /// sets the analyzer type
    void setType(AnalyzerType type);

    /// returns the method used for determination of the resolution
    ResolutionMethod getResolutionMethod() const;
    /// sets the method used for determination of the resolution
    void setResolutionMethod(ResolutionMethod resolution_method);

    /// returns the resolution type
    ResolutionType getResolutionType() const;
    /// sets the resolution type
    void setResolutionType(ResolutionType resolution_type);

    /// returns the direction of scanning
    ScanDirection getScanDirection() const;
    /// sets the direction of scanning
    void setScanDirection(ScanDirection scan_direction);

    /// returns the scan law
    ScanLaw getScanLaw() const;
    /// sets the scan law
    void setScanLaw(ScanLaw scan_law);

    /// returns the reflectron state (for TOF)
    ReflectronState getReflectronState() const;
    /// sets the reflectron state (for TOF)
    void setReflectronState(ReflectronState reflecton_state);

    /**
        @brief returns the resolution

        The maximum m/z value at which two peaks can be resolved, according to one of the standard measures
    */
    double getResolution() const;
    /// sets the resolution
    void setResolution(double resolution);

    /// returns the mass accuracy i.e. how much the theoretical mass may differ from the measured mass (in ppm)
    double getAccuracy() const;
    /// sets the accuracy  i.e. how much the theoretical mass may differ from the measured mass  (in ppm)
    void setAccuracy(double accuracy);

    /// returns the scan rate (in s)
    double getScanRate() const;
    /// sets the scan rate (in s)
    void setScanRate(double scan_rate);

    /// returns the scan time for a single scan (in s)
    double getScanTime() const;
    /// sets the scan time for a single scan (in s)
    void setScanTime(double scan_time);

    /// returns the path length for a TOF mass analyzer (in meter)
    double getTOFTotalPathLength() const;
    /// sets the path length for a TOF mass analyzer (in meter)
    void setTOFTotalPathLength(double TOF_total_path_length);

    /// returns the isolation width i.e. in which m/z range the precursor ion is selected for MS to the n (in m/z)
    double getIsolationWidth() const;
    /// sets the isolation width i.e. in which m/z range the precursor ion is selected for MS to the n (in m/z)
    void setIsolationWidth(double isolation_width);

    /// returns the final MS exponent
    Int getFinalMSExponent() const;
    /// sets the final MS exponent
    void setFinalMSExponent(Int final_MS_exponent);

    /// returns the strength of the magnetic field (in T)
    double getMagneticFieldStrength() const;
    /// sets the strength of the magnetic field (in T)
    void setMagneticFieldStrength(double magnetic_field_strength);

    /**
        @brief returns the position of this part in the whole Instrument.

        Order can be ignored, as long the instrument has this default setup:
        - one ion source
        - one or many mass analyzers
        - one ion detector

        For more complex instruments, the order should be defined.
    */
    Int getOrder() const;
    /// sets the order
    void setOrder(Int order);

protected:
    AnalyzerType type_;
    ResolutionMethod resolution_method_;
    ResolutionType resolution_type_;
    ScanDirection scan_direction_;
    ScanLaw scan_law_;
    ReflectronState reflectron_state_;
    double resolution_;
    double accuracy_;
    double scan_rate_;
    double scan_time_;
    double TOF_total_path_length_;
    double isolation_width_;
    Int final_MS_exponent_;
    double magnetic_field_strength_;
    Int order_;
  };
} // namespace OpenMS

namespace std
{
  /**
   * @brief Hash function for OpenMS::MassAnalyzer.
   *
   * Computes a hash based on all fields compared in operator==:
   * - All enum fields (type, resolution_method, resolution_type, scan_direction, scan_law, reflectron_state)
   * - All double fields (resolution, accuracy, scan_rate, scan_time, TOF_total_path_length, isolation_width, magnetic_field_strength)
   * - All integer fields (final_MS_exponent, order)
   *
   * @note MetaInfoInterface is included in operator== but excluded from hash computation
   *       since meta info is typically auxiliary data that varies frequently. This satisfies
   *       the hash contract: if hash(a) != hash(b), then a != b. The reverse implication
   *       (equal hashes imply equal objects) is not required for hash functions.
   */
  template<>
  struct hash<OpenMS::MassAnalyzer>
  {
    std::size_t operator()(const OpenMS::MassAnalyzer& ma) const noexcept
    {
      std::size_t seed = 0;

      // Hash enum fields (cast to underlying integer type)
      OpenMS::hash_combine(seed, OpenMS::hash_int(static_cast<int>(ma.getType())));
      OpenMS::hash_combine(seed, OpenMS::hash_int(static_cast<int>(ma.getResolutionMethod())));
      OpenMS::hash_combine(seed, OpenMS::hash_int(static_cast<int>(ma.getResolutionType())));
      OpenMS::hash_combine(seed, OpenMS::hash_int(static_cast<int>(ma.getScanDirection())));
      OpenMS::hash_combine(seed, OpenMS::hash_int(static_cast<int>(ma.getScanLaw())));
      OpenMS::hash_combine(seed, OpenMS::hash_int(static_cast<int>(ma.getReflectronState())));

      // Hash double fields
      OpenMS::hash_combine(seed, OpenMS::hash_float(ma.getResolution()));
      OpenMS::hash_combine(seed, OpenMS::hash_float(ma.getAccuracy()));
      OpenMS::hash_combine(seed, OpenMS::hash_float(ma.getScanRate()));
      OpenMS::hash_combine(seed, OpenMS::hash_float(ma.getScanTime()));
      OpenMS::hash_combine(seed, OpenMS::hash_float(ma.getTOFTotalPathLength()));
      OpenMS::hash_combine(seed, OpenMS::hash_float(ma.getIsolationWidth()));
      OpenMS::hash_combine(seed, OpenMS::hash_float(ma.getMagneticFieldStrength()));

      // Hash integer fields
      OpenMS::hash_combine(seed, OpenMS::hash_int(ma.getFinalMSExponent()));
      OpenMS::hash_combine(seed, OpenMS::hash_int(ma.getOrder()));

      return seed;
    }
  };
} // namespace std

