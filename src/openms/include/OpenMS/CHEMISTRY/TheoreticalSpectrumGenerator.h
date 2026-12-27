// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg, Eugen Netz $
// $Authors: Andreas Bertsch $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/CHEMISTRY/Residue.h>
#include <OpenMS/DATASTRUCTURES/DefaultParamHandler.h>
#include <OpenMS/KERNEL/StandardTypes.h>
#include <OpenMS/METADATA/DataArrays.h>
#include <OpenMS/KERNEL/MSSpectrum.h>

namespace OpenMS
{
  class AASequence;

  /**
      @brief Generates theoretical spectra for peptides with various options

      If the tool parameter add_metainfo is set to true,
      ion names like y8+ or [M-H2O+2H]++ are written as strings in a StringDataArray with the name 
      corresponding to the constant Constants::UserParam::IonNames
      and charges are written as integers in an IntegerDataArray with the name "Charges"
      in the returned PeakSpectrum.

      The getSpectrum function can be called with the same PeakSpectrum multiple times to add additional peaks.
      If the PeakSpectrum already has DataArrays, then the first StringDataArray and the first IntegerDataArray
      are extended. Therefore it is not recommended to add to or change the PeakSpectrum or these DataArrays
      between calls of the getSpectrum function with the same PeakSpectrum.

      The satellite ions d, v and w (add_d_ions, add_v_ions, add_w_ions) lose (part of) the side chain of the residue
      at the cleavage site: d = a + H - loss, v = y - complete side chain, w = z+1 - loss (see
      Residue::getSatelliteLossFormula() and Residue::getVLossFormula()). Residues without such a loss (e.g. Gly, Ala or
      Pro for d and w) or carrying a modification give no peak. A residue-specific terminal modification suppresses
      d1 at the N terminus or v1/w1 at the C terminus. Longer fragments retain the terminal mass shift
      when its composition is known or isotope generation is disabled.
      For Ile and Thr both subtypes are emitted explicitly (da/db and wa/wb). As in mzPAF 1.0.1, 'a' is the
      heavier product. Protein Prospector uses the reverse ordering. The w mass follows z radical minus the
      side-chain loss (see HUPO-PSI/mzPAF issue 22 concerning the hydrogen count). No neutral losses are added
      to satellite ions.

      @note With add_metainfo enabled, the doubly charged wa5 ion is labeled `wa5++`.
            In isotope mode all members of that cluster are labeled `wa5`. Read the charge from
            the "Charges" array in either mode. The corresponding mzPAF ion is `wa5^2` before
            adding any isotope offset.

      @warning Isotope clusters are computed from elemental formulas. A modification specified
               only by its mass contributes no shift to the isotope peaks. For such modifications
               use the non-isotope mode to obtain the monoisotopic m/z.

      @note The generation of neutral loss peaks is very slow in this class.
      Something similar to the neutral loss precalculation used in TheoreticalSpectrumGeneratorXLMS
      should be implemented here as well.

      @htmlinclude OpenMS_TheoreticalSpectrumGenerator.parameters

      @ingroup Chemistry
  */
  class OPENMS_DLLAPI TheoreticalSpectrumGenerator :
    public DefaultParamHandler
  {
    public:

    /** @name Constructors and Destructors
    */
    //@{
    /// default constructor
    TheoreticalSpectrumGenerator();

    /// copy constructor
    TheoreticalSpectrumGenerator(const TheoreticalSpectrumGenerator& source);

    /// destructor
    ~TheoreticalSpectrumGenerator() override;
    //@}

    /// assignment operator
    TheoreticalSpectrumGenerator& operator=(const TheoreticalSpectrumGenerator& tsg);


    /**
     * Generates a simple tandem MS Spectrum,
     * @param[out] spectrum Each peak is only represented as a single m/z value
     * @param[in] peptide The input peptide
     * @param[in] charge The max charge of the peaks
     */
    void getPrefixAndSuffixIonsMZ(std::vector<float>& spectrum, const AASequence& peptide, int charge) const;

    /** @name Acessors
     */
    //@{
    /// Generates a spectrum for a peptide sequence, with the ion types that are set in the tool parameters
    /// If precursor_charge is set to 0 max_charge + 1 will be used.
    /// @throw Exception::InvalidParameter   if precursor_charge < max_charge
    virtual void getSpectrum(PeakSpectrum& spec, const AASequence& peptide, Int min_charge, Int max_charge, Int precursor_charge = 0) const;

    /// Generates a spectrum for a peptide sequence based on activation method and precursor charge.
    /// Activation method 'CID' will generate b- and y-ions, 'HCD' and 'HCID' additionally a-ions.
    /// Activation method 'ECD' or 'ETD' will generate c-, z+1- and z+2-ions.
    /// Activation method 'ETciD' or 'EThcD' will generate a-, b-, c-, x-, y-, z-, z+1- and z+2-ions.
    /// Satellite ions (d, v, w) are never added here; enable them with the add_d_ions, add_v_ions and add_w_ions parameters.
    /// If precursor charge is greater than 2 ions with charge 1 & 2 will be generated, else only ions of charge 1 will appear in the spectrum.
    /// @throw Exception::InvalidParameter   If fragmentation method is anything else than 'CID', 'HCD', 'HCID', 'ECD', 'ETD', 'ETciD' or 'EThcD'.
    static MSSpectrum generateSpectrum(const Precursor::ActivationMethod& fm, const AASequence& seq, int precursor_charge);

    /**
      @brief The peaks of getSpectrum() for scoring: same positions, intensities and order, but no ion names, charges or precursor

      Only for a configuration of plain ion series (no isotopes, losses, internal fragments, precursor, immonium or
      satellite ions; sorted output). Instead of the ion names, @p ion_series receives per peak 0 for an N-terminal (a, b, c) and 1 for a
      C-terminal (x, y, z, z+1, z+2) ion, which is what HyperScore reads from the names.

      @param[out] spectrum Its peaks and data arrays are replaced (the meta data is kept)
      @param[out] ion_series One entry per peak of @p spectrum
      @param[in] peptide The input peptide
      @param[in] min_charge Lowest fragment charge
      @param[in] max_charge Highest fragment charge
      @return false (outputs unspecified) if the configuration is not supported, the peptide has fewer than two residues,
              or an ion series is not ascending in m/z; getSpectrum() is then the way to generate the spectrum
    */
    bool getIonSeriesSpectrum(PeakSpectrum& spectrum, std::vector<uint8_t>& ion_series, const AASequence& peptide, Int min_charge, Int max_charge) const;

    /**
      @brief getIonSeriesSpectrum() that also returns, per peak, the number and the charge of its ion: what getSpectrum()
      writes into the ion names (e.g. 5 for "y5++") and the charge array (2), without the strings.

      @param[out] spectrum Its peaks and data arrays are replaced (the meta data is kept)
      @param[out] ion_series One entry per peak of @p spectrum
      @param[out] ion_ordinals The ordinal of each peak's ion (the number of residues of the fragment)
      @param[out] ion_charges The charge of each peak's ion
      @param[in] peptide The input peptide
      @param[in] min_charge Lowest fragment charge
      @param[in] max_charge Highest fragment charge
      @return as getIonSeriesSpectrum()
    */
    bool getIonSeriesSpectrum(PeakSpectrum& spectrum, std::vector<uint8_t>& ion_series, std::vector<UInt>& ion_ordinals,
                              std::vector<Int>& ion_charges, const AASequence& peptide, Int min_charge, Int max_charge) const;

    /**
      @brief getIonSeriesSpectrum() with ordinals and charges that also returns the ion type of each peak (Residue::AIon,
      BIon, CIon, XIon, YIon, ZIon, Zp1Ion or Zp2Ion): the letter of its ion name, and for z the variant ("z", "z.", "z'").

      @param[out] spectrum Its peaks and data arrays are replaced (the meta data is kept)
      @param[out] ion_series One entry per peak of @p spectrum
      @param[out] ion_ordinals The ordinal of each peak's ion (the number of residues of the fragment)
      @param[out] ion_charges The charge of each peak's ion
      @param[out] ion_types The ion type of each peak's ion
      @param[in] peptide The input peptide
      @param[in] min_charge Lowest fragment charge
      @param[in] max_charge Highest fragment charge
      @return as getIonSeriesSpectrum()
    */
    bool getIonSeriesSpectrum(PeakSpectrum& spectrum, std::vector<uint8_t>& ion_series, std::vector<UInt>& ion_ordinals,
                              std::vector<Int>& ion_charges, std::vector<Residue::ResidueType>& ion_types, const AASequence& peptide,
                              Int min_charge, Int max_charge) const;


    /// overwrite
    void updateMembers_() override;
    //@}

    protected:
    /// getIonSeriesSpectrum(), the ordinals, charges and ion types optional (nullptr: not written)
    bool getIonSeriesSpectrum_(PeakSpectrum& spectrum, std::vector<uint8_t>& ion_series, std::vector<UInt>* ion_ordinals,
                               std::vector<Int>* ion_charges, std::vector<Residue::ResidueType>* ion_types, const AASequence& peptide,
                               Int min_charge, Int max_charge) const;


    /// adds peaks to a spectrum of the given ion-type, peptide, charge, and intensity, also adds charges and ion names to the DataArrays, if the add_metainfo parameter is set to true
    virtual void addPeaks_(PeakSpectrum& spectrum, const AASequence& peptide, DataArrays::StringDataArray& ion_names, DataArrays::IntegerDataArray& charges, MSSpectrum::Chunks& chunks, const Residue::ResidueType res_type, Int charge = 1) const;

    /// adds the precursor peaks to the spectrum, also adds charges and ion names to the DataArrays, if the add_metainfo parameter is set to true
    virtual void addPrecursorPeaks_(PeakSpectrum& spec, const AASequence& peptide, DataArrays::StringDataArray& ion_names, DataArrays::IntegerDataArray& charges, Int charge = 1) const;

    /// Adds the common, most abundant immonium ions to the theoretical spectra if the residue is contained in the peptide sequence, also adds charges and ion names to the DataArrays, if the add_metainfo parameter is set to true
    void addAbundantImmoniumIons_(PeakSpectrum& spec, const AASequence& peptide, DataArrays::StringDataArray& ion_names, DataArrays::IntegerDataArray& charges) const;

    /// helper to add an isotope cluster to a spectrum, also adds charges and ion names to the DataArrays, if the add_metainfo parameter is set to true
    void addIsotopeCluster_(PeakSpectrum& spectrum, const AASequence& ion, DataArrays::StringDataArray& ion_names, DataArrays::IntegerDataArray& charges, const Residue::ResidueType res_type, Int charge, double intensity) const;

    /// addIsotopeCluster_() for an ion given by its formula (as returned by AASequence::getFormula(type, charge)) and name
    void addIsotopeCluster_(PeakSpectrum& spectrum, const EmpiricalFormula& ion_formula, const std::string& ion_name, DataArrays::StringDataArray& ion_names, DataArrays::IntegerDataArray& charges, Int charge, double intensity) const;

    /// adds the peaks of the satellite ion series @p res_type (Residue::DIon, VIon or WIon) for the given charge, also adds charges and ion names to the DataArrays, if the add_metainfo parameter is set to true
    void addSatellitePeaks_(PeakSpectrum& spectrum, const AASequence& peptide, DataArrays::StringDataArray& ion_names, DataArrays::IntegerDataArray& charges, MSSpectrum::Chunks& chunks, const Residue::ResidueType res_type, Int charge) const;

    /// helper to add full neutral loss ladders (for isotope clusters), also adds charges and ion names to the DataArrays, if the add_metainfo parameter is set to true
    void addLosses_(PeakSpectrum& spectrum, const AASequence& ion, DataArrays::StringDataArray& ion_names, DataArrays::IntegerDataArray& charges, double intensity, const Residue::ResidueType res_type, int charge) const;

    /// helper to add full neutral loss ladders (for single peaks), also adds charges and ion names to the DataArrays, if the add_metainfo parameter is set to true
    void addLossesFaster_(PeakSpectrum& spectrum, double mz, const std::set<EmpiricalFormula>& f_losses, int ion_ordinal, DataArrays::StringDataArray& ion_names, DataArrays::IntegerDataArray& charges, const std::map<EmpiricalFormula, std::string>& formula_str_cache, double intensity, const std::string& annotation_prefix_string, bool add_metainfo, int charge) const;

    /// helper for getPrefixAndSuffixIonsMZ. For given Ion-Type and charge calculates a peaks
    static void addPrefixAndSuffixIons_(std::vector<float>& spectrum, const AASequence& peptide, Residue::ResidueType res_type, int charge);
    void addInternalFragmentPeaks_(PeakSpectrum& spectrum,
                                   const AASequence& peptide,
                                   DataArrays::StringDataArray& ion_names,
                                   DataArrays::IntegerDataArray& charges,
                                   MSSpectrum::Chunks& chunks,
                                   const Residue::ResidueType res_type,
                                   Int charge) const;
    bool add_b_ions_;
    bool add_y_ions_;
    bool add_a_ions_;
    bool add_c_ions_;
    bool add_x_ions_;
    bool add_z_ions_;
    bool add_zp1_ions_;
    bool add_zp2_ions_;
    bool add_d_ions_;
    bool add_v_ions_;
    bool add_w_ions_;
    bool add_first_prefix_ion_;
    bool add_losses_;
    bool add_term_losses_;
    bool add_metainfo_;
    bool add_isotopes_;
    bool add_internal_fragments_;
    int isotope_model_ = 0;
    bool add_precursor_peaks_;
    bool add_all_precursor_charges_ ;
    bool add_abundant_immonium_ions_;
    bool sort_by_position_;
    double a_intensity_;
    double b_intensity_;
    double c_intensity_;
    double x_intensity_;
    double y_intensity_;
    double z_intensity_;
    double d_intensity_;
    double v_intensity_;
    double w_intensity_;

    Int max_isotope_;
    double rel_loss_intensity_;
    double max_isotope_probability_;
    double pre_int_;
    double pre_int_H2O_;
    double pre_int_NH3_;
  };
}
