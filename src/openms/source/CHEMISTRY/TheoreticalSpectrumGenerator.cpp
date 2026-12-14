// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg, Eugen Netz $
// $Authors: Andreas Bertsch $
// --------------------------------------------------------------------------

#include <OpenMS/CHEMISTRY/TheoreticalSpectrumGenerator.h>
#include "SatelliteIonHelpers.h"

#include <OpenMS/CHEMISTRY/ISOTOPEDISTRIBUTION/CoarseIsotopePatternGenerator.h>
#include <OpenMS/CHEMISTRY/ISOTOPEDISTRIBUTION/FineIsotopePatternGenerator.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/CHEMISTRY/ResidueDB.h>
#include <OpenMS/KERNEL/MSSpectrum.h>
#include <OpenMS/CONCEPT/RAIICleanup.h>

#include <array>

using namespace std;

namespace OpenMS
{
  namespace
  {
    /// A side-chain loss of a satellite ion: its mzPAF subtype label, formula and monoisotopic mass
    struct SatelliteLoss
    {
      std::string label; ///< 'a' or 'b' for the two d and w ions of Ile and Thr ('a' is the heavier ion), else empty
      EmpiricalFormula formula;
      double mass;
    };
    using SatelliteLosses = std::vector<SatelliteLoss>;

    /// The losses of a cleavage residue: none (no peak), one, or for the d and w ions of Ile and Thr two
    SatelliteLosses computeSatelliteLosses(const Residue& residue, bool v_ion)
    {
      SatelliteLosses out;
      if (v_ion)
      {
        if (residue.hasVLoss())
        {
          const EmpiricalFormula loss = residue.getVLossFormula();
          out.push_back({"", loss, loss.getMonoWeight()});
        }
        return out;
      }
      if (!residue.hasSatelliteLoss()) return out;
      const EmpiricalFormula loss_a = residue.getSatelliteLossFormula('a');
      const EmpiricalFormula loss_b = residue.getSatelliteLossFormula('b');
      if (loss_a == loss_b)
      {
        out.push_back({"", loss_a, loss_a.getMonoWeight()});
      }
      else
      {
        out.push_back({"a", loss_a, loss_a.getMonoWeight()});
        out.push_back({"b", loss_b, loss_b.getMonoWeight()});
      }
      return out;
    }

    /// The losses of a cleavage residue, computed once for the unmodified residues of ResidueDB (the residues of
    /// unmodified positions in an AASequence) and on the fly, into @p scratch, for any other residue
    const SatelliteLosses& satelliteLosses(const Residue& residue, bool v_ion, SatelliteLosses& scratch)
    {
      struct Entry
      {
        const Residue* residue = nullptr;
        SatelliteLosses d_w;
        SatelliteLosses v;
      };
      static const std::array<Entry, 128> cache = []
      {
        std::array<Entry, 128> entries;
        const ResidueDB* db = ResidueDB::getInstance();
        for (unsigned char code = 1; code < 128; ++code)
        {
          const Residue* r = db->getResidue(code);
          if (r != nullptr) entries[code] = {r, computeSatelliteLosses(*r, false), computeSatelliteLosses(*r, true)};
        }
        return entries;
      }();
      const std::string& code = residue.getOneLetterCode();
      const unsigned char key = code.empty() ? 0 : static_cast<unsigned char>(code[0]);
      if (key < 128 && cache[key].residue == &residue) return v_ion ? cache[key].v : cache[key].d_w;
      scratch = computeSatelliteLosses(residue, v_ion); // modified or user-defined residue
      return scratch;
    }

    /// m/z of an isotope peak of an ion with @p charge protons, whose isotope distribution was computed from the
    /// neutral sum formula including @p charge H atoms: the electrons of these H atoms are not part of the ion.
    /// (Matches the non-isotope path, which adds protons via getMonoWeight(type, charge).)
    double isotopeMZ_(double mass_with_h_atoms, int charge)
    {
      return (mass_with_h_atoms - charge * Constants::ELECTRON_MASS_U) / charge;
    }
  }

  TheoreticalSpectrumGenerator::TheoreticalSpectrumGenerator() :
    DefaultParamHandler("TheoreticalSpectrumGenerator")
  {
    defaults_.setValue("isotope_model", "none", "Model to use for isotopic peaks ('none' means no isotopic peaks are added, 'coarse' adds isotopic peaks in unit mass distance, 'fine' uses the hyperfine isotopic generator to add accurate isotopic peaks. Note that adding isotopic peaks is very slow.");
    defaults_.setValidStrings("isotope_model", {"none","coarse","fine"});

    defaults_.setValue("max_isotope", 2, "Defines the maximal isotopic peak which is added if 'isotope_model' is 'coarse'");
    defaults_.setValue("max_isotope_probability", 0.05, "Defines the maximal isotopic probability to cover if 'isotope_model' is 'fine'");

    defaults_.setValue("add_metainfo", "false", "Adds the type of peaks as metainfo to the peaks, like y8+, [M-H2O+2H]++");
    defaults_.setValidStrings("add_metainfo", {"true","false"});

    defaults_.setValue("add_losses", "false", "Adds common losses to those ion expect to have them, only water and ammonia loss is considered");
    defaults_.setValidStrings("add_losses", {"true","false"});

    defaults_.setValue("add_term_losses", "false", "Adds common N- and C-term losses (only if add_losses=true and isotope_model=none), only water and ammonia loss is considered.");
    defaults_.setValidStrings("add_term_losses", {"true","false"});

    defaults_.setValue("add_internal_fragments", "false", "Add b and a type fragments from internal cleavage events.");
    defaults_.setValidStrings("add_internal_fragments", {"true","false"});

    defaults_.setValue("sort_by_position", "true", "Sort output by position");
    defaults_.setValidStrings("sort_by_position", {"true","false"});

    defaults_.setValue("add_precursor_peaks", "false", "Adds peaks of the unfragmented precursor ion to the spectrum");
    defaults_.setValidStrings("add_precursor_peaks", {"true","false"});

    defaults_.setValue("add_all_precursor_charges", "false", "Adds precursor peaks with all charges in the given range");
    defaults_.setValidStrings("add_all_precursor_charges", {"true","false"});

    defaults_.setValue("add_abundant_immonium_ions", "false", "Add most abundant immonium ions (for Proline, Cystein, Iso/Leucine, Histidin, Phenylalanin, Tyrosine, Tryptophan)");
    defaults_.setValidStrings("add_abundant_immonium_ions", {"true","false"});

    defaults_.setValue("add_first_prefix_ion", "false", "If set to true e.g. b1 ions are added");
    defaults_.setValidStrings("add_first_prefix_ion", {"true","false"});

    defaults_.setValue("add_y_ions", "true", "Add peaks of y-ions to the spectrum");
    defaults_.setValidStrings("add_y_ions", {"true","false"});

    defaults_.setValue("add_b_ions", "true", "Add peaks of b-ions to the spectrum");
    defaults_.setValidStrings("add_b_ions", {"true","false"});

    defaults_.setValue("add_a_ions", "false", "Add peaks of a-ions to the spectrum");
    defaults_.setValidStrings("add_a_ions", {"true","false"});

    defaults_.setValue("add_c_ions", "false", "Add peaks of c-ions to the spectrum");
    defaults_.setValidStrings("add_c_ions", {"true","false"});

    defaults_.setValue("add_x_ions", "false", "Add peaks of  x-ions to the spectrum");
    defaults_.setValidStrings("add_x_ions", {"true","false"});

    defaults_.setValue("add_z_ions", "false", "Add peaks of z-ions to the spectrum (sometimes observed in CID and for some AAs in ExD due to H abstraction)");
    defaults_.setValidStrings("add_z_ions", {"true","false"});

    defaults_.setValue("add_zp1_ions", "false", "Add peaks of z+1-radical cations (also [z+H]*^{+} or simply z*) to the spectrum (often observed in ExD)");
    defaults_.setValidStrings("add_zp1_ions", {"true","false"});

    defaults_.setValue("add_zp2_ions", "false", "Add peaks of z+2-radical cations (also [z+2H]*^{2+} or simply z') to the spectrum (often observed in ExD esp. with higher precursor charges >3 and smaller z-ions.)");
    defaults_.setValidStrings("add_zp2_ions", {"true","false"});

    // satellite ions: side-chain losses at the residue of the cleavage site
    defaults_.setValue("add_d_ions", "false", "Add peaks of d-ions to the spectrum: a-ions plus H minus a partial side-chain loss from their C-terminal residue (seen e.g. in EThcD, HECD, EAD and UVPD). Ile and Thr give two d-ions each (da and db).");
    defaults_.setValidStrings("add_d_ions", {"true","false"});

    defaults_.setValue("add_v_ions", "false", "Add peaks of v-ions to the spectrum: y-ions with complete loss of the side chain of their N-terminal residue (seen e.g. in high-energy CID and UVPD)");
    defaults_.setValidStrings("add_v_ions", {"true","false"});

    defaults_.setValue("add_w_ions", "false", "Add peaks of w-ions to the spectrum: z+1-ions with partial loss of the side chain of their N-terminal residue (seen e.g. in ETD, ECD, EThcD and EAD; they distinguish Leu from Ile). Ile and Thr give two w-ions each (wa and wb).");
    defaults_.setValidStrings("add_w_ions", {"true","false"});

    // intensity options of the ions
    defaults_.setValue("y_intensity", 1.0, "Intensity of the y-ions");
    defaults_.setMinFloat("y_intensity", 0.0);
    defaults_.setValue("b_intensity", 1.0, "Intensity of the b-ions");
    defaults_.setMinFloat("b_intensity", 0.0);
    defaults_.setValue("a_intensity", 1.0, "Intensity of the a-ions");
    defaults_.setMinFloat("a_intensity", 0.0);
    defaults_.setValue("c_intensity", 1.0, "Intensity of the c-ions");
    defaults_.setMinFloat("c_intensity", 0.0);
    defaults_.setValue("x_intensity", 1.0, "Intensity of the x-ions");
    defaults_.setMinFloat("x_intensity", 0.0);
    defaults_.setValue("z_intensity", 1.0, "Intensity of the z-ions");
    defaults_.setMinFloat("z_intensity", 0.0);
    defaults_.setValue("d_intensity", 1.0, "Intensity of the d-ions");
    defaults_.setMinFloat("d_intensity", 0.0);
    defaults_.setValue("v_intensity", 1.0, "Intensity of the v-ions");
    defaults_.setMinFloat("v_intensity", 0.0);
    defaults_.setValue("w_intensity", 1.0, "Intensity of the w-ions");
    defaults_.setMinFloat("w_intensity", 0.0);

    defaults_.setValue("relative_loss_intensity", 0.1, "Intensity of loss ions, in relation to the intact ion intensity");
    defaults_.setMinFloat("relative_loss_intensity", 0.0);
    defaults_.setMaxFloat("relative_loss_intensity", 1.0);

    // precursor intensity
    defaults_.setValue("precursor_intensity", 1.0, "Intensity of the precursor peak");
    defaults_.setMinFloat("precursor_intensity", 0.0);
    defaults_.setValue("precursor_H2O_intensity", 1.0, "Intensity of the H2O loss peak of the precursor");
    defaults_.setMinFloat("precursor_H2O_intensity", 0.0);
    defaults_.setValue("precursor_NH3_intensity", 1.0, "Intensity of the NH3 loss peak of the precursor");
    defaults_.setMinFloat("precursor_NH3_intensity", 0.0);

    defaultsToParam_();
  }


  TheoreticalSpectrumGenerator::TheoreticalSpectrumGenerator(const TheoreticalSpectrumGenerator& rhs) = default;


  TheoreticalSpectrumGenerator& TheoreticalSpectrumGenerator::operator=(const TheoreticalSpectrumGenerator& rhs) = default;

  TheoreticalSpectrumGenerator::~TheoreticalSpectrumGenerator() = default;

  void TheoreticalSpectrumGenerator::getSpectrum(PeakSpectrum& spectrum, const AASequence& peptide, Int min_charge, Int max_charge, Int precursor_charge) const
  {
    if (peptide.empty())
    {
      return;
    }

    MSSpectrum::Chunks chunks(spectrum);
    PeakSpectrum::StringDataArray* ion_names;
    PeakSpectrum::IntegerDataArray* charges;

    bool charges_dynamic = false;
    bool ion_names_dynamic = false;

    // Assure memory is freed even if an exception occurs.
    RAIICleanup _(
      [&]
        {
          if (charges_dynamic) delete charges;
          if (ion_names_dynamic) delete ion_names;
        }
    );

    if (spectrum.getIntegerDataArrays().empty())
    {
      charges = new PeakSpectrum::IntegerDataArray();
      charges_dynamic = true;
    }
    else
    {
      charges = &(spectrum.getIntegerDataArrays()[0]);
    }
    if (spectrum.getStringDataArrays().empty())
    {
      ion_names = new PeakSpectrum::StringDataArray();
      ion_names_dynamic = true;
    }
    else
    {
      ion_names = &(spectrum.getStringDataArrays()[0]);
    }
    ion_names->setName(Constants::UserParam::IonNames);
    charges->setName("Charges");

    for (Int z = min_charge; z <= max_charge; ++z)
    {
      if (add_b_ions_) addPeaks_(spectrum, peptide, *ion_names, *charges, chunks, Residue::BIon, z);
      if (add_y_ions_) addPeaks_(spectrum, peptide, *ion_names, *charges, chunks, Residue::YIon, z);
      if (add_a_ions_) addPeaks_(spectrum, peptide, *ion_names, *charges, chunks, Residue::AIon, z);
      if (add_c_ions_) addPeaks_(spectrum, peptide, *ion_names, *charges, chunks, Residue::CIon, z);
      if (add_x_ions_) addPeaks_(spectrum, peptide, *ion_names, *charges, chunks, Residue::XIon, z);
      if (add_z_ions_) addPeaks_(spectrum, peptide, *ion_names, *charges, chunks, Residue::ZIon, z);
      if (add_zp1_ions_) addPeaks_(spectrum, peptide, *ion_names, *charges, chunks, Residue::Zp1Ion, z);
      if (add_zp2_ions_) addPeaks_(spectrum, peptide, *ion_names, *charges, chunks, Residue::Zp2Ion, z);
      if (add_d_ions_) addSatellitePeaks_(spectrum, peptide, *ion_names, *charges, chunks, Residue::DIon, z);
      if (add_v_ions_) addSatellitePeaks_(spectrum, peptide, *ion_names, *charges, chunks, Residue::VIon, z);
      if (add_w_ions_) addSatellitePeaks_(spectrum, peptide, *ion_names, *charges, chunks, Residue::WIon, z);
    }

    if (add_internal_fragments_)
    {
      for (Int z = min_charge; z <= max_charge; ++z)
      {
        addInternalFragmentPeaks_(spectrum, peptide, *ion_names, *charges, chunks, Residue::BIon, z);
        addInternalFragmentPeaks_(spectrum, peptide, *ion_names, *charges, chunks, Residue::AIon, z);
      }
    }

    if (add_precursor_peaks_)
    {
      if (add_all_precursor_charges_)
      {
        for (Int z = min_charge; z <= max_charge; ++z)
        {
          addPrecursorPeaks_(spectrum, peptide, *ion_names, *charges, z);
          chunks.add(false);
        }
      }
      else // add_all_precursor_charges_ = false, only add precursor with highest charge
      {
        addPrecursorPeaks_(spectrum, peptide, *ion_names, *charges, max_charge);
        chunks.add(false);
      }
    }

    if (add_abundant_immonium_ions_)
    {
      addAbundantImmoniumIons_(spectrum, peptide, *ion_names, *charges);
      chunks.add(true); // this chunk is ordered, as the if-statements in addAbundantImmoniumIons_() are in ascending order (by MZ)
    }

    if (add_metainfo_)
    {
      if (spectrum.getIntegerDataArrays().empty())
      {
        spectrum.getIntegerDataArrays().push_back(std::move(*charges));
      }
      if (spectrum.getStringDataArrays().empty())
      {
        spectrum.getStringDataArrays().push_back(std::move(*ion_names));
      }
    }

    if (sort_by_position_) spectrum.sortByPositionPresorted(chunks.getChunks());

    // set MS Level
    spectrum.setMSLevel(2);

    // set spectrum type
    spectrum.setType(MSSpectrum::SpectrumSettings::SpectrumType::CENTROID);

    // set precursor
    Precursor prec;

    if (precursor_charge == 0)
    {
      precursor_charge = max_charge +1;
    }
    
    if (precursor_charge < max_charge)
    {
      throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "'precursor_charge' has to be higher than or equal to 'max_charge'.");
    }

    prec.setCharge(precursor_charge);
    prec.setMZ(peptide.getMZ(precursor_charge, Residue::Full));
    spectrum.getPrecursors().push_back(prec);
  }

  bool TheoreticalSpectrumGenerator::getIonSeriesSpectrum(PeakSpectrum& spectrum, std::vector<uint8_t>& ion_series,
                                                          const AASequence& peptide, Int min_charge, Int max_charge) const
  {
    return getIonSeriesSpectrum_(spectrum, ion_series, nullptr, nullptr, nullptr, peptide, min_charge, max_charge);
  }

  bool TheoreticalSpectrumGenerator::getIonSeriesSpectrum(PeakSpectrum& spectrum, std::vector<uint8_t>& ion_series,
                                                          std::vector<UInt>& ion_ordinals, std::vector<Int>& ion_charges,
                                                          const AASequence& peptide, Int min_charge, Int max_charge) const
  {
    return getIonSeriesSpectrum_(spectrum, ion_series, &ion_ordinals, &ion_charges, nullptr, peptide, min_charge, max_charge);
  }

  bool TheoreticalSpectrumGenerator::getIonSeriesSpectrum(PeakSpectrum& spectrum, std::vector<uint8_t>& ion_series,
                                                          std::vector<UInt>& ion_ordinals, std::vector<Int>& ion_charges,
                                                          std::vector<Residue::ResidueType>& ion_types, const AASequence& peptide,
                                                          Int min_charge, Int max_charge) const
  {
    return getIonSeriesSpectrum_(spectrum, ion_series, &ion_ordinals, &ion_charges, &ion_types, peptide, min_charge, max_charge);
  }

  bool TheoreticalSpectrumGenerator::getIonSeriesSpectrum_(PeakSpectrum& spectrum, std::vector<uint8_t>& ion_series,
                                                           std::vector<UInt>* ion_ordinals, std::vector<Int>* ion_charges,
                                                           std::vector<Residue::ResidueType>* ion_types,
                                                           const AASequence& peptide, Int min_charge, Int max_charge) const
  {
    if (add_isotopes_ || add_losses_ || add_internal_fragments_ || add_precursor_peaks_ || add_abundant_immonium_ions_
        || add_d_ions_ || add_v_ions_ || add_w_ions_ || !sort_by_position_ || peptide.size() < 2)
    {
      return false;
    }
    // the ion series of getSpectrum(), in its order: per charge b, y, a, c, x, z, z+1, z+2 (one sorted chunk each)
    struct Series
    {
      bool active;
      bool prefix;
      double offset;
      double intensity;
      Residue::ResidueType type;
    };
    static const double stat_a = Residue::getInternalToAIon().getMonoWeight();
    static const double stat_b = Residue::getInternalToBIon().getMonoWeight();
    static const double stat_c = Residue::getInternalToCIon().getMonoWeight();
    static const double stat_x = Residue::getInternalToXIon().getMonoWeight();
    static const double stat_y = Residue::getInternalToYIon().getMonoWeight();
    static const double stat_z = Residue::getInternalToZIon().getMonoWeight();
    static const double stat_zp1 = Residue::getInternalToZp1Ion().getMonoWeight();
    static const double stat_zp2 = Residue::getInternalToZp2Ion().getMonoWeight();
    const Series series[] = {
      {add_b_ions_, true, stat_b, b_intensity_, Residue::BIon},       {add_y_ions_, false, stat_y, y_intensity_, Residue::YIon},
      {add_a_ions_, true, stat_a, a_intensity_, Residue::AIon},       {add_c_ions_, true, stat_c, c_intensity_, Residue::CIon},
      {add_x_ions_, false, stat_x, x_intensity_, Residue::XIon},      {add_z_ions_, false, stat_z, z_intensity_, Residue::ZIon},
      {add_zp1_ions_, false, stat_zp1, z_intensity_, Residue::Zp1Ion}, {add_zp2_ions_, false, stat_zp2, z_intensity_, Residue::Zp2Ion}};

    const Size n = peptide.size();
    // per peak: the peak, its series (0 prefix, 1 suffix), its ordinal (the number of its ion name), charge and ion type
    struct Ion
    {
      Peak1D first;
      uint8_t second;
      UInt ordinal;
      Int charge;
      Residue::ResidueType type;
    };
    // The scratch of this thread in one object: each thread_local of a shared library costs a __tls_get_addr call and
    // an initialisation check per access, and this function runs once per candidate (26 of 1727 busy stack samples of
    // a 27-run search were in __tls_get_addr).
    struct Scratch
    {
      std::vector<double> residue_weights;
      std::vector<Ion> merged, chunk, scratch;
    };
    thread_local Scratch tls;
    std::vector<double>& residue_weights = tls.residue_weights;
    residue_weights.resize(n);
    for (Size i = 0; i < n; ++i) residue_weights[i] = peptide[i].getMonoWeight(Residue::Internal);
    const double n_term_diff = peptide.hasNTerminalModification() ? peptide.getNTerminalModification()->getDiffMonoMass() : 0.0;
    const double c_term_diff = peptide.hasCTerminalModification() ? peptide.getCTerminalModification()->getDiffMonoMass() : 0.0;

    // The peaks of each series are appended as addPeaks_() computes them (same operations in the same order), then
    // the ascending chunks are merged stably, which is the order sortByPositionPresorted() gives them.
    std::vector<Ion>& merged = tls.merged;
    std::vector<Ion>& chunk = tls.chunk;
    std::vector<Ion>& scratch = tls.scratch;
    merged.clear();
    for (Int charge = min_charge; charge <= max_charge; ++charge)
    {
      for (const Series& s : series)
      {
        if (!s.active) continue;
        chunk.clear();
        const float intensity = static_cast<float>(s.intensity);
        double mono_weight(Constants::PROTON_MASS_U * charge);
        if (s.prefix)
        {
          mono_weight += n_term_diff;
          Size i = Size(!add_first_prefix_ion_);
          if (i == 1) mono_weight += residue_weights[0];
          for (; i < n - 1; ++i)
          {
            mono_weight += residue_weights[i];
            chunk.push_back({Peak1D((mono_weight + s.offset) / charge, intensity), uint8_t(0), static_cast<UInt>(i + 1), charge, s.type});
          }
        }
        else
        {
          mono_weight += c_term_diff;
          for (Size i = n - 1; i > 0; --i)
          {
            mono_weight += residue_weights[i];
            chunk.push_back({Peak1D((mono_weight + s.offset) / charge, intensity), uint8_t(1), static_cast<UInt>(n - i), charge, s.type});
          }
        }
        for (Size k = 1; k < chunk.size(); ++k)
        {
          if (chunk[k].first.getMZ() < chunk[k - 1].first.getMZ()) return false; // not a sorted chunk
        }
        // stable merge: on equal m/z, the peak of the earlier chunk comes first
        scratch.clear();
        auto left = merged.cbegin();
        auto right = chunk.cbegin();
        while (left != merged.cend() && right != chunk.cend())
        {
          if (right->first.getMZ() < left->first.getMZ()) scratch.push_back(*right++);
          else scratch.push_back(*left++);
        }
        scratch.insert(scratch.end(), left, merged.cend());
        scratch.insert(scratch.end(), right, chunk.cend());
        merged.swap(scratch);
      }
    }

    spectrum.clear(false);
    spectrum.reserve(merged.size());
    ion_series.resize(merged.size());
    for (Size k = 0; k < merged.size(); ++k)
    {
      spectrum.push_back(merged[k].first);
      ion_series[k] = merged[k].second;
    }
    if (ion_ordinals != nullptr)
    {
      ion_ordinals->resize(merged.size());
      for (Size k = 0; k < merged.size(); ++k) (*ion_ordinals)[k] = merged[k].ordinal;
    }
    if (ion_charges != nullptr)
    {
      ion_charges->resize(merged.size());
      for (Size k = 0; k < merged.size(); ++k) (*ion_charges)[k] = merged[k].charge;
    }
    if (ion_types != nullptr)
    {
      ion_types->resize(merged.size());
      for (Size k = 0; k < merged.size(); ++k) (*ion_types)[k] = merged[k].type;
    }
    return true;
  }

  MSSpectrum TheoreticalSpectrumGenerator::generateSpectrum(const Precursor::ActivationMethod& fm, const AASequence& seq, int precursor_charge)
  {
    if (precursor_charge == 0)
    {
      OPENMS_LOG_WARN << "Precursor charge can't be 0. Using 2 instead." << endl;
      precursor_charge = 2;
    }

    // initialize a TheoreticalSpectrumGenerator
    TheoreticalSpectrumGenerator theo_gen;

    // get current parameters (default)
    // default with b and y ions
    Param theo_gen_settings = theo_gen.getParameters();

    if (fm == Precursor::ActivationMethod::CID || fm == Precursor::ActivationMethod::HCID || fm == Precursor::ActivationMethod::HCD)
    {
      theo_gen_settings.setValue("add_b_ions", "true");
      theo_gen_settings.setValue("add_y_ions", "true");
      if (fm == Precursor::ActivationMethod::HCD || fm == Precursor::ActivationMethod::HCID)
      {
        theo_gen_settings.setValue("add_a_ions", "true");
      }
    }
    else if (fm == Precursor::ActivationMethod::ECD || fm == Precursor::ActivationMethod::ETD)
    {
      theo_gen_settings.setValue("add_c_ions", "true");
      theo_gen_settings.setValue("add_z_ions", "false");
      theo_gen_settings.setValue("add_zp1_ions", "true");
      theo_gen_settings.setValue("add_zp2_ions", "true");
      theo_gen_settings.setValue("add_b_ions", "false");
      theo_gen_settings.setValue("add_y_ions", "false");
    }
    else if (fm == Precursor::ActivationMethod::ETciD || fm == Precursor::ActivationMethod::EThcD)
    {
      theo_gen_settings.setValue("add_a_ions", "true");
      theo_gen_settings.setValue("add_b_ions", "true");
      theo_gen_settings.setValue("add_c_ions", "true");
      theo_gen_settings.setValue("add_x_ions", "true");
      theo_gen_settings.setValue("add_y_ions", "true");
      theo_gen_settings.setValue("add_z_ions", "true");
      theo_gen_settings.setValue("add_zp1_ions", "true");
      theo_gen_settings.setValue("add_zp2_ions", "true");
    }
    else
    {
      throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Fragmentation method is not supported.");
    }

    // set changed parameters
    theo_gen.setParameters(theo_gen_settings);

    // generate b/y or c/z-ion spectrum of peptide seq
    PeakSpectrum theo_spectrum;
    theo_gen.getSpectrum(theo_spectrum, seq, 1, precursor_charge <= 2 ? 1 : 2);

    return theo_spectrum;
  }


  void TheoreticalSpectrumGenerator::addAbundantImmoniumIons_(PeakSpectrum& spectrum, const AASequence& peptide, DataArrays::StringDataArray& ion_names, DataArrays::IntegerDataArray& charges) const
  {
    // Proline immonium ion (C4H8N)
    if (peptide.has(*ResidueDB::getInstance()->getResidue('P')))
    {
      if (add_metainfo_)
      {
        ion_names.emplace_back("iP+");
        charges.push_back(1);
      }
      spectrum.emplace_back(70.0656, 1.0f); // emplace_back(MZ, intensity)
    }

    // Cysteine (C2H6NS)
    if (peptide.has(*ResidueDB::getInstance()->getResidue('C')))
    {
      if (add_metainfo_)
      {
        ion_names.emplace_back("iC+");
        charges.push_back(1);
      }
      spectrum.emplace_back(76.0221, 1.0f);
    }

    // Iso/Leucin immonium ion (same mass for immonium ion)
    if (peptide.has(*ResidueDB::getInstance()->getResidue('L')))
    {
      if (add_metainfo_)
      {
        ion_names.emplace_back("iL/I+");
        charges.push_back(1);
      }
      spectrum.emplace_back(86.09698, 1.0f);
    }

    // Histidin immonium ion (C5H8N3)
    if (peptide.has(*ResidueDB::getInstance()->getResidue('H')))
    {
      if (add_metainfo_)
      {
        ion_names.emplace_back("iH+");
        charges.push_back(1);
      }
      spectrum.emplace_back(110.0718, 1.0f);
    }

    // Phenylalanin immonium ion (C8H10N)
    if (peptide.has(*ResidueDB::getInstance()->getResidue('F')))
    {
      if (add_metainfo_)
      {
        ion_names.emplace_back("iF+");
        charges.push_back(1);
      }
      spectrum.emplace_back(120.0813, 1.0f);
    }

    // Tyrosine immonium ion (C8H10NO)
    if (peptide.has(*ResidueDB::getInstance()->getResidue('Y')))
    {
      if (add_metainfo_)
      {
        ion_names.emplace_back("iY+");
        charges.push_back(1);
      }
      spectrum.emplace_back(136.0762, 1.0f);
    }

    // Tryptophan immonium ion
    if (peptide.has(*ResidueDB::getInstance()->getResidue('W')))
    {
      if (add_metainfo_)
      {
        ion_names.emplace_back("iW+");
        charges.push_back(1);
      }
      spectrum.emplace_back(159.0922, 1.0f);
    }
  }


  void TheoreticalSpectrumGenerator::addIsotopeCluster_(PeakSpectrum& spectrum,
                                                        const AASequence& ion,
                                                        DataArrays::StringDataArray& ion_names,
                                                        DataArrays::IntegerDataArray& charges,
                                                        const Residue::ResidueType res_type,
                                                        Int charge,
                                                        double intensity) const
  {
    const std::string ion_name = std::string(Residue::residueTypeToIonLetter(res_type)) + StringUtils::toStr(ion.size());
    addIsotopeCluster_(spectrum, ion.getFormula(res_type, charge), ion_name, ion_names, charges, charge, intensity);
  }

  void TheoreticalSpectrumGenerator::addIsotopeCluster_(PeakSpectrum& spectrum,
                                                        const EmpiricalFormula& ion_formula,
                                                        const std::string& ion_name,
                                                        DataArrays::StringDataArray& ion_names,
                                                        DataArrays::IntegerDataArray& charges,
                                                        Int charge,
                                                        double intensity) const
  {
    // manually compute correct sum formula (instead of using built-in assumption of hydrogen adduct)
    EmpiricalFormula f = ion_formula + EmpiricalFormula("H") * charge;
    f.setCharge(0);

    IsotopeDistribution dist;
    if (isotope_model_ == 1)
    {
      dist = f.getIsotopeDistribution(CoarseIsotopePatternGenerator(max_isotope_));
    }
    else if (isotope_model_ == 2)
    {
      dist = f.getIsotopeDistribution(FineIsotopePatternGenerator(max_isotope_probability_));
    }

    for (const auto& it : dist)
    {
      if (add_metainfo_) // one entry per peak
      {
        // TODO find naming scheme for isotopes of fragments
        ion_names.push_back(ion_name);
        charges.push_back(charge);
      }
      spectrum.emplace_back(isotopeMZ_(it.getMZ(), charge), intensity * it.getIntensity());
    }
  }

  void TheoreticalSpectrumGenerator::addLossesFaster_(PeakSpectrum& spectrum,
                         double mz,
                         const std::set<EmpiricalFormula>& f_losses,
                         int ion_ordinal,
                         DataArrays::StringDataArray& ion_names,
                         DataArrays::IntegerDataArray& charges,
                         const std::map<EmpiricalFormula, std::string>& formula_str_cache,
                         double intensity,
                         const std::string& ion_type_string,
                         bool add_metainfo,
                         int charge) const
  {
    const std::string charge_str((Size)abs(charge), '+');
    const std::string ion_ordinal_str = ion_ordinal < 0 ? "-" : StringUtils::toStr(ion_ordinal) + "-"; // only add ion number for non-negative values

    // TODO why do you need a separate set for the losses? Just use the keys from the formula_str_cache?
    for (const auto& formula : f_losses)
    {
      spectrum.emplace_back((mz - formula.getMonoWeight()) / (double)charge, static_cast<float>(intensity));

      if (add_metainfo)
      {
        const auto it = formula_str_cache.find(formula);
        const std::string& loss_name = it->second;
        // note: important to construct a string from char. If omitted it will perform pointer arithmetics on the "-" string literal
        ion_names.push_back(ion_type_string);
        ion_names.back().reserve(2 + ion_ordinal_str.size() + loss_name.size() + charge_str.size());
        ((ion_names.back() += ion_ordinal_str) += loss_name) += charge_str;
        charges.push_back(charge);
      }
    }
  }

  void TheoreticalSpectrumGenerator::addLosses_(PeakSpectrum& spectrum,
                                                const AASequence& ion,
                                                DataArrays::StringDataArray& ion_names,
                                                DataArrays::IntegerDataArray& charges,
                                                double intensity,
                                                const Residue::ResidueType res_type,
                                                int charge) const
  {
    const std::string charge_str((Size)abs(charge), '+');
    const std::string ion_type_str(Residue::residueTypeToIonLetter(res_type));
    const std::string ion_ordinal_str(StringUtils::toStr(ion.size()) + "-");

    std::set<std::string> losses;
    for (const auto& it : ion)
    {
      if (it.hasNeutralLoss())
      {
        for (const auto& formula : it.getLossFormulas())
        {
          losses.insert(formula.toString());
        }
      }
    }

    spectrum.reserve(spectrum.size() + losses.size());
    std::string ion_name;
    for (const auto& it : losses)
    {
      EmpiricalFormula loss_ion = ion.getFormula(res_type, charge) - EmpiricalFormula(it);
      // see 74e2ce6761e4a273164b29b8be487
      // thanks to Chris and Sandro
      // check for negative element frequencies (might happen if losses are not allowed for specific ions)
      bool negative_elements(false);
      for (const auto& eit : loss_ion)
      {
        if (eit.second < 0)
        {
          negative_elements = true;
          break;
        }
      }
      if (negative_elements)
      {
        continue;
      }
      double loss_pos = loss_ion.getMonoWeight();
      const std::string& loss_name = it;

      ion_name = ion_type_str + ion_ordinal_str + loss_name + charge_str;

      if (add_isotopes_)
      {
        // manually compute correct sum formula (instead of using built-in assumption of hydrogen adduct)
        loss_ion += EmpiricalFormula("H") * charge;
        loss_ion.setCharge(0);

        IsotopeDistribution dist;
        if (isotope_model_ == 1)
        {
          dist = loss_ion.getIsotopeDistribution(CoarseIsotopePatternGenerator(max_isotope_));
        }
        else if (isotope_model_ == 2)
        {
          dist = loss_ion.getIsotopeDistribution(FineIsotopePatternGenerator(max_isotope_probability_));
        }

        for (const auto& iso : dist)
        {
          if (add_metainfo_)
          {
            ion_names.push_back(ion_name);
            charges.push_back(charge);
          }
          spectrum.emplace_back(isotopeMZ_(iso.getMZ(), charge), static_cast<float>(intensity * rel_loss_intensity_ * iso.getIntensity()));
        }
      }
      else
      {
        if (add_metainfo_)
        {
          ion_names.push_back(ion_name);
          charges.push_back(charge);
        }
        spectrum.emplace_back(loss_pos / (double)charge, static_cast<float>(intensity * rel_loss_intensity_));
      }
    }
  }


  void TheoreticalSpectrumGenerator::addInternalFragmentPeaks_(PeakSpectrum& spectrum,
                                               const AASequence& peptide,
                                               DataArrays::StringDataArray& ion_names,
                                               DataArrays::IntegerDataArray& charges,
                                               MSSpectrum::Chunks& chunks,
                                               const Residue::ResidueType res_type,
                                               Int charge) const
  {
    static double stat_a = Residue::getInternalToAIon().getMonoWeight();
    static double stat_b = Residue::getInternalToBIon().getMonoWeight();

    int f = 1 + int(add_isotopes_) + int(add_losses_); // TODO: calculate number of internal fragments
    spectrum.reserve(spectrum.size() + f * peptide.size());

    // precompute formula_str_cache
    std::map<EmpiricalFormula, std::string> formula_str_cache;
    if (add_losses_)
    {
      for (auto& p : peptide)
      {
        for (auto& formula : p.getLossFormulas())
        {
          std::string& loss_name = formula_str_cache[formula];
          if (loss_name.empty())
          {
            loss_name = formula.toString();
          }
        }
      }
      if (add_term_losses_)
      {
        {
          auto formula = EmpiricalFormula("H2O");
          std::string& loss_name = formula_str_cache[formula];
          if (loss_name.empty())
          {
            loss_name = formula.toString();
          }
        }
        {
          auto formula = EmpiricalFormula("NH3");
          std::string& loss_name = formula_str_cache[formula];
          if (loss_name.empty())
          {
            loss_name = formula.toString();
          }
        }
      }
    }

    for (Size l = 1; l + 2 < peptide.size(); ++l) // first residue after the N-terminal one; the fragment ends before the C-terminal residue and has at least 2 residues (additive form avoids unsigned underflow on short peptides)
    {
      double intensity(1);

      // support for b and a type internal ions, TODO: own intensity for these type of ions?
      switch (res_type)
      {
        case Residue::AIon: intensity = a_intensity_; break;
        case Residue::BIon: intensity = b_intensity_; break;
        default: break;
      }

      double mono_weight(Constants::PROTON_MASS_U * charge);

      std::set<EmpiricalFormula> fx_losses;

      double initial_mono_weight(mono_weight);

      std::string ion_name;
      for (size_t i = l; i < peptide.size() - 1; ++i)
      {
        if (i-l >= 10) break; // unlikely to observe longer internal fragments

        mono_weight += peptide[i].getMonoWeight(Residue::Internal); // standard internal residue including named modifications: c
        ion_name += peptide[i].getOneLetterCode();

        if (i==l) continue; // don't generate peak for single AA

        double pos(mono_weight);
        double ion_offset = 0;
        switch (res_type)
        {
          case Residue::AIon: ion_offset = stat_a; break;
          case Residue::BIon: ion_offset = stat_b; break;
          default: break;
        }
        pos = (pos + ion_offset) / charge;

        spectrum.emplace_back(pos, static_cast<float>(intensity));
        if (add_metainfo_)
        {
          if (res_type == Residue::AIon)
          {
            ion_names.emplace_back(ion_name + "-CO");
          }
          else // Residue::BIon
          {
            ion_names.emplace_back(ion_name);
          }
          charges.push_back(charge);
        }
      }
      chunks.add(true);

      if (add_losses_)
      {
        mono_weight = initial_mono_weight;
        std::string ion_name;
        for (size_t i = l; i < peptide.size() - 1; ++i)
        {
          if (i-l >= 10) break; // unlikely to observe longer internal fragments

          mono_weight += peptide[i].getMonoWeight(Residue::Internal); // standard internal residue including named modifications: c
          ion_name += peptide[i].getOneLetterCode();

          if (i==l) continue; // don't generate peak for single AA

          double ion_offset = 0;
          switch (res_type)
          {
            case Residue::AIon: ion_offset = stat_a; break;
            case Residue::BIon: ion_offset = stat_b; break;
            default: break;
          }
          if (peptide[i].hasNeutralLoss())
          {
            for (const auto& formula : peptide[i].getLossFormulas()) fx_losses.insert(formula);
          }

          const std::string annotation_prefix_string = (res_type == Residue::AIon) ? ion_name + "-CO" : ion_name; // add string indicating a-ion

          addLossesFaster_(spectrum, mono_weight + ion_offset, fx_losses,
                            -1, ion_names, charges, formula_str_cache, intensity * rel_loss_intensity_, // -1 = don't add ion number for internal ions
                            annotation_prefix_string, add_metainfo_, charge);
          chunks.add(false); // unfortunately, the losses are not always inserted in sorted order
        }
      }
    }

  }


  void TheoreticalSpectrumGenerator::addPeaks_(PeakSpectrum& spectrum,
                                               const AASequence& peptide,
                                               DataArrays::StringDataArray& ion_names,
                                               DataArrays::IntegerDataArray& charges,
                                               MSSpectrum::Chunks& chunks,
                                               const Residue::ResidueType res_type,
                                               Int charge) const
  {
    const std::string charge_str((Size)abs(charge), '+');
    const std::string ion_name_str(Residue::residueTypeToIonLetter(res_type));

    int min_nr_new_peaks = 1 + int(add_isotopes_) + int(add_losses_);
    spectrum.reserve(spectrum.size() + min_nr_new_peaks * peptide.size());

    // Generate the ion peaks:
    // Does not generate peaks of full peptide (therefore "<").
    // They are added via precursor mass (and neutral losses).
    // Could be changed in the future.

    double intensity(1);

    switch (res_type)
    {
      case Residue::AIon: intensity = a_intensity_; break;
      case Residue::BIon: intensity = b_intensity_; break;
      case Residue::CIon: if (peptide.size() < 2) throw Exception::InvalidSize(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, 1, "peptide must have at least 2 residues for c-ion generation"); intensity = c_intensity_; break;
      case Residue::XIon: if (peptide.size() < 2) throw Exception::InvalidSize(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, 1, "peptide must have at least 2 residues for x-ion generation"); intensity = x_intensity_; break;
      case Residue::YIon: intensity = y_intensity_; break;
      case Residue::ZIon: intensity = z_intensity_; break;
      // TODO use different intensities?
      case Residue::Zp1Ion: intensity = z_intensity_; break;
      case Residue::Zp2Ion: intensity = z_intensity_; break;
      default: break;
    }

    double mono_weight(Constants::PROTON_MASS_U * charge);

    std::set<EmpiricalFormula> fx_losses;
    // note: we will use a map instead of unordered_map because hashing the
    //  formula would be basically equivalent to calling toString()
    //  which we are trying to avoid here, while the less than operator
    //  in a map can check for size first and check the element map of a formula one-by-one
    std::map<EmpiricalFormula, std::string> formula_str_cache;

    // pre-compute formula_str_cache
    if (add_losses_ && add_metainfo_)
    {
      for (auto& p : peptide)
      {
        for (auto& formula : p.getLossFormulas())
        {
          std::string& loss_name = formula_str_cache[formula];
          if (loss_name.empty())
          {
            loss_name = formula.toString();
          }
        }
      }
      if (add_term_losses_)
      {
        {
          auto formula = EmpiricalFormula("H2O");
          std::string& loss_name = formula_str_cache[formula];
          if (loss_name.empty())
          {
            loss_name = formula.toString();
          }
        }
        {
          auto formula = EmpiricalFormula("NH3");
          std::string& loss_name = formula_str_cache[formula];
          if (loss_name.empty())
          {
            loss_name = formula.toString();
          }
        }
      }
    }

    if (res_type == Residue::AIon || res_type == Residue::BIon || res_type == Residue::CIon)
    {
      if (peptide.hasNTerminalModification())
      {
        mono_weight += peptide.getNTerminalModification()->getDiffMonoMass();
      }
      double initial_mono_weight(mono_weight);

      static double stat_a = Residue::getInternalToAIon().getMonoWeight();
      static double stat_b = Residue::getInternalToBIon().getMonoWeight();
      static double stat_c = Residue::getInternalToCIon().getMonoWeight();

      if (!add_isotopes_) // add single peak
      {
        Size i = Size(!add_first_prefix_ion_);
        if (i == 1)
        {
          mono_weight += peptide[0].getMonoWeight(Residue::Internal);
          if (peptide[0].hasNeutralLoss())
          {
            for (const auto& formula : peptide[0].getLossFormulas()) fx_losses.insert(formula);
          }
        }
        for (; i < peptide.size() - 1; ++i)
        {
          mono_weight += peptide[i].getMonoWeight(Residue::Internal); // standard internal residue including named modifications: c
          double pos(mono_weight);

          double ion_offset = 0;
          switch (res_type)
          {
            case Residue::AIon: ion_offset = stat_a; break;
            case Residue::BIon: ion_offset = stat_b; break;
            case Residue::CIon: ion_offset = stat_c; break;
            default: break;
          }
          pos = (pos + ion_offset) / charge;

          spectrum.emplace_back(pos, static_cast<float>(intensity));
          if (add_metainfo_)
          {
            ion_names.emplace_back(ion_name_str);
            ion_names.back().reserve(2 + 2 + charge_str.size());
            (ion_names.back() += (i + 1)) += charge_str;
            charges.push_back(charge);
          }
        }
        chunks.add(true);

        mono_weight = initial_mono_weight;
        if (add_losses_)
        {
          const std::string annotation_prefix_string(Residue::residueTypeToIonLetter(res_type));
          if (add_term_losses_)
          {
            fx_losses.insert(EmpiricalFormula("H2O")); // HCD water loss at N-term
          }

          // Re-apply preamble for peptide[0] (same as plain-ion loop above)
          // so that the running mass includes the first residue. (#9078)
          i = Size(!add_first_prefix_ion_);
          if (i == 1)
          {
            mono_weight += peptide[0].getMonoWeight(Residue::Internal);
            if (peptide[0].hasNeutralLoss())
            {
              for (const auto& formula : peptide[0].getLossFormulas()) fx_losses.insert(formula);
            }
          }

          for (; i < peptide.size() - 1; ++i)
          {
            mono_weight += peptide[i].getMonoWeight(Residue::Internal); // standard internal residue including named modifications: c

            double ion_offset = 0;
            switch (res_type)
            {
              case Residue::AIon: ion_offset = stat_a; break;
              case Residue::BIon: ion_offset = stat_b; break;
              case Residue::CIon: ion_offset = stat_c; break;
              default: break;
            }
            if (peptide[i].hasNeutralLoss())
            {
              for (const auto& formula : peptide[i].getLossFormulas()) fx_losses.insert(formula);
            }

            addLossesFaster_(spectrum, mono_weight + ion_offset, fx_losses,
                              i + 1, ion_names, charges, formula_str_cache, intensity * rel_loss_intensity_,
                              annotation_prefix_string, add_metainfo_, charge);
            chunks.add(false); // unfortunately, the losses are not always inserted in sorted order
          }
        }
      }
      else // add isotope clusters (slow)
      {
        Size i = add_first_prefix_ion_ ? 1 : 2;
        for (; i < peptide.size(); ++i)
        {
          const AASequence ion = peptide.getPrefix(i);
          addIsotopeCluster_(spectrum, ion, ion_names, charges, res_type, charge, intensity);
        }
        chunks.add(true);

        if (add_losses_)
        {
          // add loss peaks (slow)
          i = add_first_prefix_ion_ ? 1 : 2;
          for (; i < peptide.size(); ++i)
          {
            const AASequence ion = peptide.getPrefix(i);
            addLosses_(spectrum, ion, ion_names, charges, intensity, res_type, charge);
          }
          chunks.add(true);
        }
      }
    }
    else // if (res_type == Residue::XIon || res_type == Residue::YIon || res_type == Residue::ZIon)
    {
      if (peptide.hasCTerminalModification())
      {
        mono_weight += peptide.getCTerminalModification()->getDiffMonoMass();
      }
      double initial_mono_weight(mono_weight);

      static double stat_x = Residue::getInternalToXIon().getMonoWeight();
      static double stat_y = Residue::getInternalToYIon().getMonoWeight();
      static double stat_z = Residue::getInternalToZIon().getMonoWeight();
      static double stat_zp1 = Residue::getInternalToZp1Ion().getMonoWeight();
      static double stat_zp2 = Residue::getInternalToZp2Ion().getMonoWeight();

      if (!add_isotopes_) // add single peak
      {
        for (Size i = peptide.size() - 1; i > 0; --i)
        {
          mono_weight += peptide[i].getMonoWeight(Residue::Internal); // standard internal residue including named modifications: c

          double pos(mono_weight);
          double ion_offset = 0;
          switch (res_type)
          {
            case Residue::XIon: ion_offset = stat_x; break;
            case Residue::YIon: ion_offset = stat_y; break;
            case Residue::ZIon: ion_offset = stat_z; break;
            case Residue::Zp1Ion: ion_offset = stat_zp1; break;
            case Residue::Zp2Ion: ion_offset = stat_zp2; break;
            default: break;
          }
          pos = (pos + ion_offset) / charge;

          spectrum.emplace_back(pos, static_cast<float>(intensity));
          if (add_metainfo_)
          {
            ion_names.emplace_back(ion_name_str);
            //note: size of Residue::residueTypeToIonLetter(res_type) => 1, size of StringUtils::toStr(peptide.size() - i) => 3;
            ion_names.back().reserve(2 + 3 + charge_str.size());
            (ion_names.back() += Size(peptide.size() - i)) += charge_str;
            charges.push_back(charge);
          }
        }
        chunks.add(true);

        if (add_losses_)
        {
          const std::string annotation_prefix_string(Residue::residueTypeToIonLetter(res_type));
          if (add_term_losses_)
          {
            fx_losses.insert(EmpiricalFormula("H2O")); // HCD water and ammonia loss at C-term
            fx_losses.insert(EmpiricalFormula("NH3"));
          }

          mono_weight = initial_mono_weight;
          for (Size i = peptide.size() - 1; i > 0; --i)
          {
            mono_weight += peptide[i].getMonoWeight(Residue::Internal); // standard internal residue including named modifications: c
            double ion_offset = 0;
            switch (res_type)
            {
              case Residue::XIon: ion_offset = stat_x; break;
              case Residue::YIon: ion_offset = stat_y; break;
              case Residue::ZIon: ion_offset = stat_z; break;
              case Residue::Zp1Ion: ion_offset = stat_zp1; break;
              case Residue::Zp2Ion: ion_offset = stat_zp2; break;
              default: break;
            }

            if (peptide[i].hasNeutralLoss())
            {
              for (const auto& formula : peptide[i].getLossFormulas()) fx_losses.insert(formula);
            }

            addLossesFaster_(spectrum, mono_weight + ion_offset, fx_losses,
                              peptide.size() - i, ion_names, charges, formula_str_cache, intensity * rel_loss_intensity_,
                              annotation_prefix_string, add_metainfo_, charge);
            chunks.add(false); // losses are not always added in sorted order
          }
        }
      }
      else // add isotope clusters
      {
        for (Size i = 1; i < peptide.size(); ++i)
        {
          const AASequence ion = peptide.getSuffix(i);
          addIsotopeCluster_(spectrum, ion, ion_names, charges, res_type, charge, intensity);
        }
        chunks.add(true);

        if (add_losses_)
        {
          // add loss peaks (slow)
          for (Size i = 1; i < peptide.size(); ++i)
          {
            const AASequence ion = peptide.getSuffix(i);
            addLosses_(spectrum, ion, ion_names, charges, intensity, res_type, charge);
          }
          chunks.add(true);
        }
      }
    }
  }


  void TheoreticalSpectrumGenerator::addSatellitePeaks_(PeakSpectrum& spectrum,
                                                        const AASequence& peptide,
                                                        DataArrays::StringDataArray& ion_names,
                                                        DataArrays::IntegerDataArray& charges,
                                                        MSSpectrum::Chunks& chunks,
                                                        const Residue::ResidueType res_type,
                                                        Int charge) const
  {
    // A satellite ion is its parent ion (d: a, v: y, w: z+1) after losing (part of) the side chain of the residue at the
    // cleavage site: the last residue of a d ion, the first residue of a v or w ion. Same formulas as Residue::getFormula().
    static const EmpiricalFormula hydrogen("H");
    static const EmpiricalFormula nothing;
    static const double offset_d = (Residue::getInternalToAIon() + hydrogen).getMonoWeight();
    static const double offset_v = Residue::getInternalToYIon().getMonoWeight();
    static const double offset_w = Residue::getInternalToZp1Ion().getMonoWeight();
    Residue::ResidueType parent_type = Residue::AIon;
    const EmpiricalFormula* parent_to_ion = &nothing; // what the satellite ion has in addition to its parent, apart from the loss
    double offset = 0.0; // from the internal residues to the satellite ion, apart from the loss
    double intensity = 1.0;
    switch (res_type)
    {
      case Residue::DIon:
        parent_type = Residue::AIon;
        parent_to_ion = &hydrogen;
        offset = offset_d;
        intensity = d_intensity_;
        break;
      case Residue::VIon:
        parent_type = Residue::YIon;
        offset = offset_v;
        intensity = v_intensity_;
        break;
      case Residue::WIon:
        parent_type = Residue::Zp1Ion;
        offset = offset_w;
        intensity = w_intensity_;
        break;
      default:
        throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Not a satellite ion type.", Residue::getResidueTypeName(res_type));
    }
    const bool prefix = (res_type == Residue::DIon);
    const bool v_ion = (res_type == Residue::VIon);
    const Size n = peptide.size();
    const std::string ion_letter(Residue::residueTypeToIonLetter(res_type));
    const std::string charge_str((Size)abs(charge), '+');
    SatelliteLosses scratch; // the losses of a residue that is not in the cache

    // running mass of the fragment, as in addPeaks_()
    double mono_weight(Constants::PROTON_MASS_U * charge);
    const auto* terminal_mod = prefix ? peptide.getNTerminalModification() : peptide.getCTerminalModification();
    if (terminal_mod != nullptr) mono_weight += terminal_mod->getDiffMonoMass();

    // the fragments of the other series: never the full peptide, and prefix ions of length 1 only with add_first_prefix_ion
    for (Size ordinal = 1; ordinal < n; ++ordinal)
    {
      const Residue& cleavage_residue = peptide[prefix ? ordinal - 1 : n - ordinal]; // the residue this fragment adds
      mono_weight += cleavage_residue.getMonoWeight(Residue::Internal);
      if (prefix && ordinal == 1 && !add_first_prefix_ion_) continue;

      for (const SatelliteLoss& loss : satelliteLosses(cleavage_residue, v_ion, scratch))
      {
        const char subtype = loss.label.empty() ? '\0' : loss.label.front();
        if (!Internal::supportsSatelliteTerminus(peptide, res_type, ordinal, subtype)) continue;
        if (add_isotopes_)
        {
          const AASequence fragment = prefix ? peptide.getPrefix(ordinal) : peptide.getSuffix(ordinal);
          const EmpiricalFormula formula = fragment.getFormula(parent_type, charge) + *parent_to_ion - loss.formula;
          if (Internal::hasNegativeElementCount(formula)) continue;
          addIsotopeCluster_(spectrum, formula, ion_letter + loss.label + StringUtils::toStr(ordinal),
                             ion_names, charges, charge, intensity);
          continue;
        }
        spectrum.emplace_back((mono_weight + offset - loss.mass) / charge, static_cast<float>(intensity));
        if (add_metainfo_)
        {
          ion_names.push_back(ion_letter + loss.label + StringUtils::toStr(ordinal) + charge_str);
          charges.push_back(charge);
        }
      }
    }
    // not sorted: of the two ions of Ile and Thr, the heavier 'a' ion comes first (and the isotope clusters of the
    // Thr ions, only 2 Da apart, overlap)
    chunks.add(false);
  }


  void TheoreticalSpectrumGenerator::addPrecursorPeaks_(PeakSpectrum& spectrum,
                                                        const AASequence& peptide,
                                                        DataArrays::StringDataArray& ion_names,
                                                        DataArrays::IntegerDataArray& charges,
                                                        Int charge) const
  {
    const std::string charge_str((Size)abs(charge), '+');
    std::string ion_name;
    if (charge == 1)
    {
      ion_name = "[M+H]" + charge_str;
    }
    else
    { 
      ion_name = "[M+" + StringUtils::toStr(charge) + "H]" + charge_str;
    }

    // precursor peak
    double mono_pos = peptide.getMonoWeight(Residue::Full, charge);

    if (add_isotopes_)
    {
      // manually compute correct sum formula (instead of using built-in assumption of hydrogen adduct)
      auto formula = peptide.getFormula(Residue::Full, charge) + EmpiricalFormula("H") * charge;
      formula.setCharge(0);

      IsotopeDistribution dist;
      if (isotope_model_ == 1)
      {
        dist = formula.getIsotopeDistribution(CoarseIsotopePatternGenerator(max_isotope_));
      }
      else if (isotope_model_ == 2)
      {
        dist = formula.getIsotopeDistribution(FineIsotopePatternGenerator(max_isotope_probability_));
      }

      for (IsotopeDistribution::ConstIterator it = dist.begin(); it != dist.end(); ++it)
      {
        if (add_metainfo_)
        {
          ion_names.push_back(ion_name);
          charges.push_back(charge);
        }
        spectrum.emplace_back(isotopeMZ_(it->getMZ(), charge), static_cast<float>(pre_int_ * it->getIntensity()));
      }
    }
    else
    {
      if (add_metainfo_)
      {
        ion_names.push_back(ion_name);
        charges.push_back(charge);
      }
      spectrum.emplace_back(mono_pos / (double)charge, static_cast<float>(pre_int_));
    }
    // loss peaks of the precursor

    // loss of water
    EmpiricalFormula ion = peptide.getFormula(Residue::Full, charge) - EmpiricalFormula("H2O");
    mono_pos = ion.getMonoWeight();
    const std::string ion_name_h2o("[M+H]-H2O");
    if (add_isotopes_)
    {
      ion += EmpiricalFormula("H") * charge;
      ion.setCharge(0);

      IsotopeDistribution dist;
      if (isotope_model_ == 1)
      {
        dist = ion.getIsotopeDistribution(CoarseIsotopePatternGenerator(max_isotope_));
      }
      else if (isotope_model_ == 2)
      {
        dist = ion.getIsotopeDistribution(FineIsotopePatternGenerator(max_isotope_probability_));
      }

      for (IsotopeDistribution::ConstIterator it = dist.begin(); it != dist.end(); ++it)
      {
        if (add_metainfo_)
        {
          std::string ion_name;
          if (charge == 1)
          {
            ion_name = "[M+H-H2O]" + charge_str;
          }
          else
          { 
            ion_name = "[M+" + StringUtils::toStr(charge) + "H-H2O]" + charge_str;
          }
          ion_names.push_back(ion_name);
          charges.push_back(charge);
        }
        spectrum.emplace_back(isotopeMZ_(it->getMZ(), charge), static_cast<float>(pre_int_H2O_ * it->getIntensity()));
      }
    }
    else
    {
      if (add_metainfo_)
      {
        std::string ion_name;
        if (charge == 1)
        {
          ion_name = "[M+H-H2O]" + charge_str;
        }
        else
        { 
          ion_name = "[M+" + StringUtils::toStr(charge) + "H-H2O]" + charge_str;
        }
        ion_names.push_back(ion_name);
        charges.push_back(charge);
      }
      spectrum.emplace_back(mono_pos / (double)charge, static_cast<float>(pre_int_H2O_));
    }

    //loss of ammonia
    ion = peptide.getFormula(Residue::Full, charge) - EmpiricalFormula("NH3");
    mono_pos = ion.getMonoWeight();
    const std::string ion_name_nh3("[M+H]-NH3");
    if (add_isotopes_)
    {
      // manually compute correct sum formula (instead of using built-in assumption of hydrogen adduct)
      ion += EmpiricalFormula("H") * charge;
      ion.setCharge(0);

      IsotopeDistribution dist; 
      if (isotope_model_ == 1)
      {
        dist = ion.getIsotopeDistribution(CoarseIsotopePatternGenerator(max_isotope_));
      }
      else if (isotope_model_ == 2)
      {
        dist = ion.getIsotopeDistribution(FineIsotopePatternGenerator(max_isotope_probability_));
      }

      for (IsotopeDistribution::ConstIterator it = dist.begin(); it != dist.end(); ++it)
      {
        if (add_metainfo_)
        {
          std::string ion_name;
          if (charge == 1)
          {
            ion_name = "[M+H-NH3]" + charge_str;
          }
          else
          { 
            ion_name = "[M+" + StringUtils::toStr(charge) + "H-NH3]" + charge_str;
          }

          ion_names.push_back(ion_name);
          charges.push_back(charge);
        }
        spectrum.emplace_back(isotopeMZ_(it->getMZ(), charge), static_cast<float>(pre_int_NH3_ * it->getIntensity()));
      }
    }
    else
    {
      if (add_metainfo_)
      {
        std::string ion_name;
        if (charge == 1)
        {
          ion_name = "[M+H-NH3]" + charge_str;
        }
        else
        { 
          ion_name = "[M+" + StringUtils::toStr(charge) + "H-NH3]" + charge_str;
        }        
        ion_names.push_back(ion_name);
        charges.push_back(charge);
      }
      spectrum.emplace_back(mono_pos / (double)charge, static_cast<float>(pre_int_NH3_));
    }
  }


  void TheoreticalSpectrumGenerator::getPrefixAndSuffixIonsMZ(std::vector<float>& spectrum, const AASequence& peptide, int charge) const
  {
    for (Int z = charge; z >= 1; --z)
    {
      if (add_b_ions_)
      {
        addPrefixAndSuffixIons_(spectrum, peptide, Residue::BIon, z);
      }
      if (add_y_ions_)
      {
        addPrefixAndSuffixIons_(spectrum, peptide, Residue::YIon, z);
      }
      if (add_a_ions_)
      {
        addPrefixAndSuffixIons_(spectrum, peptide, Residue::AIon,  z );
      }
      if (add_x_ions_)
      {
        addPrefixAndSuffixIons_(spectrum, peptide, Residue::XIon, z);
      }
      if (add_c_ions_)
      {
        addPrefixAndSuffixIons_(spectrum, peptide, Residue::CIon, z);
      }
      if (add_z_ions_)
      {
        addPrefixAndSuffixIons_(spectrum, peptide, Residue::ZIon, z);
      }
    }


    std::sort(spectrum.begin(), spectrum.end());


    return;
  }

  void TheoreticalSpectrumGenerator::addPrefixAndSuffixIons_(std::vector<float>& spectrum, const OpenMS::AASequence& peptide, Residue::ResidueType res_type, int charge)
  {
    if (peptide.empty())
    {
      cout << "Warning: Attempt at creating Prefix and Suffix Ions Spectrum from empty string!" << endl;
      return;
    }

    if (res_type == Residue::AIon || res_type == Residue::BIon || res_type == Residue::CIon)
    {
      double mono_weight(Constants::PROTON_MASS_U * charge);
      if (peptide.hasNTerminalModification())
      {
        mono_weight += peptide.getNTerminalModification()->getDiffMonoMass();
      }

      switch (res_type)
      {
        case Residue::AIon: mono_weight += Residue::getInternalToAIon().getMonoWeight(); break;
        case Residue::BIon: mono_weight += Residue::getInternalToBIon().getMonoWeight(); break;
        case Residue::CIon: mono_weight += Residue::getInternalToCIon().getMonoWeight(); break;
        default: break;
      }

      Size i = 0;
      for (; i < peptide.size(); ++i)
      {
        mono_weight += peptide[i].getMonoWeight(Residue::Internal);
        double pos(mono_weight / charge);
        spectrum.emplace_back(pos);

      }
    }
    else // if (res_type == Residue::XIon || res_type == Residue::YIon || res_type == Residue::ZIon)
    {
      double mono_weight(Constants::PROTON_MASS_U * charge);
      if (peptide.hasCTerminalModification())
      {
        mono_weight += peptide.getCTerminalModification()->getDiffMonoMass();
      }

      switch (res_type)
      {
        case Residue::XIon: mono_weight += Residue::getInternalToXIon().getMonoWeight(); break;
        case Residue::YIon: mono_weight += Residue::getInternalToYIon().getMonoWeight(); break;
        case Residue::ZIon: mono_weight += Residue::getInternalToZIon().getMonoWeight(); break;
        default: break;
      }

      for (Size j = peptide.size(); j >= 1; --j)
      {
        mono_weight += peptide[j-1].getMonoWeight(Residue::Internal);
        double pos(mono_weight / charge);

        spectrum.emplace_back(pos);

      }
    }
    return;
  }

  void TheoreticalSpectrumGenerator::updateMembers_()
  {
    add_b_ions_ = param_.getValue("add_b_ions").toBool();
    add_y_ions_ = param_.getValue("add_y_ions").toBool();
    add_a_ions_ = param_.getValue("add_a_ions").toBool();
    add_c_ions_ = param_.getValue("add_c_ions").toBool();
    add_x_ions_ = param_.getValue("add_x_ions").toBool();
    add_z_ions_ = param_.getValue("add_z_ions").toBool();
    add_zp1_ions_ = param_.getValue("add_zp1_ions").toBool();
    add_zp2_ions_ = param_.getValue("add_zp2_ions").toBool();
    add_d_ions_ = param_.getValue("add_d_ions").toBool();
    add_v_ions_ = param_.getValue("add_v_ions").toBool();
    add_w_ions_ = param_.getValue("add_w_ions").toBool();
    add_first_prefix_ion_ = param_.getValue("add_first_prefix_ion").toBool();
    add_losses_ = param_.getValue("add_losses").toBool();
    add_term_losses_ = param_.getValue("add_term_losses").toBool();
    add_metainfo_ = param_.getValue("add_metainfo").toBool();
    add_isotopes_ = param_.getValue("isotope_model") != "none";
    add_internal_fragments_ = param_.getValue("add_internal_fragments").toBool();
    if (param_.getValue("isotope_model") == "coarse") isotope_model_ = 1;
    else if (param_.getValue("isotope_model") == "fine") isotope_model_ = 2;
    else isotope_model_ = 0; // 'none': reset, otherwise a previous setting would linger
    sort_by_position_ = param_.getValue("sort_by_position").toBool();
    add_precursor_peaks_ = param_.getValue("add_precursor_peaks").toBool();
    add_all_precursor_charges_ = param_.getValue("add_all_precursor_charges").toBool();
    add_abundant_immonium_ions_ = param_.getValue("add_abundant_immonium_ions").toBool();
    a_intensity_ = (double)param_.getValue("a_intensity");
    b_intensity_ = (double)param_.getValue("b_intensity");
    c_intensity_ = (double)param_.getValue("c_intensity");
    x_intensity_ = (double)param_.getValue("x_intensity");
    y_intensity_ = (double)param_.getValue("y_intensity");
    z_intensity_ = (double)param_.getValue("z_intensity");
    d_intensity_ = (double)param_.getValue("d_intensity");
    v_intensity_ = (double)param_.getValue("v_intensity");
    w_intensity_ = (double)param_.getValue("w_intensity");
    max_isotope_ = (Int)param_.getValue("max_isotope");
    max_isotope_probability_ = param_.getValue("max_isotope_probability");
    rel_loss_intensity_ = (double)param_.getValue("relative_loss_intensity");
    pre_int_ = (double)param_.getValue("precursor_intensity");
    pre_int_H2O_ = (double)param_.getValue("precursor_H2O_intensity");
    pre_int_NH3_ = (double)param_.getValue("precursor_NH3_intensity");
  }

} // end namespace OpenMS
