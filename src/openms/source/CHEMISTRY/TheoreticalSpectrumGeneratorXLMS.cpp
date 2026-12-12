// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Eugen Netz $
// $Authors: Eugen Netz $
// --------------------------------------------------------------------------

#include <OpenMS/CHEMISTRY/TheoreticalSpectrumGeneratorXLMS.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/KERNEL/MSSpectrum.h>

#include <optional>


using namespace std;

namespace OpenMS
{

  TheoreticalSpectrumGeneratorXLMS::TheoreticalSpectrumGeneratorXLMS() :
    DefaultParamHandler("TheoreticalSpectrumGeneratorXLMS")
  {
    // TODO only partly functional (second isotopic peak if max_isotope = 2)
    defaults_.setValue("add_isotopes", "false", "If set to 1 isotope peaks of the product ion peaks are added");
    defaults_.setValidStrings("add_isotopes", {"true","false"});

    defaults_.setValue("max_isotope", 2, "Defines the maximal isotopic peak which is added, add_isotopes must be set to 1");

    defaults_.setValue("add_metainfo", "true", "Adds the type of peaks as metainfo to the peaks, like y8+, [M-H2O+2H]++");
    defaults_.setValidStrings("add_metainfo", {"true","false"});

    defaults_.setValue("add_charges", "true", "Adds the charges to a DataArray of the spectrum");
    defaults_.setValidStrings("add_charges", {"true","false"});

    defaults_.setValue("add_losses", "false", "Adds common losses to those ion expect to have them, only water and ammonia loss is considered");
    defaults_.setValidStrings("add_losses", {"true","false"});

    defaults_.setValue("add_precursor_peaks", "true", "Adds peaks of the precursor to the spectrum, which happen to occur sometimes");
    defaults_.setValidStrings("add_precursor_peaks", {"true","false"});

    // TODO not functional yet
    defaults_.setValue("add_abundant_immonium_ions", "false", "Add most abundant immonium ions");
    defaults_.setValidStrings("add_abundant_immonium_ions", {"true","false"});

    defaults_.setValue("add_k_linked_ions", "true", "Add RES-Linked ions, which are specific to XLMS");
    defaults_.setValidStrings("add_k_linked_ions", {"true","false"});

    // TODO not functional yet
    defaults_.setValue("add_first_prefix_ion", "true", "If set to true e.g. b1 ions are added");
    defaults_.setValidStrings("add_first_prefix_ion", {"true","false"});

    defaults_.setValue("add_y_ions", "true", "Add peaks of y-ions to the spectrum");
    defaults_.setValidStrings("add_y_ions", {"true","false"});

    defaults_.setValue("add_b_ions", "true", "Add peaks of b-ions to the spectrum");
    defaults_.setValidStrings("add_b_ions", {"true","false"});

    defaults_.setValue("add_a_ions", "true", "Add peaks of a-ions to the spectrum");
    defaults_.setValidStrings("add_a_ions", {"true","false"});

    defaults_.setValue("add_c_ions", "false", "Add peaks of c-ions to the spectrum");
    defaults_.setValidStrings("add_c_ions", {"true","false"});

    defaults_.setValue("add_x_ions", "false", "Add peaks of  x-ions to the spectrum");
    defaults_.setValidStrings("add_x_ions", {"true","false"});

    defaults_.setValue("add_z_ions", "false", "Add peaks of z-ions to the spectrum");
    defaults_.setValidStrings("add_z_ions", {"true","false"});


    // intensity options of the ions
    defaults_.setValue("y_intensity", 1.0, "Intensity of the y-ions");
    defaults_.setValue("b_intensity", 1.0, "Intensity of the b-ions");
    defaults_.setValue("a_intensity", 1.0, "Intensity of the a-ions");
    defaults_.setValue("c_intensity", 1.0, "Intensity of the c-ions");
    defaults_.setValue("x_intensity", 1.0, "Intensity of the x-ions");
    defaults_.setValue("z_intensity", 1.0, "Intensity of the z-ions");

    defaults_.setValue("relative_loss_intensity", 0.1, "Intensity of loss ions, in relation to the intact ion intensity");

    // precursor intensity
    defaults_.setValue("precursor_intensity", 1.0, "Intensity of the precursor peak");
    defaults_.setValue("precursor_H2O_intensity", 1.0, "Intensity of the H2O loss peak of the precursor");
    defaults_.setValue("precursor_NH3_intensity", 1.0, "Intensity of the NH3 loss peak of the precursor");

    defaultsToParam_();

    // preprocess loss_db_, a database of H2O and NH3 losses for all residues
    AASequence residues = AASequence::fromString("RHKDESTNQCUGPAVILMFYW");
    for (Size i = 0; i < residues.size(); ++i)
    {
      LossIndex residue_losses;
      loss_db_.insert(std::make_pair(residues[i].getOneLetterCode(), residue_losses));
      if (residues[i].hasNeutralLoss())
      {
        vector<EmpiricalFormula> loss_formulas = residues[i].getLossFormulas();
        for (Size k = 0; k != loss_formulas.size(); ++k)
        {
          std::string loss_name = loss_formulas[k].toString();
          if (loss_name == "H2O1") // for now only these most common losses are considered
          {
            if (loss_H2O_ < 1)
            {
              loss_H2O_ = loss_formulas[k].getMonoWeight();
            }
            loss_db_[residues[i].getOneLetterCode()].has_H2O_loss = true;
          }

          if (loss_name == "H3N1")
          {
            if (loss_NH3_ < 1)
            {
              loss_NH3_ = loss_formulas[k].getMonoWeight();
            }
            loss_db_[residues[i].getOneLetterCode()].has_NH3_loss = true;
          }
        }
      }
    }
  }

  TheoreticalSpectrumGeneratorXLMS::TheoreticalSpectrumGeneratorXLMS(const TheoreticalSpectrumGeneratorXLMS& rhs) = default;

  TheoreticalSpectrumGeneratorXLMS& TheoreticalSpectrumGeneratorXLMS::operator=(const TheoreticalSpectrumGeneratorXLMS& rhs) = default;

  TheoreticalSpectrumGeneratorXLMS::~TheoreticalSpectrumGeneratorXLMS() = default;

  namespace
  {
    /// mass that converts an internal fragment into an ion of the given type (0 for non-fragment types)
    double internalToIonWeight(Residue::ResidueType res_type)
    {
      switch (res_type)
      {
        case Residue::AIon: return Residue::getInternalToAIon().getMonoWeight();
        case Residue::BIon: return Residue::getInternalToBIon().getMonoWeight();
        case Residue::CIon: return Residue::getInternalToCIon().getMonoWeight();
        case Residue::XIon: return Residue::getInternalToXIon().getMonoWeight();
        case Residue::YIon: return Residue::getInternalToYIon().getMonoWeight();
        case Residue::ZIon: return Residue::getInternalToZIon().getMonoWeight();
        default: return 0.0;
      }
    }

    bool isPrefixIon(Residue::ResidueType res_type)
    {
      return res_type == Residue::AIon || res_type == Residue::BIon || res_type == Residue::CIon;
    }

    /// ion name without the closing bracket, e.g. "[alpha|xi$b3"
    std::string ionNameBase(const std::string& ion_type, Residue::ResidueType res_type, Size frag_index)
    {
      return "[" + ion_type + "$" + Residue::residueTypeToIonLetter(res_type) + StringUtils::toStr(frag_index);
    }
  }

  std::array<std::pair<bool, Residue::ResidueType>, 6> TheoreticalSpectrumGeneratorXLMS::ionTypes_() const
  {
    // the order determines the order in which peaks are added
    return {{{add_b_ions_, Residue::BIon}, {add_y_ions_, Residue::YIon}, {add_a_ions_, Residue::AIon},
             {add_x_ions_, Residue::XIon}, {add_c_ions_, Residue::CIon}, {add_z_ions_, Residue::ZIon}}};
  }

  double TheoreticalSpectrumGeneratorXLMS::ionIntensity_(Residue::ResidueType res_type, const AASequence& peptide) const
  {
    switch (res_type)
    {
      case Residue::AIon: return a_intensity_;
      case Residue::BIon: return b_intensity_;
      case Residue::CIon: if (peptide.size() < 2) throw Exception::InvalidSize(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, 1, "peptide must have at least 2 residues for c-ion generation"); return c_intensity_;
      case Residue::XIon: if (peptide.size() < 2) throw Exception::InvalidSize(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, 1, "peptide must have at least 2 residues for x-ion generation"); return x_intensity_;
      case Residue::YIon: return y_intensity_;
      case Residue::ZIon: return z_intensity_;
      default: return 1.0;
    }
  }

  void TheoreticalSpectrumGeneratorXLMS::loadDataArrays_(const PeakSpectrum& spectrum, DataArrays::IntegerDataArray& charges, DataArrays::StringDataArray& ion_names) const
  {
    // copy (not move) the existing arrays, so the spectrum stays untouched if peak generation throws
    if (add_charges_)
    {
      if (!spectrum.getIntegerDataArrays().empty())
      {
        charges = spectrum.getIntegerDataArrays()[0];
      }
      charges.setName("charge");
    }
    if (add_metainfo_)
    {
      if (!spectrum.getStringDataArrays().empty())
      {
        ion_names = spectrum.getStringDataArrays()[0];
      }
      ion_names.setName(Constants::UserParam::IonNames);
    }
  }

  void TheoreticalSpectrumGeneratorXLMS::storeDataArraysAndSort_(PeakSpectrum& spectrum, DataArrays::IntegerDataArray& charges, DataArrays::StringDataArray& ion_names) const
  {
    if (add_charges_)
    {
      if (!spectrum.getIntegerDataArrays().empty())
      {
        spectrum.getIntegerDataArrays()[0] = std::move(charges);
      }
      else
      {
        spectrum.getIntegerDataArrays().push_back(std::move(charges));
      }
    }
    if (add_metainfo_)
    {
      if (!spectrum.getStringDataArrays().empty())
      {
        spectrum.getStringDataArrays()[0] = std::move(ion_names);
      }
      else
      {
        spectrum.getStringDataArrays().push_back(std::move(ion_names));
      }
    }
    spectrum.sortByPosition();
  }

  void TheoreticalSpectrumGeneratorXLMS::getLinearIonSpectrum(PeakSpectrum & spectrum, AASequence & peptide, Size link_pos, bool frag_alpha, int charge, Size link_pos_2) const
  {
    PeakSpectrum::IntegerDataArray charges;
    PeakSpectrum::StringDataArray ion_names;
    loadDataArrays_(spectrum, charges, ion_names);

    std::vector< LossIndex > forward_losses;
    std::vector< LossIndex > backward_losses;

    if (add_losses_)
    {
      forward_losses = getForwardLosses_(peptide);
      backward_losses = getBackwardLosses_(peptide);
    }

    for (Int z = 1; z <= charge; ++z)
    {
      for (const auto& [enabled, res_type] : ionTypes_())
      {
        if (enabled)
        {
          addLinearPeaks_(spectrum, charges, ion_names, peptide, link_pos, frag_alpha, res_type, forward_losses, backward_losses, z, link_pos_2);
        }
      }
    }

    storeDataArraysAndSort_(spectrum, charges, ion_names);
  }

  void TheoreticalSpectrumGeneratorXLMS::addLinearPeaks_(PeakSpectrum & spectrum, DataArrays::IntegerDataArray & charges, DataArrays::StringDataArray & ion_names, AASequence & peptide, Size link_pos, bool frag_alpha, Residue::ResidueType res_type, std::vector< LossIndex > & forward_losses, std::vector< LossIndex > & backward_losses, int charge, Size link_pos_2) const
  {
    if (peptide.empty())
    {
      cout << "Warning: Attempt at creating XLink Ions Spectrum from empty string!" << endl;
      return;
    }

    const std::string ion_type = frag_alpha ? "alpha|ci" : "beta|ci";

    // second link position, in case of a loop-link
    const Size link_pos_B = (link_pos_2 == 0) ? link_pos : link_pos_2;

    const double intensity = ionIntensity_(res_type, peptide);

    // adds the peak, its losses and its second isotopic peak
    auto addIon = [&](double mono_weight, int frag_index, std::vector< LossIndex >& losses, Size loss_index)
    {
      double pos(mono_weight / static_cast<double>(charge));
      addPeak_(spectrum, charges, ion_names, pos, intensity, res_type, frag_index, charge, ion_type);
      if (add_losses_)
      {
        addLinearIonLosses_(spectrum, charges, ion_names, mono_weight, res_type, frag_index, intensity, charge, ion_type, losses[loss_index]);
      }
      if (add_isotopes_ && max_isotope_ >= 2) // add second isotopic peak with fast method, if two or more peaks are asked for
      {
        pos += Constants::C13C12_MASSDIFF_U / static_cast<double>(charge);
        addPeak_(spectrum, charges, ion_names, pos, intensity, res_type, frag_index, charge, ion_type);
      }
    };

    double mono_weight(Constants::PROTON_MASS_U * static_cast<double>(charge));
    if (isPrefixIon(res_type))
    {
      if (peptide.hasNTerminalModification())
      {
        mono_weight += peptide.getNTerminalModification()->getDiffMonoMass();
      }
      mono_weight += internalToIonWeight(res_type);

      for (Size i = 0; i < link_pos; ++i)
      {
        mono_weight += peptide[i].getMonoWeight(Residue::Internal);
        addIon(mono_weight, i + 1, forward_losses, i);
      }
    }
    else // x-, y- or z-ion
    {
      if (peptide.hasCTerminalModification())
      {
        mono_weight += peptide.getCTerminalModification()->getDiffMonoMass();
      }
      mono_weight += internalToIonWeight(res_type);

      for (Size i = peptide.size()-1; i > link_pos_B; --i)
      {
        mono_weight += peptide[i].getMonoWeight(Residue::Internal);
        addIon(mono_weight, peptide.size() - i, backward_losses, i);
      }
    }
  }

  void TheoreticalSpectrumGeneratorXLMS::getXLinkIonSpectrum(PeakSpectrum & spectrum, AASequence & peptide, Size link_pos, double precursor_mass, bool frag_alpha, int mincharge, int maxcharge, Size link_pos_2) const
  {
    PeakSpectrum::IntegerDataArray charges;
    PeakSpectrum::StringDataArray ion_names;
    loadDataArrays_(spectrum, charges, ion_names);

    std::vector< LossIndex > forward_losses;
    std::vector< LossIndex > backward_losses;

    if (add_losses_)
    {
      forward_losses = getForwardLosses_(peptide);
      backward_losses = getBackwardLosses_(peptide);
    }

    for (Int z = mincharge; z <= maxcharge; ++z)
    {
      for (const auto& [enabled, res_type] : ionTypes_())
      {
        if (enabled)
        {
          addXLinkIonPeaks_(spectrum, charges, ion_names, peptide, link_pos, precursor_mass, frag_alpha, res_type, forward_losses, backward_losses, z, link_pos_2);
        }
      }
      if (add_k_linked_ions_)
      {
        addKLinkedIonPeaks_(spectrum, charges, ion_names, peptide, link_pos, precursor_mass, frag_alpha, z);
      }
    }

    if (add_precursor_peaks_)
    {
      addPrecursorPeaks_(spectrum, charges, ion_names, precursor_mass, maxcharge);
    }

    storeDataArraysAndSort_(spectrum, charges, ion_names);
  }

  void TheoreticalSpectrumGeneratorXLMS::addXLinkIonPeaks_(PeakSpectrum & spectrum, DataArrays::IntegerDataArray & charges, DataArrays::StringDataArray & ion_names, AASequence & peptide, Size link_pos, double precursor_mass, bool frag_alpha, Residue::ResidueType res_type, std::vector< LossIndex > & forward_losses, std::vector< LossIndex > & backward_losses, int charge, Size link_pos_2) const
  {
    if (peptide.empty())
    {
      cout << "Warning: Attempt at creating XLink Ions Spectrum from empty string!" << endl;
      return;
    }

    // second link position, in case of a loop-link
    const Size link_pos_B = (link_pos_2 == 0) ? link_pos : link_pos_2;

    // residues in the second, unknown peptide cannot be considered for neutral losses
    addXLinkIonPeaksImpl_(spectrum, charges, ion_names, peptide, link_pos, link_pos_B, precursor_mass, frag_alpha ? "alpha|xi" : "beta|xi",
                          res_type, forward_losses, backward_losses, LossIndex{}, charge);
  }

  void TheoreticalSpectrumGeneratorXLMS::addXLinkIonPeaksImpl_(PeakSpectrum & spectrum, DataArrays::IntegerDataArray & charges, DataArrays::StringDataArray & ion_names, const AASequence & peptide, Size link_pos, Size link_pos_B, double precursor_mass, const std::string & ion_type, Residue::ResidueType res_type, const std::vector< LossIndex > & forward_losses, const std::vector< LossIndex > & backward_losses, const LossIndex & losses_peptide2, int charge) const
  {
    const double intensity = ionIntensity_(res_type, peptide);

    // adds the peak, its losses (combined with those of the second peptide) and its second isotopic peak
    auto addIon = [&](double mono_weight, int frag_index, const LossIndex* fragment_losses)
    {
      double pos(mono_weight / static_cast<double>(charge));
      addPeak_(spectrum, charges, ion_names, pos, intensity, res_type, frag_index, charge, ion_type);
      if (fragment_losses != nullptr)
      {
        LossIndex losses;
        losses.has_H2O_loss = losses_peptide2.has_H2O_loss || fragment_losses->has_H2O_loss;
        losses.has_NH3_loss = losses_peptide2.has_NH3_loss || fragment_losses->has_NH3_loss;
        addXLinkIonLosses_(spectrum, charges, ion_names, mono_weight, intensity, charge, ionNameBase(ion_type, res_type, frag_index) + "]", losses);
      }
      if (add_isotopes_ && max_isotope_ >= 2) // add second isotopic peak with fast method, if two or more peaks are asked for
      {
        pos += Constants::C13C12_MASSDIFF_U / static_cast<double>(charge);
        addPeak_(spectrum, charges, ion_names, pos, intensity, res_type, frag_index, charge, ion_type);
      }
    };

    // whole mass of both peptides + cross-link (or peptide + mono-link), converted to an internal ion
    double mono_weight((Constants::PROTON_MASS_U * static_cast<double>(charge)) + precursor_mass - Residue::getInternalToFull().getMonoWeight());

    if (isPrefixIon(res_type))
    {
      if (peptide.hasCTerminalModification())
      {
        mono_weight -= peptide.getCTerminalModification()->getDiffMonoMass();
      }
      mono_weight += internalToIonWeight(res_type);

      // subtract one residue at a time
      for (Size i = peptide.size()-1; i > link_pos_B; --i)
      {
        mono_weight -= peptide[i].getMonoWeight(Residue::Internal);
        addIon(mono_weight, i, (add_losses_ && forward_losses.size() >= i) ? &forward_losses[i-1] : nullptr);
      }
    }
    else // x-, y- or z-ion
    {
      if (peptide.hasNTerminalModification())
      {
        mono_weight -= peptide.getNTerminalModification()->getDiffMonoMass();
      }
      mono_weight += internalToIonWeight(res_type);

      // subtract one residue at a time
      for (Size i = 0; i < link_pos; ++i)
      {
        mono_weight -= peptide[i].getMonoWeight(Residue::Internal);
        addIon(mono_weight, peptide.size() - 1 - i, (add_losses_ && backward_losses.size() >= i+2) ? &backward_losses[i+1] : nullptr);
      }
    }
  }

  // helper to add a single peak to a spectrum (simple fragmentation)
  void TheoreticalSpectrumGeneratorXLMS::addPeak_(PeakSpectrum & spectrum, DataArrays::IntegerDataArray & charges, DataArrays::StringDataArray & ion_names, double pos, double intensity, Residue::ResidueType res_type, Size frag_index, int charge, std::string ion_type) const
  {
    if (pos < 0) {return;}

    Peak1D p;
    p.setMZ(pos);
    p.setIntensity(intensity);
    spectrum.push_back(p);
    if (add_metainfo_)
    {
      ion_names.emplace_back(ionNameBase(ion_type, res_type, frag_index) + "]");
    }
    if (add_charges_)
    {
      charges.push_back(charge);
    }
  }

  template <typename LossNameFn>
  void TheoreticalSpectrumGeneratorXLMS::addLossPeaks_(PeakSpectrum & spectrum, DataArrays::IntegerDataArray& charges, DataArrays::StringDataArray& ion_names, double mono_weight, double intensity, int charge, const LossNameFn& loss_ion_name, const LossIndex & losses) const
  {
    Peak1D p;
    p.setIntensity(intensity * rel_loss_intensity_);

    auto addLoss = [&](double loss_mass, const char* loss_suffix)
    {
      double mass_with_loss = mono_weight - loss_mass;
      if (mass_with_loss > 0.0)
      {
        p.setMZ(mass_with_loss / static_cast<double>(charge));
        if (add_metainfo_)
        {
          ion_names.emplace_back(loss_ion_name(loss_suffix));
        }
        if (add_charges_)
        {
          charges.push_back(charge);
        }
        spectrum.push_back(p);
      }
    };

    if (losses.has_H2O_loss)
    {
      addLoss(loss_H2O_, "-H2O1]");
    }
    if (losses.has_NH3_loss)
    {
      addLoss(loss_NH3_, "-H3N1]");
    }
  }

  void TheoreticalSpectrumGeneratorXLMS::addLinearIonLosses_(PeakSpectrum & spectrum, DataArrays::IntegerDataArray& charges, DataArrays::StringDataArray& ion_names, double mono_weight, Residue::ResidueType res_type, Size frag_index, double intensity, int charge, std::string ion_type, LossIndex & losses) const
  {
    addLossPeaks_(spectrum, charges, ion_names, mono_weight, intensity, charge,
                  [&](const char* loss_suffix) { return ionNameBase(ion_type, res_type, frag_index) + loss_suffix; }, losses);
  }

  void TheoreticalSpectrumGeneratorXLMS::addXLinkIonLosses_(PeakSpectrum & spectrum, DataArrays::IntegerDataArray& charges, DataArrays::StringDataArray& ion_names, double mono_weight, double intensity, int charge, std::string ion_name, LossIndex & losses) const
  {
    // remove final bracket, insert loss name and add the bracket again
    addLossPeaks_(spectrum, charges, ion_names, mono_weight, intensity, charge,
                  [&](const char* loss_suffix) { return StringUtils::prefix(ion_name, ion_name.size()-1) + loss_suffix; }, losses);
  }

  void TheoreticalSpectrumGeneratorXLMS::addPrecursorPeaks_(PeakSpectrum & spectrum, DataArrays::IntegerDataArray & charges, DataArrays::StringDataArray & ion_names, double precursor_mass, int charge) const
  {
    static const double H2O_mass = EmpiricalFormula("H2O").getMonoWeight();
    static const double NH3_mass = EmpiricalFormula("NH3").getMonoWeight();

    Peak1D p;
    auto addPeak = [&](double mz, double intensity, const char* name)
    {
      p.setMZ(mz);
      p.setIntensity(intensity);
      if (add_metainfo_)
      {
        ion_names.emplace_back(name);
      }
      if (add_charges_)
      {
        charges.push_back(charge);
      }
      spectrum.push_back(p);
    };
    // mono_pos is the charged mass, so the isotope offset has to be added before dividing by the charge
    auto addPeakWithIsotope = [&](double mono_pos, double intensity, const char* name)
    {
      addPeak(mono_pos / static_cast<double>(charge), intensity, name);
      if (add_isotopes_ && max_isotope_ >= 2) // add second isotopic peak with fast method, if two or more peaks are asked for
      {
        addPeak((mono_pos + Constants::C13C12_MASSDIFF_U) / static_cast<double>(charge), intensity, name);
      }
    };

    const double charged_mass = precursor_mass + (Constants::PROTON_MASS_U * static_cast<double>(charge));
    // precursor peak
    addPeakWithIsotope(charged_mass, pre_int_, "[M+H]");
    // loss peaks of the precursor: loss of water and ammonia
    addPeakWithIsotope(charged_mass - H2O_mass, pre_int_H2O_, "[M+H]-H2O");
    addPeakWithIsotope(charged_mass - NH3_mass, pre_int_NH3_, "[M+H]-NH3");
  }

  void TheoreticalSpectrumGeneratorXLMS::addKLinkedIonPeaks_(PeakSpectrum & spectrum, DataArrays::IntegerDataArray & charges, DataArrays::StringDataArray & ion_names, AASequence & peptide, Size link_pos, double precursor_mass, bool frag_alpha, int charge) const
  {
    // this fragment type is not necessary for links on peptide terminal residues (link_pos is zero for N-terminal links)
    if (link_pos == 0)
    {
      return;
    }
    double mono_weight = precursor_mass - peptide.getPrefix(link_pos).getMonoWeight(Residue::BIon);
    // same here for C-terminal links
    if (link_pos >= peptide.size())
    {
      return;
    }
    mono_weight -= peptide.getSuffix(peptide.size() - link_pos - 1).getMonoWeight(Residue::XIon);

    mono_weight += Constants::PROTON_MASS_U * static_cast<double>(charge);
    if (mono_weight < 0)
    {
      return;
    }

    // here the ion type is reversed compared to other peak types,
    // because for this special ion type, it would not make sense to call it alpha$y(n)-alpha$a(n)
    // Only one residue is left of the fragmented Peptide, so we call it a RES-linked beta
    const std::string ion_name = add_metainfo_ ? "[" + peptide[link_pos].getOneLetterCode() + "-linked-" + (frag_alpha ? "beta" : "alpha") + "]" : "";

    Peak1D p;
    p.setIntensity(1.0);
    auto addPeak = [&](double pos)
    {
      p.setMZ(pos);
      spectrum.push_back(p);
      if (add_metainfo_)
      {
        ion_names.push_back(ion_name);
      }
      if (add_charges_)
      {
        charges.push_back(charge);
      }
    };

    double pos(mono_weight / static_cast<double>(charge));
    addPeak(pos);
    if (add_isotopes_ && max_isotope_ >= 2) // add second isotopic peak with fast method, if two or more peaks are asked for
    {
      pos += Constants::C13C12_MASSDIFF_U / static_cast<double>(charge);
      addPeak(pos);
    }
  }

  void TheoreticalSpectrumGeneratorXLMS::getXLinkIonSpectrum(PeakSpectrum & spectrum, OPXLDataStructs::ProteinProteinCrossLink & crosslink, bool frag_alpha, int mincharge, int maxcharge) const
  {
    if (!crosslink.alpha)
    {
      return;
    }

    PeakSpectrum::IntegerDataArray charges;
    PeakSpectrum::StringDataArray ion_names;
    loadDataArrays_(spectrum, charges, ion_names);

    std::vector< LossIndex > forward_losses;
    std::vector< LossIndex > backward_losses;
    LossIndex losses_peptide2;

    // non-const copies, because the loss and k-linked helpers take non-const references
    AASequence alpha = *crosslink.alpha;
    AASequence beta;
    if (crosslink.beta) { beta = *crosslink.beta; }

    AASequence& peptide = frag_alpha ? alpha : beta;
    AASequence& peptide2 = frag_alpha ? beta : alpha;
    const Size link_pos = frag_alpha ? crosslink.cross_link_position.first : crosslink.cross_link_position.second;

    if (add_losses_)
    {
      losses_peptide2 = getBackwardLosses_(peptide2)[0];
      forward_losses = getForwardLosses_(peptide);
      backward_losses = getBackwardLosses_(peptide);
    }

    // computed lazily and only once: getMonoWeight() throws for residues without a mass (e.g. 'X'),
    // so it must only be evaluated if a peak actually needs it
    std::optional<double> precursor_mass_cache;
    auto precursorMass = [&]()
    {
      if (!precursor_mass_cache)
      {
        double precursor_mass = alpha.getMonoWeight() + crosslink.cross_linker_mass;
        if (!beta.empty())
        {
          precursor_mass += beta.getMonoWeight();
        }
        precursor_mass_cache = precursor_mass;
      }
      return *precursor_mass_cache;
    };

    for (Int z = mincharge; z <= maxcharge; ++z)
    {
      for (const auto& [enabled, res_type] : ionTypes_())
      {
        if (enabled)
        {
          addXLinkIonPeaks_(spectrum, charges, ion_names, crosslink, frag_alpha, res_type, forward_losses, backward_losses, losses_peptide2, z);
        }
      }
      if (add_k_linked_ions_ && !beta.empty())
      {
        addKLinkedIonPeaks_(spectrum, charges, ion_names, peptide, link_pos, precursorMass(), frag_alpha, z);
      }
    }

    if (add_precursor_peaks_)
    {
      addPrecursorPeaks_(spectrum, charges, ion_names, precursorMass(), maxcharge);
    }

    storeDataArraysAndSort_(spectrum, charges, ion_names);
  }

  void TheoreticalSpectrumGeneratorXLMS::addXLinkIonPeaks_(PeakSpectrum & spectrum, DataArrays::IntegerDataArray & charges, DataArrays::StringDataArray & ion_names, OPXLDataStructs::ProteinProteinCrossLink & crosslink, bool frag_alpha, Residue::ResidueType res_type, std::vector< LossIndex > & forward_losses, std::vector< LossIndex > & backward_losses, LossIndex & losses_peptide2, int charge) const
  {
    if (!crosslink.alpha || crosslink.alpha->empty())
    {
      cout << "Warning: Attempt at creating XLink Ions Spectrum from empty string!" << endl;
      return;
    }

    const AASequence& alpha = *crosslink.alpha;
    const AASequence empty_beta;
    const AASequence& beta = crosslink.beta ? *crosslink.beta : empty_beta;

    double precursor_mass = alpha.getMonoWeight() + crosslink.cross_linker_mass;
    if (!beta.empty())
    {
      precursor_mass += beta.getMonoWeight();
    }

    const AASequence& peptide = frag_alpha ? alpha : beta;
    const Size link_pos = frag_alpha ? crosslink.cross_link_position.first : crosslink.cross_link_position.second;

    addXLinkIonPeaksImpl_(spectrum, charges, ion_names, peptide, link_pos, link_pos, precursor_mass, frag_alpha ? "alpha|xi" : "beta|xi",
                          res_type, forward_losses, backward_losses, losses_peptide2, charge);
  }

  std::vector< TheoreticalSpectrumGeneratorXLMS::LossIndex > TheoreticalSpectrumGeneratorXLMS::getForwardLosses_(AASequence & peptide) const
  {
    // this gives us a "forward set" with incremental losses from the first to the last residue
    std::vector< LossIndex > ion_losses(peptide.size());
    ion_losses[0] = loss_db_.at(peptide[0].getOneLetterCode());
    for (Size i = 1; i < peptide.size(); ++i)
    {
      ion_losses[i].has_H2O_loss = ion_losses[i-1].has_H2O_loss || loss_db_.at(peptide[i].getOneLetterCode()).has_H2O_loss;
      ion_losses[i].has_NH3_loss = ion_losses[i-1].has_NH3_loss || loss_db_.at(peptide[i].getOneLetterCode()).has_NH3_loss;
    }
    return ion_losses;
  }

  std::vector< TheoreticalSpectrumGeneratorXLMS::LossIndex > TheoreticalSpectrumGeneratorXLMS::getBackwardLosses_(AASequence & peptide) const
  {
    // this gives us a "backward set" with incremental losses from the last to the first residue
    std::vector< LossIndex > ion_losses(peptide.size());
    ion_losses[ion_losses.size()-1] = loss_db_.at(peptide[peptide.size()-1].getOneLetterCode());
    for (Size i = ion_losses.size()-1; i > 0; --i)
    {
      ion_losses[i-1].has_H2O_loss = ion_losses[i].has_H2O_loss || loss_db_.at(peptide[i-1].getOneLetterCode()).has_H2O_loss;
      ion_losses[i-1].has_NH3_loss = ion_losses[i].has_NH3_loss || loss_db_.at(peptide[i-1].getOneLetterCode()).has_NH3_loss;
    }
    return ion_losses;
  }

  void TheoreticalSpectrumGeneratorXLMS::updateMembers_()
  {
    add_b_ions_ = param_.getValue("add_b_ions").toBool();
    add_y_ions_ = param_.getValue("add_y_ions").toBool();
    add_a_ions_ = param_.getValue("add_a_ions").toBool();
    add_c_ions_ = param_.getValue("add_c_ions").toBool();
    add_x_ions_ = param_.getValue("add_x_ions").toBool();
    add_z_ions_ = param_.getValue("add_z_ions").toBool();
    add_first_prefix_ion_ = param_.getValue("add_first_prefix_ion").toBool();
    add_losses_ = param_.getValue("add_losses").toBool();
    add_metainfo_ = param_.getValue("add_metainfo").toBool();
    add_charges_ = param_.getValue("add_charges").toBool();
    add_isotopes_ = param_.getValue("add_isotopes").toBool();
    add_precursor_peaks_ = param_.getValue("add_precursor_peaks").toBool();
    add_abundant_immonium_ions_ = param_.getValue("add_abundant_immonium_ions").toBool();
    a_intensity_ = static_cast<double>(param_.getValue("a_intensity"));
    b_intensity_ = static_cast<double>(param_.getValue("b_intensity"));
    c_intensity_ = static_cast<double>(param_.getValue("c_intensity"));
    x_intensity_ = static_cast<double>(param_.getValue("x_intensity"));
    y_intensity_ = static_cast<double>(param_.getValue("y_intensity"));
    z_intensity_ = static_cast<double>(param_.getValue("z_intensity"));
    max_isotope_ = static_cast<Int>(param_.getValue("max_isotope"));
    rel_loss_intensity_ = static_cast<double>(param_.getValue("relative_loss_intensity"));
    pre_int_ = static_cast<double>(param_.getValue("precursor_intensity"));
    pre_int_H2O_ = static_cast<double>(param_.getValue("precursor_H2O_intensity"));
    pre_int_NH3_ = static_cast<double>(param_.getValue("precursor_NH3_intensity"));
    add_k_linked_ions_ = param_.getValue("add_k_linked_ions").toBool();
  }
}
