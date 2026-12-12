// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Andreas Bertsch $
// --------------------------------------------------------------------------

#include <OpenMS/CHEMISTRY/ResidueModification.h>
#include <OpenMS/FORMAT/HANDLERS/UnimodXMLHandler.h>

#include <algorithm>
#include <array>

using namespace std;

namespace OpenMS::Internal
{
    namespace
    {
      // Unimod records that describe fragment-ion series formed "inside the mass spectrometer" (b-, c-, x- and
      // z-type-ion), not modifications of the analyte. As modifications they would win mass-based lookups of
      // terminal mass deltas that match nothing else (e.g. -17.026549 at any N-terminus as 'z-type-ion'), so they
      // are not read.
      constexpr std::array<Int, 4> fragment_ion_record_ids{2132, 2141, 2142, 2143};

      bool isFragmentIonRecord(Int record_id)
      {
        return std::find(fragment_ion_record_ids.begin(), fragment_ion_record_ids.end(), record_id) != fragment_ion_record_ids.end();
      }
    }


    UnimodXMLHandler::UnimodXMLHandler(vector<ResidueModification*>& mods, const std::string& filename) :
      XMLHandler(filename, "2.0"),
      avge_mass_(0.0),
      mono_mass_(0.0),
      modification_(nullptr),
      modifications_(mods)
    {
    }

    UnimodXMLHandler::~UnimodXMLHandler()
    = default;

    void UnimodXMLHandler::onStartElement(const char16_t* qname, const XMLAttributes& attributes)
    {

      tag_ =std::string(sm_.convert(qname));

      // new modification?
      if (tag_ == "umod:mod" || tag_ == "mod")
      {
        sites_.clear();
        modification_ = new ResidueModification();
        modification_->setProvenance(ResidueModification::CV); // unimod.xml and custom_mods.xml
        std::string title(attributeAsString_(attributes, "title"));
        modification_->setId(title);

        std::string full_name(attributeAsString_(attributes, "full_name"));
        // StringUtils::substitute(full_name, "®", ""); // remove damn character (will be interpreted differently across platforms)
        // deleted this in the unimod.xml file
        modification_->setFullName(full_name);

        Int record_id(attributeAsInt_(attributes, "record_id"));
        modification_->setUniModRecordId(record_id);
        return;
      }

      // which residues are allowed?
      if (tag_ == "umod:specificity" || tag_ == "specificity")
      {
        // neutral_loss_diff_formula_ = EmpiricalFormula();
        neutral_loss_diff_formula_.clear();

        // classification of mod
        // TODO do this for all mods, do not overwrite for each specificity
        std::string classification(attributeAsString_(attributes, "classification"));
        modification_->setSourceClassification(classification);

        // allowed site
        std::string site = attributeAsString_(attributes, "site");
        //sites_.push_back(site);

        // allowed positions
        ResidueModification::TermSpecificity position = ResidueModification::ANYWHERE;
        std::string pos(attributeAsString_(attributes, "position"));
        if (pos == "Anywhere")
        {
          position = ResidueModification::ANYWHERE;
        }
        else if (pos == "Protein N-term")
        {
          position = ResidueModification::PROTEIN_N_TERM;
        }
        else if (pos == "Protein C-term")
        {
          position = ResidueModification::PROTEIN_C_TERM;
        }
        else if (pos == "Any C-term")
        {
          position = ResidueModification::C_TERM;
        }
        else if (pos == "Any N-term")
        {
          position = ResidueModification::N_TERM;
        }
        else
        {
          warning(LOAD,std::string("Don't know allowed position called: '") + pos  + "' - setting to anywhere");
        }

        // Some Unimod entries combine a terminal site with position "Anywhere"
        // (e.g. Methyl:2H(3), Methyl:13C(1)2H(2)). A terminus cannot be "anywhere",
        // so treat these as "Any N-term"/"Any C-term" instead of as a modification
        // of any residue.
        if (position == ResidueModification::ANYWHERE)
        {
          if (site == "N-term")
          {
            position = ResidueModification::N_TERM;
          }
          else if (site == "C-term")
          {
            position = ResidueModification::C_TERM;
          }
        }

        was_valid_peptide_modification_ = true;
        term_specs_.push_back(position);
        if (site.size() > 1)
        {
          site = "X"; // C-term/N-term
        }
        sites_.push_back(site[0]);
        return;
      }


      if (tag_ == "umod:NeutralLoss" || tag_ == "NeutralLoss")
      {
        // mono_mass="97.976896" avge_mass="97.9952" flag="false"
        //                               composition="H(3) O(4) P">
        neutral_loss_mono_mass_ = attributeAsDouble_(attributes, "mono_mass");
        neutral_loss_avge_mass_ = attributeAsDouble_(attributes, "avge_mass");
        collect_elements_ = true;
        return;
      }

      // delta mass definitions?
      if (tag_ == "umod:delta" || tag_ == "delta")
      {
        // avge_mass="-0.9848" mono_mass="-0.984016" composition="H N O(-1)" >
        avge_mass_ = StringUtils::toDouble(sm_.convert(attributes.valueByIndex(attributes.index(sm_.convert("avge_mass").c_str()))));
        mono_mass_ = StringUtils::toDouble(sm_.convert(attributes.valueByIndex(attributes.index(sm_.convert("mono_mass").c_str()))));
        collect_elements_ = true;
        return;
      }

      // <umod:element symbol="H" number="1"/>
      // Only elements below <delta> and <NeutralLoss> belong to the modification; those below
      // <Ignore>, <aa> and <brick> describe something else and are skipped (see #collect_elements_).
      if ((tag_ == "umod:element" || tag_ == "element") && collect_elements_)
      {
        std::string symbol = sm_.convert(attributes.valueByIndex(attributes.index(sm_.convert("symbol").c_str())));
        std::string num = sm_.convert(attributes.valueByIndex(attributes.index(sm_.convert("number").c_str())));
        std::string isotope, tmp_symbol;
        for (Size i = 0; i != symbol.size(); ++i)
        {
          if (isdigit(symbol[i]))
          {
            isotope += symbol[i];
          }
          else
          {
            tmp_symbol += symbol[i];
          }
        }

        std::string formula;
        if (!isotope.empty())
        {
          formula = '(' + isotope + ')' + tmp_symbol + std::string(num);
        }
        else
        {
          formula = tmp_symbol + num;
        }
        diff_formula_ += EmpiricalFormula(formula);
      }
    }

    void UnimodXMLHandler::onEndElement(const char16_t* qname)
    {
      tag_ =std::string(sm_.convert(qname));

      // write the modifications to vector
      if (tag_ == "umod:mod" || tag_ == "mod")
      {
        modification_->setDiffAverageMass(avge_mass_);
        modification_->setDiffMonoMass(mono_mass_);
        modification_->setDiffFormula(diff_formula_);
        // a fragment-ion record gives no modification (see isFragmentIonRecord)
        const Size n_sites = isFragmentIonRecord(modification_->getUniModRecordId()) ? 0 : sites_.size();
        for (Size i = 0; i != n_sites; ++i)
        {
          ResidueModification* new_mod = new ResidueModification(*modification_);
          new_mod->setOrigin(sites_[i]);
          new_mod->setTermSpecificity(term_specs_[i]);
          new_mod->setNeutralLossDiffFormulas(neutral_loss_diff_formulas_[i]);
          new_mod->setNeutralLossMonoMasses(neutral_loss_mono_masses_all_[i]);
          new_mod->setNeutralLossAverageMasses(neutral_loss_avg_masses_all_[i]);
          modifications_.push_back(new_mod);
        }

        avge_mass_ = 0.0;
        mono_mass_ = 0.0;
        diff_formula_ = EmpiricalFormula();
        collect_elements_ = false;
        term_specs_.clear();
        sites_.clear();
        neutral_loss_diff_formulas_.clear();
        neutral_loss_mono_masses_all_.clear();
        neutral_loss_avg_masses_all_.clear();

        delete modification_;
        return;
      }

      if (tag_ == "umod:specificity" || tag_ == "specificity")
      {
        if (was_valid_peptide_modification_) // as we exclude "Protein" modifications (see above)
        {
          neutral_loss_diff_formulas_.push_back(neutral_loss_diff_formula_);
          neutral_loss_mono_masses_all_.push_back(neutral_loss_mono_masses_);
          neutral_loss_avg_masses_all_.push_back(neutral_loss_avg_masses_);
          neutral_loss_diff_formula_.clear();
          neutral_loss_mono_masses_.clear();
          neutral_loss_avg_masses_.clear();
        }
      }

      if (tag_ == "umod:delta" || tag_ == "delta")
      {
        collect_elements_ = false;
        return;
      }

      if (tag_ == "umod:NeutralLoss" || tag_ == "NeutralLoss")
      {
        collect_elements_ = false;
        if (!diff_formula_.isEmpty())
        {
          // now diff_formula_ contains the neutral loss diff formula
          neutral_loss_diff_formula_.push_back(diff_formula_);
          neutral_loss_mono_masses_.push_back(neutral_loss_mono_mass_);
          neutral_loss_avg_masses_.push_back(neutral_loss_avge_mass_);
          diff_formula_ = EmpiricalFormula();
        }
      }
    }

    void UnimodXMLHandler::onCharacters(const char16_t* /*chars*/, Size /*length*/)
    {
      // nothing to do here
    }

} // namespace OpenMS    // namespace Internal
