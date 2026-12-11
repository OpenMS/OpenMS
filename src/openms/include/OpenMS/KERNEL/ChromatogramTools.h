// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Andreas Bertsch $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/CONCEPT/Types.h>
#include <OpenMS/KERNEL/MSChromatogram.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/KERNEL/RangeUtils.h>
#include <OpenMS/CONCEPT/LogStream.h>

#include <map>

namespace OpenMS
{
  /**
    @brief Conversion class to convert chromatograms

    There are basically two methods implemented, conversion of
    chromatograms into spectra representation and vice versa.

    @ingroup Kernel
  */
  class ChromatogramTools
  {
public:
    /// @name Constructors and destructors
    //@{
    /// default constructor
    ChromatogramTools() = default;

    /// copy constructor
    ChromatogramTools(const ChromatogramTools&) = default;

    /// destructor
    virtual ~ChromatogramTools() = default;

    //@}

    /// @name Accessors
    //@{
    /**
      @brief converts the chromatogram to a list of spectra with instrument settings

      This conversion may be necessary as most of the spectra formats do not support
      chromatograms, except of mzML. However, most formats support e.g. SRM chromatogram
      as a list of spectra with instrument settings SRM and a separate spectrum for
      each data point. The disadvantage of storing chromatograms in spectra is its
      exhaustive memory consumption.
    */
    template <typename ExperimentType>
    void convertChromatogramsToSpectra(ExperimentType & exp)
    {
      for (const auto& chrom : exp.getChromatograms())
      {
        // for each peak add a new spectrum
        for (const auto& peak : chrom)
        {
          typename ExperimentType::SpectrumType spec;

          // add precursor and product peaks to spectrum settings
          spec.getPrecursors().push_back(chrom.getPrecursor());
          spec.getProducts().push_back(chrom.getProduct());
          spec.setRT(peak.getRT());
          spec.setMSLevel(2);
          spec.setInstrumentSettings(chrom.getInstrumentSettings());
          spec.setAcquisitionInfo(chrom.getAcquisitionInfo());
          spec.setSourceFile(chrom.getSourceFile());

          // TODO implement others
          if (chrom.getChromatogramType() == ChromatogramSettings::ChromatogramType::SELECTED_REACTION_MONITORING_CHROMATOGRAM)
          {
            spec.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::SRM);
          }
          else if (chrom.getChromatogramType() == ChromatogramSettings::ChromatogramType::SELECTED_ION_MONITORING_CHROMATOGRAM)
          {
            spec.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::SIM);
          }

          // new spec contains one peak, with product m/z and intensity
          spec.emplace_back(chrom.getMZ(), peak.getIntensity());
          exp.addSpectrum(std::move(spec));
        }
      }

      exp.setChromatograms(std::vector<MSChromatogram >());
    }

    /**
      @brief converts e.g. SRM spectra to chromatograms

      This conversion is necessary to convert chromatograms, e.g. from SRM or MRM
      experiments to real chromatograms. mzML 1.1.0 has support for chromatograms
      which can be stored much more efficiently than spectra based chromatograms.
      However, most other file formats do not support chromatograms.

      @param[in,out] exp the experiment to be converted.
      @param[in] remove_spectra if set to true, the chromatogram spectra are removed from the experiment.
      @param[in] force_conversion Convert even if ScanMode is not SRM or if there are no precursors (e.g. GC-MS data)
    */
    template <typename ExperimentType>
    void convertSpectraToChromatograms(ExperimentType & exp, bool remove_spectra = false, bool force_conversion = false)
    {
      typedef typename ExperimentType::SpectrumType SpectrumType;
      std::map<double, std::map<double, std::vector<SpectrumType> > > chroms;
      std::map<double, MSChromatogram > chroms_xic;
      for (typename ExperimentType::ConstIterator it = exp.begin(); it != exp.end(); ++it)
      {
        // TODO other types (for other scan modes, warning here makes no sense as it would also warn on simple mass spectra)
        if (it->getInstrumentSettings().getScanMode() == InstrumentSettings::ScanMode::SRM || force_conversion)
        {
          // exactly one precursor and one product ion
          if (it->getPrecursors().size() == 1 && it->size() == 1)
          {
            chroms[it->getPrecursors().begin()->getMZ()][it->begin()->getMZ()].push_back(*it);
          }
          // Exactly one precursor and more than one product ion.
          // This is how some converters (e.g. ReAdW 4.0.2) store SRM data,
          // collecting all information from one precursor in a single
          // pseudo-spectrum
          else if (it->getPrecursors().size() == 1 && it->size() > 0)
          {
            for (Size peak_idx = 0; peak_idx < it->size(); peak_idx++)
            {
              // copy spectrum and delete all data, but keep metadata, then add single peak
              SpectrumType dummy = *it;
              dummy.clear(false);
              dummy.push_back((*it)[peak_idx]);
              // the chromatograms of one spectrum would share its native ID otherwise (mzML requires unique ids)
              dummy.setNativeID(it->getNativeID() + " product=" + StringUtils::toStr((*it)[peak_idx].getMZ()));
              chroms[it->getPrecursors().begin()->getMZ()][(*it)[peak_idx].getMZ()].push_back(dummy);
            }
          }
          // We have no precursor, so this may be a MS1 chromatogram scan (as encountered in GC-MS)
          else if (force_conversion)
          {
            for (const auto& p : *it)
            {
              const double mz = p.getMZ();
              auto [xic_it, inserted] = chroms_xic.try_emplace(mz);
              MSChromatogram& xic = xic_it->second;
              if (inserted)
              {
                // new chromatogram; the native ID must be unique (mzML requires it) and the m/z is the key here
                xic.setNativeID("XIC mz=" + StringUtils::toStr(mz));
                xic.getPrecursor().setMZ(mz);
                // xic.setProduct(prod); // probably no product
                xic.setInstrumentSettings(it->getInstrumentSettings());
                xic.getPrecursor().setMetaValue("description", std::string("XIC @ " + StringUtils::toStr(mz)));
                xic.setAcquisitionInfo(it->getAcquisitionInfo());
                xic.setSourceFile(it->getSourceFile());
              }
              xic.emplace_back(it->getRT(), p.getIntensity());
            }
          }
          else
          {
            OPENMS_LOG_WARN << "ChromatogramTools: need exactly one precursor (given " << it->getPrecursors().size() <<
            ") and one or more product ions (" << it->size() << "), skipping conversion of this spectrum to chromatogram. If this is a MS1 chromatogram, please force conversion (e.g. with -convert_to_chromatograms)." << std::endl;
          }
        }
      }

      // Add the XIC chromatograms
      for (auto& [mz, chrom] : chroms_xic)
      {
        exp.addChromatogram(std::move(chrom));
      }

      // Add the SRM chromatograms
      for (const auto& [precursor_mz, products] : chroms)
      {
        for (const auto& [product_mz, spectra] : products)
        {
          const SpectrumType& first = spectra.front();
          typename ExperimentType::ChromatogramType chrom;
          chrom.setPrecursor(first.getPrecursors().front());
          Product prod;
          prod.setMZ(product_mz);
          chrom.setProduct(prod);
          chrom.setInstrumentSettings(first.getInstrumentSettings());
          chrom.setAcquisitionInfo(first.getAcquisitionInfo());
          chrom.setSourceFile(first.getSourceFile());

          for (const auto& spec : spectra)
          {
            typename ExperimentType::ChromatogramType::PeakType p;
            p.setRT(spec.getRT());
            p.setIntensity(spec.begin()->getIntensity());
            chrom.push_back(p);
          }

          chrom.setNativeID("chromatogram=" + first.getNativeID());               // TODO native id?
          chrom.setChromatogramType(ChromatogramSettings::ChromatogramType::SELECTED_REACTION_MONITORING_CHROMATOGRAM);
          exp.addChromatogram(std::move(chrom));
        }
      }

      if (remove_spectra)
      {
        std::erase_if(exp.getSpectra(), HasScanMode<SpectrumType>(static_cast<Int>(InstrumentSettings::ScanMode::SRM)));
      }
    }

    //@}
  };
} // namespace OpenMS

