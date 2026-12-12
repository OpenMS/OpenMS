// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Julianus Pfeuffer, Timo Sachsenberg $
// --------------------------------------------------------------------------

#include <OpenMS/ANALYSIS/QUANTITATION/IsobaricSpectrumQuantifier.h>

#include <OpenMS/ANALYSIS/ID/PrecursorPurity.h>
#include <OpenMS/ANALYSIS/QUANTITATION/IsobaricQuantitationMethod.h>
#include <OpenMS/IONMOBILITY/IMTypes.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/ML/NNLS/NonNegativeLeastSquaresSolver.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <tuple>

namespace OpenMS
{
  namespace
  {
    // the parameters of IsobaricChannelExtractor that the extraction of single spectra uses; the others
    // (activation, precursor intensity and purity filters) belong to IsobaricChannelExtractor::extractChannels()
    const std::vector<std::string> EXTRACTOR_PARAMETERS = {"reporter_mass_shift", "min_reporter_intensity",
                                                           "precursor_isotope_deviation", "purity_interpolation"};
  }

  IsobaricSpectrumQuantifier::IsobaricSpectrumQuantifier(const IsobaricQuantitationMethod& method) :
    DefaultParamHandler("IsobaricSpectrumQuantifier"),
    method_(&method),
    extractor_(&method)
  {
    // the extraction parameters, with the defaults, descriptions and restrictions of IsobaricChannelExtractor
    const Param& extractor_defaults = extractor_.getDefaults();
    for (const std::string& name : EXTRACTOR_PARAMETERS)
    {
      defaults_.insert("", extractor_defaults.copy(name));
    }
    defaults_.setValue("isotope_correction", "true", "Correct the reporter intensities for isotopic impurities of the labels "
                       "(non-negative least squares with the correction matrix of the quantitation method).");
    defaults_.setValidStrings("isotope_correction", {"true", "false"});
    defaults_.setValue("calculate_id_purity", "false", "SPS-MS3 only: also compute the MS1 precursor purity of the MS2 spectrum "
                       "(without MS3 spectra it is computed anyway: it is the purity of the quantification spectrum).");
    defaults_.setValidStrings("calculate_id_purity", {"true", "false"});

    defaultsToParam_();
  }

  const IsobaricQuantitationMethod& IsobaricSpectrumQuantifier::getMethod() const
  {
    return *method_;
  }

  void IsobaricSpectrumQuantifier::updateMembers_()
  {
    // pass the extraction parameters on (IsobaricChannelExtractor checks reporter_mass_shift for TMT 10/11-plex)
    Param extractor_param = extractor_.getParameters();
    for (const std::string& name : EXTRACTOR_PARAMETERS)
    {
      extractor_param.setValue(name, param_.getValue(name));
    }
    extractor_.setParameters(extractor_param);

    reporter_mass_shift_ = param_.getValue("reporter_mass_shift");
    min_reporter_intensity_ = param_.getValue("min_reporter_intensity");
    precursor_isotope_deviation_ = param_.getValue("precursor_isotope_deviation");
    purity_interpolation_ = param_.getValue("purity_interpolation").toBool();
    isotope_correction_ = param_.getValue("isotope_correction").toBool();
    calculate_id_purity_ = param_.getValue("calculate_id_purity").toBool();

    // the correction matrix is parsed (and validated) by the next quantify(), and only if it is used: the
    // constructor sets the default parameters, with the isotope correction on, before the caller can turn it off
    correction_matrix_ = Matrix<double>();
  }

  bool IsobaricSpectrumQuantifier::hasMS3(const MSExperiment& exp)
  {
    return std::any_of(exp.begin(), exp.end(), [](const MSSpectrum& s) { return s.getMSLevel() == 3; });
  }

  int IsobaricSpectrumQuantifier::firstProductSpectrum_(int ms2_index, const MSExperiment& exp)
  {
    // the selection of MSExperiment::getFirstProductSpectrum(), without its warning about spectra with several
    // precursors (SPS-MS3 spectra have one per SPS ion; nothing is logged per spectrum here): the first spectrum
    // of the next MS level, before one of a lower level, whose first precursor references the MS2 spectrum
    const UInt ms2_level = exp[ms2_index].getMSLevel();
    const std::string& ms2_native_id = exp[ms2_index].getNativeID();
    for (Size i = static_cast<Size>(ms2_index) + 1; i < exp.size(); ++i)
    {
      const MSSpectrum& spectrum = exp[i];
      if (spectrum.getMSLevel() < ms2_level) return -1;
      if (spectrum.getMSLevel() != ms2_level + 1 || spectrum.getPrecursors().empty()) continue;
      const std::string ref = spectrum.getPrecursors()[0].getMetaValue("spectrum_ref", "").toString();
      if (!ref.empty() && ref == ms2_native_id) return static_cast<int>(i);
    }
    return -1;
  }

  std::pair<int, int> IsobaricSpectrumQuantifier::spectrumIndices_(int ms2_index, const MSExperiment& exp, bool has_ms3, bool has_ms1)
  {
    const int quant_index = has_ms3 ? firstProductSpectrum_(ms2_index, exp) : ms2_index;
    // without MS1 spectra (e.g. only MS2 and MS3 spectra loaded), there is no survey scan; getPrecursorSpectrum()
    // would search the whole run before it for each MS2 spectrum
    return {quant_index, has_ms1 ? exp.getPrecursorSpectrum(ms2_index) : -1};
  }

  std::pair<double, double> IsobaricSpectrumQuantifier::purities_(int quant_index, int id_index, int ms1_index,
                                                                  const MSExperiment& exp, bool has_ms3) const
  {
    double quant_purity = -1.0;
    double id_purity = -1.0;
    if (has_ms3 && !exp[quant_index].getPrecursors().empty())
    {
      // TODO double-check that this is the correct way to compute the purity for MS3. Currently purities are very low.
      std::vector<double> quant_purities = PrecursorPurity::computeSingleScanPrecursorPurities(quant_index, id_index, exp, precursor_isotope_deviation_);
      // average over all precursors
      quant_purity = std::accumulate(quant_purities.begin(), quant_purities.end(), 0.0) / quant_purities.size();
    }
    // without a precursor, there is no isolation window to measure the purity of
    if ((calculate_id_purity_ || !has_ms3) && !exp[id_index].getPrecursors().empty())
    {
      double ms1_purity = -1.;
      // FAIMS: the precursor spectrum must have the CV of the identified scan. Without a precursor spectrum reference,
      // getPrecursorSpectrum() returns the preceding MS1 spectrum, which can be of another CV: then take the last MS1
      // spectrum of the scan's CV before it (none: no purity). This applies only when that precursor MS1 spectrum
      // carries a CV itself: files where only MS2 spectra carry the CV keep the plain preceding MS1, as in
      // IsobaricChannelExtractor.
      const MSSpectrum& id_spec = exp[id_index];
      const bool faims = id_spec.getDriftTimeUnit() == DriftTimeUnit::FAIMS_COMPENSATION_VOLTAGE
                         && ms1_index >= 0
                         && exp[ms1_index].getDriftTimeUnit() == DriftTimeUnit::FAIMS_COMPENSATION_VOLTAGE;
      const auto same_cv = [&id_spec, faims](const MSSpectrum& s)
      {
        if (!faims) return true;
        return s.getDriftTimeUnit() == DriftTimeUnit::FAIMS_COMPENSATION_VOLTAGE
               && std::fabs(s.getDriftTime() - id_spec.getDriftTime()) < 0.01;
      };
      if (faims && ms1_index >= 0 && !same_cv(exp[ms1_index]))
      {
        int idx = id_index - 1;
        while (idx >= 0 && !(exp[idx].getMSLevel() == 1 && same_cv(exp[idx]))) { --idx; }
        ms1_index = idx;
      }
      // An MS2 with no preceding MS1 has no survey scan to measure isolation purity against (an acquisition that
      // starts mid-cycle, or an mzML filtered down to a spectrum subset). getPrecursorSpectrum() reports that as -1,
      // which is not a spectrum index: the purity is then unknown (-1).
      if (ms1_index < 0)
      {
        ms1_purity = -1.;
      }
      else if (!purity_interpolation_)
      {
        ms1_purity = PrecursorPurity::computeSingleScanPrecursorPurities(id_index, ms1_index, exp, precursor_isotope_deviation_)[0];
      }
      else
      {
        // The next MS1 spectrum of the same FAIMS compensation voltage: with FAIMS, the CVs alternate from one MS1
        // spectrum to the next, and a survey scan of another CV holds other ions
        Size next_ms1_spec = quant_index;
        do
        {
          next_ms1_spec++;
          if (next_ms1_spec >= exp.size())
          {
            // No more MS1 spectra found, use the original MS1 spectrum
            next_ms1_spec = ms1_index;
            break;
          }
          else if (exp[next_ms1_spec].getMSLevel() == 1 && same_cv(exp[next_ms1_spec]))
          {
            break;
          }
        } while (next_ms1_spec < exp.size());
        ms1_purity = PrecursorPurity::computeInterpolatedPrecursorPurity(id_index, ms1_index, next_ms1_spec, exp, precursor_isotope_deviation_)[0];
      }

      if (has_ms3)
      {
        id_purity = ms1_purity;
      }
      else
      {
        quant_purity = ms1_purity;
        id_purity = ms1_purity;
      }
    }
    return {quant_purity, id_purity};
  }

  std::vector<IsobaricSpectrumQuantifier::Result> IsobaricSpectrumQuantifier::quantify(const MSExperiment& exp,
                                                                                      const std::vector<Size>& ms2_indices,
                                                                                      Summary* summary)
  {
    if (isotope_correction_ && correction_matrix_.rows() == 0)
    {
      correction_matrix_ = method_->getIsotopeCorrectionMatrix();
    }
    const bool has_ms3 = hasMS3(exp);
    const bool has_ms1 = std::any_of(exp.begin(), exp.end(), [](const MSSpectrum& s) { return s.getMSLevel() == 1; });
    const Size n_channels = method_->getNumberOfChannels();
    std::vector<Result> results(ms2_indices.size());
    // the reporter ion statistics only for a summary
    const bool collect_qc = summary != nullptr;
    std::vector<ChannelQC> qc(collect_qc ? n_channels : 0);
    for (ChannelQC& channel : qc)
    {
      channel.mz_deltas.assign(ms2_indices.size(), std::numeric_limits<double>::quiet_NaN());
    }

    #pragma omp parallel for
    for (SignedSize i = 0; i < static_cast<SignedSize>(ms2_indices.size()); ++i)
    {
      Result& result = results[i];
      result.id_index = ms2_indices[i];
      if (result.id_index >= exp.size() || exp[result.id_index].getMSLevel() != 2)
      {
        result.status = Status::NOT_MS2;
        continue;
      }
      const int id_index = static_cast<int>(result.id_index);
      const auto [quant_index, ms1_index] = spectrumIndices_(id_index, exp, has_ms3, has_ms1);

      // an MS2 spectrum of an SPS-MS3 experiment without an MS3 spectrum has no reporter ions to read
      if (has_ms3 && (quant_index == -1 || exp[quant_index].getMSLevel() != 3))
      {
        result.status = Status::NO_MS3;
        continue;
      }
      result.quant_index = quant_index;

      // a reporter scan that does not reach every reporter m/z would report zero for the channels it misses
      if (!IsobaricChannelExtractor::scanWindowCoversChannels(exp[quant_index], *method_, reporter_mass_shift_))
      {
        result.status = Status::SCAN_WINDOW_INCOMPLETE;
        continue;
      }

      std::tie(result.quant_purity, result.id_purity) = purities_(quant_index, id_index, ms1_index, exp, has_ms3);

      // an empty reporter scan: zero in every channel, no reporter ion statistics (the extractor would log it)
      std::vector<double> extracted(n_channels, 0.0);
      if (!exp[quant_index].empty())
      {
        std::vector<std::pair<double, unsigned>> channel_qc(n_channels, std::make_pair(std::numeric_limits<double>::quiet_NaN(), 0));
        extracted = extractor_.extractSingleSpec(quant_index, exp, channel_qc);
        for (Size channel = 0; collect_qc && channel < n_channels; ++channel)
        {
          qc[channel].mz_deltas[i] = channel_qc[channel].first;
          if (channel_qc[channel].second > 1)
          {
            #pragma omp atomic
            qc[channel].signal_not_unique++;
          }
        }
      }

      result.intensities = extracted;
      if (isotope_correction_)
      {
        // NNLS modifies its input, so it gets a copy of the correction matrix
        Matrix<double> m = correction_matrix_;
        NonNegativeLeastSquaresSolver::solve(m, extracted, result.intensities);
      }
      // discard the contribution of channels below the required intensity
      for (double& intensity : result.intensities)
      {
        if (intensity < min_reporter_intensity_) { intensity = 0.0; }
      }
      result.status = Status::QUANTIFIED;
    }

    if (summary != nullptr)
    {
      summary->has_ms3 = has_ms3;
      for (const Result& result : results)
      {
        switch (result.status)
        {
          case Status::QUANTIFIED: ++summary->quantified; break;
          case Status::NOT_MS2: ++summary->not_ms2; break;
          case Status::NO_MS3: ++summary->no_ms3; break;
          case Status::SCAN_WINDOW_INCOMPLETE: ++summary->scan_window_incomplete; break;
        }
      }
      summary->channel_qc = std::move(qc);
    }
    return results;
  }

  std::vector<IsobaricSpectrumQuantifier::Result> IsobaricSpectrumQuantifier::quantifyAll(const MSExperiment& exp, Summary* summary)
  {
    std::vector<Size> ms2_indices;
    for (Size i = 0; i < exp.size(); ++i)
    {
      if (exp[i].getMSLevel() == 2) { ms2_indices.push_back(i); }
    }
    return quantify(exp, ms2_indices, summary);
  }

  void IsobaricSpectrumQuantifier::printStats(const Summary& summary) const
  {
    // the statistics are computed on a copy (the NaNs are removed and the deltas made absolute), with one entry per
    // channel also for a summary that no quantify() call has filled
    std::vector<ChannelQC> channel_qc = summary.channel_qc;
    channel_qc.resize(method_->getNumberOfChannels());
    extractor_.printStatsWithMissing(channel_qc);
  }

} // namespace OpenMS
