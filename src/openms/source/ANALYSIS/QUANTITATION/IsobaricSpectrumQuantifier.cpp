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
#include <unordered_map>

namespace OpenMS
{
  namespace
  {
    // the parameters of IsobaricChannelExtractor that the extraction of single spectra uses; the others
    // (activation, precursor intensity and purity filters) belong to IsobaricChannelExtractor::extractChannels()
    const std::vector<std::string> EXTRACTOR_PARAMETERS = {"reporter_mass_shift", "min_reporter_intensity",
                                                           "precursor_isotope_deviation", "purity_interpolation"};

    // the noise sampled by the instrument, as MzMLHandler and ThermoRawFile store it (PSI-MS MS:1002743 to MS:1002745)
    const std::string NOISE_MZ = "sampled noise m/z array";
    const std::string NOISE_INTENSITY = "sampled noise intensity array";
    const std::string NOISE_BASELINE = "sampled noise baseline array";

    // linear interpolation of @p values (on the ascending grid @p grid) at @p mz; NaN outside the grid and for a
    // non-finite @p mz (written so that a NaN fails the range check instead of reaching lower_bound)
    double interpolate(const std::vector<double>& grid, const std::vector<double>& values, double mz)
    {
      if (grid.empty() || !(mz >= grid.front() && mz <= grid.back())) return std::numeric_limits<double>::quiet_NaN();
      const auto upper = std::lower_bound(grid.begin(), grid.end(), mz);
      const Size right = std::distance(grid.begin(), upper);
      if (*upper == mz || right == 0) return values[right];
      const Size left = right - 1;
      const double fraction = (mz - grid[left]) / (grid[right] - grid[left]);
      return values[left] + fraction * (values[right] - values[left]);
    }

    bool allFinite(const std::vector<double>& values)
    {
      return std::all_of(values.begin(), values.end(), [](double v) { return std::isfinite(v); });
    }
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
    defaults_.setValue("calculate_ms3_purity", "true", "SPS-MS3 only: compute the purity of the MS3 precursors (the SPS ions) "
                       "in their MS2 spectrum, the purity of the quantification spectrum ('false': unknown, -1).");
    defaults_.setValidStrings("calculate_ms3_purity", {"true", "false"});
    defaults_.setValue("sn_subtract_baseline", "true", "Signal-to-noise ratio of a reporter ion: subtract the baseline sampled by the instrument "
                       "from its intensity, (I - B) / N ('false': I / N). Only for spectra with the noise sampled by the instrument "
                       "(Thermo Orbitrap data converted with noise arrays).");
    defaults_.setValidStrings("sn_subtract_baseline", {"true", "false"});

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
    calculate_ms3_purity_ = param_.getValue("calculate_ms3_purity").toBool();
    sn_subtract_baseline_ = param_.getValue("sn_subtract_baseline").toBool();

    // the correction matrix is parsed (and validated) by the next quantify(), and only if it is used: the
    // constructor sets the default parameters, with the isotope correction on, before the caller can turn it off
    correction_matrix_ = Matrix<double>();
  }

  bool IsobaricSpectrumQuantifier::hasMS3(const MSExperiment& exp)
  {
    return std::any_of(exp.begin(), exp.end(), [](const MSSpectrum& s) { return s.getMSLevel() == 3; });
  }

  bool IsobaricSpectrumQuantifier::interpolateSampledNoise(const MSSpectrum& spec, const std::vector<double>& mzs,
                                                          std::vector<double>& noise, std::vector<double>& baseline)
  {
    noise.clear();
    baseline.clear();
    if (!spec.metaValueExists(NOISE_MZ) || !spec.metaValueExists(NOISE_INTENSITY)) return false;
    const DataValue& mz_value = spec.getMetaValue(NOISE_MZ);
    const DataValue& noise_value = spec.getMetaValue(NOISE_INTENSITY);
    if (mz_value.valueType() != DataValue::DOUBLE_LIST || noise_value.valueType() != DataValue::DOUBLE_LIST) return false;
    std::vector<double> grid = mz_value.toDoubleList();
    std::vector<double> grid_noise = noise_value.toDoubleList();
    std::vector<double> grid_baseline;
    if (spec.metaValueExists(NOISE_BASELINE) && spec.getMetaValue(NOISE_BASELINE).valueType() == DataValue::DOUBLE_LIST)
    {
      grid_baseline = spec.getMetaValue(NOISE_BASELINE).toDoubleList();
      // a baseline array that does not belong to the grid is not used (the noise itself is still valid)
      if (grid_baseline.size() != grid.size() || !allFinite(grid_baseline)) { grid_baseline.clear(); }
    }
    if (grid.empty() || grid.size() != grid_noise.size() || !allFinite(grid) || !allFinite(grid_noise)) return false;

    // the grid is written in ascending m/z; sort it if not (with the values of each point)
    if (!std::is_sorted(grid.begin(), grid.end()))
    {
      std::vector<Size> order(grid.size());
      std::iota(order.begin(), order.end(), 0);
      std::stable_sort(order.begin(), order.end(), [&grid](Size a, Size b) { return grid[a] < grid[b]; });
      const auto permute = [&order](std::vector<double>& values)
      {
        if (values.empty()) return;
        std::vector<double> sorted(values.size());
        for (Size k = 0; k < order.size(); ++k) { sorted[k] = values[order[k]]; }
        values.swap(sorted);
      };
      permute(grid_noise);
      permute(grid_baseline);
      permute(grid);
    }

    noise.reserve(mzs.size());
    baseline.reserve(mzs.size());
    for (double mz : mzs)
    {
      noise.push_back(interpolate(grid, grid_noise, mz));
      baseline.push_back(grid_baseline.empty() ? std::numeric_limits<double>::quiet_NaN() : interpolate(grid, grid_baseline, mz));
    }
    return true;
  }

  std::vector<int> IsobaricSpectrumQuantifier::ms3Spectra_(const MSExperiment& exp) const
  {
    // from the MS3 spectra to their MS2 spectra, not the other way round (MSExperiment::getFirstProductSpectrum()):
    // that way an MS3 spectrum without a precursor spectrum reference is assigned to the preceding MS2 spectrum.
    // The first usable one: not empty, with a scan window that reaches every reporter ion; else the first one.
    // A spectrum reference is resolved through the native IDs of the MS2 spectra before the MS3 spectrum (the latest
    // one of that ID, as getPrecursorSpectrum() finds it): getPrecursorSpectrum() would search the whole run before
    // the MS3 spectrum for each reference that names no spectrum (e.g. its MS2 spectrum was filtered out), and such
    // an MS3 spectrum belongs to none of the MS2 spectra here.
    std::vector<int> first(exp.size(), -1);
    std::vector<int> usable(exp.size(), -1);
    std::unordered_map<std::string, int> ms2_by_native_id;
    for (Size i = 0; i < exp.size(); ++i)
    {
      if (exp[i].getMSLevel() == 2)
      {
        ms2_by_native_id[exp[i].getNativeID()] = static_cast<int>(i);
        continue;
      }
      if (exp[i].getMSLevel() != 3) continue;
      const std::string ref = exp[i].getPrecursors().empty() ? std::string()
                              : exp[i].getPrecursors()[0].getMetaValue("spectrum_ref", "").toString();
      int ms2_index = -1;
      if (ref.empty())
      {
        // no reference: the preceding MS2 spectrum (with FAIMS, of the same compensation voltage)
        ms2_index = exp.getPrecursorSpectrum(static_cast<int>(i));
      }
      else
      {
        const auto it = ms2_by_native_id.find(ref);
        if (it != ms2_by_native_id.end()) ms2_index = it->second;
      }
      if (ms2_index < 0) continue;
      if (first[ms2_index] == -1) { first[ms2_index] = static_cast<int>(i); }
      if (usable[ms2_index] == -1 && !exp[i].empty()
          && IsobaricChannelExtractor::scanWindowCoversChannels(exp[i], *method_, reporter_mass_shift_))
      {
        usable[ms2_index] = static_cast<int>(i);
      }
    }
    for (Size i = 0; i < exp.size(); ++i)
    {
      if (usable[i] == -1) { usable[i] = first[i]; }
    }
    return usable;
  }

  std::pair<double, double> IsobaricSpectrumQuantifier::purities_(int quant_index, int id_index, int ms1_index,
                                                                  const MSExperiment& exp, bool has_ms3) const
  {
    double quant_purity = -1.0;
    double id_purity = -1.0;
    if (has_ms3 && calculate_ms3_purity_ && !exp[quant_index].getPrecursors().empty())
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
      // FAIMS: the survey scans must have the CV of the identified scan. Without a precursor spectrum reference,
      // getPrecursorSpectrum() returns the preceding MS1 spectrum, which can be of another CV: then take the last MS1
      // spectrum of the scan's CV before it (none: no purity). This applies only when that precursor MS1 spectrum
      // carries a CV itself: files where only MS2 spectra carry the CV keep the plain preceding MS1, as in
      // IsobaricChannelExtractor. An MS2 spectrum without a CV takes that of its survey scan (for the next survey
      // scan of the interpolation).
      const MSSpectrum& id_spec = exp[id_index];
      const bool id_faims = id_spec.getDriftTimeUnit() == DriftTimeUnit::FAIMS_COMPENSATION_VOLTAGE;
      const bool faims = ms1_index >= 0 && exp[ms1_index].getDriftTimeUnit() == DriftTimeUnit::FAIMS_COMPENSATION_VOLTAGE;
      const double cv = id_faims ? id_spec.getDriftTime() : (faims ? exp[ms1_index].getDriftTime() : 0.0);
      const auto same_cv = [faims, cv](const MSSpectrum& s)
      {
        if (!faims) return true;
        return s.getDriftTimeUnit() == DriftTimeUnit::FAIMS_COMPENSATION_VOLTAGE && std::fabs(s.getDriftTime() - cv) < 0.01;
      };
      if (faims && !same_cv(exp[ms1_index]))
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
        // an isolation window without any signal holds nothing to measure the purity of: unknown, not 0 (which is
        // that of a window with only interference)
        if (!PrecursorPurity::isolationWindowHasSignal(exp[ms1_index], id_spec.getPrecursors()[0], precursor_isotope_deviation_))
        {
          ms1_purity = -1.;
        }
      }
      else
      {
        // The next MS1 spectrum after the MS2 spectrum (whose precursor was isolated from MS1), of the same FAIMS
        // compensation voltage: with FAIMS, the CVs alternate from one MS1 spectrum to the next, and a survey scan of
        // another CV holds other ions
        Size next_ms1_spec = id_index;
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
        // unknown if neither survey scan has signal in the isolation window (see above)
        const Precursor& precursor = id_spec.getPrecursors()[0];
        if (!PrecursorPurity::isolationWindowHasSignal(exp[ms1_index], precursor, precursor_isotope_deviation_) &&
            !PrecursorPurity::isolationWindowHasSignal(exp[next_ms1_spec], precursor, precursor_isotope_deviation_))
        {
          ms1_purity = -1.;
        }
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
    const bool has_ms3 = hasMS3(exp);
    const std::vector<int> ms3_of = has_ms3 ? ms3Spectra_(exp) : std::vector<int>();
    std::vector<Result> results(ms2_indices.size());
    for (Size i = 0; i < ms2_indices.size(); ++i)
    {
      Result& result = results[i];
      result.id_index = ms2_indices[i];
      if (result.id_index >= exp.size() || exp[result.id_index].getMSLevel() != 2)
      {
        result.status = Status::NOT_MS2;
        continue;
      }
      result.quant_index = has_ms3 ? ms3_of[result.id_index] : static_cast<int>(result.id_index);
      // an MS2 spectrum of an SPS-MS3 experiment without an MS3 spectrum has no reporter ions to read
      result.status = result.quant_index == -1 ? Status::NO_MS3 : Status::QUANTIFIED;
    }
    quantify_(exp, results, summary);
    return results;
  }

  std::vector<IsobaricSpectrumQuantifier::Result> IsobaricSpectrumQuantifier::quantifyPairs(const MSExperiment& exp,
                                                                                           const std::vector<std::pair<Size, Size>>& spectrum_pairs,
                                                                                           Summary* summary)
  {
    std::vector<Result> results(spectrum_pairs.size());
    for (Size i = 0; i < spectrum_pairs.size(); ++i)
    {
      Result& result = results[i];
      const auto [id_index, quant_index] = spectrum_pairs[i];
      result.id_index = id_index;
      if (id_index >= exp.size() || exp[id_index].getMSLevel() != 2)
      {
        result.status = Status::NOT_MS2;
        continue;
      }
      const bool own_ms3 = quant_index < exp.size() && exp[quant_index].getMSLevel() == 3
                           && exp.getPrecursorSpectrum(static_cast<int>(quant_index)) == static_cast<int>(id_index);
      if (quant_index != id_index && !own_ms3)
      {
        throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
          "The quantification spectrum of the MS2 spectrum " + std::to_string(id_index) +
          " must be that spectrum or one of its MS3 product spectra.", std::to_string(quant_index));
      }
      result.quant_index = static_cast<int>(quant_index);
      result.status = Status::QUANTIFIED;
    }
    quantify_(exp, results, summary);
    return results;
  }

  void IsobaricSpectrumQuantifier::quantify_(const MSExperiment& exp, std::vector<Result>& results, Summary* summary)
  {
    if (isotope_correction_ && correction_matrix_.rows() == 0)
    {
      correction_matrix_ = method_->getIsotopeCorrectionMatrix();
    }
    const Size n_channels = method_->getNumberOfChannels();
    // the noise is interpolated at the theoretical reporter m/z
    std::vector<double> reporter_mzs;
    for (const auto& channel : method_->getChannelInformation()) { reporter_mzs.push_back(channel.center); }
    const bool has_ms1 = std::any_of(exp.begin(), exp.end(), [](const MSSpectrum& s) { return s.getMSLevel() == 1; });
    // the reporter ion statistics only for a summary
    const bool collect_qc = summary != nullptr;
    std::vector<ChannelQC> qc(collect_qc ? n_channels : 0);
    for (ChannelQC& channel : qc)
    {
      channel.mz_deltas.assign(results.size(), std::numeric_limits<double>::quiet_NaN());
    }

    // why quantified spectra have no S/N (see Summary)
    Size sn_no_noise_data = 0, sn_outside_noise_grid = 0, sn_nonpositive_noise = 0, sn_no_baseline = 0;

    #pragma omp parallel for
    for (SignedSize i = 0; i < static_cast<SignedSize>(results.size()); ++i)
    {
      Result& result = results[i];
      // set by the caller: QUANTIFIED for a spectrum still to quantify, else what became of it
      if (result.status != Status::QUANTIFIED) continue;
      const int id_index = static_cast<int>(result.id_index);
      const int quant_index = result.quant_index;
      // without MS1 spectra (e.g. only MS2 and MS3 spectra loaded), there is no survey scan; getPrecursorSpectrum()
      // would search the whole run before it for each MS2 spectrum
      const int ms1_index = has_ms1 ? exp.getPrecursorSpectrum(id_index) : -1;
      // reporter ions in an MS3 spectrum: SPS-MS3
      const bool from_ms3 = quant_index != id_index;

      // a reporter scan that does not reach every reporter m/z would report zero for the channels it misses
      if (!IsobaricChannelExtractor::scanWindowCoversChannels(exp[quant_index], *method_, reporter_mass_shift_))
      {
        result.status = Status::SCAN_WINDOW_INCOMPLETE;
        continue;
      }

      std::tie(result.quant_purity, result.id_purity) = purities_(quant_index, id_index, ms1_index, exp, from_ms3);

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

      // signal-to-noise ratios from the noise sampled by the instrument: for all channels, or for none
      std::vector<double> noise, baseline;
      if (!interpolateSampledNoise(exp[quant_index], reporter_mzs, noise, baseline))
      {
        #pragma omp atomic
        ++sn_no_noise_data;
      }
      else
      {
        // the noise is NaN exactly for the reporter ions outside the grid (the arrays are finite)
        const bool outside_grid = !allFinite(noise);
        const bool nonpositive_noise = !outside_grid && std::any_of(noise.begin(), noise.end(), [](double n) { return n <= 0.0; });
        const bool no_baseline = !outside_grid && !nonpositive_noise && sn_subtract_baseline_ && !allFinite(baseline);
        if (outside_grid)
        {
          #pragma omp atomic
          ++sn_outside_noise_grid;
        }
        else if (nonpositive_noise)
        {
          #pragma omp atomic
          ++sn_nonpositive_noise;
        }
        else if (no_baseline)
        {
          #pragma omp atomic
          ++sn_no_baseline;
        }
        else
        {
          result.uncorrected_sn.resize(n_channels);
          for (Size channel = 0; channel < n_channels; ++channel)
          {
            // a channel without a reporter ion has an S/N of zero, also below a negative baseline
            const double signal = extracted[channel] - (sn_subtract_baseline_ ? baseline[channel] : 0.0);
            result.uncorrected_sn[channel] = extracted[channel] > 0.0 ? std::max(0.0, signal / noise[channel]) : 0.0;
          }
          result.noise = std::move(noise);
          result.baseline = std::move(baseline);
        }
      }

      result.uncorrected_intensities = extracted;
      result.intensities = extracted;
      result.sn = result.uncorrected_sn;
      if (isotope_correction_)
      {
        // NNLS modifies its input, so it gets a copy of the correction matrix
        Matrix<double> m = correction_matrix_;
        NonNegativeLeastSquaresSolver::solve(m, extracted, result.intensities);
        if (!result.uncorrected_sn.empty())
        {
          // the correction matrix A describes how the ions of a label spread over the channels (I = A x). The S/N
          // divides each channel by its own noise N: with D = diag(N), it mixes by D^-1 A D, not by A (else the
          // ions of one label leave an S/N in a channel without ions whenever the noise differs between channels)
          Matrix<double> m_sn = correction_matrix_;
          for (Size i = 0; i < m_sn.rows(); ++i)
          {
            for (Size j = 0; j < m_sn.cols(); ++j)
            {
              m_sn(i, j) *= result.noise[j] / result.noise[i];
            }
          }
          std::vector<double> uncorrected_sn = result.uncorrected_sn;
          NonNegativeLeastSquaresSolver::solve(m_sn, uncorrected_sn, result.sn);
        }
      }
      // discard the contribution of channels below the required intensity (also to the S/N)
      for (Size channel = 0; channel < n_channels; ++channel)
      {
        if (result.intensities[channel] < min_reporter_intensity_)
        {
          result.intensities[channel] = 0.0;
          if (!result.sn.empty()) { result.sn[channel] = 0.0; }
        }
      }
      result.status = Status::QUANTIFIED;
    }

    if (summary != nullptr)
    {
      summary->has_ms3 = hasMS3(exp);
      for (const Result& result : results)
      {
        switch (result.status)
        {
          case Status::QUANTIFIED:
            ++summary->quantified;
            if (!result.sn.empty()) { ++summary->with_sn; }
            break;
          case Status::NOT_MS2: ++summary->not_ms2; break;
          case Status::NO_MS3: ++summary->no_ms3; break;
          case Status::SCAN_WINDOW_INCOMPLETE: ++summary->scan_window_incomplete; break;
        }
      }
      summary->sn_no_noise_data += sn_no_noise_data;
      summary->sn_outside_noise_grid += sn_outside_noise_grid;
      summary->sn_nonpositive_noise += sn_nonpositive_noise;
      summary->sn_no_baseline += sn_no_baseline;
      summary->channel_qc = std::move(qc);
    }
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
