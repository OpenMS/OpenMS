// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Oliver Kohlbacher $
// $Authors: Oliver Kohlbacher $
// --------------------------------------------------------------------------

#include <OpenMS/FORMAT/MzPeakFile.h>
#include <OpenMS/FORMAT/OnDiscMzPeakExperiment.h>

#include <OpenMS/FORMAT/ControlledVocabulary.h>
#include <OpenMS/FORMAT/FileNameUtils.h>
#include <OpenMS/FORMAT/FileTypes.h>

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/DATASTRUCTURES/DateTime.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/IONMOBILITY/IMDataArrayUtils.h>
#include <OpenMS/IONMOBILITY/IMTypes.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/METADATA/InstrumentSettings.h>
#include <OpenMS/METADATA/Precursor.h>
#include <OpenMS/SYSTEM/File.h>
#include <OpenMS/CONCEPT/VersionInfo.h>
#include <OpenMS/SYSTEM/PathUtils.h>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <map>
#include <memory>
#include <numeric>
#include <set>

#ifdef WITH_MZPEAK
#include <mzpeak/chromatograms.h>
#include <mzpeak/exception.h>
#include <mzpeak/index.h>
#include <mzpeak/open.h>
#include <mzpeak/schema/psi/array_type.h>
#include <mzpeak/spectra.h>
#include <mzpeak/spectrum.h>
#include <mzpeak/util/decode_pool.h>
#include <mzpeak/util/manager.h>
#include <mzpeak/writer.h>

#include <boost/json.hpp>

#include <condition_variable>
#include <exception>
#include <functional>
#include <future>
#include <mutex>
#include <system_error>
#include <thread>

#ifdef _OPENMP
#include <omp.h>
#endif
#if defined(__unix__) || defined(__APPLE__)
#include <sys/resource.h>
#include <sys/stat.h>
#endif
#endif

namespace OpenMS
{
  namespace
  {
    /// Whether the ZIP archive open in @p in (of @p size bytes) has a member named @p name: the end-of-central-directory
    /// record (and the ZIP64 one, if any) locates the central directory, whose entries carry the names. False for
    /// anything that cannot be read as such.
    bool zipHasMember(std::ifstream& in, std::uintmax_t size, const std::string& name)
    {
      const auto u16 = [](const std::string& b, size_t i) { return static_cast<std::uint32_t>(static_cast<unsigned char>(b[i])) | (static_cast<std::uint32_t>(static_cast<unsigned char>(b[i + 1])) << 8); };
      const auto u32 = [&u16](const std::string& b, size_t i) { return u16(b, i) | (u16(b, i + 2) << 16); };
      const auto u64 = [&u32](const std::string& b, size_t i) { return static_cast<std::uint64_t>(u32(b, i)) | (static_cast<std::uint64_t>(u32(b, i + 4)) << 32); };
      const auto readAt = [&in](std::uint64_t offset, std::uint64_t length, std::string& buffer)
      {
        buffer.assign(static_cast<size_t>(length), '\0');
        in.clear();
        in.seekg(static_cast<std::streamoff>(offset));
        in.read(buffer.data(), static_cast<std::streamsize>(length));
        return in.gcount() == static_cast<std::streamsize>(length);
      };
      // the end-of-central-directory record: in the last 64 KiB + 22 bytes (it ends with a comment of up to 64 KiB)
      const std::uint64_t tail = std::min<std::uint64_t>(size, 65536 + 22);
      std::string buffer;
      if (!readAt(size - tail, tail, buffer)) { return false; }
      size_t eocd = std::string::npos;
      for (size_t i = buffer.size() - 22 + 1; i-- > 0;)
      {
        if (buffer[i] == 'P' && buffer[i + 1] == 'K' && buffer[i + 2] == 5 && buffer[i + 3] == 6) { eocd = i; break; }
      }
      if (eocd == std::string::npos) { return false; }
      std::uint64_t cd_offset = u32(buffer, eocd + 16);
      std::uint64_t cd_size = u32(buffer, eocd + 12);
      if (cd_offset == 0xFFFFFFFFu || cd_size == 0xFFFFFFFFu || u16(buffer, eocd + 10) == 0xFFFFu)
      {
        // ZIP64: the locator before the record points to the ZIP64 end-of-central-directory record
        if (eocd < 20 || !(buffer[eocd - 20] == 'P' && buffer[eocd - 19] == 'K' && buffer[eocd - 18] == 6 && buffer[eocd - 17] == 7)) { return false; }
        const std::uint64_t z64 = u64(buffer, eocd - 20 + 8);
        std::string record;
        if (z64 + 56 > size || !readAt(z64, 56, record)) { return false; }
        if (!(record[0] == 'P' && record[1] == 'K' && record[2] == 6 && record[3] == 6)) { return false; }
        cd_size = u64(record, 40);
        cd_offset = u64(record, 48);
      }
      if (cd_size > (std::uint64_t(1) << 26) || cd_offset + cd_size > size) { return false; } // (an mzPeak run has a few members)
      std::string cd;
      if (!readAt(cd_offset, cd_size, cd)) { return false; }
      for (size_t i = 0; i + 46 <= cd.size();)
      {
        if (!(cd[i] == 'P' && cd[i + 1] == 'K' && cd[i + 2] == 1 && cd[i + 3] == 2)) { return false; }
        const size_t name_length = u16(cd, i + 28);
        const size_t entry_length = 46 + name_length + u16(cd, i + 30) + u16(cd, i + 32);
        if (i + 46 + name_length > cd.size()) { return false; }
        if (cd.compare(i + 46, name_length, name) == 0) { return true; }
        i += entry_length;
      }
      return false;
    }
  } // namespace

  MzPeakFile::MzPeakFile() = default;

  MzPeakFile::~MzPeakFile() = default;

  PeakFileOptions& MzPeakFile::getOptions()
  {
    return options_;
  }

  const PeakFileOptions& MzPeakFile::getOptions() const
  {
    return options_;
  }

  void MzPeakFile::setOptions(const PeakFileOptions& options)
  {
    options_ = options;
  }

  void MzPeakFile::setSpectrumIndices(const std::vector<Size>& indices)
  {
    spectrum_indices_ = indices;
    std::sort(spectrum_indices_.begin(), spectrum_indices_.end());
    spectrum_indices_.erase(std::unique(spectrum_indices_.begin(), spectrum_indices_.end()), spectrum_indices_.end());
    has_spectrum_indices_ = true;
  }

  void MzPeakFile::clearSpectrumIndices()
  {
    spectrum_indices_.clear();
    has_spectrum_indices_ = false;
  }

  bool MzPeakFile::hasSpectrumIndices() const
  {
    return has_spectrum_indices_;
  }

  const std::vector<Size>& MzPeakFile::getSpectrumIndices() const
  {
    return spectrum_indices_;
  }

  bool MzPeakFile::isMzPeak(const std::string& path)
  {
    std::error_code ec;
    const std::filesystem::path p = to_path(path);
    if (std::filesystem::is_directory(p, ec))
    {
      return std::filesystem::is_regular_file(p / "mzpeak_index.json", ec);
    }
    if (!std::filesystem::is_regular_file(p, ec)) { return false; }
    const std::uintmax_t size = std::filesystem::file_size(p, ec);
    if (ec || size < 22) { return false; }
    std::ifstream in(p, std::ios::binary);
    char magic[4] = {0, 0, 0, 0};
    in.read(magic, 4);
    // a ZIP archive: local file header (an empty archive, PK\5\6 only, holds no index) ...
    if (!(in.gcount() == 4 && magic[0] == 'P' && magic[1] == 'K' && magic[2] == 3 && magic[3] == 4)) { return false; }
    // ... whose central directory names the index member
    return zipHasMember(in, size, "mzpeak_index.json");
  }

  bool MzPeakFile::isSupported()
  {
#ifdef WITH_MZPEAK
    return true;
#else
    return false;
#endif
  }

#ifndef WITH_MZPEAK

  void MzPeakFile::load(const std::string& /*filename*/, PeakMap& /*exp*/)
  {
    throw Exception::NotImplemented(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION);
  }

  void MzPeakFile::transform(const std::string& /*filename*/, Interfaces::IMSDataConsumer* /*consumer*/)
  {
    throw Exception::NotImplemented(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION);
  }

  void MzPeakFile::store(const std::string& /*filename*/, const PeakMap& /*exp*/) const
  {
    throw Exception::NotImplemented(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION);
  }

  void MzPeakFile::storeStreaming(const std::string&, const ExperimentalSettings&,
                                 const std::function<const MSSpectrum*()>&) const
  {
    throw Exception::NotImplemented(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION);
  }

#else

  namespace
  {
    // ---------------------------------------------------------------------------------------------------------------
    // Reading
    // ---------------------------------------------------------------------------------------------------------------

    /// The spectra decoded in parallel per call of the consumer (transform()): bounds the memory of a streamed read
    constexpr Size BATCH_SIZE = 2048;

    /// std::async(std::launch::async, f): a thread of its own; where none can be started (a process or cgroup thread
    /// limit), the call deferred to the future's get() on the calling thread, as the read ran before it had a thread of
    /// its own (std::launch::async alone throws std::system_error there, and the read failed)
    template <class F>
    auto asyncOrDeferred(F f)
    {
      try
      {
        return std::async(std::launch::async, f);
      }
      catch (const std::system_error&)
      {
        return std::async(std::launch::deferred, std::move(f));
      }
    }

    /// Hands the decoded Parquet buffers back to the system when the index and the readers declared after it are gone.
    /// The library's process-wide decode pool otherwise keeps the buffers of its recent peak (up to the row group
    /// cache's budget of 1 GiB) until a later read. It unmaps only freed buffers, so a read that runs at the same time
    /// keeps its own; of reads that share an index (openIndex()), the last one frees the index's row groups and then
    /// hands them back.
    struct ReleaseDecodeBuffers
    {
      ~ReleaseDecodeBuffers() { MzPeak::Util::decode_pool().ReleaseUnused(); }
    };

    /// How often the progress is updated (spectra)
    constexpr Size PROGRESS_STEP = 1000;

    /// Dissociation method CV accessions -> OpenMS activation methods (as MzMLHandler maps them)
    bool activationMethod(const std::string& accession, Precursor::ActivationMethod& method)
    {
      static const std::map<std::string, Precursor::ActivationMethod> methods = {
        {"MS:1000133", Precursor::ActivationMethod::CID},      {"MS:1000134", Precursor::ActivationMethod::PD},
        {"MS:1000135", Precursor::ActivationMethod::PSD},      {"MS:1000136", Precursor::ActivationMethod::SID},
        {"MS:1000242", Precursor::ActivationMethod::BIRD},     {"MS:1000250", Precursor::ActivationMethod::ECD},
        {"MS:1000262", Precursor::ActivationMethod::IMD},      {"MS:1000282", Precursor::ActivationMethod::SORI},
        {"MS:1000422", Precursor::ActivationMethod::HCD},      {"MS:1002472", Precursor::ActivationMethod::TRAP},
        {"MS:1002481", Precursor::ActivationMethod::HCID},     {"MS:1000433", Precursor::ActivationMethod::LCID},
        {"MS:1000435", Precursor::ActivationMethod::PHD},      {"MS:1000598", Precursor::ActivationMethod::ETD},
        {"MS:1002679", Precursor::ActivationMethod::ETciD},    {"MS:1003182", Precursor::ActivationMethod::ETciD},
        {"MS:1002678", Precursor::ActivationMethod::EThcD},    {"MS:1002631", Precursor::ActivationMethod::EThcD},
        {"MS:1000599", Precursor::ActivationMethod::PQD},      {"MS:1001880", Precursor::ActivationMethod::INSOURCE},
        {"MS:1002000", Precursor::ActivationMethod::LIFT},
      };
      const auto it = methods.find(accession);
      if (it == methods.end()) { return false; }
      method = it->second;
      return true;
    }

    /// The spectrum type CV accessions and their scan modes (as MzMLHandler maps them)
    const std::map<std::string, InstrumentSettings::ScanMode>& scanModeTerms()
    {
      using SM = InstrumentSettings::ScanMode;
      static const std::map<std::string, SM> modes = {
        {"MS:1000294", SM::MASSSPECTRUM}, {"MS:1000579", SM::MS1SPECTRUM}, {"MS:1000580", SM::MSNSPECTRUM},
        {"MS:1000581", SM::CRM},          {"MS:1000582", SM::SIM},         {"MS:1000583", SM::SRM},
        {"MS:1000804", SM::EMR},          {"MS:1000805", SM::EMISSION},    {"MS:1000806", SM::ABSORPTION},
        {"MS:1000325", SM::CNG},          {"MS:1000326", SM::CNL},         {"MS:1000341", SM::PRECURSOR},
        {"MS:1000789", SM::EMC},          {"MS:1000790", SM::TDF},
      };
      return modes;
    }

    /// The scan mode of a spectrum type CV accession (as MzMLHandler maps them); false if unknown
    bool scanMode(const std::string& accession, InstrumentSettings::ScanMode& mode)
    {
      const auto it = scanModeTerms().find(accession);
      if (it == scanModeTerms().end()) { return false; }
      mode = it->second;
      return true;
    }

    /// The OpenMS unit of an ion mobility CV accession (ion_mobility_type); NONE if unknown
    DriftTimeUnit driftTimeUnit(const std::optional<std::string>& accession)
    {
      if (!accession) { return DriftTimeUnit::NONE; }
      if (*accession == "MS:1002815") { return DriftTimeUnit::VSSC; }                       // inverse reduced ion mobility
      if (*accession == "MS:1002476") { return DriftTimeUnit::MILLISECOND; }                // ion mobility drift time
      if (*accession == "MS:1001581") { return DriftTimeUnit::FAIMS_COMPENSATION_VOLTAGE; } // FAIMS compensation voltage
      if (*accession == "MS:1002954") { return DriftTimeUnit::CCS; }                        // collisional cross sectional area
      return DriftTimeUnit::NONE;
    }

    /// The OpenMS unit of a per-peak ion mobility array's type; NONE if the type does not tell (plain "ion mobility array")
    DriftTimeUnit arrayUnit(const std::optional<MzPeak::Schema::PSI::ArrayType>& type)
    {
      using AT = MzPeak::Schema::PSI::ArrayType;
      if (!type) { return DriftTimeUnit::NONE; }
      switch (*type)
      {
        case AT::MeanInverseReducedIonMobility:
        case AT::RawInverseReducedIonMobility: return DriftTimeUnit::VSSC;
        case AT::MeanIonMobilityDriftTime:
        case AT::RawIonMobilityDriftTime: return DriftTimeUnit::MILLISECOND;
        default: return DriftTimeUnit::NONE;
      }
    }

    /// The CV accession of an OpenMS drift time unit (for writing); empty if none
    std::optional<std::string> ionMobilityType(DriftTimeUnit unit)
    {
      switch (unit)
      {
        case DriftTimeUnit::VSSC: return "MS:1002815";
        case DriftTimeUnit::MILLISECOND: return "MS:1002476";
        case DriftTimeUnit::FAIMS_COMPENSATION_VOLTAGE: return "MS:1001581";
        case DriftTimeUnit::CCS: return "MS:1002954";
        default: return std::nullopt;
      }
    }

    /// Whether @p v is a number (nothing but a number, after leading whitespace), and its value. Independent of the C
    /// locale (LC_NUMERIC): the values are canonical, with '.' as the decimal point.
    bool parseDouble(const std::string& v, double& d)
    {
      const char* const end = v.data() + v.size();
      const char* p = StringUtils::skipWhitespace(v.data(), end);
      return p != end && StringUtils::extractDouble(p, end, d) && p == end;
    }

    /// A CV parameter's value as a DataValue: a number if it parses as one, else the string
    DataValue cvValue(const MzPeak::CvParam& p)
    {
      if (!p.value) { return DataValue(); }
      const std::string& v = *p.value;
      double d;
      if (parseDouble(v, d))
      {
        if (v.find_first_of(".eEnN") == std::string::npos && d >= -2147483648.0 && d <= 2147483647.0) { return DataValue(static_cast<Int>(d)); }
        return DataValue(d);
      }
      return DataValue(v);
    }

    /// Store a CV parameter as a meta value named after the term (as MzMLHandler does for terms without a member)
    void setCvMeta(MetaInfoInterface& target, const MzPeak::CvParam& p)
    {
      if (!p.name || p.name->empty() || !p.value) { return; }
      target.setMetaValue(*p.name, cvValue(p));
    }

    /// Whether the spectrum passes the scan-level options (MS level, RT range, precursor m/z range), from its metadata
    /// alone (no peak decode)
    bool keepByMetadata(const MzPeak::SpectrumMetadata& md, const PeakFileOptions& options)
    {
      if (options.hasMSLevels())
      {
        if (!options.containsMSLevel(md.ms_level.value_or(1))) { return false; } // (a spectrum without a level is MS1, as an MSSpectrum)
      }
      if (options.hasRTRange())
      {
        // (a spectrum without a retention time has -1, as an MSSpectrum without one; FileHandler filters that)
        if (!options.getRTRange().encloses(DPosition<1>(md.retention_time.value_or(-1.0)))) { return false; }
      }
      if (options.hasPrecursorMZRange() && md.ms_level.value_or(1) > 1 && !md.precursors.empty())
      {
        const MzPeak::PrecursorInfo& p = md.precursors.front();
        std::optional<double> mz;
        if (!p.selected_ions.empty() && p.selected_ions.front().selected_ion_mz && options.getPrecursorMZSelectedIon())
        {
          mz = p.selected_ions.front().selected_ion_mz;
        }
        else if (p.isolation_window.target_mz)
        {
          mz = *p.isolation_window.target_mz;
        }
        else if (!p.selected_ions.empty() && p.selected_ions.front().selected_ion_mz)
        {
          mz = p.selected_ions.front().selected_ion_mz;
        }
        // (a precursor without an m/z has 0, as a Precursor without one)
        if (!options.getPrecursorMZRange().encloses(DPosition<1>(mz.value_or(0.0)))) { return false; }
      }
      return true;
    }

    /// The precursor of an mzPeak precursor record (isolation window, first selected ion, activation), as MzMLHandler
    /// builds it from mzML
    Precursor toPrecursor(const MzPeak::PrecursorInfo& in, const PeakFileOptions& options)
    {
      Precursor out;
      const MzPeak::IsolationWindow& iw = in.isolation_window;
      bool have_target = false;
      if (iw.target_mz)
      {
        out.setMZ(*iw.target_mz);
        have_target = true;
      }
      if (iw.lower_offset && *iw.lower_offset >= 0) { out.setIsolationWindowLowerOffset(*iw.lower_offset); }
      if (iw.upper_offset && *iw.upper_offset >= 0) { out.setIsolationWindowUpperOffset(*iw.upper_offset); }
      for (const MzPeak::CvParam& p : iw.parameters) { setCvMeta(out, p); }
      if (!in.selected_ions.empty())
      {
        const MzPeak::SelectedIonInfo& ion = in.selected_ions.front();
        if (ion.selected_ion_mz)
        {
          const double mz = *ion.selected_ion_mz;
          // The isolation target is a float in mzPeak: it is the same value as the selected ion m/z if they agree at float
          // precision, and then (as for mzML, where the two are usually the same number) neither meta value is written.
          const bool same = have_target && static_cast<float>(mz) == static_cast<float>(out.getMZ());
          if (!have_target || options.getPrecursorMZSelectedIon())
          {
            if (have_target && !same) { out.setMetaValue("isolation window target m/z", out.getMZ()); }
            out.setMZ(mz); // (the double, also when the float target agrees)
          }
          else if (mz != out.getMZ())
          {
            out.setMetaValue("selected ion m/z", mz); // (the double, wherever it differs from the float target)
          }
        }
        if (ion.charge_state) { out.setCharge(*ion.charge_state); }
        if (ion.intensity)
        {
          out.setIntensity(*ion.intensity);
          out.setMetaValue("peak intensity unit accession", "MS:1000131"); // number of detector counts (the format's unit), as MzMLHandler records it
        }
        if (ion.ion_mobility_value)
        {
          out.setDriftTime(*ion.ion_mobility_value);
          out.setDriftTimeUnit(driftTimeUnit(ion.ion_mobility_type));
        }
        for (const MzPeak::CvParam& p : ion.parameters) { setCvMeta(out, p); }
        if (in.selected_ions.size() > 1) { out.setMetaValue("selected ions", static_cast<Int>(in.selected_ions.size())); }
      }
      for (const MzPeak::CvParam& p : in.activation_parameters)
      {
        if (!p.accession) { continue; }
        Precursor::ActivationMethod method;
        if (activationMethod(*p.accession, method))
        {
          out.getActivationMethods().insert(method);
        }
        else if (*p.accession == "MS:1000509" && p.value) // activation energy (eV): the member, as MzMLHandler sets it
        {
          double energy;
          if (parseDouble(*p.value, energy)) { out.setActivationEnergy(energy); }
          else { setCvMeta(out, p); }
        }
        else if (*p.accession == "MS:1000045" && p.value) // collision energy (eV): the meta value "collision energy", as for mzML
        {
          double energy;
          out.setMetaValue("collision energy", parseDouble(*p.value, energy) ? DataValue(energy) : DataValue(*p.value));
        }
        else if (*p.accession != "MS:1000044") // (dissociation method: the parent term carries no information)
        {
          setCvMeta(out, p);
        }
      }
      if (!in.precursor_id.empty()) { out.setMetaValue("spectrum_ref", in.precursor_id); }
      return out;
    }

    /// Keep only the peaks of @p spectrum within the m/z, intensity and ion mobility ranges of @p options (the per-peak
    /// data arrays stay aligned). Returns false if the spectrum itself is excluded (a single ion mobility outside the range).
    bool filterPeaks(const PeakFileOptions& options, MSSpectrum& spectrum)
    {
      if (options.hasIMRange() && !spectrum.containsIMData() && spectrum.getDriftTime() != IMTypes::DRIFTTIME_NOT_SET
          && !options.getIMRange().encloses(DPosition<1>(spectrum.getDriftTime())))
      {
        return false;
      }
      const bool im = options.hasIMRange() && spectrum.containsIMData();
      if (!options.hasMZRange() && !options.hasIntensityRange() && !im) { return true; }
      const DataArrays::FloatDataArray* im_array = im ? &spectrum.getFloatDataArrays()[spectrum.getIMData().first] : nullptr;
      std::vector<Size> kept;
      kept.reserve(spectrum.size());
      for (Size i = 0; i < spectrum.size(); ++i)
      {
        if (options.hasMZRange() && !options.getMZRange().encloses(DPosition<1>(spectrum[i].getMZ()))) { continue; }
        if (options.hasIntensityRange() && !options.getIntensityRange().encloses(DPosition<1>(spectrum[i].getIntensity()))) { continue; }
        if (im_array != nullptr && i < im_array->size() && !options.getIMRange().encloses(DPosition<1>((*im_array)[i]))) { continue; }
        kept.push_back(i);
      }
      if (kept.size() != spectrum.size()) { spectrum.select(kept); }
      return true;
    }

    /// The MSSpectrum of an mzPeak spectrum: its metadata @p md, and the peaks of @p in unless that is null. For a
    /// record left without the rest of its metadata (MetadataDetail::Deferred, not completed: getSpectrumPeaks()),
    /// @p deferred gives that rest (null without one): the unit of a per-peak ion mobility array is taken from it where
    /// neither the array's type nor the scans facet's ion_mobility_type names one, as for the completed record.
    void toSpectrum(const MzPeak::SpectrumMetadata& md, const MzPeak::Spectrum* in, MSSpectrum& out, const PeakFileOptions& options,
                    const std::function<const MzPeak::SpectrumExtras*()>& deferred = {})
    {
      out.setNativeID(md.id);
      if (md.ms_level) { out.setMSLevel(static_cast<UInt>(*md.ms_level)); }
      if (md.retention_time) { out.setRT(*md.retention_time); } // seconds (the library converts from the minutes stored)
      if (md.polarity)
      {
        if (*md.polarity > 0) { out.getInstrumentSettings().setPolarity(IonSource::Polarity::POSITIVE); }
        else if (*md.polarity < 0) { out.getInstrumentSettings().setPolarity(IonSource::Polarity::NEGATIVE); }
      }
      if (md.representation == "MS:1000127") { out.setType(SpectrumSettings::SpectrumType::CENTROID); }
      else if (md.representation == "MS:1000128") { out.setType(SpectrumSettings::SpectrumType::PROFILE); }
      if (md.base_peak_mz) { out.setMetaValue("base peak m/z", *md.base_peak_mz); }
      if (md.base_peak_intensity) { out.setMetaValue("base peak intensity", static_cast<double>(*md.base_peak_intensity)); }
      if (md.total_ion_current) { out.setMetaValue("total ion current", static_cast<double>(*md.total_ion_current)); }
      if (md.lowest_observed_mz) { out.setMetaValue("lowest observed m/z", *md.lowest_observed_mz); }
      if (md.highest_observed_mz) { out.setMetaValue("highest observed m/z", *md.highest_observed_mz); }
      if (md.filter_string && !md.filter_string->empty()) { out.setMetaValue("filter string", *md.filter_string); } // as MzMLHandler stores MS:1000512
      if (!md.spectrum_type.empty())
      {
        InstrumentSettings::ScanMode mode;
        if (scanMode(md.spectrum_type, mode)) { out.getInstrumentSettings().setScanMode(mode); }
        else { out.setMetaValue("spectrum type", md.spectrum_type); }
      }
      // The spectrum's ion mobility: a CV term of the spectrum or the scan, or the scans facet's ion_mobility_value
      // (which wins), or (as MzMLHandler does) that of the selected ion. The unit is taken from the first encoding
      // that names one.
      double value;
      for (const MzPeak::CvParam& p : md.parameters)
      {
        if (p.accession && *p.accession == "MS:1001581" && p.value && parseDouble(*p.value, value)) // FAIMS compensation voltage (as a spectrum term)
        {
          out.setDriftTime(value);
          out.setDriftTimeUnit(DriftTimeUnit::FAIMS_COMPENSATION_VOLTAGE);
          continue;
        }
        setCvMeta(out, p);
      }
      for (const MzPeak::CvParam& p : md.scan_parameters)
      {
        if (p.accession && *p.accession == "MS:1000016") { continue; } // scan start time: the RT
        if (p.accession && driftTimeUnit(p.accession) != DriftTimeUnit::NONE && p.value && parseDouble(*p.value, value))
        {
          out.setDriftTime(value);
          out.setDriftTimeUnit(driftTimeUnit(p.accession));
          continue;
        }
        setCvMeta(out, p);
      }
      if (md.ion_mobility) // the scans facet's ion mobility (ion_mobility_value / ion_mobility_type)
      {
        out.setDriftTime(*md.ion_mobility);
        const DriftTimeUnit unit = driftTimeUnit(md.ion_mobility_type);
        if (unit != DriftTimeUnit::NONE || out.getDriftTimeUnit() == DriftTimeUnit::NONE) { out.setDriftTimeUnit(unit); }
      }
      for (const MzPeak::ScanWindow& w : md.scan_windows)
      {
        ScanWindow sw;
        if (w.lower_limit) { sw.begin = *w.lower_limit; }
        if (w.upper_limit) { sw.end = *w.upper_limit; }
        for (const MzPeak::CvParam& p : w.parameters) { setCvMeta(sw, p); }
        out.getInstrumentSettings().getScanWindows().push_back(sw);
      }
      for (const MzPeak::PrecursorInfo& p : md.precursors) { out.getPrecursors().push_back(toPrecursor(p, options)); }
      if (!out.getPrecursors().empty() && out.getPrecursors().front().getDriftTime() != IMTypes::DRIFTTIME_NOT_SET)
      {
        const Precursor& first = out.getPrecursors().front();
        if (out.getDriftTime() == IMTypes::DRIFTTIME_NOT_SET)
        {
          // the selected ion's ion mobility is the spectrum's too (as MzMLHandler stores it in both)
          out.setDriftTime(first.getDriftTime());
          out.setDriftTimeUnit(first.getDriftTimeUnit());
        }
        else if (out.getDriftTimeUnit() == DriftTimeUnit::NONE)
        {
          out.setDriftTimeUnit(first.getDriftTimeUnit()); // (a scan-level value without a type: the selected ion's)
        }
      }
      if (in == nullptr) { return; } // (metadata only)

      const std::vector<double>& mz = in->mz();
      const std::vector<float>& intensity = in->intensity();
      const Size n = std::min(mz.size(), intensity.size());
      if (mz.size() != intensity.size())
      {
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, md.id,
                                    "mzPeak spectrum with " + std::to_string(mz.size()) + " m/z and " + std::to_string(intensity.size()) + " intensity values");
      }
      out.resize(n);
      for (Size i = 0; i < n; ++i)
      {
        out[i].setMZ(mz[i]);
        out[i].setIntensity(intensity[i]);
      }
      const std::vector<double>& mobility = in->ion_mobility_array();
      if (!mobility.empty() && mobility.size() == n)
      {
        DataArrays::FloatDataArray im_array;
        im_array.resize(n);
        for (Size i = 0; i < n; ++i) { im_array[i] = static_cast<float>(mobility[i]); }
        // the unit of the array: what its array type says (a drift time or an inverse reduced mobility array), else
        // the scans facet's ion_mobility_type, else the unit the spectrum's or the selected ion's ion mobility named,
        // else 1/K0 (timsTOF data, which is what carries per-peak mobilities). The spectrum's and the selected ion's
        // units are those of the completed record (a record not completed, see @p deferred, lacks the CV terms that
        // may name them).
        DriftTimeUnit unit = arrayUnit(in->ion_mobility_array_type());
        if (unit == DriftTimeUnit::NONE) { unit = driftTimeUnit(md.ion_mobility_type); }
        const MSSpectrum* named = &out;
        MSSpectrum completed;
        if (unit == DriftTimeUnit::NONE && deferred)
        {
          if (const MzPeak::SpectrumExtras* extras = deferred())
          {
            MzPeak::SpectrumMetadata full = md;
            extras->fill(full);
            toSpectrum(full, nullptr, completed, options); // (metadata only: returns before this block)
            named = &completed;
          }
        }
        if (unit == DriftTimeUnit::NONE) { unit = named->getDriftTimeUnit(); }
        if (unit == DriftTimeUnit::NONE && !named->getPrecursors().empty()) { unit = named->getPrecursors().front().getDriftTimeUnit(); }
        if (unit == DriftTimeUnit::NONE && !md.precursors.empty() && !md.precursors.front().selected_ions.empty())
        {
          unit = driftTimeUnit(md.precursors.front().selected_ions.front().ion_mobility_type); // (a type without a value)
        }
        if (unit == DriftTimeUnit::NONE) { unit = DriftTimeUnit::VSSC; }
        IMDataArrayUtils::setIMUnit(im_array, unit);
        out.getFloatDataArrays().push_back(std::move(im_array));
        // a spectrum with an ion mobility per peak holds no single drift time (as IMDataConverter leaves it)
        out.setDriftTime(IMTypes::DRIFTTIME_NOT_SET);
        out.setDriftTimeUnit(DriftTimeUnit::NONE);
      }
    }

    /// Whether the spectrum of record @p md is read without its peaks: a read without peaks (@p metadata_only), or a
    /// skipped MS level (a spectrum without a level is MS1, as an MSSpectrum; SRM spectra keep their peaks, as they
    /// become chromatograms)
    bool withoutPeaks(const MzPeak::SpectrumMetadata& md, const PeakFileOptions& options, bool metadata_only)
    {
      return metadata_only
             || (options.hasSkipPeaksMSLevels() && options.containsSkipPeaksMSLevel(md.ms_level.value_or(1))
                 && md.spectrum_type != "MS:1000583");
    }

    /// The MSSpectrum of spectrum @p i, whose record is @p md, in @p s: what load() and transform() give for it. The
    /// peaks are decoded with @p reader, unless @p no_peaks (withoutPeaks()) and no ion mobility range has to see the
    /// peaks' mobilities (as FileHandler applies that range before it clears the peaks); @p reader may be null if they
    /// are not. @p deferred: for a record not completed, see toSpectrum(). False, and @p s empty, if the peak-level
    /// options exclude the spectrum.
    bool decodeSpectrum(const MzPeak::SpectrumMetadata& md, MzPeak::Spectra* reader, Size i, bool no_peaks, const PeakFileOptions& options,
                        MSSpectrum& s, const std::function<const MzPeak::SpectrumExtras*()>& deferred = {})
    {
      if (no_peaks && !options.hasIMRange())
      {
        toSpectrum(md, nullptr, s, options);
      }
      else
      {
        const MzPeak::Spectrum in = (*reader)[i];
        toSpectrum(md, &in, s, options, deferred);
      }
      if (!filterPeaks(options, s))
      {
        s = MSSpectrum();
        return false;
      }
      if (no_peaks)
      {
        s.clear(false);
        s.shrink_to_fit(); // (clear(false) keeps the capacity of peaks decoded for an ion mobility range)
      }
      return true;
    }

    /// The chromatogram type of the mzPeak chromatogram type accession (as MzMLHandler maps them); false if unknown
    bool chromatogramType(const std::string& accession, ChromatogramSettings::ChromatogramType& type)
    {
      using CT = ChromatogramSettings::ChromatogramType;
      static const std::map<std::string, CT> types = {
        {"MS:1000810", CT::MASS_CHROMATOGRAM},
        {"MS:1000235", CT::TOTAL_ION_CURRENT_CHROMATOGRAM},
        {"MS:1000627", CT::SELECTED_ION_CURRENT_CHROMATOGRAM},
        {"MS:1000628", CT::BASEPEAK_CHROMATOGRAM},
        {"MS:1001472", CT::SELECTED_ION_MONITORING_CHROMATOGRAM},
        {"MS:1001473", CT::SELECTED_REACTION_MONITORING_CHROMATOGRAM},
        {"MS:1001474", CT::SELECTED_REACTION_MONITORING_CHROMATOGRAM},
        {"MS:1000811", CT::ELECTROMAGNETIC_RADIATION_CHROMATOGRAM},
        {"MS:1000812", CT::ABSORPTION_CHROMATOGRAM},
        {"MS:1000813", CT::EMISSION_CHROMATOGRAM},
      };
      const auto it = types.find(accession);
      if (it == types.end()) { return false; }
      type = it->second;
      return true;
    }

    /// The MSChromatogram of an mzPeak chromatogram
    MSChromatogram toChromatogram(const MzPeak::Chromatogram& in, const PeakFileOptions& options)
    {
      MSChromatogram out;
      const MzPeak::ChromatogramMetadata& md = in.metadata();
      out.setNativeID(md.id);
      ChromatogramSettings::ChromatogramType type;
      if (chromatogramType(md.chromatogram_type, type)) { out.setChromatogramType(type); }
      else if (!md.chromatogram_type.empty()) { out.setMetaValue("chromatogram type accession", md.chromatogram_type); }
      for (const MzPeak::CvParam& p : md.parameters) { setCvMeta(out, p); }
      if (!md.precursors.empty()) { out.setPrecursor(toPrecursor(md.precursors.front(), options)); }
      if (md.has_unreadable_product)
      {
        out.setMetaValue("product unreadable", "true"); // (the library could not read the product of an SRM chromatogram)
        OPENMS_LOG_WARN << "MzPeakFile: the product of chromatogram '" << md.id << "' could not be read; the chromatogram has no product" << std::endl;
      }
      const std::vector<double>& time = in.time(); // seconds
      const std::vector<float>& intensity = in.intensity();
      if (time.size() != intensity.size()) // (as toSpectrum rejects m/z and intensity arrays of different length)
      {
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, md.id,
                                    "mzPeak chromatogram with " + std::to_string(time.size()) + " time and " + std::to_string(intensity.size()) + " intensity values");
      }
      const Size n = time.size();
      out.resize(n);
      for (Size i = 0; i < n; ++i)
      {
        out[i].setRT(time[i]);
        out[i].setIntensity(intensity[i]);
      }
      return out;
    }

    /// Whether the date and time of @p stamp (its first 19 characters) are followed by an optional fraction of a second
    /// and a time zone, and nothing else: 'Z', or +hh:mm / -hh:mm up to 14:00. Both the start time of an mzPeak run
    /// (RFC 3339) and that of an mzML run (xs:dateTime) allow these.
    bool hasTimeZone(const std::string& stamp)
    {
      const auto digit = [&stamp](Size i) { return i < stamp.size() && stamp[i] >= '0' && stamp[i] <= '9'; };
      Size i = 19;
      if (i < stamp.size() && stamp[i] == '.')
      {
        ++i;
        if (!digit(i)) { return false; }
        while (digit(i)) { ++i; }
      }
      if (i + 1 == stamp.size()) { return stamp[i] == 'Z'; }
      if (i + 6 != stamp.size() || (stamp[i] != '+' && stamp[i] != '-') || !digit(i + 1) || !digit(i + 2) || stamp[i + 3] != ':' ||
          !digit(i + 4) || !digit(i + 5))
      {
        return false;
      }
      const int hours = (stamp[i + 1] - '0') * 10 + (stamp[i + 2] - '0');
      const int minutes = (stamp[i + 4] - '0') * 10 + (stamp[i + 5] - '0');
      return minutes <= 59 && hours * 60 + minutes <= 14 * 60;
    }

    /// The experimental settings of the run-level metadata of the archive
    void toSettings(const MzPeak::Index& index, const std::string& filename, ExperimentalSettings& settings)
    {
      const MzPeak::RunMetadata& md = index.metadata();
      // the repository accession of the archive, as MzMLHandler reads the accession of <mzML> (the library has no typed
      // field for it, but keeps the metadata object)
      if (const boost::json::value* accession = md.raw().if_contains("accession"); accession != nullptr && accession->is_string())
      {
        settings.setIdentifier(std::string(accession->as_string()));
      }
      if (md.run())
      {
        if (md.run()->id) { settings.setMetaValue("mzml_run_id", *md.run()->id); }
        if (md.run()->start_time)
        {
          try
          {
            // ISO 8601 (with or without fraction and zone; the zone is dropped) or "yyyy-MM-dd hh:mm:ss". set() throws
            // for anything else (fromString() would return an invalid DateTime instead).
            DateTime start;
            start.set(*md.run()->start_time);
            settings.setDateTime(start);
            // the original timestamp with its zone, which DateTime drops (as MzMLHandler keeps it; the writers use it as
            // it is, so only a well-formed one)
            std::string stamp = *md.run()->start_time;
            if (stamp.back() == 'z') { stamp.back() = 'Z'; }
            if (hasTimeZone(stamp)) { settings.setMetaValue("mzml_start_time_stamp", stamp); }
          }
          catch (...)
          {
            settings.setMetaValue("run start time", *md.run()->start_time);
          }
        }
      }
      if (md.file_description())
      {
        const ControlledVocabulary& cv = ControlledVocabulary::getPSIMSCV();
        for (const MzPeak::SourceFile& sf : md.file_description()->source_files)
        {
          SourceFile out;
          if (sf.name) { out.setNameOfFile(*sf.name); }
          if (sf.location) { out.setPathToFile(*sf.location); }
          for (const MzPeak::CvParam& p : sf.parameters)
          {
            if (!p.accession) { continue; } // (the terms below are recognised by their accession alone; setCvMeta needs a name)
            if (*p.accession == "MS:1000569" && p.value) { out.setChecksum(*p.value, SourceFile::ChecksumType::SHA1); }
            else if (*p.accession == "MS:1000568" && p.value) { out.setChecksum(*p.value, SourceFile::ChecksumType::MD5); }
            // the file format and the native ID format by the CV, as MzMLHandler reads them
            else if (cv.exists(*p.accession) && cv.isChildOf(*p.accession, "MS:1000560")) { out.setFileType(cv.getTerm(*p.accession).name); }
            else if (cv.exists(*p.accession) && cv.isChildOf(*p.accession, "MS:1000767"))
            {
              out.setNativeIDType(cv.getTerm(*p.accession).name);
              out.setNativeIDTypeAccession(*p.accession);
            }
            else { setCvMeta(out, p); }
          }
          settings.getSourceFiles().push_back(out);
        }
        for (const MzPeak::CvParam& p : md.file_description()->contents) { setCvMeta(settings, p); }
      }
      if (!md.instrument_configurations().empty())
      {
        const MzPeak::InstrumentConfiguration& ic = md.instrument_configurations().front();
        for (const MzPeak::CvParam& p : ic.parameters)
        {
          if (!p.accession || !p.name) { continue; }
          if (*p.accession == "MS:1000529" && p.value) { settings.getInstrument().setMetaValue("instrument serial number", *p.value); }
          else if (!p.value || p.value->empty())
          {
            // the instrument model term (MS:1000031 itself, "instrument model", stands for an unknown one)
            if (*p.accession != "MS:1000031") { settings.getInstrument().setName(*p.name); }
          }
          else { setCvMeta(settings.getInstrument(), p); }
        }
      }
      // (the instrument's software is not read back yet; data processing is per spectrum in OpenMS)
      (void)filename;
    }

    /// Moves the finished archive @p tmp over @p filename. On POSIX std::filesystem::rename replaces a file atomically.
    /// Windows does not replace an existing file that way: there the existing archive is set aside under a backup name
    /// first and put back if the move fails, so that a failed store() never loses it. (Compiled on every platform so
    /// that the code is checked; chosen by the platform at run time.)
    void replaceFile(const std::string& tmp, const std::string& filename)
    {
#ifdef _WIN32
      constexpr bool atomic_rename_replaces = false;
#else
      constexpr bool atomic_rename_replaces = true;
#endif
      std::error_code ec;
      if (atomic_rename_replaces || !std::filesystem::exists(to_path(filename), ec))
      {
        std::filesystem::rename(to_path(tmp), to_path(filename)); // (throws, e.g. for a directory in the way)
        return;
      }
      const std::string backup = filename + ".bak-" + File::getUniqueName(false);
      std::filesystem::rename(to_path(filename), to_path(backup)); // the archive that was there, set aside
      std::filesystem::rename(to_path(tmp), to_path(filename), ec);
      if (ec)
      {
        std::error_code restore;
        std::filesystem::rename(to_path(backup), to_path(filename), restore); // put it back
        throw Exception::UnableToCreateFile(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                            filename + " (cannot replace it with the finished archive " + tmp + ": " + ec.message()
                                            + (restore ? "; the previous archive is " + backup : std::string()) + ")");
      }
      std::filesystem::remove(to_path(backup), ec);
    }

    /// What tells one version of an archive file from another: store() writes a new file and renames it over the old one
    /// (a new inode), and any other writer changes the size or the modification time
    struct FileStamp
    {
      std::uintmax_t size = 0;
      std::filesystem::file_time_type mtime{};
      std::uint64_t device = 0; // (POSIX only; 0 elsewhere)
      std::uint64_t inode = 0;
      bool operator==(const FileStamp&) const = default;
    };

    /// The stamp of the regular file @p path; false for anything else (a directory archive is not shared: writing its
    /// members does not change the directory's own stamp)
    bool fileStamp(const std::filesystem::path& path, FileStamp& stamp)
    {
      std::error_code ec;
      if (!std::filesystem::is_regular_file(path, ec)) { return false; }
      stamp.size = std::filesystem::file_size(path, ec);
      if (ec) { return false; }
      stamp.mtime = std::filesystem::last_write_time(path, ec);
      if (ec) { return false; }
#if defined(__unix__) || defined(__APPLE__)
      struct stat st;
      if (::stat(path.c_str(), &st) != 0) { return false; }
      stamp.device = static_cast<std::uint64_t>(st.st_dev);
      stamp.inode = static_cast<std::uint64_t>(st.st_ino);
#endif
      return true;
    }

    /// The archives open in this process, by canonical path: an archive read again while an earlier load() or
    /// transform() of it still runs (e.g. a metadata pass beside a streamed read) shares that read's MzPeak::Index,
    /// whose Manager builds the per-spectrum metadata map (MetadataDetail::Deferred) and its SpectrumExtras once each
    /// (under its own locks; see SpectraReader) and shares the Parquet footers and the decoded row groups. Only weak
    /// references are kept, so an archive is closed with its last reader and nothing stays cached after the reads end;
    /// an entry whose file changed (FileStamp) is not used.
    struct IndexCache
    {
      struct Entry
      {
        std::weak_ptr<const MzPeak::Index> index;
        FileStamp stamp;
        bool forward_only = false; ///< the row-group cache still uses the smaller forward-read budget
      };
      std::mutex mutex;
      std::map<std::filesystem::path, Entry> entries;
    };

    enum class ArchiveAccess { Random, Forward };

    IndexCache& indexCache()
    {
      static IndexCache cache;
      return cache;
    }

    /// The canonical path of @p filename (the key of the IndexCache); empty if it cannot be resolved
    std::filesystem::path cacheKey(const std::string& filename)
    {
      std::error_code ec;
      std::filesystem::path key = std::filesystem::canonical(to_path(filename), ec);
      return ec ? std::filesystem::path() : key;
    }

    /// Drops the IndexCache entry of @p filename (after it was written; readers that hold its Index keep it)
    void forgetIndex(const std::string& filename)
    {
      const std::filesystem::path key = cacheKey(filename);
      if (key.empty()) { return; }
      IndexCache& cache = indexCache();
      std::lock_guard<std::mutex> guard(cache.mutex);
      cache.entries.erase(key);
    }

    /// The archive a load() or transform() reads: its Index (see openIndex()) and the stamp of the file it was opened
    /// from, which checkUnchanged() compares with the file that is there now
    struct OpenArchive
    {
      std::shared_ptr<const MzPeak::Index> index;
      std::filesystem::path stamped; ///< the (canonical) path of the stamped file; empty without a stamp (a directory)
      FileStamp stamp;
    };

    /// Throws a ParseError if the file @p archive was opened from has been replaced or written to since. The Index
    /// opens a member again by its path whenever a reader needs it (the per-thread readers' peak members, the members
    /// SpectrumExtras reads with the first batch, the chromatograms), and it would combine what it holds of the file it
    /// opened (the index entries, the metadata map, the Parquet footers, the decoded row groups) with the members of
    /// another file. Called after a read opened members, before it hands on what it read. (Members open already stay
    /// those of the file opened where the system keeps a replaced file for the handles open on it, as POSIX does.) A
    /// directory archive has no stamp and is not checked.
    void checkUnchanged(const OpenArchive& archive, const std::string& filename)
    {
      if (archive.stamped.empty()) { return; }
      FileStamp now;
      if (fileStamp(archive.stamped, now) && now == archive.stamp) { return; }
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename,
                                  "the mzPeak archive changed while it was being read (replaced or written to)");
    }

    /// Throws a ParseError if the file @p archive was opened from has been written to in place since: the same file
    /// (device and inode), with another size or modification time. Called by a batch that opened no members, whose
    /// readers read the members they hold open: those of a file written to in place give its new bytes, while a file
    /// renamed over the path (a new inode) or removed leaves them the file they opened, which is not checked here
    /// (checkUnchanged() fails the read wherever it opens members again). Without an inode (Windows, which does not
    /// replace or remove a file held open), any change fails the read. A directory archive has no stamp and is not
    /// checked.
    void checkNotWritten(const OpenArchive& archive, const std::string& filename)
    {
      if (archive.stamped.empty()) { return; }
      FileStamp now;
      if (!fileStamp(archive.stamped, now) || now == archive.stamp) { return; } // (gone, or unchanged)
      if (now.device != archive.stamp.device || now.inode != archive.stamp.inode) { return; } // (another file renamed over it)
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename,
                                  "the mzPeak archive changed while it was being read (written to)");
    }

    /// Opens the archive, or shares the Index of a read of it that is still running (see IndexCache), with the
    /// library's errors as OpenMS exceptions. An archive file that changes while it is opened is not shared, and the
    /// read fails at its first checkUnchanged().
    OpenArchive openIndex(const std::string& filename, ArchiveAccess access = ArchiveAccess::Random)
    {
      if (!File::exists(filename)) { throw Exception::FileNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename); }
      const std::filesystem::path key = cacheKey(filename);
      FileStamp stamp;
      const bool shared = !key.empty() && fileStamp(key, stamp);
      const bool forward_only = access == ArchiveAccess::Forward;
      const auto promote = [forward_only](IndexCache::Entry& entry, const MzPeak::Index& index)
      {
        if (entry.forward_only && !forward_only)
        {
          index.manager()->row_group_cache().set_budget(MzPeak::Util::RowGroupCache::kDefaultBudget);
          entry.forward_only = false;
        }
      };
      IndexCache& cache = indexCache();
      if (shared)
      {
        std::lock_guard<std::mutex> guard(cache.mutex);
        const auto it = cache.entries.find(key);
        if (it != cache.entries.end() && it->second.stamp == stamp)
        {
          if (std::shared_ptr<const MzPeak::Index> index = it->second.index.lock())
          {
            promote(it->second, *index);
            return {index, key, stamp};
          }
        }
      }
      // opened outside the lock (it reads the archive's index member), so that other archives open meanwhile; by its
      // canonical path, wherever it has one: the Index opens its members again by the path it was opened with (a
      // directory archive, which has no stamp and is not shared, each member as path/name on every use), and neither
      // this read nor a later one that shares the Index must get another archive's members through a symbolic link
      // retargeted or a relative path resolved against another working directory meanwhile
      std::shared_ptr<const MzPeak::Index> index;
      try
      {
        index = std::make_shared<const MzPeak::Index>(MzPeak::open(!key.empty() ? key : to_path(filename)));
      }
      catch (const std::exception& e)
      {
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, std::string("cannot open mzPeak run: ") + e.what());
      }
      if (forward_only)
      {
        // transform() walks sorted spectrum indices in batches. Its readers
        // keep the current groups alive and can still decode ahead. Retain
        // less history until a concurrent non-forward reader needs the full budget.
        constexpr std::size_t stream_budget = MzPeak::Util::RowGroupCache::kDefaultBudget / 2;
        index->manager()->row_group_cache().set_budget(stream_budget);
      }
      if (!shared) { return {index, {}, {}}; }
      FileStamp after;
      if (!fileStamp(key, after) || !(after == stamp)) { return {index, key, stamp}; } // (changed while being opened: not shared)
      std::lock_guard<std::mutex> guard(cache.mutex);
      IndexCache::Entry& entry = cache.entries[key];
      if (entry.stamp == stamp)
      {
        // opened by another thread meanwhile: share the first one (this one closes again)
        if (std::shared_ptr<const MzPeak::Index> other = entry.index.lock())
        {
          promote(entry, *other);
          return {other, key, stamp};
        }
      }
      entry.index = index;
      entry.stamp = stamp;
      entry.forward_only = forward_only;
      std::erase_if(cache.entries, [](const auto& e) { return e.second.index.expired(); }); // (closed archives)
      return {index, key, stamp};
    }

    /// The number of threads that decode spectra in parallel: the OpenMP threads of the calling thread, but no more
    /// than the limit on open files allows. Every per-thread reader keeps its peak members open (a descriptor each:
    /// the data member and, for a profile archive, the centroid one; the metadata members it does not keep), so on a
    /// machine with hundreds of cores a reader per thread can still exceed a low soft limit (macOS: 256); the readers
    /// are bounded by that limit, with room for the files the process has open already (including the shared
    /// reader's metadata members).
    int readerThreads()
    {
      int n = 1;
#ifdef _OPENMP
      n = omp_get_max_threads();
#endif
#if defined(__unix__) || defined(__APPLE__)
      struct rlimit limit;
      if (getrlimit(RLIMIT_NOFILE, &limit) == 0 && limit.rlim_cur != RLIM_INFINITY)
      {
        const rlim_t per_reader = 4, reserved = 128; // (2 held, 2 to spare)
        const rlim_t budget = limit.rlim_cur > reserved + per_reader ? (limit.rlim_cur - reserved) / per_reader : 1;
        if (budget < static_cast<rlim_t>(n)) { n = static_cast<int>(budget); }
      }
#endif
      return n;
    }

    /// The spectra of an archive, read with the OpenMP threads of the calling thread (bounded by readerThreads()):
    /// the metadata from the archive's map, shared by every thread; the peaks with one Spectra (the library's reader)
    /// per thread, made when a thread first needs one and kept for the later batches. A read without peaks (metadata
    /// only, and no ion mobility range that has to see the peaks' mobilities) makes no reader at all: every thread
    /// takes the metadata from the map, which is immutable and read by every thread at once.
    ///
    /// The map is the library's MetadataDetail::Deferred one: what selecting and decoding spectra needs, read before
    /// the first spectrum. The rest of each spectrum's metadata (its CV parameters, the scan's filter string, the
    /// precursors' activation) is read for all spectra at once (MzPeak::SpectrumExtras), on a thread of its own while
    /// the map is read, taken by the first batch and copied into each spectrum's record by the thread that decodes
    /// it: the record is then the one MetadataDetail::Full gives.
    ///
    /// Reads of one archive at the same time share its MzPeak::Index (openIndex()) and so its Manager, which holds the
    /// map and the SpectrumExtras: each is built once, by the first read that asks for it, under the Manager's lock
    /// (its own lock for each, so the extras of one read do not wait for the map of another); a read that asks
    /// meanwhile waits for that build and takes the result. Both are immutable once built, so the threads of every
    /// read fill their records from them at once. The per-thread readers are each read's own.
    ///
    /// The extras and the readers open their members by the archive's path, after the index was read: the first batch
    /// (which takes the extras) and a batch that made a reader check that the archive file is still the one opened
    /// (checkUnchanged()) before it returns a spectrum; a later batch, whose readers read the members they hold open,
    /// that the file they hold was not written to in place (checkNotWritten()).
    class SpectraReader
    {
    public:
      /// @p indices: the positions to read (MzPeakFile::setSpectrumIndices(): ascending, unique), or nullptr for all
      SpectraReader(const OpenArchive& archive, const PeakFileOptions& options, const std::vector<Size>* indices = nullptr) :
        archive_(archive), index_(*archive.index), options_(options),
        extras_ahead_(asyncOrDeferred([&index = index_] { return index.spectrum_extras(); })),
        spectra_(index_.spectra(MzPeak::MetadataDetail::Deferred)), map_(spectra_.metadata_map())
      {
        // the spectra the scan-level options keep, from the metadata map alone (without one, all of them), of those
        // at the positions asked for
        const Size n = spectra_.size();
        const bool by_scan = options_.hasMSLevels() || options_.hasRTRange() || options_.hasPrecursorMZRange();
        if (indices != nullptr)
        {
          kept_.reserve(std::min(indices->size(), n));
          for (const Size i : *indices)
          {
            if (i >= n) { break; } // (ascending: the rest are past the last spectrum as well)
            if (!by_scan || keepByMetadata(metadata(i), options_)) { kept_.push_back(i); }
          }
          return;
        }
        if (!by_scan)
        {
          kept_.resize(n);
          std::iota(kept_.begin(), kept_.end(), Size(0));
          return;
        }
        kept_.reserve(n);
        for (Size i = 0; i < n; ++i)
        {
          if (keepByMetadata(metadata(i), options_)) { kept_.push_back(i); }
        }
      }

      /// The number of spectra in the file
      Size total() const { return spectra_.size(); }

      /// The indices (in file order) of the spectra the options keep
      const std::vector<Size>& kept() const { return kept_; }

      /// The spectra kept[first..last) as MSSpectra, decoded in parallel: out[k] is the spectrum of kept[first + k];
      /// excluded[k] is set for a spectrum the peak-level options exclude (left empty). What @p out held before (the
      /// previous batch of transform()) is destroyed by the decoding threads, each slot before it is decoded again.
      void decode(Size first, Size last, std::vector<MSSpectrum>& out, std::vector<char>& excluded, const std::string& filename)
      {
        const Size n = last - first;
        // the slots that hold a spectrum of an earlier batch: reset in the parallel region below (the rest is made or
        // destroyed here: the slots of a first batch are new, those of a last, shorter batch go)
        const Size reused = std::min(out.size(), n);
        out.resize(n);
        excluded.assign(n, 0);
        // whether this batch opened members by the archive's path (the extras, or a reader): then the archive file must
        // still be the one opened (set before the parallel region, or under its reader lock; read after it)
        bool opened = false;
        if (!extras_read_)
        {
          try
          {
            // (read on a thread of its own since the reader was made, while it read the map; built once per archive,
            // under the Manager's lock: a read that shares the Index and asks at the same time waits for this build,
            // or this one for its, and both hold the same immutable extras)
            extras_ = extras_ahead_.get();
          }
          catch (const std::exception& e)
          {
            checkUnchanged(archive_, filename); // (a file changed meanwhile is the better explanation)
            throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, std::string("error reading mzPeak spectrum metadata: ") + e.what());
          }
          extras_read_ = true;
          opened = true;
        }
        std::exception_ptr error;      // the first error (written under the critical section below)
        std::atomic<bool> failed{false}; // whether one happened (read by every thread without a lock)
        const bool metadata_only = options_.getMetadataOnly() || !options_.getFillData();
        const auto fail = [&error, &failed]()
        {
#ifdef _OPENMP
#pragma omp critical(MzPeakFile_error)
#endif
          {
            if (!error) { error = std::current_exception(); }
          }
          failed.store(true, std::memory_order_release);
        };
        const int team = readerThreads();
        // Spectra per chunk of the worksharing loop: 64 (the batch in 32 chunks) with up to 8 threads, fewer with more,
        // so that every thread of a large team gets about four chunks of a batch (and the batch's last chunk, which the
        // others wait for at the barrier, stays short)
        const int chunk = static_cast<int>(std::clamp<Size>(n / (4 * static_cast<Size>(std::max(team, 1))), 1, 64));
#ifdef _OPENMP
#pragma omp parallel num_threads(team)
#endif
        {
          // this thread's reader (the library's concurrency model: one per thread), made with the thread's first
          // spectrum whose peaks are decoded (see below) and kept for the later batches
          MzPeak::Spectra* local = nullptr;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, chunk)
#endif
          for (SignedSize k = 0; k < static_cast<SignedSize>(n); ++k)
          {
            if (static_cast<Size>(k) < reused) { out[k] = MSSpectrum(); } // (the previous batch's spectrum)
            if (failed.load(std::memory_order_acquire)) { continue; }
            try
            {
              MSSpectrum& s = out[k];
              const Size i = kept_[first + k];
              // the spectrum's record, completed (a copy of its own: the map is shared)
              MzPeak::SpectrumMetadata md = metadata(i);
              if (extras_) { extras_->fill(md); }
              const bool no_peaks = withoutPeaks(md, options_, metadata_only);
              // (the peaks are still decoded if an ion mobility range has to see per-peak mobilities, as FileHandler
              // applies that range before it clears the peaks)
              if (local == nullptr && (!no_peaks || options_.hasIMRange()))
              {
                // The vector is grown under the lock, as the team may be larger than in an earlier batch; the reader
                // itself stays where it is, so the pointer taken here stays valid. (No exception may leave the
                // critical section: an error is rethrown after it.)
                std::exception_ptr made_error;
#ifdef _OPENMP
#pragma omp critical(MzPeakFile_reader)
#endif
                {
                  try
                  {
#ifdef _OPENMP
                    const Size t = static_cast<Size>(omp_get_thread_num());
#else
                    const Size t = 0;
#endif
                    if (readers_.size() <= t) { readers_.resize(t + 1); }
                    // (peaks only: the metadata comes from the shared map; Spectra is not movable)
                    if (!readers_[t])
                    {
                      opened = true;
                      readers_[t].reset(new MzPeak::Spectra(index_.spectra(MzPeak::MetadataDetail::Deferred, MzPeak::SpectraParts::NoMetadataHandles)));
                    }
                    local = readers_[t].get();
                  }
                  catch (...)
                  {
                    made_error = std::current_exception();
                  }
                }
                if (made_error) { std::rethrow_exception(made_error); }
              }
              if (!decodeSpectrum(md, local, i, no_peaks, options_, s)) { excluded[k] = 1; }
            }
            catch (...)
            {
              fail();
            }
          }
        }
        // (before an error: a file changed meanwhile explains it better)
        if (opened) { checkUnchanged(archive_, filename); }
        else if (!readers_.empty()) { checkNotWritten(archive_, filename); } // (the readers of an earlier batch read this one)
        if (error)
        {
          try
          {
            std::rethrow_exception(error);
          }
          catch (Exception::BaseException&)
          {
            throw;
          }
          catch (const std::exception& e)
          {
            throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, std::string("error reading mzPeak spectra: ") + e.what());
          }
        }
      }

    private:
      /// The metadata of spectrum @p i from the shared map (an empty record for an index the map lacks, as
      /// MzPeak::Spectrum::metadata() gives it)
      const MzPeak::SpectrumMetadata& metadata(Size i) const
      {
        static const MzPeak::SpectrumMetadata empty{};
        if (!map_) { return empty; }
        const auto it = map_->find(i);
        return it == map_->end() ? empty : it->second;
      }

      const OpenArchive& archive_;
      const MzPeak::Index& index_;
      /// A copy: the next batch is decoded while the consumer takes one, so the options are those of the call's start
      const PeakFileOptions options_;
      /// The extras (MzPeak::Index::spectrum_extras()), read on a thread of their own from the start, beside the map
      /// (taken by the first batch; a reader that decodes none waits for the read when it is destroyed, and drops it)
      std::future<std::shared_ptr<const MzPeak::SpectrumExtras>> extras_ahead_;
      MzPeak::Spectra spectra_;
      std::shared_ptr<const MzPeak::Spectra::MetadataMap> map_; ///< the archive's metadata map (immutable, shared)
      std::vector<Size> kept_;
      std::vector<std::unique_ptr<MzPeak::Spectra>> readers_; ///< by OpenMP thread number; made on first use
      std::shared_ptr<const MzPeak::SpectrumExtras> extras_; ///< the rest of the metadata (read with the first batch)
      bool extras_read_ = false;
    };

    /// A thread that decodes the batches of transform() one at a time (SpectraReader::decode()), so that the calling
    /// thread hands the previous batch to the consumer meanwhile. Only this thread decodes, one batch at a time, so the
    /// reader's per-thread readers are used as without it. Destroying it waits for a decode in flight.
    class DecodeAhead
    {
    public:
      DecodeAhead(SpectraReader& reader, const std::string& filename) : reader_(reader), filename_(filename), thread_([this] { run_(); }) {}

      ~DecodeAhead()
      {
        {
          std::lock_guard<std::mutex> guard(mutex_);
          stop_ = true;
        }
        job_cv_.notify_all();
        thread_.join();
      }

      DecodeAhead(const DecodeAhead&) = delete;
      DecodeAhead& operator=(const DecodeAhead&) = delete;

      /// Starts decoding kept[first..last) into @p out and @p excluded, with @p threads OpenMP threads (those of the
      /// calling thread now: a change the caller makes after this call applies from the next start(), not to this job).
      /// The calling thread's dynamic adjustment and nesting limit go with it: a thread of its own starts from the
      /// process's initial settings, not from what the caller set.
      void start(Size first, Size last, std::vector<MSSpectrum>* out, std::vector<char>* excluded, int threads)
      {
        Job job{first, last, out, excluded, threads};
#ifdef _OPENMP
        job.dynamic = omp_get_dynamic();
#if _OPENMP >= 200805 // (OpenMP 3.0; not MSVC's /openmp, 2.0)
        job.max_active_levels = omp_get_max_active_levels();
#endif
#endif
        {
          std::lock_guard<std::mutex> guard(mutex_);
          job_ = job;
          has_job_ = true;
          done_ = false;
          error_ = nullptr;
        }
        job_cv_.notify_all();
      }

      /// Waits for the decode started last; rethrows its error
      void wait()
      {
        std::unique_lock<std::mutex> lock(mutex_);
        done_cv_.wait(lock, [this] { return done_; });
        if (error_) { std::rethrow_exception(error_); }
      }

    private:
      struct Job
      {
        Size first = 0, last = 0;
        std::vector<MSSpectrum>* out = nullptr;
        std::vector<char>* excluded = nullptr;
        int threads = 1;
        int dynamic = 0, max_active_levels = 1; ///< the caller's (OpenMP)
      };

      void run_()
      {
        for (;;)
        {
          Job job;
          {
            std::unique_lock<std::mutex> lock(mutex_);
            job_cv_.wait(lock, [this] { return has_job_ || stop_; });
            if (stop_) { return; }
            job = job_;
            has_job_ = false;
          }
          std::exception_ptr error;
          try
          {
#ifdef _OPENMP
            omp_set_num_threads(std::max(1, job.threads));
            omp_set_dynamic(job.dynamic);
#if _OPENMP >= 200805
            omp_set_max_active_levels(job.max_active_levels);
#endif
#endif
            reader_.decode(job.first, job.last, *job.out, *job.excluded, filename_);
          }
          catch (...)
          {
            error = std::current_exception();
          }
          {
            std::lock_guard<std::mutex> guard(mutex_);
            error_ = error;
            done_ = true;
          }
          done_cv_.notify_all();
        }
      }

      SpectraReader& reader_;
      const std::string& filename_;
      std::mutex mutex_;
      std::condition_variable job_cv_, done_cv_;
      Job job_;
      bool has_job_ = false, done_ = true, stop_ = false;
      std::exception_ptr error_;
      std::thread thread_; ///< (last: started once the members above exist)
    };

    /// The OpenMP threads of the calling thread (1 without OpenMP)
    int callerThreads()
    {
#ifdef _OPENMP
      return omp_get_max_threads();
#else
      return 1;
#endif
    }

    /// The chromatograms of an archive
    std::vector<MSChromatogram> readChromatograms(const MzPeak::Index& index, const PeakFileOptions& options, const std::string& filename)
    {
      std::vector<MSChromatogram> out;
      try
      {
        MzPeak::Chromatograms chromatograms = index.chromatograms();
        const Size n = chromatograms.size();
        out.reserve(n);
        for (Size i = 0; i < n; ++i) { out.push_back(toChromatogram(chromatograms[i], options)); }
      }
      catch (Exception::BaseException&)
      {
        throw;
      }
      catch (const std::exception& e)
      {
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, std::string("error reading mzPeak chromatograms: ") + e.what());
      }
      return out;
    }

    // ---------------------------------------------------------------------------------------------------------------
    // Writing
    // ---------------------------------------------------------------------------------------------------------------

    MzPeak::SpectrumData toSpectrumData(const MSSpectrum& in, Size index)
    {
      MzPeak::SpectrumData out;
      const Size n = in.size();
      out.mz.resize(n);
      out.intensity.resize(n);
      for (Size i = 0; i < n; ++i)
      {
        out.mz[i] = in[i].getMZ();
        out.intensity[i] = in[i].getIntensity();
      }
      // (an unknown type is estimated from the peaks, as PeakPickerHiRes does; a spectrum without peaks is centroided)
      out.centroid = in.getType(true) != SpectrumSettings::SpectrumType::PROFILE;
      out.ms_level = static_cast<uint8_t>(std::min<UInt>(in.getMSLevel(), 255));
      out.retention_time = in.getRT();
      switch (in.getInstrumentSettings().getPolarity())
      {
        case IonSource::Polarity::POSITIVE: out.polarity = 1; break;
        case IonSource::Polarity::NEGATIVE: out.polarity = -1; break;
        default: break;
      }
      out.id = in.getNativeID().empty() ? "index=" + std::to_string(index) : in.getNativeID();
      for (const Precursor& p : in.getPrecursors())
      {
        MzPeak::PrecursorData pd;
        // As MzMLHandler keeps them: getMZ() is the selected ion m/z, and the isolation target the meta value
        // "isolation window target m/z" where it differed; or getMZ() is the target and the selected ion the meta value
        // "selected ion m/z" (PeakFileOptions::setPrecursorMZSelectedIon(false))
        double target = p.getMZ(), selected = p.getMZ();
        if (p.metaValueExists("isolation window target m/z")) { target = static_cast<double>(p.getMetaValue("isolation window target m/z")); }
        else if (p.metaValueExists("selected ion m/z")) { selected = static_cast<double>(p.getMetaValue("selected ion m/z")); }
        pd.isolation_target_mz = static_cast<float>(target);
        pd.isolation_lower_offset = static_cast<float>(p.getIsolationWindowLowerOffset());
        pd.isolation_upper_offset = static_cast<float>(p.getIsolationWindowUpperOffset());
        MzPeak::SelectedIonData ion;
        ion.mz = selected;
        if (p.getCharge() != 0) { ion.charge = p.getCharge(); }
        if (p.getIntensity() != 0) { ion.intensity = p.getIntensity(); }
        pd.selected_ions.push_back(ion);
        out.precursors.push_back(std::move(pd));
      }
      if (in.getDriftTime() != IMTypes::DRIFTTIME_NOT_SET)
      {
        out.ion_mobility = in.getDriftTime();
        out.ion_mobility_type = ionMobilityType(in.getDriftTimeUnit());
      }
      if (in.metaValueExists("filter string")) { out.filter_string = in.getMetaValue("filter string").toString(); } // scans facet filter_string
      // The spectrum type (MS:1000559) of the scan mode, which the reader maps back (an SRM spectrum must stay one so
      // that FileHandler turns it into a chromatogram); else a type the reader kept as the meta value "spectrum type"
      const InstrumentSettings::ScanMode mode = in.getInstrumentSettings().getScanMode();
      for (const auto& [term, m] : scanModeTerms())
      {
        if (m == mode) { out.spectrum_type = term; break; }
      }
      if (!out.spectrum_type && in.metaValueExists("spectrum type")) { out.spectrum_type = in.getMetaValue("spectrum type").toString(); }
      return out;
    }

    /// The PSI-MS term below @p parent_accession named @p name, or nullptr (none of that name, or an empty name)
    const ControlledVocabulary::CVTerm* childWithName(const std::string& parent_accession, const std::string& name)
    {
      if (name.empty()) { return nullptr; }
      const ControlledVocabulary& cv = ControlledVocabulary::getPSIMSCV();
      const ControlledVocabulary::CVTerm* found = nullptr;
      cv.iterateAllChildren(parent_accession, [&cv, &name, &found](const std::string& child)
      {
        const ControlledVocabulary::CVTerm& term = cv.getTerm(child);
        if (term.name != name) { return false; }
        found = &term;
        return true;
      });
      return found;
    }

    /// The data file content (MS:1000524) terms of @p exp: the spectrum type of each scan mode of its spectra, "mass
    /// spectrum" for an unknown one and for a run without spectra (as MzMLHandler writes fileContent)
    std::set<std::string> fileContent(const std::set<InstrumentSettings::ScanMode>& modes)
    {
      std::set<std::string> content;
      for (const InstrumentSettings::ScanMode mode : modes)
      {
        std::string accession = "MS:1000294"; // mass spectrum
        for (const auto& [term, m] : scanModeTerms())
        {
          if (m == mode) { accession = term; break; }
        }
        content.insert(accession);
      }
      if (content.empty()) { content.insert("MS:1000294"); }
      return content;
    }

    /// The id of the run (the specification requires one): the id that toSettings() kept, else the name of the file that
    /// @p exp was loaded from (if its reader set it), else that of its first source file (both without path and
    /// extension), else "run". The loaded file comes first, as the source file of a Bruker run is often "analysis.tdf",
    /// whatever the run.
    std::string runId(const ExperimentalSettings& exp)
    {
      // (ru_0 is no id: MzMLHandler writes it for every run)
      if (const std::string id = exp.getMetaValue("mzml_run_id", "").toString(); !id.empty() && id != "ru_0") { return id; }
      const std::string source = exp.getSourceFiles().empty() ? "" : exp.getSourceFiles()[0].getNameOfFile();
      for (const std::string& file : {exp.getLoadedFilePath(), source})
      {
        if (const std::string name = FileNameUtils::stripExtension(File::basename(file)); !name.empty()) { return name; }
      }
      return "run";
    }

    /// The start time of @p exp as an RFC 3339 date-time, or empty. DateTime has no zone, so only the timestamp the
    /// reader kept (meta value "mzml_start_time_stamp") is written, and only if it carries a zone (hasTimeZone()) and
    /// agrees with the start time: a time without a zone may be hours off, and start_time is optional. A malformed
    /// stamp is left out as well: MzMLHandler keeps the stamp as it was written and checks only its first 19 characters.
    std::string startTime(const ExperimentalSettings& exp)
    {
      if (!exp.getDateTime().isValid() || !exp.metaValueExists("mzml_start_time_stamp")) { return {}; }
      const std::string stamp = exp.getMetaValue("mzml_start_time_stamp").toString();
      // the date and time (the first 19 characters) must be those of the start time (not a stale meta value)
      if (stamp.compare(0, 19, exp.getDateTime().toString("yyyy-MM-ddThh:mm:ss")) != 0 || !hasTimeZone(stamp)) { return {}; }
      return stamp;
    }

    /// The run-level metadata of the archive: run, file content, source files, software, instrument configuration and
    /// data processing
    MzPeak::RunMetadata toRunMetadata(const ExperimentalSettings& exp, const std::set<InstrumentSettings::ScanMode>& modes)
    {
      namespace json = boost::json;
      // a CV parameter without a value, named as in the PSI-MS CV
      const auto cv_param = [](const std::string& accession)
      {
        json::object p;
        p["accession"] = accession;
        p["name"] = ControlledVocabulary::getPSIMSCV().getTerm(accession).name;
        return p;
      };
      json::object root;
      if (!exp.getIdentifier().empty()) { root["accession"] = exp.getIdentifier(); }
      // The run block. The mzPeak specification requires its id and the default instrument configuration, data
      // processing and source file references, which point into the lists written below. Without a source file there
      // is nothing for default_source_file_id to point at (the specification has no value for that case yet), so the
      // run block is left out rather than written with a reference to nothing. (It was optional until Draft 6, which
      // requires it, so such an archive does not validate.)
      if (!exp.getSourceFiles().empty())
      {
        json::object run;
        run["id"] = runId(exp);
        run["default_instrument_configuration_id"] = 0;
        run["default_data_processing_id"] = "OpenMS_conversion";
        run["default_source_file_id"] = "sf0";
        const std::string start = startTime(exp);
        if (!start.empty()) { run["start_time"] = start; }
        root["run"] = run;
      }
      json::array source_files;
      Size k = 0;
      for (const SourceFile& sf : exp.getSourceFiles())
      {
        json::object o;
        o["id"] = "sf" + std::to_string(k++);
        o["name"] = sf.getNameOfFile();
        o["location"] = sf.getPathToFile();
        json::array parameters;
        const auto param = [&parameters](const std::string& accession, const std::string& name, const std::string& value)
        {
          json::object p;
          p["accession"] = accession;
          p["name"] = name;
          if (!value.empty()) { p["value"] = value; }
          parameters.push_back(p);
        };
        if (!sf.getChecksum().empty() && sf.getChecksumType() == SourceFile::ChecksumType::SHA1) { param("MS:1000569", "SHA-1", sf.getChecksum()); }
        else if (!sf.getChecksum().empty() && sf.getChecksumType() == SourceFile::ChecksumType::MD5) { param("MS:1000568", "MD5", sf.getChecksum()); }
        // the file format and the native ID format as CV terms (as MzMLHandler writes them; a name not in the CV is left out)
        if (const ControlledVocabulary::CVTerm* term = childWithName("MS:1000560", sf.getFileType())) { param(term->id, term->name, ""); }
        const ControlledVocabulary::CVTerm* id_term = nullptr;
        if (!sf.getNativeIDTypeAccession().empty() && ControlledVocabulary::getPSIMSCV().exists(sf.getNativeIDTypeAccession()))
        {
          id_term = &ControlledVocabulary::getPSIMSCV().getTerm(sf.getNativeIDTypeAccession());
        }
        if (id_term == nullptr) { id_term = childWithName("MS:1000767", sf.getNativeIDType()); }
        if (id_term != nullptr) { param(id_term->id, id_term->name, ""); }
        if (!parameters.empty()) { o["parameters"] = parameters; }
        source_files.push_back(o);
      }
      json::array contents;
      for (const std::string& accession : fileContent(modes)) { contents.push_back(cv_param(accession)); }
      json::object fd;
      fd["contents"] = contents;
      fd["source_files"] = source_files;
      root["file_description"] = fd;
      json::array software;
      {
        json::object o;
        o["id"] = "OpenMS";
        o["version"] = VersionInfo::getVersion();
        o["parameters"] = json::array{cv_param("MS:1003430")}; // OpenMS (a child of software, MS:1000531)
        software.push_back(o);
      }
      // the acquisition software of the instrument, which the instrument configuration references: by its software term
      // ("Bruker" is "Bruker software", as for MzMLHandler), as "acquisition software" if it has no name, else as a custom
      // tool
      const Software& instrument_software = exp.getInstrument().getSoftware();
      {
        json::object o;
        o["id"] = "so_in_0";
        o["version"] = instrument_software.getVersion(); // (required, so also if it is not known)
        const std::string& name = instrument_software.getName();
        const ControlledVocabulary::CVTerm* term = childWithName("MS:1000531", name);
        if (term == nullptr) { term = childWithName("MS:1000531", name + " software"); }
        json::object p = cv_param(term != nullptr ? term->id : name.empty() ? "MS:1001455" : "MS:1000799");
        if (term == nullptr && !name.empty()) { p["value"] = name; }
        o["parameters"] = json::array{p};
        software.push_back(o);
      }
      root["software_list"] = software;
      // the default instrument configuration (id 0) with the term of the instrument model, or "instrument model" itself for
      // an unknown one (the specification requires one of them)
      {
        json::object ic;
        ic["id"] = 0;
        const Instrument& instrument = exp.getInstrument();
        const ControlledVocabulary::CVTerm* model =
          childWithName("MS:1000031", instrument.getName().empty() ? instrument.getModel() : instrument.getName());
        ic["parameters"] = json::array{cv_param(model != nullptr ? model->id : "MS:1000031")};
        ic["components"] = json::array();
        ic["software_id"] = "so_in_0";
        root["instrument_configuration_list"] = json::array{ic};
      }
      // the default data processing: the conversion by OpenMS that wrote this archive
      {
        json::object method;
        method["order"] = 1;
        method["software_id"] = "OpenMS";
        method["parameters"] = json::array{cv_param("MS:1000530")}; // file format conversion
        json::object dp;
        dp["id"] = "OpenMS_conversion";
        dp["methods"] = json::array{method};
        root["data_processing_method_list"] = json::array{dp};
      }
      // A string that is not UTF-8 (e.g. a file name in another encoding) would make the index unreadable: replace the
      // non-ASCII bytes then
      std::string text = json::serialize(root);
      boost::system::error_code not_utf8;
      json::parse(text, not_utf8);
      if (not_utf8)
      {
        std::replace_if(text.begin(), text.end(), [](char c) { return static_cast<unsigned char>(c) > 127; }, '?');
        root = json::parse(text).as_object();
      }
      return MzPeak::RunMetadata(root);
    }
  } // namespace

  void MzPeakFile::load(const std::string& filename, PeakMap& exp)
  {
    ReleaseDecodeBuffers release; // (first: destroyed after the index and the reader)
    exp.reset();
    // the options of the call's start, for the spectra and the chromatograms (a progress logger may change options_ meanwhile)
    const PeakFileOptions options = options_;
    const OpenArchive archive = openIndex(filename);
    const MzPeak::Index& index = *archive.index;
    toSettings(index, filename, exp);
    SpectraReader reader(archive, options, has_spectrum_indices_ ? &spectrum_indices_ : nullptr);
    const std::vector<Size>& kept = reader.kept();
    std::vector<MSSpectrum> spectra;
    std::vector<char> excluded;
    {
      const ProgressScope progress(*this, 0, static_cast<SignedSize>(kept.size()), "Loading mzPeak file"); // (ended on an error as well)
      reader.decode(0, kept.size(), spectra, excluded, filename);
    }
    // drop the spectra the peak-level options excluded
    Size n = 0;
    for (Size i = 0; i < spectra.size(); ++i)
    {
      if (excluded[i]) { continue; }
      if (n != i) { spectra[n] = std::move(spectra[i]); }
      ++n;
    }
    spectra.resize(n);
    std::vector<MSChromatogram> chromatograms = readChromatograms(index, options, filename);
    checkUnchanged(archive, filename); // (the chromatograms opened their member after the spectra; before exp gets either)
    exp.setSpectra(std::move(spectra));
    exp.setChromatograms(std::move(chromatograms));
    exp.setLoadedFileType(FileTypes::MZPEAK); // (not by content: DocumentIdentifier would open the ZIP as a compressed single file)
    exp.setLoadedFilePath(filename);
    exp.updateRanges();
  }

  void MzPeakFile::transform(const std::string& filename, Interfaces::IMSDataConsumer* consumer)
  {
    ReleaseDecodeBuffers release; // (first: destroyed after the index and the reader)
    if (consumer == nullptr) { throw Exception::NullPointer(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION); }
    const OpenArchive archive = openIndex(filename, ArchiveAccess::Forward);
    const MzPeak::Index& index = *archive.index;
    // The run's settings are made on a thread of their own while the reader reads the metadata map (the first ones
    // of a process load the PSI-MS CV). An error of theirs comes first, as when they were made before the reader.
    std::future<ExperimentalSettings> settings_ahead = asyncOrDeferred([&index, &filename]
    {
      ExperimentalSettings s;
      toSettings(index, filename, s);
      return s;
    });
    std::unique_ptr<SpectraReader> made;
    try
    {
      made = std::make_unique<SpectraReader>(archive, options_, has_spectrum_indices_ ? &spectrum_indices_ : nullptr);
    }
    catch (...)
    {
      settings_ahead.get();
      throw;
    }
    const ExperimentalSettings settings = settings_ahead.get();
    SpectraReader& reader = *made;
    const std::vector<Size>& kept = reader.kept();
    std::vector<MSChromatogram> chromatograms = readChromatograms(index, options_, filename);
    checkUnchanged(archive, filename); // (before the consumer gets anything; each batch that opens members checks again)
    consumer->setExperimentalSettings(settings);
    consumer->setExpectedSize(kept.size(), chromatograms.size());
    {
      const ProgressScope progress(*this, 0, static_cast<SignedSize>(kept.size()), "Reading mzPeak file"); // (first: ended after the decoder, also on an error)
      // Two batches: while the consumer gets the spectra of one, a DecodeAhead thread decodes the next into the other
      // (declared before it, so that they outlive a decode in flight when the consumer throws). A run of one batch has
      // nothing to overlap; a transform() inside an active parallel region decodes on its calling thread as before (a
      // thread of its own would start a team of its own, where the region's nested ones are its threads only), and so
      // does one where no thread can be started.
      const Size n = kept.size();
      std::vector<MSSpectrum> batches[2];
      std::vector<char> excluded[2];
      const auto consume = [&](Size b, Size last)
      {
        std::vector<MSSpectrum>& batch = batches[b];
        for (Size k = 0; k < batch.size(); ++k)
        {
          if (excluded[b][k]) { continue; } // by the peak-level options
          consumer->consumeSpectrum(batch[k]);
        }
        setProgress(last);
      };
      bool ahead = n > BATCH_SIZE;
#ifdef _OPENMP
      ahead = ahead && !omp_in_parallel();
#endif
      std::unique_ptr<DecodeAhead> decoder;
      if (ahead)
      {
        try
        {
          decoder = std::make_unique<DecodeAhead>(reader, filename);
        }
        catch (const std::system_error&)
        {
          // (no thread to be had: the calling thread decodes, as below)
        }
      }
      if (!decoder)
      {
        for (Size first = 0; first < n; first += BATCH_SIZE)
        {
          const Size last = std::min(first + BATCH_SIZE, n);
          reader.decode(first, last, batches[0], excluded[0], filename);
          consume(0, last);
        }
      }
      else
      {
        decoder->start(0, BATCH_SIZE, &batches[0], &excluded[0], callerThreads());
        Size b = 0;
        for (Size first = 0; first < n; first += BATCH_SIZE)
        {
          const Size last = std::min(first + BATCH_SIZE, n);
          decoder->wait();
          if (last < n) { decoder->start(last, std::min(last + BATCH_SIZE, n), &batches[1 - b], &excluded[1 - b], callerThreads()); }
          consume(b, last);
          b = 1 - b;
        }
      }
    }
    for (MSChromatogram& c : chromatograms) { consumer->consumeChromatogram(c); }
  }

  void MzPeakFile::store(const std::string& filename, const PeakMap& exp) const
  {
    Size i = 0;
    startProgress(0, exp.size(), "Storing mzPeak file");
    storeStreaming(filename, exp, [&]() -> const MSSpectrum*
    {
      if (i == exp.size()) { return nullptr; }
      if (i % PROGRESS_STEP == 0) { setProgress(i); }
      return &exp[i++];
    });
    endProgress();
    if (!exp.getChromatograms().empty())
    {
      OPENMS_LOG_WARN << "MzPeakFile: the " << exp.getChromatograms().size() << " chromatograms of the experiment were not written to '" << filename << "' (not supported by the writer yet)" << std::endl;
    }
  }

  void MzPeakFile::storeStreaming(const std::string& filename, const ExperimentalSettings& settings,
                                 const std::function<const MSSpectrum*()>& next) const
  {
    Size with_arrays = 0, with_activation = 0;
    std::set<InstrumentSettings::ScanMode> modes;
    // Written as a sibling first and moved over the destination when finished: an existing archive survives a failed
    // write (libzip would also add to an existing archive rather than replace it). A finished archive that could not
    // be moved stays beside the destination (named in the error), it is not removed; see replaceFile().
    const std::string tmp = filename + ".tmp-" + File::getUniqueName(false);
    bool finished = false;
    try
    {
      {
        MzPeak::RunArchiveWriter writer(to_path(tmp));
        while (const MSSpectrum* spectrum = next())
        {
          if (spectrum->containsIMData())
          {
            throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename +
                                              ": a spectrum has an ion mobility per peak, which the mzPeak writer cannot store yet");
          }
          modes.insert(spectrum->getInstrumentSettings().getScanMode());
          with_arrays += !spectrum->getFloatDataArrays().empty() || !spectrum->getIntegerDataArrays().empty() || !spectrum->getStringDataArrays().empty();
          for (const Precursor& precursor : spectrum->getPrecursors())
          {
            if (!precursor.getActivationMethods().empty() || precursor.getActivationEnergy() != 0.0)
            {
              ++with_activation;
              break;
            }
          }
          writer.add(toSpectrumData(*spectrum, writer.size()));
        }
        writer.set_metadata(toRunMetadata(settings, modes));
        writer.finish();
      }
      finished = true;
      replaceFile(tmp, filename);
      forgetIndex(filename); // (a later read opens the new archive; the stamp check would tell it too)
    }
    catch (Exception::BaseException&)
    {
      if (!finished) { std::error_code ec; std::filesystem::remove(to_path(tmp), ec); }
      throw;
    }
    catch (const std::exception& e)
    {
      if (!finished) { std::error_code ec; std::filesystem::remove(to_path(tmp), ec); }
      throw Exception::UnableToCreateFile(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename + " (" + e.what() + (finished ? "; the finished archive is " + tmp : std::string()) + ")");
    }
    if (with_arrays > 0)
    {
      OPENMS_LOG_WARN << "MzPeakFile: the data arrays of " << with_arrays << " spectra are not written to '" << filename << "' (not supported by the writer yet)" << std::endl;
    }
    if (with_activation > 0)
    {
      OPENMS_LOG_WARN << "MzPeakFile: the activation methods and energies of the precursors of " << with_activation << " spectra are not written to '" << filename << "' (not supported by the writer yet)" << std::endl;
    }
  }

#endif // WITH_MZPEAK

  // -----------------------------------------------------------------------------------------------------------------
  // OnDiscMzPeakExperiment (here, as it reads with the helpers above)
  // -----------------------------------------------------------------------------------------------------------------

  /// What all copies of an OnDiscMzPeakExperiment share: the open archive and its metadata map, the selected spectra,
  /// the run-level metadata; the rest of the spectrum metadata (read ahead from openFile() on, taken by the first copy
  /// that needs it) and the chromatograms (read by the first copy that needs them), under a lock each. Everything else
  /// is immutable after openFile().
  struct OnDiscMzPeakExperiment::Shared
  {
#ifdef WITH_MZPEAK
    ReleaseDecodeBuffers release; ///< (first: destroyed last, after the archive and the readers of every copy)
#endif
    std::string filename;
    PeakFileOptions options;
    std::vector<Size> kept;     ///< the archive index of each selected spectrum
    std::vector<double> rt;     ///< of each selected spectrum, as its MSSpectrum has it
    std::vector<UInt> ms_level; ///< of each selected spectrum, as its MSSpectrum has it
    bool sorted_by_rt = true;
    std::shared_ptr<const ExperimentalSettings> settings;
#ifdef WITH_MZPEAK
    OpenArchive archive;
    std::shared_ptr<const MzPeak::Spectra::MetadataMap> map; ///< the archive's MetadataDetail::Deferred map

    std::mutex extras_mutex;
    std::atomic<bool> extras_read{false};
    std::shared_ptr<const MzPeak::SpectrumExtras> extras;
    /// the extras, read from openFile() on in a thread of their own, alongside the map (taken by spectrumExtras(); its
    /// destructor waits for the read, before the archive goes)
    std::future<std::shared_ptr<const MzPeak::SpectrumExtras>> extras_ahead;

    std::mutex chromatograms_mutex;
    bool chromatograms_read = false;
    std::vector<MSChromatogram> chromatograms;

    /// The record of spectrum @p i (archive index) in the map (an empty one for an index the map lacks, as SpectraReader)
    const MzPeak::SpectrumMetadata& metadata(Size i) const
    {
      static const MzPeak::SpectrumMetadata empty{};
      if (!map) { return empty; }
      const auto it = map->find(i);
      return it == map->end() ? empty : it->second;
    }

    /// The rest of the spectrum metadata (null for an archive without spectrum metadata), read on first use
    const MzPeak::SpectrumExtras* spectrumExtras()
    {
      if (extras_read.load(std::memory_order_acquire)) { return extras.get(); }
      std::lock_guard<std::mutex> guard(extras_mutex);
      if (!extras_read.load(std::memory_order_relaxed))
      {
        try
        {
          // (built once per archive by its Manager, shared with MzPeakFile's reads)
          extras = extras_ahead.valid() ? extras_ahead.get() : archive.index->spectrum_extras();
        }
        catch (const std::exception& e)
        {
          checkUnchanged(archive, filename); // (a file changed meanwhile is the better explanation)
          throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, std::string("error reading mzPeak spectrum metadata: ") + e.what());
        }
        checkUnchanged(archive, filename); // (it opened members by the archive's path)
        extras_read.store(true, std::memory_order_release);
      }
      return extras.get();
    }

    /// The chromatograms, read on first use
    const std::vector<MSChromatogram>& allChromatograms()
    {
      std::lock_guard<std::mutex> guard(chromatograms_mutex);
      if (!chromatograms_read)
      {
        chromatograms = readChromatograms(*archive.index, options, filename);
        checkUnchanged(archive, filename);
        chromatograms_read = true;
      }
      return chromatograms;
    }
#endif
  };

  /// What a copy of an OnDiscMzPeakExperiment owns: the reader that decodes its peaks (the library's concurrency model:
  /// one per thread), made when the copy first decodes peaks
  struct OnDiscMzPeakExperiment::Reader
  {
#ifdef WITH_MZPEAK
    std::unique_ptr<MzPeak::Spectra> spectra;
    const MzPeak::SpectrumExtras* extras = nullptr; ///< the shared extras, once read
    bool extras_read = false;

    enum class Part
    {
      ALL,      ///< getSpectrum()
      METADATA, ///< getSpectrumMetadata()
      PEAKS     ///< getSpectrumPeaks()
    };

    /// Selected spectrum @p index as @p part says
    MSSpectrum read(Shared& shared, Size index, Part part)
    {
      const PeakFileOptions& options = shared.options;
      const Size i = shared.kept[index];
      MSSpectrum s;
      try
      {
        // the spectrum's record, completed (a copy of its own: the map is shared)
        MzPeak::SpectrumMetadata md = shared.metadata(i);
        const auto take_extras = [this, &shared]() -> const MzPeak::SpectrumExtras*
        {
          if (!extras_read)
          {
            extras = shared.spectrumExtras();
            extras_read = true;
          }
          return extras;
        };
        if (part != Part::PEAKS)
        {
          if (const MzPeak::SpectrumExtras* x = take_extras()) { x->fill(md); }
        }
        const bool metadata_only = part == Part::METADATA || options.getMetadataOnly() || !options.getFillData();
        const bool no_peaks = withoutPeaks(md, options, metadata_only);
        if (!no_peaks && !spectra) // (no ion mobility range: openFile() refuses one)
        {
          // peaks only: the metadata comes from the shared map (Spectra is not movable); kept only once the archive file
          // is known to be the one opened (it opened its members by the archive's path)
          std::unique_ptr<MzPeak::Spectra> made(new MzPeak::Spectra(shared.archive.index->spectra(MzPeak::MetadataDetail::Deferred, MzPeak::SpectraParts::NoMetadataHandles)));
          checkUnchanged(shared.archive, shared.filename);
          spectra = std::move(made);
        }
        // (excludes no spectrum without an ion mobility range; the record of getSpectrumPeaks() is not completed: the
        // extras only name the unit of a per-peak ion mobility array that neither its type nor the scan's type names)
        decodeSpectrum(md, spectra.get(), i, no_peaks, options, s,
                       part == Part::PEAKS ? std::function<const MzPeak::SpectrumExtras*()>(take_extras) : nullptr);
      }
      catch (Exception::BaseException&)
      {
        throw;
      }
      catch (const std::exception& e)
      {
        checkUnchanged(shared.archive, shared.filename); // (a file changed meanwhile is the better explanation)
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, shared.filename, std::string("error reading mzPeak spectrum: ") + e.what());
      }
      return s;
    }
#endif
  };

  OnDiscMzPeakExperiment::OnDiscMzPeakExperiment() = default;

  OnDiscMzPeakExperiment::OnDiscMzPeakExperiment(const OnDiscMzPeakExperiment& source) :
    IMSExperimentRandomAccess(source),
    shared_(source.shared_)
  {
  }

  OnDiscMzPeakExperiment::OnDiscMzPeakExperiment(OnDiscMzPeakExperiment&& source) noexcept = default;

  OnDiscMzPeakExperiment& OnDiscMzPeakExperiment::operator=(const OnDiscMzPeakExperiment& source)
  {
    if (this != &source)
    {
      OnDiscMzPeakExperiment copy(source);
      *this = std::move(copy);
    }
    return *this;
  }

  OnDiscMzPeakExperiment& OnDiscMzPeakExperiment::operator=(OnDiscMzPeakExperiment&& source) noexcept
  {
    if (this != &source)
    {
      reader_.reset(); // (before the archive it reads, which this copy may hold last)
      shared_ = std::move(source.shared_);
      reader_ = std::move(source.reader_);
    }
    return *this;
  }

  OnDiscMzPeakExperiment::~OnDiscMzPeakExperiment()
  {
    reader_.reset(); // (before the archive it reads)
  }

  void OnDiscMzPeakExperiment::openFile(const std::string& filename, const PeakFileOptions& options)
  {
#ifndef WITH_MZPEAK
    (void)filename;
    (void)options;
    throw Exception::NotImplemented(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION);
#else
    if (options.hasIMRange())
    {
      throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                       "OnDiscMzPeakExperiment: an ion mobility range is not supported (it can exclude a spectrum as a whole, which only "
                                       "its decoded peaks tell)");
    }
    auto shared = std::make_shared<Shared>();
    shared->filename = filename;
    shared->options = options;
    shared->archive = openIndex(filename);
    const MzPeak::Index& index = *shared->archive.index;
    // the rest of the spectrum metadata, read while the map is (the Manager builds each under a lock of its own): the
    // first spectrum then waits for neither (where no thread can be had, it is read on first use, as before)
    shared->extras_ahead = asyncOrDeferred([archive = shared->archive.index] { return archive->spectrum_extras(); });
    // The run's settings are made on a thread of their own while the map is read, as transform() makes them (the first
    // ones of a process load the PSI-MS CV: 0.05 s, which the open waited for before it read the map). An error of
    // theirs comes first, as when they were made before the map.
    std::future<std::shared_ptr<const ExperimentalSettings>> settings_ahead = asyncOrDeferred([&index, &filename]
    {
      auto s = std::make_shared<ExperimentalSettings>();
      toSettings(index, filename, *s);
      return std::shared_ptr<const ExperimentalSettings>(std::move(s));
    });
    Size n = 0;
    try
    {
      // the metadata map, as SpectraReader reads it (shared with every read of the archive); the reader that gives it
      // opens the peak members only, and is closed again
      MzPeak::Spectra spectra = index.spectra(MzPeak::MetadataDetail::Deferred, MzPeak::SpectraParts::NoMetadataHandles);
      n = spectra.size();
      shared->map = spectra.metadata_map();
    }
    catch (const std::exception& e)
    {
      settings_ahead.get();
      checkUnchanged(shared->archive, filename);
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, std::string("cannot read mzPeak spectrum metadata: ") + e.what());
    }
    shared->settings = settings_ahead.get();
    // the spectra the scan-level options keep, from the metadata map alone (without one, all of them), as SpectraReader
    std::vector<Size>& kept = shared->kept;
    if (!options.hasMSLevels() && !options.hasRTRange() && !options.hasPrecursorMZRange())
    {
      kept.resize(n);
      std::iota(kept.begin(), kept.end(), Size(0));
    }
    else
    {
      for (Size i = 0; i < n; ++i)
      {
        if (keepByMetadata(shared->metadata(i), options)) { kept.push_back(i); }
      }
    }
    shared->rt.resize(kept.size());
    shared->ms_level.resize(kept.size());
    const MSSpectrum unset; // (the values of a spectrum without an RT or an MS level)
    for (Size k = 0; k < kept.size(); ++k)
    {
      // (the values toSpectrum() sets)
      const MzPeak::SpectrumMetadata& md = shared->metadata(kept[k]);
      shared->rt[k] = md.retention_time ? *md.retention_time : unset.getRT();
      shared->ms_level[k] = md.ms_level ? static_cast<UInt>(*md.ms_level) : unset.getMSLevel();
      // (a NaN retention time has no place in the order: findFirstRT() then searches linearly, which skips it)
      if (std::isnan(shared->rt[k]) || (k > 0 && shared->rt[k] < shared->rt[k - 1])) { shared->sorted_by_rt = false; }
    }
    checkUnchanged(shared->archive, filename); // (the map was read from members opened by the archive's path)
    reader_.reset();
    shared_ = std::move(shared);
#endif
  }

  bool OnDiscMzPeakExperiment::isOpen() const
  {
    return shared_ != nullptr;
  }

  const std::string& OnDiscMzPeakExperiment::getFilename() const
  {
    static const std::string none;
    return shared_ ? shared_->filename : none;
  }

  const PeakFileOptions& OnDiscMzPeakExperiment::getOptions() const
  {
    static const PeakFileOptions none;
    return shared_ ? shared_->options : none;
  }

  Size OnDiscMzPeakExperiment::getNrSpectra() const
  {
    return shared_ ? shared_->kept.size() : 0;
  }

  Size OnDiscMzPeakExperiment::getNrChromatograms() const
  {
#ifdef WITH_MZPEAK
    if (shared_) { return shared_->allChromatograms().size(); }
#endif
    return 0;
  }

  void OnDiscMzPeakExperiment::checkIndex_(Size index) const
  {
    if (index >= getNrSpectra())
    {
      throw Exception::IndexOverflow(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, static_cast<SignedSize>(index), getNrSpectra());
    }
  }

  MSSpectrum OnDiscMzPeakExperiment::getSpectrum(Size index)
  {
    checkIndex_(index);
#ifdef WITH_MZPEAK
    if (!reader_) { reader_ = std::make_unique<Reader>(); }
    return reader_->read(*shared_, index, Reader::Part::ALL);
#else
    return MSSpectrum();
#endif
  }

  MSSpectrum OnDiscMzPeakExperiment::getSpectrumMetadata(Size index)
  {
    checkIndex_(index);
#ifdef WITH_MZPEAK
    if (!reader_) { reader_ = std::make_unique<Reader>(); }
    return reader_->read(*shared_, index, Reader::Part::METADATA);
#else
    return MSSpectrum();
#endif
  }

  MSSpectrum OnDiscMzPeakExperiment::getSpectrumPeaks(Size index)
  {
    checkIndex_(index);
#ifdef WITH_MZPEAK
    if (!reader_) { reader_ = std::make_unique<Reader>(); }
    return reader_->read(*shared_, index, Reader::Part::PEAKS);
#else
    return MSSpectrum();
#endif
  }

  double OnDiscMzPeakExperiment::getSpectrumRT(Size index) const
  {
    checkIndex_(index);
    return shared_->rt[index];
  }

  UInt OnDiscMzPeakExperiment::getSpectrumMSLevel(Size index) const
  {
    checkIndex_(index);
    return shared_->ms_level[index];
  }

  const std::string& OnDiscMzPeakExperiment::getSpectrumNativeID(Size index) const
  {
    checkIndex_(index);
#ifdef WITH_MZPEAK
    return shared_->metadata(shared_->kept[index]).id;
#else
    static const std::string none;
    return none;
#endif
  }

  Size OnDiscMzPeakExperiment::getSpectrumArchiveIndex(Size index) const
  {
    checkIndex_(index);
    return shared_->kept[index];
  }

  bool OnDiscMzPeakExperiment::isSortedByRT() const
  {
    return shared_ ? shared_->sorted_by_rt : true;
  }

  MSChromatogram OnDiscMzPeakExperiment::getChromatogram(Size index)
  {
    if (index >= getNrChromatograms())
    {
      throw Exception::IndexOverflow(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, static_cast<SignedSize>(index), getNrChromatograms());
    }
#ifdef WITH_MZPEAK
    return shared_->allChromatograms()[index];
#else
    return MSChromatogram();
#endif
  }

  std::shared_ptr<const ExperimentalSettings> OnDiscMzPeakExperiment::getExperimentalSettings() const
  {
    if (!shared_) { return std::make_shared<const ExperimentalSettings>(); }
    return shared_->settings;
  }

  std::unique_ptr<IMSExperimentRandomAccess> OnDiscMzPeakExperiment::clone() const
  {
    return std::make_unique<OnDiscMzPeakExperiment>(*this);
  }

} // namespace OpenMS
