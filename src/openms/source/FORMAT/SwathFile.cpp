// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Hannes Roest $
// $Authors: Hannes Roest $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/CheckedCast.h>
#include <OpenMS/FORMAT/SwathFile.h>

#include <OpenMS/ANALYSIS/OPENSWATH/DATAACCESS/SpectrumAccessSqMass.h>
#include <OpenMS/OPENSWATHALGO/DATAACCESS/DataStructures.h>
#include <OpenMS/FORMAT/DATAACCESS/MSDataChainingConsumer.h>
#include <OpenMS/FORMAT/DATAACCESS/MSDataStoringConsumer.h>
#include <OpenMS/FORMAT/DATAACCESS/SwathFileConsumer.h>
#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/IONMOBILITY/IMDataConverter.h>
//TODO remove MzML after we get transform support for our handlers
#include <OpenMS/FORMAT/MzMLFile.h>
#include <OpenMS/FORMAT/MzXMLFile.h>
#include <OpenMS/FORMAT/HANDLERS/MzMLSqliteHandler.h>
#include <OpenMS/FORMAT/HANDLERS/MzMLSqliteSwathHandler.h>
#include <OpenMS/KERNEL/StandardTypes.h>
#include <OpenMS/METADATA/ExperimentalSettings.h>
#include <OpenMS/SYSTEM/File.h>
#include <OpenMS/SYSTEM/SystemSettings.h>

#ifdef WITH_OPENTIMS
#include <OpenMS/FORMAT/BrukerTimsFile.h>
#endif

#include <OpenMS/ANALYSIS/OPENSWATH/DATAACCESS/SimpleOpenMSSpectraAccessFactory.h>
#include <OpenMS/ANALYSIS/OPENSWATH/DATAACCESS/SpectrumAccessOnDisc.h>
#ifdef WITH_THERMO_RAW
#include <OpenMS/FORMAT/OnDiscThermoRawExperiment.h>
#endif
#include <OpenMS/IONMOBILITY/FAIMSHelper.h>
#include <OpenMS/IONMOBILITY/IMTypes.h>
#include <OpenMS/KERNEL/IMSExperimentRandomAccess.h>
#include <OpenMS/KERNEL/OnDiscMSExperiment.h>
#include <algorithm>
#include <map>
#include <numeric>
#include <set>
#include <cmath>

#include <memory> // for make_shared
#include <utility>

namespace OpenMS
{

  using Interfaces::IMSDataConsumer;

  namespace
  {
    /// The SWATH consumer for @p readoptions ("normal", "cache" or "split"), with @p settings set.
    std::shared_ptr<FullSwathFileConsumer> makeSwathConsumer_(const std::string& readoptions,
                                                              const std::vector<OpenSwath::SwathMap>& known_window_boundaries,
                                                              const std::string& tmp,
                                                              const std::string& tmp_fname,
                                                              int nr_ms1_spectra,
                                                              const std::vector<int>& swath_counter,
                                                              const ExperimentalSettings& settings)
    {
      std::shared_ptr<FullSwathFileConsumer> consumer;
      if (readoptions == "normal")
      {
        consumer = std::make_shared<RegularSwathFileConsumer>(known_window_boundaries);
      }
      else if (readoptions == "cache")
      {
        consumer = std::make_shared<CachedSwathFileConsumer>(known_window_boundaries, tmp, tmp_fname, nr_ms1_spectra, swath_counter);
      }
      else if (readoptions == "split")
      {
        // WARNING: swath_maps will be empty when querying retrieveSwathMaps()
        consumer = std::make_shared<MzMLSwathFileConsumer>(known_window_boundaries, tmp, tmp_fname, nr_ms1_spectra, swath_counter);
      }
      else
      {
        throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
          "Unknown or unsupported option " + readoptions);
      }
      consumer->setExperimentalSettings(settings);
      return consumer;
    }

    /**
      @brief Passes only the spectra and chromatograms on.

      The receiving consumers were already given the metadata (and, where needed, extra meta
      values) by the caller; this keeps a reader from replacing it (cf. MzMLFile::transform()
      with skip_first_pass).
    */
    class DataOnlyConsumer : public IMSDataConsumer
    {
    public:
      explicit DataOnlyConsumer(IMSDataConsumer& next) : next_(next) {}
      void consumeSpectrum(SpectrumType& s) override { next_.consumeSpectrum(s); }
      void consumeChromatogram(ChromatogramType& c) override { next_.consumeChromatogram(c); }
      void setExpectedSize(Size, Size) override {}
      void setExperimentalSettings(const ExperimentalSettings&) override {}

    private:
      IMSDataConsumer& next_;
    };
  }

  /// Loads a Swath run from a list of split mzML files
  std::vector<OpenSwath::SwathMap> SwathFile::loadSplit(StringList file_list,
        const std::string& tmp,
    std::shared_ptr<ExperimentalSettings>& exp_meta,
    const std::string& readoptions)
  {
    int progress = 0;
    startProgress(0, file_list.size(), "Loading data");

    std::vector<OpenSwath::SwathMap> swath_maps(file_list.size());
#ifdef _OPENMP
#pragma omp parallel for
#endif
    for (SignedSize i = 0; i < checkedCast<SignedSize>(file_list.size()); ++i)
    {

#ifdef _OPENMP
#pragma omp critical (OPENMS_SwathFile_loadSplit)
#endif
      {
        std::cout << "Loading file " << i << " with name " << file_list[i] << " using readoptions " << readoptions << '\n';
      }

      std::string tmp_fname = "openswath_tmpfile_" + StringUtils::toStr(i) + ".mzML";

      std::shared_ptr<PeakMap > exp(new PeakMap);
      OpenSwath::SpectrumAccessPtr spectra_ptr;

      // Populate meta-data
      if (i == 0)
      {
        exp_meta = populateMetaData_(file_list[i]);
      }

      if (readoptions == "normal")
      {
        FileHandler().loadExperiment(file_list[i], *exp.get(), {FileTypes::MZML});
        spectra_ptr = SimpleOpenMSSpectraFactory::getSpectrumAccessOpenMSPtr(exp);
      }
      else if (readoptions == "cache")
      {
        // Cache and load the exp (metadata only) file again
        spectra_ptr = doCacheFile_(file_list[i], tmp, tmp_fname, exp);
      }
      else
      {
        throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
          "Unknown option " + readoptions);
      }

      OpenSwath::SwathMap swath_map;

      bool ms1 = false;
      double upper = -1, lower = -1, center = -1;
      if (exp->empty())
      {
        std::cerr << "WARNING: File " << file_list[i] << "\n does not have any scans - I will skip it" << std::endl;
        continue;
      }
      if (exp->getSpectra()[0].getPrecursors().empty())
      {
        std::cout << "NOTE: File " << file_list[i] << "\n does not have any precursors - I will assume it is the MS1 scan.\n";
        ms1 = true;
      }
      else
      {
        // Checks that this is really a SWATH map and extracts upper/lower window
        OpenSwathHelper::checkSwathMap(*exp.get(), lower, upper, center);
      }

      swath_map.sptr = spectra_ptr;
      swath_map.lower = lower;
      swath_map.upper = upper;
      swath_map.center = center;
      swath_map.ms1 = ms1;
#ifdef _OPENMP
#pragma omp critical (OPENMS_SwathFile_loadSplit)
#endif
      {
        OPENMS_LOG_DEBUG << "Adding Swath file " << file_list[i] << " with " << swath_map.lower << " to " << swath_map.upper << '\n';
        swath_maps[i] = swath_map;
        setProgress(progress++);
      }
    }
    endProgress();
    return swath_maps;
  }

  /// Loads a Swath run from a single mzML file
  std::vector<OpenSwath::SwathMap> SwathFile::loadMzML(const std::string& file,
                                                       const std::string& tmp,
                                                       std::shared_ptr<ExperimentalSettings>& exp_meta,
                                                       const std::string& readoptions,
                                                       Interfaces::IMSDataConsumer* plugin_consumer)
  {
    std::cout << "Loading mzML file " << file << " using readoptions " << readoptions << '\n';
    std::string tmp_fname = StringUtils::hasSuffix(tmp, '/') ? File::getUniqueName() : ""; // use tmp-filename if just a directory was given

    startProgress(0, 1, "Loading metadata file " + file);
    std::shared_ptr<PeakMap> exp_stripped = populateMetaData_(file);
    exp_meta = exp_stripped;

    // First pass through the file -> get the meta data
    std::cout << "Will analyze the metadata first to determine the number of SWATH windows and the window sizes.\n";
    std::vector<int> swath_counter;
    int nr_ms1_spectra;
    std::vector<OpenSwath::SwathMap> known_window_boundaries;

    countScansInSwath_(exp_stripped->getSpectra(), swath_counter, nr_ms1_spectra, known_window_boundaries);
    std::cout << "Determined there to be " << swath_counter.size()
              << " SWATH windows and in total " << nr_ms1_spectra << " MS1 spectra\n";
    endProgress();

    std::shared_ptr<FullSwathFileConsumer> dataConsumer;
    startProgress(0, 1, "Loading data file " + file);
    dataConsumer = makeSwathConsumer_(readoptions, known_window_boundaries, tmp, tmp_fname, nr_ms1_spectra, swath_counter, *exp_meta);

    std::vector<Interfaces::IMSDataConsumer *> consumer_list;
    // only use plugin if non-empty
    if (plugin_consumer)
    {
      exp_meta->setMetaValue("nr_ms1_spectra", nr_ms1_spectra); // required for SwathQC::getExpSettingsFunc()
      plugin_consumer->setExperimentalSettings(*exp_meta.get()); // set the meta data
      exp_meta->removeMetaValue("nr_ms1_spectra"); // served its need. remove
      // plugin_consumer->setExpectedSize(nr_ms1_spectra + accumulate(swath_counter)); // not needed currently
      consumer_list.push_back(plugin_consumer);
    }
    consumer_list.push_back(dataConsumer.get());
    MSDataChainingConsumer chaining_consumer(consumer_list);
    MzMLFile().transform(file, &chaining_consumer, false, true); // we do not need to reload metadata, it has already been loaded

    OPENMS_LOG_DEBUG << "Finished parsing Swath file \n";
    std::vector<OpenSwath::SwathMap> swath_maps;
    dataConsumer->retrieveSwathMaps(swath_maps);
    endProgress();
    return swath_maps;
  }

#ifdef WITH_THERMO_RAW
  std::vector<OpenSwath::SwathMap> SwathFile::loadThermoRaw(const std::string& file,
                                                            const std::string& tmp,
                                                            std::shared_ptr<ExperimentalSettings>& exp_meta,
                                                            const std::string& readoptions,
                                                            Interfaces::IMSDataConsumer* plugin_consumer)
  {
    OPENMS_LOG_INFO << "Loading Thermo RAW file " << file << " using readoptions " << readoptions << '\n';
    if (readoptions == "onDisc")
    {
      return loadOnDisc(file, exp_meta, plugin_consumer);
    }
    std::string tmp_fname = StringUtils::hasSuffix(tmp, '/') ? File::getUniqueName() : "";

    // Read through FileHandler like the other tools (centroided spectra, source file as for a load)
    FileHandler fh;
    fh.getOptions().setSkipChromatograms(true); // the SWATH consumers do not take chromatograms

    // First pass: the spectra without peaks, for the SWATH windows and as run metadata
    startProgress(0, 1, "Loading metadata of " + file);
    auto exp_stripped = std::make_shared<PeakMap>();
    {
      FileHandler meta_fh = fh;
      meta_fh.getOptions().setMetadataOnly(true);
      meta_fh.loadExperiment(file, *exp_stripped, {FileTypes::RAW});
    }
    exp_meta = exp_stripped;

    std::vector<int> swath_counter;
    int nr_ms1_spectra;
    std::vector<OpenSwath::SwathMap> known_window_boundaries;
    countScansInSwath_(exp_stripped->getSpectra(), swath_counter, nr_ms1_spectra, known_window_boundaries);
    OPENMS_LOG_INFO << "Determined there to be " << swath_counter.size()
                    << " SWATH windows and in total " << nr_ms1_spectra << " MS1 spectra\n";
    endProgress();

    startProgress(0, 1, "Loading data file " + file);
    std::shared_ptr<FullSwathFileConsumer> dataConsumer =
      makeSwathConsumer_(readoptions, known_window_boundaries, tmp, tmp_fname, nr_ms1_spectra, swath_counter, *exp_meta);

    std::vector<Interfaces::IMSDataConsumer*> consumer_list;
    if (plugin_consumer)
    {
      exp_meta->setMetaValue("nr_ms1_spectra", nr_ms1_spectra); // required for SwathQC::getExpSettingsFunc()
      plugin_consumer->setExperimentalSettings(*exp_meta);
      exp_meta->removeMetaValue("nr_ms1_spectra");
      consumer_list.push_back(plugin_consumer);
    }
    consumer_list.push_back(dataConsumer.get());
    MSDataChainingConsumer chaining_consumer(consumer_list);
    DataOnlyConsumer data_only(chaining_consumer);
    fh.transformExperiment(file, &data_only, {FileTypes::RAW});

    std::vector<OpenSwath::SwathMap> swath_maps;
    dataConsumer->retrieveSwathMaps(swath_maps);
    endProgress();
    return swath_maps;
  }

#endif

#ifdef WITH_SCIEX_WIFF
  std::vector<OpenSwath::SwathMap> SwathFile::loadSciexWiff(const std::string& file,
                                                            const std::string& tmp,
                                                            std::shared_ptr<ExperimentalSettings>& exp_meta,
                                                            const std::string& readoptions,
                                                            Interfaces::IMSDataConsumer* plugin_consumer)
  {
    OPENMS_LOG_INFO << "Loading SCIEX WIFF file " << file << " using readoptions " << readoptions << '\n';
    if (readoptions == "onDisc")
    {
      throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
        "readOptions 'onDisc' is not supported for SCIEX .wiff input; use 'normal' or 'cache'.");
    }
    std::string tmp_fname = StringUtils::hasSuffix(tmp, '/') ? File::getUniqueName() : "";

    // First pass: the spectra without peaks, for the SWATH windows (MS level, precursor and isolation window of each
    // spectrum), the number of MS1 spectra and as run metadata. With metadata-only, FileHandler has SciexWiffFile skip
    // the .wiff.scan blocks (no peaks are decoded or centroided), so the peaks are only decoded once, in the second pass.
    startProgress(0, 1, "Loading metadata of " + file);
    auto exp_stripped = std::make_shared<PeakMap>();
    {
      FileHandler meta_fh;
      meta_fh.getOptions().setMetadataOnly(true);
      MSDataStoringConsumer store;
      meta_fh.transformExperiment(file, &store, {FileTypes::WIFF});
      *exp_stripped = store.getData();
    }
    exp_meta = exp_stripped;

    std::vector<int> swath_counter;
    int nr_ms1_spectra;
    std::vector<OpenSwath::SwathMap> known_window_boundaries;
    countScansInSwath_(exp_stripped->getSpectra(), swath_counter, nr_ms1_spectra, known_window_boundaries);
    OPENMS_LOG_INFO << "Determined there to be " << swath_counter.size()
                    << " SWATH windows and in total " << nr_ms1_spectra << " MS1 spectra\n";
    // FullSwathFileConsumer assigns an MS2 spectrum to the first window with its center (and ion mobility limits),
    // while countScansInSwath_() tells windows apart by their bounds: of two windows of the SWATH method with the
    // same center but different bounds (e.g. 400-450 and 420-430), the second would get no spectra and its spectra
    // would go to the map of the first. The windows of a .wiff come from the static SWATHMethod table (center =
    // midpoint of the bounds, no jitter between cycles), so such a pair is a nested window layout this loader
    // cannot represent: refuse it instead of returning wrong maps.
    for (Size i = 0; i < known_window_boundaries.size(); ++i)
    {
      for (Size j = i + 1; j < known_window_boundaries.size(); ++j)
      {
        const OpenSwath::SwathMap& a = known_window_boundaries[i];
        const OpenSwath::SwathMap& b = known_window_boundaries[j];
        // the tolerances of FullSwathFileConsumer::consumeSpectrum()
        if (std::fabs(a.center - b.center) < 1e-6 && std::fabs(a.imLower - b.imLower) < 1e-6 && std::fabs(a.imUpper - b.imUpper) < 1e-6)
        {
          throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, file,
            "the SWATH windows " + StringUtils::toStr(a.lower) + "-" + StringUtils::toStr(a.upper) + " and " +
            StringUtils::toStr(b.lower) + "-" + StringUtils::toStr(b.upper) + " m/z share the center " + StringUtils::toStr(a.center) + " m/z; the spectra of a SWATH run are assigned to their maps by "
            "window center, so these windows cannot be told apart");
        }
      }
    }
    endProgress();

    startProgress(0, 1, "Loading data file " + file);
    std::shared_ptr<FullSwathFileConsumer> dataConsumer =
      makeSwathConsumer_(readoptions, known_window_boundaries, tmp, tmp_fname, nr_ms1_spectra, swath_counter, *exp_meta);

    std::vector<Interfaces::IMSDataConsumer*> consumer_list;
    if (plugin_consumer)
    {
      exp_meta->setMetaValue("nr_ms1_spectra", nr_ms1_spectra); // required for SwathQC::getExpSettingsFunc()
      plugin_consumer->setExperimentalSettings(*exp_meta);
      exp_meta->removeMetaValue("nr_ms1_spectra");
      consumer_list.push_back(plugin_consumer);
    }
    consumer_list.push_back(dataConsumer.get());
    MSDataChainingConsumer chaining_consumer(consumer_list);
    DataOnlyConsumer data_only(chaining_consumer);
    FileHandler().transformExperiment(file, &data_only, {FileTypes::WIFF});

    std::vector<OpenSwath::SwathMap> swath_maps;
    dataConsumer->retrieveSwathMaps(swath_maps);
    endProgress();
    return swath_maps;
  }
#endif

  namespace
  {
    // Run metadata of an open random-access experiment; it must have been opened with metadata
    std::shared_ptr<ExperimentalSettings> copyOnDiscSettings(const std::shared_ptr<IMSExperimentRandomAccess>& experiment)
    {
      if (!experiment)
      {
        throw Exception::NullPointer(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION);
      }
      const std::shared_ptr<const ExperimentalSettings> settings = experiment->getExperimentalSettings();
      if (!settings)
      {
        throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
          "The random-access experiment has no meta data (e.g. OnDiscMSExperiment opened with skipMetaData); "
          "readOptions 'onDisc' needs the spectrum meta data to determine the SWATH windows.");
      }
      return std::make_shared<ExperimentalSettings>(*settings);
    }

    // Spectra without peaks, in index order, as an experiment (for FAIMSHelper and countScansInSwath_())
    PeakMap readOnDiscMetadata(IMSExperimentRandomAccess& experiment)
    {
      PeakMap metadata;
      metadata.reserve(experiment.getNrSpectra());
      for (Size i = 0; i < experiment.getNrSpectra(); ++i)
      {
        metadata.addSpectrum(experiment.getSpectrumMetadata(i));
      }
      return metadata;
    }

    /*
      Spectrum indices per FAIMS compensation voltage, with the assignment of
      IMDataConverter::splitByFAIMSCV(): a spectrum goes to the CV in its drift time if the drift time
      unit is FAIMS_COMPENSATION_VOLTAGE, an MS2+ spectrum without a CV to the most recent CV before
      it, and other spectra are skipped. Without any CV, all spectra form one group with CV NaN.
    */
    std::vector<std::pair<double, std::vector<Size>>> partitionByFAIMSCV(const PeakMap& metadata)
    {
      std::vector<std::pair<double, std::vector<Size>>> result;
      const std::set<double> cvs = FAIMSHelper::getCompensationVoltages(metadata);
      if (cvs.empty())
      {
        std::vector<Size> all(metadata.size());
        std::iota(all.begin(), all.end(), Size(0));
        result.emplace_back(std::numeric_limits<double>::quiet_NaN(), std::move(all));
        return result;
      }
      std::map<double, std::vector<Size>> groups;
      for (double cv : cvs) { groups[cv]; }
      double last_cv = std::numeric_limits<double>::quiet_NaN();
      Size skipped = 0;
      for (Size i = 0; i < metadata.size(); ++i)
      {
        const MSSpectrum& s = metadata[i];
        double cv = std::numeric_limits<double>::quiet_NaN();
        if (s.getDriftTimeUnit() == DriftTimeUnit::FAIMS_COMPENSATION_VOLTAGE)
        {
          cv = last_cv = s.getDriftTime();
        }
        else if (s.getMSLevel() > 1)
        {
          cv = last_cv;
        }
        auto it = std::isnan(cv) ? groups.end() : groups.find(cv);
        if (it == groups.end())
        {
          ++skipped;
          continue;
        }
        it->second.push_back(i);
      }
      if (skipped > 0)
      {
        OPENMS_LOG_WARN << "Skipped " << skipped << " spectra without a FAIMS compensation voltage.\n";
      }
      for (auto& [cv, indices] : groups)
      {
        result.emplace_back(cv, std::move(indices));
      }
      return result;
    }
  }

  std::vector<OpenSwath::SwathMap> SwathFile::buildOnDiscMaps_(const std::shared_ptr<IMSExperimentRandomAccess>& experiment,
                                                               const PeakMap& metadata,
                                                               const std::vector<Size>& indices)
  {
    // Window assignment as with the streaming consumers: the windows are determined from the spectrum
    // metadata (countScansInSwath_()), then each MS2 spectrum goes to the first window with the same
    // center and ion mobility limits (cf. FullSwathFileConsumer::consumeSpectrum()).
    std::vector<MSSpectrum> subset;
    subset.reserve(indices.size());
    for (Size i : indices)
    {
      subset.push_back(metadata[i]);
    }
    std::vector<int> swath_counter;
    int nr_ms1_spectra;
    std::vector<OpenSwath::SwathMap> boundaries;
    countScansInSwath_(subset, swath_counter, nr_ms1_spectra, boundaries);
    OPENMS_LOG_INFO << "Determined there to be " << swath_counter.size()
                    << " SWATH windows and in total " << nr_ms1_spectra << " MS1 spectra\n";

    std::vector<Size> ms1_indices;
    std::vector<std::vector<Size>> window_indices(boundaries.size());
    for (Size k = 0; k < subset.size(); ++k)
    {
      const MSSpectrum& s = subset[k];
      if (s.getMSLevel() == 1)
      {
        ms1_indices.push_back(indices[k]);
        continue;
      }
      const Precursor& prec = s.getPrecursors()[0]; // countScansInSwath_() checked that there is one
      double im_lower = -1, im_upper = -1;
      if (s.metaValueExists("ion mobility lower limit"))
      {
        im_lower = (double)s.getMetaValue("ion mobility lower limit");
        im_upper = (double)s.getMetaValue("ion mobility upper limit");
      }
      for (Size w = 0; w < boundaries.size(); ++w)
      {
        if (std::fabs(prec.getMZ() - boundaries[w].center) < 1e-6 &&
            std::fabs(im_lower - boundaries[w].imLower) < 1e-6 &&
            std::fabs(im_upper - boundaries[w].imUpper) < 1e-6)
        {
          window_indices[w].push_back(indices[k]);
          break;
        }
      }
    }

    // OpenSwathWorkflow hands each map to one thread without lightClone(), so every map reads
    // through its own handle (all handles share the index).
    std::vector<OpenSwath::SwathMap> swath_maps;
    if (!ms1_indices.empty())
    {
      OpenSwath::SwathMap map;
      map.sptr = std::make_shared<SpectrumAccessOnDisc>(experiment->clone(), std::move(ms1_indices));
      map.lower = map.upper = map.center = map.imLower = map.imUpper = -1;
      map.ms1 = true;
      swath_maps.push_back(map);
    }
    for (Size w = 0; w < boundaries.size(); ++w)
    {
      OpenSwath::SwathMap map = boundaries[w];
      map.sptr = std::make_shared<SpectrumAccessOnDisc>(experiment->clone(), std::move(window_indices[w]));
      map.ms1 = false;
      swath_maps.push_back(map);
    }
    return swath_maps;
  }

  void SwathFile::passOnDiscToPlugin_(IMSExperimentRandomAccess& experiment,
                                      const PeakMap& metadata,
                                      ExperimentalSettings& exp_meta,
                                      Interfaces::IMSDataConsumer* plugin_consumer)
  {
    if (plugin_consumer == nullptr)
    {
      return;
    }
    // The maps read the spectra from the file again, so a change made by the plugin would be lost.
    // Hand it a copy and reject changes instead of silently discarding them.
    const int nr_ms1_spectra = static_cast<int>(std::count_if(metadata.begin(), metadata.end(),
      [](const MSSpectrum& s) { return s.getMSLevel() == 1; }));
    startProgress(0, experiment.getNrSpectra(), "Passing the spectra to the plugin consumer");
    exp_meta.setMetaValue("nr_ms1_spectra", nr_ms1_spectra); // required for SwathQC::getExpSettingsFunc()
    plugin_consumer->setExperimentalSettings(exp_meta);
    exp_meta.removeMetaValue("nr_ms1_spectra");
    for (Size i = 0; i < experiment.getNrSpectra(); ++i)
    {
      const MSSpectrum original = experiment.getSpectrum(i);
      MSSpectrum s = original;
      plugin_consumer->consumeSpectrum(s);
      if (!(s == original))
      {
        endProgress();
        throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
          "readOptions 'onDisc' reads the spectra from the file and cannot keep changes made by a plugin consumer "
          "(spectrum " + StringUtils::toStr(i) + " was modified). Use readOptions 'normal' or 'cache' for "
          "transforming consumers.");
      }
      setProgress(i);
    }
    endProgress();
  }

  std::shared_ptr<IMSExperimentRandomAccess> SwathFile::openOnDisc_(const std::string& file)
  {
    const FileTypes::Type type = FileHandler::getType(file);
    std::shared_ptr<IMSExperimentRandomAccess> experiment;
    startProgress(0, 1, "Indexing " + file);
    if (type == FileTypes::MZML)
    {
      auto mzml = std::make_shared<OnDiscMSExperiment>();
      if (!mzml->openFile(file))
      {
        endProgress();
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, file,
          "readOptions 'onDisc' needs an indexed mzML file (e.g. written by FileConverter); use 'normal' or 'cache' otherwise.");
      }
      experiment = mzml;
    }
#ifdef WITH_THERMO_RAW
    else if (type == FileTypes::RAW)
    {
      // Same reader options as FileHandler uses for the other read options (centroided, no chromatograms)
      ThermoRawFile::Options options;
      options.centroid = true;
      options.checksum = false;
      options.skip_chromatograms = true;
      auto raw = std::make_shared<OnDiscThermoRawExperiment>();
      raw->openFile(file, options);
      experiment = raw;
    }
#endif
    // Bruker .d (TDF) is not supported yet; it needs an IMSExperimentRandomAccess backend.
    else
    {
      endProgress();
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
        "readOptions 'onDisc' supports indexed mzML"
#ifdef WITH_THERMO_RAW
        " and Thermo .raw"
#endif
        " input, not this file type.", file);
    }
    endProgress();
    return experiment;
  }

  std::vector<OpenSwath::SwathMap> SwathFile::loadOnDisc(const std::string& file,
                                                         std::shared_ptr<ExperimentalSettings>& exp_meta,
                                                         Interfaces::IMSDataConsumer* plugin_consumer)
  {
    OPENMS_LOG_INFO << "Loading " << file << " using readoptions onDisc\n";
    return loadOnDisc(openOnDisc_(file), exp_meta, plugin_consumer);
  }

  std::vector<FAIMSSwathMapGroup> SwathFile::loadOnDiscByFAIMSCV(const std::string& file,
                                                                 std::shared_ptr<ExperimentalSettings>& exp_meta,
                                                                 Interfaces::IMSDataConsumer* plugin_consumer)
  {
    OPENMS_LOG_INFO << "Loading " << file << " by FAIMS CV using readoptions onDisc\n";
    return loadOnDiscByFAIMSCV(openOnDisc_(file), exp_meta, plugin_consumer);
  }

  std::vector<OpenSwath::SwathMap> SwathFile::loadOnDisc(const std::shared_ptr<IMSExperimentRandomAccess>& experiment,
                                                         std::shared_ptr<ExperimentalSettings>& exp_meta,
                                                         Interfaces::IMSDataConsumer* plugin_consumer)
  {
    exp_meta = copyOnDiscSettings(experiment);
    const PeakMap metadata = readOnDiscMetadata(*experiment);

    // The flat SwathMap list carries no compensation voltage: windows of different CVs with the same
    // isolation window would be merged, so multi-CV input needs loadOnDiscByFAIMSCV().
    const std::set<double> cvs = FAIMSHelper::getCompensationVoltages(metadata);
    if (cvs.size() > 1)
    {
      throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
        "The input contains " + StringUtils::toStr(cvs.size()) + " FAIMS compensation voltages. readOptions 'onDisc' "
        "does not merge spectra of different CVs into one set of SWATH maps; use SwathFile::loadOnDiscByFAIMSCV() "
        "(or split the input by CV).");
    }
    passOnDiscToPlugin_(*experiment, metadata, *exp_meta, plugin_consumer);

    std::vector<Size> all(metadata.size());
    std::iota(all.begin(), all.end(), Size(0));
    return buildOnDiscMaps_(experiment, metadata, all);
  }

  std::vector<FAIMSSwathMapGroup> SwathFile::loadOnDiscByFAIMSCV(const std::shared_ptr<IMSExperimentRandomAccess>& experiment,
                                                                 std::shared_ptr<ExperimentalSettings>& exp_meta,
                                                                 Interfaces::IMSDataConsumer* plugin_consumer)
  {
    exp_meta = copyOnDiscSettings(experiment);
    const PeakMap metadata = readOnDiscMetadata(*experiment);
    passOnDiscToPlugin_(*experiment, metadata, *exp_meta, plugin_consumer);

    std::vector<FAIMSSwathMapGroup> result;
    for (auto& [cv, indices] : partitionByFAIMSCV(metadata))
    {
      result.push_back(FAIMSSwathMapGroup{cv, buildOnDiscMaps_(experiment, metadata, indices)});
    }
    return result;
  }


  /// Loads a Swath run from a pre-loaded in-memory MSExperiment
  std::vector<OpenSwath::SwathMap> SwathFile::loadFromMSExperiment(
      const std::shared_ptr<PeakMap>& exp,
      const std::string& tmp,
      std::shared_ptr<ExperimentalSettings>& exp_meta,
      const std::string& readoptions)
  {
    OPENMS_LOG_INFO << "Loading Swath run from in-memory MSExperiment with " << exp->size()
                    << " spectra using readoptions " << readoptions << '\n';
    std::string tmp_fname = StringUtils::hasSuffix(tmp, '/') ? File::getUniqueName() : "";

    // Keep only the run-level metadata, not a second reference to the spectra.
    auto metadata = std::make_shared<PeakMap>();
    metadata->getExperimentalSettings() = exp->getExperimentalSettings();
    exp_meta = metadata;

    std::vector<int> swath_counter;
    int nr_ms1_spectra;
    std::vector<OpenSwath::SwathMap> known_window_boundaries;
    countScansInSwath_(exp->getSpectra(), swath_counter, nr_ms1_spectra, known_window_boundaries);
    OPENMS_LOG_INFO << "Determined there to be " << swath_counter.size()
                    << " SWATH windows and in total " << nr_ms1_spectra << " MS1 spectra\n";

    std::shared_ptr<FullSwathFileConsumer> dataConsumer;
    if (readoptions == "normal")
    {
      dataConsumer = std::make_shared<RegularSwathFileConsumer>(known_window_boundaries);
    }
    else if (readoptions == "cache")
    {
      dataConsumer = std::make_shared<CachedSwathFileConsumer>(known_window_boundaries, tmp, tmp_fname, nr_ms1_spectra, swath_counter);
    }
    else
    {
      throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
        "Unknown or unsupported option " + readoptions);
    }
    dataConsumer->setExperimentalSettings(*exp_meta.get());

    // Feed spectra directly to the consumer — no file I/O.
    startProgress(0, exp->size(), "Building Swath maps from in-memory experiment");
    Size progress = 0;
    for (auto& spec : exp->getSpectra())
    {
      // consumeSpectrum takes a non-const ref; copy to a local since exp is shared.
      auto spec_copy = spec;
      dataConsumer->consumeSpectrum(spec_copy);
      setProgress(progress++);
    }
    endProgress();

    std::vector<OpenSwath::SwathMap> swath_maps;
    dataConsumer->retrieveSwathMaps(swath_maps);
    return swath_maps;
  }

  std::vector<FAIMSSwathMapGroup> SwathFile::loadFromMSExperimentByFAIMSCV(
    PeakMap&& exp,
    const std::string& tmp,
    std::shared_ptr<ExperimentalSettings>& exp_meta,
    const std::string& readoptions)
  {
    // Preserve experiment-level metadata without retaining a second copy of the full spectrum data.
    auto metadata = std::make_shared<PeakMap>();
    metadata->getExperimentalSettings() = exp.getExperimentalSettings();
    exp_meta = metadata;

    // Partition exactly once. splitByFAIMSCV() also provides the established OpenMS fallback for
    // MS2+ spectra that lack an explicit CV by assigning them to the most recently observed CV.
    auto cv_experiments = IMDataConverter::splitByFAIMSCV(std::move(exp));

    std::vector<FAIMSSwathMapGroup> result;
    result.reserve(cv_experiments.size());

    for (auto& cv_experiment : cv_experiments)
    {
      const double faims_cv = cv_experiment.first;

      // Process one CV bucket at a time. Moving the PeakMap into a shared_ptr keeps the existing
      // loadFromMSExperiment() path intact while allowing each source bucket to be released as soon
      // as its SWATH maps have been constructed.
      auto group_exp = std::make_shared<PeakMap>(std::move(cv_experiment.second));
      std::shared_ptr<ExperimentalSettings> group_meta;
      // a directory (trailing '/') gets a unique file name per call; a file name prefix must differ per CV group, or
      // the cached files of a group would overwrite those of the previous one (which its maps still read). By group
      // index: CVs that differ only beyond their printed digits would give the same prefix.
      const std::string group_tmp = StringUtils::hasSuffix(tmp, '/') ? tmp : tmp + "_group" + StringUtils::toStr(result.size());
      auto swath_maps = loadFromMSExperiment(group_exp, group_tmp, group_meta, readoptions);

      result.push_back(FAIMSSwathMapGroup{faims_cv, std::move(swath_maps)});
    }

    return result;
  }

  /// Loads a Swath run from a single mzXML file
  std::vector<OpenSwath::SwathMap> SwathFile::loadMzXML(const std::string& file,
    const std::string& tmp,
    std::shared_ptr<ExperimentalSettings>& exp_meta,
    const std::string& readoptions)
  {
    std::cout << "Loading mzXML file " << file << " using readoptions " << readoptions << '\n';
    std::string tmp_fname = "openswath_tmpfile";

    startProgress(0, 1, "Loading metadata file " + file);
    std::shared_ptr<PeakMap > experiment_metadata(new PeakMap);
    FileHandler f;
    f.getOptions().setAlwaysAppendData(true);
    f.getOptions().setFillData(false);
    f.loadExperiment(file, *experiment_metadata, {FileTypes::MZXML});
    exp_meta = experiment_metadata;

    // First pass through the file -> get the meta data
    std::cout << "Will analyze the metadata first to determine the number of SWATH windows and the window sizes.\n";
    std::vector<int> swath_counter;
    int nr_ms1_spectra;
    std::vector<OpenSwath::SwathMap> known_window_boundaries;
    countScansInSwath_(experiment_metadata->getSpectra(), swath_counter, nr_ms1_spectra, known_window_boundaries);
    std::cout << "Determined there to be " << swath_counter.size() <<
      " SWATH windows and in total " << nr_ms1_spectra << " MS1 spectra\n";
    endProgress();

    std::unique_ptr<FullSwathFileConsumer> dataConsumer;
    startProgress(0, 1, "Loading data file " + file);
    if (readoptions == "normal")
    {
      dataConsumer = std::make_unique<RegularSwathFileConsumer>(known_window_boundaries);
      MzXMLFile().transform(file, dataConsumer.get());
    }
    else if (readoptions == "cache")
    {
      dataConsumer = std::make_unique<CachedSwathFileConsumer>(known_window_boundaries, tmp, tmp_fname, nr_ms1_spectra, swath_counter);
      MzXMLFile().transform(file, dataConsumer.get());
    }
    else if (readoptions == "split")
    {
      dataConsumer = std::make_unique<MzMLSwathFileConsumer>(known_window_boundaries, tmp, tmp_fname, nr_ms1_spectra, swath_counter);
      MzXMLFile().transform(file, dataConsumer.get());
    }
    else
    {
      throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
        "Unknown or unsupported option " + readoptions);
    }
    OPENMS_LOG_DEBUG << "Finished parsing Swath file \n";
    std::vector<OpenSwath::SwathMap> swath_maps;
    dataConsumer->retrieveSwathMaps(swath_maps);

    endProgress();
    return swath_maps;
  }

  /// Loads a Swath run from a single sqMass file
  std::vector<OpenSwath::SwathMap> SwathFile::loadSqMass(const std::string& file, std::shared_ptr<ExperimentalSettings>& /* exp_meta */)
  {
    startProgress(0, 1, "Loading sqmass data file " + file);

    OpenMS::Internal::MzMLSqliteSwathHandler sql_mass_reader(file);
    std::vector<OpenSwath::SwathMap> swath_maps = sql_mass_reader.readSwathWindows();
    for (Size k = 0; k < swath_maps.size(); k++)
    {
      std::vector<int> indices = sql_mass_reader.readSpectraForWindow(swath_maps[k]);
      OpenMS::Internal::MzMLSqliteHandler handler(file, 0);
      OpenSwath::SpectrumAccessPtr sptr(new OpenMS::SpectrumAccessSqMass(handler, indices));
      swath_maps[k].sptr = sptr;
    }

    // also store the MS1 map
    OpenSwath::SwathMap ms1_map;
    std::vector<int> indices = sql_mass_reader.readMS1Spectra();
    OpenMS::Internal::MzMLSqliteHandler handler(file, 0);
    OpenSwath::SpectrumAccessPtr sptr(new OpenMS::SpectrumAccessSqMass(handler, indices));
    ms1_map.sptr = sptr;
    ms1_map.ms1 = true;
    swath_maps.push_back(ms1_map);
    endProgress();

    std::cout << "Determined there to be " << swath_maps.size() <<
      " SWATH windows and in total " << indices.size() << " MS1 spectra\n";

    return swath_maps;
  }


#ifdef WITH_OPENTIMS
  std::vector<OpenSwath::SwathMap> SwathFile::loadBrukerTdf(
    const std::string& file,
    const std::string& tmp,
    std::shared_ptr<ExperimentalSettings>& exp_meta,
    const std::string& readoptions)
  {
    OPENMS_LOG_INFO << "Loading Bruker TDF file " << file
                    << " using readoptions " << readoptions << '\n';
    startProgress(0, 1, "Loading Bruker TDF file " + file);

    BrukerTimsFile bruker_reader;
    bruker_reader.setLogType(this->getLogType());

    // Step 1: metadata from SQL (no peak data)
    ExperimentalSettings settings;
    auto meta = bruker_reader.readDIAMetadata(file, settings);
    auto exp_meta_ptr = std::make_shared<PeakMap>();
    static_cast<ExperimentalSettings&>(*exp_meta_ptr) = settings;
    exp_meta = exp_meta_ptr;

    OPENMS_LOG_INFO << "Bruker TDF: " << meta.boundaries.size()
                    << " SWATH windows and " << meta.nr_ms1_spectra
                    << " MS1 spectra" << std::endl;

    // Step 2: construct consumer based on readoptions
    std::string tmp_fname = StringUtils::hasSuffix(tmp, '/') ? File::getUniqueName() : "";
    std::shared_ptr<FullSwathFileConsumer> consumer;
    if (readoptions == "normal")
    {
      consumer = std::make_shared<RegularSwathFileConsumer>(meta.boundaries);
    }
    else if (readoptions == "cache")
    {
      consumer = std::make_shared<CachedSwathFileConsumer>(
        meta.boundaries, tmp, tmp_fname, meta.nr_ms1_spectra, meta.nr_ms2_spectra);
    }
    else
    {
      throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
        "readoption '" + readoptions + "' is not supported for Bruker TDF (only 'normal' and 'cache' are available)");
    }
    consumer->setExperimentalSettings(settings);

    // Step 3: stream spectra to consumer
    bruker_reader.loadDIAStreaming(file, *consumer);

    // Step 4: finalize and retrieve SwathMaps
    std::vector<OpenSwath::SwathMap> swath_maps;
    consumer->retrieveSwathMaps(swath_maps);

    endProgress();
    return swath_maps;
  }

  std::vector<OpenSwath::SwathMap> SwathFile::loadBrukerTdf(
    const std::string& file,
    std::shared_ptr<ExperimentalSettings>& exp_meta)
  {
    return loadBrukerTdf(file, SystemSettings::getTempDirectory(), exp_meta, "normal");
  }
#endif

  /// Cache a file to disk
  OpenSwath::SpectrumAccessPtr SwathFile::doCacheFile_(const std::string& in, const std::string& tmp, const std::string& tmp_fname,
    const std::shared_ptr<PeakMap >& experiment_metadata)
  {
    std::string cached_file = tmp + tmp_fname + ".cached";
    std::string meta_file = tmp + tmp_fname;

    // Create new consumer, transform infile, write out metadata
    {
      MSDataCachedConsumer cachedConsumer(cached_file, true);
      MzMLFile().transform(in, &cachedConsumer, *experiment_metadata.get());
      Internal::CachedMzMLHandler().writeMetadata(*experiment_metadata.get(), meta_file, true);
    } // ensure that filestream gets closed

    std::shared_ptr<PeakMap > exp(new PeakMap);
    FileHandler().loadExperiment(meta_file, *exp.get(), {FileTypes::MZML});
    return SimpleOpenMSSpectraFactory::getSpectrumAccessOpenMSPtr(exp);
  }

  /// Only read the meta data from a file and use it to populate exp_meta
  std::shared_ptr< PeakMap > SwathFile::populateMetaData_(const std::string& file)
  {
    std::shared_ptr<PeakMap > experiment_metadata(new PeakMap);
    FileHandler f;
    f.getOptions().setAlwaysAppendData(true);
    f.getOptions().setFillData(false);
    f.loadExperiment(file, *experiment_metadata);
    return experiment_metadata;
  }
  /// Counts the number of scans in a full Swath file (e.g. concatenated non-split file)
  void SwathFile::countScansInSwath_(const std::vector<MSSpectrum>& exp,
                                     std::vector<int>& swath_counter, int& nr_ms1_spectra,
                                     std::vector<OpenSwath::SwathMap>& known_window_boundaries,
                                     double TOLERANCE)
  {
    int ms1_counter = 0;
    std::set<double> faims_cvs;
    for (Size i = 0; i < exp.size(); i++)
    {
      const MSSpectrum& s = exp[i];
      if (s.getDriftTimeUnit() == DriftTimeUnit::FAIMS_COMPENSATION_VOLTAGE && s.getDriftTime() != IMTypes::DRIFTTIME_NOT_SET)
      {
        faims_cvs.insert(s.getDriftTime()); // as FAIMSHelper::getCompensationVoltages(), without the "not set" value
      }
      {
        if (s.getMSLevel() == 1)
        {
          ms1_counter++;
        }
        else
        {
          if (s.getPrecursors().empty())
          {
            throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
              "Found SWATH scan (MS level 2 scan) without a precursor. Cannot determine SWATH window.");
          }
          const std::vector<Precursor>& prec = s.getPrecursors();

          // set ion mobility if exists, otherwise will take default value of -1
          double imLower, imUpper;
          if (s.metaValueExists("ion mobility lower limit"))
          {
            imLower = (double)s.getMetaValue("ion mobility lower limit"); // want this to be -1 if no ion mobility
            imUpper = (double)s.getMetaValue("ion mobility upper limit");

          }
          else
          {
            imLower = -1;
            imUpper = -1;
          }

          const OpenSwath::SwathMap boundary(prec[0].getMZ() - prec[0].getIsolationWindowLowerOffset(), 
                                          prec[0].getMZ() + prec[0].getIsolationWindowUpperOffset(), 
                                          prec[0].getMZ(),
                                          imLower,
                                          imUpper,
                                          false);
          bool found = false;
          for (Size j = 0; j < known_window_boundaries.size(); j++)
          {
            // Check if the current scan is within the known window boundaries
            if (known_window_boundaries[j].isEqual(boundary, TOLERANCE))
            {
              found = true;
              swath_counter[j]++;
            }
          }
          if (!found)
          {
            // we found a new SWATH scan
            swath_counter.push_back(1);
            known_window_boundaries.push_back(boundary);

            OPENMS_LOG_DEBUG << "Adding Swath centered at " << boundary.center
              << " m/z with an isolation window of " << boundary.lower << " to " << boundary.upper
              << " m/z and IM start of " << boundary.imLower << " and IM end of " << boundary.imUpper << '\n';
          }
        }
      }
    }
    nr_ms1_spectra = ms1_counter;

    // The SWATH maps carry no compensation voltage: windows (and MS1 spectra) of different CVs end up in the
    // same maps. Not an error, as a run may hold e.g. a single spectrum at another CV.
    if (faims_cvs.size() > 1)
    {
      OPENMS_LOG_WARN << "Warning: the input contains spectra at " << faims_cvs.size() << " FAIMS compensation voltages. "
                      << "Spectra of all CVs are combined into one set of SWATH maps. To analyze each CV separately, "
                      << "split the input by CV first (e.g. with IonMobilityBinning)." << std::endl;
    }

    std::cout << "Determined there to be " << swath_counter.size() <<
      " SWATH windows and in total " << nr_ms1_spectra << " MS1 spectra\n";
  }
}