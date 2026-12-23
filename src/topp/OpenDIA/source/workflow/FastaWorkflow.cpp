// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------
#include <workflow/FastaWorkflow.h>
#include <workflow/SurveyModel.h>

#include <scoring/Scorer.h>

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CONCEPT/VersionInfo.h>
#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/SYSTEM/PathUtils.h>
#include <OpenMS/SYSTEM/SysInfo.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <numeric>
#include <random>
#include <unordered_map>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <optional>
#include <sstream>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace OpenMS::OpenDIA
{
  namespace
  {
    /// Adds the survey library's side-file fragments (past the top 6) to @p lib, after its own fragments of each precursor.
    void addSurveyExtraFragments(AnalysisLibrary& lib, const std::string& survey)
    {
      std::unordered_map<std::uint64_t, std::uint32_t> by_id;
      by_id.reserve(lib.precursors.size());
      for (std::uint32_t i = 0; i < lib.precursors.size(); ++i) by_id[std::stoull(std::string(lib.precursors[i].id))] = i;
      std::vector<std::vector<AnalysisLibrary::Fragment>> extra(lib.precursors.size());
      std::vector<std::vector<std::uint32_t>> extra_annotation(lib.precursors.size());
      std::unordered_map<std::string, std::uint32_t> annotation_id;
      for (std::uint32_t a = 0; a < lib.annotation_names.size(); ++a) annotation_id.emplace(lib.annotation_names[a], a);
      std::int64_t next = std::int64_t(1) << 50;  // Transition IDs past every library transition.
      visitFragmentStore(Preparation::surveyExtraPath(survey), [&](const StoredFragment& f)
      {
        const auto it = by_id.find(f.precursor);
        if (it == by_id.end()) return;
        extra[it->second].push_back({f.product_mz, f.intensity, next++});
        const auto name = fragmentAnnotation(std::string_view(&f.type, 1), f.ordinal, f.charge);
        const auto [a, inserted] = annotation_id.emplace(name, static_cast<std::uint32_t>(lib.annotation_names.size()));
        if (inserted) lib.annotation_names.push_back(name);
        extra_annotation[it->second].push_back(a->second);
      });
      // Annotations stay parallel to the fragments (UINT32_MAX where the library had none).
      const bool annotated = lib.fragment_annotation.size() == lib.fragments.size();
      std::vector<AnalysisLibrary::Fragment> fragments;
      std::vector<std::uint32_t> annotations;
      std::vector<std::uint64_t> offset(lib.precursors.size() + 1, 0);
      for (std::uint32_t i = 0; i < lib.precursors.size(); ++i)
      {
        fragments.insert(fragments.end(), lib.fragments.begin() + lib.fragment_offset[i], lib.fragments.begin() + lib.fragment_offset[i + 1]);
        if (annotated)
          annotations.insert(annotations.end(), lib.fragment_annotation.begin() + lib.fragment_offset[i], lib.fragment_annotation.begin() + lib.fragment_offset[i + 1]);
        else
          annotations.insert(annotations.end(), lib.fragment_offset[i + 1] - lib.fragment_offset[i], UINT32_MAX);
        fragments.insert(fragments.end(), extra[i].begin(), extra[i].end());
        annotations.insert(annotations.end(), extra_annotation[i].begin(), extra_annotation[i].end());
        offset[i + 1] = fragments.size();
      }
      lib.fragments = std::move(fragments);
      lib.fragment_annotation = std::move(annotations);
      lib.fragment_offset = std::move(offset);
    }

    using Log = std::function<void(const std::string&)>;
    namespace fs = std::filesystem;

    std::string readFile(const std::string& path)
    {
      std::ifstream in(to_path(path), std::ios::binary);
      return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
    }

    /// The file is reused if it exists and its .key holds @p key.
    bool cached(const std::string& path, const std::string& key)
    {
      std::error_code error;
      return fs::is_regular_file(to_path(path), error) && readFile(path + ".key") == key;
    }

    /// Write @p key next to @p path (temporary name, then rename).
    void writeKey(const std::string& path, const std::string& key)
    {
      const std::string partial = path + ".key." + std::to_string(SysInfo::getProcessId()) + "." +
                                   std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()) + ".tmp";
      {
        std::ofstream out(to_path(partial), std::ios::binary);
        out << key;
        out.close();
        if (!out)
        {
          std::error_code ignored;
          fs::remove(to_path(partial), ignored);
          throw Exception::FileNotWritable(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, partial);
        }
      }
      fs::rename(to_path(partial), to_path(path + ".key"));
    }

    std::string join(const std::vector<std::string>& v)
    {
      std::string out;
      for (const auto& s : v) out += (out.empty() ? "" : ",") + s;
      return out;
    }

    std::string number(double v)
    {
      std::ostringstream s;
      s.precision(17);
      s << v;
      return s.str();
    }

    std::string modelKey(const Preparation::PredictionSettings& settings, const std::string& name)
    {
      return name + "=" + FileHandler::computeFileHash(Preparation::modelPath(settings, name)) + "\n";
    }

    std::string keyedPath(const std::string& stem, const std::string& suffix, const std::string& key, const std::string& extension = ".parquet")
    {
      return stem + suffix + std::to_string(CrossFitScorer::fnv1a(key)) + extension;
    }

    /// Size and mtime of every file of @p run (recursive for a .d directory), except files under @p cache_dir.
    std::string runKey(const std::string& run, const fs::path& cache_dir)
    {
      std::error_code error;
      const fs::path root = fs::weakly_canonical(to_path(run), error);
      if (error) return "run=" + run + "\n";
      std::string key = "run=" + from_path_generic(root) + "\n";
      if (fs::is_directory(root, error))
      {
        std::vector<std::string> files;
        for (fs::recursive_directory_iterator it(root, error), end; it != end && !error; it.increment(error))
        {
          // A separate error code: a failed comparison must not stop the walk.
          std::error_code same_error;
          if (it->is_directory(same_error) && fs::equivalent(it->path(), cache_dir, same_error))
          {
            // A cache directory inside the run: its files change on every build, so they are no run content.
            it.disable_recursion_pending();
            continue;
          }
          if (!it->is_regular_file(error)) continue;
          const auto relative = from_path_generic(fs::relative(it->path(), root, error));
          if (error) break;
          files.push_back(relative + " size=" + std::to_string(it->file_size(error)) + " mtime=" +
                          std::to_string(static_cast<unsigned long long>(it->last_write_time(error).time_since_epoch().count())));
        }
        std::sort(files.begin(), files.end());
        for (const auto& file : files) key += file + "\n";
      }
      else
      {
        key += "size=" + std::to_string(fs::file_size(root, error)) + " mtime=" +
               std::to_string(static_cast<unsigned long long>(fs::last_write_time(root, error).time_since_epoch().count())) + "\n";
      }
      return key;
    }

    /// runKey of every run, in order.
    std::string runsKey(const std::vector<std::string>& runs, const fs::path& cache_dir)
    {
      std::string key;
      for (const auto& run : runs) key += runKey(run, cache_dir);
      return key;
    }

    /// The file name of @p run that surveyOrder() hashes. A trailing separator ("/data/A.d/") is removed first, so a
    /// directory run has its own name and not an empty one.
    std::string runName(const std::string& run)
    {
      fs::path path = to_path(run).lexically_normal();
      if (!path.has_filename()) path = path.parent_path();
      return from_path(path.filename());
    }

    /// The canonical cache directory of @p options (as buildFastaLibrary keys the runs).
    fs::path canonicalCache(const FastaLibraryOptions& options)
    {
      std::error_code error;
      return fs::weakly_canonical(to_path(options.cache_dir), error);
    }

    /// The pair statistic and FNV-1a of the target TRAML_ID per pair, from a survey TSV.
    void readSurvey(const std::string& path, std::vector<double>& statistic, std::vector<std::uint64_t>& tie)
    {
      statistic.clear();
      tie.clear();
      std::ifstream in(to_path(path));
      if (!in) throw Exception::FileNotReadable(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, path);
      constexpr const char* header = "pair\ttraml_id\ttarget_coelution\tdecoy_coelution\tstatistic";
      std::string line;
      if (!std::getline(in, line) || line != header)
        throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Invalid FASTA survey header", path);
      std::size_t expected_pair = 0;
      while (std::getline(in, line))
      {
        if (line.empty()) throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Empty FASTA survey row", path);
        std::istringstream row(line);
        std::string field[5], extra;
        for (auto& x : field)
          if (!std::getline(row, x, '\t')) throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Invalid FASTA survey row", path);
        if (std::getline(row, extra, '\t'))
          throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Invalid FASTA survey row", path);
        try
        {
          if (std::stoull(field[0]) != expected_pair)
            throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Invalid FASTA survey pair", path);
          const double value = std::stod(field[4]);
          // A pair absent from the survey library has an empty traml_id and statistic 0. A present pair needs its ID.
          if (field[1].empty() && value != 0.0)
            throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "FASTA survey pair without traml_id", path);
          if (!std::isfinite(value)) throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Invalid FASTA survey statistic", path);
          statistic.push_back(value);
          tie.push_back(CrossFitScorer::fnv1a(field[1]));
          ++expected_pair;
        }
        catch (const Exception::BaseException&)
        {
          throw;
        }
        catch (const std::exception&)
        {
          throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Invalid FASTA survey row", path);
        }
      }
      // getline also stops on a read error: a survey cut short by one must not pass as complete.
      if (in.bad() || !in.eof()) throw Exception::FileNotReadable(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, path);
      if (statistic.empty()) throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Empty FASTA survey", path);
    }
  }

  FastaLibraryPaths buildFastaLibrary(const FastaLibraryOptions& options, const std::vector<std::string>& runs, const RunOptions& run_options,
                                      const Log& log)
  {
    const auto say = [&](const std::string& line) { if (log) log(line); };
    const auto& c = options.candidates;
    const auto& p = options.prediction;
    const auto& f = options.fragments;
    // The calibration needs 5 fragments per panel member in the final library. A survey-only run builds no final library.
    if (!options.survey_only && f.count < 5)
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "FASTA library fragments must be at least 5 (calibration)",
                                    std::to_string(f.count));
    fs::create_directories(to_path(options.cache_dir));
    std::error_code cache_error;
    const fs::path cache_dir = fs::weakly_canonical(to_path(options.cache_dir), cache_error);
    for (const auto& run : runs)
    {
      // The cache files would change the run key on every build, so a run directory cannot hold the cache itself.
      std::error_code same_error;
      if (fs::equivalent(to_path(run), cache_dir, same_error))
        throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "The FASTA library cache must not be a run directory", run);
    }
    const std::string stem = from_path(to_path(options.cache_dir) / to_path(options.fasta).stem());
    FastaLibraryPaths paths;

    // 1. Candidates with coordinates and survey fragments.
    std::string key = "opendia_fasta_library=1\nfasta_sha1=" + FileHandler::computeFileHash(options.fasta) + "\nenzyme=" + c.enzyme +
                      "\nmissed_cleavages=" + std::to_string(c.missed_cleavages) + "\nlength=" + std::to_string(c.min_length) + "-" +
                      std::to_string(c.max_length) + "\ncharge=" + std::to_string(c.min_charge) + "-" + std::to_string(c.max_charge) +
                      "\nmz=" + number(c.min_mz) + "-" + number(c.max_mz) + "\nfixed=" + join(c.fixed_mods) + "\nvariable=" +
                      join(c.variable_mods) + "\nmax_variable=" + std::to_string(c.max_variable_mods) + "\ninstrument=" + p.instrument +
                      "\nnce=" + number(p.nce) + "\nim=" + (p.predict_im ? "1" : "0") + "\nfragment_mz=" + number(f.min_mz) + "-" +
                      number(f.max_mz) + "\npanel_pairs=" + std::to_string(options.panel_pairs) + "\npredicted_survey=3\nsurvey_fragments=" +
                      std::to_string(Preparation::surveyFragments(f)) + "\n" +
                      modelKey(p, "peptdeep_rt_dynamic.onnx") + modelKey(p, "peptdeep_ms2_dynamic.onnx") +
                      (p.predict_im ? modelKey(p, "peptdeep_ccs_dynamic.onnx") : std::string()) + "openms=" + VersionInfo::getVersion() +
                      " " + VersionInfo::getRevision() + "\n";
    const std::string candidates_key = key;
    paths.candidates = keyedPath(stem, ".candidates.", candidates_key);
    const auto final_key_of = [&](const std::string& base)
    {
      return base + "final=2\nprefilter_pairs=" + std::to_string(options.prefilter_pairs) + "\nfragments=" + std::to_string(f.count) +
             "\nmin_fragments=" + std::to_string(f.min_count) + "\nsurvey_pool=1\n";
    };
    const std::vector<std::pair<std::string, std::string>> final_meta{
      {"opendia.fasta.source", from_path(fs::absolute(to_path(options.fasta)))}, {"opendia.fasta.prefilter_pairs", std::to_string(options.prefilter_pairs)}};
    const auto finish = [&](const Preparation::FinalLibraryStats& stats, const std::string& final_key)
    {
      if (stats.pairs_out == 0) throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "The FASTA library has no pairs", paths.library);
      writeKey(paths.library, final_key);
      writeKey(paths.search, final_key);
    };
    const bool direct = options.prefilter_pairs == 0 && !options.survey_only;
    if (direct)
    {
      const std::string direct_final_key = final_key_of(candidates_key);
      paths.library = keyedPath(stem, ".library.", direct_final_key);
      paths.search = keyedPath(stem, ".library.search.", direct_final_key);
      if (cached(paths.library, direct_final_key) && cached(paths.search, direct_final_key))
      {
        say("FASTA library: reusing " + paths.library);
        return paths;
      }
    }
    // The survey library is complete with its side file (written before it).
    if (cached(paths.candidates, key) && fs::exists(to_path(Preparation::surveyExtraPath(paths.candidates))))
    {
      say("FASTA library: reusing " + paths.candidates);
    }
    else
    {
      auto set = Preparation::enumerateCandidates(options.fasta, c, log);
      if (set.pairs() == 0) throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "The FASTA gives no target-decoy pairs", options.fasta);
      Preparation::predictCoordinates(set, p, log);
      const auto panel = Preparation::calibrationPanel(set, options.panel_pairs);
      if (direct)
      {
        // K = 0 uses no survey: skip the survey library and its MS2 prediction of every pair.
        paths.candidates.clear();
        fs::remove(to_path(paths.library + ".key"));
        fs::remove(to_path(paths.search + ".key"));
        finish(Preparation::writeFinalLibrary(set, panel, p, f, paths.library, paths.search, final_meta, log), final_key_of(candidates_key));
        return paths;
      }
      fs::remove(to_path(paths.candidates + ".key"));
      Preparation::writeSurveyLibrary(set, panel, p, f, paths.candidates, {{"opendia.fasta.source", from_path(fs::absolute(to_path(options.fasta)))}}, log);
      writeKey(paths.candidates, key);
    }

    // 2. Survey of every run (K > 0).
    std::vector<double> statistic;
    std::vector<std::uint64_t> tie;
    struct SurveyHit { std::size_t run; std::uint64_t id; bool decoy; double apex; double score; double q; };
    std::string survey_key;
    if (options.prefilter_pairs > 0 || options.survey_only)
    {
      // survey=3: two-stage survey with the learned statistic. survey=2: the search sums the points of a fragment in its
      // m/z and 1/K0 window. survey=1 took the most intense point.
      const std::size_t stage2_pairs = 2 * options.prefilter_pairs;
      survey_key = candidates_key + "survey=3\nstage2_pairs=" + std::to_string(stage2_pairs) + "\nmax_peaks=" + std::to_string(run_options.max_peaks) + "\nvalley_fraction=" +
                   number(run_options.search_valley_fraction) + "\nim_tolerance_scale=" + number(run_options.im_tolerance_scale) +
                   "\nsearch_peaks=" + std::to_string(run_options.calibration.search_peaks) + "\nsearch_im_slice=" + number(run_options.calibration.search_im_slice) +
                   "\nsearch_ppm=" + number(run_options.calibration.search_ppm) + "\nsearch_im=" + number(run_options.calibration.search_im) +
                   "\nsearch_pool=" + std::to_string(run_options.calibration.search_pool) + "\nsurvey_stage2_window_s=" +
                   number(run_options.survey_stage2_window_s) +
                   "\nmin_transitions=" + std::to_string(run_options.min_transitions) + "\nim_array_as_vssc=" +
                   (run_options.im_array_as_vssc ? "1" : "0") + "\npanel_targets=" + std::to_string(run_options.calibration.panel_targets) +
                   "\nwindow_panel_targets=" + std::to_string(run_options.window_panel_targets) +
                   "\nsurvey_runs=" + std::to_string(options.survey_runs) + "\npanel_retry=2\npanel_search=" +
                   (run_options.panel_search ? "1" : "0") + "\nstage1=search\n" + (run_options.panel_search_first ? "panel=search\n" : "");
      paths.runs_key = runsKey(runs, cache_dir);
      survey_key += paths.runs_key;
      // surveyOrder() selects runs by their file names, which the canonical paths in runs_key do not give.
      for (const auto& run : runs) survey_key += "name=" + runName(run) + "\n";
      paths.survey = keyedPath(stem, ".survey.", survey_key, ".tsv");
      const std::string features_path = keyedPath(stem, ".survey.features.", survey_key, ".tsv");
      const bool survey_cached = cached(paths.survey, survey_key) && (!options.survey_features || cached(features_path, survey_key));
      // Runs that added no survey evidence (RunDataError), kept beside the survey so a reused survey reports them too.
      const std::string skipped_path = paths.survey + ".skipped";
      if (survey_cached)
      {
        say("FASTA survey: reusing " + paths.survey);
        std::ifstream skipped(to_path(skipped_path));
        for (std::string line; std::getline(skipped, line);)
        {
          const auto tab = line.find('\t');
          if (tab == std::string::npos) continue;
          say("WARNING: FASTA survey: run " + from_path(to_path(line.substr(0, tab)).filename()) +
              " failed and adds no survey evidence (cached survey): " + line.substr(tab + 1));
        }
      }
      else
      {
        AnalysisLibrary lib = AnalysisLibrary::read(paths.candidates, "", log);
        // The survey searches the survey fragments of each precursor and the side-file fragments.
        addSurveyExtraFragments(lib, paths.candidates);
        // Only the panel pairs (the leading precursors) calibrate, unchanged from the validated design.
        const std::size_t panel = Preparation::surveyPanelPrecursors(paths.candidates);
        // Every target-decoy pair: the retry panel and the spectrum search of a run whose panel fails choose from them.
        lib.search_pairs = lib.calibration_pairs;
        std::erase_if(lib.calibration_pairs, [&](const auto& pair) { return pair.first >= panel; });
        const std::size_t panel_pairs = lib.calibration_pairs.size();
        say("FASTA survey: library precursors=" + std::to_string(lib.precursors.size()) + " calibration pairs=" +
            std::to_string(lib.calibration_pairs.size()) + " fragments=" + std::to_string(lib.fragments.size()));
        // Pair k is precursors 2k and 2k + 1; pairs without survey fragments are missing from the library (S = 0).
        std::vector<std::size_t> pair_of(lib.precursors.size());
        std::size_t pairs = 0;
        for (std::size_t i = 0; i < lib.precursors.size(); ++i)
        {
          pair_of[i] = std::stoull(std::string(lib.precursors[i].id)) / 2;
          pairs = std::max(pairs, pair_of[i] + 1);
        }
        std::vector<double> best_target(pairs, 0.0), best_decoy(pairs, 0.0);
        // Per pair the largest stage-1 score of target and decoy over the runs that calibrated (retry panel).
        std::vector<double> stage1_best(pairs, 0.0);
        // Learned survey: one row per run and precursor with a stage-2 peak.
        std::vector<double> pair_mass(pairs, 0.0);
        for (std::size_t i = 0; i < lib.precursors.size(); ++i)
          if (!lib.precursors[i].decoy) pair_mass[pair_of[i]] = (lib.precursors[i].mz - 1.007276) * lib.precursors[i].charge;
        std::vector<std::uint32_t> learn_precursor;
        std::vector<std::size_t> learn_run;
        std::vector<double> learn_apex;
        std::vector<float> learn_x, learn_s1;
        std::ofstream features;
        if (options.survey_features)
        {
          fs::remove(to_path(features_path + ".key"));
          features.open(to_path(features_path));
          if (!features) throw Exception::FileNotWritable(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, features_path);
          features.precision(9);
          features << "run\tprecursor_id\tdecoy\tcharge\tstage\tcoelution\tsupport\tmatched_scans\tapex_rt_error_s\tfwhm_s\tapex_intensity\tarea\tpeaks_in_window\n";
        }
        std::vector<std::pair<std::string, std::string>> skipped_runs;
        const std::size_t wanted = options.survey_runs == 0 ? runs.size() : std::min(options.survey_runs, runs.size());
        if (wanted < runs.size())
          say("FASTA survey: " + std::to_string(wanted) + " of " + std::to_string(runs.size()) + " runs (-fasta_library:survey_runs, 0 = every run)");
        std::vector<std::pair<std::size_t, std::string>> failed_runs;  // run, reason
        const auto survey_one = [&](std::size_t r)
        {
          say("FASTA survey: run " + std::to_string(r + 1) + "/" + std::to_string(runs.size()) + ": " + runs[r]);
          RunOptions survey_options = run_options;
          survey_options.survey_stage2_pairs = stage2_pairs;
          // The run stage reads this run again: it replays the cache.
          survey_options.keep_cache = !options.survey_only;
          RunAnalysis analysis(lib, survey_options, [&](const std::string& line) { say("  " + line); });
          const RunAnalysis::Survey s = analysis.survey(runs[r]);
          for (std::size_t i = 0; i < lib.precursors.size(); ++i) stage1_best[pair_of[i]] = std::max(stage1_best[pair_of[i]], s.coelution[i]);
          for (std::size_t i = 0; i < lib.precursors.size(); ++i)
          {
            const auto& c = s.best[i];
            if (c.precursor == UINT32_MAX) continue;
            if (const auto* second = s.secondPeak(i))
            {
              const auto x = SurveyModel::stage2Features(lib, static_cast<std::uint32_t>(i), c, *second, s.rt_tolerance_s, pair_mass[pair_of[i]]);
              learn_precursor.push_back(static_cast<std::uint32_t>(i));
              learn_run.push_back(r);
              learn_apex.push_back(second->rt_apex);
              learn_x.insert(learn_x.end(), x.begin(), x.end());
              learn_s1.push_back(static_cast<float>(c.coelution));
            }
            if (features.is_open())
            {
              const auto* measured = s.secondPeak(i);
              features << r << '\t' << lib.precursors[i].id << '\t' << lib.precursors[i].decoy << '\t' << lib.precursors[i].charge << "\tstage2\t"
                       << (measured ? measured->coelution : std::numeric_limits<double>::quiet_NaN()) << '\t'
                       << (measured ? measured->transition_support : 0) << '\t' << (measured ? measured->matched_scans : 0) << '\t'
                       << (measured ? measured->apex_rt_error_seconds : std::numeric_limits<double>::quiet_NaN()) << '\t'
                       << (measured ? measured->fwhm_seconds : std::numeric_limits<double>::quiet_NaN()) << '\t'
                       << (measured ? measured->apex_intensity : std::numeric_limits<double>::quiet_NaN()) << '\t'
                       << (measured ? measured->area : std::numeric_limits<double>::quiet_NaN()) << '\t'
                       << (measured ? measured->peaks_in_window : 0) << '\n';
            }
          }
        };
        std::size_t surveyed = surveyRuns(runs, options.survey_runs, survey_one,
        [&](std::size_t r, const RunDataError& error) { failed_runs.emplace_back(r, error.what()); });
        if (!failed_runs.empty() && surveyed < wanted)
        {
          // A low-load run can fail calibration on the fixed panel. It gets a second pass with a panel from the
          // evidence of the runs that passed: the top pairs by stage-1 score (target or decoy, so both enter the
          // ranking alike), as many as the panel pairs. Only pairs that the calibration accepts (both members with
          // library RT and enough fragments) enter the ranking, so that the panel keeps its size.
          std::vector<std::uint64_t> order_tie(pairs);
          for (std::size_t k = 0; k < pairs; ++k) order_tie[k] = CrossFitScorer::fnv1a("panel" + std::to_string(k));
          std::vector<bool> eligible(pairs, false);
          for (const auto& [target, decoy] : lib.search_pairs)
            if (lib.calibrates(target, run_options.calibration) && lib.calibrates(decoy, run_options.calibration))
              eligible[pair_of[target]] = true;
          std::vector<bool> chosen(pairs, false);
          for (const auto k : Preparation::selectPanelPairs(stage1_best, order_tie, eligible, panel_pairs)) chosen[k] = true;
          std::vector<std::pair<std::uint32_t, std::uint32_t>> retry_pairs;
          for (const auto& pair : lib.search_pairs)
            if (chosen[pair_of[pair.first]]) retry_pairs.push_back(pair);
          if (retry_pairs.size() < CalibrationCollector::MIN_PAIRS)
          {
            say("FASTA survey: " + std::to_string(failed_runs.size()) + " runs failed, no retry: the other runs give " +
                std::to_string(retry_pairs.size()) + " calibration pairs, the calibration needs " +
                std::to_string(CalibrationCollector::MIN_PAIRS));
          }
          else
          {
            lib.calibration_pairs = std::move(retry_pairs);
            say("FASTA survey: " + std::to_string(failed_runs.size()) + " runs failed, retry with a panel of " +
                std::to_string(lib.calibration_pairs.size()) + " pairs from the evidence of the other runs");
            for (auto& [r, reason] : failed_runs)
            {
              if (surveyed == wanted) break;
              try
              {
                survey_one(r);
                reason.clear();
                ++surveyed;
              }
              catch (const RunDataError& error)
              {
                reason = error.what();
              }
            }
          }
        }
        for (const auto& [r, reason] : failed_runs)
        {
          if (reason.empty()) continue;
          // The survey statistic then comes from the other runs.
          say("WARNING: FASTA survey: run " + from_path(to_path(runs[r]).filename()) + " failed and adds no survey evidence: " + reason);
          skipped_runs.emplace_back(runs[r], reason);
        }
        // The statistic of a precursor is its learned probability (0 without a stage-2 peak in any run).
        std::vector<double> learned_rows;
        const std::vector<double> learned = SurveyModel::learnedSurvey(lib, pair_of, pairs, learn_precursor, learn_x, learn_s1, say, &learned_rows);
        for (std::size_t i = 0; i < lib.precursors.size(); ++i)
          (lib.precursors[i].decoy ? best_decoy : best_target)[pair_of[i]] = learned[i];
        if (learned_rows.size() == learn_precursor.size())
        {
          const std::size_t nr = runs.size();
          std::vector<std::vector<double>> target(nr, std::vector<double>(pairs, 0.0)), decoy = target;
          std::vector<std::vector<std::size_t>> target_row(nr, std::vector<std::size_t>(pairs, SIZE_MAX)), decoy_row = target_row;
          for (std::size_t row = 0; row < learn_precursor.size(); ++row)
          {
            const std::size_t r = learn_run[row], k = pair_of[learn_precursor[row]];
            auto& values = lib.precursors[learn_precursor[row]].decoy ? decoy : target;
            auto& rows = lib.precursors[learn_precursor[row]].decoy ? decoy_row : target_row;
            if (learned_rows[row] >= values[r][k]) values[r][k] = learned_rows[row], rows[r][k] = row;
          }
          for (std::size_t r = 0; r < nr; ++r)
          {
            const auto q = SurveyModel::pairQ(target[r], decoy[r]);
            std::size_t nt = 0, nd = 0;
            for (std::size_t k = 0; k < pairs; ++k)
            {
              const bool target_wins = target[r][k] > decoy[r][k];
              if (target_row[r][k] != SIZE_MAX && q[k] <= 0.01)
              {
                const auto row = target_row[r][k];
                ++nt;
              }
              if (!target_wins && decoy_row[r][k] != SIZE_MAX && q[k] <= 0.01)
              {
                const auto row = decoy_row[r][k];
                ++nd;
              }
            }
            say("FASTA survey hits: run " + from_path(to_path(runs[r]).filename()) + " targets=" + std::to_string(nt) + " decoys=" + std::to_string(nd) + " at q <= 0.01");
          }
        }
        std::vector<std::string> traml(pairs);
        for (std::size_t i = 0; i < lib.precursors.size(); ++i)
          if (!lib.precursors[i].decoy) traml[pair_of[i]] = lib.precursors[i].sequence + "/" + std::to_string(lib.precursors[i].charge);
        const std::string partial = paths.survey + "." + std::to_string(SysInfo::getProcessId()) + "." +
                                           std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()) + ".tmp";
        {
          std::ofstream out(to_path(partial));
          out << "pair\ttraml_id\ttarget_coelution\tdecoy_coelution\tstatistic\n";
          out.precision(9);
          for (std::size_t k = 0; k < pairs; ++k)
          {
            out << k << '\t' << traml[k] << '\t' << best_target[k] << '\t' << best_decoy[k] << '\t' << std::max(best_target[k], best_decoy[k]) << '\n';
          }
          // close() writes the buffer: only a closed stream shows that the whole file reached the disk.
          out.close();
          if (!out)
          {
            std::error_code ignored;
            fs::remove(to_path(partial), ignored);
            throw Exception::FileNotWritable(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, partial);
          }
        }
        if (options.survey_features)
        {
          features.close();
          if (!features)
          {
            std::error_code ignored;
            fs::remove(to_path(partial), ignored);
            throw Exception::FileNotWritable(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, features_path);
          }
        }
        fs::remove(to_path(paths.survey + ".key"));
        fs::rename(to_path(partial), to_path(paths.survey));
        fs::remove(to_path(skipped_path));
        if (!skipped_runs.empty())
        {
          // One line per run: path, tab, reason (tabs and line breaks in either become spaces).
          const auto field = [](std::string text)
          {
            std::replace_if(text.begin(), text.end(), [](char c) { return c == '\t' || c == '\n' || c == '\r'; }, ' ');
            return text;
          };
          std::ofstream skipped(to_path(skipped_path));
          for (const auto& [run, reason] : skipped_runs) skipped << field(run) << '\t' << field(reason) << '\n';
          skipped.close();
          if (!skipped) throw Exception::FileNotWritable(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, skipped_path);
        }
        writeKey(paths.survey, survey_key);
        if (options.survey_features) writeKey(features_path, survey_key);
      }
      // Read back from the TSV (9 significant digits) also when just written, so a reused survey selects the same pairs.
      readSurvey(paths.survey, statistic, tie);
      if (options.survey_only)
      {
        paths.library.clear();
        paths.search.clear();
        return paths;
      }
    }

    // 3. Final library for the selected pairs.
    const std::string final_key = final_key_of(survey_key.empty() ? candidates_key : survey_key) + (options.prefilter_pairs > 0 ? "panel=survey3\n" : "");
    paths.library = keyedPath(stem, ".library.", final_key);
    paths.search = keyedPath(stem, ".library.search.", final_key);
    if (cached(paths.library, final_key) && cached(paths.search, final_key))
    {
      say("FASTA library: reusing " + paths.library);
      return paths;
    }
    // No value: no prefilter, every pair is kept.
    std::optional<std::vector<bool>> keep;
    std::vector<bool> survey_panel;  // the calibration panel pairs of the final library
    if (options.prefilter_pairs > 0)
    {
      {
        // Pooled survey: the target's modified sequence and proteins per pair, from the survey library.
        struct Targets final : LibraryVisitor
        {
          std::vector<std::string> sequence;
          std::vector<int> charge;
          std::vector<std::vector<std::string>> proteins;
          std::vector<std::size_t> fragments;  // per precursor ID: its fragments in the survey library
          std::vector<std::uint8_t> finite_rt;  // per precursor ID: 1 if its library RT is finite
          std::string last;
          std::size_t id = 0;
          void reset() override
          {
            sequence.clear(); charge.clear(); proteins.clear(); fragments.clear(); finite_rt.clear(); last.clear();
          }
          void fragment(const FragmentView& f, const PrecursorView& c) override
          {
            if (c.id != last)
            {
              last.assign(c.id.data(), c.id.size());
              id = static_cast<std::size_t>(std::stoull(last));
              if (id >= fragments.size()) { fragments.resize(id + 1, 0); finite_rt.resize(id + 1, 0); }
              finite_rt[id] = std::isfinite(c.rt);
              if (!f.decoy)
              {
                const std::size_t k = id / 2;
                if (k >= sequence.size()) { sequence.resize(k + 1); charge.resize(k + 1); proteins.resize(k + 1); }
                sequence[k] = c.sequence;
                charge[k] = c.charge;
                proteins[k].assign(c.proteins->begin(), c.proteins->end());
              }
            }
            ++fragments[id];
          }
        } targets;
        visitParquetLibrary(paths.candidates, targets);
        if (targets.sequence.size() > statistic.size())
          throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "The FASTA survey has fewer pairs than the survey library",
                                        paths.survey);
        targets.sequence.resize(statistic.size());
        targets.charge.resize(statistic.size());
        targets.proteins.resize(statistic.size());
        // Each survey row must name its pair's target in the survey library (empty for a pair absent from it).
        // A present pair with statistic 0 and a lost ID would otherwise pass as absent.
        for (std::size_t k = 0; k < statistic.size(); ++k)
        {
          const std::string expected =
            targets.sequence[k].empty() ? std::string() : targets.sequence[k] + "/" + std::to_string(targets.charge[k]);
          if (tie[k] != CrossFitScorer::fnv1a(expected))
            throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                          "The FASTA survey does not match the survey library at pair " + std::to_string(k), paths.survey);
        }
        // The calibration panel of the final library: the top pairs of the survey statistic before pooling (the larger
        // of target and decoy, so both are chosen alike), as many as the survey panel pairs. These pairs have evidence
        // in the runs, unlike the fixed survey panel. Only pairs that the final library keeps as panel pairs and the
        // calibration accepts (both members with a finite library RT and enough final fragments) enter the ranking, so
        // that the written panel keeps its size.
        targets.fragments.resize(2 * statistic.size(), 0);
        targets.finite_rt.resize(2 * statistic.size(), 0);
        // The survey library holds the top SEARCH_FRAGMENTS. A min_count above it also needs the side file.
        if (f.min_count > Preparation::SEARCH_FRAGMENTS)
          visitFragmentStore(Preparation::surveyExtraPath(paths.candidates), [&](const StoredFragment& x)
          {
            if (x.precursor < targets.fragments.size()) ++targets.fragments[x.precursor];
          });
        const auto member_ok = [&](std::size_t id) { return targets.finite_rt[id] && Preparation::panelFragmentsOk(targets.fragments[id], f); };
        std::vector<bool> eligible(statistic.size(), false);
        for (std::size_t k = 0; k < statistic.size(); ++k) eligible[k] = member_ok(2 * k) && member_ok(2 * k + 1);
        survey_panel.assign(statistic.size(), false);
        const auto panel_pairs = Preparation::selectPanelPairs(statistic, tie, eligible, Preparation::surveyPanelPrecursors(paths.candidates) / 2);
        if (panel_pairs.size() < CalibrationCollector::MIN_PAIRS)
          throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                        "The FASTA survey gives " + std::to_string(panel_pairs.size()) +
                                        " calibration panel pairs with enough fragments, the calibration needs " +
                                        std::to_string(CalibrationCollector::MIN_PAIRS), paths.survey);
        for (const auto k : panel_pairs) survey_panel[k] = true;
        statistic = Preparation::pooledStatistic(statistic, targets.sequence, targets.proteins);
        say("FASTA prefilter: pooled statistic (charge siblings + 0.5 x protein top-3)");
      }
      keep.emplace(statistic.size(), false);
      for (const auto k : Preparation::selectPairs(statistic, tie, options.prefilter_pairs)) (*keep)[k] = true;
      for (std::size_t k = 0; k < survey_panel.size(); ++k)
        if (survey_panel[k]) (*keep)[k] = true;
      say("FASTA prefilter: calibration panel from the survey, " +
          std::to_string(std::count(survey_panel.begin(), survey_panel.end(), true)) + " pairs");
      const auto kept = static_cast<std::size_t>(std::count(keep->begin(), keep->end(), true));
      std::size_t positive = static_cast<std::size_t>(std::count_if(statistic.begin(), statistic.end(), [](double s) { return s > 0.0; }));
      say("FASTA prefilter: kept " + std::to_string(kept) + " of " + std::to_string(statistic.size()) + " pairs (" +
          std::to_string(positive) + " with a survey candidate)");
    }
    fs::remove(to_path(paths.library + ".key"));
    fs::remove(to_path(paths.search + ".key"));
    const auto stats = Preparation::writeFinalLibrary(
      paths.candidates, [&](std::size_t k) { return !keep || (k < keep->size() && (*keep)[k]); }, p, f, paths.library, paths.search,
      final_meta, log,
      survey_panel.empty() ? std::function<bool(std::size_t)>() : std::function<bool(std::size_t)>([&](std::size_t k) { return k < survey_panel.size() && survey_panel[k]; }));
    finish(stats, final_key);
    return paths;
  }

  std::vector<std::size_t> surveyOrder(const std::vector<std::string>& runs)
  {
    std::vector<std::pair<std::uint64_t, std::size_t>> keyed;
    for (std::size_t r = 0; r < runs.size(); ++r) keyed.emplace_back(CrossFitScorer::fnv1a(runName(runs[r])), r);
    std::sort(keyed.begin(), keyed.end());
    std::vector<std::size_t> order;
    for (const auto& [hash, r] : keyed) order.push_back(r);
    return order;
  }

  std::size_t surveyRuns(const std::vector<std::string>& runs, std::size_t survey_runs, const std::function<void(std::size_t)>& survey,
                         const std::function<void(std::size_t, const RunDataError&)>& failed)
  {
    const auto order = surveyOrder(runs);
    const std::size_t wanted = survey_runs == 0 ? runs.size() : std::min(survey_runs, runs.size());
    std::size_t surveyed = 0;
    for (std::size_t o = 0; o < order.size() && surveyed < wanted; ++o)
    {
      try
      {
        survey(order[o]);
      }
      catch (const RunDataError& error)
      {
        // One run whose data cannot be surveyed (for example too few calibration anchors) does not stop the others.
        // Every other error stops the job.
        failed(order[o], error);
        if (o + 1 == order.size() && surveyed == 0) throw;
        continue;
      }
      ++surveyed;
    }
    return surveyed;
  }

  void checkFastaRuns(const FastaLibraryOptions& options, const std::vector<std::string>& runs, const FastaLibraryPaths& paths)
  {
    // Size and mtime only: a content hash of every raw file would cost a full read of each run.
    if (paths.runs_key.empty()) return;
    if (runsKey(runs, canonicalCache(options)) != paths.runs_key)
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                    "A run changed after the FASTA library was built for it. Run OpenDIA again.", paths.survey);
  }
}
