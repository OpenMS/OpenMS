// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------
// The prediction store without models: namespaces (also of external data files), the 16-bit MS2 code, scalar and
// MS2 round trips, compaction and its trash, damaged segments and blocks, no store, the upkeep of maintain(), and
// store paths longer than MAX_PATH (260 characters, the limit of Windows without the extended-length form).
#include <library/preparation/PredictionStore.h>

#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#endif

namespace S = OpenMS::OpenDIA::PredStore;
namespace fs = std::filesystem;

namespace
{
  void require(bool ok, const std::string& what)
  {
    if (!ok) throw std::runtime_error("FAILED: " + what);
  }

  template <class F>
  void require_throws(F f, const std::string& what)
  {
    try
    {
      f();
    }
    catch (const std::runtime_error&)
    {
      return;
    }
    throw std::runtime_error("FAILED (no exception): " + what);
  }

  std::string sequence(std::size_t i) { return "PEPTIDE" + std::to_string(i) + "K"; }

  /// A length-delimited protobuf field: number @p n with the bytes @p v.
  std::string field(unsigned n, const std::string& v)
  {
    std::string out;
    for (std::uint64_t x : {std::uint64_t(n) << 3 | 2, std::uint64_t(v.size())})
    {
      for (; x >= 0x80; x >>= 7) out.push_back(static_cast<char>(x | 0x80));
      out.push_back(static_cast<char>(x));
    }
    return out + v;
  }
  /// A protobuf string pair (StringStringEntryProto: key 1, value 2), value first if @p value_first.
  std::string pair(const std::string& key, const std::string& value, bool value_first = false)
  {
    return value_first ? field(2, value) + field(1, key) : field(1, key) + field(2, value);
  }

  float rtOf(std::size_t i) { return 0.001f * static_cast<float>(i) + 0.25f; }

  /// A predictMS2() row set for 9 residues: apex 1, values down to below 1e-4 (set to 0 as PeptDeep does), mod-loss
  /// channels set (the store does not keep them).
  std::vector<float> ms2Of(std::size_t i)
  {
    std::vector<float> v(8 * 8, 0.0f);
    for (std::size_t r = 0; r < 8; ++r)
      for (std::size_t c = 0; c < 8; ++c)
      {
        const float x = std::pow(10.0f, -0.6f * static_cast<float>((r * 8 + c + i) % 9));
        v[r * 8 + c] = x < 1e-4f ? 0.0f : x;
      }
    v[i % 64 / 8 * 8] = 1.0f;
    return v;
  }

  /// The segments below @p dir (also in subdirectories).
  std::size_t countSegments(const std::string& dir)
  {
    std::size_t n = 0;
    std::error_code ec;
    for (const auto& e : fs::recursive_directory_iterator(dir, ec))
      if (e.path().extension() == ".odps") ++n;
    return n;
  }

  /// Scalar fetch of the inputs [first, last); returns the number predicted, checks all values.
  std::size_t fetchRT(const std::string& root, const S::Namespace& ns, std::size_t first, std::size_t last, std::string& log)
  {
    std::size_t predicted = 0;
    const std::size_t n = last - first;
    std::vector<float> got(n, -1.0f);
    S::fetchScalar(
      root, S::RT, ns, n, 7, 2, [&](std::size_t i) { return S::key(sequence(first + i)); },
      [&](const std::vector<std::size_t>& idx) {
        predicted += idx.size();
        std::vector<float> out;
        for (const auto i : idx) out.push_back(rtOf(first + i));
        return out;
      },
      [&](std::size_t i, float v) { got[i] = v; }, [&](const std::string& l) { log += l + '\n'; });
    for (std::size_t i = 0; i < n; ++i) require(got[i] == rtOf(first + i), "RT value " + std::to_string(first + i));
    return predicted;
  }
}

int main(int argc, char** argv)
{
  try
  {
    // a new child of the given directory: the test deletes only this child, also when a check fails
    const fs::path parent = argc > 1 ? fs::path(argv[1]) : fs::temp_directory_path();
    fs::create_directories(parent);
    const fs::path dir = parent / ("OpenDIAPredictionStore_test-" + S::uniqueName());
    if (!fs::create_directory(dir)) throw std::runtime_error("cannot create a new " + dir.string());
    struct Cleanup
    {
      fs::path dir;
      ~Cleanup()
      {
        std::error_code ec;
        fs::remove_all(S::fsPath(dir), ec);  // the long store paths below need the extended-length form on Windows
      }
    } cleanup{dir};
    const auto model = [&](const std::string& name, const std::string& bytes) {
      std::ofstream((dir / name).string(), std::ios::binary) << bytes;
      return S::namespaceOf((dir / name).string());
    };
    // ModelProto with only producer_name (field 2)
    const S::Namespace ns = model("model_a.onnx", field(2, "weights a")), other = model("model_b.onnx", field(2, "weights b"));
    require(ns.id != other.id, "namespaces of other model bytes differ");
    require(S::namespaceOf((dir / "model_a.onnx").string()).id == ns.id, "the namespace is stable");

    // External data: the bytes of the files that the model names (TensorProto.external_data "location") are part of
    // the namespace; a missing file is an error. A "location" in other string pairs (metadata_props) is not a file.
    {
      // ModelProto: graph 7 (GraphProto: node 1, initializer 5), metadata_props 14; TensorProto: external_data 13;
      // NodeProto: attribute 5 (AttributeProto: t 5)
      const std::string initializer = field(5, field(1, "W") + field(13, pair("location", "weights.bin")) + field(13, pair("offset", "0")));
      const std::string constant = field(1, field(5, field(5, field(13, pair("location", "const.bin", true)))));
      const std::string graph = field(7, constant + initializer) + field(14, pair("location", "lab"));
      require(S::externalData(graph) == std::vector<std::string>{"const.bin", "weights.bin"}, "external data locations");
      require_throws([] { S::externalData("not a protobuf \xff"); }, "a model that is not a protobuf");
      fs::create_directories(dir / "ext");
      std::ofstream((dir / "ext" / "const.bin").string(), std::ios::binary) << "constant";
      std::ofstream((dir / "ext" / "model.onnx").string(), std::ios::binary) << graph;
      require_throws([&] { S::namespaceOf((dir / "ext" / "model.onnx").string()); }, "a missing external data file");
      std::ofstream((dir / "ext" / "weights.bin").string(), std::ios::binary) << "weights 1";
      const auto one = S::namespaceOf((dir / "ext" / "model.onnx").string());
      std::ofstream((dir / "ext" / "weights.bin").string(), std::ios::binary) << "weights 2";
      require(S::namespaceOf((dir / "ext" / "model.onnx").string()).id != one.id, "other external weights, other namespace");
      require_throws([&] { S::namespaceOf((dir / "missing.onnx").string()); }, "a missing model");
    }
    // Paths: the extended-length form of Windows (string operations only, checked on every platform).
    {
      require(S::extendedLengthForm(std::string("C:\\a\\b")) == "\\\\?\\C:\\a\\b", "drive path");
      require(S::extendedLengthForm(std::string("d:\\")) == "\\\\?\\d:\\", "drive root");
      require(S::extendedLengthForm(std::string("\\\\server\\share\\x")) == "\\\\?\\UNC\\server\\share\\x", "network path");
      require(S::extendedLengthForm(std::string("\\\\?\\C:\\a")) == "\\\\?\\C:\\a", "extended path unchanged");
      require(S::extendedLengthForm(std::string("\\\\?\\UNC\\s\\h")) == "\\\\?\\UNC\\s\\h", "extended network path unchanged");
      require(S::extendedLengthForm(std::string("\\\\.\\pipe\\x")) == "\\\\.\\pipe\\x", "device path unchanged");
      require(S::extendedLengthForm(std::string("\\\\.\\pipe/x")) == "\\\\.\\pipe/x", "device path unchanged (Windows normalizes it)");
      require(S::extendedLengthForm(std::string("\\\\?\\C:\\store/v1//ns\\\\rt/")) == "\\\\?\\C:\\store\\v1\\ns\\rt\\",
              "extended path with store components: backslashes, no repeated separators");
      require(S::extendedLengthForm(std::wstring(L"\\\\?\\UNC\\s\\h/v1")) == L"\\\\?\\UNC\\s\\h\\v1", "wide extended network path");
      require(S::extendedLengthForm(std::string("c:\\x/y//z")) == "\\\\?\\c:\\x\\y\\z", "drive path with / and repeated separators");
      require(S::extendedLengthForm(std::string("C:/a")) == "\\\\?\\C:\\a", "drive path with /");
      require(S::extendedLengthForm(std::string("//srv/sh/x")) == "\\\\?\\UNC\\srv\\sh\\x", "network path with /");
      require(S::extendedLengthForm(std::string("\\\\?\\c:/")) == "\\\\?\\c:\\", "extended drive root with /");
      require(S::extendedLengthForm(std::string("//?/C:/a")) == "\\\\?\\C:\\a", "extended path written with /");
      require(S::extendedLengthForm(std::string("\\\\?\\C:\\a\\..\\b")) == "\\\\?\\C:\\a\\..\\b", ". and .. are kept");
      for (const std::string p : {"", "/home/u/store", "rel\\x", "C:rel", "\\a", "\\\\", "1:\\a", "//./pipe/x"})
        require(S::extendedLengthForm(p) == p, "not an absolute Windows path, unchanged: " + p);
      require(S::extendedLengthForm(std::wstring(L"C:\\a")) == L"\\\\?\\C:\\a", "wide drive path");
      require(S::extendedLengthForm(std::wstring(L"\\\\srv\\s")) == L"\\\\?\\UNC\\srv\\s", "wide network path");
#ifdef _WIN32
      require(S::fsPath(std::string("C:/a/./b/../c")).native() == L"\\\\?\\C:\\a\\c", "fsPath: absolute, normal, extended");
      const auto rel = S::fsPath(std::string("rel/x"));
      require(rel.native().rfind(L"\\\\?\\", 0) == 0 && rel.filename() == "x", "fsPath: a relative path is made absolute");
      require(S::fsPath(S::fsPath(std::string("C:/a"))) == S::fsPath(std::string("C:/a")), "fsPath is idempotent");
      require(S::fsPath(std::string("\\\\?\\C:\\store/v1/rt")).native() == L"\\\\?\\C:\\store\\v1\\rt", "fsPath: extended root with / components");
#else
      for (const std::string p : {"/a/./b/../c", "rel/x", ""}) require(S::fsPath(p) == fs::path(p), "fsPath unchanged: " + p);
#endif
    }

    require(S::jsonString("C:\\m \"q\"\n") == "\"C:\\\\m \\\"q\\\"\\u000a\"", "JSON string escaping");

    // 16-bit MS2 code: at most 7e-5 relative error, apex exact, zeros stay zero, mod-loss channels dropped.
    for (std::size_t i = 0; i < 64; ++i)
    {
      const auto in = ms2Of(i);
      const auto out = S::MS2Entry::fromPrediction(in).values();
      require(out.size() == in.size(), "MS2 size");
      for (std::size_t s = 0; s < in.size(); ++s)
      {
        if (s % 8 >= 4 || in[s] == 0.0f) require(out[s] == 0.0f, "MS2 zero or mod-loss channel");
        else if (in[s] == 1.0f) require(out[s] == 1.0f, "MS2 apex exact");
        else require(std::abs(out[s] / in[s] - 1.0f) <= 7.1e-5f, "MS2 relative error");
      }
    }

    // No store: everything is predicted, nothing is written.
    std::string log;
    require(fetchRT("", ns, 0, 50, log) == 50 && fetchRT("", ns, 0, 50, log) == 50, "no store predicts all");

    // Scalar: ten runs with new inputs each give ten segments; the store compacts them (at most MAX_SEGMENTS remain).
    const std::string root = (dir / "store").string(), rt_dir = root + "/v1/" + S::hex(ns.id) + "/rt";
    for (std::size_t r = 0; r < 10; ++r) require(fetchRT(root, ns, r * 100, r * 100 + 100, log) == 100, "cold run " + std::to_string(r));
    require(log.find("compacted") != std::string::npos, "compaction ran:\n" + log);
    require(S::listSegments(rt_dir).size() <= S::MAX_SEGMENTS, "segments after compaction");
    require(countSegments(rt_dir + "/trash") > 0, "compaction keeps its inputs in the trash for a day");
    require(fs::is_regular_file(root + "/v1/.locks/" + S::hex(ns.id) + "-rt.lock"), "the lock file is outside the namespace");
    require(fetchRT(root, ns, 0, 1000, log) == 0, "a full store predicts nothing");
    require(fetchRT(root, ns, 950, 1050, log) == 50, "only missing inputs are predicted");
    require(fs::exists(root + "/v1/" + S::hex(ns.id) + "/NAMESPACE.json") && fs::exists(root + "/v1/" + S::hex(ns.id) + "/last_used"),
            "NAMESPACE.json and last_used");

    // A damaged segment is skipped and its inputs are predicted again.
    {
      std::string damaged;
      for (const auto& e : fs::directory_iterator(rt_dir))
        if (e.path().extension() == ".odps") damaged = e.path().string();
      const auto size = fs::file_size(damaged);
      fs::resize_file(damaged, size - 1);
      std::string l;
      require(fetchRT(root, ns, 0, 1050, l) > 0, "inputs of a damaged segment are predicted");
      require(l.find("skipping") != std::string::npos, "a damaged segment is reported:\n" + l);
    }

    // MS2: a cold session predicts and writes, a warm one predicts nothing and gives the same values.
    std::vector<std::vector<float>> cold;
    for (int pass = 0; pass < 2; ++pass)
    {
      std::size_t predicted = 0;
      S::MS2Store store(root, ns, 2, [&](const std::string& l) { log += l + '\n'; });
      const auto out = store.fetch(
        300, [](std::size_t i) { return S::key(sequence(i), 2, 30.0f, 0); },
        [&](const std::vector<std::size_t>& idx) {
          predicted += idx.size();
          std::vector<std::vector<float>> p;
          for (const auto i : idx) p.push_back(ms2Of(i));
          return p;
        });
      store.flush();
      require(predicted == (pass == 0 ? 300u : 0u), "MS2 pass " + std::to_string(pass) + " predicted " + std::to_string(predicted));
      for (std::size_t i = 0; i < out.size(); ++i) require(out[i] == S::MS2Entry::fromPrediction(ms2Of(i)).values(), "MS2 decoded values");
      if (pass == 0) cold = out;
      else require(out == cold, "MS2 warm = cold");
    }

    // A damaged MS2 block (zstd checksum) is predicted again, with the same values.
    {
      const std::string ms2_dir = root + "/v1/" + S::hex(ns.id) + "/ms2";
      for (const auto& e : fs::directory_iterator(ms2_dir))
        if (e.path().extension() == ".odps")
        {
          std::fstream f(e.path().string(), std::ios::in | std::ios::out | std::ios::binary);
          f.seekg(-5, std::ios::end);
          const char damaged = static_cast<char>(f.get() ^ 0x01);  // always another byte
          f.seekp(-5, std::ios::end);
          f.put(damaged);
        }
      std::size_t predicted = 0;
      std::string l;
      S::MS2Store store(root, ns, 2, [&](const std::string& x) { l += x + '\n'; });
      const auto out = store.fetch(
        300, [](std::size_t i) { return S::key(sequence(i), 2, 30.0f, 0); },
        [&](const std::vector<std::size_t>& idx) {
          predicted += idx.size();
          std::vector<std::vector<float>> p;
          for (const auto i : idx) p.push_back(ms2Of(i));
          return p;
        });
      require(predicted == 300 && out == cold, "a damaged MS2 block is predicted again");
      require(l.find("WARNING: prediction store: damaged MS2 block") != std::string::npos, "a damaged block is reported:\n" + l);
    }
    // the next session reads the copy that was predicted again (newest segment first), and predicts nothing
    {
      S::MS2Store store(root, ns, 2, [&](const std::string& x) { log += x + '\n'; });
      const auto out = store.fetch(
        300, [](std::size_t i) { return S::key(sequence(i), 2, 30.0f, 0); },
        [](const std::vector<std::size_t>&) -> std::vector<std::vector<float>> { throw std::runtime_error("FAILED: predicted again"); });
      require(out == cold, "the repaired MS2 values");
    }

    // maintain(): retired segments are deleted a day after their move to the trash.
    {
      const std::string trash = rt_dir + "/trash";
      std::ofstream(trash + "/old.odps") << "x";
      std::ofstream(trash + "/new.odps") << "x";
      fs::last_write_time(trash + "/old.odps", fs::file_time_type::clock::now() - std::chrono::hours(25));
      S::maintain(root, ns, [&](const std::string& l) { log += l + '\n'; });
      require(!fs::exists(trash + "/old.odps") && fs::exists(trash + "/new.odps"), "the trash after a day");
    }

    // maintain(): over the cap, the least recently used other namespace goes to the trash, never the one in use.
    require(fetchRT(root, other, 0, 100, log) == 100, "second namespace");
    fs::create_directories(root + "/v1/my-notes");
    S::maintain(root, other, [&](const std::string& l) { log += l + '\n'; }, 1);
    require(fs::exists(root + "/v1/my-notes"), "upkeep moves only namespace directories");
    require(!fs::exists(root + "/v1/" + S::hex(ns.id)), "the least recently used namespace is removed");
    require(fs::exists(root + "/v1/" + S::hex(other.id)), "the namespace in use stays");
    require(fs::exists(root + "/v1/.trash"), "removed namespaces go to the trash");

    // A store root so deep that its file paths are over MAX_PATH (260 characters): writes (temporary file and rename),
    // mapped reads, compaction (file lock, merged segment, trash), MS2 and upkeep. On Windows these paths only work in
    // the extended-length form (fsPath()) where long paths are not enabled; the checks here use fsPath() for that, too.
    {
      std::string deep = (dir / "deep").string();
      for (char c : {'a', 'b', 'c'}) deep += "/" + std::string(100, c);  // components below the 255-character limit
      const std::string deep_rt = deep + "/v1/" + S::hex(ns.id) + "/rt";
      require((deep_rt + "/seg-" + S::uniqueName() + ".odps").size() > 300, "the deep store paths are over MAX_PATH");
      std::string l;
      for (std::size_t r = 0; r < 10; ++r) require(fetchRT(deep, ns, r * 10, r * 10 + 10, l) == 10, "deep cold run " + std::to_string(r));
      require(l.find("WARNING") == std::string::npos, "deep store without warnings:\n" + l);
      require(l.find("compacted") != std::string::npos, "deep store compaction ran:\n" + l);
      require(!S::listSegments(deep_rt).empty() && S::listSegments(deep_rt).size() <= S::MAX_SEGMENTS, "deep store segments");
      require(fs::is_regular_file(S::fsPath(deep + "/v1/.locks/" + S::hex(ns.id) + "-rt.lock")), "deep store lock file");
      require(fs::exists(S::fsPath(deep + "/v1/" + S::hex(ns.id) + "/NAMESPACE.json")), "deep store NAMESPACE.json");
      require(fetchRT(deep, ns, 0, 100, l) == 0, "a full deep store predicts nothing");
      {
        // a model with an external data file below the deep directory: the same namespace as the same bytes elsewhere
        const std::string initializer = field(5, field(1, "W") + field(13, pair("location", "w.bin")));
        const std::string bytes = field(7, initializer);
        const std::string deep_model = deep + "/model/model.onnx", flat_model = (dir / "flat_model.onnx").string();
        S::mkdirs(deep + "/model");
        std::ofstream(S::fsPath(deep_model), std::ios::binary) << bytes;
        std::ofstream(S::fsPath(deep + "/model/w.bin"), std::ios::binary) << "weights";
        std::ofstream(S::fsPath(flat_model), std::ios::binary) << bytes;
        std::ofstream(S::fsPath((dir / "w.bin").string()), std::ios::binary) << "weights";
        require(S::namespaceOf(deep_model).id == S::namespaceOf(flat_model).id, "a model below a deep directory");
      }
      for (int pass = 0; pass < 2; ++pass)
      {
        std::size_t predicted = 0;
        S::MS2Store store(deep, ns, 2, [&](const std::string& x) { l += x + '\n'; });
        const auto out = store.fetch(
          50, [](std::size_t i) { return S::key(sequence(i), 2, 30.0f, 0); },
          [&](const std::vector<std::size_t>& idx) {
            predicted += idx.size();
            std::vector<std::vector<float>> p;
            for (const auto i : idx) p.push_back(ms2Of(i));
            return p;
          });
        store.flush();
        require(predicted == (pass == 0 ? 50u : 0u), "deep MS2 pass " + std::to_string(pass));
        for (std::size_t i = 0; i < out.size(); ++i) require(out[i] == S::MS2Entry::fromPrediction(ms2Of(i)).values(), "deep MS2 values");
      }
      require(l.find("WARNING") == std::string::npos, "deep store MS2 without warnings:\n" + l);

      // the same store through a root in the extended-length form (on Windows \\?\...; elsewhere the same path), to
      // which the store appends its components with /: reads what is there, writes new segments, compacts
      const std::string extended = OpenMS::from_path(S::fsPath(deep));
      require(fetchRT(extended, ns, 0, 100, l) == 0, "an extended root reads the deep store");
      for (std::size_t r = 0; r < 10; ++r)
        require(fetchRT(extended, ns, 1000 + r * 10, 1010 + r * 10, l) == 10, "extended root cold run " + std::to_string(r));
      require(fetchRT(deep, ns, 1000, 1100, l) == 0, "what an extended root wrote is in the deep store");
      require(l.find("WARNING") == std::string::npos, "extended root without warnings:\n" + l);
      require(S::listSegments(deep_rt).size() <= S::MAX_SEGMENTS, "extended root: compacted");
    }

#ifdef _WIN32
    // Network path: a store below the administrative share of the drive of the scratch directory
    // (\\localhost\C$\...), which fsPath() turns into \\?\UNC\localhost\C$\.... Skipped where the share is not available.
    {
      const fs::path abs = fs::absolute(dir);
      const std::wstring drive = abs.root_name().native();  // e.g. L"C:"
      if (drive.size() == 2 && drive[1] == L':')
      {
        const std::wstring share = L"\\\\localhost\\" + std::wstring(1, drive[0]) + L"$";
        std::error_code ec;
        if (fs::is_directory(fs::path(share + L"\\"), ec))
        {
          const std::string unc = OpenMS::from_path(fs::path(share) / abs.relative_path()) + "/unc/store";
          std::string l;
          for (std::size_t r = 0; r < 10; ++r) require(fetchRT(unc, ns, r * 10, r * 10 + 10, l) == 10, "network path cold run " + std::to_string(r));
          require(fetchRT(unc, ns, 0, 100, l) == 0, "a full store below a network path predicts nothing");
          require(l.find("WARNING") == std::string::npos && l.find("compacted") != std::string::npos, "network path store:\n" + l);
          std::cout << "PredictionStore_test: store below " << unc << " checked\n";
        }
        else std::cout << "PredictionStore_test: no " << OpenMS::from_path(fs::path(share)) << ", network path store not checked\n";
      }
    }
    // Which case the deep-path checks covered: with long paths enabled (registry value LongPathsEnabled, and the
    // longPathAware manifest that this test embeds), Windows takes long paths also without the extended-length form.
    {
      using Fn = BOOLEAN(NTAPI*)();
      const auto fn = reinterpret_cast<Fn>(reinterpret_cast<void*>(::GetProcAddress(::GetModuleHandleW(L"ntdll.dll"), "RtlAreLongPathsEnabled")));
      std::cout << "PredictionStore_test: long paths enabled in this process: " << (fn ? (fn() ? "yes" : "no") : "unknown") << '\n';
    }
#endif

    std::cout << "PredictionStore_test: all checks passed\n";
    return 0;
  }
  catch (const std::exception& e)
  {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
