// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------
//
// PredictionStore.h: a shared store of PeptDeep predictions.
//
// Layout: <root>/v1/<namespace>/<kind>/seg-*.odps, namespace = XXH3-128 of (model bytes, the bytes of its external
// data files, encoder version, numerics). A segment is immutable: written to a temporary file, then renamed in
// (atomic, also on NFS). Readers take no lock and read the newest segment first. Compaction (more than MAX_SEGMENTS
// segments) merges all segments of a kind under a file lock (<root>/v1/.locks) and moves the inputs to a new
// directory in trash/ (deleted a day after the move: another node may still read them).
//
// Values: RT and CCS one float32 (lossless). MS2 the channels 0-3 (b z1, b z2, y z1, y z2) of predictMS2(), values in
// [1e-4, 1] as 16-bit log codes (see MS2 below; channels 4-7 are not stored), in zstd blocks of 4096 entries. A run
// uses the decoded value also for what it predicts itself, so results do not depend on what the store held.
//
// Paths: the store takes UTF-8 paths and hands them to the file system through fsPath(). On Windows that is the
// extended-length form (\\?\C:\...), so a deep store directory works also where the system has no long path support.
//
// Log lines: failures start with "WARNING: " (shown at the default log level), statistics do not.
#pragma once

#define XXH_INLINE_ALL
#include <xxhash/xxhash.h>  // vendored, extern/xxhash
#include <OpenMS/SYSTEM/PathUtils.h>
#include <zstd.h>

#include <boost/interprocess/file_mapping.hpp>
#include <boost/interprocess/sync/file_lock.hpp>
#include <boost/interprocess/mapped_region.hpp>

#include <algorithm>
#include <atomic>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <map>
#include <memory>
#include <new>
#include <stdexcept>
#include <string>
#include <vector>
#ifdef _WIN32
#include <process.h>
#else
#include <unistd.h>
#endif

namespace OpenMS::OpenDIA::PredStore
{
  /// Bump when the input encoding or output post-processing of the PeptDeep classes changes.
  constexpr const char* ENCODER_VERSION = "openms-peptdeep-1";
  constexpr std::uint64_t MAGIC = 0x3130474553504f44ULL;  // "DOPSEG01"
  constexpr std::size_t MAX_SEGMENTS = 8, MS2_BLOCK = 4096;
  enum Kind : std::uint32_t { RT = 1, CCS = 2, MS2 = 3 };
  inline const char* kindName(Kind k) { return k == RT ? "rt" : k == CCS ? "ccs" : "ms2"; }

  struct Key
  {
    std::uint64_t hi = 0, lo = 0;
    auto operator<=>(const Key&) const = default;
  };
  inline Key hashBytes(const void* p, std::size_t n)
  {
    const XXH128_hash_t h = XXH3_128bits(p, n);
    return {h.high64, h.low64};
  }
  /// The key of a model input: the sequence as the encoder reads it (AASequence::toString()), then the charge (CCS,
  /// MS2), NCE bits and instrument index (MS2).
  inline Key key(const std::string& sequence, int charge = 0, float nce = 0.0f, std::int64_t instrument = -1)
  {
    std::string b = sequence;
    b.push_back('\0');
    b.push_back(static_cast<char>(charge));
    const std::uint32_t nb = std::bit_cast<std::uint32_t>(nce);
    b.append(reinterpret_cast<const char*>(&nb), 4);
    b.append(reinterpret_cast<const char*>(&instrument), 8);
    return hashBytes(b.data(), b.size());
  }

  inline std::string hex(const Key& k)
  {
    char s[33];
    std::snprintf(s, sizeof(s), "%016llx%016llx", static_cast<unsigned long long>(k.hi), static_cast<unsigned long long>(k.lo));
    return s;
  }
  /// The namespace of a model: XXH3-128 of its bytes, the encoder version and the numerics class ("cpu-fp32").
  struct Namespace
  {
    Key id;
    std::string model, numerics;
  };

  /// The external data files of an ONNX model (ModelProto bytes): the "location" values of TensorProto.external_data
  /// (paths relative to the model's directory), sorted and unique. Only tensors count: the initializers and sparse
  /// initializers of the graphs, and the tensor attributes of the nodes, also in subgraphs and functions. Other string
  /// pairs (e.g. metadata_props) do not. @throws std::runtime_error if @p b is not a valid protobuf
  inline std::vector<std::string> externalData(const std::string& b)
  {
    struct Field
    {
      std::uint64_t number;
      std::size_t from, to;  // a length-delimited value: [from, to)
    };
    const auto bad = [] { return std::runtime_error("cannot read the ONNX model (protobuf)"); };
    const auto varint = [&](std::size_t& q, std::size_t end)
    {
      std::uint64_t v = 0;
      for (int shift = 0; shift < 64; shift += 7)
      {
        if (q >= end) throw bad();
        const auto c = static_cast<unsigned char>(b[q++]);
        v |= std::uint64_t(c & 0x7f) << shift;
        if (!(c & 0x80)) return v;
      }
      throw bad();
    };
    // the length-delimited fields of the message [from, to)
    const auto fields = [&](std::size_t from, std::size_t to)
    {
      std::vector<Field> out;
      for (std::size_t q = from; q < to;)
      {
        const std::uint64_t tag = varint(q, to);
        switch (tag & 7)
        {
          case 0: varint(q, to); break;
          case 1: if (to - q < 8) throw bad(); q += 8; break;
          case 5: if (to - q < 4) throw bad(); q += 4; break;
          case 2:
          {
            const std::uint64_t n = varint(q, to);
            if (n > to - q) throw bad();
            out.push_back({tag >> 3, q, q + static_cast<std::size_t>(n)}), q += static_cast<std::size_t>(n);
            break;
          }
          default: throw bad();
        }
      }
      return out;
    };
    std::vector<std::string> locations;
    const auto tensor = [&](const Field& t)  // TensorProto: external_data = 13 (key 1, value 2)
    {
      for (const auto& e : fields(t.from, t.to))
        if (e.number == 13)
        {
          std::string key, value;
          for (const auto& kv : fields(e.from, e.to))
            if (kv.number == 1) key = b.substr(kv.from, kv.to - kv.from);
            else if (kv.number == 2) value = b.substr(kv.from, kv.to - kv.from);
          if (key == "location" && !value.empty()) locations.push_back(value);
        }
    };
    const auto sparse = [&](const Field& t)  // SparseTensorProto: values = 1, indices = 2
    {
      for (const auto& f : fields(t.from, t.to))
        if (f.number == 1 || f.number == 2) tensor(f);
    };
    std::function<void(const Field&)> graph, node;
    node = [&](const Field& n)  // NodeProto: attribute = 5; AttributeProto: t 5, g 6, tensors 10, graphs 11, sparse 22, 23
    {
      for (const auto& a : fields(n.from, n.to))
        if (a.number == 5)
          for (const auto& f : fields(a.from, a.to))
            if (f.number == 5 || f.number == 10) tensor(f);
            else if (f.number == 6 || f.number == 11) graph(f);
            else if (f.number == 22 || f.number == 23) sparse(f);
    };
    graph = [&](const Field& g)  // GraphProto: node = 1, initializer = 5, sparse_initializer = 15
    {
      for (const auto& f : fields(g.from, g.to))
        if (f.number == 1) node(f);
        else if (f.number == 5) tensor(f);
        else if (f.number == 15) sparse(f);
    };
    for (const auto& f : fields(0, b.size()))  // ModelProto: graph = 7, functions = 25 (FunctionProto: node = 7)
      if (f.number == 7) graph(f);
      else if (f.number == 25)
        for (const auto& n : fields(f.from, f.to))
          if (n.number == 7) node(n);
    std::sort(locations.begin(), locations.end());
    locations.erase(std::unique(locations.begin(), locations.end()), locations.end());
    return locations;
  }

  /// @p path, an absolute Windows path, in the extended-length form: `\\?\C:\dir`, or `\\?\UNC\server\share\dir` for
  /// a network path (`\\server\share\dir`). Windows hands a path in that form to the file system unchanged, so it may
  /// be longer than MAX_PATH (260 characters) also where long paths are not enabled (registry value LongPathsEnabled,
  /// off by default). For the same reason Windows does not translate `/` in it: in every form, `/` becomes `\` and
  /// repeated separators are collapsed (the store appends its components with `/`). `.` and `..` are kept: fsPath()
  /// removes them before, for a path that is not in the extended-length form yet. A path already in that form keeps
  /// its prefix (`\\?\` or `//?/`). A device path (`\\.\` prefix, which Windows normalizes itself) and a path that is
  /// not an absolute Windows path (`C:dir`, `\dir`, `/home/dir`) are returned unchanged. Only string operations
  /// (std::string or std::wstring), on every platform.
  template <class Str>
  Str extendedLengthForm(const Str& path)
  {
    using C = typename Str::value_type;
    const auto ascii = [](const char* a) {
      Str out;
      for (; *a; ++a) out.push_back(static_cast<C>(*a));
      return out;
    };
    const auto at = [&](std::size_t i, char c) { return i < path.size() && path[i] == static_cast<C>(c); };
    const auto sep = [&](std::size_t i) { return at(i, '\\') || at(i, '/'); };
    Str out;
    std::size_t rest = 0;  // the part after the prefix, with its separators normalized
    if (sep(0) && sep(1) && at(2, '.') && sep(3)) return path;  // a device path
    if (sep(0) && sep(1) && at(2, '?') && sep(3)) out = ascii("\\\\?\\"), rest = 4;
    else if (sep(0) && sep(1) && path.size() > 2 && !sep(2)) out = ascii("\\\\?\\UNC\\"), rest = 2;
    else
    {
      const C d = path.empty() ? C(0) : path[0];
      const bool drive = (d >= static_cast<C>('A') && d <= static_cast<C>('Z')) || (d >= static_cast<C>('a') && d <= static_cast<C>('z'));
      if (!drive || !at(1, ':') || !sep(2)) return path;
      out = ascii("\\\\?\\");
    }
    for (std::size_t i = rest; i < path.size(); ++i)
    {
      const C c = path[i] == static_cast<C>('/') ? static_cast<C>('\\') : path[i];
      if (c != static_cast<C>('\\') || out.back() != static_cast<C>('\\')) out.push_back(c);
    }
    return out;
  }
  /// The path the store hands to the file system for @p p. On Windows: made absolute (a relative @p p against the
  /// working directory), without . and .., with backslashes, in the extended-length form (see extendedLengthForm()).
  /// Elsewhere: @p p.
  inline std::filesystem::path fsPath(const std::filesystem::path& p)
  {
#ifdef _WIN32
    const std::wstring& s = p.native();
    if (s.empty()) return p;
    const auto sep = [&](std::size_t i) { return i < s.size() && (s[i] == L'\\' || s[i] == L'/'); };
    if (sep(0) && sep(1) && (s.size() > 2 && (s[2] == L'?' || s[2] == L'.')) && sep(3))
      return std::filesystem::path(extendedLengthForm(s));  // extended (separators only) or a device path (unchanged)
    std::error_code ec;
    const std::filesystem::path a = std::filesystem::absolute(p, ec);  // GetFullPathNameW: no MAX_PATH limit
    if (ec) return p;
    return std::filesystem::path(extendedLengthForm(a.lexically_normal().native()));
#else
    return p;
#endif
  }
  /// fsPath() for the UTF-8 path @p p (see OpenMS::to_path()).
  inline std::filesystem::path fsPath(const std::string& p) { return fsPath(OpenMS::to_path(p)); }
  inline std::filesystem::path fsPath(const char* p) { return fsPath(std::string(p)); }
  /// std::fopen() of @p p (a path as fsPath() gives it): on Windows through the UTF-16 name (_wfopen).
  inline std::FILE* openFile(const std::filesystem::path& p, const char* mode)
  {
#ifdef _WIN32
    const std::wstring wide_mode(mode, mode + std::strlen(mode));  // mode strings are ASCII
    return ::_wfopen(p.c_str(), wide_mode.c_str());
#else
    return std::fopen(p.c_str(), mode);
#endif
  }
  /// Adds the bytes of @p path to @p st; throws if @p path cannot be read to its end.
  inline void hashFile(XXH3_state_t* st, const std::string& path)
  {
    std::ifstream in(fsPath(path), std::ios::binary);
    if (!in) throw std::runtime_error("cannot read " + path);
    std::vector<char> buf(1 << 20);
    while (in.read(buf.data(), static_cast<std::streamsize>(buf.size())) || in.gcount() > 0)
      XXH3_128bits_update(st, buf.data(), static_cast<std::size_t>(in.gcount()));
    if (in.bad() || !in.eof()) throw std::runtime_error("cannot read " + path);
  }

  /// The namespace of the model at @p model_path. Its external data files (ONNX initializers in other files) are part
  /// of it, so two models with the same graph and other weights never share predictions.
  /// @throws std::runtime_error if the model or one of its external data files cannot be read
  inline Namespace namespaceOf(const std::string& model_path, const std::string& numerics = "cpu-fp32")
  {
    std::ifstream in(fsPath(model_path), std::ios::binary | std::ios::ate);
    if (!in) throw std::runtime_error("cannot read model " + model_path);
    std::string bytes(static_cast<std::size_t>(in.tellg()), '\0');
    in.seekg(0);
    if (!in.read(bytes.data(), static_cast<std::streamsize>(bytes.size()))) throw std::runtime_error("cannot read model " + model_path);
    XXH3_state_t* st = XXH3_createState();
    XXH3_128bits_reset(st);
    XXH3_128bits_update(st, bytes.data(), bytes.size());
    try
    {
      const std::filesystem::path dir = OpenMS::to_path(model_path).parent_path();
      for (const std::string& location : externalData(bytes))
      {
        const std::string name = std::string("\0", 1) + location + '\0';
        XXH3_128bits_update(st, name.data(), name.size());
        hashFile(st, OpenMS::from_path(dir / OpenMS::to_path(location)));
      }
    }
    catch (...)
    {
      XXH3_freeState(st);
      throw;
    }
    const std::string tail = std::string("\0", 1) + ENCODER_VERSION + '\0' + numerics;
    XXH3_128bits_update(st, tail.data(), tail.size());
    const XXH128_hash_t h = XXH3_128bits_digest(st);
    XXH3_freeState(st);
    return {{h.high64, h.low64}, model_path, numerics};
  }

  // ---------------------------------------------------------------------------------------------------------------
  // MS2 values: 16-bit codes of ln(v) over [ln 1e-4, 0] (PeptDeepMS2Inference normalises to the apex and sets values
  // below 1e-4 to 0). Step 0.014 %, so at most 0.007 % relative error; the apex (1) is exact.
  namespace ms2code
  {
    constexpr double LMIN = -9.210340371976184;
    constexpr double TOP = 65535.0;
    inline std::uint16_t encode(float v)
    {
      return static_cast<std::uint16_t>(std::clamp(std::llround((std::log(double(v)) - LMIN) / -LMIN * TOP), 0LL, 65535LL));
    }
    inline float decode(std::uint16_t q) { return q == 65535 ? 1.0f : float(std::exp(LMIN + double(q) / TOP * -LMIN)); }
  }

  /// One MS2 entry: residues, then per cleavage row 4 bits (b z1, b z2, y z1, y z2 > 0), the codes of the set bits.
  struct MS2Entry
  {
    std::uint8_t residues = 0;
    std::vector<std::uint8_t> mask;
    std::vector<std::uint16_t> codes;
    static MS2Entry fromPrediction(const std::vector<float>& ms2)
    {
      MS2Entry e;
      const std::size_t rows = ms2.size() / 8;
      if (rows + 1 > 255) throw std::runtime_error("peptide too long for the MS2 store");
      e.residues = static_cast<std::uint8_t>(rows + 1);
      e.mask.assign((rows * 4 + 7) / 8, 0);
      for (std::size_t r = 0; r < rows; ++r)
        for (std::size_t c = 0; c < 4; ++c)
          if (const float v = ms2[r * 8 + c]; v > 0.0f)
            e.mask[(r * 4 + c) / 8] |= std::uint8_t(1u << ((r * 4 + c) % 8)), e.codes.push_back(ms2code::encode(v));
      return e;
    }
    /// The 8-channel layout of predictMS2() (channels 4-7 zero).
    std::vector<float> values() const
    {
      const std::size_t rows = residues ? residues - 1u : 0u;
      std::vector<float> v(rows * 8, 0.0f);
      std::size_t q = 0;
      for (std::size_t s = 0; s < rows * 4; ++s)
        if (mask[s / 8] >> (s % 8) & 1u) v[(s / 4) * 8 + s % 4] = ms2code::decode(codes[q++]);
      return v;
    }
  };

  // ---------------------------------------------------------------------------------------------------------------
  // Segment file (little endian): header (128 B), fanout (65537 x u32), keys (count x 16 B, sorted, unique), then
  // RT/CCS: values (count x f32); MS2: block offsets ((blocks + 1) x u64, into the blob) and the blob (one zstd frame
  // per MS2_BLOCK entries, with zstd's checksum). Block layout: residues (u8 each), masks, codes as two byte planes.
  struct Header
  {
    std::uint64_t magic = MAGIC;
    std::uint32_t version = 1, kind = 0;
    Key ns;
    std::uint64_t count = 0, off_fanout = 0, off_keys = 0, off_values = 0, off_blob = 0, blocks = 0, file_size = 0;
    std::uint64_t payload_hash = 0;  // XXH3-64 of [128, off_blob or file_size)
    std::uint8_t pad[128 - 8 - 8 - 16 - 64 - 8] = {};
    std::uint64_t header_hash = 0;   // XXH3-64 of the 120 bytes before
  };
  static_assert(sizeof(Header) == 128);

  inline std::vector<std::uint32_t> fanout(const std::vector<Key>& keys)
  {
    std::vector<std::uint32_t> f(65537, 0);
    std::size_t i = 0;
    for (std::size_t b = 0; b <= 65536; ++b)
    {
      while (i < keys.size() && (keys[i].hi >> 48) < b) ++i;
      f[b] = static_cast<std::uint32_t>(i);
    }
    return f;
  }

  inline std::vector<unsigned char> packBlock(const std::vector<const MS2Entry*>& es)
  {
    std::vector<unsigned char> b;
    std::size_t nc = 0;
    for (const auto* e : es) b.push_back(e->residues), nc += e->codes.size();
    for (const auto* e : es) b.insert(b.end(), e->mask.begin(), e->mask.end());
    const std::size_t base = b.size();
    b.resize(base + 2 * nc);
    std::size_t q = 0;
    for (const auto* e : es)
      for (const auto c : e->codes) b[base + q] = static_cast<unsigned char>(c), b[base + nc + q] = static_cast<unsigned char>(c >> 8), ++q;
    return b;
  }
  inline std::vector<MS2Entry> unpackBlock(const unsigned char* b, std::size_t size, std::size_t n)
  {
    if (n > size) throw std::runtime_error("corrupt MS2 block");
    std::vector<MS2Entry> es(n);
    std::size_t p = 0, nc = 0;
    for (auto& e : es) e.residues = b[p++];
    for (auto& e : es)
    {
      const std::size_t rows = e.residues ? e.residues - 1u : 0u, m = (rows * 4 + 7) / 8;
      if (m > size - p) throw std::runtime_error("corrupt MS2 block");
      e.mask.assign(b + p, b + p + m), p += m;
      std::size_t bits = 0;
      for (const auto x : e.mask) bits += static_cast<std::size_t>(std::popcount(x));
      e.codes.resize(bits), nc += bits;
    }
    if (nc > (size - p) / 2 || p + 2 * nc != size) throw std::runtime_error("corrupt MS2 block");
    std::size_t q = 0;
    for (auto& e : es)
      for (auto& c : e.codes) c = static_cast<std::uint16_t>(b[p + q] | (b[p + nc + q] << 8)), ++q;
    return es;
  }

  inline std::string hostname()
  {
#ifdef _WIN32
    const char* h = std::getenv("COMPUTERNAME");
    return h ? h : "host";
#else
    char h[256] = {};
    ::gethostname(h, sizeof(h) - 1);
    return h;
#endif
  }
  inline long processId()
  {
#ifdef _WIN32
    return static_cast<long>(::_getpid());
#else
    return static_cast<long>(::getpid());
#endif
  }
  inline std::string uniqueName()
  {
    static std::atomic<unsigned> seq{0};
    const auto ns = std::chrono::system_clock::now().time_since_epoch().count();
    return std::to_string(ns) + "-" + hostname() + "-" + std::to_string(processId()) + "-" + std::to_string(seq++);
  }
  /// Creates the directory @p path (UTF-8) and its parents. @throws std::runtime_error if it is not a directory then
  inline void mkdirs(const std::string& path)
  {
    std::error_code ec;
    const std::filesystem::path p = fsPath(path);
    std::filesystem::create_directories(p, ec);
    if (!std::filesystem::is_directory(p, ec)) throw std::runtime_error("cannot create " + path);
  }
  /// True if @p path exists and was last written more than @p seconds ago.
  inline bool olderThan(const std::filesystem::path& path, double seconds)
  {
    std::error_code ec;
    const auto t = std::filesystem::last_write_time(path, ec);
    return !ec && std::chrono::duration<double>(std::filesystem::file_time_type::clock::now() - t).count() > seconds;
  }
  /// Creates @p path (as fsPath() gives it) with @p text; false if it exists (exclusive create, also over NFS v3+) or
  /// cannot be written.
  inline bool createExclusive(const std::filesystem::path& path, const std::string& text)
  {
    std::FILE* f = openFile(path, "wbx");
    if (!f) return false;
    const bool ok = std::fwrite(text.data(), 1, text.size(), f) == text.size();
    if (std::fclose(f) == 0 && ok) return true;
    std::error_code ec;
    std::filesystem::remove(path, ec);  // no partial file: a later call tries again
    return false;
  }
  /// @p s as a JSON string (quoted, with \" \\ and control characters escaped).
  inline std::string jsonString(const std::string& s)
  {
    std::string out = "\"";
    for (const char c : s)
    {
      if (c == '"' || c == '\\') out += '\\', out += c;
      else if (static_cast<unsigned char>(c) < 0x20)
      {
        char u[7];
        std::snprintf(u, sizeof(u), "\\u%04x", static_cast<unsigned>(static_cast<unsigned char>(c)));
        out += u;
      }
      else out += c;
    }
    return out + '"';
  }
  /// The total size of the regular files below @p dir, without the directories named trash. Best effort:
  /// a file or directory that another process removes meanwhile does not count, and errors end the scan.
  inline std::uintmax_t treeSize(const std::filesystem::path& dir)
  {
    namespace fs = std::filesystem;
    std::uintmax_t total = 0;
    std::error_code ec;
    for (fs::recursive_directory_iterator it(dir, ec), end; !ec && it != end; it.increment(ec))
    {
      std::error_code fe;
      if (it->path().filename() == "trash") it.disable_recursion_pending();
      if (!it->is_regular_file(fe)) continue;
      const std::uintmax_t size = fs::file_size(it->path(), fe);
      if (!fe) total += size;
    }
    return total;
  }
  /// Removes the entries of the directory @p dir that were last written more than a day ago (best effort).
  inline void removeOld(const std::filesystem::path& dir)
  {
    namespace fs = std::filesystem;
    std::error_code ec;
    std::vector<fs::path> old;
    for (fs::directory_iterator it(dir, ec), end; !ec && it != end; it.increment(ec))
      if (olderThan(it->path(), 86400)) old.push_back(it->path());
    for (const auto& p : old) fs::remove_all(p, ec);
  }

  /// Writes a segment of @p keys (sorted, unique) and their values (scalar: @p f; MS2: @p e) atomically into @p dir;
  /// returns its path.
  inline std::string writeSegment(const std::string& dir, Kind kind, const Key& ns, const std::vector<Key>& keys,
                                  const std::vector<float>& f, const std::vector<const MS2Entry*>& e)
  {
    Header h;
    h.kind = kind, h.ns = ns, h.count = keys.size();
    const auto fan = fanout(keys);
    h.off_fanout = sizeof(Header);
    h.off_keys = h.off_fanout + fan.size() * 4;
    h.off_values = h.off_keys + keys.size() * sizeof(Key);
    std::vector<unsigned char> body(h.off_values - sizeof(Header));
    std::memcpy(body.data(), fan.data(), fan.size() * 4);
    std::memcpy(body.data() + fan.size() * 4, keys.data(), keys.size() * sizeof(Key));
    std::vector<std::vector<unsigned char>> frames;
    if (kind != MS2)
    {
      const auto* v = reinterpret_cast<const unsigned char*>(f.data());
      body.insert(body.end(), v, v + f.size() * 4);
      h.off_blob = h.file_size = sizeof(Header) + body.size();
    }
    else
    {
      h.blocks = (keys.size() + MS2_BLOCK - 1) / MS2_BLOCK;
      frames.resize(h.blocks);
      std::atomic<bool> failed{false};  // no exception may leave the parallel region
#pragma omp parallel for schedule(dynamic, 1)
      for (std::ptrdiff_t b = 0; b < static_cast<std::ptrdiff_t>(h.blocks); ++b)
      {
        try
        {
          const std::size_t first = static_cast<std::size_t>(b) * MS2_BLOCK;
          const std::vector<const MS2Entry*> part(e.begin() + first, e.begin() + std::min(e.size(), first + MS2_BLOCK));
          const auto raw = packBlock(part);
          auto& frame = frames[static_cast<std::size_t>(b)];
          const std::unique_ptr<ZSTD_CCtx, decltype(&ZSTD_freeCCtx)> cx(ZSTD_createCCtx(), &ZSTD_freeCCtx);
          if (!cx) throw std::bad_alloc();
          ZSTD_CCtx_setParameter(cx.get(), ZSTD_c_compressionLevel, 3);
          ZSTD_CCtx_setParameter(cx.get(), ZSTD_c_checksumFlag, 1);
          frame.resize(ZSTD_compressBound(raw.size()));
          const std::size_t n = ZSTD_compress2(cx.get(), frame.data(), frame.size(), raw.data(), raw.size());
          if (ZSTD_isError(n)) failed = true;
          else frame.resize(n);
        }
        catch (...)
        {
          failed = true;
        }
      }
      if (failed) throw std::runtime_error("zstd compression failed");
      std::vector<std::uint64_t> off(h.blocks + 1, 0);
      for (std::size_t b = 0; b < h.blocks; ++b) off[b + 1] = off[b] + frames[b].size();
      const auto* o = reinterpret_cast<const unsigned char*>(off.data());
      body.insert(body.end(), o, o + off.size() * 8);
      h.off_blob = sizeof(Header) + body.size();
      h.file_size = h.off_blob + off.back();
    }
    h.payload_hash = XXH3_64bits(body.data(), body.size());
    h.header_hash = XXH3_64bits(&h, sizeof(Header) - 8);
    mkdirs(dir);
    const std::string tmp = dir + "/.tmp-" + uniqueName(), fin = dir + "/seg-" + uniqueName() + ".odps";
    const std::filesystem::path tmp_fs = fsPath(tmp);
    std::FILE* out = openFile(tmp_fs, "wbx");
    if (!out) throw std::runtime_error("cannot create " + tmp);
    bool ok = std::fwrite(&h, sizeof(h), 1, out) == 1 && std::fwrite(body.data(), 1, body.size(), out) == body.size();
    for (const auto& fr : frames) ok = ok && std::fwrite(fr.data(), 1, fr.size(), out) == fr.size();
    ok = ok && std::fflush(out) == 0;
#ifndef _WIN32
    ok = ok && ::fsync(::fileno(out)) == 0;  // the data is on the server before the rename makes it visible
#endif
    ok = std::fclose(out) == 0 && ok;
    std::error_code ec;
    if (ok) std::filesystem::rename(tmp_fs, fsPath(fin), ec);
    if (!ok || ec)
    {
      std::filesystem::remove(tmp_fs, ec);
      throw std::runtime_error("cannot write " + tmp);
    }
    return fin;
  }

  /// A memory-mapped segment (checked: header and payload hash).
  class Segment
  {
  public:
    static std::unique_ptr<Segment> open(const std::string& path, Kind kind, const Key& ns, std::string& why)
    {
      namespace bi = boost::interprocess;
      std::unique_ptr<Segment> s(new Segment(path));
      try
      {
        // the wchar_t overload on Windows (std::filesystem::path::c_str()), which takes the extended-length form
        bi::file_mapping file(fsPath(path).c_str(), bi::read_only);
        s->region_ = bi::mapped_region(file, bi::read_only);
      }
      catch (const bi::interprocess_exception&)
      {
        std::error_code ec;
        return why = std::filesystem::exists(fsPath(path), ec) ? "cannot map" : "cannot open", nullptr;
      }
      s->base_ = static_cast<const unsigned char*>(s->region_.get_address());
      s->size_ = s->region_.get_size();
      if (s->size_ < sizeof(Header)) return why = "too short", nullptr;
      const Header& h = s->h();
      if (h.magic != MAGIC || h.version != 1 || XXH3_64bits(&h, sizeof(Header) - 8) != h.header_hash) return why = "bad header", nullptr;
      if (h.kind != kind || h.ns != ns) return why = "other kind or namespace", nullptr;
      if (h.file_size != s->size_) return why = "truncated", nullptr;
      if (XXH3_64bits(s->base_ + sizeof(Header), h.off_blob - sizeof(Header)) != h.payload_hash) return why = "payload checksum", nullptr;
      return s;
    }
    const Header& h() const { return *reinterpret_cast<const Header*>(base_); }
    std::size_t count() const { return h().count; }
    /// The keys and block offsets are 4-byte aligned in the file (after the 4-byte fan-out table): read with memcpy.
    Key key(std::size_t i) const
    {
      Key k;
      std::memcpy(&k, base_ + h().off_keys + i * sizeof(Key), sizeof(Key));
      return k;
    }
    float value(std::size_t i) const
    {
      float v;
      std::memcpy(&v, base_ + h().off_values + i * sizeof(float), sizeof(float));
      return v;
    }
    const std::string& path() const { return path_; }
    /// Index of @p k, or -1.
    std::int64_t find(const Key& k) const
    {
      std::uint32_t range[2];
      std::memcpy(range, base_ + h().off_fanout + (k.hi >> 48) * 4, sizeof(range));
      std::size_t lo = range[0], hi = range[1];
      while (lo < hi)
      {
        const std::size_t mid = lo + (hi - lo) / 2;
        if (key(mid) < k) lo = mid + 1;
        else hi = mid;
      }
      return lo < range[1] && key(lo) == k ? static_cast<std::int64_t>(lo) : -1;
    }
    /// The entries of block @p b. @throws std::runtime_error for a damaged block
    std::vector<MS2Entry> block(std::size_t b) const
    {
      std::uint64_t off[2];
      std::memcpy(off, base_ + h().off_values + b * 8, sizeof(off));
      if (off[1] < off[0] || off[1] > size_ - h().off_blob) throw std::runtime_error("corrupt MS2 block in " + path_);
      const unsigned char* src = base_ + h().off_blob + off[0];
      const std::size_t len = off[1] - off[0];
      const unsigned long long raw = ZSTD_getFrameContentSize(src, len);
      // at most 255 residues per entry: 1 + 127 mask bytes and 1016 two-byte codes
      if (raw == ZSTD_CONTENTSIZE_ERROR || raw == ZSTD_CONTENTSIZE_UNKNOWN || raw > MS2_BLOCK * (1 + 127 + 2 * 1016))
        throw std::runtime_error("corrupt MS2 block in " + path_);
      std::vector<unsigned char> d(raw);
      if (ZSTD_isError(ZSTD_decompress(d.data(), d.size(), src, len))) throw std::runtime_error("corrupt MS2 block in " + path_);
      const std::size_t n = std::min<std::size_t>(MS2_BLOCK, count() - b * MS2_BLOCK);
      return unpackBlock(d.data(), d.size(), n);
    }

  private:
    explicit Segment(std::string p) : path_(std::move(p)) {}
    boost::interprocess::mapped_region region_;
    const unsigned char* base_ = nullptr;
    std::size_t size_ = 0;
    std::string path_;
  };

  inline std::vector<std::string> listSegments(const std::string& dir)
  {
    std::vector<std::string> out;
    std::error_code ec;
    for (const auto& e : std::filesystem::directory_iterator(fsPath(dir), ec))
    {
      const std::string n = e.path().filename().string();
      if (n.rfind("seg-", 0) == 0 && n.size() > 9 && n.compare(n.size() - 5, 5, ".odps") == 0) out.push_back(dir + "/" + n);
    }
    std::sort(out.begin(), out.end());
    return out;
  }

  /// The segments of one kind in one namespace of one store root.
  class Table
  {
  public:
    Table(const std::string& root, Kind kind, const Key& ns, std::function<void(const std::string&)> log)
      : dir_(root.empty() ? "" : root + "/v1/" + hex(ns) + "/" + kindName(kind)), kind_(kind), ns_(ns), log_(std::move(log))
    {
      // Newest segment first (names start with the time): a copy predicted again after a damaged block wins.
      // A segment listed but gone when opened was compacted meanwhile: list again (once).
      for (int attempt = 0; attempt < 2 && !root.empty(); ++attempt)
      {
        bool gone = false;
        segs_.clear();
        const auto paths = listSegments(dir_);
        for (auto p = paths.rbegin(); p != paths.rend(); ++p)
        {
          std::string why;
          if (auto s = Segment::open(*p, kind, ns, why)) segs_.push_back(std::move(s));
          else if (why == "cannot open") gone = true;
          else log_("WARNING: prediction store: skipping " + *p + " (" + why + ")");
        }
        if (!gone) break;
      }
    }
    const std::string& dir() const { return dir_; }
    std::size_t entries() const
    {
      std::size_t n = 0;
      for (const auto& s : segs_) n += s->count();
      return n;
    }
    std::size_t segments() const { return segs_.size(); }
    /// For each key: (segment, index) or (-1, -1).
    std::vector<std::pair<std::int32_t, std::int64_t>> find(const std::vector<Key>& keys, int threads) const
    {
      std::vector<std::pair<std::int32_t, std::int64_t>> at(keys.size(), {-1, -1});
#pragma omp parallel for schedule(static) num_threads(threads)
      for (std::ptrdiff_t i = 0; i < static_cast<std::ptrdiff_t>(keys.size()); ++i)
        for (std::size_t s = 0; s < segs_.size(); ++s)
          if (const auto j = segs_[s]->find(keys[static_cast<std::size_t>(i)]); j >= 0)
          {
            at[static_cast<std::size_t>(i)] = {static_cast<std::int32_t>(s), j};
            break;
          }
      return at;
    }
    const Segment& segment(std::size_t s) const { return *segs_[s]; }
    /// Unmaps the segments (Windows cannot rename a mapped file: call before compact()). The table is then empty.
    void close() { segs_.clear(); }

    /// Merges all segments into one when there are more than MAX_SEGMENTS, one process at a time: the process that
    /// gets the file lock on v1/.locks/NAMESPACE-KIND.lock compacts, the others skip. The system releases the lock
    /// when the holder exits, also after a crash. A store without file locks (some network file systems) is not
    /// compacted. The inputs go to a new directory in trash/; upkeep deletes it a day after the move.
    void compact(int threads) const
    {
      namespace fs = std::filesystem;
      if (listSegments(dir_).size() <= MAX_SEGMENTS) return;
      std::error_code ec;
      // outside the namespace directory: upkeep can move a namespace away, its lock stays the same file
      const fs::path locks = fsPath(dir_).parent_path().parent_path() / ".locks";
      fs::create_directories(locks, ec);
      const std::string lock_name = hex(ns_) + "-" + kindName(kind_) + ".lock";
      const fs::path lock_file = locks / lock_name;
      // for messages: the path as the user gave it (dir_ = ROOT/v1/NAMESPACE/KIND), not the extended-length form
      const std::string lock_path = dir_.substr(0, dir_.rfind('/', dir_.rfind('/') - 1)) + "/.locks/" + lock_name;
      if (std::FILE* f = openFile(lock_file, "ab")) std::fclose(f);
      std::unique_ptr<boost::interprocess::file_lock> lock;
      try
      {
        lock = std::make_unique<boost::interprocess::file_lock>(lock_file.c_str());
        if (!lock->try_lock()) return;
      }
      catch (const std::exception& ex)
      {
        log_(std::string("WARNING: prediction store: no compaction, cannot lock ") + lock_path + " (" + ex.what() + ")");
        return;
      }
      try
      {
        std::vector<std::string> inputs;
        std::string merged;
        std::size_t entries = 0;
        {
          Table all(dir_.substr(0, dir_.rfind("/v1/")), kind_, ns_, log_);
          // merge by key (the newest segment wins a duplicate; a damaged block that loses everywhere is not read)
          std::vector<std::tuple<Key, std::uint32_t, std::uint64_t>> refs;
          for (std::size_t s = 0; s < all.segs_.size(); ++s)
            for (std::size_t i = 0; i < all.segs_[s]->count(); ++i) refs.emplace_back(all.segs_[s]->key(i), static_cast<std::uint32_t>(s), i);
          std::stable_sort(refs.begin(), refs.end(), [](const auto& a, const auto& b) { return std::get<0>(a) < std::get<0>(b); });
          refs.erase(std::unique(refs.begin(), refs.end(), [](const auto& a, const auto& b) { return std::get<0>(a) == std::get<0>(b); }), refs.end());
          std::vector<Key> keys(refs.size());
          std::vector<float> f;
          std::vector<MS2Entry> ms2;
          std::vector<const MS2Entry*> ep;
          for (std::size_t i = 0; i < refs.size(); ++i) keys[i] = std::get<0>(refs[i]);
          if (kind_ != MS2)
          {
            f.resize(refs.size());
            for (std::size_t i = 0; i < refs.size(); ++i) f[i] = all.segs_[std::get<1>(refs[i])]->value(std::get<2>(refs[i]));
          }
          else
          {
            ms2.resize(refs.size());
            std::map<std::pair<std::uint32_t, std::uint64_t>, std::vector<std::size_t>> want;
            for (std::size_t i = 0; i < refs.size(); ++i) want[{std::get<1>(refs[i]), std::get<2>(refs[i]) / MS2_BLOCK}].push_back(i);
            const std::vector<std::pair<std::pair<std::uint32_t, std::uint64_t>, std::vector<std::size_t>>> jobs(want.begin(), want.end());
            std::atomic<bool> damaged{false};  // no exception may leave the parallel region
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
            for (std::ptrdiff_t j = 0; j < static_cast<std::ptrdiff_t>(jobs.size()); ++j)
            {
              const auto& job = jobs[static_cast<std::size_t>(j)];
              try
              {
                auto blk = all.segs_[job.first.first]->block(job.first.second);
                for (const auto i : job.second) ms2[i] = std::move(blk[std::get<2>(refs[i]) % MS2_BLOCK]);
              }
              catch (...)
              {
                damaged = true;
              }
            }
            // keep the inputs: a merged segment without the entries of a damaged block would lose them
            if (damaged) throw std::runtime_error("damaged MS2 block");
            for (const auto& e : ms2) ep.push_back(&e);
          }
          merged = writeSegment(dir_, kind_, ns_, keys, f, ep);
          entries = keys.size();
          for (const auto& s : all.segs_) inputs.push_back(s->path());
        }  // unmap the inputs before they are moved
        // a new batch directory: its time is the time of the move before a segment is in it
        const std::string batch_dir = dir_ + "/trash/" + uniqueName();
        mkdirs(batch_dir);
        const fs::path batch = fsPath(batch_dir);
        std::size_t moved = 0;
        for (const auto& in : inputs)
        {
          std::error_code me_ec;
          const fs::path from = fsPath(in);
          fs::rename(from, batch / from.filename(), me_ec);
          if (!me_ec) ++moved;
        }
        if (moved == 0) fs::remove(fsPath(merged), ec), fs::remove(batch, ec);  // nothing retired: no second copy of the entries
        if (moved < inputs.size())
          throw std::runtime_error("moved " + std::to_string(moved) + " of " + std::to_string(inputs.size()) + " segments to trash");
        removeOld(fsPath(dir_) / "trash");
        log_("prediction store: compacted " + std::to_string(inputs.size()) + " segments of " + dir_ + " into " +
             std::to_string(entries) + " entries");
      }
      catch (const std::exception& ex)
      {
        log_(std::string("WARNING: prediction store: compaction failed: ") + ex.what());
      }
      lock->unlock();
    }

  private:
    std::string dir_;
    Kind kind_;
    Key ns_;
    std::function<void(const std::string&)> log_;
    std::vector<std::unique_ptr<Segment>> segs_;
  };

  /// Store upkeep after a run used namespace @p ns of @p root: NAMESPACE.json (once) and the time of last_used (at most
  /// once a day). Retired segments of the namespace are deleted a day after their move to trash, and
  /// temporary segment files a day after their last write. While the store is
  /// over @p cap bytes, the least recently used other namespace is moved to v1/.trash (another node may still read it),
  /// and deleted a day later. Best effort: errors (a read-only store, files that another process removes) are ignored.
  constexpr std::uintmax_t DEFAULT_CAP = 20ull << 30;
  inline void maintain(const std::string& root, const Namespace& ns, const std::function<void(const std::string&)>& log,
                       std::uintmax_t cap = DEFAULT_CAP)
  {
    namespace fs = std::filesystem;
    if (root.empty()) return;
    std::error_code ec;
    const fs::path v1 = fsPath(root) / "v1", dir = v1 / hex(ns.id);
    if (!fs::exists(dir, ec)) return;
    const auto now = fs::file_time_type::clock::now();
    if (const fs::path info = dir / "NAMESPACE.json"; !fs::exists(info, ec))
    {
      const auto created = std::chrono::duration_cast<std::chrono::seconds>(std::chrono::system_clock::now().time_since_epoch()).count();
      createExclusive(info, "{\"model\": " + jsonString(ns.model) + ", \"encoder\": " + jsonString(ENCODER_VERSION) +
                                       ", \"numerics\": " + jsonString(ns.numerics) + ", \"created\": " + std::to_string(created) +
                                       ", \"host\": " + jsonString(hostname()) + "}\n");
    }
    const fs::path used = dir / "last_used";
    if (!fs::exists(used, ec) || olderThan(used, 86400))
    {
      if (std::FILE* f = openFile(used, "ab")) std::fclose(f);
      fs::last_write_time(used, now, ec);
    }
    for (const Kind k : {RT, CCS, MS2})
    {
      removeOld(dir / kindName(k) / "trash");
      // temporary segments of writers that stopped before the rename (a write takes minutes, not a day)
      std::error_code fe;
      std::vector<fs::path> stale;
      for (fs::directory_iterator it(dir / kindName(k), fe), end; !fe && it != end; it.increment(fe))
        if (it->path().filename().string().rfind(".tmp-", 0) == 0 && olderThan(it->path(), 86400)) stale.push_back(it->path());
      for (const auto& p : stale) fs::remove(p, fe);
    }
    // namespaces by last use, and the size of the store
    std::vector<std::pair<fs::file_time_type, fs::path>> spaces;
    std::uintmax_t total = 0;
    for (fs::directory_iterator it(v1, ec), end; !ec && it != end; it.increment(ec))
    {
      std::error_code fe;
      const std::string name = it->path().filename().string();
      // only namespace directories (32 hex digits): other directories under v1 are not the store's
      if (!it->is_directory(fe) || name.size() != 32 || name.find_first_not_of("0123456789abcdef") != std::string::npos) continue;
      total += treeSize(it->path());
      const auto t = fs::last_write_time(it->path() / "last_used", fe);
      if (name != hex(ns.id)) spaces.emplace_back(fe ? fs::file_time_type::min() : t, it->path());
    }
    std::sort(spaces.begin(), spaces.end());
    const fs::path trash = v1 / ".trash";
    for (const auto& [t, p] : spaces)
    {
      if (total <= cap) break;
      const std::uintmax_t size = treeSize(p);
      // a new batch directory: its time is the time of the move before the namespace is in it
      const fs::path batch = trash / uniqueName();
      std::error_code fe;
      fs::create_directories(batch, fe);
      fs::rename(p, batch / p.filename(), fe);
      if (fe)
      {
        fs::remove(batch, fe);
        continue;
      }
      total -= std::min(total, size);
      log("prediction store: over " + std::to_string(cap >> 30) + " GB, removed namespace " + root + "/v1/" + OpenMS::from_path(p.filename()));
    }
    removeOld(trash);
  }

  /// Scalar kind (RT, CCS): values of @p n inputs (key(i)) from the store at @p root; the missing ones are predicted
  /// (predict(indices) -> values, in input order and in chunks of @p chunk) and written as a new segment. set(i, v).
  template <class K, class P, class S>
  void fetchScalar(const std::string& root, Kind kind, const Namespace& space, std::size_t n, std::size_t chunk, int threads, K keyOf,
                   P predict, S set, const std::function<void(const std::string&)>& log)
  {
    const Key& ns = space.id;
    const auto t = [] { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); };
    const double t0 = t();
    Table table(root, kind, ns, log);
    std::vector<Key> keys(n);
#pragma omp parallel for schedule(static) num_threads(threads)
    for (std::ptrdiff_t i = 0; i < static_cast<std::ptrdiff_t>(n); ++i) keys[static_cast<std::size_t>(i)] = keyOf(static_cast<std::size_t>(i));
    const auto at = table.find(keys, threads);
    const double t_find = t() - t0;
    std::vector<std::size_t> miss;
    for (std::size_t i = 0; i < n; ++i)
      if (at[i].first < 0) miss.push_back(i);
      else set(i, table.segment(static_cast<std::size_t>(at[i].first)).value(static_cast<std::size_t>(at[i].second)));
    const double t1 = t();
    std::vector<std::pair<Key, float>> fresh;
    for (std::size_t b = 0; b < miss.size(); b += chunk)
    {
      const std::vector<std::size_t> idx(miss.begin() + static_cast<std::ptrdiff_t>(b), miss.begin() + static_cast<std::ptrdiff_t>(std::min(miss.size(), b + chunk)));
      const std::vector<float> out = predict(idx);
      if (out.size() != idx.size()) throw std::runtime_error(std::string("PeptDeep returned an unexpected number of ") + kindName(kind) + " predictions");
      for (std::size_t q = 0; q < idx.size(); ++q)
      {
        set(idx[q], out[q]);
        if (!root.empty()) fresh.emplace_back(keys[idx[q]], out[q]);  // with no store, keep no entries
      }
    }
    const double t_pred = t() - t1, t2 = t();
    const std::size_t entries = table.entries(), segments = table.segments();
    table.close();  // all reads done
    if (!fresh.empty() && !root.empty())
    {
      std::sort(fresh.begin(), fresh.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
      std::vector<Key> k;
      std::vector<float> v;
      for (std::size_t q = 0; q < fresh.size(); ++q)
        if (q == 0 || fresh[q].first != fresh[q - 1].first) k.push_back(fresh[q].first), v.push_back(fresh[q].second);
      try
      {
        writeSegment(table.dir(), kind, ns, k, v, {});
        table.compact(threads);
      }
      catch (const std::exception& e)
      {
        log("WARNING: prediction store: not written (" + std::string(e.what()) + ")");  // a read-only store still serves reads
      }
    }
    maintain(root, space, log);
    log(std::string("prediction store ") + kindName(kind) + ": " + std::to_string(n) + " inputs, " + std::to_string(n - miss.size()) +
        " found (" + std::to_string(entries) + " entries in " + std::to_string(segments) + " segments, " +
        std::to_string(t_find) + " s), " + std::to_string(miss.size()) + " predicted (" + std::to_string(t_pred) + " s), write " +
        std::to_string(t() - t2) + " s");
  }

  /// MS2 through the store, for one model and a series of requests (e.g. the batches of a library): the segments are
  /// opened once, new predictions are kept and written as one segment by flush() (or every FLUSH entries, or at the
  /// end of the session), so a library of many batches adds a few segments, not one per batch.
  class MS2Store
  {
  public:
    static constexpr std::size_t FLUSH = 4000000;
    MS2Store(std::string root, Namespace space, int threads, std::function<void(const std::string&)> log)
      : root_(std::move(root)), space_(std::move(space)), threads_(threads), log_(std::move(log)), table_(root_, MS2, space_.id, log_)
    {
    }
    ~MS2Store()
    {
      try { flush(); }
      catch (...) {}
    }
    /// The decoded predictions (8-channel layout, channels 4-7 zero) of @p n inputs (key(i)); the missing ones are
    /// predicted (predict(indices) -> predictMS2() rows) and returned decoded as well.
    template <class K, class P>
    std::vector<std::vector<float>> fetch(std::size_t n, K keyOf, P predict)
    {
      std::vector<Key> keys(n);
#pragma omp parallel for schedule(static) num_threads(threads_)
      for (std::ptrdiff_t i = 0; i < static_cast<std::ptrdiff_t>(n); ++i) keys[static_cast<std::size_t>(i)] = keyOf(static_cast<std::size_t>(i));
      const auto at = table_.find(keys, threads_);
      std::vector<std::vector<float>> out(n);
      std::map<std::pair<std::int32_t, std::uint64_t>, std::vector<std::size_t>> want;
      std::vector<std::size_t> miss;
      for (std::size_t i = 0; i < n; ++i)
        if (at[i].first < 0) miss.push_back(i);
        else want[{at[i].first, static_cast<std::uint64_t>(at[i].second) / MS2_BLOCK}].push_back(i);
      const std::vector<std::pair<std::pair<std::int32_t, std::uint64_t>, std::vector<std::size_t>>> jobs(want.begin(), want.end());
      std::vector<char> damaged(jobs.size(), 0);  // no exception may leave the parallel region
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads_)
      for (std::ptrdiff_t j = 0; j < static_cast<std::ptrdiff_t>(jobs.size()); ++j)
      {
        const auto& job = jobs[static_cast<std::size_t>(j)];
        try
        {
          const auto blk = table_.segment(static_cast<std::size_t>(job.first.first)).block(job.first.second);
          for (const auto i : job.second) out[i] = blk[static_cast<std::uint64_t>(at[i].second) % MS2_BLOCK].values();
        }
        catch (const std::exception&)
        {
          damaged[static_cast<std::size_t>(j)] = 1;
        }
      }
      // the entries of a damaged block are predicted again
      for (std::size_t j = 0; j < jobs.size(); ++j)
        if (damaged[j])
        {
          log_("WARNING: prediction store: damaged MS2 block " + std::to_string(jobs[j].first.second) + " in " +
               table_.segment(static_cast<std::size_t>(jobs[j].first.first)).path() + ", predicting its entries again");
          miss.insert(miss.end(), jobs[j].second.begin(), jobs[j].second.end());
        }
      std::sort(miss.begin(), miss.end());
      found_ += n - miss.size();
      if (miss.empty()) return out;
      const std::vector<std::vector<float>> pred = predict(miss);
      if (pred.size() != miss.size()) throw std::runtime_error("PeptDeep returned an unexpected number of MS2 predictions");
      // with no store, keep no entries: only the round trip through the stored form (same output as with a store)
      const bool keep = !root_.empty();
      const std::size_t base = fresh_.size();
      if (keep) fresh_.resize(base + miss.size());
#pragma omp parallel for schedule(static) num_threads(threads_)
      for (std::ptrdiff_t q = 0; q < static_cast<std::ptrdiff_t>(miss.size()); ++q)
      {
        const std::size_t u = static_cast<std::size_t>(q);
        MS2Entry e = MS2Entry::fromPrediction(pred[u]);
        out[miss[u]] = e.values();
        if (keep) fresh_[base + u] = {keys[miss[u]], std::move(e)};
      }
      predicted_ += miss.size();
      if (fresh_.size() >= FLUSH) flush();
      return out;
    }
    /// Writes the new predictions as one segment, then compaction and upkeep (also when all were found).
    void flush()
    {
      if (!root_.empty() && found_ + predicted_ > 0)
      {
        std::sort(fresh_.begin(), fresh_.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
        std::vector<Key> k;
        std::vector<const MS2Entry*> e;
        for (std::size_t q = 0; q < fresh_.size(); ++q)
          if (q == 0 || fresh_[q].first != fresh_[q - 1].first) k.push_back(fresh_[q].first), e.push_back(&fresh_[q].second);
        try
        {
          if (!k.empty())
          {
            table_.close();  // compaction can then move these segments; opened again below with the new segment
            writeSegment(table_.dir(), MS2, space_.id, k, {}, e), table_.compact(threads_);
          }
        }
        catch (const std::exception& ex)
        {
          log_("WARNING: prediction store: not written (" + std::string(ex.what()) + ")");
        }
        if (!k.empty()) table_ = Table(root_, MS2, space_.id, log_);
        maintain(root_, space_, log_);
      }
      if (found_ + predicted_ > 0)
        log_("prediction store ms2: " + std::to_string(found_) + " found (" + std::to_string(table_.entries()) + " entries in " +
             std::to_string(table_.segments()) + " segments), " + std::to_string(predicted_) + " predicted");
      fresh_.clear(), found_ = predicted_ = 0;
    }

  private:
    std::string root_;
    Namespace space_;
    int threads_;
    std::function<void(const std::string&)> log_;
    Table table_;
    std::vector<std::pair<Key, MS2Entry>> fresh_;
    std::size_t found_ = 0, predicted_ = 0;
  };

  /// The store root: @p option (a directory, or "none" for no store); empty: $OPENDIA_PREDICTION_STORE, else the user
  /// cache directory. "" = no store.
  inline std::string root(const std::string& option)
  {
    if (option == "none") return "";
    if (!option.empty()) return option;
    if (const char* e = std::getenv("OPENDIA_PREDICTION_STORE"); e && *e) return std::string(e) == "none" ? "" : e;
#ifdef _WIN32
    if (const char* a = std::getenv("LOCALAPPDATA"); a && *a) return std::string(a) + "/OpenDIA/predictions";
#elif defined(__APPLE__)
    if (const char* h = std::getenv("HOME"); h && *h) return std::string(h) + "/Library/Caches/OpenDIA/predictions";
#else
    if (const char* x = std::getenv("XDG_CACHE_HOME"); x && *x) return std::string(x) + "/OpenDIA/predictions";
    if (const char* h = std::getenv("HOME"); h && *h) return std::string(h) + "/.cache/OpenDIA/predictions";
#endif
    return "";
  }
}
