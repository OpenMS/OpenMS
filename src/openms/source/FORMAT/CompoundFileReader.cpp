// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------

#include <OpenMS/FORMAT/CompoundFileReader.h>

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/SYSTEM/File.h>
#include <OpenMS/SYSTEM/PathUtils.h>

#include <algorithm>
#include <array>
#include <cstring>
#include <fstream>
#include <limits>
#include <mutex>
#include <unordered_map>
#include <utility>

namespace OpenMS
{
  namespace Internal
  {
    namespace
    {
      // special sector ids ([MS-CFB] 2.1)
      constexpr std::uint32_t MAXREGSECT = 0xFFFFFFFAu;
      constexpr std::uint32_t ENDOFCHAIN = 0xFFFFFFFEu;
      // "no sibling/child" marker in directory entries
      constexpr std::uint32_t NOSTREAM = 0xFFFFFFFFu;

      constexpr std::uint32_t HEADER_SIZE = 512;
      constexpr std::uint32_t DIR_ENTRY_SIZE = 128;
      constexpr std::uint32_t MINI_SECTOR_SIZE = 64;
      constexpr std::uint32_t MINI_STREAM_CUTOFF = 4096;
      constexpr std::uint32_t HEADER_DIFAT_ENTRIES = 109;
      constexpr std::size_t MAX_DIRECTORY_DEPTH = 64;

      constexpr std::array<std::uint8_t, 8> CFB_SIGNATURE{0xD0, 0xCF, 0x11, 0xE0, 0xA1, 0xB1, 0x1A, 0xE1};

      // directory entry object types
      constexpr std::uint8_t TYPE_UNUSED = 0;
      constexpr std::uint8_t TYPE_STORAGE = 1;
      constexpr std::uint8_t TYPE_STREAM = 2;
      constexpr std::uint8_t TYPE_ROOT = 5;

      inline std::uint16_t le16(const std::uint8_t* p)
      {
        return static_cast<std::uint16_t>(p[0] | (p[1] << 8));
      }

      inline std::uint32_t le32(const std::uint8_t* p)
      {
        return std::uint32_t(p[0]) | (std::uint32_t(p[1]) << 8) | (std::uint32_t(p[2]) << 16) | (std::uint32_t(p[3]) << 24);
      }

      inline std::uint64_t le64(const std::uint8_t* p)
      {
        return std::uint64_t(le32(p)) | (std::uint64_t(le32(p + 4)) << 32);
      }

      /// UTF-16LE (@p units code units) to UTF-8; unpaired surrogates are kept as (invalid) 3-byte sequences
      std::string utf16leToUtf8(const std::uint8_t* p, std::size_t units)
      {
        std::string out;
        out.reserve(units);
        for (std::size_t i = 0; i < units; ++i)
        {
          std::uint32_t c = le16(p + 2 * i);
          if (c >= 0xD800 && c <= 0xDBFF && i + 1 < units)
          {
            const std::uint32_t d = le16(p + 2 * (i + 1));
            if (d >= 0xDC00 && d <= 0xDFFF)
            {
              c = 0x10000 + ((c - 0xD800) << 10) + (d - 0xDC00);
              ++i;
            }
          }
          if (c < 0x80)
          {
            out += static_cast<char>(c);
          }
          else if (c < 0x800)
          {
            out += static_cast<char>(0xC0 | (c >> 6));
            out += static_cast<char>(0x80 | (c & 0x3F));
          }
          else if (c < 0x10000)
          {
            out += static_cast<char>(0xE0 | (c >> 12));
            out += static_cast<char>(0x80 | ((c >> 6) & 0x3F));
            out += static_cast<char>(0x80 | (c & 0x3F));
          }
          else
          {
            out += static_cast<char>(0xF0 | (c >> 18));
            out += static_cast<char>(0x80 | ((c >> 12) & 0x3F));
            out += static_cast<char>(0x80 | ((c >> 6) & 0x3F));
            out += static_cast<char>(0x80 | (c & 0x3F));
          }
        }
        return out;
      }

      /// ASCII upper-casing; all other bytes (incl. UTF-8 multi-byte sequences) are left untouched
      std::string asciiUpper(std::string s)
      {
        for (char& c : s)
        {
          if (c >= 'a' && c <= 'z') c = static_cast<char>(c - 'a' + 'A');
        }
        return s;
      }

      /// lookup key of a path: components joined by '/', with leading '/', empty components dropped, ASCII upper case
      std::string normalizePath(const std::string& path)
      {
        std::string key;
        std::size_t pos = 0;
        while (pos <= path.size())
        {
          std::size_t next = path.find('/', pos);
          if (next == std::string::npos) next = path.size();
          if (next > pos)
          {
            key += '/';
            key.append(path, pos, next - pos);
          }
          pos = next + 1;
        }
        return asciiUpper(key);
      }
    } // anonymous namespace

    /// Implementation (all parsing state); not copyable, owned via unique_ptr
    class CompoundFileReader::Impl
    {
    public:
      struct DirEntry
      {
        std::string name;             ///< UTF-8
        std::uint8_t type = TYPE_UNUSED;
        std::uint32_t left = NOSTREAM;
        std::uint32_t right = NOSTREAM;
        std::uint32_t child = NOSTREAM;
        std::uint32_t start = ENDOFCHAIN;
        std::uint64_t size = 0;
      };

      explicit Impl(const std::string& path);

      const DirEntry* find(const std::string& path) const;
      std::vector<std::uint8_t> readStreamData(const DirEntry& e);

      std::string filename_;
      std::ifstream in_;
      std::uint64_t file_size_ = 0;
      std::uint16_t major_version_ = 3;
      std::uint32_t sector_shift_ = 9;
      std::uint32_t sector_size_ = 512;
      std::uint64_t sectors_in_file_ = 0;                     ///< number of sectors that start before the end of the file (the last may be truncated)
      std::vector<std::uint32_t> fat_;
      std::vector<std::uint32_t> minifat_;
      std::vector<DirEntry> dir_;
      std::vector<std::uint8_t> mini_stream_;
      bool mini_stream_loaded_ = false;
      std::unordered_map<std::string, std::uint32_t> index_;   ///< normalized path -> index into dir_
      std::vector<std::string> stream_paths_;                  ///< original-case paths of all streams (sorted)
      std::mutex mutex_;                                       ///< serializes stream reads (shared ifstream, lazy mini stream)

    private:
      [[noreturn]] void fail_(const std::string& msg) const;
      void readAt_(std::uint64_t offset, std::uint8_t* dst, std::size_t n);
      std::uint64_t sectorOffset_(std::uint32_t sector) const;
      std::size_t toSize_(std::uint64_t n, std::uint64_t factor, const char* what) const;
      void loadFat_(const std::uint8_t* header, std::uint32_t num_fat, std::uint32_t first_difat, std::uint32_t num_difat);
      std::vector<std::uint32_t> collectChain_(std::uint32_t start, std::uint64_t n_needed, bool whole_chain) const;
      std::vector<std::uint8_t> readChain_(std::uint32_t start, std::uint64_t size);
      std::vector<std::uint8_t> readWholeChain_(std::uint32_t start);
      std::vector<std::uint8_t> readMiniChain_(std::uint32_t start, std::uint64_t size);
      void loadDirectory_(std::uint32_t first_dir_sector);
      void loadMiniFat_(std::uint32_t first_minifat, std::uint32_t num_minifat);
      void buildIndex_();
    };

    void CompoundFileReader::Impl::fail_(const std::string& msg) const
    {
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename_, "Compound file (CFB): " + msg);
    }

    void CompoundFileReader::Impl::readAt_(std::uint64_t offset, std::uint8_t* dst, std::size_t n)
    {
      if (offset > file_size_ || n > file_size_ - offset)
      {
        fail_("attempt to read beyond the end of the file (offset " + std::to_string(offset) + ", "
              + std::to_string(n) + " bytes, file size " + std::to_string(file_size_) + ")");
      }
      if (n == 0) return;
      in_.clear();
      in_.seekg(static_cast<std::streamoff>(offset), std::ios::beg);
      if (!in_.read(reinterpret_cast<char*>(dst), static_cast<std::streamsize>(n)))
      {
        fail_("I/O error while reading at offset " + std::to_string(offset));
      }
    }

    std::uint64_t CompoundFileReader::Impl::sectorOffset_(std::uint32_t sector) const
    {
      // the header occupies "sector -1"
      return (std::uint64_t(sector) + 1) << sector_shift_;
    }

    std::size_t CompoundFileReader::Impl::toSize_(std::uint64_t n, std::uint64_t factor, const char* what) const
    {
      // n * factor as size_t, failing (instead of wrapping) on overflow -- relevant for 32-bit builds
      constexpr std::uint64_t size_max = std::numeric_limits<std::size_t>::max();
      if (factor != 0 && n > size_max / factor) fail_(std::string(what) + " is too large for this platform");
      return static_cast<std::size_t>(n * factor);
    }

    CompoundFileReader::Impl::Impl(const std::string& path) :
      filename_(path)
    {
      if (!File::exists(path))
      {
        throw Exception::FileNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, path);
      }
      in_.open(to_path(path), std::ios::binary);
      if (!in_.is_open())
      {
        throw Exception::FileNotReadable(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, path);
      }
      in_.seekg(0, std::ios::end);
      const std::streamoff end = in_.tellg();
      if (end < 0) fail_("cannot determine file size");
      file_size_ = static_cast<std::uint64_t>(end);
      if (file_size_ < HEADER_SIZE) fail_("file is shorter than the 512-byte header");

      std::array<std::uint8_t, HEADER_SIZE> h{};
      readAt_(0, h.data(), HEADER_SIZE);
      if (!std::equal(CFB_SIGNATURE.begin(), CFB_SIGNATURE.end(), h.begin()))
      {
        fail_("bad signature (not an OLE2 compound file)");
      }
      major_version_ = le16(&h[0x1A]);
      if (le16(&h[0x1C]) != 0xFFFE) fail_("bad byte order mark");
      sector_shift_ = le16(&h[0x1E]);
      if (!((major_version_ == 3 && sector_shift_ == 9) || (major_version_ == 4 && sector_shift_ == 12)))
      {
        fail_("unsupported major version " + std::to_string(major_version_) + " with sector shift " + std::to_string(sector_shift_));
      }
      sector_size_ = 1u << sector_shift_;
      // sector s starts at (s + 1) * sector_size; count the sectors starting before EOF (file_size_ >= 512 > 0)
      sectors_in_file_ = ((file_size_ + sector_size_ - 1) >> sector_shift_) - 1;
      if (le16(&h[0x20]) != 6) fail_("mini sector size must be 64 bytes");
      if (major_version_ == 3 && le32(&h[0x28]) != 0) fail_("version 3 file with non-zero number of directory sectors");
      if (le32(&h[0x38]) != MINI_STREAM_CUTOFF)
      {
        fail_("unsupported mini stream cutoff " + std::to_string(le32(&h[0x38])) + " (must be 4096)");
      }
      const std::uint32_t num_fat = le32(&h[0x2C]);
      const std::uint32_t first_dir = le32(&h[0x30]);
      const std::uint32_t first_minifat = le32(&h[0x3C]);
      const std::uint32_t num_minifat = le32(&h[0x40]);
      const std::uint32_t first_difat = le32(&h[0x44]);
      const std::uint32_t num_difat = le32(&h[0x48]);

      loadFat_(h.data(), num_fat, first_difat, num_difat);
      loadDirectory_(first_dir);
      loadMiniFat_(first_minifat, num_minifat);
      buildIndex_();
    }

    void CompoundFileReader::Impl::loadFat_(const std::uint8_t* h, std::uint32_t num_fat, std::uint32_t first_difat, std::uint32_t num_difat)
    {
      const std::uint64_t sectors_in_file = file_size_ >> sector_shift_; // upper bound (header excluded, partial sector included)
      if (num_fat == 0) fail_("header declares no FAT sectors");
      if (num_fat > sectors_in_file) fail_("number of FAT sectors exceeds file size");
      if (num_difat > sectors_in_file) fail_("number of DIFAT sectors exceeds file size");

      std::vector<std::uint32_t> fat_sectors;
      fat_sectors.reserve(num_fat);
      for (std::uint32_t i = 0; i < HEADER_DIFAT_ENTRIES && fat_sectors.size() < num_fat; ++i)
      {
        const std::uint32_t v = le32(h + 0x4C + 4 * i);
        if (v > MAXREGSECT) fail_("invalid FAT sector id in header DIFAT");
        fat_sectors.push_back(v);
      }

      // DIFAT chain: each sector holds (sector_size/4 - 1) FAT sector ids, the last u32 is the next DIFAT sector
      const std::uint32_t ids_per_difat = sector_size_ / 4 - 1;
      std::vector<std::uint8_t> buf(sector_size_);
      std::vector<bool> seen;
      std::uint32_t difat = first_difat;
      for (std::uint32_t k = 0; k < num_difat && fat_sectors.size() < num_fat; ++k)
      {
        if (difat > MAXREGSECT) fail_("DIFAT chain ends before all FAT sectors are listed");
        if (difat >= sectors_in_file) fail_("DIFAT sector id out of range");
        if (seen.size() <= difat) seen.resize(std::size_t(difat) + 1, false);
        if (seen[difat]) fail_("cycle in DIFAT chain");
        seen[difat] = true;
        readAt_(sectorOffset_(difat), buf.data(), sector_size_);
        for (std::uint32_t j = 0; j < ids_per_difat && fat_sectors.size() < num_fat; ++j)
        {
          const std::uint32_t v = le32(&buf[4 * j]);
          if (v > MAXREGSECT) fail_("invalid FAT sector id in DIFAT sector");
          fat_sectors.push_back(v);
        }
        difat = le32(&buf[sector_size_ - 4]); // ENDOFCHAIN or FREESECT after the last one; not checked
      }
      if (fat_sectors.size() < num_fat) fail_("DIFAT lists fewer FAT sectors than declared in the header");

      const std::uint32_t entries_per_sector = sector_size_ / 4;
      fat_.resize(toSize_(num_fat, entries_per_sector, "FAT"));
      for (std::size_t i = 0; i < fat_sectors.size(); ++i)
      {
        readAt_(sectorOffset_(fat_sectors[i]), buf.data(), sector_size_);
        for (std::uint32_t j = 0; j < entries_per_sector; ++j)
        {
          fat_[i * entries_per_sector + j] = le32(&buf[4 * j]);
        }
      }
    }

    std::vector<std::uint32_t> CompoundFileReader::Impl::collectChain_(std::uint32_t start, std::uint64_t n_needed, bool whole_chain) const
    {
      // Walk a FAT chain (in memory). With whole_chain, follow it to ENDOFCHAIN; otherwise collect exactly
      // n_needed sectors (a longer chain is fine, a shorter one is an error).
      // Every sector must start inside the file and may occur only once, so a chain never has more than
      // sectors_in_file_ entries and callers never allocate much more than the file size.
      if (!whole_chain && n_needed > sectors_in_file_) fail_("sector chain is longer than the file");
      std::vector<std::uint32_t> chain;
      if (!whole_chain) chain.reserve(static_cast<std::size_t>(n_needed));
      const std::uint64_t n_ids = std::min<std::uint64_t>(fat_.size(), sectors_in_file_);
      std::vector<bool> visited(static_cast<std::size_t>(n_ids), false);
      std::uint32_t sector = start;
      while (whole_chain || chain.size() < n_needed)
      {
        if (sector == ENDOFCHAIN)
        {
          if (whole_chain) break;
          fail_("sector chain ends before the end of the stream");
        }
        if (sector > MAXREGSECT) fail_("invalid sector id " + std::to_string(sector) + " in sector chain");
        if (sector >= fat_.size()) fail_("sector id " + std::to_string(sector) + " is not covered by the FAT");
        if (sector >= sectors_in_file_) fail_("sector id " + std::to_string(sector) + " lies beyond the end of the file");
        if (visited[sector]) fail_("cycle in sector chain");
        visited[sector] = true;
        chain.push_back(sector);
        sector = fat_[sector];
      }
      return chain;
    }

    std::vector<std::uint8_t> CompoundFileReader::Impl::readChain_(std::uint32_t start, std::uint64_t size)
    {
      if (size > file_size_) fail_("stream size " + std::to_string(size) + " exceeds the file size");
      const std::size_t n_bytes = toSize_(size, 1, "stream");
      const std::uint64_t n_sectors = (size + sector_size_ - 1) >> sector_shift_;
      const std::vector<std::uint32_t> chain = collectChain_(start, n_sectors, false);
      std::vector<std::uint8_t> out(n_bytes);
      std::uint64_t done = 0;
      std::size_t i = 0;
      while (i < chain.size())
      {
        // coalesce runs of consecutive sectors into a single read
        std::size_t j = i + 1;
        while (j < chain.size() && chain[j] == chain[j - 1] + 1) ++j;
        const std::uint64_t n = std::min<std::uint64_t>(std::uint64_t(j - i) << sector_shift_, size - done);
        readAt_(sectorOffset_(chain[i]), out.data() + done, static_cast<std::size_t>(n));
        done += n;
        i = j;
      }
      return out;
    }

    std::vector<std::uint8_t> CompoundFileReader::Impl::readWholeChain_(std::uint32_t start)
    {
      const std::vector<std::uint32_t> chain = collectChain_(start, 0, true);
      std::vector<std::uint8_t> out(toSize_(chain.size(), sector_size_, "sector chain"));
      for (std::size_t i = 0; i < chain.size(); ++i)
      {
        readAt_(sectorOffset_(chain[i]), out.data() + i * sector_size_, sector_size_);
      }
      return out;
    }

    std::vector<std::uint8_t> CompoundFileReader::Impl::readMiniChain_(std::uint32_t start, std::uint64_t size)
    {
      if (!mini_stream_loaded_)
      {
        const DirEntry& root = dir_[0];
        mini_stream_ = root.size > 0 ? readChain_(root.start, root.size) : std::vector<std::uint8_t>{};
        mini_stream_loaded_ = true;
      }
      if (size > mini_stream_.size()) fail_("stream size " + std::to_string(size) + " exceeds the size of the mini stream");
      std::vector<std::uint8_t> out(static_cast<std::size_t>(size));
      // mini sectors that start inside the mini stream; the chain can visit each of them at most once
      const std::size_t mini_sectors_in_stream = (mini_stream_.size() + MINI_SECTOR_SIZE - 1) / MINI_SECTOR_SIZE;
      std::vector<bool> visited(std::min(minifat_.size(), mini_sectors_in_stream), false);
      std::uint64_t done = 0;
      std::uint32_t sector = start;
      while (done < size)
      {
        if (sector == ENDOFCHAIN) fail_("mini sector chain ends before the end of the stream");
        if (sector > MAXREGSECT) fail_("invalid mini sector id " + std::to_string(sector) + " in mini sector chain");
        if (sector >= minifat_.size()) fail_("mini sector id " + std::to_string(sector) + " is not covered by the MiniFAT");
        if (sector >= mini_sectors_in_stream) fail_("mini sector lies outside the mini stream");
        if (visited[sector]) fail_("cycle in mini sector chain");
        visited[sector] = true;
        const std::uint64_t offset = std::uint64_t(sector) * MINI_SECTOR_SIZE;
        const std::uint64_t n = std::min<std::uint64_t>(MINI_SECTOR_SIZE, size - done);
        if (offset > mini_stream_.size() || n > mini_stream_.size() - offset) fail_("mini sector lies outside the mini stream");
        std::memcpy(out.data() + done, mini_stream_.data() + offset, static_cast<std::size_t>(n));
        done += n;
        sector = minifat_[sector];
      }
      return out;
    }

    void CompoundFileReader::Impl::loadDirectory_(std::uint32_t first_dir_sector)
    {
      const std::vector<std::uint8_t> bytes = readWholeChain_(first_dir_sector);
      const std::size_t n = bytes.size() / DIR_ENTRY_SIZE;
      if (n == 0) fail_("empty directory");
      if (n > NOSTREAM) fail_("directory too large");
      dir_.resize(n);
      for (std::size_t i = 0; i < n; ++i)
      {
        const std::uint8_t* e = &bytes[i * DIR_ENTRY_SIZE];
        DirEntry& d = dir_[i];
        d.type = e[0x42];
        if (d.type != TYPE_STORAGE && d.type != TYPE_STREAM && d.type != TYPE_ROOT)
        {
          d.type = TYPE_UNUSED; // unused (or unknown) entries are ignored
          continue;
        }
        const std::uint16_t name_len = le16(e + 0x40); // bytes, including the terminating NUL
        if (name_len > 64 || name_len % 2 != 0) fail_("invalid directory entry name length " + std::to_string(name_len));
        d.name = utf16leToUtf8(e, name_len >= 2 ? name_len / 2 - 1 : 0);
        d.left = le32(e + 0x44);
        d.right = le32(e + 0x48);
        d.child = le32(e + 0x4C);
        d.start = le32(e + 0x74);
        d.size = le64(e + 0x78);
        if (major_version_ == 3) d.size &= 0xFFFFFFFFull; // v3: upper 32 bits are undefined
      }
      if (dir_[0].type != TYPE_ROOT) fail_("first directory entry is not the root storage");
    }

    void CompoundFileReader::Impl::loadMiniFat_(std::uint32_t first_minifat, std::uint32_t num_minifat)
    {
      if (num_minifat == 0) return; // no MiniFAT (the start sector is then irrelevant)
      // The chain must hold (at least) the declared number of sectors: a nonzero count with an ENDOFCHAIN start or
      // a chain that ends early is an error. Links beyond the declared count are ignored.
      if (first_minifat == ENDOFCHAIN) fail_("header declares " + std::to_string(num_minifat) + " MiniFAT sectors but no MiniFAT chain");
      const std::vector<std::uint32_t> chain = collectChain_(first_minifat, num_minifat, false);
      const std::size_t entries_per_sector = sector_size_ / 4;
      minifat_.resize(toSize_(chain.size(), entries_per_sector, "MiniFAT"));
      std::vector<std::uint8_t> sector(sector_size_);
      for (std::size_t i = 0; i < chain.size(); ++i)
      {
        readAt_(sectorOffset_(chain[i]), sector.data(), sector_size_);
        for (std::size_t j = 0; j < entries_per_sector; ++j) minifat_[i * entries_per_sector + j] = le32(&sector[4 * j]);
      }
    }

    void CompoundFileReader::Impl::buildIndex_()
    {
      // Enumerate every storage's sibling tree with an explicit stack (no recursion, no reliance on the
      // red-black ordering). A global visited set rejects cycles and nodes shared between trees.
      std::vector<bool> visited(dir_.size(), false);
      visited[0] = true;
      struct Pending
      {
        std::uint32_t storage;
        std::string path;
        std::size_t depth;
      };
      std::vector<Pending> storages{{0, "", 0}};
      // The full path of every entry is materialised (index_ key, stream_paths_), and a path can be up to
      // MAX_DIRECTORY_DEPTH names of up to 93 UTF-8 bytes long, i.e. a few KB for a 128-byte directory entry.
      // Bound the total path length by the file size so that a crafted directory (deep storage chain with many
      // entries below it) fails with a ParseError instead of exhausting memory. Real files stay far below it
      // (shallow paths of a few dozen bytes per entry).
      const std::uint64_t max_total_path_bytes = 16 * file_size_ + (std::uint64_t(1) << 20);
      std::uint64_t total_path_bytes = 0;
      while (!storages.empty())
      {
        Pending current = std::move(storages.back());
        storages.pop_back();
        if (current.depth > MAX_DIRECTORY_DEPTH) fail_("directory nesting too deep");
        std::vector<std::uint32_t> siblings{dir_[current.storage].child};
        while (!siblings.empty())
        {
          const std::uint32_t id = siblings.back();
          siblings.pop_back();
          if (id == NOSTREAM) continue;
          if (id >= dir_.size()) fail_("directory link " + std::to_string(id) + " out of range");
          if (visited[id]) fail_("cycle or shared node in directory tree");
          visited[id] = true;
          const DirEntry& d = dir_[id];
          if (d.type != TYPE_STORAGE && d.type != TYPE_STREAM) fail_("directory tree links to an unused or root entry");
          siblings.push_back(d.left);
          siblings.push_back(d.right);
          if (d.name.empty()) continue; // nameless entries are invalid; ignore them (but keep their siblings)
          total_path_bytes += current.path.size() + 1 + d.name.size();
          if (total_path_bytes > max_total_path_bytes)
          {
            fail_("directory paths too long (more than " + std::to_string(max_total_path_bytes) + " bytes in total for a file of "
                  + std::to_string(file_size_) + " bytes)");
          }
          std::string path = current.path + "/" + d.name;
          const bool inserted = index_.emplace(normalizePath(path), id).second; // first one wins on (invalid) duplicate names
          if (d.type == TYPE_STORAGE)
          {
            storages.push_back({id, path, current.depth + 1});
          }
          else if (inserted)
          {
            stream_paths_.push_back(std::move(path)); // list only streams that a lookup of their path returns
          }
        }
      }
      std::sort(stream_paths_.begin(), stream_paths_.end());
    }

    const CompoundFileReader::Impl::DirEntry* CompoundFileReader::Impl::find(const std::string& path) const
    {
      const auto it = index_.find(normalizePath(path));
      return it == index_.end() ? nullptr : &dir_[it->second];
    }

    std::vector<std::uint8_t> CompoundFileReader::Impl::readStreamData(const DirEntry& e)
    {
      if (e.size == 0) return {};
      if (e.size < MINI_STREAM_CUTOFF) return readMiniChain_(e.start, e.size);
      return readChain_(e.start, e.size);
    }

    CompoundFileReader::CompoundFileReader(const std::string& path) :
      impl_(std::make_unique<Impl>(path))
    {
    }

    CompoundFileReader::~CompoundFileReader() = default;

    CompoundFileReader::CompoundFileReader(CompoundFileReader&&) noexcept = default;

    CompoundFileReader& CompoundFileReader::operator=(CompoundFileReader&&) noexcept = default;

    bool CompoundFileReader::hasSignature(const std::string& path) noexcept
    {
      try
      {
        std::ifstream f(to_path(path), std::ios::binary);
        if (!f) return false;
        std::array<char, 8> sig{};
        if (!f.read(sig.data(), static_cast<std::streamsize>(sig.size()))) return false;
        for (std::size_t i = 0; i < sig.size(); ++i)
        {
          if (static_cast<std::uint8_t>(sig[i]) != CFB_SIGNATURE[i]) return false;
        }
        return true;
      }
      catch (...)
      {
        return false;
      }
    }

    bool CompoundFileReader::hasStream(const std::string& path) const
    {
      const Impl::DirEntry* e = impl_->find(path);
      return e != nullptr && e->type == TYPE_STREAM;
    }

    std::optional<std::vector<std::uint8_t>> CompoundFileReader::tryReadStream(const std::string& path) const
    {
      const Impl::DirEntry* e = impl_->find(path);
      if (e == nullptr || e->type != TYPE_STREAM) return std::nullopt;
      std::lock_guard<std::mutex> lock(impl_->mutex_);
      return impl_->readStreamData(*e);
    }

    std::vector<std::uint8_t> CompoundFileReader::readStream(const std::string& path) const
    {
      std::optional<std::vector<std::uint8_t>> data = tryReadStream(path);
      if (!data)
      {
        throw Exception::ElementNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                         "stream '" + path + "' in compound file '" + impl_->filename_ + "'");
      }
      return std::move(*data);
    }

    std::vector<std::string> CompoundFileReader::listStreams() const
    {
      return impl_->stream_paths_;
    }

  } // namespace Internal
} // namespace OpenMS
