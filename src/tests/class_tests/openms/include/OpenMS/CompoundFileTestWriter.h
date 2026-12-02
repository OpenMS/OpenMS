// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------

#pragma once

// Test-only writer for Microsoft Compound File Binary (CFB / OLE2) files, used to build
// synthetic fixtures (e.g. .wiff files) in class tests. Header-only, standard library only --
// a test includes it; nothing to link or register.

#include <algorithm>
#include <cstdint>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace OpenMS
{
  namespace Test
  {
    /**
      @brief Minimal writer for Compound File Binary ([MS-CFB]) files, for building test fixtures.

      Produces spec-conformant files: version 3 (512-byte sectors) or 4 (4096-byte sectors),
      streams smaller than 4096 bytes in the mini stream (MiniFAT), larger ones in regular FAT chains,
      DIFAT sectors when more than 109 FAT sectors are needed, and sibling trees that are valid
      red-black trees ordered as required by MS-CFB (name length first, then upper-cased name).

      Sector layout (useful when a test patches the file to make it malformed): sector 0 onwards holds
      the FAT sectors, followed by the DIFAT sectors, the directory, the MiniFAT, the mini stream and finally
      the regular (>= 4096 bytes) streams in the order they were added. Directory entry 0 is the root,
      the other entries are numbered in order of creation (storages are created on first use by addStream()).

      Names are ASCII-upper-cased for ordering; non-ASCII names are written but only ordered by code unit.

      @ingroup ClassTest
    */
    class CompoundFileTestWriter
    {
    public:
      /**
        @brief Constructor

        @param[in] version CFB major version: 3 (512-byte sectors) or 4 (4096-byte sectors)

        @exception std::invalid_argument for other versions
      */
      explicit CompoundFileTestWriter(unsigned version = 3) :
        version_(version)
      {
        if (version != 3 && version != 4) throw std::invalid_argument("CompoundFileTestWriter: version must be 3 or 4");
        nodes_.push_back(Node{toUtf16_("Root Entry"), true, {}, {}});
      }

      /**
        @brief Adds a stream, creating intermediate storages as needed.

        @param[in] path '/'-separated path, e.g. "/SampleSubtree/Sample1/Idx" (leading '/' optional)
        @param[in] data stream contents (any size; < 4096 bytes go to the mini stream)

        @exception std::invalid_argument if the path is empty, a name is too long (> 31 UTF-16 code units),
                   contains a character that MS-CFB reserves (':', '\\', '!'), or the path collides with an
                   existing stream/storage. (A test that needs an invalid name patches the written file.)
      */
      void addStream(const std::string& path, const std::vector<std::uint8_t>& data)
      {
        std::vector<std::string> parts;
        std::size_t pos = 0;
        while (pos <= path.size())
        {
          std::size_t next = path.find('/', pos);
          if (next == std::string::npos) next = path.size();
          if (next > pos) parts.push_back(path.substr(pos, next - pos));
          pos = next + 1;
        }
        if (parts.empty()) throw std::invalid_argument("CompoundFileTestWriter: empty stream path");
        std::size_t parent = 0;
        for (std::size_t i = 0; i < parts.size(); ++i)
        {
          const bool last = (i + 1 == parts.size());
          const std::u16string name = toUtf16_(parts[i]);
          if (name.empty() || name.size() > 31 || parts[i].find_first_of(":\\!") != std::string::npos)
          {
            throw std::invalid_argument("CompoundFileTestWriter: invalid name '" + parts[i] + "'");
          }
          std::size_t found = nodes_.size();
          for (std::size_t c : nodes_[parent].children)
          {
            if (upper_(nodes_[c].name) == upper_(name)) found = c;
          }
          if (found != nodes_.size())
          {
            if (last || !nodes_[found].is_storage) throw std::invalid_argument("CompoundFileTestWriter: path collision at '" + path + "'");
            parent = found;
            continue;
          }
          nodes_.push_back(Node{name, !last, last ? data : std::vector<std::uint8_t>{}, {}});
          nodes_[parent].children.push_back(nodes_.size() - 1);
          parent = nodes_.size() - 1;
        }
      }

      /**
        @brief Writes the compound file.

        @param[in] file_path output file

        @exception std::runtime_error if the file cannot be written
      */
      void write(const std::string& file_path) const
      {
        const std::uint32_t shift = version_ == 3 ? 9 : 12;
        const std::uint32_t S = 1u << shift;
        const std::uint32_t per_fat = S / 4;

        // --- mini stream and MiniFAT
        std::vector<std::uint8_t> mini_stream;
        std::vector<std::uint32_t> minifat;
        std::vector<std::uint32_t> start(nodes_.size(), ENDOFCHAIN_);
        for (std::size_t i = 1; i < nodes_.size(); ++i)
        {
          const Node& n = nodes_[i];
          if (n.is_storage)
          {
            start[i] = 0;
            continue;
          }
          if (n.data.empty() || n.data.size() >= CUTOFF_) continue;
          const std::uint32_t first = static_cast<std::uint32_t>(minifat.size());
          const std::size_t count = (n.data.size() + 63) / 64;
          for (std::size_t k = 0; k < count; ++k)
          {
            minifat.push_back(k + 1 == count ? ENDOFCHAIN_ : static_cast<std::uint32_t>(first + k + 1));
          }
          start[i] = first;
          mini_stream.insert(mini_stream.end(), n.data.begin(), n.data.end());
          mini_stream.resize(std::size_t(first + count) * 64, 0);
        }

        // --- sector counts
        const std::size_t n_dir_entries = nodes_.size();
        const std::size_t n_dir = (n_dir_entries * 128 + S - 1) / S;
        const std::size_t n_minifat = (minifat.size() * 4 + S - 1) / S;
        const std::size_t n_mini = (mini_stream.size() + S - 1) / S;
        std::size_t n_large = 0;
        for (const Node& n : nodes_)
        {
          if (!n.is_storage && n.data.size() >= CUTOFF_) n_large += (n.data.size() + S - 1) / S;
        }
        const std::size_t n_other = n_dir + n_minifat + n_mini + n_large;
        std::size_t n_fat = 0, n_difat = 0;
        for (;;)
        {
          const std::size_t total = n_other + n_fat + n_difat;
          const std::size_t new_fat = (total + per_fat - 1) / per_fat;
          const std::size_t new_difat = new_fat > 109 ? (new_fat - 109 + (per_fat - 1) - 1) / (per_fat - 1) : 0;
          if (new_fat == n_fat && new_difat == n_difat) break;
          n_fat = new_fat;
          n_difat = new_difat;
        }
        const std::size_t total = n_other + n_fat + n_difat;

        // --- layout and FAT
        std::vector<std::uint32_t> fat(n_fat * per_fat, FREESECT_);
        std::uint32_t next = 0;
        auto allocChain = [&fat, &next](std::size_t count) -> std::uint32_t
        {
          if (count == 0) return ENDOFCHAIN_;
          const std::uint32_t first = next;
          for (std::size_t k = 0; k < count; ++k)
          {
            fat[next] = (k + 1 == count) ? ENDOFCHAIN_ : next + 1;
            ++next;
          }
          return first;
        };
        std::vector<std::uint32_t> fat_ids, difat_ids;
        for (std::size_t k = 0; k < n_fat; ++k)
        {
          fat_ids.push_back(next);
          fat[next++] = FATSECT_;
        }
        for (std::size_t k = 0; k < n_difat; ++k)
        {
          difat_ids.push_back(next);
          fat[next++] = DIFSECT_;
        }
        const std::uint32_t dir_start = allocChain(n_dir);
        const std::uint32_t minifat_start = allocChain(n_minifat);
        const std::uint32_t mini_start = allocChain(n_mini);
        for (std::size_t i = 1; i < nodes_.size(); ++i)
        {
          const Node& n = nodes_[i];
          if (!n.is_storage && n.data.size() >= CUTOFF_) start[i] = allocChain((n.data.size() + S - 1) / S);
        }

        // --- file image
        std::vector<std::uint8_t> file((total + 1) * std::size_t(S), 0);
        auto sectorPtr = [&file, S](std::uint32_t sector) { return file.data() + (std::size_t(sector) + 1) * S; };

        // header
        std::uint8_t* h = file.data();
        const std::uint8_t sig[8] = {0xD0, 0xCF, 0x11, 0xE0, 0xA1, 0xB1, 0x1A, 0xE1};
        std::copy(sig, sig + 8, h);
        put16_(h + 0x18, 0x003E);
        put16_(h + 0x1A, static_cast<std::uint16_t>(version_));
        put16_(h + 0x1C, 0xFFFE);
        put16_(h + 0x1E, static_cast<std::uint16_t>(shift));
        put16_(h + 0x20, 6);
        put32_(h + 0x28, version_ == 3 ? 0 : static_cast<std::uint32_t>(n_dir));
        put32_(h + 0x2C, static_cast<std::uint32_t>(n_fat));
        put32_(h + 0x30, dir_start);
        put32_(h + 0x38, CUTOFF_);
        put32_(h + 0x3C, n_minifat ? minifat_start : ENDOFCHAIN_);
        put32_(h + 0x40, static_cast<std::uint32_t>(n_minifat));
        put32_(h + 0x44, n_difat ? difat_ids[0] : ENDOFCHAIN_);
        put32_(h + 0x48, static_cast<std::uint32_t>(n_difat));
        for (std::size_t k = 0; k < 109; ++k) put32_(h + 0x4C + 4 * k, k < fat_ids.size() ? fat_ids[k] : FREESECT_);

        // DIFAT sectors
        for (std::size_t d = 0; d < n_difat; ++d)
        {
          std::uint8_t* p = sectorPtr(difat_ids[d]);
          for (std::size_t j = 0; j < per_fat - 1; ++j)
          {
            const std::size_t k = 109 + d * (per_fat - 1) + j;
            put32_(p + 4 * j, k < fat_ids.size() ? fat_ids[k] : FREESECT_);
          }
          put32_(p + S - 4, d + 1 < n_difat ? difat_ids[d + 1] : ENDOFCHAIN_);
        }

        // FAT sectors
        for (std::size_t k = 0; k < n_fat; ++k)
        {
          std::uint8_t* p = sectorPtr(fat_ids[k]);
          for (std::size_t j = 0; j < per_fat; ++j) put32_(p + 4 * j, fat[k * per_fat + j]);
        }

        // directory
        std::vector<std::uint32_t> left(nodes_.size(), NOSTREAM_), right(nodes_.size(), NOSTREAM_), child(nodes_.size(), NOSTREAM_);
        std::vector<std::uint8_t> color(nodes_.size(), BLACK_);
        for (std::size_t i = 0; i < nodes_.size(); ++i)
        {
          if (!nodes_[i].is_storage) continue;
          std::vector<std::size_t> kids = nodes_[i].children;
          std::sort(kids.begin(), kids.end(), [this](std::size_t a, std::size_t b) { return less_(nodes_[a].name, nodes_[b].name); });
          std::size_t max_depth = 0;
          depthOf_(0, kids.size(), 0, max_depth);
          child[i] = buildTree_(kids, 0, kids.size(), 0, max_depth, left, right, color);
        }
        {
          std::uint32_t sector = dir_start;
          std::size_t entry = 0;
          for (std::size_t k = 0; k < n_dir; ++k, sector = fat[sector])
          {
            std::uint8_t* p = sectorPtr(sector);
            for (std::size_t j = 0; j < S / 128; ++j, ++entry)
            {
              std::uint8_t* e = p + j * 128;
              put32_(e + 0x44, NOSTREAM_);
              put32_(e + 0x48, NOSTREAM_);
              put32_(e + 0x4C, NOSTREAM_);
              if (entry >= nodes_.size()) continue; // unused entry
              const Node& n = nodes_[entry];
              for (std::size_t c = 0; c < n.name.size(); ++c) put16_(e + 2 * c, static_cast<std::uint16_t>(n.name[c]));
              put16_(e + 0x40, static_cast<std::uint16_t>(2 * (n.name.size() + 1)));
              e[0x42] = entry == 0 ? 5 : (n.is_storage ? 1 : 2);
              e[0x43] = entry == 0 ? BLACK_ : color[entry];
              put32_(e + 0x44, left[entry]);
              put32_(e + 0x48, right[entry]);
              put32_(e + 0x4C, child[entry]);
              if (entry == 0)
              {
                put32_(e + 0x74, n_mini ? mini_start : ENDOFCHAIN_);
                put64_(e + 0x78, mini_stream.size());
              }
              else
              {
                put32_(e + 0x74, start[entry]);
                put64_(e + 0x78, n.data.size());
              }
            }
          }
        }

        // MiniFAT
        for (std::size_t k = 0; k < minifat.size(); ++k)
        {
          const std::size_t byte = k * 4;
          put32_(sectorPtr(static_cast<std::uint32_t>(minifat_start + byte / S)) + byte % S, minifat[k]);
        }
        for (std::size_t k = minifat.size(); k < n_minifat * per_fat; ++k)
        {
          const std::size_t byte = k * 4;
          put32_(sectorPtr(static_cast<std::uint32_t>(minifat_start + byte / S)) + byte % S, FREESECT_);
        }
        // mini stream (contiguous sectors)
        if (n_mini) std::copy(mini_stream.begin(), mini_stream.end(), sectorPtr(mini_start));
        // regular streams (contiguous sectors)
        for (std::size_t i = 1; i < nodes_.size(); ++i)
        {
          const Node& n = nodes_[i];
          if (!n.is_storage && n.data.size() >= CUTOFF_) std::copy(n.data.begin(), n.data.end(), sectorPtr(start[i]));
        }

        std::ofstream out(file_path, std::ios::binary | std::ios::trunc);
        if (!out || !out.write(reinterpret_cast<const char*>(file.data()), static_cast<std::streamsize>(file.size())))
        {
          throw std::runtime_error("CompoundFileTestWriter: cannot write '" + file_path + "'");
        }
      }

    private:
      struct Node
      {
        std::u16string name;
        bool is_storage;
        std::vector<std::uint8_t> data;
        std::vector<std::size_t> children;
      };

      static constexpr std::uint32_t ENDOFCHAIN_ = 0xFFFFFFFEu;
      static constexpr std::uint32_t FREESECT_ = 0xFFFFFFFFu;
      static constexpr std::uint32_t FATSECT_ = 0xFFFFFFFDu;
      static constexpr std::uint32_t DIFSECT_ = 0xFFFFFFFCu;
      static constexpr std::uint32_t NOSTREAM_ = 0xFFFFFFFFu;
      static constexpr std::uint32_t CUTOFF_ = 4096;
      static constexpr std::uint8_t RED_ = 0;
      static constexpr std::uint8_t BLACK_ = 1;

      static void put16_(std::uint8_t* p, std::uint16_t v)
      {
        p[0] = static_cast<std::uint8_t>(v);
        p[1] = static_cast<std::uint8_t>(v >> 8);
      }
      static void put32_(std::uint8_t* p, std::uint64_t v)
      {
        for (int i = 0; i < 4; ++i) p[i] = static_cast<std::uint8_t>(v >> (8 * i));
      }
      static void put64_(std::uint8_t* p, std::uint64_t v)
      {
        for (int i = 0; i < 8; ++i) p[i] = static_cast<std::uint8_t>(v >> (8 * i));
      }

      /// UTF-8 to UTF-16 (BMP and supplementary planes; no validation beyond what is needed)
      static std::u16string toUtf16_(const std::string& s)
      {
        std::u16string out;
        for (std::size_t i = 0; i < s.size();)
        {
          const unsigned char c = static_cast<unsigned char>(s[i]);
          std::uint32_t cp;
          std::size_t len;
          if (c < 0x80) { cp = c; len = 1; }
          else if ((c >> 5) == 0x6) { cp = c & 0x1F; len = 2; }
          else if ((c >> 4) == 0xE) { cp = c & 0x0F; len = 3; }
          else { cp = c & 0x07; len = 4; }
          for (std::size_t k = 1; k < len && i + k < s.size(); ++k) cp = (cp << 6) | (static_cast<unsigned char>(s[i + k]) & 0x3F);
          i += len;
          if (cp >= 0x10000)
          {
            cp -= 0x10000;
            out += static_cast<char16_t>(0xD800 + (cp >> 10));
            out += static_cast<char16_t>(0xDC00 + (cp & 0x3FF));
          }
          else
          {
            out += static_cast<char16_t>(cp);
          }
        }
        return out;
      }

      static std::u16string upper_(std::u16string s)
      {
        for (char16_t& c : s)
        {
          if (c >= u'a' && c <= u'z') c = static_cast<char16_t>(c - u'a' + u'A');
        }
        return s;
      }

      /// MS-CFB sibling order: shorter names first, then by upper-cased code units
      static bool less_(const std::u16string& a, const std::u16string& b)
      {
        if (a.size() != b.size()) return a.size() < b.size();
        return upper_(a) < upper_(b);
      }

      /// maximum node depth of the balanced tree built from [lo, hi)
      static void depthOf_(std::size_t lo, std::size_t hi, std::size_t depth, std::size_t& max_depth)
      {
        if (lo >= hi) return;
        const std::size_t mid = lo + (hi - lo) / 2;
        max_depth = std::max(max_depth, depth);
        depthOf_(lo, mid, depth + 1, max_depth);
        depthOf_(mid + 1, hi, depth + 1, max_depth);
      }

      /// balanced BST from sorted ids; nodes on the deepest level are red, all others black (valid red-black tree)
      static std::uint32_t buildTree_(const std::vector<std::size_t>& ids, std::size_t lo, std::size_t hi, std::size_t depth, std::size_t max_depth,
                                      std::vector<std::uint32_t>& left, std::vector<std::uint32_t>& right, std::vector<std::uint8_t>& color)
      {
        if (lo >= hi) return NOSTREAM_;
        const std::size_t mid = lo + (hi - lo) / 2;
        const std::size_t id = ids[mid];
        color[id] = (depth > 0 && depth == max_depth) ? RED_ : BLACK_;
        left[id] = buildTree_(ids, lo, mid, depth + 1, max_depth, left, right, color);
        right[id] = buildTree_(ids, mid + 1, hi, depth + 1, max_depth, left, right, color);
        return static_cast<std::uint32_t>(id);
      }

      unsigned version_;
      std::vector<Node> nodes_;
    };
  } // namespace Test
} // namespace OpenMS
