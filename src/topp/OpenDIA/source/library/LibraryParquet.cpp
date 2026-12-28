// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

// The OpenDIA Parquet library: one row per fragment, in the order OpenDIA uses it. A PQP is converted on first use.
// Arrow and Parquet are used through libOpenMS (ArrowIOHelpers) only, as in every other TOPP tool.

#include <library/Library.h>

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/FORMAT/ArrowIOHelpers.h>
#include <OpenMS/SYSTEM/PathUtils.h>
#include <OpenMS/SYSTEM/SysInfo.h>

#include <algorithm>
#include <cctype>
#include <chrono>
#include <filesystem>
#include <numeric>
#include <unordered_set>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace OpenMS::OpenDIA
{
  namespace
  {
    using ArrowIOHelpers::ParquetColumn;

    constexpr const char* FORMAT_KEY = "opendia.library.format";
    constexpr const char* FORMAT_VALUE = "opendia_library";
    constexpr const char* SCHEMA_KEY = "opendia.library.schema_version";
    constexpr const char* SCHEMA_VALUE = "1";
    constexpr const char* FRAGMENTS_KEY = "opendia.library.fragments";
    // The PQP a cached copy was made from: its size, modification time and the version of the PQP reading it went
    // through (bump READER_VALUE whenever readLibrary changes what it returns, so old copies are rebuilt).
    constexpr const char* SOURCE_SIZE_KEY = "opendia.source.size";
    constexpr const char* SOURCE_MTIME_KEY = "opendia.source.mtime";
    constexpr const char* READER_KEY = "opendia.source.reader_version";
    constexpr const char* READER_VALUE = "2";
    /// Rows of a row group of the file.
    constexpr Size ROW_GROUP = 1 << 20;
    /// Rows of a row group decoded at a time when a library is read
    constexpr Size READ_BATCH = 1 << 16;
    /// Rows of the columns in memory before they go to the file (a row group continues across them).
    constexpr Size BATCH = 1 << 16;

    // Column order of schema version 1.
    enum Column
    {
      PRECURSOR_INDEX,   ///< Position of the precursor in Library::traml_ids (the PQP PRECURSOR order).
      PRECURSOR_ID,
      TRAML_ID,
      DECOY,
      PRECURSOR_MZ,
      PRECURSOR_CHARGE,
      LIBRARY_RT,
      PRECURSOR_IM,
      SEQUENCE,
      PROTEINS,
      TRANSITION_ID,     ///< Null on a row without fragment.
      PRODUCT_MZ,
      LIBRARY_INTENSITY,
      FRAGMENT_TYPE,
      FRAGMENT_ORDINAL,
      FRAGMENT_CHARGE,
      FRAGMENT_RANK,     ///< 1 = most intense fragment of the precursor (ties in library order).
      COLUMNS
    };

    /// The columns of schema version 1 (without values).
    std::vector<ParquetColumn> schemaV1()
    {
      const auto column = [](const char* name, ParquetColumn::Type type, bool nullable = true)
      {
        ParquetColumn c;
        c.name = name;
        c.type = type;
        c.nullable = nullable;
        return c;
      };
      return {
        column("precursor_index", ParquetColumn::Type::INT32, false),
        column("precursor_id", ParquetColumn::Type::UTF8, false),
        column("traml_id", ParquetColumn::Type::UTF8, false),
        column("decoy", ParquetColumn::Type::BOOL),
        column("precursor_mz", ParquetColumn::Type::DOUBLE),
        column("precursor_charge", ParquetColumn::Type::INT32),
        column("library_rt", ParquetColumn::Type::DOUBLE),
        column("precursor_im", ParquetColumn::Type::DOUBLE),
        column("sequence", ParquetColumn::Type::UTF8),
        column("proteins", ParquetColumn::Type::UTF8_LIST),
        column("transition_id", ParquetColumn::Type::UTF8),
        column("product_mz", ParquetColumn::Type::DOUBLE),
        column("library_intensity", ParquetColumn::Type::DOUBLE),
        column("fragment_type", ParquetColumn::Type::UTF8),
        column("fragment_ordinal", ParquetColumn::Type::INT16),
        column("fragment_charge", ParquetColumn::Type::INT8),
        column("fragment_rank", ParquetColumn::Type::INT32),
      };
    }

    [[noreturn]] void notWritable(const std::string& path)
    {
      throw Exception::FileNotWritable(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, path);
    }

    [[noreturn]] void notReadable(const std::string& path, const std::string& message)
    {
      throw Exception::FileNotReadable(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, path + ": " + message);
    }

    /// A single-threaded reader of @p path. A missing file is FileNotReadable, as every other file that cannot be opened.
    std::unique_ptr<ArrowIOHelpers::ParquetColumnReader> openReader(const std::string& path)
    {
      try
      {
        return std::make_unique<ArrowIOHelpers::ParquetColumnReader>(path, false);
      }
      catch (const Exception::FileNotFound& e)
      {
        notReadable(path, e.what());
      }
    }

    [[noreturn]] void addAfterClose(const char* writer)
    {
      throw Exception::Precondition(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, std::string(writer) + ": add() after close()");
    }

    int threads()
    {
#ifdef _OPENMP
      return std::max(1, omp_get_max_threads());
#else
      return 1;
#endif
    }

    /// The rows of the columns not yet in the file, and the file they go to (a temporary name until it is complete).
    class Batch
    {
    public:
      Batch(const std::string& partial, const std::vector<std::pair<std::string, std::string>>& footer) :
        columns_(schemaV1()),
        stream_(partial, config(), ArrowIOHelpers::keyValueMetadata(footer))
      {
        // A row without fragment has nulls in the fragment columns.
        for (int c = DECOY; c < COLUMNS; ++c) columns_[c].null_rows.reserve(BATCH);
      }

      void precursor(std::int32_t index, std::string_view id, std::string_view traml)
      {
        columns_[PRECURSOR_INDEX].int64_values.push_back(index);
        columns_[PRECURSOR_ID].utf8_values.emplace_back(id);
        columns_[TRAML_ID].utf8_values.emplace_back(traml);
        ++rows_;
      }

      void fragment(bool decoy, double precursor_mz, int charge, double rt, double im, std::string_view sequence,
                    const std::vector<std::string>& proteins, std::string_view transition_id, double product_mz,
                    double intensity, std::string_view type, std::int16_t ordinal, std::int8_t fragment_charge, std::int32_t rank)
      {
        columns_[DECOY].int64_values.push_back(decoy);
        columns_[PRECURSOR_MZ].double_values.push_back(precursor_mz);
        columns_[PRECURSOR_CHARGE].int64_values.push_back(charge);
        columns_[LIBRARY_RT].double_values.push_back(rt);
        columns_[PRECURSOR_IM].double_values.push_back(im);
        columns_[SEQUENCE].utf8_values.emplace_back(sequence);
        columns_[PROTEINS].utf8_lists.push_back(proteins);
        columns_[TRANSITION_ID].utf8_values.emplace_back(transition_id);
        columns_[PRODUCT_MZ].double_values.push_back(product_mz);
        columns_[LIBRARY_INTENSITY].double_values.push_back(intensity);
        columns_[FRAGMENT_TYPE].utf8_values.emplace_back(type);
        columns_[FRAGMENT_ORDINAL].int64_values.push_back(ordinal);
        columns_[FRAGMENT_CHARGE].int64_values.push_back(fragment_charge);
        columns_[FRAGMENT_RANK].int64_values.push_back(rank);
        for (int c = DECOY; c < COLUMNS; ++c) columns_[c].null_rows.push_back(false);
        flush(false);
      }

      void noFragment()
      {
        for (int c = DECOY; c < COLUMNS; ++c)
        {
          ParquetColumn& column = columns_[c];
          switch (column.type)
          {
            case ParquetColumn::Type::DOUBLE:    column.double_values.push_back(0.0); break;
            case ParquetColumn::Type::UTF8:      column.utf8_values.emplace_back(); break;
            case ParquetColumn::Type::UTF8_LIST: column.utf8_lists.emplace_back(); break;
            default:                             column.int64_values.push_back(0); break;
          }
          column.null_rows.push_back(true);
        }
        flush(false);
      }

      /// Writes the rows of a full batch (all rows with @p force) to the file. The final flush of a library without rows
      /// writes the empty table, so the file is a typed library of 0 rows.
      void flush(bool force)
      {
        if (!force && rows_ < BATCH) return;
        if (rows_ == 0 && stream_.rows() != 0) return;
        const auto table = ArrowIOHelpers::tableOfColumns(columns_, rows_, threads());
        if (!table || !stream_.append(table, threads())) notWritable(stream_.filename());
        for (ParquetColumn& c : columns_)
        {
          c.int64_values.clear();
          c.double_values.clear();
          c.utf8_values.clear();
          c.utf8_lists.clear();
          c.null_rows.clear();
        }
        rows_ = 0;
      }

      /// True after close() ended the file (also when a later rename failed).
      bool closed() const { return stream_.closed(); }

      /// Writes the rest and ends the file. A call on an ended file does nothing, so a retry after a failed rename
      /// does not append again.
      void close()
      {
        if (stream_.closed()) return;
        flush(true);
        if (!stream_.close()) notWritable(stream_.filename());
      }

    private:
      static ParquetWriteConfig config()
      {
        ParquetWriteConfig c;
        c.compression = ParquetWriteConfig::Compression::ZSTD;
        c.row_group_size = static_cast<int64_t>(ROW_GROUP);
        c.threads = threads();
        return c;
      }

      std::vector<ParquetColumn> columns_;
      Size rows_ = 0;
      ArrowIOHelpers::ParquetTableStream stream_;
    };

    /// The footer of a library file: format, schema version and @p metadata.
    std::vector<std::pair<std::string, std::string>> footer(const std::vector<std::pair<std::string, std::string>>& metadata,
                                                            std::optional<std::size_t> fragments)
    {
      std::vector<std::pair<std::string, std::string>> keys{{FORMAT_KEY, FORMAT_VALUE}, {SCHEMA_KEY, SCHEMA_VALUE}};
      if (fragments) keys.emplace_back(FRAGMENTS_KEY, std::to_string(*fragments));
      keys.insert(keys.end(), metadata.begin(), metadata.end());
      return keys;
    }

    std::string partialPath(const std::string& path)
    {
      return path + "." + std::to_string(SysInfo::getProcessId()) + "." +
             std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()) + ".tmp";
    }

    /// PQP size and modification time (ns), the key of its Parquet copy.
    std::pair<std::string, std::string> sourceKey(const std::string& pqp)
    {
      return {std::to_string(static_cast<unsigned long long>(std::filesystem::file_size(to_path(pqp)))),
              std::to_string(static_cast<unsigned long long>(std::filesystem::last_write_time(to_path(pqp)).time_since_epoch().count()))};
    }
  }

  bool isParquetLibrary(const std::string& path)
  {
    std::string extension = from_path(to_path(path).extension());
    std::transform(extension.begin(), extension.end(), extension.begin(), [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    return extension == ".parquet";
  }

  std::string parquetCachePath(const std::string& pqp)
  {
    const std::filesystem::path p = to_path(pqp);
    return from_path(p.parent_path() / to_path(from_path(p.stem()) + ".opendia.parquet"));
  }

  LibrarySourceKey librarySourceKey(const std::string& source)
  {
    return sourceKey(source);
  }

  bool isCurrentParquetCopy(const std::string& copy, const LibrarySourceKey& source_key, const std::string& reader_version)
  {
    const auto metadata = readParquetLibraryMetadata(copy);
    const auto has = [&](const char* key, const std::string& value)
    {
      const auto it = metadata.find(key);
      return it != metadata.end() && it->second == value;
    };
    return has(FORMAT_KEY, FORMAT_VALUE) && has(SCHEMA_KEY, SCHEMA_VALUE) && has(READER_KEY, reader_version) &&
           has(SOURCE_SIZE_KEY, source_key.first) && has(SOURCE_MTIME_KEY, source_key.second);
  }

  void writeParquetCopy(const Library& library, const std::string& copy, const std::string& source, const LibrarySourceKey& source_key,
                        const std::string& reader_version)
  {
    writeParquetLibrary(library, copy, {{SOURCE_SIZE_KEY, source_key.first}, {SOURCE_MTIME_KEY, source_key.second}, {READER_KEY, reader_version},
                                        {"opendia.source.path", from_path(std::filesystem::absolute(to_path(source)))}});
  }

  void writeParquetLibrary(const Library& library, const std::string& path, const std::vector<std::pair<std::string, std::string>>& metadata)
  {
    // Precursor index (first position in traml_ids) and compound of every precursor ID.
    std::unordered_map<std::string, std::int32_t> precursor_index;
    precursor_index.reserve(library.traml_ids.size());
    for (std::size_t i = 0; i < library.traml_ids.size(); ++i) precursor_index.try_emplace(library.traml_ids[i].first, static_cast<std::int32_t>(i));
    std::unordered_map<std::string, std::uint32_t> compound_index;
    compound_index.reserve(library.compounds.size());
    for (std::size_t i = 0; i < library.compounds.size(); ++i) compound_index.try_emplace(library.compounds[i].id, static_cast<std::uint32_t>(i));

    // Intensity rank within each precursor (1 = most intense; ties in library order).
    const auto& transitions = library.transitions;
    std::vector<std::int32_t> rank(transitions.size(), 0);
    std::vector<std::uint32_t> compound_of(transitions.size());
    std::vector<bool> covered(library.traml_ids.size(), false);
    {
      std::vector<std::vector<std::uint32_t>> members(library.compounds.size());
      for (std::size_t i = 0; i < transitions.size(); ++i)
      {
        const auto c = compound_index.find(transitions[i].peptide_ref);
        const auto p = precursor_index.find(transitions[i].peptide_ref);
        if (c == compound_index.end() || p == precursor_index.end())
          throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Fragment of a precursor without compound or TRAML_ID",
                                        transitions[i].peptide_ref);
        compound_of[i] = c->second;
        covered[p->second] = true;
        members[c->second].push_back(static_cast<std::uint32_t>(i));
      }
      for (auto& m : members)
      {
        std::stable_sort(m.begin(), m.end(), [&](std::uint32_t a, std::uint32_t b) { return transitions[a].library_intensity > transitions[b].library_intensity; });
        for (std::size_t r = 0; r < m.size(); ++r) rank[m[r]] = static_cast<std::int32_t>(r + 1);
      }
    }

    const std::string partial = partialPath(path);
    std::error_code ignored;
    std::filesystem::remove(to_path(partial), ignored);
    try
    {
      Batch batch(partial, footer(metadata, transitions.size()));
      for (std::size_t i = 0; i < transitions.size(); ++i)
      {
        const auto& t = transitions[i];
        const auto& c = library.compounds[compound_of[i]];
        const std::int32_t p = precursor_index.at(t.peptide_ref);
        batch.precursor(p, t.peptide_ref, library.traml_ids[p].second);
        batch.fragment(t.decoy, t.precursor_mz, c.charge, c.rt, t.precursor_im, c.sequence, c.protein_refs, t.transition_name,
                       t.product_mz, t.library_intensity, t.fragment_type, t.fragment_nr, t.fragment_charge, rank[i]);
      }
      // Precursors without fragments (and repeated PRECURSOR IDs) keep their TRAML_ID, after all fragments.
      for (std::size_t p = 0; p < library.traml_ids.size(); ++p)
      {
        if (covered[p] && precursor_index.at(library.traml_ids[p].first) == static_cast<std::int32_t>(p)) continue;
        batch.precursor(static_cast<std::int32_t>(p), library.traml_ids[p].first, library.traml_ids[p].second);
        batch.noFragment();
      }
      batch.close();
      std::filesystem::rename(to_path(partial), to_path(path));
    }
    catch (...)
    {
      std::filesystem::remove(to_path(partial), ignored);
      throw;
    }
  }

  struct ParquetLibraryWriter::Impl
  {
    std::string path, partial;
    std::optional<Batch> batch;
    bool closed = false;
  };

  ParquetLibraryWriter::ParquetLibraryWriter(const std::string& path, const std::vector<std::pair<std::string, std::string>>& metadata) :
    impl_(std::make_unique<Impl>())
  {
    impl_->path = path;
    impl_->partial = partialPath(path);
    std::error_code ignored;
    std::filesystem::remove(to_path(impl_->partial), ignored);
    // The fragment count is not known up front; it is only a capacity hint for the readers, so it is left out.
    impl_->batch.emplace(impl_->partial, footer(metadata, std::nullopt));
  }

  ParquetLibraryWriter::~ParquetLibraryWriter()
  {
    if (impl_ && !impl_->closed)
    {
      impl_->batch.reset(); // (an unfinished stream removes its file)
      std::error_code ignored;
      std::filesystem::remove(to_path(impl_->partial), ignored);
    }
  }

  void ParquetLibraryWriter::add(const ParquetLibraryWriter::Precursor& p,
                                 const std::vector<ParquetLibraryWriter::Fragment>& fragments)
  {
    // An ended stream (close() with a failed rename) cannot take more rows.
    if (impl_->closed || impl_->batch->closed()) addAfterClose("ParquetLibraryWriter");
    if (fragments.empty())
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Precursor without fragments", std::string(p.id));
    if (precursors_ >= static_cast<std::size_t>(std::numeric_limits<std::int32_t>::max()))
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Too many library precursors", std::string(p.id));
    std::vector<std::uint32_t> order(fragments.size());
    std::iota(order.begin(), order.end(), 0u);
    std::stable_sort(order.begin(), order.end(), [&](auto a, auto b) { return fragments[a].intensity > fragments[b].intensity; });
    std::vector<std::int32_t> rank(fragments.size());
    for (std::size_t r = 0; r < order.size(); ++r) rank[order[r]] = static_cast<std::int32_t>(r + 1);
    const auto index = static_cast<std::int32_t>(precursors_);
    for (std::size_t i = 0; i < fragments.size(); ++i)
    {
      const auto& f = fragments[i];
      impl_->batch->precursor(index, p.id, p.traml_id);
      impl_->batch->fragment(p.decoy, p.mz, p.charge, p.rt, p.im, p.sequence, *p.proteins, f.transition_id, f.product_mz,
                             f.intensity, f.type, f.ordinal, f.charge, rank[i]);
    }
    ++precursors_;
    fragments_ += fragments.size();
  }

  void ParquetLibraryWriter::close()
  {
    if (impl_->closed) return;
    impl_->batch->close();
    std::filesystem::rename(to_path(impl_->partial), to_path(impl_->path));
    impl_->closed = true;
  }

  namespace
  {
    constexpr const char* STORE_FORMAT_VALUE = "opendia_fragment_store";

    std::vector<ParquetColumn> storeColumns()
    {
      const auto column = [](const char* name, ParquetColumn::Type type)
      {
        ParquetColumn c;
        c.name = name;
        c.type = type;
        c.nullable = false;
        return c;
      };
      return {column("precursor", ParquetColumn::Type::INT64), column("product_mz", ParquetColumn::Type::DOUBLE),
              column("library_intensity", ParquetColumn::Type::DOUBLE), column("fragment_type", ParquetColumn::Type::INT8),
              column("fragment_ordinal", ParquetColumn::Type::INT16), column("fragment_charge", ParquetColumn::Type::INT8)};
    }
  }

  struct FragmentStoreWriter::Impl
  {
    std::string path, partial;
    std::vector<ParquetColumn> columns = storeColumns();
    Size rows = 0;
    std::optional<ArrowIOHelpers::ParquetTableStream> stream;
    bool closed = false;

    void flush(bool force)
    {
      if (rows == 0 || (!force && rows < ROW_GROUP)) return;
      const auto table = ArrowIOHelpers::tableOfColumns(columns, rows, threads());
      if (!table || !stream->append(table, threads())) notWritable(stream->filename());
      for (ParquetColumn& c : columns)
      {
        c.int64_values.clear();
        c.double_values.clear();
      }
      rows = 0;
    }
  };

  FragmentStoreWriter::FragmentStoreWriter(const std::string& path) : impl_(std::make_unique<Impl>())
  {
    impl_->path = path;
    impl_->partial = partialPath(path);
    std::error_code ignored;
    std::filesystem::remove(to_path(impl_->partial), ignored);
    ParquetWriteConfig c;
    c.compression = ParquetWriteConfig::Compression::ZSTD;
    c.row_group_size = static_cast<int64_t>(ROW_GROUP);
    c.threads = threads();
    impl_->stream.emplace(impl_->partial, c, ArrowIOHelpers::keyValueMetadata({{FORMAT_KEY, STORE_FORMAT_VALUE}, {SCHEMA_KEY, SCHEMA_VALUE}}));
  }

  FragmentStoreWriter::~FragmentStoreWriter()
  {
    if (impl_ && !impl_->closed)
    {
      impl_->stream.reset(); // (an unfinished stream removes its file)
      std::error_code ignored;
      std::filesystem::remove(to_path(impl_->partial), ignored);
    }
  }

  void FragmentStoreWriter::add(const StoredFragment& f)
  {
    // An ended stream (close() with a failed rename) cannot take more rows.
    if (impl_->closed || impl_->stream->closed()) addAfterClose("FragmentStoreWriter");
    auto& c = impl_->columns;
    c[0].int64_values.push_back(static_cast<Int64>(f.precursor));
    c[1].double_values.push_back(f.product_mz);
    c[2].double_values.push_back(f.intensity);
    c[3].int64_values.push_back(f.type);
    c[4].int64_values.push_back(f.ordinal);
    c[5].int64_values.push_back(f.charge);
    ++impl_->rows;
    ++fragments_;
    impl_->flush(false);
  }

  void FragmentStoreWriter::close()
  {
    if (impl_->closed) return;
    // A closed stream is a complete file: a call after a failed rename only renames it again.
    if (!impl_->stream->closed())
    {
      // A store without rows still gets its schema: an empty table (the stream writes nothing without an append).
      if (fragments_ == 0)
      {
        const auto table = ArrowIOHelpers::tableOfColumns(impl_->columns, 0, 1);
        if (!table || !impl_->stream->append(table, 1)) notWritable(impl_->stream->filename());
      }
      impl_->flush(true);
      if (!impl_->stream->close()) notWritable(impl_->stream->filename());
    }
    std::filesystem::rename(to_path(impl_->partial), to_path(impl_->path));
    impl_->closed = true;
  }

  void visitFragmentStore(const std::string& path, const std::function<void(const StoredFragment&)>& visit)
  {
    const auto opened = openReader(path);
    const ArrowIOHelpers::ParquetColumnReader& reader = *opened;
    const auto metadata = reader.metadata();
    const auto format = metadata.find(FORMAT_KEY);
    const auto version = metadata.find(SCHEMA_KEY);
    if (format == metadata.end() || format->second != STORE_FORMAT_VALUE || version == metadata.end() || version->second != SCHEMA_VALUE)
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, path + ": not an OpenDIA fragment store", FORMAT_KEY);
    const auto expected = storeColumns();
    const auto& fields = reader.fields();
    if (fields.size() != expected.size())
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, path + ": unexpected number of columns", std::to_string(fields.size()));
    std::vector<Size> columns;
    for (std::size_t c = 0; c < expected.size(); ++c)
    {
      // Every column is required (non-nullable): a nullable column could hold a null value, read as 0.
      if (fields[c].name != expected[c].name || fields[c].type != expected[c].type || fields[c].nullable)
        throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, path + ": unexpected column", fields[c].name);
      columns.push_back(c);
    }
    for (Size g = 0; g < reader.rowGroups(); ++g)
    {
      const auto v = reader.readRowGroup(g, columns);
      const std::size_t rows = v[0].int64_values.size();
      for (std::size_t r = 0; r < rows; ++r)
      {
        StoredFragment f;
        f.precursor = static_cast<std::uint64_t>(v[0].int64_values[r]);
        f.product_mz = v[1].double_values[r];
        f.intensity = v[2].double_values[r];
        f.type = static_cast<char>(v[3].int64_values[r]);
        f.ordinal = static_cast<std::int16_t>(v[4].int64_values[r]);
        f.charge = static_cast<std::int8_t>(v[5].int64_values[r]);
        visit(f);
      }
    }
  }

  std::unordered_map<std::string, std::string> readParquetLibraryMetadata(const std::string& path)
  {
    std::error_code error;
    if (!std::filesystem::is_regular_file(to_path(path), error)) return {};
    try
    {
      const ArrowIOHelpers::ParquetColumnReader reader(path);
      const auto metadata = reader.metadata();
      return {metadata.begin(), metadata.end()};
    }
    catch (const Exception::BaseException&)
    {
      return {};
    }
  }

  std::vector<std::pair<std::string, std::string>> visitParquetLibrary(const std::string& path, LibraryVisitor& visitor)
  {
    // Single-threaded decode: on the 600k-precursor Astral libraries threaded decoding saved 1.7 s but left 0.62 GB
    // more peak resident memory (worker-thread malloc arenas).
    const auto opened = openReader(path);
    const ArrowIOHelpers::ParquetColumnReader& reader = *opened;
    const auto metadata = reader.metadata();
    const auto format = metadata.find(FORMAT_KEY);
    const auto version = metadata.find(SCHEMA_KEY);
    if (format == metadata.end() || format->second != FORMAT_VALUE)
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, path + ": not an OpenDIA Parquet library", FORMAT_KEY);
    if (version == metadata.end() || version->second != SCHEMA_VALUE)
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, path + ": unsupported OpenDIA library schema version",
                                    version == metadata.end() ? "" : version->second);
    const auto expected = schemaV1();
    const auto& fields = reader.fields();
    if (fields.size() != expected.size())
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, path + ": unexpected number of columns", std::to_string(fields.size()));
    for (std::size_t c = 0; c < expected.size(); ++c)
    {
      if (fields[c].name != expected[c].name || fields[c].type != expected[c].type)
        throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, path + ": unexpected column", fields[c].name);
    }

    if (const auto n = metadata.find(FRAGMENTS_KEY); n != metadata.end()) visitor.expect(std::stoull(n->second));
    std::vector<Size> all(COLUMNS);
    std::iota(all.begin(), all.end(), Size{0});
    std::vector<std::pair<std::string, std::string>> traml_ids;
    std::vector<bool> has_traml;
    std::vector<std::string_view> protein_views;
    // A row group (up to 2^20 rows) is read in batches: only one batch is decoded and copied at a time.
    const auto visitBatch = [&](std::vector<ArrowIOHelpers::ParquetColumnValues>& columns) {
      const auto& index = columns[PRECURSOR_INDEX];
      const auto& id = columns[PRECURSOR_ID];
      const auto& traml = columns[TRAML_ID];
      const auto& decoy = columns[DECOY];
      const auto& precursor_mz = columns[PRECURSOR_MZ];
      const auto& charge = columns[PRECURSOR_CHARGE];
      const auto& rt = columns[LIBRARY_RT];
      const auto& im = columns[PRECURSOR_IM];
      const auto& sequence = columns[SEQUENCE];
      const auto& proteins = columns[PROTEINS];
      const auto& transition = columns[TRANSITION_ID];
      const auto& product_mz = columns[PRODUCT_MZ];
      const auto& intensity = columns[LIBRARY_INTENSITY];
      const auto& type = columns[FRAGMENT_TYPE];
      const auto& ordinal = columns[FRAGMENT_ORDINAL];
      const auto& fragment_charge = columns[FRAGMENT_CHARGE];
      const auto real = [](const ArrowIOHelpers::ParquetColumnValues& c, Size r, double missing) { return c.isNull(r) ? missing : c.double_values[r]; };
      const auto integer = [](const ArrowIOHelpers::ParquetColumnValues& c, Size r, std::int64_t missing) { return c.isNull(r) ? missing : c.int64_values[r]; };
      // Every row of a precursor carries the same precursor fields, so its protein list is decoded once per run of rows.
      std::int64_t proteins_of = -1;
      for (Size r = 0; r < index.int64_values.size(); ++r)
      {
        const std::int64_t p = index.int64_values[r];
        if (p < 0) throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, path + ": negative precursor_index", std::to_string(p));
        if (static_cast<std::size_t>(p) >= traml_ids.size())
        {
          traml_ids.resize(p + 1);
          has_traml.resize(p + 1, false);
        }
        if (!has_traml[p])
        {
          traml_ids[p] = {std::string(id.string(r)), std::string(traml.string(r))};
          has_traml[p] = true;
        }
        if (transition.isNull(r)) continue;
        FragmentView f;
        f.precursor_id = id.string(r);
        f.transition_id = transition.string(r);
        f.fragment_type = type.string(r);
        f.library_intensity = real(intensity, r, 0.0);
        f.product_mz = real(product_mz, r, 0.0);
        f.precursor_mz = real(precursor_mz, r, 0.0);
        f.precursor_im = real(im, r, -1.0);
        f.fragment_charge = static_cast<std::int8_t>(integer(fragment_charge, r, 0));
        f.fragment_nr = static_cast<std::int16_t>(integer(ordinal, r, -1));
        f.decoy = integer(decoy, r, 0) != 0;
        if (p != proteins_of)
        {
          protein_views.clear();
          if (!proteins.isNull(r))
          {
            for (std::int64_t k = proteins.list_offsets[r]; k < proteins.list_offsets[r + 1]; ++k) protein_views.push_back(proteins.string(k));
          }
          proteins_of = p;
        }
        PrecursorView c;
        c.id = f.precursor_id;
        c.sequence = sequence.string(r);
        c.rt = real(rt, r, 0.0);
        c.drift_time = f.precursor_im;
        c.charge = static_cast<int>(integer(charge, r, 0));
        c.proteins = &protein_views;
        visitor.fragment(f, c);
      }
    };
    for (Size g = 0; g < reader.rowGroups(); ++g)
    {
      try
      {
        reader.readRowGroup(g, all, READ_BATCH, visitBatch);
      }
      catch (const Exception::FileNotReadable& e)
      {
        notReadable(path, e.what());
      }
    }
    if (std::find(has_traml.begin(), has_traml.end(), false) != has_traml.end())
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, path + ": precursor_index has gaps", "");
    return traml_ids;
  }

  Library readParquetLibrary(const std::string& path)
  {
    LibraryBuilder builder;
    auto traml_ids = visitParquetLibrary(path, builder);
    builder.library.traml_ids = std::move(traml_ids);
    return std::move(builder.library);
  }

  std::vector<std::pair<std::string, std::string>> visitAnyLibrary(const std::string& path, LibraryVisitor& visitor,
                                                                   const std::function<void(const std::string&)>& log,
                                                                   std::size_t cache_min_transitions)
  {
    const auto say = [&](const std::string& line) { if (log) log(line); };
    if (isParquetLibrary(path)) return visitParquetLibrary(path, visitor);

    const std::string cache = parquetCachePath(path);
    const auto key = sourceKey(path);
    if (isCurrentParquetCopy(cache, key, READER_VALUE))
    {
      try
      {
        auto traml_ids = visitParquetLibrary(cache, visitor);
        say("Library: reading " + cache + " (Parquet copy of " + path + ")");
        return traml_ids;
      }
      catch (const std::exception& e)
      {
        visitor.reset();
        say("Library: cannot read " + cache + " (" + e.what() + "); reading the PQP");
      }
    }

    Library lib = readLibrary(path);
    if (lib.transitions.size() >= cache_min_transitions)
    {
      const auto start = std::chrono::steady_clock::now();
      try
      {
        writeParquetCopy(lib, cache, path, key, READER_VALUE);
        const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        say("Library: wrote Parquet copy " + cache + " (" + std::to_string(std::filesystem::file_size(to_path(cache)) >> 20) + " MiB in " +
            std::to_string(static_cast<long>(seconds + 0.5)) + " s); later runs read it instead of the PQP");
      }
      catch (const std::exception& e)
      {
        say(std::string("Library: no Parquet copy written (") + e.what() + "); reading the PQP each run");
      }
    }
    visitLibrary(lib, visitor);
    return std::move(lib.traml_ids);
  }

  Library readAnyLibrary(const std::string& path, const std::function<void(const std::string&)>& log, std::size_t cache_min_transitions)
  {
    if (!isParquetLibrary(path))
    {
      // Without a usable Parquet copy the PQP is read into a Library anyway: return it instead of rebuilding it.
      const std::string cache = parquetCachePath(path);
      const auto key = sourceKey(path);
      if (!isCurrentParquetCopy(cache, key, READER_VALUE))
      {
        const auto say = [&](const std::string& line) { if (log) log(line); };
        Library lib = readLibrary(path);
        if (lib.transitions.size() < cache_min_transitions) return lib;
        const auto start = std::chrono::steady_clock::now();
        try
        {
          writeParquetCopy(lib, cache, path, key, READER_VALUE);
          const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
          say("Library: wrote Parquet copy " + cache + " (" + std::to_string(std::filesystem::file_size(to_path(cache)) >> 20) + " MiB in " +
              std::to_string(static_cast<long>(seconds + 0.5)) + " s); later runs read it instead of the PQP");
        }
        catch (const std::exception& e)
        {
          say(std::string("Library: no Parquet copy written (") + e.what() + "); reading the PQP each run");
        }
        return lib;
      }
    }
    LibraryBuilder builder;
    auto traml_ids = visitAnyLibrary(path, builder, log, cache_min_transitions);
    builder.library.traml_ids = std::move(traml_ids);
    return std::move(builder.library);
  }
}
