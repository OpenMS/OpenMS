// --------------------------------------------------------------------------
//                   OpenMS -- Open-Source Mass Spectrometry
// --------------------------------------------------------------------------
// Copyright The OpenMS Team -- Eberhard Karls University Tuebingen,
// ETH Zurich, and Freie Universitaet Berlin 2002-2024.
//
// This software is released under a three-clause BSD license.
// --------------------------------------------------------------------------
// Zero-copy Arrow export for pyOpenMS via nanobind
// --------------------------------------------------------------------------

#include <nanobind/nanobind.h>
#include <nanobind/stl/map.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/KERNEL/FeatureMap.h>
#include <OpenMS/KERNEL/ConsensusMap.h>
#include <OpenMS/METADATA/ProteinIdentification.h>
#include <OpenMS/FORMAT/ArrowTableStream.h>
#include <OpenMS/FORMAT/MSExperimentArrowExport.h>
#include <OpenMS/FORMAT/IdentificationDataArrow.h>

#include <cctype>
#include <cstdint>

namespace nb = nanobind;
using OpenMS::ArrowTableStream;

static constexpr char stream_capsule_name[] = "arrow_array_stream";

// An object with the Arrow PyCapsule interface that hands out the exported stream, which the capsule then owns.
template <typename Stream>
static nb::object stream_producer(Stream& stream)
{
    const nb::capsule capsule(stream.get(), stream_capsule_name, [](void* ptr) noexcept {
        ArrowTableStream::destroy(static_cast<ArrowArrayStream*>(ptr));
    });
    stream.release();
    const auto producer = nb::module_::import_("types").attr("SimpleNamespace")();
    producer.attr("__arrow_c_stream__") = nb::cpp_function(
        [capsule](nb::object) { return capsule; }, nb::arg("requested_schema") = nb::none());
    return producer;
}

template <typename Export>
static nb::object to_pyarrow(Export&& export_stream)
{
    const auto pa = nb::module_::import_("pyarrow");
    auto stream = [&] {
        nb::gil_scoped_release release;
        return export_stream();
    }();

    if (nb::hasattr(pa.attr("Table"), "__arrow_c_stream__")) {
        return pa.attr("table")(stream_producer(stream));
    }

    // Older PyArrow versions support the same C stream ABI but not PyCapsules.
    return pa.attr("RecordBatchReader").attr("_import_from_c")(
        reinterpret_cast<std::uintptr_t>(stream.get())).attr("read_all")();
}

// A pyarrow.RecordBatchReader that reads the exported stream batch by batch.
template <typename Export>
static nb::object to_pyarrow_reader(Export&& export_stream)
{
    const auto pa = nb::module_::import_("pyarrow");
    auto stream = [&] {
        nb::gil_scoped_release release;
        return export_stream();
    }();
    const auto reader_type = pa.attr("RecordBatchReader");
    if (nb::hasattr(reader_type, "from_stream")) {
        return reader_type.attr("from_stream")(stream_producer(stream));
    }
    // Older PyArrow versions: the import moves the stream out of its storage, which is freed here.
    return reader_type.attr("_import_from_c")(reinterpret_cast<std::uintptr_t>(stream.get()));
}

// The Arrow C stream of an object with the Arrow PyCapsule interface (pyarrow tables and readers, pandas, polars, ...).
// The capsule owns the struct; libOpenMS consumes the stream.
struct ArrowStreamInput
{
    nb::object capsule;
    ArrowArrayStream* stream;
};
static ArrowStreamInput arrow_stream_of(const nb::object& obj, const char* type_error)
{
    if (!nb::hasattr(obj, "__arrow_c_stream__")) throw nb::type_error(type_error);
    nb::object capsule = obj.attr("__arrow_c_stream__")();
    auto* stream = static_cast<ArrowArrayStream*>(PyCapsule_GetPointer(capsule.ptr(), stream_capsule_name));
    if (!stream) throw nb::python_error();
    return {std::move(capsule), stream};
}

// Runs a call into libOpenMS without the GIL; invalid input (Exception::InvalidParameter) raises ValueError.
template <typename Call>
static auto call_without_gil(Call&& call)
{
    try
    {
        nb::gil_scoped_release release;
        return call();
    }
    catch (const OpenMS::Exception::InvalidParameter& e)
    {
        throw nb::value_error(e.what());
    }
}

template <typename Import>
static bool from_pyarrow(const nb::object& pa_table, Import&& import_stream)
{
    const auto pa = nb::module_::import_("pyarrow");
    const auto table_type = pa.attr("Table");
    if (!nb::isinstance(pa_table, table_type))
        throw nb::type_error("Expected a pyarrow.Table");

    // Align chunks before streaming: otherwise a fragmented column splits
    // contiguous columns too, and OpenMS's table converters copy them to rejoin them.
    const auto aligned_table = table_type.attr("combine_chunks")(pa_table);
    // Use PyArrow's native TableBatchReader, not a subclass's stream provider.
    // The table and capsule/reader outlive the import, including its buffer releases.
    const auto read = [&](ArrowArrayStream* stream) {
        nb::gil_scoped_release release;
        return import_stream(stream);
    };
    if (nb::hasattr(table_type, "__arrow_c_stream__")) {
        const auto capsule = table_type.attr("__arrow_c_stream__")(aligned_table);
        auto* stream = static_cast<ArrowArrayStream*>(PyCapsule_GetPointer(capsule.ptr(), stream_capsule_name));
        if (!stream)
            throw nb::python_error();
        return read(stream);
    }

    const auto reader = table_type.attr("to_reader")(aligned_table);
    auto stream = ArrowTableStream::allocate();
    reader.attr("_export_to_c")(reinterpret_cast<std::uintptr_t>(stream.get()));
    return read(stream.get());
}

NB_MODULE(_arrow_zerocopy, m) {
    m.doc() = "Zero-copy Arrow export from OpenMS MSExperiment.\n\n"
              "This module provides zero-copy export of MS data to Apache Arrow format "
              "using the Arrow C Stream Interface.\n\n"
              ".. warning::\n"
              "    **EXPERIMENTAL API**: This module is experimental and may change.";

    m.def("spectra_to_arrow",
        [](nb::object exp_obj,
           std::string format,
           nb::object ms_levels_obj,
           double min_rt,
           double max_rt,
           double min_mz,
           double max_mz,
           nb::object columns_obj,
           bool include_precursor_info,
           bool include_ion_mobility) -> nb::object
        {
            // Cast to C++ reference via nanobind
            const auto& exp = nb::cast<const OpenMS::MSExperiment&>(exp_obj);

            // Build config
            OpenMS::ArrowSpectraExportConfig config;

            // Format
            std::string fmt = format;
            for (auto& c : fmt) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
            if (fmt == "long")
                config.format = OpenMS::ArrowExportFormat::Long;
            else if (fmt == "semi_wide")
                config.format = OpenMS::ArrowExportFormat::SemiWide;
            else
                throw nb::value_error(("format must be 'long' or 'semi_wide', got '" + format + "'").c_str());

            config.min_rt = min_rt;
            config.max_rt = max_rt;
            config.min_mz = min_mz;
            config.max_mz = max_mz;
            config.include_precursor_info = include_precursor_info;
            config.include_ion_mobility = include_ion_mobility;

            // ms_levels
            if (!ms_levels_obj.is_none()) {
                for (auto item : ms_levels_obj) {
                    config.ms_levels.push_back(nb::cast<unsigned int>(item));
                }
            }

            // columns
            if (!columns_obj.is_none()) {
                for (auto item : columns_obj) {
                    config.columns.push_back(nb::cast<std::string>(item));
                }
            }

            return to_pyarrow([&] { return ArrowTableStream::exportSpectra(exp, config); });
        },
        nb::arg("exp"),
        nb::arg("format") = "long",
        nb::arg("ms_levels") = nb::none(),
        nb::arg("min_rt") = 0.0,
        nb::arg("max_rt") = 0.0,
        nb::arg("min_mz") = 0.0,
        nb::arg("max_mz") = 0.0,
        nb::arg("columns") = nb::none(),
        nb::arg("include_precursor_info") = true,
        nb::arg("include_ion_mobility") = true,
        "Export spectra to Arrow Table using the zero-copy C Stream Interface.\n\n"
        ".. warning::\n"
        "    **EXPERIMENTAL API**: This function is experimental and may change."
    );

    m.def("chromatograms_to_arrow",
        [](nb::object exp_obj,
           std::string format,
           double min_rt,
           double max_rt,
           nb::object columns_obj) -> nb::object
        {
            const auto& exp = nb::cast<const OpenMS::MSExperiment&>(exp_obj);

            OpenMS::ArrowChromatogramExportConfig config;

            std::string fmt = format;
            for (auto& c : fmt) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
            if (fmt == "long")
                config.format = OpenMS::ArrowExportFormat::Long;
            else if (fmt == "semi_wide")
                config.format = OpenMS::ArrowExportFormat::SemiWide;
            else
                throw nb::value_error(("format must be 'long' or 'semi_wide', got '" + format + "'").c_str());

            config.min_rt = min_rt;
            config.max_rt = max_rt;

            if (!columns_obj.is_none()) {
                for (auto item : columns_obj) {
                    config.columns.push_back(nb::cast<std::string>(item));
                }
            }

            return to_pyarrow([&] { return ArrowTableStream::exportChromatograms(exp, config); });
        },
        nb::arg("exp"),
        nb::arg("format") = "long",
        nb::arg("min_rt") = 0.0,
        nb::arg("max_rt") = 0.0,
        nb::arg("columns") = nb::none(),
        "Export chromatograms to Arrow Table using the zero-copy C Stream Interface.\n\n"
        ".. warning::\n"
        "    **EXPERIMENTAL API**: This function is experimental and may change."
    );

    // -----------------------------------------------------------------------
    // FeatureMapArrowIO — zero-copy Arrow export/import
    // -----------------------------------------------------------------------

    m.def("featuremap_features_to_arrow",
        [](nb::object fmap_obj) -> nb::object
        {
            const auto& fmap = nb::cast<const OpenMS::FeatureMap&>(fmap_obj);
            return to_pyarrow([&] { return ArrowTableStream::exportFeatures(fmap); });
        },
        nb::arg("feature_map"),
        "Export FeatureMap features to a PyArrow Table (zero-copy).\n\n"
        ".. warning::\n"
        "    **EXPERIMENTAL API**: This function is experimental and may change."
    );

    m.def("featuremap_psms_to_arrow",
        [](nb::object fmap_obj) -> nb::object
        {
            const auto& fmap = nb::cast<const OpenMS::FeatureMap&>(fmap_obj);
            return to_pyarrow([&] { return ArrowTableStream::exportPSMs(fmap); });
        },
        nb::arg("feature_map"),
        "Export FeatureMap PSMs to a PyArrow Table (zero-copy).\n\n"
        ".. warning::\n"
        "    **EXPERIMENTAL API**: This function is experimental and may change."
    );

    m.def("featuremap_import_features_from_arrow",
        [](nb::object pa_table, nb::object fmap_obj) -> bool
        {
            auto& fmap = nb::cast<OpenMS::FeatureMap&>(fmap_obj);
            return from_pyarrow(pa_table, [&](auto* stream) { return ArrowTableStream::importFeatures(stream, fmap); });
        },
        nb::arg("table"), nb::arg("feature_map"),
        "Import features from a PyArrow Table into a FeatureMap (zero-copy).\n\n"
        ".. warning::\n"
        "    **EXPERIMENTAL API**: This function is experimental and may change."
    );

    m.def("featuremap_import_psms_from_arrow",
        [](nb::object pa_table, nb::object fmap_obj) -> bool
        {
            auto& fmap = nb::cast<OpenMS::FeatureMap&>(fmap_obj);
            return from_pyarrow(pa_table, [&](auto* stream) { return ArrowTableStream::importPSMs(stream, fmap); });
        },
        nb::arg("table"), nb::arg("feature_map"),
        "Import PSMs from a PyArrow Table into a FeatureMap (zero-copy).\n\n"
        ".. warning::\n"
        "    **EXPERIMENTAL API**: This function is experimental and may change."
    );

    // -----------------------------------------------------------------------
    // ConsensusMapArrowIO — zero-copy Arrow export/import
    // -----------------------------------------------------------------------

    m.def("consensusmap_features_to_arrow",
        [](nb::object cmap_obj) -> nb::object
        {
            const auto& cmap = nb::cast<const OpenMS::ConsensusMap&>(cmap_obj);
            return to_pyarrow([&] { return ArrowTableStream::exportFeatures(cmap); });
        },
        nb::arg("consensus_map"),
        "Export ConsensusMap features to a PyArrow Table (zero-copy).\n\n"
        ".. warning::\n"
        "    **EXPERIMENTAL API**: This function is experimental and may change."
    );

    m.def("consensusmap_psms_to_arrow",
        [](nb::object cmap_obj) -> nb::object
        {
            const auto& cmap = nb::cast<const OpenMS::ConsensusMap&>(cmap_obj);
            return to_pyarrow([&] { return ArrowTableStream::exportPSMs(cmap); });
        },
        nb::arg("consensus_map"),
        "Export ConsensusMap PSMs to a PyArrow Table (zero-copy).\n\n"
        ".. warning::\n"
        "    **EXPERIMENTAL API**: This function is experimental and may change."
    );

    m.def("consensusmap_import_features_from_arrow",
        [](nb::object pa_table, nb::object cmap_obj) -> bool
        {
            auto& cmap = nb::cast<OpenMS::ConsensusMap&>(cmap_obj);
            return from_pyarrow(pa_table, [&](auto* stream) { return ArrowTableStream::importFeatures(stream, cmap); });
        },
        nb::arg("table"), nb::arg("consensus_map"),
        "Import features from a PyArrow Table into a ConsensusMap (zero-copy).\n\n"
        ".. warning::\n"
        "    **EXPERIMENTAL API**: This function is experimental and may change."
    );

    m.def("consensusmap_import_psms_from_arrow",
        [](nb::object pa_table, nb::object cmap_obj) -> bool
        {
            auto& cmap = nb::cast<OpenMS::ConsensusMap&>(cmap_obj);
            return from_pyarrow(pa_table, [&](auto* stream) { return ArrowTableStream::importPSMs(stream, cmap); });
        },
        nb::arg("table"), nb::arg("consensus_map"),
        "Import PSMs from a PyArrow Table into a ConsensusMap (zero-copy).\n\n"
        ".. warning::\n"
        "    **EXPERIMENTAL API**: This function is experimental and may change."
    );

    // -----------------------------------------------------------------------
    // ProteinIdentificationArrowIO — zero-copy Arrow export/import
    // -----------------------------------------------------------------------

    m.def("protein_ids_proteins_to_arrow",
        [](nb::object prot_ids_obj) -> nb::object
        {
            auto prot_ids = nb::cast<std::vector<OpenMS::ProteinIdentification>>(prot_ids_obj);
            return to_pyarrow([&] { return ArrowTableStream::exportProteins(prot_ids); });
        },
        nb::arg("protein_identifications"),
        "Export protein hits to a PyArrow Table (zero-copy).\n\n"
        ".. warning::\n"
        "    **EXPERIMENTAL API**: This function is experimental and may change."
    );

    m.def("protein_ids_groups_to_arrow",
        [](nb::object prot_ids_obj) -> nb::object
        {
            auto prot_ids = nb::cast<std::vector<OpenMS::ProteinIdentification>>(prot_ids_obj);
            return to_pyarrow([&] { return ArrowTableStream::exportProteinGroups(prot_ids); });
        },
        nb::arg("protein_identifications"),
        "Export protein groups to a PyArrow Table (zero-copy).\n\n"
        ".. warning::\n"
        "    **EXPERIMENTAL API**: This function is experimental and may change."
    );

    m.def("protein_ids_search_params_to_arrow",
        [](nb::object prot_ids_obj) -> nb::object
        {
            auto prot_ids = nb::cast<std::vector<OpenMS::ProteinIdentification>>(prot_ids_obj);
            return to_pyarrow([&] { return ArrowTableStream::exportSearchParams(prot_ids); });
        },
        nb::arg("protein_identifications"),
        "Export search parameters to a PyArrow Table (zero-copy).\n\n"
        ".. warning::\n"
        "    **EXPERIMENTAL API**: This function is experimental and may change."
    );

    // Import methods: std::vector<ProteinIdentification>& is an output param.
    // Since vectors go through nanobind's STL type caster (creates copies),
    // we take by value, modify, and return the result.

    m.def("protein_ids_import_search_params_from_arrow",
        [](nb::object pa_table) -> std::vector<OpenMS::ProteinIdentification>
        {
            std::vector<OpenMS::ProteinIdentification> prot_ids;
            const bool ok = from_pyarrow(pa_table, [&](auto* stream) { return ArrowTableStream::importSearchParams(stream, prot_ids); });
            if (!ok) throw std::runtime_error("Failed to import search parameters from Arrow table");
            return prot_ids;
        },
        nb::arg("table"),
        "Import search parameters from a PyArrow Table. Returns list of ProteinIdentifications.\n\n"
        ".. warning::\n"
        "    **EXPERIMENTAL API**: This function is experimental and may change."
    );

    m.def("protein_ids_import_proteins_from_arrow",
        [](nb::object pa_table, std::vector<OpenMS::ProteinIdentification> prot_ids)
            -> std::vector<OpenMS::ProteinIdentification>
        {
            const bool ok = from_pyarrow(pa_table, [&](auto* stream) { return ArrowTableStream::importProteins(stream, prot_ids); });
            if (!ok) throw std::runtime_error("Failed to import proteins from Arrow table");
            return prot_ids;
        },
        nb::arg("table"), nb::arg("protein_identifications"),
        "Import protein hits from a PyArrow Table into existing ProteinIdentifications. Returns updated list.\n\n"
        ".. warning::\n"
        "    **EXPERIMENTAL API**: This function is experimental and may change."
    );

    m.def("protein_ids_import_groups_from_arrow",
        [](nb::object pa_table, std::vector<OpenMS::ProteinIdentification> prot_ids)
            -> std::vector<OpenMS::ProteinIdentification>
        {
            const bool ok = from_pyarrow(pa_table, [&](auto* stream) { return ArrowTableStream::importProteinGroups(stream, prot_ids); });
            if (!ok) throw std::runtime_error("Failed to import protein groups from Arrow table");
            return prot_ids;
        },
        nb::arg("table"), nb::arg("protein_identifications"),
        "Import protein groups from a PyArrow Table into existing ProteinIdentifications. Returns updated list.\n\n"
        ".. warning::\n"
        "    **EXPERIMENTAL API**: This function is experimental and may change."
    );

    // -----------------------------------------------------------------------
    // IdentificationDataArrow — matches as a table, edits as patches
    // -----------------------------------------------------------------------

    m.def("identification_data_matches_to_arrow",
        [](nb::object data_obj, nb::object projection_obj) -> nb::object
        {
            const auto& data = nb::cast<const OpenMS::IdentificationData&>(data_obj);
            if (projection_obj.is_none()) return to_pyarrow([&] { return ArrowTableStream::exportMatches(data); });
            const auto projection = nb::cast<OpenMS::IdentificationDataFile::Projection>(projection_obj);
            return to_pyarrow([&] { return ArrowTableStream::exportMatches(data, projection); });
        },
        nb::arg("data"), nb::arg("projection") = nb::none(),
        "One row per match of an IdentificationData, with the columns of matches.parquet "
        "(IdentificationDataArrow::matchTable()); only those of an IdentificationDataFile.Projection if given.");

    m.def("identification_data_score_columns",
        [](nb::object data_obj)
        {
            return OpenMS::IdentificationDataArrow::scoreColumns(nb::cast<const OpenMS::IdentificationData&>(data_obj));
        },
        nb::arg("data"),
        "The names of the score columns of the match table, in score schema order (IdentificationDataArrow::scoreColumns()).");

    m.def("identification_data_apply_patch",
        [](nb::object data_obj, nb::object patch, std::vector<OpenMS::IdentificationData::ScoreDefinition> add_scores,
           std::map<std::string, uint64_t> expected_revisions) -> nb::dict
        {
            auto& data = nb::cast<OpenMS::IdentificationData&>(data_obj);
            const auto input = arrow_stream_of(patch, "A patch must provide the Arrow stream interface (__arrow_c_stream__), e.g. a pyarrow.Table");
            OpenMS::IdentificationDataArrow::PatchOptions options;
            options.add_scores = std::move(add_scores);
            options.expected_revisions.insert(expected_revisions.begin(), expected_revisions.end());
            const auto result = call_without_gil([&] { return OpenMS::IdentificationDataArrow::applyPatch(data, input.stream, options); });
            nb::dict out;
            out["rows"] = result.rows;
            out["columns"] = result.columns;
            out["added"] = result.added;
            return out;
        },
        nb::arg("data"), nb::arg("patch"), nb::arg("add_scores"), nb::arg("expected_revisions"),
        "Apply a patch of match scores and target/decoy states (IdentificationDataArrow::applyPatch()); "
        "all edits or none. Raises ValueError for an invalid patch.");

    m.def("identification_data_filter_by_keys",
        [](nb::object data_obj, nb::object keys, nb::object policy_obj, bool keep_empty_queries)
        {
            auto& data = nb::cast<OpenMS::IdentificationData&>(data_obj);
            const auto policy = nb::cast<OpenMS::IdentificationData::InferencePolicy>(policy_obj);
            const auto source = arrow_stream_of(keys, "Keys must provide the Arrow stream interface (__arrow_c_stream__), e.g. a pyarrow.Table");
            call_without_gil([&] { OpenMS::IdentificationDataArrow::filter(data, source.stream, policy, keep_empty_queries); });
        },
        nb::arg("data"), nb::arg("keys"), nb::arg("inference_policy"), nb::arg("keep_empty_queries"),
        "Keep the matches of an IdentificationData listed in a table of run_uuid/match_id keys and remove the others "
        "(IdentificationDataArrow::filter()). Raises ValueError for an unknown or repeated key.");

    m.def("identification_data_file_match_stream",
        [](const std::string& path, nb::object options_obj) -> nb::object
        {
            const auto options = nb::cast<OpenMS::IdentificationDataFile::ScanOptions>(options_obj);
            return to_pyarrow_reader([&] {
                auto stream = ArrowTableStream::allocate();
                OpenMS::IdentificationDataArrow::matchStream(path, options, stream.get());
                return stream;
            });
        },
        nb::arg("path"), nb::arg("options"),
        "The matches of a native bundle as a pyarrow.RecordBatchReader (IdentificationDataArrow::matchStream()).");

    m.def("identification_data_file_filter_by_keys",
        [](const std::string& input, const std::string& output, nb::object keys, nb::object policy_obj, bool keep_empty_queries,
           nb::object options_obj)
        {
            const auto policy = nb::cast<OpenMS::IdentificationData::InferencePolicy>(policy_obj);
            const auto options = nb::cast<OpenMS::IdentificationDataFile::Options>(options_obj);
            const auto source = arrow_stream_of(keys, "Keys must provide the Arrow stream interface (__arrow_c_stream__), e.g. a pyarrow.Table");
            call_without_gil([&] { OpenMS::IdentificationDataArrow::filter(input, output, source.stream, policy, keep_empty_queries, options); });
        },
        nb::arg("input"), nb::arg("output"), nb::arg("keys"), nb::arg("inference_policy"), nb::arg("keep_empty_queries"),
        nb::arg("options"),
        "Write the subset of a native bundle with the matches of a table of run_uuid/match_id keys "
        "(IdentificationDataArrow::filter()). Raises ValueError for an unknown or repeated key.");
}
