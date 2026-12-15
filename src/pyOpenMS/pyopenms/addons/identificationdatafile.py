"""IdentificationDataFile addon: the matches of a native identification bundle as Arrow data, and subsets by keys."""
from __future__ import annotations

import json
import os

from . import addon
from .identificationdata import _from_pandas, _zerocopy

# Text of IdentificationData.TargetDecoy, by value (UNKNOWN, TARGET, DECOY, BOTH), as idXML writes it.
_TARGET_DECOY = ["", "target", "decoy", "target+decoy"]


def _string(column):
    """Decode a (dictionary-encoded) run UUID column to plain strings, for joins."""
    import pyarrow as pa
    import pyarrow.compute as pc

    return pc.cast(column, pa.string())


def _accessions(evidence):
    """The accessions of a sequence_evidence column (list of structs), as a list<string> column."""
    import pyarrow as pa
    import pyarrow.compute as pc

    chunks = [pa.ListArray.from_arrays(chunk.offsets, pc.struct_field(chunk.values, "accession")) for chunk in evidence.chunks]
    return pa.chunked_array(chunks, type=pa.list_(pa.string()))


def _databases(evidence, run, descriptors):
    """
    The database paths of a sequence_evidence column, parallel to _accessions(). The database of a sequence evidence
    is an index into the databases of its run; ``run`` is the position of each row's run in ``descriptors``.
    """
    import pyarrow as pa
    import pyarrow.compute as pc

    paths = pa.array([database["path"] for descriptor in descriptors for database in descriptor["databases"]], pa.string())
    counts = pa.array([len(descriptor["databases"]) for descriptor in descriptors], pa.int64())
    # Per row: the position of the first database of its run in paths, and the number of databases of its run.
    first = pc.subtract(pc.cumulative_sum(counts), counts).take(run)
    count = counts.take(run)
    chunks, start = [], 0
    for chunk in evidence.chunks:
        rows = pc.add(pc.list_parent_indices(chunk), start)
        local = pc.cast(pc.struct_field(chunk.flatten(), "database"), pa.int64())
        if pc.any(pc.greater_equal(local, count.take(rows))).as_py():
            raise ValueError("Sequence evidence refers to an unknown database of its run")
        offsets = pc.subtract(chunk.offsets, chunk.offsets[0])
        chunks.append(pa.ListArray.from_arrays(offsets, paths.take(pc.add(first.take(rows), local))))
        start += len(chunk)
    return pa.chunked_array(chunks, type=pa.list_(pa.string()))


@addon("IdentificationDataFile", "psm_table")
@staticmethod
def psm_table(path, runs=None):
    """
    One row per candidate of a native identification bundle (``.idparquet``), with the values of its query.

    This is the flat PSM table that ``psms.parquet`` of the four-table ``.idparquet`` layout of OpenMS 3.6
    provided. It reads the bundle's tables with pyarrow and does not load the identification data into
    pyOpenMS. Rows follow ``matches.parquet``; queries without candidates have no row.

    Columns:

    - ``run_uuid``, ``run_identifier``: the run of the candidate (UUID and display identifier)
    - ``reference_file_name``: path of the query's source file (empty if the file is not known)
    - ``query_id``, ``spectrum_reference`` (the query's data ID), ``rt``, ``observed_mz`` (the query's m/z)
    - ``match_id``, ``peptidoform`` (the molecular representation), ``encoding``, ``precursor_charge``,
      ``calculated_mz``
    - ``target_decoy`` (``"target"``, ``"decoy"``, ``"target+decoy"`` or ``""``) and ``is_decoy``
    - ``protein_accessions``: the accessions of the candidate's sequence evidence
    - ``protein_databases``: the database path of each sequence evidence, parallel to ``protein_accessions``
      (the same accession can come from different databases)
    - ``score``, ``score_type``, ``higher_score_better``: the primary score of the dataset
    - every score column of ``matches.parquet`` (``score_<name>``), unchanged

    Parameters
    ----------
    path : str
        Directory of the bundle.
    runs : list of str, optional
        Runs to read, by UUID or display identifier; all runs if not given.

    Returns
    -------
    pyarrow.Table
        Use ``.to_pandas()`` for a DataFrame.
    """
    try:
        import pyarrow as pa
        import pyarrow.compute as pc
        import pyarrow.parquet as pq
    except ImportError:
        raise ImportError("pyarrow is required for psm_table(). Install with: pip install pyarrow")

    manifest_path = os.path.join(path, "manifest.json")
    if not os.path.isfile(manifest_path):
        raise ValueError(
            f"{path} is not a native identification bundle (no manifest.json). The four-table .idparquet layout "
            "of OpenMS 3.6 is not supported; convert it to idXML with IDFileConverter of OpenMS 3.6."
        )
    with open(manifest_path, encoding="utf-8") as stream:
        manifest = json.load(stream)

    descriptors = manifest["runs"]
    if runs is not None:
        wanted = set(runs)
        descriptors = [run for run in descriptors if run["uuid"] in wanted or run["identifier"] in wanted]
        missing = wanted - {run["uuid"] for run in descriptors} - {run["identifier"] for run in descriptors}
        if missing:
            raise KeyError(f"Unknown runs: {sorted(missing)}")
    uuids = [run["uuid"] for run in descriptors]
    # The score schema of the bundle: each score column of matches.parquet with its definition, in schema order, and
    # the primary score. The scored runs declare it; scoreless catalogs and empty runs without scores do not.
    schema = manifest.get("scores", [])
    score_columns = [score["column"] for score in schema]
    primary = manifest.get("primary_score") if any(run["scored"] for run in descriptors) else None
    primary_column = score_columns[primary] if primary is not None else None
    primary_definition = schema[primary]["definition"] if primary is not None else None

    match_columns = ["run_uuid", "match_id", "query_id", "representation", "encoding", "charge", "calculated_mz",
                     "target_decoy", "sequence_evidence"] + score_columns
    selection = [("run_uuid", "in", uuids)] if runs is not None else None
    matches = pq.read_table(os.path.join(path, "matches.parquet"), columns=match_columns, filters=selection)
    queries = pq.read_table(os.path.join(path, "queries.parquet"),
                            columns=["run_uuid", "query_id", "source_id", "data_id", "rt", "mz"], filters=selection)

    # Join flat keys only (joins do not take nested columns and do not keep the row order), then take rows.
    rows = pa.array(range(matches.num_rows), pa.int64())
    run_uuid = _string(matches["run_uuid"])
    keys = pa.table({"run_uuid": run_uuid, "query_id": matches["query_id"], "__match": rows})
    query_keys = pa.table({"run_uuid": _string(queries["run_uuid"]), "query_id": queries["query_id"],
                           "__query": pa.array(range(queries.num_rows), pa.int64())})
    found = keys.join(query_keys, keys=["run_uuid", "query_id"], join_type="left outer").sort_by("__match")
    query = queries.take(found["__query"])

    runs_table = pa.table({
        "run_uuid": pa.array(uuids, pa.string()),
        "run_identifier": pa.array([run["identifier"] for run in descriptors], pa.string()),
    })
    sources = [(run["uuid"], index, source.get("path", "")) for run in descriptors for index, source in enumerate(run["sources"])]
    sources_table = pa.table({
        "run_uuid": pa.array([s[0] for s in sources], pa.string()),
        "source_id": pa.array([s[1] for s in sources], pa.uint32()),
        "reference_file_name": pa.array([s[2] for s in sources], pa.string()),
    })
    names = pa.table({"run_uuid": run_uuid, "source_id": query["source_id"], "__match": rows})
    names = names.join(runs_table, keys="run_uuid", join_type="left outer")
    names = names.join(sources_table, keys=["run_uuid", "source_id"], join_type="left outer").sort_by("__match")

    run_position = pc.index_in(run_uuid, value_set=pa.array(uuids, pa.string())).combine_chunks()
    target_decoy = pa.array(_TARGET_DECOY).take(pc.cast(matches["target_decoy"], pa.int64()))
    if primary_column is not None:
        score = matches[primary_column]
        score_type = pa.array([primary_definition["name"]] * matches.num_rows, pa.string())
        higher_better = pa.array([primary_definition["higher_better"]] * matches.num_rows, pa.bool_())
    else:
        score = pa.nulls(matches.num_rows, pa.float64())
        score_type = pa.nulls(matches.num_rows, pa.string())
        higher_better = pa.nulls(matches.num_rows, pa.bool_())

    columns = {
        "run_uuid": run_uuid,
        "run_identifier": names["run_identifier"],
        "reference_file_name": names["reference_file_name"],
        "query_id": matches["query_id"],
        "spectrum_reference": query["data_id"],
        "rt": query["rt"],
        "observed_mz": query["mz"],
        "match_id": matches["match_id"],
        "peptidoform": matches["representation"],
        "encoding": matches["encoding"],
        "precursor_charge": matches["charge"],
        "calculated_mz": matches["calculated_mz"],
        "target_decoy": target_decoy,
        "is_decoy": pc.equal(matches["target_decoy"], 2),
        "protein_accessions": _accessions(matches["sequence_evidence"]),
        "protein_databases": _databases(matches["sequence_evidence"], run_position, descriptors),
        "score": score,
        "score_type": score_type,
        "higher_score_better": higher_better,
    }
    for name in score_columns:
        columns[name] = matches[name]
    return pa.table(columns)


@addon("IdentificationDataFile", "match_stream")
@staticmethod
def match_stream(path, options=None):
    """
    The matches of a native identification bundle as a ``pyarrow.RecordBatchReader``, read batch by batch.

    The batches have the columns of :meth:`IdentificationData.to_arrow` (``match_id``, ``query_id``, the
    molecule, ``sequence_evidence``, ``peak_annotations``, ``metadata``, the ``meta_<name>`` and
    ``score_<name>`` columns and ``run_uuid``), without loading the bundle. ``options.projection`` selects
    columns (the keys always stay), ``options.runs`` selects runs (all if empty), and
    ``options.buffering.batch_rows`` / ``batch_bytes`` limit the size of a batch. The schema metadata is that
    of ``to_arrow()`` without ``openms:revisions``; ``openms:metadata_descriptors`` and
    ``openms:metadata_columns`` are empty if the projection leaves out ``metadata``.

    The reader is an Arrow stream: pass it to DuckDB, polars or ``pyarrow.dataset`` for queries, or call
    ``read_all()`` for a table. Select matches there and write them to a new bundle with
    :meth:`filter_by_keys`.

    Parameters
    ----------
    path : str
        Directory of the bundle.
    options : IdentificationDataFile.ScanOptions, optional

    Returns
    -------
    pyarrow.RecordBatchReader

    Raises
    ------
    RuntimeError
        For an invalid manifest, run selection or projection. An invalid table raises
        ``pyarrow.ArrowInvalid`` when it is read.
    """
    from pyopenms import IdentificationDataFile

    return _zerocopy().identification_data_file_match_stream(str(path), options if options is not None else IdentificationDataFile.ScanOptions())


@addon("IdentificationDataFile", "filter_by_keys")
@staticmethod
def filter_by_keys(input, output, keys, inference_policy, keep_empty_queries=False, options=None):
    """
    Write the subset of a native identification bundle with the matches listed in ``keys``.

    ``keys`` has the columns ``run_uuid`` and ``match_id``, e.g. rows of :meth:`match_stream` selected by a
    query engine; other columns are ignored. As :meth:`filter`, queries keep their selected match only if it
    is kept, queries without kept matches are dropped unless ``keep_empty_queries``, and inference results are
    kept or dropped as ``inference_policy`` says.

    Parameters
    ----------
    input, output : str
        Directories of the bundle and of the subset.
    keys : pyarrow.Table, pandas.DataFrame or any object with ``__arrow_c_stream__``
    inference_policy : IdentificationData.InferencePolicy
    keep_empty_queries : bool, optional
    options : IdentificationDataFile.Options, optional

    Raises
    ------
    ValueError
        If a key names an unknown run or match, or appears more than once. The destination is unchanged then.
    """
    from pyopenms import IdentificationDataFile

    _zerocopy().identification_data_file_filter_by_keys(
        str(input), str(output), _from_pandas(keys, ("run_uuid", "match_id")), inference_policy, bool(keep_empty_queries),
        options if options is not None else IdentificationDataFile.Options())
