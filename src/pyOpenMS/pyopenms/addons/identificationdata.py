"""IdentificationData addon: the matches of a dataset as an Arrow table, and edits of them as patches."""
from __future__ import annotations

from . import addon

# The key columns of a match table, kept by every column selection.
_KEYS = ("match_id", "query_id", "run_uuid")
# The molecule columns, which IdentificationDataFile.Projection.molecule selects together.
_MOLECULE = ("representation", "encoding", "charge", "calculated_mz", "target_decoy", "name", "formula", "identifiers", "adduct")


def _zerocopy():
    try:
        import pyopenms._arrow_zerocopy as zerocopy
    except ImportError as error:  # pragma: no cover - part of every build with Arrow
        raise ImportError("pyopenms._arrow_zerocopy is not available; Arrow support is required") from error
    return zerocopy


def _from_pandas(obj, columns=None):
    """A pandas frame as a ``pyarrow.Table`` without its index, optionally with only those of ``columns`` it has;
    other objects unchanged. (pandas exports the index as a column once it is not a range.)"""
    module = type(obj).__module__ or ""
    if module.split(".")[0] != "pandas":
        return obj
    import pyarrow as pa

    if columns is not None:
        obj = obj[[name for name in columns if name in obj.columns]]
    return pa.Table.from_pandas(obj, preserve_index=False)


@addon("IdentificationData")
def to_arrow(self, columns=None):
    """
    One row per match, as a ``pyarrow.Table`` with the columns of ``matches.parquet`` in a native bundle.

    The columns are ``match_id``, ``query_id``, the molecule (``representation``, ``encoding``, ``charge``,
    ``calculated_mz``, ``target_decoy``, ``name``, ``formula``, ``identifiers``, ``adduct``),
    ``sequence_evidence``, ``peak_annotations``, ``metadata``, one ``meta_<name>`` column per frequent
    metadata value (a string, integer or float that at least a tenth of the matches have), one
    ``score_<name>`` column per score definition (missing values are null), and ``run_uuid``
    (dictionary-encoded). Runs follow each other, and the matches of a run follow their queries.

    The schema metadata describes the table as JSON: ``openms:score_definitions``,
    ``openms:metadata_columns`` (name, type and unit of the ``meta_`` columns),
    ``openms:metadata_descriptors`` (which the ``metadata`` column refers to by index),
    ``openms:primary_score`` (index or null) and ``openms:revisions`` (run UUID -> ``Run.getRevision()``).

    The table is a copy: editing it does not edit the dataset. Use :meth:`apply_patch` to write scores
    and target/decoy states back.

    Parameters
    ----------
    columns : list of str, optional
        Columns to keep besides the keys ``match_id``, ``query_id`` and ``run_uuid``, in the order of the full
        table; all if not given. Only the selected columns are built (the molecule columns as a group). Without
        ``metadata`` and ``meta_`` columns, ``openms:metadata_columns`` and ``openms:metadata_descriptors`` are
        empty.

    Returns
    -------
    pyarrow.Table
    """
    zerocopy = _zerocopy()
    if columns is None:
        return zerocopy.identification_data_matches_to_arrow(self)
    from pyopenms import IdentificationDataFile

    columns = list(columns)
    scores = zerocopy.identification_data_score_columns(self)
    projection = IdentificationDataFile.Projection()
    projection.molecule = any(name in _MOLECULE for name in columns)
    projection.evidence = "sequence_evidence" in columns
    projection.annotations = "peak_annotations" in columns
    projection.metadata = any(name.startswith("meta") for name in columns)  # metadata and the meta_ columns
    projection.all_scores = False
    projection.score_ids = [index for index, name in enumerate(scores) if name in columns]
    table = zerocopy.identification_data_matches_to_arrow(self, projection)
    unknown = [name for name in columns if name not in table.column_names]
    if unknown:
        known = list(_KEYS[:2]) + list(_MOLECULE) + ["sequence_evidence", "peak_annotations", "metadata"] + scores + [_KEYS[2]]
        raise KeyError(f"Unknown match columns {unknown}; the table has {known} and a meta_<name> column per frequent metadata value")
    wanted = set(columns) | set(_KEYS)
    return table.select([name for name in table.column_names if name in wanted])


@addon("IdentificationData")
def filter_by_keys(self, keys, inference_policy, keep_empty_queries=False):
    """
    Keep the matches listed in ``keys`` and remove the others, like :meth:`retainMatches`.

    ``keys`` has the columns ``run_uuid`` and ``match_id``, e.g. rows of :meth:`to_arrow` selected with pandas,
    polars or DuckDB; other columns are ignored. As :meth:`filterMatches`, queries keep their selected match only
    if it is kept, queries without kept matches are removed unless ``keep_empty_queries``, and inference results
    are kept or dropped as ``inference_policy`` says. This is :meth:`IdentificationDataFile.filter_by_keys` for a
    dataset in memory.

    Parameters
    ----------
    keys : pyarrow.Table, pandas.DataFrame or any object with ``__arrow_c_stream__``
    inference_policy : IdentificationData.InferencePolicy
    keep_empty_queries : bool, optional

    Raises
    ------
    ValueError
        If a key names an unknown run or match, or appears more than once. Nothing changes then.
    """
    _zerocopy().identification_data_filter_by_keys(self, _from_pandas(keys, ("run_uuid", "match_id")), inference_policy, bool(keep_empty_queries))


@addon("IdentificationData")
def __arrow_c_stream__(self, requested_schema=None):
    """
    The Arrow stream of :meth:`to_arrow` (Arrow PyCapsule interface), so that Arrow consumers read the
    matches directly, e.g. ``pyarrow.table(data)``, ``polars.from_arrow(data)`` or DuckDB.
    """
    return self.to_arrow().__arrow_c_stream__(requested_schema)


@addon("IdentificationData")
def apply_patch(self, patch, add_scores=None, expected_revisions=None):
    """
    Edit matches from a table keyed by ``run_uuid`` and ``match_id``: all edits are applied, or none.

    The other columns of the patch are score columns, named as in :meth:`to_arrow` (null or NaN removes a
    supplementary value; the primary score cannot be removed), and ``target_decoy`` (0 unknown, 1 target,
    2 decoy, 3 both). Every key and value is checked before anything changes; a stream (e.g. a
    ``pyarrow.RecordBatchReader``) is read batch by batch, and an invalid later batch changes nothing either.
    Patched runs start a new state: match and score views bound before must be taken again.

    Parameters
    ----------
    patch : pyarrow.Table, pandas.DataFrame or any object with ``__arrow_c_stream__``
        The rows to edit. A pandas index is not part of the patch.
    add_scores : list of IdentificationData.ScoreDefinition, optional
        Score definitions added to every run with scores (not to sequence catalogs) before the patch is
        applied, e.g. after rescoring; existing definitions are reused. Their columns are named as in
        :meth:`to_arrow` (``score_<name>``).
    expected_revisions : dict of str to int, optional
        Revision that a run must still have, by run UUID (see :meth:`revisions`).

    Returns
    -------
    dict
        ``rows`` (matches edited), ``columns`` (patched columns) and ``added`` (score columns added).

    Raises
    ------
    ValueError
        For an invalid patch: an unknown column, run or match, a repeated key, a value that is not finite,
        a missing primary score, a target_decoy out of range or a changed revision. Nothing changes then.
    """
    return _zerocopy().identification_data_apply_patch(self, _from_pandas(patch), list(add_scores or []), dict(expected_revisions or {}))
