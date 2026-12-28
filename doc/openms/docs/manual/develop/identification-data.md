Identification data model and native persistence
================================================

Since OpenMS 3.7, `IdentificationData` is an owning model of search results. It replaces the
reference graph of earlier versions (`IDDataContainer`, `ObservationMatch`, `IdentifiedMolecule`,
`ScoreType` and related classes) and the OpenMS SQLite format (`.oms`). This page describes the
model, its score contract and its Parquet persistence for developers. The established
`PeptideIdentification`/`ProteinIdentification` classes remain the model of most tools;
`IdentificationDataAdapter` converts between both.

## Model

An `IdentificationData` dataset contains analysis runs and independent inference results.

- A **run** groups identifications with its settings (`RunSettings`: software and version, date,
  `SearchParameters` and metadata), one molecule kind (peptide, oligonucleotide or compound) and the
  dataset's score schema.
- The **sources** of a run are its files, in order. A `Source` is one file (`SourceFile`) with the
  queries from it; a file may appear twice, a file without queries keeps its source, and an empty
  path stands for a file that is not known. The position of a source is the index that legacy PSMs
  store as `id_merge_index`, so the native model needs neither that index nor the `spectra_data`
  list; the run settings must not list `spectra_data` (`spectra_data_raw` is settings metadata).
- The **databases** of a run (`Database`: path, version, taxonomy; cf. mzIdentML `SearchDatabase`)
  are its own records, so the search parameters in the settings leave `db`, `db_version` and
  `taxonomy` empty. Sequence evidence and the optional **database sequences** of a run
  (`DatabaseSequence`: accession, target/decoy, sequence, description; cf. mzIdentML `DBSequence`)
  refer to a database by `DatabaseId`, its index in the run. `Run::qualify` turns a database and an
  accession into a `QualifiedAccession` (database path and accession), which compares across runs
  and datasets; inference results use it.
- A **query** (`Identification`) is an observation, e.g. a spectrum or a feature, with zero or
  more candidate **matches**. Queries without candidates are valid.
- A match owns its molecular representation (a string with an explicit `Encoding`: AASequence or
  NASequence notation, SMILES, InChI or a database identifier), charge, sequence evidence
  (`SequenceEvidence`: database, accession, 0-based positions and one-character flanking residues;
  cf. mzIdentML `PeptideEvidence`), peak annotations and metadata. Name, formula, database
  identifiers and adduct (`MoleculeDetails`, mostly of compounds) are stored apart from the match
  (`MatchData::details`, empty for most peptides).
- The scores of a run are stored in its own columns, one per score definition, with a row per match
  (`Run::getScores()`, `Run::getScore()`, or a `ScoreView` from `Run::bindScore()`). A view shares
  ownership of the columns and belongs to one state of them: adding a score, filtering or copying the
  run starts a new state, and the view (and a copy of a match taken before) is then rejected rather
  than reading another match's value. `Run::getRevision()` is an opaque token of the state of a run
  in a process: every edit gives the run a new, larger revision from a process-wide counter, so equal
  revisions of a run and its copies mean equal values (an exact copy keeps the revision).
- An **inference result** stores protein and group values once for any number of contributing runs,
  with run-level provenance (`InferenceInput`) and its protein and group score definitions. It does
  not store per-PSM assignments.

Runs have a UUID; queries and matches have stable `UInt64` IDs within their run. IDs survive
copies, filtering and persistence and are never reused. Features refer to identifications by value
(`QueryReference`, `MatchReference`: run UUID plus record ID), so copying a map needs no reference
translation. `IdentificationData::merge` appends runs; references to existing runs stay valid, and a
rejected merge changes nothing. Only the run inside a dataset allocates new IDs: runs are edited in
place through `getRun()`, and `Run` is not assignable, so a stale copy cannot replace a run and
reuse IDs that the run allocated meanwhile.

`IdentificationData::filterMatches()` keeps the matches for which a predicate is true, in every run,
and keeps or discards the inference results (`InferencePolicy`); all runs change, or none. Match IDs
repeat between runs, so the predicate can also take the run of each match (to compare its UUID or read
a score), and `retainMatches()` and `eraseMatches()` select matches by `MatchReference`. Keys of unknown
runs or matches are rejected. In pyOpenMS, `filterMatches(keep, policy, with_run=True)` calls
`keep(run, match)` with a `RunView` of each run.

Concurrent const lookups by ID are safe; the first lookup builds an index per run
(`Run::prepareLookupIndexes()` builds it up front). Mutations need exclusive access.

## Score contract

A dataset has one ordered PSM score schema and one primary score column. Every run with matches
declares exactly the same `ScoreDefinition`s in the same order: name, direction, scope, producing
software and version, parameters and calibration. Equal names alone are not enough. Primary values
are required on every match; supplementary values may be missing. Scoreless sequence catalogs (runs
with `identification:catalog=true` in their settings metadata) declare no scores.

Data that does not satisfy the contract is rejected, and the error names the conflicting
definitions. The model does not split runs or demote scores on its own. To combine searches from
different engines or engine versions, normalize the scores first, for example:

- rescore each search with PercolatorAdapter (q-values/PEPs produced by Percolator), or
- compute posterior error probabilities with IDPosteriorErrorProbability, or
- select a common score with IDScoreSwitcher.

The contract also holds for the identification data of a feature or consensus map:

- The tools above read search results, not maps. Normalize the scores first, then assign the results
  with IDMapper to features that have no identifications yet.
- A featureXML or consensusXML file whose identifications have different scores (or the same score from
  two versions of a tool) cannot be loaded. Repeat the assignment as above to get a map that can.
- The feature linkers compare the scores of all maps before they start.
- AccurateMassSearch needs features without other identifications. A map can be searched more than once
  (e.g. for both ion modes) with `-algorithm:id_format legacy` for every search. With `ID`, a run has
  more scores than a featureXML file can declare, so a stored result cannot be searched again.

Violations throw `Exception::IncompatibleScores` (an `Exception::InvalidValue`), and tools exit with
`INCOMPATIBLE_INPUT_DATA`.

A derived score belongs to the tool that computed it, not to the search engine.
IDPosteriorErrorProbability and FalseDiscoveryRate record themselves with
`ProteinIdentification::setScoreSoftware()` (search parameters `ScoreSoftware:<score type>`),
because downstream tools still need the original search engine. When importing idXML,
`IdentificationDataAdapter` takes the score's producer from that record and falls back to the
search engine. PercolatorAdapter records itself as search engine and clears such records. As a result, PEPs computed by the same IDPosteriorErrorProbability version for Comet and
MS-GF+ searches share one definition, while raw engine scores do not.

## Native identification bundles

`IdentificationDataFile` stores a dataset as a directory (`.idparquet`) with a JSON manifest and
shared Parquet tables:

| Path | Contents |
| --- | --- |
| `manifest.json` | Format and schema version, score schema (score definitions with their columns, primary score), typed metadata columns, run descriptors (UUID, settings, whether the run is scored, sources, databases, metadata descriptors, ID counters) and table slices |
| `queries.parquet` | Queries of all runs, with typed metadata columns (`meta_…`) |
| `matches.parquet` | Matches with typed metadata columns (`meta_…`) and one column per score definition (`score_pep`, `score_q_value`, …) |
| `database_sequences.parquet` | Optional database sequences (`database` is the index of a database of the run) |
| `inputs.parquet`, `proteins.parquet`, `groups.parquet` | Inference provenance, protein hits and groups (members stored inline) |

Runs and inference results share physical tables and row groups. The manifest records each slice
(start row, row count), and the last column of each table records which run or inference result owns
a row: `run_uuid` in `queries`, `matches` and `database_sequences`, and `inference_identifier` (unique within a
dataset) in `inputs`, `proteins` and `groups`. Readers check every row against its slice, so
`SELECT ... FROM 'x.idparquet/matches.parquet' WHERE run_uuid = '...'` needs no manifest lookup.
Score columns follow the dataset schema; runs without scores leave them empty (null), and readers reject
a score value in a row of such a run, also when a projection omits the scores. Matches follow their
query, so readers stream a run without a query-to-match map.

The manifest declares the score schema once for the bundle: `scores` lists the score definitions in
schema order, each with the name of its column in `matches.parquet`
(`{"column": "score_q_value", "definition": {"name": "q-value", ...}}`), and `primary_score` is the
index of the primary score. Each run states whether it declares this schema (`"scored": true`). As
the score contract requires, a run with matches is scored unless it is a scoreless sequence catalog,
a catalog is never scored, and a run without matches is scored if it has the score definitions (an
empty placeholder run without them is not). Readers check that `primary_score` is set exactly when
`scores` is not empty, and `scores` is not empty exactly when a run is scored; they reject a primary
score outside the schema, a definition that appears twice, and a column name that is empty or repeats
another column of `matches.parquet`. They do not derive the names from the definitions.

Score columns are named after their definitions: `score_` plus the name in lower case, with every
character other than ASCII letters and digits replaced by `_` (`q-value` → `score_q_value`,
`MS:1002252` → `score_ms_1002252`). Definitions that share a name get their producer appended
(`score_pep_idposteriorerrorprobability`, `score_pep_percolator`), and a number if that is not
enough. Such names need no quoting in SQL. DuckDB in particular reads an unquoted `MS:1002252` as an
alias followed by a number, and treats names that differ only in case as the same. The manifest
records the names (`scores`, in score schema order), readers locate scores by them, and
`IdentificationDataFile::inspect` returns them per run (none for runs without scores).

The names are unique within a bundle only. They depend on the other definitions of the bundle, so
one definition can get different names in two bundles (a PEP of IDPosteriorErrorProbability is
`score_pep`, or `score_pep_idposteriorerrorprobability` next to a PEP of Percolator), and two bundles
can use one name for different definitions (`score_pep` of IDPosteriorErrorProbability in one bundle,
of Percolator in the other). Before combining the matches of several bundles by column name, e.g.
with DuckDB's `union_by_name` or polars' `concat(how="diagonal")`, compare the score definitions of
the bundles (`scores` in the manifests, or `inspect`) and select or rename the columns, so that a
name stands for one definition:

```python
import json
import duckdb

def columns(bundle):  # the column of each score definition of a bundle
    with open(f"{bundle}/manifest.json", encoding="utf-8") as stream:
        return {json.dumps(s["definition"], sort_keys=True): s["column"] for s in json.load(stream)["scores"]}

a, b = columns("a.idparquet"), columns("b.idparquet")
shared = [(a[definition], b[definition]) for definition in a.keys() & b.keys()]
select = lambda i: ", ".join(f"{pair[i]} AS {pair[0]}" for pair in shared)  # names of a
duckdb.sql(f"SELECT run_uuid, match_id, {select(0)} FROM 'a.idparquet/matches.parquet' UNION ALL "
           f"SELECT run_uuid, match_id, {select(1)} FROM 'b.idparquet/matches.parquet'")
```

Metadata of queries and matches is stored the same way where it is frequent: every name with a string,
integer or floating-point value of one unit that at least a tenth of the queries (or matches) of the
dataset have gets a typed column (at most 256, the most frequent), named `meta_` plus the name as for
scores (`MS:1001975` → `meta_ms_1001975`), ordered by name, and numbered if one name has several types
or units. A null cell means that the record has no such value. The other entries (lists, rare names)
are stored in the `metadata` column, a list of entries that refer to the metadata descriptors of their
run by index. The descriptors of a run list every name, type and unit of its values, typed or not, in
the order of first occurrence. The manifest describes the typed columns (`metadata_columns`: column,
name, value type, unit ontology and unit), so `SELECT meta_ms_1001975 FROM
'x.idparquet/matches.parquet'` reads a value directly. Bundles without typed columns may omit the
declaration. All tables are written with a Parquet page index (column and offset indexes), with which
readers such as DuckDB skip pages.

Run UUIDs are random version-4 UUIDs written as 36-character lowercase strings
(`4ee928b7-e4ed-4925-8899-133a43050310`). Every table that carries them, including
`identification_links.parquet` of map bundles, stores them as dictionary-encoded strings
(`dictionary<int32, string>`, one entry per run) with the Arrow schema stored in the file, so readers
get the full string at about 4 bytes per row; plain string columns are accepted on input. Inference
identifiers are stored the same way.

Writes go to a temporary sibling directory that is renamed into place when every table is closed;
missing parent directories are created. An existing destination is rejected unless
`Options::replace_existing` is set, which replaces an existing native bundle (and nothing else); files
in it that do not belong to the bundle, such as notes, are kept. `FileHandler::storeIdentifications(filename,
IdentificationData)` sets it, so a tool rerun overwrites its previous output. Owning loads validate
into a temporary dataset and leave the destination unchanged on failure.

Besides owning load and store, the API offers projected streaming scans (`scan`), single-run loading
(`loadRun`), descriptor inspection (`inspect`) and streaming subset export into a new bundle
(`filter`), which keeps IDs and either preserves or discards inference results. `Options::threads`
enables a private Arrow thread pool per operation; the default is serial. `load` also reads up to that
many runs concurrently, each with its own readers. `FileHandler` passes the threads of the calling tool
(`-threads`), as for the XML formats.

`IdentificationDataFile::Writer` writes a bundle record by record, so a search engine or a converter
does not need to hold the dataset in memory: `beginRun()` with a run that holds the settings, sources,
databases, score definitions and database sequences but no identifications, then `add(query, matches)`
with the records of `scan()`, `endRun()`, and finally `close()`, which publishes the bundle. Records are
checked as they are added (`Run::checkIdentification()`, `Run::checkMatch()`), duplicate IDs at the end of the run, and the manifest
before publishing. The score schema that the writer is created with is the schema of the bundle: every
run with score definitions declares it, and the first of them selects the primary score; a writer that is destroyed before `close()` or that rejected a record leaves the
destination unchanged. The typed metadata columns are chosen from the first row group of records,
which the writer buffers for this; later frequent names that the first records lack stay in the generic
list. In Python the writer is a context manager:

```python
with oms.IdentificationDataFile.Writer("out.idparquet", data.getScoreDefinitions()) as writer:
    writer.beginRun(shell)
    for query, matches in records:
        writer.add(query, matches)
```

`.idparquet` is the native format only. The `FileHandler` overloads for the established classes
import and export through `IdentificationDataAdapter` (below), so every tool that reads or writes
`.idparquet` uses native bundles. The four-table bundle of OpenMS 3.6 (psms, proteins,
protein_groups, search_params) is not read: there is no importer, and loading one reports that it
must be converted to idXML with OpenMS 3.6. OpenMS 3.6 does not read native bundles either.

## Bulk access with Arrow

`IdentificationDataArrow` gives the matches of an in-memory dataset to columnar code and takes edits
back. `matchTable()` returns an `arrow::Table` with one row per match and the columns of
`matches.parquet` (`run_uuid` last). A projection like that of `scan` selects columns and keeps the
key columns; only the selected columns are built. The
schema metadata describes the table: `openms:score_definitions`, `openms:metadata_columns` (the typed
`meta_` columns) and `openms:metadata_descriptors` (JSON, as in the manifest; the `metadata` column
refers to the descriptors by index),
`openms:primary_score` and `openms:revisions` (run UUID → `Run::getRevision()`). Without the
`metadata` column, the table has no `meta_` columns and both metadata keys are empty lists.

`applyPatch()` takes a table (or a stream of record batches) keyed by `run_uuid` and `match_id`, with
score columns named as in `matchTable()` and `target_decoy`. A null or NaN removes a supplementary
score; the primary score cannot be removed. The patch is read batch by batch (a table chunk by
chunk), so only the current batch is held: the keys and values of each row are checked, its edits are
made in a copy of its run, and the copies are swapped in after the last batch, so a patch is applied
completely or not at all, also if a later batch is invalid. `PatchOptions::add_scores` adds score definitions to every run of the score schema first (the
dataset keeps one ordered schema), e.g. for the output of a rescoring model. Revisions are only
checked when the caller passes `PatchOptions::expected_revisions`: a table that went through pandas
or polars has lost its schema metadata, so a check cannot be the default. Patching replaces the data
of the patched runs, so references to their queries and matches and bound score views must be taken
again; the runs themselves stay in place.

In pyOpenMS, `IdentificationData.to_arrow(columns=None)` returns the table as a `pyarrow.Table` (with
`columns`, only those and the keys are built; the molecule columns as a group), the dataset implements `__arrow_c_stream__` (so `pyarrow.table(data)` or `polars.from_arrow(data)` read it
directly), `revisions()` returns the run revisions, and `apply_patch(patch, add_scores=None,
expected_revisions=None)` accepts a pyarrow table or reader, a pandas frame or anything else with
`__arrow_c_stream__`; invalid patches raise `ValueError`:

```python
revisions = data.revisions()
frame = data.to_arrow(columns=["score_q_value"]).to_pandas()
frame["score_rescored"] = model.predict(frame)
data.apply_patch(frame[["run_uuid", "match_id", "score_rescored"]],
                 add_scores=[oms.IdentificationData.ScoreDefinition(name="rescored")],
                 expected_revisions=revisions)
```

`matchStream(path, ScanOptions)` reads the same table from a bundle without loading it: an
`arrow::RecordBatchReader` (or an exported Arrow C stream) over `matches.parquet` that yields batches
of at most `batch_rows` matches of the selected runs, with the projected columns. The descriptor
indices of the `metadata` column are mapped from the dictionary of their run to one dictionary for the
stream. Without that column, the reader skips the dictionary, and `openms:metadata_descriptors` and
`openms:metadata_columns` are empty, as for `matchTable()`. `openms:revisions` is missing, since stored runs have no revision. The manifest is checked
first, the tables as they are read (schema, owning run, ID ranges, primary score; the matches are not
checked against their queries as `scan` does), and an error ends the stream. `filter(input, output,
keys, ...)` writes the subset of a bundle with the matches listed in a table of `run_uuid` and
`match_id` keys, like `IdentificationDataFile::filter` with a predicate; unknown and repeated keys are
rejected before anything is published. Together they let a query engine select matches of a bundle
that does not fit in memory. `filter(data, keys, ...)` keeps the listed matches of a dataset in memory
(`IdentificationData::retainMatches()`; in pyOpenMS `IdentificationData.filter_by_keys(keys,
inference_policy, keep_empty_queries=False)`). In pyOpenMS, `IdentificationDataFile.match_stream(path, options=None)`
returns a `pyarrow.RecordBatchReader` and `IdentificationDataFile.filter_by_keys(input, output, keys,
inference_policy, keep_empty_queries=False, options=None)` takes any Arrow table or stream:

```python
import duckdb

matches = oms.IdentificationDataFile.match_stream("search.idparquet")
keys = duckdb.sql("SELECT run_uuid, match_id FROM matches WHERE score_q_value <= 0.01").arrow()
oms.IdentificationDataFile.filter_by_keys("search.idparquet", "filtered.idparquet", keys,
                                          oms.IdentificationData.InferencePolicy.DISCARD)
```

## Feature and consensus maps

`FeatureMap` and `ConsensusMap` own an `IdentificationData` value (`getIdentificationData()`).
Features link to it with `addIDQuery()`, `addIDMatch()` and `setPrimaryID()`, independently of
the legacy `PeptideIdentification`s they may also carry.

`.featureparquet` and `.consensusparquet` bundles store these parts in addition to their tables:

- `identifications/`: the map's identification data as a native bundle;
- `identification_links.parquet`: one row per link (`primary`, `query` or `match`), keyed by
  feature unique ID like `psms.parquet`. Columns: `feature_unique_id`, `link`, `run_uuid`,
  `record_id` (query or match ID), and `encoding`/`representation` for primary molecules.
  `feature_unique_id` is an `int64` holding the bits of the unsigned unique ID, like `unique_id` in
  the feature tables and `feature_unique_id` in `psms.parquet`, so IDs of 2^63 and above appear as
  negative numbers and the tables join without a cast.

Links join the feature table and the identification tables without the manifest. For example, the
best accurate-mass annotations per feature with DuckDB:

```sql
SELECT f.unique_id, f.rt, f.mz, m.name, m.adduct.name AS adduct, m.score_masserrorppmscore AS ppm
FROM 'x.featureparquet/features.parquet' f
JOIN 'x.featureparquet/identification_links.parquet' l
  ON l.feature_unique_id = f.unique_id AND l.link = 'match'
JOIN 'x.featureparquet/identifications/matches.parquet' m
  ON m.run_uuid = l.run_uuid AND m.match_id = l.record_id
WHERE abs(m.score_masserrorppmscore) < 2
ORDER BY f.unique_id, abs(m.score_masserrorppmscore);
```

Query links join `identifications/queries.parquet` on `run_uuid` and `query_id` the same way.

Every link must resolve and linked features need distinct valid unique IDs; otherwise the export
throws `Exception::InvalidValue`. Map bundles are also written to a temporary sibling directory; an
existing bundle of the same kind or an empty directory is replaced (other files in it are kept), any
other existing path is left alone. Maps without native identification data write neither part.

AccurateMassSearch writes its ID-format annotations (`-out_annotation *.featureparquet`) this way;
unmatched masses are queries without candidates. Repeated searches of one map add a run each.

featureXML and consensusXML hold peptide and protein identifications: the identification data of a
map is written converted (`IdentificationDataConverter::exportMapIdentifications`), and loading
imports them into the identification data of the map (`importMapIdentifications`).

## Conversion to and from the established classes

`IdentificationDataAdapter::fromLegacy` imports peptide/protein identifications; `toLegacy`
exports them. Export is strict by default: information the established classes cannot represent
(e.g. explicit selected candidates, compound or oligonucleotide runs, a run with more than one
database) is rejected. `LossPolicy::ALLOW` returns a loss report instead.

A legacy protein run maps to a run as follows: search engine, version, date, search parameters and
meta values become the settings (`settingsFromLegacy`); `db`, `db_version` and `taxonomy` become a
database of the run (`databaseFromLegacy`); `spectra_data` becomes the sources, and each PSM goes to
the source its `id_merge_index` names, else to the only file, else to a source without a path
(`addLegacySources`, `legacySource`); the protein hits become database sequences. The protein run is
kept as the inference result `legacy:<run>` only if export cannot rebuild it exactly from the run:
search engine output, which lists the proteins of its matches without scores, is not kept, while
protein scores, groups or coverage are. A protein score type other than the PSM score (often empty,
or the search engine score after rescoring) is then kept in the settings metadata
(`identification:legacy_protein_score_type`, `identification:legacy_protein_higher_score_better`). Export
reverses this (`settingsToLegacy`, `legacyFiles`) and writes `id_merge_index` only
for runs with several files.

A round trip keeps the order of the legacy values. Import creates the runs in the order of the
protein runs, and numbers the queries of all runs in the order of the peptide identifications.
Export writes the protein runs in run order and the peptide identifications by query ID across all
runs, which restores the legacy order; if two runs share a query ID (runs created independently, e.g.
merged datasets), it writes them run by run instead, each by query ID. The golden outputs of
IDMerger, PercolatorAdapter, ProteomicsLFQ and IsobaricWorkflow survive legacy → native → legacy
unchanged (`IdentificationDataRoundTrip_test`). Legacy meta values that a field holds are not stored twice: the spectrum
reference is the query's `data_id`, `target_decoy` of peptide and protein hits is the
`target_decoy` field of matches and database sequences, and the description of a protein hit is that
of its database sequence. Export writes them back; a meta value that
export would write differently (another spelling or value type) is kept as metadata.

An inference result becomes one protein run. Inference over several runs is exported as the
legacy model represents it: one merged protein run (as IDMerger creates it) that lists the files of
all input runs, with `id_merge_index` on each PSM. A run joins only if its search engine and
settings are mergeable by the legacy rules (`SearchParameters::mergeable`, in a `labeled_MS1` consensus
map whatever the modifications, as the labels differ); settings that are
mergeable but not identical are reported as a loss, and a run that cannot join is exported as its
own protein run without the inference result, never under another run's settings. The score
definitions of the inference result (protein, group and input score) are stored as
`identification:inference:*` metadata of the protein run, and import restores them.

`IdentificationDataConverter` keeps the RNA and compound conventions of idXML and mzTab, and
converts the identifications of feature and consensus maps (`importMapIdentifications`,
`exportMapIdentifications`). A compound hit without the `identification:name`,
`identification:formula` or `identification:adduct_formula` values that export writes gets that
detail from the AccurateMassSearch meta values (`description`, `chemical_formula`, `adduct`), which
OpenMS 3.6 wrote for compound runs and AccurateMassSearch still writes next to the details; a
formula or adduct that does not parse, or an adduct of another charge than the hit, stays metadata
only. A hit of AccurateMassSearch's legacy annotation stands for all database entries of its
formula and adduct and lists one name per entry; with several entries it gets formula and adduct
but no name. `exportIDs` writes peptide runs through `toLegacy`, and oligonucleotide and compound
runs in the idXML convention. With a
`LossPolicy` it is strict in the same way: what the legacy classes cannot hold (e.g. the definition
of a second score such as a q-value, whose values stay meta values of the hits; source identifiers;
database metadata; a second database of a run) is rejected, or with `LossPolicy::ALLOW` returned as
a list of losses. The overload without a policy logs each loss as a warning.

`FileHandler::loadIdentifications(filename, IdentificationData&)` reads native bundles directly and
imports other identification formats with `IdentificationDataConverter::importIDs()`: peptide
identifications through the adapter (`fromLegacy`), and oligonucleotide and compound identifications
of idXML in their convention (`molecule_type`, `label`).
`FileHandler::storeIdentifications(filename, const IdentificationData&)` writes `.idparquet` natively
and other formats through strict export. Reading a bundle into protein and peptide identifications, as most TOPP
tools do, is strict as well: if they cannot hold everything, the error lists what would be lost, and
`IDFileConverter -allow_loss` converts the bundle without it.

The score type of the peptide identifications names the primary score of the run. Hits without a score
type (e.g. of Digestor, or in many feature and consensus maps of OpenMS 3.6) get the score name
`unnamed score`; export writes an empty score type again (for RNA and compounds, the name). Feature maps that AccurateMassSearch of
OpenMS 3.6 annotated have hits without a sequence and without a `molecule_type`, which name their
compounds in the meta value `identifier`: they are imported as compounds.

TOPP tools using the owning model: IDMerger merges native bundles (its options `add_to`, `pepxml_protxml` and
`merge_proteins_add_PSMs` work on peptide identifications), and MapAlignerIdentification aligns them; NucleicAcidSearchEngine writes its digest and results as native
bundles (`-digest_out`, `-db_out`) and reads digests (`-digest`); AccurateMassSearch as above.
IDFileConverter reads `.idparquet` natively. It writes another bundle unchanged, and converts to
other formats with `exportIDs`. If the conversion would lose information, it fails and lists the
losses; with the flag `-allow_loss` it converts and reports each loss as a warning.

## Migration

- `.oms` files are no longer supported. Convert them with OpenMS 3.6:
  - Identifications: `IDFileConverter -in data.oms -out data.idXML` of OpenMS 3.6. The idXML file
    loads with `FileHandler::loadIdentifications()` (IDFileConverter of this version converts it to
    `.idparquet`). `IdentificationDataMigration_test` checks files converted this way: a peptide
    search and an RNA search. A dataset has one PSM score schema, so a file whose runs, or peptide
    identifications within a run, have different scores (name, direction, software or version)
    loads only as legacy identifications (`IdXMLFile`) until the scores are made uniform (e.g. with
    IDScoreSwitcher or a rescoring tool).
  - Feature and consensus maps: no tool of OpenMS 3.6 reads them from `.oms` (FileConverter 3.6
    lists the format as input, but only writes it), and pyOpenMS 3.6 has no `OMSFile`. Convert them
    with a small program against the OpenMS 3.6 library:

    ```cpp
    // Built against OpenMS 3.6: oms2featurexml in.oms out.featureXML
    #include <OpenMS/FORMAT/FeatureXMLFile.h>
    #include <OpenMS/FORMAT/OMSFile.h>
    #include <OpenMS/KERNEL/FeatureMap.h>
    #include <OpenMS/METADATA/ID/IdentificationDataConverter.h>

    int main(int argc, char** argv)
    {
      if (argc != 3) return 1;
      OpenMS::FeatureMap features;
      OpenMS::OMSFile().load(argv[1], features);
      OpenMS::IdentificationDataConverter::exportFeatureIDs(features);
      OpenMS::FeatureXMLFile().store(argv[2], features);
      return 0;
    }
    ```

    For a consensus map, use `ConsensusMap`, `exportConsensusIDs()` and `ConsensusXMLFile`. In this
    version, loading the featureXML (consensusXML) with `FeatureXMLFile` (`ConsensusXMLFile`) imports
    its identifications into the identification data of the map; `.featureparquet`
    (`.consensusparquet`) then stores them natively. `IdentificationDataMigration_test` checks a
    feature map with compound identifications converted this way. Their representation is the
    database identifier. Import takes name, formula and adduct from the meta values that
    AccurateMassSearch wrote (`description`, `chemical_formula`, `adduct`) into the molecule details,
    so mzTab-M reports them as for a native result; the meta values stay, and further scores are
    meta values.
- Code using the reference graph needs to move to IDs: `ObservationMatchRef` becomes
  `MatchReference`, iteration over `getObservationMatches()` becomes iteration over runs, sources,
  queries and matches, and score lookups go through `ScoreId` or a bound `ScoreView`.
  `BaseFeature::updateIDReferences()` is no longer needed.
- In pyOpenMS, all value types compare by value (`==`), take their fields as constructor keywords and
  print them. IDs (including `DatabaseId`), references, `MoleculeIdentity` and `QualifiedAccession`
  also hash by value and have read-only fields; mutable records are unhashable. Getters return copies;
  assign edited nested values back to the owning record. Runs are edited through
  `IdentificationData.run_view()` (also returned by `addRun`; `run_views()` gives all runs), and the
  identification data of feature and consensus maps through `identification_data_view()`; a copied
  run is never written back.

## Limits

A match takes 136 bytes on 64-bit Linux (a `PeptideHit` 120) and a sequence evidence 64 (a
`PeptideEvidence` 48); scores take 8 bytes per value in the columns of their run. Imported protein
lists are stored once: the database sequences hold sequence, description and metadata, and the
`legacy:<run>` inference result only the inference values of the proteins.

Owning loads keep every record in memory; datasets larger than memory are processed with `scan` and
`filter` or one run at a time. Loading a bundle or importing legacy identifications ends with
`Run::shrinkToFit()`, which releases the spare capacity of containers filled one record at a time;
code that builds large runs record by record can call it as well. Inference over many runs may still need substantial memory. A bundle
is rewritten as a whole: there are no partial updates on disk; scores changed in memory (for
example by an Arrow patch) are stored by writing a new bundle. Arbitrary non-UTF-8 strings are rejected rather than converted.

Scores are finite numbers; NaN stands for a missing value in the score columns. A legacy hit with a NaN or
infinite score cannot be imported or stored as `.idparquet`: the error names its spectrum and hit. Remove such
hits first, or keep the idXML file. A featureXML or consensusXML file with such a hit cannot be loaded: the
identifications of a map are always imported. The error names the file as well.
