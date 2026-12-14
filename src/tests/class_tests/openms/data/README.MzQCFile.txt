Test data of MzQCFile_test (mzQC 1.0.0, https://github.com/HUPO-PSI/mzQC):

MzQCFile_intro_run.mzQC, MzQCFile_intro_set.mzQC
  Official examples of the mzQC specification, copied unchanged from
  HUPO-PSI/mzQC tag v1.0.0 (commit 2d465efcba7ca056fdd21cc3aa0464d6de4cfd3e),
  specification_documents/examples/intro_run.mzQC (sha256 fe1f577d...7c0c) and
  intro_set.mzQC (sha256 6e1ec8cc...6572). Licence: Creative Commons Attribution
  4.0 International (CC BY 4.0), copyright the HUPO-PSI Quality Control working
  group; see https://github.com/HUPO-PSI/mzQC/blob/v1.0.0/LICENSE.

MzQCFile_FASTag.mzQC
  Written by FASTag 1.17.0 (https://github.com/okohlbacher/FASTag, MIT licence)
  with "FASTag -in Ecoli_MS2_small.mzML -qc_out x.mzQC" and SOURCE_DATE_EPOCH set,
  on OpenMS' share/OpenMS/examples/ID/Ecoli_MS2_small.mzML. The only change is
  the inputFile location, set to file:///data/Ecoli_MS2_small.mzML (it held the
  absolute path of the machine it was written on). PSI-MS accessions, tables of
  integer and double columns and units.

MzQCFile_values.mzQC
  Synthetic: one metric per value shape (single value, n-tuple, table, matrix,
  values kept as JSON text), the bare tokens NaN, Infinity and -Infinity, a
  legacy QC: accession, a run and a set quality. The values are made up.

MzQCFile_missing_label.mzQC, MzQCFile_wrong_type.mzQC, MzQCFile_invalid_json.mzQC
  Malformed files that load() must reject (a required member missing, a member
  of the wrong type, invalid JSON).

MzQCFile_ragged_table.mzQC
  A metric value that is an object of arrays of different length: valid mzQC
  (only a table term requires equal lengths), read as JSON text.
