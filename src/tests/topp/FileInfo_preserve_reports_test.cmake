foreach(required_var TOOL DATA_DIR WORK_DIR)
  if(NOT DEFINED ${required_var})
    message(FATAL_ERROR "FileInfo_preserve_reports_test.cmake: ${required_var} is required")
  endif()
endforeach()

file(REMOVE_RECURSE "${WORK_DIR}")
file(MAKE_DIRECTORY "${WORK_DIR}")

function(expect_preserved case_name)
  cmake_parse_arguments(ARG "" "EXPECTED_OUT;EXPECTED_TSV;OUT_FILE;TSV_FILE" "ARGS" ${ARGN})
  execute_process(
    COMMAND "${TOOL}" -test -no_progress ${ARG_ARGS}
    RESULT_VARIABLE rc
    OUTPUT_VARIABLE out
    ERROR_VARIABLE err
    WORKING_DIRECTORY "${WORK_DIR}"
  )
  if(rc EQUAL 0)
    message(FATAL_ERROR "${case_name}: expected non-zero exit code, got 0.\n--- stdout ---\n${out}\n--- stderr ---\n${err}")
  endif()
  if(DEFINED ARG_OUT_FILE)
    file(READ "${ARG_OUT_FILE}" actual_out)
    if(NOT actual_out STREQUAL "${ARG_EXPECTED_OUT}")
      message(FATAL_ERROR "${case_name}: '${ARG_OUT_FILE}' was modified/truncated (expected '${ARG_EXPECTED_OUT}', got '${actual_out}')")
    endif()
  endif()
  if(DEFINED ARG_TSV_FILE)
    file(READ "${ARG_TSV_FILE}" actual_tsv)
    if(NOT actual_tsv STREQUAL "${ARG_EXPECTED_TSV}")
      message(FATAL_ERROR "${case_name}: '${ARG_TSV_FILE}' was modified/truncated (expected '${ARG_EXPECTED_TSV}', got '${actual_tsv}')")
    endif()
  endif()
endfunction()

# 1. Missing -in with both -out and -out_tsv
set(out_missing "${WORK_DIR}/missing_report.txt")
set(tsv_missing "${WORK_DIR}/missing_report.tsv")
file(WRITE "${out_missing}" "old\n")
file(WRITE "${tsv_missing}" "x\t1\n")
expect_preserved("missing_input"
  OUT_FILE "${out_missing}" EXPECTED_OUT "old\n"
  TSV_FILE "${tsv_missing}" EXPECTED_TSV "x\t1\n"
  ARGS -in "${WORK_DIR}/missing.mzML" -out "${out_missing}" -out_tsv "${tsv_missing}"
)

# 2. Unknown input type with -out only
set(unknown_in "${WORK_DIR}/bad.unknown")
set(out_unknown "${WORK_DIR}/unknown_report.txt")
file(WRITE "${unknown_in}" "not an OpenMS file\n")
file(WRITE "${out_unknown}" "keep_unknown\n")
expect_preserved("unknown_type"
  OUT_FILE "${out_unknown}" EXPECTED_OUT "keep_unknown\n"
  ARGS -in "${unknown_in}" -out "${out_unknown}"
)

# 3. Incompatible -i flag on non-mzML with -out_tsv only
set(tsv_non_mzml "${WORK_DIR}/non_mzml_report.tsv")
file(WRITE "${tsv_non_mzml}" "keep_idx\t1\n")
expect_preserved("non_mzml_index_flag"
  TSV_FILE "${tsv_non_mzml}" EXPECTED_TSV "keep_idx\t1\n"
  ARGS -in "${DATA_DIR}/FileInfo_10_input.idXML" -i -out_tsv "${tsv_non_mzml}"
)

# 4. Corrupt mzML failing during FileInfo::run() with both -out and -out_tsv
set(corrupt_in "${WORK_DIR}/corrupt.mzML")
set(out_corrupt "${WORK_DIR}/corrupt_report.txt")
set(tsv_corrupt "${WORK_DIR}/corrupt_report.tsv")
file(WRITE "${corrupt_in}" "<not_valid_mzml")
file(WRITE "${out_corrupt}" "keep_corrupt\n")
file(WRITE "${tsv_corrupt}" "keep_corrupt\t2\n")
expect_preserved("corrupt_mzml"
  OUT_FILE "${out_corrupt}" EXPECTED_OUT "keep_corrupt\n"
  TSV_FILE "${tsv_corrupt}" EXPECTED_TSV "keep_corrupt\t2\n"
  ARGS -in "${corrupt_in}" -out "${out_corrupt}" -out_tsv "${tsv_corrupt}"
)

# 5. Unwritable -out_tsv must not truncate an existing -out file even when -in is valid
set(out_unwritable "${WORK_DIR}/keep_out.txt")
file(WRITE "${out_unwritable}" "keep_valid\n")
expect_preserved("unwritable_out_tsv"
  OUT_FILE "${out_unwritable}" EXPECTED_OUT "keep_valid\n"
  ARGS -in "${DATA_DIR}/FileInfo_1_input.dta" -in_type dta -out "${out_unwritable}" -out_tsv "${WORK_DIR}/missing_dir/report.tsv"
)

# 6. Valid control: reports are still written cleanly when input succeeds
set(out_valid "${WORK_DIR}/valid_report.txt")
set(tsv_valid "${WORK_DIR}/valid_report.tsv")
file(WRITE "${out_valid}" "old\n")
file(WRITE "${tsv_valid}" "x\t1\n")
execute_process(
  COMMAND "${TOOL}" -test -no_progress
          -in "${DATA_DIR}/FileInfo_9_input.mzML"
          -out "${out_valid}" -out_tsv "${tsv_valid}"
  RESULT_VARIABLE valid_rc
  OUTPUT_VARIABLE valid_out
  ERROR_VARIABLE valid_err
  WORKING_DIRECTORY "${WORK_DIR}"
)
if(NOT valid_rc EQUAL 0)
  message(FATAL_ERROR "valid_control: expected exit code 0, got '${valid_rc}'.\n${valid_out}${valid_err}")
endif()
file(READ "${out_valid}" valid_text)
file(READ "${tsv_valid}" valid_tsv)
string(FIND "${valid_text}" "-- General information --" txt_pos)
string(FIND "${valid_tsv}" "number of spectra" tsv_pos)
if(txt_pos EQUAL -1 OR tsv_pos EQUAL -1)
  message(FATAL_ERROR "valid_control: expected report content missing in '${out_valid}' or '${tsv_valid}'")
endif()
