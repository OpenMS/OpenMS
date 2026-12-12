# Checks the label-free quantification of TOPP_OpenNuXL_lfq: OpenNuXL_lfq_input.mzML is OpenNuXL_1_input.mzML with MS1
# spectra added (every second from 10 to 50 s), in which the precursor of each MS2 spectrum (its selected ion m/z as the
# monoisotopic m/z, its charge) elutes around the retention time of the MS2 spectrum.
if (NOT DEFINED IDXML_FILE OR NOT DEFINED TSV_FILE)
  message(FATAL_ERROR "IDXML_FILE and TSV_FILE are required")
endif()

file(READ "${IDXML_FILE}" contents)
string(REGEX MATCHALL "<PeptideHit " hits "${contents}")
list(LENGTH hits hit_count)
if (hit_count EQUAL 0)
  message(FATAL_ERROR "No PSMs in ${IDXML_FILE}")
endif()

# the PSMs mapped to the feature of their precursor carry its intensity (a positive number)
string(REGEX MATCHALL "name=\"lfq_intensity\" value=\"[0-9][0-9.e+]*\"" values "${contents}")
list(LENGTH values value_count)
if (value_count LESS ${MIN_QUANTIFIED})
  message(FATAL_ERROR "Only ${value_count} of ${hit_count} PSMs carry lfq_intensity (expected at least ${MIN_QUANTIFIED})")
endif()
string(REGEX MATCHALL "name=\"lfq_intensity\" value=\"0(\\.0)?\"" zeros "${contents}")
list(LENGTH zeros zero_count)
if (NOT zero_count EQUAL 0)
  message(FATAL_ERROR "${zero_count} PSMs carry lfq_intensity 0")
endif()

# the TSV report has the column
file(STRINGS "${TSV_FILE}" header LIMIT_COUNT 1)
string(FIND "${header}" "\tlfq_intensity" column_position)
if (column_position EQUAL -1)
  message(FATAL_ERROR "The TSV report has no column lfq_intensity")
endif()

message(STATUS "Validated lfq_intensity on ${value_count} of ${hit_count} PSMs and the TSV column")
