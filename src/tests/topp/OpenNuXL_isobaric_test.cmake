# Checks the isobaric quantification of TOPP_OpenNuXL_isobaric: OpenNuXL_isobaric_input.mzML is OpenNuXL_1_input.mzML
# with the six TMT 6-plex reporter ions added to each spectrum at the intensities 1000 (126) to 6000 (131).
if (NOT DEFINED IDXML_FILE OR NOT DEFINED TSV_FILE)
  message(FATAL_ERROR "IDXML_FILE and TSV_FILE are required")
endif()

file(READ "${IDXML_FILE}" contents)
string(REGEX MATCHALL "<PeptideHit " hits "${contents}")
list(LENGTH hits hit_count)
if (hit_count EQUAL 0)
  message(FATAL_ERROR "No PSMs in ${IDXML_FILE}")
endif()

# every hit carries the reporter intensities of its spectrum (without isotope correction)
set(channels 126 127 128 129 130 131)
set(intensity 1000)
foreach(channel IN LISTS channels)
  string(REGEX MATCHALL "name=\"isobaric_intensity_${channel}\" value=\"${intensity}.0\"" values "${contents}")
  list(LENGTH values value_count)
  if (NOT value_count EQUAL hit_count)
    message(FATAL_ERROR "${value_count} of ${hit_count} PSMs carry isobaric_intensity_${channel} = ${intensity}")
  endif()
  math(EXPR intensity "${intensity} + 1000")
endforeach()

# the input has no MS1 spectra: the purity is unknown, and not annotated
string(FIND "${contents}" "isobaric_purity" purity_position)
if (NOT purity_position EQUAL -1)
  message(FATAL_ERROR "isobaric_purity annotated without MS1 spectra")
endif()

# the TSV report has a column per channel, the purity and the MS3 spectrum (empty here: MS2 data)
file(STRINGS "${TSV_FILE}" header LIMIT_COUNT 1)
foreach(column isobaric_intensity_126 isobaric_intensity_131 isobaric_purity isobaric_quant_spectrum)
  string(FIND "${header}" "\t${column}" column_position)
  if (column_position EQUAL -1)
    message(FATAL_ERROR "The TSV report has no column ${column}")
  endif()
endforeach()

message(STATUS "Validated the reporter intensities of ${hit_count} PSMs and the TSV columns")
