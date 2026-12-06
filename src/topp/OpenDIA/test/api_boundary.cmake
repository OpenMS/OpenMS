# OpenDIA uses Arrow, Parquet and SQLite through the OpenMS API only (ArrowIOHelpers, SqliteConnector), as every other
# TOPP tool does (design rule, issue #11030). They are private dependencies of libOpenMS. A tool that includes their
# headers needs their development files, and a tool that links them gets a second copy of Arrow next to the one in
# libOpenMS. Fails if the OpenDIA sources (include/, source/, OpenDIA.cpp) include an Arrow, Parquet or SQLite header
# or call the Arrow, Parquet or SQLite API. Opaque arrow::Table and arrow::Schema handles from libOpenMS are allowed.
file(GLOB_RECURSE sources "${SOURCE_DIR}/include/*.h" "${SOURCE_DIR}/source/*.cpp")
list(APPEND sources "${SOURCE_DIR}/OpenDIA.cpp")
set(bad "")
foreach(f IN LISTS sources)
  file(STRINGS "${f}" hits REGEX "#include *[<\"](arrow|parquet)/|sqlite3|parquet::|arrow::[A-Za-z_]+(\\(|Builder|Array|Status|Result|io::)")
  if(hits)
    list(APPEND bad "${f}: ${hits}")
  endif()
endforeach()
if(bad)
  string(REPLACE ";" "\n" bad "${bad}")
  message(FATAL_ERROR "Arrow, Parquet or SQLite API in OpenDIA:\n${bad}")
endif()
message(STATUS "OpenDIA: no Arrow, Parquet or SQLite API in ${SOURCE_DIR}")
