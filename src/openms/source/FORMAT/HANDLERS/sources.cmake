### the directory name
set(directory source/FORMAT/HANDLERS)

### list all filenames of the directory here
set(sources_list
  AcqusHandler.cpp
  CachedMzMLHandler.cpp
  ConsensusXMLHandler.cpp
  FidHandler.cpp
  FeatureXMLHandler.cpp
  IndexedMzMLDecoder.cpp
  ImzMLHandler.cpp
  ImzMLHandlerHelper.cpp
  ImzMLSpectrumDecoder.cpp
  ImzMLWriter.cpp
  IndexedMzMLHandler.cpp
  IndexedMzMLRemote.h
  MascotXMLHandler.cpp
  MzDataHandler.cpp
  MzIdentMLHandler.cpp
  MzIdentMLProteinDetection.cpp
  MzIdentMLSAXHandler.cpp
  MzMLHandler.cpp
  MzMLHandlerHelper.cpp
  MzMLSpectrumDecoder.cpp
  MzMLSqliteHandler.cpp
  MzMLSqliteSwathHandler.cpp
  MzXMLHandler.cpp
  PASEFHillCentroider.cpp
  PTMXMLHandler.cpp
  ParamXMLHandler.cpp
  ThermoRawFileMetadata.cpp
  TraMLHandler.cpp
  UnimodXMLHandler.cpp
  StringManager.cpp
  XMLAttributes.cpp
  XMLHandler.cpp
  XQuestResultXMLHandler.cpp
)

if (WITH_THERMO_RAW)
  list(APPEND sources_list ThermoRawScanReader.cpp)
endif()

if (WITH_SCIEX_WIFF)
  list(APPEND sources_list SciexWiffDecoder.cpp)
endif()

### add path to the filenames
set(sources)
foreach(i ${sources_list})
  list(APPEND sources ${directory}/${i})
endforeach(i)

### pass source file list to the upper instance
set(OpenMS_sources ${OpenMS_sources} ${sources})

### source group definition
source_group("Source Files\\FORMAT\\HANDLERS" FILES ${sources})

