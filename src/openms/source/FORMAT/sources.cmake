### the directory name
set(directory source/FORMAT)

### list all filenames of the directory here
set(sources_list
AbsoluteQuantitationMethodFile.cpp
AbsoluteQuantitationStandardsFile.cpp
Base64.cpp
BedRModFile.cpp
Bzip2Ifstream.cpp
Bzip2InputStream.cpp
CachedMzML.cpp
ChromeleonFile.cpp
CompoundFileReader.cpp
CompressedInputSource.cpp
DecompressingInputStream.cpp
CVMappingFile.cpp
ConsensusXMLFile.cpp
ControlledVocabulary.cpp
CsvFile.cpp
DTA2DFile.cpp
DTAFile.cpp
EDTAFile.cpp
ExperimentalDesignFile.cpp
FASTAFile.cpp
FeatureXMLFile.cpp
FLASHDeconvFeatureFile.cpp
FLASHDeconvSpectrumFile.cpp
FLASHTnTFile.cpp
FileHandler.cpp
IdentificationDataArrow.cpp
IdentificationDataFile.cpp
IdentificationDataFileSupport.cpp
IdentificationDataFileInference.cpp
FileInfo.cpp
FileTypes.cpp
FileNameUtils.cpp
GNPSMetaValueFile.cpp
GNPSMGFFile.cpp
GNPSQuantificationFile.cpp
GzipIfstream.cpp
GzipInputStream.cpp
ZipIfstream.cpp
ZipInputStream.cpp
IBSpectraFile.cpp
IdXMLFile.cpp
ImzMLFile.cpp
ImzMLImagingReader.cpp
IndentedStream.cpp
IndexedMzMLFileLoader.cpp
InspectInfile.cpp
InspectOutfile.cpp
KroenikFile.cpp
MRMFeaturePickerFile.cpp
MRMFeatureQCFile.cpp
MS2File.cpp
MSNumpressCoder.cpp
MapIdentificationParquet.cpp
MSPFile.cpp
MSPGenericFile.cpp
MSstatsFile.cpp
MascotGenericFile.cpp
MascotRemoteQuery.cpp
MascotXMLFile.cpp
MsInspectFile.cpp
MzDataFile.cpp
MzIdentMLFile.cpp
MzMLFile.cpp
MzPeakFile.cpp
MzQC.cpp
MzQCFile.cpp
MzTab.cpp
MzTabBase.cpp
MzTabM.cpp
MzTabFile.cpp
MzTabMFile.cpp
MzXMLFile.cpp
OMSSACSVFile.cpp
OMSSAXMLFile.cpp
OSWFile.cpp
OSWParquetFile.cpp
ParamCTDFile.cpp
ParamCWLFile.cpp
ParamJSONFile.cpp
ParamXMLFile.cpp
ParquetTableComparator.cpp
PEFFFile.cpp
PTMXMLFile.cpp
PepNovoInfile.cpp
PepNovoOutfile.cpp
PepXMLFile.cpp
PepXMLFileMascot.cpp
PercolatorInfile.cpp
PercolatorOutfile.cpp
ProtXMLFile.cpp
SequestInfile.cpp
SequestOutfile.cpp
SearchEngineFileHelpers.cpp
Sha1Helpers.cpp
SpecArrayFile.cpp
SqliteConnector.cpp
SqMassFile.cpp
SwathFile.cpp
SVOutStream.cpp
TextFile.cpp
TraMLFile.cpp
TransformationXMLFile.cpp
UnimodXMLFile.cpp
XMassFile.cpp
XMLFile.cpp
XQuestResultXMLFile.cpp
XTandemInfile.cpp
XTandemXMLFile.cpp
ZlibCompression.cpp
ZstdCompression.cpp
MRMFile.cpp
TargetedDataFileLoader.cpp
)

list(APPEND sources_list ZipArchiveFile.cpp)
list(APPEND sources_list ZipRandomAccessFile.cpp)
list(APPEND sources_list MSExperimentArrowExport.cpp)
list(APPEND sources_list ConsensusMapArrowExport.cpp)
list(APPEND sources_list ParquetFile.cpp)
list(APPEND sources_list ParquetFilter.cpp)
list(APPEND sources_list QPXFile.cpp)
list(APPEND sources_list QPXIdentity.cpp)
list(APPEND sources_list XICParquetFile.cpp)
list(APPEND sources_list XIMParquetFile.cpp)
list(APPEND sources_list XIPMParquetFile.cpp)
list(APPEND sources_list ProteinGroupArrowExport.cpp)
list(APPEND sources_list QPXCollectionExport.cpp)
list(APPEND sources_list QPXValueValidation.cpp)
list(APPEND sources_list QPXDatasetExport.cpp)
list(APPEND sources_list ProteinIdentificationArrowIO.cpp)
list(APPEND sources_list FeatureMapArrowIO.cpp)
list(APPEND sources_list ConsensusMapArrowIO.cpp)
list(APPEND sources_list ModificationDefinitionIO.cpp)
list(APPEND sources_list ArrowSchemaRegistry.cpp)
list(APPEND sources_list ArrowIOHelpers.cpp)
list(APPEND sources_list ArrowTableStream.cpp)
list(APPEND sources_list ArrowFileIOHelpers.cpp)

if (WITH_OPENTIMS)
  list(APPEND sources_list BrukerTimsFile.cpp)
  list(APPEND sources_list BrukerTimsImagingFile.cpp)
  list(APPEND sources_list BrukerTimsImagingReader.cpp)
  list(APPEND sources_list RationalScan2ImConverter.cpp)
  list(APPEND sources_list MzCalibrationTof2MzConverter.cpp)
endif()

if (WITH_THERMO_RAW)
  list(APPEND sources_list OnDiscThermoRawExperiment.cpp ThermoRawFile.cpp)
endif()

if (WITH_SCIEX_WIFF)
  list(APPEND sources_list SciexWiffFile.cpp)
endif()

### add path to the filenames
set(sources)
foreach(i ${sources_list})
	list(APPEND sources ${directory}/${i})
endforeach(i)

### pass source file list to the upper instance
set(OpenMS_sources ${OpenMS_sources} ${sources})

### source group definition
source_group("Source Files\\FORMAT" FILES ${sources})

list(APPEND OpenMS_private_headers ${directory}/ArrowFileIOHelpers.h)
list(APPEND OpenMS_private_headers ${directory}/SearchEngineFileHelpers.h)
list(APPEND OpenMS_private_headers ${directory}/Sha1Helpers.h)
# Private Arrow-based implementation shared by the native identification codecs.
list(APPEND OpenMS_private_headers ${directory}/IdentificationDataFileSupport.h)
list(APPEND OpenMS_private_headers ${directory}/IdentificationDataMatchTable.h)
list(APPEND OpenMS_private_headers ${directory}/MapIdentificationParquet.h)
