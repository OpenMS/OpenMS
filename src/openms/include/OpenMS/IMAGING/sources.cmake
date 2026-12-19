### the directory name
set(directory include/OpenMS/IMAGING)

### list all header files of the directory here
set(sources_list_h
IMSImagingExperiment.h
IMSImagingReader.h
IonImage.h
IonImageExtraction.h
IonImageStack.h
MSImagingGeometry.h
MSImagingExperiment.h
MSImagingKeys.h
MSImagingRegion.h
MSImagingTypes.h
OnDiscMSImagingExperiment.h
SpectrumCursor.h
SumWindows.h
)

### add path to the filenames
set(sources_h)
foreach(i ${sources_list_h})
	list(APPEND sources_h ${directory}/${i})
endforeach(i)

### source group definition
source_group("Header Files\\OpenMS\\IMAGING" FILES ${sources_h})

set(OpenMS_sources_h ${OpenMS_sources_h} ${sources_h})
