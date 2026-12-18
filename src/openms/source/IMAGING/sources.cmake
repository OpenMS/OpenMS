### the directory name
set(directory source/IMAGING)

### list all filenames of the directory here
set(sources_list
IMSImagingExperiment.cpp
IMSImagingReader.cpp
IonImage.cpp
IonImageExtraction.cpp
IonImageStack.cpp
MSImagingGeometry.cpp
MSImagingExperiment.cpp
MSImagingRegion.cpp
OnDiscMSImagingExperiment.cpp
SpectrumCursor.cpp
SumWindows.cpp
)

### add path to the filenames
set(sources)
foreach(i ${sources_list})
	list(APPEND sources ${directory}/${i})
endforeach(i)

### pass source file list to the upper instance
set(OpenMS_sources ${OpenMS_sources} ${sources})

### source group definition
source_group("Source Files\\IMAGING" FILES ${sources})
