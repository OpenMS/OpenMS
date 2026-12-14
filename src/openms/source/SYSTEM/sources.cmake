### the directory name
set(directory source/SYSTEM)

### list all filenames of the directory here
set(sources_list
BuildInfo.cpp
CurlInit.cpp
ExternalProcess.cpp
File.cpp
JavaInfo.cpp
Network.cpp
NetworkGetRequest.cpp
PathUtils.cpp
PythonInfo.cpp
RWrapper.cpp
StopWatch.cpp
SysInfo.cpp
SystemSettings.cpp
TempFiles.cpp
UpdateCheck.cpp
)

### add path to the filenames
set(sources)
foreach(i ${sources_list})
	list(APPEND sources ${directory}/${i})
endforeach(i)

### pass source file list to the upper instance
set(OpenMS_sources ${OpenMS_sources} ${sources})

### source group definition
source_group("Source Files\\SYSTEM" FILES ${sources})
