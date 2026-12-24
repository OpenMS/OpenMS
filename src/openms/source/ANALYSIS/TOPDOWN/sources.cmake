### the directory name
set(directory source/ANALYSIS/TOPDOWN)

### list all filenames of the directory here
set(sources_list
        DeconvolvedSpectrum.cpp
        SpectralDeconvolution.cpp
        FLASHAnnotatorAlgorithm.cpp
        FLASHDeconvAlgorithm.cpp
        FLASHExtenderAlgorithm.cpp
        FLASHGappedTaggerAlgorithm.cpp
        FLASHHelperClasses.cpp
        FLASHHugePages.cpp
        FLASHQuantAlgorithm.cpp
        FLASHQuantHelper.cpp
        FLASHTaggerAlgorithm.cpp
        FLASHTnTAlgorithm.cpp
        FLASHTnTCandidateRanker.cpp
        MassFeatureTrace.cpp
        MassLadderAlgorithm.cpp
        PeakGroup.cpp
        PeakGroupScoring.cpp
        ProteoformDatabase.cpp
        Qvalue.cpp
        TopDownHelperClasses.cpp
        TopDownIsobaricQuantification.cpp
)

### add path to the filenames
set(sources)
foreach (i ${sources_list})
    list(APPEND sources ${directory}/${i})
endforeach (i)

### pass source file list to the upper instance
set(OpenMS_sources ${OpenMS_sources} ${sources})

### source group definition
source_group("Source Files\\ANALYSIS\\TOPDOWN" FILES ${sources})
list(APPEND OpenMS_private_headers ${directory}/FLASHTnTCandidateModel.h)

