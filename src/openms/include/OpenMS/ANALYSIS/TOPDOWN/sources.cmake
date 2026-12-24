### the directory name
set(directory include/OpenMS/ANALYSIS/TOPDOWN)

### list all header files of the directory here
set(sources_list_h
        DeconvolvedSpectrum.h
        SpectralDeconvolution.h
        FLASHAnnotatorAlgorithm.h
        FLASHDeconvAlgorithm.h
        FLASHExtenderAlgorithm.h
        FLASHGappedTaggerAlgorithm.h
        FLASHHelperClasses.h
        FLASHHugePages.h
        FLASHQuantAlgorithm.h
        FLASHQuantHelper.h
        FLASHTaggerAlgorithm.h
        FLASHTnTAlgorithm.h
        FLASHTnTCandidateRanker.h
        MassFeatureTrace.h
        MassLadderAlgorithm.h
        PeakGroup.h
        PeakGroupScoring.h
        ProteoformDatabase.h
        Qvalue.h
        TopDownHelperClasses.h
        TopDownIsobaricQuantification.h
)

### add path to the filenames
set(sources_h)
foreach (i ${sources_list_h})
    list(APPEND sources_h ${directory}/${i})
endforeach (i)

### source group definition
source_group("Header Files\\OpenMS\\ANALYSIS\\TOPDOWN" FILES ${sources_h})

set(OpenMS_sources_h ${OpenMS_sources_h} ${sources_h})

