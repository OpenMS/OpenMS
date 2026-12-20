// pyOpenMS nanobind bindings
// Domain: misc

#include "all_casters.h"
#include "nanobind_ms_data_consumer.h"
#include <OpenMS/config.h> // for WITH_WNETALIGN
#include <OpenMS/ANALYSIS/DECHARGING/FeatureDeconvolution.h>
#include <OpenMS/ANALYSIS/DECHARGING/MetaboliteFeatureDeconvolution.h>
#include <OpenMS/ANALYSIS/ID/AScore.h>
#include <OpenMS/ANALYSIS/ID/AccurateMassSearchEngine.h>
#include <OpenMS/ANALYSIS/ID/BasicProteinInferenceAlgorithm.h>
#include <OpenMS/ANALYSIS/ID/BayesianProteinInferenceAlgorithm.h>
#include <OpenMS/ANALYSIS/ID/FIAMSDataProcessor.h>
#include <OpenMS/ANALYSIS/ID/FalseDiscoveryRate.h>
#include <OpenMS/ANALYSIS/ID/IDDecoyProbability.h>
#include <OpenMS/ANALYSIS/ID/IDMapper.h>
#include <OpenMS/ANALYSIS/ID/IDRipper.h>
#include <OpenMS/ANALYSIS/ID/IDScoreSwitcherAlgorithm.h>
#include <OpenMS/ANALYSIS/ID/MetaboliteSpectralMatching.h>
#include <OpenMS/ANALYSIS/ID/PeptideIndexing.h>
#include <OpenMS/ANALYSIS/ID/OpenSearchModificationAnalysis.h>
#include <OpenMS/ANALYSIS/ID/PROSE/ProSEAlgorithm.h>
#include <OpenMS/ANALYSIS/ID/SimpleSearchEngineAlgorithm.h>
#include <OpenMS/ANALYSIS/ID/SiriusExportAlgorithm.h>
#include <OpenMS/ANALYSIS/MAPMATCHING/BaseGroupFinder.h>
#include <OpenMS/ANALYSIS/MAPMATCHING/FeatureDistance.h>
#include <OpenMS/ANALYSIS/MAPMATCHING/FeatureGroupingAlgorithm.h>
#include <OpenMS/ANALYSIS/MAPMATCHING/FeatureGroupingAlgorithmKD.h>
#include <OpenMS/ANALYSIS/MAPMATCHING/FeatureGroupingAlgorithmLabeled.h>
#include <OpenMS/ANALYSIS/MAPMATCHING/FeatureGroupingAlgorithmQT.h>
#include <OpenMS/ANALYSIS/MAPMATCHING/FeatureGroupingAlgorithmUnlabeled.h>
#ifdef WITH_WNETALIGN
#include <OpenMS/ANALYSIS/MAPMATCHING/FeatureGroupingAlgorithmWNet.h>
#include <OpenMS/ANALYSIS/MAPMATCHING/WNetMatcher.h>
#endif
#include <OpenMS/ANALYSIS/MAPMATCHING/PipEchoAlgorithm.h>
#include <OpenMS/ANALYSIS/MAPMATCHING/LabeledPairFinder.h>
#include <OpenMS/ANALYSIS/MAPMATCHING/MapAlignmentAlgorithmIdentification.h>
#include <OpenMS/ANALYSIS/MAPMATCHING/MapAlignmentAlgorithmPoseClustering.h>
#include <OpenMS/ANALYSIS/MAPMATCHING/QTClusterFinder.h>
#include <OpenMS/ANALYSIS/MAPMATCHING/StablePairFinder.h>
#include <OpenMS/ANALYSIS/MRM/ReactionMonitoringTransition.h>
#include <OpenMS/ANALYSIS/OPENSWATH/ChromatogramExtractor.h>
#include <OpenMS/ANALYSIS/OPENSWATH/ChromatogramExtractorAlgorithm.h>
#include <OpenMS/ANALYSIS/OPENSWATH/ConfidenceScoring.h>
#include <OpenMS/ANALYSIS/OPENSWATH/DATAACCESS/DataAccessHelper.h>
#include <OpenMS/ANALYSIS/OPENSWATH/DATAACCESS/SpectrumAccessOpenMS.h>
#include <OpenMS/ANALYSIS/OPENSWATH/DATAACCESS/SpectrumAccessOpenMSInMemory.h>
#include <OpenMS/ANALYSIS/OPENSWATH/DIAScoring.h>
#include <OpenMS/ANALYSIS/OPENSWATH/MRMAssay.h>
#include <OpenMS/ANALYSIS/OPENSWATH/MRMDecoy.h>
#include <OpenMS/ANALYSIS/OPENSWATH/MRMFeatureFilter.h>
#include <OpenMS/ANALYSIS/OPENSWATH/MRMFeatureFinderScoring.h>
#include <OpenMS/ANALYSIS/OPENSWATH/MRMTransitionGroupPicker.h>
#include <OpenMS/ANALYSIS/OPENSWATH/MasstraceCorrelator.h>
#include <OpenMS/ANALYSIS/OPENSWATH/PeakMapExtractor.h>
#include <OpenMS/ANALYSIS/OPENSWATH/TransitionListEvidenceFilter.h>
#include <OpenMS/ANALYSIS/OPENSWATH/PeakIntegrator.h>
#include <OpenMS/ANALYSIS/OPENSWATH/PeakPickerChromatogram.h>
#include <OpenMS/ANALYSIS/OPENSWATH/SwathMapMassCorrection.h>
#include <OpenMS/ANALYSIS/OPENSWATH/TargetedSpectraExtractor.h>
#include <OpenMS/ANALYSIS/OPENSWATH/TransitionPQPFile.h>
#include <OpenMS/ANALYSIS/OPENSWATH/TransitionTSVFile.h>
#include <OpenMS/ANALYSIS/QUANTITATION/AbsoluteQuantitation.h>
#include <OpenMS/ANALYSIS/QUANTITATION/AbsoluteQuantitationMethod.h>
#include <OpenMS/ANALYSIS/QUANTITATION/IsobaricChannelExtractor.h>
#include <OpenMS/ANALYSIS/QUANTITATION/IsobaricSpectrumQuantifier.h>
#include <OpenMS/ANALYSIS/QUANTITATION/IsobaricQuantifier.h>
#include <OpenMS/ANALYSIS/QUANTITATION/IsobaricQuantitationMethod.h>
#include <OpenMS/ANALYSIS/QUANTITATION/IsotopeLabelingMDVs.h>
#include <OpenMS/ANALYSIS/QUANTITATION/ItraqEightPlexQuantitationMethod.h>
#include <OpenMS/ANALYSIS/QUANTITATION/ItraqFourPlexQuantitationMethod.h>
#include <OpenMS/ANALYSIS/QUANTITATION/PeptideAndProteinQuant.h>
#include <OpenMS/ANALYSIS/QUANTITATION/TMTEighteenPlexQuantitationMethod.h>
#include <OpenMS/ANALYSIS/QUANTITATION/TMTElevenPlexQuantitationMethod.h>
#include <OpenMS/ANALYSIS/QUANTITATION/TMTSixPlexQuantitationMethod.h>
#include <OpenMS/ANALYSIS/QUANTITATION/TMTSixteenPlexQuantitationMethod.h>
#include <OpenMS/ANALYSIS/QUANTITATION/TMTTenPlexQuantitationMethod.h>
#include <OpenMS/ANALYSIS/TARGETED/MRMMapping.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHDeconvAlgorithm.h>
#include <OpenMS/ANALYSIS/TOPDOWN/SpectralDeconvolution.h>
#include <OpenMS/ANALYSIS/XLMS/OpenPepXLAlgorithm.h>
#include <OpenMS/ANALYSIS/XLMS/XFDRAlgorithm.h>
#include <OpenMS/CHEMISTRY/MASSDECOMPOSITION/MassDecompositionAlgorithm.h>
#include <OpenMS/CHEMISTRY/NucleicAcidSpectrumGenerator.h>
#include <OpenMS/CHEMISTRY/SimpleTSGXLMS.h>
#include <OpenMS/CHEMISTRY/SpectrumAnnotator.h>
#include <OpenMS/CHEMISTRY/TheoreticalSpectrumGenerator.h>
#include <OpenMS/CHEMISTRY/TheoreticalSpectrumGeneratorXLMS.h>
#include <OpenMS/COMPARISON/SpectrumAlignment.h>
#include <OpenMS/CONCEPT/ProgressLogger.h>
#include <OpenMS/DATASTRUCTURES/DefaultParamHandler.h>
#include <OpenMS/FEATUREFINDER/Biosaur2Algorithm.h>
#include <OpenMS/FEATUREFINDER/ElutionModelFitter.h>
#include <OpenMS/FEATUREFINDER/ElutionPeakDetection.h>
#include <OpenMS/FEATUREFINDER/EmgFitter1D.h>
#include <OpenMS/FEATUREFINDER/FeatureFinderAlgorithmMetaboIdent.h>
#include <OpenMS/FEATUREFINDER/FeatureFinderAlgorithmPicked.h>
#include <OpenMS/FEATUREFINDER/FeatureFinderIdentificationAlgorithm.h>
#include <OpenMS/FEATUREFINDER/FeatureFinderMultiplexAlgorithm.h>
#include <OpenMS/FEATUREFINDER/FeatureFindingMetabo.h>
#include <OpenMS/FEATUREFINDER/Fitter1D.h>
#include <OpenMS/FEATUREFINDER/LevMarqFitter1D.h>
#include <OpenMS/FEATUREFINDER/MassTraceDetection.h>
#include <OpenMS/FEATUREFINDER/MultiplexDeltaMassesGenerator.h>
#include <OpenMS/FEATUREFINDER/MultiplexResolverAlgorithm.h>
#include <OpenMS/FORMAT/AbsoluteQuantitationMethodFile.h>
#include <OpenMS/FORMAT/ConsensusXMLFile.h>
#include <OpenMS/FORMAT/CsvFile.h>
#include <OpenMS/FORMAT/DATAACCESS/MSDataAggregatingConsumer.h>
#include <OpenMS/FORMAT/DATAACCESS/MSDataCachedConsumer.h>
#include <OpenMS/FORMAT/DATAACCESS/MSDataSqlConsumer.h>
#include <OpenMS/FORMAT/DATAACCESS/MSDataStoringConsumer.h>
#include <OpenMS/FORMAT/DTA2DFile.h>
#include <OpenMS/FORMAT/FASTAFile.h>
#include <OpenMS/FORMAT/FeatureXMLFile.h>
#include <OpenMS/FORMAT/GNPSMGFFile.h>
#include <OpenMS/FORMAT/HANDLERS/CachedMzMLHandler.h>
#include <OpenMS/FORMAT/IdXMLFile.h>
#include <OpenMS/FORMAT/MRMFeaturePickerFile.h>
#include <OpenMS/FORMAT/MRMFeatureQCFile.h>
#include <OpenMS/FORMAT/MS2File.h>
#include <OpenMS/FORMAT/MSPFile.h>
#include <OpenMS/FORMAT/MascotGenericFile.h>
#include <OpenMS/FORMAT/MascotXMLFile.h>
#include <OpenMS/METADATA/SpectrumMetaDataLookup.h>
#include <OpenMS/FORMAT/MzDataFile.h>
#include <OpenMS/FORMAT/MzIdentMLFile.h>
#include <OpenMS/FORMAT/MzMLFile.h>
#include <OpenMS/FORMAT/MzXMLFile.h>
#include <OpenMS/FORMAT/OMSSAXMLFile.h>
#include <OpenMS/FORMAT/PEFFFile.h>
#include <OpenMS/FORMAT/ParamXMLFile.h>
#include <OpenMS/FORMAT/PepXMLFile.h>
#include <OpenMS/FORMAT/PepXMLFileMascot.h>
#include <OpenMS/FORMAT/ProtXMLFile.h>
#include <OpenMS/FORMAT/SwathFile.h>
#include <OpenMS/FORMAT/TextFile.h>
#include <OpenMS/FORMAT/TraMLFile.h>
#include <OpenMS/FORMAT/TransformationXMLFile.h>
#include <OpenMS/FORMAT/UnimodXMLFile.h>
#include <OpenMS/FORMAT/XMLFile.h>
#include <OpenMS/FORMAT/XQuestResultXMLFile.h>
#include <OpenMS/FORMAT/XTandemInfile.h>
#include <OpenMS/FORMAT/XTandemXMLFile.h>
#include <OpenMS/INTERFACES/DataStructures.h>
#include <OpenMS/INTERFACES/IMSDataConsumer.h>
#include <OpenMS/IONMOBILITY/FAIMSHelper.h>
#include <OpenMS/IONMOBILITY/IMTypes.h>
#include <OpenMS/KERNEL/ConsensusMap.h>
#include <OpenMS/KERNEL/FeatureMap.h>
#include <OpenMS/KERNEL/MSChromatogram.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/KERNEL/MSSpectrum.h>
#include <OpenMS/MATH/MISC/EmgGradientDescent.h>
#include <OpenMS/MATH/STATISTICS/PosteriorErrorProbabilityModel.h>
#include <OpenMS/METADATA/AnnotatedMSRun.h>
#include <OpenMS/METADATA/PeptideIdentification.h>
#include <OpenMS/METADATA/PeptideIdentificationList.h>
#include <OpenMS/METADATA/ProteinIdentification.h>
#include <OpenMS/ML/CLUSTERING/AverageLinkage.h>
#include <OpenMS/OPENSWATHALGO/DATAACCESS/TransitionExperiment.h>
#include <OpenMS/PROCESSING/BASELINE/MorphologicalFilter.h>
#include <OpenMS/PROCESSING/CALIBRATION/InternalCalibration.h>
#include <OpenMS/PROCESSING/CENTROIDING/PeakPickerHiRes.h>
#include <OpenMS/PROCESSING/CENTROIDING/PeakPickerIM.h>
#include <OpenMS/PROCESSING/CENTROIDING/PeakPickerIterative.h>
#include <OpenMS/PROCESSING/FILTERING/NLargest.h>
#include <OpenMS/PROCESSING/FILTERING/ThresholdMower.h>
#include <OpenMS/PROCESSING/FILTERING/WindowMower.h>
#include <OpenMS/PROCESSING/RESAMPLING/LinearResamplerAlign.h>
#include <OpenMS/PROCESSING/SCALING/Normalizer.h>
#include <OpenMS/PROCESSING/SCALING/RankScaler.h>
#include <OpenMS/PROCESSING/SCALING/SqrtScaler.h>
#include <OpenMS/PROCESSING/SMOOTHING/GaussFilter.h>
#include <OpenMS/PROCESSING/SMOOTHING/ModifiedSincSmoother.h>
#include <OpenMS/PROCESSING/SMOOTHING/LowessSmoothing.h>
#include <OpenMS/PROCESSING/SMOOTHING/SavitzkyGolayFilter.h>
#include <OpenMS/PROCESSING/SPECTRAMERGING/SpectraMerger.h>
#include <OpenMS/QC/IDFreeMassErrorEstimator.h>
#include <OpenMS/SYSTEM/BuildInfo.h>
#include <OpenMS/SYSTEM/File.h>
#include <OpenMS/SYSTEM/SystemSettings.h>
#include <OpenMS/SYSTEM/TempFiles.h>
#include <OpenMS/SYSTEM/JavaInfo.h>
#include <iomanip>
#include <nanobind/make_iterator.h>
#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/operators.h>
#include <nanobind/stl/map.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/set.h>
#include <nanobind/stl/shared_ptr.h>
#include <nanobind/stl/unordered_map.h>
#include <nanobind/stl/vector.h>
#include <sstream>
#include "binding_utils.h"

namespace nb = nanobind;
using namespace nb::literals;

NB_MODULE(_pyopenms_misc, m) {
    m.doc() = "pyOpenMS misc bindings";

    // -----------------------------------------------------------------------
    // BinaryDataArray
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::Interfaces::BinaryDataArray>(m, "BinaryDataArray", "OpenMS class BinaryDataArray")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::Interfaces::BinaryDataArray &>())
        .def("__copy__", [](const OpenMS::Interfaces::BinaryDataArray& self) { return OpenMS::Interfaces::BinaryDataArray(self); })
        .def("__deepcopy__", [](const OpenMS::Interfaces::BinaryDataArray& self, nb::dict) { return OpenMS::Interfaces::BinaryDataArray(self); }, "memo"_a)
        .def_rw("data", &OpenMS::Interfaces::BinaryDataArray::data)
        ;

    // -----------------------------------------------------------------------
    // Chromatogram
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::Interfaces::Chromatogram>(m, "Chromatogram", "OpenMS class Chromatogram")
        .def(nb::init<>())
        .def_rw("defaultArrayLength", &OpenMS::Interfaces::Chromatogram::defaultArrayLength)

        .def("setTimeArray", [](OpenMS::Interfaces::Chromatogram& self, std::vector<double> data) {
            auto arr = std::make_shared<OpenMS::Interfaces::BinaryDataArray>();
            arr->data = std::move(data);
            self.setTimeArray(arr);
        }, "data"_a, "Set time array from list")

        .def("setIntensityArray", [](OpenMS::Interfaces::Chromatogram& self, std::vector<double> data) {
            auto arr = std::make_shared<OpenMS::Interfaces::BinaryDataArray>();
            arr->data = std::move(data);
            self.setIntensityArray(arr);
        }, "data"_a, "Set intensity array from list")

        .def("getTimeArray", [](const OpenMS::Interfaces::Chromatogram& self) {
            auto arr = self.getTimeArray();
            if (!arr) return std::vector<double>();
            return arr->data;
        }, "Get time array")

        .def("getIntensityArray", [](const OpenMS::Interfaces::Chromatogram& self) {
            auto arr = self.getIntensityArray();
            if (!arr) return std::vector<double>();
            return arr->data;
        }, "Get intensity array")
        ;

    // -----------------------------------------------------------------------
    // DefaultParamHandler
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::DefaultParamHandler>(m, "DefaultParamHandler", "A base class for all classes handling default parameters")
        .def(nb::init<const OpenMS::DefaultParamHandler &>())
        .def(nb::init<std::string>())
        .def("__copy__", [](const OpenMS::DefaultParamHandler& self) { return OpenMS::DefaultParamHandler(self); })
        .def("__deepcopy__", [](const OpenMS::DefaultParamHandler& self, nb::dict) { return OpenMS::DefaultParamHandler(self); }, "memo"_a)
        .def("setParameters", [](OpenMS::DefaultParamHandler& self, const OpenMS::Param& param) { return self.setParameters(param); }, "param"_a, "Sets the parameters")
        .def("getParameters", [](const OpenMS::DefaultParamHandler& self) -> OpenMS::Param { return self.getParameters(); }, "Returns the parameters")
        .def("getDefaults", [](const OpenMS::DefaultParamHandler& self) -> OpenMS::Param { return self.getDefaults(); }, "Returns the default parameters")
        .def("getName", [](const OpenMS::DefaultParamHandler& self) { return self.getName(); }, "Returns the name")
        .def("setName", [](OpenMS::DefaultParamHandler& self, const std::string& name) { return self.setName(name); }, "name"_a, "Sets the name")
        .def("getSubsections", [](const OpenMS::DefaultParamHandler& self) -> const std::vector<std::string> & { return self.getSubsections(); })
        ;

    // -----------------------------------------------------------------------
    // AScore
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::AScore, OpenMS::DefaultParamHandler>(m, "AScore", 
        R"doc(
Implementation of the Ascore For a given peptide sequence and its
MS/MS spectrum it identifies the most probable
phosphorylation-site(s). For each phosphorylation site a probability
score is calculated. The algorithm is implemented according to
Beausoleil et al. (Nat. Biotechnol. 2006)
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::AScore &>())
        .def("__copy__", [](const OpenMS::AScore& self) { return OpenMS::AScore(self); })
        .def("__deepcopy__", [](const OpenMS::AScore& self, nb::dict) { return OpenMS::AScore(self); }, "memo"_a)
        .def("compute", [](OpenMS::AScore& self, const OpenMS::PeptideHit& hit, OpenMS::MSSpectrum& real_spectrum) { return self.compute(hit, real_spectrum); }, "hit"_a, "real_spectrum"_a)
        ;

    // -----------------------------------------------------------------------
    // AbsoluteQuantitation
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::AbsoluteQuantitation, OpenMS::DefaultParamHandler>(m, "AbsoluteQuantitation", 
        R"doc(
Absolute quantitation using calibration curves and internal standards

This class supports absolute or relative quantitation for targeted workflows
using Isotope Dilution Mass Spectrometry (IDMS). A transformation model is
fitted using standards with known concentrations, then applied to quantify
unknown samples.

Workflow:
1. Set quantitation methods with setQuantMethods()
2. Fit calibration curves with optimizeCalibrationCurves() or fitCalibration()
3. Quantify unknowns with quantifyComponents()

Example usage:

.. code-block:: python

    from pyopenms import *

    # Set up quantitation method
    method = AbsoluteQuantitationMethod()
    method.setComponentName("glucose")
    method.setFeatureName("peak_apex_int")
    method.setISName("glucose_13C6")
    method.setTransformationModel("linear")
    method.setLLOQ(1.0)
    method.setULOQ(500.0)

    aq = AbsoluteQuantitation()
    aq.setQuantMethods([method])

    # Quantify unknowns
    unknowns = FeatureMap()
    FeatureXMLFile().load("unknowns.featureXML", unknowns)
    aq.quantifyComponents(unknowns)

    # Results stored as metavalues
    for f in unknowns:
        if f.metaValueExists("calculated_concentration"):
            print(f.getMetaValue("PeptideRef"), f.getMetaValue("calculated_concentration"))
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::AbsoluteQuantitation &>())
        .def("__copy__", [](const OpenMS::AbsoluteQuantitation& self) { return OpenMS::AbsoluteQuantitation(self); })
        .def("__deepcopy__", [](const OpenMS::AbsoluteQuantitation& self, nb::dict) { return OpenMS::AbsoluteQuantitation(self); }, "memo"_a)
        .def("calculateRatio", [](OpenMS::AbsoluteQuantitation& self, const OpenMS::Feature& component_1, const OpenMS::Feature& component_2, const std::string& feature_name) { return self.calculateRatio(component_1, component_2, feature_name); }, "component_1"_a, "component_2"_a, "feature_name"_a, 
            R"doc(
Calculate the ratio between two features (e.g., analyte/IS)

:param component_1: First feature (numerator)
:param component_2: Second feature (denominator, e.g., internal standard)
:param feature_name: Name of the feature to use (e.g., "peak_apex_int")
:returns: The ratio component_1 / component_2
)doc")
        .def("calculateBias", [](OpenMS::AbsoluteQuantitation& self, const double& actual_concentration, const double& calculated_concentration) { return self.calculateBias(actual_concentration, calculated_concentration); }, "actual_concentration"_a, "calculated_concentration"_a, 
            R"doc(
Calculate the bias between actual and calculated concentration

Bias = (calculated - actual) / actual * 100%

:param actual_concentration: Known concentration
:param calculated_concentration: Calculated concentration from calibration
:returns: Bias as a percentage
)doc")
        .def("optimizeCalibrationCurveIterative", [](OpenMS::AbsoluteQuantitation& self, std::vector<OpenMS::AbsoluteQuantitationStandards::featureConcentration> component_concentrations, const std::string& feature_name, const std::string& transformation_model, const OpenMS::Param& transformation_model_params, OpenMS::Param& optimized_params) { bool result = self.optimizeCalibrationCurveIterative(component_concentrations, feature_name, transformation_model, transformation_model_params, optimized_params); return nb::make_tuple(result, component_concentrations); }, "component_concentrations"_a, "feature_name"_a, "transformation_model"_a, "transformation_model_params"_a, "optimized_params"_a,
            R"doc(
Iteratively optimize calibration curve with outlier removal

Uses jackknife or residual-based outlier detection to iteratively
remove points that degrade the calibration fit.

:param component_concentrations: Standards (outliers will be removed)
:param feature_name: Feature to use
:param transformation_model: Model type
:param transformation_model_params: Initial model parameters
:param optimized_params: Output optimized parameters (modified in-place)
:returns: Tuple of (success_bool, updated_component_concentrations)
)doc")
        .def("optimizeSingleCalibrationCurve", [](OpenMS::AbsoluteQuantitation& self, const std::string& component_name, std::vector<OpenMS::AbsoluteQuantitationStandards::featureConcentration> component_concentrations) { self.optimizeSingleCalibrationCurve(component_name, component_concentrations); return component_concentrations; }, "component_name"_a, "component_concentrations"_a,
            R"doc(
Optimize calibration curve for a single component

Note: optimizeCalibrationCurves taking map<std::string, vector<featureConcentration>>
is not wrapped due to complex nested container type. Use optimizeSingleCalibrationCurve instead.

:param component_name: Name of the component
:param component_concentrations: Standards for this component (outliers will be removed)
:returns: Updated component_concentrations after optimization
)doc")
        .def("applyCalibration", [](OpenMS::AbsoluteQuantitation& self, const OpenMS::Feature& component, const OpenMS::Feature& IS_component, const std::string& feature_name, const std::string& transformation_model, const OpenMS::Param& transformation_model_params) { return self.applyCalibration(component, IS_component, feature_name, transformation_model, transformation_model_params); }, "component"_a, "IS_component"_a, "feature_name"_a, "transformation_model"_a, "transformation_model_params"_a, 
            R"doc(
Apply calibration to calculate concentration

:param component: Analyte feature
:param IS_component: Internal standard feature
:param feature_name: Feature to use
:param transformation_model: Model type
:param transformation_model_params: Fitted model parameters
:returns: Calculated concentration
)doc")
        .def("quantifyComponents", [](OpenMS::AbsoluteQuantitation& self, OpenMS::FeatureMap& unknowns) { return self.quantifyComponents(unknowns); }, "unknowns"_a, 
            R"doc(
Quantify all components in a FeatureMap

Applies the calibration curves to calculate concentrations for all
features. Results are stored as metavalues:

- "calculated_concentration": The calculated concentration
- "concentration_units": Units from the quantitation method

:param unknowns: FeatureMap to quantify (modified in place)
)doc")

        .def("setQuantMethods", [](OpenMS::AbsoluteQuantitation& self, const std::vector<OpenMS::AbsoluteQuantitationMethod>& quant_methods) {
            std::vector<OpenMS::AbsoluteQuantitationMethod> methods_copy(quant_methods);
            self.setQuantMethods(methods_copy);
        }, "quant_methods"_a, "Set the quantitation methods")

        .def("getQuantMethods", [](OpenMS::AbsoluteQuantitation& self) {
            return self.getQuantMethods();
        }, "Get the quantitation methods")
        .def("fitCalibration", [](OpenMS::AbsoluteQuantitation& self, const std::vector<OpenMS::AbsoluteQuantitationStandards::featureConcentration>& component_concentrations, const std::string& feature_name, const std::string& transformation_model, const OpenMS::Param& transformation_model_params) { return self.fitCalibration(component_concentrations, feature_name, transformation_model, transformation_model_params); }, "component_concentrations"_a, "feature_name"_a, "transformation_model"_a, "transformation_model_params"_a, "Fit a calibration curve")
        .def("calculateBiasAndR", [](OpenMS::AbsoluteQuantitation& self, const std::vector<OpenMS::AbsoluteQuantitationStandards::featureConcentration>& component_concentrations, const std::string& feature_name, const std::string& transformation_model, const OpenMS::Param& transformation_model_params) {
            std::vector<double> biases;
            double correlation_coefficient;
            self.calculateBiasAndR(component_concentrations, feature_name, transformation_model, transformation_model_params, biases, correlation_coefficient);
            return nb::make_tuple(biases, correlation_coefficient);
        }, "component_concentrations"_a, "feature_name"_a, "transformation_model"_a, "transformation_model_params"_a, "Calculate bias values and R for calibration")
        ;

    // -----------------------------------------------------------------------
    // Biosaur2Algorithm
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::Biosaur2Algorithm, OpenMS::DefaultParamHandler>(m, "Biosaur2Algorithm", 
        R"doc(
C++ implementation of the Biosaur2 feature detection workflow.
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::Biosaur2Algorithm &>())
        .def("__copy__", [](const OpenMS::Biosaur2Algorithm& self) { return OpenMS::Biosaur2Algorithm(self); })
        .def("__deepcopy__", [](const OpenMS::Biosaur2Algorithm& self, nb::dict) { return OpenMS::Biosaur2Algorithm(self); }, "memo"_a)
        .def("setMSData", [](OpenMS::Biosaur2Algorithm& self, const OpenMS::MSExperiment& ms_data) { return self.setMSData(ms_data); }, "ms_data"_a, "Set the MS data used for feature detection (copy version)")
        .def("setMSData", [](OpenMS::Biosaur2Algorithm& self, OpenMS::MSExperiment& ms_data) { return self.setMSData(ms_data); }, "ms_data"_a, "Set the MS data used for feature detection (copy version)")
        .def("getMSData", [](OpenMS::Biosaur2Algorithm& self) -> OpenMS::MSExperiment { return self.getMSData(); }, "Returns a copy of MS data")
        .def("run", [](OpenMS::Biosaur2Algorithm& self, OpenMS::FeatureMap& feature_map) { nb::gil_scoped_release release; return self.run(feature_map); }, "feature_map"_a, "Run the algorithm storing only the resulting features")
        .def("run", [](OpenMS::Biosaur2Algorithm& self, OpenMS::FeatureMap& feature_map, bool /*return_details*/) { std::vector<OpenMS::Biosaur2Algorithm::Hill> hills; std::vector<OpenMS::Biosaur2Algorithm::PeptideFeature> peptide_features; { nb::gil_scoped_release release; self.run(feature_map, hills, peptide_features); } return nb::make_tuple(hills, peptide_features); }, "feature_map"_a, "return_details"_a, "Run the algorithm returning (hills, peptide_features) in addition to modifying feature_map in-place")
        ;

    // -----------------------------------------------------------------------
    // ElutionModelFitter
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::ElutionModelFitter, OpenMS::DefaultParamHandler>(m, "ElutionModelFitter", 
        R"doc(
Helper class for fitting elution models to features
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::ElutionModelFitter &>())
        .def("__copy__", [](const OpenMS::ElutionModelFitter& self) { return OpenMS::ElutionModelFitter(self); })
        .def("__deepcopy__", [](const OpenMS::ElutionModelFitter& self, nb::dict) { return OpenMS::ElutionModelFitter(self); }, "memo"_a)
        .def("fitElutionModels", [](OpenMS::ElutionModelFitter& self, OpenMS::FeatureMap& features) { return self.fitElutionModels(features); }, "features"_a, "Fit models of elution profiles to all features (and validate them)")
        ;

    // -----------------------------------------------------------------------
    // EmgGradientDescent
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::EmgGradientDescent, OpenMS::DefaultParamHandler>(m, "EmgGradientDescent", 
        R"doc(
Fit peaks to an Exponentially Modified Gaussian (EMG) model using
gradient descent
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::EmgGradientDescent &>())
        .def("__copy__", [](const OpenMS::EmgGradientDescent& self) { return OpenMS::EmgGradientDescent(self); })
        .def("__deepcopy__", [](const OpenMS::EmgGradientDescent& self, nb::dict) { return OpenMS::EmgGradientDescent(self); }, "memo"_a)

        .def("getDefaultParameters", [](OpenMS::EmgGradientDescent& self, OpenMS::Param& params) {
            self.getDefaultParameters(params);
        }, "params"_a, "Get default parameters (fills output param)")
        .def("getDefaultParameters", [](OpenMS::EmgGradientDescent& self) {
            OpenMS::Param params;
            self.getDefaultParameters(params);
            return params;
        }, "Get default parameters (returns Param)")
        .def("fitEMGPeakModel", [](const OpenMS::EmgGradientDescent& self, const OpenMS::MSChromatogram& input_peak, OpenMS::MSChromatogram& output_peak, double left_pos, double right_pos) { self.fitEMGPeakModel(input_peak, output_peak, left_pos, right_pos); }, "input_peak"_a, "output_peak"_a, "left_pos"_a = 0.0, "right_pos"_a = 0.0, "Fit EMG peak model to chromatographic peak")
        ;

    // -----------------------------------------------------------------------
    // FIAMSDataProcessor
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::FIAMSDataProcessor, OpenMS::DefaultParamHandler>(m, "FIAMSDataProcessor", 
        R"doc(
Processes FIA-MS data for metabolite identification
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::FIAMSDataProcessor &>())
        .def("__copy__", [](const OpenMS::FIAMSDataProcessor& self) { return OpenMS::FIAMSDataProcessor(self); })
        .def("__deepcopy__", [](const OpenMS::FIAMSDataProcessor& self, nb::dict) { return OpenMS::FIAMSDataProcessor(self); }, "memo"_a)
        .def("run", [](OpenMS::FIAMSDataProcessor& self, const OpenMS::MSExperiment& experiment, float n_seconds, OpenMS::MzTab& output, bool load_cached_spectrum) { return self.run(experiment, n_seconds, output, load_cached_spectrum); }, "experiment"_a, "n_seconds"_a, "output"_a, "load_cached_spectrum"_a = true, 
            R"doc(
Run the full analysis for the experiment for the given time interval

The workflow steps are:

- the time axis of the experiment is cut to the interval from 0 to n_seconds
- the spectra are summed into one along the time axis with the bin size determined by mz and instrument resolution
- data is smoothed by applying the Savitzky-Golay filter
- peaks are picked
- the accurate mass search for all the picked peaks is performed

The intermediate summed spectra and picked peaks can be saved to the filesystem.
Also, the results of the accurate mass search and the signal-to-noise information
of the resulting spectrum is saved.

:param experiment: Input MSExperiment
:param n_seconds: Input number of seconds
:param load_cached_spectrum: Load the cached picked spectrum if exists
:param output: Output of the accurate mass search results
:return: A boolean indicating if the picked spectrum was loaded from the cached file
)doc")
        .def("extractPeaks", [](OpenMS::FIAMSDataProcessor& self, const OpenMS::MSSpectrum& input) { return self.extractPeaks(input); }, "input"_a, 
            R"doc(
Pick peaks from the summed spectrum

:param input: Input summed spectrum
:return: A spectrum with picked peaks
)doc")
        .def("convertToFeatureMap", [](OpenMS::FIAMSDataProcessor& self, const OpenMS::MSSpectrum& input) { return self.convertToFeatureMap(input); }, "input"_a, 
            R"doc(
Convert a spectrum to a feature map with the corresponding polarity

Applies `SavitzkyGolayFilter` and `PeakPickerHiRes`

:param input: Input a picked spectrum
:return: A feature map with the peaks converted to features and polarity from the parameters
)doc")
        .def("trackNoise", [](OpenMS::FIAMSDataProcessor& self, const OpenMS::MSSpectrum& input) { return self.trackNoise(input); }, "input"_a, 
            R"doc(
Estimate noise for each peak

Uses `SignalToNoiseEstimatorMedianRapid`

:param input: Input a picked spectrum
:return: A spectrum object storing logSN information
)doc")
        ;

    // -----------------------------------------------------------------------
    // FalseDiscoveryRate
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::FalseDiscoveryRate, OpenMS::DefaultParamHandler>(m, "FalseDiscoveryRate", 
        R"doc(
Calculates false discovery rates (FDR) from identifications
)doc")
        .def(nb::init<>())
        .def("apply", [](const OpenMS::FalseDiscoveryRate& self, OpenMS::PeptideIdentificationList& fwd_ids, OpenMS::PeptideIdentificationList& rev_ids) { return self.apply(fwd_ids, rev_ids); }, "fwd_ids"_a, "rev_ids"_a)
        .def("apply", [](const OpenMS::FalseDiscoveryRate& self, OpenMS::PeptideIdentificationList& id, bool annotate_peptide_fdr) { return self.apply(id, annotate_peptide_fdr); }, "id"_a, "annotate_peptide_fdr"_a = false)
        .def("apply", [](const OpenMS::FalseDiscoveryRate& self, std::vector<OpenMS::ProteinIdentification> fwd_ids, std::vector<OpenMS::ProteinIdentification> rev_ids) {
            self.apply(fwd_ids, rev_ids);
            return nb::make_tuple(fwd_ids, rev_ids);
        }, "fwd_ids"_a, "rev_ids"_a)
        .def("apply", [](const OpenMS::FalseDiscoveryRate& self, std::vector<OpenMS::ProteinIdentification> ids) {
            self.apply(ids);
            return ids;
        }, "ids"_a)
        .def("applyEvaluateProteinIDs", [](const OpenMS::FalseDiscoveryRate& self, const std::vector<OpenMS::ProteinIdentification>& ids, double pepCutoff, unsigned int fpCutoff, double diffWeight) { return self.applyEvaluateProteinIDs(ids, pepCutoff, fpCutoff, diffWeight); }, "ids"_a, "pepCutoff"_a = 1.0, "fpCutoff"_a = 50, "diffWeight"_a = 0.2)
        .def("applyEvaluateProteinIDs", [](const OpenMS::FalseDiscoveryRate& self, const OpenMS::ProteinIdentification& ids, double pepCutoff, unsigned int fpCutoff, double diffWeight) { return self.applyEvaluateProteinIDs(ids, pepCutoff, fpCutoff, diffWeight); }, "ids"_a, "pepCutoff"_a = 1.0, "fpCutoff"_a = 50, "diffWeight"_a = 0.2)
        .def("applyPickedProteinFDR", [](OpenMS::FalseDiscoveryRate& self, OpenMS::ProteinIdentification& id, std::string decoy_string, bool prefix, bool groups_too) { return self.applyPickedProteinFDR(id, decoy_string, prefix, groups_too); }, "id"_a, "decoy_string"_a = "", "prefix"_a = true, "groups_too"_a = true)
        .def("applyToObservationMatches", &OpenMS::FalseDiscoveryRate::applyToObservationMatches, "data"_a, "score"_a,
            "FDR on the candidates of an IdentificationData: every run with scores gains a q-value column (FDR with 'no_qvalues'); "
            "the input score is kept. Returns the definition of the added score.")
        .def("applyBasic", [](OpenMS::FalseDiscoveryRate& self, OpenMS::PeptideIdentificationList& ids, bool higher_score_better, int charge, std::string identifier, bool only_best_per_pep) { self.applyBasic(ids, higher_score_better, charge, identifier, only_best_per_pep); }, "ids"_a, "higher_score_better"_a, "charge"_a = 0, "identifier"_a = "", "only_best_per_pep"_a = false, "Applies basic FDR calculation")
        .def("applyBasic", [](OpenMS::FalseDiscoveryRate& self, const std::vector<OpenMS::ProteinIdentification>& run_info, OpenMS::PeptideIdentificationList& ids) { self.applyBasic(run_info, ids); }, "run_info"_a, "ids"_a, "Applies basic FDR calculation using run info")
        .def("applyBasic", [](OpenMS::FalseDiscoveryRate& self, OpenMS::ConsensusMap& cmap, bool use_unassigned_peptides) { self.applyBasic(cmap, use_unassigned_peptides); }, "cmap"_a, "use_unassigned_peptides"_a = true, "Applies basic FDR calculation on ConsensusMap")
        .def("applyBasic", [](OpenMS::FalseDiscoveryRate& self, OpenMS::ProteinIdentification& id, bool groups_too) { self.applyBasic(id, groups_too); }, "id"_a, "groups_too"_a = true, "Applies basic FDR calculation on protein level")
        .def("applyBasicPeptideLevel", [](OpenMS::FalseDiscoveryRate& self, OpenMS::PeptideIdentificationList& ids) { self.applyBasicPeptideLevel(ids); }, "ids"_a, "Applies basic peptide-level FDR calculation")
        .def("applyBasicPeptideLevel", [](OpenMS::FalseDiscoveryRate& self, OpenMS::ConsensusMap& cmap, bool use_unassigned_peptides) { self.applyBasicPeptideLevel(cmap, use_unassigned_peptides); }, "cmap"_a, "use_unassigned_peptides"_a = true, "Applies basic peptide-level FDR calculation on ConsensusMap")
        .def("applyEstimated", [](const OpenMS::FalseDiscoveryRate& self, std::vector<OpenMS::ProteinIdentification> ids) { self.applyEstimated(ids); return ids; }, "ids"_a, "Protein q-values from the posteriors (mean PEP of the accepted targets) on the first run, with groups; returns the runs")
        .def("applyEstimated", [](const OpenMS::FalseDiscoveryRate& self, OpenMS::ProteinIdentification& id, bool groups_too) { self.applyEstimated(id, groups_too); }, "id"_a, "groups_too"_a = true, "Protein (and group) q-values from the posteriors (mean PEP of the accepted targets), in place; no decoys needed")
        .def("rocN", [](const OpenMS::FalseDiscoveryRate& self, const OpenMS::PeptideIdentificationList& ids, size_t fp_cutoff) { return self.rocN(ids, fp_cutoff); }, "ids"_a, "fp_cutoff"_a, "Calculates the ROC-N value (AUC) for peptide IDs")
        .def("rocN", [](const OpenMS::FalseDiscoveryRate& self, const OpenMS::PeptideIdentificationList& ids, size_t fp_cutoff, const std::string& identifier) { return self.rocN(ids, fp_cutoff, identifier); }, "ids"_a, "fp_cutoff"_a, "identifier"_a, "Calculates the ROC-N value for a specific identifier")
        ;

    // -----------------------------------------------------------------------
    // FeatureDistance
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::FeatureDistance, OpenMS::DefaultParamHandler>(m, "FeatureDistance", 
        R"doc(
A functor class for the calculation of distances between features or
consensus features
)doc")
        .def(nb::init<double, bool>())
        .def(nb::init<const OpenMS::FeatureDistance &>())
        // Own copy methods: the inherited DefaultParamHandler ones return a DefaultParamHandler
        .def("__copy__", [](const OpenMS::FeatureDistance& self) { return OpenMS::FeatureDistance(self); })
        .def("__deepcopy__", [](const OpenMS::FeatureDistance& self, nb::dict) { return OpenMS::FeatureDistance(self); }, "memo"_a)
        ;

    // -----------------------------------------------------------------------
    // FeatureFinderAlgorithmMetaboIdent
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::FeatureFinderAlgorithmMetaboIdent, OpenMS::DefaultParamHandler>(m, "FeatureFinderAlgorithmMetaboIdent", 
        R"doc(
Perform targeted feature extraction of compounds provided as table and stores them in features

The algorithms detects quantitative features in MS1 data for a list of targets, typically small molecule/metabolite identifications
Internally, it uses algorithms for targeted data analysis from the OpenSWATH pipeline
In the simplest case, only CompoundName, SumFormula, Charge and RetentionTime need to be given, all other values may be zero
Every combination of compound (mass), RT and charge defines one target for feature detection
Output:
The main output is a feature map of detected features, with annotations in meta data entries
Additional outputs are the extracted chromatograms/peak groups, the assay in TraML compatible format, and transformations
that contain the error between provided and observed peaks

Usage:

.. code-block:: python

    exp = MSExperiment()
    MzMLFile().load(path_to_file, exp)
    ff = FeatureFinderAlgorithmMetaboIdent()
    ff.setFromMS1Data(exp)

    fm = FeatureMap() # detected features will be stored here

    library = []
    # fill library with compounds: FeatureFinderMetaboIdentCompound(name, formula, mass, [charges], [RTs_in_sec], [RT_ranges], [isotope_distributions], [ion_mobilities], adduct)
    # e.g. FeatureFinderMetaboIdentCompound('glucose','C6H12O6', 0.0, [-1], [123.4], [0.0], [0.0])

    params = ff.getParameters() # optional!
    params[param_name] = new_value # e.g. params[b'extract:n_isotopes'] = 3
    ff.setParameters(params)

    ff.run(library, fm, path_to_file)

    # Alternatively (requires pandas), build the library from a DataFrame whose
    # columns mirror the FeatureFinderMetaboIdent TSV, including the optional
    # IonMobility and Adduct columns:
    #   ff.run_from_df(df, fm, path_to_file)
    # or build the compound list explicitly and inspect/round-trip it:
    #   compounds = FeatureFinderAlgorithmMetaboIdent.compounds_from_df(df)
    #   df2 = FeatureFinderAlgorithmMetaboIdent.compounds_to_df(compounds)
)doc")
        .def(nb::init<>())
        .def("getMSData", [](OpenMS::FeatureFinderAlgorithmMetaboIdent& self) -> OpenMS::MSExperiment { return self.getMSData(); }, "Returns spectra")
        .def("setFromMS1Data", [](OpenMS::FeatureFinderAlgorithmMetaboIdent& self, const OpenMS::MSExperiment& m) { return self.setFromMS1Data(m); }, "m"_a, "Sets the spectra, keeping only the MS1 spectra")
        .def("setFromMS1Data", [](OpenMS::FeatureFinderAlgorithmMetaboIdent& self, OpenMS::MSExperiment& m) { return self.setFromMS1Data(m); }, "m"_a, "Sets the spectra, keeping only the MS1 spectra")
        .def("getChromatograms", [](OpenMS::FeatureFinderAlgorithmMetaboIdent& self) -> OpenMS::MSExperiment { return self.getChromatograms(); }, "Retrieves chromatograms (empty if run was not executed)")
        .def("getLibrary", [](const OpenMS::FeatureFinderAlgorithmMetaboIdent& self) -> OpenMS::TargetedExperiment { return self.getLibrary(); }, "Retrieves the assay library (e.g., to store as TraML, empty if run was not executed)")
        .def("getTransformations", [](const OpenMS::FeatureFinderAlgorithmMetaboIdent& self) -> OpenMS::TransformationDescription { return self.getTransformations(); }, "Retrieves deviations between provided coordinates and extacted ones (e.g., to store as TrafoXML or for plotting)")
        .def("getNShared", [](const OpenMS::FeatureFinderAlgorithmMetaboIdent& self) { return self.getNShared(); }, "Retrieves number of features with shared identifications")
        .def("run", [](OpenMS::FeatureFinderAlgorithmMetaboIdent& self,
                       const std::vector<OpenMS::FeatureFinderAlgorithmMetaboIdent::FeatureFinderMetaboIdentCompound>& metaboIdentTable,
                       OpenMS::FeatureMap& features,
                       const std::string& spectra_file) {
            self.run(metaboIdentTable, features, spectra_file);
        }, "metaboIdentTable"_a, "features"_a, "spectra_file"_a = "",
            R"doc(Perform targeted feature extraction of compounds and store them in features.

If spectra_file is provided it will be used as a fall-back to setPrimaryMSRunPath
in the feature map in case a proper primaryMSRunPath is not annotated in the MSExperiment.
If there are no MS1 scans in the MSData, features will be returned unchanged.

:param metaboIdentTable: List of FeatureFinderMetaboIdentCompound objects defining targets
:param features: FeatureMap to store detected features (modified in-place)
:param spectra_file: Optional path to spectra file for annotation
)doc")
        ;

    // -----------------------------------------------------------------------
    // FeatureFinderIdentificationAlgorithm
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::FeatureFinderIdentificationAlgorithm, OpenMS::DefaultParamHandler>(m, "FeatureFinderIdentificationAlgorithm", 
        R"doc(
Algorithm class for FeatureFinderIdentification
Optional seeds from e.g. untargeted FeatureFinders can be added with
seeds.
Results will be written to features, which link their identifications
in the identification data of features (getIdentificationData()).
Caution: identifications keep their best match and get FFid metavalues.

Usage:

.. code-block:: python

  from pyopenms import *
  from urllib.request import urlretrieve
  urlretrieve("https://raw.githubusercontent.com/OpenMS/OpenMS/develop/src/tests/topp/FeatureFinderIdentification_1_input.mzML", "FeatureFinderIdentification_1_input.mzML")
  urlretrieve("https://raw.githubusercontent.com/OpenMS/OpenMS/develop/src/tests/topp/FeatureFinderIdentification_1_input.idXML", "FeatureFinderIdentification_1_input.idXML")

  ffid_algo = FeatureFinderIdentificationAlgorithm()
  # load ms data from mzML
  mzml = MzMLFile()
  mzml_options = mzml.getOptions()
  mzml_options.addMSLevel(1) # only MS1
  mzml.setOptions(mzml_options)

  exp = MSExperiment()
  mzml.load("FeatureFinderIdentification_1_input.mzML", exp)
  ffid_algo.setFromMS1Data(exp)
  # annotate mzML file
  features = FeatureMap()
  features.setPrimaryMSRunPath([b"FeatureFinderIdentification_1_input.idXML"], ffid_algo.getMSData())

  peptides = []
  proteins = []
  IdXMLFile().load("FeatureFinderIdentification_1_input.idXML", proteins, peptides)

  ffid_algo.run(peptides, proteins, features)

  # Terminal output:
  # Summary statistics (counting distinct peptides including PTMs):
  # 22 peptides identified
  # 16 peptides with features
  # 6 peptides without features
)doc")
        .def(nb::init<>())
        .def("run", [](OpenMS::FeatureFinderIdentificationAlgorithm& self, const OpenMS::IdentificationData& identifications, OpenMS::FeatureMap& features, const OpenMS::FeatureMap& seeds, const std::string& spectra_file) { return self.run(identifications, features, seeds, spectra_file); }, "identifications"_a, "features"_a, "seeds"_a = OpenMS::FeatureMap(), "spectra_file"_a = "",
            R"doc(
Run feature detection

:param identifications: Identified peptides (identification data)
:param features: Feature detection results will be added here, with the identifications as identification data
:param seeds: Optional seeds for feature detection from e.g. untargeted FeatureFinders
)doc")
        .def("run", [](OpenMS::FeatureFinderIdentificationAlgorithm& self, const OpenMS::PeptideIdentificationList& peptides, const std::vector<OpenMS::ProteinIdentification>& proteins, OpenMS::FeatureMap& features, const OpenMS::FeatureMap& seeds, const std::string& spectra_file) { return self.run(peptides, proteins, features, seeds, spectra_file); }, "peptides"_a, "proteins"_a, "features"_a, "seeds"_a = OpenMS::FeatureMap(), "spectra_file"_a = "", 
            R"doc(
Run feature detection

:param peptides: Vector of identified peptides
:param proteins: Vector of identified proteins
:param features: Feature detection results will be added here, with the identifications as identification data
:param seeds: Optional seeds for feature detection from e.g. untargeted FeatureFinders
:param spectra_file: Path will be stored in features in case the MSExperiment has no proper primaryMSRunPath
)doc")
        .def("runOnCandidates", [](OpenMS::FeatureFinderIdentificationAlgorithm& self, OpenMS::FeatureMap& features) { return self.runOnCandidates(features); }, "features"_a, "Run feature detection on identified features (e.g. loaded from an IdXML file)")
        .def("getMSData", [](OpenMS::FeatureFinderIdentificationAlgorithm& self) -> OpenMS::MSExperiment { return self.getMSData(); }, "Returns ms data as MSExperiment")
        .def("setFromMS1Data", [](OpenMS::FeatureFinderIdentificationAlgorithm& self, const OpenMS::MSExperiment& ms_data) { return self.setFromMS1Data(ms_data); }, "ms_data"_a, "Sets the MS data, keeping only its MS1 spectra")
        .def("setFromMS1Data", [](OpenMS::FeatureFinderIdentificationAlgorithm& self, OpenMS::MSExperiment& ms_data) { return self.setFromMS1Data(ms_data); }, "ms_data"_a, "Sets the MS data, keeping only its MS1 spectra")
        .def("getChromatograms", [](OpenMS::FeatureFinderIdentificationAlgorithm& self) -> OpenMS::MSExperiment { return self.getChromatograms(); }, "Returns chromatogram data as MSExperiment (empty unless the parameter keep_chromatograms is 'true')")
        .def("getLibrary", [](OpenMS::FeatureFinderIdentificationAlgorithm& self) -> OpenMS::TargetedExperiment { return self.getLibrary(); }, "Returns constructed assay library")
        ;

    // -----------------------------------------------------------------------
    // FeatureGroupingAlgorithm
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::FeatureGroupingAlgorithm, OpenMS::DefaultParamHandler>(m, "FeatureGroupingAlgorithm", 
        R"doc(
Base class for all feature grouping algorithms
)doc")
        .def("transferSubelements", [](const OpenMS::FeatureGroupingAlgorithm& self, const std::vector<OpenMS::ConsensusMap>& maps, OpenMS::ConsensusMap& out) { return self.transferSubelements(maps, out); }, "maps"_a, "out"_a, "Transfers subelements (grouped features) from input consensus maps to the result consensus map")
        ;

    // -----------------------------------------------------------------------
    // FeatureGroupingAlgorithmLabeled
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::FeatureGroupingAlgorithmLabeled, OpenMS::FeatureGroupingAlgorithm>(m, "FeatureGroupingAlgorithmLabeled", 
        R"doc(
A map feature grouping algorithm for labeling techniques with two
labels
)doc")
        .def(nb::init<>())
        .def("group", [](OpenMS::FeatureGroupingAlgorithmLabeled& self, const std::vector<OpenMS::FeatureMap>& maps, OpenMS::ConsensusMap& out) { return self.group(maps, out); }, "maps"_a, "out"_a)
        .def("transferSubelements", [](const OpenMS::FeatureGroupingAlgorithmLabeled& self, const std::vector<OpenMS::ConsensusMap>& maps, OpenMS::ConsensusMap& out) { return self.transferSubelements(maps, out); }, "maps"_a, "out"_a, "Transfers subelements (grouped features) from input consensus maps to the result consensus map")
        ;

    // -----------------------------------------------------------------------
    // FeatureGroupingAlgorithmQT
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::FeatureGroupingAlgorithmQT, OpenMS::FeatureGroupingAlgorithm>(m, "FeatureGroupingAlgorithmQT", 
        R"doc(
A feature grouping algorithm for unlabeled data
)doc")
        .def(nb::init<>())
        .def("group", [](OpenMS::FeatureGroupingAlgorithmQT& self, const std::vector<OpenMS::FeatureMap>& maps, OpenMS::ConsensusMap& out) { return self.group(maps, out); }, "maps"_a, "out"_a)
        .def("group", [](OpenMS::FeatureGroupingAlgorithmQT& self, const std::vector<OpenMS::ConsensusMap>& maps, OpenMS::ConsensusMap& out) { return self.group(maps, out); }, "maps"_a, "out"_a)
        .def("transferSubelements", [](const OpenMS::FeatureGroupingAlgorithmQT& self, const std::vector<OpenMS::ConsensusMap>& maps, OpenMS::ConsensusMap& out) { return self.transferSubelements(maps, out); }, "maps"_a, "out"_a, "Transfers subelements (grouped features) from input consensus maps to the result consensus map")
        ;

    // -----------------------------------------------------------------------
    // PipEchoAlgorithm
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::PipEchoAlgorithm, OpenMS::FeatureGroupingAlgorithm>(m, "PipEchoAlgorithm",
        R"doc(
Match-between-runs feature grouping via the PIP-ECHO algorithm.

Groups features representing the same identified peptide across multiple
retention-time-aligned LC-MS runs of one fraction and transfers identifications
between runs, controlling the transfer false-discovery rate.
)doc")
        .def(nb::init<>())
        .def("group", [](OpenMS::PipEchoAlgorithm& self, const std::vector<OpenMS::FeatureMap>& maps, OpenMS::ConsensusMap& out) { return self.group(maps, out); }, "maps"_a, "out"_a)
        .def("transferSubelements", [](const OpenMS::PipEchoAlgorithm& self, const std::vector<OpenMS::ConsensusMap>& maps, OpenMS::ConsensusMap& out) { return self.transferSubelements(maps, out); }, "maps"_a, "out"_a, "Transfers subelements (grouped features) from input consensus maps to the result consensus map")
        ;

    // -----------------------------------------------------------------------
    // FeatureGroupingAlgorithmUnlabeled
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::FeatureGroupingAlgorithmUnlabeled, OpenMS::FeatureGroupingAlgorithm>(m, "FeatureGroupingAlgorithmUnlabeled", 
        R"doc(
A map feature grouping algorithm for unlabeled data
)doc")
        .def(nb::init<>())
        .def("getResultMap", [](OpenMS::FeatureGroupingAlgorithmUnlabeled& self) -> OpenMS::ConsensusMap { return self.getResultMap(); })
        .def("group", [](OpenMS::FeatureGroupingAlgorithmUnlabeled& self, const std::vector<OpenMS::FeatureMap>& maps, OpenMS::ConsensusMap& out) { return self.group(maps, out); }, "maps"_a, "out"_a)
        .def("addToGroup", [](OpenMS::FeatureGroupingAlgorithmUnlabeled& self, int map_id, const OpenMS::FeatureMap& feature_map) { return self.addToGroup(map_id, feature_map); }, "map_id"_a, "feature_map"_a)
        .def("transferSubelements", [](const OpenMS::FeatureGroupingAlgorithmUnlabeled& self, const std::vector<OpenMS::ConsensusMap>& maps, OpenMS::ConsensusMap& out) { return self.transferSubelements(maps, out); }, "maps"_a, "out"_a, "Transfers subelements (grouped features) from input consensus maps to the result consensus map")
        .def("setReference", [](OpenMS::FeatureGroupingAlgorithmUnlabeled& self, int map_id, const OpenMS::FeatureMap& map) { self.setReference(map_id, map); }, "map_id"_a, "map"_a)
        ;

#ifdef WITH_WNETALIGN
    // -----------------------------------------------------------------------
    // WNetMatcher
    // -----------------------------------------------------------------------
    nb::enum_<OpenMS::WNetMatcher::DistanceMetric>(m, "WNetMatcherDistanceMetric",
        "Distance metric for WNetMatcher point matching")
        .value("L1",   OpenMS::WNetMatcher::DistanceMetric::L1,   "L1 (Manhattan) distance: sum of absolute coordinate differences")
        .value("L2",   OpenMS::WNetMatcher::DistanceMetric::L2,   "L2 (Euclidean) distance: square root of sum of squared differences")
        .value("LINF", OpenMS::WNetMatcher::DistanceMetric::LINF, "L-infinity (Chebyshev) distance: maximum absolute coordinate difference")
        ;

    nb::class_<OpenMS::WNetMatcher::MatchResult>(m, "WNetMatchResult",
        "Result of a pairwise WNetMatcher matching")
        .def(nb::init<>(), "Construct an empty MatchResult with zero cost and no matched pairs")
        .def(nb::init<const OpenMS::WNetMatcher::MatchResult&>(), "Copy constructor")
        .def("__copy__",     [](const OpenMS::WNetMatcher::MatchResult& self) { return OpenMS::WNetMatcher::MatchResult(self); })
        .def("__deepcopy__", [](const OpenMS::WNetMatcher::MatchResult& self, nb::dict) { return OpenMS::WNetMatcher::MatchResult(self); }, "memo"_a)
        .def_rw("matched_pairs", &OpenMS::WNetMatcher::MatchResult::matched_pairs,
            "List of (index_a, index_b) matched point pairs")
        .def_rw("cost", &OpenMS::WNetMatcher::MatchResult::cost,
            "Total transport cost")
        ;

    nb::class_<OpenMS::WNetMatcher>(m, "WNetMatcher",
        R"doc(
Pairwise point-set matching using Wasserstein optimal transport.

Matches two sets of 2D points (with associated intensities) by solving
a minimum-cost network flow problem. Returns 1-to-1 matched index pairs.

This provides a minimal, FeatureMap-independent interface to the WNetAlign
algorithm. For feature-level grouping across multiple maps, use
FeatureGroupingAlgorithmWNet instead.

This class is only available when OpenMS is built with
``WITH_WNETALIGN=ON`` (off by default). Use
``hasattr(pyopenms, "WNetMatcher")`` to feature-detect at runtime.
)doc")
        .def_static("match", &OpenMS::WNetMatcher::match,
            "positions_a"_a, "intensities_a"_a,
            "positions_b"_a, "intensities_b"_a,
            "metric"_a = OpenMS::WNetMatcher::DistanceMetric::LINF,
            "max_distance"_a = 100.0,
            "trash_cost"_a = 100.0,
            "Match two sets of 2D points using minimum-cost optimal transport; returns matched index pairs and total cost")
        .def_static("metricFromString", &OpenMS::WNetMatcher::metricFromString,
            "s"_a,
            "Convert a string ('L1', 'L2', 'LINF') to a WNetMatcherDistanceMetric enum value; unknown strings emit a warning and fall back to LINF")
        ;

    // -----------------------------------------------------------------------
    // FeatureGroupingAlgorithmWNet
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::FeatureGroupingAlgorithmWNet, OpenMS::FeatureGroupingAlgorithm>(m, "FeatureGroupingAlgorithmWNet",
        R"doc(
A feature grouping algorithm using Wasserstein optimal transport.

Finds pairwise optimal 1-to-1 feature matchings via minimum-cost network
flow on (m/z, RT) positions; the subsequent merge across multiple maps is
heuristic and not globally optimal.

This class is only available when OpenMS is built with
``WITH_WNETALIGN=ON`` (off by default). Use
``hasattr(pyopenms, "FeatureGroupingAlgorithmWNet")`` to feature-detect
at runtime.

FeatureGroupingAlgorithm
)doc")
        .def(nb::init<>(), "Construct a FeatureGroupingAlgorithmWNet with default parameters")
        .def("group",
            [](OpenMS::FeatureGroupingAlgorithmWNet& self, const std::vector<OpenMS::FeatureMap>& maps, OpenMS::ConsensusMap& out) { return self.group(maps, out); },
            "maps"_a, "out"_a,
            "Group corresponding features across multiple FeatureMaps into consensus features using Wasserstein optimal transport")
        .def("group",
            [](OpenMS::FeatureGroupingAlgorithmWNet& self, const std::vector<OpenMS::ConsensusMap>& maps, OpenMS::ConsensusMap& out) { return self.group(maps, out); },
            "maps"_a, "out"_a,
            "Group corresponding features across multiple ConsensusMaps into consensus features using Wasserstein optimal transport")
        .def("transferSubelements",
            [](const OpenMS::FeatureGroupingAlgorithmWNet& self, const std::vector<OpenMS::ConsensusMap>& maps, OpenMS::ConsensusMap& out) { return self.transferSubelements(maps, out); },
            "maps"_a, "out"_a,
            "Transfers subelements (grouped features) from input consensus maps to the result consensus map")
        ;
#endif // WITH_WNETALIGN

    // -----------------------------------------------------------------------
    // File
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::File>(m, "File", "Basic file handling operations")
        .def_static("getExecutablePath", []() { return OpenMS::File::getExecutablePath(); })
        .def_static("empty", [](const std::string& file) { return OpenMS::File::empty(file); }, "file"_a)
        .def_static("rename", [](const std::string& from, const std::string& to, bool overwrite_existing, bool verbose) { return OpenMS::File::rename(from, to, overwrite_existing, verbose); }, "from"_a, "to"_a, "overwrite_existing"_a, "verbose"_a)
        .def_static("remove", [](const std::string& file) { return OpenMS::File::remove(file); }, "file"_a)
        .def_static("removeDirRecursively", [](const std::string& dir_name) { return OpenMS::File::removeDirRecursively(dir_name); }, "dir_name"_a)
        .def_static("find", [](const std::string& filename, std::vector<std::string> directories) { return OpenMS::File::find(filename, directories); }, "filename"_a, "directories"_a)
        .def_static("fileList", [](const std::string& dir, const std::string& file_pattern, bool full_path) { std::vector<std::string> output; OpenMS::File::fileList(dir, file_pattern, output, full_path); return output; }, "dir"_a, "file_pattern"_a, "full_path"_a = false, "Returns list of files matching @p file_pattern in @p dir (returns filenames without paths unless @p full_path is true)")
        .def_static("findDoc", [](const std::string& filename) { return OpenMS::File::findDoc(filename); }, "filename"_a)
        .def_static("getOpenMSDataPath", []() { return OpenMS::File::getOpenMSDataPath(); })
        .def_static("getOpenMSHomePath", []() { return OpenMS::SystemSettings::getOpenMSHomePath(); })
        .def_static("getSystemParameters", []() { return OpenMS::SystemSettings::getSystemParameters(); })
        .def_static("findDatabase", [](const std::string& db_name) { return OpenMS::SystemSettings::findDatabase(db_name); }, "db_name"_a)
        .def_static("findExecutable", [](std::string& exe_filename) { return OpenMS::File::findExecutable(exe_filename); }, "exe_filename"_a)
        .def_static("getTemporaryFile", [](const std::string& alternative_file) { return OpenMS::TempFiles::getTemporaryFile(alternative_file); }, "alternative_file"_a = "")

        .def_static("exists", [](const std::string& file) {
            return OpenMS::File::exists(file);
        }, "file"_a, "Check if a file exists")

        .def_static("readable", [](const std::string& file) {
            return OpenMS::File::readable(file);
        }, "file"_a, "Check if a file is readable")

        .def_static("writable", [](const std::string& file) {
            return OpenMS::File::writable(file);
        }, "file"_a, "Check if a file is writable")

        .def_static("isDirectory", [](const std::string& path) {
            return OpenMS::File::isDirectory(path);
        }, "path"_a, "Check if a path is a directory")

        .def_static("basename", [](const std::string& file) {
            return OpenMS::File::basename(file);
        }, "file"_a, "Get the basename of a file path")

        .def_static("path", [](const std::string& file) {
            return OpenMS::File::path(file);
        }, "file"_a, "Get the directory path of a file")

        .def_static("absolutePath", [](const std::string& file) {
            return OpenMS::File::absolutePath(file);
        }, "file"_a, "Get the absolute path")

        .def_static("getTempDirectory", []() {
            return OpenMS::SystemSettings::getTempDirectory();
        }, "Get the temp directory")

        .def_static("getUserDirectory", []() {
            return OpenMS::SystemSettings::getUserDirectory();
        }, "Get the user home directory")

        .def_static("getUniqueName", [](bool include_hostname) {
            return OpenMS::File::getUniqueName(include_hostname);
        }, "include_hostname"_a = true, "Get a unique name")
        .def_static("getUniqueName", []() {
            return OpenMS::File::getUniqueName();
        }, "Get a unique name")
        ;

    // -----------------------------------------------------------------------
    // SystemSettings
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::SystemSettings>(m, "SystemSettings", "Per-user OpenMS configuration: the OpenMS.ini parameters and the home, temp and database directories derived from them")
        .def_static("getOpenMSHomePath", []() { return OpenMS::SystemSettings::getOpenMSHomePath(); }, "Get the OpenMS home path (OPENMS_HOME_PATH overrides the default)")
        .def_static("getOpenMSConfigDir", []() { return OpenMS::SystemSettings::getOpenMSConfigDir(); }, "Get the per-user configuration directory that holds OpenMS.ini")
        .def_static("getTempDirectory", []() { return OpenMS::SystemSettings::getTempDirectory(); }, "Get the temp directory (OPENMS_TMPDIR, then OpenMS.ini temp_dir, then the system temp directory)")
        .def_static("getUserDirectory", []() { return OpenMS::SystemSettings::getUserDirectory(); }, "Get the user data directory (OPENMS_HOME_PATH, then OpenMS.ini home_dir, then the user home)")
        .def_static("getSystemParameters", []() { return OpenMS::SystemSettings::getSystemParameters(); }, "Get the OpenMS.ini system parameters, completed with defaults where entries are missing")
        .def_static("findDatabase", [](const std::string& db_name) { return OpenMS::SystemSettings::findDatabase(db_name); }, "db_name"_a, "Resolve a database filename against the OpenMS.ini id_db_dir entries")
        ;

    // -----------------------------------------------------------------------
    // TempDir / TempFiles
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::TempDir>(m, "TempDir", "A uniquely named temporary directory, removed when the object is destroyed unless keep_dir is set")
        .def(nb::init<bool>(), "keep_dir"_a = false, "Create a temporary directory below SystemSettings.getTempDirectory()")
        .def(nb::init<const std::string&, bool>(), "base_dir"_a, "keep_dir"_a = false, "Create a temporary directory below base_dir")
        .def("getPath", [](const OpenMS::TempDir& self) { return self.getPath(); }, "Path of the temporary directory, with a trailing slash")
        ;

    nb::class_<OpenMS::TempFiles>(m, "TempFiles", "Temporary files that are removed when the process exits")
        .def_static("getTemporaryFile", [](const std::string& alternative_file) { return OpenMS::TempFiles::getTemporaryFile(alternative_file); }, "alternative_file"_a = "", "Return a fresh temporary filename that is deleted at exit, or alternative_file unchanged if it is not empty")
        ;

    // -----------------------------------------------------------------------
    // Fitter1D
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::Fitter1D, OpenMS::DefaultParamHandler>(m, "Fitter1D", 
        R"doc(
Abstract base class for all 1D-dimensional model fitter
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::Fitter1D &>())
        .def("__copy__", [](const OpenMS::Fitter1D& self) { return OpenMS::Fitter1D(self); })
        .def("__deepcopy__", [](const OpenMS::Fitter1D& self, nb::dict) { return OpenMS::Fitter1D(self); }, "memo"_a)
        ;

    // -----------------------------------------------------------------------
    // IDDecoyProbability
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::IDDecoyProbability, OpenMS::DefaultParamHandler>(m, "IDDecoyProbability", 
        R"doc(
IDDecoyProbability calculates probabilities using decoy approach
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::IDDecoyProbability &>())
        .def("__copy__", [](const OpenMS::IDDecoyProbability& self) { return OpenMS::IDDecoyProbability(self); })
        .def("__deepcopy__", [](const OpenMS::IDDecoyProbability& self, nb::dict) { return OpenMS::IDDecoyProbability(self); }, "memo"_a)
        .def("apply", [](OpenMS::IDDecoyProbability& self, OpenMS::PeptideIdentificationList& prob_ids, const OpenMS::PeptideIdentificationList& fwd_ids, const OpenMS::PeptideIdentificationList& rev_ids) { return self.apply(prob_ids, fwd_ids, rev_ids); }, "prob_ids"_a, "fwd_ids"_a, "rev_ids"_a, 
            R"doc(
Converts the forward and reverse identification into probabilities

:param prob_ids: Output of the algorithm which includes identifications with probability based scores
:param fwd_ids: Input parameter which represents the identifications of the forward search
:param rev_ids: Input parameter which represents the identifications of the reversed search
)doc")
        .def("apply", [](OpenMS::IDDecoyProbability& self, OpenMS::PeptideIdentificationList& ids) { return self.apply(ids); }, "ids"_a)
        ;

    // -----------------------------------------------------------------------
    // IDMapper
    // -----------------------------------------------------------------------
    auto idmapper_class = nb::class_<OpenMS::IDMapper, OpenMS::DefaultParamHandler>(m, "IDMapper", 
        R"doc(
Annotates an MSExperiment, FeatureMap or ConsensusMap with peptide
identifications
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::IDMapper &>())
        .def("__copy__", [](const OpenMS::IDMapper& self) { return OpenMS::IDMapper(self); })
        .def("__deepcopy__", [](const OpenMS::IDMapper& self, nb::dict) { return OpenMS::IDMapper(self); }, "memo"_a)
        .def("annotate", [](OpenMS::IDMapper& self, OpenMS::AnnotatedMSRun& map, const OpenMS::PeptideIdentificationList& peptide_ids, const std::vector<OpenMS::ProteinIdentification>& protein_ids, bool clear_ids, bool map_ms1) { return self.annotate(map, peptide_ids, protein_ids, clear_ids, map_ms1); }, "map"_a, "peptide_ids"_a, "protein_ids"_a, "clear_ids"_a = false, "map_ms1"_a = false, 
            R"doc(
Mapping method using PeptideIdentificationList

The identifications stored in a PeptideIdentificationList instance can be added to the
corresponding spectrum

:param map: AnnotatedMSRun to receive the identifications
:param peptide_ids: PeptideIdentificationList for the MSExperiment
:param protein_ids: ProteinIdentification for the MSExperiment
:param clear_ids: Reset peptide and protein identifications of each scan before annotating
:param map_ms1: Attach Ids to MS1 spectra using RT mapping only (without precursor, without m/z)
)doc")
        .def("annotate", [](OpenMS::IDMapper& self, OpenMS::AnnotatedMSRun& map, const OpenMS::IdentificationData& ids, bool clear_ids, bool map_ms1) { self.annotate(map, ids, clear_ids, map_ms1); }, "map"_a, "ids"_a, "clear_ids"_a = false, "map_ms1"_a = false,
            R"doc(
Mapping method for peak maps with identification data

The runs of 'ids' are added to the identification data of 'map' with the identifications that map to a spectrum, which links them
(by the spectrum that an identification refers to, else by RT and precursor m/z).

:param map: AnnotatedMSRun to receive the identifications
:param ids: Identifications to map
:param clear_ids: Remove the identifications of 'map' before annotating
:param map_ms1: Attach Ids to MS1 spectra using RT mapping only (without precursor, without m/z)
:raises:
  Exception: MissingInformation is thrown if an identification of 'ids' has no RT or m/z
)doc")
        .def("annotate", [](OpenMS::IDMapper& self, OpenMS::AnnotatedMSRun& map, const OpenMS::FeatureMap& fmap, bool clear_ids, bool map_ms1) { return self.annotate(map, fmap, clear_ids, map_ms1); }, "map"_a, "fmap"_a, "clear_ids"_a = false, "map_ms1"_a = false, 
            R"doc(
Mapping method for peak maps

Add peptide identifications stored in a feature map to their
corresponding spectrum
This function converts the feature map to a vector of peptide identifications (all peptide IDs from each feature are taken)
and calls the respective annotate() function
RT and m/z are taken from the peptides, or (if missing) from the feature itself

:param map: AnnotatedMSRun to receive the identifications
:param fmap: FeatureMap with PeptideIdentifications for the MSExperiment
:param clear_ids: Reset peptide and protein identifications of each scan before annotating
:param map_ms1: Attach Ids to MS1 spectra using RT mapping only (without precursor, without m/z)
)doc")
        .def("annotate", [](OpenMS::IDMapper& self, OpenMS::FeatureMap& map, const OpenMS::PeptideIdentificationList& ids, const std::vector<OpenMS::ProteinIdentification>& protein_ids, bool use_centroid_rt, bool use_centroid_mz, const OpenMS::MSExperiment& spectra) { return self.annotate(map, ids, protein_ids, use_centroid_rt, use_centroid_mz, spectra); }, "map"_a, "ids"_a, "protein_ids"_a, "use_centroid_rt"_a = false, "use_centroid_mz"_a = false, "spectra"_a = OpenMS::MSExperiment(), 
            R"doc(
Mapping method for peak maps

If all features have at least one convex hull, peptide positions are matched against the bounding boxes of the convex hulls by default. If not, the positions of the feature centroids are used. The respective coordinates of the centroids are also used for matching (in place of the corresponding ranges from the bounding boxes) if 'use_centroid_rt' or 'use_centroid_mz' are true

In any case, tolerance in RT and m/z dimension is applied according to the global parameters 'rt_tolerance' and 'mz_tolerance'. Tolerance is understood as "plus or minus x", so the matching range is actually increased by twice the tolerance value

If several features (incl. tolerance) overlap the position of a peptide identification, the identification is annotated to all of them

:param map: MSExperiment to receive the identifications
:param ids: PeptideIdentification for the MSExperiment
:param protein_ids: ProteinIdentification for the MSExperiment
:param use_centroid_rt: Whether to use the RT value of feature centroids even if convex hulls are present
:param use_centroid_mz: Whether to use the m/z value of feature centroids even if convex hulls are present
:param spectra: Whether precursors not contained in the identifications are annotated with an empty PeptideIdentification object containing the scan index
:raises:
  Exception: MissingInformation is thrown if entries of 'ids' do not contain 'MZ' and 'RT' information
)doc")
        .def("annotate", [](OpenMS::IDMapper& self, OpenMS::ConsensusMap& map, const OpenMS::PeptideIdentificationList& ids, const std::vector<OpenMS::ProteinIdentification>& protein_ids, bool measure_from_subelements, bool annotate_ids_with_subelements, const OpenMS::MSExperiment& spectra) { return self.annotate(map, ids, protein_ids, measure_from_subelements, annotate_ids_with_subelements, spectra); }, "map"_a, "ids"_a, "protein_ids"_a, "measure_from_subelements"_a = false, "annotate_ids_with_subelements"_a = false, "spectra"_a = OpenMS::MSExperiment(), 
            R"doc(
Mapping method for peak maps

If all features have at least one convex hull, peptide positions are matched against the bounding boxes of the convex hulls by default. If not, the positions of the feature centroids are used. The respective coordinates of the centroids are also used for matching (in place of the corresponding ranges from the bounding boxes) if 'use_centroid_rt' or 'use_centroid_mz' are true

In any case, tolerance in RT and m/z dimension is applied according to the global parameters 'rt_tolerance' and 'mz_tolerance'. Tolerance is understood as "plus or minus x", so the matching range is actually increased by twice the tolerance value

If several features (incl. tolerance) overlap the position of a peptide identification, the identification is annotated to all of them

:param map: MSExperiment to receive the identifications
:param ids: PeptideIdentification for the MSExperiment
:param protein_ids: ProteinIdentification for the MSExperiment
:param measure_from_subelements: Boolean operator set to true if distance estimate from FeatureHandles instead of Centroid
:param annotate_ids_with_subelements: Boolean operator set to true if store map index of FeatureHandle in peptide identification
:param spectra: Whether precursors not contained in the identifications are annotated with an empty PeptideIdentification object containing the scan index
:raises:
  Exception: MissingInformation is thrown if entries of 'ids' do not contain 'MZ' and 'RT' information
)doc")
        .def("annotate", [](OpenMS::IDMapper& self, OpenMS::FeatureMap& map, const OpenMS::IdentificationData& ids, bool use_centroid_rt, bool use_centroid_mz, const OpenMS::MSExperiment& spectra) { self.annotate(map, ids, use_centroid_rt, use_centroid_mz, spectra); }, "map"_a, "ids"_a, "use_centroid_rt"_a = false, "use_centroid_mz"_a = false, "spectra"_a = OpenMS::MSExperiment(),
            R"doc(
Mapping method for feature maps with identification data

The runs of 'ids' are added to the identification data of 'map', and every feature that an identification maps to links it with its matches.
An identification that maps to several features is linked by all of them; one that maps to none stays unassigned (unlinked).
With 'spectra', precursors without identification that map to a feature become identifications without matches, which the feature links.

:param map: FeatureMap (with its identifications as identification data) to receive the identifications
:param ids: Identifications to map
:param use_centroid_rt: Whether to use the RT value of feature centroids even if convex hulls are present
:param use_centroid_mz: Whether to use the m/z value of feature centroids even if convex hulls are present
:param spectra: [Optional] The underlying mass spectra, for precursors without identification
:raises:
  Exception: MissingInformation is thrown if an identification of 'ids' has no RT or m/z
)doc")
        .def("annotate", [](OpenMS::IDMapper& self, OpenMS::ConsensusMap& map, const OpenMS::IdentificationData& ids, bool measure_from_subelements, bool annotate_ids_with_subelements, const OpenMS::MSExperiment& spectra) { self.annotate(map, ids, measure_from_subelements, annotate_ids_with_subelements, spectra); }, "map"_a, "ids"_a, "measure_from_subelements"_a = false, "annotate_ids_with_subelements"_a = false, "spectra"_a = OpenMS::MSExperiment(),
            R"doc(
Mapping method for consensus maps with identification data

As for feature maps; with 'annotate_ids_with_subelements', every assignment is an identification of its own with the map index of the matching subelement as meta value "map_index".

:param map: ConsensusMap (with its identifications as identification data) to receive the identifications
:param ids: Identifications to map
:param measure_from_subelements: Do distance estimate from FeatureHandles instead of Centroid
:param annotate_ids_with_subelements: Store map index of FeatureHandle in the identification
:param spectra: [Optional] The underlying mass spectra, for precursors without identification
:raises:
  Exception: MissingInformation is thrown if an identification of 'ids' has no RT or m/z
)doc")
        .def_static("mapPrecursorsToIdentifications", [](const OpenMS::MSExperiment& spectra, const OpenMS::IdentificationData& ids, double mz_tol, double rt_tol) { return OpenMS::IDMapper::mapPrecursorsToIdentifications(spectra, ids, mz_tol, rt_tol); }, "spectra"_a, "ids"_a, "mz_tol"_a = 0.001, "rt_tol"_a = 0.001,
            "Partition the spectra by identification state of their precursors, for the identifications of 'ids' (identifications without matches do not identify a spectrum)")
        .def_static("mapPrecursorsToIdentifications", [](const OpenMS::MSExperiment& spectra, const OpenMS::PeptideIdentificationList& ids, double mz_tol, double rt_tol) { return OpenMS::IDMapper::mapPrecursorsToIdentifications(spectra, ids, mz_tol, rt_tol); }, "spectra"_a, "ids"_a, "mz_tol"_a, "rt_tol"_a, 
            R"doc(
Mapping of peptide identifications to spectra

This helper function partitions all spectra into those that had:

- no precursor (e.g. MS1 spectra),
- at least one identified precursor,
- or only unidentified precursor

:param spectra: The mass spectra
:param ids: The peptide identifications
:param mz_tol: Tolerance used to map to precursor m/z
:param rt_tol: Tolerance used to map to spectrum retention time
:return: A struct of vectors holding spectra indices of the partitioning
)doc")
        ;
    // Measure enum nested under IDMapper
    nb::enum_<OpenMS::IDMapper::Measure>(idmapper_class, "Measure", nb::is_arithmetic(), "Mass tolerance measure (PPM or Dalton)")
        .value("MEASURE_PPM", OpenMS::IDMapper::Measure::MEASURE_PPM)
        .value("MEASURE_DA", OpenMS::IDMapper::Measure::MEASURE_DA)

        .export_values();

    // -----------------------------------------------------------------------
    // RipFileIdentifier (IDRipper::RipFileIdentifier)
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::IDRipper::RipFileIdentifier>(m, "RipFileIdentifier",
        "Identifies an IDRipper output file")
        .def("getIdentRunIdx", &OpenMS::IDRipper::RipFileIdentifier::getIdentRunIdx, "Get identification run index")
        .def("getFileOriginIdx", &OpenMS::IDRipper::RipFileIdentifier::getFileOriginIdx, "Get file origin index")
        .def("getOriginFullname", &OpenMS::IDRipper::RipFileIdentifier::getOriginFullname, "Get origin full name")
        .def("getOutputBasename", &OpenMS::IDRipper::RipFileIdentifier::getOutputBasename, "Get output base name")
        ;

    // -----------------------------------------------------------------------
    // RipFileContent (IDRipper::RipFileContent)
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::IDRipper::RipFileContent>(m, "RipFileContent",
        "Represents the content of an IDRipper output file")
        .def("getProteinIdentifications", &OpenMS::IDRipper::RipFileContent::getProteinIdentifications, "Get protein identifications")
        .def("getPeptideIdentifications", &OpenMS::IDRipper::RipFileContent::getPeptideIdentifications, "Get peptide identifications")
        ;

    // -----------------------------------------------------------------------
    // IDRipper
    // -----------------------------------------------------------------------
    auto idripper_class = nb::class_<OpenMS::IDRipper, OpenMS::DefaultParamHandler>(m, "IDRipper", 
        R"doc(
Ripping protein/peptide identification according their file origin
)doc")
        .def(nb::init<>())
        .def("rip", [](OpenMS::IDRipper& self, std::vector<OpenMS::ProteinIdentification> proteins, OpenMS::PeptideIdentificationList& peptides, bool numeric_filenames, bool split_ident_runs) { std::map<OpenMS::IDRipper::RipFileIdentifier, OpenMS::IDRipper::RipFileContent, OpenMS::IDRipper::RipFileIdentifierIdxComparator> ripped; self.rip(ripped, proteins, peptides, numeric_filenames, split_ident_runs); return ripped; }, "proteins"_a, "peptides"_a, "numeric_filenames"_a, "split_ident_runs"_a)
        .def("rip", [](OpenMS::IDRipper& self, std::vector<OpenMS::ProteinIdentification> proteins, OpenMS::PeptideIdentificationList& peptides, bool numeric_filenames, bool split_ident_runs, bool /*use_vector_output*/) { std::vector<OpenMS::IDRipper::RipFileIdentifier> rfis; std::vector<OpenMS::IDRipper::RipFileContent> rfcs; self.rip(rfis, rfcs, proteins, peptides, numeric_filenames, split_ident_runs); return nb::make_tuple(rfis, rfcs); }, "proteins"_a, "peptides"_a, "numeric_filenames"_a, "split_ident_runs"_a, "use_vector_output"_a)
        ;
    // OriginAnnotationFormat enum nested under IDRipper
    nb::enum_<OpenMS::IDRipper::OriginAnnotationFormat>(idripper_class, "OriginAnnotationFormat", nb::is_arithmetic(), "Format for annotating the origin of identifications")
        .value("FILE_ORIGIN", OpenMS::IDRipper::OriginAnnotationFormat::FILE_ORIGIN)
        .value("MAP_INDEX", OpenMS::IDRipper::OriginAnnotationFormat::MAP_INDEX)
        .value("ID_MERGE_INDEX", OpenMS::IDRipper::OriginAnnotationFormat::ID_MERGE_INDEX)
        .value("UNKNOWN_OAF", OpenMS::IDRipper::OriginAnnotationFormat::UNKNOWN_OAF)
        .value("SIZE_OF_ORIGIN_ANNOTATION_FORMAT", OpenMS::IDRipper::OriginAnnotationFormat::SIZE_OF_ORIGIN_ANNOTATION_FORMAT)

        .export_values();

    // -----------------------------------------------------------------------
    // IDScoreSwitcherAlgorithm
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::IDScoreSwitcherAlgorithm, OpenMS::DefaultParamHandler>(m, "IDScoreSwitcherAlgorithm", 
        R"doc(
Algorithm to switch identification scores within identification or consensus feature maps

This class provides functionality to switch the main scoring type used in peptide or protein
identification data. It supports switching between different score types, such as raw scores,
E-values, posterior probabilities, posterior error probabilities, FDR, and q-values.
)doc")
        .def(nb::init<>())
        .def("isScoreType", [](const OpenMS::IDScoreSwitcherAlgorithm& self, const std::string& score_name, const OpenMS::Scores::IDType& type) { return self.isScoreType(score_name, type); }, "score_name"_a, "type"_a, 
            R"doc(
Checks if the given score name corresponds to a specific score type

:param score_name: The name of the score to check
:param type: The IDType to compare against
:returns: True if the score name matches the given IDType
)doc")
        .def_static("toScoreTypeEnum", [](const std::string& score_type) { return OpenMS::IDScoreSwitcherAlgorithm::toScoreTypeEnum(score_type); }, "score_type"_a, 
            R"doc(
Converts a string representation of a score type to an IDType enum

:param score_type: The string representation of the score type
:returns: The corresponding IDType enum value
:raises: Exception::MissingInformation if the score_type string is not recognized
)doc")
        .def("isScoreTypeHigherBetter", [](OpenMS::IDScoreSwitcherAlgorithm& self, OpenMS::Scores::IDType score_type) { return self.isScoreTypeHigherBetter(score_type); }, "score_type"_a, 
            R"doc(
Determines whether a higher score type is better given an IDType enum

:param score_type: The score type to check
:returns: True if a higher score type is better
)doc")
        .def("getScoreNames", [](OpenMS::IDScoreSwitcherAlgorithm& self) { return self.getScoreNames(); }, 
            R"doc(
Gets a vector of all score names that are used in OpenMS

:returns: A vector of all score names (e.g., "q-value", "ln(hyperscore)")
)doc")
        .def("switchToGeneralScoreType", [](OpenMS::IDScoreSwitcherAlgorithm& self, OpenMS::PeptideIdentificationList& pep_ids, OpenMS::Scores::IDType type, size_t counter) { self.switchToGeneralScoreType(pep_ids, type, counter); return counter; }, "pep_ids"_a, "type"_a, "counter"_a,
            R"doc(
Switches the score type of a PeptideIdentificationList to a general score type

:param pep_ids: The PeptideIdentificationList whose scores need to be switched
:param type: The desired general score type to switch to
:param counter: A reference to a counter that will be incremented for each peptide identification processed
)doc")
        .def("switchToGeneralScoreType", [](OpenMS::IDScoreSwitcherAlgorithm& self, OpenMS::ConsensusMap& cmap, OpenMS::Scores::IDType type, size_t counter, bool unassigned_peptides_too) { self.switchToGeneralScoreType(cmap, type, counter, unassigned_peptides_too); return counter; }, "cmap"_a, "type"_a, "counter"_a, "unassigned_peptides_too"_a = true,
            R"doc(
Switches the score type of a ConsensusMap to a general score type

:param cmap: The ConsensusMap containing peptide identifications whose scores need to be switched
:param type: The desired general score type to switch to
:param counter: A reference to a counter that will be incremented for each peptide identification processed
:param unassigned_peptides_too: Whether to include unassigned peptides in the score switching process
)doc")
        .def("switchScores", [](OpenMS::IDScoreSwitcherAlgorithm& self, OpenMS::ConsensusMap& cmap, size_t counter, bool unassigned_peptides_too) { self.switchScores(cmap, counter, unassigned_peptides_too); return counter; }, "cmap"_a, "counter"_a, "unassigned_peptides_too"_a = true,
            R"doc(
Switches the scores of peptide identifications in a ConsensusMap

:param cmap: The ConsensusMap containing peptide identifications whose scores need to be switched
:param counter: A reference to a counter that will be incremented for each peptide identification processed
:param unassigned_peptides_too: Whether to include unassigned peptides in the score switching process
)doc")
        .def("switchScores", [](OpenMS::IDScoreSwitcherAlgorithm& self, OpenMS::PeptideIdentificationList& pep_ids, size_t counter) { self.switchScores(pep_ids, counter); return counter; }, "pep_ids"_a, "counter"_a,
            R"doc(
Switches the scores of peptide identifications

:param pep_ids: The peptide identifications whose scores need to be switched
:param counter: A reference to a counter that will be incremented for each peptide identification processed
)doc")

        .def("findScoreType", [](OpenMS::IDScoreSwitcherAlgorithm& self, OpenMS::PeptideIdentification& id, OpenMS::Scores::IDType score_type) {
            return self.findScoreType(id, score_type);
        }, "id"_a, "score_type"_a, "Search for a score type in a PeptideIdentification")

        .def_static("switchToScoreType", nb::overload_cast<OpenMS::PeptideIdentificationList&, std::string>(&OpenMS::IDScoreSwitcherAlgorithm::switchToScoreType),
            "pep_ids"_a, "requested_score_type_as_string"_a, "Switch the score type of peptide identifications")
        .def_static("switchToScoreType", [](OpenMS::ConsensusMap& cmap, std::string requested_score_type, bool include_unassigned) {
            return OpenMS::IDScoreSwitcherAlgorithm::switchToScoreType(cmap, requested_score_type, include_unassigned);
        }, "cmap"_a, "requested_score_type_as_string"_a, "include_unassigned"_a = true, "Switch the score type of a ConsensusMap")

        .def_static("switchBackScoreType", nb::overload_cast<OpenMS::PeptideIdentificationList&, OpenMS::IDScoreSwitcherAlgorithm::IDSwitchResult>(&OpenMS::IDScoreSwitcherAlgorithm::switchBackScoreType),
            "pep_ids"_a, "isr"_a, "Revert scores to original type")
        .def_static("switchBackScoreType", [](OpenMS::ConsensusMap& cmap, OpenMS::IDScoreSwitcherAlgorithm::IDSwitchResult isr, bool include_unassigned) {
            OpenMS::IDScoreSwitcherAlgorithm::switchBackScoreType(cmap, isr, include_unassigned);
        }, "cmap"_a, "isr"_a, "include_unassigned"_a = true, "Revert scores of a ConsensusMap to original type")
        ;


    // -----------------------------------------------------------------------
    // ScoreSearchResult
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::IDScoreSwitcherAlgorithm::ScoreSearchResult>(m, "ScoreSearchResult", "OpenMS class ScoreSearchResult")
        .def(nb::init<>())
        .def_rw("is_main_score_type", &OpenMS::IDScoreSwitcherAlgorithm::ScoreSearchResult::is_main_score_type,
                "True if the main score is already of the requested score type")
        .def_rw("score_name", &OpenMS::IDScoreSwitcherAlgorithm::ScoreSearchResult::score_name,
                "Name of score to use (main score name or meta value name)")
        .def("__repr__", [](const OpenMS::IDScoreSwitcherAlgorithm::ScoreSearchResult& self) {
            std::ostringstream oss;
            oss << "ScoreSearchResult(is_main_score_type=" << (self.is_main_score_type ? "True" : "False")
                << ", score_name='" << self.score_name << "')";
            return oss.str();
        })
        ;


    // -----------------------------------------------------------------------
    // IDSwitchResult
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::IDScoreSwitcherAlgorithm::IDSwitchResult>(m, "IDSwitchResult", "OpenMS class IDSwitchResult")
        .def(nb::init<>())
        .def_rw("original_score_name", &OpenMS::IDScoreSwitcherAlgorithm::IDSwitchResult::original_score_name,
                "The name of the original score used before the switch")
        .def_rw("original_score_higher_better", &OpenMS::IDScoreSwitcherAlgorithm::IDSwitchResult::original_score_higher_better,
                "Whether a higher original score is better")
        .def_rw("original_score_type", &OpenMS::IDScoreSwitcherAlgorithm::IDSwitchResult::original_score_type,
                "The type of the original score")
        .def_rw("requested_score_higher_better", &OpenMS::IDScoreSwitcherAlgorithm::IDSwitchResult::requested_score_higher_better,
                "Whether a higher requested score is better")
        .def_rw("requested_score_type", &OpenMS::IDScoreSwitcherAlgorithm::IDSwitchResult::requested_score_type,
                "The type of the requested score")
        .def_rw("requested_score_name", &OpenMS::IDScoreSwitcherAlgorithm::IDSwitchResult::requested_score_name,
                "The search engine score name (e.g. 'X!Tandem_score') or score category (e.g. 'PEP')")
        .def_rw("score_switched", &OpenMS::IDScoreSwitcherAlgorithm::IDSwitchResult::score_switched,
                "Flag indicating whether the main score was switched")
        .def("__repr__", [](const OpenMS::IDScoreSwitcherAlgorithm::IDSwitchResult& self) {
            std::ostringstream oss;
            oss << "IDSwitchResult(original_score_name='" << self.original_score_name
                << "', original_score_higher_better=" << (self.original_score_higher_better ? "True" : "False")
                << ", score_switched=" << (self.score_switched ? "True" : "False")
                << ")";
            return oss.str();
        })
        ;

    // -----------------------------------------------------------------------
    // IMSDataConsumer
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::Interfaces::IMSDataConsumer>(m, "IMSDataConsumer", "The interface of a consumer of spectra and chromatograms")
        .def("consumeSpectrum", [](OpenMS::Interfaces::IMSDataConsumer& self, OpenMS::MSSpectrum& s) { return self.consumeSpectrum(s); }, "s"_a, "Consume a spectrum. The spectrum will be consumed by the implementation and possibly modified")
        .def("consumeChromatogram", [](OpenMS::Interfaces::IMSDataConsumer& self, OpenMS::MSChromatogram& c) { return self.consumeChromatogram(c); }, "c"_a, "Consume a chromatogram. The chromatogram will be consumed by the implementation and possibly modified")
        .def("setExpectedSize", [](OpenMS::Interfaces::IMSDataConsumer& self, size_t expectedSpectra, size_t expectedChromatograms) { return self.setExpectedSize(expectedSpectra, expectedChromatograms); }, "expectedSpectra"_a, "expectedChromatograms"_a, 
            R"doc(
Set expected size of spectra and chromatograms to be consumed

Some implementations might care about the number of spectra and
chromatograms to be consumed and need to be informed about this
(usually before consuming starts)

:param expectedSpectra: Number of spectra expected
:param expectedChromatograms: Number of chromatograms expected
)doc")
        .def("setExperimentalSettings", [](OpenMS::Interfaces::IMSDataConsumer& self, const OpenMS::ExperimentalSettings& exp) { return self.setExperimentalSettings(exp); }, "exp"_a, 
            R"doc(
Set experimental settings (meta-data) of the data to be consumed

Some implementations might need to know about the meta-data (or the
context) of the spectra and chromatograms to be consumed. This method
allows them learn this

:param exp: Experimental settings meta data for the data to be consumed
)doc")
        ;

    // -----------------------------------------------------------------------
    // IMTypes
    // -----------------------------------------------------------------------
    auto imtypes_class = nb::class_<OpenMS::IMTypes>(m, "IMTypes", "OpenMS class IMTypes")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::IMTypes &>())
        .def("__copy__", [](const OpenMS::IMTypes& self) { return OpenMS::IMTypes(self); })
        .def("__deepcopy__", [](const OpenMS::IMTypes& self, nb::dict) { return OpenMS::IMTypes(self); }, "memo"_a)
        .def_static("determineIMFormat", [](const OpenMS::MSExperiment& exp, int ms_level) { return OpenMS::IMTypes::determineIMFormat(exp, ms_level); }, "exp"_a, "ms_level"_a)
        .def_static("determineIMFormat", [](const OpenMS::MSSpectrum& spec) { return OpenMS::IMTypes::determineIMFormat(spec); }, "spec"_a)
        .def_static("oneOverK0ToCCS", [](double one_over_k0, double mz, int charge, double buffer_gas_mass) {
            return OpenMS::IMTypes::oneOverK0ToCCS(one_over_k0, mz, charge, buffer_gas_mass);
        }, "one_over_k0"_a, "mz"_a, "charge"_a, "buffer_gas_mass"_a = OpenMS::IMTypes::N2_BUFFER_GAS_MASS,
        "Collision cross section (CCS, Å²) of an ion with reduced inverse ion mobility one_over_k0 (V*s/cm²), m/z and charge (Mason-Schamp, N2 buffer gas by default)")
        .def_static("ccsToOneOverK0", [](double ccs, double mz, int charge, double buffer_gas_mass) {
            return OpenMS::IMTypes::ccsToOneOverK0(ccs, mz, charge, buffer_gas_mass);
        }, "ccs"_a, "mz"_a, "charge"_a, "buffer_gas_mass"_a = OpenMS::IMTypes::N2_BUFFER_GAS_MASS,
        "Reduced inverse ion mobility (1/K0, V*s/cm²) of an ion with collision cross section ccs (Å²), m/z and charge: the inverse of oneOverK0ToCCS()")

        .def_static("toDriftTimeUnit", [](const std::string& dtu_string) {
            return OpenMS::toDriftTimeUnit(dtu_string);
        }, "dtu_string"_a, "Convert string to DriftTimeUnit")

        .def_static("driftTimeUnitToString", [](OpenMS::DriftTimeUnit value) {
            return OpenMS::driftTimeUnitToString(value);
        }, "value"_a, "Convert DriftTimeUnit to string")

        .def_static("toIMFormat", [](const std::string& im_format) {
            return OpenMS::toIMFormat(im_format);
        }, "im_format"_a, "Convert string to IMFormat")

        .def_static("imFormatToString", [](OpenMS::IMFormat value) {
            return OpenMS::imFormatToString(value);
        }, "value"_a, "Convert IMFormat to string")

        .def_static("toIMPeakType", [](const std::string& im_peak_type) {
            return OpenMS::toIMPeakType(im_peak_type);
        }, "im_peak_type"_a, "Convert string to IMPeakType")

        .def_static("imPeakTypeToString", [](OpenMS::IMPeakType value) {
            return OpenMS::imPeakTypeToString(value);
        }, "value"_a, "Convert IMPeakType to string")
        ;

    // -----------------------------------------------------------------------
    // FAIMSHelper
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::FAIMSHelper>(m, "FAIMSHelper",
        "Helper functions for FAIMS data (compensation voltages, peptide ID filtering)")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::FAIMSHelper &>())
        .def("__copy__", [](const OpenMS::FAIMSHelper& self) { return OpenMS::FAIMSHelper(self); })
        .def("__deepcopy__", [](const OpenMS::FAIMSHelper& self, nb::dict) { return OpenMS::FAIMSHelper(self); }, "memo"_a)
        .def_static("getCompensationVoltages",
            [](const OpenMS::PeakMap& exp) { return OpenMS::FAIMSHelper::getCompensationVoltages(exp); },
            "exp"_a,
            "Returns the unique FAIMS compensation voltages (CVs) found across spectra of `exp` whose drift time unit is FAIMS_COMPENSATION_VOLTAGE. Empty set if none.")
        .def_static("filterPeptidesByFAIMSCV",
            [](const OpenMS::PeptideIdentificationList& peptides, double target_cv, double cv_tolerance) {
                return OpenMS::FAIMSHelper::filterPeptidesByFAIMSCV(peptides, target_cv, cv_tolerance);
            },
            "peptides"_a, "target_cv"_a, "cv_tolerance"_a = 0.01,
            "Filters peptide identifications by FAIMS compensation voltage. IDs without FAIMS_CV annotation are kept for backward compatibility.")
        .def_static("filterIdentificationsByFAIMSCV",
            [](const OpenMS::IdentificationData& data, double target_cv, double cv_tolerance) {
                return OpenMS::FAIMSHelper::filterIdentificationsByFAIMSCV(data, target_cv, cv_tolerance);
            },
            "data"_a, "target_cv"_a, "cv_tolerance"_a = 0.01,
            "Filters identifications (identification data) by FAIMS compensation voltage. IDs without FAIMS_CV annotation are kept for backward compatibility.")
        ;

    // -----------------------------------------------------------------------
    // IsobaricQuantifier
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::IsobaricQuantifier, OpenMS::DefaultParamHandler>(m, "IsobaricQuantifier", 
        R"doc(
Performs isotope correction and normalization of isobaric labeling data.
Given extracted channel intensities, this class corrects for isotope
impurities using a correction matrix and optionally normalizes the
intensities for further downstream processing
)doc")
        // The quantitation method is stored by reference (IsobaricQuantifier.h:65), so the new
        // object has to keep it alive. Copying is not exposed: a C++ copy would duplicate the
        // raw pointer without carrying this keep-alive edge along, and would dangle.
        .def(nb::init<const OpenMS::IsobaricQuantitationMethod*>(), "quant_method"_a, nb::keep_alive<1, 2>())
        .def("quantify", [](OpenMS::IsobaricQuantifier& self, const OpenMS::ConsensusMap& consensus_map_in, OpenMS::ConsensusMap& consensus_map_out) { self.quantify(consensus_map_in, consensus_map_out); }, "consensus_map_in"_a, "consensus_map_out"_a, "Quantifies isobaric labeled peptides/proteins")
        ;

    // -----------------------------------------------------------------------
    // IsobaricQuantitationMethod
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::IsobaricQuantitationMethod, OpenMS::DefaultParamHandler>(m, "IsobaricQuantitationMethod", 
        R"doc(
Abstract base class describing an isobaric quantitation method in terms of
the reporter ion channels used and an isotope correction matrix. Isobaric
labeling methods like TMT and iTRAQ use reporter ions for multiplexed
quantitation of peptides/proteins across multiple samples
)doc")
        .def("getChannelInformation", [](const OpenMS::IsobaricQuantitationMethod& self) -> std::vector<OpenMS::IsobaricQuantitationMethod::IsobaricChannelInformation> { return self.getChannelInformation(); }, "Returns information on the different channels used by this quantitation method")
        .def("getNumberOfChannels", [](const OpenMS::IsobaricQuantitationMethod& self) { return self.getNumberOfChannels(); }, "Returns the number of channels available for this quantitation method")
        .def("getReferenceChannel", [](const OpenMS::IsobaricQuantitationMethod& self) { return self.getReferenceChannel(); }, "Returns the index of the reference channel used for ratio calculation")

        .def("getIsotopeCorrectionMatrix", [](const OpenMS::IsobaricQuantitationMethod& self) {
            return self.getIsotopeCorrectionMatrix();
        }, "Get the isotope correction matrix")
        ;

    // -----------------------------------------------------------------------
    // IsotopeLabelingMDVs
    // -----------------------------------------------------------------------
    auto isotopelabelingmdvs_class = nb::class_<OpenMS::IsotopeLabelingMDVs, OpenMS::DefaultParamHandler>(m, "IsotopeLabelingMDVs", 
        R"doc(
IsotopeLabelingMDVs is a class to support and analyze isotopic
labeling experiments (i.e. MDVs : Mass Distribution Vectors, also
known as Mass Isotopomer Distribution (MID))
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::IsotopeLabelingMDVs &>())
        .def("__copy__", [](const OpenMS::IsotopeLabelingMDVs& self) { return OpenMS::IsotopeLabelingMDVs(self); })
        .def("__deepcopy__", [](const OpenMS::IsotopeLabelingMDVs& self, nb::dict) { return OpenMS::IsotopeLabelingMDVs(self); }, "memo"_a)
        .def("isotopicCorrection", [](OpenMS::IsotopeLabelingMDVs& self, const OpenMS::Feature& normalized_feature, OpenMS::Feature& corrected_feature, const OpenMS::Matrix<double>& correction_matrix, const OpenMS::IsotopeLabelingMDVs::DerivatizationAgent& correction_matrix_agent) { return self.isotopicCorrection(normalized_feature, corrected_feature, correction_matrix, correction_matrix_agent); }, "normalized_feature"_a, "corrected_feature"_a, "correction_matrix"_a, "correction_matrix_agent"_a, 
            R"doc(
This function performs an isotopic correction to account for unlabeled abundances coming from
the derivatization agent (e.g., tBDMS) using correction matrix method and is calculated as follows:

:param normalized_feature: Feature with normalized values for each component and unlabeled chemical formula for each component group
:param correction_matrix: Square matrix holding correction factors derived either experimentally or theoretically which describe how spectral peaks of naturally abundant 13C contribute to spectral peaks that overlap (or convolve) the spectral peaks of the corrected MDV of the derivatization agent
:param correction_matrix_agent: Name of the derivatization agent, the internally stored correction matrix if the name of the agent is supplied, only "TBDMS" is supported for now
:return: corrected_feature: Feature with corrected values for each component
)doc")
        .def("isotopicCorrections", [](OpenMS::IsotopeLabelingMDVs& self, const OpenMS::FeatureMap& measured_fm, OpenMS::FeatureMap& corrected_fm, const OpenMS::Matrix<double>& correction_matrix, const OpenMS::IsotopeLabelingMDVs::DerivatizationAgent& correction_matrix_agent) { return self.isotopicCorrections(measured_fm, corrected_fm, correction_matrix, correction_matrix_agent); }, "measured_fm"_a, "corrected_fm"_a, "correction_matrix"_a, "correction_matrix_agent"_a, 
            R"doc(
This function performs an isotopic correction to account for unlabeled abundances coming from
the derivatization agent (e.g., tBDMS) using correction matrix method and is calculated as follows:

:param measured_fm: FeatureMap with normalized values for each component and unlabeled chemical formula for each component group
:param corrected_fm: Output FeatureMap with corrected values for each component (filled in place)
:param correction_matrix: Square matrix holding correction factors derived either experimentally or theoretically which describe how spectral peaks of naturally abundant 13C contribute to spectral peaks that overlap (or convolve) the spectral peaks of the corrected MDV of the derivatization agent
:param correction_matrix_agent: Name of the derivatization agent, the internally stored correction matrix if the name of the agent is supplied, only "TBDMS" is supported for now
)doc")
        .def("calculateIsotopicPurity", [](OpenMS::IsotopeLabelingMDVs& self, OpenMS::Feature& normalized_feature, const std::vector<double>& experiment_data, const std::string& isotopic_purity_name) { self.calculateIsotopicPurity(normalized_feature, experiment_data, isotopic_purity_name); }, "normalized_feature"_a, "experiment_data"_a, "isotopic_purity_name"_a, 
            R"doc(
This function calculates the isotopic purity of the MDV using the following formula:
isotopic purity of tracer (atom % 13C) = n / [n + (M + n-1)/(M + n)],
where n in M+n is represented as the index of the result
The formula is extracted from "High-resolution 13C metabolic flux analysis",
Long et al, doi:10.1038/s41596-019-0204-0

:param normalized_feature: Feature with normalized values for each component and the number of heavy labeled e.g., carbons.
  Updated in place with the calculated isotopic purity for the component group
:param experiment_data: Vector of experiment data in percent
:param isotopic_purity_name: Name of the isotopic purity tracer to be saved as a meta value
)doc")
        .def("calculateMDVAccuracy", [](OpenMS::IsotopeLabelingMDVs& self, OpenMS::Feature& normalized_feature, const std::string& feature_name, const std::string& fragment_isotopomer_theoretical_formula) { self.calculateMDVAccuracy(normalized_feature, feature_name, fragment_isotopomer_theoretical_formula); }, "normalized_feature"_a, "feature_name"_a, "fragment_isotopomer_theoretical_formula"_a, 
            R"doc(
This function calculates the accuracy of the MDV as compared to the theoretical MDV (only for 12C quality control experiments)
using average deviation to the mean. The result is mapped to the meta value "average_accuracy" in the updated feature

:param normalized_feature: Feature with normalized values for each component and the chemical formula of the component group.
  Updated in place with the component group accuracy and the accuracy for the error for each component
:param feature_name: Feature name to determine which features are needed to apply calculations on
:param fragment_isotopomer_theoretical_formula: Empirical formula from which the theoretical values will be generated
)doc")
        .def("calculateMDV", [](OpenMS::IsotopeLabelingMDVs& self, const OpenMS::Feature& measured_feature, const OpenMS::IsotopeLabelingMDVs::MassIntensityType& mass_intensity_type, const std::string& feature_name) { OpenMS::Feature normalized_feature; self.calculateMDV(measured_feature, normalized_feature, mass_intensity_type, feature_name); return normalized_feature; }, "measured_feature"_a, "mass_intensity_type"_a, "feature_name"_a)
        .def("calculateMDVs", [](OpenMS::IsotopeLabelingMDVs& self, const OpenMS::FeatureMap& measured_fm, const OpenMS::IsotopeLabelingMDVs::MassIntensityType& mass_intensity_type, const std::string& feature_name) { OpenMS::FeatureMap normalized_fm; self.calculateMDVs(measured_fm, normalized_fm, mass_intensity_type, feature_name); return normalized_fm; }, "measured_fm"_a, "mass_intensity_type"_a, "feature_name"_a)
        .def("calculateMDVAccuracies", [](OpenMS::IsotopeLabelingMDVs& self, OpenMS::FeatureMap& normalized_fm, const std::string& feature_name, const std::map<std::string, std::string>& fragment_isotopomer_theoretical_formulas) { self.calculateMDVAccuracies(normalized_fm, feature_name, fragment_isotopomer_theoretical_formulas); }, "normalized_fm"_a, "feature_name"_a, "fragment_isotopomer_theoretical_formulas"_a, "Calculate MDV accuracies")
        ;
    nb::enum_<OpenMS::IsotopeLabelingMDVs::DerivatizationAgent>(isotopelabelingmdvs_class, "DerivatizationAgent", "Derivatization agent whose natural isotope abundance isotopicCorrection() removes")
        .value("NOT_SELECTED", OpenMS::IsotopeLabelingMDVs::DerivatizationAgent::NOT_SELECTED)
        .value("TBDMS", OpenMS::IsotopeLabelingMDVs::DerivatizationAgent::TBDMS)
        .value("SIZE_OF_DERIVATIZATIONAGENT", OpenMS::IsotopeLabelingMDVs::DerivatizationAgent::SIZE_OF_DERIVATIZATIONAGENT)
        ;
    nb::enum_<OpenMS::IsotopeLabelingMDVs::MassIntensityType>(isotopelabelingmdvs_class, "MassIntensityType", "Normalization used by calculateMDV(): by the maximum or by the sum of the intensities")
        .value("NORM_MAX", OpenMS::IsotopeLabelingMDVs::MassIntensityType::NORM_MAX)
        .value("NORM_SUM", OpenMS::IsotopeLabelingMDVs::MassIntensityType::NORM_SUM)
        .value("SIZE_OF_MASSINTENSITYTYPE", OpenMS::IsotopeLabelingMDVs::MassIntensityType::SIZE_OF_MASSINTENSITYTYPE)
        ;

    // -----------------------------------------------------------------------
    // ItraqEightPlexQuantitationMethod
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::ItraqEightPlexQuantitationMethod, OpenMS::IsobaricQuantitationMethod>(m, "ItraqEightPlexQuantitationMethod", 
        R"doc(
iTRAQ 8 plex quantitation to be used with the IsobaricQuantitation
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::ItraqEightPlexQuantitationMethod &>())
        .def("__copy__", [](const OpenMS::ItraqEightPlexQuantitationMethod& self) { return OpenMS::ItraqEightPlexQuantitationMethod(self); })
        .def("__deepcopy__", [](const OpenMS::ItraqEightPlexQuantitationMethod& self, nb::dict) { return OpenMS::ItraqEightPlexQuantitationMethod(self); }, "memo"_a)
        .def("getChannelInformation", [](const OpenMS::ItraqEightPlexQuantitationMethod& self) -> std::vector<OpenMS::IsobaricQuantitationMethod::IsobaricChannelInformation> { return self.getChannelInformation(); }, "Returns information on the different channels used by this quantitation method")
        .def("getNumberOfChannels", [](const OpenMS::ItraqEightPlexQuantitationMethod& self) { return self.getNumberOfChannels(); }, "Returns the number of channels available for this quantitation method")
        .def("getIsotopeCorrectionMatrix", [](const OpenMS::ItraqEightPlexQuantitationMethod& self) { return self.getIsotopeCorrectionMatrix(); }, "Returns the isotope correction matrix for correcting reporter ion intensities")
        .def("getReferenceChannel", [](const OpenMS::ItraqEightPlexQuantitationMethod& self) { return self.getReferenceChannel(); }, "Returns the index of the reference channel used for ratio calculation")
        ;

    // -----------------------------------------------------------------------
    // ItraqFourPlexQuantitationMethod
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::ItraqFourPlexQuantitationMethod, OpenMS::IsobaricQuantitationMethod>(m, "ItraqFourPlexQuantitationMethod", 
        R"doc(
iTRAQ 4 plex quantitation to be used with the IsobaricQuantitation
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::ItraqFourPlexQuantitationMethod &>())
        .def("__copy__", [](const OpenMS::ItraqFourPlexQuantitationMethod& self) { return OpenMS::ItraqFourPlexQuantitationMethod(self); })
        .def("__deepcopy__", [](const OpenMS::ItraqFourPlexQuantitationMethod& self, nb::dict) { return OpenMS::ItraqFourPlexQuantitationMethod(self); }, "memo"_a)
        .def("getChannelInformation", [](const OpenMS::ItraqFourPlexQuantitationMethod& self) -> std::vector<OpenMS::IsobaricQuantitationMethod::IsobaricChannelInformation> { return self.getChannelInformation(); }, "Returns information on the different channels used by this quantitation method")
        .def("getNumberOfChannels", [](const OpenMS::ItraqFourPlexQuantitationMethod& self) { return self.getNumberOfChannels(); }, "Returns the number of channels available for this quantitation method")
        .def("getIsotopeCorrectionMatrix", [](const OpenMS::ItraqFourPlexQuantitationMethod& self) { return self.getIsotopeCorrectionMatrix(); }, "Returns the isotope correction matrix for correcting reporter ion intensities")
        .def("getReferenceChannel", [](const OpenMS::ItraqFourPlexQuantitationMethod& self) { return self.getReferenceChannel(); }, "Returns the index of the reference channel used for ratio calculation")
        ;

    // -----------------------------------------------------------------------
    // JavaInfo
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::JavaInfo>(m, "JavaInfo", "Detect Java and retrieve information")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::JavaInfo &>())
        .def("__copy__", [](const OpenMS::JavaInfo& self) { return OpenMS::JavaInfo(self); })
        .def("__deepcopy__", [](const OpenMS::JavaInfo& self, nb::dict) { return OpenMS::JavaInfo(self); }, "memo"_a)
        .def_static("canRun", [](const std::string& java_executable, bool verbose_on_error) { return OpenMS::JavaInfo::canRun(java_executable, verbose_on_error); }, "java_executable"_a, "verbose_on_error"_a = true, 
            R"doc(
Determine if Java is installed and reachable

The call fails if either Java is not installed or if a relative location is given and Java is not on the search PATH

:param java_executable: Path to Java executable. Can be absolute, relative or just a filename
:return: Returns false if Java executable can not be called; true if Java executable can be executed
)doc")
        ;

    // -----------------------------------------------------------------------
    // LevMarqFitter1D
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::LevMarqFitter1D, OpenMS::Fitter1D>(m, "LevMarqFitter1D", "Abstract class for 1D-model fitter using Levenberg-Marquardt algorithm for parameter optimization")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::LevMarqFitter1D &>())
        .def("__copy__", [](const OpenMS::LevMarqFitter1D& self) { return OpenMS::LevMarqFitter1D(self); })
        .def("__deepcopy__", [](const OpenMS::LevMarqFitter1D& self, nb::dict) { return OpenMS::LevMarqFitter1D(self); }, "memo"_a)
        ;

    // -----------------------------------------------------------------------
    // EmgFitter1D
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::EmgFitter1D, OpenMS::LevMarqFitter1D>(m, "EmgFitter1D", 
        R"doc(
Exponentially modified gaussian distribution fitter (1-dim.) using
Levenberg-Marquardt algorithm (Eigen implementation) for parameter
optimization
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::EmgFitter1D &>())
        .def("__copy__", [](const OpenMS::EmgFitter1D& self) { return OpenMS::EmgFitter1D(self); })
        .def("__deepcopy__", [](const OpenMS::EmgFitter1D& self, nb::dict) { return OpenMS::EmgFitter1D(self); }, "memo"_a)
        ;

    // -----------------------------------------------------------------------
    // LowessSmoothing
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::LowessSmoothing, OpenMS::DefaultParamHandler>(m, "LowessSmoothing", 
        R"doc(
LOWESS (locally weighted scatterplot smoothing)
)doc")
        .def(nb::init<>())
        .def("smoothData", [](OpenMS::LowessSmoothing& self, const std::vector<double>& x_vals, const std::vector<double>& y_vals) { std::vector<double> smoothed; self.smoothData(x_vals, y_vals, smoothed); return smoothed; }, "x_vals"_a, "y_vals"_a, "Smoothing method that receives x and y coordinates (e.g., RT and intensities) and returns smoothed intensities")
        ;

    // -----------------------------------------------------------------------
    // MRMFeatureFilter
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::MRMFeatureFilter, OpenMS::DefaultParamHandler>(m, "MRMFeatureFilter", 
        R"doc(
Flags or filters MRM features that do not pass QC criteria

This class provides comprehensive quality control filtering for MRM/SRM features.
It can filter based on:

- Retention time, intensity, and quality bounds
- Ion ratios between transitions
- %RSD from pooled QC samples
- Background interference from blank samples

Example usage:

.. code-block:: python

    from pyopenms import *

    # Load features and transitions
    features = FeatureMap()
    FeatureXMLFile().load("features.featureXML", features)
    transitions = TargetedExperiment()
    TraMLFile().load("transitions.traML", transitions)

    # Set up QC criteria
    qc = MRMFeatureQC()
    comp_qc = MRMFeatureQC.ComponentQCs()
    comp_qc.component_name = "my_transition"
    comp_qc.retention_time_l = 5.0
    comp_qc.retention_time_u = 7.0
    comp_qc.intensity_l = 1000.0
    qc.component_qcs.append(comp_qc)

    # Apply filtering
    filter = MRMFeatureFilter()
    filter.FilterFeatureMap(features, qc, transitions)
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::MRMFeatureFilter &>())
        .def("__copy__", [](const OpenMS::MRMFeatureFilter& self) { return OpenMS::MRMFeatureFilter(self); })
        .def("__deepcopy__", [](const OpenMS::MRMFeatureFilter& self, nb::dict) { return OpenMS::MRMFeatureFilter(self); }, "memo"_a)
        .def("FilterFeatureMap", [](OpenMS::MRMFeatureFilter& self, OpenMS::FeatureMap& features, const OpenMS::MRMFeatureQC& filter_criteria, const OpenMS::TargetedExperiment& transitions) { return self.FilterFeatureMap(features, filter_criteria, transitions); }, "features"_a, "filter_criteria"_a, "transitions"_a, 
            R"doc(
Flags or filters features and subordinates in a FeatureMap

:param features: FeatureMap to flag or filter
:param filter_criteria: MRMFeatureQC class defining QC parameters
:param transitions: Transitions from a TargetedExperiment
)doc")
        .def("FilterFeatureMapPercRSD", [](OpenMS::MRMFeatureFilter& self, OpenMS::FeatureMap& features, const OpenMS::MRMFeatureQC& filter_criteria, const OpenMS::MRMFeatureQC& filter_values) { return self.FilterFeatureMapPercRSD(features, filter_criteria, filter_values); }, "features"_a, "filter_criteria"_a, "filter_values"_a, 
            R"doc(
Filter features based on percent relative standard deviation (%RSD)

Uses QC samples to calculate %RSD and filters features exceeding thresholds.

:param features: FeatureMap to filter
:param filter_criteria: MRMFeatureQC with %RSD thresholds
:param filter_values: MRMFeatureQC with calculated %RSD values
)doc")
        .def("FilterFeatureMapBackgroundInterference", [](OpenMS::MRMFeatureFilter& self, OpenMS::FeatureMap& features, const OpenMS::MRMFeatureQC& filter_criteria, const OpenMS::MRMFeatureQC& filter_values) { return self.FilterFeatureMapBackgroundInterference(features, filter_criteria, filter_values); }, "features"_a, "filter_criteria"_a, "filter_values"_a, 
            R"doc(
Filter features based on background interference from blank samples

:param features: FeatureMap to filter
:param filter_criteria: MRMFeatureQC with interference thresholds
:param filter_values: MRMFeatureQC with calculated interference values
)doc")
        .def("calculateIonRatio", [](const OpenMS::MRMFeatureFilter& self, const OpenMS::Feature& component_1, const OpenMS::Feature& component_2, const std::string& feature_name) { return self.calculateIonRatio(component_1, component_2, feature_name); }, "component_1"_a, "component_2"_a, "feature_name"_a, 
            R"doc(
Calculate the ion ratio between two features

:param component_1: First feature (e.g., quantifier transition)
:param component_2: Second feature (e.g., qualifier transition)
:param feature_name: Name of the feature to use for ratio (e.g., "peak_apex_int")
:returns: The ratio of component_1 / component_2
)doc")
        .def("calculateRTDifference", [](const OpenMS::MRMFeatureFilter& self, OpenMS::Feature& component_1, OpenMS::Feature& component_2) { return self.calculateRTDifference(component_1, component_2); }, "component_1"_a, "component_2"_a, 
            R"doc(
Calculate the retention time difference between two features

:param component_1: First feature
:param component_2: Second feature
:returns: The absolute RT difference in seconds
)doc")
        .def("calculateResolution", [](const OpenMS::MRMFeatureFilter& self, OpenMS::Feature& component_1, OpenMS::Feature& component_2) { return self.calculateResolution(component_1, component_2); }, "component_1"_a, "component_2"_a, 
            R"doc(
Calculate the chromatographic resolution between two features

Resolution is calculated as ``2 * abs(RT2 - RT1) / (W1 + W2)``,
where W is the peak width at base (estimated from FWHM if available).

:param component_1: First feature
:param component_2: Second feature
:returns: The resolution value (0 if peak widths are not available)
)doc")
        .def("EstimateDefaultMRMFeatureQCValues", [](const OpenMS::MRMFeatureFilter& self, const std::vector<OpenMS::FeatureMap>& samples, OpenMS::MRMFeatureQC& filter_template, const OpenMS::TargetedExperiment& transitions, const bool& init_template_values) { self.EstimateDefaultMRMFeatureQCValues(samples, filter_template, transitions, init_template_values); }, "samples"_a, "filter_template"_a, "transitions"_a, "init_template_values"_a, 
            R"doc(
Estimate default QC values from a set of standard samples

Analyzes standard samples to automatically determine appropriate QC bounds.

:param samples: Vector of FeatureMaps from standard samples
:param filter_template: MRMFeatureQC to populate with estimated values
:param transitions: TargetedExperiment with transition information
:param init_template_values: If true, initialize template values
)doc")
        .def("TransferLLOQAndULOQToCalculatedConcentrationBounds", [](OpenMS::MRMFeatureFilter& self, const std::vector<OpenMS::AbsoluteQuantitationMethod>& quantitation_method, OpenMS::MRMFeatureQC& filter_template) { self.TransferLLOQAndULOQToCalculatedConcentrationBounds(quantitation_method, filter_template); }, "quantitation_method"_a, "filter_template"_a, 
            R"doc(
Transfer LLOQ/ULOQ from quantitation methods to QC bounds

Copies the lower and upper limits of quantitation from AbsoluteQuantitationMethod
objects to the corresponding concentration bounds in the MRMFeatureQC template.

:param quantitation_method: Vector of AbsoluteQuantitationMethod with LOQ values
:param filter_template: MRMFeatureQC to update with concentration bounds
)doc")
        .def("EstimatePercRSD", [](const OpenMS::MRMFeatureFilter& self, const std::vector<OpenMS::FeatureMap>& samples, OpenMS::MRMFeatureQC& filter_template, const OpenMS::TargetedExperiment& transitions) { self.EstimatePercRSD(samples, filter_template, transitions); }, "samples"_a, "filter_template"_a, "transitions"_a, 
            R"doc(
Estimate percent relative standard deviation from QC samples

Calculates %RSD across multiple QC sample injections.

:param samples: Vector of FeatureMaps from pooled QC samples
:param filter_template: MRMFeatureQC to populate with %RSD values
:param transitions: TargetedExperiment with transition information
)doc")
        .def("EstimateBackgroundInterferences", [](const OpenMS::MRMFeatureFilter& self, const std::vector<OpenMS::FeatureMap>& samples, OpenMS::MRMFeatureQC& filter_template, const OpenMS::TargetedExperiment& transitions) { self.EstimateBackgroundInterferences(samples, filter_template, transitions); }, "samples"_a, "filter_template"_a, "transitions"_a, 
            R"doc(
Estimate background interference from blank samples

Analyzes blank samples to determine background signal levels.

:param samples: Vector of FeatureMaps from blank samples
:param filter_template: MRMFeatureQC to populate with interference values
:param transitions: TargetedExperiment with transition information
)doc")
        ;

    // -----------------------------------------------------------------------
    // MRMMapping
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::MRMMapping, OpenMS::DefaultParamHandler>(m, "MRMMapping", 
        R"doc(
A class to map targeted assays to chromatograms
)doc")
        .def(nb::init<>())
        .def("mapExperiment", [](const OpenMS::MRMMapping& self, const OpenMS::MSExperiment& input_chromatograms, const OpenMS::TargetedExperiment& targeted_exp, OpenMS::MSExperiment& output) { return self.mapExperiment(input_chromatograms, targeted_exp, output); }, "input_chromatograms"_a, "targeted_exp"_a, "output"_a, 
            R"doc(
Maps input chromatograms to assays in a targeted experiment

The output chromatograms are an annotated copy of the input chromatograms
with native id, precursor information and peptide sequence (if available)
annotated in the chromatogram files

The algorithm tries to match a given set of chromatograms and targeted
assays. It iterates through all the chromatograms retrieves one or more
matching targeted assay for the chromatogram. By default, the algorithm
assumes that a 1:1 mapping exists. If a chromatogram cannot be mapped
(does not have a corresponding assay) the algorithm issues a warning, the
user can specify that the program should abort in such a case (see
error_on_unmapped)

:note If multiple mapping is enabled (see map_multiple_assays parameter)
then each mapped assay will get its own chromatogram that contains the
same raw data but different meta-annotation. This *can* be useful if the
same transition is used to monitor multiple analytes but may also
indicate a problem with too wide mapping tolerances
)doc")
        .def("mapExperiment", [](const OpenMS::MRMMapping& self, const OpenMS::MSExperiment& input_chromatograms, const OpenSwath::LightTargetedExperiment& targeted_exp, OpenMS::MSExperiment& output) { return self.mapExperiment(input_chromatograms, targeted_exp, output); }, "input_chromatograms"_a, "targeted_exp"_a, "output"_a, 
            R"doc(
Maps input chromatograms to assays in a targeted experiment

The output chromatograms are an annotated copy of the input chromatograms
with native id, precursor information and peptide sequence (if available)
annotated in the chromatogram files

The algorithm tries to match a given set of chromatograms and targeted
assays. It iterates through all the chromatograms retrieves one or more
matching targeted assay for the chromatogram. By default, the algorithm
assumes that a 1:1 mapping exists. If a chromatogram cannot be mapped
(does not have a corresponding assay) the algorithm issues a warning, the
user can specify that the program should abort in such a case (see
error_on_unmapped)

:note If multiple mapping is enabled (see map_multiple_assays parameter)
then each mapped assay will get its own chromatogram that contains the
same raw data but different meta-annotation. This *can* be useful if the
same transition is used to monitor multiple analytes but may also
indicate a problem with too wide mapping tolerances
)doc")
        ;

    // -----------------------------------------------------------------------
    // MRMTransitionGroupPicker
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::MRMTransitionGroupPicker, OpenMS::DefaultParamHandler>(m, "MRMTransitionGroupPicker", 
        R"doc(
The MRMTransitionGroupPicker finds peaks in chromatograms that belong
to the same precursors
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::MRMTransitionGroupPicker &>())
        .def("__copy__", [](const OpenMS::MRMTransitionGroupPicker& self) { return OpenMS::MRMTransitionGroupPicker(self); })
        .def("__deepcopy__", [](const OpenMS::MRMTransitionGroupPicker& self, nb::dict) { return OpenMS::MRMTransitionGroupPicker(self); }, "memo"_a)
        .def("findLargestPeak", [](OpenMS::MRMTransitionGroupPicker& self, const std::vector<OpenMS::MSChromatogram>& picked_chroms) {
            int chr_idx = -1, peak_idx = -1;
            self.findLargestPeak(picked_chroms, chr_idx, peak_idx);
            return nb::make_tuple(chr_idx, peak_idx);
        }, "picked_chroms"_a, "Finds the largest peak across all chromatograms. Returns (chrom_idx, peak_idx)")
        .def("findWidestPeakIndices", [](const OpenMS::MRMTransitionGroupPicker& self, const std::vector<OpenMS::MSChromatogram>& picked_chroms) {
            OpenMS::Int chrom_idx = -1, point_idx = -1;
            self.findWidestPeakIndices(picked_chroms, chrom_idx, point_idx);
            return nb::make_tuple(chrom_idx, point_idx);
        }, "picked_chroms"_a, "Finds the widest peak across all chromatograms. Returns (chrom_idx, point_idx)")
        .def("pickTransitionGroup", [](OpenMS::MRMTransitionGroupPicker& self, OpenMS::MRMTransitionGroup<OpenMS::MSChromatogram, OpenMS::ReactionMonitoringTransition>& transition_group) { self.pickTransitionGroup(transition_group); }, "transition_group"_a, "Pick transition group")
        .def("remove_overlapping_features", [](OpenMS::MRMTransitionGroupPicker& self,
                std::vector<OpenMS::MSChromatogram>& picked_chroms,
                double best_left, double best_right) {
            self.remove_overlapping_features(picked_chroms, best_left, best_right);
        }, "picked_chroms"_a, "best_left"_a, "best_right"_a, "Remove overlapping features from picked chromatograms")
        .def("createMRMFeature", [](OpenMS::MRMTransitionGroupPicker& self,
                OpenMS::MRMTransitionGroup<OpenMS::MSChromatogram, OpenMS::ReactionMonitoringTransition>& transition_group,
                std::vector<OpenMS::MSChromatogram>& picked_chroms,
                const std::vector<OpenMS::MSChromatogram>& smoothed_chroms,
                int chr_idx, int peak_idx) {
            return self.createMRMFeature(transition_group, picked_chroms, smoothed_chroms, chr_idx, peak_idx);
        }, "transition_group"_a, "picked_chroms"_a, "smoothed_chroms"_a, "chr_idx"_a, "peak_idx"_a,
        "Create an MRMFeature from chromatograms and a specified peak")
        ;

    // -----------------------------------------------------------------------
    // MSDataAggregatingConsumer
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::MSDataAggregatingConsumer, OpenMS::Interfaces::IMSDataConsumer>(m, "MSDataAggregatingConsumer", "Aggregates spectra by retention time")
        .def("__copy__", [](const OpenMS::MSDataAggregatingConsumer& self) { return OpenMS::MSDataAggregatingConsumer(self); })
        .def("__deepcopy__", [](const OpenMS::MSDataAggregatingConsumer& self, nb::dict) { return OpenMS::MSDataAggregatingConsumer(self); }, "memo"_a)
        .def("setExpectedSize", [](OpenMS::MSDataAggregatingConsumer& self, size_t p0, size_t p1) { return self.setExpectedSize(p0, p1); }, "expectedSpectra"_a, "expectedChromatograms"_a)
        .def("consumeSpectrum", [](OpenMS::MSDataAggregatingConsumer& self, OpenMS::MSSpectrum& s) { return self.consumeSpectrum(s); }, "s"_a)
        .def("consumeChromatogram", [](OpenMS::MSDataAggregatingConsumer& self, OpenMS::MSChromatogram& c) { return self.consumeChromatogram(c); }, "c"_a)
        .def("setExperimentalSettings", [](OpenMS::MSDataAggregatingConsumer& self, const OpenMS::ExperimentalSettings& p0) { return self.setExperimentalSettings(p0); }, "exp"_a)
        ;

    // -----------------------------------------------------------------------
    // MSDataSqlConsumer
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::MSDataSqlConsumer, OpenMS::Interfaces::IMSDataConsumer>(m, "MSDataSqlConsumer", "A data consumer that inserts MS data into a SQLite database")
        .def(nb::init<std::string, size_t, int, bool, bool, double>())
        // Not copyable: its C++ copy shares the SQLite handler, which the copy and the
        // original both delete. In 3.5.0, MSDataSqlConsumer(other) aborted Python.
        .def("__copy__", [](const OpenMS::MSDataSqlConsumer&) -> nb::object { throw nb::type_error("MSDataSqlConsumer cannot be copied"); })
        .def("__deepcopy__", [](const OpenMS::MSDataSqlConsumer&, nb::dict) -> nb::object { throw nb::type_error("MSDataSqlConsumer cannot be copied"); }, "memo"_a)
        .def("flush", [](OpenMS::MSDataSqlConsumer& self) { return self.flush(); }, 
            R"doc(
Flushes the data for good

After calling this function, no more data is held in the buffer but the
class is still able to receive new data
)doc")
        .def("consumeSpectrum", [](OpenMS::MSDataSqlConsumer& self, OpenMS::MSSpectrum& s) { return self.consumeSpectrum(s); }, "s"_a, "Write a spectrum to the output file")
        .def("consumeChromatogram", [](OpenMS::MSDataSqlConsumer& self, OpenMS::MSChromatogram& c) { return self.consumeChromatogram(c); }, "c"_a, "Write a chromatogram to the output file")
        .def("setExpectedSize", [](OpenMS::MSDataSqlConsumer& self, size_t p0, size_t p1) { return self.setExpectedSize(p0, p1); }, "expectedSpectra"_a, "expectedChromatograms"_a)
        .def("setExperimentalSettings", [](OpenMS::MSDataSqlConsumer& self, const OpenMS::ExperimentalSettings& p0) { return self.setExperimentalSettings(p0); }, "exp"_a)
        ;

    // -----------------------------------------------------------------------
    // MSDataStoringConsumer
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::MSDataStoringConsumer, OpenMS::Interfaces::IMSDataConsumer>(m, "MSDataStoringConsumer", 
        R"doc(
Consumer class that simply stores the data

This class is able to keep spectra and chromatograms passed to it in memory
and the data can be accessed through getData()
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::MSDataStoringConsumer &>())
        .def("__copy__", [](const OpenMS::MSDataStoringConsumer& self) { return OpenMS::MSDataStoringConsumer(self); })
        .def("__deepcopy__", [](const OpenMS::MSDataStoringConsumer& self, nb::dict) { return OpenMS::MSDataStoringConsumer(self); }, "memo"_a)
        .def("setExperimentalSettings", [](OpenMS::MSDataStoringConsumer& self, const OpenMS::ExperimentalSettings& settings) { return self.setExperimentalSettings(settings); }, "settings"_a, "Sets experimental settings")
        .def("setExpectedSize", [](OpenMS::MSDataStoringConsumer& self, size_t s_size, size_t c_size) { return self.setExpectedSize(s_size, c_size); }, "s_size"_a, "c_size"_a, "Sets expected size")
        .def("consumeSpectrum", [](OpenMS::MSDataStoringConsumer& self, OpenMS::MSSpectrum& s) { return self.consumeSpectrum(s); }, "s"_a)
        .def("consumeChromatogram", [](OpenMS::MSDataStoringConsumer& self, OpenMS::MSChromatogram& c) { return self.consumeChromatogram(c); }, "c"_a)
        .def("getData", [](const OpenMS::MSDataStoringConsumer& self) -> OpenMS::MSExperiment { return self.getData(); })
        ;

    // -----------------------------------------------------------------------
    // MSPFile
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::MSPFile, OpenMS::DefaultParamHandler>(m, "MSPFile", "File adapter for MSP files (NIST spectra library)")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::MSPFile &>())
        .def("__copy__", [](const OpenMS::MSPFile& self) { return OpenMS::MSPFile(self); })
        .def("__deepcopy__", [](const OpenMS::MSPFile& self, nb::dict) { return OpenMS::MSPFile(self); }, "memo"_a)
        .def("load", [](OpenMS::MSPFile& self, const std::string& filename, OpenMS::PeptideIdentificationList& ids, OpenMS::MSExperiment& exp) { return self.load(filename, ids, exp); }, "filename"_a, "ids"_a, "exp"_a, 
            R"doc(
Loads a map from a MSPFile file

:param exp: PeakMap which contains the spectra after reading
:param filename: The filename of the experiment
:param ids: Output parameter which contains the peptide identifications from the spectra annotations
)doc")
        .def("load", [](OpenMS::MSPFile& self, const std::string& filename, OpenMS::AnnotatedMSRun& annot_exp) { return self.load(filename, annot_exp); }, "filename"_a, "annot_exp"_a, 
            R"doc(
Loads a map from a MSPFile file

:param filename: The filename of the experiment
:param annot_exp: AnnotatedMSRun which contains the spectra and the peptide identifications
  from the spectra annotations after reading
)doc")
        .def("store", [](const OpenMS::MSPFile& self, const std::string& filename, const OpenMS::AnnotatedMSRun& exp) { return self.store(filename, exp); }, "filename"_a, "exp"_a, "Stores a map in a MSPFile file")
        ;

    // -----------------------------------------------------------------------
    // MassDecompositionAlgorithm
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::MassDecompositionAlgorithm, OpenMS::DefaultParamHandler>(m, "MassDecompositionAlgorithm", 
        R"doc(
Mass decomposition algorithm, given a mass it suggests possible
compositions
)doc")
        .def(nb::init<>())
        .def("getDecompositions", [](OpenMS::MassDecompositionAlgorithm& self, double weight) { std::vector<OpenMS::MassDecomposition> decomps; self.getDecompositions(decomps, weight); return decomps; }, "weight"_a, "Returns the possible decompositions given the weight")
        ;

    // -----------------------------------------------------------------------
    // MetaboliteFeatureDeconvolution
    // -----------------------------------------------------------------------
    auto metabolitefeaturedeconvolution_class = nb::class_<OpenMS::MetaboliteFeatureDeconvolution, OpenMS::DefaultParamHandler>(m, "MetaboliteFeatureDeconvolution", 
        R"doc(
An algorithm to decharge small molecule features (i.e. as found by FeatureFinder)
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::MetaboliteFeatureDeconvolution &>())
        .def("__copy__", [](const OpenMS::MetaboliteFeatureDeconvolution& self) { return OpenMS::MetaboliteFeatureDeconvolution(self); })
        .def("__deepcopy__", [](const OpenMS::MetaboliteFeatureDeconvolution& self, nb::dict) { return OpenMS::MetaboliteFeatureDeconvolution(self); }, "memo"_a)
        .def("compute", [](OpenMS::MetaboliteFeatureDeconvolution& self, const OpenMS::FeatureMap& fm_in, OpenMS::FeatureMap& fm_out, OpenMS::ConsensusMap& cons_map, OpenMS::ConsensusMap& cons_map_p) { return self.compute(fm_in, fm_out, cons_map, cons_map_p); }, "fm_in"_a, "fm_out"_a, "cons_map"_a, "cons_map_p"_a, 
            R"doc(
Compute a zero-charge feature map from a set of charged features

Find putative ChargePairs, then score them and hand over to ILP

:param fm_in: Input feature-map
:param fm_out: Output feature-map (sorted by position and augmented with user params)
:param cons_map: Output of grouped features belonging to a charge group
:param cons_map_p: Output of paired features connected by an edge
)doc")
        ;
    nb::enum_<OpenMS::MetaboliteFeatureDeconvolution::CHARGEMODE>(metabolitefeaturedeconvolution_class, "CHARGEMODE",
        "Charge determination mode", nb::is_arithmetic())
        .value("QFROMFEATURE", OpenMS::MetaboliteFeatureDeconvolution::CHARGEMODE::QFROMFEATURE)
        .value("QHEURISTIC", OpenMS::MetaboliteFeatureDeconvolution::CHARGEMODE::QHEURISTIC)
        .value("QALL", OpenMS::MetaboliteFeatureDeconvolution::CHARGEMODE::QALL)
        ;

    // -----------------------------------------------------------------------
    // FeatureDeconvolution
    // -----------------------------------------------------------------------
    auto featuredeconvolution_class = nb::class_<OpenMS::FeatureDeconvolution, OpenMS::DefaultParamHandler>(m, "FeatureDeconvolution",
        "An algorithm to decharge features (i.e. as found by FeatureFinder)")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::FeatureDeconvolution &>())
        .def("__copy__", [](const OpenMS::FeatureDeconvolution& self) { return OpenMS::FeatureDeconvolution(self); })
        .def("__deepcopy__", [](const OpenMS::FeatureDeconvolution& self, nb::dict) { return OpenMS::FeatureDeconvolution(self); }, "memo"_a)
        .def("compute", [](OpenMS::FeatureDeconvolution& self, const OpenMS::FeatureMap& fm_in, OpenMS::FeatureMap& fm_out, OpenMS::ConsensusMap& cons_map, OpenMS::ConsensusMap& cons_map_p) { self.compute(fm_in, fm_out, cons_map, cons_map_p); }, "fm_in"_a, "fm_out"_a, "cons_map"_a, "cons_map_p"_a)
        ;
    nb::enum_<OpenMS::FeatureDeconvolution::CHARGEMODE>(featuredeconvolution_class, "CHARGEMODE",
        "Charge determination mode", nb::is_arithmetic())
        .value("QFROMFEATURE", OpenMS::FeatureDeconvolution::CHARGEMODE::QFROMFEATURE)
        .value("QHEURISTIC", OpenMS::FeatureDeconvolution::CHARGEMODE::QHEURISTIC)
        .value("QALL", OpenMS::FeatureDeconvolution::CHARGEMODE::QALL)
        ;

    // -----------------------------------------------------------------------
    // MultiplexDeltaMassesGenerator
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::MultiplexDeltaMassesGenerator, OpenMS::DefaultParamHandler>(m, "MultiplexDeltaMassesGenerator", 
        R"doc(
Generates the complete list of all possible mass shifts due to isotopic labelling

Isotopic labelling results in the shift of peptide masses.

For example in a Lys8/Arg10 SILAC labelled sample, some peptides (the ones with one
Arg in their sequence) will show a relative mass shift between light and heavy
partners of 10 Da. This class constructs the complete list of all possible mass
shifts that arise from isotopic labelling
)doc")
        .def(nb::init<>())
        .def(nb::init<std::string, int, std::map<std::string, double>>())
        .def(nb::init<const OpenMS::MultiplexDeltaMassesGenerator &>())
        .def("__copy__", [](const OpenMS::MultiplexDeltaMassesGenerator& self) { return OpenMS::MultiplexDeltaMassesGenerator(self); })
        .def("__deepcopy__", [](const OpenMS::MultiplexDeltaMassesGenerator& self, nb::dict) { return OpenMS::MultiplexDeltaMassesGenerator(self); }, "memo"_a)
        .def("generateKnockoutDeltaMasses", [](OpenMS::MultiplexDeltaMassesGenerator& self) { return self.generateKnockoutDeltaMasses(); })
        .def("getDeltaMassesList", [](const OpenMS::MultiplexDeltaMassesGenerator& self) -> std::vector<OpenMS::MultiplexDeltaMasses> { return self.getDeltaMassesList(); })
        .def("getLabelShort", [](OpenMS::MultiplexDeltaMassesGenerator& self, const std::string& label) { return self.getLabelShort(label); }, "label"_a)
        .def("getLabelLong", [](OpenMS::MultiplexDeltaMassesGenerator& self, const std::string& label) { return self.getLabelLong(label); }, "label"_a)
        ;

    // -----------------------------------------------------------------------
    // NLargest
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::NLargest, OpenMS::DefaultParamHandler>(m, "NLargest", 
        R"doc(
NLargest removes all but the n largest peaks
)doc")
        .def(nb::init<>())
        .def(nb::init<unsigned int>())
        .def(nb::init<const OpenMS::NLargest &>())
        .def("__copy__", [](const OpenMS::NLargest& self) { return OpenMS::NLargest(self); })
        .def("__deepcopy__", [](const OpenMS::NLargest& self, nb::dict) { return OpenMS::NLargest(self); }, "memo"_a)
        .def("filterPeakSpectrum", [](OpenMS::NLargest& self, OpenMS::MSSpectrum& spectrum) { return self.filterPeakSpectrum(spectrum); }, "spectrum"_a, "Keep only n-largest peaks in spectrum")
        .def("filterPeakMap", [](OpenMS::NLargest& self, OpenMS::MSExperiment& exp) { return self.filterPeakMap(exp); }, "exp"_a, "Keep only n-largest peaks in each spectrum of a peak map")
        ;

    // -----------------------------------------------------------------------
    // Normalizer
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::Normalizer, OpenMS::DefaultParamHandler>(m, "Normalizer", 
        R"doc(
Normalizes the peak intensities spectrum-wise
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::Normalizer &>())
        .def("__copy__", [](const OpenMS::Normalizer& self) { return OpenMS::Normalizer(self); })
        .def("__deepcopy__", [](const OpenMS::Normalizer& self, nb::dict) { return OpenMS::Normalizer(self); }, "memo"_a)
        .def("filterPeakSpectrum", [](const OpenMS::Normalizer& self, OpenMS::MSSpectrum& spectrum) { return self.filterPeakSpectrum(spectrum); }, "spectrum"_a, "Normalizes the peak spectrum")
        .def("filterPeakMap", [](const OpenMS::Normalizer& self, OpenMS::MSExperiment& exp) { return self.filterPeakMap(exp); }, "exp"_a, "Normalizes the peak map")
        ;

    // -----------------------------------------------------------------------
    // NucleicAcidSpectrumGenerator
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::NucleicAcidSpectrumGenerator, OpenMS::DefaultParamHandler>(m, "NucleicAcidSpectrumGenerator", 
        R"doc(
Generates theoretical spectra for nucleic acid sequences
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::NucleicAcidSpectrumGenerator &>())
        .def("__copy__", [](const OpenMS::NucleicAcidSpectrumGenerator& self) { return OpenMS::NucleicAcidSpectrumGenerator(self); })
        .def("__deepcopy__", [](const OpenMS::NucleicAcidSpectrumGenerator& self, nb::dict) { return OpenMS::NucleicAcidSpectrumGenerator(self); }, "memo"_a)
        .def("getSpectrum", [](const OpenMS::NucleicAcidSpectrumGenerator& self, const OpenMS::NASequence& oligo, int min_charge, int max_charge) { OpenMS::MSSpectrum spectrum; self.getSpectrum(spectrum, oligo, min_charge, max_charge); return spectrum; }, "oligo"_a, "min_charge"_a, "max_charge"_a, "Generates a spectrum for a peptide sequence, with the ion types that are set in the tool parameters. If precursor_charge is set to 0 max_charge + 1 will be used")
        ;

    // -----------------------------------------------------------------------
    // OpenMSBuildInfo
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::Internal::OpenMSBuildInfo>(m, "OpenMSBuildInfo", "OpenMS class OpenMSBuildInfo")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::Internal::OpenMSBuildInfo &>())
        .def("__copy__", [](const OpenMS::Internal::OpenMSBuildInfo& self) { return OpenMS::Internal::OpenMSBuildInfo(self); })
        .def("__deepcopy__", [](const OpenMS::Internal::OpenMSBuildInfo& self, nb::dict) { return OpenMS::Internal::OpenMSBuildInfo(self); }, "memo"_a)
        .def_static("isOpenMPEnabled", []() { return OpenMS::Internal::OpenMSBuildInfo::isOpenMPEnabled(); })
        .def_static("getBuildType", []() { return OpenMS::Internal::OpenMSBuildInfo::getBuildType(); })
        .def_static("getOpenMPMaxNumThreads", []() { return OpenMS::Internal::OpenMSBuildInfo::getOpenMPMaxNumThreads(); })
        .def_static("setOpenMPNumThreads", [](int num_threads) { return OpenMS::Internal::OpenMSBuildInfo::setOpenMPNumThreads(num_threads); }, "num_threads"_a)
        ;

    // -----------------------------------------------------------------------
    // OpenMSOSInfo
    // -----------------------------------------------------------------------
    auto openmsosinfo_class = nb::class_<OpenMS::Internal::OpenMSOSInfo>(m, "OpenMSOSInfo", "OpenMSOSInfo")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::Internal::OpenMSOSInfo &>())
        .def("__copy__", [](const OpenMS::Internal::OpenMSOSInfo& self) { return OpenMS::Internal::OpenMSOSInfo(self); })
        .def("__deepcopy__", [](const OpenMS::Internal::OpenMSOSInfo& self, nb::dict) { return OpenMS::Internal::OpenMSOSInfo(self); }, "memo"_a)
        .def("getOSAsString", [](const OpenMS::Internal::OpenMSOSInfo& self) { return self.getOSAsString(); })
        .def("getArchAsString", [](const OpenMS::Internal::OpenMSOSInfo& self) { return self.getArchAsString(); })
        .def("getOSVersionAsString", [](const OpenMS::Internal::OpenMSOSInfo& self) { return self.getOSVersionAsString(); })
        .def_static("getBinaryArchitecture", []() { return OpenMS::Internal::OpenMSOSInfo::getBinaryArchitecture(); })
        .def_static("getOSInfo", []() { return OpenMS::Internal::OpenMSOSInfo::getOSInfo(); })
        ;
    // OpenMS_OS enum nested under OpenMSOSInfo
    nb::enum_<OpenMS::Internal::OpenMS_OS>(openmsosinfo_class, "OpenMS_OS", nb::is_arithmetic())
        .value("OS_UNKNOWN", OpenMS::Internal::OpenMS_OS::OS_UNKNOWN)
        .value("OS_MACOS", OpenMS::Internal::OpenMS_OS::OS_MACOS)
        .value("OS_WINDOWS", OpenMS::Internal::OpenMS_OS::OS_WINDOWS)
        .value("OS_LINUX", OpenMS::Internal::OpenMS_OS::OS_LINUX)
        .value("SIZE_OF_OPENMS_OS", OpenMS::Internal::OpenMS_OS::SIZE_OF_OPENMS_OS)
        ;
    // OpenMS_Architecture enum nested under OpenMSOSInfo
    nb::enum_<OpenMS::Internal::OpenMS_Architecture>(openmsosinfo_class, "OpenMS_Architecture", nb::is_arithmetic())
        .value("ARCH_UNKNOWN", OpenMS::Internal::OpenMS_Architecture::ARCH_UNKNOWN)
        .value("ARCH_32BIT", OpenMS::Internal::OpenMS_Architecture::ARCH_32BIT)
        .value("ARCH_64BIT", OpenMS::Internal::OpenMS_Architecture::ARCH_64BIT)
        .value("SIZE_OF_OPENMS_ARCHITECTURE", OpenMS::Internal::OpenMS_Architecture::SIZE_OF_OPENMS_ARCHITECTURE)
        ;

    // -----------------------------------------------------------------------
    // PeakIntegrator
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::PeakIntegrator, OpenMS::DefaultParamHandler>(m, "PeakIntegrator", 
        R"doc(
Compute the area, background and shape metrics of a peak

The area computation is performed in integratePeak() and it supports
integration by simple sum of the intensity, integration by Simpson's rule
implementations for an odd number of unequally spaced points or integration
by the trapezoid rule

The background computation is performed in estimateBackground() and it
supports three different approaches to baseline correction, namely
computing a rectangular shape under the peak based on the minimum value of
the peak borders (vertical_division_min), a rectangular shape based on the
maximum value of the beak borders (vertical_division_max) or a trapezoidal
shape based on a straight line between the peak borders (base_to_base)

Peak shape metrics are computed in calculatePeakShapeMetrics() and multiple
metrics are supported

The containers supported by the methods are MSChromatogram and MSSpectrum
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::PeakIntegrator &>())
        .def("__copy__", [](const OpenMS::PeakIntegrator& self) { return OpenMS::PeakIntegrator(self); })
        .def("__deepcopy__", [](const OpenMS::PeakIntegrator& self, nb::dict) { return OpenMS::PeakIntegrator(self); }, "memo"_a)
        .def("integratePeak", [](const OpenMS::PeakIntegrator& self, const OpenMS::MSChromatogram& chromatogram, double left, double right) { return self.integratePeak(chromatogram, left, right); }, "chromatogram"_a, "left"_a, "right"_a)
        .def("integratePeak", [](const OpenMS::PeakIntegrator& self, const OpenMS::MSSpectrum& spectrum, double left, double right) { return self.integratePeak(spectrum, left, right); }, "spectrum"_a, "left"_a, "right"_a)
        .def("estimateBackground", [](const OpenMS::PeakIntegrator& self, const OpenMS::MSChromatogram& chromatogram, double left, double right, double peak_apex_pos) { return self.estimateBackground(chromatogram, left, right, peak_apex_pos); }, "chromatogram"_a, "left"_a, "right"_a, "peak_apex_pos"_a)
        .def("estimateBackground", [](const OpenMS::PeakIntegrator& self, const OpenMS::MSSpectrum& spectrum, double left, double right, double peak_apex_pos) { return self.estimateBackground(spectrum, left, right, peak_apex_pos); }, "spectrum"_a, "left"_a, "right"_a, "peak_apex_pos"_a)
        .def("calculatePeakShapeMetrics", [](const OpenMS::PeakIntegrator& self, const OpenMS::MSChromatogram& chromatogram, double left, double right, double peak_height, double peak_apex_pos) { return self.calculatePeakShapeMetrics(chromatogram, left, right, peak_height, peak_apex_pos); }, "chromatogram"_a, "left"_a, "right"_a, "peak_height"_a, "peak_apex_pos"_a)
        .def("calculatePeakShapeMetrics", [](const OpenMS::PeakIntegrator& self, const OpenMS::MSSpectrum& spectrum, double left, double right, double peak_height, double peak_apex_pos) { return self.calculatePeakShapeMetrics(spectrum, left, right, peak_height, peak_apex_pos); }, "spectrum"_a, "left"_a, "right"_a, "peak_height"_a, "peak_apex_pos"_a)

        .def("integratePeak", [](OpenMS::PeakIntegrator& self, const OpenMS::MSChromatogram& chrom, double left, double right) {
            return self.integratePeak(chrom, left, right);
        }, "chromatogram"_a, "left"_a, "right"_a, "Integrate peak in chromatogram")

        .def("integratePeak", [](OpenMS::PeakIntegrator& self, const OpenMS::MSSpectrum& spec, double left, double right) {
            return self.integratePeak(spec, left, right);
        }, "spectrum"_a, "left"_a, "right"_a, "Integrate peak in spectrum")

        .def("estimateBackground", [](OpenMS::PeakIntegrator& self, const OpenMS::MSChromatogram& chrom, double left, double right, double apex) {
            return self.estimateBackground(chrom, left, right, apex);
        }, "chromatogram"_a, "left"_a, "right"_a, "peak_apex_pos"_a, "Estimate background in chromatogram")

        .def("calculatePeakShapeMetrics", [](OpenMS::PeakIntegrator& self, const OpenMS::MSChromatogram& chrom, double left, double right, double height, double apex) {
            return self.calculatePeakShapeMetrics(chrom, left, right, height, apex);
        }, "chromatogram"_a, "left"_a, "right"_a, "peak_height"_a, "peak_apex_pos"_a, "Calculate peak shape metrics")
        .def("getDefaultParameters", [](OpenMS::PeakIntegrator& self) { OpenMS::Param params; self.getDefaultParameters(params); return params; }, "Returns default parameters")
        ;

    // -----------------------------------------------------------------------
    // PeakPickerChromatogram
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::PeakPickerChromatogram, OpenMS::DefaultParamHandler>(m, "PeakPickerChromatogram", 
        R"doc(
The PeakPickerChromatogram finds peaks a single chromatogram

It uses the PeakPickerHiRes internally to find interesting seed candidates.
These candidates are then expanded and a right/left border of the peak is
searched
Additionally, overlapping peaks can be removed
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::PeakPickerChromatogram &>())
        .def("__copy__", [](const OpenMS::PeakPickerChromatogram& self) { return OpenMS::PeakPickerChromatogram(self); })
        .def("__deepcopy__", [](const OpenMS::PeakPickerChromatogram& self, nb::dict) { return OpenMS::PeakPickerChromatogram(self); }, "memo"_a)
        .def("pickChromatogram", [](OpenMS::PeakPickerChromatogram& self, const OpenMS::MSChromatogram& chromatogram, OpenMS::MSChromatogram& picked_chrom) { return self.pickChromatogram(chromatogram, picked_chrom); }, "chromatogram"_a, "picked_chrom"_a, 
            R"doc(
Finds peaks in a single chromatogram and annotates left/right borders

It uses a modified algorithm of the PeakPickerHiRes

This function will return a picked chromatogram
)doc")
        .def("pickChromatogram", [](OpenMS::PeakPickerChromatogram& self, const OpenMS::MSChromatogram& chromatogram, OpenMS::MSChromatogram& picked_chrom, OpenMS::MSChromatogram& smoothed_chrom) { return self.pickChromatogram(chromatogram, picked_chrom, smoothed_chrom); }, "chromatogram"_a, "picked_chrom"_a, "smoothed_chrom"_a, 
            R"doc(
Finds peaks in a single chromatogram and annotates left/right borders

It uses a modified algorithm of the PeakPickerHiRes

This function will return a picked chromatogram
)doc")
        ;

    // -----------------------------------------------------------------------
    // PeakPickerIM
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::PeakPickerIM, OpenMS::DefaultParamHandler>(m, "PeakPickerIM", "Peak picking algorithm for ion mobility data")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::PeakPickerIM &>())
        .def("__copy__", [](const OpenMS::PeakPickerIM& self) { return OpenMS::PeakPickerIM(self); })
        .def("__deepcopy__", [](const OpenMS::PeakPickerIM& self, nb::dict) { return OpenMS::PeakPickerIM(self); }, "memo"_a)
        .def("pickIMTraces", [](OpenMS::PeakPickerIM& self, OpenMS::MSSpectrum& spectrum) { return self.pickIMTraces(spectrum); }, "spectrum"_a, "Use trace detection for IM peak picking.")
        .def("pickIMCluster", [](const OpenMS::PeakPickerIM& self, OpenMS::MSSpectrum& spec) { return self.pickIMCluster(spec); }, "spec"_a, "Use clustering for IM peak picking.")
        .def("pickIMElutionProfiles", [](const OpenMS::PeakPickerIM& self, OpenMS::MSSpectrum& input) { return self.pickIMElutionProfiles(input); }, "input"_a, "Use elution profile detection for IM peak picking.")
        ;

    // -----------------------------------------------------------------------
    // PeptideAndProteinQuant
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::PeptideAndProteinQuant, OpenMS::DefaultParamHandler>(m, "PeptideAndProteinQuant", 
        R"doc(
Helper class for peptide and protein quantification based on feature
data annotated with IDs
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::PeptideAndProteinQuant &>())
        .def("__copy__", [](const OpenMS::PeptideAndProteinQuant& self) { return OpenMS::PeptideAndProteinQuant(self); })
        .def("__deepcopy__", [](const OpenMS::PeptideAndProteinQuant& self, nb::dict) { return OpenMS::PeptideAndProteinQuant(self); }, "memo"_a)
        .def("readQuantData", [](OpenMS::PeptideAndProteinQuant& self, OpenMS::FeatureMap& features, const OpenMS::ExperimentalDesign& ed) { self.readQuantData(features, ed); }, "features"_a, "ed"_a,
            "Read quantitative data from a feature map")
        .def("readQuantData", [](OpenMS::PeptideAndProteinQuant& self, OpenMS::ConsensusMap& consensus, const OpenMS::ExperimentalDesign& ed) { self.readQuantData(consensus, ed); }, "consensus"_a, "ed"_a,
            "Read quantitative data from a consensus map")
        .def("quantifyPeptides", [](OpenMS::PeptideAndProteinQuant& self, const OpenMS::PeptideIdentificationList& peptides) { self.quantifyPeptides(peptides); },
            "peptides"_a = OpenMS::PeptideIdentificationList(),
            R"doc(
Compute peptide abundances.
Quantitative data must first be read via readQuantData().
Optional peptide-level protein inference information can be supplied via peptides.
)doc")
        .def("quantifyProteins", [](OpenMS::PeptideAndProteinQuant& self, const OpenMS::ProteinIdentification& proteins) { self.quantifyProteins(proteins); },
            "proteins"_a = OpenMS::ProteinIdentification(),
            R"doc(
Compute protein abundances.
Peptide abundances must be computed first with quantifyPeptides().
Optional protein inference information can be supplied via proteins.
)doc")
        .def("getStatistics", [](OpenMS::PeptideAndProteinQuant& self) -> OpenMS::PeptideAndProteinQuant::Statistics { return self.getStatistics(); },
            "Get summary statistics on quantification")
        .def("getPeptideResults", [](OpenMS::PeptideAndProteinQuant& self) { return self.getPeptideResults(); },
            "Get peptide abundance results as a dict mapping AASequence to PeptideData")
        .def("getProteinResults", [](OpenMS::PeptideAndProteinQuant& self) { return self.getProteinResults(); },
            "Get protein abundance results as a dict mapping protein accession (str) to ProteinData")
        ;

    // -----------------------------------------------------------------------
    // PosteriorErrorProbabilityModel
    // -----------------------------------------------------------------------
    auto pep_model_class = nb::class_<OpenMS::Math::PosteriorErrorProbabilityModel, OpenMS::DefaultParamHandler>(m, "PosteriorErrorProbabilityModel",
        R"doc(
Estimates posterior error probabilities (PEPs) of peptide-spectrum matches from search engine scores:
with an (unsupervised) mixture model of a Gumbel (or Gauss) and a Gauss distribution, or using
target/decoy information (non-parametric target-decoy estimate, see fitTargetDecoy)
)doc")
        .def(nb::init<>())
        .def("fitTargetDecoy", [](OpenMS::Math::PosteriorErrorProbabilityModel& self, const std::vector<double>& target_scores, const std::vector<double>& decoy_scores, const std::string& outlier_handling) { return self.fitTargetDecoy(target_scores, decoy_scores, outlier_handling); }, "target_scores"_a, "decoy_scores"_a, "outlier_handling"_a,
            R"doc(
Estimates the PEP model from scores of target and decoy PSMs (higher scores must be better; one top hit per spectrum,
search against a concatenated target+decoy database). With at least one decoy, the non-parametric target-decoy
estimate is used; without decoys (or with decoy_handling 'ignore'), the mixture model.
computeProbability can be used afterwards.

:param target_scores: Scores of target PSMs
:param decoy_scores: Scores of decoy PSMs
:param outlier_handling: Outlier handling strategy (only used for the mixture model)
:return: True if a model could be estimated
)doc")
        .def("getModelType", [](const OpenMS::Math::PosteriorErrorProbabilityModel& self) { return self.getModelType(); }, "Returns the kind of model estimated by the last fit")
        .def_static("modelTypeToString", [](OpenMS::Math::PosteriorErrorProbabilityModel::ModelType type) { return OpenMS::Math::PosteriorErrorProbabilityModel::modelTypeToString(type); }, "type"_a, "Human-readable name of a ModelType")
        .def("getTargetDecoyIncorrectFraction", [](const OpenMS::Math::PosteriorErrorProbabilityModel& self) { return self.getTargetDecoyIncorrectFraction(); }, "Returns the target-decoy estimate of the fraction of incorrect targets (#decoys / #targets / decoy_ratio) of the last call to fitTargetDecoy, or -1")
        .def("hasCalibrationWarning", [](const OpenMS::Math::PosteriorErrorProbabilityModel& self) { return self.hasCalibrationWarning(); }, "Returns True if the last call to fitTargetDecoy found targets not scoring better than decoys (AUC <= 0.5), or significantly too few decoys among the lowest-scoring PSMs (one-sided binomial test, PEP below 0.8 there), i.e. the target-decoy assumptions are violated at low scores and the PEPs stay well below 1 (only checked with enough decoys and decoy_handling auto)")
        .def("getTargetDecoyAUC", [](const OpenMS::Math::PosteriorErrorProbabilityModel& self) { return self.getTargetDecoyAUC(); }, "Returns the area under the ROC curve of target vs. decoy PSMs of the last call to fitTargetDecoy (0.5 or below: targets do not score better than decoys), or -1")
        .def("getIsotonicPEPCurve", [](const OpenMS::Math::PosteriorErrorProbabilityModel& self) { return self.getIsotonicPEPCurve(); }, "Returns the PEP curve of the non-parametric target-decoy estimate as list of (score, PEP) tuples, sorted by score")
        .def("getIncorrectlyAssignedGumbelFitResult", [](const OpenMS::Math::PosteriorErrorProbabilityModel& self) { auto r = self.getIncorrectlyAssignedGumbelFitResult(); return nb::make_tuple(r.a, r.b); }, "Returns the location and scale of the Gumbel distribution of incorrectly assigned sequences as tuple (a, b)")
        .def("fit", [](OpenMS::Math::PosteriorErrorProbabilityModel& self, std::vector<double> search_engine_scores, const std::string& outlier_handling) { bool result = self.fit(search_engine_scores, outlier_handling); return nb::make_tuple(result, search_engine_scores); }, "search_engine_scores"_a, "outlier_handling"_a,
            R"doc(
Fits the distributions to the data points(search_engine_scores). Estimated parameters for the distributions are saved in member variables.
computeProbability can be used afterwards.

:param search_engine_scores: A vector which holds the data points
:return: Tuple of (success, sorted_scores). Note: scores are sorted from smallest to biggest value
)doc")
        .def("fit", [](OpenMS::Math::PosteriorErrorProbabilityModel& self, std::vector<double> search_engine_scores, std::vector<double> probabilities, const std::string& outlier_handling) { bool result = self.fit(search_engine_scores, probabilities, outlier_handling); return nb::make_tuple(result, search_engine_scores, probabilities); }, "search_engine_scores"_a, "probabilities"_a, "outlier_handling"_a,
            R"doc(
Fits the distributions to the data points(search_engine_scores) and computes the probabilities. Estimated parameters for the distributions are saved in member variables
computeProbability can be used afterwards
Fits a Gumbel (or Gauss, parameter incorrectly_assigned) and a Gauss distribution with the EM algorithm; the same distributions give the probabilities.
With fewer than min_mixture_scores scores (default 35), no model is fitted

:param search_engine_scores: A vector which holds the data points
:param probabilities: Output vector for computed probabilities
:param outlier_handling: Outlier handling strategy
:return: Tuple of (success, sorted_scores, probabilities). success is `true` if algorithm has run through
)doc")
        .def("fillDensities", [](OpenMS::Math::PosteriorErrorProbabilityModel& self, const std::vector<double>& x_scores) { std::vector<double> incorrect_density; std::vector<double> correct_density; self.fillDensities(x_scores, incorrect_density, correct_density); return nb::make_tuple(incorrect_density, correct_density); }, "x_scores"_a, "Writes the distributions densities into the two vectors for a set of scores. Incorrect_densities represent the incorrectly assigned sequences")
        .def("fillLogDensities", [](OpenMS::Math::PosteriorErrorProbabilityModel& self, const std::vector<double>& x_scores) { std::vector<double> incorrect_density; std::vector<double> correct_density; self.fillLogDensities(x_scores, incorrect_density, correct_density); return nb::make_tuple(incorrect_density, correct_density); }, "x_scores"_a, "Writes the log distributions densities into the two vectors for a set of scores. Incorrect_densities represent the incorrectly assigned sequences")
        .def("computeLogLikelihood", [](const OpenMS::Math::PosteriorErrorProbabilityModel& self, const std::vector<double>& incorrect_density, const std::vector<double>& correct_density) { return self.computeLogLikelihood(incorrect_density, correct_density); }, "incorrect_density"_a, "correct_density"_a, "Computes the Maximum Likelihood with a log-likelihood function")
        .def("pos_neg_mean_weighted_posteriors", [](OpenMS::Math::PosteriorErrorProbabilityModel& self, const std::vector<double>& x_scores, const std::vector<double>& incorrect_posteriors) { return self.pos_neg_mean_weighted_posteriors(x_scores, incorrect_posteriors); }, "x_scores"_a, "incorrect_posteriors"_a)
        .def("getCorrectlyAssignedFitResult", [](const OpenMS::Math::PosteriorErrorProbabilityModel& self) { return self.getCorrectlyAssignedFitResult(); }, "Returns estimated parameters for correctly assigned sequences. Fit should be used before")
        .def("getIncorrectlyAssignedFitResult", [](const OpenMS::Math::PosteriorErrorProbabilityModel& self) { return self.getIncorrectlyAssignedFitResult(); }, "Returns estimated parameters for correctly assigned sequences. Fit should be used before")
        .def("getNegativePrior", [](const OpenMS::Math::PosteriorErrorProbabilityModel& self) { return self.getNegativePrior(); }, "Returns the estimated negative prior probability")
        .def("computeProbability", [](const OpenMS::Math::PosteriorErrorProbabilityModel& self, double score) { return self.computeProbability(score); }, "score"_a, "Returns the computed posterior error probability for a given score")
        .def("computeDecoyProbability", [](const OpenMS::Math::PosteriorErrorProbabilityModel& self, double score) { return self.computeDecoyProbability(score); }, "score"_a, "Returns the posterior error probability of a decoy PSM with the given score: for the target-decoy estimate, the PEP the decoy would get as a target (label swap), so that decoys and incorrect targets are exchangeable; for the mixture model, the same as computeProbability")
        .def("initPlots", [](OpenMS::Math::PosteriorErrorProbabilityModel& self, std::vector<double> x_scores) { auto text_file = self.initPlots(x_scores); return nb::make_tuple(text_file, x_scores); }, "x_scores"_a, "Initializes the plots. Returns (TextFile, sorted_scores)")
        .def("getGumbelGnuplotFormula", [](const OpenMS::Math::PosteriorErrorProbabilityModel& self, const OpenMS::Math::GaussFitter::GaussFitResult& params) { return self.getGumbelGnuplotFormula(params); }, "params"_a, "Returns the gnuplot formula of the fitted gumbel distribution")
        .def("getGaussGnuplotFormula", [](const OpenMS::Math::PosteriorErrorProbabilityModel& self, const OpenMS::Math::GaussFitter::GaussFitResult& params) { return self.getGaussGnuplotFormula(params); }, "params"_a, "Returns the gnuplot formula of the fitted gauss distribution")
        .def("getBothGnuplotFormula", [](const OpenMS::Math::PosteriorErrorProbabilityModel& self, const OpenMS::Math::GaussFitter::GaussFitResult& incorrect, const OpenMS::Math::GaussFitter::GaussFitResult& correct) { return self.getBothGnuplotFormula(incorrect, correct); }, "incorrect"_a, "correct"_a, "Returns the gnuplot formula of the fitted mixture distribution")
        .def("plotTargetDecoyEstimation", [](OpenMS::Math::PosteriorErrorProbabilityModel& self, std::vector<double> target, std::vector<double> decoy) { self.plotTargetDecoyEstimation(target, decoy); }, "target"_a, "decoy"_a, "Plots the estimated distribution against target and decoy hits")
        .def("getSmallestScore", [](const OpenMS::Math::PosteriorErrorProbabilityModel& self) { return self.getSmallestScore(); }, "Returns the smallest score used in the last fit")
        .def("tryGnuplot", [](OpenMS::Math::PosteriorErrorProbabilityModel& self, const std::string& gp_file) { return self.tryGnuplot(gp_file); }, "gp_file"_a)
        ;
    // ModelType enum nested under PosteriorErrorProbabilityModel
    nb::enum_<OpenMS::Math::PosteriorErrorProbabilityModel::ModelType>(pep_model_class, "ModelType", "Kind of model estimated by the last fit")
        .value("NONE", OpenMS::Math::PosteriorErrorProbabilityModel::ModelType::NONE)
        .value("MIXTURE", OpenMS::Math::PosteriorErrorProbabilityModel::ModelType::MIXTURE)
        .value("TARGET_DECOY_ISOTONIC", OpenMS::Math::PosteriorErrorProbabilityModel::ModelType::TARGET_DECOY_ISOTONIC)
        ;

    // -----------------------------------------------------------------------
    // ProgressLogger
    // -----------------------------------------------------------------------
    auto progresslogger_class = nb::class_<OpenMS::ProgressLogger>(m, "ProgressLogger", 
        R"doc(
Base class for all classes that want to report their progress

Per default the progress log is disabled. Use setLogType to enable it

Use startProgress, setProgress and endProgress for the actual logging
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::ProgressLogger &>())
        .def("__copy__", [](const OpenMS::ProgressLogger& self) { return OpenMS::ProgressLogger(self); })
        .def("__deepcopy__", [](const OpenMS::ProgressLogger& self, nb::dict) { return OpenMS::ProgressLogger(self); }, "memo"_a)
        .def("setLogType", [](const OpenMS::ProgressLogger& self, OpenMS::ProgressLogger::LogType type) { return self.setLogType(type); }, "type"_a, "Sets the progress log that should be used. The default type is NONE!")
        .def("getLogType", [](const OpenMS::ProgressLogger& self) { return self.getLogType(); }, "Returns the type of progress log being used")
        .def("startProgress", [](const OpenMS::ProgressLogger& self, long begin, long end, const std::string& label) { return self.startProgress(begin, end, label); }, "begin"_a, "end"_a, "label"_a)
        .def("setProgress", [](const OpenMS::ProgressLogger& self, long value) { return self.setProgress(value); }, "value"_a, "Sets the current progress")
        .def("endProgress", [](const OpenMS::ProgressLogger& self, size_t bytes_processed) { return self.endProgress(bytes_processed); }, "bytes_processed"_a = 0, "Ends the progress display")
        .def("nextProgress", [](const OpenMS::ProgressLogger& self) { return self.nextProgress(); }, "Increment progress by 1 (according to range begin-end)")
        ;
    // LogType enum nested under ProgressLogger
    nb::enum_<OpenMS::ProgressLogger::LogType>(progresslogger_class, "LogType", "Enum for progress logging output type", nb::is_arithmetic())
        .value("CMD", OpenMS::ProgressLogger::LogType::CMD)
        .value("GUI", OpenMS::ProgressLogger::LogType::GUI)
        .value("NONE", OpenMS::ProgressLogger::LogType::NONE)

        .export_values();

    // -----------------------------------------------------------------------
    // AccurateMassSearchEngine
    // -----------------------------------------------------------------------
    auto accuratemasssearchengine_class = nb::class_<OpenMS::AccurateMassSearchEngine, OpenMS::DefaultParamHandler>(m, "AccurateMassSearchEngine", 
        R"doc(
An algorithm to search for exact mass matches from a spectrum against
a database (e.g. HMDB)
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::AccurateMassSearchEngine &>())
        .def("__copy__", [](const OpenMS::AccurateMassSearchEngine& self) { return OpenMS::AccurateMassSearchEngine(self); })
        .def("__deepcopy__", [](const OpenMS::AccurateMassSearchEngine& self, nb::dict) { return OpenMS::AccurateMassSearchEngine(self); }, "memo"_a)
        .def("queryByMZ", [](const OpenMS::AccurateMassSearchEngine& self, const double& observed_mz, const int& observed_charge, const std::string& ion_mode, const OpenMS::EmpiricalFormula& observed_adduct) { std::vector<OpenMS::AccurateMassSearchResult> results; self.queryByMZ(observed_mz, observed_charge, ion_mode, results, observed_adduct); return results; }, "observed_mz"_a, "observed_charge"_a, "ion_mode"_a, "observed_adduct"_a)
        .def("queryByFeature", [](const OpenMS::AccurateMassSearchEngine& self, const OpenMS::Feature& feature, const size_t& feature_index, const std::string& ion_mode) { std::vector<OpenMS::AccurateMassSearchResult> results; self.queryByFeature(feature, feature_index, ion_mode, results); return results; }, "feature"_a, "feature_index"_a, "ion_mode"_a)
        .def("queryByConsensusFeature", [](const OpenMS::AccurateMassSearchEngine& self, const OpenMS::ConsensusFeature& cfeat, const size_t& cf_index, const size_t& number_of_maps, const std::string& ion_mode) { std::vector<OpenMS::AccurateMassSearchResult> results; self.queryByConsensusFeature(cfeat, cf_index, number_of_maps, ion_mode, results); return results; }, "cfeat"_a, "cf_index"_a, "number_of_maps"_a, "ion_mode"_a)
        .def("run", [](const OpenMS::AccurateMassSearchEngine& self, OpenMS::FeatureMap& p0, OpenMS::MzTab& p1) { return self.run(p0, p1); }, "fmap"_a, "mztab_out"_a)
        .def("run", [](const OpenMS::AccurateMassSearchEngine& self, OpenMS::FeatureMap& p0, OpenMS::MzTabM& p1) { return self.run(p0, p1); }, "fmap"_a, "mztab_out"_a)
        .def("run", [](const OpenMS::AccurateMassSearchEngine& self, OpenMS::ConsensusMap& p0, OpenMS::MzTab& p1) { return self.run(p0, p1); }, "cmap"_a, "mztab_out"_a)
        .def("init", [](OpenMS::AccurateMassSearchEngine& self) { return self.init(); })
        ;
    def_ProgressLogger<OpenMS::AccurateMassSearchEngine>(accuratemasssearchengine_class);

    // -----------------------------------------------------------------------
    // AverageLinkage
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::AverageLinkage, OpenMS::ProgressLogger>(m, "AverageLinkage", "AverageLinkage ClusterMethod")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::AverageLinkage &>())
        .def("__copy__", [](const OpenMS::AverageLinkage& self) { return OpenMS::AverageLinkage(self); })
        .def("__deepcopy__", [](const OpenMS::AverageLinkage& self, nb::dict) { return OpenMS::AverageLinkage(self); }, "memo"_a)
        ;

    // -----------------------------------------------------------------------
    // BaseGroupFinder
    // -----------------------------------------------------------------------
    auto basegroupfinder_class = nb::class_<OpenMS::BaseGroupFinder, OpenMS::DefaultParamHandler>(m, "BaseGroupFinder", 
        R"doc(
The base class of all element group finding algorithms
)doc")
        ;
    def_ProgressLogger<OpenMS::BaseGroupFinder>(basegroupfinder_class);

    // -----------------------------------------------------------------------
    // BasicProteinInferenceAlgorithm
    // -----------------------------------------------------------------------
    auto basicproteininferencealgorithm_class = nb::class_<OpenMS::BasicProteinInferenceAlgorithm, OpenMS::DefaultParamHandler>(m, "BasicProteinInferenceAlgorithm", 
        R"doc(
Algorithm class that implements simple protein inference by aggregation of peptide scores.

It has multiple parameter options like the aggregation method, when to distinguish peptidoforms,
and if you want to use shared peptides ("use_shared_peptides").
First, the best PSM per spectrum is used, then only the best PSM per peptidoform is aggregated.
Peptidoforms can optionally be distinguished via the treat_X_separate parameters:

- Modifications (modified sequence string)
- Charge states

The algorithm assumes posteriors or posterior error probabilities and converts to posteriors initially.
Possible aggregation methods that can be set via the parameter "aggregation_method" are:

- "best" (default)
- "sum"
- "product" (ignoring zeroes)

Annotation of the number of peptides used for aggregation can be disabled (see parameters).
Supports multiple runs but goes through them one by one iterating over the full PeptideIdentification vector.
Warning: Does not "link" the peptides to the resulting protein run. If you wish to do that you have to do
it manually.

Usage:

.. code-block:: python

  from pyopenms import *
  from urllib.request import urlretrieve
  urlretrieve("https://raw.githubusercontent.com/OpenMS/OpenMS/develop/src/tests/class_tests/openms/data/newMergerTest_out.idXML", "BasicProteinInference_test.idXML")
  proteins = []
  peptides = []
  idf = IdXMLFile()
  idf.load("BasicProteinInference_test.idXML", proteins, peptides);
  bpia = BasicProteinInferenceAlgorithm()
  p = bpia.getParameters();
  p.setValue("min_peptides_per_protein", 0);
  bpia.setParameters(p);
  bpia.run(peptides, proteins);
  #
  hits = proteins[0].getHits()
  print(hits[0].getScore()) # 0.6
  print(hits[5].getScore()) # 0.9
  print(hits[0].getMetaValue("nr_found_peptides")) # 1
  print(hits[3].getMetaValue("nr_found_peptides")) # 2
)doc")
        .def(nb::init<>())
        .def("run", [](const OpenMS::BasicProteinInferenceAlgorithm& self, OpenMS::PeptideIdentificationList& pep_ids, std::vector<OpenMS::ProteinIdentification> prot_ids) {
            self.run(pep_ids, prot_ids);
            return prot_ids;
        }, "pep_ids"_a, "prot_ids"_a, 
            R"doc(
Performs basic aggregation-based inference per ProteinIdentification run. See class help.

:param pep_ids: Vector of peptide identifications
:param prot_ids: Vector of protein identification runs. Scores will be overwritten and groups added.
:return: Writes its results into prot_ids
)doc")
        .def("run", [](const OpenMS::BasicProteinInferenceAlgorithm& self, OpenMS::PeptideIdentificationList& pep_ids, OpenMS::ProteinIdentification& prot_id) { return self.run(pep_ids, prot_id); }, "pep_ids"_a, "prot_id"_a, 
            R"doc(
Performs basic aggregation-based inference on single ProteinIdentification run. See class help.

:param pep_ids: Vector of peptide identifications
:param prot_id: ProteinIdentification run with possible proteins. Scores will be overwritten and groups added.
:return: Writes its results into prot_ids
)doc")
        .def("run", [](const OpenMS::BasicProteinInferenceAlgorithm& self, OpenMS::ConsensusMap& cmap, bool include_unassigned) { self.run(cmap, include_unassigned); }, "cmap"_a, "include_unassigned"_a,
            R"doc(
Performs basic aggregation-based inference over the identifications of a consensus map, as identification data.

The identifications must be in one protein run (merge runs first, see ConsensusMapMergerAlgorithm.mergeAllIDRuns).

:param cmap: Consensus map with the identifications; its inference result holds the scored proteins
:param include_unassigned: Whether to also use the unassigned identifications
)doc")
        ;
    def_ProgressLogger<OpenMS::BasicProteinInferenceAlgorithm>(basicproteininferencealgorithm_class);
    // AggregationMethod enum nested under BasicProteinInferenceAlgorithm
    nb::enum_<OpenMS::BasicProteinInferenceAlgorithm::AggregationMethod>(basicproteininferencealgorithm_class, "AggregationMethod", nb::is_arithmetic())
        .value("PROD", OpenMS::BasicProteinInferenceAlgorithm::AggregationMethod::PROD)
        .value("SUM", OpenMS::BasicProteinInferenceAlgorithm::AggregationMethod::SUM)
        .value("BEST", OpenMS::BasicProteinInferenceAlgorithm::AggregationMethod::BEST)
        .export_values();

    // -----------------------------------------------------------------------
    // BayesianProteinInferenceAlgorithm
    // -----------------------------------------------------------------------
    auto bayesianproteininferencealgorithm_class = nb::class_<OpenMS::BayesianProteinInferenceAlgorithm, OpenMS::DefaultParamHandler>(m, "BayesianProteinInferenceAlgorithm", 
        R"doc(
Performs a Bayesian protein inference on Protein/Peptide identifications or ConsensusMap.

- Filters for best n PSMs per spectrum.
- Calculates and filters for best peptide per spectrum.
- Builds a k-partite graph from the structures.
- Finds and splits into connected components by DFS
- Extends the graph by adding layers from indist. protein groups, peptides with the same parents and optionally
  some additional layers (peptide sequence, charge, replicate -> extended model = experimental)
- Builds a factor graph representation of a Bayesian network using the Evergreen library
  See model param section. It is based on the Fido noisy-OR model with an option for
  regularizing the number of proteins per peptide.
- Performs loopy belief propagation on the graph and queries protein, protein group and/or peptide posteriors
  See loopy_belief_propagation param section.
- Learns best parameters via grid search if the parameters were not given in the param section.
- Writes posteriors to peptides and/or proteins and adds indistinguishable protein groups to the underlying
  data structures.
- Can make use of OpenMP to parallelize over connected components.

Usage:

.. code-block:: python

  from pyopenms import *
  from urllib.request import urlretrieve
  urlretrieve("https://raw.githubusercontent.com/OpenMS/OpenMS/develop/src/tests/class_tests/openms/data/BayesianProteinInference_test.idXML", "BayesianProteinInference_test.idXML")
  proteins = []
  peptides = []
  idf = IdXMLFile()
  idf.load("BayesianProteinInference_test.idXML", proteins, peptides)
  bpia = BayesianProteinInferenceAlgorithm()
  p = bpia.getParameters()
  p.setValue("update_PSM_probabilities", "false")
  bpia.setParameters(p)
  bpia.inferPosteriorProbabilities(proteins, peptides)
  #
  print(len(peptides)) # 9
  print(peptides[0].getHits()[0].getScore()) # 0.6
  print(proteins[0].getHits()[0].getScore()) # 0.624641
  print(proteins[0].getHits()[1].getScore()) # 0.648346
)doc")
        .def(nb::init<unsigned int>(), "debug_lvl"_a = 0)
        .def("inferPosteriorProbabilities", [](OpenMS::BayesianProteinInferenceAlgorithm& self, std::vector<OpenMS::ProteinIdentification> proteinIDs, OpenMS::PeptideIdentificationList& peptideIDs, bool greedy_group_resolution, std::optional<OpenMS::ExperimentalDesign> exp_des) {
            self.inferPosteriorProbabilities(proteinIDs, peptideIDs, greedy_group_resolution, exp_des);
            return proteinIDs;
        }, "proteinIDs"_a, "peptideIDs"_a, "greedy_group_resolution"_a, "exp_des"_a = nb::none(),
            R"doc(
Performs Bayesian protein inference on protein and peptide identifications

Filters the input, builds the protein-peptide graph and writes the posterior
probabilities into the protein hits and, optionally, the peptide hits as new scores.
Indistinguishable protein groups with separate scores can be added, too. Input scores
can be posterior or error probabilities. See the parameters of this algorithm for more
settings. Only the first protein identification run is used, with all peptides.

:param proteinIDs: Protein identifications
:param peptideIDs: Peptide identifications, updated in place
:param greedy_group_resolution: Keep only the best protein association of each "razor" peptide
:param exp_des: Experimental design, to build an extended graph with replicate information (experimental)
:returns: The protein identifications with posterior probabilities
)doc")
        .def("inferPosteriorProbabilities", [](OpenMS::BayesianProteinInferenceAlgorithm& self, OpenMS::ConsensusMap& cmap, bool greedy_group_resolution, std::optional<OpenMS::ExperimentalDesign> exp_des) { return self.inferPosteriorProbabilities(cmap, greedy_group_resolution, exp_des); }, "cmap"_a, "greedy_group_resolution"_a, "exp_des"_a = nb::none(), 
            R"doc(
Performs Bayesian protein inference on the identifications of a ConsensusMap

Writes the posterior probabilities into the protein hits and, optionally, the peptide
hits of the map as new scores. Indistinguishable protein groups with separate scores can
be added, too. Input scores can be posterior or error probabilities.

Requires the identifications of the map in one protein run: one run, or the runs
that an inference result pools. For inference across several runs or files, merge
the runs first (ConsensusMapMergerAlgorithm.mergeAllIDRuns).

:param cmap: Features with the input/output peptide and protein identifications
:param greedy_group_resolution: Keep only the best protein association of each "razor" peptide
:param exp_des: Experimental design, to build an extended graph with replicate information (experimental)
)doc")
        .def("setTheoreticalPeptides", &OpenMS::BayesianProteinInferenceAlgorithm::setTheoreticalPeptides, "peptides_by_accession"_a,
            R"doc(
Sets the theoretical peptides of proteins for modelling unobserved peptides

A theoretical peptide of a protein that is not part of the sequence of one of the protein's
PSMs used in the inference (I/L-insensitive) is unobserved. Each one multiplies the protein's
weight of being present by (1 - pep_emission * detectability), its probability of not being
observed in the noisy-OR model. Observed peptides that are theoretical peptides get the emission
probability pep_emission * detectability, too. Proteins without an entry get no such term, so give
all proteins (including decoys) theoretical peptides. An empty dict turns the model off.

:param peptides_by_accession: Per protein accession, a list of (peptide sequence, detectability)
)doc")
        .def_static("computeTheoreticalPeptides", &OpenMS::BayesianProteinInferenceAlgorithm::computeTheoreticalPeptides,
            "accessions_and_sequences"_a, "enzyme"_a, "min_length"_a, "max_length"_a, "detectability"_a,
            "reference_runs"_a = std::vector<std::vector<std::string>>(), "pseudo_count"_a = 3.0,
            R"doc(
Computes theoretical peptides for setTheoreticalPeptides

Digests each protein without missed cleavages and keeps the peptides with a length in
[min_length, max_length] (with I replaced by L). Their detectability is ``detectability``, or it
is learned from reference runs (the observed peptide sequences of other runs or samples): with the
number m of reference runs in which another theoretical peptide of the protein was observed (one
unique to it among the given proteins, if it has another one) and the
number n of those in which the peptide was observed, too (as a cleavage product of an observed
sequence), e = (n + pseudo_count * f) / (m + pseudo_count) is shrunk towards the pooled fraction
f = sum(n) / sum(m), and the detectability (relative to pep_emission) is
min(1, e * detectability / f).

:param accessions_and_sequences: List of (accession, protein sequence)
:param enzyme: Name of the enzyme, e.g. "Trypsin"
:param min_length: Minimal peptide length
:param max_length: Maximal peptide length
:param detectability: Detectability (the typical value with reference runs)
:param reference_runs: Per reference run, the observed peptide sequences
:param pseudo_count: Weight of the pooled fraction in the estimate, in runs
:returns: Per accession, a list of (peptide sequence, detectability)
)doc")
        .def("setIntensityCalibration", &OpenMS::BayesianProteinInferenceAlgorithm::setIntensityCalibration,
            "reference_runs"_a, "enzyme"_a, "nr_bins"_a = 10,
            R"doc(
Scales the detectabilities of each protein by its abundance, from the MS1 intensities of its PSMs

Learns from reference runs how the fraction of observed theoretical peptides of a present protein
(at least two of its unique theoretical peptides observed, as cleavage products of a PSM's sequence)
depends on the log10 of the highest precursor intensity A among its other observed peptides: the
pairs (A, observed) are split into nr_bins bins of equal size; the observed fraction per bin, made
non-decreasing by isotonic regression, gives f(A) (linearly interpolated, constant beyond the bins), with the pooled
fraction f. In the inference, A of a protein is the highest log10 precursor intensity (meta value
``BayesianProteinInferenceAlgorithm.PRECURSOR_INTENSITY`` of the PeptideIdentification, or of the
identification for a ConsensusMap) of its PSMs with a posterior probability of at least 0.5; proteins without one get the 10% quantile of the
calibration's A. Its detectabilities d become min(1, d * f(A) / f). Call setTheoreticalPeptides
first. An empty list (or one without a present protein) turns the scaling off.

:param reference_runs: Per reference run, a list of (peptide sequence, precursor intensity; 0 if unknown)
:param enzyme: Name of the enzyme of the theoretical peptides, e.g. "Trypsin"
:param nr_bins: Number of bins of the calibration
)doc")
        .def_ro_static("PRECURSOR_INTENSITY", &OpenMS::BayesianProteinInferenceAlgorithm::PRECURSOR_INTENSITY,
            "Meta value of a PeptideIdentification (of the identification, for a ConsensusMap) with the precursor intensity of its spectrum")
        ;
    def_ProgressLogger<OpenMS::BayesianProteinInferenceAlgorithm>(bayesianproteininferencealgorithm_class);

    // -----------------------------------------------------------------------
    // CachedMzMLHandler
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::Internal::CachedMzMLHandler, OpenMS::ProgressLogger>(m, "CachedMzMLHandler", 
        R"doc(
An class that uses on-disk caching to read and write spectra and
chromatograms
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::Internal::CachedMzMLHandler &>())
        .def("__copy__", [](const OpenMS::Internal::CachedMzMLHandler& self) { return OpenMS::Internal::CachedMzMLHandler(self); })
        .def("__deepcopy__", [](const OpenMS::Internal::CachedMzMLHandler& self, nb::dict) { return OpenMS::Internal::CachedMzMLHandler(self); }, "memo"_a)
        .def("writeMemdump", [](const OpenMS::Internal::CachedMzMLHandler& self, const OpenMS::MSExperiment& exp, const std::string& out) { return self.writeMemdump(exp, out); }, "exp"_a, "out"_a, "Write complete spectra as a dump to the disk")
        .def("writeMetadata", [](OpenMS::Internal::CachedMzMLHandler& self, OpenMS::MSExperiment exp, const std::string& out_meta, bool addCacheMetaValue) { return self.writeMetadata(exp, out_meta, addCacheMetaValue); }, "exp"_a, "out_meta"_a, "addCacheMetaValue"_a = false, "Write only the meta data of an MSExperiment")
        .def("readMemdump", [](const OpenMS::Internal::CachedMzMLHandler& self, const std::string& filename) { OpenMS::MSExperiment exp_reading; self.readMemdump(exp_reading, filename); return exp_reading; }, "filename"_a, "Read all spectra from a dump from the disk")
        .def("createMemdumpIndex", [](OpenMS::Internal::CachedMzMLHandler& self, const std::string& filename) { return self.createMemdumpIndex(filename); }, "filename"_a, "Create an index on the location of all the spectra and chromatograms")
        .def("getSpectraIndex", [](const OpenMS::Internal::CachedMzMLHandler& self) {
            const auto& index = self.getSpectraIndex();
            return std::vector<long long>(index.begin(), index.end());
        }, "Returns the byte offsets of the spectra in the cached file")
        .def("getChromatogramIndex", [](const OpenMS::Internal::CachedMzMLHandler& self) {
            const auto& index = self.getChromatogramIndex();
            return std::vector<long long>(index.begin(), index.end());
        }, "Returns the byte offsets of the chromatograms in the cached file")
        ;

    // -----------------------------------------------------------------------
    // ChromatogramExtractor
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::ChromatogramExtractor, OpenMS::ProgressLogger>(m, "ChromatogramExtractor", 
        R"doc(
The ChromatogramExtractor extracts chromatograms (intensity vs retention time) from mass spectrometry data.

This class provides functionality to extract chromatographic traces from mass spectrometry data
based on specified coordinates (m/z, retention time, and optionally ion mobility values).

The extractor supports two main interfaces:

1. Legacy interface: Takes a TargetedExperiment object containing transitions and extracts
   chromatograms at the m/z values specified in those transitions.
2. Modern interface: Takes a set of ExtractionCoordinates that specify the exact coordinates
   for extraction. This provides more flexibility and control over the extraction process.
   The prepare_coordinates() helper function can generate these coordinates for common
   MS1 and MS2 extraction scenarios.

Key features:

- Supports both MS1 and MS2 level extractions
- Configurable extraction window sizes in m/z dimension (absolute or ppm)
- Multiple filter types available (Bartlett, tophat) for signal processing
- Handles ion mobility data when available
- Optimized for SWATH/DIA (Data Independent Acquisition) experiments
- Progress logging capabilities through ProgressLogger base class

For MS2 extractions, the input data is expected to come from a SWATH/DIA experiment
where precursor ions are fragmented in wide isolation windows, allowing for extraction
of fragment ion chromatograms.

See also: ChromatogramExtractorAlgorithm (the underlying extraction algorithm) and
ExtractionCoordinates (the coordinate specification format)
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::ChromatogramExtractor &>())
        .def("__copy__", [](const OpenMS::ChromatogramExtractor& self) { return OpenMS::ChromatogramExtractor(self); })
        .def("__deepcopy__", [](const OpenMS::ChromatogramExtractor& self, nb::dict) { return OpenMS::ChromatogramExtractor(self); }, "memo"_a)

        .def("extractChromatograms", [](OpenMS::ChromatogramExtractor& self,
                std::shared_ptr<OpenMS::SpectrumAccessOpenMS> input,
                nb::list output_py,
                std::vector<OpenMS::ChromatogramExtractorAlgorithm::ExtractionCoordinates> extraction_coordinates,
                double mz_extraction_window,
                bool ppm,
                double im_extraction_window,
                const std::string& filter) {
            // Convert Python list to C++ vector
            std::vector<std::shared_ptr<OpenSwath::OSChromatogram>> output;
            for (size_t i = 0; i < nb::len(output_py); ++i) {
                output.push_back(nb::cast<std::shared_ptr<OpenSwath::OSChromatogram>>(output_py[i]));
            }
            self.extractChromatograms(input, output, extraction_coordinates, mz_extraction_window, ppm, im_extraction_window, filter);
            // Update the Python list in-place
            while (nb::len(output_py) > 0) { output_py.attr("pop")(); }
            for (auto& c : output) { output_py.append(nb::cast(c)); }
        }, "input"_a, "output"_a, "extraction_coordinates"_a, "mz_extraction_window"_a, "ppm"_a, "im_extraction_window"_a, "filter"_a)

        .def_static("prepare_coordinates", [](
                nb::list output_chromatograms_py,
                nb::list extraction_coordinates_py,
                OpenMS::TargetedExperiment& targeted,
                double rt_extraction_window,
                bool ms1,
                int ms1_isotopes) {
            // The TargetedExperiment overload of prepare_coordinates was
            // removed in favor of the LightTargetedExperiment one (see issue
            // #7284). Convert internally to keep this Python signature stable
            // for existing callers; rt_extraction_window=NaN now uses the
            // rt_start/rt_end fields populated by convertTargetedExp.
            OpenSwath::LightTargetedExperiment light_exp;
            OpenMS::OpenSwathDataAccessHelper::convertTargetedExp(targeted, light_exp);
            std::vector<std::shared_ptr<OpenSwath::OSChromatogram>> output_chromatograms;
            std::vector<OpenMS::ChromatogramExtractorAlgorithm::ExtractionCoordinates> extraction_coordinates;
            OpenMS::ChromatogramExtractor::prepare_coordinates(output_chromatograms, extraction_coordinates, light_exp, rt_extraction_window, ms1, ms1_isotopes);
            // Update Python lists in-place
            while (nb::len(output_chromatograms_py) > 0) { output_chromatograms_py.attr("pop")(); }
            for (auto& c : output_chromatograms) { output_chromatograms_py.append(nb::cast(c)); }
            while (nb::len(extraction_coordinates_py) > 0) { extraction_coordinates_py.attr("pop")(); }
            for (auto& c : extraction_coordinates) { extraction_coordinates_py.append(nb::cast(c)); }
        }, "output_chromatograms"_a, "extraction_coordinates"_a, "targeted"_a, "rt_extraction_window"_a, "ms1"_a = false, "ms1_isotopes"_a = 0, "Prepare extraction coordinates from targeted experiment")
        ;

    // -----------------------------------------------------------------------
    // PeakMapExtractor_ExtractedPeakMap
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::PeakMapExtractor::ExtractedPeakMap>(m, "ExtractedPeakMap",
        R"doc(
One extracted targeted peak map.

Each object stores the extraction target metadata together with parallel
arrays of mz, rt, ion_mobility, and intensity values for every matching
raw point.
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::PeakMapExtractor::ExtractedPeakMap&>())
        .def("__copy__", [](const OpenMS::PeakMapExtractor::ExtractedPeakMap& self) { return OpenMS::PeakMapExtractor::ExtractedPeakMap(self); })
        .def("__deepcopy__", [](const OpenMS::PeakMapExtractor::ExtractedPeakMap& self, nb::dict) { return OpenMS::PeakMapExtractor::ExtractedPeakMap(self); }, "memo"_a)
        .def_rw("native_id", &OpenMS::PeakMapExtractor::ExtractedPeakMap::native_id)
        .def_rw("target_mz", &OpenMS::PeakMapExtractor::ExtractedPeakMap::target_mz)
        .def_rw("target_rt", &OpenMS::PeakMapExtractor::ExtractedPeakMap::target_rt)
        .def_rw("target_ion_mobility", &OpenMS::PeakMapExtractor::ExtractedPeakMap::target_ion_mobility)
        .def_rw("rt_start", &OpenMS::PeakMapExtractor::ExtractedPeakMap::rt_start)
        .def_rw("rt_end", &OpenMS::PeakMapExtractor::ExtractedPeakMap::rt_end)
        .def_rw("mz", &OpenMS::PeakMapExtractor::ExtractedPeakMap::mz)
        .def_rw("rt", &OpenMS::PeakMapExtractor::ExtractedPeakMap::rt)
        .def_rw("ion_mobility", &OpenMS::PeakMapExtractor::ExtractedPeakMap::ion_mobility)
        .def_rw("intensity", &OpenMS::PeakMapExtractor::ExtractedPeakMap::intensity)
        ;

    // -----------------------------------------------------------------------
    // PeakMapExtractor
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::PeakMapExtractor, OpenMS::ProgressLogger>(m, "PeakMapExtractor",
        R"doc(
Extract raw mz/RT/IM peak clouds for targeted OpenSWATH coordinates.

Use this together with SpectrumAccessOpenMS and a list of
ExtractionCoordinates. If you start from a TargetedExperiment, you can reuse
ChromatogramExtractor.prepare_coordinates(...) to generate the coordinates
before calling extractPeakMaps(...).
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::PeakMapExtractor&>())
        .def("__copy__", [](const OpenMS::PeakMapExtractor& self) { return OpenMS::PeakMapExtractor(self); })
        .def("__deepcopy__", [](const OpenMS::PeakMapExtractor& self, nb::dict) { return OpenMS::PeakMapExtractor(self); }, "memo"_a)
        .def("extractPeakMaps", [](OpenMS::PeakMapExtractor& self,
                std::shared_ptr<OpenMS::SpectrumAccessOpenMS> input,
                const std::vector<OpenMS::ChromatogramExtractorAlgorithm::ExtractionCoordinates>& extraction_coordinates,
                double mz_extraction_window,
                bool ppm,
                double im_extraction_window,
                const std::string& filter) {
            std::vector<OpenMS::PeakMapExtractor::ExtractedPeakMap> output;
            self.extractPeakMaps(input, output, extraction_coordinates, mz_extraction_window, ppm, im_extraction_window, filter);
            return output;
        }, "input"_a, "extraction_coordinates"_a, "mz_extraction_window"_a, "ppm"_a, "im_extraction_window"_a, "filter"_a = "tophat",
        "Extract targeted raw peak maps from an OpenMS-backed spectrum access object.")
        .def("extractPeakMaps", [](OpenMS::PeakMapExtractor& self,
                std::shared_ptr<OpenMS::SpectrumAccessOpenMSInMemory> input,
                const std::vector<OpenMS::ChromatogramExtractorAlgorithm::ExtractionCoordinates>& extraction_coordinates,
                double mz_extraction_window,
                bool ppm,
                double im_extraction_window,
                const std::string& filter) {
            std::vector<OpenMS::PeakMapExtractor::ExtractedPeakMap> output;
            self.extractPeakMaps(input, output, extraction_coordinates, mz_extraction_window, ppm, im_extraction_window, filter);
            return output;
        }, "input"_a, "extraction_coordinates"_a, "mz_extraction_window"_a, "ppm"_a, "im_extraction_window"_a, "filter"_a = "tophat",
        "Extract targeted raw peak maps from an in-memory spectrum access object.")
        ;

    // -----------------------------------------------------------------------
    // ChromatogramExtractorAlgorithm
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::ChromatogramExtractorAlgorithm, OpenMS::ProgressLogger>(m, "ChromatogramExtractorAlgorithm", 
        R"doc(
The ChromatogramExtractorAlgorithm extracts chromatograms from a MS data.

It will take as input a set of transitions coordinates and will extract
the signal of the provided map at the product ion m/z and retention time
(rt) values specified by the extraction coordinates. This interface only
expects a set of coordinates which are up to the user to fill but a
convenient prepare_coordinates function is provided (in the
ChromatogramExtractor class) to create the coordinates for the most common
case of an MS2 and MS1 extraction.

In the case of MS2 extraction, the map is assumed to originate from a SWATH
(data-independent acquisition or DIA) experiment.
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::ChromatogramExtractorAlgorithm &>())
        .def("__copy__", [](const OpenMS::ChromatogramExtractorAlgorithm& self) { return OpenMS::ChromatogramExtractorAlgorithm(self); })
        .def("__deepcopy__", [](const OpenMS::ChromatogramExtractorAlgorithm& self, nb::dict) { return OpenMS::ChromatogramExtractorAlgorithm(self); }, "memo"_a)

        .def("extractChromatograms", [](OpenMS::ChromatogramExtractorAlgorithm& self,
                std::shared_ptr<OpenMS::SpectrumAccessOpenMS> input,
                std::vector<std::shared_ptr<OpenSwath::OSChromatogram>>& output,
                std::vector<OpenMS::ChromatogramExtractorAlgorithm::ExtractionCoordinates> extraction_coordinates,
                double mz_extraction_window,
                bool ppm,
                double im_extraction_window,
                const std::string& filter) {
            self.extractChromatograms(input, output, extraction_coordinates, mz_extraction_window, ppm, im_extraction_window, filter);
        }, "input"_a, "output"_a, "extraction_coordinates"_a, "mz_extraction_window"_a, "ppm"_a, "im_extraction_window"_a, "filter"_a, 
            R"doc(
  Extract chromatograms at the m/z and RT defined by the ExtractionCoordinates

:param input: Input spectral map
:param output: Output chromatograms (XICs)
:param extraction_coordinates: Extracts around these coordinates (from
 rt_start to rt_end in seconds - extracts the whole chromatogram if
 rt_end - rt_start < 0).
:param mz_extraction_window: Extracts a window of this size in m/z
  dimension in Th or ppm (e.g. a window of 50 ppm means an extraction of
  25 ppm on either side)
:param ppm: Whether mz_extraction_window is in ppm or in Th
:param filter: Which function to apply in m/z space (currently "tophat" only)
)doc")
        ;

    // -----------------------------------------------------------------------
    // ConfidenceScoring
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::ConfidenceScoring, OpenMS::ProgressLogger>(m, "ConfidenceScoring", "OpenMS class ConfidenceScoring")
        .def(nb::init<bool>(), "test_mode"_a = false)
        .def(nb::init<const OpenMS::ConfidenceScoring &>())
        .def("__copy__", [](const OpenMS::ConfidenceScoring& self) { return OpenMS::ConfidenceScoring(self); })
        .def("__deepcopy__", [](const OpenMS::ConfidenceScoring& self, nb::dict) { return OpenMS::ConfidenceScoring(self); }, "memo"_a)
        .def("initialize", [](OpenMS::ConfidenceScoring& self, const OpenMS::TargetedExperiment& library, size_t n_decoys, size_t n_transitions, const OpenMS::TransformationDescription& rt_trafo) { return self.initialize(library, n_decoys, n_transitions, rt_trafo); }, "library"_a, "n_decoys"_a, "n_transitions"_a, "rt_trafo"_a)
        .def("initializeGlm", [](OpenMS::ConfidenceScoring& self, double intercept, double rt_coef, double int_coef) { return self.initializeGlm(intercept, rt_coef, int_coef); }, "intercept"_a, "rt_coef"_a, "int_coef"_a)
        .def("scoreMap", [](OpenMS::ConfidenceScoring& self, OpenMS::FeatureMap& features) { return self.scoreMap(features); }, "features"_a, "Score a feature map -> make sure the class is properly initialized")
        ;

    // -----------------------------------------------------------------------
    // DTA2DFile
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::DTA2DFile, OpenMS::ProgressLogger>(m, "DTA2DFile", 
        R"doc(
DTA2D File adapter
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::DTA2DFile &>())
        .def("__copy__", [](const OpenMS::DTA2DFile& self) { return OpenMS::DTA2DFile(self); })
        .def("__deepcopy__", [](const OpenMS::DTA2DFile& self, nb::dict) { return OpenMS::DTA2DFile(self); }, "memo"_a)
        .def("load", [](OpenMS::DTA2DFile& self, const std::string& filename) {
            OpenMS::PeakMap exp;
            self.load(filename, exp);
            return exp;
        }, "filename"_a, "Loads a DTA2D file into an MSExperiment")
        .def("store", [](OpenMS::DTA2DFile& self, const std::string& filename, const OpenMS::PeakMap& map) { self.store(filename, map); }, "filename"_a, "map"_a, "Stores an MSExperiment to a DTA2D file")
        .def("getOptions", [](OpenMS::DTA2DFile& self) -> OpenMS::PeakFileOptions { return self.getOptions(); }, "Returns a copy of the options for loading/storing")
        .def("setOptions", [](OpenMS::DTA2DFile& self, const OpenMS::PeakFileOptions& options) { self.getOptions() = options; }, "options"_a, "Sets the options for loading/storing")
        .def("storeTIC", [](const OpenMS::DTA2DFile& self, const std::string& filename, const OpenMS::MSExperiment& map) { self.storeTIC(filename, map); }, "filename"_a, "map"_a, "Store TIC to file")
        ;

    // -----------------------------------------------------------------------
    // ElutionPeakDetection
    // -----------------------------------------------------------------------
    auto elutionpeakdetection_class = nb::class_<OpenMS::ElutionPeakDetection, OpenMS::DefaultParamHandler>(m, "ElutionPeakDetection", 
        R"doc(
Extracts chromatographic peaks from a mass trace
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::ElutionPeakDetection &>())
        .def("__copy__", [](const OpenMS::ElutionPeakDetection& self) { return OpenMS::ElutionPeakDetection(self); })
        .def("__deepcopy__", [](const OpenMS::ElutionPeakDetection& self, nb::dict) { return OpenMS::ElutionPeakDetection(self); }, "memo"_a)
        .def("detectPeaks", [](OpenMS::ElutionPeakDetection& self, OpenMS::MassTrace& mt) { std::vector<OpenMS::MassTrace> single_mtraces; self.detectPeaks(mt, single_mtraces); return single_mtraces; }, "mt"_a)
        .def("detectPeaks", [](OpenMS::ElutionPeakDetection& self, std::vector<OpenMS::MassTrace> mt_vec) { std::vector<OpenMS::MassTrace> single_mtraces; self.detectPeaks(mt_vec, single_mtraces); return single_mtraces; }, "mt_vec"_a)
        .def("filterByPeakWidth", [](OpenMS::ElutionPeakDetection& self, std::vector<OpenMS::MassTrace> mt_vec) { std::vector<OpenMS::MassTrace> filtered; self.filterByPeakWidth(mt_vec, filtered); return filtered; }, "mt_vec"_a)
        .def("computeMassTraceNoise", [](OpenMS::ElutionPeakDetection& self, const OpenMS::MassTrace& p0) { return self.computeMassTraceNoise(p0); }, "trace"_a, "Compute noise level (as RMSE of the actual signal and the smoothed signal)")
        .def("computeMassTraceSNR", [](OpenMS::ElutionPeakDetection& self, const OpenMS::MassTrace& p0) { return self.computeMassTraceSNR(p0); }, "trace"_a, "Compute the signal to noise ratio (estimated by computeMassTraceNoise)")
        .def("computeApexSNR", [](OpenMS::ElutionPeakDetection& self, const OpenMS::MassTrace& p0) { return self.computeApexSNR(p0); }, "trace"_a, "Compute the signal to noise ratio at the apex (estimated by computeMassTraceNoise)")
        .def("findLocalExtrema", [](const OpenMS::ElutionPeakDetection& self, const OpenMS::MassTrace& tr, const size_t& num_neighboring_peaks) { std::vector<size_t> chrom_maxes; std::vector<size_t> chrom_mins; self.findLocalExtrema(tr, num_neighboring_peaks, chrom_maxes, chrom_mins); return std::make_tuple(chrom_maxes, chrom_mins); }, "tr"_a, "num_neighboring_peaks"_a)
        .def("smoothData", [](const OpenMS::ElutionPeakDetection& self, OpenMS::MassTrace& mt, int win_size) { return self.smoothData(mt, win_size); }, "mt"_a, "win_size"_a)
        ;
    def_ProgressLogger<OpenMS::ElutionPeakDetection>(elutionpeakdetection_class);

    // -----------------------------------------------------------------------
    // FASTAFile
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::FASTAFile, OpenMS::ProgressLogger>(m, "FASTAFile", 
        R"doc(
File adapter for FASTA files

Provides methods to load and store protein/peptide sequences in FASTA format.
Supports both batch loading (load/store) and streaming (readStart/readNext/writeStart/writeNext).

Usage:

.. code-block:: python

  # Batch loading
  entries = []
  FASTAFile().load("proteins.fasta", entries)
  for entry in entries:
    print(entry.identifier, entry.sequence)

  # Streaming (memory-efficient for large files)
  ff = FASTAFile()
  ff.readStart("proteins.fasta")
  entry = FASTAEntry()
  while ff.readNext(entry):
    print(entry.identifier)
)doc")
        .def(nb::init<>())
        .def("readStart", [](OpenMS::FASTAFile& self, const std::string& filename) { return self.readStart(filename); }, "filename"_a, 
            R"doc(
Prepares a FASTA file given by 'filename' for streamed reading using readNext()

:raises:
    Exception:FileNotFound is thrown if the file does not exists
:raises:
    Exception:ParseError is thrown if the file does not suit to the standard
)doc")
        .def("atEnd", [](OpenMS::FASTAFile& self) { return self.atEnd(); }, "Boolean function to check if streams is at end of file")
        .def("writeStart", [](OpenMS::FASTAFile& self, const std::string& filename) { return self.writeStart(filename); }, "filename"_a, 
            R"doc(
Prepares a FASTA file given by 'filename' for streamed writing using writeNext()

:raises:
    Exception:UnableToCreateFile is thrown if the process is not able to write to the file (disk full?)
)doc")
        .def("writeEnd", [](OpenMS::FASTAFile& self) { return self.writeEnd(); }, "Closes the file (flush). Called implicitly when FASTAFile object does out of scope")
        .def("readNext", [](OpenMS::FASTAFile& self) {
            OpenMS::FASTAFile::FASTAEntry entry;
            bool success = self.readNext(entry);
            if (!success) return nb::make_tuple(nb::bool_(false), nb::cast(OpenMS::FASTAFile::FASTAEntry()));
            return nb::make_tuple(nb::bool_(true), nb::cast(entry));
        }, "Reads the next FASTA entry from file. Returns (success, FASTAEntry) tuple")
        .def("readNext", [](OpenMS::FASTAFile& self, OpenMS::FASTAFile::FASTAEntry& entry) {
            return self.readNext(entry);
        }, "entry"_a, "Reads the next FASTA entry from file into the given FASTAEntry. Returns True if entry was read, False if EOF")
        .def("writeNext", [](OpenMS::FASTAFile& self, const OpenMS::FASTAFile::FASTAEntry& entry) {
            self.writeNext(entry);
        }, "entry"_a, "Writes the given FASTAEntry to the file. Call writeStart() before and writeEnd() after")

        .def("load", [](const OpenMS::FASTAFile& self, const std::string& filename, nb::list& output) {
            std::vector<OpenMS::FASTAFile::FASTAEntry> entries;
            {
                nb::gil_scoped_release release;
                self.load(filename, entries);
            }
            for (const auto& e : entries) {
                output.append(nb::cast(e));
            }
        }, "filename"_a, "data"_a, "Load a FASTA file. Appends FASTAEntry objects to output list")
        .def("load", [](const OpenMS::FASTAFile& self, const std::string& filename) {
            std::vector<OpenMS::FASTAFile::FASTAEntry> entries;
            {
                nb::gil_scoped_release release;
                self.load(filename, entries);
            }
            return entries;
        }, "filename"_a, "Load a FASTA file. Returns list of FASTAEntry objects")

        .def("store", [](const OpenMS::FASTAFile& self, const std::string& filename, const std::vector<OpenMS::FASTAFile::FASTAEntry>& entries) {
            nb::gil_scoped_release release;
            self.store(filename, entries);
        }, "filename"_a, "entries"_a, "Store a FASTA file. Takes list of FASTAEntry objects")
        .def("store", [](const OpenMS::FASTAFile& self, const std::string& filename, const nb::list& entries) {
            std::vector<OpenMS::FASTAFile::FASTAEntry> fasta_entries;
            for (auto item : entries) {
                // Try to cast as FASTAEntry first, fall back to tuple
                try {
                    auto entry = nb::cast<OpenMS::FASTAFile::FASTAEntry>(item);
                    fasta_entries.push_back(entry);
                } catch (const nb::cast_error&) {
                    auto tup = nb::cast<nb::tuple>(item);
                    OpenMS::FASTAFile::FASTAEntry e;
                    e.identifier = nb::cast<std::string>(tup[0]);
                    e.description = nb::cast<std::string>(tup[1]);
                    e.sequence = nb::cast<std::string>(tup[2]);
                    fasta_entries.push_back(e);
                }
            }
            self.store(filename, fasta_entries);
        }, "filename"_a, "entries"_a, "Store a FASTA file. Takes list of FASTAEntry objects or (identifier, description, sequence) tuples")
        ;


    // -----------------------------------------------------------------------
    // FASTAEntry
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::FASTAFile::FASTAEntry>(m, "FASTAEntry", "Represents a single FASTA entry with identifier, description, and sequence")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::FASTAFile::FASTAEntry&>())
        .def("__copy__", [](const OpenMS::FASTAFile::FASTAEntry& self) { return OpenMS::FASTAFile::FASTAEntry(self); })
        .def("__deepcopy__", [](const OpenMS::FASTAFile::FASTAEntry& self, nb::dict) { return OpenMS::FASTAFile::FASTAEntry(self); }, "memo"_a)
        .def_rw("identifier", &OpenMS::FASTAFile::FASTAEntry::identifier, "Protein/sequence identifier")
        .def_rw("description", &OpenMS::FASTAFile::FASTAEntry::description, "Description from FASTA header")
        .def_rw("sequence", &OpenMS::FASTAFile::FASTAEntry::sequence, "The amino acid or nucleotide sequence")
        .def("headerMatches", &OpenMS::FASTAFile::FASTAEntry::headerMatches, "rhs"_a, "Returns True if identifier and description match the given entry")
        .def("sequenceMatches", &OpenMS::FASTAFile::FASTAEntry::sequenceMatches, "rhs"_a, "Returns True if the sequence matches the given entry")
        .def("__eq__", &OpenMS::FASTAFile::FASTAEntry::operator==)
        .def("__repr__", [](const OpenMS::FASTAFile::FASTAEntry& self) {
            std::ostringstream oss;
            oss << "FASTAEntry(identifier='" << self.identifier << "', description='" << self.description.substr(0, 50) << (self.description.size() > 50 ? "..." : "") << "')";
            return oss.str();
        })
        ;

    // -----------------------------------------------------------------------
    // FLASHDeconvAlgorithm
    // -----------------------------------------------------------------------
    auto flashdeconvalgorithm_class = nb::class_<OpenMS::FLASHDeconvAlgorithm, OpenMS::DefaultParamHandler>(m, "FLASHDeconvAlgorithm", 
        R"doc(
FLASHDeconv algorithm: ultrafast mass deconvolution algorithm for top down mass spectrometry dataset.
From MSSpectrum, this class outputs DeconvolvedSpectrum.
Deconvolution takes three steps:
1) decharging and select candidate masses - speed up via binning
2) collecting isotopes from the candidate masses and deisotoping - peak groups are defined here
3) scoring and filter out low scoring masses (i.e., peak groups)
Constructors
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::FLASHDeconvAlgorithm &>())
        .def("__copy__", [](const OpenMS::FLASHDeconvAlgorithm& self) { return OpenMS::FLASHDeconvAlgorithm(self); })
        .def("__deepcopy__", [](const OpenMS::FLASHDeconvAlgorithm& self, nb::dict) { return OpenMS::FLASHDeconvAlgorithm(self); }, "memo"_a)
        .def("getTolerances", [](const OpenMS::FLASHDeconvAlgorithm& self) { return self.getTolerances(); }, "Get mass tolerances per MS level.")
        .def("run", [](OpenMS::FLASHDeconvAlgorithm& self, OpenMS::MSExperiment& map) { std::vector<OpenMS::DeconvolvedSpectrum> deconvolved_spectra; std::vector<OpenMS::FLASHHelperClasses::MassFeature> deconvolved_feature; { nb::gil_scoped_release release; self.run(map, deconvolved_spectra, deconvolved_feature); } return nb::make_tuple(deconvolved_spectra, deconvolved_feature); }, "map"_a, 
            R"doc(
Run FLASHDeconv algorithm for input_map and store deconvolved_spectra and deconvolved_features.

:param map: The input MSExperiment containing spectra to deconvolve
:return: Tuple of (deconvolved_spectra, deconvolved_features)
)doc")
        .def("getAveragine", [](OpenMS::FLASHDeconvAlgorithm& self) -> OpenMS::FLASHHelperClasses::PrecalculatedAveragine { return self.getAveragine(); }, "Get calculated averagine. Call after run().")
        .def("getDecoyAveragine", [](OpenMS::FLASHDeconvAlgorithm& self) -> OpenMS::FLASHHelperClasses::PrecalculatedAveragine { return self.getDecoyAveragine(); }, "Get calculated decoy averagine. Call after run().")
        .def("getNoiseDecoyWeight", [](const OpenMS::FLASHDeconvAlgorithm& self) { return self.getNoiseDecoyWeight(); }, "Get the noise decoy weight determined during q-value calculation.")
        .def_static("getScanNumber", [](const OpenMS::MSExperiment& map, size_t index) { return OpenMS::FLASHDeconvAlgorithm::getScanNumber(map, index); }, "map"_a, "index"_a, "Get the scan number of the index-th spectrum in map.")
        ;
    def_ProgressLogger<OpenMS::FLASHDeconvAlgorithm>(flashdeconvalgorithm_class);

    // -----------------------------------------------------------------------
    // FeatureFinderAlgorithmPicked
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::FeatureFinderAlgorithmPicked, OpenMS::DefaultParamHandler>(m, "FeatureFinderAlgorithmPicked", 
        R"doc(
FeatureFinder algorithm for picked (centroided) data
)doc")
        .def(nb::init<>())
        .def("run", [](OpenMS::FeatureFinderAlgorithmPicked& self, OpenMS::MSExperiment input_map, OpenMS::FeatureMap& features, const OpenMS::Param& param, const OpenMS::FeatureMap& seeds) { nb::gil_scoped_release release; return self.run(std::move(input_map), features, param, seeds); }, "input_map"_a, "features"_a, "param"_a, "seeds"_a)
        ;

    // -----------------------------------------------------------------------
    // FeatureFinderMultiplexAlgorithm
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::FeatureFinderMultiplexAlgorithm, OpenMS::DefaultParamHandler>(m, "FeatureFinderMultiplexAlgorithm", 
        R"doc(
FeatureFinderMultiplexAlgorithm is a tool for the fully automated
analysis of quantitative proteomics data. It detects pairs of isotopic
envelopes with fixed m/z separation. It requires no prior sequence
identification of the peptides and works on both profile or centroided
spectra. In what follows we outline the algorithm
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::FeatureFinderMultiplexAlgorithm &>())
        .def("__copy__", [](const OpenMS::FeatureFinderMultiplexAlgorithm& self) { return OpenMS::FeatureFinderMultiplexAlgorithm(self); })
        .def("__deepcopy__", [](const OpenMS::FeatureFinderMultiplexAlgorithm& self, nb::dict) { return OpenMS::FeatureFinderMultiplexAlgorithm(self); }, "memo"_a)
        .def("run", [](OpenMS::FeatureFinderMultiplexAlgorithm& self, OpenMS::MSExperiment& exp, bool progress) { nb::gil_scoped_release release; return self.run(exp, progress); }, "exp"_a, "progress"_a, "Main method for feature detection")
        .def("getFeatureMap", [](OpenMS::FeatureFinderMultiplexAlgorithm& self) -> OpenMS::FeatureMap { return self.getFeatureMap(); })
        .def("getConsensusMap", [](OpenMS::FeatureFinderMultiplexAlgorithm& self) -> OpenMS::ConsensusMap { return self.getConsensusMap(); })
        .def("getBlacklist", [](OpenMS::FeatureFinderMultiplexAlgorithm& self) -> OpenMS::MSExperiment { return self.getBlacklist(); }, "Spectral peaks blacklisted during detection (input for MultiplexResolverAlgorithm.resolve)")
        .def("getCentroidedExperiment", [](OpenMS::FeatureFinderMultiplexAlgorithm& self) -> OpenMS::MSExperiment { return self.getCentroidedExperiment(); }, "The centroided spectra the detection ran on")
        ;

    // -----------------------------------------------------------------------
    // MultiplexResolverAlgorithm
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::MultiplexResolverAlgorithm, OpenMS::DefaultParamHandler>(m, "MultiplexResolverAlgorithm",
        R"doc(
Completes peptide multiplets (SILAC, Dimethyl, ...) and resolves quant/ID conflicts within them.

Multiplets whose observed mass shifts contradict the labels of their annotated sequence are moved
to the conflict map; incomplete multiplets are completed with dummy features (intensity 0 = absent,
NaN = not quantifiable because the region was blacklisted during feature detection). The
identifications must carry the 'map_index' meta value written by IDMapper with
annotate_ids_with_subelements. Parameters: sections 'algorithm' (labels, max_nr_labelled_aas,
tolerances) and 'labels' (mass shift per label).
DefaultParamHandler
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::MultiplexResolverAlgorithm&>())
        // Own copy methods: the inherited DefaultParamHandler ones return a DefaultParamHandler
        .def("__copy__", [](const OpenMS::MultiplexResolverAlgorithm& self) { return OpenMS::MultiplexResolverAlgorithm(self); })
        .def("__deepcopy__", [](const OpenMS::MultiplexResolverAlgorithm& self, nb::dict) { return OpenMS::MultiplexResolverAlgorithm(self); }, "memo"_a)
        .def("resolve", [](const OpenMS::MultiplexResolverAlgorithm& self, const OpenMS::ConsensusMap& map_in, OpenMS::ConsensusMap& map_out, OpenMS::ConsensusMap& map_conflicts, const OpenMS::MSExperiment& blacklist) { nb::gil_scoped_release release; self.resolve(map_in, map_out, map_conflicts, blacklist); }, "map_in"_a, "map_out"_a, "map_conflicts"_a, "blacklist"_a, "Split map_in into resolved multiplets (map_out) and conflicts (map_conflicts); blacklist may be an empty MSExperiment")
        .def("resolve", [](const OpenMS::MultiplexResolverAlgorithm& self, const OpenMS::ConsensusMap& map_in, OpenMS::ConsensusMap& map_out, OpenMS::ConsensusMap& map_conflicts) { nb::gil_scoped_release release; self.resolve(map_in, map_out, map_conflicts); }, "map_in"_a, "map_out"_a, "map_conflicts"_a, "Split map_in into resolved multiplets (map_out) and conflicts (map_conflicts) without a blacklist")
        .def("checkIdentifications", [](const OpenMS::MultiplexResolverAlgorithm& self, const OpenMS::ConsensusFeature& consensus, const OpenMS::IdentificationData& data) { return self.checkIdentifications(consensus, data); }, "consensus"_a, "data"_a, "One flag per identification of the multiplet (in the order of its linked identifications in data, the identification data of its map): whether its labels agree with the detected mass shifts (the check resolve() applies)")
        .def("expectedChannelMZs", [](const OpenMS::MultiplexResolverAlgorithm& self, const OpenMS::AASequence& sequence, int charge) { OpenMS::Size position = 0; std::vector<double> mzs = self.expectedChannelMZs(sequence, charge, position); return nb::make_tuple(mzs, position); }, "sequence"_a, "charge"_a, "Returns (m/z of each channel, channel of the sequence itself) for the label set that fits the sequence; an empty list if none fits")
        ;

    // -----------------------------------------------------------------------
    // FeatureFindingMetabo
    // -----------------------------------------------------------------------
    auto featurefindingmetabo_class = nb::class_<OpenMS::FeatureFindingMetabo, OpenMS::DefaultParamHandler>(m, "FeatureFindingMetabo", 
        R"doc(
Internal structure used in @ref FeatureFindingMetabo that keeps track
of a feature hypothesis (isotope group hypothesis)
)doc")
        .def(nb::init<>())
        // Not copyable in C++ (it owns a unique_ptr<SimpleSVM>). Without these, copy.copy() used
        // DefaultParamHandler's __copy__ and returned a DefaultParamHandler instead of failing.
        .def("__copy__", [](const OpenMS::FeatureFindingMetabo&) -> nb::object { throw nb::type_error("FeatureFindingMetabo cannot be copied"); })
        .def("__deepcopy__", [](const OpenMS::FeatureFindingMetabo&, nb::dict) -> nb::object { throw nb::type_error("FeatureFindingMetabo cannot be copied"); }, "memo"_a)
        .def("run", [](OpenMS::FeatureFindingMetabo& self, std::vector<OpenMS::MassTrace> input_mtraces, OpenMS::FeatureMap& output_featmap) { std::vector<std::vector<OpenMS::MSChromatogram>> output_chromatograms; { nb::gil_scoped_release release; self.run(input_mtraces, output_featmap, output_chromatograms); } return nb::make_tuple(input_mtraces, output_chromatograms); }, "input_mtraces"_a, "output_featmap"_a)
        ;
    def_ProgressLogger<OpenMS::FeatureFindingMetabo>(featurefindingmetabo_class);

    // -----------------------------------------------------------------------
    // FeatureGroupingAlgorithmKD
    // -----------------------------------------------------------------------
    auto featuregroupingalgorithmkd_class = nb::class_<OpenMS::FeatureGroupingAlgorithmKD, OpenMS::FeatureGroupingAlgorithm>(m, "FeatureGroupingAlgorithmKD", 
        R"doc(
Proxy for a (potential) cluster
)doc")
        .def(nb::init<>())
        .def("group", [](OpenMS::FeatureGroupingAlgorithmKD& self, const std::vector<OpenMS::FeatureMap>& maps, OpenMS::ConsensusMap& out) { self.group(maps, out); }, "maps"_a, "out"_a)
        .def("group", [](OpenMS::FeatureGroupingAlgorithmKD& self, const std::vector<OpenMS::ConsensusMap>& maps, OpenMS::ConsensusMap& out) { self.group(maps, out); }, "maps"_a, "out"_a, "Group consensus maps")
        ;
    def_ProgressLogger<OpenMS::FeatureGroupingAlgorithmKD>(featuregroupingalgorithmkd_class);

    // -----------------------------------------------------------------------
    // GNPSMGFFile
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::GNPSMGFFile, OpenMS::DefaultParamHandler>(m, "GNPSMGFFile", "OpenMS class GNPSMGFFile")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::GNPSMGFFile &>())
        .def("__copy__", [](const OpenMS::GNPSMGFFile& self) { return OpenMS::GNPSMGFFile(self); })
        .def("__deepcopy__", [](const OpenMS::GNPSMGFFile& self, nb::dict) { return OpenMS::GNPSMGFFile(self); }, "memo"_a)
        .def("store", [](const OpenMS::GNPSMGFFile& self, const std::string& consensus_file_path, const std::vector<std::string>& mzml_file_paths, const std::string& out) { return self.store(consensus_file_path, mzml_file_paths, out); }, "consensus_file_path"_a, "mzml_file_paths"_a, "out"_a, "Export consensus file from default workflow to GNPS MGF format")
        ;

    // -----------------------------------------------------------------------
    // GaussFilter
    // -----------------------------------------------------------------------
    auto gaussfilter_class = nb::class_<OpenMS::GaussFilter, OpenMS::ProgressLogger>(m, "GaussFilter", "OpenMS class GaussFilter")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::GaussFilter &>())
        .def("__copy__", [](const OpenMS::GaussFilter& self) { return OpenMS::GaussFilter(self); })
        .def("__deepcopy__", [](const OpenMS::GaussFilter& self, nb::dict) { return OpenMS::GaussFilter(self); }, "memo"_a)
        .def("filter", [](OpenMS::GaussFilter& self, OpenMS::MSSpectrum& spectrum) { return self.filter(spectrum); }, "spectrum"_a, "Smoothes an MSSpectrum containing profile data")
        .def("filter", [](OpenMS::GaussFilter& self, OpenMS::MSChromatogram& chromatogram) { return self.filter(chromatogram); }, "chromatogram"_a, "Smoothes an MSChromatogram containing profile data")
        .def("filter", [](OpenMS::GaussFilter& self, OpenMS::Mobilogram& mobilogram) { return self.filter(mobilogram); }, "mobilogram"_a, "Smoothes a Mobilogram containing profile data")
        .def("filterExperiment", [](OpenMS::GaussFilter& self, OpenMS::MSExperiment& map) { return self.filterExperiment(map); }, "map"_a, "Smoothes an MSExperiment containing profile data")
        ;
    def_DefaultParamHandler<OpenMS::GaussFilter>(gaussfilter_class);

    // -----------------------------------------------------------------------
    // ModifiedSincSmoother
    // -----------------------------------------------------------------------
    auto modifiedsincsmoother_class = nb::class_<OpenMS::ModifiedSincSmoother, OpenMS::ProgressLogger>(m, "ModifiedSincSmoother",
        R"doc(
Modified sinc smoother for profile data.
Two variants: MS (better stopband, larger kernel) and MS1 (smaller kernel).
Based on Schmid, Rath & Diebold, ACS Meas. Sci. Au 2022.
DefaultParamHandler
ProgressLogger
)doc")
        .def(nb::init<>())
        .def(nb::init<bool, int, int>(), "isMS1"_a, "degree"_a, "m"_a,
            "Create smoother. isMS1: true for MS1 variant (smaller kernel), false for MS variant.")
        .def("filter", [](OpenMS::ModifiedSincSmoother& self, OpenMS::MSSpectrum& spectrum) {
            return self.filter(spectrum); }, "spectrum"_a, "Smooth an MSSpectrum in-place")
        .def("filter", [](OpenMS::ModifiedSincSmoother& self, OpenMS::MSChromatogram& chromatogram) {
            return self.filter(chromatogram); }, "chromatogram"_a, "Smooth an MSChromatogram in-place")
        .def("filter", [](OpenMS::ModifiedSincSmoother& self, OpenMS::Mobilogram& mobilogram) {
            return self.filter(mobilogram); }, "mobilogram"_a, "Smooth a Mobilogram in-place")
        .def("filterExperiment", [](OpenMS::ModifiedSincSmoother& self, OpenMS::MSExperiment& map) {
            return self.filterExperiment(map); }, "map"_a, "Smooth all spectra and chromatograms in a PeakMap")
        .def("smooth", [](OpenMS::ModifiedSincSmoother& self, const std::vector<double>& data) {
            return self.smooth(data); }, "data"_a, "Smooth a vector of intensity values, returns smoothed vector")
        .def_static("bandwidthToM", &OpenMS::ModifiedSincSmoother::bandwidthToM,
            "isMS1"_a, "degree"_a, "bandwidth"_a, "Convert frequency bandwidth to kernel half-width m")
        .def_static("noiseGainToM", &OpenMS::ModifiedSincSmoother::noiseGainToM,
            "isMS1"_a, "degree"_a, "noiseGain"_a, "Convert noise gain to kernel half-width m")
        .def_static("savitzkyGolayBandwidth", &OpenMS::ModifiedSincSmoother::savitzkyGolayBandwidth,
            "degree"_a, "m"_a, "Compute equivalent Savitzky-Golay bandwidth")
        ;
    def_DefaultParamHandler<OpenMS::ModifiedSincSmoother>(modifiedsincsmoother_class);

    // -----------------------------------------------------------------------
    // InternalCalibration
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::InternalCalibration, OpenMS::ProgressLogger>(m, "InternalCalibration", 
        R"doc(
A mass recalibration method using linear/quadratic interpolation
(robust/weighted) of given reference masses
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::InternalCalibration &>())
        .def("__copy__", [](const OpenMS::InternalCalibration& self) { return OpenMS::InternalCalibration(self); })
        .def("__deepcopy__", [](const OpenMS::InternalCalibration& self, nb::dict) { return OpenMS::InternalCalibration(self); }, "memo"_a)
        .def("fillCalibrants", [](OpenMS::InternalCalibration& self, const OpenMS::PeakMap& exp,
                                   const std::vector<OpenMS::InternalCalibration::LockMass>& ref_masses,
                                   double tol_ppm, bool lock_require_mono, bool lock_require_iso, bool verbose) {
            OpenMS::CalibrationData failed_lock_masses;
            const OpenMS::Size found = self.fillCalibrants(exp, ref_masses, tol_ppm, lock_require_mono, lock_require_iso, failed_lock_masses, verbose);
            return nb::make_tuple(found, failed_lock_masses);
        }, "exp"_a, "ref_masses"_a, "tol_ppm"_a, "lock_require_mono"_a, "lock_require_iso"_a, "verbose"_a = true,
           "Extract calibrants from raw spectra. Returns (number_found, failed_lock_masses)")
        .def("fillCalibrants", [](OpenMS::InternalCalibration& self, const OpenMS::FeatureMap& fm, double tol_ppm) {
            return self.fillCalibrants(fm, tol_ppm);
        }, "fm"_a, "tol_ppm"_a, "Extract calibrants from feature identifications")
        .def("fillCalibrants", [](OpenMS::InternalCalibration& self, const OpenMS::PeptideIdentificationList& pep_ids, double tol_ppm) {
            return self.fillCalibrants(pep_ids, tol_ppm);
        }, "pep_ids"_a, "tol_ppm"_a, "Extract calibrants from peptide identifications")
        .def("getCalibrationPoints", [](const OpenMS::InternalCalibration& self) -> OpenMS::CalibrationData { return self.getCalibrationPoints(); }, "Returns a copy of the container of calibration points")
        .def_static("applyTransformation", [](std::vector<OpenMS::Precursor> pcs, const OpenMS::MZTrafoModel& trafo) {
            OpenMS::InternalCalibration::applyTransformation(pcs, trafo);
            return pcs;
        }, "pcs"_a, "trafo"_a,
            R"doc(
Transform a precursor's m/z

Calibrate m/z of precursors.

:param pcs: Uncalibrated precursors
:param trafo: The calibration function to apply
:returns: Updated precursors with calibration applied
)doc")
        .def("calibrate", [](OpenMS::InternalCalibration& self, OpenMS::PeakMap& exp, const OpenMS::IntList& target_mslvl,
                              OpenMS::MZTrafoModel::MODELTYPE model_type, double rt_chunk, bool use_RANSAC,
                              double post_ppm_median, double post_ppm_MAD,
                              const std::string& file_models, const std::string& file_models_plot,
                              const std::string& file_residuals, const std::string& file_residuals_plot,
                              const std::string& rscript_executable) {
            return self.calibrate(exp, target_mslvl, model_type, rt_chunk, use_RANSAC,
                                  post_ppm_median, post_ppm_MAD, file_models, file_models_plot,
                                  file_residuals, file_residuals_plot, rscript_executable);
        }, "exp"_a, "target_mslvl"_a, "model_type"_a, "rt_chunk"_a, "use_RANSAC"_a,
           "post_ppm_median"_a, "post_ppm_MAD"_a, "file_models"_a = "", "file_models_plot"_a = "",
           "file_residuals"_a = "", "file_residuals_plot"_a = "", "rscript_executable"_a = "Rscript",
           "Calibrate an experiment using previously collected calibration points")
        .def_static("applyTransformation", [](OpenMS::MSSpectrum& spec, const std::vector<int>& target_mslvl, const OpenMS::MZTrafoModel& trafo) { return OpenMS::InternalCalibration::applyTransformation(spec, target_mslvl, trafo); }, "spec"_a, "target_mslvl"_a, "trafo"_a)
        .def_static("applyTransformation", [](OpenMS::MSExperiment& exp, const std::vector<int>& target_mslvl, const OpenMS::MZTrafoModel& trafo) { return OpenMS::InternalCalibration::applyTransformation(exp, target_mslvl, trafo); }, "exp"_a, "target_mslvl"_a, "trafo"_a)
        ;

    // -----------------------------------------------------------------------
    // LabeledPairFinder
    // -----------------------------------------------------------------------
    auto labeledpairfinder_class = nb::class_<OpenMS::LabeledPairFinder, OpenMS::BaseGroupFinder>(m, "LabeledPairFinder", 
        R"doc(
The LabeledPairFinder allows the matching of labeled features (features with a fixed distance)

Finds feature pairs that have a defined distance in RT and m/z in the same map
)doc")
        .def(nb::init<>())
        .def("run", [](OpenMS::LabeledPairFinder& self, const std::vector<OpenMS::ConsensusMap>& input_maps, OpenMS::ConsensusMap& result_map) { self.run(input_maps, result_map); }, "input_maps"_a, "result_map"_a, "Runs the LabeledPairFinder algorithm")
        ;
    def_ProgressLogger<OpenMS::LabeledPairFinder>(labeledpairfinder_class);

    // -----------------------------------------------------------------------
    // LinearResamplerAlign
    // -----------------------------------------------------------------------
    auto linearresampleralign_class = nb::class_<OpenMS::LinearResamplerAlign, OpenMS::DefaultParamHandler>(m, "LinearResamplerAlign",
        R"doc(
Linear Resampling of raw data with alignment
DefaultParamHandler
ProgressLogger
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::LinearResamplerAlign &>())
        .def("__copy__", [](const OpenMS::LinearResamplerAlign& self) { return OpenMS::LinearResamplerAlign(self); })
        .def("__deepcopy__", [](const OpenMS::LinearResamplerAlign& self, nb::dict) { return OpenMS::LinearResamplerAlign(self); }, "memo"_a)
        .def("raster", [](OpenMS::LinearResamplerAlign& self, OpenMS::MSSpectrum& spectrum) { return self.raster(spectrum); }, "spectrum"_a, "Applies the resampling algorithm to an MSSpectrum")
        .def("raster", [](OpenMS::LinearResamplerAlign& self, OpenMS::MSChromatogram& chromatogram) { return self.raster(chromatogram); }, "chromatogram"_a, "Applies the resampling algorithm to an MSChromatogram")
        .def("raster_align", [](OpenMS::LinearResamplerAlign& self, OpenMS::MSSpectrum& spectrum, double start_pos, double end_pos) { return self.raster_align(spectrum, start_pos, end_pos); }, "spectrum"_a, "start_pos"_a, "end_pos"_a, "Resamples an MSSpectrum onto an explicit raster [start_pos, end_pos]")
        .def("raster_align", [](OpenMS::LinearResamplerAlign& self, OpenMS::MSChromatogram& chromatogram, double start_pos, double end_pos) { return self.raster_align(chromatogram, start_pos, end_pos); }, "chromatogram"_a, "start_pos"_a, "end_pos"_a, "Resamples an MSChromatogram onto an explicit raster [start_pos, end_pos]")
        .def("rasterExperiment", [](OpenMS::LinearResamplerAlign& self, OpenMS::MSExperiment& exp) { return self.rasterExperiment(exp); }, "exp"_a, "Resamples all spectra in an MSExperiment")
        ;
    def_ProgressLogger<OpenMS::LinearResamplerAlign>(linearresampleralign_class);

    // -----------------------------------------------------------------------
    // MRMAssay
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::MRMAssay, OpenMS::ProgressLogger>(m, "MRMAssay", 
        R"doc(
Generate assays from a TargetedExperiment
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::MRMAssay &>())
        .def("__copy__", [](const OpenMS::MRMAssay& self) { return OpenMS::MRMAssay(self); })
        .def("__deepcopy__", [](const OpenMS::MRMAssay& self, nb::dict) { return OpenMS::MRMAssay(self); }, "memo"_a)
        .def("restrictTransitions", [](OpenMS::MRMAssay& self, OpenMS::TargetedExperiment& exp, double lower_mz_limit, double upper_mz_limit, const std::vector<std::pair<double, double>>& swathes) { return self.restrictTransitions(exp, lower_mz_limit, upper_mz_limit, swathes); }, "exp"_a, "lower_mz_limit"_a, "upper_mz_limit"_a, "swathes"_a, 
            R"doc(
Restrict and filter transitions in a TargetedExperiment

:param exp: The input, unfiltered transitions
:param lower_mz_limit: The lower product m/z limit in Th
:param upper_mz_limit: The upper product m/z limit in Th
:param swathes: The swath window settings (to exclude fragment ions falling into the precursor isolation window)
)doc")
        .def("detectingTransitions", [](OpenMS::MRMAssay& self, OpenMS::TargetedExperiment& exp, int min_transitions, int max_transitions) { return self.detectingTransitions(exp, min_transitions, max_transitions); }, "exp"_a, "min_transitions"_a, "max_transitions"_a, 
            R"doc(
Select detecting fragment ions

:param exp: The input, unfiltered transitions
:param min_transitions: The minimum number of transitions required per assay
:param max_transitions: The maximum number of transitions required per assay
)doc")
        .def("filterMinMaxTransitionsCompound", [](OpenMS::MRMAssay& self, OpenMS::TargetedExperiment& exp, int min_transitions, int max_transitions) { return self.filterMinMaxTransitionsCompound(exp, min_transitions, max_transitions); }, "exp"_a, "min_transitions"_a, "max_transitions"_a, 
            R"doc(
Filters target and decoy transitions by intensity, only keeping the top N transitions

:param exp: The transition list which will be filtered
:param min_transitions: The minimum number of transitions required per assay (targets only)
:param max_transitions: The maximum number of transitions allowed per assay
)doc")
        .def("filterUnreferencedDecoysCompound", [](OpenMS::MRMAssay& self, OpenMS::TargetedExperiment& exp) { return self.filterUnreferencedDecoysCompound(exp); }, "exp"_a, 
            R"doc(
Filters decoy transitions, which do not have respective target transition
based on the transitionID.

References between targets and decoys will be constructed based on the transitionsID
and the "_decoy_" string. For example:

target: 84_CompoundName_[M+H]+_88_22
decoy: 84_CompoundName_decoy_[M+H]+_88_22

:param exp: The transition list which will be filtered
)doc")
        .def("reannotateTransitions", [](OpenMS::MRMAssay& self, OpenMS::TargetedExperiment& exp, double precursor_mz_threshold, double product_mz_threshold, const std::vector<std::string>& fragment_types, const std::vector<size_t>& fragment_charges, bool enable_specific_losses, bool enable_unspecific_losses, int round_decPow) { self.reannotateTransitions(exp, precursor_mz_threshold, product_mz_threshold, fragment_types, fragment_charges, enable_specific_losses, enable_unspecific_losses, round_decPow); }, "exp"_a, "precursor_mz_threshold"_a, "product_mz_threshold"_a, "fragment_types"_a, "fragment_charges"_a, "enable_specific_losses"_a, "enable_unspecific_losses"_a, "round_decPow"_a = -4, 
            R"doc(
Annotates and filters transitions in a TargetedExperiment

:param exp: The input, unfiltered transitions
:param precursor_mz_threshold: The precursor m/z threshold in Th for annotation
:param product_mz_threshold: The product m/z threshold in Th for annotation
:param fragment_types: The fragment types to consider for annotation
:param fragment_charges: The fragment charges to consider for annotation
:param enable_specific_losses: Whether specific neutral losses should be considered
:param enable_unspecific_losses: Whether unspecific neutral losses (H2O1, H3N1, C1H2N2, C1H2N1O1) should be considered
:param round_decPow: Round product m/z values to decimal power (default: -4)
)doc")
        .def("uisTransitions", [](OpenMS::MRMAssay& self, OpenMS::TargetedExperiment& exp, const std::vector<std::string>& fragment_types, const std::vector<size_t>& fragment_charges, bool enable_specific_losses, bool enable_unspecific_losses, bool enable_ms2_precursors, double mz_threshold, const std::vector<std::pair<double, double>>& swathes, int round_decPow, size_t max_num_alternative_localizations, int shuffle_seed, bool disable_decoy_transitions) { self.uisTransitions(exp, fragment_types, fragment_charges, enable_specific_losses, enable_unspecific_losses, enable_ms2_precursors, mz_threshold, swathes, round_decPow, max_num_alternative_localizations, shuffle_seed, disable_decoy_transitions); }, "exp"_a, "fragment_types"_a, "fragment_charges"_a, "enable_specific_losses"_a, "enable_unspecific_losses"_a, "enable_ms2_precursors"_a, "mz_threshold"_a, "swathes"_a, "round_decPow"_a = -4, "max_num_alternative_localizations"_a = 20, "shuffle_seed"_a = 1, "disable_decoy_transitions"_a = false,
            R"doc(
Annotate UIS / site-specific transitions

Performs the following actions:

- Step 1: For each peptide, compute all theoretical alternative peptidoforms; see transitions generateTargetInSilicoMap_()
- Step 2: Generate target identification transitions; see generateTargetAssays_()

- Step 3a: Generate decoy sequences that share peptidoform properties with targets; see generateDecoySequences_()
- Step 3b: Generate decoy in silico peptide map containing theoretical transition; see generateDecoyInSilicoMap_()
- Step 4: Generate decoy identification transitions; see generateDecoyAssays_()

The IPF algorithm uses the concept of "identification transitions" that
are used to discriminate different peptidoforms, these are generated in
this function.  In brief, the algorithm takes the existing set of
peptides and transitions and then appends these "identification
transitions" for targets and decoys. The novel transitions are set to be
non-detecting and non-quantifying and are annotated with the set of
peptidoforms to which they map.

:param exp: The input, unfiltered transitions
:param fragment_types: The fragment types to consider for annotation
:param fragment_charges: The fragment charges to consider for annotation
:param enable_specific_losses: Whether specific neutral losses should be considered
:param enable_unspecific_losses: Whether unspecific neutral losses (H2O1, H3N1, C1H2N2, C1H2N1O1) should be considered
:param enable_ms2_precursors: Whether MS2 precursors should be considered
:param mz_threshold: The product m/z threshold in Th for annotation
:param swathes: The swath window settings (to exclude fragment ions falling
:param round_decPow: Round product m/z values to decimal power (default: -4)
:param max_num_alternative_localizations: Maximum number of allowed peptide sequence permutations
:param shuffle_seed: Shuffle seed (default 1 for reproducible results; -1 selects a time-based seed)
:param disable_decoy_transitions: Whether to disable generation of decoy UIS transitions
)doc")
        ;

    // -----------------------------------------------------------------------
    // MRMDecoy
    // -----------------------------------------------------------------------
    auto mrmdecoy_class = nb::class_<OpenMS::MRMDecoy, OpenMS::DefaultParamHandler>(m, "MRMDecoy", 
        R"doc(
This class generates a TargetedExperiment object with decoys based on
a TargetedExperiment object
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::MRMDecoy &>())
        .def("__copy__", [](const OpenMS::MRMDecoy& self) { return OpenMS::MRMDecoy(self); })
        .def("__deepcopy__", [](const OpenMS::MRMDecoy& self, nb::dict) { return OpenMS::MRMDecoy(self); }, "memo"_a)
        .def_static("findFixedResidues", [](const std::string& sequence, bool keepN, bool keepC, const std::string& keep_const_pattern) { return OpenMS::MRMDecoy::findFixedResidues(sequence, keepN, keepC, keep_const_pattern); }, "sequence"_a, "keepN"_a, "keepC"_a, "keep_const_pattern"_a, 
            R"doc(
Find all residues in a sequence that should not be reversed / shuffled

:param sequence: The amino acid sequence
:param keepN: Whether to keep N terminus constant
:param keepC: Whether to keep C terminus constant
:param keep_const_pattern: A string containing the AA to not change (e.g. 'KRP')
)doc")
        .def("generateDecoys", [](const OpenMS::MRMDecoy& self,
                                  const OpenMS::TargetedExperiment& exp,
                                  const std::string& method,
                                  double aim_decoy_fraction,
                                  bool switchKR,
                                  const std::string& decoy_tag,
                                  int max_attempts,
                                  double identity_threshold,
                                  double precursor_mz_shift,
                                  double product_mz_shift,
                                  double product_mz_threshold,
                                  const std::vector<std::string>& fragment_types,
                                  const std::vector<size_t>& fragment_charges,
                                  bool enable_specific_losses,
                                  bool enable_unspecific_losses,
                                  int round_decPow,
                                  OpenMS::Int shuffle_seed) {
            OpenMS::TargetedExperiment dec;
            self.generateDecoys(exp, dec, method, aim_decoy_fraction, switchKR, decoy_tag,
                                max_attempts, identity_threshold, precursor_mz_shift,
                                product_mz_shift, product_mz_threshold, fragment_types,
                                fragment_charges, enable_specific_losses, enable_unspecific_losses,
                                round_decPow, shuffle_seed);
            return dec;
        }, "exp"_a, "method"_a, "aim_decoy_fraction"_a, "switchKR"_a, "decoy_tag"_a,
           "max_attempts"_a, "identity_threshold"_a, "precursor_mz_shift"_a,
           "product_mz_shift"_a, "product_mz_threshold"_a, "fragment_types"_a,
           "fragment_charges"_a, "enable_specific_losses"_a, "enable_unspecific_losses"_a,
           "round_decPow"_a = -4, "shuffle_seed"_a = 1,
           "Generate decoys from a TargetedExperiment (shuffle_seed=-1 uses time-based seeding)")
        ;
    def_ProgressLogger<OpenMS::MRMDecoy>(mrmdecoy_class);

    // -----------------------------------------------------------------------
    // MS2File
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::MS2File, OpenMS::ProgressLogger>(m, "MS2File", 
        R"doc(
MS2 input file adapter
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::MS2File &>())
        .def("__copy__", [](const OpenMS::MS2File& self) { return OpenMS::MS2File(self); })
        .def("__deepcopy__", [](const OpenMS::MS2File& self, nb::dict) { return OpenMS::MS2File(self); }, "memo"_a)
        .def("load", [](OpenMS::MS2File& self, const std::string& filename, OpenMS::MSExperiment& exp) { self.load(filename, exp); }, "filename"_a, "exp"_a, "Load MS2 file")
        ;

    // -----------------------------------------------------------------------
    // MSDataCachedConsumer
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::MSDataCachedConsumer, OpenMS::Internal::CachedMzMLHandler>(m, "MSDataCachedConsumer", 
        R"doc(
Transforming and cached writing consumer of MS data

Is able to transform a spectrum on the fly while it is read using a
function pointer that can be set on the object. The spectra is then
cached to disk using the functions provided in CachedMzMLHandler.
)doc")
        .def(nb::init<std::string, bool>(), "filename"_a, "clear_data"_a = true)
        .def("consumeSpectrum", [](OpenMS::MSDataCachedConsumer& self, OpenMS::MSSpectrum& s) { return self.consumeSpectrum(s); }, "s"_a, 
            R"doc(
Write a spectrum to the output file

May delete data from spectrum (if clearData is set)
)doc")
        .def("consumeChromatogram", [](OpenMS::MSDataCachedConsumer& self, OpenMS::MSChromatogram& c) { return self.consumeChromatogram(c); }, "c"_a, 
            R"doc(
Write a chromatogram to the output file

May delete data from chromatogram (if clearData is set)
)doc")
        .def("setExpectedSize", [](OpenMS::MSDataCachedConsumer& self, size_t p0, size_t p1) { return self.setExpectedSize(p0, p1); }, "expectedSpectra"_a, "expectedChromatograms"_a)
        .def("setExperimentalSettings", [](OpenMS::MSDataCachedConsumer& self, const OpenMS::ExperimentalSettings& p0) { return self.setExperimentalSettings(p0); }, "exp"_a)
        ;

    // -----------------------------------------------------------------------
    // MapAlignmentAlgorithmIdentification
    // -----------------------------------------------------------------------
    auto mapalignmentalgorithmidentification_class = nb::class_<OpenMS::MapAlignmentAlgorithmIdentification, OpenMS::DefaultParamHandler>(m, "MapAlignmentAlgorithmIdentification", 
        R"doc(
A map alignment algorithm based on peptide identifications from MS2
spectra
)doc")
        .def(nb::init<>())
        .def("setReference", [](OpenMS::MapAlignmentAlgorithmIdentification& self, const OpenMS::FeatureMap& ref) { self.setReference(ref); }, "ref"_a, "Sets the reference for alignment (FeatureMap)")
        .def("setReference", [](OpenMS::MapAlignmentAlgorithmIdentification& self, const OpenMS::ConsensusMap& ref) { self.setReference(ref); }, "ref"_a, "Sets the reference for alignment (ConsensusMap)")
        .def("setReference", [](OpenMS::MapAlignmentAlgorithmIdentification& self, const OpenMS::PeptideIdentificationList& ref) { self.setReference(ref); }, "ref"_a, "Sets the reference for alignment (peptide identifications)")
        .def("setReference", [](OpenMS::MapAlignmentAlgorithmIdentification& self, const OpenMS::IdentificationData& ref) { self.setReference(ref); }, "ref"_a, "Sets the reference for alignment (IdentificationData)")
        .def("align", [](OpenMS::MapAlignmentAlgorithmIdentification& self, const OpenMS::FeatureMap& map) {
            std::vector<OpenMS::FeatureMap> maps = {map};
            std::vector<OpenMS::TransformationDescription> trafos;
            self.align(maps, trafos);
            return trafos.empty() ? OpenMS::TransformationDescription() : trafos[0];
        }, "map"_a, "Aligns a FeatureMap and returns the transformation")
        .def("align", [](OpenMS::MapAlignmentAlgorithmIdentification& self, const OpenMS::ConsensusMap& map) {
            std::vector<OpenMS::ConsensusMap> maps = {map};
            std::vector<OpenMS::TransformationDescription> trafos;
            self.align(maps, trafos);
            return trafos.empty() ? OpenMS::TransformationDescription() : trafos[0];
        }, "map"_a, "Aligns a ConsensusMap and returns the transformation")
        // Several maps at once. These overloads must follow the single-map ones: an empty
        // FeatureMap or ConsensusMap is also an empty sequence of maps.
        .def("align", [](OpenMS::MapAlignmentAlgorithmIdentification& self, const std::vector<OpenMS::FeatureMap>& maps, int reference_index) {
            std::vector<OpenMS::TransformationDescription> trafos;
            self.align(maps, trafos, reference_index);
            return trafos;
        }, "maps"_a, "reference_index"_a = -1,
            "Aligns several FeatureMaps and returns one transformation per map. With reference_index >= 0, maps[reference_index] is the reference; with -1, the reference set with setReference() is used, or else the one chosen by parameter 'auto_reference' (by default the map that shares the most identified sequences with every other map)")
        .def("align", [](OpenMS::MapAlignmentAlgorithmIdentification& self, const std::vector<OpenMS::ConsensusMap>& maps, int reference_index) {
            std::vector<OpenMS::TransformationDescription> trafos;
            self.align(maps, trafos, reference_index);
            return trafos;
        }, "maps"_a, "reference_index"_a = -1, "Aligns several ConsensusMaps and returns one transformation per map; see the FeatureMap overload")
        .def("align", [](OpenMS::MapAlignmentAlgorithmIdentification& self, const std::vector<OpenMS::PeptideIdentificationList>& maps, int reference_index) {
            std::vector<OpenMS::TransformationDescription> trafos;
            self.align(maps, trafos, reference_index);
            return trafos;
        }, "maps"_a, "reference_index"_a = -1, "Aligns several runs of peptide identifications and returns one transformation per run; see the FeatureMap overload")
        .def("align", [](OpenMS::MapAlignmentAlgorithmIdentification& self, const std::vector<OpenMS::IdentificationData>& maps, int reference_index) {
            std::vector<OpenMS::TransformationDescription> trafos;
            self.align(maps, trafos, reference_index);
            return trafos;
        }, "maps"_a, "reference_index"_a = -1, "Aligns several IdentificationData datasets and returns one transformation per dataset; see the FeatureMap overload")
        // The pyOpenMS 3.5 form, which fills the list passed as 'transformations'
        .def("align", [](OpenMS::MapAlignmentAlgorithmIdentification& self, const std::vector<OpenMS::FeatureMap>& maps, nb::list transformations, int reference_index) {
            std::vector<OpenMS::TransformationDescription> trafos;
            self.align(maps, trafos, reference_index);
            transformations.clear();
            for (auto& trafo : trafos) transformations.append(nb::cast(std::move(trafo)));
        }, "maps"_a, "transformations"_a, "reference_index"_a = -1)
        .def("align", [](OpenMS::MapAlignmentAlgorithmIdentification& self, const std::vector<OpenMS::ConsensusMap>& maps, nb::list transformations, int reference_index) {
            std::vector<OpenMS::TransformationDescription> trafos;
            self.align(maps, trafos, reference_index);
            transformations.clear();
            for (auto& trafo : trafos) transformations.append(nb::cast(std::move(trafo)));
        }, "maps"_a, "transformations"_a, "reference_index"_a = -1)
        ;
    def_ProgressLogger<OpenMS::MapAlignmentAlgorithmIdentification>(mapalignmentalgorithmidentification_class);

    // -----------------------------------------------------------------------
    // MapAlignmentAlgorithmPoseClustering
    // -----------------------------------------------------------------------
    auto mapalignmentalgorithmposeclustering_class = nb::class_<OpenMS::MapAlignmentAlgorithmPoseClustering, OpenMS::DefaultParamHandler>(m, "MapAlignmentAlgorithmPoseClustering", 
        R"doc(
A map alignment algorithm based on pose clustering
)doc")
        .def(nb::init<>())
        .def("setReference", [](OpenMS::MapAlignmentAlgorithmPoseClustering& self, const OpenMS::FeatureMap& ref) { self.setReference(ref); }, "ref"_a, "Sets the reference map for alignment (FeatureMap)")
        .def("setReference", [](OpenMS::MapAlignmentAlgorithmPoseClustering& self, const OpenMS::PeakMap& ref) { self.setReference(ref); }, "ref"_a, "Sets the reference map for alignment (PeakMap)")
        .def("align", [](OpenMS::MapAlignmentAlgorithmPoseClustering& self, const OpenMS::FeatureMap& map) {
            OpenMS::TransformationDescription trafo;
            self.align(map, trafo);
            return trafo;
        }, "map"_a, "Aligns a FeatureMap to the reference and returns the transformation")
        .def("align", [](OpenMS::MapAlignmentAlgorithmPoseClustering& self, const OpenMS::PeakMap& map) {
            OpenMS::TransformationDescription trafo;
            self.align(map, trafo);
            return trafo;
        }, "map"_a, "Aligns a PeakMap to the reference and returns the transformation")
        ;
    def_ProgressLogger<OpenMS::MapAlignmentAlgorithmPoseClustering>(mapalignmentalgorithmposeclustering_class);

    // -----------------------------------------------------------------------
    // MascotGenericFile
    // -----------------------------------------------------------------------
    auto mascotgenericfile_class = nb::class_<OpenMS::MascotGenericFile, OpenMS::ProgressLogger>(m, "MascotGenericFile", 
        R"doc(
Read/write Mascot generic files (MGF)
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::MascotGenericFile &>())
        .def("__copy__", [](const OpenMS::MascotGenericFile& self) { return OpenMS::MascotGenericFile(self); })
        .def("__deepcopy__", [](const OpenMS::MascotGenericFile& self, nb::dict) { return OpenMS::MascotGenericFile(self); }, "memo"_a)
        .def("store", [](OpenMS::MascotGenericFile& self, const std::string& filename, const OpenMS::MSExperiment& experiment, bool compact) { return self.store(filename, experiment, compact); }, "filename"_a, "experiment"_a, "compact"_a = false)
        .def("getHTTPPeakListEnclosure", [](const OpenMS::MascotGenericFile& self, const std::string& filename) { return self.getHTTPPeakListEnclosure(filename); }, "filename"_a, 
            R"doc(
Enclosing Strings of the peak list body for HTTP submission

Can be used to embed custom content into HTTP submission (when writing only the MGF header in HTTP format and then
adding the peaks (in whatever format, e.g. mzXML) enclosed in this body
The `filename` can later be found in the Mascot response
)doc")
        .def("load", [](OpenMS::MascotGenericFile& self, const std::string& filename, OpenMS::MSExperiment& exp) { self.load(filename, exp); }, "filename"_a, "exp"_a, "Load MGF file")
        ;
    def_DefaultParamHandler<OpenMS::MascotGenericFile>(mascotgenericfile_class);

    // -----------------------------------------------------------------------
    // MassTraceDetection
    // -----------------------------------------------------------------------
    auto masstracedetection_class = nb::class_<OpenMS::MassTraceDetection, OpenMS::DefaultParamHandler>(m, "MassTraceDetection", 
        R"doc(
A mass trace extraction method that gathers peaks similar in m/z and
moving along retention time
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::MassTraceDetection &>())
        .def("__copy__", [](const OpenMS::MassTraceDetection& self) { return OpenMS::MassTraceDetection(self); })
        .def("__deepcopy__", [](const OpenMS::MassTraceDetection& self, nb::dict) { return OpenMS::MassTraceDetection(self); }, "memo"_a)
        .def("run", [](OpenMS::MassTraceDetection& self, const OpenMS::PeakMap& input, size_t max_traces) {
            std::vector<OpenMS::MassTrace> found_masstraces;
            self.run(input, found_masstraces, max_traces);
            return found_masstraces;
        }, "input"_a, "max_traces"_a = 0,
            R"doc(Main method of MassTraceDetection. Extracts mass traces of a MSExperiment.

:param input: MSExperiment (PeakMap) holding the raw data
:param max_traces: Maximum number of mass traces to extract (0 = no limit)
:return: List of found MassTrace objects
)doc")
        ;
    def_ProgressLogger<OpenMS::MassTraceDetection>(masstracedetection_class);

    // -----------------------------------------------------------------------
    // MasstraceCorrelator
    // -----------------------------------------------------------------------
    auto masstracecorrelator_class = nb::class_<OpenMS::MasstraceCorrelator, OpenMS::DefaultParamHandler>(m, "MasstraceCorrelator", 
        R"doc(
Correlates individual masstraces found in mass spectrometric maps
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::MasstraceCorrelator &>())
        .def("__copy__", [](const OpenMS::MasstraceCorrelator& self) { return OpenMS::MasstraceCorrelator(self); })
        .def("__deepcopy__", [](const OpenMS::MasstraceCorrelator& self, nb::dict) { return OpenMS::MasstraceCorrelator(self); }, "memo"_a)
        .def("createPseudoSpectra", [](OpenMS::MasstraceCorrelator& self, const OpenMS::ConsensusMap& map, OpenMS::MSExperiment& pseudo_spectra, size_t min_peak_nr, double min_correlation, int max_lag, double max_rt_apex_difference) { return self.createPseudoSpectra(map, pseudo_spectra, min_peak_nr, min_correlation, max_lag, max_rt_apex_difference); }, "map"_a, "pseudo_spectra"_a, "min_peak_nr"_a, "min_correlation"_a, "max_lag"_a, "max_rt_apex_difference"_a, 
            R"doc(
Compute pseudo-spectra from a set of (MS2) masstraces

This function will take a set of masstraces (consensus map) as input and
produce a vector of pseudo spectra as output (pseudo_spectra result
vector).

It basically makes an all-vs-all comparison of all masstraces against
each other and scores them on how similar they are in their mass traces.

This assumes that the consensus feature is only from one (SWATH) map
This assumes that the consensus map is sorted by intensity
)doc")
        ;
    def_ProgressLogger<OpenMS::MasstraceCorrelator>(masstracecorrelator_class);

    // -----------------------------------------------------------------------
    // MetaboliteSpectralMatching
    // -----------------------------------------------------------------------
    auto metabolitespectralmatching_class = nb::class_<OpenMS::MetaboliteSpectralMatching, OpenMS::DefaultParamHandler>(m, "MetaboliteSpectralMatching", "OpenMS class MetaboliteSpectralMatching")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::MetaboliteSpectralMatching &>())
        .def("__copy__", [](const OpenMS::MetaboliteSpectralMatching& self) { return OpenMS::MetaboliteSpectralMatching(self); })
        .def("__deepcopy__", [](const OpenMS::MetaboliteSpectralMatching& self, nb::dict) { return OpenMS::MetaboliteSpectralMatching(self); }, "memo"_a)
        .def_static("computeHyperScore", [](double fragment_mass_error, bool fragment_mass_tolerance_unit_ppm, const OpenMS::MSSpectrum& exp_spectrum, const OpenMS::MSSpectrum& db_spectrum, double mz_lower_bound, bool use_mass_accuracy) { return OpenMS::MetaboliteSpectralMatching::computeHyperScore(fragment_mass_error, fragment_mass_tolerance_unit_ppm, exp_spectrum, db_spectrum, mz_lower_bound, use_mass_accuracy); }, "fragment_mass_error"_a, "fragment_mass_tolerance_unit_ppm"_a, "exp_spectrum"_a, "db_spectrum"_a, "mz_lower_bound"_a = 0.0, "use_mass_accuracy"_a = false)
        .def_static("computeHyperScoreWithAnnotations", [](double fragment_mass_error, bool fragment_mass_tolerance_unit_ppm, const OpenMS::MSSpectrum& exp_spectrum, const OpenMS::MSSpectrum& db_spectrum, double mz_lower_bound, bool use_mass_accuracy) {
            std::vector<OpenMS::PeptideHit::PeakAnnotation> annotations;
            auto score = OpenMS::MetaboliteSpectralMatching::computeHyperScore(fragment_mass_error, fragment_mass_tolerance_unit_ppm, exp_spectrum, db_spectrum, annotations, mz_lower_bound, use_mass_accuracy);
            return nb::make_tuple(score, annotations);
        }, "fragment_mass_error"_a, "fragment_mass_tolerance_unit_ppm"_a, "exp_spectrum"_a, "db_spectrum"_a, "mz_lower_bound"_a = 0.0, "use_mass_accuracy"_a = false)
        .def("run", [](OpenMS::MetaboliteSpectralMatching& self, OpenMS::MSExperiment& p0, OpenMS::MSExperiment& p1, OpenMS::MzTab& p2) {
            std::string out_spectra;
            self.run(p0, p1, p2, out_spectra);
            return out_spectra;
        }, "msexp"_a, "spec_db"_a, "mztab_out"_a)
        ;
    metabolitespectralmatching_class
        .def_static("computeMVHScore", [](double tolerance, bool ppm, const OpenMS::MSSpectrum& experimental, const OpenMS::MSSpectrum& theoretical, OpenMS::Size classes, double tic, double lower, bool accuracy, bool single) {
            return OpenMS::MetaboliteSpectralMatching::computeMVHScore(tolerance, ppm, experimental, theoretical, classes, tic, lower, accuracy, single);
        }, "fragment_mass_error"_a, "fragment_mass_tolerance_unit_ppm"_a, "exp_spectrum"_a, "db_spectrum"_a,
           "num_intensity_classes"_a = 3, "tic_fraction"_a = 0.98, "mz_lower_bound"_a = 0.0,
           "use_mass_accuracy"_a = true, "single_peak_credit"_a = true)
        .def_static("computeMVHScoreWithAnnotations", [](double tolerance, bool ppm, const OpenMS::MSSpectrum& experimental, const OpenMS::MSSpectrum& theoretical, OpenMS::Size classes, double tic, double lower, bool accuracy, bool single) {
            std::vector<OpenMS::PeptideHit::PeakAnnotation> annotations;
            const double score = OpenMS::MetaboliteSpectralMatching::computeMVHScore(tolerance, ppm, experimental, theoretical, annotations, classes, tic, lower, accuracy, single);
            return nb::make_tuple(score, annotations);
        }, "fragment_mass_error"_a, "fragment_mass_tolerance_unit_ppm"_a, "exp_spectrum"_a, "db_spectrum"_a,
           "num_intensity_classes"_a = 3, "tic_fraction"_a = 0.98, "mz_lower_bound"_a = 0.0,
           "use_mass_accuracy"_a = true, "single_peak_credit"_a = true);
    def_ProgressLogger<OpenMS::MetaboliteSpectralMatching>(metabolitespectralmatching_class);

    // -----------------------------------------------------------------------
    // MorphologicalFilter
    // -----------------------------------------------------------------------
    auto morphologicalfilter_class = nb::class_<OpenMS::MorphologicalFilter, OpenMS::ProgressLogger>(m, "MorphologicalFilter", 
        R"doc(
An iterator wrapper to access peak intensities instead of the peak
itself
)doc")
        .def(nb::init<>())
        .def("filter", [](OpenMS::MorphologicalFilter& self, OpenMS::MSSpectrum& spectrum) { return self.filter(spectrum); }, "spectrum"_a, 
            R"doc(
Applies the morphological filtering operation to an MSSpectrum

If the size of the structuring element is given in 'Thomson', the number of data points for
the structuring element is computed as follows:

    - The data points are assumed to be uniformly spaced.  We compute the
        average spacing from the position of the first and the last peak and the
        total number of peaks in the input range
    - The number of data points in the structuring element is computed
        from struc_size and the average spacing, and rounded up to an odd
        number
)doc")
        .def("filterExperiment", [](OpenMS::MorphologicalFilter& self, OpenMS::MSExperiment& exp) { return self.filterExperiment(exp); }, "exp"_a, 
            R"doc(
Applies the morphological filtering operation to an MSExperiment

The size of the structuring element is computed for each spectrum individually, if it is given in 'Thomson'
See the filtering method for MSSpectrum for details
)doc")
        ;
    def_DefaultParamHandler<OpenMS::MorphologicalFilter>(morphologicalfilter_class);

    // -----------------------------------------------------------------------
    // OpenPepXLAlgorithm
    // -----------------------------------------------------------------------
    auto openpepxlalgorithm_class = nb::class_<OpenMS::OpenPepXLAlgorithm, OpenMS::DefaultParamHandler>(m, "OpenPepXLAlgorithm", 
        R"doc(
Search for peptide pairs linked with a labeled cross-linker
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::OpenPepXLAlgorithm &>())
        .def("__copy__", [](const OpenMS::OpenPepXLAlgorithm& self) { return OpenMS::OpenPepXLAlgorithm(self); })
        .def("__deepcopy__", [](const OpenMS::OpenPepXLAlgorithm& self, nb::dict) { return OpenMS::OpenPepXLAlgorithm(self); }, "memo"_a)
        .def("run", [](OpenMS::OpenPepXLAlgorithm& self,
                OpenMS::PeakMap& unprocessed_spectra,
                OpenMS::ConsensusMap& cfeatures,
                std::vector<OpenMS::FASTAFile::FASTAEntry>& fasta_db,
                std::vector<OpenMS::ProteinIdentification>& protein_ids,
                OpenMS::PeptideIdentificationList& peptide_ids,
                OpenMS::OPXLDataStructs::PreprocessedPairSpectra& preprocessed_pair_spectra,
                std::vector<std::pair<size_t, size_t>>& spectrum_pairs,
                std::vector<std::vector<OpenMS::OPXLDataStructs::CrossLinkSpectrumMatch>>& all_top_csms,
                OpenMS::PeakMap& spectra) {
            return self.run(unprocessed_spectra, cfeatures, fasta_db, protein_ids, peptide_ids,
                preprocessed_pair_spectra, spectrum_pairs, all_top_csms, spectra);
        }, "unprocessed_spectra"_a, "cfeatures"_a, "fasta_db"_a, "protein_ids"_a,
           "peptide_ids"_a, "preprocessed_pair_spectra"_a, "spectrum_pairs"_a,
           "all_top_csms"_a, "spectra"_a,
           "Run the OpenPepXL cross-link search algorithm")
        ;
    // ExitCodes enum nested under OpenPepXLAlgorithm
    nb::enum_<OpenMS::OpenPepXLAlgorithm::ExitCodes>(openpepxlalgorithm_class, "ExitCodes", nb::is_arithmetic())
        .value("EXECUTION_OK", OpenMS::OpenPepXLAlgorithm::ExitCodes::EXECUTION_OK)
        .value("ILLEGAL_PARAMETERS", OpenMS::OpenPepXLAlgorithm::ExitCodes::ILLEGAL_PARAMETERS)
        .value("UNEXPECTED_RESULT", OpenMS::OpenPepXLAlgorithm::ExitCodes::UNEXPECTED_RESULT)
        .value("INCOMPATIBLE_INPUT_DATA", OpenMS::OpenPepXLAlgorithm::ExitCodes::INCOMPATIBLE_INPUT_DATA)
        ;

    // -----------------------------------------------------------------------
    // PEFFFile
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::PEFFFile, OpenMS::ProgressLogger>(m, "PEFFFile", 
        R"doc(
File adapter for PEFF (PSI Extended FASTA Format) files
PEFF extends FASTA with rich annotations for modifications, variants,
processed regions, and proteoforms.
Usage:

.. code-block:: python

  # Batch loading: load() returns a tuple (entries, headers)
  peff = PEFFFile()
  entries, headers = peff.load("proteins.peff")
  for entry in entries:
      print(entry.identifier, len(entry.modifications))
  # Streaming (memory-efficient for large files)
  peff = PEFFFile()
  peff.readStart("proteins.peff")
  entry = PEFFEntry()
  while peff.readNext(entry):
      print(entry.identifier)
)doc")
        .def(nb::init<>())
        .def("load", [](const OpenMS::PEFFFile& self, const std::string& filename) { std::vector<OpenMS::PEFFEntry> entries; std::vector<OpenMS::PEFFDatabaseMetadata> headers; self.load(filename, entries, headers); return std::make_tuple(entries, headers); }, "filename"_a, 
            R"doc(
Loads a PEFF file and stores entries and headers

:param filename: The PEFF file to load
:return: Tuple of (entries, headers): the PEFF entries and the database metadata
)doc")
        .def("readStart", [](OpenMS::PEFFFile& self, const std::string& filename) { return self.readStart(filename); }, "filename"_a, 
            R"doc(
Prepares a PEFF file for streamed reading using readNext()

:param filename: The PEFF file to read

:raises:
    Exception:FileNotFound is thrown if the file does not exist
    Exception:FileNotReadable is thrown if the file cannot be read
)doc")
        .def("readNext", [](OpenMS::PEFFFile& self, OpenMS::PEFFEntry& entry) { return self.readNext(entry); }, "entry"_a, 
            R"doc(
Reads the next PEFF entry from the file

:param entry: Output for the next entry
:return: True if an entry was read, False if EOF was reached
:raises:
  Exception:ParseError is thrown if parsing fails
)doc")
        .def("getHeaders", [](const OpenMS::PEFFFile& self) -> std::vector<OpenMS::PEFFDatabaseMetadata> { return self.getHeaders(); }, "Returns a copy of the headers parsed during readStart()")
        .def("atEnd", [](const OpenMS::PEFFFile& self) { return self.atEnd(); }, "Returns True if the end of the file has been reached")
        .def("writeStart", [](OpenMS::PEFFFile& self, const std::string& filename, const OpenMS::PEFFDatabaseMetadata& header) { return self.writeStart(filename, header); }, "filename"_a, "header"_a, "Prepares a PEFF file for streamed writing using writeNext()")
        .def("writeStart", [](OpenMS::PEFFFile& self, const std::string& filename, const std::vector<OpenMS::PEFFDatabaseMetadata>& headers) { return self.writeStart(filename, headers); }, "filename"_a, "headers"_a, "Prepares a PEFF file for streamed writing using writeNext()")
        .def("writeNext", [](OpenMS::PEFFFile& self, const OpenMS::PEFFEntry& entry) { return self.writeNext(entry); }, "entry"_a, "Writes the next PEFF entry to the file")
        .def("writeEnd", [](OpenMS::PEFFFile& self) { return self.writeEnd(); }, "Closes the output file (called automatically in the destructor)")
        .def_static("isPEFFFile", [](const std::string& filename) { return OpenMS::PEFFFile::isPEFFFile(filename); }, "filename"_a)
        .def_static("toProForma", [](const OpenMS::PEFFEntry& entry) { return OpenMS::PEFFFile::toProForma(entry); }, "entry"_a)
        .def("store", [](const OpenMS::PEFFFile& self, const std::string& filename, const std::vector<OpenMS::PEFFEntry>& entries, const OpenMS::PEFFDatabaseMetadata& header) { self.store(filename, entries, header); }, "filename"_a, "entries"_a, "header"_a, "Store PEFF file with single header")
        .def("store", [](const OpenMS::PEFFFile& self, const std::string& filename, const std::vector<OpenMS::PEFFEntry>& entries, const std::vector<OpenMS::PEFFDatabaseMetadata>& headers) { self.store(filename, entries, headers); }, "filename"_a, "entries"_a, "headers"_a, "Store PEFF file with multiple headers")
        ;

    // -----------------------------------------------------------------------
    // PeakBoundary (PeakPickerHiRes::PeakBoundary)
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::PeakPickerHiRes::PeakBoundary>(m, "PeakBoundary",
        "Peak boundary information from PeakPickerHiRes")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::PeakPickerHiRes::PeakBoundary &>())
        .def("__copy__", [](const OpenMS::PeakPickerHiRes::PeakBoundary& self) { return OpenMS::PeakPickerHiRes::PeakBoundary(self); })
        .def("__deepcopy__", [](const OpenMS::PeakPickerHiRes::PeakBoundary& self, nb::dict) { return OpenMS::PeakPickerHiRes::PeakBoundary(self); }, "memo"_a)
        .def_rw("mz_min", &OpenMS::PeakPickerHiRes::PeakBoundary::mz_min)
        .def_rw("mz_max", &OpenMS::PeakPickerHiRes::PeakBoundary::mz_max)
        ;

    // -----------------------------------------------------------------------
    // PeakPickerHiRes
    // -----------------------------------------------------------------------
    auto peakpickerhires_class = nb::class_<OpenMS::PeakPickerHiRes, OpenMS::DefaultParamHandler>(m, "PeakPickerHiRes", 
        R"doc(
This class implements a fast peak-picking algorithm best suited for
high resolution MS data (FT-ICR-MS, Orbitrap). In high resolution
data, the signals of ions with similar mass-to-charge ratios (m/z)
exhibit little or no overlapping and therefore allow for a clear
separation. Furthermore, ion signals tend to show well-defined peak
shapes with narrow peak width
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::PeakPickerHiRes &>())
        .def("__copy__", [](const OpenMS::PeakPickerHiRes& self) { return OpenMS::PeakPickerHiRes(self); })
        .def("__deepcopy__", [](const OpenMS::PeakPickerHiRes& self, nb::dict) { return OpenMS::PeakPickerHiRes(self); }, "memo"_a)
        .def("pick", [](const OpenMS::PeakPickerHiRes& self, const OpenMS::MSSpectrum& input, OpenMS::MSSpectrum& output) { return self.pick(input, output); }, "input"_a, "output"_a)
        .def("pick", [](const OpenMS::PeakPickerHiRes& self, const OpenMS::MSChromatogram& input, OpenMS::MSChromatogram& output) { return self.pick(input, output); }, "input"_a, "output"_a)
        .def("pick", [](const OpenMS::PeakPickerHiRes& self, const OpenMS::Mobilogram& input, OpenMS::Mobilogram& output) { return self.pick(input, output); }, "input"_a, "output"_a)
        .def("pick", [](const OpenMS::PeakPickerHiRes& self, const OpenMS::MSSpectrum& input, OpenMS::MSSpectrum& output, bool check_spacings) {
            std::vector<OpenMS::PeakPickerHiRes::PeakBoundary> boundaries;
            self.pick(input, output, boundaries, check_spacings);
            return boundaries;
        }, "input"_a, "output"_a, "check_spacings"_a)
        .def("pick", [](const OpenMS::PeakPickerHiRes& self, const OpenMS::MSChromatogram& input, OpenMS::MSChromatogram& output, bool check_spacings) {
            std::vector<OpenMS::PeakPickerHiRes::PeakBoundary> boundaries;
            self.pick(input, output, boundaries, check_spacings);
            return boundaries;
        }, "input"_a, "output"_a, "check_spacings"_a)
        .def("pick", [](const OpenMS::PeakPickerHiRes& self, const OpenMS::Mobilogram& input, OpenMS::Mobilogram& output, bool check_spacings) {
            std::vector<OpenMS::PeakPickerHiRes::PeakBoundary> boundaries;
            self.pick(input, output, boundaries, check_spacings);
            return boundaries;
        }, "input"_a, "output"_a, "check_spacings"_a)
        .def("pickExperiment", [](const OpenMS::PeakPickerHiRes& self, OpenMS::PeakMap& input, bool check_spectrum_type) {
            OpenMS::PeakMap output;
            self.pickExperiment(input, output, check_spectrum_type);
            return output;
        }, "input"_a, "check_spectrum_type"_a = true, "Picks peaks in a full experiment (MSExperiment)")
        ;
    def_ProgressLogger<OpenMS::PeakPickerHiRes>(peakpickerhires_class);

    // -----------------------------------------------------------------------
    // PeakPickerIterative
    // -----------------------------------------------------------------------
    auto peakpickeriterative_class = nb::class_<OpenMS::PeakPickerIterative, OpenMS::DefaultParamHandler>(m, "PeakPickerIterative", 
        R"doc(
Iterative peak picker that uses seed-based centroiding to detect and
integrate peaks in profile spectra
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::PeakPickerIterative &>())
        .def("__copy__", [](const OpenMS::PeakPickerIterative& self) { return OpenMS::PeakPickerIterative(self); })
        .def("__deepcopy__", [](const OpenMS::PeakPickerIterative& self, nb::dict) { return OpenMS::PeakPickerIterative(self); }, "memo"_a)
        .def("pick", [](OpenMS::PeakPickerIterative& self, const OpenMS::MSSpectrum& input, OpenMS::MSSpectrum& output) { return self.pick(input, output); }, "input"_a, "output"_a, 
            R"doc(
This will pick one single spectrum. The PeakPickerHiRes is used to
generate seeds, these seeds are then used to re-center the mass and
compute peak width and integrated intensity of the peak

Finally, other peaks that would fall within the primary peak are
discarded

The output are the remaining peaks
)doc")
        .def("pickExperiment", [](OpenMS::PeakPickerIterative& self, const OpenMS::MSExperiment& input, OpenMS::MSExperiment& output) { return self.pickExperiment(input, output); }, "input"_a, "output"_a)
        ;
    def_ProgressLogger<OpenMS::PeakPickerIterative>(peakpickeriterative_class);

    // -----------------------------------------------------------------------
    // PeptideIndexing
    // -----------------------------------------------------------------------
    auto peptideindexing_class = nb::class_<OpenMS::PeptideIndexing, OpenMS::DefaultParamHandler>(m, "PeptideIndexing", 
        R"doc(
Refreshes the protein references for all peptide hits in a vector of PeptideIdentifications and adds target/decoy information

All peptide and protein hits are annotated with target/decoy information, using the meta value "target_decoy". For proteins the possible values are "target" and "decoy",
depending on whether the protein accession contains the decoy pattern (parameter `decoy_string`) as a suffix or prefix, respectively (see parameter `prefix`).
For peptides, the possible values are "target", "decoy" and "target+decoy", depending on whether the peptide sequence is found only in target proteins,
only in decoy proteins, or in both. The target/decoy information is crucial for the @ref TOPP_FalseDiscoveryRate tool.
(For FDR calculations, "target+decoy" peptide hits count as target hits.)
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::PeptideIndexing &>())
        .def("__copy__", [](const OpenMS::PeptideIndexing& self) { return OpenMS::PeptideIndexing(self); })
        .def("__deepcopy__", [](const OpenMS::PeptideIndexing& self, nb::dict) { return OpenMS::PeptideIndexing(self); }, "memo"_a)
        .def("run", [](OpenMS::PeptideIndexing& self, std::vector<OpenMS::FASTAFile::FASTAEntry> proteins, std::vector<OpenMS::ProteinIdentification> prot_ids, OpenMS::PeptideIdentificationList& pep_ids) {
            decltype(self.run(proteins, prot_ids, pep_ids)) result;
            { nb::gil_scoped_release release; result = self.run(proteins, prot_ids, pep_ids); }
            return nb::make_tuple(result, proteins, prot_ids);
        }, "proteins"_a, "prot_ids"_a, "pep_ids"_a)
        .def("run", [](OpenMS::PeptideIndexing& self, const std::string& fasta_file, std::vector<OpenMS::ProteinIdentification> prot_ids, OpenMS::PeptideIdentificationList& pep_ids) {
            OpenMS::FASTAContainer<OpenMS::TFI_File> proteins(fasta_file);
            decltype(self.run(proteins, prot_ids, pep_ids)) result;
            { nb::gil_scoped_release release; result = self.run(proteins, prot_ids, pep_ids); }
            return nb::make_tuple(result, prot_ids);
        }, "fasta_file"_a, "prot_ids"_a, "pep_ids"_a,
            "Re-index peptide identifications against a FASTA file that is read in chunks (for databases too large for memory). Returns (exit_code, prot_ids)")
        .def("getDecoyString", [](const OpenMS::PeptideIndexing& self) { return self.getDecoyString(); })
        .def("isPrefix", [](const OpenMS::PeptideIndexing& self) { return self.isPrefix(); })
        ;
    // ExitCodes enum nested under PeptideIndexing
    nb::enum_<OpenMS::PeptideIndexing::ExitCodes>(peptideindexing_class, "ExitCodes", nb::is_arithmetic())
        .value("EXECUTION_OK", OpenMS::PeptideIndexing::ExitCodes::EXECUTION_OK)
        .value("DATABASE_EMPTY", OpenMS::PeptideIndexing::ExitCodes::DATABASE_EMPTY)
        .value("PEPTIDE_IDS_EMPTY", OpenMS::PeptideIndexing::ExitCodes::PEPTIDE_IDS_EMPTY)
        .value("ILLEGAL_PARAMETERS", OpenMS::PeptideIndexing::ExitCodes::ILLEGAL_PARAMETERS)
        .value("UNEXPECTED_RESULT", OpenMS::PeptideIndexing::ExitCodes::UNEXPECTED_RESULT)
        ;

    // -----------------------------------------------------------------------
    // OpenSearchModificationAnalysis — nested structs as top-level classes
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::OpenSearchModificationAnalysis::ModificationPattern>(m, "ModificationPattern",
        "Stores details of a modification pattern found in the data")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::OpenSearchModificationAnalysis::ModificationPattern&>())
        .def("__copy__", [](const OpenMS::OpenSearchModificationAnalysis::ModificationPattern& self) { return OpenMS::OpenSearchModificationAnalysis::ModificationPattern(self); })
        .def("__deepcopy__", [](const OpenMS::OpenSearchModificationAnalysis::ModificationPattern& self, nb::dict) { return OpenMS::OpenSearchModificationAnalysis::ModificationPattern(self); }, "memo"_a)
        .def_rw("count", &OpenMS::OpenSearchModificationAnalysis::ModificationPattern::count)
        .def_rw("masses", &OpenMS::OpenSearchModificationAnalysis::ModificationPattern::masses)
        .def_rw("num_charge_states", &OpenMS::OpenSearchModificationAnalysis::ModificationPattern::num_charge_states)
        ;

    nb::class_<OpenMS::OpenSearchModificationAnalysis::ModificationSummary>(m, "ModificationSummary",
        "Modification summary output with count, name, charge states, and masses")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::OpenSearchModificationAnalysis::ModificationSummary&>())
        .def("__copy__", [](const OpenMS::OpenSearchModificationAnalysis::ModificationSummary& self) { return OpenMS::OpenSearchModificationAnalysis::ModificationSummary(self); })
        .def("__deepcopy__", [](const OpenMS::OpenSearchModificationAnalysis::ModificationSummary& self, nb::dict) { return OpenMS::OpenSearchModificationAnalysis::ModificationSummary(self); }, "memo"_a)
        .def_rw("count", &OpenMS::OpenSearchModificationAnalysis::ModificationSummary::count)
        .def_rw("name", &OpenMS::OpenSearchModificationAnalysis::ModificationSummary::name)
        .def_rw("num_charge_states", &OpenMS::OpenSearchModificationAnalysis::ModificationSummary::num_charge_states)
        .def_rw("masses", &OpenMS::OpenSearchModificationAnalysis::ModificationSummary::masses)
        ;

    nb::class_<OpenMS::OpenSearchModificationAnalysis::DeltaMassEntry>(m, "DeltaMassEntry",
        "Statistics for a single delta mass bin in the histogram")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::OpenSearchModificationAnalysis::DeltaMassEntry&>())
        .def("__copy__", [](const OpenMS::OpenSearchModificationAnalysis::DeltaMassEntry& self) { return OpenMS::OpenSearchModificationAnalysis::DeltaMassEntry(self); })
        .def("__deepcopy__", [](const OpenMS::OpenSearchModificationAnalysis::DeltaMassEntry& self, nb::dict) { return OpenMS::OpenSearchModificationAnalysis::DeltaMassEntry(self); }, "memo"_a)
        .def_rw("delta_mass", &OpenMS::OpenSearchModificationAnalysis::DeltaMassEntry::delta_mass)
        .def_rw("count", &OpenMS::OpenSearchModificationAnalysis::DeltaMassEntry::count)
        .def_rw("unique_peptides", &OpenMS::OpenSearchModificationAnalysis::DeltaMassEntry::unique_peptides)
        .def_rw("num_charge_states", &OpenMS::OpenSearchModificationAnalysis::DeltaMassEntry::num_charge_states)
        .def_rw("percentage", &OpenMS::OpenSearchModificationAnalysis::DeltaMassEntry::percentage)
        .def_rw("mapped_modification", &OpenMS::OpenSearchModificationAnalysis::DeltaMassEntry::mapped_modification)
        .def_rw("is_known_modification", &OpenMS::OpenSearchModificationAnalysis::DeltaMassEntry::is_known_modification)
        ;

    nb::class_<OpenMS::OpenSearchModificationAnalysis::PTMEntry>(m, "PTMEntry",
        "Statistics for a mapped PTM with residue localization")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::OpenSearchModificationAnalysis::PTMEntry&>())
        .def("__copy__", [](const OpenMS::OpenSearchModificationAnalysis::PTMEntry& self) { return OpenMS::OpenSearchModificationAnalysis::PTMEntry(self); })
        .def("__deepcopy__", [](const OpenMS::OpenSearchModificationAnalysis::PTMEntry& self, nb::dict) { return OpenMS::OpenSearchModificationAnalysis::PTMEntry(self); }, "memo"_a)
        .def_rw("name", &OpenMS::OpenSearchModificationAnalysis::PTMEntry::name)
        .def_rw("theoretical_mass", &OpenMS::OpenSearchModificationAnalysis::PTMEntry::theoretical_mass)
        .def_rw("observed_mass", &OpenMS::OpenSearchModificationAnalysis::PTMEntry::observed_mass)
        .def_rw("mass_deviation", &OpenMS::OpenSearchModificationAnalysis::PTMEntry::mass_deviation)
        .def_rw("count", &OpenMS::OpenSearchModificationAnalysis::PTMEntry::count)
        .def_rw("unique_peptides", &OpenMS::OpenSearchModificationAnalysis::PTMEntry::unique_peptides)
        .def_rw("num_charge_states", &OpenMS::OpenSearchModificationAnalysis::PTMEntry::num_charge_states)
        .def_rw("percentage", &OpenMS::OpenSearchModificationAnalysis::PTMEntry::percentage)
        .def_rw("residue_counts", &OpenMS::OpenSearchModificationAnalysis::PTMEntry::residue_counts)
        .def_rw("target_residues", &OpenMS::OpenSearchModificationAnalysis::PTMEntry::target_residues)
        ;

    nb::class_<OpenMS::OpenSearchModificationAnalysis::DeltaMassStatistics>(m, "DeltaMassStatistics",
        "Container for delta mass statistics table")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::OpenSearchModificationAnalysis::DeltaMassStatistics&>())
        .def("__copy__", [](const OpenMS::OpenSearchModificationAnalysis::DeltaMassStatistics& self) { return OpenMS::OpenSearchModificationAnalysis::DeltaMassStatistics(self); })
        .def("__deepcopy__", [](const OpenMS::OpenSearchModificationAnalysis::DeltaMassStatistics& self, nb::dict) { return OpenMS::OpenSearchModificationAnalysis::DeltaMassStatistics(self); }, "memo"_a)
        .def_rw("entries", &OpenMS::OpenSearchModificationAnalysis::DeltaMassStatistics::entries)
        .def_rw("total_psms", &OpenMS::OpenSearchModificationAnalysis::DeltaMassStatistics::total_psms)
        .def_rw("modified_psms", &OpenMS::OpenSearchModificationAnalysis::DeltaMassStatistics::modified_psms)
        .def_rw("unmodified_psms", &OpenMS::OpenSearchModificationAnalysis::DeltaMassStatistics::unmodified_psms)
        .def_rw("mean_delta_mass", &OpenMS::OpenSearchModificationAnalysis::DeltaMassStatistics::mean_delta_mass)
        .def_rw("median_delta_mass", &OpenMS::OpenSearchModificationAnalysis::DeltaMassStatistics::median_delta_mass)
        ;

    nb::class_<OpenMS::OpenSearchModificationAnalysis::PTMStatistics>(m, "PTMStatistics",
        "Container for PTM statistics table")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::OpenSearchModificationAnalysis::PTMStatistics&>())
        .def("__copy__", [](const OpenMS::OpenSearchModificationAnalysis::PTMStatistics& self) { return OpenMS::OpenSearchModificationAnalysis::PTMStatistics(self); })
        .def("__deepcopy__", [](const OpenMS::OpenSearchModificationAnalysis::PTMStatistics& self, nb::dict) { return OpenMS::OpenSearchModificationAnalysis::PTMStatistics(self); }, "memo"_a)
        .def_rw("entries", &OpenMS::OpenSearchModificationAnalysis::PTMStatistics::entries)
        .def_rw("total_modified_psms", &OpenMS::OpenSearchModificationAnalysis::PTMStatistics::total_modified_psms)
        .def_rw("unknown_modification_psms", &OpenMS::OpenSearchModificationAnalysis::PTMStatistics::unknown_modification_psms)
        .def_rw("num_unique_modifications", &OpenMS::OpenSearchModificationAnalysis::PTMStatistics::num_unique_modifications)
        ;

    nb::class_<OpenMS::OpenSearchModificationAnalysis::OpenSearchAnalysisResult>(m, "OpenSearchAnalysisResult",
        "Combined result of open search modification analysis")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::OpenSearchModificationAnalysis::OpenSearchAnalysisResult&>())
        .def("__copy__", [](const OpenMS::OpenSearchModificationAnalysis::OpenSearchAnalysisResult& self) { return OpenMS::OpenSearchModificationAnalysis::OpenSearchAnalysisResult(self); })
        .def("__deepcopy__", [](const OpenMS::OpenSearchModificationAnalysis::OpenSearchAnalysisResult& self, nb::dict) { return OpenMS::OpenSearchModificationAnalysis::OpenSearchAnalysisResult(self); }, "memo"_a)
        .def_rw("delta_mass_stats", &OpenMS::OpenSearchModificationAnalysis::OpenSearchAnalysisResult::delta_mass_stats)
        .def_rw("ptm_stats", &OpenMS::OpenSearchModificationAnalysis::OpenSearchAnalysisResult::ptm_stats)
        .def_rw("summaries", &OpenMS::OpenSearchModificationAnalysis::OpenSearchAnalysisResult::summaries)
        ;

    // -----------------------------------------------------------------------
    // OpenSearchModificationAnalysis
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::OpenSearchModificationAnalysis>(m, "OpenSearchModificationAnalysis",
        "Utility class for analyzing modification patterns in open search results")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::OpenSearchModificationAnalysis&>())
        .def("__copy__", [](const OpenMS::OpenSearchModificationAnalysis& self) { return OpenMS::OpenSearchModificationAnalysis(self); })
        .def("__deepcopy__", [](const OpenMS::OpenSearchModificationAnalysis& self, nb::dict) { return OpenMS::OpenSearchModificationAnalysis(self); }, "memo"_a)
        .def("analyzeModifications", &OpenMS::OpenSearchModificationAnalysis::analyzeModifications,
            "peptide_ids"_a, "precursor_mass_tolerance"_a = 5.0,
            "precursor_mass_tolerance_unit_ppm"_a = true, "use_smoothing"_a = false,
            "output_file"_a = std::string(""),
            "Complete analysis workflow: analyze patterns and map to modifications")
        .def("analyzeModificationsWithStatistics", &OpenMS::OpenSearchModificationAnalysis::analyzeModificationsWithStatistics,
            "peptide_ids"_a, "precursor_mass_tolerance"_a = 5.0,
            "precursor_mass_tolerance_unit_ppm"_a = true, "use_smoothing"_a = false,
            "output_file"_a = std::string(""),
            "Complete analysis returning structured statistics tables")
        .def("generatePTMStatistics", &OpenMS::OpenSearchModificationAnalysis::generatePTMStatistics,
            "peptide_ids"_a, "precursor_mass_tolerance"_a = 5.0,
            "precursor_mass_tolerance_unit_ppm"_a = true,
            "Generate PTM statistics table with residue localization")
        .def("analyzeResidueFrequency", &OpenMS::OpenSearchModificationAnalysis::analyzeResidueFrequency,
            "peptide_ids"_a, "delta_mass"_a, "tolerance"_a = 0.01,
            "Analyze which amino acid residues are associated with a delta mass")
        .def("writeDeltaMassStatistics", &OpenMS::OpenSearchModificationAnalysis::writeDeltaMassStatistics,
            "stats"_a, "output_file"_a,
            "Write delta mass statistics to a TSV file")
        .def("writePTMStatistics", &OpenMS::OpenSearchModificationAnalysis::writePTMStatistics,
            "stats"_a, "output_file"_a,
            "Write PTM statistics to a TSV file")
        ;

    // -----------------------------------------------------------------------
    // ProSEAlgorithm
    // -----------------------------------------------------------------------
    // PercolatorRescoring struct (nested in ProSEAlgorithm)
    nb::class_<OpenMS::ProSEAlgorithm::PercolatorRescoring>(m, "PercolatorRescoring",
        "Outcome of the Percolator rescoring of one search run (parameter 'rescore'): whether the PSMs were rescored and, if not, why")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::ProSEAlgorithm::PercolatorRescoring&>())
        .def("__copy__", [](const OpenMS::ProSEAlgorithm::PercolatorRescoring& self) { return OpenMS::ProSEAlgorithm::PercolatorRescoring(self); })
        .def("__deepcopy__", [](const OpenMS::ProSEAlgorithm::PercolatorRescoring& self, nb::dict) { return OpenMS::ProSEAlgorithm::PercolatorRescoring(self); }, "memo"_a)
        .def_rw("applied", &OpenMS::ProSEAlgorithm::PercolatorRescoring::applied)
        .def_rw("skipped_reason", &OpenMS::ProSEAlgorithm::PercolatorRescoring::skipped_reason)
        .def_rw("warning", &OpenMS::ProSEAlgorithm::PercolatorRescoring::warning)
        ;

    // SearchResult struct (nested in ProSEAlgorithm)
    nb::class_<OpenMS::ProSEAlgorithm::SearchResult>(m, "SearchResult",
        "Comprehensive search result including modification analysis")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::ProSEAlgorithm::SearchResult&>())
        .def("__copy__", [](const OpenMS::ProSEAlgorithm::SearchResult& self) { return OpenMS::ProSEAlgorithm::SearchResult(self); })
        .def("__deepcopy__", [](const OpenMS::ProSEAlgorithm::SearchResult& self, nb::dict) { return OpenMS::ProSEAlgorithm::SearchResult(self); }, "memo"_a)
        .def_rw("exit_code", &OpenMS::ProSEAlgorithm::SearchResult::exit_code)
        .def_rw("protein_ids", &OpenMS::ProSEAlgorithm::SearchResult::protein_ids)
        .def_rw("peptide_ids", &OpenMS::ProSEAlgorithm::SearchResult::peptide_ids)
        .def_rw("modification_analysis", &OpenMS::ProSEAlgorithm::SearchResult::modification_analysis)
        .def_rw("is_open_search", &OpenMS::ProSEAlgorithm::SearchResult::is_open_search)
        .def_rw("percolator", &OpenMS::ProSEAlgorithm::SearchResult::percolator)
        ;

    auto prosealgorithm_class = nb::class_<OpenMS::ProSEAlgorithm, OpenMS::DefaultParamHandler>(m, "ProSEAlgorithm",
        R"doc(
Fragment-index-based peptide database search algorithm (experimental).

Provides a self-contained search engine that matches MS/MS spectra against a protein
database using an FI (Fragment Index). Typical usage:

- Configure parameters via DefaultParamHandler (mass tolerances, enzyme, charges, etc.)
- Call search() with an input mzML file and a FASTA database to populate identification
  outputs (ProteinIdentification and PeptideIdentificationList)
- Intended for educational/prototyping use and to demonstrate FI-backed searching
)doc")
        .def(nb::init<>())
        // in-memory search with prot_ids output parameter (4-arg, most specific — must be first)
        .def("search", [](const OpenMS::ProSEAlgorithm& self, OpenMS::PeakMap& spectra, const std::vector<OpenMS::FASTAFile::FASTAEntry>& fasta_db, nb::list prot_ids_out, OpenMS::PeptideIdentificationList& pep_ids) {
            std::vector<OpenMS::ProteinIdentification> prot_ids;
            auto result = self.search(spectra, fasta_db, prot_ids, pep_ids);
            for (auto& p : prot_ids) {
                prot_ids_out.append(nb::cast(std::move(p)));
            }
            return result;
        }, "spectra"_a, "fasta_db"_a, "prot_ids"_a, "pep_ids"_a,
           "In-memory search. Populates prot_ids list and returns ExitCodes")
        // in-memory search overload (PeakMap + FASTAEntry vector, 3-arg returns tuple)
        .def("search", [](const OpenMS::ProSEAlgorithm& self, OpenMS::PeakMap& spectra, const std::vector<OpenMS::FASTAFile::FASTAEntry>& fasta_db, OpenMS::PeptideIdentificationList& pep_ids) {
            std::vector<OpenMS::ProteinIdentification> prot_ids;
            auto result = self.search(spectra, fasta_db, prot_ids, pep_ids);
            return nb::make_tuple(result, prot_ids);
        }, "spectra"_a, "fasta_db"_a, "pep_ids"_a,
           "In-memory search. Returns (ExitCodes, list[ProteinIdentification])")
        // file-based search with prot_ids output parameter (4-arg)
        .def("search", [](const OpenMS::ProSEAlgorithm& self, const std::string& in_mzML, const std::string& in_db, nb::list prot_ids_out, OpenMS::PeptideIdentificationList& pep_ids) {
            std::vector<OpenMS::ProteinIdentification> prot_ids;
            auto result = self.search(in_mzML, in_db, prot_ids, pep_ids);
            for (auto& p : prot_ids) {
                prot_ids_out.append(nb::cast(std::move(p)));
            }
            return result;
        }, "in_mzML"_a, "in_db"_a, "prot_ids"_a, "pep_ids"_a,
           "File-based search. Populates prot_ids list and returns ExitCodes")
        // file-based search (3-arg returns tuple)
        .def("search", [](const OpenMS::ProSEAlgorithm& self, const std::string& in_mzML, const std::string& in_db, OpenMS::PeptideIdentificationList& pep_ids) {
            std::vector<OpenMS::ProteinIdentification> prot_ids;
            auto result = self.search(in_mzML, in_db, prot_ids, pep_ids);
            return nb::make_tuple(result, prot_ids);
        }, "in_mzML"_a, "in_db"_a, "pep_ids"_a,
           "File-based search. Returns (ExitCodes, list[ProteinIdentification])")
        // in-memory searchWithModificationAnalysis (more specific types — must be first)
        .def("searchWithModificationAnalysis",
            static_cast<OpenMS::ProSEAlgorithm::SearchResult (OpenMS::ProSEAlgorithm::*)(OpenMS::PeakMap&, const std::vector<OpenMS::FASTAFile::FASTAEntry>&, const std::string&) const>(
                &OpenMS::ProSEAlgorithm::searchWithModificationAnalysis),
            "spectra"_a, "fasta_db"_a, "output_base_name"_a = std::string(""),
            "In-memory search with modification analysis. Returns SearchResult")
        // file-based searchWithModificationAnalysis
        .def("searchWithModificationAnalysis",
            static_cast<OpenMS::ProSEAlgorithm::SearchResult (OpenMS::ProSEAlgorithm::*)(const std::string&, const std::string&, const std::string&) const>(
                &OpenMS::ProSEAlgorithm::searchWithModificationAnalysis),
            "in_mzML"_a, "in_db"_a, "output_base_name"_a = std::string(""),
            "File-based search with modification analysis. Returns SearchResult")
        ;
    def_ProgressLogger<OpenMS::ProSEAlgorithm>(prosealgorithm_class);
    // ProSEAlgorithm_ExitCodes enum nested under ProSEAlgorithm
    nb::enum_<OpenMS::ProSEAlgorithm::ExitCodes>(prosealgorithm_class, "ProSEAlgorithm_ExitCodes", nb::is_arithmetic())
        .value("EXECUTION_OK", OpenMS::ProSEAlgorithm::ExitCodes::EXECUTION_OK)
        .value("INPUT_FILE_EMPTY", OpenMS::ProSEAlgorithm::ExitCodes::INPUT_FILE_EMPTY)
        .value("UNEXPECTED_RESULT", OpenMS::ProSEAlgorithm::ExitCodes::UNEXPECTED_RESULT)
        .value("UNKNOWN_ERROR", OpenMS::ProSEAlgorithm::ExitCodes::UNKNOWN_ERROR)
        .value("ILLEGAL_PARAMETERS", OpenMS::ProSEAlgorithm::ExitCodes::ILLEGAL_PARAMETERS)
        .export_values();

    // -----------------------------------------------------------------------
    // QTClusterFinder
    // -----------------------------------------------------------------------
    auto qtclusterfinder_class = nb::class_<OpenMS::QTClusterFinder, OpenMS::BaseGroupFinder>(m, "QTClusterFinder", 
        R"doc(
A variant of QT clustering for the detection of feature groups
)doc")
        .def(nb::init<>())
        .def("run", [](OpenMS::QTClusterFinder& self, const std::vector<OpenMS::FeatureMap>& input_maps, OpenMS::ConsensusMap& result_map) { return self.run(input_maps, result_map); }, "input_maps"_a, "result_map"_a)
        ;
    def_ProgressLogger<OpenMS::QTClusterFinder>(qtclusterfinder_class);

    // -----------------------------------------------------------------------
    // RankScaler
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::RankScaler, OpenMS::DefaultParamHandler>(m, "RankScaler", 
        R"doc(
Scales each peak by ranking the peaks per spectrum and assigning
intensity according to rank
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::RankScaler &>())
        .def("__copy__", [](const OpenMS::RankScaler& self) { return OpenMS::RankScaler(self); })
        .def("__deepcopy__", [](const OpenMS::RankScaler& self, nb::dict) { return OpenMS::RankScaler(self); }, "memo"_a)
        .def("filterPeakSpectrum", [](OpenMS::RankScaler& self, OpenMS::MSSpectrum& spectrum) { return self.filterPeakSpectrum(spectrum); }, "spectrum"_a)
        .def("filterPeakMap", [](OpenMS::RankScaler& self, OpenMS::MSExperiment& exp) { return self.filterPeakMap(exp); }, "exp"_a)
        ;

    // -----------------------------------------------------------------------
    // SavitzkyGolayFilter
    // -----------------------------------------------------------------------
    auto savitzkygolayfilter_class = nb::class_<OpenMS::SavitzkyGolayFilter, OpenMS::ProgressLogger>(m, "SavitzkyGolayFilter", 
        R"doc(
Computes the Savitzky-Golay filter coefficients using QR
decomposition
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::SavitzkyGolayFilter &>())
        .def("__copy__", [](const OpenMS::SavitzkyGolayFilter& self) { return OpenMS::SavitzkyGolayFilter(self); })
        .def("__deepcopy__", [](const OpenMS::SavitzkyGolayFilter& self, nb::dict) { return OpenMS::SavitzkyGolayFilter(self); }, "memo"_a)
        .def("filter", [](OpenMS::SavitzkyGolayFilter& self, OpenMS::MSSpectrum& spectrum) { return self.filter(spectrum); }, "spectrum"_a, "Removes the noise from an MSSpectrum containing profile data")
        .def("filter", [](OpenMS::SavitzkyGolayFilter& self, OpenMS::MSChromatogram& chromatogram) { return self.filter(chromatogram); }, "chromatogram"_a, "Removes the noise from an MSChromatogram containing profile data")
        .def("filter", [](OpenMS::SavitzkyGolayFilter& self, OpenMS::Mobilogram& mobilogram) { return self.filter(mobilogram); }, "mobilogram"_a, "Removes the noise from a Mobilogram containing profile data")
        .def("filterExperiment", [](OpenMS::SavitzkyGolayFilter& self, OpenMS::MSExperiment& map) { return self.filterExperiment(map); }, "map"_a, "Removes the noise from an MSExperiment containing profile data")
        ;
    def_DefaultParamHandler<OpenMS::SavitzkyGolayFilter>(savitzkygolayfilter_class);

    // -----------------------------------------------------------------------
    // SimpleSearchEngineAlgorithm
    // -----------------------------------------------------------------------
    auto simplesearchenginealgorithm_class = nb::class_<OpenMS::SimpleSearchEngineAlgorithm, OpenMS::DefaultParamHandler>(m, "SimpleSearchEngineAlgorithm", "OpenMS class SimpleSearchEngineAlgorithm")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::SimpleSearchEngineAlgorithm &>())
        .def("__copy__", [](const OpenMS::SimpleSearchEngineAlgorithm& self) { return OpenMS::SimpleSearchEngineAlgorithm(self); })
        .def("__deepcopy__", [](const OpenMS::SimpleSearchEngineAlgorithm& self, nb::dict) { return OpenMS::SimpleSearchEngineAlgorithm(self); }, "memo"_a)
        .def("search", [](const OpenMS::SimpleSearchEngineAlgorithm& self, const std::string& in_mzML, const std::string& in_db, OpenMS::PeptideIdentificationList& pep_ids) {
            std::vector<OpenMS::ProteinIdentification> prot_ids;
            decltype(self.search(in_mzML, in_db, prot_ids, pep_ids)) result;
            { nb::gil_scoped_release release; result = self.search(in_mzML, in_db, prot_ids, pep_ids); }
            return nb::make_tuple(result, prot_ids);
        }, "in_mzML"_a, "in_db"_a, "pep_ids"_a,
        "Searches the MS2 spectra of in_mzML against the protein database in_db. Fills pep_ids and returns (exit_code, protein_ids)")
        ;
    def_ProgressLogger<OpenMS::SimpleSearchEngineAlgorithm>(simplesearchenginealgorithm_class);

    // search() returns this enum inside a tuple; unregistered, the tuple cast throws std::bad_cast
    nb::enum_<OpenMS::SimpleSearchEngineAlgorithm::ExitCodes>(simplesearchenginealgorithm_class, "ExitCodes", nb::is_arithmetic())
        .value("EXECUTION_OK", OpenMS::SimpleSearchEngineAlgorithm::ExitCodes::EXECUTION_OK)
        .value("INPUT_FILE_EMPTY", OpenMS::SimpleSearchEngineAlgorithm::ExitCodes::INPUT_FILE_EMPTY)
        .value("UNEXPECTED_RESULT", OpenMS::SimpleSearchEngineAlgorithm::ExitCodes::UNEXPECTED_RESULT)
        .value("UNKNOWN_ERROR", OpenMS::SimpleSearchEngineAlgorithm::ExitCodes::UNKNOWN_ERROR)
        .value("ILLEGAL_PARAMETERS", OpenMS::SimpleSearchEngineAlgorithm::ExitCodes::ILLEGAL_PARAMETERS)
        ;

    // -----------------------------------------------------------------------
    // SimpleTSGXLMS
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::SimpleTSGXLMS, OpenMS::DefaultParamHandler>(m, "SimpleTSGXLMS", 
        R"doc(
Generates theoretical spectra for cross-linked peptides
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::SimpleTSGXLMS &>())
        .def("__copy__", [](const OpenMS::SimpleTSGXLMS& self) { return OpenMS::SimpleTSGXLMS(self); })
        .def("__deepcopy__", [](const OpenMS::SimpleTSGXLMS& self, nb::dict) { return OpenMS::SimpleTSGXLMS(self); }, "memo"_a)
        .def("getLinearIonSpectrum", [](const OpenMS::SimpleTSGXLMS& self, std::vector<OpenMS::SimpleTSGXLMS::SimplePeak> spectrum, OpenMS::AASequence peptide, size_t link_pos, int charge, size_t link_pos_2) {
            self.getLinearIonSpectrum(spectrum, peptide, link_pos, charge, link_pos_2);
            return spectrum;
        }, "spectrum"_a, "peptide"_a, "link_pos"_a, "charge"_a = 1, "link_pos_2"_a = 0,
            R"doc(
Generates fragment ions not containing the cross-linker for one peptide

B-ions are generated from the beginning of the peptide up to the first linked position,
y-ions are generated from the second linked position up the end of the peptide.
If link_pos_2 is 0, a mono-link or cross-link is assumed and the second position is the same as the first position.
For a loop-link two different positions can be set and link_pos_2 must be larger than link_pos
The generated ion types and other additional settings are determined by the tool parameters

:param spectrum: The spectrum to which the new peaks are added. Does not have to be empty, the generated peaks will be pushed onto it
:param peptide: The peptide to fragment
:param link_pos: The position of the cross-linker on the given peptide
:param charge: The maximal charge of the ions
:param link_pos_2: A second position for the linker, in case it is a loop link
:return: The spectrum with the generated peaks added
)doc")
        .def("getXLinkIonSpectrum", [](const OpenMS::SimpleTSGXLMS& self, std::vector<OpenMS::SimpleTSGXLMS::SimplePeak> spectrum, OpenMS::AASequence peptide, size_t link_pos, double precursor_mass, int min_charge, int max_charge, size_t link_pos_2) {
            self.getXLinkIonSpectrum(spectrum, peptide, link_pos, precursor_mass, min_charge, max_charge, link_pos_2);
            return spectrum;
        }, "spectrum"_a, "peptide"_a, "link_pos"_a, "precursor_mass"_a, "min_charge"_a, "max_charge"_a, "link_pos_2"_a = 0,
            R"doc(
Generates fragment ions containing the cross-linker for one peptide

B-ions are generated from the first linked position up to the end of the peptide,
y-ions are generated from the beginning of the peptide up to the second linked position.
If link_pos_2 is 0, a mono-link or cross-link is assumed and the second position is the same as the first position.
For a loop-link two different positions can be set and link_pos_2 must be larger than link_pos.
Since in the case of a cross-link a whole second peptide is attached to the other side of the cross-link,
a precursor mass for the two peptides and the linker is needed.
In the case of a loop link the precursor mass is the mass of the only peptide and the linker.
The generated ion types and other additional settings are determined by the tool parameters

:param spectrum: The spectrum to which the new peaks are added. Does not have to be empty, the generated peaks will be pushed onto it
:param peptide: The peptide to fragment
:param link_pos: The position of the cross-linker on the given peptide
:param precursor_mass: The mass of the whole cross-link candidate or the precursor mass of the experimental MS2 spectrum
:param min_charge: The minimal charge of the ions
:param max_charge: The maximal charge of the ions, it should be the precursor charge and is used to generate precursor ion peaks
:param link_pos_2: A second position for the linker, in case it is a loop link
:return: The spectrum with the generated peaks added
)doc")
        .def("getXLinkIonSpectrum", [](const OpenMS::SimpleTSGXLMS& self, std::vector<OpenMS::SimpleTSGXLMS::SimplePeak> spectrum, OpenMS::OPXLDataStructs::ProteinProteinCrossLink crosslink, bool frag_alpha, int min_charge, int max_charge) {
            self.getXLinkIonSpectrum(spectrum, crosslink, frag_alpha, min_charge, max_charge);
            return spectrum;
        }, "spectrum"_a, "crosslink"_a, "frag_alpha"_a, "min_charge"_a, "max_charge"_a,
            R"doc(
Generates fragment ions containing the cross-linker for a pair of peptides

B-ions are generated from the first linked position up to the end of the peptide,
y-ions are generated from the beginning of the peptide up to the second linked position.
This function generates neutral loss ions by considering both linked peptides.
Only one of the peptides, decided by frag_alpha, is fragmented.
This simplifies the function, but it has to be called twice to get all fragments of a peptide pair.
This function is not suitable to generate fragments for mono-links or loop-links.
The generated ion types and other additional settings are determined by the tool parameters.
No peaks are generated for a cross-link without an alpha peptide (e.g. a default-constructed one);
use cross-links from candidate generation, e.g. OPXLHelper.buildCandidates

:param spectrum: The spectrum to which the new peaks are added. Does not have to be empty, the generated peaks will be pushed onto it
:param crosslink: ProteinProteinCrossLink to be fragmented
:param frag_alpha: True, if the fragmented peptide is the Alpha peptide
:param min_charge: The minimal charge of the ions
:param max_charge: The maximal charge of the ions, it should be the precursor charge and is used to generate precursor ion peaks
:return: The spectrum with the generated peaks added
)doc")
        ;

    // -----------------------------------------------------------------------
    // SiriusExportAlgorithm
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::SiriusExportAlgorithm, OpenMS::DefaultParamHandler>(m, "SiriusExportAlgorithm", "OpenMS class SiriusExportAlgorithm")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::SiriusExportAlgorithm &>())
        .def("__copy__", [](const OpenMS::SiriusExportAlgorithm& self) { return OpenMS::SiriusExportAlgorithm(self); })
        .def("__deepcopy__", [](const OpenMS::SiriusExportAlgorithm& self, nb::dict) { return OpenMS::SiriusExportAlgorithm(self); }, "memo"_a)
        .def("isFeatureOnly", [](const OpenMS::SiriusExportAlgorithm& self) { return self.isFeatureOnly(); })
        .def("getFilterByNumMassTraces", [](const OpenMS::SiriusExportAlgorithm& self) { return self.getFilterByNumMassTraces(); })
        .def("getPrecursorMzTolerance", [](const OpenMS::SiriusExportAlgorithm& self) { return self.getPrecursorMzTolerance(); })
        .def("getPrecursorRtTolerance", [](const OpenMS::SiriusExportAlgorithm& self) { return self.getPrecursorRtTolerance(); })
        .def("precursorMzToleranceUnitIsPPM", [](const OpenMS::SiriusExportAlgorithm& self) { return self.precursorMzToleranceUnitIsPPM(); })
        .def("isNoMasstraceInfoIsotopePattern", [](const OpenMS::SiriusExportAlgorithm& self) { return self.isNoMasstraceInfoIsotopePattern(); })
        .def("getIsotopePatternIterations", [](const OpenMS::SiriusExportAlgorithm& self) { return self.getIsotopePatternIterations(); })
        .def("preprocessing", [](const OpenMS::SiriusExportAlgorithm& self, const std::string& featureinfo, const OpenMS::MSExperiment& spectra, OpenMS::FeatureMapping::FeatureMappingInfo& feature_mapping_info, OpenMS::FeatureMapping::FeatureToMs2Indices& feature_ms2_indices) { return self.preprocessing(featureinfo, spectra, feature_mapping_info, feature_ms2_indices); }, "featureinfo"_a, "spectra"_a, "feature_mapping_info"_a, "feature_ms2_indices"_a, 
            R"doc(
Preprocessing needed for SIRIUS

Filter number of masstraces and perform feature mapping

:param featureinfo: Path to featureXML
:param spectra: Input of MSExperiment with spectra information
:param feature_mapping_info: Empty - stores FeatureMaps and KDTreeMaps internally
:param feature_ms2_indices: Empty FeatureToMs2Indices
)doc")
        .def("logFeatureSpectraNumber", [](const OpenMS::SiriusExportAlgorithm& self, const std::string& featureinfo, const OpenMS::FeatureMapping::FeatureToMs2Indices& feature_ms2_indices, const OpenMS::MSExperiment& spectra) { return self.logFeatureSpectraNumber(featureinfo, feature_ms2_indices, spectra); }, "featureinfo"_a, "feature_ms2_indices"_a, "spectra"_a, 
            R"doc(
Logs number of features and spectra used

Prints the number of features and spectra used (OPENMS_LOG_INFO)

:param featureinfo: Path to featureXML
:param feature_ms2_indices: FeatureToMs2Indices with feature mapping
:param spectra: Input of MSExperiment with spectra information
)doc")
        .def("run", [](const OpenMS::SiriusExportAlgorithm& self, const std::vector<std::string>& mzML_files, const std::vector<std::string>& featureXML_files, const std::string& out_ms, const std::string& out_compoundinfo) { return self.run(mzML_files, featureXML_files, out_ms, out_compoundinfo); }, "mzML_files"_a, "featureXML_files"_a, "out_ms"_a, "out_compoundinfo"_a, 
            R"doc(
Runs SiriusExport with mzML and featureXML (optional) files as input.

Generates a SIRIUS .ms file and compound info table (optional).

:param mzML_files: List with paths to mzML files
:param featureXML_files: List with paths to featureXML files
:param out_ms: Output file name for SIRIUS .ms file
:param out_compoundinfo: Output file name for tsv file with compound info
)doc")
        ;

    // -----------------------------------------------------------------------
    // SpectraMerger
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::SpectraMerger, OpenMS::DefaultParamHandler>(m, "SpectraMerger", 
        R"doc(
Offers spectra merging and averaging algorithms to increase the
quality of a spectrum
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::SpectraMerger &>())
        .def("__copy__", [](const OpenMS::SpectraMerger& self) { return OpenMS::SpectraMerger(self); })
        .def("__deepcopy__", [](const OpenMS::SpectraMerger& self, nb::dict) { return OpenMS::SpectraMerger(self); }, "memo"_a)
        .def("mergeSpectraBlockWise", [](OpenMS::SpectraMerger& self, OpenMS::MSExperiment& exp) { self.mergeSpectraBlockWise(exp); }, "exp"_a, "Merges spectra block-wise")
        .def("mergeSpectraPrecursors", [](OpenMS::SpectraMerger& self, OpenMS::MSExperiment& exp) { self.mergeSpectraPrecursors(exp); }, "exp"_a, "Merges spectra with similar precursors")
        .def("average", [](OpenMS::SpectraMerger& self, OpenMS::MSExperiment& exp, const std::string& average_type, int ms_level) { self.average(exp, average_type, ms_level); }, "exp"_a, "average_type"_a, "ms_level"_a = -1, "Averages spectra")
        ;

    // -----------------------------------------------------------------------
    // SpectralDeconvolution
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::SpectralDeconvolution, OpenMS::DefaultParamHandler>(m, "SpectralDeconvolution", 
        R"doc(
Spectral deconvolution algorithm for top-down MS.
From MSSpectrum, this class outputs DeconvolvedSpectrum.
Deconvolution takes three steps:
1) decharging and select candidate masses - speed up via binning
2) collecting isotopes from the candidate masses and deisotoping
3) scoring and filter out low scoring masses
Constructors
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::SpectralDeconvolution &>())
        .def("__copy__", [](const OpenMS::SpectralDeconvolution& self) { return OpenMS::SpectralDeconvolution(self); })
        .def("__deepcopy__", [](const OpenMS::SpectralDeconvolution& self, nb::dict) { return OpenMS::SpectralDeconvolution(self); }, "memo"_a)
        .def("performSpectrumDeconvolution", [](OpenMS::SpectralDeconvolution& self, const OpenMS::MSSpectrum& spec, int scan_number, const OpenMS::PeakGroup& precursor_peak_group) { return self.performSpectrumDeconvolution(spec, scan_number, precursor_peak_group); }, "spec"_a, "scan_number"_a, "precursor_peak_group"_a, 
            R"doc(
Main deconvolution function that generates the deconvolved spectrum.

:param spec: The original spectrum
:param scan_number: Scan number from input spectrum
:param precursor_peak_group: Precursor peak group (for MS2+)
)doc")
        .def("getDeconvolvedSpectrum", [](OpenMS::SpectralDeconvolution& self) -> OpenMS::DeconvolvedSpectrum { return self.getDeconvolvedSpectrum(); }, "Returns a copy of the deconvolved spectrum after performSpectrumDeconvolution() is called")
        .def("getAveragine", [](OpenMS::SpectralDeconvolution& self) -> OpenMS::FLASHHelperClasses::PrecalculatedAveragine { return self.getAveragine(); }, "Get calculated averagine. Call after calculateAveragine() is called.")
        .def("setAveragine", [](OpenMS::SpectralDeconvolution& self, const OpenMS::FLASHHelperClasses::PrecalculatedAveragine& avg) { return self.setAveragine(avg); }, "avg"_a, "Set the precalculated averagine")
        .def("setTargetMasses", [](OpenMS::SpectralDeconvolution& self, const std::vector<double>& masses, bool exclude) { return self.setTargetMasses(masses, exclude); }, "masses"_a, "exclude"_a = false, "Set targeted or excluded masses for targeted deconvolution. Masses are targeted or excluded in all MS levels.")
        .def("calculateAveragine", [](OpenMS::SpectralDeconvolution& self, bool use_RNA_averagine) { return self.calculateAveragine(use_RNA_averagine); }, "use_RNA_averagine"_a, "Precalculate averagine (for predefined mass bins) to speed up averagine generation")
        .def("setToleranceEstimation", [](OpenMS::SpectralDeconvolution& self) { return self.setToleranceEstimation(); }, "Widen the maximum Dalton tolerance, as needed when estimating tolerance")
        .def_static("getNominalMass", [](double mass) { return OpenMS::SpectralDeconvolution::getNominalMass(mass); }, "mass"_a, "Convert a double mass to nominal mass (integer)")
        .def_static("getCosine", [](const std::vector<float>& a, int a_start, int a_end, const OpenMS::IsotopeDistribution& b, int offset, int min_iso_len) { return OpenMS::SpectralDeconvolution::getCosine(a, a_start, a_end, b, offset, min_iso_len); }, "a"_a, "a_start"_a, "a_end"_a, "b"_a, "offset"_a, "min_iso_len"_a, "Cosine similarity between a and the isotope distribution b")
        .def_static("getIsotopeCosineAndIsoOffset", [](double mono_mass, const std::vector<float>& per_isotope_intensities, const OpenMS::FLASHHelperClasses::PrecalculatedAveragine& avg, int iso_int_shift, int window_width, const std::vector<double>& excluded_masses) {
            int offset = 0;
            auto cosine = OpenMS::SpectralDeconvolution::getIsotopeCosineAndIsoOffset(mono_mass, per_isotope_intensities, offset, avg, iso_int_shift, window_width, excluded_masses);
            return nb::make_tuple(cosine, offset);
        }, "mono_mass"_a, "per_isotope_intensities"_a, "avg"_a, "iso_int_shift"_a, "window_width"_a, "excluded_masses"_a, "Examine intensity distribution over isotope indices and determine most plausible isotope index")
        .def("setTargetDecoyType", [](OpenMS::SpectralDeconvolution& self, OpenMS::PeakGroup::TargetDecoyType target_decoy_type, const OpenMS::DeconvolvedSpectrum& target_dspec_for_decoy_calcualtion) { return self.setTargetDecoyType(target_decoy_type, target_dspec_for_decoy_calcualtion); }, "target_decoy_type"_a, "target_dspec_for_decoy_calcualtion"_a, "Set target decoy type for the SpectralDeconvolution run")
        ;

    // -----------------------------------------------------------------------
    // Spectrum
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::Interfaces::Spectrum>(m, "Spectrum", "_Interfaces_BinaryDataArray := BinaryDataArray")
        .def(nb::init<>())
        .def_rw("defaultArrayLength", &OpenMS::Interfaces::Spectrum::defaultArrayLength)

        .def("setMZArray", [](OpenMS::Interfaces::Spectrum& self, std::vector<double> data) {
            auto arr = std::make_shared<OpenMS::Interfaces::BinaryDataArray>();
            arr->data = std::move(data);
            self.setMZArray(arr);
        }, "data"_a, "Set m/z array from list")

        .def("setIntensityArray", [](OpenMS::Interfaces::Spectrum& self, std::vector<double> data) {
            auto arr = std::make_shared<OpenMS::Interfaces::BinaryDataArray>();
            arr->data = std::move(data);
            self.setIntensityArray(arr);
        }, "data"_a, "Set intensity array from list")

        .def("getMZArray", [](const OpenMS::Interfaces::Spectrum& self) {
            auto arr = self.getMZArray();
            if (!arr) return std::vector<double>();
            return arr->data;
        }, "Get m/z array")

        .def("getIntensityArray", [](const OpenMS::Interfaces::Spectrum& self) {
            auto arr = self.getIntensityArray();
            if (!arr) return std::vector<double>();
            return arr->data;
        }, "Get intensity array")
        ;

    // -----------------------------------------------------------------------
    // SpectrumAlignment
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::SpectrumAlignment, OpenMS::DefaultParamHandler>(m, "SpectrumAlignment", 
        R"doc(
Aligns the peaks of two sorted spectra.
Method 1: Using a banded (width via 'tolerance' parameter) alignment if absolute tolerances are given.
Scoring function is the m/z distance between peaks. Intensity does not play a role!
Method 2: If relative tolerance (ppm) is specified a simple matching of peaks is performed:
Peaks from s1 (usually the theoretical spectrum) are assigned to the closest peak in s2 if it lies in the tolerance window.
Note: A peak in s2 can be matched to none, one or multiple peaks in s1. Peaks in s1 may be matched to none or one peak in s2.
Note: Intensity is ignored.
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::SpectrumAlignment &>())
        .def("__copy__", [](const OpenMS::SpectrumAlignment& self) { return OpenMS::SpectrumAlignment(self); })
        .def("__deepcopy__", [](const OpenMS::SpectrumAlignment& self, nb::dict) { return OpenMS::SpectrumAlignment(self); }, "memo"_a)
        .def("getSpectrumAlignment", [](const OpenMS::SpectrumAlignment& self, const OpenMS::MSSpectrum& s1, const OpenMS::MSSpectrum& s2) {
            std::vector<std::pair<OpenMS::Size, OpenMS::Size>> alignment;
            self.getSpectrumAlignment(alignment, s1, s2);
            nb::list result;
            for (const auto& p : alignment) {
                result.append(nb::make_tuple(p.first, p.second));
            }
            return result;
        }, "s1"_a, "s2"_a, "Aligns two spectra and returns a list of (index_s1, index_s2) tuples")
        ;

    // -----------------------------------------------------------------------
    // SpectrumAnnotator
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::SpectrumAnnotator, OpenMS::DefaultParamHandler>(m, "SpectrumAnnotator", 
        R"doc(
Annotates spectra from identifications and theoretical spectra or
identifications from spectra and theoretical spectra matching with
various options
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::SpectrumAnnotator &>())
        .def_static(
          "compute_longest_ion_series",
          [](const std::vector<bool>& matches, OpenMS::Size max_missing) {
            return OpenMS::SpectrumAnnotator::computeLongestIonSeries(matches, max_missing);
          },
          "matched_positions"_a, "max_missing"_a = 0,
          "Count matched positions in the longest ion series, allowing a bounded number of consecutive missing rungs.")
        .def("__copy__", [](const OpenMS::SpectrumAnnotator& self) { return OpenMS::SpectrumAnnotator(self); })
        .def("__deepcopy__", [](const OpenMS::SpectrumAnnotator& self, nb::dict) { return OpenMS::SpectrumAnnotator(self); }, "memo"_a)
        .def("annotateMatches", [](const OpenMS::SpectrumAnnotator& self, OpenMS::MSSpectrum& spec, const OpenMS::PeptideHit& ph, const OpenMS::TheoreticalSpectrumGenerator& tg, const OpenMS::SpectrumAlignment& sa) { return self.annotateMatches(spec, ph, tg, sa); }, "spec"_a, "ph"_a, "tg"_a, "sa"_a, 
            R"doc(
Adds ion match annotation to the `spec` input spectrum

:param spec: A PeakSpectrum containing the peaks from which the `pi` identifications are made
:param ph: A spectrum identifications to be used for the annotation, looking up matches from a spectrum and the theoretical spectrum inferred from the identifications sequence
:param tg: A TheoreticalSpectrumGenerator to infer the theoretical spectrum. Its own parameters define which ion types are referred
:param sa: A SpectrumAlignment to match the theoretical spectrum with the measured. Its own parameters define the match tolerance
)doc")
        .def("addIonMatchStatistics", [](const OpenMS::SpectrumAnnotator& self, OpenMS::PeptideIdentification& pi, OpenMS::MSSpectrum& spec, const OpenMS::TheoreticalSpectrumGenerator& tg, const OpenMS::SpectrumAlignment& sa) { return self.addIonMatchStatistics(pi, spec, tg, sa); }, "pi"_a, "spec"_a, "tg"_a, "sa"_a, 
            R"doc(
Adds ion match statistics to `pi` PeptideIdentifcation

:param pi: A spectrum identifications to be annotated, looking up matches from a spectrum and the theoretical spectrum inferred from the identifications sequence
:param spec: A PeakSpectrum containing the peaks from which the `pi` identifications are made
:param tg: A TheoreticalSpectrumGenerator to infer the theoretical spectrum. Its own parameters define which ion types are referred
:param sa: A SpectrumAlignment to match the theoretical spectrum with the measured. Its own parameters define the match tolerance
)doc")
        .def("addPeakAnnotationsToPeptideHit", [](const OpenMS::SpectrumAnnotator& self, OpenMS::PeptideHit& ph, const OpenMS::MSSpectrum& spec, const OpenMS::TheoreticalSpectrumGenerator& tg, const OpenMS::SpectrumAlignment& sa, bool include_unmatched_peaks) { return self.addPeakAnnotationsToPeptideHit(ph, spec, tg, sa, include_unmatched_peaks); }, "ph"_a, "spec"_a, "tg"_a, "sa"_a, "include_unmatched_peaks"_a = false, 
            R"doc(
Adds peak annotations to the `ph` PeptideHit

:param ph: A PeptideHit whose PeakAnnotations vector will be filled with the ion matches
:param spec: A PeakSpectrum containing the peaks from which the `ph` identifications are made
:param tg: A TheoreticalSpectrumGenerator to infer the theoretical spectrum. Its own parameters define which ion types are referred
:param sa: A SpectrumAlignment to match the theoretical spectrum with the measured. Its own parameters define the match tolerance
:param include_unmatched_peaks: If true, all spectrum peaks will be included in the PeakAnnotations vector. Unmatched peaks will have empty annotation strings. If false, only matched peaks are included.
)doc")
        ;

    // -----------------------------------------------------------------------
    // SqrtScaler
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::SqrtScaler, OpenMS::DefaultParamHandler>(m, "SqrtScaler", 
        R"doc(
Scales the intensity of peaks to the sqrt
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::SqrtScaler &>())
        .def("__copy__", [](const OpenMS::SqrtScaler& self) { return OpenMS::SqrtScaler(self); })
        .def("__deepcopy__", [](const OpenMS::SqrtScaler& self, nb::dict) { return OpenMS::SqrtScaler(self); }, "memo"_a)
        .def("filterPeakSpectrum", [](OpenMS::SqrtScaler& self, OpenMS::MSSpectrum& spectrum) { return self.filterPeakSpectrum(spectrum); }, "spectrum"_a)
        .def("filterPeakMap", [](OpenMS::SqrtScaler& self, OpenMS::MSExperiment& exp) { return self.filterPeakMap(exp); }, "exp"_a)
        ;

    // -----------------------------------------------------------------------
    // StablePairFinder
    // -----------------------------------------------------------------------
    auto stablepairfinder_class = nb::class_<OpenMS::StablePairFinder, OpenMS::BaseGroupFinder>(m, "StablePairFinder", 
        R"doc(
This class implements a pair finding algorithm for consensus features
)doc")
        .def(nb::init<>())
        .def("run", [](OpenMS::StablePairFinder& self, const std::vector<OpenMS::ConsensusMap>& input_maps, OpenMS::ConsensusMap& result_map) { self.run(input_maps, result_map); }, "input_maps"_a, "result_map"_a)
        ;
    def_ProgressLogger<OpenMS::StablePairFinder>(stablepairfinder_class);

    // -----------------------------------------------------------------------
    // SwathFile
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::SwathFile, OpenMS::ProgressLogger>(m, "SwathFile", 
        R"doc(
File adapter for Swath files.

This class can load SWATH files in different storage versions. The most
convenient file is a single MzML file which contains one experiment.
However, also the loading of a list of files is supported (loadSplit)
where it is assumed that each individual file only contains scans from one
precursor isolation window (one SWATH). Finally, experimental support for
mzXML is available but needs to be selected with a specific compile flag
(this is not for everyday use).
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::SwathFile &>())
        .def("__copy__", [](const OpenMS::SwathFile& self) { return OpenMS::SwathFile(self); })
        .def("__deepcopy__", [](const OpenMS::SwathFile& self, nb::dict) { return OpenMS::SwathFile(self); }, "memo"_a)
        .def("loadSplit", [](OpenMS::SwathFile& self, std::vector<std::string> file_list, const std::string& tmp, std::shared_ptr<OpenMS::ExperimentalSettings>& exp_meta, const std::string& readoptions) { return self.loadSplit(file_list, tmp, exp_meta, readoptions); }, "file_list"_a, "tmp"_a, "exp_meta"_a, "readoptions"_a = "normal", "Loads a Swath run from a list of split mzML files")
        .def("loadMzML", [](OpenMS::SwathFile& self, const std::string& file, const std::string& tmp, std::shared_ptr<OpenMS::ExperimentalSettings>& exp_meta, const std::string& readoptions, OpenMS::Interfaces::IMSDataConsumer * plugin_consumer) { return self.loadMzML(file, tmp, exp_meta, readoptions, plugin_consumer); }, "file"_a, "tmp"_a, "exp_meta"_a, "readoptions"_a = "normal", "plugin_consumer"_a.none() = nb::none(), 
            R"doc(
Loads a Swath run from a single mzML file

Using the `plugin_consumer`, you can provide a custom consumer which will be chained
into the process of loading the data and making it available (depending on `readoptions`).
This is useful if you want to modify the data a priori or extract some other information using
MSDataTransformingConsumer (for example). Make sure it leaves the data intact, such that the
returned SwathMaps are actually useful

:param file: Input filename
:param tmp: Temporary directory (for cached data)
:param exp_meta: Experimental metadata from mzML file
:param readoptions: How are spectra accessed after reading - tradeoff between memory usage and time (disk caching)
:param plugin_consumer: An intermediate custom consumer
:returns: Swath maps for MS2 and MS1 (unless readoptions == split, which returns no data)
)doc")
        .def("loadMzXML", [](OpenMS::SwathFile& self, const std::string& file, const std::string& tmp, std::shared_ptr<OpenMS::ExperimentalSettings>& exp_meta, const std::string& readoptions) { return self.loadMzXML(file, tmp, exp_meta, readoptions); }, "file"_a, "tmp"_a, "exp_meta"_a, "readoptions"_a = "normal", "Loads a Swath run from a single mzXML file")
        ;

    // -----------------------------------------------------------------------
    // SwathMapMassCorrection
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::SwathMapMassCorrection, OpenMS::DefaultParamHandler>(m, "SwathMapMassCorrection", 
        R"doc(
A class containing correction functions for Swath MS maps

This class can use a set of pre-determined points in a Swath-MS map to
correct all maps according to the m/z shift found in those fixed points.
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::SwathMapMassCorrection &>())
        // Own copy methods: the inherited DefaultParamHandler ones return a DefaultParamHandler
        .def("__copy__", [](const OpenMS::SwathMapMassCorrection& self) { return OpenMS::SwathMapMassCorrection(self); })
        .def("__deepcopy__", [](const OpenMS::SwathMapMassCorrection& self, nb::dict) { return OpenMS::SwathMapMassCorrection(self); }, "memo"_a)
        ;

    // -----------------------------------------------------------------------
    // TransitionListEvidenceFilter::PrecursorEvidence
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::TransitionListEvidenceFilter::PrecursorEvidence>(
        m, "TransitionListEvidenceFilter_PrecursorEvidence",
        "Compact raw-data evidence summary for one target precursor candidate")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::TransitionListEvidenceFilter::PrecursorEvidence&>())
        .def("__copy__", [](const OpenMS::TransitionListEvidenceFilter::PrecursorEvidence& self)
        {
          return OpenMS::TransitionListEvidenceFilter::PrecursorEvidence(self);
        })
        .def("__deepcopy__", [](const OpenMS::TransitionListEvidenceFilter::PrecursorEvidence& self, nb::dict)
        {
          return OpenMS::TransitionListEvidenceFilter::PrecursorEvidence(self);
        }, "memo"_a)
        .def_rw("compound_id", &OpenMS::TransitionListEvidenceFilter::PrecursorEvidence::compound_id)
        .def_rw("sequence", &OpenMS::TransitionListEvidenceFilter::PrecursorEvidence::sequence)
        .def_rw("precursor_mz", &OpenMS::TransitionListEvidenceFilter::PrecursorEvidence::precursor_mz)
        .def_rw("precursor_im", &OpenMS::TransitionListEvidenceFilter::PrecursorEvidence::precursor_im)
        .def_rw("supported_ms1", &OpenMS::TransitionListEvidenceFilter::PrecursorEvidence::supported_ms1)
        .def_rw("supported_ms2", &OpenMS::TransitionListEvidenceFilter::PrecursorEvidence::supported_ms2)
        .def_rw("ms1_hit_count", &OpenMS::TransitionListEvidenceFilter::PrecursorEvidence::ms1_hit_count)
        .def_rw("ms1_max_intensity", &OpenMS::TransitionListEvidenceFilter::PrecursorEvidence::ms1_max_intensity)
        .def_rw("ms1_sum_intensity", &OpenMS::TransitionListEvidenceFilter::PrecursorEvidence::ms1_sum_intensity)
        .def_rw("ms1_best_rt", &OpenMS::TransitionListEvidenceFilter::PrecursorEvidence::ms1_best_rt)
        .def_rw("ms2_hit_count", &OpenMS::TransitionListEvidenceFilter::PrecursorEvidence::ms2_hit_count)
        .def_rw("ms2_best_fragment_hits", &OpenMS::TransitionListEvidenceFilter::PrecursorEvidence::ms2_best_fragment_hits)
        .def_rw("ms2_max_intensity", &OpenMS::TransitionListEvidenceFilter::PrecursorEvidence::ms2_max_intensity)
        .def_rw("ms2_sum_intensity", &OpenMS::TransitionListEvidenceFilter::PrecursorEvidence::ms2_sum_intensity)
        .def_rw("ms2_best_rt", &OpenMS::TransitionListEvidenceFilter::PrecursorEvidence::ms2_best_rt)
        ;

    // -----------------------------------------------------------------------
    // TransitionListEvidenceFilter::Result
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::TransitionListEvidenceFilter::Result>(m, "TransitionListEvidenceFilter_Result",
        "Filtered target experiment and compact raw-data evidence summaries")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::TransitionListEvidenceFilter::Result&>())
        .def("__copy__", [](const OpenMS::TransitionListEvidenceFilter::Result& self)
        {
          return OpenMS::TransitionListEvidenceFilter::Result(self);
        })
        .def("__deepcopy__", [](const OpenMS::TransitionListEvidenceFilter::Result& self, nb::dict)
        {
          return OpenMS::TransitionListEvidenceFilter::Result(self);
        }, "memo"_a)
        .def_rw("filtered_targets", &OpenMS::TransitionListEvidenceFilter::Result::filtered_targets)
        .def_rw("evidence", &OpenMS::TransitionListEvidenceFilter::Result::evidence)
        .def_rw("total_target_precursors", &OpenMS::TransitionListEvidenceFilter::Result::total_target_precursors)
        .def_rw("supported_precursors", &OpenMS::TransitionListEvidenceFilter::Result::supported_precursors)
        .def_rw("ms1_supported", &OpenMS::TransitionListEvidenceFilter::Result::ms1_supported)
        .def_rw("ms2_supported", &OpenMS::TransitionListEvidenceFilter::Result::ms2_supported)
        .def_rw("hybrid_supported", &OpenMS::TransitionListEvidenceFilter::Result::hybrid_supported)
        .def_rw("summary", &OpenMS::TransitionListEvidenceFilter::Result::summary)
        .def_rw("precursor_im_scale", &OpenMS::TransitionListEvidenceFilter::Result::precursor_im_scale)
        .def_rw("precursor_im_scaled_by_charge", &OpenMS::TransitionListEvidenceFilter::Result::precursor_im_scaled_by_charge)
        ;

    // -----------------------------------------------------------------------
    // TransitionListEvidenceFilter
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::TransitionListEvidenceFilter, OpenMS::DefaultParamHandler>(
        m, "TransitionListEvidenceFilter",
        "Prefilter transition-library precursors by quick raw-data evidence")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::TransitionListEvidenceFilter&>())
        .def("__copy__", [](const OpenMS::TransitionListEvidenceFilter& self)
        {
          return OpenMS::TransitionListEvidenceFilter(self);
        })
        .def("__deepcopy__", [](const OpenMS::TransitionListEvidenceFilter& self, nb::dict)
        {
          return OpenMS::TransitionListEvidenceFilter(self);
        }, "memo"_a)
        .def("filter",
             [](const OpenMS::TransitionListEvidenceFilter& self,
                const std::vector<OpenSwath::SwathMap>& swath_maps,
                const OpenSwath::LightTargetedExperiment& transition_exp,
                const OpenMS::ChromExtractParams& ms1_params,
                const OpenMS::ChromExtractParams& ms2_params,
                bool pasef,
                int threads)
             {
               nb::gil_scoped_release release;
               return self.filter(swath_maps, transition_exp, ms1_params, ms2_params, pasef, threads);
             },
             "swath_maps"_a, "transition_exp"_a, "ms1_params"_a, "ms2_params"_a,
             "pasef"_a, "threads"_a = 1,
             "Filter target precursors by MS1/MS2 evidence observed in the current run")
        ;

    // -----------------------------------------------------------------------
    // TMTEighteenPlexQuantitationMethod
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::TMTEighteenPlexQuantitationMethod, OpenMS::IsobaricQuantitationMethod>(m, "TMTEighteenPlexQuantitationMethod", 
        R"doc(
TMT 18-plex isobaric labeling quantitation method. Provides channel information
and isotope correction matrix for Thermo Scientific TMTpro 18-plex reagents
which extends TMTpro 16-plex with two additional channels
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::TMTEighteenPlexQuantitationMethod &>())
        .def("__copy__", [](const OpenMS::TMTEighteenPlexQuantitationMethod& self) { return OpenMS::TMTEighteenPlexQuantitationMethod(self); })
        .def("__deepcopy__", [](const OpenMS::TMTEighteenPlexQuantitationMethod& self, nb::dict) { return OpenMS::TMTEighteenPlexQuantitationMethod(self); }, "memo"_a)
        .def("getChannelInformation", [](const OpenMS::TMTEighteenPlexQuantitationMethod& self) -> std::vector<OpenMS::IsobaricQuantitationMethod::IsobaricChannelInformation> { return self.getChannelInformation(); }, "Returns information on the different channels used by this quantitation method")
        .def("getNumberOfChannels", [](const OpenMS::TMTEighteenPlexQuantitationMethod& self) { return self.getNumberOfChannels(); }, "Returns the number of channels available for this quantitation method")
        .def("getIsotopeCorrectionMatrix", [](const OpenMS::TMTEighteenPlexQuantitationMethod& self) { return self.getIsotopeCorrectionMatrix(); }, "Returns the isotope correction matrix for correcting reporter ion intensities")
        .def("getReferenceChannel", [](const OpenMS::TMTEighteenPlexQuantitationMethod& self) { return self.getReferenceChannel(); }, "Returns the index of the reference channel used for ratio calculation")
        ;

    // -----------------------------------------------------------------------
    // TMTElevenPlexQuantitationMethod
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::TMTElevenPlexQuantitationMethod, OpenMS::IsobaricQuantitationMethod>(m, "TMTElevenPlexQuantitationMethod", 
        R"doc(
TMT 11-plex isobaric labeling quantitation method. Provides channel information
and isotope correction matrix for Thermo Scientific TMT 11-plex reagents
which extends TMT 10-plex with an additional 131C channel
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::TMTElevenPlexQuantitationMethod &>())
        .def("__copy__", [](const OpenMS::TMTElevenPlexQuantitationMethod& self) { return OpenMS::TMTElevenPlexQuantitationMethod(self); })
        .def("__deepcopy__", [](const OpenMS::TMTElevenPlexQuantitationMethod& self, nb::dict) { return OpenMS::TMTElevenPlexQuantitationMethod(self); }, "memo"_a)
        .def("getChannelInformation", [](const OpenMS::TMTElevenPlexQuantitationMethod& self) -> std::vector<OpenMS::IsobaricQuantitationMethod::IsobaricChannelInformation> { return self.getChannelInformation(); }, "Returns information on the different channels used by this quantitation method")
        .def("getNumberOfChannels", [](const OpenMS::TMTElevenPlexQuantitationMethod& self) { return self.getNumberOfChannels(); }, "Returns the number of channels available for this quantitation method")
        .def("getIsotopeCorrectionMatrix", [](const OpenMS::TMTElevenPlexQuantitationMethod& self) { return self.getIsotopeCorrectionMatrix(); }, "Returns the isotope correction matrix for correcting reporter ion intensities")
        .def("getReferenceChannel", [](const OpenMS::TMTElevenPlexQuantitationMethod& self) { return self.getReferenceChannel(); }, "Returns the index of the reference channel used for ratio calculation")
        ;

    // -----------------------------------------------------------------------
    // TMTSixPlexQuantitationMethod
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::TMTSixPlexQuantitationMethod, OpenMS::IsobaricQuantitationMethod>(m, "TMTSixPlexQuantitationMethod", 
        R"doc(
TMT 6-plex isobaric labeling quantitation method. Provides channel information
and isotope correction matrix for Thermo Scientific TMT 6-plex reagents
with reporter ions at 126, 127, 128, 129, 130, and 131 m/z
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::TMTSixPlexQuantitationMethod &>())
        .def("__copy__", [](const OpenMS::TMTSixPlexQuantitationMethod& self) { return OpenMS::TMTSixPlexQuantitationMethod(self); })
        .def("__deepcopy__", [](const OpenMS::TMTSixPlexQuantitationMethod& self, nb::dict) { return OpenMS::TMTSixPlexQuantitationMethod(self); }, "memo"_a)
        .def("getChannelInformation", [](const OpenMS::TMTSixPlexQuantitationMethod& self) -> std::vector<OpenMS::IsobaricQuantitationMethod::IsobaricChannelInformation> { return self.getChannelInformation(); }, "Returns information on the different channels used by this quantitation method")
        .def("getNumberOfChannels", [](const OpenMS::TMTSixPlexQuantitationMethod& self) { return self.getNumberOfChannels(); }, "Returns the number of channels available for this quantitation method")
        .def("getIsotopeCorrectionMatrix", [](const OpenMS::TMTSixPlexQuantitationMethod& self) { return self.getIsotopeCorrectionMatrix(); }, "Returns the isotope correction matrix for correcting reporter ion intensities")
        .def("getReferenceChannel", [](const OpenMS::TMTSixPlexQuantitationMethod& self) { return self.getReferenceChannel(); }, "Returns the index of the reference channel used for ratio calculation")
        ;

    // -----------------------------------------------------------------------
    // TMTSixteenPlexQuantitationMethod
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::TMTSixteenPlexQuantitationMethod, OpenMS::IsobaricQuantitationMethod>(m, "TMTSixteenPlexQuantitationMethod", 
        R"doc(
TMT 16-plex isobaric labeling quantitation method. Provides channel information
and isotope correction matrix for Thermo Scientific TMTpro 16-plex reagents
with reporter ions spanning the 126-134 m/z range
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::TMTSixteenPlexQuantitationMethod &>())
        .def("__copy__", [](const OpenMS::TMTSixteenPlexQuantitationMethod& self) { return OpenMS::TMTSixteenPlexQuantitationMethod(self); })
        .def("__deepcopy__", [](const OpenMS::TMTSixteenPlexQuantitationMethod& self, nb::dict) { return OpenMS::TMTSixteenPlexQuantitationMethod(self); }, "memo"_a)
        .def("getChannelInformation", [](const OpenMS::TMTSixteenPlexQuantitationMethod& self) -> std::vector<OpenMS::IsobaricQuantitationMethod::IsobaricChannelInformation> { return self.getChannelInformation(); }, "Returns information on the different channels used by this quantitation method")
        .def("getNumberOfChannels", [](const OpenMS::TMTSixteenPlexQuantitationMethod& self) { return self.getNumberOfChannels(); }, "Returns the number of channels available for this quantitation method")
        .def("getIsotopeCorrectionMatrix", [](const OpenMS::TMTSixteenPlexQuantitationMethod& self) { return self.getIsotopeCorrectionMatrix(); }, "Returns the isotope correction matrix for correcting reporter ion intensities")
        .def("getReferenceChannel", [](const OpenMS::TMTSixteenPlexQuantitationMethod& self) { return self.getReferenceChannel(); }, "Returns the index of the reference channel used for ratio calculation")
        ;

    // -----------------------------------------------------------------------
    // TMTTenPlexQuantitationMethod
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::TMTTenPlexQuantitationMethod, OpenMS::IsobaricQuantitationMethod>(m, "TMTTenPlexQuantitationMethod", 
        R"doc(
TMT 10-plex isobaric labeling quantitation method. Provides channel information
and isotope correction matrix for Thermo Scientific TMT 10-plex reagents
with reporter ions spanning the 126-131 m/z range with additional mass variants
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::TMTTenPlexQuantitationMethod &>())
        .def("__copy__", [](const OpenMS::TMTTenPlexQuantitationMethod& self) { return OpenMS::TMTTenPlexQuantitationMethod(self); })
        .def("__deepcopy__", [](const OpenMS::TMTTenPlexQuantitationMethod& self, nb::dict) { return OpenMS::TMTTenPlexQuantitationMethod(self); }, "memo"_a)
        .def("getChannelInformation", [](const OpenMS::TMTTenPlexQuantitationMethod& self) -> std::vector<OpenMS::IsobaricQuantitationMethod::IsobaricChannelInformation> { return self.getChannelInformation(); }, "Returns information on the different channels used by this quantitation method")
        .def("getNumberOfChannels", [](const OpenMS::TMTTenPlexQuantitationMethod& self) { return self.getNumberOfChannels(); }, "Returns the number of channels available for this quantitation method")
        .def("getIsotopeCorrectionMatrix", [](const OpenMS::TMTTenPlexQuantitationMethod& self) { return self.getIsotopeCorrectionMatrix(); }, "Returns the isotope correction matrix for correcting reporter ion intensities")
        .def("getReferenceChannel", [](const OpenMS::TMTTenPlexQuantitationMethod& self) { return self.getReferenceChannel(); }, "Returns the index of the reference channel used for ratio calculation")
        ;

    // -----------------------------------------------------------------------
    // TSE_Match (TargetedSpectraExtractor::Match)
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::TargetedSpectraExtractor::Match>(m, "TSE_Match",
        "A match between a spectrum and a score from TargetedSpectraExtractor")
        .def(nb::init<>())
        .def(nb::init<OpenMS::MSSpectrum, double>(), "spectrum"_a, "score"_a)
        .def(nb::init<const OpenMS::TargetedSpectraExtractor::Match &>())
        .def("__copy__", [](const OpenMS::TargetedSpectraExtractor::Match& self) { return OpenMS::TargetedSpectraExtractor::Match(self); })
        .def("__deepcopy__", [](const OpenMS::TargetedSpectraExtractor::Match& self, nb::dict) { return OpenMS::TargetedSpectraExtractor::Match(self); }, "memo"_a)
        .def_rw("spectrum", &OpenMS::TargetedSpectraExtractor::Match::spectrum)
        .def_rw("score", &OpenMS::TargetedSpectraExtractor::Match::score)
        ;

    // -----------------------------------------------------------------------
    // TargetedSpectraExtractor
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::TargetedSpectraExtractor, OpenMS::DefaultParamHandler>(m, "TargetedSpectraExtractor", 
        R"doc(
Filter, annotate, pick, and score spectra based on a target list

This class processes spectra from DDA experiments against a target transition list.
It provides a complete pipeline from raw spectra to scored, selected spectra.

Workflow:
1. annotateSpectra() - Match spectra to targets by precursor MZ and RT
2. pickSpectrum() - Smooth and pick peaks
3. scoreSpectra() - Score by TIC, FWHM, SNR with configurable weights
4. selectSpectra() - Choose the best spectrum per transition

Or use extractSpectra() for the full pipeline in one call.

Example usage:

.. code-block:: python

    from pyopenms import *

    # Load experiment and targets
    exp = MSExperiment()
    MzMLFile().load("experiment.mzML", exp)
    targets = TargetedExperiment()
    TraMLFile().load("targets.traML", targets)

    # Extract matching spectra
    extractor = TargetedSpectraExtractor()
    extracted, features = extractor.extractSpectra(exp, targets, True)

    print(f"Found {len(extracted)} matching spectra")
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::TargetedSpectraExtractor &>())
        .def("__copy__", [](const OpenMS::TargetedSpectraExtractor& self) { return OpenMS::TargetedSpectraExtractor(self); })
        .def("__deepcopy__", [](const OpenMS::TargetedSpectraExtractor& self, nb::dict) { return OpenMS::TargetedSpectraExtractor(self); }, "memo"_a)
        .def("annotateSpectra", [](const OpenMS::TargetedSpectraExtractor& self, const std::vector<OpenMS::MSSpectrum>& spectra, const OpenMS::TargetedExperiment& targeted_exp, OpenMS::FeatureMap& features, bool compute_features) {
            std::vector<OpenMS::MSSpectrum> annotated_spectra;
            self.annotateSpectra(spectra, targeted_exp, annotated_spectra, features, compute_features);
            return annotated_spectra;
        }, "spectra"_a, "targeted_exp"_a, "features"_a, "compute_features"_a, 
            R"doc(
Filters and annotates those spectra that could potentially match the
transitions of the target list

Spectra within the precursor RT window and m/z tolerance of a transition are
kept and annotated with the related transition's name.

:param spectra: The spectra to filter
:param targeted_exp: The target list
:param features: A FeatureMap which will contain information about the name, precursor RT and precursor MZ of the matched transition
:param compute_features: If False, `features` will be ignored
:return: The spectra annotated with the related transition's name
)doc")
        .def("annotateSpectra", [](const OpenMS::TargetedSpectraExtractor& self, const std::vector<OpenMS::MSSpectrum>& spectra, const OpenMS::TargetedExperiment& targeted_exp) {
            std::vector<OpenMS::MSSpectrum> annotated_spectra;
            self.annotateSpectra(spectra, targeted_exp, annotated_spectra);
            return annotated_spectra;
        }, "spectra"_a, "targeted_exp"_a, 
            R"doc(
Filters and annotates those spectra that could potentially match the
transitions of the target list (without features)

:param spectra: The spectra to filter
:param targeted_exp: The target list
:return: The spectra annotated with the related transition's name
)doc")
        .def("annotateSpectra", [](const OpenMS::TargetedSpectraExtractor& self, const std::vector<OpenMS::MSSpectrum>& spectra, const OpenMS::FeatureMap& ms1_features, OpenMS::FeatureMap& ms2_features) {
            std::vector<OpenMS::MSSpectrum> annotated_spectra;
            self.annotateSpectra(spectra, ms1_features, ms2_features, annotated_spectra);
            return annotated_spectra;
        }, "spectra"_a, "ms1_features"_a, "ms2_features"_a, 
            R"doc(
Annotates the MS2 spectra with the likely MS1 feature that it was derived from

:param spectra: The spectra to filter
:param ms1_features: The MS1 features
:param ms2_features: The MS2 features (filled by this method)
:return: The resulting annotated spectra
)doc")
        .def("searchSpectrum", [](const OpenMS::TargetedSpectraExtractor& self, OpenMS::FeatureMap& feat_map, OpenMS::FeatureMap& feat_map_output, bool add_unidentified_features) { return self.searchSpectrum(feat_map, feat_map_output, add_unidentified_features); }, "feat_map"_a, "feat_map_output"_a, "add_unidentified_features"_a = false, 
            R"doc(
Search accurate masses and add identification (peptide hits) as features/sub-features

:param feat_map: The feature map to search in
:param feat_map_output: The output feature map, with peptide identification as sub features (modified in place)
:param add_unidentified_features: Adds unidentified features to the feature map
)doc")
        .def("pickSpectrum", [](const OpenMS::TargetedSpectraExtractor& self, const OpenMS::MSSpectrum& spectrum, OpenMS::MSSpectrum& picked_spectrum) { return self.pickSpectrum(spectrum, picked_spectrum); }, "spectrum"_a, "picked_spectrum"_a, 
            R"doc(
Smooth and pick peaks from a spectrum

Applies Gaussian or Savitzky-Golay smoothing followed by peak picking.

:param spectrum: Input spectrum
:param picked_spectrum: Output picked spectrum
)doc")
        .def("scoreSpectra", [](const OpenMS::TargetedSpectraExtractor& self, const std::vector<OpenMS::MSSpectrum>& annotated_spectra, const std::vector<OpenMS::MSSpectrum>& picked_spectra, OpenMS::FeatureMap& features, bool compute_features) {
            std::vector<OpenMS::MSSpectrum> scored_spectra;
            self.scoreSpectra(annotated_spectra, picked_spectra, features, scored_spectra, compute_features);
            return scored_spectra;
        }, "annotated_spectra"_a, "picked_spectra"_a, "features"_a, "compute_features"_a, 
            R"doc(
Score spectra based on TIC, FWHM, and SNR

Scores are computed using configurable weights for each metric.

:param annotated_spectra: The annotated spectra to score (for TIC and SNR)
:param picked_spectra: The picked peaks found on each of the annotated spectra (for FWHM)
:param features: The score information is also added to this FeatureMap; picked peaks' FWHMs are saved in the features' subordinates
:param compute_features: If False, `features` will be ignored
:return: The scored spectra (a copy of annotated_spectra with the added score information)
)doc")
        .def("scoreSpectra", [](const OpenMS::TargetedSpectraExtractor& self, const std::vector<OpenMS::MSSpectrum>& annotated_spectra, const std::vector<OpenMS::MSSpectrum>& picked_spectra) {
            std::vector<OpenMS::MSSpectrum> scored_spectra;
            self.scoreSpectra(annotated_spectra, picked_spectra, scored_spectra);
            return scored_spectra;
        }, "annotated_spectra"_a, "picked_spectra"_a, 
            R"doc(
Score spectra based on TIC, FWHM, and SNR (without feature map)

Scores are computed using configurable weights for each metric.

:param annotated_spectra: The annotated spectra to score (for TIC and SNR)
:param picked_spectra: The picked peaks found on each of the annotated spectra (for FWHM)
:return: The scored spectra (a copy of annotated_spectra with the added score information)
)doc")
        .def("selectSpectra", [](const OpenMS::TargetedSpectraExtractor& self, const std::vector<OpenMS::MSSpectrum>& scored_spectra, const OpenMS::FeatureMap& features, OpenMS::FeatureMap& selected_features, bool compute_features) {
            std::vector<OpenMS::MSSpectrum> selected_spectra;
            self.selectSpectra(scored_spectra, features, selected_spectra, selected_features, compute_features);
            return selected_spectra;
        }, "scored_spectra"_a, "features"_a, "selected_features"_a, "compute_features"_a, 
            R"doc(
Select the highest scoring spectrum for each transition

:param scored_spectra: Input annotated and scored spectra
:param features: Input features
:param selected_features: Output selected features
:param compute_features: If False, `selected_features` will be ignored
:return: The selected spectra
)doc")
        .def("selectSpectra", [](const OpenMS::TargetedSpectraExtractor& self, const std::vector<OpenMS::MSSpectrum>& scored_spectra) {
            std::vector<OpenMS::MSSpectrum> selected_spectra;
            self.selectSpectra(scored_spectra, selected_spectra);
            return selected_spectra;
        }, "scored_spectra"_a, 
            R"doc(
Select the highest scoring spectrum for each transition (without features)

:param scored_spectra: Input annotated and scored spectra
:return: The selected spectra
)doc")
        .def("extractSpectra", [](const OpenMS::TargetedSpectraExtractor& self, const OpenMS::MSExperiment& experiment, const OpenMS::TargetedExperiment& targeted_exp, bool compute_features) { std::vector<OpenMS::MSSpectrum> extracted_spectra; OpenMS::FeatureMap extracted_features; self.extractSpectra(experiment, targeted_exp, extracted_spectra, extracted_features, compute_features); return nb::make_tuple(extracted_spectra, extracted_features); }, "experiment"_a, "targeted_exp"_a, "compute_features"_a, 
            R"doc(
Complete pipeline: annotate, pick, score, and select spectra

Runs the full extraction workflow in a single call.

:param experiment: The input experiment
:param targeted_exp: The target list
:param compute_features: If False, no features are extracted
:return: Tuple of (extracted_spectra, extracted_features)
)doc")
        .def("extractSpectra", [](const OpenMS::TargetedSpectraExtractor& self, const OpenMS::MSExperiment& experiment, const OpenMS::TargetedExperiment& targeted_exp) {
            std::vector<OpenMS::MSSpectrum> extracted_spectra;
            self.extractSpectra(experiment, targeted_exp, extracted_spectra);
            return extracted_spectra;
        }, "experiment"_a, "targeted_exp"_a, 
            R"doc(
Complete extraction pipeline (without features)

:param experiment: The input experiment
:param targeted_exp: The target list
:return: The spectra related to the transitions
)doc")
        .def("extractSpectra", [](const OpenMS::TargetedSpectraExtractor& self, const OpenMS::MSExperiment& experiment, const OpenMS::FeatureMap& ms1_features) {
            std::vector<OpenMS::MSSpectrum> extracted_spectra;
            self.extractSpectra(experiment, ms1_features, extracted_spectra);
            return extracted_spectra;
        }, "experiment"_a, "ms1_features"_a, 
            R"doc(
Complete extraction pipeline using an MS1 feature map

:param experiment: The input experiment
:param ms1_features: The MS1 features map
:return: The spectra related to the transitions
)doc")
        .def("extractSpectra", [](const OpenMS::TargetedSpectraExtractor& self, const OpenMS::MSExperiment& experiment, const OpenMS::FeatureMap& ms1_features, OpenMS::FeatureMap& extracted_features) {
            std::vector<OpenMS::MSSpectrum> extracted_spectra;
            self.extractSpectra(experiment, ms1_features, extracted_spectra, extracted_features);
            return extracted_spectra;
        }, "experiment"_a, "ms1_features"_a, "extracted_features"_a, 
            R"doc(
Complete extraction pipeline using an MS1 feature map

:param experiment: The input experiment
:param ms1_features: The MS1 features map
:param extracted_features: Output features related to the extracted spectra
:return: The spectra related to the transitions
)doc")
        .def("constructTransitionsList", [](const OpenMS::TargetedSpectraExtractor& self, const OpenMS::FeatureMap& ms1_features, const OpenMS::FeatureMap& ms2_features, OpenMS::TargetedExperiment& t_exp) { return self.constructTransitionsList(ms1_features, ms2_features, t_exp); }, "ms1_features"_a, "ms2_features"_a, "t_exp"_a, 
            R"doc(
Construct a transition list from MS1 and MS2 features

:param ms1_features: MS1 feature map
:param ms2_features: MS2 feature map
:param t_exp: Output TargetedExperiment
)doc")
        .def("storeSpectraMSP", [](const OpenMS::TargetedSpectraExtractor& self, const std::string& filename, OpenMS::MSExperiment& experiment) { return self.storeSpectraMSP(filename, experiment); }, "filename"_a, "experiment"_a, 
            R"doc(
Store spectra in MSP format

:param filename: Output filename
:param experiment: Experiment to store
)doc")
        .def("mergeFeatures", [](const OpenMS::TargetedSpectraExtractor& self, const OpenMS::FeatureMap& fmap_input, OpenMS::FeatureMap& fmap_output) { return self.mergeFeatures(fmap_input, fmap_output); }, "fmap_input"_a, "fmap_output"_a, 
            R"doc(
Merge features from input to output map

:param fmap_input: Input feature map
:param fmap_output: Output feature map (modified in place)
)doc")

        .def("getDefaultParameters", [](const OpenMS::TargetedSpectraExtractor& self, OpenMS::Param& params) {
            self.getDefaultParameters(params);
        }, "params"_a, "Get default parameters (fills output param)")
        .def("getDefaultParameters", [](const OpenMS::TargetedSpectraExtractor& self) {
            OpenMS::Param params;
            self.getDefaultParameters(params);
            return params;
        }, "Get default parameters (returns Param)")
        ;

    // -----------------------------------------------------------------------
    // TextFile
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::TextFile>(m, "TextFile", "OpenMS class TextFile")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::TextFile &>())
        .def("__copy__", [](const OpenMS::TextFile& self) { return OpenMS::TextFile(self); })
        .def("__deepcopy__", [](const OpenMS::TextFile& self, nb::dict) { return OpenMS::TextFile(self); }, "memo"_a)
        .def(nb::init<std::string, bool, int, bool, std::string>(), "filename"_a, "trim_lines"_a = false, "first_n"_a = -1, "skip_empty_lines"_a = false, "comment_symbol"_a = "")
        .def("load", [](OpenMS::TextFile& self, const std::string& filename, bool trim_lines, int first_n, bool skip_empty_lines, const std::string& comment_symbol) { return self.load(filename, trim_lines, first_n, skip_empty_lines, comment_symbol); }, "filename"_a, "trim_lines"_a = false, "first_n"_a = -1, "skip_empty_lines"_a = false, "comment_symbol"_a = "", 
            R"doc(
Loads data from a text file

:param filename: The input file name
:param trim_lines: Whether or not the lines are trimmed when reading them from file
:param first_n: If set, only `first_n` lines the lines from the beginning of the file are read
:param skip_empty_lines: Should empty lines be skipped? If used in conjunction with `trim_lines`, also lines with only whitespace will be skipped. Skipped lines do not count towards the total number of read lines
)doc")
        .def("store", [](OpenMS::TextFile& self, const std::string& filename) { return self.store(filename); }, "filename"_a, "Writes the data to a file")
        .def("addLine", [](OpenMS::TextFile& self, const std::string& line) { self.addLine(line); }, "line"_a, "Appends a line to the internal buffer")
        ;

    // -----------------------------------------------------------------------
    // CsvFile
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::CsvFile, OpenMS::TextFile>(m, "CsvFile", 
        R"doc(
This class handles csv files. Currently only loading is implemented.
Does NOT support comment lines!
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::CsvFile &>())
        .def("__copy__", [](const OpenMS::CsvFile& self) { return OpenMS::CsvFile(self); })
        .def("__deepcopy__", [](const OpenMS::CsvFile& self, nb::dict) { return OpenMS::CsvFile(self); }, "memo"_a)
        .def(nb::init<std::string, char, bool, int>())
        .def("load", [](OpenMS::CsvFile& self, const std::string& filename, char is, bool ie, int first_n) { return self.load(filename, is, ie, first_n); }, "filename"_a, "is"_a = ',', "ie"_a = false, "first_n"_a = -1, "Loads data from a text file")
        .def("store", [](OpenMS::CsvFile& self, const std::string& filename) { return self.store(filename); }, "filename"_a, "Stores the buffer's content into a file")
        .def("addRow", [](OpenMS::CsvFile& self, const std::vector<std::string>& list) { return self.addRow(list); }, "list"_a, "Add a row to the buffer")
        .def("clear", [](OpenMS::CsvFile& self) { return self.clear(); }, "Clears the buffer")
        .def("getRow", [](const OpenMS::CsvFile& self, size_t row) {
            std::vector<std::string> list;
            auto result = self.getRow(row, list);
            return nb::make_tuple(result, list);
        }, "row"_a, "Writes all items from a row to list")
        ;

    // -----------------------------------------------------------------------
    // AbsoluteQuantitationMethodFile
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::AbsoluteQuantitationMethodFile, OpenMS::CsvFile>(m, "AbsoluteQuantitationMethodFile", 
        R"doc(
File adapter for AbsoluteQuantitationMethod files. Loads and stores .csv or .tsv
files describing absolute quantitation methods including calibration curve
parameters, limits of detection/quantitation, and transformation models
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::AbsoluteQuantitationMethodFile &>())
        .def("__copy__", [](const OpenMS::AbsoluteQuantitationMethodFile& self) { return OpenMS::AbsoluteQuantitationMethodFile(self); })
        .def("__deepcopy__", [](const OpenMS::AbsoluteQuantitationMethodFile& self, nb::dict) { return OpenMS::AbsoluteQuantitationMethodFile(self); }, "memo"_a)
        ;

    // -----------------------------------------------------------------------
    // MRMFeaturePickerFile
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::MRMFeaturePickerFile, OpenMS::CsvFile>(m, "MRMFeaturePickerFile", 
        R"doc(
_MRMFeaturePickerFile_ loads components and components groups parameters from a .csv file

The structures defined in [MRMFeaturePicker](@ref MRMFeaturePicker) are used

It is required that columns `component_name` and `component_group_name` are present.
Lines whose `component_name`'s or `component_group_name`'s value is an empty string, will be skipped.
The class supports the absence of information within other columns.

A reduced example of the expected format (fewer columns are shown here):
> component_name,component_group_name,TransitionGroupPicker:stop_after_feature,TransitionGroupPicker:PeakPickerChromatogram:sgolay_frame_length
> arg-L.arg-L_1.Heavy,arg-L,2,15
> arg-L.arg-L_1.Light,arg-L,2,17
> orn.orn_1.Heavy,orn,3,21
> orn.orn_1.Light,orn,3,13
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::MRMFeaturePickerFile &>())
        .def("__copy__", [](const OpenMS::MRMFeaturePickerFile& self) { return OpenMS::MRMFeaturePickerFile(self); })
        .def("__deepcopy__", [](const OpenMS::MRMFeaturePickerFile& self, nb::dict) { return OpenMS::MRMFeaturePickerFile(self); }, "memo"_a)
        ;

    // -----------------------------------------------------------------------
    // MRMFeatureQCFile
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::MRMFeatureQCFile, OpenMS::CsvFile>(m, "MRMFeatureQCFile", 
        R"doc(
File adapter for MRMFeatureQC files

Loads and stores .csv or .tsv files describing an MRMFeatureQC
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::MRMFeatureQCFile &>())
        .def("__copy__", [](const OpenMS::MRMFeatureQCFile& self) { return OpenMS::MRMFeatureQCFile(self); })
        .def("__deepcopy__", [](const OpenMS::MRMFeatureQCFile& self, nb::dict) { return OpenMS::MRMFeatureQCFile(self); }, "memo"_a)
        .def("load", [](const OpenMS::MRMFeatureQCFile& self, const std::string& filename, bool is_component_group) { OpenMS::MRMFeatureQC mrmfqc; self.load(filename, mrmfqc, is_component_group); return mrmfqc; }, "filename"_a, "is_component_group"_a, 
            R"doc(
Loads an MRMFeatureQC file

:param filename: The path to the input file
:param is_component_group: True if the user intends to load ComponentGroupQCs data, false otherwise
:return: The class which contains the criteria
:raises:
  Exception: FileNotFound is thrown if the file could not be opened
:raises:
  Exception: ParseError is thrown if an error occurs during parsing
)doc")
        ;

    // -----------------------------------------------------------------------
    // TheoreticalSpectrumGenerator
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::TheoreticalSpectrumGenerator, OpenMS::DefaultParamHandler>(m, "TheoreticalSpectrumGenerator", 
        R"doc(
Generates theoretical spectra for peptides with various options
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::TheoreticalSpectrumGenerator &>())
        .def("__copy__", [](const OpenMS::TheoreticalSpectrumGenerator& self) { return OpenMS::TheoreticalSpectrumGenerator(self); })
        .def("__deepcopy__", [](const OpenMS::TheoreticalSpectrumGenerator& self, nb::dict) { return OpenMS::TheoreticalSpectrumGenerator(self); }, "memo"_a)

        .def("getSpectrum", [](OpenMS::TheoreticalSpectrumGenerator& self, OpenMS::MSSpectrum& spec, const OpenMS::AASequence& peptide, int min_charge, int max_charge) {
            self.getSpectrum(spec, peptide, min_charge, max_charge);
        }, "spec"_a, "peptide"_a, "min_charge"_a, "max_charge"_a, "Generates a spectrum for a peptide sequence, with the ion types that are set in the tool parameters")
        .def("getPrefixAndSuffixIonsMZ", [](const OpenMS::TheoreticalSpectrumGenerator& self, const OpenMS::AASequence& peptide, int charge) {
            std::vector<float> spectrum;
            self.getPrefixAndSuffixIonsMZ(spectrum, peptide, charge);
            size_t n = spectrum.size();
            float* data = new float[n];
            std::copy(spectrum.begin(), spectrum.end(), data);
            nb::capsule owner(data, [](void* p) noexcept { delete[] static_cast<float*>(p); });
            return nb::ndarray<nb::numpy, float, nb::ndim<1>>(data, {n}, owner);
        }, "peptide"_a, "charge"_a, "Returns the prefix and suffix ion m/z values for a peptide as a numpy float array")
        ;

    // -----------------------------------------------------------------------
    // TheoreticalSpectrumGeneratorXLMS
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::TheoreticalSpectrumGeneratorXLMS, OpenMS::DefaultParamHandler>(m, "TheoreticalSpectrumGeneratorXLMS", 
        R"doc(
Generates theoretical spectra for cross-linked peptides
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::TheoreticalSpectrumGeneratorXLMS &>())
        .def("__copy__", [](const OpenMS::TheoreticalSpectrumGeneratorXLMS& self) { return OpenMS::TheoreticalSpectrumGeneratorXLMS(self); })
        .def("__deepcopy__", [](const OpenMS::TheoreticalSpectrumGeneratorXLMS& self, nb::dict) { return OpenMS::TheoreticalSpectrumGeneratorXLMS(self); }, "memo"_a)
        .def("getLinearIonSpectrum", [](const OpenMS::TheoreticalSpectrumGeneratorXLMS& self, OpenMS::MSSpectrum& spectrum, OpenMS::AASequence peptide, size_t link_pos, bool frag_alpha, int charge, size_t link_pos_2) {
            self.getLinearIonSpectrum(spectrum, peptide, link_pos, frag_alpha, charge, link_pos_2);
        }, "spectrum"_a, "peptide"_a, "link_pos"_a, "frag_alpha"_a, "charge"_a = 1, "link_pos_2"_a = 0,
            R"doc(
Generates fragment ions not containing the cross-linker for one peptide

B-ions are generated from the beginning of the peptide up to the first linked position,
y-ions are generated from the second linked position up the end of the peptide.
If link_pos_2 is 0, a mono-link or cross-link is assumed and the second position is the same as the first position.
For a loop-link two different positions can be set and link_pos_2 must be larger than link_pos
The generated ion types and other additional settings are determined by the tool parameters

:param spectrum: The spectrum to which the new peaks are added (in place). Does not have to be empty, the generated peaks will be pushed onto it
:param peptide: The peptide to fragment
:param link_pos: The position of the cross-linker on the given peptide
:param frag_alpha: True, if the fragmented peptide is the Alpha peptide. Used for ion-name annotation
:param charge: The maximal charge of the ions
:param link_pos_2: A second position for the linker, in case it is a loop link
)doc")
        .def("getXLinkIonSpectrum", [](const OpenMS::TheoreticalSpectrumGeneratorXLMS& self, OpenMS::MSSpectrum& spectrum, OpenMS::AASequence peptide, size_t link_pos, double precursor_mass, bool frag_alpha, int mincharge, int maxcharge, size_t link_pos_2) {
            self.getXLinkIonSpectrum(spectrum, peptide, link_pos, precursor_mass, frag_alpha, mincharge, maxcharge, link_pos_2);
        }, "spectrum"_a, "peptide"_a, "link_pos"_a, "precursor_mass"_a, "frag_alpha"_a, "mincharge"_a, "maxcharge"_a, "link_pos_2"_a = 0,
            R"doc(
Generates fragment ions containing the cross-linker for one peptide

B-ions are generated from the first linked position up to the end of the peptide,
y-ions are generated from the beginning of the peptide up to the second linked position.
If link_pos_2 is 0, a mono-link or cross-link is assumed and the second position is the same as the first position.
For a loop-link two different positions can be set and link_pos_2 must be larger than link_pos.
Since in the case of a cross-link a whole second peptide is attached to the other side of the cross-link,
a precursor mass for the two peptides and the linker is needed.
In the case of a loop link the precursor mass is the mass of the only peptide and the linker.
The generated ion types and other additional settings are determined by the tool parameters

:param spectrum: The spectrum to which the new peaks are added (in place). Does not have to be empty, the generated peaks will be pushed onto it
:param peptide: The peptide to fragment
:param link_pos: The position of the cross-linker on the given peptide
:param precursor_mass: The mass of the whole cross-link candidate or the precursor mass of the experimental MS2 spectrum
:param frag_alpha: True, if the fragmented peptide is the Alpha peptide. Used for ion-name annotation
:param mincharge: The minimal charge of the ions
:param maxcharge: The maximal charge of the ions, it should be the precursor charge and is used to generate precursor ion peaks
:param link_pos_2: A second position for the linker, in case it is a loop link
)doc")
        .def("getXLinkIonSpectrum", [](const OpenMS::TheoreticalSpectrumGeneratorXLMS& self, OpenMS::MSSpectrum& spectrum, OpenMS::OPXLDataStructs::ProteinProteinCrossLink crosslink, bool frag_alpha, int mincharge, int maxcharge) {
            self.getXLinkIonSpectrum(spectrum, crosslink, frag_alpha, mincharge, maxcharge);
        }, "spectrum"_a, "crosslink"_a, "frag_alpha"_a, "mincharge"_a, "maxcharge"_a,
            R"doc(
Generates fragment ions containing the cross-linker for a pair of peptides

B-ions are generated from the first linked position up to the end of the peptide,
y-ions are generated from the beginning of the peptide up to the second linked position.
This function generates neutral loss ions by considering both linked peptides.
Only one of the peptides, decided by frag_alpha, is fragmented.
This simplifies the function, but it has to be called twice to get all fragments of a peptide pair.
This function is not suitable to generate fragments for mono-links or loop-links.
The generated ion types and other additional settings are determined by the tool parameters.
No peaks are generated for a cross-link without an alpha peptide (e.g. a default-constructed one);
use cross-links from candidate generation, e.g. OPXLHelper.buildCandidates

:param spectrum: The spectrum to which the new peaks are added (in place). Does not have to be empty, the generated peaks will be pushed onto it
:param crosslink: ProteinProteinCrossLink to be fragmented
:param frag_alpha: True, if the fragmented peptide is the Alpha peptide
:param mincharge: The minimal charge of the ions
:param maxcharge: The maximal charge of the ions, it should be the precursor charge and is used to generate precursor ion peaks
)doc")
        ;

    // -----------------------------------------------------------------------
    // ThresholdMower
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::ThresholdMower, OpenMS::DefaultParamHandler>(m, "ThresholdMower", 
        R"doc(
Removes all peaks below an intensity threshold
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::ThresholdMower &>())
        .def("__copy__", [](const OpenMS::ThresholdMower& self) { return OpenMS::ThresholdMower(self); })
        .def("__deepcopy__", [](const OpenMS::ThresholdMower& self, nb::dict) { return OpenMS::ThresholdMower(self); }, "memo"_a)
        .def("filterPeakSpectrum", [](OpenMS::ThresholdMower& self, OpenMS::MSSpectrum& spectrum) { return self.filterPeakSpectrum(spectrum); }, "spectrum"_a)
        .def("filterPeakMap", [](OpenMS::ThresholdMower& self, OpenMS::MSExperiment& exp) { return self.filterPeakMap(exp); }, "exp"_a)
        ;

    // -----------------------------------------------------------------------
    // TransitionTSVFile
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::TransitionTSVFile, OpenMS::ProgressLogger>(m, "TransitionTSVFile", 
        R"doc(
This class supports reading and writing of OpenSWATH transition lists
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::TransitionTSVFile &>())
        .def("__copy__", [](const OpenMS::TransitionTSVFile& self) { return OpenMS::TransitionTSVFile(self); })
        .def("__deepcopy__", [](const OpenMS::TransitionTSVFile& self, nb::dict) { return OpenMS::TransitionTSVFile(self); }, "memo"_a)
        .def("validateTargetedExperiment", [](OpenMS::TransitionTSVFile& self, const OpenMS::TargetedExperiment& targeted_exp) { return self.validateTargetedExperiment(targeted_exp); }, "targeted_exp"_a, "Validate a TargetedExperiment (check that all ids are unique)")
        .def("convertTargetedExperimentToTSV", [](OpenMS::TransitionTSVFile& self, const std::string& filename, OpenMS::TargetedExperiment& targeted_exp) { self.convertTargetedExperimentToTSV(filename.c_str(), targeted_exp); }, "filename"_a, "targeted_exp"_a, "Write a TargetedExperiment to a TSV file")
        .def("convertTSVToTargetedExperiment", [](OpenMS::TransitionTSVFile& self, const std::string& filename, OpenMS::TargetedExperiment& targeted_exp) {
            self.convertTSVToTargetedExperiment(filename.c_str(), OpenMS::FileTypes::TSV, targeted_exp);
        }, "filename"_a, "targeted_exp"_a, "Read a TSV file into a TargetedExperiment")
        ;

    // -----------------------------------------------------------------------
    // TransitionPQPFile
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::TransitionPQPFile, OpenMS::TransitionTSVFile>(m, "TransitionPQPFile", "This class supports reading and writing of PQP files")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::TransitionPQPFile &>())
        .def("__copy__", [](const OpenMS::TransitionPQPFile& self) { return OpenMS::TransitionPQPFile(self); })
        .def("__deepcopy__", [](const OpenMS::TransitionPQPFile& self, nb::dict) { return OpenMS::TransitionPQPFile(self); }, "memo"_a)
        .def("validateTargetedExperiment", [](OpenMS::TransitionPQPFile& self, const OpenMS::TargetedExperiment& targeted_exp) { return self.validateTargetedExperiment(targeted_exp); }, "targeted_exp"_a)
        .def("convertPQPToTargetedExperiment", [](OpenMS::TransitionPQPFile& self, const std::string& filename, OpenMS::TargetedExperiment& targeted_exp, bool legacy_traml_id) { self.convertPQPToTargetedExperiment(filename.c_str(), targeted_exp, legacy_traml_id); }, "filename"_a, "targeted_exp"_a, "legacy_traml_id"_a = false, 
            R"doc(
Read in a PQP file and construct a targeted experiment (TraML structure)

:param filename: The input file
:param targeted_exp: The output targeted experiment
:param legacy_traml_id: Should legacy TraML IDs be used (boolean)?
)doc")
        .def("convertTargetedExperimentToPQP", [](OpenMS::TransitionPQPFile& self, const std::string& filename, OpenMS::TargetedExperiment& targeted_exp) { self.convertTargetedExperimentToPQP(filename.c_str(), targeted_exp); }, "filename"_a, "targeted_exp"_a, 
            R"doc(
Write out a targeted experiment (TraML structure) into a PQP file

:param filename: The output file
:param targeted_exp: The targeted experiment
)doc")
        ;

    // -----------------------------------------------------------------------
    // WindowMower
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::WindowMower, OpenMS::DefaultParamHandler>(m, "WindowMower", 
        R"doc(
Retains the highest peaks in a sliding or jumping window
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::WindowMower &>())
        .def("__copy__", [](const OpenMS::WindowMower& self) { return OpenMS::WindowMower(self); })
        .def("__deepcopy__", [](const OpenMS::WindowMower& self, nb::dict) { return OpenMS::WindowMower(self); }, "memo"_a)
        .def("filterPeakSpectrum", [](OpenMS::WindowMower& self, OpenMS::MSSpectrum& spectrum) { return self.filterPeakSpectrum(spectrum); }, "spectrum"_a)
        .def("filterPeakMap", [](OpenMS::WindowMower& self, OpenMS::MSExperiment& exp) { return self.filterPeakMap(exp); }, "exp"_a)

        .def("filterPeakSpectrumForTopNInSlidingWindow", [](OpenMS::WindowMower& self, OpenMS::MSSpectrum& spectrum) {
            self.filterPeakSpectrumForTopNInSlidingWindow(spectrum);
        }, "spectrum"_a, "Sliding window version (slower)")
        .def("filterPeakSpectrumForTopNInJumpingWindow", [](OpenMS::WindowMower& self, OpenMS::MSSpectrum& spectrum) { self.filterPeakSpectrumForTopNInJumpingWindow(spectrum); }, "spectrum"_a, "Jumping window version (faster)")
        ;

    // -----------------------------------------------------------------------
    // XFDRAlgorithm
    // -----------------------------------------------------------------------
    auto xfdralgorithm_class = nb::class_<OpenMS::XFDRAlgorithm, OpenMS::DefaultParamHandler>(m, "XFDRAlgorithm", 
        R"doc(
Calculates false discovery rate estimates on crosslink
identifications
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::XFDRAlgorithm &>())
        .def("__copy__", [](const OpenMS::XFDRAlgorithm& self) { return OpenMS::XFDRAlgorithm(self); })
        .def("__deepcopy__", [](const OpenMS::XFDRAlgorithm& self, nb::dict) { return OpenMS::XFDRAlgorithm(self); }, "memo"_a)
        .def("run", [](OpenMS::XFDRAlgorithm& self, OpenMS::PeptideIdentificationList& peptide_ids, OpenMS::ProteinIdentification& protein_id) { return self.run(peptide_ids, protein_id); }, "peptide_ids"_a, "protein_id"_a)
        .def("validateClassArguments", [](const OpenMS::XFDRAlgorithm& self) { return self.validateClassArguments(); })
        ;
    // ExitCodes enum nested under XFDRAlgorithm
    nb::enum_<OpenMS::XFDRAlgorithm::ExitCodes>(xfdralgorithm_class, "ExitCodes", nb::is_arithmetic())
        .value("EXECUTION_OK", OpenMS::XFDRAlgorithm::ExitCodes::EXECUTION_OK)
        .value("ILLEGAL_PARAMETERS", OpenMS::XFDRAlgorithm::ExitCodes::ILLEGAL_PARAMETERS)
        .value("UNEXPECTED_RESULT", OpenMS::XFDRAlgorithm::ExitCodes::UNEXPECTED_RESULT)
        ;

    // -----------------------------------------------------------------------
    // XMLFile
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::Internal::XMLFile>(m, "XMLFile", "OpenMS class XMLFile")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::Internal::XMLFile &>())
        .def("__copy__", [](const OpenMS::Internal::XMLFile& self) { return OpenMS::Internal::XMLFile(self); })
        .def("__deepcopy__", [](const OpenMS::Internal::XMLFile& self, nb::dict) { return OpenMS::Internal::XMLFile(self); }, "memo"_a)
        .def(nb::init<std::string, std::string>())
        .def("getVersion", [](const OpenMS::Internal::XMLFile& self) { return self.getVersion(); }, "Return the version of the schema")
        ;

    // -----------------------------------------------------------------------
    // ConsensusXMLFile
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::ConsensusXMLFile, OpenMS::Internal::XMLFile>(m, "ConsensusXMLFile", 
        R"doc(
File adapter for consensusXML files

Provides methods to load and store consensus maps in consensusXML format.
ConsensusXML files store consensus features linking corresponding features across
multiple LC-MS runs, typically used for quantification workflows.

Usage:

.. code-block:: python

  cm = ConsensusMap()
  ConsensusXMLFile().load("test.consensusXML", cm)
  for cf in cm:
    print(cf.getRT(), cf.getMZ(), cf.getIntensity())
)doc")
        .def(nb::init<>())
        .def("getOptions", [](OpenMS::ConsensusXMLFile& self) -> OpenMS::PeakFileOptions { return self.getOptions(); }, "Returns a copy of the options for loading/storing")
        .def("setOptions", [](OpenMS::ConsensusXMLFile& self, const OpenMS::PeakFileOptions& options) { self.getOptions() = options; }, "options"_a, "Sets the options for loading/storing")

        .def("load", [](OpenMS::ConsensusXMLFile& self, const std::string& filename, OpenMS::ConsensusMap& map) {
            nb::gil_scoped_release release;
            self.load(filename, map);
        }, "filename"_a, "map"_a, "Load a consensusXML file")

        .def("store", [](OpenMS::ConsensusXMLFile& self, const std::string& filename, const OpenMS::ConsensusMap& map) {
            nb::gil_scoped_release release;
            self.store(filename, map);
        }, "filename"_a, "map"_a, "Store a ConsensusMap to consensusXML")
        ;

    // -----------------------------------------------------------------------
    // FeatureXMLFile
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::FeatureXMLFile, OpenMS::Internal::XMLFile>(m, "FeatureXMLFile", 
        R"doc(
File adapter for featureXML files

Provides methods to load and store feature maps in featureXML format.
FeatureXML files store LC-MS features with their convex hulls, intensities, and metadata.

Usage:

.. code-block:: python

  fm = FeatureMap()
  FeatureXMLFile().load("test.featureXML", fm)
  for feature in fm:
    print(feature.getRT(), feature.getMZ(), feature.getIntensity())
)doc")
        .def(nb::init<>())
        .def("loadSize", [](OpenMS::FeatureXMLFile& self, const std::string& filename) { return self.loadSize(filename); }, "filename"_a, "Counts the number of features in the file without loading the full data")
        .def("getOptions", [](OpenMS::FeatureXMLFile& self) -> OpenMS::FeatureFileOptions { return self.getOptions(); }, "Access to the options for loading/storing")
        .def("setOptions", [](OpenMS::FeatureXMLFile& self, const OpenMS::FeatureFileOptions& p0) { return self.setOptions(p0); }, "options"_a, "Setter for options for loading/storing")

        .def("load", [](OpenMS::FeatureXMLFile& self, const std::string& filename, OpenMS::FeatureMap& map) {
            nb::gil_scoped_release release;
            self.load(filename, map);
        }, "filename"_a, "map"_a, "Load a featureXML file")

        .def("store", [](OpenMS::FeatureXMLFile& self, const std::string& filename, const OpenMS::FeatureMap& map) {
            nb::gil_scoped_release release;
            self.store(filename, map);
        }, "filename"_a, "map"_a, "Store a FeatureMap to featureXML")
        ;

    // -----------------------------------------------------------------------
    // IdXMLFile
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::IdXMLFile, OpenMS::Internal::XMLFile>(m, "IdXMLFile", 
        R"doc(
File adapter for idXML files

Provides methods to load and store identification data in idXML format.
idXML files store protein and peptide identifications from database search engines.

Usage:

.. code-block:: python

  protein_ids = []
  peptide_ids = []
  IdXMLFile().load("test.idXML", protein_ids, peptide_ids)
)doc")
        .def(nb::init<>())

        .def("_load_internal", [](OpenMS::IdXMLFile& self, const std::string& filename) {
            std::vector<OpenMS::ProteinIdentification> proteins;
            OpenMS::PeptideIdentificationList peptides;
            {
                nb::gil_scoped_release release;
                self.load(filename, proteins, peptides);
            }
            std::vector<OpenMS::PeptideIdentification> peptide_vec(peptides.begin(), peptides.end());
            return nb::make_tuple(proteins, peptide_vec);
        }, "filename"_a, "Load an idXML file, returns tuple (proteins, peptides)")

        .def("_store_internal", [](OpenMS::IdXMLFile& self, const std::string& filename,
                         const std::vector<OpenMS::ProteinIdentification>& proteins,
                         const std::vector<OpenMS::PeptideIdentification>& peptides) {
            OpenMS::PeptideIdentificationList peptide_list(peptides);
            nb::gil_scoped_release release;
            self.store(filename, proteins, peptide_list);
        }, "filename"_a, "proteins"_a, "peptides"_a, "Store to an idXML file")
        ;

    // -----------------------------------------------------------------------
    // MascotXMLFile
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::MascotXMLFile, OpenMS::Internal::XMLFile>(m, "MascotXMLFile", 
        R"doc(
Used to load Mascot XML files
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::MascotXMLFile &>())
        .def("__copy__", [](const OpenMS::MascotXMLFile& self) { return OpenMS::MascotXMLFile(self); })
        .def("__deepcopy__", [](const OpenMS::MascotXMLFile& self, nb::dict) { return OpenMS::MascotXMLFile(self); }, "memo"_a)
        .def_static("initializeLookup", [](OpenMS::SpectrumMetaDataLookup& lookup, const OpenMS::PeakMap& experiment, const std::string& scan_regex) { OpenMS::MascotXMLFile::initializeLookup(lookup, experiment, scan_regex); }, "lookup"_a, "experiment"_a, "scan_regex"_a = "", "Initialize spectrum lookup")
        .def("load", [](OpenMS::MascotXMLFile& self, const std::string& filename, OpenMS::ProteinIdentification& protein_identification, OpenMS::PeptideIdentificationList& id_data, const OpenMS::SpectrumMetaDataLookup& lookup) { self.load(filename, protein_identification, id_data, lookup); }, "filename"_a, "protein_identification"_a, "id_data"_a, "lookup"_a, "Load Mascot XML file")
        ;

    // -----------------------------------------------------------------------
    // MzDataFile
    // -----------------------------------------------------------------------
    auto mzdatafile_class = nb::class_<OpenMS::MzDataFile, OpenMS::Internal::XMLFile>(m, "MzDataFile", 
        R"doc(
File adapter for MzData files
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::MzDataFile &>())
        .def("__copy__", [](const OpenMS::MzDataFile& self) { return OpenMS::MzDataFile(self); })
        .def("__deepcopy__", [](const OpenMS::MzDataFile& self, nb::dict) { return OpenMS::MzDataFile(self); }, "memo"_a)
        .def("getOptions", [](OpenMS::MzDataFile& self) -> OpenMS::PeakFileOptions { return self.getOptions(); }, "Returns the options for loading/storing")
        .def("setOptions", [](OpenMS::MzDataFile& self, const OpenMS::PeakFileOptions& p0) { return self.setOptions(p0); }, "options"_a, "Sets options for loading/storing")
        .def("load", [](OpenMS::MzDataFile& self, const std::string& filename) { OpenMS::MSExperiment map; { nb::gil_scoped_release release; self.load(filename, map); } return map; }, "filename"_a, 
            R"doc(
Loads a map from a MzData file

:param filename: Directory of the file with the file name
:return: The loaded MSExperiment
:raises:
  Exception: FileNotFound is thrown if the file could not be opened
:raises:
  Exception: ParseError is thrown if an error occurs during parsing
)doc")
        .def("load", [](OpenMS::MzDataFile& self, const std::string& filename, OpenMS::MSExperiment& map) { nb::gil_scoped_release release; self.load(filename, map); }, "filename"_a, "map"_a, "Loads a map from a MzData file into the given MSExperiment")
        .def("store", [](const OpenMS::MzDataFile& self, const std::string& filename, const OpenMS::MSExperiment& map) { nb::gil_scoped_release release; return self.store(filename, map); }, "filename"_a, "map"_a,
            R"doc(
Stores a map in a MzData file

:param filename: Directory of the file with the file name
:param map: It has to be a MSExperiment or have the same interface
:raises:
  Exception: UnableToCreateFile is thrown if the file could not be created
)doc")
        .def("isSemanticallyValid", [](OpenMS::MzDataFile& self, const std::string& filename) {
            std::vector<std::string> errors;
            std::vector<std::string> warnings;
            auto result = self.isSemanticallyValid(filename, errors, warnings);
            return nb::make_tuple(result, errors, warnings);
        }, "filename"_a, 
            R"doc(
Checks if a file is valid with respect to the mapping file and the controlled vocabulary

:param filename: File name of the file to be checked
:return: Tuple of (is_valid, errors, warnings)
:raises:
  Exception: FileNotFound is thrown if the file could not be opened
)doc")
        ;
    def_ProgressLogger<OpenMS::MzDataFile>(mzdatafile_class);

    // -----------------------------------------------------------------------
    // MzIdentMLFile
    // -----------------------------------------------------------------------
    auto mzidentmlfile_class = nb::class_<OpenMS::MzIdentMLFile, OpenMS::Internal::XMLFile>(m, "MzIdentMLFile", 
        R"doc(
File adapter for MzIdentML files
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::MzIdentMLFile &>())
        .def("__copy__", [](const OpenMS::MzIdentMLFile& self) { return OpenMS::MzIdentMLFile(self); })
        .def("__deepcopy__", [](const OpenMS::MzIdentMLFile& self, nb::dict) { return OpenMS::MzIdentMLFile(self); }, "memo"_a)
        .def("isSemanticallyValid", [](OpenMS::MzIdentMLFile& self, const std::string& filename) {
            std::vector<std::string> errors;
            std::vector<std::string> warnings;
            auto result = self.isSemanticallyValid(filename, errors, warnings);
            return nb::make_tuple(result, errors, warnings);
        }, "filename"_a, 
            R"doc(
Checks if a file is valid with respect to the mapping file and the controlled vocabulary

:param filename: File name of the file to be checked
:return: Tuple of (is_valid, errors, warnings)
:raises:
  Exception: FileNotFound is thrown if the file could not be opened
)doc")

        .def("_load_internal", [](OpenMS::MzIdentMLFile& self, const std::string& filename) {
            std::vector<OpenMS::ProteinIdentification> proteins;
            OpenMS::PeptideIdentificationList peptides;
            self.load(filename, proteins, peptides);
            std::vector<OpenMS::PeptideIdentification> peptide_vec(peptides.begin(), peptides.end());
            return nb::make_tuple(proteins, peptide_vec);
        }, "filename"_a, "Load an mzIdentML file, returns tuple (proteins, peptides)")

        .def("_store_internal", [](OpenMS::MzIdentMLFile& self, const std::string& filename,
                         std::vector<OpenMS::ProteinIdentification> proteins,
                         const std::vector<OpenMS::PeptideIdentification>& peptides) {
            OpenMS::PeptideIdentificationList peptide_list(peptides);
            self.store(filename, proteins, peptide_list);
        }, "filename"_a, "proteins"_a, "peptides"_a, "Store to an mzIdentML file")
        ;
    def_ProgressLogger<OpenMS::MzIdentMLFile>(mzidentmlfile_class);

    // -----------------------------------------------------------------------
    // MzMLFile
    // -----------------------------------------------------------------------
    auto mzmlfile_class = nb::class_<OpenMS::MzMLFile, OpenMS::Internal::XMLFile>(m, "MzMLFile", 
        R"doc(
File adapter for MzML files

Provides methods to load and store MzML files.
PeakFileOptions allow to load a reduced subset of the data into an MSExperiment.

See help(MSExperiment) how data is stored after loading.
See help(PeakFileOptions) for available options.

Usage:

.. code-block:: python

  exp = MSExperiment()
  MzMLFile().load("test.mzML", exp)
  spec = []
  for s in exp.getSpectra():
    if s.getMSLevel() != 1:
      spec.append(s)
  exp.setSpectra(spec)
  MzMLFile().store("filtered.mzML", exp)
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::MzMLFile &>())
        .def("__copy__", [](const OpenMS::MzMLFile& self) { return OpenMS::MzMLFile(self); })
        .def("__deepcopy__", [](const OpenMS::MzMLFile& self, nb::dict) { return OpenMS::MzMLFile(self); }, "memo"_a)
        .def("getOptions", [](OpenMS::MzMLFile& self) -> OpenMS::PeakFileOptions { return self.getOptions(); }, "Returns the options for loading/storing")
        .def("setOptions", [](OpenMS::MzMLFile& self, const OpenMS::PeakFileOptions& p0) { return self.setOptions(p0); }, "options"_a, "Set PeakFileOptions to perform filtering during loading. E.g., to load only MS1 spectra or meta data only")

        .def("load", [](OpenMS::MzMLFile& self, const std::string& filename, OpenMS::MSExperiment& exp) {
            nb::gil_scoped_release release;
            self.load(filename, exp);
        }, "filename"_a, "exp"_a, "Load an mzML file into an MSExperiment")

        .def("store", [](OpenMS::MzMLFile& self, const std::string& filename, const OpenMS::MSExperiment& exp) {
            nb::gil_scoped_release release;
            self.store(filename, exp);
        }, "filename"_a, "exp"_a, "Store an MSExperiment to an mzML file")

        .def("storeBuffer", [](OpenMS::MzMLFile& self, const OpenMS::MSExperiment& exp) {
            std::string buf;
            {
                nb::gil_scoped_release release;
                self.storeBuffer(buf, exp);
            }
            return buf;
        }, "exp"_a, "Store an MSExperiment to an in-memory mzML buffer and return it as str")

        .def("loadBuffer", [](OpenMS::MzMLFile& self, const std::string& buffer, OpenMS::MSExperiment& exp) {
            nb::gil_scoped_release release;
            self.loadBuffer(buffer, exp);
        }, "buffer"_a, "exp"_a, "Load an MSExperiment from an in-memory mzML string buffer")

        .def("transform", [](OpenMS::MzMLFile& self, const std::string& filename, nb::object consumer,
                             bool skip_full_count, bool skip_first_pass) {
            // parses into a function-local dummy PeakMap that is discarded, so the value is
            // never read back and need not be restored after each callback
            NanobindMSDataConsumer wrapper(consumer, /*caller_reads_back=*/false);
            nb::gil_scoped_release release; // the wrapper takes the GIL for each callback
            self.transform(filename, &wrapper, skip_full_count, skip_first_pass);
        }, "filename"_a, "consumer"_a, "skip_full_count"_a = false, "skip_first_pass"_a = false,
        "Transform an mzML file using a consumer object (streaming processing)."
        " The GIL is released while parsing and taken for each consumer call, so other Python threads run meanwhile; they must not use this object until it returns.")

        .def("transform", [](OpenMS::MzMLFile& self, const std::string& filename, nb::object consumer,
                             OpenMS::MSExperiment& exp, bool skip_full_count, bool skip_first_pass) {
            NanobindMSDataConsumer wrapper(consumer);
            nb::gil_scoped_release release; // the wrapper takes the GIL for each callback
            self.transform(filename, &wrapper, exp, skip_full_count, skip_first_pass);
        }, "filename"_a, "consumer"_a, "exp"_a, "skip_full_count"_a = false, "skip_first_pass"_a = false,
        "Transform an mzML file using a consumer object, also collecting the spectra into `exp`. "
        "The consumer sees each spectrum before it is appended, so modifications it makes are kept."
        " The GIL is released while parsing and taken for each consumer call, so other Python threads run meanwhile; they must not use this object or `exp` until it returns.")
        .def("isSemanticallyValid", [](OpenMS::MzMLFile& self, const std::string& filename) { OpenMS::StringList errors; OpenMS::StringList warnings; bool result = self.isSemanticallyValid(filename, errors, warnings); return nb::make_tuple(result, errors, warnings); }, "filename"_a, "Check semantic validity and return (is_valid, errors, warnings)")
        ;
    def_ProgressLogger<OpenMS::MzMLFile>(mzmlfile_class);

    // -----------------------------------------------------------------------
    // MzXMLFile
    // -----------------------------------------------------------------------
    auto mzxmlfile_class = nb::class_<OpenMS::MzXMLFile, OpenMS::Internal::XMLFile>(m, "MzXMLFile", 
        R"doc(
File adapter for MzXML files

Provides methods to load and store MzXML files.
MzXML is an older format; for new projects consider using MzML instead.

Usage:

.. code-block:: python

  exp = MSExperiment()
  MzXMLFile().load("test.mzXML", exp)
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::MzXMLFile &>())
        .def("__copy__", [](const OpenMS::MzXMLFile& self) { return OpenMS::MzXMLFile(self); })
        .def("__deepcopy__", [](const OpenMS::MzXMLFile& self, nb::dict) { return OpenMS::MzXMLFile(self); }, "memo"_a)
        .def("getOptions", [](OpenMS::MzXMLFile& self) -> OpenMS::PeakFileOptions { return self.getOptions(); }, "Returns the options for loading/storing")
        .def("setOptions", [](OpenMS::MzXMLFile& self, const OpenMS::PeakFileOptions& p0) { return self.setOptions(p0); }, "options"_a, "Sets options for loading/storing")

        .def("load", [](OpenMS::MzXMLFile& self, const std::string& filename, OpenMS::MSExperiment& exp) {
            nb::gil_scoped_release release;
            self.load(filename, exp);
        }, "filename"_a, "exp"_a, "Load an mzXML file into an MSExperiment")

        .def("store", [](OpenMS::MzXMLFile& self, const std::string& filename, const OpenMS::MSExperiment& exp) {
            nb::gil_scoped_release release;
            self.store(filename, exp);
        }, "filename"_a, "exp"_a, "Store an MSExperiment to an mzXML file")

        .def("transform", [](OpenMS::MzXMLFile& self, const std::string& filename, nb::object consumer,
                             bool skip_full_count) {
            // parses into a function-local dummy map that is discarded, so the value is
            // never read back and need not be restored after each callback
            NanobindMSDataConsumer wrapper(consumer, /*caller_reads_back=*/false);
            nb::gil_scoped_release release; // the wrapper takes the GIL for each callback
            self.transform(filename, &wrapper, skip_full_count);
        }, "filename"_a, "consumer"_a, "skip_full_count"_a = false,
        "Transform an mzXML file using a consumer object (streaming processing)."
        " The GIL is released while parsing and taken for each consumer call, so other Python threads run meanwhile; they must not use this object until it returns.")

        .def("transform", [](OpenMS::MzXMLFile& self, const std::string& filename, nb::object consumer,
                             OpenMS::MSExperiment& exp, bool skip_full_count) {
            NanobindMSDataConsumer wrapper(consumer);
            nb::gil_scoped_release release; // the wrapper takes the GIL for each callback
            self.transform(filename, &wrapper, exp, skip_full_count);
        }, "filename"_a, "consumer"_a, "exp"_a, "skip_full_count"_a = false,
        "Transform an mzXML file using a consumer object, also collecting the spectra into `exp`. "
        "The consumer sees each spectrum before it is appended, so modifications it makes are kept."
        " The GIL is released while parsing and taken for each consumer call, so other Python threads run meanwhile; they must not use this object or `exp` until it returns.")
        ;
    def_ProgressLogger<OpenMS::MzXMLFile>(mzxmlfile_class);

    // -----------------------------------------------------------------------
    // OMSSAXMLFile
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::OMSSAXMLFile, OpenMS::Internal::XMLFile>(m, "OMSSAXMLFile", 
        R"doc(
Used to load OMSSAXML files

This class is used to load documents that implement
the schema of OMSSAXML files
)doc")
        .def(nb::init<>())
        .def("load", [](OpenMS::OMSSAXMLFile& self, const std::string& filename, bool load_proteins, bool load_empty_hits) { OpenMS::ProteinIdentification protein_identification; OpenMS::PeptideIdentificationList id_data; self.load(filename, protein_identification, id_data, load_proteins, load_empty_hits); return std::make_tuple(protein_identification, id_data); }, "filename"_a, "load_proteins"_a, "load_empty_hits"_a, 
            R"doc(
Loads data from a OMSSAXML file

:param filename: The file to be loaded
:param load_proteins: If this flag is set to false, the protein identifications are not loaded
:param load_empty_hits: Many spectra will not return a hit. Report empty peptide identifications?
:return: Tuple of (protein_identification, id_data): protein identifications belonging to the whole experiment and the identifications with m/z and RT
)doc")
        .def("setModificationDefinitionsSet", [](OpenMS::OMSSAXMLFile& self, const OpenMS::ModificationDefinitionsSet& rhs) { return self.setModificationDefinitionsSet(rhs); }, "rhs"_a, "Sets the valid modifications")
        ;

    // -----------------------------------------------------------------------
    // ParamXMLFile
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::ParamXMLFile, OpenMS::Internal::XMLFile>(m, "ParamXMLFile", 
        R"doc(
The file pendant of the Param class used to load and store the param
datastructure as paramXML
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::ParamXMLFile &>())
        .def("__copy__", [](const OpenMS::ParamXMLFile& self) { return OpenMS::ParamXMLFile(self); })
        .def("__deepcopy__", [](const OpenMS::ParamXMLFile& self, nb::dict) { return OpenMS::ParamXMLFile(self); }, "memo"_a)
        .def("store", [](const OpenMS::ParamXMLFile& self, const std::string& filename, const OpenMS::Param& param) { return self.store(filename, param); }, "filename"_a, "param"_a, 
            R"doc(
Write XML file

:param filename: The filename where the param data structure should be stored
:param param: The Param class that should be stored in the file
)doc")
        .def("load", [](OpenMS::ParamXMLFile& self, const std::string& filename) { OpenMS::Param param; self.load(filename, param); return param; }, "filename"_a, 
            R"doc(
Read XML file

:param filename: The file from where to read the Param object
:return: The Param object read from the file
:raises:
  Exception: FileNotFound is thrown if the file could not be found
:raises:
  Exception: ParseError is thrown if an error occurs during parsing
)doc")
        .def("load", [](OpenMS::ParamXMLFile& self, const std::string& filename, OpenMS::Param& param) { self.load(filename, param); }, "filename"_a, "param"_a, 
            R"doc(
Read XML file

:param filename: The file from where to read the Param object
:param param: The param object where the read data should be stored
:raises:
  Exception: FileNotFound is thrown if the file could not be found
:raises:
  Exception: ParseError is thrown if an error occurs during parsing
)doc")
        ;

    // -----------------------------------------------------------------------
    // PepXMLFile
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::PepXMLFile, OpenMS::Internal::XMLFile>(m, "PepXMLFile", "Used to load and store PepXML files")
        .def(nb::init<>())
        .def("keepNativeSpectrumName", [](OpenMS::PepXMLFile& self, bool keep) { return self.keepNativeSpectrumName(keep); }, "keep"_a)
        .def("setParseUnknownScores", [](OpenMS::PepXMLFile& self, bool parse_unknown_scores) { return self.setParseUnknownScores(parse_unknown_scores); }, "parse_unknown_scores"_a)

        .def("_load_internal", [](OpenMS::PepXMLFile& self, const std::string& filename) {
            std::vector<OpenMS::ProteinIdentification> proteins;
            OpenMS::PeptideIdentificationList peptides;
            self.load(filename, proteins, peptides);
            std::vector<OpenMS::PeptideIdentification> peptide_vec(peptides.begin(), peptides.end());
            return nb::make_tuple(proteins, peptide_vec);
        }, "filename"_a, "Load a pepXML file, returns tuple (proteins, peptides)")

        .def("_store_internal", [](OpenMS::PepXMLFile& self, const std::string& filename,
                         std::vector<OpenMS::ProteinIdentification> proteins,
                         const std::vector<OpenMS::PeptideIdentification>& peptides) {
            OpenMS::PeptideIdentificationList peptide_list(peptides);
            self.store(filename, proteins, peptide_list);
        }, "filename"_a, "proteins"_a, "peptides"_a, "Store to a pepXML file")
        ;

    // -----------------------------------------------------------------------
    // PepXMLFileMascot
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::PepXMLFileMascot, OpenMS::Internal::XMLFile>(m, "PepXMLFileMascot", 
        R"doc(
Used to load Mascot PepXML files

A schema for this format can be found at http://www.matrixscience.com/xmlns/schema/pepXML_v18/pepXML_v18.xsd
)doc")
        .def(nb::init<>())
        ;

    // -----------------------------------------------------------------------
    // ProtXMLFile
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::ProtXMLFile, OpenMS::Internal::XMLFile>(m, "ProtXMLFile", 
        R"doc(
Used to load (storing not supported, yet) ProtXML files

This class is used to load (storing not supported, yet) documents that implement
the schema of ProtXML files

A documented schema for this format comes with the TPP and can also be
found at https://github.com/OpenMS/OpenMS/tree/develop/share/OpenMS/SCHEMAS

OpenMS can only read parts of the protein_summary subtree to extract
protein-peptide associations. All other parts are silently ignored

For protein groups, only the "group leader" (which is annotated with a
probability and coverage) receives these attributes. All indistinguishable
proteins of the same group only have an accession and score of -1
)doc")
        .def(nb::init<>())
        .def("load", [](OpenMS::ProtXMLFile& self, const std::string& filename) { OpenMS::ProteinIdentification protein_ids; OpenMS::PeptideIdentification peptide_ids; self.load(filename, protein_ids, peptide_ids); return std::make_tuple(protein_ids, peptide_ids); }, "filename"_a, 
            R"doc(
Loads the identifications of an ProtXML file without identifier

The information is read in and the information is stored in the
corresponding variables

:raises:
  Exception: FileNotFound is thrown if the file could not be found
:raises:
  Exception: ParseError is thrown if an error occurs during parsing
)doc")
        .def("store", [](OpenMS::ProtXMLFile& self, const std::string& filename, const OpenMS::ProteinIdentification& protein_ids, const OpenMS::PeptideIdentification& peptide_ids, const std::string& document_id) { return self.store(filename, protein_ids, peptide_ids, document_id); }, "filename"_a, "protein_ids"_a, "peptide_ids"_a, "document_id"_a = "", 
            R"doc(
Stores the data in a ProtXML file (not implemented yet)

:raises:
  Exception: NotImplemented is always thrown; storing ProtXML is not supported
)doc")
        ;

    // -----------------------------------------------------------------------
    // TraMLFile
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::TraMLFile, OpenMS::Internal::XMLFile>(m, "TraMLFile", 
        R"doc(
File adapter for TraML files

Provides methods to load and store targeted experiment data in TraML format.
TraML (Transition Markup Language) files store SRM/MRM transitions for targeted
proteomics and metabolomics experiments.

Usage:

.. code-block:: python

  targeted_exp = TargetedExperiment()
  TraMLFile().load("transitions.TraML", targeted_exp)
  for transition in targeted_exp.getTransitions():
    print(transition.getPrecursorMZ(), transition.getProductMZ())
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::TraMLFile &>())
        .def("__copy__", [](const OpenMS::TraMLFile& self) { return OpenMS::TraMLFile(self); })
        .def("__deepcopy__", [](const OpenMS::TraMLFile& self, nb::dict) { return OpenMS::TraMLFile(self); }, "memo"_a)

        .def("load", [](OpenMS::TraMLFile& self, const std::string& filename, OpenMS::TargetedExperiment& exp) {
            nb::gil_scoped_release release;
            self.load(filename, exp);
        }, "filename"_a, "exp"_a, "Load a TraML file")

        .def("store", [](OpenMS::TraMLFile& self, const std::string& filename, const OpenMS::TargetedExperiment& exp) {
            nb::gil_scoped_release release;
            self.store(filename, exp);
        }, "filename"_a, "exp"_a, "Store to a TraML file")
        .def("isSemanticallyValid", [](OpenMS::TraMLFile& self, const std::string& filename) { OpenMS::StringList errors; OpenMS::StringList warnings; bool result = self.isSemanticallyValid(filename, errors, warnings); return nb::make_tuple(result, errors, warnings); }, "filename"_a, "Check semantic validity and return (is_valid, errors, warnings)")
        ;

    // -----------------------------------------------------------------------
    // TransformationXMLFile
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::TransformationXMLFile, OpenMS::Internal::XMLFile>(m, "TransformationXMLFile", "Used to load and store TransformationXML files")
        .def(nb::init<>())
        .def("load", [](OpenMS::TransformationXMLFile& self, const std::string& filename, bool fit_model) { OpenMS::TransformationDescription transformation; self.load(filename, transformation, fit_model); return transformation; }, "filename"_a, "fit_model"_a)
        .def("load", [](OpenMS::TransformationXMLFile& self, const std::string& filename, OpenMS::TransformationDescription& td, bool fit_model) { self.load(filename, td, fit_model); }, "filename"_a, "td"_a, "fit_model"_a)
        .def("store", [](OpenMS::TransformationXMLFile& self, const std::string& filename, const OpenMS::TransformationDescription& transformation) { return self.store(filename, transformation); }, "filename"_a, "transformation"_a)
        ;

    // -----------------------------------------------------------------------
    // UnimodXMLFile
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::UnimodXMLFile, OpenMS::Internal::XMLFile>(m, "UnimodXMLFile", 
        R"doc(
Used to load XML files from unimod.org files
)doc")
        .def(nb::init<>())
        ;

    // -----------------------------------------------------------------------
    // XQuestResultXMLFile
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::XQuestResultXMLFile, OpenMS::Internal::XMLFile>(m, "XQuestResultXMLFile", 
        R"doc(
Used to load and store xQuest result files
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::XQuestResultXMLFile &>())
        .def("__copy__", [](const OpenMS::XQuestResultXMLFile& self) { return OpenMS::XQuestResultXMLFile(self); })
        .def("__deepcopy__", [](const OpenMS::XQuestResultXMLFile& self, nb::dict) { return OpenMS::XQuestResultXMLFile(self); }, "memo"_a)
        .def("getNumberOfHits", [](const OpenMS::XQuestResultXMLFile& self) { return self.getNumberOfHits(); }, "Returns the total number of hits in the file")
        .def("getMinScore", [](const OpenMS::XQuestResultXMLFile& self) { return self.getMinScore(); }, "Returns minimum score among the hits in the file")
        .def("getMaxScore", [](const OpenMS::XQuestResultXMLFile& self) { return self.getMaxScore(); }, "Returns maximum score among the hits in the file")

        .def("_load_internal", [](OpenMS::XQuestResultXMLFile& self, const std::string& filename) {
            OpenMS::PeptideIdentificationList peptides;
            std::vector<OpenMS::ProteinIdentification> proteins;
            self.load(filename, peptides, proteins);
            std::vector<OpenMS::PeptideIdentification> peptide_vec(peptides.begin(), peptides.end());
            return nb::make_tuple(proteins, peptide_vec);
        }, "filename"_a, "Load an xQuest result XML file, returns tuple (proteins, peptides)")

        .def("_store_internal", [](const OpenMS::XQuestResultXMLFile& self, const std::string& filename,
                         std::vector<OpenMS::ProteinIdentification> proteins,
                         const std::vector<OpenMS::PeptideIdentification>& peptides) {
            OpenMS::PeptideIdentificationList peptide_list(peptides);
            self.store(filename, proteins, peptide_list);
        }, "filename"_a, "proteins"_a, "peptides"_a, "Store to an xQuest result XML file")
        .def("load", [](OpenMS::XQuestResultXMLFile& self, const std::string& filename, OpenMS::PeptideIdentificationList& pep_ids, std::vector<OpenMS::ProteinIdentification>& prot_ids) { self.load(filename, pep_ids, prot_ids); }, "filename"_a, "pep_ids"_a, "prot_ids"_a, 
            R"doc(
Load the content of the xquest.xml file into the provided data structures

:param filename: Filename of the file which is to be loaded
:param pep_ids: Where the spectra with identifications of the input file will be loaded to
:param prot_ids: Where the protein identification of the input file will be loaded to
)doc")
        .def("store", [](const OpenMS::XQuestResultXMLFile& self, const std::string& filename, const std::vector<OpenMS::ProteinIdentification>& poid, const OpenMS::PeptideIdentificationList& peid) { self.store(filename, poid, peid); }, "filename"_a, "poid"_a, "peid"_a, "Stores the identifications in a xQuest XML file")
        .def_static("writeXQuestXMLSpec", [](
                const std::string& out_file,
                const std::string& base_name,
                const OpenMS::OPXLDataStructs::PreprocessedPairSpectra& preprocessed_pair_spectra,
                const std::vector<std::pair<size_t, size_t>>& spectrum_pairs,
                const std::vector<std::vector<OpenMS::OPXLDataStructs::CrossLinkSpectrumMatch>>& all_top_csms,
                const OpenMS::PeakMap& spectra,
                bool test_mode) {
            OpenMS::XQuestResultXMLFile::writeXQuestXMLSpec(out_file, base_name,
                preprocessed_pair_spectra, spectrum_pairs, all_top_csms, spectra, test_mode);
        }, "out_file"_a, "base_name"_a, "preprocessed_pair_spectra"_a, "spectrum_pairs"_a,
           "all_top_csms"_a, "spectra"_a, "test_mode"_a = false,
           "Write xQuest XML spec file (labeled, with pair spectra)")
        .def_static("writeXQuestXMLSpec", [](
                const std::string& out_file,
                const std::string& base_name,
                const std::vector<std::vector<OpenMS::OPXLDataStructs::CrossLinkSpectrumMatch>>& all_top_csms,
                const OpenMS::PeakMap& spectra,
                bool test_mode) {
            OpenMS::XQuestResultXMLFile::writeXQuestXMLSpec(out_file, base_name,
                all_top_csms, spectra, test_mode);
        }, "out_file"_a, "base_name"_a, "all_top_csms"_a, "spectra"_a, "test_mode"_a = false,
           "Write xQuest XML spec file (label-free)")
        ;

    // -----------------------------------------------------------------------
    // XTandemInfile
    // -----------------------------------------------------------------------
    auto xtandeminfile_class = nb::class_<OpenMS::XTandemInfile, OpenMS::Internal::XMLFile>(m, "XTandemInfile", "XTandem input file")
        .def(nb::init<>())
        .def("setFragmentMassTolerance", [](OpenMS::XTandemInfile& self, double tolerance) { return self.setFragmentMassTolerance(tolerance); }, "tolerance"_a)
        .def("getFragmentMassTolerance", [](const OpenMS::XTandemInfile& self) { return self.getFragmentMassTolerance(); })
        .def("setPrecursorMassTolerancePlus", [](OpenMS::XTandemInfile& self, double tol) { return self.setPrecursorMassTolerancePlus(tol); }, "tol"_a)
        .def("getPrecursorMassTolerancePlus", [](const OpenMS::XTandemInfile& self) { return self.getPrecursorMassTolerancePlus(); })
        .def("setPrecursorMassToleranceMinus", [](OpenMS::XTandemInfile& self, double tol) { return self.setPrecursorMassToleranceMinus(tol); }, "tol"_a)
        .def("getPrecursorMassToleranceMinus", [](const OpenMS::XTandemInfile& self) { return self.getPrecursorMassToleranceMinus(); })
        .def("setPrecursorErrorType", [](OpenMS::XTandemInfile& self, OpenMS::XTandemInfile::MassType mono_isotopic) { return self.setPrecursorErrorType(mono_isotopic); }, "mono_isotopic"_a)
        .def("getPrecursorErrorType", [](const OpenMS::XTandemInfile& self) { return self.getPrecursorErrorType(); })
        .def("setFragmentMassErrorUnit", [](OpenMS::XTandemInfile& self, OpenMS::XTandemInfile::ErrorUnit unit) { return self.setFragmentMassErrorUnit(unit); }, "unit"_a)
        .def("getFragmentMassErrorUnit", [](const OpenMS::XTandemInfile& self) { return self.getFragmentMassErrorUnit(); })
        .def("setPrecursorMassErrorUnit", [](OpenMS::XTandemInfile& self, OpenMS::XTandemInfile::ErrorUnit unit) { return self.setPrecursorMassErrorUnit(unit); }, "unit"_a)
        .def("getPrecursorMassErrorUnit", [](const OpenMS::XTandemInfile& self) { return self.getPrecursorMassErrorUnit(); })
        .def("setNumberOfThreads", [](OpenMS::XTandemInfile& self, unsigned int threads) { return self.setNumberOfThreads(threads); }, "threads"_a)
        .def("getNumberOfThreads", [](const OpenMS::XTandemInfile& self) { return self.getNumberOfThreads(); })
        .def("setModifications", [](OpenMS::XTandemInfile& self, const OpenMS::ModificationDefinitionsSet& mods) { return self.setModifications(mods); }, "mods"_a)
        .def("getModifications", [](const OpenMS::XTandemInfile& self) -> OpenMS::ModificationDefinitionsSet { return self.getModifications(); })
        .def("setOutputFilename", [](OpenMS::XTandemInfile& self, const std::string& output) { return self.setOutputFilename(output); }, "output"_a)
        .def("getOutputFilename", [](const OpenMS::XTandemInfile& self) { return self.getOutputFilename(); })
        .def("setInputFilename", [](OpenMS::XTandemInfile& self, const std::string& input_file) { return self.setInputFilename(input_file); }, "input_file"_a)
        .def("getInputFilename", [](const OpenMS::XTandemInfile& self) { return self.getInputFilename(); })
        .def("setTaxonomyFilename", [](OpenMS::XTandemInfile& self, const std::string& filename) { return self.setTaxonomyFilename(filename); }, "filename"_a)
        .def("getTaxonomyFilename", [](const OpenMS::XTandemInfile& self) { return self.getTaxonomyFilename(); })
        .def("setDefaultParametersFilename", [](OpenMS::XTandemInfile& self, const std::string& filename) { return self.setDefaultParametersFilename(filename); }, "filename"_a)
        .def("getDefaultParametersFilename", [](const OpenMS::XTandemInfile& self) { return self.getDefaultParametersFilename(); })
        .def("setTaxon", [](OpenMS::XTandemInfile& self, const std::string& taxon) { return self.setTaxon(taxon); }, "taxon"_a)
        .def("getTaxon", [](const OpenMS::XTandemInfile& self) { return self.getTaxon(); })
        .def("setMaxPrecursorCharge", [](OpenMS::XTandemInfile& self, int max_charge) { return self.setMaxPrecursorCharge(max_charge); }, "max_charge"_a)
        .def("getMaxPrecursorCharge", [](const OpenMS::XTandemInfile& self) { return self.getMaxPrecursorCharge(); })
        .def("setNumberOfMissedCleavages", [](OpenMS::XTandemInfile& self, unsigned int missed_cleavages) { return self.setNumberOfMissedCleavages(missed_cleavages); }, "missed_cleavages"_a)
        .def("getNumberOfMissedCleavages", [](const OpenMS::XTandemInfile& self) { return self.getNumberOfMissedCleavages(); })
        .def("setOutputResults", [](OpenMS::XTandemInfile& self, const std::string& result) { return self.setOutputResults(result); }, "result"_a)
        .def("getOutputResults", [](const OpenMS::XTandemInfile& self) { return self.getOutputResults(); })
        .def("setMaxValidEValue", [](OpenMS::XTandemInfile& self, double value) { return self.setMaxValidEValue(value); }, "value"_a)
        .def("getMaxValidEValue", [](const OpenMS::XTandemInfile& self) { return self.getMaxValidEValue(); })
        .def("setSemiCleavage", [](OpenMS::XTandemInfile& self, bool semi_cleavage) { return self.setSemiCleavage(semi_cleavage); }, "semi_cleavage"_a)
        .def("setAllowIsotopeError", [](OpenMS::XTandemInfile& self, bool allow_isotope_error) { return self.setAllowIsotopeError(allow_isotope_error); }, "allow_isotope_error"_a)
        .def("setCleavageSite", [](OpenMS::XTandemInfile& self, const std::string& cleavage_site) { return self.setCleavageSite(cleavage_site); }, "cleavage_site"_a)
        .def("getCleavageSite", [](const OpenMS::XTandemInfile& self) { return self.getCleavageSite(); })
        .def("write", [](OpenMS::XTandemInfile& self, const std::string& filename, bool ignore_member_parameters, bool force_default_mods) { return self.write(filename, ignore_member_parameters, force_default_mods); }, "filename"_a, "ignore_member_parameters"_a = false, "force_default_mods"_a = false)
        ;
    // ErrorUnit enum nested under XTandemInfile
    nb::enum_<OpenMS::XTandemInfile::ErrorUnit>(xtandeminfile_class, "ErrorUnit", nb::is_arithmetic())
        .value("DALTONS", OpenMS::XTandemInfile::ErrorUnit::DALTONS)
        .value("PPM", OpenMS::XTandemInfile::ErrorUnit::PPM)
        .export_values();
    // MassType enum nested under XTandemInfile
    nb::enum_<OpenMS::XTandemInfile::MassType>(xtandeminfile_class, "MassType", nb::is_arithmetic())
        .value("MONOISOTOPIC", OpenMS::XTandemInfile::MassType::MONOISOTOPIC)
        .value("AVERAGE", OpenMS::XTandemInfile::MassType::AVERAGE)
        .export_values();

    // -----------------------------------------------------------------------
    // XTandemXMLFile
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::XTandemXMLFile, OpenMS::Internal::XMLFile>(m, "XTandemXMLFile", "Used to load XTandemXML files")
        .def(nb::init<>())
        .def("load", [](OpenMS::XTandemXMLFile& self, const std::string& filename, OpenMS::ProteinIdentification& protein_identification, OpenMS::PeptideIdentificationList& id_data, OpenMS::ModificationDefinitionsSet& mod_def_set) { return self.load(filename, protein_identification, id_data, mod_def_set); }, "filename"_a, "protein_identification"_a, "id_data"_a, "mod_def_set"_a)
        ;


    // -----------------------------------------------------------------------
    // IsobaricChannelExtractor
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::IsobaricChannelExtractor, OpenMS::DefaultParamHandler>(m, "IsobaricChannelExtractor", "OpenMS class IsobaricChannelExtractor")
        // The quantitation method is stored by reference (IsobaricChannelExtractor.h:170), so the
        // new object has to keep it alive.
        .def(nb::init<const OpenMS::ItraqFourPlexQuantitationMethod*>(), "quant_method"_a, nb::keep_alive<1, 2>())
        .def(nb::init<const OpenMS::ItraqEightPlexQuantitationMethod*>(), "quant_method"_a, nb::keep_alive<1, 2>())
        .def(nb::init<const OpenMS::TMTSixPlexQuantitationMethod*>(), "quant_method"_a, nb::keep_alive<1, 2>())
        .def(nb::init<const OpenMS::TMTTenPlexQuantitationMethod*>(), "quant_method"_a, nb::keep_alive<1, 2>())
        .def("extractChannels", &OpenMS::IsobaricChannelExtractor::extractChannels, "ms_exp_data"_a, "consensus_map"_a, "Extract isobaric channels")
        ;

    // -----------------------------------------------------------------------
    // ChannelQC
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::ChannelQC>(m, "ChannelQC",
        "Reporter ion statistics of one isobaric channel")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::ChannelQC&>(), "Copy constructor")
        .def("__copy__", [](const OpenMS::ChannelQC& self) { return OpenMS::ChannelQC(self); })
        .def("__deepcopy__", [](const OpenMS::ChannelQC& self, nb::dict) { return OpenMS::ChannelQC(self); }, "memo"_a)
        .def_rw("mz_deltas", &OpenMS::ChannelQC::mz_deltas,
            "m/z deviation of the observed reporter ion from its theoretical m/z, per spectrum (NaN: none found)")
        .def_rw("signal_not_unique", &OpenMS::ChannelQC::signal_not_unique,
            "How often more than one peak was found within the search window of the reporter ion")
        ;

    // -----------------------------------------------------------------------
    // IsobaricSpectrumQuantifier
    // -----------------------------------------------------------------------
    auto isobaric_spectrum_quantifier_class = nb::class_<OpenMS::IsobaricSpectrumQuantifier, OpenMS::DefaultParamHandler>(m, "IsobaricSpectrumQuantifier",
        R"doc(
Quantifies single MS2 spectra of an isobaric labeling experiment.

For each MS2 spectrum, the reporter ion intensities are read from its MS3
spectrum (SPS-MS3) if the experiment has MS3 spectra, else from the MS2
spectrum itself. The precursor purity is computed, and the intensities are
corrected for isotope impurities (parameter ``isotope_correction``) by
non-negative least squares with the correction matrix of the quantitation
method. The results are per spectrum: no identifications and no
ConsensusMap are needed.
)doc");

    nb::enum_<OpenMS::IsobaricSpectrumQuantifier::Status>(isobaric_spectrum_quantifier_class, "Status", "What became of an MS2 spectrum")
        .value("QUANTIFIED", OpenMS::IsobaricSpectrumQuantifier::Status::QUANTIFIED, "The reporter intensities are set (all zero if no reporter ion was found)")
        .value("NOT_MS2", OpenMS::IsobaricSpectrumQuantifier::Status::NOT_MS2, "The index is not that of an MS2 spectrum of the experiment")
        .value("NO_MS3", OpenMS::IsobaricSpectrumQuantifier::Status::NO_MS3, "The experiment has MS3 spectra, but this MS2 spectrum has no MS3 product spectrum")
        .value("SCAN_WINDOW_INCOMPLETE", OpenMS::IsobaricSpectrumQuantifier::Status::SCAN_WINDOW_INCOMPLETE, "The scan window of the quantification spectrum does not reach all reporter ions")
        ;

    nb::class_<OpenMS::IsobaricSpectrumQuantifier::Result>(isobaric_spectrum_quantifier_class, "Result", "The quantification of one MS2 spectrum")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::IsobaricSpectrumQuantifier::Result&>(), "Copy constructor")
        .def("__copy__", [](const OpenMS::IsobaricSpectrumQuantifier::Result& self) { return OpenMS::IsobaricSpectrumQuantifier::Result(self); })
        .def("__deepcopy__", [](const OpenMS::IsobaricSpectrumQuantifier::Result& self, nb::dict) { return OpenMS::IsobaricSpectrumQuantifier::Result(self); }, "memo"_a)
        .def_rw("status", &OpenMS::IsobaricSpectrumQuantifier::Result::status, "What became of the spectrum")
        .def_rw("id_index", &OpenMS::IsobaricSpectrumQuantifier::Result::id_index, "The MS2 spectrum, as passed")
        .def_rw("quant_index", &OpenMS::IsobaricSpectrumQuantifier::Result::quant_index,
            "The spectrum the reporter ions were read from (the MS2 or its MS3 spectrum); -1: none")
        .def_rw("intensities", &OpenMS::IsobaricSpectrumQuantifier::Result::intensities,
            "Per channel, in the order of IsobaricQuantitationMethod.getChannelInformation(), isotope-corrected, channels below min_reporter_intensity zero; empty unless QUANTIFIED")
        .def_rw("uncorrected_intensities", &OpenMS::IsobaricSpectrumQuantifier::Result::uncorrected_intensities,
            "Per channel: the extracted reporter intensities, before isotope correction and min_reporter_intensity; empty unless QUANTIFIED")
        .def_rw("noise", &OpenMS::IsobaricSpectrumQuantifier::Result::noise,
            "Per channel: the noise amplitude N at the reporter m/z; empty if the spectrum has no S/N")
        .def_rw("baseline", &OpenMS::IsobaricSpectrumQuantifier::Result::baseline,
            "Per channel: the baseline B at the reporter m/z (NaN without baseline array); empty if the spectrum has no S/N")
        .def_rw("uncorrected_sn", &OpenMS::IsobaricSpectrumQuantifier::Result::uncorrected_sn,
            "Per channel: the signal-to-noise ratio of the uncorrected intensities; empty if the spectrum has no S/N")
        .def_rw("sn", &OpenMS::IsobaricSpectrumQuantifier::Result::sn,
            "Per channel: the signal-to-noise ratio, isotope-corrected like intensities (by its own NNLS: not proportional to them), zero for channels below min_reporter_intensity; empty if the spectrum has no S/N")
        .def_rw("quant_purity", &OpenMS::IsobaricSpectrumQuantifier::Result::quant_purity,
            "Precursor purity of the quantification spectrum; -1: unknown (e.g. no survey scan); 0: no precursor signal in the isolation window (only interference, or no signal at all)")
        .def_rw("id_purity", &OpenMS::IsobaricSpectrumQuantifier::Result::id_purity,
            "MS1 precursor purity of the MS2 spectrum; -1, 0: as for quant_purity (for SPS-MS3: only with calculate_id_purity)")
        ;

    nb::class_<OpenMS::IsobaricSpectrumQuantifier::Summary>(isobaric_spectrum_quantifier_class, "Summary", "Counts and reporter ion statistics of one or more calls of quantify()")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::IsobaricSpectrumQuantifier::Summary&>(), "Copy constructor")
        .def("__copy__", [](const OpenMS::IsobaricSpectrumQuantifier::Summary& self) { return OpenMS::IsobaricSpectrumQuantifier::Summary(self); })
        .def("__deepcopy__", [](const OpenMS::IsobaricSpectrumQuantifier::Summary& self, nb::dict) { return OpenMS::IsobaricSpectrumQuantifier::Summary(self); }, "memo"_a)
        .def_rw("has_ms3", &OpenMS::IsobaricSpectrumQuantifier::Summary::has_ms3, "Whether the (last) experiment has MS3 spectra")
        .def_rw("quantified", &OpenMS::IsobaricSpectrumQuantifier::Summary::quantified, "Spectra with status QUANTIFIED")
        .def_rw("not_ms2", &OpenMS::IsobaricSpectrumQuantifier::Summary::not_ms2, "Spectra with status NOT_MS2")
        .def_rw("no_ms3", &OpenMS::IsobaricSpectrumQuantifier::Summary::no_ms3, "Spectra with status NO_MS3")
        .def_rw("scan_window_incomplete", &OpenMS::IsobaricSpectrumQuantifier::Summary::scan_window_incomplete, "Spectra with status SCAN_WINDOW_INCOMPLETE")
        .def_rw("with_sn", &OpenMS::IsobaricSpectrumQuantifier::Summary::with_sn, "Spectra with status QUANTIFIED that have signal-to-noise ratios")
        .def_rw("sn_no_noise_data", &OpenMS::IsobaricSpectrumQuantifier::Summary::sn_no_noise_data, "Quantified spectra without S/N: no usable noise arrays")
        .def_rw("sn_outside_noise_grid", &OpenMS::IsobaricSpectrumQuantifier::Summary::sn_outside_noise_grid, "Quantified spectra without S/N: a reporter ion outside the m/z range of the sampled noise")
        .def_rw("sn_nonpositive_noise", &OpenMS::IsobaricSpectrumQuantifier::Summary::sn_nonpositive_noise, "Quantified spectra without S/N: a noise of zero (or less) at a reporter ion")
        .def_rw("sn_no_baseline", &OpenMS::IsobaricSpectrumQuantifier::Summary::sn_no_baseline, "Quantified spectra without S/N: no usable baseline array, with sn_subtract_baseline")
        .def_rw("channel_qc", &OpenMS::IsobaricSpectrumQuantifier::Summary::channel_qc,
            "Per channel: reporter ion statistics of the spectra passed (a copy: assign the whole list to change it)")
        ;

    isobaric_spectrum_quantifier_class
        // The quantitation method is stored by reference (IsobaricSpectrumQuantifier.h), so the
        // new object has to keep it alive. Copying is not exposed for the same reason as for
        // IsobaricQuantifier: a C++ copy would not carry the keep-alive edge along.
        .def(nb::init<const OpenMS::IsobaricQuantitationMethod&>(), "method"_a, nb::keep_alive<1, 2>(),
            "Constructor for the quantitation method; its correction matrix is read on the first quantify() call")
        .def("quantify", [](OpenMS::IsobaricSpectrumQuantifier& self, const OpenMS::MSExperiment& exp, const std::vector<OpenMS::Size>& ms2_indices, OpenMS::IsobaricSpectrumQuantifier::Summary* summary) {
                return self.quantify(exp, ms2_indices, summary);
            }, "exp"_a, "ms2_indices"_a, "summary"_a.none() = nb::none(),
            "Quantifies the MS2 spectra ms2_indices of exp; returns one Result per index, in the same order. If summary is given, the counts are added to it and its channel statistics replaced.")
        .def("quantifyPairs", [](OpenMS::IsobaricSpectrumQuantifier& self, const OpenMS::MSExperiment& exp, const std::vector<std::pair<OpenMS::Size, OpenMS::Size>>& spectrum_pairs, OpenMS::IsobaricSpectrumQuantifier::Summary* summary) {
                return self.quantifyPairs(exp, spectrum_pairs, summary);
            }, "exp"_a, "spectrum_pairs"_a, "summary"_a.none() = nb::none(),
            "Quantifies MS2 spectra of exp from the given quantification spectra: spectrum_pairs holds (MS2 index, quantification index) tuples, the quantification spectrum being the MS2 spectrum itself or one of its MS3 product spectra; returns one Result per pair, in the same order. Raises if a quantification spectrum is neither.")
        .def("quantifyAll", [](OpenMS::IsobaricSpectrumQuantifier& self, const OpenMS::MSExperiment& exp, OpenMS::IsobaricSpectrumQuantifier::Summary* summary) {
                return self.quantifyAll(exp, summary);
            }, "exp"_a, "summary"_a.none() = nb::none(),
            "Quantifies every MS2 spectrum of exp (see quantify())")
        // the copy methods inherited from DefaultParamHandler would return a plain DefaultParamHandler
        .def("__copy__", [](const OpenMS::IsobaricSpectrumQuantifier&) -> nb::object {
                throw nb::type_error("IsobaricSpectrumQuantifier cannot be copied: create a new one for the quantitation method");
            })
        .def("__deepcopy__", [](const OpenMS::IsobaricSpectrumQuantifier&, nb::dict) -> nb::object {
                throw nb::type_error("IsobaricSpectrumQuantifier cannot be copied: create a new one for the quantitation method");
            }, "memo"_a)
        .def("printStats", [](const OpenMS::IsobaricSpectrumQuantifier& self, const OpenMS::IsobaricSpectrumQuantifier::Summary& summary) { self.printStats(summary); }, "summary"_a,
            "Logs the reporter ion statistics of summary (median m/z deviation per channel and ambiguous reporter ions)")
        .def_static("hasMS3", &OpenMS::IsobaricSpectrumQuantifier::hasMS3, "exp"_a,
            "Whether exp has MS3 spectra (and is thus quantified from them)")
        .def_static("interpolateSampledNoise", [](const OpenMS::MSSpectrum& spec, const std::vector<double>& mzs) {
                std::vector<double> noise, baseline;
                const bool ok = OpenMS::IsobaricSpectrumQuantifier::interpolateSampledNoise(spec, mzs, noise, baseline);
                return nb::make_tuple(ok, noise, baseline);
            }, "spec"_a, "mzs"_a,
            "Interpolates the noise sampled by the instrument (the spectrum meta values 'sampled noise m/z array', "
            "'sampled noise intensity array' and 'sampled noise baseline array') at mzs. Returns (ok, noise, baseline): "
            "linearly interpolated, NaN outside the sampled grid and for a non-finite m/z (baseline also without baseline array); ok is False "
            "(and both lists empty) without usable noise arrays.")
        ;


    // -----------------------------------------------------------------------
    // DIAScoring
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::DIAScoring, OpenMS::DefaultParamHandler>(m, "DIAScoring", "OpenMS class DIAScoring")
        .def(nb::init<>())
        .def("score_with_isotopes", [](OpenMS::DIAScoring& self,
                std::vector<std::shared_ptr<OpenSwath::OSSpectrum>>& spectrum,
                std::vector<OpenSwath::LightTransition>& transitions,
                OpenMS::RangeMobility& im_range,
                double dotprod, double manhattan) {
            self.score_with_isotopes(spectrum, transitions, im_range, dotprod, manhattan);
            return nb::make_tuple(dotprod, manhattan);
        }, "spectrum"_a, "transitions"_a, "im_range"_a, "dotprod"_a, "manhattan"_a)
        .def("dia_by_ion_score", [](OpenMS::DIAScoring& self,
                std::vector<std::shared_ptr<OpenSwath::OSSpectrum>>& spectrum,
                OpenMS::AASequence& sequence,
                int charge,
                OpenMS::RangeMobility& im_range,
                double bseries_score, double yseries_score) {
            self.dia_by_ion_score(spectrum, sequence, charge, im_range, bseries_score, yseries_score);
            return nb::make_tuple(bseries_score, yseries_score);
        }, "spectrum"_a, "sequence"_a, "charge"_a, "im_range"_a, "bseries_score"_a, "yseries_score"_a,
        "Score the DIA window for b/y ion series")
        .def("dia_ms1_massdiff_score", [](const OpenMS::DIAScoring& self, double precursor_mz, const std::vector<OpenSwath::SpectrumPtr>& spectrum, const OpenMS::RangeMobility& im_range) { double ppm_score; bool result = self.dia_ms1_massdiff_score(precursor_mz, spectrum, im_range, ppm_score); return nb::make_tuple(result, ppm_score); }, "precursor_mz"_a, "spectrum"_a, "im_range"_a, "Score MS1 mass difference")
        .def("dia_ms1_isotope_scores_averagine", [](const OpenMS::DIAScoring& self,
                double precursor_mz,
                const std::vector<OpenSwath::SpectrumPtr>& spectrum,
                int charge_state,
                OpenMS::RangeMobility& im_range) {
            double isotope_corr = 0, isotope_overlap = 0;
            self.dia_ms1_isotope_scores_averagine(precursor_mz, spectrum, charge_state, im_range, isotope_corr, isotope_overlap);
            return nb::make_tuple(isotope_corr, isotope_overlap);
        }, "precursor_mz"_a, "spectrum"_a, "charge_state"_a, "im_range"_a,
        "Precursor isotope scores using averagine model. Returns (isotope_corr, isotope_overlap)")
        .def("dia_ms1_isotope_scores", [](const OpenMS::DIAScoring& self,
                double precursor_mz,
                const std::vector<OpenSwath::SpectrumPtr>& spectrum,
                OpenMS::RangeMobility& im_range,
                const OpenMS::EmpiricalFormula& sum_formula) {
            double isotope_corr = 0, isotope_overlap = 0;
            self.dia_ms1_isotope_scores(precursor_mz, spectrum, im_range, isotope_corr, isotope_overlap, sum_formula);
            return nb::make_tuple(isotope_corr, isotope_overlap);
        }, "precursor_mz"_a, "spectrum"_a, "im_range"_a, "sum_formula"_a,
        "Precursor isotope scores using empirical formula. Returns (isotope_corr, isotope_overlap)")
        ;


    // -----------------------------------------------------------------------
    // MRMFeatureFinderScoring
    // -----------------------------------------------------------------------
    auto mrmfeaturefinderscoring_class = nb::class_<OpenMS::MRMFeatureFinderScoring, OpenMS::DefaultParamHandler>(m, "MRMFeatureFinderScoring", "OpenMS class MRMFeatureFinderScoring")
        .def(nb::init<>())
        .def("pickExperiment", [](OpenMS::MRMFeatureFinderScoring& self,
                OpenMS::MSExperiment& chromatograms,
                OpenMS::FeatureMap& output,
                OpenMS::TargetedExperiment& transition_exp,
                OpenMS::TransformationDescription& trafo,
                OpenMS::MSExperiment& swath_map) {
            self.pickExperiment(chromatograms, output, transition_exp, trafo, swath_map);
        }, "chromatograms"_a, "output"_a, "transition_exp"_a, "trafo"_a, "swath_map"_a, 
            R"doc(
Pick features in one experiment containing chromatogram

Function for for wrapping in Python, only uses OpenMS datastructures and does not return the map

:param chromatograms: The input chromatograms
:param output: The output features with corresponding scores
:param transition_exp: The transition list describing the experiment
:param trafo: Optional transformation of the experimental retention time to the normalized retention time space used in the transition list
:param swath_map: Optional SWATH-MS (DIA) map corresponding from which the chromatograms were extracted
)doc")
        .def("setStrictFlag", &OpenMS::MRMFeatureFinderScoring::setStrictFlag, "flag"_a)
        .def("setMS1Map", [](OpenMS::MRMFeatureFinderScoring& self, std::shared_ptr<OpenMS::SpectrumAccessOpenMS> ms1_map) {
            self.setMS1Map(ms1_map);
        }, "ms1_map"_a)
        .def("prepareProteinPeptideMaps_", [](OpenMS::MRMFeatureFinderScoring& self, const OpenSwath::LightTargetedExperiment& transition_exp) { self.prepareProteinPeptideMaps_(transition_exp); }, "transition_exp"_a, "Prepares the internal mappings of peptides and proteins")
        .def("scorePeakgroups", [](const OpenMS::MRMFeatureFinderScoring& self,
                OpenMS::MRMTransitionGroup<OpenMS::MSChromatogram, OpenSwath::LightTransition>& transition_group,
                const OpenMS::TransformationDescription& trafo,
                const std::vector<OpenSwath::SwathMap>& swath_maps,
                OpenMS::FeatureMap& output,
                bool ms1only) {
            self.scorePeakgroups(transition_group, trafo, swath_maps, output, ms1only);
        }, "transition_group"_a, "trafo"_a, "swath_maps"_a, "output"_a, "ms1only"_a = false,
           "Score peak groups in a transition group")
        .def_static("addProteinIdentificationRun", [](const OpenSwath::LightTargetedExperiment& transition_exp, OpenMS::FeatureMap& output) {
            OpenMS::MRMFeatureFinderScoring::addProteinIdentificationRun(transition_exp, output);
        }, "transition_exp"_a, "output"_a,
           "Adds the identification run of the transition list (whose identifications the scored features link) to the identification data of the output, with the proteins of the transition list; merges them into the run if the output already has it (pickExperiment() adds it)")
        ;
    def_ProgressLogger<OpenMS::MRMFeatureFinderScoring>(mrmfeaturefinderscoring_class);



    // -----------------------------------------------------------------------
    // IDFreeMassErrorEstimator
    // -----------------------------------------------------------------------
    auto idfree_mass_error = nb::class_<OpenMS::IDFreeMassErrorEstimator>(
        m, "IDFreeMassErrorEstimator",
        "Identification-free precursor and fragment mass-precision estimator");

    nb::class_<OpenMS::IDFreeMassErrorEstimator::Parameters>(idfree_mass_error, "Parameters")
        .def(nb::init<>())
        .def_rw("rt_window_seconds", &OpenMS::IDFreeMassErrorEstimator::Parameters::rt_window_seconds)
        .def_rw("precursor_candidate_ppm", &OpenMS::IDFreeMassErrorEstimator::Parameters::precursor_candidate_ppm)
        .def_rw("fragment_match_da", &OpenMS::IDFreeMassErrorEstimator::Parameters::fragment_match_da)
        .def_rw("fragment_low_res_match_da", &OpenMS::IDFreeMassErrorEstimator::Parameters::fragment_low_res_match_da)
        .def_rw("fragment_very_low_res_match_da", &OpenMS::IDFreeMassErrorEstimator::Parameters::fragment_very_low_res_match_da)
        .def_rw("top_peaks", &OpenMS::IDFreeMassErrorEstimator::Parameters::top_peaks)
        .def_rw("min_matched_peaks", &OpenMS::IDFreeMassErrorEstimator::Parameters::min_matched_peaks)
        .def_rw("min_overlap_fraction", &OpenMS::IDFreeMassErrorEstimator::Parameters::min_overlap_fraction)
        .def_rw("max_candidates_per_bin", &OpenMS::IDFreeMassErrorEstimator::Parameters::max_candidates_per_bin)
        .def_rw("min_spectrum_pairs", &OpenMS::IDFreeMassErrorEstimator::Parameters::min_spectrum_pairs)
        .def_rw("min_precursor_clusters", &OpenMS::IDFreeMassErrorEstimator::Parameters::min_precursor_clusters)
        .def_rw("min_precursor_cluster_size", &OpenMS::IDFreeMassErrorEstimator::Parameters::min_precursor_cluster_size)
        .def_rw("min_fragment_pairs", &OpenMS::IDFreeMassErrorEstimator::Parameters::min_fragment_pairs)
        .def_rw("min_tolerance_pairs", &OpenMS::IDFreeMassErrorEstimator::Parameters::min_tolerance_pairs)
        .def_rw("min_tolerance_clusters", &OpenMS::IDFreeMassErrorEstimator::Parameters::min_tolerance_clusters)
        .def_rw("tolerance_sigma_multiplier", &OpenMS::IDFreeMassErrorEstimator::Parameters::tolerance_sigma_multiplier)
        .def_rw("min_fragment_tolerance_pairs", &OpenMS::IDFreeMassErrorEstimator::Parameters::min_fragment_tolerance_pairs)
        .def_rw("min_fragment_tolerance_spectra", &OpenMS::IDFreeMassErrorEstimator::Parameters::min_fragment_tolerance_spectra)
        .def_rw("fragment_tolerance_sigma_multiplier", &OpenMS::IDFreeMassErrorEstimator::Parameters::fragment_tolerance_sigma_multiplier)
        .def_rw("fragment_high_res_max_sigma_da", &OpenMS::IDFreeMassErrorEstimator::Parameters::fragment_high_res_max_sigma_da)
        .def_rw("fragment_high_res_max_sigma_ppm", &OpenMS::IDFreeMassErrorEstimator::Parameters::fragment_high_res_max_sigma_ppm)
        .def_rw("fragment_high_intensity_quantile", &OpenMS::IDFreeMassErrorEstimator::Parameters::fragment_high_intensity_quantile)
        .def_rw("fragment_low_res_min_sigma_da", &OpenMS::IDFreeMassErrorEstimator::Parameters::fragment_low_res_min_sigma_da)
        .def_rw("fragment_low_res_min_sigma_ppm", &OpenMS::IDFreeMassErrorEstimator::Parameters::fragment_low_res_min_sigma_ppm)
        ;

    nb::class_<OpenMS::IDFreeMassErrorEstimator::RobustError>(idfree_mass_error, "RobustError")
        .def_ro("pairwise_median", &OpenMS::IDFreeMassErrorEstimator::RobustError::pairwise_median)
        .def_ro("pairwise_sigma", &OpenMS::IDFreeMassErrorEstimator::RobustError::pairwise_sigma)
        .def_ro("single_measurement_sigma", &OpenMS::IDFreeMassErrorEstimator::RobustError::single_measurement_sigma)
        .def_ro("pairwise_p95_abs", &OpenMS::IDFreeMassErrorEstimator::RobustError::pairwise_p95_abs)
        .def_ro("robust_inlier_threshold_3sigma", &OpenMS::IDFreeMassErrorEstimator::RobustError::robust_inlier_threshold_3sigma)
        .def_ro("robust_inlier_count", &OpenMS::IDFreeMassErrorEstimator::RobustError::robust_inlier_count)
        .def_ro("robust_outlier_count", &OpenMS::IDFreeMassErrorEstimator::RobustError::robust_outlier_count)
        .def_ro("robust_inlier_fraction", &OpenMS::IDFreeMassErrorEstimator::RobustError::robust_inlier_fraction)
        .def_ro("robust_inlier_p95_abs_centered", &OpenMS::IDFreeMassErrorEstimator::RobustError::robust_inlier_p95_abs_centered)
        ;

    nb::enum_<OpenMS::IDFreeMassErrorEstimator::FragmentResolutionRegime>(idfree_mass_error, "FragmentResolutionRegime")
        .value("UNAVAILABLE", OpenMS::IDFreeMassErrorEstimator::FragmentResolutionRegime::UNAVAILABLE)
        .value("HIGH_RESOLUTION", OpenMS::IDFreeMassErrorEstimator::FragmentResolutionRegime::HIGH_RESOLUTION)
        .value("LOW_RESOLUTION", OpenMS::IDFreeMassErrorEstimator::FragmentResolutionRegime::LOW_RESOLUTION)
        ;

    nb::class_<OpenMS::IDFreeMassErrorEstimator::ToleranceSuggestion>(idfree_mass_error, "ToleranceSuggestion")
        .def_ro("tolerance", &OpenMS::IDFreeMassErrorEstimator::ToleranceSuggestion::tolerance)
        .def_ro("single_measurement_sigma", &OpenMS::IDFreeMassErrorEstimator::ToleranceSuggestion::single_measurement_sigma)
        .def_ro("sigma_multiplier", &OpenMS::IDFreeMassErrorEstimator::ToleranceSuggestion::sigma_multiplier)
        .def_ro("unit", &OpenMS::IDFreeMassErrorEstimator::ToleranceSuggestion::unit)
        .def_ro("confidence", &OpenMS::IDFreeMassErrorEstimator::ToleranceSuggestion::confidence)
        .def_ro("support", &OpenMS::IDFreeMassErrorEstimator::ToleranceSuggestion::support)
        ;

    nb::class_<OpenMS::IDFreeMassErrorEstimator::Diagnostics>(idfree_mass_error, "Diagnostics")
        .def_ro("precursor_eligible_ms2", &OpenMS::IDFreeMassErrorEstimator::Diagnostics::precursor_eligible_ms2)
        .def_ro("precursor_paired_spectra", &OpenMS::IDFreeMassErrorEstimator::Diagnostics::precursor_paired_spectra)
        .def_ro("precursor_clusters_used", &OpenMS::IDFreeMassErrorEstimator::Diagnostics::precursor_clusters_used)
        .def_ro("fragment_eligible_ms2", &OpenMS::IDFreeMassErrorEstimator::Diagnostics::fragment_eligible_ms2)
        .def_ro("fragment_paired_spectra", &OpenMS::IDFreeMassErrorEstimator::Diagnostics::fragment_paired_spectra)
        .def_ro("fragment_pairs", &OpenMS::IDFreeMassErrorEstimator::Diagnostics::fragment_pairs)
        .def_ro("fragment_mixture_pairs", &OpenMS::IDFreeMassErrorEstimator::Diagnostics::fragment_mixture_pairs)
        .def_ro("fragment_low_res_pairs", &OpenMS::IDFreeMassErrorEstimator::Diagnostics::fragment_low_res_pairs)
        .def_ro("fragment_very_low_res_pairs", &OpenMS::IDFreeMassErrorEstimator::Diagnostics::fragment_very_low_res_pairs)
        .def_ro("fragment_centroid_spectra", &OpenMS::IDFreeMassErrorEstimator::Diagnostics::fragment_centroid_spectra)
        .def_ro("fragment_profile_spectra", &OpenMS::IDFreeMassErrorEstimator::Diagnostics::fragment_profile_spectra)
        .def_ro("fragment_profile_centroids", &OpenMS::IDFreeMassErrorEstimator::Diagnostics::fragment_profile_centroids)
        .def_ro("fragment_zero_delta_pairs", &OpenMS::IDFreeMassErrorEstimator::Diagnostics::fragment_zero_delta_pairs)
        .def_ro("fragment_mixture_signal_pairs", &OpenMS::IDFreeMassErrorEstimator::Diagnostics::fragment_mixture_signal_pairs)
        .def_ro("fragment_zero_delta_fraction", &OpenMS::IDFreeMassErrorEstimator::Diagnostics::fragment_zero_delta_fraction)
        .def_ro("fragment_mixture_mean_ppm", &OpenMS::IDFreeMassErrorEstimator::Diagnostics::fragment_mixture_mean_ppm)
        .def_ro("fragment_mixture_reference_mz", &OpenMS::IDFreeMassErrorEstimator::Diagnostics::fragment_mixture_reference_mz)
        .def_ro("fragment_mixture_signal_fraction", &OpenMS::IDFreeMassErrorEstimator::Diagnostics::fragment_mixture_signal_fraction)
        .def_ro("fragment_mixture_iterations", &OpenMS::IDFreeMassErrorEstimator::Diagnostics::fragment_mixture_iterations)
        .def_ro("fragment_mixture_converged", &OpenMS::IDFreeMassErrorEstimator::Diagnostics::fragment_mixture_converged)
        .def_ro("fragment_mixture_rejected_zero_quantization", &OpenMS::IDFreeMassErrorEstimator::Diagnostics::fragment_mixture_rejected_zero_quantization)
        .def_ro("fragment_high_intensity_pairs", &OpenMS::IDFreeMassErrorEstimator::Diagnostics::fragment_high_intensity_pairs)
        .def_ro("fragment_high_intensity_signal_pairs", &OpenMS::IDFreeMassErrorEstimator::Diagnostics::fragment_high_intensity_signal_pairs)
        .def_ro("fragment_high_intensity_threshold", &OpenMS::IDFreeMassErrorEstimator::Diagnostics::fragment_high_intensity_threshold)
        .def_ro("fragment_high_intensity_signal_fraction", &OpenMS::IDFreeMassErrorEstimator::Diagnostics::fragment_high_intensity_signal_fraction)
        .def_ro("fragment_high_intensity_mixture_converged", &OpenMS::IDFreeMassErrorEstimator::Diagnostics::fragment_high_intensity_mixture_converged)
        .def_ro("fragment_high_intensity_fallback_used", &OpenMS::IDFreeMassErrorEstimator::Diagnostics::fragment_high_intensity_fallback_used)
        .def_ro("excluded_fragment_profile_or_unknown", &OpenMS::IDFreeMassErrorEstimator::Diagnostics::excluded_fragment_profile_or_unknown)
        .def_ro("excluded_fragment_unknown", &OpenMS::IDFreeMassErrorEstimator::Diagnostics::excluded_fragment_unknown)
        .def_ro("excluded_profile_peak_pick_failure", &OpenMS::IDFreeMassErrorEstimator::Diagnostics::excluded_profile_peak_pick_failure)
        .def_ro("excluded_low_fragment_peaks", &OpenMS::IDFreeMassErrorEstimator::Diagnostics::excluded_low_fragment_peaks)
        .def_ro("excluded_missing_precursor", &OpenMS::IDFreeMassErrorEstimator::Diagnostics::excluded_missing_precursor)
        ;

    nb::class_<OpenMS::IDFreeMassErrorEstimator::Result>(idfree_mass_error, "Result")
        .def_ro("precursor_ppm", &OpenMS::IDFreeMassErrorEstimator::Result::precursor_ppm)
        .def_ro("precursor_da", &OpenMS::IDFreeMassErrorEstimator::Result::precursor_da)
        .def_ro("fragment_ppm", &OpenMS::IDFreeMassErrorEstimator::Result::fragment_ppm)
        .def_ro("fragment_da", &OpenMS::IDFreeMassErrorEstimator::Result::fragment_da)
        .def_ro("precursor_tolerance_ppm", &OpenMS::IDFreeMassErrorEstimator::Result::precursor_tolerance_ppm)
        .def_ro("fragment_tolerance_ppm", &OpenMS::IDFreeMassErrorEstimator::Result::fragment_tolerance_ppm)
        .def_ro("fragment_tolerance_da", &OpenMS::IDFreeMassErrorEstimator::Result::fragment_tolerance_da)
        .def_ro("fragment_resolution_regime", &OpenMS::IDFreeMassErrorEstimator::Result::fragment_resolution_regime)
        .def_ro("fragment_match_window_da", &OpenMS::IDFreeMassErrorEstimator::Result::fragment_match_window_da)
        .def_ro("fragment_window_censored", &OpenMS::IDFreeMassErrorEstimator::Result::fragment_window_censored)
        .def_ro("diagnostics", &OpenMS::IDFreeMassErrorEstimator::Result::diagnostics)
        ;

    idfree_mass_error
        .def(nb::init<>())
        .def(nb::init<const OpenMS::IDFreeMassErrorEstimator::Parameters&>(), "parameters"_a)
        .def("setParameters", &OpenMS::IDFreeMassErrorEstimator::setParameters, "parameters"_a)
        .def("getParameters", [](const OpenMS::IDFreeMassErrorEstimator& self) {
            return self.getParameters();
        })
        .def("reset", &OpenMS::IDFreeMassErrorEstimator::reset)
        .def("consumeSpectrum", &OpenMS::IDFreeMassErrorEstimator::consumeSpectrum, "spectrum"_a)
        .def("compute", &OpenMS::IDFreeMassErrorEstimator::compute, "experiment"_a)
        .def("getResult", &OpenMS::IDFreeMassErrorEstimator::getResult)
        .def("getPrecursorPrecisionPPM", &OpenMS::IDFreeMassErrorEstimator::getPrecursorPrecisionPPM)
        ;

    // Free function aliases for backward compatibility
    m.def("isPEFFFile", [](const std::string& filename) {
        return OpenMS::PEFFFile::isPEFFFile(filename);
    }, "filename"_a, "Check if a file is in PEFF format");
    m.def("toProForma", [](const OpenMS::PEFFEntry& entry) {
        return OpenMS::PEFFFile::toProForma(entry);
    }, "entry"_a, "Convert a PEFFEntry to ProForma notation");

    // -----------------------------------------------------------------------
    // __static_* module-level wrappers for IMTypes
    // -----------------------------------------------------------------------
    m.def("__static_IMTypes_determineIMFormat", [](const OpenMS::MSExperiment& exp, int ms_level) -> OpenMS::IMFormat { return OpenMS::IMTypes::determineIMFormat(exp, ms_level); }, "exp"_a, "ms_level"_a);
    m.def("__static_IMTypes_toDriftTimeUnit", [](const std::string& dtu_string) -> OpenMS::DriftTimeUnit { return OpenMS::toDriftTimeUnit(dtu_string); }, "dtu_string"_a);
    m.def("__static_IMTypes_driftTimeUnitToString", [](OpenMS::DriftTimeUnit value) -> std::string { return OpenMS::driftTimeUnitToString(value); }, "value"_a);
    m.def("__static_IMTypes_toIMFormat", [](const std::string& im_format) -> OpenMS::IMFormat { return OpenMS::toIMFormat(im_format); }, "im_format"_a);
    m.def("__static_IMTypes_toIMPeakType", [](const std::string& im_peak_type) -> OpenMS::IMPeakType { return OpenMS::toIMPeakType(im_peak_type); }, "im_peak_type"_a);
    m.def("__static_IMTypes_imPeakTypeToString", [](OpenMS::IMPeakType value) -> std::string { return OpenMS::imPeakTypeToString(value); }, "value"_a);

}
