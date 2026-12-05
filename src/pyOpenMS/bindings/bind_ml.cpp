// pyOpenMS nanobind bindings
// Domain: ml

#include "all_casters.h"
#include <OpenMS/ML/CLUSTERING/ClusteringGrid.h>
#include <OpenMS/ML/CLUSTERING/GridBasedCluster.h>
#include <OpenMS/ML/INTERPOLATION/BilinearInterpolation.h>
#include <OpenMS/ML/INTERPOLATION/LinearInterpolation.h>
#include <OpenMS/ML/NNLS/NonNegativeLeastSquaresSolver.h>
#include <OpenMS/ML/RANSAC/RANSAC.h>
#include <OpenMS/ML/RANSAC/RANSACModelLinear.h>
#include <OpenMS/ML/RANSAC/RANSACModelQuadratic.h>
#include <OpenMS/ML/PEPTDEEP/PeptDeepUtils.h>
#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/config.h>
#ifdef WITH_ONNX
#include <OpenMS/ML/PEPTDEEP/PeptDeepCCSInference.h>
#include <OpenMS/ML/PEPTDEEP/PeptDeepMS2Inference.h>
#include <OpenMS/ML/PEPTDEEP/PeptDeepRTInference.h>
#include <OpenMS/KERNEL/MSSpectrum.h>
#endif
#include <cmath>
#include <iomanip>
#include <limits>
#include <optional>
#include <string>
#include <vector>
#include <nanobind/make_iterator.h>
#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/operators.h>
#include <nanobind/stl/map.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/set.h>
#include <nanobind/stl/shared_ptr.h>
#include <nanobind/stl/vector.h>
#include <sstream>

namespace nb = nanobind;
using namespace nb::literals;

// ===========================================================================
// PeptDeep (ONNX) predictors
// ===========================================================================
// PeptDeepInstrument is header-only and bound in every build; the predictors exist only in builds
// WITH_ONNX (HAS_ONNX tells which; pyopenms/__init__.py puts placeholders that explain the missing
// support in their place otherwise). The Python layer is deliberately thin on top of the C++ API:
// instrument names instead of indices, one value for all peptides or one each, numpy arrays instead
// of flat vectors, models found (and downloaded on first use) by pyopenms/_peptdeep_models.py.
namespace
{
    struct PeptDeepInstrumentNamespace {};

    std::string peptdeepDefaultModel(const char* which)
    {
        nb::object locate = nb::module_::import_("pyopenms._peptdeep_models").attr("peptdeep_model_path");
        return nb::cast<std::string>(locate(which));
    }

    bool isPeptide(nb::handle p)
    {
        return nb::isinstance<nb::str>(p) || nb::isinstance<OpenMS::AASequence>(p);
    }

    /// One peptide (str or AASequence) or an iterable of them, as the strings the C++ predictors parse
    std::vector<std::string> peptdeepPeptides(nb::handle peptides)
    {
        std::vector<std::string> out;
        auto add = [&out](nb::handle p) {
            if (nb::isinstance<nb::str>(p)) { out.push_back(nb::cast<std::string>(p)); }
            else if (nb::isinstance<OpenMS::AASequence>(p)) { out.push_back(nb::cast<const OpenMS::AASequence&>(p).toString()); }
            else { throw nb::type_error("peptides must be str or AASequence (e.g. 'PEPTM(Oxidation)IDEK'), or a list of them"); }
        };
        if (isPeptide(peptides)) { add(peptides); }
        else { for (nb::handle p : nb::iter(peptides)) { add(p); } }
        if (out.empty()) { throw nb::value_error("no peptides given"); }
        return out;
    }

    /// One value rather than one per peptide: a str, a number, or a 0-d numpy array (which has __iter__ but cannot be iterated)
    bool isScalar(nb::handle v)
    {
        if (nb::isinstance<nb::str>(v) || !nb::hasattr(v, "__iter__")) { return true; }
        return nb::hasattr(v, "ndim") && nb::cast<int>(v.attr("ndim")) == 0;
    }

    /// One value for all @p n peptides, or one each
    template <typename T>
    std::vector<T> perPeptide(nb::handle values, size_t n, const char* what)
    {
        if (isScalar(values)) { return std::vector<T>(n, nb::cast<T>(values)); }
        std::vector<T> out;
        for (nb::handle v : nb::iter(values)) { out.push_back(nb::cast<T>(v)); }
        if (out.size() != n)
        {
            throw nb::value_error((std::string(what) + ": " + std::to_string(out.size()) + " values for " + std::to_string(n) +
                                   " peptides; give one value for all peptides or one per peptide").c_str());
        }
        return out;
    }

    /// Precursor charges, one for all @p n peptides or one each, as integers: whole numbers given as floats are accepted
    std::vector<int> perPeptideCharge(nb::handle charges, size_t n)
    {
        std::vector<int> out;
        for (const double charge : perPeptide<double>(charges, n, "charges"))
        {
            // a cast of a non-finite or out-of-range double to int would be undefined: check before it
            if (!std::isfinite(charge) || charge != std::floor(charge) || charge < 1.0 ||
                charge > static_cast<double>(std::numeric_limits<int>::max()))
            {
                throw nb::value_error(("charges: " + std::to_string(charge) + " is not a positive whole number").c_str());
            }
            out.push_back(static_cast<int>(charge));
        }
        return out;
    }

    /// An instrument name (resolved through peptdeep's aliases) or an index, as the model's index
    int64_t peptdeepInstrumentIndex(nb::handle instrument)
    {
        if (nb::isinstance<nb::str>(instrument))
        {
            try { return OpenMS::ML::instrumentIndex(nb::cast<std::string>(instrument)); }
            catch (const OpenMS::Exception::BaseException& e) { throw nb::value_error(e.getMessage()); }
        }
        const int64_t index = nb::cast<int64_t>(instrument);
        if (index < 0 || index >= OpenMS::ML::PEPTDEEP_MAX_INSTRUMENT_NUM)
        {
            throw nb::value_error(("instrument index " + std::to_string(index) + " is outside [0, " +
                                   std::to_string(OpenMS::ML::PEPTDEEP_MAX_INSTRUMENT_NUM) + "); prefer instrument names").c_str());
        }
        return index;
    }

    std::vector<int64_t> peptdeepInstrumentIndices(nb::handle instruments, size_t n)
    {
        if (isScalar(instruments)) { return std::vector<int64_t>(n, peptdeepInstrumentIndex(instruments)); }
        std::vector<int64_t> out;
        for (nb::handle v : nb::iter(instruments)) { out.push_back(peptdeepInstrumentIndex(v)); }
        if (out.size() != n)
        {
            throw nb::value_error(("instrument: " + std::to_string(out.size()) + " values for " + std::to_string(n) +
                                   " peptides; give one instrument for all peptides or one per peptide").c_str());
        }
        return out;
    }

#ifdef WITH_ONNX
    nb::ndarray<nb::numpy, float, nb::ndim<1>> floatArray(std::vector<float>&& values)
    {
        auto* data = new std::vector<float>(std::move(values));
        nb::capsule owner(data, [](void* p) noexcept { delete static_cast<std::vector<float>*>(p); });
        return nb::ndarray<nb::numpy, float, nb::ndim<1>>(data->data(), {data->size()}, owner);
    }

    nb::ndarray<nb::numpy, float, nb::ndim<2>> floatMatrix(std::vector<float>&& values, size_t columns)
    {
        auto* data = new std::vector<float>(std::move(values));
        nb::capsule owner(data, [](void* p) noexcept { delete static_cast<std::vector<float>*>(p); });
        return nb::ndarray<nb::numpy, float, nb::ndim<2>>(data->data(), {data->size() / columns, columns}, owner);
    }

    const char* const PEPTDEEP_INIT_DOC =
        "model_path: the ONNX model; None (default) uses the PeptDeep model that comes with OpenMS, downloaded on "
        "first use into a per-user cache and checked against its SHA256 (see pyopenms.peptdeep_model_path()).\n"
        "threads: model runs (batches of peptides of one length) that run at once, one thread each.\n"
        "batch_size: peptides per model run at most.";
#endif

    void bindPeptDeep(nb::module_& m)
    {
        using namespace OpenMS;

        // -----------------------------------------------------------------------
        // PeptDeepInstrument
        // -----------------------------------------------------------------------
        nb::class_<PeptDeepInstrumentNamespace>(m, "PeptDeepInstrument",
            "The instrument classes the PeptDeep MS2 model was trained on, and the names that select them.\n\n"
            "PeptDeep predicts fragment intensities per instrument class: 'QE', 'Lumos', 'timsTOF', 'SciexTOF' and "
            "'ThermoTOF'. Other instruments are predicted as the class peptdeep groups them with (e.g. an Orbitrap "
            "Astral or Eclipse as 'Lumos', an Exploris or Q Exactive HF as 'QE'); see aliases(). Names are compared "
            "ignoring case, spaces, '-', '_' and a leading 'Orbitrap'. Unknown names are an error rather than a guess.")
            .def_static("names", []() {
                std::vector<std::string> names(ML::ALPHAPEPTDEEP_INSTRUMENTS.begin(), ML::ALPHAPEPTDEEP_INSTRUMENTS.end());
                return names;
            }, "The instrument classes, in the order of their index in the model")
            .def_static("aliases", []() {
                nb::dict aliases;
                for (const auto& alias : ML::ALPHAPEPTDEEP_INSTRUMENT_ALIASES)
                {
                    aliases[nb::str(alias.alias.data(), alias.alias.size())] = nb::str(alias.instrument.data(), alias.instrument.size());
                }
                return aliases;
            }, "Other instrument names that are accepted, and the class each one is predicted as")
            .def_static("resolve", [](const std::string& name) {
                try { return std::string(ML::resolveInstrument(name)); }
                catch (const Exception::BaseException& e) { throw nb::value_error(e.getMessage()); }
            }, "name"_a, "The instrument class an instrument name is predicted as (e.g. 'Orbitrap Astral' -> 'Lumos'); "
                         "raises ValueError for an unknown name")
            .def_static("index", [](nb::handle instrument) { return peptdeepInstrumentIndex(instrument); }, "instrument"_a,
                "The model's index of an instrument name (or a checked index)")
            ;

#ifdef WITH_ONNX
        m.attr("HAS_ONNX") = true;

        // -----------------------------------------------------------------------
        // PeptDeepMS2Inference
        // -----------------------------------------------------------------------
        auto ms2 = nb::class_<PeptDeepMS2Inference>(m, "PeptDeepMS2Inference",
            "Predicts MS2 fragment intensities with the PeptDeep (AlphaPeptDeep) MS2 model.\n\n"
            "    ms2 = PeptDeepMS2Inference()\n"
            "    spectra = ms2.predictSpectra(['PEPTIDEK', 'PEPTM(Oxidation)IDEK'], charges=2, nce=30, instrument='Exploris')\n\n"
            "predictSpectra() returns annotated MSSpectrum objects (b/y ions of charge 1 and 2, base peak 1.0), "
            "predictMS2() the raw predictions. charges, nce and instrument take one value for all peptides or one "
            "per peptide; instrument is a name (see PeptDeepInstrument).")
            .def("__init__", [](PeptDeepMS2Inference* self, std::optional<std::string> model_path, int threads, size_t batch_size) {
                const std::string path = model_path ? *model_path : peptdeepDefaultModel("ms2");
                new (self) PeptDeepMS2Inference(path, threads, batch_size);
            }, "model_path"_a = nb::none(), "threads"_a = 4, "batch_size"_a = 500, PEPTDEEP_INIT_DOC)
            .def("predictSpectra", [](PeptDeepMS2Inference& self, nb::handle peptides, nb::handle charges, nb::handle nce,
                                      nb::handle instrument, double min_intensity, bool modloss) {
                const std::vector<std::string> seqs = peptdeepPeptides(peptides);
                const std::vector<int> z = perPeptideCharge(charges, seqs.size());
                const std::vector<float> nces = perPeptide<float>(nce, seqs.size(), "nce");
                const std::vector<int64_t> instruments = peptdeepInstrumentIndices(instrument, seqs.size());
                nb::gil_scoped_release release;
                return self.predictSpectra(seqs, z, nces, instruments, min_intensity, modloss);
            }, "peptides"_a, "charges"_a, "nce"_a = 30.0, "instrument"_a = "QE", "min_intensity"_a = 0.01, "modloss"_a = false,
            "Predicted MS2 spectra, one per peptide: the b and y ions (charge 1 and 2, at most the precursor charge) "
            "and, with modloss=True, their modification neutral losses (H3PO4 from phosphorylated S/T, e.g. "
            "'y7-H3O4P1+'), with predicted intensity relative to the base peak (1.0), sorted by m/z and annotated like "
            "TheoreticalSpectrumGenerator's (string data array 'IonNames', e.g. 'y6++', integer data array 'Charges', "
            "precursor m/z and charge). With the defaults these are the predicted ions ProSE exports. "
            "predictMS2() followed by toSpectrum().\n\n"
            "peptides: a str or AASequence, or a list of them (OpenMS notation, e.g. 'PEPTM(Oxidation)IDEK').\n"
            "charges: precursor charge(s), whole numbers. nce: normalised collision energy(ies) (default 30).\n"
            "instrument: instrument name(s), e.g. 'QE' (default), 'Lumos', 'timsTOF', 'Orbitrap Astral'; see PeptDeepInstrument.\n"
            "min_intensity: leave out fragments at or below this relative intensity (0 keeps every predicted fragment).\n"
            "modloss: add the neutral-loss fragments (default False: peptdeep masks them by default, as do ProSE and its "
            "rescoring).")
            .def("predictMS2", [](PeptDeepMS2Inference& self, nb::handle peptides, nb::handle charges, nb::handle nce,
                                  nb::handle instrument) {
                const std::vector<std::string> seqs = peptdeepPeptides(peptides);
                const std::vector<int> whole = perPeptideCharge(charges, seqs.size()); // as predictSpectra()
                const std::vector<float> z(whole.begin(), whole.end());
                const std::vector<float> nces = perPeptide<float>(nce, seqs.size(), "nce");
                const std::vector<int64_t> instruments = peptdeepInstrumentIndices(instrument, seqs.size());
                std::vector<std::vector<float>> predictions;
                {
                    nb::gil_scoped_release release;
                    predictions = self.predictMS2(seqs, z, nces, instruments);
                }
                nb::list out;
                for (std::vector<float>& prediction : predictions)
                {
                    out.append(floatMatrix(std::move(prediction), PeptDeepMS2Inference::ION_CHANNELS));
                }
                return out;
            }, "peptides"_a, "charges"_a, "nce"_a = 30.0, "instrument"_a = "QE",
            "The raw predictions: one float32 array per peptide of shape (length - 1, 8), a row per cleavage position "
            "(N- to C-terminal; row i holds b(i+1) and y(length-1-i)) and a column per channel in CHANNELS. "
            "Normalised so that the most intense value of a peptide is 1 (over all channels). All channels are returned as "
            "the model predicts them: for a precursor of charge 1, the charge 2 channels (b_z2, y_z2, ...) are not ions of "
            "the precursor (peptdeep masks them, as predictSpectra() does); see maxFragmentCharge(). "
            "Arguments as in predictSpectra().")
            .def_static("toSpectrum", [](nb::handle peptide, nb::handle charge, nb::handle prediction, double min_intensity, bool modloss) {
                const std::vector<std::string> seq = peptdeepPeptides(peptide);
                if (seq.size() != 1) { throw nb::value_error("toSpectrum() takes one peptide"); }
                const int z = perPeptideCharge(charge, 1).front();
                const AASequence sequence = AASequence::fromString(seq.front());
                // A predictMS2() array, shape (length - 1, 8), or the same flattened (8 values per cleavage position in a
                // row). The shape is checked before flattening: a transposed or otherwise reshaped matrix has the same
                // number of values, and would be decoded onto the wrong ions without an error.
                nb::module_ np = nb::module_::import_("numpy");
                nb::object array = np.attr("asarray")(prediction, "dtype"_a = "float32");
                const size_t rows = sequence.size() > 0 ? sequence.size() - 1 : 0;
                const size_t channels = PeptDeepMS2Inference::ION_CHANNELS;
                const std::string expected = "a prediction for a peptide of " + std::to_string(sequence.size()) +
                    " residues has shape (" + std::to_string(rows) + ", " + std::to_string(channels) + ") -- as predictMS2() "
                    "returns it -- or is that flattened (" + std::to_string(rows * channels) + " values)";
                const int ndim = nb::cast<int>(array.attr("ndim"));
                if (ndim == 2)
                {
                    const std::vector<size_t> shape = nb::cast<std::vector<size_t>>(array.attr("shape"));
                    if (shape[0] != rows || shape[1] != channels)
                    {
                        throw nb::value_error(("prediction has shape (" + std::to_string(shape[0]) + ", " + std::to_string(shape[1]) +
                                               "), but " + expected).c_str());
                    }
                }
                else if (ndim != 1)
                {
                    throw nb::value_error(("prediction has " + std::to_string(ndim) + " dimensions, but " + expected).c_str());
                }
                nb::object flat = np.attr("ascontiguousarray")(array).attr("ravel")();
                const auto values = nb::cast<nb::ndarray<const float, nb::ndim<1>, nb::c_contig, nb::device::cpu>>(flat);
                if (values.shape(0) != rows * channels)
                {
                    throw nb::value_error(("prediction has " + std::to_string(values.shape(0)) + " values, but " + expected).c_str());
                }
                const std::vector<float> pred(values.data(), values.data() + values.shape(0));
                return PeptDeepMS2Inference::toSpectrum(sequence, z, pred, min_intensity, modloss);
            }, "peptide"_a, "charge"_a, "prediction"_a, "min_intensity"_a = 0.01, "modloss"_a = false,
            "The annotated spectrum of a prediction of predictMS2() (one of its arrays, shape (length - 1, 8), or that "
            "flattened; other shapes raise ValueError), as predictSpectra() makes it: "
            "decode predictions made once (e.g. in batches) without predicting again. Arguments as in predictSpectra().")
            .def_static("ionIndex", [](size_t length, char type, size_t ordinal, int charge) {
                const size_t index = PeptDeepMS2Inference::ionIndex(length, type, ordinal, charge);
                if (index == PeptDeepMS2Inference::NO_ION) { throw nb::value_error("the prediction has no such ion"); }
                return index;
            }, "length"_a, "type"_a, "ordinal"_a, "charge"_a,
            "Flat index (row * 8 + column) of the b or y ion of a peptide of the given length in a predictMS2() array")
            .def_static("maxFragmentCharge", [](nb::handle precursor_charge) {
                return PeptDeepMS2Inference::maxFragmentCharge(perPeptideCharge(precursor_charge, 1).front());
            }, "precursor_charge"_a,
            "The highest fragment charge of a precursor of this charge that the predictions hold: 2 for precursors of "
            "charge 2 or more, otherwise 1 (peptdeep masks fragment charges above the precursor's). predictSpectra() "
            "and toSpectrum() apply it; use it when reading predictMS2() arrays yourself.")
            ;
        ms2.attr("CHANNELS") = nb::make_tuple("b_z1", "b_z2", "y_z1", "y_z2", "b_modloss_z1", "b_modloss_z2", "y_modloss_z1", "y_modloss_z2");

        // -----------------------------------------------------------------------
        // PeptDeepRTInference
        // -----------------------------------------------------------------------
        nb::class_<PeptDeepRTInference>(m, "PeptDeepRTInference",
            "Predicts peptide retention times with the PeptDeep (AlphaPeptDeep) RT model.\n\n"
            "The predictions are normalised retention times -- the fraction of the gradient at which a peptide elutes, "
            "about 0 to 1 -- not seconds and not iRT. Calibrate them against a run (e.g. a linear or LOWESS fit on "
            "identified peptides) to compare them with observed retention times.")
            .def("__init__", [](PeptDeepRTInference* self, std::optional<std::string> model_path, int threads, size_t batch_size) {
                const std::string path = model_path ? *model_path : peptdeepDefaultModel("rt");
                new (self) PeptDeepRTInference(path, threads, batch_size);
            }, "model_path"_a = nb::none(), "threads"_a = 4, "batch_size"_a = 500, PEPTDEEP_INIT_DOC)
            .def("predictRT", [](PeptDeepRTInference& self, nb::handle peptides) {
                const std::vector<std::string> seqs = peptdeepPeptides(peptides);
                std::vector<float> rt;
                {
                    nb::gil_scoped_release release;
                    rt = self.predictRT(seqs);
                }
                return floatArray(std::move(rt));
            }, "peptides"_a, "Normalised retention times (float32 array, one per peptide; about 0 to 1, see the class)")
            ;

        // -----------------------------------------------------------------------
        // PeptDeepCCSInference
        // -----------------------------------------------------------------------
        nb::class_<PeptDeepCCSInference>(m, "PeptDeepCCSInference",
            "Predicts collisional cross sections (CCS, in Å²) with the PeptDeep (AlphaPeptDeep) CCS model. "
            "IMTypes.ccsToOneOverK0(ccs, mz, charge) converts them to reduced inverse ion mobility (1/K0).")
            .def("__init__", [](PeptDeepCCSInference* self, std::optional<std::string> model_path, int threads, size_t batch_size) {
                const std::string path = model_path ? *model_path : peptdeepDefaultModel("ccs");
                new (self) PeptDeepCCSInference(path, threads, batch_size);
            }, "model_path"_a = nb::none(), "threads"_a = 4, "batch_size"_a = 500, PEPTDEEP_INIT_DOC)
            .def("predictCCS", [](PeptDeepCCSInference& self, nb::handle peptides, nb::handle charges) {
                const std::vector<std::string> seqs = peptdeepPeptides(peptides);
                const std::vector<int> whole = perPeptideCharge(charges, seqs.size()); // as predictSpectra()
                const std::vector<float> z(whole.begin(), whole.end());
                std::vector<float> ccs;
                {
                    nb::gil_scoped_release release;
                    ccs = self.predictCCS(seqs, z);
                }
                return floatArray(std::move(ccs));
            }, "peptides"_a, "charges"_a, "CCS in Å² (float32 array, one per peptide); charges: positive whole numbers, one for all peptides or one each")
            ;
#else
        m.attr("HAS_ONNX") = false;
#endif
    }
} // namespace

NB_MODULE(_pyopenms_ml, m) {
    m.doc() = "pyOpenMS ml bindings";

    // -----------------------------------------------------------------------
    // BilinearInterpolation
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::Math::BilinearInterpolation<double, double>>(m, "BilinearInterpolation", "OpenMS class BilinearInterpolation")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::Math::BilinearInterpolation<double, double>&>())
        .def("__copy__", [](const OpenMS::Math::BilinearInterpolation<double, double>& self) { return OpenMS::Math::BilinearInterpolation<double, double>(self); })
        .def("__deepcopy__", [](const OpenMS::Math::BilinearInterpolation<double, double>& self, nb::dict) { return OpenMS::Math::BilinearInterpolation<double, double>(self); }, "memo"_a)
        .def("value", [](OpenMS::Math::BilinearInterpolation<double, double>& self, double arg_pos_0, double arg_pos_1) { return self.value(arg_pos_0, arg_pos_1); }, "arg_pos_0"_a, "arg_pos_1"_a)
        .def("addValue", [](OpenMS::Math::BilinearInterpolation<double, double>& self, double arg_pos_0, double arg_pos_1, double arg_value) { self.addValue(arg_pos_0, arg_pos_1, arg_value); }, "arg_pos_0"_a, "arg_pos_1"_a, "arg_value"_a, 
            R"doc(
Performs bilinear resampling.  The arg_value is split up and added to the data points around arg_pos.  ("forward resampling")
)doc")
        .def("getData", [](OpenMS::Math::BilinearInterpolation<double, double>& self) { return self.getData(); })
        .def("setData", [](OpenMS::Math::BilinearInterpolation<double, double>& self, OpenMS::Matrix<double> data) { self.setData(data); }, "data"_a, "Assigns data to the internal random access container storing the data. SourceContainer must be assignable to ContainerType")
        .def("empty", [](OpenMS::Math::BilinearInterpolation<double, double>& self) { return self.empty(); })
        .def("key2index_0", [](OpenMS::Math::BilinearInterpolation<double, double>& self, double pos) { return self.key2index_0(pos); }, "pos"_a, 
            R"doc(
The transformation from "outside" to "inside" coordinates
)doc")
        .def("index2key_0", [](OpenMS::Math::BilinearInterpolation<double, double>& self, double pos) { return self.index2key_0(pos); }, "pos"_a, 
            R"doc(
The transformation from "inside" to "outside" coordinates
)doc")
        .def("key2index_1", [](OpenMS::Math::BilinearInterpolation<double, double>& self, double pos) { return self.key2index_1(pos); }, "pos"_a, 
            R"doc(
The transformation from "outside" to "inside" coordinates
)doc")
        .def("index2key_1", [](OpenMS::Math::BilinearInterpolation<double, double>& self, double pos) { return self.index2key_1(pos); }, "pos"_a, 
            R"doc(
The transformation from "inside" to "outside" coordinates
)doc")
        .def("getScale_0", [](OpenMS::Math::BilinearInterpolation<double, double>& self) { return self.getScale_0(); })
        .def("setScale_0", [](OpenMS::Math::BilinearInterpolation<double, double>& self, double & scale) { self.setScale_0(scale); }, "scale"_a)
        .def("getScale_1", [](OpenMS::Math::BilinearInterpolation<double, double>& self) { return self.getScale_1(); })
        .def("setScale_1", [](OpenMS::Math::BilinearInterpolation<double, double>& self, double & scale) { self.setScale_1(scale); }, "scale"_a)
        .def("getOffset_0", [](OpenMS::Math::BilinearInterpolation<double, double>& self) { return self.getOffset_0(); }, 
            R"doc(
Accessor.  "Offset" is the point (in "outside" units) which corresponds to "Data(0,0)"
)doc")
        .def("setOffset_0", [](OpenMS::Math::BilinearInterpolation<double, double>& self, double & offset) { self.setOffset_0(offset); }, "offset"_a)
        .def("getOffset_1", [](OpenMS::Math::BilinearInterpolation<double, double>& self) { return self.getOffset_1(); }, 
            R"doc(
Accessor.  "Offset" is the point (in "outside" units) which corresponds to "Data(0,0)"
)doc")
        .def("setOffset_1", [](OpenMS::Math::BilinearInterpolation<double, double>& self, double & offset) { self.setOffset_1(offset); }, "offset"_a)
        .def("setMapping_0", [](OpenMS::Math::BilinearInterpolation<double, double>& self, double & scale, double & inside, double & outside) { self.setMapping_0(scale, inside, outside); }, "scale"_a, "inside"_a, "outside"_a)
        .def("setMapping_0", [](OpenMS::Math::BilinearInterpolation<double, double>& self, double & inside_low, double & outside_low, double & inside_high, double & outside_high) { self.setMapping_0(inside_low, outside_low, inside_high, outside_high); }, "inside_low"_a, "outside_low"_a, "inside_high"_a, "outside_high"_a)
        .def("setMapping_1", [](OpenMS::Math::BilinearInterpolation<double, double>& self, double & scale, double & inside, double & outside) { self.setMapping_1(scale, inside, outside); }, "scale"_a, "inside"_a, "outside"_a)
        .def("setMapping_1", [](OpenMS::Math::BilinearInterpolation<double, double>& self, double & inside_low, double & outside_low, double & inside_high, double & outside_high) { self.setMapping_1(inside_low, outside_low, inside_high, outside_high); }, "inside_low"_a, "outside_low"_a, "inside_high"_a, "outside_high"_a)
        .def("getInsideReferencePoint_0", [](OpenMS::Math::BilinearInterpolation<double, double>& self) { return self.getInsideReferencePoint_0(); })
        .def("getInsideReferencePoint_1", [](OpenMS::Math::BilinearInterpolation<double, double>& self) { return self.getInsideReferencePoint_1(); })
        .def("getOutsideReferencePoint_0", [](OpenMS::Math::BilinearInterpolation<double, double>& self) { return self.getOutsideReferencePoint_0(); })
        .def("getOutsideReferencePoint_1", [](OpenMS::Math::BilinearInterpolation<double, double>& self) { return self.getOutsideReferencePoint_1(); })
        .def("supportMin_0", [](OpenMS::Math::BilinearInterpolation<double, double>& self) { return self.supportMin_0(); }, 
            R"doc(
Lower boundary of the support, in "outside" coordinates
)doc")
        .def("supportMin_1", [](OpenMS::Math::BilinearInterpolation<double, double>& self) { return self.supportMin_1(); }, 
            R"doc(
Lower boundary of the support, in "outside" coordinates
)doc")
        .def("supportMax_0", [](OpenMS::Math::BilinearInterpolation<double, double>& self) { return self.supportMax_0(); }, 
            R"doc(
Upper boundary of the support, in "outside" coordinates
)doc")
        .def("supportMax_1", [](OpenMS::Math::BilinearInterpolation<double, double>& self) { return self.supportMax_1(); }, 
            R"doc(
Upper boundary of the support, in "outside" coordinates
)doc")
        ;


    // -----------------------------------------------------------------------
    // ClusteringGrid
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::ClusteringGrid>(m, "ClusteringGrid", 
        R"doc(
Data structure to store 2D data to be clustered,
e.g. (m/z, retention time) coordinates from multiplex filtering

See also: LocalClustering
)doc")
        .def(nb::init<std::vector<double>, std::vector<double>>())
        .def(nb::init<const OpenMS::ClusteringGrid &>())
        .def("getGridSpacingX", [](const OpenMS::ClusteringGrid& self) { return self.getGridSpacingX(); })
        .def("getGridSpacingY", [](const OpenMS::ClusteringGrid& self) { return self.getGridSpacingY(); })
        .def("addCluster", [](OpenMS::ClusteringGrid& self, const std::pair<int, int>& cell_index, const int& cluster_index) { return self.addCluster(cell_index, cluster_index); }, "cell_index"_a, "cluster_index"_a, "Adds a cluster to this grid cell")
        .def("removeCluster", [](OpenMS::ClusteringGrid& self, const std::pair<int, int>& cell_index, const int& cluster_index) { return self.removeCluster(cell_index, cluster_index); }, "cell_index"_a, "cluster_index"_a, "Removes a cluster from this grid cell and removes the cell if no other cluster left")
        .def("removeAllClusters", [](OpenMS::ClusteringGrid& self) { return self.removeAllClusters(); }, "Removes all clusters from this grid (and hence all cells)")
        .def("getIndex", [](const OpenMS::ClusteringGrid& self, const OpenMS::DPosition<2>& position) { return self.getIndex(position); }, "position"_a)
        .def("isNonEmptyCell", [](const OpenMS::ClusteringGrid& self, const std::pair<int, int>& cell_index) { return self.isNonEmptyCell(cell_index); }, "cell_index"_a, "Checks if there are clusters at this cell index")
        .def("getCellCount", [](const OpenMS::ClusteringGrid& self) { return self.getCellCount(); }, "Returns number of grid cells occupied by one or more clusters")
        ;

    // -----------------------------------------------------------------------
    // GridBasedCluster
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::GridBasedCluster>(m, "GridBasedCluster", "basic data structure for clustering")
        .def(nb::init<OpenMS::DPosition<2>, OpenMS::DBoundingBox<2>, std::vector<int>, int, std::vector<int>>())
        .def(nb::init<OpenMS::DPosition<2>, OpenMS::DBoundingBox<2>, std::vector<int>>())
        .def(nb::init<const OpenMS::GridBasedCluster &>())
        .def("getCentre", [](const OpenMS::GridBasedCluster& self) -> OpenMS::DPosition<2> { return self.getCentre(); }, "Returns cluster centre")
        .def("getBoundingBox", [](const OpenMS::GridBasedCluster& self) -> OpenMS::DBoundingBox<2> { return self.getBoundingBox(); }, "Returns bounding box")
        .def("getPoints", [](const OpenMS::GridBasedCluster& self) -> const std::vector<int> & { return self.getPoints(); }, "Returns indices of points in cluster")
        .def("getPropertyA", [](const OpenMS::GridBasedCluster& self) { return self.getPropertyA(); }, "Returns property A")
        .def("getPropertiesB", [](const OpenMS::GridBasedCluster& self) -> const std::vector<int> & { return self.getPropertiesB(); }, "Returns properties B of all points")
        ;

    // -----------------------------------------------------------------------
    // LinearInterpolation
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::Math::LinearInterpolation<double, double>>(m, "LinearInterpolation", "OpenMS class LinearInterpolation")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::Math::LinearInterpolation<double, double>&>())
        .def("__copy__", [](const OpenMS::Math::LinearInterpolation<double, double>& self) { return OpenMS::Math::LinearInterpolation<double, double>(self); })
        .def("__deepcopy__", [](const OpenMS::Math::LinearInterpolation<double, double>& self, nb::dict) { return OpenMS::Math::LinearInterpolation<double, double>(self); }, "memo"_a)
        .def(nb::init<double, double>())
        .def("value", [](const OpenMS::Math::LinearInterpolation<double, double>& self, double pos) { return self.value(pos); }, "pos"_a, "Returns interpolated value at position")
        .def("addValue", [](OpenMS::Math::LinearInterpolation<double, double>& self, double pos, double value) { self.addValue(pos, value); }, "pos"_a, "value"_a, "Adds a value at the given position")
        .def("derivative", [](const OpenMS::Math::LinearInterpolation<double, double>& self, double pos) { return self.derivative(pos); }, "pos"_a, "Returns the derivative at position")
        .def("empty", [](const OpenMS::Math::LinearInterpolation<double, double>& self) { return self.empty(); }, "Returns true if the data is empty")
        .def("getData", [](OpenMS::Math::LinearInterpolation<double, double>& self) -> std::vector<double>& { return self.getData(); }, "Returns the data vector")
        .def("setData", [](OpenMS::Math::LinearInterpolation<double, double>& self, const std::vector<double>& data) { self.setData(data); }, "data"_a, "Sets the data")
        .def("getScale", [](const OpenMS::Math::LinearInterpolation<double, double>& self) { return self.getScale(); }, "Returns the scale")
        .def("setScale", [](OpenMS::Math::LinearInterpolation<double, double>& self, double scale) { self.setScale(scale); }, "scale"_a, "Sets the scale")
        .def("getOffset", [](const OpenMS::Math::LinearInterpolation<double, double>& self) { return self.getOffset(); }, "Returns the offset")
        .def("setOffset", [](OpenMS::Math::LinearInterpolation<double, double>& self, double offset) { self.setOffset(offset); }, "offset"_a, "Sets the offset")
        .def("setMapping", [](OpenMS::Math::LinearInterpolation<double, double>& self, double scale, double inside, double outside) { self.setMapping(scale, inside, outside); }, "scale"_a, "inside"_a, "outside"_a, "Sets the mapping")
        .def("setMapping", [](OpenMS::Math::LinearInterpolation<double, double>& self, double inside_low, double outside_low, double inside_high, double outside_high) { self.setMapping(inside_low, outside_low, inside_high, outside_high); }, "inside_low"_a, "outside_low"_a, "inside_high"_a, "outside_high"_a, "Sets the mapping from two pairs of reference points")
        .def("getInsideReferencePoint", [](const OpenMS::Math::LinearInterpolation<double, double>& self) { return self.getInsideReferencePoint(); }, "Returns the inside reference point")
        .def("getOutsideReferencePoint", [](const OpenMS::Math::LinearInterpolation<double, double>& self) { return self.getOutsideReferencePoint(); }, "Returns the outside reference point")
        .def("supportMin", [](const OpenMS::Math::LinearInterpolation<double, double>& self) { return self.supportMin(); }, "Returns the minimum support position")
        .def("supportMax", [](const OpenMS::Math::LinearInterpolation<double, double>& self) { return self.supportMax(); }, "Returns the maximum support position")
        .def("key2index", [](const OpenMS::Math::LinearInterpolation<double, double>& self, double pos) { return self.key2index(pos); }, "pos"_a, "Transforms key to index")
        .def("index2key", [](const OpenMS::Math::LinearInterpolation<double, double>& self, double pos) { return self.index2key(pos); }, "pos"_a, "Transforms index to key")
        ;


    // -----------------------------------------------------------------------
    // NonNegativeLeastSquaresSolver
    // -----------------------------------------------------------------------
    auto nonnegativeleastsquaressolver_class = nb::class_<OpenMS::NonNegativeLeastSquaresSolver>(m, "NonNegativeLeastSquaresSolver", "Wrapper for a non-negative least squares (NNLS) solver")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::NonNegativeLeastSquaresSolver &>())
        .def("__copy__", [](const OpenMS::NonNegativeLeastSquaresSolver& self) { return OpenMS::NonNegativeLeastSquaresSolver(self); })
        .def("__deepcopy__", [](const OpenMS::NonNegativeLeastSquaresSolver& self, nb::dict) { return OpenMS::NonNegativeLeastSquaresSolver(self); }, "memo"_a)
        .def_static("solve", [](const OpenMS::Matrix<double>& A, const OpenMS::Matrix<double>& b) {
            OpenMS::Matrix<double> x;
            auto status = OpenMS::NonNegativeLeastSquaresSolver::solve(A, b, x);
            return nb::make_tuple(status, x);
        }, "A"_a, "b"_a,
        "Solve Ax=b (x>=0). Returns tuple(status, x). Copies A and b.")
        // Note: raw pointer overload (double*, int, int, vector&, vector&) is omitted
        // because it is not safely wrappable from Python.
        .def_static("solve", [](OpenMS::Matrix<double> A, std::vector<double> b) {
            std::vector<double> x;
            auto status = OpenMS::NonNegativeLeastSquaresSolver::solve(A, b, x);
            return nb::make_tuple(status, x);
        }, "A"_a, "b"_a,
        "Solve Ax=b (x>=0) in-place. Returns tuple(status, x). Modifies A and b internally.")
        ;
    // RETURN_STATUS enum nested under NonNegativeLeastSquaresSolver
    nb::enum_<OpenMS::NonNegativeLeastSquaresSolver::RETURN_STATUS>(nonnegativeleastsquaressolver_class, "RETURN_STATUS")
        .value("SOLVED", OpenMS::NonNegativeLeastSquaresSolver::RETURN_STATUS::SOLVED)
        .value("ITERATION_EXCEEDED", OpenMS::NonNegativeLeastSquaresSolver::RETURN_STATUS::ITERATION_EXCEEDED)
        .export_values();

    // -----------------------------------------------------------------------
    // RANSAC
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::Math::RANSAC<OpenMS::Math::RansacModelLinear>>(m, "RANSAC", "OpenMS class RANSAC")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::Math::RANSAC<OpenMS::Math::RansacModelLinear>&>())
        .def("__copy__", [](const OpenMS::Math::RANSAC<OpenMS::Math::RansacModelLinear>& self) { return OpenMS::Math::RANSAC<OpenMS::Math::RansacModelLinear>(self); })
        .def("__deepcopy__", [](const OpenMS::Math::RANSAC<OpenMS::Math::RansacModelLinear>& self, nb::dict) { return OpenMS::Math::RANSAC<OpenMS::Math::RansacModelLinear>(self); }, "memo"_a)
        .def(nb::init<OpenMS::UInt64>())
        .def("ransac", [](OpenMS::Math::RANSAC<OpenMS::Math::RansacModelLinear>& self, const std::vector<std::pair<double, double>>& pairs, size_t n, size_t k, double t, size_t d, bool relative_d) {
            return self.ransac(pairs, n, k, t, d, relative_d);
        }, "pairs"_a, "n"_a, "k"_a, "t"_a, "d"_a, "relative_d"_a = false, "RANSAC outlier detection algorithm")
        .def("ransac", [](OpenMS::Math::RANSAC<OpenMS::Math::RansacModelLinear>& self, const std::vector<std::pair<double, double>>& pairs, const OpenMS::Math::RANSACParam& p) {
            return self.ransac(pairs, p);
        }, "pairs"_a, "p"_a, "RANSAC outlier detection with RANSACParam")
        ;

    // -----------------------------------------------------------------------
    // RANSACQuadratic
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::Math::RANSAC<OpenMS::Math::RansacModelQuadratic>>(m, "RANSACQuadratic", "OpenMS class RANSACQuadratic")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::Math::RANSAC<OpenMS::Math::RansacModelQuadratic>&>())
        .def("__copy__", [](const OpenMS::Math::RANSAC<OpenMS::Math::RansacModelQuadratic>& self) { return OpenMS::Math::RANSAC<OpenMS::Math::RansacModelQuadratic>(self); })
        .def("__deepcopy__", [](const OpenMS::Math::RANSAC<OpenMS::Math::RansacModelQuadratic>& self, nb::dict) { return OpenMS::Math::RANSAC<OpenMS::Math::RansacModelQuadratic>(self); }, "memo"_a)
        .def(nb::init<OpenMS::UInt64>())
        .def("ransac", [](OpenMS::Math::RANSAC<OpenMS::Math::RansacModelQuadratic>& self, const std::vector<std::pair<double, double>>& pairs, size_t n, size_t k, double t, size_t d, bool relative_d) {
            return self.ransac(pairs, n, k, t, d, relative_d);
        }, "pairs"_a, "n"_a, "k"_a, "t"_a, "d"_a, "relative_d"_a = false, "RANSAC outlier detection algorithm")
        .def("ransac", [](OpenMS::Math::RANSAC<OpenMS::Math::RansacModelQuadratic>& self, const std::vector<std::pair<double, double>>& pairs, const OpenMS::Math::RANSACParam& p) {
            return self.ransac(pairs, p);
        }, "pairs"_a, "p"_a, "RANSAC outlier detection with RANSACParam")
        ;


    // -----------------------------------------------------------------------
    // RANSACParam
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::Math::RANSACParam>(m, "RANSACParam", "OpenMS class RANSACParam")
        .def(nb::init<>())
        .def(nb::init<size_t, size_t, double, size_t, bool>())
        .def("toString", [](const OpenMS::Math::RANSACParam& self) { return self.toString(); })
        .def_rw("n", &OpenMS::Math::RANSACParam::n)
        .def_rw("k", &OpenMS::Math::RANSACParam::k)
        .def_rw("t", &OpenMS::Math::RANSACParam::t)
        .def_rw("d", &OpenMS::Math::RANSACParam::d)
        .def_rw("relative_d", &OpenMS::Math::RANSACParam::relative_d)
        ;

    // -----------------------------------------------------------------------
    // RansacModelLinear
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::Math::RansacModelLinear>(m, "RansacModelLinear", "Implementation of a linear RANSAC model fit")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::Math::RansacModelLinear &>())
        .def("__copy__", [](const OpenMS::Math::RansacModelLinear& self) { return OpenMS::Math::RansacModelLinear(self); })
        .def("__deepcopy__", [](const OpenMS::Math::RansacModelLinear& self, nb::dict) { return OpenMS::Math::RansacModelLinear(self); }, "memo"_a)
        ;

    // -----------------------------------------------------------------------
    // RansacModelQuadratic
    // -----------------------------------------------------------------------
    nb::class_<OpenMS::Math::RansacModelQuadratic>(m, "RansacModelQuadratic", "Implementation of a quadratic RANSAC model fit")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::Math::RansacModelQuadratic &>())
        .def("__copy__", [](const OpenMS::Math::RansacModelQuadratic& self) { return OpenMS::Math::RansacModelQuadratic(self); })
        .def("__deepcopy__", [](const OpenMS::Math::RansacModelQuadratic& self, nb::dict) { return OpenMS::Math::RansacModelQuadratic(self); }, "memo"_a)
        ;

    bindPeptDeep(m);
}