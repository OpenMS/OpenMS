// pyOpenMS nanobind bindings
// Domain: experiment

#include "all_casters.h"
#include "binding_utils.h"

#include <OpenMS/IMAGING/IonImage.h>
#include <OpenMS/IMAGING/MSImagingExperiment.h>
#include <OpenMS/IMAGING/MSImagingGeometry.h>
#include <OpenMS/IMAGING/MSImagingRegion.h>
#include <OpenMS/IMAGING/MSImagingTypes.h>
#include <OpenMS/KERNEL/ChromatogramRangeManager.h>
#include <OpenMS/KERNEL/MSChromatogram.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/KERNEL/MSSpectrum.h>
#include <OpenMS/KERNEL/SpectrumRangeManager.h>
#include <OpenMS/METADATA/ContactPerson.h>
#include <OpenMS/METADATA/DataProcessing.h>
#include <OpenMS/METADATA/ExperimentalSettings.h>
#include <OpenMS/METADATA/HPLC.h>
#include <OpenMS/METADATA/Instrument.h>
#include <OpenMS/METADATA/Sample.h>
#include <OpenMS/METADATA/SourceFile.h>
#include <algorithm>
#include <nanobind/make_iterator.h>
#include "index_value_iterator.h"
#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/operators.h>
#include <nanobind/stl/shared_ptr.h>
#include <nanobind/stl/vector.h>
#include <sstream>
#include <type_traits>
#include <unordered_set>

namespace nb = nanobind;
using namespace nb::literals;

NB_MODULE(_pyopenms_experiment, m)
{
    // index-based value iterators (see index_value_iterator.h)
    pyopenms_iter::bind_index_value_iterator<OpenMS::MSExperiment>(m, "_MSExperimentIter");
    pyopenms_iter::bind_index_value_iterator<OpenMS::MSImagingExperiment>(m, "_MSImagingExperimentIter");
  m.doc() = "pyOpenMS experiment bindings";

  // -----------------------------------------------------------------------
  // MSExperiment
  // -----------------------------------------------------------------------
  auto msexperiment_class = nb::class_<OpenMS::MSExperiment, OpenMS::ExperimentalSettings>(m, "MSExperiment",
        R"doc(
In-Memory representation of a mass spectrometry experiment.

Contains the data and metadata of an experiment performed with an MS (or
HPLC and MS). This representation of an MS experiment is organized as list
of spectra and chromatograms and provides an in-memory representation of
popular mass-spectrometric file formats such as mzXML or mzML. The
meta-data associated with an experiment is contained in
ExperimentalSettings (by inheritance) while the raw data (as well as
spectra and chromatogram level meta data) is stored in objects of type
MSSpectrum and MSChromatogram, which are accessible through the getSpectrum
and getChromatogram functions.

Spectra can be accessed by direct iteration or by getSpectrum(),
while chromatograms are accessed through getChromatogram().
See help(ExperimentalSettings) for information about meta-data.

Usage:

.. code-block:: python

  exp = MSExperiment()
  MzMLFile().load(path_to_file, exp)
  for spectrum in exp:
    print(spectrum.size()) # prints number of peaks
    mz, intensities = spectrum.get_peaks()
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::MSExperiment &>())
        .def("__copy__", [](const OpenMS::MSExperiment& self) { return OpenMS::MSExperiment(self); })
        .def("__deepcopy__", [](const OpenMS::MSExperiment& self, nb::dict) { return OpenMS::MSExperiment(self); }, "memo"_a)
        .def(nb::self == nb::self)
        .def(nb::self != nb::self)
        .def("size", [](const OpenMS::MSExperiment& self) { return self.size(); }, "Returns the number of spectra")
        .def("resize", [](OpenMS::MSExperiment& self, size_t n) { return self.resize(n); }, "n"_a, "Resizes the spectrum container to the specified number of spectra")
        .def("empty", [](const OpenMS::MSExperiment& self) { return self.empty(); }, "Returns True if the experiment contains no spectra")
        .def("reserve", [](OpenMS::MSExperiment& self, size_t n) { return self.reserve(n); }, "n"_a, "Reserves space for the specified number of spectra")
        .def("reserveSpaceSpectra", [](OpenMS::MSExperiment& self, size_t s) { return self.reserveSpaceSpectra(s); }, "s"_a, "Reserves space for the specified number of spectra")
        .def("reserveSpaceChromatograms", [](OpenMS::MSExperiment& self, size_t s) { return self.reserveSpaceChromatograms(s); }, "s"_a, "Reserves space for the specified number of chromatograms")
        .def("aggregateFromMatrix", [](const OpenMS::MSExperiment& self, const OpenMS::Matrix<double>& ranges, unsigned int ms_level, const std::string& mz_agg) { return self.aggregateFromMatrix(ranges, ms_level, mz_agg); }, "ranges"_a, "ms_level"_a, "mz_agg"_a, "Aggregates intensity values for multiple m/z and RT ranges specified in a matrix")
        .def("extractXICsFromMatrix", [](const OpenMS::MSExperiment& self, const OpenMS::Matrix<double>& ranges, unsigned int ms_level, const std::string& mz_agg) { return self.extractXICsFromMatrix(ranges, ms_level, mz_agg); }, "ranges"_a, "ms_level"_a, "mz_agg"_a, "Extracts XIC chromatograms for multiple m/z and RT ranges specified in a matrix")
        .def("clearRanges", [](OpenMS::MSExperiment& self) { return self.clearRanges(); }, "Clear all ranges in all range managers")
        .def("getMinRT", [](const OpenMS::MSExperiment& self) { return self.getMinRT(); }, "Get the minimum RT value from the combined ranges")
        .def("getMaxRT", [](const OpenMS::MSExperiment& self) { return self.getMaxRT(); }, "Get the maximum RT value from the combined ranges")
        .def("getMinMZ", [](const OpenMS::MSExperiment& self) { return self.getMinMZ(); }, "Get the minimum m/z value from the combined ranges")
        .def("getMaxMZ", [](const OpenMS::MSExperiment& self) { return self.getMaxMZ(); }, "Get the maximum m/z value from the combined ranges")
        .def("getMinIntensity", [](const OpenMS::MSExperiment& self) { return self.getMinIntensity(); }, "Get the minimum intensity value from the combined ranges")
        .def("getMaxIntensity", [](const OpenMS::MSExperiment& self) { return self.getMaxIntensity(); }, "Get the maximum intensity value from the combined ranges")
        .def("getMinMobility", [](const OpenMS::MSExperiment& self) { return self.getMinMobility(); }, "Get the minimum mobility value from the combined ranges")
        .def("getMaxMobility", [](const OpenMS::MSExperiment& self) { return self.getMaxMobility(); }, "Get the maximum mobility value from the combined ranges")
        .def("updateRanges", [](OpenMS::MSExperiment& self) { return self.updateRanges(); }, "Recalculate global ranges for both spectra and chromatrograms after changes to the data has been made.")
        .def("getSize", [](const OpenMS::MSExperiment& self) { return self.getSize(); }, "Returns the total number of peaks")
        .def("sortSpectra", [](OpenMS::MSExperiment& self, bool sort_mz) { nb::gil_scoped_release release; return self.sortSpectra(sort_mz); }, "sort_mz"_a = true, "Sorts spectra by RT. If sort_mz=True also sort each peak in a spectrum by m/z")
        .def("sortChromatograms", [](OpenMS::MSExperiment& self, bool sort_rt) { nb::gil_scoped_release release; return self.sortChromatograms(sort_rt); }, "sort_rt"_a = true, "Sorts chromatograms by m/z. If sort_rt=True also sort each chromatogram RT")
        .def("isSorted", [](const OpenMS::MSExperiment& self, bool check_mz) { return self.isSorted(check_mz); }, "check_mz"_a = true, "Checks if all spectra are sorted with respect to ascending RT")
        .def("reset", [](OpenMS::MSExperiment& self) { return self.reset(); }, "Clears all internal data (spectra, chromatograms, ranges and meta data)")
        .def("clearMetaDataArrays", [](OpenMS::MSExperiment& self) { return self.clearMetaDataArrays(); }, "Clears the meta data arrays of all contained spectra")
        .def("getExperimentalSettings", [](OpenMS::MSExperiment& self) -> OpenMS::ExperimentalSettings { return self.getExperimentalSettings(); }, "Returns the meta information of this experiment")
        .def("getPrimaryMSRunPath", [](const OpenMS::MSExperiment& self) { std::vector<std::string> toFill; self.getPrimaryMSRunPath(toFill); return toFill; }, "References to the first MS file(s) after conversions. Used to trace results back to original data.")
        .def("getPrecursorSpectrum", [](const OpenMS::MSExperiment& self, int zero_based_index) { return self.getPrecursorSpectrum(zero_based_index); }, "zero_based_index"_a, "Returns the index of the precursor spectrum for spectrum at index @p zero_based_index")
        .def("swap", [](OpenMS::MSExperiment& self, OpenMS::MSExperiment& from) { return self.swap(from); }, "from"_a, "Swaps the content of this experiment with another")
        .def("setSpectra", [](OpenMS::MSExperiment& self, const std::vector<OpenMS::MSSpectrum>& spectra) { return self.setSpectra(spectra); }, "spectra"_a, "Sets the spectrum list")
        .def("setSpectra", [](OpenMS::MSExperiment& self, std::vector<OpenMS::MSSpectrum>& spectra) { return self.setSpectra(spectra); }, "spectra"_a, "Sets the spectrum list")
        .def("addSpectrum", [](OpenMS::MSExperiment& self, const OpenMS::MSSpectrum& spectrum) { return self.addSpectrum(spectrum); }, "spectrum"_a, "Adds a spectrum to the experiment")
        .def("addSpectrum", [](OpenMS::MSExperiment& self, OpenMS::MSSpectrum& spectrum) { return self.addSpectrum(spectrum); }, "spectrum"_a, "Adds a spectrum to the experiment")
        .def("getSpectra", [](const OpenMS::MSExperiment& self) -> std::vector<OpenMS::MSSpectrum> { return self.getSpectra(); }, "Returns a copy of the list of spectra")
        .def("setChromatograms", [](OpenMS::MSExperiment& self, const std::vector<OpenMS::MSChromatogram>& chromatograms) { return self.setChromatograms(chromatograms); }, "chromatograms"_a, "Sets the chromatogram list")
        .def("setChromatograms", [](OpenMS::MSExperiment& self, std::vector<OpenMS::MSChromatogram>& chromatograms) { return self.setChromatograms(chromatograms); }, "chromatograms"_a, "Sets the chromatogram list")
        .def("addChromatogram", [](OpenMS::MSExperiment& self, const OpenMS::MSChromatogram& chromatogram) { return self.addChromatogram(chromatogram); }, "chromatogram"_a, "Adds a chromatogram to the experiment")
        .def("addChromatogram", [](OpenMS::MSExperiment& self, OpenMS::MSChromatogram& chrom) { return self.addChromatogram(chrom); }, "chrom"_a, "Adds a chromatogram to the experiment")
        .def("getChromatograms", [](const OpenMS::MSExperiment& self) -> std::vector<OpenMS::MSChromatogram> { return self.getChromatograms(); }, "Returns a copy of the list of chromatograms")
        .def("chromatogram_view", [](OpenMS::MSExperiment& self, size_t i) -> OpenMS::MSChromatogram& {
            if (i >= self.getNrChromatograms()) throw nb::index_error();
            return self.getChromatogram(i);
        }, nb::rv_policy::reference_internal, "i"_a,
            "Returns a live view of the chromatogram at index i. The view aliases this object's storage: edits through it are visible immediately, and it stays valid only until the chromatogram list is resized or reordered (add/set/sort operations invalidate it). The parent object is kept alive automatically. For an owned, hazard-free copy use getChromatogram(i).")
        .def("getChromatogram", [](const OpenMS::MSExperiment& self, size_t id) -> OpenMS::MSChromatogram {
            if (id >= self.getNrChromatograms()) throw nb::index_error(); // C++ getChromatogram is an unchecked chromatograms_[id]
            return self.getChromatogram(id);
        }, "id"_a, "Returns a copy of a single chromatogram by index")
        .def("getNrSpectra", [](const OpenMS::MSExperiment& self) { return self.getNrSpectra(); }, "Returns the number of MS spectra")
        .def("getNrChromatograms", [](const OpenMS::MSExperiment& self) { return self.getNrChromatograms(); }, "Returns the number of chromatograms")
        .def("getMSLevels", [](const OpenMS::MSExperiment& self) { return self.getMSLevels(); }, "Returns a sorted list of unique MS levels in the experiment")
        .def("calculateTIC", [](const OpenMS::MSExperiment& self, float rt_bin_size, unsigned int ms_level) { return self.calculateTIC(rt_bin_size, ms_level); }, "rt_bin_size"_a = 0, "ms_level"_a = 1, "Returns the total ion chromatogram")
        .def("clear", [](OpenMS::MSExperiment& self, bool clear_meta_data) { return self.clear(clear_meta_data); }, "clear_meta_data"_a, "Clear all spectra data and meta data (if called with True)")
        .def("spectrumRanges", [](const OpenMS::MSExperiment& self) -> OpenMS::SpectrumRangeManager { return self.spectrumRanges(); }, "Returns a copy of the spectrum range manager")
        .def("chromatogramRanges", [](const OpenMS::MSExperiment& self) -> OpenMS::ChromatogramRangeManager { return self.chromatogramRanges(); }, "Returns a copy of the chromatogram range manager")
        .def("getSample", [](const OpenMS::MSExperiment& self) -> OpenMS::Sample { return self.getSample(); }, "Returns a copy of the sample description")
        .def("_contains_cached_data_marker", [](const OpenMS::MSExperiment& self) {
            // C++-side scan so the Python caller does not have to copy every
            // spectrum just to inspect DataProcessing metadata.
            for (const auto& spec : self.getSpectra())
            {
                for (const auto& dp : spec.getDataProcessing())
                {
                    if (dp && dp->metaValueExists("cached_data")) { return true; }
                }
            }
            for (const auto& chrom : self.getChromatograms())
            {
                for (const auto& dp : chrom.getDataProcessing())
                {
                    if (dp && dp->metaValueExists("cached_data")) { return true; }
                }
            }
            return false;
        }, "Returns True if any spectrum or chromatogram carries the 'cached_data' DataProcessing marker")
        .def("setSample", [](OpenMS::MSExperiment& self, const OpenMS::Sample& sample) { return self.setSample(sample); }, "sample"_a, "Sets the sample description")
        .def("getSourceFiles", [](const OpenMS::MSExperiment& self) -> std::vector<OpenMS::SourceFile> { return self.getSourceFiles(); }, "Returns a copy of the source data file")
        .def("setSourceFiles", [](OpenMS::MSExperiment& self, const std::vector<OpenMS::SourceFile>& source_files) { return self.setSourceFiles(source_files); }, "source_files"_a, "Sets the source data file")
        .def("getContacts", [](const OpenMS::MSExperiment& self) -> std::vector<OpenMS::ContactPerson> { return self.getContacts(); }, "Returns a copy of the list of contact persons")
        .def("setContacts", [](OpenMS::MSExperiment& self, const std::vector<OpenMS::ContactPerson>& contacts) { return self.setContacts(contacts); }, "contacts"_a, "Sets the list of contact persons")
        .def("getInstrument", [](const OpenMS::MSExperiment& self) -> OpenMS::Instrument { return self.getInstrument(); }, "Returns a copy of the MS instrument description")
        .def("setInstrument", [](OpenMS::MSExperiment& self, const OpenMS::Instrument& instrument) { return self.setInstrument(instrument); }, "instrument"_a, "Sets the MS instrument description")
        .def("getHPLC", [](const OpenMS::MSExperiment& self) -> OpenMS::HPLC { return self.getHPLC(); }, "Returns a copy of the description of the HPLC run")
        .def("setHPLC", [](OpenMS::MSExperiment& self, const OpenMS::HPLC& hplc) { return self.setHPLC(hplc); }, "hplc"_a, "Sets the description of the HPLC run")
        .def("getDateTime", [](const OpenMS::MSExperiment& self) -> OpenMS::DateTime { return self.getDateTime(); }, "Returns the date the experiment was performed")
        .def("setDateTime", [](OpenMS::MSExperiment& self, const OpenMS::DateTime& date) { return self.setDateTime(date); }, "date"_a, "Sets the date the experiment was performed")
        .def("getComment", [](const OpenMS::MSExperiment& self) { return self.getComment(); }, "Returns the free-text comment")
        .def("setComment", [](OpenMS::MSExperiment& self, const std::string& comment) { return self.setComment(comment); }, "comment"_a, "Sets the free-text comment")
        .def("getFractionIdentifier", [](const OpenMS::MSExperiment& self) { return self.getFractionIdentifier(); }, "Returns fraction identifier")
        .def("setFractionIdentifier", [](OpenMS::MSExperiment& self, const std::string& fraction_identifier) { return self.setFractionIdentifier(fraction_identifier); }, "fraction_identifier"_a, "Sets the fraction identifier")

        .def("__iter__", [](nb::object self) { return pyopenms_iter::make_index_value_iterator<OpenMS::MSExperiment>(self); })
        .def("__len__", [](OpenMS::MSExperiment& self) { return self.size(); })

        .def("__getitem__", [](const OpenMS::MSExperiment& self, size_t i) -> OpenMS::MSSpectrum {
            if (i >= self.size()) throw nb::index_error();
            return self[i];  // by value: element access yields an owned copy
        }, "i"_a, "Returns a copy of the spectrum at index i")
        .def("__setitem__", [](OpenMS::MSExperiment& self, size_t i, const OpenMS::MSSpectrum& val) {
            if (i >= self.size()) throw nb::index_error();
            self[i] = val;
        }, "i"_a, "val"_a, "Sets spectrum at index i")
        .def("spectrum_view", [](OpenMS::MSExperiment& self, size_t i) -> OpenMS::MSSpectrum& {
            if (i >= self.getNrSpectra()) throw nb::index_error();
            return self.getSpectrum(i);
        }, nb::rv_policy::reference_internal, "i"_a,
            "Returns a live view of the spectrum at index i. The view aliases this object's storage: edits through it are visible immediately, and it stays valid only until the spectrum list is resized or reordered (add/set/sort operations invalidate it). The parent object is kept alive automatically. For an owned, hazard-free copy use getSpectrum(i) or exp[i].")
        .def("getSpectrum", [](const OpenMS::MSExperiment& self, size_t id) -> OpenMS::MSSpectrum {
            if (id >= self.getNrSpectra()) throw nb::index_error(); // C++ getSpectrum is an unchecked spectra_[id]
            return self.getSpectrum(id);
        }, "id"_a, "Returns a copy of a single spectrum by index")

        .def("get2DPeakData", [](const OpenMS::MSExperiment& self,
                                double min_rt, double max_rt,
                                double min_mz, double max_mz,
                                size_t ms_level) {
            std::vector<float> rt, mz, intensity;
            self.get2DPeakData(min_rt, max_rt, min_mz, max_mz, ms_level, rt, mz, intensity);
            const size_t n = rt.size();

            std::unique_ptr<float[]> rt_uptr(new float[n]);
            std::unique_ptr<float[]> mz_uptr(new float[n]);
            std::unique_ptr<float[]> int_uptr(new float[n]);
            std::copy(rt.begin(), rt.end(), rt_uptr.get());
            std::copy(mz.begin(), mz.end(), mz_uptr.get());
            std::copy(intensity.begin(), intensity.end(), int_uptr.get());

            float* rt_data = rt_uptr.release();
            float* mz_data = mz_uptr.release();
            float* int_data = int_uptr.release();

            nb::capsule rt_owner(rt_data, [](void* p) noexcept { delete[] static_cast<float*>(p); });
            nb::capsule mz_owner(mz_data, [](void* p) noexcept { delete[] static_cast<float*>(p); });
            nb::capsule int_owner(int_data, [](void* p) noexcept { delete[] static_cast<float*>(p); });

            return nb::make_tuple(
                nb::ndarray<nb::numpy, float, nb::ndim<1>>(rt_data, {n}, rt_owner),
                nb::ndarray<nb::numpy, float, nb::ndim<1>>(mz_data, {n}, mz_owner),
                nb::ndarray<nb::numpy, float, nb::ndim<1>>(int_data, {n}, int_owner)
            );
        }, "min_rt"_a, "max_rt"_a, "min_mz"_a, "max_mz"_a, "ms_level"_a,
           "Retrieves peak data in the given mz-rt range as (rt, mz, intensity) numpy arrays")

        .def("get2DPeakDataIM", [](const OpenMS::MSExperiment& self,
                                   double min_rt, double max_rt,
                                   double min_mz, double max_mz,
                                   size_t ms_level) {
            std::vector<float> rt, mz, intensity, ion_mobility;
            self.get2DPeakDataIM(min_rt, max_rt, min_mz, max_mz, ms_level, rt, mz, intensity, ion_mobility);
            const size_t n = rt.size();

            std::unique_ptr<float[]> rt_uptr(new float[n]);
            std::unique_ptr<float[]> mz_uptr(new float[n]);
            std::unique_ptr<float[]> int_uptr(new float[n]);
            std::unique_ptr<float[]> im_uptr(new float[n]);
            std::copy(rt.begin(), rt.end(), rt_uptr.get());
            std::copy(mz.begin(), mz.end(), mz_uptr.get());
            std::copy(intensity.begin(), intensity.end(), int_uptr.get());
            std::copy(ion_mobility.begin(), ion_mobility.end(), im_uptr.get());

            float* rt_data = rt_uptr.release();
            float* mz_data = mz_uptr.release();
            float* int_data = int_uptr.release();
            float* im_data = im_uptr.release();

            nb::capsule rt_owner(rt_data, [](void* p) noexcept { delete[] static_cast<float*>(p); });
            nb::capsule mz_owner(mz_data, [](void* p) noexcept { delete[] static_cast<float*>(p); });
            nb::capsule int_owner(int_data, [](void* p) noexcept { delete[] static_cast<float*>(p); });
            nb::capsule im_owner(im_data, [](void* p) noexcept { delete[] static_cast<float*>(p); });

            return nb::make_tuple(
                nb::ndarray<nb::numpy, float, nb::ndim<1>>(rt_data, {n}, rt_owner),
                nb::ndarray<nb::numpy, float, nb::ndim<1>>(mz_data, {n}, mz_owner),
                nb::ndarray<nb::numpy, float, nb::ndim<1>>(int_data, {n}, int_owner),
                nb::ndarray<nb::numpy, float, nb::ndim<1>>(im_data, {n}, im_owner)
            );
        }, "min_rt"_a, "max_rt"_a, "min_mz"_a, "max_mz"_a, "ms_level"_a,
           "Retrieves peak data with ion mobility in the given mz-rt range as (rt, mz, intensity, ion_mobility) numpy arrays")

        .def("get2DPeakDataLong", [](const OpenMS::MSExperiment& self,
                                     double min_rt, double max_rt,
                                     double min_mz, double max_mz,
                                     size_t ms_level) {
            // Returns (rt, mz, intensity) as flat numpy arrays with full precision
            // (float64 for rt/mz, float32 for intensity). Replaces the Python addon.

            // Pass 1: count total matching peaks
            size_t total_peaks = 0;
            for (size_t i = 0; i < self.size(); ++i) {
                const auto& spec = self[i];
                if (spec.getMSLevel() != ms_level) continue;
                double rt = spec.getRT();
                if (rt < min_rt || rt > max_rt) continue;
                for (size_t j = 0; j < spec.size(); ++j) {
                    double mz = spec[j].getMZ();
                    if (mz >= min_mz && mz <= max_mz) ++total_peaks;
                }
            }

            // Allocate output arrays
            auto rt_uptr = std::make_unique<double[]>(total_peaks);
            auto mz_uptr = std::make_unique<double[]>(total_peaks);
            auto int_uptr = std::make_unique<float[]>(total_peaks);

            // Pass 2: fill arrays
            size_t pos = 0;
            for (size_t i = 0; i < self.size(); ++i) {
                const auto& spec = self[i];
                if (spec.getMSLevel() != ms_level) continue;
                double rt = spec.getRT();
                if (rt < min_rt || rt > max_rt) continue;
                for (size_t j = 0; j < spec.size(); ++j) {
                    double mz = spec[j].getMZ();
                    if (mz >= min_mz && mz <= max_mz) {
                        rt_uptr[pos] = rt;
                        mz_uptr[pos] = mz;
                        int_uptr[pos] = spec[j].getIntensity();
                        ++pos;
                    }
                }
            }

            double* rt_data = rt_uptr.release();
            double* mz_data = mz_uptr.release();
            float* int_data = int_uptr.release();

            nb::capsule rt_owner(rt_data, [](void* p) noexcept { delete[] static_cast<double*>(p); });
            nb::capsule mz_owner(mz_data, [](void* p) noexcept { delete[] static_cast<double*>(p); });
            nb::capsule int_owner(int_data, [](void* p) noexcept { delete[] static_cast<float*>(p); });

            return nb::make_tuple(
                nb::ndarray<nb::numpy, double, nb::ndim<1>>(rt_data, {total_peaks}, rt_owner),
                nb::ndarray<nb::numpy, double, nb::ndim<1>>(mz_data, {total_peaks}, mz_owner),
                nb::ndarray<nb::numpy, float, nb::ndim<1>>(int_data, {total_peaks}, int_owner)
            );
        }, "min_rt"_a, "max_rt"_a, "min_mz"_a, "max_mz"_a, "ms_level"_a,
           "Retrieves peak data in the given mz-rt range as (rt, mz, intensity) numpy arrays with full precision")

        .def("get2DPeakDataSemiWide", [](const OpenMS::MSExperiment& self,
                                         std::vector<int> ms_levels) {
            // Returns (rt, ms_level, mz_flat, intensity_flat, offsets) where
            // mz_flat/intensity_flat are contiguous buffers and offsets[i]:offsets[i+1]
            // gives the slice for spectrum i. Use np.split(mz_flat, offsets[1:-1])
            // on the Python side to get zero-copy views per spectrum.
            std::unordered_set<int> level_set(ms_levels.begin(), ms_levels.end());

            // Pass 1: count matching spectra and total peaks
            size_t n_spectra = 0;
            size_t total_peaks = 0;
            for (size_t i = 0; i < self.size(); ++i) {
                const auto& spec = self[i];
                if (level_set.count(spec.getMSLevel())) {
                    ++n_spectra;
                    total_peaks += spec.size();
                }
            }

            // Allocate output arrays
            auto rt_uptr = std::make_unique<float[]>(n_spectra);
            auto ms_uptr = std::make_unique<uint8_t[]>(n_spectra);
            auto off_uptr = std::make_unique<int64_t[]>(n_spectra + 1);
            auto mz_uptr = std::make_unique<double[]>(total_peaks);
            auto int_uptr = std::make_unique<float[]>(total_peaks);

            // Pass 2: fill arrays
            size_t spec_idx = 0;
            size_t peak_pos = 0;
            for (size_t i = 0; i < self.size(); ++i) {
                const auto& spec = self[i];
                if (!level_set.count(spec.getMSLevel())) continue;

                rt_uptr[spec_idx] = static_cast<float>(spec.getRT());
                ms_uptr[spec_idx] = static_cast<uint8_t>(spec.getMSLevel());
                off_uptr[spec_idx] = static_cast<int64_t>(peak_pos);

                for (size_t j = 0; j < spec.size(); ++j) {
                    mz_uptr[peak_pos] = spec[j].getMZ();
                    int_uptr[peak_pos] = spec[j].getIntensity();
                    ++peak_pos;
                }
                ++spec_idx;
            }
            off_uptr[n_spectra] = static_cast<int64_t>(peak_pos);

            // Transfer ownership to capsules
            float* rt_data = rt_uptr.release();
            uint8_t* ms_data = ms_uptr.release();
            int64_t* off_data = off_uptr.release();
            double* mz_data = mz_uptr.release();
            float* int_data = int_uptr.release();

            nb::capsule rt_owner(rt_data, [](void* p) noexcept { delete[] static_cast<float*>(p); });
            nb::capsule ms_owner(ms_data, [](void* p) noexcept { delete[] static_cast<uint8_t*>(p); });
            nb::capsule off_owner(off_data, [](void* p) noexcept { delete[] static_cast<int64_t*>(p); });
            nb::capsule mz_owner(mz_data, [](void* p) noexcept { delete[] static_cast<double*>(p); });
            nb::capsule int_owner(int_data, [](void* p) noexcept { delete[] static_cast<float*>(p); });

            return nb::make_tuple(
                nb::ndarray<nb::numpy, float, nb::ndim<1>>(rt_data, {n_spectra}, rt_owner),
                nb::ndarray<nb::numpy, uint8_t, nb::ndim<1>>(ms_data, {n_spectra}, ms_owner),
                nb::ndarray<nb::numpy, double, nb::ndim<1>>(mz_data, {total_peaks}, mz_owner),
                nb::ndarray<nb::numpy, float, nb::ndim<1>>(int_data, {total_peaks}, int_owner),
                nb::ndarray<nb::numpy, int64_t, nb::ndim<1>>(off_data, {n_spectra + 1}, off_owner)
            );
        }, "ms_levels"_a,
           "Retrieves peak data as flat arrays + offsets for efficient semi-wide DataFrame construction. "
           "Returns (rt, ms_level, mz_flat, intensity_flat, offsets) numpy arrays.")

        .def("rasterizeRTMZ", [](OpenMS::MSExperiment& self,
                                nb::ndarray<float, nb::ndim<2>, nb::device::cpu> output,
                                double min_rt, double max_rt,
                                double min_mz, double max_mz,
                                unsigned int ms_level,
                                const std::string& aggregation) {
            // Check for C-contiguous array (legacy pyOpenMS compatibility)
            // DLTensor strides are in elements, not bytes
            // C-contiguous: stride(1)=1, stride(0)=shape(1)
            if (output.stride(1) != 1 ||
                output.stride(0) != static_cast<int64_t>(output.shape(1))) {
                throw std::invalid_argument("Output array must be C-contiguous. "
                    "Use numpy.ascontiguousarray() to convert.");
            }

            // Output array has shape [mz_bins, rt_bins]
            size_t mz_bins = output.shape(0);
            size_t rt_bins = output.shape(1);
            float* output_ptr = output.data();

            OpenMS::MSExperiment::RasterAggregation agg_mode;
            if (aggregation == "sum" || aggregation == "SUM") {
                agg_mode = OpenMS::MSExperiment::RasterAggregation::SUM;
            } else if (aggregation == "max" || aggregation == "MAX") {
                agg_mode = OpenMS::MSExperiment::RasterAggregation::MAX;
            } else {
                throw std::invalid_argument("Invalid aggregation mode '" + aggregation + "'. Must be 'sum' or 'max'.");
            }

            self.rasterizeRTMZ(output_ptr, rt_bins, mz_bins, min_rt, max_rt, min_mz, max_mz, ms_level, agg_mode);
        }, "output"_a, "min_rt"_a, "max_rt"_a, "min_mz"_a, "max_mz"_a, "ms_level"_a, "aggregation"_a = "sum",
           "Rasterize peak data into a 2D intensity matrix. Output shape is [mz_bins, rt_bins].")
        .def("__repr__", [](const OpenMS::MSExperiment& self) {
            std::ostringstream oss;
            oss << "MSExperiment(num_spectra=" << self.getNrSpectra()
                << ", num_chromatograms=" << self.getNrChromatograms() << ")";
            return oss.str();
        })
        .def("__str__", [](const OpenMS::MSExperiment& self) { return nb::cast(self).attr("__repr__")(); })
        ;
  // MSExperimentRasterAggregation enum nested under MSExperiment
  nb::enum_<OpenMS::MSExperiment::RasterAggregation>(msexperiment_class, "MSExperimentRasterAggregation")
    .value("SUM", OpenMS::MSExperiment::RasterAggregation::SUM)
    .value("MAX", OpenMS::MSExperiment::RasterAggregation::MAX);

  // -----------------------------------------------------------------------
  // IMAGING module (IonImage, MSImagingGeometry, MSImagingExperiment)
  // -----------------------------------------------------------------------
  // ABI guards for zero-copy structured array access of the Pixel struct.
  static_assert(std::is_standard_layout_v<OpenMS::MSImagingGeometry::Pixel>,
                "Pixel must be standard-layout for zero-copy struct views (member order must match dtype)");
  static_assert(sizeof(OpenMS::MSImagingGeometry::Pixel) == 16, "Pixel layout assumption: 4(x) + 4(y) + 8(spectrum_index) = 16 bytes");
  static_assert(sizeof(OpenMS::UInt) == 4, "UInt must be 4 bytes (dtype assumes uint32 for pixel coordinates)");
  static_assert(sizeof(OpenMS::Size) == 8, "Size must be 8 bytes (dtype assumes uint64 for spectrum_index)");

  // --- IonImage ---
  nb::class_<OpenMS::IonImage>(m, "IonImage", R"doc(
Dense W x H grid of ion intensities with a per-pixel mask.

Storage is row-major: index = y * W + x. Use data_view() for a zero-copy
2D numpy view of the intensity grid (shape (H, W), dtype float64), or
get_data() for an owned copy.
Pixels are masked-out by default; setIntensity marks them present.
)doc")
    .def(nb::init<>())
    .def(nb::init<OpenMS::UInt, OpenMS::UInt>(), "width"_a, "height"_a)
    .def(nb::init<const OpenMS::IonImage&>())
    .def("__copy__", [](const OpenMS::IonImage& self) { return OpenMS::IonImage(self); })
    .def(
      "__deepcopy__", [](const OpenMS::IonImage& self, nb::dict) { return OpenMS::IonImage(self); }, "memo"_a)
    .def("resize", &OpenMS::IonImage::resize, "width"_a, "height"_a, "Resize and zero-initialize; all pixels become invalid.")
    .def("getWidth", &OpenMS::IonImage::getWidth, "Image width (columns).")
    .def("getHeight", &OpenMS::IonImage::getHeight, "Image height (rows).")
    .def("hasPixel", &OpenMS::IonImage::hasPixel, "x"_a, "y"_a, "True once setIntensity has been called for (x, y).")
    .def("getIntensity", &OpenMS::IonImage::getIntensity, "x"_a, "y"_a, "Intensity at (x, y); 0.0 if never set. Raises on out-of-bounds.")
    .def("setIntensity", &OpenMS::IonImage::setIntensity, "x"_a, "y"_a, "intensity"_a, "Stores intensity at (x, y) and marks the cell valid.")
    .def("setMzRange", &OpenMS::IonImage::setMzRange, "range"_a, "Records the m/z window the image was extracted from.")
    .def("getMzRange", &OpenMS::IonImage::getMzRange, "m/z window the image was extracted from.")

    .def(
      "data_view",
      [](nb::object self_obj) -> nb::object {
        auto& self = nb::cast<OpenMS::IonImage&>(self_obj);
        auto np = nb::module_::import_("numpy");
        const size_t h = self.getHeight();
        const size_t w = self.getWidth();
        if (w == 0 || h == 0) { return np.attr("empty")(nb::make_tuple(h, w), np.attr("float64")); }
        // Zero-copy 2D view of the row-major intensity buffer (cast away const;
        // the numpy array is mutable but writes bypass mask tracking, so
        // prefer setIntensity for correctness-sensitive updates).
        double* ptr = const_cast<double*>(self.getData().data());
        size_t shape[2] = {h, w};
        auto arr = nb::ndarray<nb::numpy, double, nb::ndim<2>, nb::c_contig>(ptr, 2, shape, self_obj);
        return nb::cast(arr);
      },
      nb::rv_policy::reference_internal,
      R"doc(Zero-copy 2D numpy view (shape (H, W), dtype float64) of the intensity grid.

Writes through the view modify the underlying buffer but do NOT flip the
mask. Use setIntensity(x, y, val) when correctness of the mask matters.
For an owned copy use get_data().)doc")

    .def(
      "get_data",
      [](const OpenMS::IonImage& self) -> nb::ndarray<nb::numpy, double, nb::ndim<2>> {
        const size_t h = self.getHeight();
        const size_t w = self.getWidth();
        const size_t n = h * w;
        std::unique_ptr<double[]> buf_uptr(new double[n ? n : 1]);
        std::copy(self.getData().begin(), self.getData().end(), buf_uptr.get());
        double* buf = buf_uptr.release();  // owned by the capsule from here on
        nb::capsule owner(buf, [](void* p) noexcept { delete[] static_cast<double*>(p); });
        size_t shape[2] = {h, w};
        return nb::ndarray<nb::numpy, double, nb::ndim<2>>(buf, 2, shape, owner);
      },
      "Returns a 2D float64 numpy array (H, W) copy of the intensity grid. For a zero-copy view use data_view().")

    .def(
      "get_mask",
      [](const OpenMS::IonImage& self) {
        // std::vector<bool> is bit-packed; cannot be zero-copied. Materialize
        // a uint8 mask for downstream numpy use.
        const size_t h = self.getHeight();
        const size_t w = self.getWidth();
        const size_t n = h * w;
        uint8_t* buf = new uint8_t[n ? n : 1];
        const auto& v = self.getMask();
        for (size_t i = 0; i < n; ++i)
          buf[i] = v[i] ? 1 : 0;
        nb::capsule owner(buf, [](void* p) noexcept { delete[] static_cast<uint8_t*>(p); });
        size_t shape[2] = {h, w};
        return nb::ndarray<nb::numpy, uint8_t, nb::ndim<2>>(buf, 2, shape, owner);
      },
      "Returns a 2D uint8 numpy array (H, W) of the pixel mask (1 = present). Copy, not zero-copy.")

    .def("__repr__", [](const OpenMS::IonImage& self) {
      std::ostringstream oss;
      oss << "IonImage(width=" << self.getWidth() << ", height=" << self.getHeight() << ")";
      return oss.str();
    });


  // --- MSImagingRegion ---
  auto region_cls
    = nb::class_<OpenMS::MSImagingRegion>(m, "MSImagingRegion",
                                          R"doc(Region handling class that provides membership checks and region local indexing.
Regions are either Rectangle based and defined by their x/y minima and maxima or bitmasked with a bounding box for irregular shapes.)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::MSImagingRegion&>())
        .def("__copy__", [](const OpenMS::MSImagingRegion& self) { return OpenMS::MSImagingRegion(self); })
        .def(
          "__deepcopy__", [](const OpenMS::MSImagingRegion& self, nb::dict) { return OpenMS::MSImagingRegion(self); }, "memo"_a)
        .def_static("rectangle", &OpenMS::MSImagingRegion::rectangle, "id"_a, "name"_a, "min_x"_a, "min_y"_a, "max_x"_a, "max_y"_a)
        // introduce overloads for numpy list, 1d np array and 2d np array
        .def_static("fromMask", &OpenMS::MSImagingRegion::fromMask, "id"_a, "name"_a, "origin_x"_a, "origin_y"_a, "width"_a, "height"_a, "mask"_a)
        .def_static( //1d np array
          "fromMask",
          [](OpenMS::Size id, const std::string& name, OpenMS::UInt origin_x, OpenMS::UInt origin_y, OpenMS::UInt width, OpenMS::UInt height,
             nb::ndarray<bool, nb::ndim<1>, nb::c_contig> mask_arr) {
            std::vector<bool> mask(mask_arr.size());
            const bool* ptr = mask_arr.data();
            for (size_t i = 0; i < mask_arr.size(); ++i)
            {
              mask[i] = ptr[i];
            }
            return OpenMS::MSImagingRegion::fromMask(id, name, origin_x, origin_y, width, height, std::move(mask));
          },
          "id"_a, "name"_a, "origin_x"_a, "origin_y"_a, "width"_a, "height"_a, "mask"_a,
          "Create a region from a 1D boolean mask array (row-major, size = width * height).")
        .def_static( //2d np array, height / width are inferred!
          "fromMask",
          [](OpenMS::Size id, const std::string& name, OpenMS::UInt origin_x, OpenMS::UInt origin_y,
             nb::ndarray<bool, nb::ndim<2>, nb::c_contig> mask_arr) {
            const OpenMS::UInt height = static_cast<OpenMS::UInt>(mask_arr.shape(0)); // rows
            const OpenMS::UInt width = static_cast<OpenMS::UInt>(mask_arr.shape(1));  // cols
            std::vector<bool> mask(mask_arr.size());
            const bool* ptr = mask_arr.data();
            for (size_t i = 0; i < mask_arr.size(); ++i)
            {
              mask[i] = ptr[i];
            }
            return OpenMS::MSImagingRegion::fromMask(id, name, origin_x, origin_y, width, height, std::move(mask));
          },
          "id"_a, "name"_a, "origin_x"_a, "origin_y"_a, "mask"_a,
          "Create a region from a 2D (height, width) boolean numpy array; width/height are taken from the shape.")
        .def("contains", &OpenMS::MSImagingRegion::contains, "x"_a, "y"_a)
        .def("intersects", &OpenMS::MSImagingRegion::intersects, "other"_a)
        .def("getId", &OpenMS::MSImagingRegion::getId)
        .def("getName", &OpenMS::MSImagingRegion::getName)
        .def("getShape", &OpenMS::MSImagingRegion::getShape)
        .def("getMinX", &OpenMS::MSImagingRegion::getMinX)
        .def("getMinY", &OpenMS::MSImagingRegion::getMinY)
        .def("getMaxX", &OpenMS::MSImagingRegion::getMaxX)
        .def("getMaxY", &OpenMS::MSImagingRegion::getMaxY)
        .def("getBBoxWidth", &OpenMS::MSImagingRegion::getBBoxWidth)
        .def("getBBoxHeight", &OpenMS::MSImagingRegion::getBBoxHeight)
        .def("area", &OpenMS::MSImagingRegion::area)
        .def(
          "get_mask",
          [](const OpenMS::MSImagingRegion& self) {
            const size_t h = self.getBBoxHeight();
            const size_t w = self.getBBoxWidth();
            const size_t n = h * w;
            uint8_t* buf = new uint8_t[n ? n : 1];
            if (self.getShape() == OpenMS::MSImagingRegion::Shape::Rectangle)
            {
              // mask for rectangle is empty -> fill buffer with 1s
              std::fill_n(buf, n, static_cast<uint8_t>(1));
            }
            else
            {
              const auto& v = self.getMask();
              for (size_t i = 0; i < n; ++i)
                buf[i] = v[i] ? 1 : 0;
            }
            nb::capsule owner(buf, [](void* p) noexcept { delete[] static_cast<uint8_t*>(p); });
            size_t shape[2] = {h, w};
            return nb::ndarray<nb::numpy, uint8_t, nb::ndim<2>>(buf, 2, shape, owner);
          },
          "Returns a 2D uint8 numpy array (bbox_h, bbox_w); 1 = inside region.")
        .def("__repr__", [](const OpenMS::MSImagingRegion& self) {
          std::ostringstream oss;
          oss << "MSImagingRegion(id=" << self.getId() << ", name=" << self.getName() << ")";
          return oss.str();
        });
  nb::enum_<OpenMS::MSImagingRegion::Shape>(region_cls, "Shape")
    .value("Rectangle", OpenMS::MSImagingRegion::Shape::Rectangle)
    .value("Mask", OpenMS::MSImagingRegion::Shape::Mask);
  // --- positions returned to Python: named tuples, created once ---
  auto collections = nb::module_::import_("collections");
  nb::object pixel_coord_type = collections.attr("namedtuple")("PixelCoord", nb::make_tuple("x", "y"), "module"_a = m.attr("__name__"));
  nb::object file_coord_type = collections.attr("namedtuple")("FileCoord", nb::make_tuple("x", "y", "z"), "module"_a = m.attr("__name__"));
  m.attr("PixelCoord") = pixel_coord_type;
  m.attr("FileCoord") = file_coord_type;

  // --- RasterStamp ---
  nb::class_<OpenMS::RasterStamp>(m, "RasterStamp", "The raster a geometry describes: width, height, file origin and z plane. Compared with ==.")
    .def_ro("width", &OpenMS::RasterStamp::width)
    .def_ro("height", &OpenMS::RasterStamp::height)
    .def_ro("origin_x", &OpenMS::RasterStamp::origin_x)
    .def_ro("origin_y", &OpenMS::RasterStamp::origin_y)
    .def_ro("z", &OpenMS::RasterStamp::z)
    .def("__eq__", [](const OpenMS::RasterStamp& self, const OpenMS::RasterStamp& other) { return self == other; }, nb::is_operator())
    .def("__hash__", [](const OpenMS::RasterStamp& self) { return nb::hash(nb::make_tuple(self.width, self.height, self.origin_x, self.origin_y, self.z)); });

  // --- MSImagingGeometry ---
  auto geom_cls
    = nb::class_<OpenMS::MSImagingGeometry>(m, "MSImagingGeometry", R"doc(
Pixel grid metadata and (x, y) -> spectrum_index lookup for MSI data.

Coordinates are zero-based. Use pixels_struct() for a zero-copy
structured numpy view of all pixels at once.
)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::MSImagingGeometry&>())
        .def("__copy__", [](const OpenMS::MSImagingGeometry& self) { return OpenMS::MSImagingGeometry(self); })
        .def(
          "__deepcopy__", [](const OpenMS::MSImagingGeometry& self, nb::dict) { return OpenMS::MSImagingGeometry(self); }, "memo"_a)
        .def("setDimensions", &OpenMS::MSImagingGeometry::setDimensions, "width"_a, "height"_a)
        .def("getWidth", &OpenMS::MSImagingGeometry::getWidth)
        .def("getHeight", &OpenMS::MSImagingGeometry::getHeight)
        .def("setPixelSize", &OpenMS::MSImagingGeometry::setPixelSize,
             "x"_a, "y"_a, "unit"_a)
        .def("getPixelSizeX", &OpenMS::MSImagingGeometry::getPixelSizeX)
        .def("getPixelSizeY", &OpenMS::MSImagingGeometry::getPixelSizeY)
        .def("getPixelSizeUnit", &OpenMS::MSImagingGeometry::getPixelSizeUnit)
        .def("addPixel", &OpenMS::MSImagingGeometry::addPixel, "x"_a, "y"_a, "spectrum_index"_a, "Adds a pixel at (x, y) bound to spectrum_index.")
        .def("hasPixel", &OpenMS::MSImagingGeometry::hasPixel, "x"_a, "y"_a)
        .def("getSpectrumIndex", &OpenMS::MSImagingGeometry::getSpectrumIndex, "x"_a, "y"_a)
        .def("getNumberOfPixels", &OpenMS::MSImagingGeometry::getNumberOfPixels)
        .def("clear", &OpenMS::MSImagingGeometry::clear)
        .def_static(
          "fromPixels",
          [](nb::handle x_obj, nb::handle y_obj, nb::handle spectrum_index_obj,
             std::optional<std::tuple<double, double, std::string>> pixel_size,
             std::optional<OpenMS::UInt> width, std::optional<OpenMS::UInt> height,
             std::tuple<OpenMS::Int, OpenMS::Int, OpenMS::Int> file_origin) {
            // only integer arrays: a float or bool array would otherwise be truncated silently
            auto np = nb::module_::import_("numpy");
            auto as_int64 = [&np](nb::handle a, const char* name) -> nb::object {
              const nb::object dtype = nb::getattr(a, "dtype", nb::none());
              const std::string kind = dtype.is_none() ? std::string() : nb::cast<std::string>(dtype.attr("kind"));
              if (kind != "i" && kind != "u")
              {
                const std::string got = dtype.is_none() ? "type " + nb::cast<std::string>(nb::type_name(a.type())) : "dtype " + nb::cast<std::string>(nb::str(dtype));
                throw nb::type_error((std::string(name) + " must be an integer array, got " + got).c_str());
              }
              nb::object arr = np.attr("ascontiguousarray")(a, "dtype"_a = np.attr("int64"));
              if (nb::cast<int>(arr.attr("ndim")) != 1) throw nb::type_error((std::string(name) + " must be a 1-D array").c_str());
              return arr;
            };
            using Int64Array = nb::ndarray<const int64_t, nb::ndim<1>, nb::c_contig>;
            const nb::object x_arr = as_int64(x_obj, "x");
            const nb::object y_arr = as_int64(y_obj, "y");
            const nb::object k_arr = as_int64(spectrum_index_obj, "spectrum_index");
            const Int64Array x = nb::cast<Int64Array>(x_arr, false);
            const Int64Array y = nb::cast<Int64Array>(y_arr, false);
            const Int64Array spectrum_index = nb::cast<Int64Array>(k_arr, false);
            const size_t n = x.shape(0);
            if (y.shape(0) != n || spectrum_index.shape(0) != n)
            {
              throw nb::value_error("x, y and spectrum_index must have equal length");
            }
            std::vector<OpenMS::MSImagingGeometry::Pixel> pixels(n);
            for (size_t i = 0; i < n; ++i)
            {
              const int64_t px = x.data()[i];
              const int64_t py = y.data()[i];
              const int64_t k = spectrum_index.data()[i];
              if (px < 0 || py < 0 || px > std::numeric_limits<OpenMS::UInt>::max() || py > std::numeric_limits<OpenMS::UInt>::max())
              {
                throw nb::value_error("x and y must be in [0, 2**32)");
              }
              if (k < 0) throw nb::value_error("spectrum_index must be non-negative");
              pixels[i] = {static_cast<OpenMS::UInt>(px), static_cast<OpenMS::UInt>(py), static_cast<OpenMS::Size>(k)};
            }
            OpenMS::PixelSize size;
            if (pixel_size) size = {std::get<0>(*pixel_size), std::get<1>(*pixel_size), std::get<2>(*pixel_size)};
            std::optional<OpenMS::PixelCoord> raster;
            if (width.has_value() != height.has_value()) throw nb::value_error("give both width and height, or neither");
            if (width) raster = OpenMS::PixelCoord {*width, *height};
            return OpenMS::MSImagingGeometry::fromPixels(pixels, size, raster,
                                                         {std::get<0>(file_origin), std::get<1>(file_origin), std::get<2>(file_origin)});
          },
          "x"_a, "y"_a, "spectrum_index"_a, nb::kw_only(), "pixel_size"_a = nb::none(), "width"_a = nb::none(), "height"_a = nb::none(),
          "file_origin"_a = nb::make_tuple(1, 1, 1),
          "Builds a geometry from three integer arrays of equal length: pixel x, pixel y and spectrum index. pixel_size is a tuple "
          "(x, y, unit), width and height the raster size, given both or neither; without them the raster is the bounding box from (0, 0). file_origin is the "
          "file coordinate (x, y, z) of pixel (0, 0). Raises on a duplicate pixel, a pixel outside the raster, or two pixels with one spectrum. "
          "A raster whose last cell would have a file coordinate above the largest 32-bit integer (2**31 - 1) is rejected; "
          "such an OpenMS error reaches Python as RuntimeError.")
        .def("withPixelSize", &OpenMS::MSImagingGeometry::withPixelSize, "x"_a, "y"_a, "unit"_a, "Returns a copy with another pixel size.")
        .def(
          "find",
          [](const OpenMS::MSImagingGeometry& self, int64_t x, int64_t y) -> std::optional<OpenMS::Size> {
            if (x < 0 || y < 0 || x > std::numeric_limits<OpenMS::UInt>::max() || y > std::numeric_limits<OpenMS::UInt>::max()) return std::nullopt;
            const auto k = self.find({static_cast<OpenMS::UInt>(x), static_cast<OpenMS::UInt>(y)});
            if (! k) return std::nullopt;
            return k->value();
          },
          nb::kw_only(), "x"_a, "y"_a, "Spectrum index acquired at pixel (x, y), or None for an empty cell or one outside the raster.")
        .def(
          "getPixelOfSpectrum",
          [pixel_coord_type](const OpenMS::MSImagingGeometry& self, OpenMS::Size i) -> nb::object {
            const auto p = self.getPixelOfSpectrum(OpenMS::SpectrumIndex(i));
            if (! p) return nb::none();
            return pixel_coord_type(p->x, p->y);
          },
          "i"_a, "Pixel of spectrum i as a named tuple (x, y), or None if the spectrum has no pixel.")
        .def(
          "toPixel",
          [pixel_coord_type](const OpenMS::MSImagingGeometry& self, OpenMS::Int x, OpenMS::Int y, OpenMS::Int z) -> nb::object {
            const auto p = self.toPixel({x, y, z});
            if (! p) return nb::none();
            return pixel_coord_type(p->x, p->y);
          },
          nb::kw_only(), "x"_a, "y"_a, "z"_a,
          "Pixel of the file coordinate (x, y, z) as a named tuple (x, y), or None outside the raster or the z plane.")
        .def(
          "toFile",
          [file_coord_type](const OpenMS::MSImagingGeometry& self, OpenMS::UInt x, OpenMS::UInt y) -> nb::object {
            if (x >= self.getWidth() || y >= self.getHeight())
            {
              throw nb::index_error(("pixel (" + std::to_string(x) + ", " + std::to_string(y) + ") is outside the raster of size "
                                     + std::to_string(self.getWidth()) + " x " + std::to_string(self.getHeight()))
                                      .c_str());
            }
            const auto f = self.toFile({x, y});
            return file_coord_type(f.x, f.y, f.z);
          },
          nb::kw_only(), "x"_a, "y"_a,
          "File coordinate of pixel (x, y) as a named tuple (x, y, z). Raises IndexError if the pixel is outside the raster.")
        .def("getRasterStamp", &OpenMS::MSImagingGeometry::getRasterStamp, "Width, height, file origin and z plane of the raster.")

        .def(
          "pixels_struct",
          [](nb::object self_obj) -> nb::object {
            auto& self = nb::cast<OpenMS::MSImagingGeometry&>(self_obj);
            const auto& pixels = self.getPixels();
            const size_t n = pixels.size();
            auto np = nb::module_::import_("numpy");
            nb::dict dtype_dict;
            dtype_dict["names"] = nb::make_tuple("x", "y", "spectrum_index");
            dtype_dict["formats"] = nb::make_tuple(np.attr("uint32"), np.attr("uint32"), np.attr("uint64"));
            dtype_dict["offsets"] = nb::make_tuple(offsetof(OpenMS::MSImagingGeometry::Pixel, x), offsetof(OpenMS::MSImagingGeometry::Pixel, y),
                                                   offsetof(OpenMS::MSImagingGeometry::Pixel, spectrum_index));
            dtype_dict["itemsize"] = sizeof(OpenMS::MSImagingGeometry::Pixel);
            auto py_dtype = np.attr("dtype")(dtype_dict);
            if (n == 0) return np.attr("empty")(0, py_dtype);
            uint8_t* data_ptr = reinterpret_cast<uint8_t*>(const_cast<OpenMS::MSImagingGeometry::Pixel*>(pixels.data()));
            size_t byte_shape[1] = {n * sizeof(OpenMS::MSImagingGeometry::Pixel)};
            auto raw = nb::ndarray<nb::numpy, uint8_t, nb::c_contig>(data_ptr, 1, byte_shape, self_obj);
            return np.attr("frombuffer")(raw, py_dtype);
          },
          nb::rv_policy::reference_internal, "Zero-copy structured numpy array with fields 'x' (uint32), 'y' (uint32), 'spectrum_index' (uint64).")

        .def("__len__", &OpenMS::MSImagingGeometry::getNumberOfPixels)
        .def("__repr__",
             [](const OpenMS::MSImagingGeometry& self) {
               std::ostringstream oss;
               oss << "MSImagingGeometry(width=" << self.getWidth() << ", height=" << self.getHeight() << ", num_pixels=" << self.getNumberOfPixels()
                   << ")";
               return oss.str();
             })
        .def("addRegion", &OpenMS::MSImagingGeometry::addRegion, "region"_a)
        .def("removeRegion", &OpenMS::MSImagingGeometry::removeRegion, "id"_a)
        .def("getRegions", &OpenMS::MSImagingGeometry::getRegions)
        .def("getRegion", &OpenMS::MSImagingGeometry::getRegion, "id"_a)
        .def("getNumberOfRegions", &OpenMS::MSImagingGeometry::getNumberOfRegions)
        .def("regionOf", &OpenMS::MSImagingGeometry::regionOf, "x"_a, "y"_a)
        .def("getRegionPixels", &OpenMS::MSImagingGeometry::getRegionPixels, "id"_a)
        .def("getRegionSpectrumIndices", &OpenMS::MSImagingGeometry::getRegionSpectrumIndices, "id"_a)
        .def("clearRegions", &OpenMS::MSImagingGeometry::clearRegions)
        .def_ro_static("NO_REGION", &OpenMS::MSImagingGeometry::NO_REGION);

  // --- MSImagingExperiment ---
  nb::class_<OpenMS::MSImagingExperiment>(m, "MSImagingExperiment", R"doc(
In-memory model for a 2D imaging mass spectrometry dataset.

Owns an MSExperiment (spectra) and an MSImagingGeometry (pixel grid +
pixel -> spectrum index mapping). Provides pixel-based spectrum access
and a simple sum-based ion image extraction.

A container of pixels: len(), mie[i], iteration and spectrum_view(i) index
the geometry's pixels, not the spectra. A pixel index differs from a spectrum
index whenever the geometry skips or reorders spectra; for spectrum index k
(e.g. from getRegionSpectrumIndices()) use experiment_view()[k].

An experiment without a geometry, e.g. straight after MSImagingExperiment(exp),
has no pixels: len() is 0, it is falsy and iterates nothing although it may
hold spectra; check getNumberOfSpectra() for those.
)doc")
    .def(nb::init<>())
    .def(nb::init<OpenMS::MSExperiment>(), "exp"_a, "Wrap an MSExperiment with an empty geometry.")
    .def(nb::init<OpenMS::MSExperiment, OpenMS::MSImagingGeometry>(), "exp"_a, "geometry"_a,
         "Spectra and their geometry together. Raises if a spectrum index of the geometry is not below the number of spectra.")
    .def(nb::init<const OpenMS::MSImagingExperiment&>())
    .def("__copy__", [](const OpenMS::MSImagingExperiment& self) { return OpenMS::MSImagingExperiment(self); })
    .def(
      "__deepcopy__", [](const OpenMS::MSImagingExperiment& self, nb::dict) { return OpenMS::MSImagingExperiment(self); }, "memo"_a)
    .def(
      "getMSExperiment", [](const OpenMS::MSImagingExperiment& self) -> OpenMS::MSExperiment { return self.getMSExperiment(); },
      "Returns a copy of the owned MSExperiment")
    .def("setMSExperiment", &OpenMS::MSImagingExperiment::setMSExperiment, "exp"_a, "Replaces the owned MSExperiment without touching the geometry.")
    .def(
      "getGeometry", [](const OpenMS::MSImagingExperiment& self) -> OpenMS::MSImagingGeometry { return self.getGeometry(); },
      "Returns a copy of the imaging geometry")
    .def("setGeometry", &OpenMS::MSImagingExperiment::setGeometry, "geom"_a)
    .def(
      "experiment_view", [](OpenMS::MSImagingExperiment& self) -> OpenMS::MSExperiment& { return self.getMSExperiment(); },
      nb::rv_policy::reference_internal,
      "Returns a live view of the owned MSExperiment. Edits through it are visible immediately, and the parent object is kept alive "
      "automatically. setMSExperiment() replaces its contents, which invalidates spectrum views taken through it. For an owned copy use getMSExperiment().")
    .def(
      "geometry_view", [](OpenMS::MSImagingExperiment& self) -> OpenMS::MSImagingGeometry& { return self.getGeometry(); },
      nb::rv_policy::reference_internal,
      "Returns a live view of the owned imaging geometry, e.g. mie.geometry_view().addRegion(region). Edits through it are visible "
      "immediately, and the parent object is kept alive automatically. For an owned copy use getGeometry().")
    .def("getNumberOfPixels", &OpenMS::MSImagingExperiment::getNumberOfPixels)
    .def("getNumberOfSpectra", &OpenMS::MSImagingExperiment::getNumberOfSpectra)
    .def("hasPixel", &OpenMS::MSImagingExperiment::hasPixel, "x"_a, "y"_a)
    .def("__iter__", [](nb::object self) -> pyopenms_iter::IndexValueIterator<OpenMS::MSImagingExperiment> {
        return pyopenms_iter::make_index_value_iterator<OpenMS::MSImagingExperiment>(self);
      })
    .def("__len__", [](const OpenMS::MSImagingExperiment& self) -> size_t { return self.size(); },
      "Number of pixels in the geometry; 0 (and falsy) without a geometry even if spectra are loaded. getNumberOfSpectra() counts the spectra")
    .def("__getitem__", [](const OpenMS::MSImagingExperiment& self, Py_ssize_t i) -> OpenMS::MSSpectrum {
        const Py_ssize_t n = static_cast<Py_ssize_t>(self.size());
        if (i < 0) i += n;
        if (i < 0 || i >= n) throw nb::index_error();
        return self[static_cast<size_t>(i)];  // by value: element access yields an owned copy
      }, "i"_a, "Returns a copy of the spectrum of the i-th pixel (geometry pixel order; negative i counts from the end)")
    .def("__setitem__", [](OpenMS::MSImagingExperiment& self, Py_ssize_t i, const OpenMS::MSSpectrum& val) -> void {
        const Py_ssize_t n = static_cast<Py_ssize_t>(self.size());
        if (i < 0) i += n;
        if (i < 0 || i >= n) throw nb::index_error();
        self[static_cast<size_t>(i)] = val;
      }, "i"_a, "val"_a, "Sets the spectrum of the i-th pixel (geometry pixel order; negative i counts from the end)")
    .def("spectrum_view", [](OpenMS::MSImagingExperiment& self, Py_ssize_t i) -> OpenMS::MSSpectrum& {
        const Py_ssize_t n = static_cast<Py_ssize_t>(self.size());
        if (i < 0) i += n;
        if (i < 0 || i >= n) throw nb::index_error();
        return self[static_cast<size_t>(i)];
      }, nb::rv_policy::reference_internal, "i"_a,
      "Returns a live view of the spectrum of the i-th pixel (geometry pixel order; negative i counts from the end). The view aliases this object's storage: edits through it are visible immediately, and it stays valid only until the spectrum list is resized or reordered (setMSExperiment and add/set/sort operations through experiment_view() invalidate it). The parent object is kept alive automatically. For an owned, hazard-free copy use mie[i].")
    .def("spectrum_view", [](OpenMS::MSImagingExperiment& self, OpenMS::UInt x, OpenMS::UInt y) -> OpenMS::MSSpectrum& {
        return self.getSpectrum(x, y);  // throws for a pixel not in the geometry
      }, nb::rv_policy::reference_internal, "x"_a, "y"_a,
      "Returns a live view of the spectrum at pixel (x, y), with the same contract as spectrum_view(i). For an owned copy use getSpectrum(x, y).")
    .def(
      "getSpectrum",
      [](const OpenMS::MSImagingExperiment& self, OpenMS::UInt x, OpenMS::UInt y) -> OpenMS::MSSpectrum {
        return self.getSpectrum(x, y);  // by value: element access yields an owned copy
      },
      "x"_a, "y"_a, "Returns a copy of the spectrum at pixel (x, y)")
    .def(
      "setSpectrum",
      [](OpenMS::MSImagingExperiment& self, OpenMS::UInt x, OpenMS::UInt y, const OpenMS::MSSpectrum& spectrum) {
        self.getSpectrum(x, y) = spectrum;  // write-back for the copy-returning getter; validates the pixel
      },
      "x"_a, "y"_a, "spectrum"_a, "Replaces the spectrum at pixel (x, y)")
    .def("extractIonImage", nb::overload_cast<double, double>(&OpenMS::MSImagingExperiment::extractIonImage, nb::const_), "mz"_a, "tolerance_ppm"_a)
    .def("extractIonImage", nb::overload_cast<double, double, OpenMS::Size>(&OpenMS::MSImagingExperiment::extractIonImage, nb::const_), "mz"_a,
         "tolerance_ppm"_a, "region_id"_a)
    .def("getRegionSpectrumIndices", &OpenMS::MSImagingExperiment::getRegionSpectrumIndices, "region_id"_a)
    .def("validate", &OpenMS::MSImagingExperiment::validate)
    .def("__repr__", [](const OpenMS::MSImagingExperiment& self) {
      std::ostringstream oss;
      oss << "MSImagingExperiment(num_pixels=" << self.getNumberOfPixels() << ", num_spectra=" << self.getNumberOfSpectra() << ")";
      return oss.str();
    });

} // NB_MODULE
