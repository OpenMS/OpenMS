// pyOpenMS nanobind bindings
// Domain: experiment

#include "all_casters.h"
#include "binding_utils.h"

#include <OpenMS/IMAGING/IMSImagingExperiment.h>
#include <OpenMS/IMAGING/IMSImagingReader.h>
#include <OpenMS/IMAGING/IonImage.h>
#include <OpenMS/IMAGING/IonImageExtraction.h>
#include <OpenMS/IMAGING/IonImageStack.h>
#include <OpenMS/IMAGING/MSImagingExperiment.h>
#include <OpenMS/IMAGING/MSImagingGeometry.h>
#include <OpenMS/IMAGING/MSImagingRegion.h>
#include <OpenMS/IMAGING/MSImagingTypes.h>
#include <OpenMS/IMAGING/OnDiscMSImagingExperiment.h>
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
#include <cstdint>
#include <limits>
#include <sstream>
#include <type_traits>
#include <unordered_set>

namespace nb = nanobind;
using namespace nb::literals;

namespace OpenMS::Internal
{
  // The binding's access to the geometry share of an experiment (a friend of MSImagingExperiment and OnDiscMSImagingExperiment).
  struct ImagingBindingAccess
  {
    static std::shared_ptr<const MSImagingGeometry> geometry(const MSImagingExperiment& e) { return e.getGeometryPtr_(); }
    static std::shared_ptr<const MSImagingGeometry> geometry(const OnDiscMSImagingExperiment& e) { return e.getGeometryPtr_(); }
  };
} // namespace OpenMS::Internal

// An in-memory imaging experiment is a container of spectra by spectrum index.
template <>
struct pyopenms_iter::IndexAccess<OpenMS::MSImagingExperiment>
{
  static size_t size(OpenMS::MSImagingExperiment& e) { return e.getNrSpectra(); }
  static OpenMS::MSSpectrum at(OpenMS::MSImagingExperiment& e, size_t i) { return e.getSpectrum(OpenMS::SpectrumIndex(i)); }
};

namespace
{
  // Runs f with the interpreter lock released if ReleaseGil is set: the methods shared by the imaging
  // experiment classes are bound once and instantiated per class (held in memory, released on disc).
  template <bool ReleaseGil, typename F>
  decltype(auto) callWithGil(F&& f)
  {
    if constexpr (ReleaseGil)
    {
      nb::gil_scoped_release release;
      return f();
    }
    else
    {
      return f();
    }
  }

  // Runs f with the interpreter lock released if experiment is on disc (immutable) and held if it is in memory (editable, also
  // through a view): the free functions of the imaging interface take either class.
  template <typename F>
  decltype(auto) callWithGilFor(const OpenMS::IMSImagingExperiment& experiment, F&& f)
  {
    if (dynamic_cast<const OpenMS::OnDiscMSImagingExperiment*>(&experiment) != nullptr) return callWithGil<true>(f);
    return callWithGil<false>(f);
  }

  // A 1-D, C-contiguous and aligned int64 NumPy array from an integer sequence or array. A list is converted with NumPy first; a float,
  // bool or object array is rejected, since casting would truncate it silently. An empty sequence is accepted.
  nb::object asInt64Array(nb::handle a, const char* name)
  {
    auto np = nb::module_::import_("numpy");
    // a generator or a set is not a sequence; numpy.asarray would make it a 0-d object array
    if (! PySequence_Check(a.ptr()))
    {
      throw nb::type_error((std::string(name) + " must be a sequence of integers (a list, tuple, range or NumPy integer array), got "
                            + nb::cast<std::string>(nb::type_name(a.type())))
                             .c_str());
    }
    const nb::object arr = np.attr("asarray")(a);
    const std::string kind = nb::cast<std::string>(arr.attr("dtype").attr("kind"));
    const size_t size = nb::cast<size_t>(arr.attr("size"));
    if (kind != "i" && kind != "u" && size != 0)
    {
      throw nb::type_error((std::string(name) + " must be integers, got dtype " + nb::cast<std::string>(arr.attr("dtype").attr("name"))).c_str());
    }
    if (nb::cast<int>(arr.attr("ndim")) != 1) throw nb::type_error((std::string(name) + " must be one-dimensional").c_str());
    if (kind == "u" && size != 0 && nb::cast<uint64_t>(arr.attr("max")()) > static_cast<uint64_t>(std::numeric_limits<int64_t>::max()))
    {
      throw nb::value_error((std::string(name) + " has a value above 2**63 - 1").c_str());
    }
    return np.attr("require")(arr, "dtype"_a = np.attr("int64"), "requirements"_a = "CA");
  }

  using Int64Array = nb::ndarray<const int64_t, nb::ndim<1>, nb::c_contig>;

  // Spectrum indices from an integer sequence, each checked against n (IndexError); a negative index is not counted from the end.
  std::vector<OpenMS::SpectrumIndex> asSpectrumIndices(nb::handle a, OpenMS::Size n)
  {
    const nb::object arr = asInt64Array(a, "indices");
    const Int64Array values = nb::cast<Int64Array>(arr, false);
    std::vector<OpenMS::SpectrumIndex> out;
    out.reserve(values.shape(0));
    for (size_t i = 0; i < values.shape(0); ++i)
    {
      const int64_t k = values.data()[i];
      if (k < 0) throw nb::index_error(("spectrum index " + std::to_string(k) + " is negative").c_str());
      if (static_cast<uint64_t>(k) >= n)
      {
        throw nb::index_error(("spectrum index " + std::to_string(k) + " is not below the number of spectra " + std::to_string(n)).c_str());
      }
      out.emplace_back(static_cast<OpenMS::Size>(k));
    }
    return out;
  }

  // A spectrum index (also in square brackets): the position in the file, so a negative index is not counted from the end.
  OpenMS::SpectrumIndex checkedIndex(int64_t i, OpenMS::Size n)
  {
    if (i < 0 || static_cast<uint64_t>(i) >= n)
    {
      throw nb::index_error(("spectrum index " + std::to_string(i) + " is not in [0, " + std::to_string(n) + ")").c_str());
    }
    return OpenMS::SpectrumIndex(static_cast<OpenMS::Size>(i));
  }

  // A cell (x, y) of a width x height grid (a raster or an image) from Python integers; IndexError outside it, also for a negative value.
  OpenMS::PixelCoord checkedXY(int64_t x, int64_t y, OpenMS::UInt width, OpenMS::UInt height, const char* what)
  {
    if (x < 0 || y < 0 || static_cast<uint64_t>(x) >= width || static_cast<uint64_t>(y) >= height)
    {
      throw nb::index_error(("pixel (x=" + std::to_string(x) + ", y=" + std::to_string(y) + ") is outside the " + what + " of width "
                             + std::to_string(width) + " and height " + std::to_string(height))
                              .c_str());
    }
    return {static_cast<OpenMS::UInt>(x), static_cast<OpenMS::UInt>(y)};
  }

  // A raster cell from Python integers; IndexError outside the raster.
  OpenMS::PixelCoord checkedCell(const OpenMS::MSImagingGeometry& g, int64_t x, int64_t y)
  {
    return checkedXY(x, y, g.getWidth(), g.getHeight(), "raster");
  }

  // True if (x, y) can be a cell, i.e. both are in [0, 2**32); a lookup answers False/None for any other value.
  bool isUIntCell(int64_t x, int64_t y)
  {
    constexpr int64_t max = std::numeric_limits<OpenMS::UInt>::max();
    return x >= 0 && y >= 0 && x <= max && y <= max;
  }

  // A C-contiguous and aligned NumPy array of the argument for IonImage.fromData and MSImagingRegion.fromMask, without a dtype conversion that could
  // change values: a mask must have dtype bool; values must have a floating-point dtype of at most 64 bits (float16, float32, float64),
  // which float64 represents exactly. TypeError for another dtype or for an argument that is not a NumPy array.
  nb::object asCheckedArray(nb::handle a, const char* name, bool floating)
  {
    auto np = nb::module_::import_("numpy");
    if (! nb::isinstance(a, np.attr("ndarray")))
    {
      throw nb::type_error((std::string(name) + " must be a NumPy array, got " + nb::cast<std::string>(nb::type_name(a.type()))).c_str());
    }
    const nb::object arr = nb::borrow(a);
    const nb::object dtype = arr.attr("dtype");
    const std::string kind = nb::cast<std::string>(dtype.attr("kind"));
    const bool ok = floating ? (kind == "f" && nb::cast<size_t>(dtype.attr("itemsize")) <= 8) : kind == "b";
    if (! ok)
    {
      throw nb::type_error((std::string(name) + (floating ? " must have dtype float64, float32 or float16" : " must have dtype bool") + ", got dtype "
                            + nb::cast<std::string>(dtype.attr("name")))
                             .c_str());
    }
    return np.attr("require")(arr, "dtype"_a = floating ? np.attr("float64") : np.attr("bool_"), "requirements"_a = "CA");
  }

  // One integer of exp[y, x]; TypeError for a non-integer, IndexError for a value outside the int64 range.
  int64_t bracketInt(nb::handle h)
  {
    if (! PyIndex_Check(h.ptr())) throw nb::type_error("square brackets take two integers [y, x], not slices or other types");
    const nb::object i = nb::steal(PyNumber_Index(h.ptr()));
    if (! i.is_valid()) throw nb::python_error();
    int overflow = 0;
    const long long v = PyLong_AsLongLongAndOverflow(i.ptr(), &overflow);
    if (overflow != 0) throw nb::index_error("pixel position out of range");
    return static_cast<int64_t>(v);
  }

  // The cell of exp[y, x]: two integers in array order. The named tuple PixelCoord is (x, y) and is rejected. Both integers are
  // converted before the geometry is taken, because __index__ runs Python code, which can replace the experiment's geometry.
  OpenMS::PixelCoord bracketCell(const OpenMS::IMSImagingExperiment& experiment, const nb::tuple& pos, nb::handle pixel_coord_type)
  {
    if (PyObject_IsInstance(pos.ptr(), pixel_coord_type.ptr()) == 1)
    {
      throw nb::type_error("square brackets take [y, x], but a PixelCoord is (x, y); use exp[p.y, p.x] or exp.getSpectrum(x=p.x, y=p.y)");
    }
    if (pos.size() != 2) throw nb::type_error("square brackets take one spectrum index or two integers [y, x]");
    const int64_t x = bracketInt(pos[1]);
    const int64_t y = bracketInt(pos[0]);
    return checkedCell(experiment.getGeometry(), x, y);
  }

  void resourceWarning(const std::string& message)
  {
    if (PyErr_WarnEx(PyExc_ResourceWarning, message.c_str(), 1) < 0) throw nb::python_error();
  }

  constexpr OpenMS::Size FOUR_GIB = OpenMS::Size(1) << 32;

  constexpr const char* GET_PEAKS_CHANGED = "get_peaks: a listed spectrum has a different number of peaks than when the result was "
                                            "sized (the ResourceWarning handler changed it); call get_peaks again";

  // Warns before an extraction whose stack (n images of h x w doubles plus an h x w bool mask) is larger than 4 GiB.
  void warnLargeStack(const OpenMS::IMSImagingExperiment& experiment, OpenMS::Size n_windows)
  {
    const OpenMS::MSImagingGeometry& g = experiment.getGeometry();
    const OpenMS::Size cells = static_cast<OpenMS::Size>(g.getWidth()) * static_cast<OpenMS::Size>(g.getHeight()); // < 2**64
    const OpenMS::Size bytes_per_cell = 8 * n_windows + 1; // n_windows < 2**59 (a vector of 32-byte windows), so no wrap
    if (cells > FOUR_GIB / bytes_per_cell) // cells * bytes_per_cell > 2**32, without forming the product
    {
      resourceWarning("extractIonImages: the image stack is larger than 4 GiB (" + std::to_string(n_windows) + " images of "
                      + std::to_string(g.getWidth()) + " x " + std::to_string(g.getHeight()) + " doubles)");
    }
  }

  // A 1-D NumPy array that owns a vector.
  template <typename T>
  nb::ndarray<nb::numpy, T, nb::ndim<1>> ownedArray(std::unique_ptr<std::vector<T>> v)
  {
    if (v->capacity() == 0) v->reserve(1); // a non-null data pointer also for an empty array
    size_t shape[1] = {v->size()};
    T* data = v->data();
    nb::capsule owner(v.get(), [](void* p) noexcept { delete static_cast<std::vector<T>*>(p); });
    v.release();
    return nb::ndarray<nb::numpy, T, nb::ndim<1>>(data, 1, shape, owner);
  }

  // iter_spectra of the in-memory class: index-based copies without a cursor; keeps the experiment alive.
  struct ImagingSpectraIter
  {
    nb::object owner;
    OpenMS::MSImagingExperiment* experiment = nullptr;
    std::vector<OpenMS::SpectrumIndex> indices;
    bool all = false;
    size_t pos = 0;
  };

  // Iteration and iter_spectra of the on-disc class: copies read through a cursor of the iterator's own, opened when the iterator is
  // made. Holds the experiment, as the in-memory iterators do; the cursor also holds a share of the reader. The number of spectra and
  // the checked index list stay valid, since an on-disc experiment cannot be changed.
  struct OnDiscSpectraIter
  {
    nb::object owner;
    OpenMS::SpectrumCursor cursor;
    std::vector<OpenMS::SpectrumIndex> indices;
    bool all = false;
    bool with_index = false; // iter_spectra yields (index, spectrum), iteration yields the spectrum
    OpenMS::Size n = 0;      // number of spectra
    size_t pos = 0;
    bool busy = false; // a __next__ reads with the lock released; set and tested with the lock held, so a second thread is refused
  };

  // The methods shared by the imaging experiment classes; instantiated per class, with the
  // interpreter lock held for the in-memory class and released for an on-disc class.
  template <typename T, bool ReleaseGil>
  void defImagingExperimentShared(nb::class_<T, OpenMS::IMSImagingExperiment>& cls, nb::object pixel_coord_type)
  {
    using OpenMS::MSSpectrum;
    using OpenMS::Size;
    using OpenMS::SpectrumIndex;
    cls
      .def("__len__", [](const T& self) -> size_t { return self.getNrSpectra(); }, "Number of spectra.")
      .def(
        "__getitem__",
        [](const T& self, int64_t i) -> MSSpectrum {
          const SpectrumIndex k = checkedIndex(i, self.getNrSpectra());
          return callWithGil<ReleaseGil>([&] { return self.getSpectrum(k); });
        },
        "i"_a,
        "exp[i]: a copy of spectrum i. Raises IndexError unless 0 <= i < len(exp); a negative i is not counted from the end, "
        "since a spectrum index is the position in the file. exp[y, x]: a copy of the spectrum at pixel (x, y), or None for a "
        "cell inside the raster where nothing was acquired. Raises IndexError for a pixel outside the raster (also for a negative "
        "coordinate), TypeError for a PixelCoord named tuple, which is in (x, y) order, and RuntimeError if the pixel's spectrum "
        "index is not below the number of spectra (after spectra were removed through experiment_view()).")
      .def(
        "__getitem__",
        [pixel_coord_type](const T& self, const nb::tuple& pos) -> std::optional<MSSpectrum> {
          const OpenMS::PixelCoord p = bracketCell(self, pos, pixel_coord_type);
          return callWithGil<ReleaseGil>([&] { return self.getSpectrum(p); });
        },
        "pos"_a)
      .def(
        "getSpectrum",
        [](const T& self, int64_t i) -> MSSpectrum {
          const SpectrumIndex k = checkedIndex(i, self.getNrSpectra());
          return callWithGil<ReleaseGil>([&] { return self.getSpectrum(k); });
        },
        "i"_a,
        "getSpectrum(i): a copy of spectrum i. Raises IndexError unless 0 <= i < len(exp).\n\n"
        "``getSpectrum(*, x, y)``: a copy of the spectrum at pixel (x, y), or None for a cell inside the raster where nothing was "
        "acquired. Raises IndexError for a pixel outside the raster, also for a negative coordinate, and RuntimeError if the "
        "pixel's spectrum index is not below the number of spectra. x and y are keyword-only.")
      .def(
        "getSpectrum",
        [](const T& self, int64_t x, int64_t y) -> std::optional<MSSpectrum> {
          const OpenMS::PixelCoord p = checkedCell(self.getGeometry(), x, y);
          return callWithGil<ReleaseGil>([&] { return self.getSpectrum(p); });
        },
        nb::kw_only(), "x"_a, "y"_a)
      .def(
        "getGeometry", [](const T& self) { return OpenMS::Internal::ImagingBindingAccess::geometry(self); },
        "Returns the geometry. The returned object shares the geometry with the experiment and stays valid after setGeometry() "
        "or after the experiment is gone; a geometry cannot be changed.")
      .def(
        "getCoordinates",
        [](const T& self) -> nb::object {
          const std::vector<OpenMS::CoordinateRecord> records = callWithGil<ReleaseGil>([&] { return self.getCoordinates(); });
          struct Row
          {
            int32_t x, y, z;
            uint64_t spectrum_index;
            bool filtered;
          };
          static_assert(sizeof(OpenMS::Int) == 4);
          const size_t n = records.size();
          std::unique_ptr<Row[]> rows_uptr(new Row[n ? n : 1]);
          Row* rows = rows_uptr.get();
          nb::capsule owner(rows, [](void* p) noexcept { delete[] static_cast<Row*>(p); });
          rows_uptr.release(); // owned by the capsule from here on
          for (size_t i = 0; i < n; ++i)
          {
            rows[i] = {records[i].coord.x, records[i].coord.y, records[i].coord.z, records[i].spectrum_index.value(), records[i].filtered};
          }
          auto np = nb::module_::import_("numpy");
          nb::dict dtype_dict;
          dtype_dict["names"] = nb::make_tuple("x", "y", "z", "spectrum_index", "filtered");
          dtype_dict["formats"] = nb::make_tuple(np.attr("int32"), np.attr("int32"), np.attr("int32"), np.attr("uint64"), np.attr("bool_"));
          dtype_dict["offsets"] = nb::make_tuple(offsetof(Row, x), offsetof(Row, y), offsetof(Row, z), offsetof(Row, spectrum_index), offsetof(Row, filtered));
          dtype_dict["itemsize"] = sizeof(Row);
          size_t byte_shape[1] = {n * sizeof(Row)}; // n rows exist in memory, so the product fits
          auto raw = nb::ndarray<nb::numpy, uint8_t, nb::c_contig>(reinterpret_cast<uint8_t*>(rows), 1, byte_shape, owner);
          return np.attr("frombuffer")(raw, np.attr("dtype")(dtype_dict));
        },
        "Returns the file coordinate of every spectrum that has one, in ascending spectrum index, as a structured NumPy array "
        "(a copy) with the fields x, y, z (int32), spectrum_index (uint64) and filtered (bool; True for a spectrum emptied by a "
        "load option, which owns no pixel). The array can be shorter than len(exp). Decodes no peaks.")
      .def(
        "getSpectrumIndices",
        [](const T& self, const OpenMS::MSImagingRegion& region) -> std::vector<Size> {
          const std::vector<SpectrumIndex> ks = callWithGil<ReleaseGil>([&] { return self.getSpectrumIndices(region); });
          std::vector<Size> out(ks.size());
          for (size_t i = 0; i < ks.size(); ++i) out[i] = ks[i].value();
          return out;
        },
        "region"_a,
        "Returns the spectrum indices of the pixels inside region, as a list in ascending spectrum index. A region partly outside "
        "the raster is clipped; a region without an acquired pixel gives an empty list. Raises RuntimeError if the region carries "
        "a raster stamp (region.getRasterStamp()) that differs from this experiment's raster.")
      .def(
        "get_peaks",
        [](const T& self, nb::handle indices) -> nb::tuple {
          const std::vector<SpectrumIndex> ks = asSpectrumIndices(indices, self.getNrSpectra());
          // First pass: the size of the result, so that the warning comes before anything is allocated. In memory a read is a
          // reference to the stored spectrum, so the pass copies nothing.
          const Size max_peaks = std::vector<double>().max_size(); // below 2**61
          const Size n_peaks = callWithGil<ReleaseGil>([&] {
            OpenMS::SpectrumCursor cursor = self.openCursor(OpenMS::SpectrumContent::Peaks);
            Size n = 0;
            for (const SpectrumIndex k : ks)
            {
              const Size m = cursor.read(k).size();
              // with repeated indices the sum is not bounded by memory; stop before it wraps (as the vector would throw)
              if (m > max_peaks - n) throw std::length_error("get_peaks: the result has more peaks than an array can hold");
              n += m;
            }
            return n;
          });
          // 12 * n_peaks + 8 * (ks.size() + 1) > 2**32, without forming the sum: ks.size() < 2**60 (elements in memory)
          const Size offset_bytes = (static_cast<Size>(ks.size()) + 1) * 8;
          if (offset_bytes > FOUR_GIB || n_peaks > (FOUR_GIB - offset_bytes) / 12)
          {
            resourceWarning("get_peaks: the result is larger than 4 GiB (" + std::to_string(n_peaks) + " peaks)");
          }
          auto mz = std::make_unique<std::vector<double>>(n_peaks);
          auto intensity = std::make_unique<std::vector<float>>(n_peaks);
          auto offsets = std::make_unique<std::vector<int64_t>>(ks.size() + 1);
          callWithGil<ReleaseGil>([&] {
            OpenMS::SpectrumCursor cursor = self.openCursor(OpenMS::SpectrumContent::Peaks);
            // The ResourceWarning above runs Python code (warning filters, warnings.showwarning), which can change a spectrum of an
            // experiment in memory between the passes. Each spectrum is therefore checked against the space left before it is written.
            Size start = 0;
            for (size_t i = 0; i < ks.size(); ++i)
            {
              const MSSpectrum& s = cursor.read(ks[i]);
              if (s.size() > n_peaks - start) throw std::runtime_error(GET_PEAKS_CHANGED);
              (*offsets)[i] = static_cast<int64_t>(start); // start <= n_peaks < 2**60
              for (size_t j = 0; j < s.size(); ++j)
              {
                (*mz)[start + j] = s[j].getMZ();
                (*intensity)[start + j] = s[j].getIntensity();
              }
              start += s.size();
            }
            if (start != n_peaks) throw std::runtime_error(GET_PEAKS_CHANGED);
            (*offsets)[ks.size()] = static_cast<int64_t>(start);
          });
          return nb::make_tuple(ownedArray(std::move(mz)), ownedArray(std::move(intensity)), ownedArray(std::move(offsets)));
        },
        "indices"_a,
        "Returns the peaks of the listed spectra (an integer sequence of spectrum indices, repeats allowed) as the tuple "
        "(mz, intensity, offsets) of three flat NumPy arrays: mz (float64), intensity (float32) and offsets (int64, one entry more "
        "than the list), so that entry i of the list owns the peaks offsets[i]:offsets[i + 1]. Memory: about 12 bytes per peak "
        "plus 8 per listed spectrum. When the result would be larger than 4 GiB (2**32 bytes), the call emits a ResourceWarning "
        "before it allocates the result; there is no hard limit. Python hides ResourceWarning by default: show it with "
        "warnings.simplefilter(\"default\", ResourceWarning) or python -W default::ResourceWarning, or turn it into an exception "
        "that stops the call with warnings.simplefilter(\"error\", ResourceWarning). Raises IndexError for an index out of range "
        "(also for a negative index, which is not counted from the end), TypeError for an argument that is not a sequence of "
        "integers (a generator, for example: pass list(gen)), ValueError for an index above 2**63 - 1 (an unsigned array) and for "
        "a result with more peaks than an array can hold, and RuntimeError if a ResourceWarning handler changes the number of "
        "peaks of the result (a spectrum that is listed twice counts twice) or removes spectra so that a listed index is out of "
        "range. Other changes made by the handler, also a change of the peak counts that keeps that number, are not detected: the result holds the spectra as they "
        "are after it returns, with offsets that match them. On disc, the file must not change while it is open (see "
        "ImzMLImagingReader); a changed .ibd gives other values or a RuntimeError from the read.");
  }
} // namespace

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
  // IMAGING module (PeakWindow, IonImage, IonImageStack, MSImagingRegion, MSImagingGeometry, MSImagingExperiment)
  // -----------------------------------------------------------------------
  // ABI guards for zero-copy structured array access of the Pixel struct.
  static_assert(std::is_standard_layout_v<OpenMS::MSImagingGeometry::Pixel>,
                "Pixel must be standard-layout for zero-copy struct views (member order must match dtype)");
  static_assert(sizeof(OpenMS::MSImagingGeometry::Pixel) == 16, "Pixel layout assumption: 4(x) + 4(y) + 8(spectrum_index) = 16 bytes");
  static_assert(sizeof(OpenMS::UInt) == 4, "UInt must be 4 bytes (dtype assumes uint32 for pixel coordinates)");
  static_assert(sizeof(OpenMS::Size) == 8, "Size must be 8 bytes (dtype assumes uint64 for spectrum_index)");

  // --- PeakWindow, SpectrumContent ---
  nb::class_<OpenMS::PeakWindow>(m, "PeakWindow", R"doc(
A closed window on the m/z axis and on the ion-mobility axis.

The mobility range is unbounded by default, which selects every peak, with or
without mobility data. A bounded mobility range selects the peaks whose mobility
value lies inside it, in the unit of the spectrum's mobility array.

Two windows that share a bound both contain a peak at exactly that value; to split
a range without counting such a peak twice, start the second window at the next
representable value above the first window's upper bound (math.nextafter).
)doc")
    .def(
      "__init__",
      [](OpenMS::PeakWindow* self, double mz_lo, double mz_hi, double im_lo, double im_hi) {
        new (self) OpenMS::PeakWindow {mz_lo, mz_hi, im_lo, im_hi};
      },
      "mz_lo"_a, "mz_hi"_a, "im_lo"_a = -std::numeric_limits<double>::infinity(), "im_hi"_a = std::numeric_limits<double>::infinity(),
      "Window [mz_lo, mz_hi] x [im_lo, im_hi]. The bounds are not checked here; an extraction raises RuntimeError for a non-finite "
      "m/z bound or lo > hi on an axis.")
    .def_rw("mz_lo", &OpenMS::PeakWindow::mz_lo, "Lower m/z bound (inclusive).")
    .def_rw("mz_hi", &OpenMS::PeakWindow::mz_hi, "Upper m/z bound (inclusive).")
    .def_rw("im_lo", &OpenMS::PeakWindow::im_lo, "Lower ion-mobility bound (inclusive); -inf by default.")
    .def_rw("im_hi", &OpenMS::PeakWindow::im_hi, "Upper ion-mobility bound (inclusive); inf by default.")
    .def_static("fromPpm", &OpenMS::PeakWindow::fromPpm, "mz"_a, "tolerance_ppm"_a, "im_lo"_a = -std::numeric_limits<double>::infinity(),
                "im_hi"_a = std::numeric_limits<double>::infinity(),
                "Returns the window [mz - dm, mz + dm] with dm = (tolerance_ppm / 1e6) * mz, and the mobility range [im_lo, im_hi]. "
                "Raises RuntimeError if mz or tolerance_ppm is negative or not finite.");

  nb::enum_<OpenMS::SpectrumContent>(m, "SpectrumContent", nb::is_flag(),
                                     "What a reader of spectra needs; bit flags. Peaks: m/z and intensity. IonMobility: also the "
                                     "mobility array where a spectrum has one. Full: every array. Per-spectrum metadata is always delivered.")
    .value("Peaks", OpenMS::SpectrumContent::Peaks)
    .value("IonMobility", OpenMS::SpectrumContent::IonMobility)
    .value("Full", OpenMS::SpectrumContent::Full);

  // --- IonImage ---
  nb::class_<OpenMS::IonImage>(m, "IonImage", R"doc(
Read-only W x H image of ion intensities with a per-pixel mask and the window it was extracted with.

Storage is row-major: index = y * W + x, so the NumPy arrays have shape (H, W)
and are indexed [y, x]. data_view() and mask_view() are read-only arrays
without a copy; get_data() and get_mask() return copies. An image taken from an
IonImageStack shares the stack's memory. The mask is True at the acquired
cells. Build an image from your own data with IonImage.fromData().
)doc")
    .def(nb::init<>(), "An empty 0 x 0 image.")
    .def(nb::init<const OpenMS::IonImage&>())
    .def("__copy__", [](const OpenMS::IonImage& self) { return OpenMS::IonImage(self); }, "A copy that shares the image memory.")
    .def(
      "__deepcopy__",
      [](const OpenMS::IonImage& self, nb::dict) {
        return OpenMS::IonImage::fromData(self.getWidth(), self.getHeight(), self.getData(), self.getMask(), self.getWindow());
      },
      "memo"_a, "A copy with its own memory: one read-only image, also when the original was taken from a stack.")
    .def_static(
      "fromData",
      [](OpenMS::UInt width, OpenMS::UInt height, nb::handle values, nb::handle mask, const OpenMS::PeakWindow& window) {
        const nb::object values_arr = asCheckedArray(values, "values", true);
        const nb::object mask_arr = asCheckedArray(mask, "mask", false);
        const auto v = nb::cast<nb::ndarray<const double, nb::c_contig, nb::device::cpu>>(values_arr, false);
        const auto m = nb::cast<nb::ndarray<const bool, nb::c_contig, nb::device::cpu>>(mask_arr, false);
        // a 2-D array must be (height, width); a transposed array has the right number of elements but the wrong order
        const auto check_shape = [&](const auto& a, const char* name) {
          if (a.ndim() > 2)
          {
            throw nb::value_error((std::string(name) + " must be one-dimensional or of shape (height, width), got " + std::to_string(a.ndim())
                                   + " dimensions").c_str());
          }
          if (a.ndim() == 2 && (a.shape(0) != height || a.shape(1) != width))
          {
            throw nb::value_error((std::string(name) + " must have shape (height, width) = (" + std::to_string(height) + ", "
                                   + std::to_string(width) + "), got (" + std::to_string(a.shape(0)) + ", " + std::to_string(a.shape(1)) + ")")
                                    .c_str());
          }
        };
        check_shape(v, "values");
        check_shape(m, "mask");
        return OpenMS::IonImage::fromData(width, height, std::span<const double>(v.data(), v.size()), std::span<const bool>(m.data(), m.size()),
                                          window);
      },
      "width"_a, "height"_a, "values"_a, "mask"_a, "window"_a,
      nb::sig("def fromData(width: int, height: int, values: numpy.typing.NDArray[numpy.floating], mask: numpy.typing.NDArray[numpy.bool_], "
              "window: pyopenms._pyopenms_experiment.PeakWindow) -> pyopenms._pyopenms_experiment.IonImage"),
      "Returns a new image of width x height from a NumPy array of values and a NumPy bool array mask, each of shape (height, "
      "width) or one-dimensional with width * height elements in row-major order, and a PeakWindow. Read-only arrays are "
      "accepted; the data are copied. values must have a floating-point dtype of at most 64 bits (float64, float32 or float16), "
      "which float64 holds exactly; mask must have dtype bool. Raises TypeError for an argument that is not a NumPy array (a "
      "list, for example: pass np.asarray(...)), for values of another dtype (integer, bool, complex or a float wider than 64 "
      "bits) and for a mask of a dtype other than bool, ValueError for an array of more than two dimensions and for a "
      "two-dimensional array whose shape is not (height, width), "
      "and RuntimeError if an array does not have width * height elements.")
    .def("getWidth", &OpenMS::IonImage::getWidth, "Image width (columns).")
    .def("getHeight", &OpenMS::IonImage::getHeight, "Image height (rows).")
    .def(
      "hasPixel",
      [](const OpenMS::IonImage& self, int64_t x, int64_t y) {
        return isUIntCell(x, y) && self.hasPixel(static_cast<OpenMS::UInt>(x), static_cast<OpenMS::UInt>(y));
      },
      nb::kw_only(), "x"_a, "y"_a,
      "True if the mask entry of (x, y) is true: for an image from extractIonImage() or extractIonImages(), the cell has a pixel "
      "and, for an extraction with a region, lies inside the region; for an image from fromData(), the mask entry passed in. "
      "False for a position outside the image, also for a negative coordinate. x and y are keyword-only.")
    .def(
      "getIntensity",
      [](const OpenMS::IonImage& self, int64_t x, int64_t y) {
        const OpenMS::PixelCoord p = checkedXY(x, y, self.getWidth(), self.getHeight(), "image");
        return self.getIntensity(p.x, p.y);
      },
      nb::kw_only(), "x"_a, "y"_a,
      "Intensity at (x, y): the stored value, read without looking at the mask. An image from extractIonImage() or "
      "extractIonImages() stores 0.0 in every cell whose mask entry is false: a cell without a pixel and, for an extraction "
      "with a region, a cell outside the region. An image from fromData() stores the values passed in. hasPixel() reads the "
      "mask. Raises IndexError for a position outside the image, also for a negative coordinate. x and y are keyword-only.")
    .def("getWindow", &OpenMS::IonImage::getWindow, "Returns the PeakWindow the image was extracted with (a copy).")
    .def(
      "data_view",
      [](nb::object self_obj) -> nb::object {
        const auto& self = nb::cast<const OpenMS::IonImage&>(self_obj);
        const size_t h = self.getHeight();
        const size_t w = self.getWidth();
        if (w == 0 || h == 0)
        {
          auto np = nb::module_::import_("numpy");
          nb::object empty = np.attr("empty")(nb::make_tuple(h, w), np.attr("float64"));
          empty.attr("flags").attr("writeable") = false;
          return empty;
        }
        size_t shape[2] = {h, w};
        return nb::cast(nb::ndarray<nb::numpy, const double, nb::ndim<2>, nb::c_contig>(self.getData().data(), 2, shape, self_obj));
      },
      R"doc(Read-only 2D NumPy view (shape (H, W), dtype float64) of the intensities, without a copy.

The view keeps the image alive. It cannot be written: an image taken from a stack
shares its memory with the stack and with every other image taken from it. For a
writable copy use get_data(); to make an IonImage from changed values use
IonImage.fromData().)doc")
    .def(
      "mask_view",
      [](nb::object self_obj) -> nb::object {
        const auto& self = nb::cast<const OpenMS::IonImage&>(self_obj);
        const size_t h = self.getHeight();
        const size_t w = self.getWidth();
        if (w == 0 || h == 0)
        {
          auto np = nb::module_::import_("numpy");
          nb::object empty = np.attr("empty")(nb::make_tuple(h, w), np.attr("bool_"));
          empty.attr("flags").attr("writeable") = false;
          return empty;
        }
        size_t shape[2] = {h, w};
        return nb::cast(nb::ndarray<nb::numpy, const bool, nb::ndim<2>, nb::c_contig>(self.getMask().data(), 2, shape, self_obj));
      },
      "Read-only 2D NumPy view (shape (H, W), dtype bool) of the mask, without a copy; True at the acquired cells, so "
      "image.data_view()[image.mask_view()] selects the acquired cells. For a copy use get_mask().")
    .def(
      "get_data",
      [](const OpenMS::IonImage& self) -> nb::ndarray<nb::numpy, double, nb::ndim<2>> {
        const size_t h = self.getHeight();
        const size_t w = self.getWidth();
        const size_t n = h * w; // computed in size_t (64 bits): both factors are below 2**32
        std::unique_ptr<double[]> buf_uptr(new double[n ? n : 1]);
        std::copy(self.getData().begin(), self.getData().end(), buf_uptr.get());
        double* buf = buf_uptr.get();
        nb::capsule owner(buf, [](void* p) noexcept { delete[] static_cast<double*>(p); });
        buf_uptr.release(); // owned by the capsule from here on
        size_t shape[2] = {h, w};
        return nb::ndarray<nb::numpy, double, nb::ndim<2>>(buf, 2, shape, owner);
      },
      "Returns a 2D float64 NumPy array (H, W) copy of the intensities. For a read-only view without a copy use data_view().")
    .def(
      "get_mask",
      [](const OpenMS::IonImage& self) -> nb::ndarray<nb::numpy, bool, nb::ndim<2>> {
        const size_t h = self.getHeight();
        const size_t w = self.getWidth();
        const size_t n = h * w; // computed in size_t (64 bits)
        std::unique_ptr<bool[]> buf_uptr(new bool[n ? n : 1]);
        bool* buf = buf_uptr.get();
        std::copy(self.getMask().begin(), self.getMask().end(), buf);
        nb::capsule owner(buf, [](void* p) noexcept { delete[] static_cast<bool*>(p); });
        buf_uptr.release(); // owned by the capsule from here on
        size_t shape[2] = {h, w};
        return nb::ndarray<nb::numpy, bool, nb::ndim<2>>(buf, 2, shape, owner);
      },
      "Returns a 2D bool NumPy array (H, W) copy of the mask, True at the acquired cells. For a read-only view use mask_view().")
    .def("__repr__", [](const OpenMS::IonImage& self) {
      std::ostringstream oss;
      oss << "IonImage(width=" << self.getWidth() << ", height=" << self.getHeight() << ")";
      return oss.str();
    });

  // --- IonImageStack ---
  nb::class_<OpenMS::IonImageStack>(m, "IonImageStack", R"doc(
Ion images of one raster, returned by extractIonImages(): one block of shape (n, H, W) and one mask of shape (H, W).

The axis order is (image, y, x): data_view()[k, y, x] is the value of image k at
pixel (x, y). For per-pixel work, such as clustering pixels by their spectra,
np.moveaxis(stack.data_view(), 0, -1) gives the (H, W, n) view without a copy,
and .reshape(H * W, n) of it a (H * W, n) view with one row per pixel, also without a
copy. With more than one image and more than one pixel this view is not C-contiguous;
np.ascontiguousarray() of it then makes a contiguous copy, which is writable. The stack and its views are
read-only; image(k) is an IonImage that shares the block and keeps it alive.
)doc")
    .def("__len__", &OpenMS::IonImageStack::size, "Number of images.")
    .def("__copy__", [](const OpenMS::IonImageStack& self) { return OpenMS::IonImageStack(self); }, "A copy that shares the block.")
    .def(
      "__deepcopy__",
      [](const OpenMS::IonImageStack& self, nb::dict) {
        const std::span<const OpenMS::PeakWindow> windows = self.getWindows();
        OpenMS::IonImageStack copy(self.getWidth(), self.getHeight(), std::vector<OpenMS::PeakWindow>(windows.begin(), windows.end()));
        // The new stack is the only holder of its freshly allocated, non-const block, so filling it through the spans cannot change
        // what another holder sees. IonImageStack has no public way to fill a block outside the extraction functions.
        std::ranges::copy(self.getData(), const_cast<double*>(copy.getData().data()));
        std::ranges::copy(self.getMask(), const_cast<bool*>(copy.getMask().data()));
        return copy;
      },
      "memo"_a, "A copy with its own block.")
    .def("getWidth", &OpenMS::IonImageStack::getWidth, "Image width W (columns), the last axis of data_view().")
    .def("getHeight", &OpenMS::IonImageStack::getHeight, "Image height H (rows), the middle axis of data_view().")
    .def(
      "getWindows",
      [](const OpenMS::IonImageStack& self) {
        const std::span<const OpenMS::PeakWindow> windows = self.getWindows();
        return std::vector<OpenMS::PeakWindow>(windows.begin(), windows.end());
      },
      "Returns the PeakWindow of each image, in image order, as a list of copies.")
    .def(
      "image",
      [](const OpenMS::IonImageStack& self, int64_t i) {
        if (i < 0 || static_cast<uint64_t>(i) >= self.size())
        {
          throw nb::index_error(("image " + std::to_string(i) + " is not in [0, " + std::to_string(self.size()) + ")").c_str());
        }
        return self.image(static_cast<OpenMS::Size>(i));
      },
      "i"_a,
      "Returns image i as an IonImage that shares the stack's memory and keeps it alive. Raises IndexError unless 0 <= i < len(stack); "
      "a negative i is not counted from the end.")
    .def(
      "data_view",
      [](nb::object self_obj) -> nb::object {
        const auto& self = nb::cast<const OpenMS::IonImageStack&>(self_obj);
        const size_t n = self.size();
        const size_t h = self.getHeight();
        const size_t w = self.getWidth();
        if (n == 0 || h == 0 || w == 0)
        {
          auto np = nb::module_::import_("numpy");
          nb::object empty = np.attr("empty")(nb::make_tuple(n, h, w), np.attr("float64"));
          empty.attr("flags").attr("writeable") = false;
          return empty;
        }
        size_t shape[3] = {n, h, w};
        return nb::cast(nb::ndarray<nb::numpy, const double, nb::ndim<3>, nb::c_contig>(self.getData().data(), 3, shape, self_obj));
      },
      "Read-only 3D NumPy view (shape (n, H, W), dtype float64) of all images, without a copy; axis order (image, y, x). "
      "The view keeps the stack alive.")
    .def(
      "mask_view",
      [](nb::object self_obj) -> nb::object {
        const auto& self = nb::cast<const OpenMS::IonImageStack&>(self_obj);
        const size_t h = self.getHeight();
        const size_t w = self.getWidth();
        if (h == 0 || w == 0)
        {
          auto np = nb::module_::import_("numpy");
          nb::object empty = np.attr("empty")(nb::make_tuple(h, w), np.attr("bool_"));
          empty.attr("flags").attr("writeable") = false;
          return empty;
        }
        size_t shape[2] = {h, w};
        return nb::cast(nb::ndarray<nb::numpy, const bool, nb::ndim<2>, nb::c_contig>(self.getMask().data(), 2, shape, self_obj));
      },
      "Read-only 2D NumPy view (shape (H, W), dtype bool) of the mask shared by all images, without a copy; True at the acquired cells.");

  // --- MSImagingRegion ---
  auto region_cls
    = nb::class_<OpenMS::MSImagingRegion>(m, "MSImagingRegion",
                                          R"doc(Region handling class that provides membership checks and region local indexing.
Regions are either Rectangle based and defined by their x/y minima and maxima or bitmasked with a bounding box for irregular shapes.

A region is a plain value in raster coordinates. Pass it to extractIonImage(),
extractIonImages(), getSpectrumIndices() or MSImagingExperiment.fromExperiment().
A region made with stamp=geometry.getRasterStamp(), or with geometry.makeRegion(),
records its raster; those functions raise RuntimeError when it differs from the
experiment's raster. An unstamped region is not checked.)doc")
        .def(nb::init<>())
        .def(nb::init<const OpenMS::MSImagingRegion&>())
        .def("__copy__", [](const OpenMS::MSImagingRegion& self) { return OpenMS::MSImagingRegion(self); })
        .def(
          "__deepcopy__", [](const OpenMS::MSImagingRegion& self, nb::dict) { return OpenMS::MSImagingRegion(self); }, "memo"_a)
        .def_static("rectangle", &OpenMS::MSImagingRegion::rectangle, "id"_a, "name"_a, nb::kw_only(), "min_x"_a, "min_y"_a, "max_x"_a,
                    "max_y"_a, "stamp"_a = nb::none(),
                    "``rectangle(id, name, *, min_x, min_y, max_x, max_y, stamp=None)``: a rectangular region over the inclusive bounding "
                    "box [min_x, max_x] x [min_y, max_y] in raster coordinates. The bounds and stamp are keyword-only. stamp is the "
                    "RasterStamp of the raster the region is made for, or None. Raises RuntimeError if max < min on an axis.")
        .def_static(
          "fromMask",
          [](OpenMS::Size id, const std::string& name, nb::handle mask, OpenMS::UInt origin_x, OpenMS::UInt origin_y,
             std::optional<OpenMS::RasterStamp> stamp) {
            const nb::object arr = asCheckedArray(mask, "mask", false);
            const auto m = nb::cast<nb::ndarray<const bool, nb::c_contig, nb::device::cpu>>(arr, false);
            if (m.ndim() != 2) throw nb::type_error("mask must be two-dimensional, of shape (height, width)");
            if (m.shape(0) > std::numeric_limits<OpenMS::UInt>::max() || m.shape(1) > std::numeric_limits<OpenMS::UInt>::max())
            {
              throw nb::value_error("mask must have fewer than 2**32 rows and columns");
            }
            const auto height = static_cast<OpenMS::UInt>(m.shape(0)); // rows
            const auto width = static_cast<OpenMS::UInt>(m.shape(1));  // cols
            std::vector<bool> bits(m.data(), m.data() + m.size());
            return OpenMS::MSImagingRegion::fromMask(id, name, origin_x, origin_y, width, height, std::move(bits), stamp);
          },
          "id"_a, "name"_a, "mask"_a, nb::kw_only(), "origin_x"_a, "origin_y"_a, "stamp"_a = nb::none(),
          nb::sig("def fromMask(id: int, name: str, mask: numpy.typing.NDArray[numpy.bool_], *, origin_x: int, origin_y: int, "
                  "stamp: pyopenms._pyopenms_experiment.RasterStamp | None = None) -> pyopenms._pyopenms_experiment.MSImagingRegion"),
          "``fromMask(id, name, mask, *, origin_x, origin_y, stamp=None)``: a mask region over a bounding box whose cell (0, 0) is "
          "(origin_x, origin_y) in raster coordinates. mask is a two-dimensional NumPy bool array of shape (height, width). "
          "Read-only arrays, such as IonImage.mask_view(), are accepted; the mask is copied. Everything after mask is "
          "keyword-only. stamp is the RasterStamp of the raster the region is made for, or None. Raises TypeError for a mask "
          "that is not a NumPy array (a list, for example: pass np.asarray(...)), whose dtype is not bool (an integer or float "
          "array is not converted) or that is not two-dimensional, and RuntimeError for a mask with an axis of length 0 or an all-False mask.")
        .def(
          "contains",
          [](const OpenMS::MSImagingRegion& self, int64_t x, int64_t y) {
            return isUIntCell(x, y) && self.contains(static_cast<OpenMS::UInt>(x), static_cast<OpenMS::UInt>(y));
          },
          nb::kw_only(), "x"_a, "y"_a,
          "True if the pixel (x, y) is inside the region; False otherwise, also for a negative coordinate. x and y are keyword-only.")
        .def("getRasterStamp", &OpenMS::MSImagingRegion::getRasterStamp,
             "Returns the RasterStamp of the raster the region was made for (a copy), or None for an unstamped region.")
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
          [](const OpenMS::MSImagingRegion& self) -> nb::ndarray<nb::numpy, bool, nb::ndim<2>> {
            const size_t h = self.getBBoxHeight();
            const size_t w = self.getBBoxWidth();
            if (w != 0 && h > std::numeric_limits<size_t>::max() / w)
            {
              throw nb::value_error(("the bounding box of " + std::to_string(h) + " x " + std::to_string(w)
                                     + " cells has more cells than an array can hold").c_str());
            }
            const size_t n = h * w; // computed in size_t (64 bits); does not wrap after the check above
            std::unique_ptr<bool[]> buf_uptr(new bool[n ? n : 1]);
            bool* buf = buf_uptr.get();
            if (self.getShape() == OpenMS::MSImagingRegion::Shape::Rectangle)
            {
              std::fill_n(buf, n, true); // a rectangle has no stored mask: every cell of the bounding box is inside
            }
            else
            {
              const auto& v = self.getMask();
              for (size_t i = 0; i < n; ++i)
                buf[i] = v[i];
            }
            nb::capsule owner(buf, [](void* p) noexcept { delete[] static_cast<bool*>(p); });
            buf_uptr.release(); // owned by the capsule from here on
            size_t shape[2] = {h, w};
            return nb::ndarray<nb::numpy, bool, nb::ndim<2>>(buf, 2, shape, owner);
          },
          "Returns a 2D bool NumPy array (bbox_h, bbox_w), a copy; True = inside the region.")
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
    .def("__hash__", [](const OpenMS::RasterStamp& self) { return nb::hash(nb::make_tuple(self.width, self.height, self.origin_x, self.origin_y, self.z)); })
    .def("__repr__", [](const OpenMS::RasterStamp& self) {
      std::ostringstream oss;
      oss << "RasterStamp(width=" << self.width << ", height=" << self.height << ", origin_x=" << self.origin_x << ", origin_y=" << self.origin_y
          << ", z=" << self.z << ")";
      return oss.str();
    });

  // --- MSImagingGeometry ---
  auto geom_cls
    = nb::class_<OpenMS::MSImagingGeometry>(m, "MSImagingGeometry", R"doc(
Pixel grid metadata and (x, y) -> spectrum_index lookup for MSI data.

A geometry cannot be changed: build one with fromPixels(), or a copy with
another pixel size with withPixelSize(). Coordinates are zero-based. Use
pixels_struct() for a read-only structured NumPy view of all pixels without a
copy, and find(x=..., y=...) to look up the spectrum of a pixel.
)doc")
        .def(nb::init<>(), "An empty 0 x 0 geometry.")
        .def(nb::init<const OpenMS::MSImagingGeometry&>())
        .def("__copy__", [](const OpenMS::MSImagingGeometry& self) { return OpenMS::MSImagingGeometry(self); })
        .def(
          "__deepcopy__", [](const OpenMS::MSImagingGeometry& self, nb::dict) { return OpenMS::MSImagingGeometry(self); }, "memo"_a)
        .def("getWidth", &OpenMS::MSImagingGeometry::getWidth)
        .def("getHeight", &OpenMS::MSImagingGeometry::getHeight)
        .def("getPixelSizeX", &OpenMS::MSImagingGeometry::getPixelSizeX)
        .def("getPixelSizeY", &OpenMS::MSImagingGeometry::getPixelSizeY)
        .def("getPixelSizeUnit", &OpenMS::MSImagingGeometry::getPixelSizeUnit)
        .def("getNumberOfPixels", &OpenMS::MSImagingGeometry::getNumberOfPixels)
        .def_static(
          "fromPixels",
          [](nb::handle x_obj, nb::handle y_obj, nb::handle spectrum_index_obj,
             std::optional<std::tuple<double, double, std::string>> pixel_size,
             std::optional<OpenMS::UInt> width, std::optional<OpenMS::UInt> height,
             std::tuple<OpenMS::Int, OpenMS::Int, OpenMS::Int> file_origin) {
            const nb::object x_arr = asInt64Array(x_obj, "x");
            const nb::object y_arr = asInt64Array(y_obj, "y");
            const nb::object k_arr = asInt64Array(spectrum_index_obj, "spectrum_index");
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
              pixels[i] = {static_cast<OpenMS::UInt>(px), static_cast<OpenMS::UInt>(py), OpenMS::SpectrumIndex(static_cast<OpenMS::Size>(k))};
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
          "Builds a geometry from three integer sequences of equal length (lists or NumPy integer arrays): pixel x, pixel y and "
          "spectrum index. A float or bool sequence raises TypeError, a negative value or a coordinate of 2**32 or more ValueError. "
          "pixel_size is a tuple "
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
          [pixel_coord_type](const OpenMS::MSImagingGeometry& self, int64_t i) -> nb::object {
            if (i < 0) throw nb::index_error(("spectrum index " + std::to_string(i) + " is negative").c_str());
            const auto p = self.getPixelOfSpectrum(OpenMS::SpectrumIndex(static_cast<OpenMS::Size>(i)));
            if (! p) return nb::none();
            return pixel_coord_type(p->x, p->y);
          },
          "i"_a,
          "Pixel of spectrum i as a named tuple (x, y), or None if the spectrum has no pixel (also for an index above every "
          "spectrum index of the geometry, which does not know the number of spectra). Raises IndexError for a negative i.")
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
          [file_coord_type](const OpenMS::MSImagingGeometry& self, int64_t x, int64_t y) -> nb::object {
            const auto f = self.toFile(checkedCell(self, x, y));
            return file_coord_type(f.x, f.y, f.z);
          },
          nb::kw_only(), "x"_a, "y"_a,
          "File coordinate of pixel (x, y) as a named tuple (x, y, z). Raises IndexError for a pixel outside the raster, also for a "
          "negative coordinate.")
        .def("getRasterStamp", &OpenMS::MSImagingGeometry::getRasterStamp, "Width, height, file origin and z plane of the raster.")
        .def(
          "makeRegion",
          [](const OpenMS::MSImagingGeometry& self, nb::handle spectrum_indices, OpenMS::Size id, const std::string& name) {
            const std::vector<OpenMS::SpectrumIndex> ks = asSpectrumIndices(spectrum_indices, std::numeric_limits<OpenMS::Size>::max());
            return self.makeRegion(ks, id, name);
          },
          "spectrum_indices"_a, "id"_a = 0, "name"_a = "",
          "Returns a mask region of the pixels of the listed spectra (an integer sequence), over the bounding box of those pixels "
          "and stamped with this geometry's raster (getRasterStamp()). A listed spectrum without a pixel is ignored. Raises "
          "RuntimeError if no listed spectrum has a pixel, IndexError for a negative index and TypeError for an argument that is not "
          "a sequence of integers.")

        .def(
          "pixels_struct",
          [](nb::object self_obj) -> nb::object {
            const auto& self = nb::cast<const OpenMS::MSImagingGeometry&>(self_obj);
            const auto pixels = self.getPixels();
            const size_t n = pixels.size();
            auto np = nb::module_::import_("numpy");
            nb::dict dtype_dict;
            dtype_dict["names"] = nb::make_tuple("x", "y", "spectrum_index");
            dtype_dict["formats"] = nb::make_tuple(np.attr("uint32"), np.attr("uint32"), np.attr("uint64"));
            dtype_dict["offsets"] = nb::make_tuple(offsetof(OpenMS::MSImagingGeometry::Pixel, x), offsetof(OpenMS::MSImagingGeometry::Pixel, y),
                                                   offsetof(OpenMS::MSImagingGeometry::Pixel, spectrum_index));
            dtype_dict["itemsize"] = sizeof(OpenMS::MSImagingGeometry::Pixel);
            auto py_dtype = np.attr("dtype")(dtype_dict);
            if (n == 0)
            {
              nb::object empty = np.attr("empty")(0, py_dtype);
              empty.attr("flags").attr("writeable") = false;
              return empty;
            }
            const uint8_t* data_ptr = reinterpret_cast<const uint8_t*>(pixels.data());
            size_t byte_shape[1] = {n * sizeof(OpenMS::MSImagingGeometry::Pixel)}; // n pixels exist in memory, so the product fits
            auto raw = nb::ndarray<nb::numpy, const uint8_t, nb::c_contig>(data_ptr, 1, byte_shape, self_obj);
            return np.attr("frombuffer")(raw, py_dtype);
          },
          "Read-only structured NumPy array, without a copy, with the fields 'x' (uint32), 'y' (uint32) and 'spectrum_index' "
          "(uint64), one row per pixel in ascending spectrum index. It shares the geometry and stays valid after the experiment "
          "it came from gets another geometry or is gone.")

        .def("__len__", &OpenMS::MSImagingGeometry::getNumberOfPixels)
        .def("__repr__",
             [](const OpenMS::MSImagingGeometry& self) {
               std::ostringstream oss;
               oss << "MSImagingGeometry(width=" << self.getWidth() << ", height=" << self.getHeight() << ", num_pixels=" << self.getNumberOfPixels()
                   << ")";
               return oss.str();
             });

  // --- IMSImagingExperiment, MSImagingExperiment ---
  nb::class_<OpenMS::IMSImagingExperiment>(m, "IMSImagingExperiment", R"doc(
The interface of an imaging experiment: spectra and a geometry.

The base class of MSImagingExperiment (in memory) and OnDiscMSImagingExperiment
(on disc); it cannot be constructed. The free functions extractIonImage(),
extractIonImages() and validate() take any imaging experiment.
)doc")
    .def("getNrSpectra", &OpenMS::IMSImagingExperiment::getNrSpectra, "Number of spectra.")
    .def(
      "getExperimentalSettings",
      [](const OpenMS::IMSImagingExperiment& self) -> OpenMS::ExperimentalSettings { return self.getExperimentalSettings(); },
      "Returns the experiment-level metadata (instrument, sample, source files and so on) as a copy, as "
      "MSExperiment.getExperimentalSettings() does.");

  nb::class_<ImagingSpectraIter>(m, "_MSImagingSpectraIter")
    .def("__iter__", [](nb::object self) { return self; })
    .def("__next__", [](ImagingSpectraIter& it) -> nb::tuple {
      const OpenMS::Size n = it.experiment->getNrSpectra();
      OpenMS::Size k = 0;
      if (it.all)
      {
        if (it.pos >= n) throw nb::stop_iteration();
        k = it.pos;
      }
      else
      {
        if (it.pos >= it.indices.size()) throw nb::stop_iteration();
        k = it.indices[it.pos].value();
        if (k >= n) throw nb::index_error(("spectrum index " + std::to_string(k) + " is not below the number of spectra " + std::to_string(n)).c_str());
      }
      ++it.pos;
      return nb::make_tuple(k, it.experiment->getSpectrum(OpenMS::SpectrumIndex(k)));
    });

  auto imaging_exp_cls = nb::class_<OpenMS::MSImagingExperiment, OpenMS::IMSImagingExperiment>(m, "MSImagingExperiment", R"doc(
In-memory model for a 2D imaging mass spectrometry dataset.

Owns an MSExperiment (spectra) and an MSImagingGeometry (pixel grid +
pixel -> spectrum index mapping). Every spectrum index of the geometry is below
the number of spectra; the constructors and setters check it.

A container of spectra by spectrum index, as MSExperiment is: len(exp) is the
number of spectra, exp[i] is a copy of spectrum i, exp[i] = s replaces it, and
iteration yields copies in spectrum order. A position is given as [y, x] in
square brackets (array order, as for an ion image) and as the keyword-only
arguments x= and y= in calls: exp[y, x] equals exp.getSpectrum(x=x, y=y) and is
None where nothing was acquired. A spectrum without a pixel is still spectrum i.

Ion images need every spectrum sorted by m/z; an unsorted spectrum gives wrong
sums without an error. exp[i] = s and setSpectrum store a sorted copy; the
constructors, setMSExperiment, fromExperiment and edits through experiment_view()
or spectrum_view() keep the peak order they are given: sort each spectrum with
MSSpectrum.sortByPosition() first.
)doc")
    .def(nb::init<>())
    .def(nb::init<OpenMS::MSExperiment>(), "exp"_a,
         "Wraps an MSExperiment. The geometry is built from the spectra's coordinate keys (coordinate_x, coordinate_y, "
         "coordinate_z) and the pixel size from the meta values imzml:pixel_size_x, imzml:pixel_size_y and imzml:pixel_size_unit; "
         "an experiment without coordinate keys has an empty 0 x 0 geometry. The peaks keep their order; unsorted spectra give "
         "wrong sums without an error (see the class description). exp.sortSpectra(True) sorts them and also orders the spectra by "
         "retention time, before the geometry is built from their keys.")
    .def(nb::init<OpenMS::MSExperiment, OpenMS::MSImagingGeometry>(), "exp"_a, "geometry"_a,
         "Spectra and their geometry together. Raises RuntimeError if a spectrum index of the geometry is not below the number of spectra. "
         "The peaks keep their order; unsorted spectra give wrong sums without an error (see the class description).")
    .def(nb::init<const OpenMS::MSImagingExperiment&>())
    .def("__copy__", [](const OpenMS::MSImagingExperiment& self) { return OpenMS::MSImagingExperiment(self); })
    .def(
      "__deepcopy__", [](const OpenMS::MSImagingExperiment& self, nb::dict) { return OpenMS::MSImagingExperiment(self); }, "memo"_a)
    .def(
      "getMSExperiment", [](const OpenMS::MSImagingExperiment& self) -> OpenMS::MSExperiment { return self.getMSExperiment(); },
      "Returns a copy of the owned MSExperiment")
    .def("setMSExperiment", &OpenMS::MSImagingExperiment::setMSExperiment, "exp"_a,
         "Replaces the owned MSExperiment and keeps the geometry. Raises RuntimeError if a spectrum index of the geometry is not "
         "below the number of spectra of exp; the experiment is unchanged then. The peaks keep their order; unsorted spectra give "
         "wrong sums without an error (see the class description).")
    .def("setGeometry", &OpenMS::MSImagingExperiment::setGeometry, "geom"_a,
         "Replaces the geometry. Raises RuntimeError if a spectrum index of geom is not below the number of spectra; the experiment "
         "is unchanged then. Geometry objects and pixel arrays taken before keep referring to the old geometry.")
    .def(
      "experiment_view", [](OpenMS::MSImagingExperiment& self) -> OpenMS::MSExperiment& { return self.getMSExperiment(); },
      nb::rv_policy::reference_internal,
      "Returns a live view of the owned MSExperiment. Edits through it are visible immediately, and the parent object is kept alive "
      "automatically. view[i] returns a copy of spectrum i, so an edit of it does not reach the experiment; edits through "
      "exp.spectrum_view(i) reach spectrum i. "
      "setMSExperiment() replaces its contents, which invalidates spectrum views taken through it. For an owned copy use getMSExperiment(). "
      "Reordering spectra through it pairs pixels with other spectra, so pixel access (exp[y, x], getSpectrum(x=, y=), setSpectrum by "
      "pixel) and ion images are wrong until the original order is restored or the geometry is replaced to match. "
      "Removing or inserting spectra before others shifts the pairing as a "
      "reorder does, and removing spectra can leave a geometry index at or above the number of spectra (appending spectra does "
      "neither). "
      "validate() checks both; it detects a reorder only for spectra that carry a coordinate record. Spectra edited through it must "
      "stay sorted by m/z (MSSpectrum.sortByPosition()): ion images of an unsorted spectrum have wrong sums without an error, and "
      "validate() does not check the order.")
    .def("__iter__", [](nb::object self) -> pyopenms_iter::IndexValueIterator<OpenMS::MSImagingExperiment> {
        return pyopenms_iter::make_index_value_iterator<OpenMS::MSImagingExperiment>(self);
      }, "Iterates over copies of the spectra in spectrum order. The iterator keeps the experiment alive.")
    .def(
      "iter_spectra",
      [](nb::object self, nb::handle indices, OpenMS::SpectrumContent) -> ImagingSpectraIter {
        auto& e = nb::cast<OpenMS::MSImagingExperiment&>(self);
        ImagingSpectraIter it {self, &e, {}, indices.is_none(), 0};
        if (! it.all) it.indices = asSpectrumIndices(indices, e.getNrSpectra());
        return it;
      },
      "indices"_a = nb::none(), "content"_a = OpenMS::SpectrumContent::Full,
      "Yields one (index, spectrum) pair at a time, the spectrum a copy: for every spectrum in index order, or for the listed "
      "spectrum indices (an integer sequence) in list order. The list is checked when the call is made: IndexError for an index "
      "out of range (a negative index is not counted from the end), TypeError for an argument that is not a sequence of integers. content "
      "(SpectrumContent) says what is needed; in memory every array is delivered. Holds no cursor, so exp[i] = f(s) inside the "
      "loop is defined. The iterator keeps the experiment alive. If a listed index is no longer below the number of spectra (after "
      "spectra were removed through experiment_view()), the call raises IndexError and the iterator stays at that index: the next "
      "call raises again.")
    .def(
      "__setitem__",
      [](OpenMS::MSImagingExperiment& self, int64_t i, const OpenMS::MSSpectrum& spectrum) {
        self.setSpectrum(checkedIndex(i, self.getNrSpectra()), spectrum);
      },
      "i"_a, "spectrum"_a,
      "exp[i] = spectrum replaces spectrum i; exp[y, x] = spectrum replaces the spectrum at pixel (x, y). The pixel's file "
      "coordinates are written onto the new spectrum. For a spectrum i without a pixel, exp[i] = spectrum writes the coordinate "
      "keys of the replaced spectrum onto the new one if the replaced spectrum has coordinate_x and coordinate_y (coordinate_z "
      "is 1 if it has none); "
      "the spectrum still has no pixel. exp[i] = spectrum and exp[y, x] = spectrum with peaks remove the meta value "
      "filtered_by_load_option from the stored spectrum, so that ImzMLFile.store writes it; peaks added in place through "
      "spectrum_view() or experiment_view() keep it, and store leaves such a spectrum out. Raises IndexError for an index out "
      "of range (also for a negative index, which is not counted from the end) or a pixel outside the raster (also for a negative "
      "coordinate), ValueError for a pixel "
      "where nothing was acquired, TypeError for a PixelCoord named tuple, and RuntimeError if the pixel's spectrum index is not "
      "below the number of spectra (after spectra were removed through experiment_view()). The stored spectrum is a copy sorted by "
      "m/z, its data arrays kept aligned: the spectrum passed in keeps its order, and a spectrum_view of the replaced spectrum shows "
      "the new, sorted one. Raises RuntimeError for an unsorted spectrum with a data array of another length than its peaks; the "
      "experiment is unchanged then.")
    .def(
      "__setitem__",
      [pixel_coord_type](OpenMS::MSImagingExperiment& self, const nb::tuple& pos, const OpenMS::MSSpectrum& spectrum) {
        const OpenMS::PixelCoord p = bracketCell(self, pos, pixel_coord_type);
        if (! self.getGeometry().find(p)) throw nb::value_error("nothing was acquired at this pixel; the geometry cannot gain a pixel");
        self.setSpectrum(p, spectrum);
      },
      "pos"_a, "spectrum"_a)
    .def(
      "setSpectrum",
      [](OpenMS::MSImagingExperiment& self, int64_t i, const OpenMS::MSSpectrum& spectrum) {
        self.setSpectrum(checkedIndex(i, self.getNrSpectra()), spectrum);
      },
      "i"_a, "spectrum"_a,
      "setSpectrum(i, spectrum) replaces spectrum i; IndexError unless 0 <= i < len(exp).\n\n"
      "``setSpectrum(spectrum, *, x, y)`` replaces the spectrum at pixel (x, y); IndexError for a pixel outside the raster (also "
      "for a negative coordinate), ValueError for a pixel where nothing was acquired, RuntimeError if the pixel's spectrum index "
      "is not below the number of spectra. x and y are keyword-only.\n\n"
      "Both write the pixel's file coordinates onto the new spectrum and store a copy sorted by m/z, as exp[i] = spectrum does, "
      "and raise RuntimeError for an unsorted spectrum with a data array of another length than its peaks. Both remove "
      "filtered_by_load_option from a new spectrum with peaks, and setSpectrum(i, spectrum) keeps the coordinate keys of a "
      "spectrum i without a pixel, as exp[i] = spectrum and exp[y, x] = spectrum do.")
    .def(
      "setSpectrum",
      [](OpenMS::MSImagingExperiment& self, const OpenMS::MSSpectrum& spectrum, int64_t x, int64_t y) {
        const OpenMS::PixelCoord p = checkedCell(self.getGeometry(), x, y);
        if (! self.getGeometry().find(p)) throw nb::value_error("nothing was acquired at this pixel; the geometry cannot gain a pixel");
        self.setSpectrum(p, spectrum);
      },
      "spectrum"_a, nb::kw_only(), "x"_a, "y"_a)
    .def("spectrum_view", [](OpenMS::MSImagingExperiment& self, int64_t i) -> OpenMS::MSSpectrum& {
        return self.getMSExperiment()[checkedIndex(i, self.getNrSpectra()).value()];
      }, nb::rv_policy::reference_internal, "i"_a,
      "spectrum_view(i): a live view of spectrum i; IndexError unless 0 <= i < len(exp) (a negative i is not counted from the "
      "end). ``spectrum_view(*, x, y)``: a live view of the spectrum at pixel (x, y), or None for a cell inside the raster where "
      "nothing was acquired; IndexError for a pixel outside the raster (also for a negative coordinate), RuntimeError if the "
      "pixel's spectrum index is not below the number of spectra (after spectra were removed through experiment_view()). The "
      "view aliases this object's "
      "storage: edits through it are visible immediately, and it stays valid only until the spectrum list is resized or reordered "
      "(setMSExperiment and add/set/sort operations through experiment_view() invalidate it). The parent object is kept alive "
      "automatically. For an owned, hazard-free copy use exp[i] or getSpectrum(x=, y=). An edit through the view must leave the "
      "spectrum sorted by m/z, as for experiment_view().")
    .def("spectrum_view", [](OpenMS::MSImagingExperiment& self, int64_t x, int64_t y) -> OpenMS::MSSpectrum* {
        const auto k = self.getGeometry().find(checkedCell(self.getGeometry(), x, y));
        if (! k) return nullptr;
        if (k->value() >= self.getNrSpectra()) // the precondition was broken through experiment_view(); same error as exp[y, x]
        {
          throw OpenMS::Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                                "Geometry spectrum index is not below the number of spectra " + std::to_string(self.getNrSpectra()),
                                                std::to_string(k->value()));
        }
        return &self.getMSExperiment()[k->value()];
      }, nb::rv_policy::reference_internal, nb::kw_only(), "x"_a, "y"_a,
      nb::sig("def spectrum_view(self, *, x: int, y: int) -> pyopenms._pyopenms_spectrum.MSSpectrum | None"))
    .def_static("fromExperiment", nb::overload_cast<const OpenMS::IMSImagingExperiment&>(&OpenMS::MSImagingExperiment::fromExperiment),
                "experiment"_a,
                "fromExperiment(experiment): a copy in memory of the settings and every spectrum of an imaging experiment; the spectrum "
                "indices and the geometry are kept.\n\n"
                "fromExperiment(experiment, region): a copy of the spectra inside region. Spectrum i of the copy is entry i of "
                "experiment.getSpectrumIndices(region); the geometry keeps the raster, so a region stamped on the source applies to the "
                "copy. Raises RuntimeError for a region stamped for another raster. The peaks keep the order of the source; ion images "
                "need them sorted by m/z (see the class description).")
    .def_static("fromExperiment",
                nb::overload_cast<const OpenMS::IMSImagingExperiment&, const OpenMS::MSImagingRegion&>(&OpenMS::MSImagingExperiment::fromExperiment),
                "experiment"_a, "region"_a)
    .def("extractIonImage", &OpenMS::MSImagingExperiment::extractIonImage, "mz"_a, "tolerance_ppm"_a,
         "Returns the ion image of the window [mz - dm, mz + dm], dm = (tolerance_ppm / 1e6) * mz, over the whole raster; the same as "
         "extractIonImage(exp, PeakWindow.fromPpm(mz, tolerance_ppm)). Raises RuntimeError for a negative or non-finite input. "
         "The spectra must be sorted by m/z; an unsorted spectrum gives a wrong sum without an error. The image is a dense array "
         "of the whole raster: 8 bytes per raster cell plus 1 byte per cell for the mask. No ResourceWarning is emitted for its size.")
    .def("validate", &OpenMS::MSImagingExperiment::validate,
         "Checks that every spectrum index of the geometry is in range and that each pixel's file coordinate equals its spectrum's "
         "coordinate keys; raises RuntimeError otherwise. A pixel whose spectrum has no coordinate record is skipped. The same as the "
         "free function validate(exp).")
    .def("__repr__", [](const OpenMS::MSImagingExperiment& self) {
      std::ostringstream oss;
      oss << "MSImagingExperiment(num_spectra=" << self.getNrSpectra() << ", num_pixels=" << self.getGeometry().getNumberOfPixels() << ")";
      return oss.str();
    });
  defImagingExperimentShared<OpenMS::MSImagingExperiment, false>(imaging_exp_cls, pixel_coord_type);

  // --- IMSImagingReader, OnDiscMSImagingExperiment ---
  nb::class_<OpenMS::IMSImagingReader>(m, "IMSImagingReader", R"doc(
The base class of the file readers, such as ImzMLImagingReader and
BrukerTimsImagingReader (only in a build with opentims); it cannot be
constructed.

A reader is constructed with the options of its file format and passed to
OnDiscMSImagingExperiment, which reads the spectra through it. A reader is not
an imaging experiment: it has no methods in Python and cannot be passed to the
extraction functions.
)doc");

  nb::class_<OnDiscSpectraIter>(m, "_OnDiscMSImagingSpectraIter")
    .def("__iter__", [](nb::object self) { return self; })
    .def("__next__", [](OnDiscSpectraIter& it) -> nb::object {
      if (it.busy) throw nb::value_error("this iterator is being advanced in another thread; use one iterator per thread");
      if (it.pos >= (it.all ? it.n : it.indices.size())) throw nb::stop_iteration();
      const OpenMS::SpectrumIndex k = it.all ? OpenMS::SpectrumIndex(it.pos) : it.indices[it.pos];
      std::optional<OpenMS::MSSpectrum> s;
      it.busy = true;
      try
      {
        nb::gil_scoped_release release; // the busy flag keeps other threads away from the cursor; nothing here touches Python
        s.emplace(it.cursor.read(k));    // a copy, made before the next read can reuse the cursor's buffer
      }
      catch (...)
      {
        it.busy = false; // the lock is held again here: the release scope ended during unwinding
        throw;
      }
      it.busy = false;
      ++it.pos; // only after a successful read: after an error the next call reads the same spectrum again, as in memory
      if (it.with_index) return nb::make_tuple(k.value(), std::move(*s));
      return nb::cast(std::move(*s));
    });

  auto ondisc_exp_cls = nb::class_<OpenMS::OnDiscMSImagingExperiment, OpenMS::IMSImagingExperiment>(m, "OnDiscMSImagingExperiment", R"doc(
An imaging experiment whose spectra stay on disc and are read when they are needed.

Made by FileHandler().openImagingExperiment(path) for an imzML file, or for
Bruker timsTOF imaging data in a build with opentims, or from a reader
constructed with options, such as
OnDiscMSImagingExperiment(ImzMLImagingReader(path, options)) or
OnDiscMSImagingExperiment(BrukerTimsImagingReader(path, config)) (only in a
build with opentims). The geometry is built once, when the experiment is
constructed, from the file coordinates that the reader reports. Ion images need
every spectrum sorted by m/z and give wrong sums without an error otherwise;
ImzMLImagingReader sorts the spectra unless its options switch this off
(setSortSpectraByMZ(False)); BrukerTimsImagingReader always sorts them.

A container of spectra by spectrum index, as MSImagingExperiment is: len(exp) is
the number of spectra, exp[i] is a copy of spectrum i read from disc, and
iteration yields copies in spectrum order. A position is given as [y, x] in
square brackets and as the keyword-only arguments x= and y= in calls; exp[y, x]
equals exp.getSpectrum(x=x, y=y) and is None where nothing was acquired.

The experiment cannot be changed: it has no setters, no spectrum_view() and no
experiment_view(), and exp[i] = s raises TypeError. Copies share the reader and
the geometry. Several threads may call one experiment at once. These calls
release the interpreter lock: exp[i], exp[y, x], getSpectrum(),
getCoordinates(), getSpectrumIndices(), get_peaks(), next() on an iterator, the
constructor from a reader, and the free functions extractIonImage(),
extractIonImages() and validate(). The other calls, such as len(exp),
getGeometry(), getNrSpectra(), getExperimentalSettings() and creating an
iterator, hold it; they read no file. Each iterator (iter(exp),
iter_spectra()) reads through a cursor of its own and must be used by one
thread only.
)doc")
    .def(
      "__init__",
      [](OpenMS::OnDiscMSImagingExperiment* self, std::shared_ptr<const OpenMS::IMSImagingReader> reader) {
        nb::gil_scoped_release release; // reader is a C++ share; the Python reader object stays alive through it
        new (self) OpenMS::OnDiscMSImagingExperiment(std::move(reader));
      },
      "reader"_a,
      "Builds the experiment and its geometry from a reader, which the experiment keeps alive. Raises RuntimeError if a "
      "coordinate record of the reader names a spectrum index that is not below its number of spectra, or if the records are not in "
      "ascending spectrum index. Releases the interpreter lock.")
    .def(nb::init<const OpenMS::OnDiscMSImagingExperiment&>(), "other"_a, "A copy that shares the reader and the geometry.")
    .def("__copy__", [](const OpenMS::OnDiscMSImagingExperiment& self) { return OpenMS::OnDiscMSImagingExperiment(self); })
    .def(
      "__deepcopy__", [](const OpenMS::OnDiscMSImagingExperiment& self, nb::dict) { return OpenMS::OnDiscMSImagingExperiment(self); },
      "memo"_a, "A copy that shares the reader and the geometry, which cannot be changed.")
    .def(
      "__iter__",
      [](nb::object self) -> OnDiscSpectraIter {
        const auto& e = nb::cast<const OpenMS::OnDiscMSImagingExperiment&>(self);
        return OnDiscSpectraIter {self, e.openCursor(OpenMS::SpectrumContent::Full), {}, true, false, e.getNrSpectra()};
      },
      "Iterates over copies of the spectra in spectrum order, read through a cursor of the iterator's own. The iterator keeps the "
      "experiment alive and must be used by one thread only; ValueError if two threads advance it at once. If reading a spectrum "
      "raises (RuntimeError for a damaged file, for example), the iterator stays at that spectrum: the next call reads it again.")
    .def(
      "iter_spectra",
      [](nb::object self, nb::handle indices, OpenMS::SpectrumContent content) -> OnDiscSpectraIter {
        const OpenMS::Size n = nb::cast<const OpenMS::OnDiscMSImagingExperiment&>(self).getNrSpectra();
        const bool all = indices.is_none();
        std::vector<OpenMS::SpectrumIndex> ks;
        if (! all) ks = asSpectrumIndices(indices, n); // runs Python code (__index__, NumPy): before the experiment is taken
        const auto& e = nb::cast<const OpenMS::OnDiscMSImagingExperiment&>(self);
        return OnDiscSpectraIter {self, e.openCursor(content), std::move(ks), all, true, n};
      },
      "indices"_a = nb::none(), "content"_a = OpenMS::SpectrumContent::Full,
      "Yields one (index, spectrum) pair at a time, the spectrum a copy read from disc: for every spectrum in index order, or for "
      "the listed spectrum indices (an integer sequence) in list order. The list is checked when the call is made: IndexError for "
      "an index out of range (a negative index is not counted from the end), TypeError for an argument that is not a sequence of "
      "integers. content (SpectrumContent) says what is needed; arrays that are not needed may be left out. The iterator reads "
      "through a cursor of its own, keeps the experiment alive and must be used by one thread only; ValueError if two threads "
      "advance it at once. If reading a spectrum raises (RuntimeError for a damaged file, for example), the iterator stays at that "
      "spectrum: the next call reads it again.")
    .def("__repr__", [](const OpenMS::OnDiscMSImagingExperiment& self) {
      std::ostringstream oss;
      oss << "OnDiscMSImagingExperiment(num_spectra=" << self.getNrSpectra() << ", num_pixels=" << self.getGeometry().getNumberOfPixels() << ")";
      return oss.str();
    });
  defImagingExperimentShared<OpenMS::OnDiscMSImagingExperiment, true>(ondisc_exp_cls, pixel_coord_type);

  // --- free functions of the imaging interface ---
  // Each releases the interpreter lock for an on-disc experiment and holds it for an in-memory one. Every argument is converted
  // before the call (a window and the window list are copies; a region cannot be changed from Python).
  m.def(
    "validate",
    [](const OpenMS::IMSImagingExperiment& experiment) { callWithGilFor(experiment, [&] { OpenMS::validate(experiment); }); },
    "experiment"_a,
    "Checks an imaging experiment: every spectrum index of the geometry is below the number of spectra, and the file "
    "coordinate of every pixel equals the coordinate record of its spectrum; a pixel whose spectrum has no coordinate record is "
    "skipped. Decodes nothing. Raises RuntimeError on the first mismatch. Releases the interpreter lock for an "
    "OnDiscMSImagingExperiment.");
  m.def(
    "extractIonImage",
    [](const OpenMS::IMSImagingExperiment& experiment, OpenMS::PeakWindow window) {
      return callWithGilFor(experiment, [&] { return OpenMS::extractIonImage(experiment, window); });
    },
    "experiment"_a, "window"_a,
        "extractIonImage(experiment, window): the ion image of a PeakWindow over the whole raster, as an IonImage. Each acquired "
        "pixel holds the summed intensity of its spectrum's peaks inside the closed window; a cell without a pixel is 0.0 and "
        "False in the mask.\n\n"
        "extractIonImage(experiment, region, window): the same, reading only the region's spectra; the image keeps the full "
        "raster and is 0.0 and masked outside the region.\n\n"
        "The image is a dense array of the whole raster, also for a region: 8 bytes per raster cell plus 1 byte per cell for the "
        "mask. No ResourceWarning is emitted for its size. "
        "The spectra must be sorted by m/z; an unsorted spectrum gives a wrong sum without an error. Raises RuntimeError for an "
        "invalid window, a region stamped for another raster, a window "
        "that bounds the ion mobility when a spectrum has peaks but no mobility array or a mobility array of another length than its "
        "peaks, or a geometry index that is not below the number of spectra. Releases the interpreter lock for an "
        "OnDiscMSImagingExperiment.");
  m.def(
    "extractIonImage",
    [](const OpenMS::IMSImagingExperiment& experiment, const OpenMS::MSImagingRegion& region, OpenMS::PeakWindow window) {
      return callWithGilFor(experiment, [&] { return OpenMS::extractIonImage(experiment, region, window); });
    },
    "experiment"_a, "region"_a, "window"_a);
  m.def(
    "extractIonImages",
    [](const OpenMS::IMSImagingExperiment& experiment, const std::vector<OpenMS::PeakWindow>& windows) {
      warnLargeStack(experiment, windows.size()); // with the lock held: a warning runs Python code
      return callWithGilFor(experiment, [&] { return OpenMS::extractIonImages(experiment, windows); });
    },
    "experiment"_a, "windows"_a,
    "extractIonImages(experiment, windows): one ion image per PeakWindow over the whole raster, as an IonImageStack whose "
    "data_view() has the shape (n, H, W), axis order (image, y, x).\n\n"
    "extractIonImages(experiment, region, windows): the same, reading only the region's spectra; the stack covers the whole "
    "raster.\n\n"
    "Memory: 8 bytes per raster cell and window plus 1 byte per cell for the mask. When the stack would be larger than 4 GiB "
    "(2**32 bytes), the call emits a ResourceWarning before it allocates the stack. Python hides ResourceWarning by default: "
    "show it with warnings.simplefilter(\"default\", ResourceWarning) or python -W default::ResourceWarning, or turn it into an "
    "exception that stops the call with warnings.simplefilter(\"error\", ResourceWarning). The spectra must be sorted by m/z; an "
    "unsorted spectrum gives a wrong sum without an error. "
    "Raises RuntimeError for an invalid window, a region stamped for another raster, a window "
    "that bounds the ion mobility when a spectrum has peaks but no mobility array or a mobility array of another length than its "
    "peaks, or a geometry index that is not below the number of spectra. Releases the interpreter lock for an "
    "OnDiscMSImagingExperiment, after the warning.");
  m.def(
    "extractIonImages",
    [](const OpenMS::IMSImagingExperiment& experiment, const OpenMS::MSImagingRegion& region, const std::vector<OpenMS::PeakWindow>& windows) {
      warnLargeStack(experiment, windows.size()); // with the lock held: a warning runs Python code
      return callWithGilFor(experiment, [&] { return OpenMS::extractIonImages(experiment, region, windows); });
    },
    "experiment"_a, "region"_a, "windows"_a);

} // NB_MODULE

