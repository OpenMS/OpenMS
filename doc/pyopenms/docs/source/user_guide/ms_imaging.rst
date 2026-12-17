Mass Spectrometry Imaging
=========================

pyOpenMS reads and writes imzML, the standard format for mass spectrometry imaging data. An imzML data set
consists of two files with the same name: the ``.imzML`` file holds the metadata and the position of every pixel,
the ``.ibd`` file the peak data. Keep both in the same directory.

Loading an imzML file
*********************

:py:class:`~.ImzMLFile` loads a data set into an :py:class:`~.MSImagingExperiment`, which holds one spectrum per
pixel and the geometry of the image. :py:class:`~.FileHandler` reads imzML with ``loadImagingExperiment()``, not
with ``loadExperiment()``.

The m/z and intensity arrays must be in the ``.ibd`` file. A load raises ``RuntimeError`` when an m/z or intensity
array of a spectrum is not marked as external data (``IMS:1000101``), which includes files that store the arrays inline
in the XML. A spectrum without arrays and a spectrum with external arrays of length 0 load.

The geometry is two-dimensional and covers the lowest plane (the smallest ``z``) of a data set; a data set with
several planes gives a warning. Spectra of other planes are loaded too, and ``getMSExperiment()`` returns them, but
pixel access, regions and ion images leave them out.

The raster is the bounding box of the file coordinates of all spectra in that plane, including spectra that a load
option emptied, so the raster does not change with the options; the smallest file coordinate becomes pixel (0, 0). ``getGeometry().getRasterStamp()`` gives the file origin of the raster, and
``getGeometry().toFile(x=..., y=...)`` the file coordinate of a pixel. A spectrum that a load option (for example an
MS-level filter set with ``setOptions()``) filters out is kept without peaks, carries the meta value
``filtered_by_load_option`` and owns no pixel, so spectrum indices equal the positions in the file. The ``.ibd`` file
is required also for a metadata-only load.

.. code-block:: python
    :linenos:

    import pyopenms as oms
    from urllib.request import urlretrieve

    url = "https://raw.githubusercontent.com/OpenMS/OpenMS/develop/src/tests/class_tests/openms/data/"
    for ext in (".imzML", ".ibd"):
        urlretrieve(url + "ImzMLFile_1_Example_Continuous" + ext, "example" + ext)

    img = oms.MSImagingExperiment()
    oms.ImzMLFile().load("example.imzML", img)
    geometry = img.getGeometry()
    print(geometry.getWidth(), geometry.getHeight(), len(img))

.. code-block:: output

    3 3 9

Spectra and pixels
******************

An :py:class:`~.MSImagingExperiment` is a container of spectra, as an :py:class:`~.MSExperiment` is: ``len(img)``
is the number of spectra, ``img[i]`` is a copy of spectrum ``i``, ``img[i] = spectrum`` replaces it, and iteration
yields copies in spectrum order. A spectrum that owns no pixel, for example one that a load option emptied or a second
spectrum at an occupied coordinate, is still spectrum ``i``. ``iter_spectra(indices)`` yields ``(index, spectrum)``
pairs for a list of spectrum indices. A spectrum index is the position of the spectrum in the file, so nothing counts
from the end: a negative index raises ``IndexError``, in square brackets (``img[-1]``), in calls and in index lists.

``img[i] = spectrum``, ``img[y, x] = spectrum`` and ``setSpectrum`` store a copy of the spectrum sorted by m/z. Ion
images need every spectrum sorted by m/z and give wrong sums without an error otherwise, so a spectrum edited in place
through ``spectrum_view`` or ``experiment_view``, and every spectrum of an ``MSExperiment`` passed to the
``MSImagingExperiment`` constructor, must be sorted with ``MSSpectrum.sortByPosition()``.
``img.spectrum_view(i).sortByPosition()`` sorts spectrum ``i`` of the experiment in place. ``img.experiment_view()[i]``
is a copy, as ``img[i]`` is, so sorting or editing it leaves the experiment unchanged.

A pixel has two coordinates, and pyOpenMS keeps their order apart from the order of NumPy arrays by two rules:

* **Square brackets follow array order**, ``[y, x]``: ``img[y, x]`` is the spectrum at column ``x`` and row ``y``,
  as ``ion.data_view()[y, x]`` is the value of an ion image there. ``np.nonzero`` on an image returns the rows first and the
  columns second, in the same order: ``ys, xs = np.nonzero(data)``, then ``img[y, x]`` for each pair in
  ``zip(ys, xs)``. Square brackets take two integers, not arrays.
* **Calls take** ``x`` **and** ``y`` **as keywords**: ``img.getSpectrum(x=..., y=...)``,
  ``geometry.find(x=..., y=...)``, ``region.contains(x=..., y=...)``, and the region factories take their bounds as
  keywords (``min_x=...``, ``origin_x=...``). No call takes two bare integers as a position, and a single integer is
  always a spectrum index.

``img[y, x]`` and ``img.getSpectrum(x=..., y=...)`` return a copy, or ``None`` for a pixel inside the raster where
nothing was acquired. A position outside the raster or the image, a negative one included, raises ``IndexError`` in
every call that reads or writes there (``getSpectrum``, ``setSpectrum``, ``spectrum_view``, ``toFile``,
``IonImage.getIntensity``); the lookups ``geometry.find``, ``region.contains`` and ``IonImage.hasPixel`` answer
``None`` or ``False`` instead. Pixel coordinates start at 0. The spectrum of the top-left pixel is:

.. code-block:: python
    :linenos:

    spectrum = img.getSpectrum(x=0, y=0)  # the same as img[0, 0]
    print(spectrum.size())

.. code-block:: output

    8399

A position that pyOpenMS returns, for example ``geometry.getPixelOfSpectrum(i)``, is a named tuple with the fields
``x`` and ``y``, in that order. Square brackets reject it with a ``TypeError``, since ``img[p]`` would read the
transposed cell; write ``img[p.y, p.x]`` or ``img.getSpectrum(x=p.x, y=p.y)``.

The geometry cannot be changed. ``getGeometry()`` returns an object that shares it with the experiment, and
``pixels_struct()`` a read-only array of all pixels with the fields ``x``, ``y`` and ``spectrum_index``. A geometry
for spectra you assemble yourself is built with ``MSImagingGeometry.fromPixels(x, y, spectrum_index, width=...,
height=...)`` and set with ``setGeometry()``. ``getCoordinates()`` returns the file coordinate of every spectrum that
has one as a structured array; it can be shorter than ``len(img)``, so match a row to its spectrum by the field
``spectrum_index``, not by the row number.

``get_peaks(indices)`` returns the peaks of a list of spectra as three flat arrays ``(mz, intensity, offsets)``:
the peaks of entry ``i`` of the list are ``mz[offsets[i]:offsets[i + 1]]``. This takes about 12 bytes per peak
(``float64`` m/z, ``float32`` intensity) and 8 bytes per listed spectrum, so a list that covers a whole data set can
need several gigabytes. When the result would be larger than 4 GiB, the call emits a ``ResourceWarning`` before it
allocates anything. Python hides ``ResourceWarning`` by default; show it with
``warnings.simplefilter("default", ResourceWarning)`` or ``python -W default::ResourceWarning``, or make it stop the
call with ``warnings.simplefilter("error", ResourceWarning)``.

Ion images
**********

``extractIonImage`` sums, for every pixel, the intensities within a tolerance (in ppm) around an m/z value. The
result is an :py:class:`~.IonImage`, whose ``get_data()`` returns the image as a numpy array of shape (height,
width), for example to show it with matplotlib's ``imshow``:

.. code-block:: python
    :linenos:

    ion = img.extractIonImage(450.0, 10.0)
    data = ion.get_data()
    print(data.shape)

.. code-block:: output

    (3, 3)

An ion image is a dense array of the whole raster: 8 bytes per cell for the values and 1 byte per cell for the mask,
also for an image of a region. The raster is the bounding box of the coordinates of all spectra of the plane, also of
spectra that a load option emptied, so each ion image of a data set whose pixels lie far apart needs memory for every
cell of that bounding box, also where nothing was acquired.
``extractIonImage`` emits no warning for a large image; only ``extractIonImages`` warns, for a stack above 4 GiB (see
below).

``data_view()`` returns the same array without a copy, but read-only, and ``mask_view()`` the ``bool`` mask of the
acquired pixels, so ``ion.data_view()[ion.mask_view()]`` selects their values. To change values, work on the copy
from ``get_data()``; ``IonImage.fromData(width, height, values, mask, window)`` makes an image from it.

Several images at once are extracted with the free function ``extractIonImages`` and a list of
:py:class:`~.PeakWindow` objects, which reads every spectrum once. ``PeakWindow.fromPpm(mz, ppm)`` makes the window
of an m/z value and a tolerance, ``PeakWindow(mz_lo, mz_hi)`` one with explicit bounds; both take an optional ion
mobility range. The result is an :py:class:`~.IonImageStack`:

.. code-block:: python
    :linenos:

    import numpy as np

    windows = [oms.PeakWindow.fromPpm(mz, 10.0) for mz in (450.0, 500.0, 550.0)]
    stack = oms.extractIonImages(img, windows)
    cube = stack.data_view()
    print(len(stack), cube.shape)

.. code-block:: output

    3 (3, 3, 3)

The axes of ``stack.data_view()`` are (image, y, x): ``cube[k, y, x]`` is the value of image ``k`` at pixel (x, y),
and ``cube[k]`` is image ``k`` in the layout of ``get_data()``. ``stack.image(k)`` is image ``k`` as an
:py:class:`~.IonImage` that shares the memory of the stack. For work per pixel, such as clustering pixels by their
ion intensities, move the image axis to the end: ``np.moveaxis(cube, 0, -1)`` is a (y, x, image) view without a
copy, and ``np.moveaxis(cube, 0, -1).reshape(cube.shape[1] * cube.shape[2], len(stack))`` one row per pixel, also a view without a copy. With
more than one image and more than one pixel this view is not C-contiguous; ``np.ascontiguousarray`` of it then makes
a contiguous copy, which is writable. The stack and its views are read-only and stay valid as long as you hold them.
A stack above 4 GiB emits a ``ResourceWarning`` before it is allocated, which Python hides by default (see
``get_peaks`` above for how to show it).

Regions
*******

A region is a plain value: pass it to ``extractIonImage``, ``extractIonImages`` or ``getSpectrumIndices`` together
with the experiment. ``geometry.makeRegion(spectrum_indices)`` makes a region of the pixels of a selection of spectra;
``MSImagingRegion.rectangle(id, name, min_x=..., min_y=..., max_x=..., max_y=...)`` and
``MSImagingRegion.fromMask(id, name, mask, origin_x=..., origin_y=...)`` make one from coordinates or from a ``bool``
mask of shape (height, width); the bounds and the origin are keywords only. The read-only mask of an ion image can be
passed as it is: ``fromMask(0, "acquired", ion.mask_view(), origin_x=0, origin_y=0)``. With
``stamp=geometry.getRasterStamp()`` a region records the raster it was made for (``region.getRasterStamp()``), and the
functions raise ``RuntimeError`` when it is used with an experiment of another raster.

.. code-block:: python
    :linenos:

    left = oms.MSImagingRegion.rectangle(1, "left", min_x=0, min_y=0, max_x=1, max_y=2,
                                         stamp=geometry.getRasterStamp())
    ion_left = oms.extractIonImage(img, left, oms.PeakWindow.fromPpm(450.0, 10.0))
    print(ion_left.get_mask().sum(), img.getSpectrumIndices(left)[:3])

.. code-block:: output

    6 [0, 1, 3]

The image keeps the size, and the memory, of the whole raster; ``get_mask()`` is ``True`` at the acquired pixels
inside the region.

Opening a file on disc
**********************

A data set that does not fit into memory can be opened on disc. ``FileHandler().openImagingExperiment(path)``
returns an :py:class:`~.OnDiscMSImagingExperiment`, which reads the index of the ``.imzML`` file and builds the
geometry, but reads a spectrum from the ``.ibd`` file only when it is needed. With ``in_memory=True`` the same call
returns a new :py:class:`~.MSImagingExperiment` that holds every spectrum, as ``loadImagingExperiment()`` does. Bruker
timsTOF imaging data can be opened on disc as well (see `Bruker timsTOF imaging data`_ below).

.. code-block:: python
    :linenos:

    disc = oms.FileHandler().openImagingExperiment("example.imzML")
    memory = oms.FileHandler().openImagingExperiment("example.imzML", in_memory=True)
    print(type(disc).__name__, type(memory).__name__, len(disc), disc[0] == memory[0])

.. code-block:: output

    OnDiscMSImagingExperiment MSImagingExperiment 9 True

An open file keeps the index and the metadata of every spectrum in memory, and no peak data. This takes about 1.2
to 2.1 kB per spectrum, measured on five public imzML files of 972 to 168,750 spectra, plus about 18 MB once for
the first imzML file a process opens. The largest file adds 357 MB to the resident memory of the process and takes
23 s to open; opening parses its 720 MB XML file. An imzML file in which an m/z or intensity array of a spectrum is
not marked as external data raises ``RuntimeError`` when it is opened, on disc as in memory (see `Loading an imzML
file`_). An ion image or image stack of an on-disc experiment is held in memory with the size it has for an
in-memory experiment (see `Ion images`_), and ``extractIonImages`` warns for a stack above 4 GiB in the same way.

Everything in the sections above that reads an experiment works on disc in the same way: ``len``, ``disc[i]``,
``disc[y, x]``, ``getSpectrum``, iteration, ``iter_spectra``, ``get_peaks``, ``getGeometry``, ``getCoordinates``,
``getSpectrumIndices``, and the free functions ``extractIonImage``, ``extractIonImages`` and ``validate``. Each
spectrum is read from the file when it is asked for, and an extraction reads one spectrum at a time. These members
used above exist only on :py:class:`~.MSImagingExperiment`: the member ``img.extractIonImage(mz, ppm)``, for which
an on-disc experiment uses the free function ``oms.extractIonImage(disc, oms.PeakWindow.fromPpm(mz, ppm))``;
``getMSExperiment()``; the view ``spectrum_view``; and the setters ``setSpectrum`` and ``setGeometry``. The other
views (``spectrum_views``, ``iter_spectrum_views``, ``experiment_view``) and ``setMSExperiment`` are in-memory only
as well. The on-disc experiment cannot be changed: ``disc[i] = spectrum`` raises ``TypeError``. To edit spectra,
open the file with ``in_memory=True``, or copy a part into memory with
``MSImagingExperiment.fromExperiment(disc, region)``.

Several threads can read one on-disc experiment at the same time, for example one per user of a web application.
The calls that release Python's interpreter lock are ``disc[i]``, ``disc[y, x]``, ``getSpectrum``,
``getCoordinates``, ``getSpectrumIndices``, ``get_peaks``, ``next()`` on an iterator, the constructor from a reader,
and the free functions ``extractIonImage``, ``extractIonImages`` and ``validate``. Opening a file
(``openImagingExperiment``, ``ImzMLImagingReader(...)``, ``BrukerTimsImagingReader(...)``) also releases it. The
other calls, such as ``len(disc)``, ``getGeometry``, ``getNrSpectra``, ``getExperimentalSettings`` and creating an
iterator, hold it.
``MSImagingExperiment.fromExperiment(disc, ...)`` reads the file with the lock held. Each iterator reads through a
cursor of its own and must be used by one thread only. To run one extraction over an on-disc experiment in several
threads, split the raster into regions, one thread per region, and not the list of windows: each call reads every
spectrum of its region.

``openImagingExperiment`` applies the :py:class:`~.PeakFileOptions` of the :py:class:`~.FileHandler` to an imzML
file as the in-memory imaging load does: the MS-level, retention-time and precursor filters are applied; an m/z,
intensity or ion mobility range is not applied. Options can also be given to a reader, which is then passed to the on-disc
class; ``ImzMLImagingReader`` also takes the path of an ``.ibd`` file that is not next to the ``.imzML`` file
(``ibd_path=...``). A spectrum that an MS-level, retention-time or precursor filter rejects is kept without peaks,
as when the file is loaded into memory, so spectrum indices stay the positions in the file:

.. code-block:: python
    :linenos:

    options = oms.PeakFileOptions()
    options.setMSLevels([2])
    reader = oms.ImzMLImagingReader("example.imzML", options)
    filtered = oms.OnDiscMSImagingExperiment(reader)
    print(len(filtered), filtered[0].size())

.. code-block:: output

    9 0

Bruker timsTOF imaging data
---------------------------

``openImagingExperiment`` also opens a Bruker timsTOF MALDI imaging ``.d`` directory or ``.d.zip`` archive on disc,
in a pyOpenMS that has :py:class:`~.BrukerTimsFile` (see :doc:`vendor_formats`). Spectrum ``i`` is the frame at
position ``i`` of the frame table in frame-id order. A data set with more than one ``z`` plane gives the geometry of
the lowest plane, with one warning. The :py:class:`~.PeakFileOptions` of the :py:class:`~.FileHandler` are not
applied: the data is read with the default :py:class:`~.BrukerTimsImagingFile.Config`, as ``loadImagingExperiment()``
reads it. For other options, construct a :py:class:`~.BrukerTimsImagingReader` with a ``BrukerTimsImagingFile.Config``
and pass it to :py:class:`~.OnDiscMSImagingExperiment`. The reader applies the frame and retention-time ranges, the
calibration state, the calibration strategy and the Bruker SDK path, and for TDF data the ion-mobility range and
pressure compensation. A frame outside the frame or retention-time range is kept without peaks. Some options are
accepted without effect, such as ``export_mode`` (the reader uses ``FRAME``) and ``load_ms1`` and ``load_ms2`` (the
reader reads MS1 and MS2 frames, as with ``True``). Options that the reader rejects, such as centroiding, raise
``RuntimeError`` at construction when they are not at their default. The documentation of the class lists every
option. A ``.d.zip`` archive is unpacked into the temporary directory of OpenMS (the directory in the environment
variable ``OPENMS_TMPDIR``, if it is set) when it is opened, and the unpacked copy takes disc space until the reader
is destroyed: the on-disc experiment, its copies and its iterators keep the reader alive. With ``strict_imaging_only`` (the default), the archive of a
run that is not MALDI imaging is rejected before it is unpacked; only its analysis database is extracted for this check.

Opening a Bruker run on disc reads the frame table and the coordinates, and no peak data. This took 4 to 31 ms and
about 0.3 to 1.4 kB per frame on runs of 276 to 3,579 frames, plus about 18 MB once for the first Bruker run a process
opens. Every pass over TDF data on disc decodes the frames again: one extraction over a run of 3,579 frames took
1.5 s with 20 windows and 1.6 s with 200 windows on disc, against 0.03 s and 0.2 s in memory. For repeated extractions on a
run that fits in memory, the in-memory experiment is therefore faster. For TDF data the reader maps
``analysis.tdf_bin`` into memory: as frames are read, the resident memory of the process grows by up to the size of
that file, in file-backed pages that the operating system can drop; no peaks are kept.

TDF data stores the ion mobility (1/K0) of every peak, so an ion image can be extracted for a window in m/z and ion
mobility. ``PeakWindow.fromPpm`` and ``PeakWindow`` take the ion mobility range as ``im_lo`` and ``im_hi``:

.. code-block:: python
    :linenos:

    disc = oms.FileHandler().openImagingExperiment("my_tissue.d")
    window = oms.PeakWindow.fromPpm(760.585, 5.0, im_lo=1.40, im_hi=1.45)
    ion = oms.extractIonImage(disc, window)
    print(ion.get_data().shape)

    config = oms.BrukerTimsImagingFile.Config()
    config.inner_config.frame_id_min = 1
    config.inner_config.frame_id_max = 1000
    first_frames = oms.OnDiscMSImagingExperiment(oms.BrukerTimsImagingReader("my_tissue.d", config))

The example reads ``my_tissue.d``; use a data set of your own instead. TSF data has no ion mobility: there,
``extractIonImage`` and ``extractIonImages`` with a window that bounds the ion mobility raise ``RuntimeError`` for a
spectrum that has peaks.

Writing imzML
*************

``ImzMLFile().store()`` writes an :py:class:`~.MSImagingExperiment` as a pair of ``.imzML`` and ``.ibd`` files:

.. code-block:: python
    :linenos:

    oms.ImzMLFile().store("copy.imzML", img)

A spectrum that a load option emptied (meta value ``filtered_by_load_option``) is not written. The stored file then
has fewer spectra than the experiment: in a reload, the spectra after the first one left out have lower spectrum
indices, and the raster is computed from the written spectra only, so it can be smaller than the raster of the
experiment and can start at another file coordinate, which changes the pixel coordinates of the reloaded spectra
(their file coordinates stay the same on an axis whose smallest coordinate over the written spectra is 1 or more; any other axis is
shifted so that it starts at 1). ``img[i] = s`` and ``img[y, x] = s`` with a spectrum ``s`` that has peaks
remove the meta value, and ``img[i] = s`` keeps the coordinate keys of spectrum ``i``, so the new spectrum is written
at the position it replaces. Peaks added in place through ``spectrum_view`` or ``experiment_view`` keep the meta
value, and such a spectrum is not written. Storing an experiment in which every spectrum is filtered raises a
``RuntimeError``, because no spectrum is left to write.

The :term:`TOPP tools` and :term:`TOPPView` do not read imzML files yet.
