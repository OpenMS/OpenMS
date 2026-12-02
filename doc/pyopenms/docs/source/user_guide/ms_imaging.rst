Mass Spectrometry Imaging
=========================

pyOpenMS reads and writes imzML, the standard format for mass spectrometry imaging data. An imzML data set
consists of two files with the same name: the ``.imzML`` file holds the metadata and the position of every pixel,
the ``.ibd`` file the peak data. Keep both in the same directory.

Loading an imzML file
*********************

:py:class:`~.ImzMLFile` loads a data set into an :py:class:`~.MSImagingExperiment`, which holds one spectrum per
pixel and the geometry of the image. :py:class:`~.FileHandler` does not read imzML.

The geometry is two-dimensional and covers the first plane (``z = 1``) of a data set. Spectra of other planes are
loaded too, and ``getMSExperiment()`` returns them, but pixel access, regions and ion images leave them out.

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
    print(geometry.getWidth(), geometry.getHeight(), img.getNumberOfSpectra())

.. code-block:: output

    3 3 9

Pixel coordinates start at 0. The spectrum of the top-left pixel is:

.. code-block:: python
    :linenos:

    spectrum = img.getSpectrum(0, 0)
    print(spectrum.size())

.. code-block:: output

    8399

An :py:class:`~.MSImagingExperiment` is also a container of its pixels: ``len(img)`` is the number of pixels,
``img[i]`` the spectrum of the i-th pixel (negative indices count from the end), and a ``for`` loop visits the
spectra of all pixels.

.. code-block:: python
    :linenos:

    print(len(img))
    total_ion_current = [sum(spectrum.get_peaks()[1]) for spectrum in img]

.. code-block:: output

    9

These indices follow the pixels of the geometry, not the spectra of the file. The two differ whenever the geometry
skips or reorders spectra, for example those of other planes. ``getNumberOfSpectra()`` counts the spectra, and an
experiment without a geometry has no pixels (``len(img)`` is 0) even if it holds spectra.

``img[i]``, iteration and ``getSpectrum(x, y)`` return copies. As on :py:class:`~.MSExperiment`, methods ending in
``_view`` return live views into the experiment instead, which avoids copying the peak data and lets edits land in
the experiment directly:

- ``spectrum_view(i)`` and ``spectrum_view(x, y)`` return the spectrum of a pixel, ``spectrum_views()`` a list of
  all of them, and ``iter_spectrum_views()`` iterates over them.
- ``experiment_view()`` returns the :py:class:`~.MSExperiment` with all spectra, including those without a pixel.
  Its indices are spectrum indices, as ``getRegionSpectrumIndices()`` returns them.
- ``geometry_view()`` returns the geometry.

A spectrum view is valid only until the spectra of the experiment are replaced, added, removed or sorted.

Ion images
**********

``extractIonImage`` sums, for every pixel, the intensities within a tolerance (in ppm) around an m/z value. The
result is an :py:class:`~.IonImage`, whose ``get_data()`` returns the image as a numpy array of shape (height,
width), for example to show it with matplotlib's ``imshow``. ``get_data()`` returns a copy; ``data_view()`` returns
a view of the intensities of the image without copying them. Writing to that array changes the image but not its
mask; use ``setIntensity(x, y, value)`` where the mask matters.

.. code-block:: python
    :linenos:

    ion = img.extractIonImage(450.0, 10.0)
    data = ion.get_data()
    print(data.shape)

.. code-block:: output

    (3, 3)

A region limits the image to part of the pixels. Regions belong to the geometry, so add them through
``geometry_view()``. ``getGeometry()`` returns a copy, which would have to be set again with ``setGeometry()``.

.. code-block:: python
    :linenos:

    left = oms.MSImagingRegion.rectangle(1, "left", 0, 0, 1, 2)  # id, name, min x, min y, max x, max y
    img.geometry_view().addRegion(left)
    ion_left = img.extractIonImage(450.0, 10.0, 1)
    print(ion_left.get_mask().sum())

.. code-block:: output

    6

``get_mask()`` tells which pixels of the image belong to the region.

Large data sets
***************

An :py:class:`~.OnDiscImzMLExperiment` keeps the peak data in the ``.ibd`` file and reads a spectrum only when it
is needed, so it can open data sets larger than the memory. It extracts ion images the same way:

.. code-block:: python
    :linenos:

    on_disc = oms.OnDiscImzMLExperiment()
    on_disc.open("example.imzML")
    ion = on_disc.extractIonImage(450.0, 10.0)
    spectrum = on_disc.getSpectrumAtCoord(1, 1)

``getSpectrumAtCoord`` takes the coordinates as imzML stores them, starting at 1, so ``(1, 1)`` is the pixel
that :py:class:`~.MSImagingExperiment` calls ``(0, 0)``.

Like :py:class:`~.MSImagingExperiment`, it maps only the plane ``z = 1`` to pixels: ``getSpectrumAtCoord`` raises
an error for other values of ``z``, and ``extractIonImage`` leaves those spectra out. ``getSpectrum(i)`` reads any
spectrum by its index, and ``getIndex(i)`` returns its coordinates (``x``, ``y`` and ``z``) without reading the
peaks.

In Python, ``len(on_disc)``, ``on_disc[i]`` and iteration follow the pixels, as on
:py:class:`~.MSImagingExperiment`, and read each spectrum from the disc. ``getNrSpectra()`` and ``getSpectrum(i)``
follow the spectra in the order of the file, so ``on_disc[i]`` and ``on_disc.getSpectrum(i)`` can be different
spectra. ``geometry_view()`` returns a live view of the geometry, for example to add a region.

Bruker timsTOF MALDI imaging
****************************

:py:class:`~.BrukerTimsImagingFile` loads the ``.d`` directory (or ``.d.zip`` archive) of a timsTOF MALDI imaging
run into an :py:class:`~.MSImagingExperiment` and builds the geometry from the pixel positions stored in the
run. It is part of pyOpenMS only if OpenMS was built with opentims (see :doc:`vendor_formats`).

.. code-block:: python
    :linenos:

    if hasattr(oms, "BrukerTimsImagingFile") and oms.BrukerTimsImagingFile.isImagingDataset("my_image.d"):
        img = oms.BrukerTimsImagingFile().load("my_image.d")
        ion = img.extractIonImage(450.0, 10.0)

``isImagingDataset`` tells whether a ``.d`` directory is an imaging run; ``load`` raises an error for other runs
and for data sets with more than one z section. A :py:class:`~.BrukerTimsImagingFile.Config` holds, as
``inner_config``, the :py:class:`~.BrukerTimsFile.Config` that controls how the frames are read (m/z
recalibration, centroiding and so on):

.. code-block:: python
    :linenos:

    inner = oms.BrukerTimsFile.Config()
    inner.bruker_sdk_path = "/path/to/libtimsdata.so"
    config = oms.BrukerTimsImagingFile.Config()
    config.inner_config = inner
    img = oms.BrukerTimsImagingFile().load("my_image.d", config)

``load`` always reads the raw frames of both MS levels, whatever ``export_mode``, ``load_ms1`` and ``load_ms2``
say. If ``inner_config`` restricts the frames, the pixels of the frames left out are missing from the image.

Writing imzML
*************

``ImzMLFile().store()`` writes an :py:class:`~.MSImagingExperiment` as a pair of ``.imzML`` and ``.ibd`` files:

.. code-block:: python
    :linenos:

    oms.ImzMLFile().store("copy.imzML", img)

The :term:`TOPP tools` and :term:`TOPPView` do not read imzML files yet.
