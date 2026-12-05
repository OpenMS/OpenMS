Mass Spectrometry Imaging
=========================

pyOpenMS reads and writes imzML, the standard format for mass spectrometry imaging data. An imzML data set
consists of two files with the same name: the ``.imzML`` file holds the metadata and the position of every pixel,
the ``.ibd`` file the peak data. Keep both in the same directory.
MALDI imaging runs of Bruker timsTOF instruments can be read directly as well, see
`Bruker timsTOF MALDI imaging`_ below.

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

Iterating over the pixels
*************************

An :py:class:`~.MSImagingExperiment` behaves like a list of its pixels: ``len(img)`` is the number of pixels
of the geometry, ``img[i]`` the spectrum of the i-th pixel and a ``for`` loop visits the pixels in that order.

.. code-block:: python
    :linenos:

    print(len(img))
    print(sum(spectrum.size() for spectrum in img))

.. code-block:: output

    9
    75591

The pixel index is not the index of the spectrum in the file whenever the geometry skips or reorders spectra,
and an experiment without a geometry has no pixels (``len(img)`` is 0) even if it holds spectra;
``getNumberOfSpectra()`` counts those.

``img[i]`` and ``getSpectrum(x, y)`` return copies, so changing them leaves the experiment as it is. To change
a spectrum in place, take a view with ``spectrum_view(i)`` or ``spectrum_view(x, y)``:

.. code-block:: python
    :linenos:

    view = img.spectrum_view(0, 0)
    view.setMetaValue("note", "top-left pixel")
    print(img.getSpectrum(0, 0).getMetaValue("note"))

.. code-block:: output

    top-left pixel

In the same way ``experiment_view()`` and ``geometry_view()`` give access to the :py:class:`~.MSExperiment` and
the :py:class:`~.MSImagingGeometry` inside the experiment, where ``getMSExperiment()`` and ``getGeometry()``
return copies. A view is only valid as long as the object it was taken from is not replaced, e.g. by
``setMSExperiment()``.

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

``get_data()`` returns a copy. ``data_view()`` returns an array that shares its memory with the
:py:class:`~.IonImage`, so that writing to it changes the image, for example to scale it to its maximum:

.. code-block:: python
    :linenos:

    view = ion.data_view()
    view /= view.max()
    print(ion.get_data().max())

.. code-block:: output

    1.0

A region limits the image to part of the pixels. Regions belong to the geometry, so add them through
``geometry_view()`` (``getGeometry()`` returns a copy, which would have to be set again with ``setGeometry()``):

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

Bruker timsTOF MALDI imaging
****************************

:py:class:`~.BrukerTimsImagingFile` reads the ``.d`` directory (or a ``.d.zip`` archive of it) of a :term:`MALDI` imaging
run of a Bruker timsTOF instrument into an :py:class:`~.MSImagingExperiment`, with one spectrum per pixel. No
Bruker software is needed. The class exists only if pyOpenMS was built with ``WITH_OPENTIMS`` (the default, see
:doc:`vendor_formats`). The example reads ``my_imaging_run.d``; use one of your own runs instead.

.. code-block:: python
    :linenos:

    if oms.BrukerTimsImagingFile.isImagingDataset("my_imaging_run.d"):
        tims_img = oms.BrukerTimsImagingFile().load("my_imaging_run.d")
        geometry = tims_img.getGeometry()
        print(geometry.getWidth(), geometry.getHeight(), len(tims_img))

``isImagingDataset`` tells whether a path is a :term:`MALDI` imaging run; it returns ``False`` for a path that cannot be
read. The pixel coordinates start at 0 on both axes: the smallest x and y position of the run is subtracted.
The time at which a pixel was acquired is the meta value ``imzml:scan_start_time`` (in seconds) of its spectrum.
Only runs with a single section are read; ``load`` raises an error for a run with several z positions.

``BrukerTimsImagingFile.Config`` configures the reader. Its ``inner_config`` is the
``BrukerTimsFile.Config`` described in :doc:`vendor_formats`, e.g. to read only part of the frames:

.. code-block:: python
    :linenos:

    config = oms.BrukerTimsImagingFile.Config()
    config.inner_config.frame_id_max = 1000
    tims_img = oms.BrukerTimsImagingFile().load("my_imaging_run.d", config)

Pixels whose frame was not read are left out of the image without an error, so such an image is incomplete.
``export_mode``, ``load_ms1`` and ``load_ms2`` of ``inner_config`` are set by ``load``: every frame becomes one
spectrum.

Writing imzML
*************

``ImzMLFile().store()`` writes an :py:class:`~.MSImagingExperiment` as a pair of ``.imzML`` and ``.ibd`` files:

.. code-block:: python
    :linenos:

    oms.ImzMLFile().store("copy.imzML", img)

The :term:`TOPP tools` and :term:`TOPPView` do not read imzML files yet.
