Mass Spectrometry Imaging
=========================

pyOpenMS reads and writes imzML, the standard format for mass spectrometry imaging data, and reads the :term:`MALDI`
imaging runs of Bruker timsTOF instruments. An imzML data set consists of two files with the same name: the
``.imzML`` file holds the metadata and the position of every pixel, the ``.ibd`` file the peak data. Keep both in
the same directory.

Loading an imzML file
*********************

:py:class:`~.ImzMLFile` loads a data set into an :py:class:`~.MSImagingExperiment`, which holds one spectrum per
pixel and the geometry of the image. ``FileHandler().loadImagingExperiment()`` does the same and picks the
reader by the file type; ``FileHandler().loadExperiment()`` does not read imaging data.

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

Pixels and spectra
******************

An :py:class:`~.MSImagingExperiment` behaves like a list of its pixels: ``len(img)`` is the number of pixels,
``img[i]`` the spectrum of the i-th pixel (negative indices count from the end) and a loop visits the pixels in
the order of the geometry. Without a geometry it has no pixels, even if it holds spectra;
``getNumberOfSpectra()`` counts the spectra.

.. code-block:: python
    :linenos:

    print(len(img), img[-1].size())
    print(sum(spectrum.size() for spectrum in img))

.. code-block:: output

    9 8399
    75591

``img[i]``, ``getSpectrum(x, y)`` and the loop return copies, so changing such a spectrum does not change the
image. To change a spectrum in place, or to avoid the copy, take a view: ``spectrum_view(i)`` or
``spectrum_view(x, y)`` for one pixel, ``spectrum_views()`` for a list of all and ``iter_spectrum_views()`` to
loop over them.

.. code-block:: python
    :linenos:

    view = img.spectrum_view(0, 0)
    view.setMetaValue("checked", "yes")
    print(img.getSpectrum(0, 0).getMetaValue("checked"))

.. code-block:: output

    yes

In the same way, ``experiment_view()`` and ``geometry_view()`` give access to the :py:class:`~.MSExperiment` and
the geometry inside the image, where ``getMSExperiment()`` and ``getGeometry()`` return copies. A spectrum view
is valid until the list of spectra changes, for example by ``setMSExperiment()`` or by adding or sorting spectra
through ``experiment_view()``. See :doc:`ms_data` for more on views and copies.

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
:py:class:`~.IonImage`, which saves the copy for large images. Writing to that array changes the image but not
its mask, so use ``setIntensity(x, y, value)`` to set a pixel.

A region limits the image to part of the pixels. Regions belong to the geometry, so add them to a copy of it and
set the copy (or add them directly with ``img.geometry_view().addRegion(left)``):

.. code-block:: python
    :linenos:

    left = oms.MSImagingRegion.rectangle(1, "left", 0, 0, 1, 2)  # id, name, min x, min y, max x, max y
    geometry.addRegion(left)
    img.setGeometry(geometry)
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

``len(on_disc)``, ``on_disc[i]`` and a loop follow the pixels, as for an :py:class:`~.MSImagingExperiment`, and
read each spectrum from the file:

.. code-block:: python
    :linenos:

    print(len(on_disc), on_disc[0].size())

.. code-block:: output

    9 8399

Like :py:class:`~.MSImagingExperiment`, it maps only the plane ``z = 1`` to pixels: ``getSpectrumAtCoord`` raises
an error for other values of ``z``, and ``extractIonImage`` leaves those spectra out. ``getSpectrum(i)`` reads any
spectrum by its index in the file, which is not the pixel index of ``on_disc[i]``. ``getNrSpectra()`` counts
these spectra, and ``getIndex(i)`` returns the coordinates (``x``, ``y`` and ``z``) of one without reading the
peaks.

Writing imzML
*************

``ImzMLFile().store()`` writes an :py:class:`~.MSImagingExperiment` as a pair of ``.imzML`` and ``.ibd`` files:

.. code-block:: python
    :linenos:

    oms.ImzMLFile().store("copy.imzML", img)

Bruker timsTOF MALDI imaging
****************************

:py:class:`~.BrukerTimsImagingFile` loads a :term:`MALDI` imaging run of a timsTOF instrument, a ``.d`` directory or a
``.d.zip`` archive, into an :py:class:`~.MSImagingExperiment`. It takes the pixel positions from the run's
``MaldiFrameInfo`` table. The class is part of pyOpenMS only if OpenMS was built with opentims, which the
released packages are:

.. code-block:: python
    :linenos:

    if hasattr(oms, "BrukerTimsImagingFile"):
        reader = oms.BrukerTimsImagingFile()
        if reader.isImagingDataset("my_run.d"):
            img = reader.load("my_run.d")
            print(len(img))

``isImagingDataset`` tells whether a ``.d`` directory is a :term:`MALDI` imaging run. ``load`` raises an error for other
runs and for runs with more than one section (z position).

A :py:class:`~.BrukerTimsImagingFile.Config` changes how the run is read. Its ``inner_config`` is the
:py:class:`~.BrukerTimsFile.Config` described in :doc:`vendor_formats`, for example to limit the frames. Pixels
of frames that are not loaded are left out of the image.

.. code-block:: python
    :linenos:

    config = oms.BrukerTimsImagingFile.Config()
    config.inner_config.frame_id_max = 1000
    img = reader.load("my_run.d", config)

``FileHandler().loadImagingExperiment()`` reads these runs with the default configuration.

The :term:`TOPP tools` and :term:`TOPPView` do not read imaging data yet.
