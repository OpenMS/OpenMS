Mass Spectrometry Imaging
=========================

pyOpenMS reads and writes imzML, the standard format for mass spectrometry imaging data. An imzML data set
consists of two files with the same name: the ``.imzML`` file holds the metadata and the position of every pixel,
the ``.ibd`` file the peak data. Keep both in the same directory.

Loading an imzML file
*********************

:py:class:`~.ImzMLFile` loads a data set into an :py:class:`~.MSImagingExperiment`, which holds one spectrum per
pixel and the geometry of the image. ``FileHandler().loadImagingExperiment(path, img)`` reads imzML as well;
``FileHandler().loadExperiment()`` does not.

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

``len(img)``, ``img[i]`` and iteration go over the pixels in the order of the geometry: ``img[i]`` is a copy of the
spectrum of the ``i``-th pixel, and ``len(img)`` is the number of pixels, which is 0 without a geometry.
``getNumberOfSpectra()`` counts the spectra. ``spectrum_view(i)`` and ``spectrum_view(x, y)`` return the spectrum
of a pixel without copying it, so that changes to it change ``img``.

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

``get_data()`` returns a copy. ``data_view()`` returns the same array without copying it; writing to it changes
the image, but not its mask (see below), so set single pixels with ``setIntensity(x, y, value)``.

A region limits the image to part of the pixels. Regions belong to the geometry. ``getGeometry()`` returns a copy
of it, so add the region to the copy and set the copy:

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

``img.geometry_view()`` returns the geometry itself instead of a copy, so ``img.geometry_view().addRegion(region)``
adds a region in one step.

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

``len(on_disc)``, ``on_disc[i]`` and iteration go over the pixels in the order of the geometry, as for
:py:class:`~.MSImagingExperiment`. ``on_disc[i]`` therefore takes a pixel index and ``getSpectrum(i)`` a spectrum
index, and ``len(on_disc)`` is the number of pixels while ``getNrSpectra()`` is the number of spectra. The two
differ if the file holds spectra of other planes or stores the pixels in another order.

Writing imzML
*************

``ImzMLFile().store()`` writes an :py:class:`~.MSImagingExperiment` as a pair of ``.imzML`` and ``.ibd`` files:

.. code-block:: python
    :linenos:

    oms.ImzMLFile().store("copy.imzML", img)

Bruker timsTOF MALDI imaging
****************************

:py:class:`~.BrukerTimsImagingFile` reads the ``.d`` directory (or ``.d.zip`` archive) of a timsTOF MALDI imaging
run into an :py:class:`~.MSImagingExperiment`. It takes the position of every pixel from the ``MaldiFrameInfo``
table of the data set and refuses data sets with more than one z section.
``FileHandler().loadImagingExperiment()`` reads these directories too.

.. code-block:: python
    :linenos:

    if oms.BrukerTimsImagingFile.isImagingDataset("my_run.d"):
        img = oms.BrukerTimsImagingFile().load("my_run.d")

A :py:class:`~.BrukerTimsImagingFile.Config` changes how the data is read. Its ``inner_config`` is the
:py:class:`~.BrukerTimsFile.Config` of the frame reader (see :doc:`vendor_formats`), for example for the
calibration and for centroiding. If it restricts the frames that are read, the pixels of the other frames are
left out and the image is incomplete. ``strict_imaging_only``, which is on by default, refuses data sets that are
not MALDI imaging runs.

The class is only available in builds with Bruker timsTOF support, which include the wheels from PyPI. Check with
``hasattr(oms, "BrukerTimsImagingFile")``.

The :term:`TOPP tools` and :term:`TOPPView` do not read imzML files yet.
