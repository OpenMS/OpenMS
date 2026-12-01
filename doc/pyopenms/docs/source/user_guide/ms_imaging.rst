Mass Spectrometry Imaging
=========================

pyOpenMS reads and writes imzML, the standard format for mass spectrometry imaging data. An imzML data set
consists of two files with the same name: the ``.imzML`` file holds the metadata and the position of every pixel,
the ``.ibd`` file the peak data. Keep both in the same directory. MALDI imaging runs of Bruker timsTOF
instruments are read from their ``.d`` directories (see :ref:`below <bruker_maldi_imaging>`).

Loading an imzML file
*********************

:py:class:`~.ImzMLFile` loads a data set into an :py:class:`~.MSImagingExperiment`, which holds one spectrum per
pixel and the geometry of the image. ``loadExperiment()`` of :py:class:`~.FileHandler` does not read imzML.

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

The experiment is a container of its pixels: ``len(img)`` is the number of pixels, ``img[i]`` returns a copy of
the spectrum of the i-th pixel (in the order of the geometry), and a loop visits the spectra pixel by pixel.
``img.spectrum_view(x, y)`` returns the spectrum itself instead of a copy, so changes to it change the
experiment. Spectra that belong to no pixel are reachable through ``img.experiment_view()``, the
:py:class:`~.MSExperiment` inside.

.. code-block:: python
    :linenos:

    print(len(img))
    largest = max(spectrum.size() for spectrum in img)

.. code-block:: output

    9

Ion images
**********

``extractIonImage`` sums, for every pixel, the intensities within a tolerance (in ppm) around an m/z value. The
result is an :py:class:`~.IonImage`, whose ``get_data()`` returns the image as a numpy array of shape (height,
width), for example to show it with matplotlib's ``imshow``. The array is a copy; ``data_view()`` returns an
array that shares its memory with the image instead.

.. code-block:: python
    :linenos:

    ion = img.extractIonImage(450.0, 10.0)
    data = ion.get_data()
    print(data.shape)

.. code-block:: output

    (3, 3)

A region limits the image to part of the pixels. Regions belong to the geometry. ``getGeometry()`` returns a
copy of it, so add the region through ``geometry_view()``, which returns the geometry of the experiment itself:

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

``len(on_disc)``, ``on_disc[i]`` and a loop follow the pixels, as for :py:class:`~.MSImagingExperiment`, and read
each spectrum from the file. They differ from ``getNrSpectra()`` and ``getSpectrum(i)``, which follow the
spectra in the order of the file, when a data set has spectra without a pixel of their own (other planes,
coordinates outside the grid, or two spectra at one coordinate).

.. _bruker_maldi_imaging:

Bruker timsTOF MALDI imaging
****************************

:py:class:`~.BrukerTimsImagingFile` loads the ``.d`` directory of a timsTOF MALDI imaging run (or a ``.d.zip``
archive of it) into an :py:class:`~.MSImagingExperiment`, with one spectrum per pixel and the positions of the
pixels from the file. Like :py:class:`~.BrukerTimsFile` (see :doc:`vendor_formats`), it is missing in a pyOpenMS
build without ``WITH_OPENTIMS``. The example reads ``my_image.d``; use one of your own runs instead.

.. code-block:: python
    :linenos:

    if oms.BrukerTimsImagingFile.isImagingDataset("my_image.d"):
        img = oms.BrukerTimsImagingFile().load("my_image.d")
        ion = img.extractIonImage(450.0, 10.0)

A :py:class:`~.BrukerTimsImagingFile.Config`, passed to ``load()`` as second argument, changes how the frames are
read: its ``inner_config`` is a :py:class:`~.BrukerTimsFile.Config`. If that limits the frames, for example to a
range of frame ids, the pixels of the other frames are left out of the image. Runs with more than one section
(``z``) and, unless ``strict_imaging_only`` is switched off, runs that are not imaging runs are rejected.

``FileHandler().loadImagingExperiment(path, img)`` reads both formats and picks the reader by the type of the
file.

Writing imzML
*************

``ImzMLFile().store()`` writes an :py:class:`~.MSImagingExperiment` as a pair of ``.imzML`` and ``.ibd`` files:

.. code-block:: python
    :linenos:

    oms.ImzMLFile().store("copy.imzML", img)

The :term:`TOPP tools` and :term:`TOPPView` do not read imzML files yet.
