Mass Spectrometry Imaging
=========================

pyOpenMS reads and writes imzML, the standard format for mass spectrometry imaging data. An imzML data set
consists of two files with the same name: the ``.imzML`` file holds the metadata and the position of every pixel,
the ``.ibd`` file the peak data. Keep both in the same directory.

Loading an imzML file
*********************

:py:class:`~.ImzMLFile` loads a data set into an :py:class:`~.MSImagingExperiment`, which holds one spectrum per
pixel and the geometry of the image. ``FileHandler().loadImagingExperiment(filename, img)`` does the same and
detects the format from the file; ``loadExperiment`` rejects imaging formats.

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

Pixels as a container
*********************

An :py:class:`~.MSImagingExperiment` behaves like a list of its pixels: ``len(img)`` is the number of pixels,
``img[i]`` the spectrum of the i-th pixel and a loop visits the pixels in the order of the geometry.

.. code-block:: python
    :linenos:

    print(len(img), img[0].size(), img[-1].size())
    print(sum(spectrum.size() for spectrum in img))

.. code-block:: output

    9 8399 8399
    75591

``len()`` counts the pixels of the geometry, ``getNumberOfSpectra()`` the spectra. The two differ if the
geometry leaves spectra out, for example those of other planes, and an experiment without a geometry has no
pixels even if it holds spectra.

``img[i]`` and ``getSpectrum(x, y)`` return copies, so a change to them does not reach the experiment. As for
:py:class:`~.MSExperiment` (see :doc:`ms_data`), methods ending in ``_view`` return live views instead:
``spectrum_view(i)`` and ``spectrum_view(x, y)`` for a pixel's spectrum, ``experiment_view()`` for the underlying
:py:class:`~.MSExperiment` (indexed by spectrum, not by pixel) and ``geometry_view()`` for the geometry.

.. code-block:: python
    :linenos:

    copy = img[0]
    copy.setMSLevel(2)  # changes the copy only
    print(img[0].getMSLevel())

    img.spectrum_view(0, 0).setMSLevel(2)  # changes the spectrum in the experiment
    print(img[0].getMSLevel())
    img.spectrum_view(0, 0).setMSLevel(1)

.. code-block:: output

    1
    2

A spectrum view is valid only until the list of spectra is resized or reordered, for example by
``setMSExperiment``.

Ion images
**********

``extractIonImage`` sums, for every pixel, the intensities within a tolerance (in ppm) around an m/z value. The
result is an :py:class:`~.IonImage`, whose ``get_data()`` returns the image as a numpy array of shape (height,
width), for example to show it with matplotlib's ``imshow``. ``get_data()`` returns a copy; ``data_view()``
returns a writable view of the image's own data without copying it.

.. code-block:: python
    :linenos:

    ion = img.extractIonImage(450.0, 10.0)
    data = ion.get_data()
    print(data.shape)

.. code-block:: output

    (3, 3)

A region limits the image to part of the pixels. Regions belong to the geometry. ``getGeometry()`` returns a
copy, so add the region through ``geometry_view()``:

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

``len(on_disc)``, ``on_disc[i]`` and a loop follow the pixels of the geometry, as for
:py:class:`~.MSImagingExperiment`; every spectrum is read from the file when it is asked for. ``getNrSpectra()``
and ``getSpectrum(i)`` follow the spectra in the order of the file instead, so ``on_disc[i]`` and
``on_disc.getSpectrum(i)`` differ if the geometry leaves out or reorders spectra.

Like :py:class:`~.MSImagingExperiment`, it maps only the plane ``z = 1`` to pixels: ``getSpectrumAtCoord`` raises
an error for other values of ``z``, and ``extractIonImage`` leaves those spectra out. ``getSpectrum(i)`` reads any
spectrum by its index, and ``getIndex(i)`` returns its coordinates (``x``, ``y`` and ``z``) without reading the
peaks.

Writing imzML
*************

``ImzMLFile().store()`` writes an :py:class:`~.MSImagingExperiment` as a pair of ``.imzML`` and ``.ibd`` files:

.. code-block:: python
    :linenos:

    oms.ImzMLFile().store("copy.imzML", img)

Bruker timsTOF imaging runs
***************************

:py:class:`~.BrukerTimsImagingFile` reads the ``.d`` directory (or ``.d.zip`` archive) of a timsTOF :term:`MALDI`
imaging run into an :py:class:`~.MSImagingExperiment`. Every frame becomes the spectrum of one pixel; if the run was
acquired with ion mobility separation, the spectrum keeps the ion mobility of its peaks in a float data array.
The pixel coordinates come from the metadata of the run and are
shifted so that they start at 0. Like the other vendor readers (see :doc:`vendor_formats`), the class is missing
in a pyOpenMS built without ``WITH_OPENTIMS``. The example reads ``my_imaging_run.d``; use one of your own runs
instead.

.. code-block:: python
    :linenos:

    if oms.BrukerTimsImagingFile.isImagingDataset("my_imaging_run.d"):
        img = oms.BrukerTimsImagingFile().load("my_imaging_run.d")
        ion = img.extractIonImage(760.585, 10.0)

``isImagingDataset`` tells whether a run was acquired as an image and returns ``False`` for a path it cannot
read. ``load`` raises an error for other runs, and for runs with more than one section (``z`` position), because
the geometry is two-dimensional.

A :py:class:`~.BrukerTimsImagingFile.Config` changes how the run is read. Its ``inner_config`` is the
:py:class:`~.BrukerTimsFile.Config` of the frame reader, for example for calibration or centroiding; the frames
are always loaded one spectrum per frame. If it restricts the frames that are loaded, the pixels of the other
frames are missing from the image. Setting ``strict_imaging_only`` to ``False`` also accepts runs that are not
marked as imaging runs.

.. code-block:: python
    :linenos:

    config = oms.BrukerTimsImagingFile.Config()
    config.strict_imaging_only = False
    img = oms.BrukerTimsImagingFile().load("my_imaging_run.d", config)

``FileHandler().loadImagingExperiment`` reads these runs with the default configuration.

The :term:`TOPP tools` and :term:`TOPPView` do not read imzML files yet.
