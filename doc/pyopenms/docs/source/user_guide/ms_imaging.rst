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

An :py:class:`~.MSImagingExperiment` is also a container of its pixels: ``len(img)`` is the number of pixels, and
``img[i]`` and a ``for`` loop return the spectra in the order of the pixels of the geometry. This is not always the
order of the spectra in the file, because the geometry leaves out spectra without a pixel, such as those of other
planes. Without a geometry, an experiment has no pixels, even if it holds spectra.

.. code-block:: python
    :linenos:

    print(len(img))
    print(sum(spectrum.size() for spectrum in img))

.. code-block:: output

    9
    75591

``img[i]`` and ``getSpectrum(x, y)`` return copies, so changing them does not change the experiment. To change a
spectrum in place, use ``spectrum_view(i)`` or ``spectrum_view(x, y)``:

.. code-block:: python
    :linenos:

    img.spectrum_view(0, 0).setMetaValue("checked", "yes")
    print(img.getSpectrum(0, 0).getMetaValue("checked"))

.. code-block:: output

    yes

Likewise, ``experiment_view()`` and ``geometry_view()`` give access to the spectra and the geometry that the
experiment holds, whereas ``getMSExperiment()`` and ``getGeometry()`` return copies of them.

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

``get_data()`` returns a copy. ``data_view()`` returns a view of the same shape that shares its memory with the
image, so that the image can be changed in place, for example to normalize it:

.. code-block:: python
    :linenos:

    view = ion.data_view()
    view /= view.max()
    print(ion.get_data().max())

.. code-block:: output

    1.0

A region limits the image to part of the pixels. Regions belong to the geometry, so add them through
``geometry_view()``:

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

``len(on_disc)``, ``on_disc[i]`` and a ``for`` loop follow the pixels, as they do for an
:py:class:`~.MSImagingExperiment`; every access reads the spectrum from the ``.ibd`` file. ``getNrSpectra()`` and
``getSpectrum(i)`` count all spectra of the file instead, so ``on_disc[i]`` and ``getSpectrum(i)`` can be different
spectra.

Bruker timsTOF imaging data
***************************

:py:class:`~.BrukerTimsImagingFile` reads the ``.d`` directory (or ``.d.zip`` archive) of a MALDI imaging run of a
timsTOF instrument into an :py:class:`~.MSImagingExperiment`. Each frame becomes the spectrum of one pixel, and
the pixel coordinates come from the metadata of the run. Like :py:class:`~.BrukerTimsFile` (see
:doc:`vendor_formats`), it is only available if OpenMS was built with ``WITH_OPENTIMS``, which holds for the
pyOpenMS wheels. The example reads ``my_imaging_run.d``; use one of your own data sets instead.

.. code-block:: python
    :linenos:

    if oms.BrukerTimsImagingFile.isImagingDataset("my_imaging_run.d"):
        tims_img = oms.BrukerTimsImagingFile().load("my_imaging_run.d")
        ion = tims_img.extractIonImage(450.0, 10.0)

Data sets with more than one section (several values of ``z``) are not supported. A
:py:class:`~.BrukerTimsImagingFile.Config` passed to ``load`` changes how the frames are read: its
``inner_config`` is a :py:class:`~.BrukerTimsFile.Config`. If that limits the frames that are read, for example
with ``frame_id_min`` and ``frame_id_max``, the pixels of the other frames are missing from the image.

Writing imzML
*************

``ImzMLFile().store()`` writes an :py:class:`~.MSImagingExperiment` as a pair of ``.imzML`` and ``.ibd`` files:

.. code-block:: python
    :linenos:

    oms.ImzMLFile().store("copy.imzML", img)

The :term:`TOPP tools` and :term:`TOPPView` do not read imzML files yet.
