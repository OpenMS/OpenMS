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

A region limits the image to part of the pixels. Regions belong to the geometry, so add them to a copy of it and
set the copy:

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
(their file coordinates stay the same).

The :term:`TOPP tools` and :term:`TOPPView` do not read imzML files yet.
