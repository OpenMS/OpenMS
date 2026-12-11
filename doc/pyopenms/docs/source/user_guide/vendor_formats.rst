Vendor Formats
==============

pyOpenMS reads three vendor formats directly, without a conversion to :term:`mzML`: Thermo Fisher
``.raw`` files, Bruker timsTOF ``.d`` directories and SCIEX TripleTOF SWATH ``.wiff`` files. The
pyOpenMS wheels include all three readers. A pyOpenMS built from source has them only if OpenMS was
built with ``WITH_THERMO_RAW``, ``WITH_OPENTIMS`` and ``WITH_SCIEX_WIFF`` (the default), so code that
may run on such a build should check for them:

.. code-block:: python
    :linenos:

    import pyopenms as oms

    print(hasattr(oms, "ThermoRawFile"), hasattr(oms, "BrukerTimsFile"), hasattr(oms, "SciexWiffFile"))

The examples below read ``my_run.raw``, ``my_run.d`` and ``my_run.wiff``; use one of your own files instead.

Thermo Fisher .raw
******************

The reader uses Thermo's RawFileReader library, which runs on .NET. It needs the **.NET 8
runtime** (or newer), which you can install from the `.NET download page
<https://dotnet.microsoft.com/download>`_ or with your package manager. If the runtime is
installed in a non-standard location, set the environment variable ``DOTNET_ROOT`` to the
directory that contains the ``dotnet`` executable and the ``shared`` sub-directory. Everything
else the reader needs comes with the wheel.

:py:class:`~.FileHandler` reads ``.raw`` files like any other format. It applies Thermo's peak
picking, as the TOPP tool FileConverter does by default, so it returns centroided spectra:

.. code-block:: python
    :linenos:

    exp = oms.MSExperiment()
    oms.FileHandler().loadExperiment("my_run.raw", exp)
    print(exp[0].getMSLevel(), exp[0].getType())

.. code-block:: output

    1 SpectrumType.CENTROID

:py:class:`~.ThermoRawFile` returns the spectra as they were acquired, which for most
:term:`Orbitrap` methods means profile :term:`MS1` spectra. Its options set, among other
things, whether it applies Thermo's peak picking:

.. code-block:: python
    :linenos:

    reader = oms.ThermoRawFile()
    acquired = oms.MSExperiment()
    reader.load("my_run.raw", acquired)
    print(acquired[0].getMSLevel(), acquired[0].getType())

    options = reader.getOptions()
    options.centroid = True
    reader.setOptions(options)
    centroided = oms.MSExperiment()
    reader.load("my_run.raw", centroided)
    print(centroided[0].getMSLevel(), centroided[0].getType())

.. code-block:: output

    1 SpectrumType.PROFILE
    1 SpectrumType.CENTROID

The other fields of :py:class:`~.ThermoRawFileOptions` add the charges the instrument assigned
to centroided peaks (``charge_data``), the noise data (``noise_data``) and the traces of other
detectors such as UV (``all_detectors``). ``preserve_trailers``, ``instrument_methods`` and
``checksum``, which are on by default, keep the scan trailers, the instrument method and a SHA-1
checksum of the file.

Bruker timsTOF .d
*****************

:py:class:`~.BrukerTimsFile` reads the ``.d`` directories of timsTOF instruments. It also reads
a ``.d`` directory packed into a ZIP archive (``.d.zip``), which it unpacks into a temporary
directory. ``load`` returns a new :py:class:`~.MSExperiment`:

.. code-block:: python
    :linenos:

    reader = oms.BrukerTimsFile()
    exp = reader.load("my_run.d")

For DDA-PASEF data, the experiment holds one :term:`MS1` spectrum per frame, which stores the ion
mobility (1/K0) of every peak in a float data array, and one :term:`MS2` spectrum per precursor with a
single ion mobility value. For DIA-PASEF data, it holds one :term:`MS2` spectrum per frame and isolation
window, again with the ion mobility of every peak.

.. code-block:: python
    :linenos:

    ms1 = next(s for s in exp if s.getMSLevel() == 1)
    print(ms1.containsIMData(), ms1.getFloatDataArrays()[0].getName())
    ms2 = next(s for s in exp if s.getMSLevel() == 2)
    print(ms2.getDriftTimeUnit())

.. code-block:: output

    True raw inverse reduced ion mobility array
    DriftTimeUnit.VSSC

A :py:class:`~.BrukerTimsFile.Config` changes how the data is read. For a database search, for
example, the :term:`MS1` spectra are not needed:

.. code-block:: python
    :linenos:

    config = oms.BrukerTimsFile.Config()
    config.load_ms1 = False
    ms2_only = reader.load("my_run.d", config)

``export_mode`` selects the layout: ``AUTO`` (the default) detects DDA or DIA, ``SPECTRUM``
forces the per-precursor layout and ``FRAME`` returns the raw frames. Other fields control m/z
recalibration, frame aggregation and centroiding along the ion mobility axis.
:py:class:`~.FileHandler` reads ``.d`` directories with the default configuration.

Bruker's SDK is not needed: m/z and ion mobility are computed from the calibration stored in the
file. If the run was recalibrated, by timsControl during acquisition (online lock mass calibration) or
later by DataAnalysis, MetaboScape or TASQ, the recalibration is stored as a calibration state in
``calibration.sqlite`` in the ``.d`` directory. By default the latest state is applied, as by Bruker's
SDK. If the SDK is used, it applies that state to both m/z and ion mobility. Without it (or if it cannot
be loaded), m/z and ion mobility each fall back to the calibration of the acquisition, with a warning, if
the latest state cannot be used for them (for example a calibration model that OpenMS does not support),
and both do if ``calibration.sqlite-wal`` holds changes not yet merged into ``calibration.sqlite``
(opening and closing the run in Bruker software merges them).
``config.calibration_state`` selects another state by its Id (an error if it cannot be applied), or ``0``
the calibration of the acquisition; the log lists the states of a run. The m/z of DDA precursors, stored in
the calibration of the acquisition, follow the state applied to m/z, except for an online lock mass state of
timsControl (meta value ``bruker_precursor_mz_calibration``; ``config.calibration_state_precursors = False`` keeps
the stored values).
The calibration of each axis is recorded in the meta values
``bruker_mz_calibration`` and ``bruker_im_calibration`` of the experiment (e.g.
``exp.getMetaValue("bruker_mz_calibration")`` gives ``"calibration state 2 (DataAnalysis)"``), which
mzML files keep. :py:class:`~.FileHandler`, and the OpenMS tools that read ``.d`` input
through it, apply the latest state; to process a run with the calibration of the acquisition there,
convert it first with ``FileConverter -bruker:calibration_state 0`` (FileConverter, CometAdapter and
PeakPickerIM have the option ``bruker:calibration_state``). If Bruker's SDK library (``timsdata.dll``
or ``libtimsdata.so``) is installed, set ``config.bruker_sdk_path``, or the environment variable
``OPENMS_BRUKER_SDK_PATH``, to its path to convert ion mobility with Bruker's own code. OpenMS opens
the SDK with the run's latest calibration state only, so it is used only when that is what is
requested: for a run with calibration states read with ``config.calibration_state = 0`` (the
calibration of the acquisition) or an older state, OpenMS uses its own calibration models instead, and
the log says so.

SCIEX .wiff (TripleTOF SWATH)
*****************************

:py:class:`~.SciexWiffFile` reads the ``.wiff`` files of SCIEX TripleTOF instruments that were
acquired in SWATH (DIA) mode. The spectra themselves are stored in a second file, the ``.wiff.scan``,
which must lie next to the ``.wiff`` file under the same name (``my_run.wiff`` and
``my_run.wiff.scan``). No SCIEX software or runtime is needed:

.. code-block:: python
    :linenos:

    reader = oms.SciexWiffFile()
    print(reader.scanFilePath("my_run.wiff"))  # my_run.wiff.scan
    exp = oms.MSExperiment()
    reader.load("my_run.wiff", exp)

The experiment holds the :term:`MS1` and SWATH :term:`MS2` spectra in the order in which they were
acquired. The precursor of each :term:`MS2` spectrum is the centre of its SWATH window, with the
isolation window offsets set to half its width, as it was acquired, and the activation method
beam-type collision-induced dissociation (``Precursor.ActivationMethod.HCD``, MS:1000422, as msconvert writes it
for these instruments). The native IDs have the form ``sample=1 period=1 cycle=<c> experiment=<e>``, as
with msconvert.

OpenSWATH reads these windows as they are, but SCIEX SWATH methods usually let neighbouring windows
overlap (typically by about 1 Th), which ``OpenSwathWorkflow`` refuses by default ("Extraction windows
overlap"). When all neighbouring windows overlap by the same amount, pass that overlap as
``-min_upper_edge_dist`` (e.g. ``-min_upper_edge_dist 1`` for an overlap of 1 Th; ``-force`` is then
not needed): the extraction of each window then ends that far below its upper edge, where the next
window begins, and precursors within that distance of the upper edge of the highest window are not
extracted at all. When that matters, or when the overlaps differ, give non-overlapping extraction
windows with ``-swath_windows_file`` instead.

The time-of-flight profile data are always centroided. The centroider is the one of the `andes
<https://github.com/bigbio/andes>`_ project, from which the reader is ported; the intensity of a peak
is the area of its profile peak, so it differs from the intensities that SCIEX software (and msconvert
with vendor peak picking) report. The ``total ion current`` meta value of a spectrum is the total ion
current the instrument recorded, not the sum of the centroid intensities, so the two are on different
scales (on a PXD030304 run the recorded value was a few hundred times the sum). An isolated profile
sample, a single time-of-flight bin with no other signal next to it (mostly a single ion), gives no
centroid, as in andes: on a PXD030304 run such samples hold about 42% of the :term:`MS2` and 5% of the
:term:`MS1` detector counts, which no peak of the output represents, so very weak fragments can be
missing. ``transform`` streams the spectra to a consumer instead of loading
them all, and :py:class:`~.FileHandler` reads ``.wiff`` files like any other format.
``SciexWiffFile.isWiff(path)`` is a cheap check, reading no more than the first bytes, whether a path
has the ``.wiff`` extension and is a Compound File Binary (OLE2) container. It does not guarantee that
``load`` succeeds: that still fails, for example, for a data-dependent run, a missing ``.wiff.scan`` file
or a truncated container.

Only single-sample, single-period ``.wiff`` files are read. A ``.wiff`` file that holds several
samples (or several acquisition periods), or whose ``.wiff.scan`` holds data beyond its scan index,
is refused with an error instead of being converted silently with only its first sample: convert
it with msconvert, which writes each sample to its own mzML file. A scan index that does not match the
``.wiff.scan`` file or the acquisition cycle (a sign of a missing entry, after which every scan would
be assigned to the wrong SWATH window) is refused as well.

Not supported are data-dependent (IDA) runs, triple quadrupole and QTRAP data, ZenoTOF ``.wiff2``
files and compressed ``.wiff`` files; convert them with msconvert.
