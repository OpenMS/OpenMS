Vendor Formats
==============

OpenMS reads two vendor formats directly, without a conversion to {term}`mzML` first: Thermo
Fisher `.raw` files and Bruker timsTOF `.d` directories. The OpenMS installers and the pyOpenMS
wheels include both readers. For all other vendor formats, convert the data to mzML first, for
example with ProteoWizard's `msconvert`.

## Thermo Fisher `.raw`

OpenMS reads `.raw` files with Thermo's RawFileReader library, which runs on .NET. It needs
the **.NET 8 runtime** (or newer). How to install it, and how to point OpenMS to a runtime in a
non-standard location with `DOTNET_ROOT`, is described in *Reading Thermo Fisher RAW files* on
the installation page for [Linux](/about/installation/installation-on-gnu-linux.md#reading-thermo-fisher-raw-files),
[macOS](/about/installation/installation-on-macos.md#reading-thermo-fisher-raw-files) and
[Windows](/about/installation/installation-on-windows.md#reading-thermo-fisher-raw-files).

RawFileReader reading tool. Copyright © 2016 by Thermo Fisher Scientific, Inc. All rights
reserved.

### Converting with FileConverter

[FileConverter](https://archive.openms.de/openms/Documentation/nightly/latest/html/TOPP_FileConverter.html)
converts `.raw` files with one of two readers, chosen with `-RawToMzML:reader`:

| | `inprocess` | `external` |
| --- | --- | --- |
| Default on | Linux and macOS | Windows |
| Reader | built into OpenMS | ThermoRawFileParser, run as a separate program |
| Needs | .NET 8 | on Windows the .NET Framework that Windows includes; on Linux and macOS mono, which the OpenMS packages do not include |
| Output | every format FileConverter writes | mzML only |

The Windows installer puts ThermoRawFileParser on the `PATH`, so the external reader works
there without further setup. Elsewhere, give its location with `-RawToMzML:ThermoRaw_executable`
and the mono executable with `-RawToMzML:NET_executable`.

Both readers apply Thermo's peak picking by default, so the output holds centroided spectra.
`-RawToMzML:no_peak_picking` keeps the spectra as they were acquired, and
`-RawToMzML:include_noise` adds the noise data.

```bash
FileConverter -in sample.raw -out sample.mzML
```

### Reading `.raw` in other tools

These tools also accept `.raw` files as input:
CometAdapter, FeatureFinderCentroided, FeatureFinderIdentification, FeatureFinderLFQ,
FeatureFinderMetabo, FeatureFinderMetaboIdent, FeatureFinderMultiplex, FLASHDeconv,
IsobaricAnalyzer, MassTraceExtractor, MetaboliteSpectralMatcher, MS1LabeledWorkflow,
NucleicAcidSearchEngine, OpenPepXL, OpenSwathPeakMapExtractor, OpenSwathWorkflow, ProSE,
ProteomicsLFQ, SageAdapter and SimpleSearchEngine.

They read with the built-in reader, on every platform, so they need the .NET 8 runtime on
Windows as well. Like FileConverter, they apply Thermo's peak picking, so they process
centroided spectra. To process the spectra as they were acquired, which for most Orbitrap
methods means profile MS1 spectra, convert the `.raw` file with
`FileConverter -RawToMzML:no_peak_picking` first and use the mzML.

```{note}
OpenNuXL also accepts `.raw` files. It converts them with ThermoRawFileParser, like the
external reader of FileConverter, so on Linux and macOS it needs mono.
```

## Bruker timsTOF `.d`

OpenMS reads the `.d` directories of timsTOF instruments (TDF format, with an `analysis.tdf`
file) with the [opentims](https://github.com/michalsta/opentims) library. A `.d` directory
packed into a ZIP archive (`.d.zip`) can be given instead; it is unpacked into a temporary
directory while the tool runs, so that directory needs space for the unpacked data.

Other Bruker data in `.d` directories cannot be read, and the tools say so: TSF data
(`analysis.tsf`, timsTOF without ion mobility separation, e.g. most MALDI imaging runs), BAF
data (`analysis.baf`, QTOF instruments), and TDF data of early timsTOF software whose frames
are not zstd-compressed. Convert such runs to mzML with another tool first.

Bruker's SDK is not needed: OpenMS computes m/z and ion mobility (1/K0) from the calibration
stored in the file. If Bruker's SDK library (`timsdata.dll` or `libtimsdata.so`) is
installed, set the environment variable `OPENMS_BRUKER_SDK_PATH` to the library's path to
convert ion mobility with Bruker's own code instead. OpenMS opens the SDK with the run's latest
calibration state only, so it is used only when that is what is requested: for a run with
calibration states read with `-bruker:calibration_state 0` (the calibration of the acquisition)
or an older state, OpenMS uses its own calibration models instead, and the log says so.

If the run was recalibrated, by timsControl during acquisition (online lock mass calibration)
or later by DataAnalysis, MetaboScape or TASQ, the recalibration is stored as a calibration
state in `calibration.sqlite` in the `.d` directory. By default the latest state is applied, as
by Bruker's SDK. m/z and ion mobility each fall back to the calibration of the acquisition, with
a warning, if the latest state cannot be used for them, and without Bruker's SDK both do if
`calibration.sqlite-wal` holds changes not yet merged into `calibration.sqlite` (opening and
closing the run in Bruker software merges them). FileConverter, CometAdapter and PeakPickerIM
select another state with `-bruker:calibration_state <Id>` (an error if it cannot be applied),
or the calibration of the acquisition with `-bruker:calibration_state 0`; the log lists the states of a run. The other
tools apply the latest state: to process a run with the calibration of the acquisition in
them, convert it to mzML first with `FileConverter -bruker:calibration_state 0`. The m/z of DDA
precursors keeps the calibration of the acquisition.

The calibration used for each axis is recorded: mzML files written from `.d` input have the
userParams `bruker_mz_calibration` and `bruker_im_calibration` in their `run` element, with
values such as `calibration state 2 (DataAnalysis)`, `acquisition (MzCalibration table)`,
`acquisition (TimsCalibration table)`, `acquisition (linear, GlobalMetadata)` or
`Bruker SDK (acquisition calibration)`. TSF data (no ion mobility) gets `bruker_mz_calibration`
only.

These tools accept `.d` and `.d.zip` input:
CometAdapter, FeatureFinderIdentification, FeatureFinderLFQ, FeatureFinderMetaboIdent,
FileConverter, IonMobilityBinning, MetaboliteSpectralMatcher, NucleicAcidSearchEngine,
OpenSwathPeakMapExtractor, OpenSwathWorkflow, PeakPickerIM, ProSE, ProteomicsLFQ,
SageAdapter, SimpleSearchEngine and TransitionListEvidenceFilter.

The acquisition type is detected from the file:

- **DDA-PASEF**: one MS1 spectrum per frame, which stores the ion mobility of every peak, and
  one MS2 spectrum per precursor with a single ion mobility value.
- **DIA-PASEF**: MS1 as above, and one MS2 spectrum per frame and isolation window, which
  stores the ion mobility of every peak.
- **Without PASEF precursors or isolation windows** (e.g. MS1-only MALDI runs): MS1 as above.

MALDI imaging runs (`.d` or `.d.zip`) are not read by these tools: as a list of spectra they
would lose their pixel positions. (Only PeakPickerIM, which reads raw frames by default, reads
their frames, without the positions.) In the library and in pyOpenMS,
`FileHandler::loadImagingExperiment` loads them into an `MSImagingExperiment`.

FileConverter, CometAdapter and PeakPickerIM have `bruker:` options to change this, for
example `-bruker:export_mode` to force the per-precursor layout (`spectrum`) or raw frames
(`frame`). FileConverter can also skip the MS1 or the MS2 spectra (`-bruker:load_ms1 false`,
`-bruker:load_ms2 false`),
recalibrate m/z, aggregate neighbouring frames and centroid along the ion mobility axis; see
its documentation. ProteomicsLFQ
centroids the MS1 frames along the ion mobility axis before feature detection. The other
tools read with the default settings.

To convert a `.d` directory to mzML:

```bash
FileConverter -in sample.d -out sample.mzML
```

A whole run in memory takes a multiple of the size of the `.d` directory. With
`-process_lowmemory` FileConverter writes the spectra as it reads them, and gives the same
mzML file:

```bash
FileConverter -in sample.d -out sample.mzML -process_lowmemory
```

This works for cachedMzML output (`-out sample.cachedMzML`) as well.

## pyOpenMS

pyOpenMS reads both formats as well; see
[Vendor formats](https://pyopenms.readthedocs.io/en/latest/user_guide/vendor_formats.html) in
the pyOpenMS user guide.
