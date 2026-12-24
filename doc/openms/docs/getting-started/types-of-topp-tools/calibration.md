Calibration
===========

OpenMS offers two tools for mass calibration: an external and an internal calibration. **InternalCalibration** needs
picked (centroided) data. **ExternalCalibration** works on both profile and picked data.

The external calibration (**ExternalCalibration**) applies a calibration function that you already know, e.g. from
calibrant spectra measured on the same instrument. The function gives the mass error in ppm and can be constant
(`-offset`), linear (`-slope`) or quadratic (`-power`) in m/z. It is the same for all spectra.

The internal calibration (**InternalCalibration**) uses reference masses in the spectra to correct the m/z values
using a linear or quadratic function. The reference masses are either peptide identifications (`-cal:id_in`) or lock
masses (`-cal:lock_in`). By default, a function is fitted for each spectrum from the reference masses in a retention time
window around it (`-RT_chunking`), so it can also correct an error that changes over time.
A linear function needs at least two reference peaks in this window, a quadratic one at least three.

In a typical setting one would first pick the data, then correct a known mass error with ExternalCalibration, and then
perform the InternalCalibration:

```bash
PeakPickerHiRes -in raw.mzML -out picked.mzML
ExternalCalibration -in picked.mzML -out picked_ext.mzML -offset -5
InternalCalibration -in picked_ext.mzML -out picked_calibrated.mzML -cal:lock_in lock_masses.csv
```

An `-offset` of `-5` means that the observed m/z values are 5 ppm too small. They are increased by 5 ppm.

Each line of `lock_masses.csv` holds the m/z, the MS level and the charge of one lock mass, separated by commas:

```
# lock mass at 574 m/z at MS1 with charge 2
574.345, 1, 2
```
