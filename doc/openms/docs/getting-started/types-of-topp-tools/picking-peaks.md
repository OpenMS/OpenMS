Picking Peaks
============

For low resolution data, consider to smooth the data first ([Smoothing raw data](/tutorials/toppview-user-tutorial/smoothing-raw-data.md)) and subtract
the baseline ([Subtracting a baseline from a spectrum](/tutorials/toppview-user-tutorial/subtracting-a-baseline-from-a-spectrum.md)) before peak picking.

TOPP offers these tools for picking peaks:

| Tool | Description |
|------|-------------|
| `PeakPickerHiRes` | Picks peaks in high-resolution profile data (e.g. Orbitrap, FT-ICR). |
| `PeakPickerIterative` | Starts from the peaks of PeakPickerHiRes and iteratively improves their centers and borders. Tested mainly on high-resolution TOF data. |
| `PeakPickerIM` | Picks peaks in the ion mobility dimension of LC-IMS-MS data. |

This tutorial explains the **PeakPickerHiRes**. Use the file `peakpicker_tutorial_2.mzML` from the examples data (select **File** > **Open example data**).

The main parameter is the minimal signal-to-noise ratio for a peak to be picked (`algorithm:signal_to_noise`). The
default of `0` turns the noise estimation off, so that no peak is rejected because of its signal-to-noise ratio. If noise is picked as well, set it to a higher
value, e.g. `1` or `2`.

To store the width of each picked peak, set `algorithm:report_FWHM` to `true`. To check a width, use the
[measuring tool](/getting-started/visualize-with-openms/views-in-toppview.md#action-modes-and-their-uses) to determine
the `fwhm` of one or several representative peaks in the profile data.

If the peak picker misses peaks because data points are missing in the profile, consider raising the advanced parameter
`algorithm:spacing_difference`, or set `algorithm:allow_missing_flank` to `true`.
