---
orphan: true
---
Profile data processing
======================

## Introduction

To find all peaks in the profile data:

1. Eliminate noise using a **NoiseFilter**.
2. The now smoothed profile data can be further processed by subtracting the baseline with the **BaselineFilter**.
3. Then use one of the **PeakPickers** to find all peaks in the baseline-reduced profile data.

![TOPP raw data](/_images/tutorials/topp/TOPP_raw_data.png)

There are two different smoothing filters: NoiseFilterGaussian and NoiseFilterSGolay. To use the Savitzky Golay filter,
or the **BaselineFilter** with non equally spaced profile data, e.g. TOF data, you have to generate equally spaced data
using the **Resampler** tool.

## Picking peaks with a PeakPicker

The **PeakPicker** tools allow for picking peaks in profile data. Currently, there are two different TOPP tools
available for the m/z dimension, PeakPickerHiRes and PeakPickerIterative.

### PeakPickerHiRes

This peak-picking algorithm detects ion signals in raw data and reconstructs the corresponding peak shape by cubic spline
interpolation. Signal detection depends on the signal-to-noise ratio which is adjustable by the user (see parameter
`signal_to_noise`).  A picked peak's m/z and intensity value is given by the maximum of the underlying peak spline.

Please notice that this method is still **experimental** since it has not been tested thoroughly yet.

- **Input Data**: profile data (high resolution)
- **Application**: The algorithm is best suited for high-resolution MS data (FT-ICR-MS, Orbitrap). In high-resolution
  data, the signals of ions with similar mass-to-charge ratios (m/z) exhibit little or no overlapping and therefore
  allow for a clear separation. Furthermore, ion signals tend to show well-defined peak shapes with narrow peak width.
  These properties facilitate a fast computation of picked peaks so that even large data sets can be processed very
  quickly.

  See the `PeakPickerHiRes` class documentation for a parameter list.

### PeakPickerIterative

This peak-picking algorithm uses the PeakPickerHiRes to find candidate peaks. It then improves the center and the borders
of each peak iteratively, and removes peaks that lie within the borders of other peaks. The reported intensity is the
sum of the intensities of the data points within these borders.

- **Input Data**: profile data (high resolution)
- **Application**: This algorithm was designed for TOF-MS data and mainly tested on high-resolution TOF-MS data.

See the `PeakPickerIterative` class documentation for a parameter list.

## Finding the right parameters for the NoiseFilters, the BaselineFilter and the PeakPickers

Finding the right parameters is not trivial. The default parameters will not work on most datasets. In order to find
good parameters, following this procedure:

1. Load the data in TOPPView.
2. Extract a single scan from the middle of the HPLC gradient (Right click on **scan**).
3. Experiment with the parameters until you have found the proper settings

Find the **NoiseFilters**, the **BaselineFilter**, and the **PeakPickers** in **TOPPView** in the menu **Layer** > **Apply TOPP tool**.
