Feature Detection
=================

For quantitation, the **FeatureFinder** tools are used. They extract the features from profile data or centroided data.
TOPP offers different types of **FeatureFinders**:

| Tool | Description |
|------|-------------|
| `FeatureFinderCentroided` | Detects peptide features in centroided LC-MS data. |
| `FeatureFinderLFQ` | Detects peptide features in centroided LC-MS data using the Biosaur2 algorithm. |
| `FeatureFinderIdentification` | Detects features based on peptide identifications. |
| `FeatureFinderMultiplex` | Detects peptide multiplets, e.g. for SILAC or dimethyl labeling. |
| `FeatureFinderMetabo` | Detects metabolite features in centroided LC-MS data. |
| `FeatureFinderMetaboIdent` | Detects features of given small molecules. |

This page explains the FeatureFinderCentroided.

FeatureFinderCentroided
-----------------------

### Description

This is an algorithm for feature detection based on centroided (picked) data. It does not need profile data. Another
advantage is its speed due to the reduced amount of data after peak picking.

### Seeding

It identifies interesting regions by calculating a score for each peak based on

- the significance of the intensity in the local environment.
- RT dimension: the quality of the mass trace in a local RT window.
- m/z dimension: the quality of fit to an averagine isotope model.

### Extension

The extension is based on a heuristics – the average slope of the mass trace for RT dimension, the best fit to averagine
model in m/z dimension.

### Modelling

In model fitting, the retention time profile (Gaussian) of all mass traces is fitted to the data at the same time. After
fitting, the data is truncated in RT and m/z dimension. The reported feature intensity is based on the fitted model,
rather than on the (noisy) data.

#### Example
For this example the file `LCMS-centroided.mzML` from the examples data is used (**File** > **Open example data**). In order
to adapt the algorithm to the data, some parameters have to be set.

##### Intensity

The algorithm estimates the significance of peak intensities in a local environment. Therefore, the HPLC-MS map is
divided into `n` times `n` regions. Set the `intensity:bins` parameter to `10` for the whole map. For a small region, set
it to `1`.

##### Mass trace

For the mass traces, define the number of adjacent spectra in which a mass has to occur (`mass_trace:min_spectra`). In
order to compensate for peak picking errors, missing peaks can be allowed (`mass_trace:max_missing`) and a tolerated
mass deviation must be set (`mass_trace:mz_tolerance`).

##### Isotope pattern

The expected isotopic intensity pattern is estimated from an averagene amino acid composition. The algorithm searches
all charge states in a defined range (`isotopic_pattern:charge_low` to `isotopic_pattern:charge_high`). Just as for mass
traces, a tolerated mass deviation between isotopic peaks has to be set (`isotopic_pattern:mz_tolerance`).

The image shows the centroided peak data and the found peptide features. The used parameters can be found in the TOPP
tools dialog.

![TOPPView Tools FF\_Centrioided](/_images/tutorials/topp/TOPPView_tools_ff_centroided.png)
