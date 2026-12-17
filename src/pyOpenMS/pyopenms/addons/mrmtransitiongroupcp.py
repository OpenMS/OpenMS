"""MRMTransitionGroupCP addon methods for DataFrame support."""
import numpy as np
from . import addon, meta_value_columns, register_element_views, string_dtype
from .mschromatogram import _CHROMATOGRAM_COLUMNS, _chromatogram_data_dict


def _group_chromatogram_meta_columns(chromatograms):
    """Map each metadata key to one column across the whole group."""
    keys = {}
    for chrom in chromatograms:
        chrom_keys = []
        chrom.getKeys(chrom_keys)
        keys.update(dict.fromkeys(chrom_keys))
    names = list(keys)
    return dict(zip(names, meta_value_columns(_CHROMATOGRAM_COLUMNS, names)))


@addon("MRMTransitionGroupCP")
def chromatogram_df_columns(self, columns='default', export_meta_values=True):
    """Returns a list of column names that to_chromatogram_df() would produce.

    Metadata names depend on the union of keys in this group, not other groups.
    """
    chroms = self.chromatogram_views()
    if not chroms:
        return ['rt', 'intensity', 'precursor_mz', 'precursor_charge', 'product_mz', 'native_id']

    cols = chroms[0].df_columns(columns=columns, export_meta_values=False)
    if export_meta_values:
        cols.extend(_group_chromatogram_meta_columns(chroms).values())
    return cols


@addon("MRMTransitionGroupCP")
def feature_df_columns(self, columns='default'):
    """Returns a list of column names that to_feature_df() would produce."""
    cols = ['feature_id', 'rt', 'intensity', 'quality']

    if columns == 'all':
        meta_values = set()
        for f in self.iter_feature_views():
            mvs = []
            f.getKeys(mvs)
            meta_values.update(mvs)
        cols.extend(sorted(meta_values))

    return cols


@addon("MRMTransitionGroupCP")
def to_chromatogram_df(self, columns=None, export_meta_values=True):
    """Return chromatogram peaks and metadata in a single DataFrame.

    Metadata column names are shared across the group. Use
    ``chromatogram_df_columns()`` to discover names for explicit selection.
    Names are not guaranteed to identify the same original key across different
    groups; consult the original metadata keys before combining such exports.
    As in MSChromatogram.to_df(), an unset (zero) native precursor or product
    m/z falls back to numeric metadata for SRM and default MASS chromatograms.
    Set ``export_meta_values=False`` to retain native m/z values; explicitly
    requested metadata columns can still be exported under their renamed names.
    """
    try:
        import pandas as pd
    except ImportError:
        raise ImportError("pandas is required for to_chromatogram_df(). Install with: pip install pandas")
    chroms = self.chromatogram_views()
    if columns is not None:
        columns = set(columns)
    include_meta = export_meta_values if columns is None else not columns.issubset(_CHROMATOGRAM_COLUMNS)
    meta_columns = _group_chromatogram_meta_columns(chroms) if include_meta else None
    frames = []
    for chrom in chroms:
        data = _chromatogram_data_dict(chrom, columns, export_meta_values, meta_columns=meta_columns)
        # Keep a peak's row even if this chromatogram has none of the selected metadata.
        frames.append(pd.DataFrame(data, index=pd.RangeIndex(chrom.size())))
    if any(len(frame.columns) for frame in frames):
        return pd.concat(frames, ignore_index=True)
    return pd.DataFrame()


@addon("MRMTransitionGroupCP")
def to_feature_df(self, columns=None, meta_values=None):
    """Returns a DataFrame representation of the Features stored in MRMTransitionGroupCP."""
    try:
        import pandas as pd
    except ImportError:
        raise ImportError("pandas is required for to_feature_df(). Install with: pip install pandas")

    features = self.feature_views()  # zero-copy read; the generators below only read
    str_dtype = string_dtype(len(features))
    # keyed by the str name: the caller's meta_values may be str or bytes
    common_meta_value_types = {
        'label': str_dtype, 'spectrum_index': 'i', 'score_fit': 'f',
        'score_correlation': 'f', 'FWHM': 'f', 'spectrum_native_id': str_dtype,
        'max_height': 'f', 'num_of_masstraces': 'i', 'masstrace_intensity': 'f',
        'Group': str_dtype, 'is_ungrouped_monoisotopic': 'i', 'leftWidth': 'f',
        'rightWidth': 'f', 'total_xic': 'f', 'PeptideRef': str_dtype,
        'peak_apices_sum': 'f'
    }

    def gen(features, fun):
        for f in features:
            yield from fun(f)

    def extract_meta_data(f):
        vals = [f.getMetaValue(m) if f.metaValueExists(m) else np.nan for m in meta_values_list]
        yield tuple((f.getUniqueId(), f.getRT(), f.getIntensity(), f.getOverallQuality(), *vals))

    mddtypes = [('feature_id', np.dtype('uint64')), ('rt', 'f'), ('intensity', 'f'), ('quality', 'f')]

    if meta_values is not None:
        if meta_values == 'all':
            meta_values_list = set()
            for f in features:
                mvs = []
                f.getKeys(mvs)
                for m in mvs:
                    meta_values_list.add(m)
            meta_values_list = list(meta_values_list)
        else:
            meta_values_list = list(meta_values)

        for meta_value in meta_values_list:
            name = meta_value.decode() if isinstance(meta_value, bytes) else meta_value
            dtype = common_meta_value_types.get(name, str_dtype)
            if dtype == 'i' and not all(f.metaValueExists(meta_value) for f in features):
                # an integer field cannot hold NaN for the missing values; promote to float64
                # (what pandas does for an integer column with missing entries)
                dtype = 'd'
            mddtypes.append((name, dtype))
    else:
        meta_values_list = []

    mdarr = np.fromiter(iter=gen(features, extract_meta_data), dtype=mddtypes, count=len(features))

    df = pd.DataFrame(mdarr).set_index('feature_id')

    if columns is not None:
        available_cols = [c for c in columns if c in df.columns or c == 'feature_id']
        if 'feature_id' not in available_cols:
            available_cols = [c for c in columns if c in df.columns]
        df = df[[c for c in available_cols if c in df.columns]]

    return df


@addon("MRMTransitionGroupCP")
def to_arrow(self, columns=None, export_meta_values=True):
    """Returns an Apache Arrow Table representation of the chromatograms.

    The metadata and transition m/z rules are the same as for
    ``to_chromatogram_df()``.
    """
    try:
        import pyarrow as pa
    except ImportError:
        raise ImportError("pyarrow is required for to_arrow(). Install with: pip install pyarrow")
    df = self.to_chromatogram_df(columns=columns, export_meta_values=export_meta_values)
    return pa.Table.from_pandas(df)


@addon("MRMTransitionGroupCP")
def get_chromatogram_df(self, *args, **kwargs):
    """Deprecated: Use to_chromatogram_df() instead."""
    import warnings
    warnings.warn("get_chromatogram_df() is deprecated. Use to_chromatogram_df() instead.",
                  DeprecationWarning, stacklevel=2)
    return self.to_chromatogram_df(*args, **kwargs)


@addon("MRMTransitionGroupCP")
def get_chromatogram_df_columns(self, *args, **kwargs):
    """Deprecated: Use chromatogram_df_columns() instead."""
    import warnings
    warnings.warn("get_chromatogram_df_columns() is deprecated. Use chromatogram_df_columns() instead.",
                  DeprecationWarning, stacklevel=2)
    return self.chromatogram_df_columns(*args, **kwargs)


@addon("MRMTransitionGroupCP")
def get_feature_df(self, *args, **kwargs):
    """Deprecated: Use to_feature_df() instead."""
    import warnings
    warnings.warn("get_feature_df() is deprecated. Use to_feature_df() instead.",
                  DeprecationWarning, stacklevel=2)
    return self.to_feature_df(*args, **kwargs)


@addon("MRMTransitionGroupCP")
def get_feature_df_columns(self, *args, **kwargs):
    """Deprecated: Use feature_df_columns() instead."""
    import warnings
    warnings.warn("get_feature_df_columns() is deprecated. Use feature_df_columns() instead.",
                  DeprecationWarning, stacklevel=2)
    return self.feature_df_columns(*args, **kwargs)


# The plural/iterator view families are generated from one template so the
# naming and contract wording cannot drift between them.
register_element_views("MRMTransitionGroupCP", "feature", "_feature_count", "features")
register_element_views("MRMTransitionGroupCP", "chromatogram", "_chromatogram_count", "chromatograms")
register_element_views("LightMRMTransitionGroupCP", "feature", "_feature_count", "features")
register_element_views("LightMRMTransitionGroupCP", "chromatogram", "_chromatogram_count", "chromatograms")


