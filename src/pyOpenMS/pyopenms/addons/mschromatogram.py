"""Addon methods for MSChromatogram class."""

from __future__ import annotations
import warnings
import numpy as np
from . import addon, meta_value_array, meta_value_columns, register_element_views, string_dtype


# every column get_data_dict() fills itself: a meta value named like one of them is exported as
# 'meta_<name>' (see meta_value_columns), whether or not the column is filled for this chromatogram
_CHROMATOGRAM_COLUMNS = ('rt', 'intensity', 'precursor_mz', 'precursor_charge', 'product_mz', 'native_id',
                         'chromatogram_type', 'comment')


@addon("MSChromatogram")
def df_columns(self, columns='default', export_meta_values=True):
    """Returns a list of column names that to_df() would produce.

    Metadata names that collide with built-in column names are prefixed
    with ``meta_`` and numbered if needed. Names depend on the metadata keys
    present in this object; discover them separately for other exports.
    """
    cols = ['rt', 'intensity', 'precursor_mz', 'precursor_charge',
            'product_mz', 'native_id']
    if columns == 'all':
        cols.extend(['chromatogram_type', 'comment'])
    if export_meta_values:
        mvs = []
        self.getKeys(mvs)
        cols.extend(meta_value_columns(_CHROMATOGRAM_COLUMNS, mvs))
    return cols


@addon("MSChromatogram")
def get_data_dict(self, columns=None, export_meta_values=True):
    """Returns a dictionary of NumPy arrays with RT, intensities, and metadata.

    See ``to_df()`` for the transition m/z fallback and metadata naming rules.
    """
    return _chromatogram_data_dict(self, columns, export_meta_values)


def _transition_mz(chrom, mz, key, export_meta_values):
    # The metadata-disabled export must return the native value unchanged.
    if not export_meta_values or mz != 0.0:
        return mz

    # Older MRM tools create chromatograms with the default MASS type and
    # write transition m/z only as metadata. Do not infer a transition from
    # annotations on explicitly non-MRM chromatogram types (e.g. TIC).
    chrom_type = chrom.getChromatogramType()
    types = type(chrom_type)
    if chrom_type not in (types.MASS_CHROMATOGRAM, types.SELECTED_REACTION_MONITORING_CHROMATOGRAM):
        return mz

    if chrom.metaValueExists(key):
        value = chrom.getMetaValue(key)
        if isinstance(value, (int, float)) and not isinstance(value, bool):
            return value
    return mz


def _chromatogram_data_dict(self, columns, export_meta_values, meta_columns=None):
    rts, intensities = self.get_peaks()
    cnt = len(rts)

    if columns is not None:
        requested = set(columns)
    else:
        requested = None

    def want(col):
        return requested is None or col in requested

    def want_explicit(col):
        return requested is not None and col in requested

    data_dict = {}

    if want('rt'):
        data_dict['rt'] = rts
    if want('intensity'):
        data_dict['intensity'] = intensities
    if want('precursor_mz'):
        mz = _transition_mz(self, self.getPrecursor().getMZ(), 'precursor_mz', export_meta_values)
        data_dict['precursor_mz'] = np.full(cnt, mz, dtype=np.float64)
    if want('precursor_charge'):
        data_dict['precursor_charge'] = np.full(cnt, self.getPrecursor().getCharge(), dtype=np.uint16)
    if want('product_mz'):
        mz = _transition_mz(self, self.getProduct().getMZ(), 'product_mz', export_meta_values)
        data_dict['product_mz'] = np.full(cnt, mz, dtype=np.float64)
    if want('native_id'):
        data_dict['native_id'] = np.full(cnt, self.getNativeID(), dtype=string_dtype(cnt))

    if want_explicit('chromatogram_type'):
        chrom_type = self.getChromatogramType()
        type_names = {
            0: 'MASS_CHROMATOGRAM', 1: 'TOTAL_ION_CURRENT_CHROMATOGRAM',
            2: 'SELECTED_ION_CURRENT_CHROMATOGRAM', 3: 'BASEPEAK_CHROMATOGRAM',
            4: 'SELECTED_ION_MONITORING_CHROMATOGRAM',
            5: 'SELECTED_REACTION_MONITORING_CHROMATOGRAM',
            6: 'ELECTROMAGNETIC_RADIATION_CHROMATOGRAM',
            7: 'ABSORPTION_CHROMATOGRAM', 8: 'EMISSION_CHROMATOGRAM'
        }
        type_name = type_names.get(int(chrom_type), f'UNKNOWN_{chrom_type}')
        data_dict['chromatogram_type'] = np.full(cnt, type_name, dtype=string_dtype(cnt))

    if want_explicit('comment'):
        data_dict['comment'] = np.full(cnt, self.getComment(), dtype=string_dtype(cnt))

    # Meta values, all of them by default, the requested ones otherwise
    include_meta = export_meta_values if requested is None else not requested.issubset(_CHROMATOGRAM_COLUMNS)
    if include_meta:
        mvs = []
        self.getKeys(mvs)
        if meta_columns is None:
            names = meta_value_columns(_CHROMATOGRAM_COLUMNS, mvs)
        else:
            names = [meta_columns[key] for key in mvs]
        for key, col in zip(mvs, names):
            if want(col) and self.metaValueExists(key):
                data_dict[col] = meta_value_array(self.getMetaValue(key), cnt)

    return data_dict


@addon("MSChromatogram")
def to_df(self, columns=None, export_meta_values=True):
    """Returns a pandas DataFrame representation.

    Metadata names that collide with built-in column names are prefixed
    with ``meta_`` and numbered if needed. Use the renamed column in
    ``columns`` to select that metadata. Renamed columns depend on the keys
    present in this object; consult the original metadata keys before combining
    exports from different objects. For SRM chromatograms and chromatograms
    with the default MASS type used by legacy MRM tools, numeric metadata
    of the same name supplies an unset (zero) precursor or product m/z.
    Set ``export_meta_values=False`` to retain the native m/z values instead,
    even when selecting columns explicitly. Explicitly requested metadata
    columns remain available under their renamed names.
    """
    import pandas as pd
    return pd.DataFrame(self.get_data_dict(columns=columns, export_meta_values=export_meta_values))


@addon("MSChromatogram")
def get_df(self, *args, **kwargs):
    """Deprecated: use to_df() instead."""
    warnings.warn("get_df() is deprecated. Use to_df() instead.",
                  DeprecationWarning, stacklevel=2)
    return self.to_df(*args, **kwargs)


@addon("MSChromatogram")
def get_df_columns(self, *args, **kwargs):
    """Deprecated: Use df_columns() instead."""
    warnings.warn(
        "get_df_columns() is deprecated. Use df_columns() instead.",
        DeprecationWarning, stacklevel=2
    )
    return self.df_columns(*args, **kwargs)


@addon("MSChromatogram")
def to_arrow(self, columns=None, export_meta_values=True):
    """Returns an Apache Arrow Table representation with the same metadata
    and transition m/z rules as ``to_df()``.
    """
    import pyarrow as pa
    return pa.Table.from_pydict(self.get_data_dict(columns=columns, export_meta_values=export_meta_values))


# The plural/iterator view families are generated from one template so the
# naming and contract wording cannot drift between them.
register_element_views("MSChromatogram", "float_data_array", "_float_data_array_count", "float data arrays")
register_element_views("MSChromatogram", "integer_data_array", "_integer_data_array_count", "integer data arrays")
register_element_views("MSChromatogram", "string_data_array", "_string_data_array_count", "string data arrays")


