"""
pyOpenMS Addon System

This module provides additional Python methods that are injected into
nanobind-wrapped C++ classes at import time.

The addon system allows extending C++ classes with pure Python methods
without modifying the C++ bindings.
"""

from __future__ import annotations

import importlib
import pkgutil
from pathlib import Path
from typing import Any, Callable, Dict, Type

# Registry of addon functions: {class_name: {method_name: function}}
_addon_registry: Dict[str, Dict[str, Callable]] = {}


def string_dtype(count: int):
    """numpy dtype for a string column with ``count`` rows in a DataFrame export.

    Object arrays store one pointer per row and impose no length limit, unlike the
    fixed-width ``'U<n>'`` fields that preallocated 4*n bytes per row and silently
    truncated longer values (#8583). An empty column gets a zero-cost ``'U1'`` instead,
    so pandas and Arrow still infer a string type rather than object/null.
    """
    return object if count else 'U1'


def meta_value_columns(fixed_columns, meta_columns):
    """Names the meta value columns of a DataFrame export so that none repeats the name of another column.

    A meta value can be named like a fixed column (MS-GF+ writes 'start' and 'end', for example;
    an mzML userParam can be named 'intensity') or, once decoded, like another meta value. Such a
    column is prefixed with 'meta_' (and numbered if that is taken, too), so that it neither
    replaces the fixed column nor is lost. Names are unique within this export,
    but can differ between exports with different sets of metadata keys.
    """
    # names that collide with nothing are kept, and are reserved before any renamed column is named;
    # numpy names a field without a name (the score of an empty score type) 'f<position>'
    fixed = {name or f"f{i}" for i, name in enumerate(fixed_columns)}
    taken = fixed.copy()
    kept = []
    for name in meta_columns:
        keep = name not in taken
        kept.append(keep)
        if keep:
            taken.add(name)
    names = []
    next_number = {}
    for name, keep in zip(meta_columns, kept):
        unique = name
        if not keep:
            unique = "meta_" + name
            number = next_number.get(name, 2)
            while unique in taken:
                unique = f"meta_{name}_{number}"
                number += 1
            next_number[name] = number
            taken.add(unique)
        names.append(unique)
    return names


def meta_value_array(value, count: int):
    """numpy column of ``count`` rows that repeats one meta value, typed by its Python type."""
    import numpy as np
    try:
        if type(value) is bool:
            return np.full(count, value, dtype=np.bool_)
        if isinstance(value, int):
            return np.full(count, value, dtype=np.int64)
        if isinstance(value, float):
            return np.full(count, value, dtype=np.float64)
        return np.full(count, value if isinstance(value, str) else str(value), dtype=string_dtype(count))
    except Exception:
        return np.full(count, str(value), dtype='object')


def addon(class_name: str, method_name: str | None = None):
    """
    Decorator to register an addon method for a class.

    Parameters
    ----------
    class_name : str
        Name of the class to add the method to.
    method_name : str, optional
        Name of the method. If None, uses the function name.

    Examples
    --------
    @addon("MSSpectrum")
    def __repr__(self):
        return f"MSSpectrum(n_peaks={len(self)}, rt={self.getRT():.2f})"

    @addon("MSSpectrum", "custom_method")
    def my_custom_method(self, arg):
        return self.getRT() + arg
    """

    def decorator(func: Callable) -> Callable:
        name = method_name if method_name is not None else func.__name__
        if class_name not in _addon_registry:
            _addon_registry[class_name] = {}
        _addon_registry[class_name][name] = func
        return func

    return decorator


def register_element_views(class_name: str, singular: str,
                           count_method: str, plural: str) -> None:
    """
    Register the ``<singular>_views()`` / ``iter_<singular>_views()`` pair.

    Every element-view family has the same shape: the C++ binding provides
    the bounds-checked live accessor ``<singular>_view(i)`` plus a count
    method, and the plural list and iterator forms are generated here — one
    template instead of a hand-written pair per family, so the naming scheme
    and the contract wording cannot drift between families (the view
    contract itself lives in OWNERSHIP.md).

    Parameters
    ----------
    class_name : str
        Class to register the pair on (as understood by ``addon``).
    singular : str
        Singular element name; ``<singular>_view(i)`` must exist on the class.
    count_method : str
        Name of the zero-argument method returning the element count.
    plural : str
        Noun phrase for the docstrings (e.g. ``"spectra"``,
        ``"float data arrays"``).
    """
    view_name = f"{singular}_view"

    def views(self):
        view = getattr(self, view_name)
        return [view(i) for i in range(getattr(self, count_method)())]

    views.__name__ = f"{singular}_views"
    views.__qualname__ = views.__name__
    views.__doc__ = f"Returns a list of live views of the {plural} (see {view_name})."

    def iter_views(self):
        view = getattr(self, view_name)
        for i in range(getattr(self, count_method)()):
            yield view(i)

    iter_views.__name__ = f"iter_{singular}_views"
    iter_views.__qualname__ = iter_views.__name__
    iter_views.__doc__ = f"Yields live views of the {plural}, one at a time (see {view_name})."

    addon(class_name, views.__name__)(views)
    addon(class_name, iter_views.__name__)(iter_views)


def apply_addons(namespace: Dict[str, Any]) -> None:
    """
    Apply all registered addons to classes in the given namespace.

    Parameters
    ----------
    namespace : dict
        The namespace containing the classes (typically globals() from __init__.py).
    """
    # First, import all addon modules to populate the registry
    _import_addon_modules()

    # Inject pure Python wrapper classes into the namespace
    from .datavalue_class import DataValue, DataType
    from .math_class import Math
    from .singletons import make_singleton_callable, SINGLETON_CLASSES
    from .convexhull import WRAP_CLASSES as CONVEXHULL_WRAPS

    namespace["DataValue"] = DataValue
    namespace["DataType"] = DataType
    namespace["Math"] = Math

    # Wrap singleton classes so ClassName() returns getInstance()
    for cls_name in SINGLETON_CLASSES:
        if cls_name in namespace:
            namespace[cls_name] = make_singleton_callable(namespace[cls_name])

    # Apply class wrapping (e.g. numpy array returns)
    for cls_name, setup_fn in CONVEXHULL_WRAPS.items():
        if cls_name in namespace:
            setup_fn(namespace[cls_name])

    # Then apply addons to classes
    for class_name, methods in _addon_registry.items():
        if class_name in namespace:
            cls = namespace[class_name]
            for method_name, method in methods.items():
                setattr(cls, method_name, method)

    # Update the caller's list for in/out list arguments, as pyOpenMS 3.5 did
    from .inout_lists import install as install_inout_lists
    install_inout_lists(namespace)

    # Add getMapping() to all enum types for Cython API compatibility
    import enum
    def _enum_getMapping(self):
        """Returns a dict mapping int values to enum member name strings."""
        mapping = {}
        for name, val in type(self).__members__.items():
            mapping[val.value] = name
        return mapping

    _seen_enums = set()
    def _patch_enums(obj):
        """Recursively patch getMapping onto enum types."""
        obj_id = id(obj)
        if obj_id in _seen_enums:
            return
        _seen_enums.add(obj_id)
        if isinstance(obj, type) and issubclass(obj, enum.Enum):
            obj.getMapping = _enum_getMapping
        elif isinstance(obj, type):
            # Check nested attributes for enum types
            for attr_name in dir(obj):
                if attr_name.startswith("_"):
                    continue
                try:
                    attr = getattr(obj, attr_name)
                    if isinstance(attr, type) and issubclass(attr, enum.Enum):
                        attr.getMapping = _enum_getMapping
                except Exception:
                    pass

    for obj in namespace.values():
        _patch_enums(obj)


def _import_addon_modules() -> None:
    """Import all addon modules in this package."""
    package_path = Path(__file__).parent

    for module_info in pkgutil.iter_modules([str(package_path)]):
        if module_info.name.startswith("_"):
            continue
        try:
            importlib.import_module(f".{module_info.name}", __package__)
        except ImportError as e:
            import warnings

            warnings.warn(f"Failed to import addon module {module_info.name}: {e}")


# Import standard addon modules
# These provide common functionality like __repr__, __iter__, etc.
# for core classes.
