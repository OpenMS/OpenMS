"""Fail if the installed wheel cannot load any expected native module."""

import importlib


if __name__ == "__main__":
    domains = (
        "kernel", "metadata", "chemistry", "analysis", "featurefinder",
        "format", "processing", "datastructures", "ml", "misc",
        "spectrum", "chromatogram", "experiment",
    )
    names = ("_pyopenms", *(f"_pyopenms_{domain}" for domain in domains), "_arrow_zerocopy")
    for name in names:
        module = importlib.import_module(f"pyopenms.{name}")
        print("ok", name, module.__file__)
