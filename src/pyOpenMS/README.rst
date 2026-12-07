This package contains Python bindings for a large part of the OpenMS library
for mass spectrometry based proteomics.  It thus provides providing facile
access to a feature-rich, open-source algorithm library for mass-spectrometry
based proteomics analysis. These Python bindings allow raw access to the
data-structures and algorithms implemented in OpenMS, specifically those for
file access (mzXML, mzML, TraML, mzIdentML among others), basic signal
processing (smoothing, filtering, de-isotoping and peak-picking) and complex
data analysis (including label-free, SILAC, iTRAQ and SWATH analysis tools).

You can install pyopenms using::

  pip install pyopenms

Official pip wheels isolate their own native Arrow and S3 dependencies. PyArrow
is optional and can be installed independently for Python Arrow table conversion;
it need not match the Arrow C++ version bundled in the wheel. This guarantee
does not apply to locally built wheels using shared dependencies (such as
the local macOS Homebrew recipe).

In an ABI-compatible shared-Arrow build, such as a Conda environment using
one Arrow library, pyOpenMS and PyArrow can use the same S3 runtime. OpenMS
does not finalize a runtime it borrowed. If OpenMS initialized the shared
runtime, leave finalization to process exit: shutting it down explicitly
also ends S3 access for other consumers of that runtime.

Empty Arrow table exports preserve the schema and may have no chunks.
Importing an empty table with the corresponding export schema is a no-op.

Please see https://pyopenms.readthedocs.io/en/latest/index.html for more information.

