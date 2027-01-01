Memory Management
==================

On order to save memory, we can avoid loading the whole file into memory and
use the :py:class:`~.OnDiscMSExperiment` for reading data.

.. code-block:: python
  :linenos:

  import pyopenms as oms
  from urllib.request import urlretrieve

  gh = "https://raw.githubusercontent.com/OpenMS/OpenMS/develop/doc/pyopenms"
  urlretrieve(gh + "/src/data/BSA1.mzML", "test.mzML")

  od_exp = oms.OnDiscMSExperiment()
  od_exp.openFile("test.mzML")

  e = oms.MSExperiment()
  for k in range(od_exp.getNrSpectra()):
      s = od_exp.getSpectrum(k)
      if s.getNativeID().startswith("scan="):
          e.addSpectrum(s)

  oms.MzMLFile().store("test_filtered.mzML", e)

Note that using the approach the output data ``e`` is still completely in
memory and may end up using a substantial amount of memory. We can avoid that
by using

.. code-block:: python
  :linenos:

  od_exp = oms.OnDiscMSExperiment()
  od_exp.openFile("test.mzML")

  consumer = oms.PlainMSDataWritingConsumer("test_filtered.mzML")

  e = oms.MSExperiment()
  for k in range(od_exp.getNrSpectra()):
      s = od_exp.getSpectrum(k)
      if s.getNativeID().startswith("scan="):
          consumer.consumeSpectrum(s)

  consumer.finalize()

Call ``finalize()`` to write the final mzML tags and close the file. A write
or close error raises an exception here rather than only being logged during
destruction.
