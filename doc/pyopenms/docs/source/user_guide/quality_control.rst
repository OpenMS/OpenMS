Quality Control 
===============

With :py:class:`~.MzQCFile` pyOpenMS provides a tool to export quality control data from an experiment to a mzQC file, and to read mzQC files (see below), following the
`HUPO-PSI specifications
<https://github.com/HUPO-PSI/mzQC>`_. MzQC is a reporting and exchange format for mass spectrometry
quality control data in JSON format.

To export the quality control data of an experiment, :py:meth:`~.MzQCFile.store()` requires, besides the ``input_file`` and ``output_file`` path,
at least a :py:class:`~.MSExperiment`. Optionally, a :py:class:`~.FeatureMap` and/or lists of
:py:class:`~.ProteinIdentification` and :py:class:`~.PeptideIdentification` can be provided to calculate additional
proteomics and metabolomics quality metrics.

.. code-block:: python
    :linenos:

    import pyopenms as oms
    from urllib.request import urlretrieve

    gh = "https://raw.githubusercontent.com/OpenMS/OpenMS/develop/doc/pyopenms"

    # minimal required informations are input_file, output_file and a MSExperiment
    input_file = "QCCalculator_input.mzML"
    output_file = "result.mzQC"

    # load mzML file in MSExperiment
    urlretrieve(gh + "/src/data/QCCalculator_input.mzML", "input.mzML")
    exp = oms.MSExperiment()
    oms.MzMLFile().load("input.mzML", exp)

    # prepare metadata for the mzQC file (optional but recommended)
    contact_name = "name of the person creating the mzQC file"
    contact_address = "contact address (mail/e-mail or phone) of the person creating the mzQC file"
    description = "description and comments about the mzQC file contents"
    label = "unique and informative label for the run"

    feature_map = oms.FeatureMap()
    # OPTIONAL: load featureXML file in FeatureMap()
    urlretrieve(
        gh + "/src/data/FeatureFinderMetaboIdent_1_output.featureXML",
        "features.featureXML",
    )
    oms.FeatureXMLFile().load("features.featureXML", feature_map)

    prot_ids = []  # list of ProteinIdentification()
    pep_ids = oms.PeptideIdentificationList()  # list of PeptideIdentification()
    # OPTIONAL: get protein and peptide identifications from idXML file
    urlretrieve(gh + "/src/data/OpenPepXL_output.idXML", "ids.idXML")
    oms.IdXMLFile().load("ids.idXML", prot_ids, pep_ids)

    # create MzQCFile object and use store() to calculate and write the mzQC file
    mzqc = oms.MzQCFile()
    mzqc.store(
        input_file,
        output_file,
        exp,  # minimal required information
        contact_name,
        contact_address,
        description,
        label,  # optional, but recommended, can be empty
        feature_map,
        prot_ids,
        pep_ids,
    )  # optional, can be empty

Reading mzQC files
------------------

:py:meth:`~.MzQCFile.load()` reads an mzQC 1.0 file (written by OpenMS or by other tools) into an
:py:class:`~.MzQC` object and checks it against the rules of the mzQC 1.0.0 JSON schema (not against the
controlled vocabularies, so values that are not plain tables or matrices are kept as JSON text). Its attributes mirror the JSON
members: ``run_qualities`` and ``set_qualities`` hold the metrics of single runs and of sets of runs, each with
its ``metadata`` (``label``, ``input_files``, ``analysis_software``) and its ``quality_metrics``. A metric is a
controlled vocabulary term (``accession``, ``name``) with ``units`` and a value whose shape ``value_type`` gives:
a single value or an n-tuple in ``value``, a table in ``table`` (pairs of column key and values, read one column
with ``getColumn()``), a matrix in ``matrix`` and anything else (e.g. a boolean) as JSON text in ``json``.

.. code-block:: python
    :linenos:

    # read the file written above
    qc = oms.MzQC()
    oms.MzQCFile().load(output_file, qc)

    for run in qc.run_qualities:
        print("run", run.metadata.label, "from", [f.name for f in run.metadata.input_files])
        for metric in run.quality_metrics:
            if metric.value_type == oms.MzQC.ValueType.TABLE:
                print(" ", metric.accession, metric.name, "table with columns", [c[0] for c in metric.table])
            elif metric.value_type == oms.MzQC.ValueType.MATRIX:
                print(" ", metric.accession, metric.name, "matrix", metric.matrix)
            elif metric.value_type == oms.MzQC.ValueType.OTHER:
                print(" ", metric.accession, metric.name, metric.json)
            else:
                print(" ", metric.accession, metric.name, metric.value)

    # look up a metric by accession (OpenMS' QCCalculator writes the legacy QC: accessions)
    if qc.run_qualities[0].hasMetric("QC:4000059"):
        print("MS1 spectra:", qc.run_qualities[0].getMetric("QC:4000059").value)

Attributes holding objects or lists of objects, such as ``metadata``, ``run_qualities`` or ``quality_metrics``,
are returned as copies: to change one, modify the copy and assign it back. :py:meth:`~.MzQCFile.store()` with a file name and an :py:class:`~.MzQC` object writes the data
back as mzQC, for example after merging the runs of several files into one object.
