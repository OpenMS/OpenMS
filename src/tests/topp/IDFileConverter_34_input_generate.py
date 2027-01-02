#!/usr/bin/env python3
"""Write IDFileConverter_34_input.idparquet: a native peptide bundle with two score definitions.

The bundle holds the identifications of IsobaricWorkflow_hyperscore_input.idXML (five PSMs scored by a hyperscore, one
of them a decoy). FalseDiscoveryRate adds the "PSM-level q-value" as a second score (accession MS:1002354, lower is
better); the decoy gets no value. idXML holds the q-values as meta values of the hits, but not the definition of the
score, so the conversion of the bundle to idXML loses information.

Usage: PYTHONPATH=<build>/pyOpenMS python3 IDFileConverter_34_input_generate.py (writes the bundle next to this script)
"""
import os

import pyopenms as oms

HERE = os.path.dirname(os.path.abspath(__file__))

data = oms.FileHandler().loadIdentificationData(os.path.join(HERE, "IsobaricWorkflow_hyperscore_input.idXML"))
oms.FalseDiscoveryRate().applyToObservationMatches(data, data.getPrimaryScoreDefinition())
oms.FileHandler().storeIdentificationData(os.path.join(HERE, "IDFileConverter_34_input.idparquet"), data)
