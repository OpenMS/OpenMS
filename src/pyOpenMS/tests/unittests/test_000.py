#!/usr/bin/env python3
# -*- coding: utf-8  -*-

## ----------------------------------------------------------------------------
## $Maintainer: $
## $Authors: Hannes Roest, Timo Sachsenberg, axelwalter,
##           Samuel Wein, Uwe Schmitt, Joshua Charkow,
##           Nikos Patikas, Chris Bielow, Julianus Pfeuffer,
##           Oliver Alka, Stephan Aiche $
## ----------------------------------------------------------------------------
import pytest
import pyopenms
import copy
import os
import logging

import numpy as np
import pandas as pd

print("IMPORTED ", pyopenms.__file__)

from functools import wraps

def _testStrOutput(input_str):
    assert isinstance(input_str, str)

def report(f):
    @wraps(f)
    def wrapper(*a, **kw):
        print("run ", f.__name__)
        f(*a, **kw)
    return wrapper

@report
def _testMetaInfoInterface(what):

    #void getKeys(libcpp_vector[String] & keys)
    #void getKeys(libcpp_vector[unsigned int] & keys)
    #DataValue getMetaValue(unsigned int) except + nogil
    #DataValue getMetaValue(String) except + nogil
    #void setMetaValue(unsigned int, DataValue) except + nogil
    #void setMetaValue(String, DataValue) except + nogil
    #bool metaValueExists(String) except + nogil
    #bool metaValueExists(unsigned int) except + nogil
    #void removeMetaValue(String) except + nogil
    #void removeMetaValue(unsigned int) except + nogil

    # Store essential meta values (like rank for PeptideHit) before testing
    essential_keys = ["rank"]
    preserved_values = {}
    for key in essential_keys:
        if what.metaValueExists(key):
            preserved_values[key] = what.getMetaValue(key)

    what.setMetaValue("key", 42)
    what.setMetaValue("key2", 42)

    keys = []
    what.getKeys(keys)
    assert len(keys) and all(isinstance(k, str) for k in keys)
    # Check that our set keys exist and have correct values (keys are unordered)
    assert "key" in keys
    assert "key2" in keys
    assert what.getMetaValue("key") == 42
    assert what.getMetaValue("key2") == 42

    assert what.metaValueExists("key")
    what.removeMetaValue("key")

    keys = []
    what.getKeys(keys)
    assert "key2" in keys
    assert what.getMetaValue("key2") == 42

    what.clearMetaInfo()
    
    # Restore essential meta values after clearMetaInfo
    for key, value in preserved_values.items():
        what.setMetaValue(key, value)
    
    keys = []
    what.getKeys(keys)
    # Check that only essential keys remain (if any were preserved)
    expected_len = len(preserved_values)
    assert len(keys) == expected_len


@report
def _testUniqueIdInterface(what):

    assert what.hasInvalidUniqueId()
    assert not what.hasValidUniqueId()
    assert what.ensureUniqueId()
    assert isinstance(what.getUniqueId(), int)
    assert what.getUniqueId() > 0
    assert not what.hasInvalidUniqueId()
    assert what.hasValidUniqueId()

    what.clearUniqueId()
    assert what.getUniqueId() == 0
    assert what.hasInvalidUniqueId()
    assert not what.hasValidUniqueId()

    assert what.ensureUniqueId()
    assert isinstance(what.getUniqueId(), int)
    assert what.getUniqueId() > 0
    assert not what.hasInvalidUniqueId()
    assert what.hasValidUniqueId()

    what.setUniqueId(1234)
    assert  what.getUniqueId() == 1234


def _testProgressLogger(ff):
    """
    @tests: ProgressLogger
     ProgressLogger.__init__
     ProgressLogger.endProgress
     ProgressLogger.getLogType
     ProgressLogger.setLogType
     ProgressLogger.setProgress
     ProgressLogger.startProgress
    """

    ff.setLogType(pyopenms.LogType.NONE)
    assert ff.getLogType() == pyopenms.LogType.NONE
    ff.startProgress(0, 3, "label")
    ff.setProgress(0)
    ff.setProgress(1)
    ff.setProgress(2)
    ff.setProgress(3)
    ff.endProgress()

@report
def testSpectrumAlignment():
    """
    @tests: SpectrumAlignment
        SpectrumAlignment.__init__
        SpectrumAlignment.getSpectrumAlignment
    """
    # test existence of some methods
    pyopenms.SpectrumAlignment
    pyopenms.SpectrumAlignment.__init__
    pyopenms.SpectrumAlignment.getDefaults
    pyopenms.SpectrumAlignment.getParameters
    pyopenms.SpectrumAlignment.setParameters

    spec = pyopenms.MSSpectrum()
    p = pyopenms.Peak1D()
    p.setMZ(1000.0)
    p.setIntensity(200.0)
    spec.push_back(p)
    p.setMZ(2000.0)
    p.setIntensity(200.0)
    spec.push_back(p)

    rich_spec = pyopenms.MSSpectrum()
    p = pyopenms.Peak1D()
    p.setMZ(1000.001)
    p.setIntensity(200.0)
    rich_spec.push_back(p)
    p.setMZ(2000.001)
    p.setIntensity(200.0)
    rich_spec.push_back(p)
    p.setMZ(3000.001)
    p.setIntensity(200.0)
    rich_spec.push_back(p)

    aligner = pyopenms.SpectrumAlignment()
    result = []

    result = aligner.getSpectrumAlignment(spec, spec)
    assert result == [ (0,0), (1,1) ], result
    result = aligner.getSpectrumAlignment(rich_spec, spec)
    assert result == [ (0,0), (1,1) ], result
    result = aligner.getSpectrumAlignment(spec, rich_spec)
    assert result == [ (0,0), (1,1) ], result
    result = aligner.getSpectrumAlignment(rich_spec, rich_spec)
    assert result == [ (0,0), (1,1), (2,2) ], result

    aligner = pyopenms.SpectrumAlignmentScore()
    assert isinstance(aligner(spec), float)
    assert isinstance(aligner(rich_spec), float)

    assert isinstance(aligner(spec, rich_spec), float)
    assert isinstance(aligner(rich_spec, spec), float)

    assert isinstance(aligner(spec, spec), float)
    assert isinstance(aligner(rich_spec, rich_spec), float)

@report
def testAASequence():
    """
    @tests: AASequence
     AASequence.__init__
     AASequence.__add__
     AASequence.__radd__
     AASequence.__iadd__
     AASequence.getCTerminalModificationName
     AASequence.getNTerminalModificationName
     AASequence.setCTerminalModification
     AASequence.setModification
     AASequence.setNTerminalModification
     AASequence.toString
     AASequence.toUnmodifiedString
     AASequence.getAAFrequencies
    """
    aas = pyopenms.AASequence()

    aas + aas
    aas += aas

    aas.__doc__
    aas = pyopenms.AASequence.fromString("DFPIANGER")
    assert aas.getCTerminalModificationName() == ""
    assert aas.getNTerminalModificationName() == ""
    aas.setCTerminalModification("")
    aas.setNTerminalModification("")
    assert aas.toString() == "DFPIANGER"
    assert aas.toUnmodifiedString() == "DFPIANGER"
    aas = pyopenms.AASequence.fromStringPermissive("DFPIANGER", True)
    assert aas.toString() == "DFPIANGER"
    assert aas.toUnmodifiedString() == "DFPIANGER"

    # constructor from C string using the static method
    seq = pyopenms.AASequence.fromString("PEPTIDESEKUEM(Oxidation)CER")
    assert seq.toString() == "PEPTIDESEKUEM(Oxidation)CER"
    assert seq.toUnmodifiedString() == "PEPTIDESEKUEMCER"
    assert seq.toBracketString() == "PEPTIDESEKUEM[147]CER"
    assert seq.toBracketString(True) == "PEPTIDESEKUEM[147]CER"

    # constructor from String
    seq2 = pyopenms.AASequence("PEPTIDESEKUEM(Oxidation)CER")
    assert seq2.toString() == "PEPTIDESEKUEM(Oxidation)CER"
    assert seq2.toUnmodifiedString() == "PEPTIDESEKUEMCER"
    assert seq == seq2
    assert seq2.toBracketString() == "PEPTIDESEKUEM[147]CER"
    assert seq2.toBracketString(True) == "PEPTIDESEKUEM[147]CER"

    # constructor from String (Permissive)
    seq3 = pyopenms.AASequence("PEPTIDE#SEKUEM(Oxidation)CER", True)
    assert seq3.toString() == "PEPTIDEXSEKUEM(Oxidation)CER"
    assert seq3.toUnmodifiedString() == "PEPTIDEXSEKUEMCER"
    assert seq3.toBracketString() == "PEPTIDEXSEKUEM[147]CER"
    assert seq3.toBracketString(True) == "PEPTIDEXSEKUEM[147]CER"

    assert seq.toBracketString(False) == "PEPTIDESEKUEM[147.03540001709996]CER" or \
           seq.toBracketString(False) == "PEPTIDESEKUEM[147.035400017100017]CER"

    assert seq.toBracketString(False) == "PEPTIDESEKUEM[147.03540001709996]CER" or \
           seq.toBracketString(False) == "PEPTIDESEKUEM[147.035400017100017]CER"

    assert seq.toUniModString() == "PEPTIDESEKUEM(UniMod:35)CER"
    assert seq.isModified()
    assert not seq.hasCTerminalModification()
    assert not seq.hasNTerminalModification()
    assert not seq.empty()

    # has selenocysteine
    assert seq.getResidue(1) is not None
    assert seq.size() == 16

    # test exception forwarding from C++ to python
    # the binding checks the index and raises IndexError for out-of-range access
    try:
        seq.getResidue(1000) # does not exist
    except IndexError:
        print("Exception successfully triggered.")
    else:
        print("Error: Exception not triggered.")
        assert False
    assert seq.getFormula(pyopenms.Residue.ResidueType.Full, 0) == pyopenms.EmpiricalFormula("C75H122N20O32S2Se1")
    assert abs(seq.getMonoWeight(pyopenms.Residue.ResidueType.Full, 0) - 1958.7140766518) < 1e-5
    # assert seq.has(pyopenms.ResidueDB.getResidue("P"))

    # Test __repr__ and __str__ methods
    aas_repr = pyopenms.AASequence.fromString("PEPTM(Oxidation)IDE")
    repr_str = repr(aas_repr)
    assert "AASequence(" in repr_str
    assert "sequence=" in repr_str
    assert "PEPTM(Oxidation)IDE" in repr_str
    assert "length=" in repr_str
    assert "mono_mass=" in repr_str
    assert "modified=True" in repr_str
    # __str__ returns the peptide string (not repr)
    str_str = str(aas_repr)
    assert str_str == "PEPTM(Oxidation)IDE"

    # Test unmodified sequence
    aas_unmod = pyopenms.AASequence.fromString("PEPTIDE")
    repr_unmod = repr(aas_unmod)
    assert "modified=True" not in repr_unmod
    assert str(aas_unmod) == "PEPTIDE"

    # Test getAAFrequencies - matching C++ test case
    aas_freq = pyopenms.AASequence.fromString("THREEAAAWITHYYY")
    freq_table = aas_freq.getAAFrequencies()
    assert freq_table["T"] == 2
    assert freq_table["H"] == 2
    assert freq_table["R"] == 1
    assert freq_table["E"] == 2
    assert freq_table["A"] == 3
    assert freq_table["W"] == 1
    assert freq_table["I"] == 1
    assert freq_table["Y"] == 3
    assert len(freq_table) == 8


@report
def testElement():
    """
    @tests: Element
     Element.__init__
     Element.getAtomicNumber
     Element.getAverageWeight
     Element.getMonoWeight
     Element.getIsotopeDistribution
     Element.getName
     Element.getSymbol
    """
    # Element is read-only: build it via the full constructor (no setters exposed)
    iso = pyopenms.IsotopeDistribution()
    ins = pyopenms.Element("Carbon", "C", 6, 12.011, 12.0, iso)

    assert ins.getAtomicNumber() == 6
    assert ins.getAverageWeight() == 12.011
    assert ins.getMonoWeight() == 12.0
    ins.getIsotopeDistribution()
    assert ins.getName() == "Carbon"
    assert ins.getSymbol() == "C"

    # no mutators are exposed (the database elements are immutable)
    assert not hasattr(ins, "setName")
    assert not hasattr(ins, "setSymbol")
    assert not hasattr(ins, "setIsotopeDistribution")

    # the constructor takes plain str for name/symbol
    e = pyopenms.Element("blu", "Bl", 998, 1.0, 1.0, iso)
    assert e.getName() == "blu"
    assert e.getSymbol() == "Bl"

    # Element has no mutators (see above), so exercise the string handling
    # of the constructor instead: str and UTF-8 bytes both come back as str
    evil = u"blü"
    evil8 = evil.encode("utf8")

    e = pyopenms.Element("blu", evil, 998, 1.0, 1.0, iso)
    assert e.getSymbol() == u"blü"

    # bytes are accepted as input, but must be valid UTF-8
    e = pyopenms.Element("blu", evil8, 998, 1.0, 1.0, iso)
    assert e.getSymbol() == u"blü"
    assert isinstance(e.getSymbol(), str)

@report
def testResidue():
    """
    @tests: Residue
     Residue.__init__
    """
    ins = pyopenms.Residue()

    pyopenms.Residue.ResidueType.Full
    pyopenms.Residue.ResidueType.Internal
    pyopenms.Residue.ResidueType.NTerminal
    pyopenms.Residue.ResidueType.CTerminal
    pyopenms.Residue.ResidueType.AIon
    pyopenms.Residue.ResidueType.BIon
    pyopenms.Residue.ResidueType.CIon
    pyopenms.Residue.ResidueType.XIon
    pyopenms.Residue.ResidueType.YIon
    pyopenms.Residue.ResidueType.ZIon
    pyopenms.Residue.ResidueType.SizeOfResidueType


@report
def testResidueRepr():
    """
    @tests: Residue.__repr__
    """
    # Get a residue from the database
    rdb = pyopenms.ResidueDB()
    glycine = rdb.getResidue("Glycine")

    # Test __repr__ method
    repr_str = repr(glycine)
    assert "Residue(" in repr_str
    assert "name=" in repr_str
    assert "Glycine" in repr_str
    assert "one_letter=" in repr_str
    assert "'G'" in repr_str
    assert "three_letter=" in repr_str
    assert "'Gly'" in repr_str
    assert "mono_mass=" in repr_str

    # Test __str__ method for unmodified residue
    str_str = str(glycine)
    assert str_str == "G"

    # Test with modified residue - get oxidized methionine
    methionine = rdb.getResidue("Methionine")
    str_str = str(methionine)
    assert str_str == "M"
    repr_str = repr(methionine)
    assert "Residue(" in repr_str
    assert "'M'" in repr_str
    assert "'Met'" in repr_str


@report
def testResidueModificationRepr():
    """
    @tests: ResidueModification.__repr__
    """
    # Get a modification from the database
    mdb = pyopenms.ModificationsDB()
    mod = mdb.getModification("Oxidation", "M", pyopenms.ResidueModification.TermSpecificity.ANYWHERE)

    # Test __repr__ and __str__ methods
    repr_str = repr(mod)
    assert "ResidueModification(" in repr_str
    str_str = str(mod)
    assert str_str == repr_str


@report
def testMobilityPeak1DRepr():
    """
    @tests: MobilityPeak1D.__repr__
    """
    p = pyopenms.MobilityPeak1D()
    p.setMobility(1.234)
    p.setIntensity(10000.0)

    # Test __repr__ and __str__ methods
    repr_str = repr(p)
    assert "MobilityPeak1D(" in repr_str
    assert "mobility=" in repr_str
    assert "intensity=" in repr_str
    str_str = str(p)
    assert str_str == repr_str


@report
def testIsotopeDistribution():
    """
    @tests: IsotopeDistribution
     IsotopeDistribution.__init__
    """
    ins = pyopenms.IsotopeDistribution()

    ins.getMax()
    ins.getMin()
    ins.size()
    ins.clear()
    ins.renormalize()
    ins.trimLeft(6.0)
    ins.trimRight(8.0)

    ins.clear()
    ins.insert(1, 2)
    ins.insert(6, 5)

    assert ins.size() == 2

    for p in ins:
        print(p)

    # Test __repr__ and __str__ methods
    iso_repr = pyopenms.IsotopeDistribution()
    iso_repr.insert(100.0, 0.9)
    iso_repr.insert(101.0, 0.08)
    iso_repr.insert(102.0, 0.02)

    repr_str = repr(iso_repr)
    assert "IsotopeDistribution(" in repr_str
    assert "num_isotopes=" in repr_str
    assert "mass_range=" in repr_str
    str_str = str(iso_repr)
    assert str_str == repr_str


@report
def testFineIsotopePatternGenerator():
    """
    @tests: FineIsotopePatternGenerator
    """

    iso = pyopenms.FineIsotopePatternGenerator()
    iso.setThreshold(1e-5)
    iso.setAbsolute(True)
    assert iso.getAbsolute() 

    methanol = pyopenms.EmpiricalFormula("CH3OH")
    water = pyopenms.EmpiricalFormula("H2O")
    mw = methanol + water
    iso_dist = mw.getIsotopeDistribution(pyopenms.FineIsotopePatternGenerator(1e-20, False, False))
    assert len(iso_dist.getContainer()) == 56
    iso_dist = mw.getIsotopeDistribution(pyopenms.FineIsotopePatternGenerator(1e-200, False, False))
    assert len(iso_dist.getContainer()) == 84

    c100 = pyopenms.EmpiricalFormula("C100")
    iso_dist = c100.getIsotopeDistribution(pyopenms.FineIsotopePatternGenerator(1e-200, False, False))
    assert len(iso_dist.getContainer()) == 101
    assert c100.getIsotopeDistribution(pyopenms.FineIsotopePatternGenerator(1e-2, False, False)).size() == 6
    assert c100.getIsotopeDistribution(pyopenms.FineIsotopePatternGenerator(1e-2, False, True)).size() == 5
    assert c100.getIsotopeDistribution(pyopenms.FineIsotopePatternGenerator(1e-2, True, False)).size() == 5
    assert c100.getIsotopeDistribution(pyopenms.FineIsotopePatternGenerator(1e-2, True, True)).size() == 5

    assert c100.getIsotopeDistribution(pyopenms.FineIsotopePatternGenerator(1e-10, False, False)).size() == 14
    assert c100.getIsotopeDistribution(pyopenms.FineIsotopePatternGenerator(1e-10, False, True)).size() == 13
    assert c100.getIsotopeDistribution(pyopenms.FineIsotopePatternGenerator(1e-10, True, False)).size() == 10
    assert c100.getIsotopeDistribution(pyopenms.FineIsotopePatternGenerator(1e-10, True, True)).size() == 10

    iso = pyopenms.FineIsotopePatternGenerator(1e-5, False, False)
    isod = iso.run(methanol)
    assert len(isod.getContainer()) == 6
    assert abs(isod.getContainer()[0].getMZ() - 32.0262151276) < 1e-5
    assert isod.getContainer()[0].getIntensity() - 0.986442089081 < 1e-5

@report
def testCoarseIsotopePatternGenerator():
    """
    @tests: CoarseIsotopePatternGenerator
    CoarseIsotopePatternGenerator.__init__
    CoarseIsotopePatternGenerator.getMaxIsotope()
    CoarseIsotopePatternGenerator.setMaxIsotope()
    CoarseIsotopePatternGenerator.estimateFromPeptideWeight()
    """

    iso = pyopenms.CoarseIsotopePatternGenerator()
    iso.setMaxIsotope(5)
    assert iso.getMaxIsotope() == 5
    res = iso.estimateFromPeptideWeight(500)

    methanol = pyopenms.EmpiricalFormula("CH3OH")
    water = pyopenms.EmpiricalFormula("H2O")
    mw = methanol + water
    iso_dist = mw.getIsotopeDistribution(pyopenms.CoarseIsotopePatternGenerator(3))
    assert len(iso_dist.getContainer()) == 3, len(iso_dist.getContainer())
    iso_dist = mw.getIsotopeDistribution(pyopenms.CoarseIsotopePatternGenerator(0))
    assert len(iso_dist.getContainer()) == 18, len(iso_dist.getContainer()) 

    iso = pyopenms.CoarseIsotopePatternGenerator(10)
    isod = iso.run(methanol)
    assert len(isod.getContainer()) == 10, len(isod.getContainer()) 
    assert abs(isod.getContainer()[0].getMZ() - 32.0262151276) < 1e-5
    assert isod.getContainer()[0].getIntensity() - 0.986442089081 < 1e-5
    
@report
def testEmpiricalFormula():
    """
    @tests: EmpiricalFormula 
     EmpiricalFormula.__init__
     EmpiricalFormula.getMonoWeight
     EmpiricalFormula.getAverageWeight
     EmpiricalFormula.getIsotopeDistribution
     EmpiricalFormula.getNumberOfAtoms
     EmpiricalFormula.setCharge
     EmpiricalFormula.getCharge
     EmpiricalFormula.toString
     EmpiricalFormula.isEmpty
     EmpiricalFormula.isCharged
     EmpiricalFormula.hasElement
     EmpiricalFormula.hasElement
    """
    ins = pyopenms.EmpiricalFormula()

    ins.getMonoWeight()
    ins.getAverageWeight()
    ins.getIsotopeDistribution(pyopenms.CoarseIsotopePatternGenerator(0))
    # ins.getNumberOf(0)
    # ins.getNumberOf("test")
    ins.getNumberOfAtoms()
    ins.setCharge(2)
    ins.getCharge()
    ins.toString()
    ins.isEmpty()
    ins.isCharged()
    ins.hasElement( pyopenms.Element() )

    ef = pyopenms.EmpiricalFormula("C2H5")
    s = ef.toString()
    assert s == "C2H5"
    m = ef.getElementalComposition()
    assert m["C"] == 2
    assert m["H"] == 5
    assert ef.getNumberOfAtoms() == 7

    # Test __repr__ and __str__ methods
    ef_repr = pyopenms.EmpiricalFormula("C6H12O6")
    repr_str = repr(ef_repr)
    assert "EmpiricalFormula(" in repr_str
    assert "formula=" in repr_str
    assert "C6H12O6" in repr_str
    assert "mono_mass=" in repr_str
    str_str = str(ef_repr)
    # __str__ returns just the formula, __repr__ returns detailed info
    assert str_str == "C6H12O6"
    assert str_str != repr_str


@report
def testModificationDefinitionsSet():
    """
    @tests: ModificationDefinitionsSet
     ModificationDefinitionsSet.__init__
    """
    empty = pyopenms.ModificationDefinitionsSet()
    fixed = ["Carbamidomethyl"]
    variable = ["Oxidation"]
    full = pyopenms.ModificationDefinitionsSet(fixed, variable)

@report
def test_AcquisitionInfo():
    """
    @tests: AcquisitionInfo
     AcquisitionInfo.__init__
     AcquisitionInfo.__eq__
     AcquisitionInfo.__ge__
     AcquisitionInfo.__gt__
     AcquisitionInfo.__le__
     AcquisitionInfo.__lt__
     AcquisitionInfo.__ne__
     AcquisitionInfo.getMethodOfCombination
     AcquisitionInfo.setMethodOfCombination
    """

    ai = pyopenms.AcquisitionInfo()
    ai.__doc__

    assert ai == ai
    assert not ai != ai
    ai.setMethodOfCombination("ABC")
    assert ai.getMethodOfCombination() == "ABC"

@report
def test_BaseFeature():
    """
    @tests: BaseFeature
     BaseFeature.__init__
     BaseFeature.clearUniqueId
     BaseFeature.ensureUniqueId
     BaseFeature.getCharge
     BaseFeature.getKeys
     BaseFeature.getMetaValue
     BaseFeature.getQuality
     BaseFeature.getUniqueId
     BaseFeature.getWidth
     BaseFeature.hasInvalidUniqueId
     BaseFeature.hasValidUniqueId
     BaseFeature.metaValueExists
     BaseFeature.removeMetaValue
     BaseFeature.setCharge
     BaseFeature.setMetaValue
     BaseFeature.setQuality
     BaseFeature.setWidth
     BaseFeature.clearMetaInfo
     BaseFeature.setUniqueId
    """
    bf = pyopenms.BaseFeature()
    _testMetaInfoInterface(bf)
    _testUniqueIdInterface(bf)
    bf.clearUniqueId()
    assert bf.ensureUniqueId()
    assert bf.getCharge() == 0
    assert isinstance(bf.getQuality(), float)
    assert isinstance(bf.getUniqueId(), int)
    assert isinstance(bf.getWidth(), float)

    assert not bf.hasInvalidUniqueId()
    assert bf.hasValidUniqueId()


    _testMetaInfoInterface(bf)
    bf.setCharge(1)
    bf.setQuality(0.0)
    bf.setWidth(1.0)

@report
def test_AnnotationState():
    """
    @tests: AnnotationState
     AnnotationState.__init__
    """
    # AnnotationState is nested under BaseFeature in nanobind
    AnnotationState = pyopenms.BaseFeature.AnnotationState
    assert AnnotationState.FEATURE_ID_NONE is not None
    assert AnnotationState.FEATURE_ID_SINGLE is not None
    assert AnnotationState.FEATURE_ID_MULTIPLE_SAME is not None
    assert AnnotationState.FEATURE_ID_MULTIPLE_DIVERGENT is not None
    assert AnnotationState.SIZE_OF_ANNOTATIONSTATE is not None

@report
def testChecksumType():
    """
    @tests: ChecksumType
     ChecksumType.MD5
     ChecksumType.SHA1
     ChecksumType.SIZE_OF_CHECKSUMTYPE
     ChecksumType.UNKNOWN_CHECKSUM
    """
    assert pyopenms.SourceFile.ChecksumType.MD5 is not None
    assert pyopenms.SourceFile.ChecksumType.SHA1 is not None
    assert pyopenms.SourceFile.ChecksumType.SIZE_OF_CHECKSUMTYPE is not None
    assert pyopenms.SourceFile.ChecksumType.UNKNOWN_CHECKSUM is not None


@report
def testChromatogramPeak():
    """
    @tests: ChromatogramPeak
     ChromatogramPeak.__init__
     ChromatogramPeak.__eq__
     ChromatogramPeak.__ge__
     ChromatogramPeak.__gt__
     ChromatogramPeak.__le__
     ChromatogramPeak.__lt__
     ChromatogramPeak.__ne__
     ChromatogramPeak.getIntensity
     ChromatogramPeak.getRT
     ChromatogramPeak.setIntensity
     ChromatogramPeak.setRT
    """
    p = pyopenms.ChromatogramPeak()
    assert p == p
    assert not p != p


    p.setIntensity(12.0)
    p.setRT(34.0)
    assert p.getIntensity() == 12.0
    assert p.getRT() == 34.0

    # Test __repr__ and __str__ methods
    repr_str = repr(p)
    assert "ChromatogramPeak(" in repr_str
    assert "rt=" in repr_str
    assert "intensity=" in repr_str
    str_str = str(p)
    assert str_str == repr_str

    # Test constructor with RT and intensity
    p2 = pyopenms.ChromatogramPeak(100.5, 5000.0)
    assert p2.getRT() == 100.5
    assert p2.getIntensity() == 5000.0

    # Test constructor with int RT (DPosition1 converter accepts int/float)
    p3 = pyopenms.ChromatogramPeak(200, 10000.0)
    assert p3.getRT() == 200.0
    assert p3.getIntensity() == 10000.0

    # Test getPosition returns float
    pos = p2.getPosition()
    assert isinstance(pos, float)
    assert pos == 100.5

    # Test setPosition with float
    p2.setPosition(300.0)
    assert p2.getRT() == 300.0
    assert p2.getPosition() == 300.0

    # Test setPosition with int (DPosition1 converter accepts int/float)
    p2.setPosition(400)
    assert p2.getRT() == 400.0


@report
def testChromatogramToosl():
    """
    @tests: ChromatogramTools
     ChromatogramTools.__init__
     ChromatogramTools.convertChromatogramsToSpectra
     ChromatogramTools.convertSpectraToChromatograms
    """
    pyopenms.ChromatogramTools()
    pyopenms.ChromatogramTools.convertChromatogramsToSpectra
    pyopenms.ChromatogramTools.convertSpectraToChromatograms


@report
def testConsensusFeature():
    """
    @tests: ConsensusFeature
     ConsensusFeature.__eq__
     ConsensusFeature.__ge__
     ConsensusFeature.__gt__
     ConsensusFeature.__le__
     ConsensusFeature.__lt__
     ConsensusFeature.__ne__
     ConsensusFeature.__init__
     ConsensusFeature.clearUniqueId
     ConsensusFeature.computeConsensus
     ConsensusFeature.computeDechargeConsensus
     ConsensusFeature.computeMonoisotopicConsensus
     ConsensusFeature.ensureUniqueId
     ConsensusFeature.getCharge
     ConsensusFeature.getKeys
     ConsensusFeature.getMetaValue
     ConsensusFeature.getQuality
     ConsensusFeature.getUniqueId
     ConsensusFeature.getWidth
     ConsensusFeature.hasInvalidUniqueId
     ConsensusFeature.hasValidUniqueId
     ConsensusFeature.insert
     ConsensusFeature.metaValueExists
     ConsensusFeature.removeMetaValue
     ConsensusFeature.setCharge
     ConsensusFeature.setMetaValue
     ConsensusFeature.setQuality
     ConsensusFeature.setWidth
     ConsensusFeature.clearMetaInfo
     ConsensusFeature.setUniqueId
     ConsensusFeature.size

     ConsensusFeature.getIDMatches
     ConsensusFeature.getIDQueries
    """


    f = pyopenms.ConsensusFeature()
    f_ = copy.copy(f)
    assert f_ == f
    f_ = copy.deepcopy(f)
    assert f_ == f
    f_ = pyopenms.ConsensusFeature(f)
    assert f_ == f

    _testUniqueIdInterface(f)
    _testMetaInfoInterface(f)

    f.setCharge(1)
    f.setQuality(2.0)
    f.setWidth(4.0)
    assert f.getCharge() == 1
    assert f.getQuality() == 2.0
    assert f.getWidth() == 4.0

    f.insert(0, pyopenms.Peak2D(), 1)
    f.insert(1, pyopenms.BaseFeature())
    f.insert(2, pyopenms.ConsensusFeature())

    f.computeConsensus()
    f.computeDechargeConsensus
    f.computeMonoisotopicConsensus()

    assert f.size() >= 0

    # the links of the feature to the identifications of its map
    assert len(f.getIDMatches()) == 0
    assert len(f.getIDQueries()) == 0

    # Test __repr__ and __str__ methods
    cf_repr = pyopenms.ConsensusFeature()
    cf_repr.setRT(1234.5)
    cf_repr.setMZ(445.678)
    cf_repr.setIntensity(100000.0)
    cf_repr.setCharge(2)
    cf_repr.insert(0, pyopenms.Peak2D(), 1)
    cf_repr.insert(1, pyopenms.BaseFeature())

    repr_str = repr(cf_repr)
    assert "ConsensusFeature(" in repr_str
    assert "rt=" in repr_str
    assert "mz=" in repr_str
    assert "intensity=" in repr_str
    assert "num_features=" in repr_str
    str_str = str(cf_repr)
    assert str_str == repr_str


@report
def testConsensusMap():
    """
    @tests: ConsensusMap
     ConsensusMap.__eq__
     ConsensusMap.__ge__
     ConsensusMap.__gt__
     ConsensusMap.__init__
     ConsensusMap.__iter__
     ConsensusMap.__le__
     ConsensusMap.__len__
     ConsensusMap.__lt__
     ConsensusMap.__ne__
     ConsensusMap.append
     ConsensusMap.clear
     ConsensusMap.clearUniqueId
     ConsensusMap.ensureUniqueId
     ConsensusMap.extend
     ConsensusMap.getDataProcessing
     ConsensusMap.getColumnHeaders
     ConsensusMap.getIdentificationData
     ConsensusMap.clearIdentifications
     ConsensusMap.getUniqueId
     ConsensusMap.hasInvalidUniqueId
     ConsensusMap.hasValidUniqueId
     ConsensusMap.setDataProcessing
     ConsensusMap.setColumnHeaders
     ConsensusMap.setUniqueId
     ConsensusMap.setUniqueIds
     ConsensusMap.size
     ConsensusMap.sortByIntensity
     ConsensusMap.sortByMZ
     ConsensusMap.sortByMaps
     ConsensusMap.sortByPosition
     ConsensusMap.sortByQuality
     ConsensusMap.sortByRT
     ConsensusMap.sortBySize
     ConsensusMap.updateRanges
     """
    m = pyopenms.ConsensusMap()
    m_ = copy.copy(m)
    assert m_ == m
    m_ = copy.deepcopy(m)
    assert m_ == m
    m_ = pyopenms.ConsensusMap(m)
    assert m_ == m

    m.clear()
    m.clearUniqueId()
    m.ensureUniqueId()
    m.getDataProcessing()
    m.getColumnHeaders()
    assert m.getIdentificationData().empty()
    m.clearIdentifications()
    m.getUniqueId()
    m.hasInvalidUniqueId()
    m.hasValidUniqueId()
    m.setDataProcessing
    m.setColumnHeaders
    m.setUniqueId
    m.setUniqueIds
    m.size()
    m.sortByIntensity()
    m.sortByMZ()
    m.sortByMaps()
    m.sortByPosition()
    m.sortByQuality()
    m.sortByRT()
    m.sortBySize()
    # We need to add a feature to the map before calling updateRanges otherwise the getMin and getMax throw an error.
    f = pyopenms.ConsensusFeature()
    f.setCharge(1)
    f.setQuality(2.0)
    f.setWidth(4.0)
    m.push_back(f)
    m.push_back(f)

    m.updateRanges()

    assert isinstance(m.getMinRT(), float)
    assert isinstance(m.getMinRT(), float)
    assert isinstance(m.getMaxMZ(), float)
    assert isinstance(m.getMaxMZ(), float)
    assert isinstance(m.getMinIntensity(), float)
    assert isinstance(m.getMaxIntensity(), float)

    m.getIdentifier()
    m.getLoadedFileType()
    m.getLoadedFilePath()
    
 
    intydf = m.get_intensity_df()
    metadf = m.get_metadata_df()
    assert intydf.shape[0] == 2
    assert metadf.shape[0] == 2

    assert m == m
    assert not m != m

    # Test __repr__ and __str__ methods
    cm_repr = pyopenms.ConsensusMap()
    cf1 = pyopenms.ConsensusFeature()
    cf1.setRT(100.0)
    cf1.setMZ(500.0)
    cf2 = pyopenms.ConsensusFeature()
    cf2.setRT(200.0)
    cf2.setMZ(600.0)
    cm_repr.push_back(cf1)
    cm_repr.push_back(cf2)
    cm_repr.setExperimentType("label-free")

    repr_str = repr(cm_repr)
    assert "ConsensusMap(" in repr_str
    assert "num_consensus_features=" in repr_str

    # Test __len__, append, and extend methods
    cm_len = pyopenms.ConsensusMap()
    assert len(cm_len) == 0
    assert len(cm_len) == cm_len.size()

    cf_test1 = pyopenms.ConsensusFeature()
    cf_test1.setRT(100.0)
    cf_test1.setMZ(500.0)

    cf_test2 = pyopenms.ConsensusFeature()
    cf_test2.setRT(200.0)
    cf_test2.setMZ(600.0)

    cf_test3 = pyopenms.ConsensusFeature()
    cf_test3.setRT(300.0)
    cf_test3.setMZ(700.0)

    # Test append (single item)
    cm_len.append(cf_test1)
    assert len(cm_len) == 1
    assert len(cm_len) == cm_len.size()

    # Test extend with list
    cm_len.extend([cf_test2, cf_test3])
    assert len(cm_len) == 3
    assert len(cm_len) == cm_len.size()

    # Verify the features were added correctly
    assert cm_len[0].getRT() == 100.0
    assert cm_len[1].getRT() == 200.0
    assert cm_len[2].getRT() == 300.0

    # Test extend with another ConsensusMap
    cm_source = pyopenms.ConsensusMap()
    cf_test4 = pyopenms.ConsensusFeature()
    cf_test4.setRT(400.0)
    cf_test4.setMZ(800.0)
    cm_source.push_back(cf_test4)

    cm_len.extend(cm_source)
    assert len(cm_len) == 4
    assert cm_len[3].getRT() == 400.0

@report
def testConsensusXMLFile():
    """
    @tests: ConsensusXMLFile
     ConsensusXMLFile.__init__
     ConsensusXMLFile.getOptions
     ConsensusXMLFile.load
     ConsensusXMLFile.store
    """
    f = pyopenms.ConsensusXMLFile()
    f.getOptions()
    assert f.load is not None
    assert f.store is not None

@report
def testXTandemXMLFile():
    """
    @tests: XTandemXMLFile
     XTandemXMLFile.__init__
     XTandemXMLFile.load
     XTandemXMLFile.setModificationDefinitionsSet
    """
    f = pyopenms.XTandemXMLFile()
    assert f.load is not None

@report
def testXTandemInfile():
    """
    """
    f = pyopenms.XTandemInfile()

    f.setFragmentMassTolerance is not None
    f.getFragmentMassTolerance is not None

    f.setPrecursorMassTolerancePlus is not None
    f.getPrecursorMassTolerancePlus is not None
    f.setPrecursorMassToleranceMinus is not None
    f.getPrecursorMassToleranceMinus is not None

    f.setPrecursorErrorType is not None
    f.getPrecursorErrorType is not None

    f.setFragmentMassErrorUnit is not None
    f.getFragmentMassErrorUnit is not None
    f.setPrecursorMassErrorUnit is not None
    f.getPrecursorMassErrorUnit is not None

    f.setNumberOfThreads is not None
    f.getNumberOfThreads is not None

    f.setModifications is not None
    f.getModifications is not None

    f.setOutputFilename is not None
    f.getOutputFilename is not None
    f.setInputFilename is not None
    f.getInputFilename is not None
    f.setTaxonomyFilename is not None
    f.getTaxonomyFilename is not None
    f.setDefaultParametersFilename is not None
    f.getDefaultParametersFilename is not None


    f.setTaxon("testTaxon")
    assert f.getTaxon() == "testTaxon"

    assert f.setMaxPrecursorCharge is not None
    assert f.getMaxPrecursorCharge is not None

    assert f.setNumberOfMissedCleavages is not None
    assert f.getNumberOfMissedCleavages is not None

    assert f.setMaxValidEValue is not None
    assert f.getMaxValidEValue is not None

    assert f.setSemiCleavage is not None
    assert f.setAllowIsotopeError is not None
    assert f.write is not None
    assert f.setCleavageSite is not None
    assert f.getCleavageSite is not None

@report
def testSignalToNoiseEstimatorMedian():
    """
    @tests: SignalToNoiseEstimatorMedian
     SignalToNoiseEstimatorMedian.__init__
    """
    f = pyopenms.SignalToNoiseEstimatorMedian()
    assert f.init is not None
    assert f.getSignalToNoise is not None

@pytest.mark.skip(reason="SignalToNoiseEstimatorMedianChrom not bound (template instantiation for chromatograms)")
@report
def testSignalToNoiseEstimatorMedianChrom():
    """
    @tests: SignalToNoiseEstimatorMedianChrom
     SignalToNoiseEstimatorMedianChrom.__init__
    """
    f = pyopenms.SignalToNoiseEstimatorMedianChrom()
    assert f.init is not None
    assert f.getSignalToNoise is not None

@report
def testConvexHull2D():
    """
    @tests: ConvexHull2D
     ConvexHull2D.__eq__
     ConvexHull2D.__ge__
     ConvexHull2D.__gt__
     ConvexHull2D.__init__
     ConvexHull2D.__le__
     ConvexHull2D.__lt__
     ConvexHull2D.__ne__
     ConvexHull2D.clear
     """
    ch = pyopenms.ConvexHull2D()
    ch.clear()
    assert ch == ch

    # Test __repr__ and __str__ methods
    ch_repr = pyopenms.ConvexHull2D()
    ch_repr.addPointXY(100.0, 400.0)
    ch_repr.addPointXY(110.0, 400.0)
    ch_repr.addPointXY(110.0, 410.0)
    ch_repr.addPointXY(100.0, 410.0)

    repr_str = repr(ch_repr)
    assert "ConvexHull2D(" in repr_str
    assert "num_points=" in repr_str


@report
def testDataProcessing(dp=pyopenms.DataProcessing()):

    """
    @tests: DataProcessing
     DataProcessing.__init__
     DataProcessing.getKeys
     DataProcessing.getMetaValue
     DataProcessing.getProcessingActions
     DataProcessing.getSoftware
     DataProcessing.isMetaEmpty
     DataProcessing.metaValueExists
     DataProcessing.removeMetaValue
     DataProcessing.setCompletionTime
     DataProcessing.setMetaValue
     DataProcessing.setProcessingActions
     DataProcessing.setSoftware
     DataProcessing.__eq__
     DataProcessing.__ge__
     DataProcessing.__gt__
     DataProcessing.__le__
     DataProcessing.__lt__
     DataProcessing.__ne__
     DataProcessing.clearMetaInfo
     DataProcessing.getCompletionTime
    """

    _testMetaInfoInterface(dp)

    assert dp == dp
    assert not dp != dp

    # assert isinstance(dp.getCompletionTime().getDate(), bytes)
    # assert isinstance(dp.getCompletionTime().getTime(), bytes)
    dp.clearMetaInfo()
    k = []
    dp.getKeys(k)
    assert k == []
    dp.getMetaValue
    ac = dp.getProcessingActions()
    assert ac == set(())
    ac = set([ pyopenms.DataProcessing.ProcessingAction.PEAK_PICKING, pyopenms.DataProcessing.ProcessingAction.BASELINE_REDUCTION])
    dp.setProcessingActions(ac)
    assert len(dp.getProcessingActions() ) == 2
    _testStrOutput(dp.getSoftware().getName())
    _testStrOutput(dp.getSoftware().getVersion())
    dp.isMetaEmpty()
    dp.metaValueExists
    dp.removeMetaValue
    # dp.setCompletionTime(pyopenms.DateTime.now())
    s = dp.getSoftware()
    s.setName("pyopenms")
    dp.setSoftware(s)

    assert dp.getSoftware().getName() == "pyopenms"

    # Test getAllNamesOf method
    action_names = pyopenms.DataProcessing.getAllNamesOfProcessingAction()
    assert len(action_names) == pyopenms.DataProcessing.ProcessingAction.SIZE_OF_PROCESSINGACTION.value
    assert action_names[pyopenms.DataProcessing.ProcessingAction.PEAK_PICKING.value] == "Peak picking"
    assert action_names[pyopenms.DataProcessing.ProcessingAction.SMOOTHING.value] == "Smoothing"


@report
def testDataType():
    """
    @tests: DataType
     DataType.DOUBLE_LIST
     DataType.DOUBLE_VALUE
     DataType.EMPTY_VALUE
     DataType.INT_LIST
     DataType.INT_VALUE
     DataType.STRING_LIST
     DataType.STRING_VALUE
    """
    assert pyopenms.DataType.DOUBLE_LIST is not None
    assert pyopenms.DataType.DOUBLE_VALUE is not None
    assert pyopenms.DataType.EMPTY_VALUE is not None
    assert pyopenms.DataType.INT_LIST is not None
    assert pyopenms.DataType.INT_VALUE is not None
    assert pyopenms.DataType.STRING_LIST is not None
    assert pyopenms.DataType.STRING_VALUE is not None

@report
def testDataValue():
    """
    @tests: DataValue
     DataValue.__init__
     DataValue.isEmpty
     DataValue.toDoubleList
     DataValue.toDouble
     DataValue.toInt
     DataValue.toIntList
     DataValue.toString
     DataValue.toStringList
     DataValue.valueType

    """
    a = pyopenms.DataValue()
    assert a.isEmpty()

    a = pyopenms.DataValue(1)
    assert not a.isEmpty()
    assert a.toInt() == 1
    assert a.valueType() == pyopenms.DataType.INT_VALUE

    a = pyopenms.DataValue(1.0)
    assert not a.isEmpty()
    assert a.toDouble() == 1.0
    assert a.valueType() == pyopenms.DataType.DOUBLE_VALUE

    a = pyopenms.DataValue("1")
    assert not a.isEmpty()
    assert a.toString() == "1"
    assert a.valueType() == pyopenms.DataType.STRING_VALUE

    a = pyopenms.DataValue([1])
    assert not a.isEmpty()
    assert a.toIntList() == [1]
    assert a.valueType() == pyopenms.DataType.INT_LIST

    a = pyopenms.DataValue([1.0])
    assert not a.isEmpty()
    assert a.toDoubleList() == [1.0]
    assert a.valueType() == pyopenms.DataType.DOUBLE_LIST

    a = pyopenms.DataValue(["1.0"])
    assert not a.isEmpty()
    assert a.toStringList() == ["1.0"]
    assert a.valueType() == pyopenms.DataType.STRING_LIST

    assert pyopenms.MSSpectrum().getMetaValue("nonexisingkey") is None

@report
def testAdduct():
    """
    @tests: Adduct
     Adduct.__init__
    """
    a = pyopenms.Adduct()

@report
def testGaussFitter():
    """
    @tests: GaussFitter
     GaussFitter.__init__
    """
    ins = pyopenms.GaussFitter()

@report
def testGaussFitResult():
    """
    @tests: GaussFitResult
     GaussFitResult.__init__
    """
    ins = pyopenms.GaussFitResult(0.0, 0.0, 0.0)
    ins.A = 5.0
    ins.x0 = 5.0
    ins.sigma = 5.0

@report
def testChargePair():
    """
    @tests: ChargePair
     ChargePair.__init__
    """
    a = pyopenms.ChargePair()

@report
def testCompomer():
    """
    @tests: Compomer
     Compomer.__init__
    """
    a = pyopenms.Compomer()

@report
def testCVMappings():
    """
    @tests: CVMappings
     CVMappings.__init__
    """
    val = pyopenms.CVMappings()

@report
def testCVMappingFile():
    """
    @tests: CVMappingFile
     CVMappingFile.__init__
    """
    val = pyopenms.CVMappingFile()

    assert pyopenms.CVMappingFile().load

@report
def testControlledVocabulary():
    """
    @tests: ControlledVocabulary
     ControlledVocabulary.__init__
    """
    val = pyopenms.ControlledVocabulary()

    assert pyopenms.ControlledVocabulary().loadFromOBO

@report
def testSemanticValidator():
    """
    @tests: SemanticValidator
     SemanticValidator.__init__
    """
    m = pyopenms.CVMappings()
    cv = pyopenms.ControlledVocabulary()

    val = pyopenms.SemanticValidator(m, cv)

    assert val.validate is not None
    assert val.setCheckTermValueTypes is not None
    assert val.setCheckUnits is not None


# @report
# def testDateTime():
#     """
#     @tests: DateTime
#      DateTime.__init__
#      DateTime.getDate
#      DateTime.getTime
#      DateTime.now
#     """
#     d = pyopenms.DateTime()
#     assert isinstance( d.getDate(), bytes)
#     assert isinstance( d.getTime(), bytes)
#     d = pyopenms.DateTime.now()
#     assert isinstance( d.getDate(), bytes)
#     assert isinstance( d.getTime(), bytes)
# 
#     d.clear()
#     d.set("01.01.2001 11:11:11")
#     assert d.get() == "2001-01-01 11:11:11"

@report
def testFeature():
    """
    @tests: Feature
     Feature.__init__
     Feature.clearUniqueId
     Feature.ensureUniqueId
     Feature.getCharge
     Feature.getIntensity
     Feature.getKeys
     Feature.getMZ
     Feature.getMetaValue
     Feature.getQuality
     Feature.getRT
     Feature.getUniqueId
     Feature.getWidth
     Feature.hasInvalidUniqueId
     Feature.hasValidUniqueId
     Feature.metaValueExists
     Feature.removeMetaValue
     Feature.setCharge
     Feature.setIntensity
     Feature.setMZ
     Feature.setMetaValue
     Feature.setQuality
     Feature.setRT
     Feature.setWidth
     Feature.__eq__
     Feature.__ge__
     Feature.__gt__
     Feature.__le__
     Feature.__lt__
     Feature.__ne__
     Feature.clearMetaInfo

     Feature.getConvexHulls
     Feature.getSubordinates
     Feature.setConvexHulls
     Feature.setSubordinates
     Feature.setUniqueId

     Feature.getIDMatches
     Feature.getIDQueries
    """
    f = pyopenms.Feature()
    _testMetaInfoInterface(f)
    _testUniqueIdInterface(f)

    f.setConvexHulls(f.getConvexHulls())
    f.setSubordinates(f.getSubordinates())
    f.setUniqueId(12345)

    assert f == f
    assert not f != f

    f.setCharge(-1)
    assert f.getCharge() == -1
    f.setIntensity(10.0)
    assert f.getIntensity() == 10.0
    f.setQuality(0, 20.0)
    assert f.getQuality(0) == 20.0
    f.setRT(30.0)
    assert f.getRT() == 30.0
    f.setWidth(40.0)
    assert f.getWidth() == 40.0

    # the links of the feature to the identifications of its map
    assert len(f.getIDMatches()) == 0
    assert len(f.getIDQueries()) == 0

    # Test __repr__ and __str__ methods
    f_repr = pyopenms.Feature()
    f_repr.setRT(1234.5)
    f_repr.setMZ(445.678)
    f_repr.setIntensity(100000.0)
    f_repr.setCharge(2)
    f_repr.setOverallQuality(0.95)
    
    repr_str = repr(f_repr)
    assert "Feature(" in repr_str
    assert "rt=" in repr_str
    assert "mz=" in repr_str
    assert "intensity=" in repr_str
    assert "charge=" in repr_str
    assert "quality=" in repr_str
    
    # Test str method
    str_str = str(f_repr)
    assert str_str == repr_str


@report
def testFeatureFileOptions():
    """
    @tests: FeatureFileOptions
     FeatureFileOptions.__init__
     FeatureFileOptions.getLoadConvexHull
     FeatureFileOptions.getLoadSubordinates
     FeatureFileOptions.getMetadataOnly
     FeatureFileOptions.getSizeOnly
     FeatureFileOptions.setLoadConvexHull
     FeatureFileOptions.setLoadSubordinates
     FeatureFileOptions.setMetadataOnly
     FeatureFileOptions.setSizeOnly
    """

    fo = pyopenms.FeatureFileOptions()
    fo.getLoadConvexHull()
    fo.getLoadSubordinates()
    fo.getSizeOnly()
    assert fo.setLoadConvexHull is not None
    assert fo.setLoadSubordinates is not None
    assert fo.setMetadataOnly is not None
    assert fo.setSizeOnly is not None

@report
def _testParam(p):
    """
    @tests: Param
     Param.__init__
     Param.addTag
     Param.addTags
     Param.asDict
     Param.clearTags
     Param.copy
     Param.exists
     Param.get
     Param.getDescription
     Param.getEntry
     Param.getSectionDescription
     Param.getTags
     Param.getValue
     Param.hasTag
     Param.insert
     Param.setMaxFloat
     Param.setMaxInt
     Param.setMinFloat
     Param.setMinInt
     Param.setSectionDescription
     Param.setValidStrings
     Param.getValidStrings
     Param.setValue
     Param.size
     Param.update
     Param.__eq__
     Param.__ge__
     Param.__gt__
     Param.__le__
     Param.__lt__
     Param.__ne__
     ParamEntry.__init__
     ParamEntry.description
     ParamEntry.isValid
     ParamEntry.max_float
     ParamEntry.max_int
     ParamEntry.min_float
     ParamEntry.min_int
     ParamEntry.name
     ParamEntry.tags
     ParamEntry.valid_strings
     ParamEntry.value
     ParamEntry.__eq__
     ParamEntry.__ge__
     ParamEntry.__gt__
     ParamEntry.__le__
     ParamEntry.__lt__
     ParamEntry.__ne__
    """

    assert p == p

    dd = p.asDict()
    assert len(dd) == p.size()
    assert isinstance(dd, dict)

    for k in p.keys():
        #value = p.getValue(k)
        value = p[k]
        p[k] = value
        p.update(p)
        p.update(p.asDict())
        assert p[k] == value
        desc  = p.getDescription(k)
        tags  = p.getTags(k)
        p.setValue(k, value, desc, tags)
        p.setValue(k, value, desc)
        assert p.exists(k)
        # only set the section description if there are actually two or more sections
        if len(k.split(":")) < 2: continue
        f = k.split(":")[0]
        p.setSectionDescription(f, k)
        # keys inside maps should round-trip to native Python strings
        assert p.getSectionDescription(f) == k

        assert p.get(k) is not None

    assert len(p.values()) == len([p[k] for k in p.keys()])
    assert sorted(p.items()) == sorted((k, p[k]) for k in p.keys())

    assert not p.exists("asdflkj01231321321v")
    # value-only setValue() keeps an entry's tags, so k may still carry its defaults' tags
    tags_before = p.getTags(k)
    p.addTag(k, "a")
    p.addTags(k, ["", "c"])
    assert sorted(p.getTags(k)) == sorted(set(tags_before) | {"", "a", "c"})
    p.clearTags(k)
    assert p.getTags(k) == []

    pn = pyopenms.Param()
    pn.insert("master:", p)
    assert pn.exists("master:"+k)

    p1 = pn.copy("master:", True)
    assert p1 == p

    p1.update(p)
    p1.update(p,0)
    p1.update(p,1)
    p1.update(dd)

    p.setValidStrings
    p.getValidStrings
    p.setMinFloat
    p.setMaxFloat
    p.setMinInt
    p.setMaxInt
    ph = pyopenms.ParamXMLFile()
    ph.store("test.ini", p)
    p1 = pyopenms.Param()
    ph.load("test.ini", p1)
    assert p == p1

    e1 = p1.getEntry(k)
    fields = ["name", "description", "value", "tags", "valid_strings",
              "min_float", "max_float", "min_int", "max_int"]
    if e1.isBool():
        # a boolean parameter has no string restrictions from Python (issue #10116)
        fields.remove("valid_strings")
    for f in fields:
        assert getattr(e1, f) is not None

    assert e1 == e1

    assert p1.get("abcde", 7) == 7


@report
def testParamPythonicInterface():
    """
    @tests: Param
     Param.from_dict
     Param.to_dict
     Param.__iter__
     Param.__len__
     Param.__contains__
    """
    # Test from_dict() class method
    d = {"param1": 42, "param2": 3.14, "param3": "hello"}
    p = pyopenms.Param.from_dict(d)
    assert p.size() == 3
    assert p["param1"] == 42
    assert abs(p["param2"] - 3.14) < 0.001
    assert p["param3"] == "hello"

    # Test from_dict() with string keys
    d_str = {"str_param1": 100, "str_param2": 2.718}
    p2 = pyopenms.Param.from_dict(d_str)
    assert p2.size() == 2
    assert p2["str_param1"] == 100
    assert p2["str_param1"] == 100  # str key works

    # Test to_dict() returns string keys
    d_out = p.to_dict()
    assert isinstance(d_out, dict)
    assert len(d_out) == 3
    assert "param1" in d_out  # String key, not bytes
    assert d_out["param1"] == 42

    # Test asDict() returns str keys (nanobind returns str)
    d_str = p.asDict()
    assert "param1" in d_str
    assert d_str["param1"] == 42

    # Verify to_dict() and asDict() have same values and same key types (both str)
    assert len(p.to_dict()) == len(p.asDict())
    for str_key, value in p.to_dict().items():
        assert isinstance(str_key, str)
        assert p.asDict()[str_key] == value

    # Test __len__()
    assert len(p) == 3
    assert len(p) == p.size()

    # Test __iter__(): iterating a Param yields owned ParamEntry copies,
    # in the same order as keys()
    entries_from_iter = list(p)
    keys_from_method = p.keys()
    assert all(isinstance(e, pyopenms.ParamEntry) for e in entries_from_iter)
    assert [e.name for e in entries_from_iter] == keys_from_method
    assert len(entries_from_iter) == 3
    # comparing an entry with a non-entry is False rather than a TypeError
    assert not (entries_from_iter[0] == "not an entry")
    assert entries_from_iter[0] != "not an entry"

    # Test iteration in for loop
    count = 0
    for entry in p:
        assert p[entry.name] is not None
        count += 1
    assert count == 3

    # Test __contains__() with bytes key
    assert b"param1" in p
    assert b"nonexistent" not in p

    # Test __contains__() with string key
    assert "param1" in p
    assert "nonexistent" not in p

    # Test __getitem__() with string key
    assert p["param1"] == 42
    assert p["param2"] == p[b"param2"]

    # Test __setitem__() with string key
    p["new_param"] = 999
    assert p["new_param"] == 999
    assert p[b"new_param"] == 999

    # Test get() with string key
    assert p.get("param1") == 42
    assert p.get("nonexistent") is None
    assert p.get("nonexistent", "default") == "default"

    # Test get() with bytes key (backward compatibility)
    assert p.get(b"param1") == 42
    assert p.get(b"nonexistent") is None
    assert p.get(b"nonexistent", 123) == 123

    # Test round-trip: dict -> Param -> dict (now with string keys!)
    original = {"a": 1, "b": 2.5, "c": "test"}
    p3 = pyopenms.Param.from_dict(original)
    result = p3.to_dict()
    # Keys come back as strings, so direct comparison works
    assert len(result) == len(original)
    assert result == original  # Direct equality now works!

    # Test round-trip workflow: fetch, modify, write back
    p4 = pyopenms.Param.from_dict({"threshold": 0.5, "iterations": 10})
    d = p4.to_dict()
    d["threshold"] = 0.75  # Modify with string key
    d["new_key"] = "added"  # Add new key
    p4.update(d)
    assert p4["threshold"] == 0.75
    assert p4["iterations"] == 10
    assert p4["new_key"] == "added"

    # Test empty Param
    p_empty = pyopenms.Param()
    assert len(p_empty) == 0
    assert list(p_empty) == []
    assert "anything" not in p_empty
    assert p_empty.to_dict() == {}

    # Test from_dict() with empty dict
    p_from_empty = pyopenms.Param.from_dict({})
    assert len(p_from_empty) == 0


@report
def testParamStrRepr():
    """
    @tests: Param
     Param.__repr__
     Param.__str__
     ParamEntry.__repr__
     ParamEntry.__str__
    """
    # empty Param
    p_empty = pyopenms.Param()
    assert repr(p_empty) == "Param({})"
    assert str(p_empty) == "Param({})"

    p = pyopenms.Param()
    p.setValue("algorithm:threshold", 0.5, "Intensity threshold", ["advanced"])
    p.setMinFloat("algorithm:threshold", 0.0)
    p.setMaxFloat("algorithm:threshold", 1.0)
    p.setValue("algorithm:iterations", 10, "Number of\niterations")
    p.setMinInt("algorithm:iterations", 1)
    p.setValue("mode", "fast", "Processing mode")
    p.setValidStrings("mode", ["fast", "exact"])
    p.setValue("ms_levels", [1, 2], "")
    p.setValue("name", "unnamed")

    # repr(): Python-style, mirrors asDict()
    r = repr(p)
    assert r.startswith("Param({") and r.endswith("})")
    assert eval(r[len("Param("):-1]) == p.asDict()

    # str() (used by print()): one line per entry, in Param iteration order
    # (entries of a section come before its subsections)
    lines = str(p).split("\n")
    assert len(lines) == p.size()
    assert lines == [
        "mode = 'fast' (valid: 'fast', 'exact')  # Processing mode",
        "ms_levels = [1, 2]",
        "name = 'unnamed'",
        "algorithm:threshold = 0.5 (min=0.0, max=1.0) [advanced]  # Intensity threshold",
        # multi-line descriptions are flattened so each entry stays on one line
        "algorithm:iterations = 10 (min=1)  # Number of iterations",
    ]

    # ParamEntry
    e = p.getEntry("algorithm:threshold")
    assert repr(e) == "ParamEntry(name='threshold', value=0.5, description='Intensity threshold', tags=['advanced'])"
    assert str(e) == "threshold = 0.5 (min=0.0, max=1.0) [advanced]  # Intensity threshold"

    # print() must not raise and prints str()
    import io, contextlib
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        print(p)
    assert buf.getvalue() == str(p) + "\n"


@report
def testFeatureFinderAlgorithmPicked():
    """
    @tests: FeatureFinderAlgorithmPicked
     FeatureFinderAlgorithmPicked.__init__
     FeatureFinderAlgorithmPicked.getDefaults
     FeatureFinderAlgorithmPicked.getName
     FeatureFinderAlgorithmPicked.getParameters
     FeatureFinderAlgorithmPicked.getProductName
     FeatureFinderAlgorithmPicked.setName
     FeatureFinderAlgorithmPicked.setParameters
    """
    ff = pyopenms.FeatureFinderAlgorithmPicked()
    p = ff.getDefaults()
    _testParam(p)

    _testParam(ff.getParameters())

    assert ff.getName() == "FeatureFinderAlgorithmPicked"

    ff.setParameters(pyopenms.Param())

    ff.setName("test")
    assert ff.getName() == "test"


@report
def testExperimentalSettings():
    """
    @tests: ExperimentalSettings
     ExperimentalSettings.__init__
    """
    ff = pyopenms.ExperimentalSettings()

@report
def testFeatureDeconvolution():
    """
    @tests: FeatureDeconvolution
     FeatureDeconvolution.__init__
    """
    ff = pyopenms.FeatureDeconvolution()
    p = ff.getDefaults()
    _testParam(p)

    assert pyopenms.FeatureDeconvolution().compute is not None

@report
def testInternalCalibration():
    """
    @tests: InternalCalibration
     InternalCalibration.__init__
    """
    ff = pyopenms.InternalCalibration()
    p = ff.getDefaults()
    _testParam(p)

    assert pyopenms.InternalCalibration().fillCalibrants is not None
    assert pyopenms.InternalCalibration().getCalibrationPoints is not None
    assert pyopenms.InternalCalibration().calibrate is not None

@report
def testItraqConstants():
    """
    @tests: testItraqConstants
    """
    constants = pyopenms.ItraqConstants()

    assert pyopenms.ITRAQ_TYPES.FOURPLEX is not None
    assert pyopenms.ITRAQ_TYPES.EIGHTPLEX is not None
    assert pyopenms.ITRAQ_TYPES.TMT_SIXPLEX is not None

    assert constants.getIsotopeMatrixAsStringList is not None
    assert constants.updateIsotopeMatrixFromStringList is not None
    assert constants.translateIsotopeMatrix is not None

@report

def testLinearResamplerAlign():
    """
    @tests: LinearResamplerAlign
     LinearResamplerAlign.__init__
    """
    ff = pyopenms.LinearResamplerAlign()
    p = ff.getDefaults()
    _testParam(p)

    assert pyopenms.LinearResamplerAlign().raster is not None
    assert pyopenms.LinearResamplerAlign().rasterExperiment is not None

@report
def testPeptideAndProteinQuant():
    """
    @tests: PeptideAndProteinQuant
     PeptideAndProteinQuant.__init__
    """
    ff = pyopenms.PeptideAndProteinQuant()
    p = ff.getDefaults()
    _testParam(p)

    assert pyopenms.PeptideAndProteinQuant().quantifyPeptides is not None
    assert pyopenms.PeptideAndProteinQuant().quantifyProteins is not None

@report
def testSeedListGenerator():
    """
    @tests: SeedListGenerator
     SeedListGenerator.__init__
    """
    ff = pyopenms.SeedListGenerator()
    p = ff.getDefaults()
    _testParam(p)

    assert pyopenms.SeedListGenerator().generateSeedList is not None
    assert pyopenms.SeedListGenerator().generateSeedLists is not None
    assert pyopenms.SeedListGenerator().convertSeedList is not None

@report
def testFalseDiscoveryRate():
    """
    @tests: FalseDiscoveryRate
     FalseDiscoveryRate.__init__
    """
    ff = pyopenms.FalseDiscoveryRate()
    p = ff.getDefaults()
    _testParam(p)

    assert pyopenms.FalseDiscoveryRate().apply is not None

@report
def testIDFilter():
    """
    @tests: IDFilter
     IDFilter.__init__
    """
    ff = pyopenms.IDFilter()

    # assert pyopenms.IDFilter().apply is not None

@report
def testPosteriorErrorProbabilityModel():
    """
    @tests: PosteriorErrorProbabilityModel
     PosteriorErrorProbabilityModel.__init__
    """
    model = pyopenms.PosteriorErrorProbabilityModel()
    p = model.getDefaults()
    _testParam(p)

    assert pyopenms.PosteriorErrorProbabilityModel().fit is not None
    assert pyopenms.PosteriorErrorProbabilityModel().computeProbability is not None

    params = model.getParameters()
    params.setValue("min_mixture_scores", 3)  # toy data (default: at least 35 scores)
    model.setParameters(params)
    scores = [float(i) for i in range(10)]
    model.fit(scores, "none")
    model.fit(scores, scores, "none")

    incorrect_density, correct_density = model.fillLogDensities(scores)

    assert model.computeLogLikelihood is not None
    assert model.pos_neg_mean_weighted_posteriors is not None

    GaussFitResult = model.getCorrectlyAssignedFitResult()
    GaussFitResult = model.getIncorrectlyAssignedFitResult()
    model.getNegativePrior()
    model.computeProbability(5.0) 

    # model.InitPlots

    target = [float(i) for i in range(10)]
    model.getGumbelGnuplotFormula(GaussFitResult) 
    model.getGaussGnuplotFormula(GaussFitResult) 
    model.getBothGnuplotFormula(GaussFitResult, GaussFitResult)
    model.plotTargetDecoyEstimation(target, target)
    model.getSmallestScore()


@report
def testPosteriorErrorProbabilityModelTargetDecoy():
    """
    @tests: PosteriorErrorProbabilityModel
     PosteriorErrorProbabilityModel.fitTargetDecoy
     PosteriorErrorProbabilityModel.getModelType
     PosteriorErrorProbabilityModel.computeDecoyProbability
     PosteriorErrorProbabilityModel.getTargetDecoyAUC
    """
    # target-decoy competition: incorrect targets and decoys ~ Gumbel(2, 0.6), correct targets ~ N(5, 1)
    rng = np.random.default_rng(1)
    targets = list(rng.gumbel(2.0, 0.6, 2000)) + list(rng.normal(5.0, 1.0, 1000))
    decoys = list(rng.gumbel(2.0, 0.6, 2000))

    model = pyopenms.PosteriorErrorProbabilityModel()
    ModelType = pyopenms.PosteriorErrorProbabilityModel.ModelType
    assert model.getModelType() == ModelType.NONE
    assert model.fitTargetDecoy(targets, decoys, "none")
    assert model.getModelType() == ModelType.TARGET_DECOY_ISOTONIC
    assert "isotonic" in pyopenms.PosteriorErrorProbabilityModel.modelTypeToString(model.getModelType())
    assert abs(model.getTargetDecoyIncorrectFraction() - 2000.0 / 3000.0) < 1e-9
    assert not model.hasCalibrationWarning()

    curve = model.getIsotonicPEPCurve()
    assert len(curve) > 2
    peps = [model.computeProbability(s) for s in np.linspace(-2.0, 10.0, 200)]
    assert all(0.0 <= p <= 1.0 for p in peps)
    assert all(b <= a + 1e-12 for a, b in zip(peps, peps[1:]))  # non-increasing
    # the PEPs of the targets sum up to (about) the number of incorrect targets
    assert abs(sum(model.computeProbability(t) for t in targets) / 2000.0 - 1.0) < 0.1
    # targets score better than decoys
    assert model.getTargetDecoyAUC() > 0.5
    # decoys get the (label-swapped) PEPs they would get as targets: never above the PEP of a target with the same score
    assert all(0.0 <= model.computeDecoyProbability(d) <= model.computeProbability(d) + 1e-12 for d in decoys)

    # without decoys: mixture model of the targets
    assert model.fitTargetDecoy(targets, [], "none")
    assert model.getModelType() == ModelType.MIXTURE
    assert model.getTargetDecoyAUC() == -1.0
    assert model.computeDecoyProbability(3.0) == model.computeProbability(3.0)
    assert abs(model.getNegativePrior() - 2000.0 / 3000.0) < 0.05
    location, scale = model.getIncorrectlyAssignedGumbelFitResult()
    assert abs(scale - 0.6) < 0.1

@report
def testSeedListGenerator():
    """
    @tests: SeedListGenerator
     SeedListGenerator.__init__
    """
    ff = pyopenms.SeedListGenerator()

    assert pyopenms.SeedListGenerator().generateSeedList is not None
    assert pyopenms.SeedListGenerator().generateSeedLists is not None
    assert pyopenms.SeedListGenerator().convertSeedList is not None

@report
def testConsensusMapNormalizerAlgorithmMedian():
    """
    @tests: ConsensusMapNormalizerAlgorithmMedian
     ConsensusMapNormalizerAlgorithmMedian.__init__
    """
    ff = pyopenms.ConsensusMapNormalizerAlgorithmMedian()

    assert pyopenms.ConsensusMapNormalizerAlgorithmMedian().normalizeMaps is not None

@report
def testConsensusMapNormalizerAlgorithmQuantile():
    """
    @tests: ConsensusMapNormalizerAlgorithmQuantile
     ConsensusMapNormalizerAlgorithmQuantile.__init__
    """
    ff = pyopenms.ConsensusMapNormalizerAlgorithmQuantile()

    assert pyopenms.ConsensusMapNormalizerAlgorithmQuantile().normalizeMaps is not None

@report
def testConsensusMapNormalizerAlgorithmRTLocal():
    """
    @tests: ConsensusMapNormalizerAlgorithmRTLocal
     ConsensusMapNormalizerAlgorithmRTLocal.__init__
     ConsensusMapNormalizerAlgorithmRTLocal.Settings
    """
    ff = pyopenms.ConsensusMapNormalizerAlgorithmRTLocal()
    settings = pyopenms.ConsensusMapNormalizerAlgorithmRTLocal.Settings()
    assert settings.neighbors == 50
    assert settings.rounds == 5
    assert settings.min_maps == 3
    assert settings.min_reference == 20
    settings.neighbors = 10
    assert copy.copy(settings).neighbors == 10

    cmap = pyopenms.ConsensusMap()
    assert pyopenms.ConsensusMapNormalizerAlgorithmRTLocal.computeOffsets(cmap, settings, "", "") == []
    pyopenms.ConsensusMapNormalizerAlgorithmRTLocal.normalizeMaps(cmap, settings, "", "")
    assert cmap.size() == 0

@report
def testConsensusMapNormalizerAlgorithmThreshold():
    """
    @tests: ConsensusMapNormalizerAlgorithmThreshold
     ConsensusMapNormalizerAlgorithmThreshold.__init__
    """
    ff = pyopenms.ConsensusMapNormalizerAlgorithmThreshold()

    assert pyopenms.ConsensusMapNormalizerAlgorithmThreshold().computeCorrelation is not None
    assert pyopenms.ConsensusMapNormalizerAlgorithmThreshold().normalizeMaps is not None


@report
def testAScore():
    """
    @tests: AScore
     AScore.__init__
    """
    ff = pyopenms.AScore()

    hit = pyopenms.PeptideHit()
    spectrum = pyopenms.MSSpectrum()

    ff.compute(hit, spectrum)
    # ff.computeCumulativeScore(1,1,0.5)

@report
def testIDRipper():
    """
    @tests: IDRipper
     IDRipper.__init__
     IDRipper.rip
    """
    ff = pyopenms.IDRipper()

    assert pyopenms.IDRipper().rip is not None

@report
def testFASTAFile():
    """
    @tests: FASTAFile
     FASTAFile.__init__
     FASTAFile.load
     FASTAFile.store
    """
    ff = pyopenms.FASTAFile()

    assert pyopenms.FASTAFile().load is not None
    assert pyopenms.FASTAFile().store is not None


@report
def testFASTAEntry():
    """
    @tests: FASTAEntry
     FASTAEntry.__init__
    """
    ff = pyopenms.FASTAEntry()

@report
def testInternalCalibration():
    """
    @tests: InternalCalibration
     InternalCalibration.__init__
     InternalCalibration.calibrateMapGlobally
     InternalCalibration.calibrateMapSpectrumwise
    """
    ff = pyopenms.InternalCalibration()

    assert pyopenms.InternalCalibration().fillCalibrants is not None
    assert pyopenms.InternalCalibration().getCalibrationPoints is not None
    assert pyopenms.InternalCalibration().calibrate is not None

@report
def testTransitionTSVFile():
    """
    @tests:
     TransitionTSVFile.__init__
     TransitionTSVFile.calibrateMapGlobally
     TransitionTSVFile.calibrateMapSpectrumwise
    """
    ff = pyopenms.TransitionTSVFile()

    assert pyopenms.TransitionTSVFile().convertTargetedExperimentToTSV is not None
    assert pyopenms.TransitionTSVFile().convertTSVToTargetedExperiment is not None
    assert pyopenms.TransitionTSVFile().validateTargetedExperiment is not None

@report
def testIDDecoyProbability():
    """
    @tests: IDDecoyProbability
      IDDecoyProbability.__init__
    """
    ff = pyopenms.IDDecoyProbability()

    assert pyopenms.IDDecoyProbability().apply is not None

@report
def testFeatureGrouping():
    """
    @tests: FeatureGroupingAlgorithmQT
     FeatureGroupingAlgorithmQT.getDefaults
     FeatureGroupingAlgorithmQT.getName
     FeatureGroupingAlgorithmQT.getParameters
     FeatureGroupingAlgorithmQT.setName
     FeatureGroupingAlgorithmQT.setParameters
     FeatureGroupingAlgorithmQT.transferSubelements
     FeatureGroupingAlgorithmQT.__init__
     FeatureGroupingAlgorithmQT.getDefaults
     FeatureGroupingAlgorithmQT.getName
     FeatureGroupingAlgorithmQT.getParameters
     FeatureGroupingAlgorithmQT.group
     FeatureGroupingAlgorithmQT.setName
     FeatureGroupingAlgorithmQT.setParameters
     FeatureGroupingAlgorithmQT.transferSubelements
    """

    assert pyopenms.FeatureGroupingAlgorithmQT.getDefaults is not None
    assert pyopenms.FeatureGroupingAlgorithmQT.getName is not None
    assert pyopenms.FeatureGroupingAlgorithmQT.getParameters is not None
    assert pyopenms.FeatureGroupingAlgorithmQT.setName is not None
    assert pyopenms.FeatureGroupingAlgorithmQT.setParameters is not None
    assert pyopenms.FeatureGroupingAlgorithmQT.transferSubelements is not None

    qt = pyopenms.FeatureGroupingAlgorithmQT()
    qt.getDefaults()
    qt.getParameters()
    qt.getName()
    assert qt.group is not None
    assert qt.setName is not None
    assert qt.setParameters is not None
    assert qt.transferSubelements is not None

@report
def testFeatureMap():
    """
    @tests: FeatureMap
     FeatureMap.__init__
     FeatureMap.__add__
     FeatureMap.__iadd__
     FeatureMap.__radd__
     FeatureMap.__getitem__
     FeatureMap.__iter__
     FeatureMap.__len__
     FeatureMap.append
     FeatureMap.clear
     FeatureMap.clearUniqueId
     FeatureMap.ensureUniqueId
     FeatureMap.extend
     FeatureMap.getDataProcessing
     FeatureMap.getIdentificationData
     FeatureMap.clearIdentifications
     FeatureMap.getUniqueId
     FeatureMap.setUniqueId
     FeatureMap.hasInvalidUniqueId
     FeatureMap.hasValidUniqueId
     FeatureMap.push_back
     FeatureMap.setDataProcessing
     FeatureMap.setUniqueIds
     FeatureMap.size
     FeatureMap.sortByIntensity
     FeatureMap.sortByMZ
     FeatureMap.sortByOverallQuality
     FeatureMap.sortByPosition
     FeatureMap.sortByRT
     FeatureMap.swap
     FeatureMap.updateRanges
    """
    fm = pyopenms.FeatureMap()
    fm_ = copy.copy(fm)
    assert fm_ == fm
    fm_ = copy.deepcopy(fm)
    assert fm_ == fm
    fm_ = pyopenms.FeatureMap(fm)
    assert fm_ == fm

    _testUniqueIdInterface(fm)
    fm.clear()
    fm.clearUniqueId()

    fm.getIdentifier()
    fm.getLoadedFileType()
    fm.getLoadedFilePath()

    f = pyopenms.Feature()
    fm.push_back(f)

    assert len(list(fm)) == 1


    assert fm.size() == 1
    assert fm[0] == f

    fm.sortByIntensity()
    assert fm.size() == 1
    assert fm[0] == f

    fm.sortByIntensity(False)
    assert fm.size() == 1
    assert fm[0] == f

    fm.sortByPosition()
    assert fm.size() == 1
    assert fm[0] == f

    fm.sortByRT()
    assert fm.size() == 1
    assert fm[0] == f

    fm.sortByMZ()
    assert fm.size() == 1
    assert fm[0] == f

    fm.sortByOverallQuality()
    assert fm.size() == 1
    assert fm[0] == f

    fm2 = pyopenms.FeatureMap()

    fm.swap(fm2)
    assert fm2.size() == 1
    assert fm2[0] == f

    assert fm.size() == 0

    fm2.updateRanges()

    assert isinstance(fm2.getMinRT(), float)
    assert isinstance(fm2.getMinRT(), float)
    assert isinstance(fm2.getMaxMZ(), float)
    assert isinstance(fm2.getMaxMZ(), float)
    assert isinstance(fm2.getMinIntensity(), float)
    assert isinstance(fm2.getMaxIntensity(), float)

    assert fm2.getIdentificationData().empty()
    fm2.clearIdentifications()

    fm2.clear()
    assert fm2.size() == 0

    dp = pyopenms.DataProcessing()
    fm2.setDataProcessing([dp])
    assert fm2.getDataProcessing() == [dp]
    testDataProcessing(dp)

    fm2.setUniqueIds()

    fm += fm
    assert fm + fm2 != fm

    # Test __repr__ and __str__ methods
    fm_repr = pyopenms.FeatureMap()
    f1 = pyopenms.Feature()
    f1.setRT(100.0)
    f1.setMZ(500.0)
    f1.setIntensity(1000.0)
    f2 = pyopenms.Feature()
    f2.setRT(200.0)
    f2.setMZ(600.0)
    f2.setIntensity(2000.0)
    fm_repr.push_back(f1)
    fm_repr.push_back(f2)

    repr_str = repr(fm_repr)
    assert "FeatureMap(" in repr_str
    assert "num_features=" in repr_str

    # Test __len__, append, and extend methods
    fm_len = pyopenms.FeatureMap()
    assert len(fm_len) == 0
    assert len(fm_len) == fm_len.size()

    f_test1 = pyopenms.Feature()
    f_test1.setRT(100.0)
    f_test1.setMZ(500.0)

    f_test2 = pyopenms.Feature()
    f_test2.setRT(200.0)
    f_test2.setMZ(600.0)

    f_test3 = pyopenms.Feature()
    f_test3.setRT(300.0)
    f_test3.setMZ(700.0)

    # Test append (single item)
    fm_len.append(f_test1)
    assert len(fm_len) == 1
    assert len(fm_len) == fm_len.size()

    # Test extend with list
    fm_len.extend([f_test2, f_test3])
    assert len(fm_len) == 3
    assert len(fm_len) == fm_len.size()

    # Verify the features were added correctly
    assert fm_len[0].getRT() == 100.0
    assert fm_len[1].getRT() == 200.0
    assert fm_len[2].getRT() == 300.0

    # Test extend with another FeatureMap
    fm_source = pyopenms.FeatureMap()
    f_test4 = pyopenms.Feature()
    f_test4.setRT(400.0)
    f_test4.setMZ(800.0)
    fm_source.push_back(f_test4)

    fm_len.extend(fm_source)
    assert len(fm_len) == 4
    assert fm_len[3].getRT() == 400.0


@report
def testFeatureXMLFile():
    """
    @tests: FeatureXMLFile
     FeatureXMLFile.__init__
     FeatureXMLFile.load
     FeatureXMLFile.store
     FeatureXMLFile.getOptions
     FeatureXMLFile.setOptions
     FeatureXMLFile.loadSize

     FileHandler.__init__
     FileHandler.loadFeature
    """

    fm = pyopenms.FeatureMap()
    fm.setUniqueIds()

    f = pyopenms.Feature()
    f.setMZ(200)
    f.setCharge(1)
    f.setRT(10)
    f.setIntensity(10000)
    f.setOverallQuality(10)

    ch = pyopenms.ConvexHull2D()
    ch.setHullPoints(np.asarray([[8,199],[12,201]], dtype='f'))
    f.setConvexHulls([ch])

    f.setMetaValue(b'mv1', 1)
    f.setMetaValue(b'mv2', 2)

    f.setMetaValue('spectrum_native_id', 'spectrum=123')
    pep_id = pyopenms.PeptideIdentification()
    pep_id.setIdentifier('search')
    pep_id.setScoreType('score')
    hit = pyopenms.PeptideHit()
    hit.setSequence(pyopenms.AASequence.fromString('PEPTIDE'))  # identification data needs a sequence
    pep_id.insertHit(hit)
    peplist = pyopenms.PeptideIdentificationList()
    peplist.push_back(pep_id)

    fm.push_back(f)

    f.setMetaValue('spectrum_native_id', 'spectrum=124')
    fm.push_back(f)

    run = pyopenms.ProteinIdentification()
    run.setIdentifier('search')
    ids = pyopenms.MapPeptideIdentifications()
    ids.proteins = [run]
    ids.setFeature([0], peplist)
    ids.setFeature([1], peplist)
    pyopenms.IdentificationDataConverter.importMapIdentifications(fm, ids)

    assert fm.get_assigned_peptide_identifications().size() == 2
    assert fm.get_df(meta_values='all').shape == (2, 17)
    assert fm.get_df(meta_values='all', export_peptide_identifications=False).shape == (2, 13)

    # Verify get_df and peptide_identifications_to_df produce valid DataFrames
    df_fm = fm.get_df()
    assert 'feature_id' in df_fm.columns
    df_pep = pyopenms.peptide_identifications_to_df(fm.get_assigned_peptide_identifications())
    assert len(df_pep) == 2
    assert len(fm.to_peptide_df()) == 2

    fm = pyopenms.FeatureMap()
    pyopenms.FeatureXMLFile().load(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'BSA1_F1_idmapped.featureXML'), fm)

    df_fm2 = fm.get_df()
    assert 'feature_id' in df_fm2.columns
    df_pep2 = pyopenms.peptide_identifications_to_df(fm.get_assigned_peptide_identifications())
    assert len(df_pep2) > 0
    # every identified PeptideIdentification finds its feature, the 15 rows 3.5.0 asserted
    merged = pd.merge(fm.to_df().reset_index(), fm.to_peptide_df(export_unidentified=False),
                      on='feature_id', suffixes=('', '_psm'))
    assert len(merged) == 15

    fh = pyopenms.FeatureXMLFile()
    fh.store("test.featureXML", fm)
    fh.load("test.featureXML", fm)

    fh = pyopenms.FileHandler()
    fm = fh.loadFeatures("test.featureXML")

@report
def testFileDescription():
    """
    @tests: ColumnHeader
     ColumnHeader.__init__
     ColumnHeader.filename
     ColumnHeader.label
     ColumnHeader.size
     ColumnHeader.unique_id
    """
    fd = pyopenms.ColumnHeader()
    _testStrOutput(fd.filename)
    _testStrOutput(fd.label)
    assert isinstance(fd.size, int)
    # assert isinstance(fd.unique_id, (int, bytes))

@report
def testFileHandler():
    """
    @tests: FileHandler
     FileHandler.__init__
     FileHandler.getType
     FileHandler.loadExperiment
     FileHandler.storeExperiment
    """
    mse = pyopenms.MSExperiment()

    fh = pyopenms.FileHandler()
    fh.storeExperiment("test1.mzML", mse)
    fh.loadExperiment("test1.mzML", mse)
    fh.storeExperiment("test1.mzXML", mse)
    fh.loadExperiment("test1.mzXML", mse)
    fh.storeExperiment("test1.mzData", mse)
    fh.loadExperiment("test1.mzData", mse)


@report
def testCachedMzML():
    """
    """
    mse = pyopenms.MSExperiment()
    s = pyopenms.MSSpectrum()
    mse.addSpectrum(s)

    # First load data and cache to disk
    pyopenms.CachedmzML.store("myCache.mzML", mse)

    # Now load data
    cfile = pyopenms.CachedmzML()
    pyopenms.CachedmzML.load("myCache.mzML", cfile)

    meta_data = cfile.getMetaData()
    assert cfile.getNrChromatograms() ==0
    assert cfile.getNrSpectra() == 1

@report
def testIndexedMzMLFile():
    """
    """
    mse = pyopenms.MSExperiment()
    s = pyopenms.MSSpectrum()
    mse.addSpectrum(s)

    # First load data and cache to disk
    pyopenms.MzMLFile().store("tfile_idx.mzML", mse)

    # Now load data
    ih = pyopenms.IndexedMzMLHandler("tfile_idx.mzML")

    assert ih.getNrChromatograms() ==0
    assert ih.getNrSpectra() == 1

    s = ih.getMSSpectrumById(0)
    s2 = ih.getSpectrumById(0)


@report
def testIDMapper():
    """
    @tests: IDMapper
     IDMapper.__init__
     IDMapper.annotate
     IDMapper.getDefaults
     IDMapper.getName
     IDMapper.getParameters
     IDMapper.setName
     IDMapper.setParameters
    """
    idm = pyopenms.IDMapper()
    assert idm.annotate is not None
    idm.getDefaults()
    idm.setName("x")
    assert idm.getName() == "x"
    idm.setParameters(idm.getParameters())

@report
def testIdXMLFile():
    """
    @tests: IdXMLFile
     IdXMLFile.__init__
     IdXMLFile.load
     IdXMLFile.store
    """
    assert pyopenms.IdXMLFile().load is not None
    assert pyopenms.IdXMLFile().store is not None

@report
def test_peptide_identifications_to_df():
    # convert to dataframe
    peps = pyopenms.PeptideIdentificationList()

    p = pyopenms.PeptideIdentification()
    p.setRT(1243.56)
    p.setMZ(440.0)
    p.setScoreType("ScoreType")
    p.setHigherScoreBetter(False)
    p.setIdentifier("IdentificationRun1")

    h = pyopenms.PeptideHit()
    h.setScore(1.0)
    h.setCharge(2)
    h.setMetaValue("StringMetaValue", "Value")
    h.setMetaValue("IntMetaValue", 2)
    e1 = pyopenms.PeptideEvidence()
    e1.setProteinAccession("sp|Accession1")
    e1.setStart(123)
    e1.setEnd(141)
    e2 = pyopenms.PeptideEvidence()
    e2.setProteinAccession("sp|Accession2")
    e2.setStart(12)
    e2.setEnd(24)
    h.setPeptideEvidences([e1, e2])
    p.insertHit(h)

    peps.push_back(p)

    p1 = pyopenms.PeptideIdentification()
    p1.setRT(1243.56)
    p1.setMZ(240.0)
    p1.setScoreType("ScoreType")
    p1.setHigherScoreBetter(False)
    p1.setIdentifier("IdentificationRun2")

    peps.push_back(p1)

    assert pyopenms.peptide_identifications_to_df(peps).shape == (2,12)
    assert pyopenms.peptide_identifications_to_df(peps, decode_ontology=False).shape == (2,12)
    assert pyopenms.peptide_identifications_to_df(peps)['protein_accession'][0] == 'sp|Accession1,sp|Accession2'
    assert pyopenms.peptide_identifications_to_df(peps, export_unidentified=False).shape == (1,12)

    # update from dataframe
    df = pyopenms.peptide_identifications_to_df(peps)
    df.loc[0, "ScoreType"] = 10.0
    peps = pyopenms.update_scores_from_df(peps, df, "ScoreType")
    assert peps[0].getHits()[0].getScore() == 10.0

@report
def testPepXMLFile():
    """
    @tests: PepXMLFile
     PepXMLFile.__init__
     PepXMLFile.load
     PepXMLFile.store
    """
    f = pyopenms.PepXMLFile()

    assert pyopenms.PepXMLFile().load is not None
    assert pyopenms.PepXMLFile().store is not None

@report
def testProtXMLFile():
    """
    @tests: ProtXMLFile
     ProtXMLFile.__init__
     ProtXMLFile.load
     ProtXMLFile.store
    """
    f = pyopenms.ProtXMLFile()

    assert pyopenms.ProtXMLFile().load is not None
    assert pyopenms.ProtXMLFile().store is not None

@report
def testDTA2DFile():
    """
    @tests: DTA2DFile
     DTA2DFile.__init__
     DTA2DFile.load
     DTA2DFile.store
    """
    f = pyopenms.DTA2DFile()

    assert pyopenms.DTA2DFile().load is not None
    assert pyopenms.DTA2DFile().store is not None

@report
def testDTAFile():
    """
    @tests: DTAFile
     DTAFile.__init__
     DTAFile.load
     DTAFile.store
    """
    f = pyopenms.DTAFile()

    assert pyopenms.DTAFile().load is not None
    assert pyopenms.DTAFile().store is not None

@report
def testEDTAFile():
    """
    @tests: EDTAFile
     EDTAFile.__init__
     EDTAFile.load
     EDTAFile.store
    """
    f = pyopenms.EDTAFile()

    assert pyopenms.EDTAFile().load is not None
    assert pyopenms.EDTAFile().store is not None

@report
def testKroenikFile():
    """
    @tests: KroenikFile
     KroenikFile.__init__
     KroenikFile.load
     KroenikFile.store
    """
    f = pyopenms.KroenikFile()

    assert pyopenms.KroenikFile().load is not None
    assert pyopenms.KroenikFile().store is not None

@report
def testMSPFile():
    """
    @tests: MSPFile
     MSPFile.__init__
    """
    f = pyopenms.MSPFile()

    # assert pyopenms.KroenikFile().load is not None
    # assert pyopenms.KroenikFile().store is not None

@report
def testMzIdentMLFile():
    """
    @tests: MzIdentMLFile
     MzIdentMLFile.__init__
    """
    f = pyopenms.MzIdentMLFile()

    assert pyopenms.MzIdentMLFile().load is not None
    assert pyopenms.MzIdentMLFile().store is not None
    assert pyopenms.MzIdentMLFile().isSemanticallyValid is not None


@report
def testMzTabFile():
    """
    @tests: MzTabFile
     MzTabFile.__init__
    """
    f = pyopenms.MzTabFile()

    # assert pyopenms.MzTabFile().store is not None

@report
def testMzTab():
    """
    @tests: MzTab
     MzTab.__init__
    """
    # f = pyopenms.MzTab()

@report
def testInstrumentSettings():
    """
    @tests: InstrumentSettings
     InstrumentSettings.__init__
     InstrumentSettings.clearMetaInfo
     InstrumentSettings.getKeys
     InstrumentSettings.getMetaValue
     InstrumentSettings.getPolarity
     InstrumentSettings.isMetaEmpty
     InstrumentSettings.metaValueExists
     InstrumentSettings.removeMetaValue
     InstrumentSettings.setMetaValue
     InstrumentSettings.setPolarity
     InstrumentSettings.__eq__
     InstrumentSettings.__ge__
     InstrumentSettings.__gt__
     InstrumentSettings.__le__
     InstrumentSettings.__lt__
     InstrumentSettings.__ne__
     """
    ins = pyopenms.InstrumentSettings()
    _testMetaInfoInterface(ins)
    ins.setPolarity(pyopenms.IonSource.Polarity.NEGATIVE)
    assert ins.getPolarity() == pyopenms.IonSource.Polarity.NEGATIVE

    assert ins == ins
    assert not ins != ins

    # Test getAllNamesOf method
    scan_mode_names = pyopenms.InstrumentSettings.getAllNamesOfScanMode()
    assert len(scan_mode_names) == pyopenms.InstrumentSettings.ScanMode.SIZE_OF_SCANMODE.value
    assert scan_mode_names[pyopenms.InstrumentSettings.ScanMode.MS1SPECTRUM.value] == "MS1Spectrum"

@report
def testContactPerson():
    """
    @tests: ContactPerson
     ContactPerson.__init__
     ContactPerson.getFirstName
     ContactPerson.setFirstName
     ContactPerson.getLastName
     ContactPerson.setLastName
     ContactPerson.setName
     ContactPerson.getInstitution
     ContactPerson.setInstitution
     ContactPerson.getEmail
     ContactPerson.setEmail
     ContactPerson.getURL
     ContactPerson.setURL
     ContactPerson.getAddress
     ContactPerson.setAddress
     ContactPerson.getContactInfo
     ContactPerson.setContactInfo
     """
    ins = pyopenms.ContactPerson()

    ins.getFirstName()
    ins.setFirstName("test")
    ins.getLastName()
    ins.setLastName("test")
    ins.setName("Testy Test")
    ins.getInstitution()
    ins.setInstitution("test")
    ins.getEmail()
    ins.setEmail("test")
    ins.getURL()
    ins.setURL("test")
    ins.getAddress()
    ins.setAddress("test")
    ins.getContactInfo()
    ins.setContactInfo("test")

@report
def testDocumentIdentifier():
    """
    @tests: DocumentIdentifier
     DocumentIdentifier.__init__
     DocumentIdentifier.setIdentifier
     DocumentIdentifier.getIdentifier
     DocumentIdentifier.setLoadedFilePath
     DocumentIdentifier.getLoadedFilePath
     DocumentIdentifier.setLoadedFileType
     DocumentIdentifier.getLoadedFileType
     """
    ins = pyopenms.DocumentIdentifier()

    ins.setIdentifier("test")
    ins.getIdentifier()
    # ins.setLoadedFilePath("Test")
    ins.getLoadedFilePath()
    # ins.setLoadedFileType("test")
    ins.getLoadedFileType()

@report
def testGradient():
    """
    @tests: Gradient
     Gradient.__init__
     Gradient.addEluent
     Gradient.addEluent
     Gradient.clearEluents
     Gradient.getEluents
     Gradient.addTimepoint
     Gradient.clearTimepoints
     Gradient.getTimepoints
     Gradient.getPercentage
     Gradient.setPercentage
     Gradient.clearPercentages
     Gradient.isValid
     """
    ins = pyopenms.Gradient()

    ins.addEluent("test")
    ins.clearEluents()
    assert len(ins.getEluents() ) == 0
    ins.addEluent("test")
    assert len(ins.getEluents() ) == 1

    ins.clearTimepoints()
    ins.addTimepoint(5)
    ins.getTimepoints()

    ins.setPercentage("test", 5, 20)
    ins.getPercentage("test", 5)
    ins.clearPercentages()
    ins.isValid()

@report
def testHPLC():
    """
    @tests: HPLC
     HPLC.__init__
     HPLC.getInstrument
     HPLC.setInstrument
     HPLC.getColumn
     HPLC.setColumn
     HPLC.getTemperature
     HPLC.setTemperature
     HPLC.getPressure
     HPLC.setPressure
     HPLC.getFlux
     HPLC.setFlux
     HPLC.setComment
     HPLC.getComment
     HPLC.setGradient
     HPLC.getGradient
     """
    ins = pyopenms.HPLC()

    ins.setInstrument("test")
    ins.getInstrument()
    ins.setColumn("test")
    ins.getColumn()
    ins.setTemperature(6)
    ins.getTemperature()
    ins.setPressure(6)
    ins.getPressure()
    ins.setFlux(8)
    ins.getFlux()
    ins.setComment("test")
    ins.getComment()

    g = pyopenms.Gradient()
    ins.setGradient(g)
    ins.getGradient()

@report
def testInstrument():
    """
    @tests: Instrument (OpenMS::Instrument from METADATA)
     Instrument.__init__
     Instrument.getName
     Instrument.setName
     Instrument.getVendor
     Instrument.setVendor
     Instrument.getModel
     Instrument.setModel
     Instrument.getCustomizations
     Instrument.setCustomizations
     Instrument.getIonOptics
     Instrument.setIonOptics
     Instrument.getIonSources
     Instrument.setIonSources
     Instrument.getIonDetectors
     Instrument.setIonDetectors
     Instrument.getMassAnalyzers
     Instrument.setMassAnalyzers
     Instrument.getSoftware
     Instrument.setSoftware
     Instrument.getAllNamesOfIonOpticsType
     Instrument.setMetaValue
     Instrument.getMetaValue
    """
    ins = pyopenms.Instrument()
    assert ins == ins

    ins.setName("test_instrument")
    assert ins.getName() == "test_instrument"

    ins.setVendor("TestVendor")
    assert ins.getVendor() == "TestVendor"

    ins.setModel("TestModel")
    assert ins.getModel() == "TestModel"

    ins.setCustomizations("custom_mods")
    assert ins.getCustomizations() == "custom_mods"

    ins.setIonOptics(pyopenms.Instrument.IonOpticsType.REFLECTRON)
    assert ins.getIonOptics() == pyopenms.Instrument.IonOpticsType.REFLECTRON

    assert isinstance(ins.getIonSources(), list)
    assert isinstance(ins.getMassAnalyzers(), list)
    assert isinstance(ins.getIonDetectors(), list)

    sw = ins.getSoftware()
    assert sw is not None

    names = pyopenms.Instrument.getAllNamesOfIonOpticsType()
    assert len(names) > 0

    # Test MetaInfoInterface methods
    ins.setMetaValue("test_key", 42)
    assert ins.metaValueExists("test_key")
    assert ins.getMetaValue("test_key") == 42

    # Test IonOpticsType enum
    assert pyopenms.Instrument.IonOpticsType.REFLECTRON is not None
    assert pyopenms.Instrument.IonOpticsType.UNKNOWN is not None

@report
def testTargetedExperiment_Instrument():
    """
    @tests: TargetedExperiment_Instrument (TargetedExperimentHelper::Instrument)
     TargetedExperiment_Instrument.__init__
     TargetedExperiment_Instrument.id
     TargetedExperiment_Instrument.setMetaValue
     TargetedExperiment_Instrument.getMetaValue
    """
    tei = pyopenms.TargetedExperiment_Instrument()
    assert tei == tei

    tei.id = "test_id"
    assert tei.id == "test_id"

    tei.setMetaValue("test_key", 42)
    assert tei.metaValueExists("test_key")
    assert tei.getMetaValue("test_key") == 42

@report
def testIonDetector():
    """
    @tests: IonDetector
     IonDetector.__init__
     IonDetector.setAcquisitionMode
     IonDetector.getAcquisitionMode
     IonDetector.setResolution
     IonDetector.getResolution
     IonDetector.setADCSamplingFrequency
     IonDetector.getADCSamplingFrequency
     IonDetector.setOrder
     IonDetector.getOrder
     IonDetector.getAllNamesOfType
     IonDetector.getAllNamesOfAcquisitionMode
     """
    ins = pyopenms.IonDetector()

    m = pyopenms.IonDetector.AcquisitionMode.ACQMODENULL
    ins.setAcquisitionMode(m)
    ins.getAcquisitionMode()

    ins.setResolution(8.0)
    ins.getResolution()

    ins.setADCSamplingFrequency(8.0)
    ins.getADCSamplingFrequency()

    ins.setOrder(8)
    ins.getOrder()

    # Test getAllNamesOf methods
    type_names = pyopenms.IonDetector.getAllNamesOfType()
    assert len(type_names) == pyopenms.IonDetector.Type.SIZE_OF_TYPE.value
    assert type_names[pyopenms.IonDetector.Type.ELECTRONMULTIPLIER.value] == "Electron multiplier"

    acq_mode_names = pyopenms.IonDetector.getAllNamesOfAcquisitionMode()
    assert len(acq_mode_names) == pyopenms.IonDetector.AcquisitionMode.SIZE_OF_ACQUISITIONMODE.value
    assert acq_mode_names[pyopenms.IonDetector.AcquisitionMode.PULSECOUNTING.value] == "Pulse counting"

@report
def testIonSource():
    """
    @tests: IonSource
     IonSource.__init__
     IonSource.setPolarity
     IonSource.getPolarity
     IonSource.setInletType
     IonSource.getInletType
     IonSource.setIonizationMethod
     IonSource.getIonizationMethod
     IonSource.setOrder
     IonSource.getOrder
     IonSource.getAllNamesOfInletType
     IonSource.getAllNamesOfIonizationMethod
     IonSource.getAllNamesOfPolarity
     """
    ins = pyopenms.IonSource()

    p = pyopenms.IonSource.Polarity.POSITIVE
    ins.setPolarity(p)
    ins.getPolarity()

    i = pyopenms.IonSource.InletType.INLETNULL
    ins.setInletType(i)
    ins.getInletType()

    i = pyopenms.IonSource.IonizationMethod.ESI
    ins.setIonizationMethod(i)
    ins.getIonizationMethod()

    ins.setOrder(5)
    ins.getOrder()

    # Test getAllNamesOf methods
    inlet_names = pyopenms.IonSource.getAllNamesOfInletType()
    assert len(inlet_names) == pyopenms.IonSource.InletType.SIZE_OF_INLETTYPE.value
    assert inlet_names[pyopenms.IonSource.InletType.INLETNULL.value] == "Unknown"
    assert inlet_names[pyopenms.IonSource.InletType.DIRECT.value] == "Direct"
    assert inlet_names[pyopenms.IonSource.InletType.NANOSPRAY.value] == "Nanospray inlet"

    ionization_names = pyopenms.IonSource.getAllNamesOfIonizationMethod()
    assert len(ionization_names) == pyopenms.IonSource.IonizationMethod.SIZE_OF_IONIZATIONMETHOD.value
    assert ionization_names[pyopenms.IonSource.IonizationMethod.IONMETHODNULL.value] == "Unknown"
    assert ionization_names[pyopenms.IonSource.IonizationMethod.ESI.value] == "Electrospray ionisation"
    assert ionization_names[pyopenms.IonSource.IonizationMethod.MALDI.value] == "Matrix-assisted laser desorption ionization"

    polarity_names = pyopenms.IonSource.getAllNamesOfPolarity()
    assert len(polarity_names) == pyopenms.IonSource.Polarity.SIZE_OF_POLARITY.value
    assert polarity_names[pyopenms.IonSource.Polarity.POLNULL.value] == "unknown"
    assert polarity_names[pyopenms.IonSource.Polarity.POSITIVE.value] == "positive"
    assert polarity_names[pyopenms.IonSource.Polarity.NEGATIVE.value] == "negative"

@report
def testMassAnalyzer():
    """
    @tests: MassAnalyzer
     MassAnalyzer.__init__
     MassAnalyzer.setType
     MassAnalyzer.getType
     MassAnalyzer.setResolutionMethod
     MassAnalyzer.getResolutionMethod
     MassAnalyzer.setResolutionType
     MassAnalyzer.getResolutionType
     MassAnalyzer.setScanDirection
     MassAnalyzer.getScanDirection
     MassAnalyzer.setScanLaw
     MassAnalyzer.getScanLaw
     MassAnalyzer.setReflectronState
     MassAnalyzer.getReflectronState
     MassAnalyzer.setResolution
     MassAnalyzer.getResolution
     MassAnalyzer.setAccuracy
     MassAnalyzer.getAccuracy
     MassAnalyzer.setScanRate
     MassAnalyzer.getScanRate
     MassAnalyzer.setScanTime
     MassAnalyzer.getScanTime
     MassAnalyzer.setTOFTotalPathLength
     MassAnalyzer.getTOFTotalPathLength
     MassAnalyzer.setIsolationWidth
     MassAnalyzer.getIsolationWidth
     MassAnalyzer.setFinalMSExponent
     MassAnalyzer.getFinalMSExponent
     MassAnalyzer.setMagneticFieldStrength
     MassAnalyzer.getMagneticFieldStrength
     MassAnalyzer.setOrder
     MassAnalyzer.getOrder
     MassAnalyzer.getAllNamesOfAnalyzerType
     MassAnalyzer.getAllNamesOfResolutionMethod
     MassAnalyzer.getAllNamesOfResolutionType
     MassAnalyzer.getAllNamesOfScanDirection
     MassAnalyzer.getAllNamesOfScanLaw
     MassAnalyzer.getAllNamesOfReflectronState
     """
    ins = pyopenms.MassAnalyzer()

    ma = pyopenms.MassAnalyzer.AnalyzerType.QUADRUPOLE
    ins.setType(ma)
    ins.getType()

    res = pyopenms.MassAnalyzer.ResolutionMethod.FWHM
    ins.setResolutionMethod(res)
    ins.getResolutionMethod()

    res = pyopenms.MassAnalyzer.ResolutionType.CONSTANT
    ins.setResolutionType(res)
    ins.getResolutionType()

    res = pyopenms.MassAnalyzer.ScanDirection.UP
    ins.setScanDirection(res)
    ins.getScanDirection()

    res = pyopenms.MassAnalyzer.ScanLaw.LINEAR
    ins.setScanLaw(res)
    ins.getScanLaw()

    res = pyopenms.MassAnalyzer.ReflectronState.ON
    ins.setReflectronState(res)
    ins.getReflectronState()

    ins.setResolution(5.0)
    ins.getResolution()
    ins.setAccuracy(5.0)
    ins.getAccuracy()
    ins.setScanRate(5.0)
    ins.getScanRate()
    ins.setScanTime(5.0)
    ins.getScanTime()
    ins.setTOFTotalPathLength(5.0)
    ins.getTOFTotalPathLength()
    ins.setIsolationWidth(5.0)
    ins.getIsolationWidth()
    ins.setFinalMSExponent(5)
    ins.getFinalMSExponent()
    ins.setMagneticFieldStrength(5.0)
    ins.getMagneticFieldStrength()
    ins.setOrder(5)
    ins.getOrder()

    # Test getAllNamesOf methods
    analyzer_names = pyopenms.MassAnalyzer.getAllNamesOfAnalyzerType()
    assert len(analyzer_names) == pyopenms.MassAnalyzer.AnalyzerType.SIZE_OF_ANALYZERTYPE.value
    assert analyzer_names[pyopenms.MassAnalyzer.AnalyzerType.QUADRUPOLE.value] == "Quadrupole"
    assert analyzer_names[pyopenms.MassAnalyzer.AnalyzerType.ORBITRAP.value] == "Orbitrap"

    res_method_names = pyopenms.MassAnalyzer.getAllNamesOfResolutionMethod()
    assert len(res_method_names) == pyopenms.MassAnalyzer.ResolutionMethod.SIZE_OF_RESOLUTIONMETHOD.value
    assert res_method_names[pyopenms.MassAnalyzer.ResolutionMethod.FWHM.value] == "Full width at half max"

    res_type_names = pyopenms.MassAnalyzer.getAllNamesOfResolutionType()
    assert len(res_type_names) == pyopenms.MassAnalyzer.ResolutionType.SIZE_OF_RESOLUTIONTYPE.value
    assert res_type_names[pyopenms.MassAnalyzer.ResolutionType.CONSTANT.value] == "Constant"

    scan_dir_names = pyopenms.MassAnalyzer.getAllNamesOfScanDirection()
    assert len(scan_dir_names) == pyopenms.MassAnalyzer.ScanDirection.SIZE_OF_SCANDIRECTION.value
    assert scan_dir_names[pyopenms.MassAnalyzer.ScanDirection.UP.value] == "Up"

    scan_law_names = pyopenms.MassAnalyzer.getAllNamesOfScanLaw()
    assert len(scan_law_names) == pyopenms.MassAnalyzer.ScanLaw.SIZE_OF_SCANLAW.value
    assert scan_law_names[pyopenms.MassAnalyzer.ScanLaw.LINEAR.value] == "Linar"  # Note: typo in source

    reflectron_names = pyopenms.MassAnalyzer.getAllNamesOfReflectronState()
    assert len(reflectron_names) == pyopenms.MassAnalyzer.ReflectronState.SIZE_OF_REFLECTRONSTATE.value
    assert reflectron_names[pyopenms.MassAnalyzer.ReflectronState.ON.value] == "On"

@report
def testSample():
    """
    @tests: Sample
     Sample.__init__
     Sample.setName
     Sample.getName
     Sample.setOrganism
     Sample.getOrganism
     Sample.setNumber
     Sample.getNumber
     Sample.setComment
     Sample.getComment
     Sample.setState
     Sample.getState
     Sample.setMass
     Sample.getMass
     Sample.setVolume
     Sample.getVolume
     Sample.setConcentration
     Sample.getConcentration
     Sample.getSubsamples
     Sample.setSubsamples
     """
    ins = pyopenms.Sample()

    ins.setName("test")
    ins.getName()
    ins.setOrganism("test")
    ins.getOrganism()
    ins.setNumber("test")
    ins.getNumber()
    ins.setComment("test")
    ins.getComment()

    state = pyopenms.Sample.SampleState.LIQUID
    ins.setState(state)
    ins.getState()
    ins.setMass(42.0)
    ins.getMass()
    ins.setVolume(42.0)
    ins.getVolume()
    ins.setConcentration(42.0)
    ins.getConcentration()

    a = ins.getSubsamples()
    ins.setSubsamples(a)

    has_exception = False
    try:
        ins.removeTreatment(0)
    except Exception:
        has_exception = True
    assert has_exception

    # Test getAllNamesOf method
    state_names = pyopenms.Sample.getAllNamesOfSampleState()
    assert len(state_names) == pyopenms.Sample.SampleState.SIZE_OF_SAMPLESTATE.value
    assert state_names[pyopenms.Sample.SampleState.LIQUID.value] == "liquid"
    assert state_names[pyopenms.Sample.SampleState.SOLID.value] == "solid"

@report
def testLogType():

    """
    @tests: LogType
     LogType.CMD
     LogType.GUI
     LogType.NONE
     """
    assert pyopenms.LogType.CMD is not None
    assert pyopenms.LogType.GUI is not None
    assert pyopenms.LogType.NONE is not None

# performance measurement helper for XIC and peak extraction
import time
import random
from typing import Tuple, List

def generate_random_ranges(exp: pyopenms.MSExperiment, 
                         n_ranges: int,
                         rt_width: float,
                         mz_width: float) -> np.ndarray:
    """
    Generate random ranges within the experiment bounds.
    
    Args:
        exp: MSExperiment object
        n_ranges: Number of ranges to generate
        rt_width: Width of RT window
        mz_width: Width of m/z window
        
    Returns:
        numpy array of shape (n_ranges, 4) with [mz_min, mz_max, rt_min, rt_max]
    """

    # Set the seed
    np.random.seed(4711)
    
    min_mz = exp.getMinMZ()
    max_mz = exp.getMaxMZ()
    min_rt = exp.getMinRT()
    max_rt = exp.getMaxRT()    
    print(f"spectra min_mz: {min_mz}, max_mz: {max_mz}, min_rt: {min_rt}, max_rt: {max_rt}")

    # Generate random centers
    mz_centers = np.random.uniform(min_mz + mz_width/2, max_mz - mz_width/2, n_ranges)
    rt_centers = np.random.uniform(min_rt + rt_width/2, max_rt - rt_width/2, n_ranges)
    
    # Create ranges array
    ranges = np.zeros((n_ranges, 4))
    ranges[:, 0] = mz_centers - mz_width/2  # mz_min
    ranges[:, 1] = mz_centers + mz_width/2  # mz_max
    ranges[:, 2] = rt_centers - rt_width/2  # rt_min
    ranges[:, 3] = rt_centers + rt_width/2  # rt_max
    
    return ranges

def extraction_performance_test(exp: pyopenms.MSExperiment, ms_level: int) -> Tuple[float, float]:
    """
    Run performance test for both aggregateFromMatrix and extractXICsFromMatrix
    
    Args:
        exp: MSExperiment object
        
    Returns:
        Tuple of (aggregate_time, xic_time)
    """
    # Generate 1_000,000 random ranges
    print("\nGenerating random ranges...")
    ranges = generate_random_ranges(exp, 
                                  n_ranges=1_000_000,
                                  rt_width=60.0,
                                  mz_width=0.01)
    
    # Convert to MatrixDouble
    ranges_matrix = pyopenms.MatrixDouble.fromNdArray(ranges)
    
    # Time aggregateFromMatrix
    print("Running aggregateFromMatrix...")
    start_time = time.time()
    _ = exp.aggregateFromMatrix(ranges_matrix, ms_level, b"sum")
    aggregate_time = time.time() - start_time
    
    # Time extractXICsFromMatrix
    print("Running extractXICsFromMatrix...")
    start_time = time.time()
    _ = exp.extractXICsFromMatrix(ranges_matrix, ms_level, b"sum")
    xic_time = time.time() - start_time
    
    return aggregate_time, xic_time

@report
def testMSExperiment():
    """
    @tests: MSExperiment
     MSExperiment.__init__
     MSExperiment.getLoadedFilePath
     MSExperiment.getMaxMZ
     MSExperiment.getMaxRT
     MSExperiment.getMetaValue
     MSExperiment.getMinMZ
     MSExperiment.getMinRT
     MSExperiment.push_back
     MSExperiment.setLoadedFilePath
     MSExperiment.setMetaValue
     MSExperiment.size
     MSExperiment.sortSpectra
     MSExperiment.updateRanges
     MSExperiment.__eq__
     MSExperiment.__ge__
     MSExperiment.__getitem__
     MSExperiment.__gt__
     MSExperiment.__iter__
     MSExperiment.__le__
     MSExperiment.__lt__
     MSExperiment.__ne__
     MSExperiment.clearMetaInfo
     MSExperiment.getKeys
     MSExperiment.isMetaEmpty
     MSExperiment.metaValueExists
     MSExperiment.removeMetaValue
     MSExperiment.getSize
     MSExperiment.isSorted
     MSExperiment.get2DPeakDataLong
     MSExperiment.get_df
     MSExperiment.get_massql_df
    """
    mse = pyopenms.MSExperiment()
    mse_ = copy.copy(mse)
    assert mse_ == mse
    mse_ = copy.deepcopy(mse)
    assert mse_ == mse
    mse_ = pyopenms.MSExperiment(mse)
    assert mse_ == mse

    _testMetaInfoInterface(mse)

    mse.setLoadedFilePath("")
    assert mse.size() == 0

    mse.getIdentifier()
    mse.getLoadedFileType()
    mse.getLoadedFilePath()

    # We need to add a feature to the map before updateRanges otherwise the getMin and getMax throw an error.
    spec = pyopenms.MSSpectrum()
    data_mz = np.array( [5.0, 8.0] ).astype(np.float64)
    data_i = np.array( [50.0, 80.0] ).astype(np.float32)
    spec.set_peaks( [data_mz,data_i] )

    mse.addSpectrum(spec)
    assert mse.size() == 1

    mse.updateRanges()
    mse.sortSpectra(True)

    assert isinstance(mse.getMaxRT(), float)
    assert isinstance(mse.getMinRT(), float)
    assert isinstance(mse.getMaxMZ(), float)
    assert isinstance(mse.getMinMZ(), float)
    _testStrOutput(mse.getLoadedFilePath())
    assert isinstance(mse.getMinIntensity(), float)
    assert isinstance(mse.getMaxIntensity(), float)

    assert mse[0] is not None

    mse.updateRanges()
    rt, mz, inty = mse.get2DPeakDataLong(mse.getMinRT(), mse.getMaxRT(), mse.getMinMZ(), mse.getMaxMZ(), 1)
    assert rt.shape[0] == 2
    assert mz.shape[0] == 2
    assert inty.shape[0] == 2

    assert isinstance(list(mse), list)

    assert mse == mse
    assert not mse != mse

    assert mse.getSize() >= 0
    assert int(mse.isSorted()) in (0,1)

    mse2 = copy.copy(mse)

    assert mse.getSize() == mse2.getSize()
    assert mse2 == mse

    exp = pyopenms.MSExperiment()

    for i in range(5):
        s = pyopenms.MSSpectrum()
        s.setRT(i)
        s.setMSLevel(1 if i % 2 == 0 else 2)

        for mz in (500, 600):
            p = pyopenms.Peak1D()
            p.setMZ(mz + i)
            p.setIntensity(i + 10)
            s.push_back(p)

        exp.addSpectrum(s)

    assert exp.get_df().shape == (5, 4)
    assert exp.get_df(ms_levels=[1]).shape == (3, 4)
    assert exp.get_df(ms_levels=[2]).shape == (2, 4)

    assert exp.get_df(long_format=True).shape == (10, 4)
    assert exp.get_df(long_format=True, ms_levels=[1]).shape == (6, 4)
    assert exp.get_df(long_format=True, ms_levels=[2]).shape == (4, 4)

    pyopenms.MzMLFile().load(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'BSA1_F1.mzML'), exp)

    ms1_df, ms2_df = exp.get_massql_df()
    assert ms1_df.shape == (140055, 7)
    assert np.allclose(ms2_df.head(), pd.read_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'BSA1_F1_MS2_MassQL.tsv'), sep='\t'))

    pyopenms.MzMLFile().load(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'BSA1_F1_ION.mzML'), exp)
    df = exp.get_ion_df()
    assert np.allclose(df.head(), pd.read_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'BSA1_F1_MS1_ION.tsv'), sep='\t'))

    ms1_df, ms2_df = exp.get_massql_df(ion_mobility=True)
    assert ms1_df.shape == (332620, 8)
    assert np.allclose(ms1_df.head(), pd.read_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'BSA1_F1_MS1_MassQL_ION.tsv'), sep='\t'))

    #####################################################################################
    # test fast aggregation and XIC extraction using ranges
    pyopenms.MzMLFile().load(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'BSA1_F1.mzML'), exp)    
    exp.updateRanges()

    ############################################################################
    # Uncomment to run performance tests
    # print("\nStarting performance tests MS1...")
    # aggregate_time, xic_time = extraction_performance_test(exp, 1) # Run performance tests on MS level 1   
    # print("\nPerformance Results:")
    # print(f"aggregateFromMatrix time for 1M ranges: {aggregate_time:.2f} seconds")
    # print(f"extractXICsFromMatrix time for 1M ranges: {xic_time:.2f} seconds")
    # print(f"Ratio (XIC/aggregate): {xic_time/aggregate_time:.2f}")

    # print("\nStarting performance tests MS2...")
    # aggregate_time, xic_time = extraction_performance_test(exp, 2) # Run performance tests on MS level 1   
    # print("\nPerformance Results:")
    # print(f"aggregateFromMatrix time for 1M ranges: {aggregate_time:.2f} seconds")
    # print(f"extractXICsFromMatrix time for 1M ranges: {xic_time:.2f} seconds")
    # print(f"Ratio (XIC/aggregate): {xic_time/aggregate_time:.2f}")
    # assert false # needed to output the results

    # eluting peptide feature at these coordinates
    rt_min = 1730.0
    rt_max = 1770.0
    iso1_mz = 443.711 # monoisotopic peak
    iso2_mz = 444.212 # first isotopic peak
    iso3_mz = 444.713 # second isotopic peak

    no_iso1_mz = 444.000 # no peaks in this area
    no_iso2_mz = 444.403 # some noise peaks in this area


    # Create ranges matrix with structure:
    # [[mz_min, mz_max, rt_min, rt_max], ...]
    ranges_matrix = pyopenms.MatrixDouble.fromNdArray(
         np.array([
        # Expected isotope peaks
        [iso1_mz - 0.1, iso1_mz + 0.1, rt_min, rt_max],
        [iso2_mz - 0.1, iso2_mz + 0.1, rt_min, rt_max],
        [iso3_mz - 0.1, iso3_mz + 0.1, rt_min, rt_max],
        # Regions where we don't expect peaks
        [no_iso1_mz - 0.1, no_iso1_mz + 0.1, rt_min, rt_max],
        [no_iso2_mz - 0.1, no_iso2_mz + 0.1, rt_min, rt_max]
    ])
    )
    
    # Print ranges matrix for verification
    print("Ranges Matrix:")
    print (ranges_matrix.get_matrix())

    agg_result = exp.aggregateFromMatrix(ranges_matrix, 1, b"sum")    
    agg_result_array = np.array(agg_result)    # Convert result to numpy array for easier testing

    print("\nAggregation Results:")
    print(agg_result)

    # Basic shape checks
    assert len(agg_result_array) == ranges_matrix.rows(), f"Expected {ranges_matrix.rows()} results, got {len(agg_result_array)}"
    
    # Check that regions with expected peaks have higher values
    isotope_intensities = agg_result_array[:3]  # First three rows are isotope peaks
    no_peak_intensities = agg_result_array[3:]  # Last two rows are regions without peaks
    
    print(isotope_intensities)
    print(no_peak_intensities)
 
    print("\nIsotope Peak Arrays and Their Sums:")
    isotope_sums = []
    for i, intensity_array in enumerate(isotope_intensities):
        array_sum = np.sum(intensity_array)
        isotope_sums.append(array_sum)
        print(f"Isotope {i+1} array: {intensity_array}")
        print(f"Isotope {i+1} sum: {array_sum}")
    
    print("\nNo-Peak Region Arrays and Their Sums:")
    no_peak_sums = []
    for i, intensity_array in enumerate(no_peak_intensities):
        array_sum = np.sum(intensity_array)
        no_peak_sums.append(array_sum)
        print(f"No-peak region {i+1} array: {intensity_array}")
        print(f"No-peak region {i+1} sum: {array_sum}")

    EXPECTED_ISO_SUMS = [24680058.50, 11043987.94, 3141677.76] 
    EXPECTED_NO_PEAK_SUMS = [0.0, 12322.06]  
    
    # Test each isotope array sum
    for i, (actual_sum, expected_sum) in enumerate(zip(isotope_sums, EXPECTED_ISO_SUMS)):
        assert np.isclose(actual_sum, expected_sum, rtol=1e-5), \
            f"Expected isotope {i+1} sum {expected_sum}, got {actual_sum}"
    
    # Test each no-peak array sum
    for i, (actual_sum, expected_sum) in enumerate(zip(no_peak_sums, EXPECTED_NO_PEAK_SUMS)):
        assert np.isclose(actual_sum, expected_sum, rtol=1e-5), \
            f"Expected no-peak region {i+1} sum {expected_sum}, got {actual_sum}"


    xic_result = exp.extractXICsFromMatrix(ranges_matrix, 1, b"sum")
    print("\nXIC Results:")
    for chrom in xic_result:
        print(f"m/z: {chrom.getProduct().getMZ()}")
        print(f"Size: {chrom.size()}")

    xic_details = []
    for i, chrom in enumerate(xic_result):
        # Get basic XIC information
        mz = chrom.getProduct().getMZ()
        size = chrom.size()
        
        # Get intensity values from the chromatogram
        intensities = [point.getIntensity() for point in chrom]
        rt_values = [point.getRT() for point in chrom]
        total_intensity = sum(intensities)
        
        details = {
            'mz': mz,
            'size': size,
            'total_intensity': total_intensity,
            'rt_range': (min(rt_values), max(rt_values)) if rt_values else (None, None)
        }
        xic_details.append(details)
        
        print(f"\nXIC {i+1}:")
        print(f"m/z: {mz}")
        print(f"Number of points: {size}")
        print(f"Total intensity: {total_intensity}")
        print(f"RT range: {details['rt_range']}")

    # XIC expectations
    EXPECTED_XIC_SIZES = [24, 24, 24, 24, 24]  # Expected number of points in each XIC
    EXPECTED_XIC_TOTAL_INTENSITIES = [24680058.50, 11043987.94, 3141677.76, 0.0, 12322.06]  # Expected total intensity for each XIC
    
    # Test XIC results
    for i, (details, exp_size, exp_total) in enumerate(zip(
            xic_details, EXPECTED_XIC_SIZES, EXPECTED_XIC_TOTAL_INTENSITIES)):
        
        assert details['size'] == exp_size, \
            f"XIC {i+1}: Expected {exp_size} points, got {details['size']}"
        
        assert np.isclose(details['total_intensity'], exp_total, rtol=1e-5), \
            f"XIC {i+1}: Expected total intensity {exp_total}, got {details['total_intensity']}"
                
        # Verify RT range falls within expected bounds
        if details['rt_range'][0] is not None:
            assert rt_min <= details['rt_range'][0] <= rt_max, \
                f"XIC {i+1}: Start RT {details['rt_range'][0]} outside expected range [{rt_min}, {rt_max}]"
            assert rt_min <= details['rt_range'][1] <= rt_max, \
                f"XIC {i+1}: End RT {details['rt_range'][1]} outside expected range [{rt_min}, {rt_max}]"

    # Test __repr__ and __str__ methods for MSExperiment
    exp_repr = pyopenms.MSExperiment()
    s1 = pyopenms.MSSpectrum()
    s1.setRT(100.0)
    s1.setMSLevel(1)
    s1.set_peaks(([100.0, 200.0], [1000.0, 2000.0]))
    s2 = pyopenms.MSSpectrum()
    s2.setRT(200.0)
    s2.setMSLevel(2)
    s2.set_peaks(([150.0, 250.0], [500.0, 1500.0]))
    exp_repr.addSpectrum(s1)
    exp_repr.addSpectrum(s2)
    exp_repr.updateRanges()

    repr_str = repr(exp_repr)
    assert "MSExperiment(" in repr_str
    assert "num_spectra=" in repr_str
    assert "num_chromatograms=" in repr_str
    str_str = str(exp_repr)
    assert str_str == repr_str


@report
def testMSSpectrum():
    """
    @tests: MSSpectrum
     MSSpectrum.__init__
     MSSpectrum.clear
     MSSpectrum.clearMetaInfo
     MSSpectrum.findNearest
     MSSpectrum.getAcquisitionInfo
     MSSpectrum.getComment
     MSSpectrum.getDataProcessing
     MSSpectrum.getInstrumentSettings
     MSSpectrum.getKeys
     MSSpectrum.getMSLevel
     MSSpectrum.getMetaValue
     MSSpectrum.getName
     MSSpectrum.getNativeID
     MSSpectrum.getPrecursors
     MSSpectrum.getProducts
     MSSpectrum.getRT
     MSSpectrum.getSourceFile
     MSSpectrum.getType
     MSSpectrum.get_peaks
     MSSpectrum.intensityInRange
     MSSpectrum.isMetaEmpty
     MSSpectrum.isSorted
     MSSpectrum.metaValueExists
     MSSpectrum.push_back
     MSSpectrum.removeMetaValue
     MSSpectrum.setAcquisitionInfo
     MSSpectrum.setComment
     MSSpectrum.setDataProcessing
     MSSpectrum.setInstrumentSettings
     MSSpectrum.setMSLevel
     MSSpectrum.setMetaValue
     MSSpectrum.setName
     MSSpectrum.setNativeID
     MSSpectrum.setPeptideIdentifications
     MSSpectrum.setPrecursors
     MSSpectrum.setProducts
     MSSpectrum.setRT
     MSSpectrum.setSourceFile
     MSSpectrum.setType
     MSSpectrum.set_peaks
     MSSpectrum.size
     MSSpectrum.unify
     MSSpectrum.updateRanges
     MSSpectrum.__eq__
     MSSpectrum.__ge__
     MSSpectrum.__getitem__
     MSSpectrum.__gt__
     MSSpectrum.__le__
     MSSpectrum.__lt__
     MSSpectrum.__ne__
     """
    spec = pyopenms.MSSpectrum()
    spec_ = copy.copy(spec)
    assert spec_ == spec
    spec_ = copy.deepcopy(spec)
    assert spec_ == spec
    spec_ = pyopenms.MSSpectrum(spec)
    assert spec_ == spec

    _testMetaInfoInterface(spec)

    testSpectrumSetting(spec)

    spec.setRT(3.0)
    assert spec.getRT() == 3.0
    spec.setMSLevel(2)
    assert spec.getMSLevel() == 2
    spec.setName("spec")
    assert spec.getName() == "spec"

    p = pyopenms.Peak1D()
    p.setMZ(1000.0)
    p.setIntensity(200.0)
    spec.push_back(p)

    assert spec.size() == 1
    assert spec[0] == p

    spec.updateRanges()
    assert isinstance(spec.findNearest(0.0), int)

    assert isinstance(spec.getMinMZ(), float)
    assert isinstance(spec.getMaxMZ(), float)
    assert isinstance(spec.getMinIntensity(), float)
    assert isinstance(spec.getMaxIntensity(), float)

    assert spec == spec
    assert not spec != spec

    mz, ii = spec.get_peaks()
    assert len(mz) == len(ii)
    assert len(mz) == 1

    spec.set_peaks((mz, ii))
    mz0, ii0 = spec.get_peaks()
    assert mz0 == mz
    assert ii0 == ii

    assert int(spec.isSorted()) in (0,1)

    spec.clear(False)
    p = pyopenms.Peak1D()
    p.setMZ(1000.0)
    p.setIntensity(200.0)
    spec.push_back(p)
    p = pyopenms.Peak1D()
    p.setMZ(2000.0)
    p.setIntensity(400.0)
    spec.push_back(p)

    mz, ii = spec.get_peaks()
    assert spec[0].getMZ() == 1000.0
    assert spec[1].getMZ() == 2000.0
    assert spec[0].getIntensity() == 200.0
    assert spec[1].getIntensity() == 400.0
    assert mz[0] == 1000.0
    assert mz[1] == 2000.0
    assert ii[0] == 200.0
    assert ii[1] == 400.0

    spec.setMSLevel(2)
    spec.setNativeID('scan=1')
    prec = pyopenms.Precursor()
    prec.setMZ(100.0)
    prec.setCharge(1)
    spec.setPrecursors([prec])
    spec.setMetaValue('total ion current', 600)

    data = np.array( [5, 8] ).astype(np.float32)
    f_da = [ pyopenms.FloatDataArray() ]
    f_da[0].set_data(data)
    f_da[0].setName("Ion Mobility")
    spec.setFloatDataArrays( f_da )
    spec.setDriftTimeUnit( pyopenms.DriftTimeUnit.MILLISECOND )

    s_da = pyopenms.StringDataArray()
    for s in ['b3+', 'y4+']:
        s_da.push_back(s)
    s_da.setName("IonNames")
    spec.setStringDataArrays([s_da])

    df = spec.get_df()
    assert df.shape == (2, 11)
    assert df.loc[0, 'mz'] == 1000.0
    assert df.loc[0, 'intensity'] == 200.0
    assert df.loc[0, 'ion_mobility'] == 5.0
    assert df.loc[0, 'ion_mobility_unit'] == 'ms'
    assert df.loc[0, 'ms_level'] == 2
    assert df.loc[0, 'precursor_mz'] == 100.0
    assert df.loc[0, 'precursor_charge'] == 1
    assert df.loc[0, 'native_id'] == 'scan=1'
    assert df.loc[0, 'ion_annotation'] == 'b3+'
    assert df.loc[0, 'total ion current'] == 600

    spec.clear(False)
    data_mz = np.array( [5.0, 8.0] ).astype(np.float64)
    data_i = np.array( [50.0, 80.0] ).astype(np.float32)
    spec.set_peaks( [data_mz,data_i] )

    mz, ii = spec.get_peaks()
    assert spec[0].getMZ() == 5.0
    assert spec[1].getMZ() == 8.0
    assert spec[0].getIntensity() == 50.0
    assert spec[1].getIntensity() == 80.0
    assert mz[0] == 5.0
    assert mz[1] == 8.0
    assert ii[0] == 50.0
    assert ii[1] == 80.0

    # Fast
    spec.clear(False)
    data_mz = np.array( [5.0, 8.0] ).astype(np.float64)
    data_i = np.array( [50.0, 80.0] ).astype(np.float64)
    spec.set_peaks( [data_mz,data_i] )

    mz, ii = spec.get_peaks()
    assert spec[0].getMZ() == 5.0
    assert spec[1].getMZ() == 8.0
    assert spec[0].getIntensity() == 50.0
    assert spec[1].getIntensity() == 80.0
    assert mz[0] == 5.0
    assert mz[1] == 8.0
    assert ii[0] == 50.0
    assert ii[1] == 80.0

    # Slow
    spec.clear(False)
    data_mz = np.array( [5.0, 8.0] ).astype(np.float32)
    data_i = np.array( [50.0, 80.0] ).astype(np.float32)
    spec.set_peaks( [data_mz,data_i] )

    mz, ii = spec.get_peaks()
    assert spec[0].getMZ() == 5.0
    assert spec[1].getMZ() == 8.0
    assert spec[0].getIntensity() == 50.0
    assert spec[1].getIntensity() == 80.0
    assert mz[0] == 5.0
    assert mz[1] == 8.0
    assert ii[0] == 50.0
    assert ii[1] == 80.0

    ###################################
    # get data arrays
    ###################################
    assert len(spec.getStringDataArrays()) == 0
    string_da = [ pyopenms.StringDataArray() ]
    string_da[0].push_back("hello")
    string_da[0].push_back("world")
    string_da[0].setName("greetings")
    string_da.append( pyopenms.StringDataArray() )
    string_da[1].push_back("other")
    spec.setStringDataArrays( string_da )
    assert len(spec.getStringDataArrays()) == 2
    assert spec.getStringDataArrays()[0][0] == "hello"
    assert spec.getStringDataArrays()[1][0] == "other"
    assert spec.getStringDataArrays()[0] == spec.getStringDataArrays()[0] # test __eq__
    assert spec.getStringDataArrays()[0] != spec.getStringDataArrays()[1] # test __ne__


    spec = pyopenms.MSSpectrum()
    assert len(spec.getIntegerDataArrays()) == 0
    int_da = [ pyopenms.IntegerDataArray() ]
    int_da[0].push_back(5)
    int_da[0].push_back(6)
    int_da[0].setName("test")
    int_da.append( pyopenms.IntegerDataArray() )
    int_da[1].push_back(8)
    spec.setIntegerDataArrays( int_da )
    assert len(spec.getIntegerDataArrays()) == 2
    assert spec.getIntegerDataArrays()[0][0] == 5
    assert spec.getIntegerDataArrays()[1][0] == 8
    assert spec.getIntegerDataArrays()[0] == spec.getIntegerDataArrays()[0] # test __eq__
    assert spec.getIntegerDataArrays()[0] != spec.getIntegerDataArrays()[1] # test __ne__

    spec = pyopenms.MSSpectrum()
    data = np.array( [5, 8, 42] ).astype(np.intc)
    int_da = [ pyopenms.IntegerDataArray() ]
    int_da[0].set_data(data)
    spec.setIntegerDataArrays( int_da )
    assert len(spec.getIntegerDataArrays()) == 1
    assert spec.getIntegerDataArrays()[0][0] == 5
    assert spec.getIntegerDataArrays()[0][2] == 42
    assert len(int_da[0].get_data() ) == 3

    spec = pyopenms.MSSpectrum()
    assert len(spec.getFloatDataArrays()) == 0
    f_da = [ pyopenms.FloatDataArray() ]
    f_da[0].push_back(5.0)
    f_da[0].push_back(6.0)
    f_da[0].setName("test")
    f_da.append( pyopenms.FloatDataArray() )
    f_da[1].push_back(8.0)
    spec.setFloatDataArrays( f_da )
    assert len(spec.getFloatDataArrays()) == 2.0
    assert spec.getFloatDataArrays()[0][0] == 5.0
    assert spec.getFloatDataArrays()[1][0] == 8.0
    assert spec.getFloatDataArrays()[0] == spec.getFloatDataArrays()[0] # test __eq__
    assert spec.getFloatDataArrays()[0] != spec.getFloatDataArrays()[1] # test __ne__

    spec = pyopenms.MSSpectrum()
    data = np.array( [5, 8, 42] ).astype(np.float32)
    f_da = [ pyopenms.FloatDataArray() ]
    f_da[0].set_data(data)
    spec.setFloatDataArrays( f_da )
    assert len(spec.getFloatDataArrays()) == 1
    assert spec.getFloatDataArrays()[0][0] == 5.0
    assert spec.getFloatDataArrays()[0][2] == 42.0
    assert len(f_da[0].get_data() ) == 3

    spec = pyopenms.MSSpectrum()
    dfunit = spec.getDriftTimeUnit()
    assert dfunit == pyopenms.DriftTimeUnit.NONE
    assert spec.getDriftTimeUnitAsString() == '<NONE>'
    spec.setDriftTimeUnit( pyopenms.DriftTimeUnit.MILLISECOND )

    dfunit = spec.getDriftTimeUnit()
    assert dfunit == pyopenms.DriftTimeUnit.MILLISECOND
    assert spec.getDriftTimeUnitAsString() == 'ms'

    spec = pyopenms.MSSpectrum()
    spec.setDriftTime(6.0)
    assert spec.getDriftTime() == 6.0

    spec = pyopenms.MSSpectrum()
    assert not spec.containsIMData()
    data = np.array( [5, 8, 42] ).astype(np.float32)
    f_da = [ pyopenms.FloatDataArray() ]
    f_da[0].set_data(data)
    f_da[0].setName("Ion Mobility")
    spec.setFloatDataArrays( f_da )
    assert spec.containsIMData()
    assert spec.getIMData()[0] == 0
    f_da = [ pyopenms.FloatDataArray(), pyopenms.FloatDataArray() ]
    f_da[0].setName("test")
    f_da[0].set_data(data)
    f_da[1].set_data(data)
    f_da[1].setName("Ion Mobility")
    spec.setFloatDataArrays( f_da )
    assert spec.containsIMData()
    assert spec.getIMData()[0] == 1

    # Ensure that "set_peaks()" doesnt clear the float data arrays.
    # The array here is longer than the new peak list, which set_peaks() rejects by default
    # since it would leave the annotations mis-associated; metadata="keep" is the explicit
    # opt-in to the original behaviour (see test_set_peaks_metadata_alignment.py).
    spec = pyopenms.MSSpectrum()
    data_mz = np.array( [5.0, 8.0] ).astype(np.float64)
    data_i = np.array( [50.0, 80.0] ).astype(np.float32)
    f_da = [ pyopenms.FloatDataArray() ]
    f_da[0].set_data(data)
    f_da[0].setName("Ion Mobility")
    spec.setFloatDataArrays( f_da )
    spec.set_peaks( [data_mz,data_i], metadata="keep" )
    assert spec.containsIMData()
    assert spec.getIMData()[0] == 0
    assert len(spec.getFloatDataArrays()) == 1

    f = spec.getFloatDataArrays()[0]
    assert len(f.get_data()) == 3
    assert f.get_data()[0] == 5
    assert spec.size() == len(data_mz)
    assert spec.size() == len(data_i)

    # Test __repr__ and __str__ methods
    spec_repr = pyopenms.MSSpectrum()
    spec_repr.setRT(1234.5)
    spec_repr.setMSLevel(2)
    spec_repr.set_peaks(([100.0, 200.0, 300.0], [1000.0, 2000.0, 500.0]))

    repr_str = repr(spec_repr)
    assert "MSSpectrum(" in repr_str
    assert "ms_level=" in repr_str
    assert "rt=" in repr_str
    assert "n_peaks=" in repr_str or "num_peaks=" in repr_str
    str_str = str(spec_repr)
    assert str_str == repr_str


@report
def testStringDataArray():
    """
    @tests: StringDataArray
     """
    da = pyopenms.StringDataArray()
    assert da.size() == 0
    da.push_back("hello")
    da.push_back("world")
    assert da.size() == 2
    assert da[0] == "hello"
    assert da[1] == "world"
    da[1] = "hello world"
    assert da[1] == "hello world", da[1]
    da.clear()
    assert da.size() == 0
    da.push_back("hello")
    assert da.size() == 1
    da.resize(3)
    da[0] = b"hello"
    da[1] = b""
    da[2] = b"world"
    assert da.size() == 3

    # Test __repr__ method
    sda_repr = pyopenms.StringDataArray()
    sda_repr.setName("annotation")
    sda_repr.push_back("test1")
    sda_repr.push_back("test2")

    repr_str = repr(sda_repr)
    assert "StringDataArray(" in repr_str
    assert "name='annotation'" in repr_str
    assert "size=2" in repr_str

@report
def testIntegerDataArray():
    """
    @tests: IntegerDataArray
     """
    da = pyopenms.IntegerDataArray()
    assert da.size() == 0
    da.push_back(1)
    da.push_back(4)
    assert da.size() == 2
    assert da[0] == 1
    assert da[1] == 4
    da[1] = 7
    assert da[1] == 7
    da.clear()
    assert da.size() == 0
    da.push_back(1)
    assert da.size() == 1
    da.resize(3)
    da[0] = 1
    da[1] = 2
    da[2] = 3
    assert da.size() == 3

    q = da.get_data()
    q = np.append(q, 4).astype(np.intc)
    da.set_data(q)
    assert da.size() == 4

    # Test __repr__ method
    ida_repr = pyopenms.IntegerDataArray()
    ida_repr.setName("charge_state")
    ida_repr.push_back(1)
    ida_repr.push_back(2)
    ida_repr.push_back(3)

    repr_str = repr(ida_repr)
    assert "IntegerDataArray(" in repr_str
    assert "name='charge_state'" in repr_str
    assert "size=3" in repr_str

@report
def testFloatDataArray():
    """
    @tests: FloatDataArray
     """
    da = pyopenms.FloatDataArray()
    assert da.size() == 0
    da.push_back(1.0)
    da.push_back(4.0)
    assert da.size() == 2
    assert da[0] == 1.0
    assert da[1] == 4.0
    da[1] = 7.0
    assert da[1] == 7.0
    da.clear()
    assert da.size() == 0
    da.push_back(1.0)
    assert da.size() == 1
    da.resize(3)
    da[0] = 1.0
    da[1] = 2.0
    da[2] = 3.0
    assert da.size() == 3

    q = da.get_data()
    q = np.append(q, 4.0).astype(np.float32)
    da.set_data(q)
    assert da.size() == 4

    # Test __repr__ method
    fda_repr = pyopenms.FloatDataArray()
    fda_repr.setName("ion_mobility")
    fda_repr.push_back(1.5)
    fda_repr.push_back(2.5)

    repr_str = repr(fda_repr)
    assert "FloatDataArray(" in repr_str
    assert "name='ion_mobility'" in repr_str
    assert "size=2" in repr_str

@report
def testMSChromatogram():
    """
    @tests: MSChromatogram
     MSChromatogram.__init__
     MSChromatogram.__copy__
     """
    chrom = pyopenms.MSChromatogram()
    chrom_ = copy.copy(chrom)
    assert chrom_ == chrom
    chrom_ = copy.deepcopy(chrom)
    assert chrom_ == chrom
    chrom_ = pyopenms.MSChromatogram(chrom)
    assert chrom_ == chrom

    _testMetaInfoInterface(chrom)

    chrom.setName("chrom")
    assert chrom.getName() == "chrom"

    p = pyopenms.ChromatogramPeak()
    p.setRT(1000.0)
    p.setIntensity(200.0)

    chrom.push_back(p)
    assert chrom.size() == 1
    assert chrom[0] == p

    chrom.updateRanges()
    assert isinstance(chrom.findNearest(0.0), int)

    assert isinstance(chrom.getMinRT(), float)
    assert isinstance(chrom.getMaxRT(), float)
    assert isinstance(chrom.getMinIntensity(), float)
    assert isinstance(chrom.getMaxIntensity(), float)

    assert chrom == chrom
    assert not chrom != chrom

    mz, ii = chrom.get_peaks()
    assert len(mz) == len(ii)
    assert len(mz) == 1

    chrom.set_peaks((mz, ii))
    mz0, ii0 = chrom.get_peaks()
    assert mz0 == mz
    assert ii0 == ii

    assert int(chrom.isSorted()) in  (0,1)

    chrom.clear(False)
    p = pyopenms.ChromatogramPeak()
    p.setRT(1000.0)
    p.setIntensity(200.0)
    chrom.push_back(p)
    p = pyopenms.ChromatogramPeak()
    p.setRT(2000.0)
    p.setIntensity(400.0)
    chrom.push_back(p)

    mz, ii = chrom.get_peaks()
    assert chrom[0].getRT() == 1000.0
    assert chrom[1].getRT() == 2000.0
    assert chrom[0].getIntensity() == 200.0
    assert chrom[1].getIntensity() == 400.0
    assert mz[0] == 1000.0
    assert mz[1] == 2000.0
    assert ii[0] == 200.0
    assert ii[1] == 400.0

    chrom.setNativeID('chrom_0')
    chrom.setMetaValue('FWHM', 5.0)
    prec = pyopenms.Precursor()
    prec.setMZ(100.0)
    prec.setCharge(1)
    chrom.setPrecursor(prec)
    prod = pyopenms.Product()
    prod.setMZ(50.0)
    chrom.setProduct(prod)
    chrom.setComment('comment')

    df = chrom.get_df()
    # Default columns: rt, intensity, precursor_mz, precursor_charge, product_mz, native_id, FWHM
    # chromatogram_type and comment are NOT included by default
    assert df.shape == (2, 7)
    assert df.loc[0, 'rt'] == 1000.0
    assert df.loc[1, 'intensity'] == 400
    assert df.loc[1, 'precursor_mz'] == 100.0
    assert df.loc[0, 'precursor_charge'] == 1
    assert df.loc[1, 'product_mz'] == 50.0
    assert df.loc[1, 'native_id'] == 'chrom_0'
    assert df.loc[0, 'FWHM'] == 5

    # Test non-default columns (chromatogram_type, comment) via explicit selection
    df_all = chrom.get_df(columns=['rt', 'intensity', 'chromatogram_type', 'comment'])
    assert df_all.shape == (2, 4)
    assert df_all.loc[0, 'chromatogram_type'] == 'MASS_CHROMATOGRAM'
    assert df_all.loc[0, 'comment'] == 'comment'

    chrom.clear(False)
    data_mz = np.array( [5.0, 8.0] ).astype(np.float64)
    data_i = np.array( [50.0, 80.0] ).astype(np.float32)
    chrom.set_peaks( [data_mz,data_i] )

    mz, ii = chrom.get_peaks()
    assert chrom[0].getRT() == 5.0
    assert chrom[1].getRT() == 8.0
    assert chrom[0].getIntensity() == 50.0
    assert chrom[1].getIntensity() == 80.0
    assert mz[0] == 5.0
    assert mz[1] == 8.0
    assert ii[0] == 50.0
    assert ii[1] == 80.0

    # Fast
    chrom.clear(False)
    data_mz = np.array( [5.0, 8.0] ).astype(np.float64)
    data_i = np.array( [50.0, 80.0] ).astype(np.float64)
    chrom.set_peaks( [data_mz,data_i] )

    mz, ii = chrom.get_peaks()
    assert chrom[0].getRT() == 5.0
    assert chrom[1].getRT() == 8.0
    assert chrom[0].getIntensity() == 50.0
    assert chrom[1].getIntensity() == 80.0
    assert mz[0] == 5.0
    assert mz[1] == 8.0
    assert ii[0] == 50.0
    assert ii[1] == 80.0

    # Slow
    chrom.clear(False)
    data_mz = np.array( [5.0, 8.0] ).astype(np.float32)
    data_i = np.array( [50.0, 80.0] ).astype(np.float32)
    chrom.set_peaks( [data_mz,data_i] )

    mz, ii = chrom.get_peaks()
    assert chrom[0].getRT() == 5.0
    assert chrom[1].getRT() == 8.0
    assert chrom[0].getIntensity() == 50.0
    assert chrom[1].getIntensity() == 80.0
    assert mz[0] == 5.0
    assert mz[1] == 8.0
    assert ii[0] == 50.0
    assert ii[1] == 80.0

    # test float data
    chrom = pyopenms.MSChromatogram()
    data = np.array( [5, 8, 42] ).astype(np.float32)
    f_da = [ pyopenms.FloatDataArray() ]
    f_da[0].set_data(data)
    f_da[0].setName("Test Data")
    chrom.setFloatDataArrays( f_da )
    assert len(chrom.getFloatDataArrays()) == 1
    f = chrom.getFloatDataArrays()[0]
    assert f.get_data()[0] == 5
    assert f.getName() == "Test Data"

    # Ensure that "set_peaks()" doesnt clear the float data arrays.
    # The array here is longer than the new peak list, which set_peaks() rejects by default
    # since it would leave the annotations mis-associated; metadata="keep" is the explicit
    # opt-in to the original behaviour (see test_set_peaks_metadata_alignment.py).
    chrom = pyopenms.MSChromatogram()
    chrom.setFloatDataArrays( f_da )
    chrom.set_peaks( [data_mz,data_i], metadata="keep" )
    assert len(chrom.getFloatDataArrays()) == 1

    f = chrom.getFloatDataArrays()[0]
    assert len(f.get_data()) == 3
    assert f.get_data()[0] == 5
    assert chrom.size() == len(data_mz)
    assert chrom.size() == len(data_i)

    # Test __repr__ and __str__ methods
    chrom_repr = pyopenms.MSChromatogram()
    chrom_repr.setName("test_chromatogram")
    chrom_repr.set_peaks(([100.0, 200.0, 300.0], [1000.0, 2000.0, 500.0]))

    repr_str = repr(chrom_repr)
    assert "MSChromatogram(" in repr_str
    assert "n_peaks=" in repr_str or "num_peaks=" in repr_str
    str_str = str(chrom_repr)
    assert str_str == repr_str


@report
def testMRMFeature():
    """
    @tests: MRMFeature
      MRMFeature.__init__
      MRMFeature.addScore
      MRMFeature.getScore
     """
    mrmfeature = pyopenms.MRMFeature()
    f = pyopenms.Feature()

    fs = mrmfeature.getFeatures()
    assert len(fs) == 0

    mrmfeature.addFeature(f, "myFeature")
    fs = mrmfeature.getFeatures()
    assert len(fs) == 1
    assert mrmfeature.getFeature("myFeature") is not None
    slist = mrmfeature.getFeatureIDs()
    assert len(slist) == 1

    mrmfeature.addPrecursorFeature(f, "myFeature_Pr0")
    slist = mrmfeature.getPrecursorFeatureIDs()
    assert len(slist) == 1
    assert mrmfeature.getPrecursorFeature("myFeature_Pr0") is not None

    s = mrmfeature.getScores()
    assert abs(s.yseries_score - 0.0) < 1e-4
    s.yseries_score = 4.0
    mrmfeature.setScores(s)
    s2 = mrmfeature.getScores()
    assert abs(s2.yseries_score - 4.0) < 1e-4

    # Test __repr__ and __str__ methods
    mrm_repr = pyopenms.MRMFeature()
    mrm_repr.setRT(1234.5)
    mrm_repr.setMZ(445.678)
    mrm_repr.setIntensity(100000.0)
    mrm_repr.setCharge(2)
    f1 = pyopenms.Feature()
    f2 = pyopenms.Feature()
    mrm_repr.addFeature(f1, "trans1")
    mrm_repr.addFeature(f2, "trans2")

    repr_str = repr(mrm_repr)
    assert "MRMFeature(" in repr_str
    assert "rt=" in repr_str
    assert "mz=" in repr_str
    assert "intensity=" in repr_str
    assert "num_transitions=" in repr_str
    str_str = str(mrm_repr)
    assert str_str == repr_str


@report
def testConfidenceScoring():
    """
    @tests: ConfidenceScoring
      ConfidenceScoring.__init__
     """
    scoring = pyopenms.ConfidenceScoring()

@report
def testMRMDecoy():
    """
    @tests: MRMDecoy
      MRMDecoy.__init__
     """
    mrmdecoy = pyopenms.MRMDecoy()
    assert mrmdecoy is not None

    assert pyopenms.MRMDecoy().generateDecoys is not None

@report
def testMRMDecoyShuffleSeed():
    """Library shuffling uses the selected seed and a reproducible default."""
    targets = pyopenms.TargetedExperiment()
    fixture = os.path.join(os.path.dirname(os.path.abspath(__file__)), "test.TraML")
    pyopenms.TraMLFile().load(fixture, targets)
    peptides = targets.getPeptides()
    # Use valid, varied residues so different seeds produce different decoys.
    for peptide, sequence in zip(peptides, ("ACDEFGHILMNVWYK", "ACDEFGHILMNVWYR")):
        peptide.sequence = sequence
        peptide.setChargeState(2)
    targets.setPeptides(peptides)
    generator = pyopenms.MRMDecoy()
    arguments = dict(
        exp=targets, method="shuffle", aim_decoy_fraction=1.0,
        switchKR=False, decoy_tag="DECOY_", max_attempts=30,
        identity_threshold=0.7, precursor_mz_shift=0.0,
        product_mz_shift=20.0, product_mz_threshold=500.0,
        fragment_types=["b", "y"], fragment_charges=[1, 2],
        enable_specific_losses=False, enable_unspecific_losses=False,
    )
    default_decoys = generator.generateDecoys(**arguments)
    seeded_decoys = generator.generateDecoys(**arguments, shuffle_seed=1)
    other_decoys = generator.generateDecoys(**arguments, shuffle_seed=42)
    # Explicit -1 remains accepted for callers requesting time-based shuffling.
    time_seeded_decoys = generator.generateDecoys(**arguments, shuffle_seed=-1)
    assert time_seeded_decoys.getPeptides()
    assert default_decoys.getPeptides()
    assert default_decoys == seeded_decoys
    assert [p.sequence for p in seeded_decoys.getPeptides()] != [
        p.sequence for p in other_decoys.getPeptides()
    ]


@report
def testMRMTransitionGroup():
    """
    @tests: MRMTransitionGroup
    """
    mrmgroup = pyopenms.MRMTransitionGroupCP()
    assert mrmgroup is not None

    mrmgroup.setTransitionGroupID("this_id")
    assert mrmgroup.getTransitionGroupID() == "this_id"

    assert len(mrmgroup.getTransitions()) == 0
    mrmgroup.addTransition(pyopenms.ReactionMonitoringTransition(), "tr1")
    assert len(mrmgroup.getTransitions()) == 1

    # add data for testing df output
    ## test chromatogram df
    rt, intensity = [[1.0], [5]]
    chrom = pyopenms.MSChromatogram()
    chrom.set_peaks([rt, intensity])
    chrom.setNativeID("tr1")
    mrmgroup.addChromatogram(chrom, 'tr1')

    df = mrmgroup.get_chromatogram_df()
    # Default columns: rt, intensity, precursor_mz, precursor_charge, product_mz, native_id
    # chromatogram_type and comment are NOT included by default
    assert df.shape == (1, 6)
    assert df.loc[0, 'rt'] == 1.0
    assert df.loc[0, 'intensity'] == 5
    assert df.loc[0, 'native_id'] == 'tr1'

    # Test non-default columns (chromatogram_type, comment) via explicit selection
    df_all = mrmgroup.get_chromatogram_df(columns=['rt', 'intensity', 'chromatogram_type', 'comment'])
    assert df_all.shape == (1, 4)
    assert df_all.loc[0, 'chromatogram_type'] == 'MASS_CHROMATOGRAM'

    ## feature 1
    f1 = pyopenms.MRMFeature()
    f1.setRT(1.0)
    f1.setMetaValue(b'leftWidth', 0.5)
    f1.setMetaValue(b'rightWidth', 1.5)
    f1.setMetaValue(b'peak_apices_sum', 10.0)
    f1.setOverallQuality(0.5)
    f1.setUniqueId(1)
    f1.setIntensity(20.0)
    mrmgroup.addFeature(f1)

    # feature 2
    f2 = pyopenms.MRMFeature()
    f2.setRT(2.0)
    f2.setMetaValue(b'peak_apices_sum', 20.0)
    f2.setOverallQuality(1.0)
    f2.setUniqueId(2)
    f2.setIntensity(40.0)
    mrmgroup.addFeature(f2)

    df = mrmgroup.get_feature_df(meta_values=[b'leftWidth', b'rightWidth', b'peak_apices_sum'])
    assert df.shape == (2, 6)
    assert float(df.loc[1, 'leftWidth']) == 0.5
    assert float(df.loc[1, 'rightWidth']) == 1.5
    assert float(df.loc[1, 'peak_apices_sum']) == 10.0
    assert df.loc[1, 'intensity'] == 20.0
    assert df.loc[1, 'quality'] == 0.5
    assert df.loc[1, 'rt'] == 1.0

    assert np.isnan(float(df.loc[2, 'leftWidth'])) if isinstance(df.loc[2, 'leftWidth'], str) else np.isnan(df.loc[2, 'leftWidth'])
    assert np.isnan(float(df.loc[2, 'rightWidth'])) if isinstance(df.loc[2, 'rightWidth'], str) else np.isnan(df.loc[2, 'rightWidth'])
    assert float(df.loc[2, 'peak_apices_sum']) == 20.0
    assert df.loc[2, 'intensity'] == 40.0
    assert df.loc[2, 'quality'] == 1.0
    assert df.loc[2, 'rt'] == 2.0

    # If get "all" meta values should get the same result
    df = mrmgroup.get_feature_df(meta_values='all')
    assert df.shape == (2, 6)
    assert float(df.loc[1, 'leftWidth']) == 0.5
    assert float(df.loc[1, 'rightWidth']) == 1.5
    assert float(df.loc[1, 'peak_apices_sum']) == 10.0
    assert df.loc[1, 'intensity'] == 20.0
    assert df.loc[1, 'quality'] == 0.5
    assert df.loc[1, 'rt'] == 1.0

    assert np.isnan(float(df.loc[2, 'leftWidth'])) if isinstance(df.loc[2, 'leftWidth'], str) else np.isnan(df.loc[2, 'leftWidth'])
    assert np.isnan(float(df.loc[2, 'rightWidth'])) if isinstance(df.loc[2, 'rightWidth'], str) else np.isnan(df.loc[2, 'rightWidth'])
    assert float(df.loc[2, 'peak_apices_sum']) == 20.0
    assert df.loc[2, 'intensity'] == 40.0
    assert df.loc[2, 'quality'] == 1.0
    assert df.loc[2, 'rt'] == 2.0

@report
def testReactionMonitoringTransition():
    """
    @tests: ReactionMonitoringTransition
     ReactionMonitoringTransition.__init__
     ReactionMonitoringTransition.__eq__
     ReactionMonitoringTransition.__ne__
     ReactionMonitoringTransition.getName
     ReactionMonitoringTransition.setName
     ReactionMonitoringTransition.getNativeID
     ReactionMonitoringTransition.setNativeID
     ReactionMonitoringTransition.getPeptideRef
     ReactionMonitoringTransition.setPeptideRef
     ReactionMonitoringTransition.getCompoundRef
     ReactionMonitoringTransition.setCompoundRef
     ReactionMonitoringTransition.getProductMZ
     ReactionMonitoringTransition.setProductMZ
     ReactionMonitoringTransition.getPrecursorMZ
     ReactionMonitoringTransition.setPrecursorMZ
     ReactionMonitoringTransition.getLibraryIntensity
     ReactionMonitoringTransition.setLibraryIntensity
     ReactionMonitoringTransition.isDetectingTransition
     ReactionMonitoringTransition.setDetectingTransition
     ReactionMonitoringTransition.isIdentifyingTransition
     ReactionMonitoringTransition.setIdentifyingTransition
     ReactionMonitoringTransition.isQuantifyingTransition
     ReactionMonitoringTransition.setQuantifyingTransition
     ReactionMonitoringTransition.getDecoyTransitionType
     ReactionMonitoringTransition.setDecoyTransitionType
     ReactionMonitoringTransition.hasPrecursorCVTerms
     ReactionMonitoringTransition.setPrecursorCVTermList
     ReactionMonitoringTransition.addPrecursorCVTerm
     ReactionMonitoringTransition.getPrecursorCVTermList
     ReactionMonitoringTransition.addProductCVTerm
     ReactionMonitoringTransition.getIntermediateProducts
     ReactionMonitoringTransition.addIntermediateProduct
     ReactionMonitoringTransition.setIntermediateProducts
     ReactionMonitoringTransition.setProduct
     ReactionMonitoringTransition.getProduct
     ReactionMonitoringTransition.getProductChargeState
     ReactionMonitoringTransition.isProductChargeStateSet
     ReactionMonitoringTransition.setRetentionTime
     ReactionMonitoringTransition.getRetentionTime
     ReactionMonitoringTransition.setPrediction
     ReactionMonitoringTransition.addPredictionTerm
     ReactionMonitoringTransition.hasPrediction
     ReactionMonitoringTransition.getPrediction
     """
    # Test constructor and equality operators
    tr = pyopenms.ReactionMonitoringTransition()
    tr2 = pyopenms.ReactionMonitoringTransition()
    assert tr == tr  # test __eq__ with self
    assert tr == tr2  # test __eq__ with another default instance
    assert not tr != tr  # test __ne__
    
    # Test copy constructor
    tr_copy = pyopenms.ReactionMonitoringTransition(tr)
    assert tr == tr_copy
    
    # Test name methods
    tr.setName("transition1")
    assert tr.getName() == "transition1"
    
    # Test native ID methods
    tr.setNativeID("tr1")
    assert tr.getNativeID() == "tr1"
    
    # Test peptide reference methods
    tr.setPeptideRef("peptide1")
    assert tr.getPeptideRef() == "peptide1"
    
    # Test compound reference methods
    tr.setCompoundRef("compound1")
    assert tr.getCompoundRef() == "compound1"
    
    # Test product m/z methods
    tr.setProductMZ(200.5)
    assert abs(tr.getProductMZ() - 200.5) < 1e-10
    
    # Test precursor m/z methods
    tr.setPrecursorMZ(500.25)
    assert abs(tr.getPrecursorMZ() - 500.25) < 1e-10
    
    # Test library intensity methods
    tr.setLibraryIntensity(1000.0)
    assert abs(tr.getLibraryIntensity() - 1000.0) < 1e-10
    
    # Test transition type flags
    tr.setDetectingTransition(True)
    assert tr.isDetectingTransition() == True
    tr.setDetectingTransition(False)
    assert tr.isDetectingTransition() == False
    
    tr.setIdentifyingTransition(True)
    assert tr.isIdentifyingTransition() == True
    tr.setIdentifyingTransition(False)
    assert tr.isIdentifyingTransition() == False
    
    tr.setQuantifyingTransition(True)
    assert tr.isQuantifyingTransition() == True
    tr.setQuantifyingTransition(False)
    assert tr.isQuantifyingTransition() == False
    
    # Test decoy transition type
    decoy_type = pyopenms.ReactionMonitoringTransition.DecoyTransitionType.TARGET
    tr.setDecoyTransitionType(decoy_type)
    assert tr.getDecoyTransitionType() == decoy_type

    decoy_type = pyopenms.ReactionMonitoringTransition.DecoyTransitionType.DECOY
    tr.setDecoyTransitionType(decoy_type)
    assert tr.getDecoyTransitionType() == decoy_type
    
    # Test CV Terms for precursor
    assert tr.hasPrecursorCVTerms() == False or tr.hasPrecursorCVTerms() == True  # should not crash
    
    # Create and add CV terms
    cv_term = pyopenms.CVTerm()
    cv_term.setCVIdentifierRef("MS")
    cv_term.setAccession("MS:1000827")
    cv_term.setName("isolation window target m/z")
    cv_term.setValue(500.25)
    tr.addPrecursorCVTerm(cv_term)
    
    # Test getting CV term list
    cv_list = tr.getPrecursorCVTermList()
    assert len(cv_list.getCVTerms()) > 0
    
    # Test setting CV term list
    new_cv_list = pyopenms.CVTermList()
    new_cv_list.addCVTerm(cv_term)
    tr.setPrecursorCVTermList(new_cv_list)
    
    # Test adding product CV term
    product_cv_term = pyopenms.CVTerm()
    product_cv_term.setCVIdentifierRef("MS")
    product_cv_term.setAccession("MS:1000041")
    product_cv_term.setName("charge state")
    product_cv_term.setValue(2)
    tr.addProductCVTerm(product_cv_term)
    
    # Test intermediate products
    intermediate_products = tr.getIntermediateProducts()
    assert isinstance(intermediate_products, list)
    
    # Create and add intermediate product
    intermediate_product = pyopenms.TraMLProduct()
    intermediate_product.setMZ(150.0)
    tr.addIntermediateProduct(intermediate_product)
    
    # Test setting intermediate products list
    products_list = [intermediate_product]
    tr.setIntermediateProducts(products_list)
    updated_products = tr.getIntermediateProducts()
    assert len(updated_products) == 1
    
    # Test product methods
    product = pyopenms.TraMLProduct()
    product.setMZ(200.5)
    product.setChargeState(2)
    tr.setProduct(product)
    retrieved_product = tr.getProduct()
    assert abs(retrieved_product.getMZ() - 200.5) < 1e-10
    assert retrieved_product.getChargeState() == 2

    # Test charge state methods
    assert tr.getProductChargeState() == 2
    assert tr.isProductChargeStateSet() == True
    
    # Test retention time methods
    rt = pyopenms.RetentionTime()
    rt.setRT(1500.0)
    tr.setRetentionTime(rt)
    retrieved_rt = tr.getRetentionTime()
    assert abs(retrieved_rt.getRT() - 1500.0) < 1e-10
    
    # Test prediction methods
    assert tr.hasPrediction() == False or tr.hasPrediction() == True  # should not crash
    
    prediction = pyopenms.Prediction()
    tr.setPrediction(prediction)
    
    # Test adding prediction term
    pred_cv_term = pyopenms.CVTerm()
    pred_cv_term.setCVIdentifierRef("MS")
    pred_cv_term.setAccession("MS:1000042")
    pred_cv_term.setName("peak intensity")
    pred_cv_term.setValue(1000.0)
    tr.addPredictionTerm(pred_cv_term)
    
    # Test getting prediction
    retrieved_prediction = tr.getPrediction()
    assert retrieved_prediction is not None
    
    # Test inequality after modifications
    tr_different = pyopenms.ReactionMonitoringTransition()
    tr_different.setName("different_transition")
    assert tr != tr_different
    assert not tr == tr_different

    # Test __repr__ and __str__ methods
    tr_repr = pyopenms.ReactionMonitoringTransition()
    tr_repr.setNativeID("tr_001")
    tr_repr.setPrecursorMZ(500.25)
    tr_repr.setProductMZ(300.15)
    tr_repr.setPeptideRef("PEPTIDER")
    tr_repr.setLibraryIntensity(10000.0)

    repr_str = repr(tr_repr)
    assert "ReactionMonitoringTransition(" in repr_str
    assert "precursor_mz=" in repr_str
    assert "product_mz=" in repr_str
    str_str = str(tr_repr)
    assert str_str == repr_str


@report
def testTargetedExperiment():
    """
    @tests: TargetedExperiment
     """
    m = pyopenms.TargetedExperiment()
    m_ = copy.copy(m)
    assert m_ == m
    m_ = copy.deepcopy(m)
    assert m_ == m
    m_ = pyopenms.TargetedExperiment(m)
    assert m_ == m

    m.clear(True)
    m.setCVs(m.getCVs())

    targeted = m

    targeted.setCVs(targeted.getCVs())
    targeted.setTargetCVTerms(targeted.getTargetCVTerms())
    targeted.setPeptides(targeted.getPeptides())
    targeted.setProteins(targeted.getProteins())
    targeted.setTransitions(targeted.getTransitions())

    assert m == m
    assert not m != m


@report
def testTargetedExperimentHelper():
    """
    @tests: TargetedExperimentHelper
     """
    rtu = pyopenms.RetentionTime.RTUnit.SECOND
    rtu = pyopenms.RetentionTime.RTUnit.MINUTE
    rtt = pyopenms.RetentionTime.RTType.LOCAL
    rtt = pyopenms.RetentionTime.RTType.NORMALIZED
    rtt = pyopenms.RetentionTime.RTType.IRT

    rt = pyopenms.RetentionTime()
    assert rt.software_ref is not None
    assert not rt.isRTset()
    rt.setRT(5.0)
    rt.retention_time_unit = pyopenms.RetentionTime.RTUnit.SECOND
    rt.retention_time_type = pyopenms.RetentionTime.RTType.NORMALIZED
    assert rt.isRTset()
    assert rt.getRT() == 5.0

    p = pyopenms.Peptide()
    assert p.rts is not None
    assert p.id is not None
    assert p.protein_refs is not None
    assert p.evidence is not None
    assert p.sequence is not None
    assert p.mods is not None

    assert not p.hasCharge()
    p.setChargeState(5)
    assert p.hasCharge()
    assert p.getChargeState() == 5

    assert not p.hasRetentionTime()
    p.rts = [rt]
    assert p.hasRetentionTime()
    assert p.getRetentionTime() == 5.0
    assert p.getRetentionTimeUnit() == pyopenms.RetentionTime.RTUnit.SECOND
    assert p.getRetentionTimeType() == pyopenms.RetentionTime.RTType.NORMALIZED

    c = pyopenms.Compound()
    assert c.rts is not None
    assert c.id is not None
    assert c.molecular_formula is not None
    assert c.smiles_string is not None
    assert c.theoretical_mass is not None

    assert not c.hasCharge()
    c.setChargeState(5)
    assert c.hasCharge()
    assert c.getChargeState() == 5

    assert not c.hasRetentionTime()
    c.rts = [rt]
    assert c.hasRetentionTime()
    assert c.getRetentionTime() == 5.0
    assert c.getRetentionTimeUnit() == pyopenms.RetentionTime.RTUnit.SECOND
    assert c.getRetentionTimeType() == pyopenms.RetentionTime.RTType.NORMALIZED

@report
def testMapAlignment():

    """
    @tests: MapAlignmentAlgorithmPoseClustering
     MapAlignmentAlgorithmPoseClustering.__init__
     MapAlignmentAlgorithmPoseClustering.getDefaults
     MapAlignmentAlgorithmPoseClustering.getName
     MapAlignmentAlgorithmPoseClustering.getParameters
     MapAlignmentAlgorithmPoseClustering.setName
     MapAlignmentAlgorithmPoseClustering.setParameters
     MapAlignmentAlgorithmPoseClustering.setReference

     MapAlignmentAlgorithmPoseClustering.align
     MapAlignmentAlgorithmPoseClustering.endProgress
     MapAlignmentAlgorithmPoseClustering.getLogType
     MapAlignmentAlgorithmPoseClustering.setLogType
     MapAlignmentAlgorithmPoseClustering.setProgress
     MapAlignmentAlgorithmPoseClustering.startProgress

     MapAlignmentTransformer.transformRetentionTimes
     """
    ma = pyopenms.MapAlignmentAlgorithmPoseClustering()
    assert isinstance(ma.getDefaults(), pyopenms.Param)
    assert isinstance(ma.getParameters(), pyopenms.Param)
    _testStrOutput(ma.getName())

    ma.setName(ma.getName())

    ma.getDefaults()
    ma.getParameters()

    ma.setParameters(ma.getDefaults())

    ma.setReference
    ma.align

    pyopenms.MapAlignmentTransformer.transformRetentionTimes

@report
def testMatrixDouble():

    """
    @tests: MatrixDouble
     MapAlignmentAlgorithmIdentification.__init__
     """

    m = pyopenms.MatrixDouble(3, 2, 0.0)
    for i in range(3):
        for j in range(2):
            m.setValue(i, j, i * 10.0 + j) 
    print(m)

    mv = m.matrix_view()
    print(mv)

    mc = m.get_matrix()
    print(mc)

    N = 90
    m = pyopenms.MatrixDouble(N-1, N+2, 5.0)

    assert m.rows() == 89
    assert m.cols() == 92

    rows = N-1
    cols = N+2
    test = []
    for i in range(int(rows)):
        for j in range(int(cols)):
            test.append( m.getValue(i,j) )

    testm = np.asarray(test)
    testm = testm.reshape(rows, cols)

    assert sum(sum(testm)) == 40940.0
    assert sum(sum(testm)) == (N-1)*(N+2)*5

    matrix = m.get_matrix()
    assert sum(sum(matrix)) == 40940.0
    assert sum(sum(matrix)) == (N-1)*(N+2)*5

    matrix_view = m.matrix_view()
    assert sum(sum(matrix_view)) == 40940.0
    assert sum(sum(matrix_view)) == (N-1)*(N+2)*5


    # Column = 1 / Row = 2
    ## Now change a value:

    assert m.getValue(1, 2) == 5.0
    m.setValue(1, 2, 8.0)
    assert m.getValue(1, 2) == 8.0

    print(m)
    mat = m.matrix_view()
    print(mat)
    assert mat[1, 2] == 8.0

    mat = m.get_matrix()
    assert m.getValue(1, 2) == 8.0
    assert mat[1, 2] == 8.0

    # Whatever we change here gets changed in the raw data as well
    matrix_view = m.matrix_view()
    matrix_view[1, 6] = 11.0
    assert m.getValue(1, 6) == 11.0
    assert matrix_view[1, 6] == 11.0

    m = pyopenms.MatrixDouble()
    assert m.rows() == 0
    assert m.cols() == 0

    mat[3, 6] = 9.0
    m.set_matrix(mat)
    assert m.getValue(1, 2) == 8.0
    assert m.getValue(3, 6) == 9.0

    # Create a test matrix with known values
    test_matrix = pyopenms.MatrixDouble(3, 4, 0.0)
    test_matrix.setValue(2, 3, 120.7)

    # Test getValue retrieves correct values
    assert test_matrix.getValue(2, 3) == 120.7

@report
def testMatrixDoubleColumnMajorOrdering():
    """
    @tests: MatrixDouble
    Verify Matrix preserves row/column ordering through Python<->C++ round-trip.
    This test catches column-major vs row-major issues that could cause data
    transposition when passing matrices between numpy and C++.
    """
    # Test 1: Non-square matrix with unique values at each position
    # Using 3x4 matrix where value[i,j] = i*10 + j makes each element unique
    # and any transposition immediately detectable
    original = np.array([[0, 1, 2, 3],
                         [10, 11, 12, 13],
                         [20, 21, 22, 23]], dtype=np.float64)  # 3 rows x 4 cols

    m = pyopenms.MatrixDouble()
    m.set_matrix(original)

    # Verify shape preserved (not transposed)
    assert m.rows() == 3, f"Expected 3 rows, got {m.rows()}"
    assert m.cols() == 4, f"Expected 4 cols, got {m.cols()}"

    # Verify each element via getValue matches numpy indexing
    for i in range(3):
        for j in range(4):
            expected = original[i, j]
            actual = m.getValue(i, j)
            assert actual == expected, \
                f"getValue mismatch at ({i},{j}): C++={actual}, numpy={expected}"

    # Test 2: Round-trip preservation (numpy -> C++ -> numpy)
    result = m.get_matrix()
    assert result.shape == original.shape, \
        f"Shape mismatch after round-trip: {result.shape} vs {original.shape}"
    assert np.array_equal(original, result), \
        f"Data mismatch after round-trip:\nOriginal:\n{original}\nResult:\n{result}"

    # Test 3: Verify view indexing matches getValue for all elements
    view = m.matrix_view()
    assert view.shape == (3, 4), f"View shape mismatch: {view.shape}"
    for i in range(3):
        for j in range(4):
            assert view[i, j] == m.getValue(i, j), \
                f"View mismatch at ({i},{j}): view={view[i,j]}, getValue={m.getValue(i,j)}"

    # Test 4: Verify modifications through view are reflected in C++ object
    view[2, 3] = 99.0
    assert m.getValue(2, 3) == 99.0, "View modification not reflected in C++ object"

    # Test 5: Test with transposed-like access pattern to catch subtle bugs
    # Create matrix where row index and col index have very different values
    m2 = pyopenms.MatrixDouble(2, 5, 0.0)  # 2 rows, 5 cols - very non-square
    for i in range(2):
        for j in range(5):
            m2.setValue(i, j, i * 100 + j)

    view2 = m2.matrix_view()
    assert view2.shape == (2, 5), f"Non-square view shape wrong: {view2.shape}"

    # Check corners and middle to ensure no transposition
    assert view2[0, 0] == 0, f"[0,0] = {view2[0,0]}, expected 0"
    assert view2[0, 4] == 4, f"[0,4] = {view2[0,4]}, expected 4"
    assert view2[1, 0] == 100, f"[1,0] = {view2[1,0]}, expected 100"
    assert view2[1, 4] == 104, f"[1,4] = {view2[1,4]}, expected 104"

@report
def testMapAlignmentIdentification():

    """
    @tests: MapAlignmentAlgorithmIdentification
     MapAlignmentAlgorithmIdentification.__init__
     """
    ma = pyopenms.MapAlignmentAlgorithmIdentification()

    assert pyopenms.MapAlignmentAlgorithmIdentification().align is not None
    assert pyopenms.MapAlignmentAlgorithmIdentification().setReference is not None

@report
def testMapAlignmentTransformer():

    """
    @tests: MapAlignmentTransformer
     MapAlignmentTransformer.__init__
     """
    ma = pyopenms.MapAlignmentTransformer()

    assert pyopenms.MapAlignmentTransformer().transformRetentionTimes is not None

@report
def testMxxxFile():
    """
    @tests: MzDataFile
     MzDataFile.__init__
     MzDataFile.endProgress
     MzDataFile.getLogType
     MzDataFile.load
     MzDataFile.setLogType
     MzDataFile.setProgress
     MzDataFile.startProgress
     MzDataFile.store
     MzDataFile.getOptions
     MzDataFile.setOptions

     MzMLFile.__init__
     MzMLFile.endProgress
     MzMLFile.getLogType
     MzMLFile.load
     MzMLFile.setLogType
     MzMLFile.setProgress
     MzMLFile.startProgress
     MzMLFile.store
     MzMLFile.getOptions
     MzMLFile.setOptions

     MzXMLFile.getOptions
     MzXMLFile.setOptions
     MzXMLFile.__init__
     MzXMLFile.endProgress
     MzXMLFile.getLogType
     MzXMLFile.load
     MzXMLFile.setLogType
     MzXMLFile.setProgress
     MzXMLFile.startProgress
     MzXMLFile.store

    """
    mse = pyopenms.MSExperiment()
    s = pyopenms.MSSpectrum()
    mse.addSpectrum(s)

    fh = pyopenms.MzDataFile()
    _testProgressLogger(fh)
    fh.store("test.mzData", mse)
    fh.load("test.mzData", mse)

    fh.setOptions(fh.getOptions())

    fh = pyopenms.MzMLFile()
    _testProgressLogger(fh)
    fh.store("test.mzML", mse)
    fh.load("test.mzML", mse)
    fh.setOptions(fh.getOptions())

    buf = fh.storeBuffer(mse)
    assert isinstance(buf, str)
    assert len(buf) == 5269
    mse2 = pyopenms.MSExperiment()
    fh.loadBuffer(buf, mse2)
    assert mse2 == mse
    assert mse2.size() == 1

    fh = pyopenms.MzXMLFile()
    _testProgressLogger(fh)
    fh.store("test.mzXML", mse)
    fh.load("test.mzXML", mse)
    fh.setOptions(fh.getOptions())



@report
def testParamXMLFile():

    """
    @tests: ParamXMLFile
     ParamXMLFile.__init__
     ParamXMLFile.load
     ParamXMLFile.store
    """

    fh = pyopenms.ParamXMLFile()
    p = pyopenms.Param()
    fh.store("test.ini", p)
    fh.load("test.ini", p)



@report
def testPeak():

    """
    @tests: Peak1D
     Peak1D.__init__
     Peak1D.getIntensity
     Peak1D.getMZ
     Peak1D.setIntensity
     Peak1D.setMZ
     Peak1D.__eq__
     Peak1D.__ge__
     Peak1D.__gt__
     Peak1D.__le__
     Peak1D.__lt__
     Peak1D.__ne__
     Peak2D.__init__
     Peak2D.getIntensity
     Peak2D.getMZ
     Peak2D.getRT
     Peak2D.setIntensity
     Peak2D.setMZ
     Peak2D.setRT
     Peak2D.__eq__
     Peak2D.__ge__
     Peak2D.__gt__
     Peak2D.__le__
     Peak2D.__lt__
     Peak2D.__ne__
    """
    p1 = pyopenms.Peak1D()
    p1.setIntensity(12.0)
    assert p1.getIntensity() == 12.0
    p1.setMZ(13.0)
    assert p1.getMZ() == 13.0

    assert p1 == p1
    assert not p1 != p1

    p2 = pyopenms.Peak2D()
    assert p2 == p2
    assert not p2 != p2
    p2.setIntensity(22.0)
    assert p2.getIntensity() == 22.0
    p2.setMZ(23.0)
    assert p2.getMZ() == 23.0
    p2.setRT(45.0)
    assert p2.getRT() == 45.0

    # Test __repr__ and __str__ methods for Peak1D
    # __repr__ is the verbose form, __str__ the compact "(mz, intensity)" form
    repr_str = repr(p1)
    assert repr_str == "Peak1D(mz=13.0000, intensity=12.00)"
    str_str = str(p1)
    assert str_str == "(13.0000, 12.00)"

    # Test __repr__ and __str__ methods for Peak2D
    repr_str = repr(p2)
    assert "Peak2D(" in repr_str
    assert "rt=" in repr_str
    assert "mz=" in repr_str
    assert "intensity=" in repr_str
    str_str = str(p2)
    assert str_str == repr_str


@report
def testNumpressCoder():
    """
    """

    np = pyopenms.MSNumpressCoder()

    nc = pyopenms.NumpressConfig()
    nc.np_compression = np.NumpressCompression.LINEAR
    nc.estimate_fixed_point = True
    out = []
    inp =  [1.0, 2.0, 3.0]
    res = np.encodeNP(inp, True, nc)

    assert isinstance(res, str)
    assert len(res) != 0, len(res)
    np.decodeNP(res, out, True, nc)
    assert len(out) == 3, (out, res)
    assert out == inp, out

@report
def testNumpressConfig():
    """
    """

    n = pyopenms.MSNumpressCoder()
    np = pyopenms.NumpressConfig()
    np.np_compression = n.NumpressCompression.LINEAR
    assert np.np_compression == n.NumpressCompression.LINEAR
    np.numpressFixedPoint = 4.2
    np.numpressErrorTolerance = 4.2
    np.estimate_fixed_point = True
    np.linear_fp_mass_acc = 4.2

@report
def testBase64():
    """
    @tests: Base64
     Base64.__init__
     Base64.encodeStrings
     Base64.decodeStrings
    """

    b = pyopenms.Base64()

    # Test encodeStrings / decodeStrings (static methods)
    inp = ["hello", "world", "test"]
    encoded = pyopenms.Base64.encodeStrings(inp, False, True)
    assert len(encoded) > 0

    decoded = pyopenms.Base64.decodeStrings(encoded, False)
    assert list(decoded) == inp, decoded

    # Test with zlib compression
    encoded_zlib = pyopenms.Base64.encodeStrings(inp, True, True)
    assert len(encoded_zlib) > 0

    decoded_zlib = pyopenms.Base64.decodeStrings(encoded_zlib, True)
    assert list(decoded_zlib) == inp, decoded_zlib

    # Test ByteOrder enum exists
    assert pyopenms.Base64.ByteOrder.BYTEORDER_BIGENDIAN is not None
    assert pyopenms.Base64.ByteOrder.BYTEORDER_LITTLEENDIAN is not None

@report
def testPeakFileOptions():
    """
    @tests: PeakFileOptions
     PeakFileOptions.__init__
     PeakFileOptions.addMSLevel
     PeakFileOptions.clearMSLevels
     PeakFileOptions.containsMSLevel
     PeakFileOptions.getCompression
     PeakFileOptions.getMSLevels
     PeakFileOptions.getMetadataOnly
     PeakFileOptions.getWriteSupplementalData
     PeakFileOptions.hasMSLevels
     PeakFileOptions.setCompression
     PeakFileOptions.setMSLevels
     PeakFileOptions.setMetadataOnly
     PeakFileOptions.setWriteSupplementalData
     PeakFileOptions.getSampledNoise
     PeakFileOptions.setSampledNoise
    """

    pfo = pyopenms.PeakFileOptions()
    pfo.addMSLevel
    pfo.clearMSLevels()
    pfo.containsMSLevel(1)
    pfo.getCompression()
    pfo.getMSLevels()
    pfo.getMetadataOnly()
    pfo.getWriteSupplementalData()
    pfo.hasMSLevels()
    pfo.setCompression
    pfo.setMSLevels
    pfo.setMetadataOnly
    pfo.setWriteSupplementalData
    assert not pfo.getZstdCompression()
    pfo.setZstdCompression(True)
    assert pfo.getZstdCompression()
    assert not pfo.hasIMRange()
    pfo.setIMRange(pyopenms.DRange1(0.8, 1.2))
    assert pfo.hasIMRange()
    assert pfo.getIMRange().minX() == 0.8
    assert pfo.getIMRange().maxX() == 1.2
    assert pfo.getSampledNoise() == pyopenms.PeakFileOptions.SampledNoise.FORMAT_DEFAULT
    pfo.setSampledNoise(pyopenms.PeakFileOptions.SampledNoise.SKIP)
    assert pfo.getSampledNoise() == pyopenms.PeakFileOptions.SampledNoise.SKIP
    assert pyopenms.PeakFileOptions(pfo).getSampledNoise() == pyopenms.PeakFileOptions.SampledNoise.SKIP

@report
def testMRMMapping():
    """
    @tests: MRMMapping
     MRMMapping.__init__
     MRMMapping.map
    """

    p = pyopenms.MRMMapping()
    assert p.mapExperiment is not None
    e = pyopenms.MSExperiment()
    c = pyopenms.MSChromatogram()
    e.addChromatogram(c)
    assert e.getNrChromatograms() == 1

    o = pyopenms.MSExperiment()
    t = pyopenms.TargetedExperiment()
    p.mapExperiment(e, t, o)
    assert o.getNrChromatograms() == 0 # not so easy to test

@report
def testPeakPickerChromatogram():
    """
    @tests: PeakPickerChromatogram
     PeakPickerChromatogram.__init__
     PeakPickerChromatogram.pickChromatogram
    """

    p = pyopenms.PeakPickerChromatogram()
    assert p.pickChromatogram is not None

@report
def testPeakPickerHiRes():
    """
    @tests: PeakPickerHiRes
     PeakPickerHiRes.__init__
     PeakPickerHiRes.endProgress
     PeakPickerHiRes.getDefaults
     PeakPickerHiRes.getLogType
     PeakPickerHiRes.getName
     PeakPickerHiRes.getParameters
     PeakPickerHiRes.pick
     PeakPickerHiRes.pickExperiment
     PeakPickerHiRes.setLogType
     PeakPickerHiRes.setName
     PeakPickerHiRes.setParameters
     PeakPickerHiRes.setProgress
     PeakPickerHiRes.startProgress
    """

    p = pyopenms.PeakPickerHiRes()
    assert p.pick is not None
    assert p.pickExperiment is not None

@report
def testPeakTypeEstimator():
    """
    @tests: PeakTypeEstimator
     PeakTypeEstimator.__init__
     PeakTypeEstimator.estimateType
    """

    pyopenms.PeakTypeEstimator().estimateType(pyopenms.MSSpectrum())

@report
def testPeptideHit():
    """
    @tests: PeptideHit
     PeptideHit.__init__
     PeptideHit.addProteinAccession
     PeptideHit.clearMetaInfo
     PeptideHit.getAAAfter
     PeptideHit.getAABefore
     PeptideHit.getKeys
     PeptideHit.getMetaValue
     PeptideHit.getProteinAccessions
     PeptideHit.getRank
     PeptideHit.getScore
     PeptideHit.getSequence
     PeptideHit.isMetaEmpty
     PeptideHit.metaValueExists
     PeptideHit.removeMetaValue
     PeptideHit.setAAAfter
     PeptideHit.setAABefore
     PeptideHit.setCharge
     PeptideHit.setMetaValue
     PeptideHit.setProteinAccessions
     PeptideHit.setRank
     PeptideHit.setScore
     PeptideHit.setSequence
     PeptideHit.__eq__
     PeptideHit.__ge__
     PeptideHit.__gt__
     PeptideHit.__le__
     PeptideHit.__lt__
     PeptideHit.__ne__
    """
    ph = pyopenms.PeptideHit()
    assert ph == ph
    assert not ph != ph

    ph = pyopenms.PeptideHit(1.0, 1, 0, pyopenms.AASequence.fromString("A"))
    _testMetaInfoInterface(ph)

    assert len(ph.getPeptideEvidences()) == 0
    assert ph.getPeptideEvidences() == []

    pe = pyopenms.PeptideEvidence()
    pe.setProteinAccession('B_id')

    ph.addPeptideEvidence(pe)
    assert len(ph.getPeptideEvidences()) == 1
    assert ph.getPeptideEvidences()[0].getProteinAccession() == 'B_id'

    ph.setPeptideEvidences([pe,pe])
    assert len(ph.getPeptideEvidences()) == 2
    assert ph.getPeptideEvidences()[0].getProteinAccession() == 'B_id'

    assert ph.getScore() == 1.0
    assert ph.getRank() == 1
    assert ph.getSequence().toString() == "A"

    ph.setScore(2.0)
    assert ph.getScore() == 2.0
    ph.setRank(30)
    assert ph.getRank() == 30
    ph.setSequence(pyopenms.AASequence.fromString("AAA"))
    assert ph.getSequence().toString() == "AAA"

    assert ph == ph
    assert not ph != ph

    # Test __repr__ and __str__ methods
    ph_repr = pyopenms.PeptideHit()
    ph_repr.setScore(18.1)
    ph_repr.setRank(1)
    ph_repr.setCharge(2)
    ph_repr.setSequence(pyopenms.AASequence.fromString("PEPTIDER"))
    
    # Basic repr test
    repr_str = repr(ph_repr)
    assert "PeptideHit(" in repr_str
    assert "score=" in repr_str
    assert "sequence=" in repr_str
    assert "charge=" in repr_str
    
    # Test with protein evidences
    pe1 = pyopenms.PeptideEvidence()
    pe1.setProteinAccession('PH_6057')
    pe1.setStart(71)
    pe1.setEnd(80)
    pe1.setAABefore('R')
    pe1.setAAAfter('N')

    ph_repr.addPeptideEvidence(pe1)
    repr_str = repr(ph_repr)
    assert "evidences=" in repr_str
    assert "PH_6057" in repr_str
    assert "PeptideEvidence(" in repr_str

    # Test str method
    str_str = str(ph_repr)
    assert str_str == repr_str

@report
def testPeptideEvidence():
    """
    @tests: PeptideEvidence
     PeptideEvidence.__init__
    """
    pe = pyopenms.PeptideEvidence()
    assert pe == pe
    assert not pe != pe

    pe.setProteinAccession('B_id')
    assert pe.getProteinAccession() == "B_id"

    pe.setAABefore('A')
    assert pe.getAABefore() == 'A'
    pe.setAAAfter('C')
    assert pe.getAAAfter() == 'C'

    pe.setStart(5)
    assert pe.getStart() == 5
    pe.setEnd(9)
    assert pe.getEnd() == 9

    assert pe == pe
    assert not pe != pe

    # Test __repr__ and __str__ methods
    pe_repr = pyopenms.PeptideEvidence()
    pe_repr.setProteinAccession('PH_6057')
    pe_repr.setStart(71)
    pe_repr.setEnd(80)
    pe_repr.setAABefore('R')
    pe_repr.setAAAfter('N')
    
    repr_str = repr(pe_repr)
    assert "PeptideEvidence(" in repr_str
    assert "protein=" in repr_str
    assert "PH_6057" in repr_str
    assert "start=" in repr_str
    assert "end=" in repr_str
    assert "aa_before=" in repr_str
    assert "aa_after=" in repr_str
    
    # Test str method
    str_str = str(pe_repr)
    assert str_str == repr_str


@report
def testPeptideIdentification():
    """
    @tests: PeptideIdentification
     PeptideIdentification.__init__
     PeptideIdentification.clearMetaInfo
     PeptideIdentification.empty
     PeptideIdentification.getHits
     PeptideIdentification.getIdentifier
     PeptideIdentification.getKeys
     PeptideIdentification.getMetaValue
     PeptideIdentification.getNonReferencingHits
     PeptideIdentification.getReferencingHits
     PeptideIdentification.getScoreType
     PeptideIdentification.getSignificanceThreshold
     PeptideIdentification.insertHit
     PeptideIdentification.isHigherScoreBetter
     PeptideIdentification.isMetaEmpty
     PeptideIdentification.metaValueExists
     PeptideIdentification.removeMetaValue
     PeptideIdentification.setHigherScoreBetter
     PeptideIdentification.setHits
     PeptideIdentification.setIdentifier
     PeptideIdentification.setMetaValue
     PeptideIdentification.setScoreType
     PeptideIdentification.sort
     PeptideIdentification.__eq__
     PeptideIdentification.__ge__
     PeptideIdentification.__gt__
     PeptideIdentification.__le__
     PeptideIdentification.__lt__
     PeptideIdentification.__ne__
     PeptideIdentification.setSignificanceThreshold
     """
    pi = pyopenms.PeptideIdentification()
    _testMetaInfoInterface(pi)
    assert pi == pi
    assert not pi != pi

    pe = pyopenms.PeptideEvidence()
    pe.setProteinAccession('B_id')

    ph = pyopenms.PeptideHit(1.0, 1, 0, pyopenms.AASequence.fromString("A"))
    ph.addPeptideEvidence(pe)
    pi.insertHit(ph)
    phx, = pi.getHits()
    assert phx == ph

    pi.setHits([ph])
    phx, = pi.getHits()
    assert phx == ph

    rv = set([])
    peptide_hits = pi.getReferencingHits(pi.getHits(), rv)
    assert rv == set([])
    # assert len(peptide_hits) == 1

    assert isinstance(pi.getSignificanceThreshold(), float)
    _testStrOutput(pi.getScoreType())
    pi.setScoreType("A")
    assert pi.isHigherScoreBetter() is not None
    _testStrOutput(pi.getIdentifier())
    pi.setIdentifier("id")
    pi.sort()
    assert not pi.empty()

    pi.setSignificanceThreshold(6.0)

    # Test __repr__ and __str__ methods
    pi_repr = pyopenms.PeptideIdentification()
    pi_repr.setRT(1234.5)
    pi_repr.setMZ(445.678)
    pi_repr.setScoreType("XTandem")
    
    hit = pyopenms.PeptideHit()
    hit.setScore(50.5)
    hit.setRank(1)
    hit.setSequence(pyopenms.AASequence.fromString("PEPTIDE"))
    hit.setCharge(2)
    pi_repr.insertHit(hit)
    
    repr_str = repr(pi_repr)
    assert "PeptideIdentification(" in repr_str
    assert "rt=" in repr_str
    assert "mz=" in repr_str
    assert "score_type=" in repr_str
    assert "num_hits=" in repr_str
    assert "top_hit=" in repr_str
    assert "PEPTIDE" in repr_str
    
    # Test str method
    str_str = str(pi_repr)
    assert str_str == repr_str


@report
def testPeptideIdentificationList():
    """
    @tests: PeptideIdentificationList
     PeptideIdentificationList.__init__
     PeptideIdentificationList.__getitem__
     PeptideIdentificationList.__iter__
     PeptideIdentificationList.__len__
     PeptideIdentificationList.append
     PeptideIdentificationList.clear
     PeptideIdentificationList.empty
     PeptideIdentificationList.extend
     PeptideIdentificationList.push_back
     PeptideIdentificationList.size
    """
    import pyopenms

    # Test default constructor
    pil = pyopenms.PeptideIdentificationList()
    assert pil.empty()
    assert pil.size() == 0

    # Create some PeptideIdentification objects for testing
    pi1 = pyopenms.PeptideIdentification()
    pi1.setRT(100.0)
    pi1.setMZ(200.0)
    pi1.setIdentifier("test1")
    
    pi2 = pyopenms.PeptideIdentification()
    pi2.setRT(150.0)
    pi2.setMZ(250.0)
    pi2.setIdentifier("test2")

    # Test push_back
    pil.push_back(pi1)
    assert not pil.empty()
    assert pil.size() == 1
    
    pil.push_back(pi2)
    assert pil.size() == 2

    # Test element access
    first = pil[0]
    assert first.getRT() == 100.0
    assert first.getMZ() == 200.0
    assert first.getIdentifier() == "test1"
    
    second = pil[1]
    assert second.getRT() == 150.0
    assert second.getMZ() == 250.0
    assert second.getIdentifier() == "test2"

    # Test iteration
    count = 0
    for pi in pil:
        assert isinstance(pi, pyopenms.PeptideIdentification)
        count += 1
    assert count == 2

    # Test constructor from vector
    import pyopenms
    pil2 = pyopenms.PeptideIdentificationList()
    pil2.push_back(pi1)
    pil2.push_back(pi2)
    assert pil2.size() == 2
    assert pil2[0].getIdentifier() == "test1"
    assert pil2[1].getIdentifier() == "test2"

    # Test clear
    pil.clear()
    assert pil.empty()
    assert pil.size() == 0

    # Test __len__, append, and extend methods
    pil_len = pyopenms.PeptideIdentificationList()
    assert len(pil_len) == 0
    assert len(pil_len) == pil_len.size()

    pi_test1 = pyopenms.PeptideIdentification()
    pi_test1.setRT(100.0)
    pi_test1.setMZ(500.0)
    pi_test1.setIdentifier("test_append_1")

    pi_test2 = pyopenms.PeptideIdentification()
    pi_test2.setRT(200.0)
    pi_test2.setMZ(600.0)
    pi_test2.setIdentifier("test_append_2")

    pi_test3 = pyopenms.PeptideIdentification()
    pi_test3.setRT(300.0)
    pi_test3.setMZ(700.0)
    pi_test3.setIdentifier("test_append_3")

    # Test append (single item)
    pil_len.append(pi_test1)
    assert len(pil_len) == 1
    assert len(pil_len) == pil_len.size()

    # Test extend with list
    pil_len.extend([pi_test2, pi_test3])
    assert len(pil_len) == 3
    assert len(pil_len) == pil_len.size()

    # Verify the peptide identifications were added correctly
    assert pil_len[0].getRT() == 100.0
    assert pil_len[0].getIdentifier() == "test_append_1"
    assert pil_len[1].getRT() == 200.0
    assert pil_len[1].getIdentifier() == "test_append_2"
    assert pil_len[2].getRT() == 300.0
    assert pil_len[2].getIdentifier() == "test_append_3"

    # Test extend with another PeptideIdentificationList
    pil_source = pyopenms.PeptideIdentificationList()
    pi_test4 = pyopenms.PeptideIdentification()
    pi_test4.setRT(400.0)
    pi_test4.setMZ(800.0)
    pi_test4.setIdentifier("test_append_4")
    pil_source.push_back(pi_test4)

    pil_len.extend(pil_source)
    assert len(pil_len) == 4
    assert pil_len[3].getRT() == 400.0
    assert pil_len[3].getIdentifier() == "test_append_4"


@report
def testPolarity():
    """
    @tests: Polarity
     Polarity.NEGATIVE
     Polarity.POLNULL
     Polarity.POSITIVE
     Polarity.SIZE_OF_POLARITY
    """
    assert pyopenms.IonSource.Polarity.NEGATIVE is not None
    assert pyopenms.IonSource.Polarity.POLNULL is not None
    assert pyopenms.IonSource.Polarity.POSITIVE is not None


@report
def testPrecursor():
    """
    @tests: Precursor
     Precursor.__init__
     Precursor.getActivationMethods
     Precursor.setActivationMethods
     Precursor.getActivationEnergy
     Precursor.setActivationEnergy
     Precursor.getIsolationWindowLowerOffset
     Precursor.setIsolationWindowLowerOffset
     Precursor.getDriftTime
     Precursor.setDriftTime
     Precursor.getIsolationWindowUpperOffset
     Precursor.setIsolationWindowUpperOffset 
     Precursor.getDriftTimeWindowLowerOffset
     Precursor.setDriftTimeWindowLowerOffset
     Precursor.getDriftTimeWindowUpperOffset
     Precursor.setDriftTimeWindowUpperOffset
     Precursor.getCharge
     Precursor.setCharge
     Precursor.getPossibleChargeStates
     Precursor.setPossibleChargeStates
     Precursor.getUnchargedMass
     Precursor.__eq__
     Precursor.__ne__
    """

    # Test constructors
    prec = pyopenms.Precursor()
    prec2 = pyopenms.Precursor(prec)
    assert prec == prec2
    assert not prec != prec2

    # Test activation methods
    methods = set([pyopenms.Precursor.ActivationMethod.CID, 
                  pyopenms.Precursor.ActivationMethod.HCD])
    methods_short = ["CID", "HCD"]
    methods_long = ["Collision-induced dissociation", "beam-type collision-induced dissociation"]
    prec.setActivationMethods(methods)
    assert prec.getActivationMethods() == methods

    # Test activation energy  
    prec.setActivationEnergy(25.0)
    assert abs(prec.getActivationEnergy() - 25.0) < 1e-5

    # Test activation methods as strings
    short_strings = prec.getActivationMethodsAsShortString()
    assert sorted(short_strings) == sorted(methods_short)
    long_strings = prec.getActivationMethodsAsString()
    assert sorted(long_strings) == sorted(methods_long)

    # Test static methods for all activation methods
    all_names = pyopenms.Precursor.getAllNamesOfActivationMethods()
    assert len(all_names) == pyopenms.Precursor.ActivationMethod.SIZE_OF_ACTIVATIONMETHOD.value
    assert all_names[pyopenms.Precursor.ActivationMethod.CID.value] == "Collision-induced dissociation"

    all_short_names = pyopenms.Precursor.getAllShortNamesOfActivationMethods()
    assert len(all_short_names) == pyopenms.Precursor.ActivationMethod.SIZE_OF_ACTIVATIONMETHOD.value
    assert all_short_names[pyopenms.Precursor.ActivationMethod.CID.value] == "CID"

    # Test isolation window
    prec.setIsolationWindowLowerOffset(0.5)
    assert abs(prec.getIsolationWindowLowerOffset() - 0.5) < 1e-5
    
    prec.setIsolationWindowUpperOffset(1.5) 
    assert abs(prec.getIsolationWindowUpperOffset() - 1.5) < 1e-5

    # Test drift time
    prec.setDriftTime(5.0)
    assert abs(prec.getDriftTime() - 5.0) < 1e-5

    # Test drift time window
    prec.setDriftTimeWindowLowerOffset(0.2)
    assert abs(prec.getDriftTimeWindowLowerOffset() - 0.2) < 1e-5
    
    prec.setDriftTimeWindowUpperOffset(0.8)
    assert abs(prec.getDriftTimeWindowUpperOffset() - 0.8) < 1e-5

    # Test charge
    prec.setCharge(2)
    assert prec.getCharge() == 2

    # Test possible charge states
    charges = [2,3,4]
    prec.setPossibleChargeStates(charges)
    assert list(prec.getPossibleChargeStates()) == charges

    # Test uncharged mass calculation
    mz = 200.0
    prec.setMZ(mz)
    charge = 2
    prec.setCharge(charge)
    expected_mass = mz * charge - charge * 1.007276466879  # mass of proton
    assert abs(prec.getUnchargedMass() - expected_mass) < 1e-5

@report
def testProcessingAction():
    """
    @tests: ProcessingAction
     ProcessingAction.ALIGNMENT
     ProcessingAction.BASELINE_REDUCTION
     ProcessingAction.CALIBRATION
     ProcessingAction.CHARGE_CALCULATION
     ProcessingAction.CHARGE_DECONVOLUTION
     ProcessingAction.CONVERSION_DTA
     ProcessingAction.CONVERSION_MZDATA
     ProcessingAction.CONVERSION_MZML
     ProcessingAction.CONVERSION_MZXML
     ProcessingAction.DATA_PROCESSING
     ProcessingAction.DEISOTOPING
     ProcessingAction.FEATURE_GROUPING
     ProcessingAction.FILTERING
     ProcessingAction.FORMAT_CONVERSION
     ProcessingAction.IDENTIFICATION
     ProcessingAction.IDENTIFICATION_MAPPING
     ProcessingAction.NORMALIZATION
     ProcessingAction.PEAK_PICKING
     ProcessingAction.PRECURSOR_RECALCULATION
     ProcessingAction.QUANTITATION
     ProcessingAction.SIZE_OF_PROCESSINGACTION
     ProcessingAction.SMOOTHING

    """
    assert pyopenms.DataProcessing.ProcessingAction.ALIGNMENT is not None
    assert pyopenms.DataProcessing.ProcessingAction.BASELINE_REDUCTION is not None
    assert pyopenms.DataProcessing.ProcessingAction.CALIBRATION is not None
    assert pyopenms.DataProcessing.ProcessingAction.CHARGE_CALCULATION is not None
    assert pyopenms.DataProcessing.ProcessingAction.CHARGE_DECONVOLUTION is not None
    assert pyopenms.DataProcessing.ProcessingAction.CONVERSION_DTA is not None
    assert pyopenms.DataProcessing.ProcessingAction.CONVERSION_MZDATA is not None
    assert pyopenms.DataProcessing.ProcessingAction.CONVERSION_MZML is not None
    assert pyopenms.DataProcessing.ProcessingAction.CONVERSION_MZXML is not None
    assert pyopenms.DataProcessing.ProcessingAction.DATA_PROCESSING is not None
    assert pyopenms.DataProcessing.ProcessingAction.DEISOTOPING is not None
    assert pyopenms.DataProcessing.ProcessingAction.FEATURE_GROUPING is not None
    assert pyopenms.DataProcessing.ProcessingAction.FILTERING is not None
    assert pyopenms.DataProcessing.ProcessingAction.FORMAT_CONVERSION is not None
    assert pyopenms.DataProcessing.ProcessingAction.IDENTIFICATION is not None
    assert pyopenms.DataProcessing.ProcessingAction.IDENTIFICATION_MAPPING is not None
    assert pyopenms.DataProcessing.ProcessingAction.NORMALIZATION is not None
    assert pyopenms.DataProcessing.ProcessingAction.PEAK_PICKING is not None
    assert pyopenms.DataProcessing.ProcessingAction.PRECURSOR_RECALCULATION is not None
    assert pyopenms.DataProcessing.ProcessingAction.QUANTITATION is not None
    assert pyopenms.DataProcessing.ProcessingAction.SIZE_OF_PROCESSINGACTION is not None
    assert pyopenms.DataProcessing.ProcessingAction.SMOOTHING is not None


@report
def testProduct():
    """
    @tests: Product
     Product.__init__
     Product.getIsolationWindowLowerOffset
     Product.getIsolationWindowUpperOffset
     Product.getMZ
     Product.setIsolationWindowLowerOffset
     Product.setIsolationWindowUpperOffset
     Product.setMZ
     Product.__eq__
     Product.__ge__
     Product.__gt__
     Product.__le__
     Product.__lt__
     Product.__ne__
    """
    p = pyopenms.Product()
    p.setMZ(12.0)
    p.setIsolationWindowLowerOffset(10.0)
    p.setIsolationWindowUpperOffset(15.0)
    assert p.getMZ() == 12.0
    assert p.getIsolationWindowLowerOffset() == 10.0
    assert p.getIsolationWindowUpperOffset() == 15.0

    assert p == p
    assert not p != p

@report
def testProteinHit():
    """
    @tests: ProteinHit
     ProteinHit.__init__
     ProteinHit.clearMetaInfo
     ProteinHit.getAccession
     ProteinHit.getCoverage
     ProteinHit.getKeys
     ProteinHit.getMetaValue
     ProteinHit.setMetaValue
     ProteinHit.getRank
     ProteinHit.__eq__
     ProteinHit.__ge__
     ProteinHit.__gt__
     ProteinHit.__le__
     ProteinHit.__lt__
     ProteinHit.__ne__
     ProteinHit.getScore
     ProteinHit.getSequence
     ProteinHit.isMetaEmpty
     ProteinHit.metaValueExists
     ProteinHit.removeMetaValue
     ProteinHit.setAccession
     ProteinHit.setCoverage
     ProteinHit.setRank
     ProteinHit.setScore
     ProteinHit.setSequence
     """
    ph = pyopenms.ProteinHit()
    assert ph == ph
    assert not ph != ph
    _testMetaInfoInterface(ph)
    ph.setAccession("A")
    ph.setCoverage(0.5)
    ph.setRank(2)
    ph.setScore(1.5)
    ph.setSequence("ABA")
    assert ph.getAccession() == ("A")
    assert ph.getCoverage() == (0.5)
    assert ph.getRank() == (2)
    assert ph.getScore() == (1.5)
    assert ph.getSequence() == ("ABA")

    # Test __repr__ and __str__ methods
    ph_repr = pyopenms.ProteinHit()
    ph_repr.setAccession("P12345")
    ph_repr.setScore(150.5)
    ph_repr.setRank(1)
    ph_repr.setCoverage(45.2)
    ph_repr.setDescription("Example protein")
    
    repr_str = repr(ph_repr)
    assert "ProteinHit(" in repr_str
    assert "accession=" in repr_str
    assert "P12345" in repr_str
    assert "score=" in repr_str
    assert "coverage=" in repr_str
    
    # Test str method
    str_str = str(ph_repr)
    assert str_str == repr_str

@report
def testProteinIdentification():
    """
    @tests: ProteinIdentification
     ProteinIdentification.PeakMassType
     ProteinIdentification.__init__
     ProteinIdentification.clearMetaInfo
     ProteinIdentification.getHits
     ProteinIdentification.getKeys
     ProteinIdentification.getMetaValue
     ProteinIdentification.insertHit
     ProteinIdentification.isMetaEmpty
     ProteinIdentification.metaValueExists
     ProteinIdentification.removeMetaValue
     ProteinIdentification.setHits
     ProteinIdentification.setMetaValue
     ProteinIdentification.__eq__
     ProteinIdentification.__ge__
     ProteinIdentification.__gt__
     ProteinIdentification.__le__
     ProteinIdentification.__lt__
     ProteinIdentification.__ne__
    """
    pi = pyopenms.ProteinIdentification()
    _testMetaInfoInterface(pi)
    assert pi == pi
    assert not pi != pi

    assert pi.getHits() == []
    ph = pyopenms.ProteinHit()
    pi.insertHit(ph)
    ph2, = pi.getHits()
    assert ph2 == ph

    pi.setHits([ph])
    ph2, = pi.getHits()
    assert ph2 == ph

    assert pyopenms.ProteinIdentification.PeakMassType.MONOISOTOPIC is not None
    assert pyopenms.ProteinIdentification.PeakMassType.AVERAGE is not None

    # Test getAllNamesOf method
    peak_mass_names = pyopenms.ProteinIdentification.getAllNamesOfPeakMassType()
    assert len(peak_mass_names) == pyopenms.ProteinIdentification.PeakMassType.SIZE_OF_PEAKMASSTYPE.value
    assert peak_mass_names[pyopenms.ProteinIdentification.PeakMassType.MONOISOTOPIC.value] == "Monoisotopic"
    assert peak_mass_names[pyopenms.ProteinIdentification.PeakMassType.AVERAGE.value] == "Average"

@report
def testRichPeak():
    """
    @tests: RichPeak1D
     RichPeak1D.__init__
     RichPeak1D.getIntensity
     RichPeak1D.getKeys
     RichPeak1D.getMZ
     RichPeak1D.__eq__
     RichPeak1D.__ge__
     RichPeak1D.__gt__
     RichPeak1D.__le__
     RichPeak1D.__lt__
     RichPeak1D.__ne__
     RichPeak1D.getMetaValue
     RichPeak1D.clearMetaInfo
     RichPeak1D.isMetaEmpty
     RichPeak1D.metaValueExists
     RichPeak1D.removeMetaValue
     RichPeak1D.setIntensity
     RichPeak1D.setMZ
     RichPeak1D.setMetaValue
     RichPeak2D.__init__
     RichPeak2D.clearUniqueId
     RichPeak2D.clearMetaInfo
     RichPeak2D.isMetaEmpty
     RichPeak2D.ensureUniqueId
     RichPeak2D.getIntensity
     RichPeak2D.getKeys
     RichPeak2D.getMZ
     RichPeak2D.getMetaValue
     RichPeak2D.getRT
     RichPeak2D.getUniqueId
     RichPeak2D.hasInvalidUniqueId
     RichPeak2D.hasValidUniqueId
     RichPeak2D.metaValueExists
     RichPeak2D.removeMetaValue
     RichPeak2D.setIntensity
     RichPeak2D.setMZ
     RichPeak2D.setMetaValue
     RichPeak2D.setUniqueId
     RichPeak2D.setRT
     RichPeak2D.__eq__
     RichPeak2D.__ge__
     RichPeak2D.__gt__
     RichPeak2D.__le__
     RichPeak2D.__lt__
     RichPeak2D.__ne__
     """

    p2 = pyopenms.RichPeak2D()
    _testMetaInfoInterface(p2)
    _testUniqueIdInterface(p2)
    assert p2 == p2
    assert not p2 != p2
    p2.setMZ(22.0)
    p2.setIntensity(23.0)
    p2.setRT(43.0)
    assert p2.getMZ() == (22.0)
    assert p2.getIntensity() == (23.0)
    assert p2.getRT() == (43.0)


@report
def testSoftware():
    """
    @tests: Software
     Software.__init__
     Software.getName
     Software.getVersion
     Software.setName
     Software.setVersion
    """
    sw = pyopenms.Software()
    sw.setName("name")
    sw.setVersion("1.0.0")
    assert sw.getName() == "name"
    assert sw.getVersion() == "1.0.0"



@report
def testSourceFile():
    """
    @tests: SourceFile
     SourceFile.__init__
     SourceFile.getChecksum
     SourceFile.getChecksumType
     SourceFile.getFileSize
     SourceFile.getFileType
     SourceFile.getNameOfFile
     SourceFile.getNativeIDType
     SourceFile.getPathToFile
     SourceFile.setChecksum
     SourceFile.setFileSize
     SourceFile.setFileType
     SourceFile.setNameOfFile
     SourceFile.setNativeIDType
     SourceFile.setPathToFile

    """
    sf = pyopenms.SourceFile()
    sf.setNameOfFile("file.txt")
    assert sf.getNameOfFile() == "file.txt"
    sf.setPathToFile("file.txt")
    assert sf.getPathToFile() == "file.txt"
    sf.setFileType(".txt")
    assert sf.getFileType() == ".txt"
    sf.setChecksum("abcde000", pyopenms.SourceFile.ChecksumType.UNKNOWN_CHECKSUM)
    assert sf.getChecksum() == "abcde000"

    assert sf.getChecksumType() in (pyopenms.SourceFile.ChecksumType.UNKNOWN_CHECKSUM,
                                    pyopenms.SourceFile.ChecksumType.SHA1,
                                    pyopenms.SourceFile.ChecksumType.MD5)

    # Test getAllNamesOf method
    checksum_names = pyopenms.SourceFile.getAllNamesOfChecksumType()
    assert len(checksum_names) == pyopenms.SourceFile.ChecksumType.SIZE_OF_CHECKSUMTYPE.value
    assert checksum_names[pyopenms.SourceFile.ChecksumType.SHA1.value] == "SHA-1"
    assert checksum_names[pyopenms.SourceFile.ChecksumType.MD5.value] == "MD5"

@report
def testSpectrumSetting(s=pyopenms.SpectrumSettings()):
    """
    @tests: SpectrumSettings
     SpectrumSettings.SpectrumType
     SpectrumSettings.__init__
     SpectrumSettings.getAcquisitionInfo
     SpectrumSettings.getComment
     SpectrumSettings.getDataProcessing
     SpectrumSettings.getInstrumentSettings
     SpectrumSettings.getNativeID
     SpectrumSettings.getPrecursors
     SpectrumSettings.getProducts
     SpectrumSettings.getSourceFile
     SpectrumSettings.getType
     SpectrumSettings.setAcquisitionInfo
     SpectrumSettings.setComment
     SpectrumSettings.setDataProcessing
     SpectrumSettings.setInstrumentSettings
     SpectrumSettings.setNativeID
     SpectrumSettings.setPrecursors
     SpectrumSettings.setProducts
     SpectrumSettings.setSourceFile
     SpectrumSettings.setType
     SpectrumSettings.unify
    """

    assert s.getType() in [ pyopenms.SpectrumSettings.SpectrumType.UNKNOWN,
                               pyopenms.SpectrumSettings.SpectrumType.CENTROID,
                               pyopenms.SpectrumSettings.SpectrumType.PROFILE]

    assert isinstance(s.getAcquisitionInfo(), pyopenms.AcquisitionInfo)
    assert isinstance(s.getInstrumentSettings(), pyopenms.InstrumentSettings)
    assert isinstance(s.getSourceFile(), pyopenms.SourceFile)
    assert isinstance(s.getDataProcessing(), list)

    s.setAcquisitionInfo(s.getAcquisitionInfo())
    s.setInstrumentSettings(s.getInstrumentSettings())
    s.setSourceFile(s.getSourceFile())
    s.setDataProcessing(s.getDataProcessing())
    s.setComment(s.getComment())
    s.setPrecursors(s.getPrecursors())
    s.setProducts(s.getProducts())
    s.setType(s.getType())
    s.setNativeID(s.getNativeID())
    s.setType(s.getType())
    if isinstance(s, pyopenms.SpectrumSettings):
        s.unify(s)

    # Test getAllNamesOf method
    spectrum_type_names = pyopenms.SpectrumSettings.getAllNamesOfSpectrumType()
    assert len(spectrum_type_names) == pyopenms.SpectrumSettings.SpectrumType.SIZE_OF_SPECTRUMTYPE.value
    assert spectrum_type_names[pyopenms.SpectrumSettings.SpectrumType.CENTROID.value] == "Centroid"
    assert spectrum_type_names[pyopenms.SpectrumSettings.SpectrumType.PROFILE.value] == "Profile"


@report
def testTransformationDescription():
    """
    @tests: TransformationDescription
     TransformationDescription.__init__
     TransformationDescription.apply
     TransformationDescription.getDataPoints
     TransformationDescription.fitModel
     TransformationDescription.getModelParameters
     TransformationDescription.getModelType
     TransformationDescription.invert
    """
    td = pyopenms.TransformationDescription()
    assert td.getDataPoints() == []
    assert isinstance(td.apply(0.0), float)

    td.fitModel
    p = td.getModelParameters()
    td.getModelType()
    td.invert

@report
def testTransformationModels():
    """
    @tests: TransformationModelLinear
     TransformationModelLinear.getDefaultParameters
     TransformationModelLinear.getParameters
     TransformationModelBSpline.getDefaultParameters
     TransformationModelBSpline.getParameters
     TransformationModelLowess.getDefaultParameters
     TransformationModelLowess.getParameters
     NB: THIS TEST STOPS AFTER THE FIRST FAILURE
     NB: TransformationModelInterpolated is not bound
    """
    for clz in [pyopenms.TransformationModelLinear,
                pyopenms.TransformationModelBSpline,
                pyopenms.TransformationModelLowess]:
        p = pyopenms.Param()
        data = [ pyopenms.TransformationModel_DataPoint(9.0, 8.9),
                 pyopenms.TransformationModel_DataPoint(5.0, 6.0),
                 pyopenms.TransformationModel_DataPoint(8.0, 8.0) ]
        mod = clz(data, p)
        mod.evaluate(7.0)
        mod.getDefaultParameters(p)

@report
def testTransformationXMLFile():
    """
    @tests: TransformationXMLFile
     TransformationXMLFile.__init__
     TransformationXMLFile.load
     TransformationXMLFile.store
    """
    fh = pyopenms.TransformationXMLFile()
    td = pyopenms.TransformationDescription()
    fh.store("test.transformationXML", td)
    fh.load("test.transformationXML", td, True)
    assert td.getDataPoints() == []

@report
def testIBSpectraFile():
    """
    @tests: IBSpectraFile
     IBSpectraFile.__init__
     IBSpectraFile.store
    """
    fh = pyopenms.IBSpectraFile()
    cmap = pyopenms.ConsensusMap()
    correctError = False
    try:
        fh.store("test.ibspectra.file", cmap)
        assert False
    except RuntimeError:
        correctError = True

    assert correctError 

@report
def testSwathFile():
    """
    @tests: SwathFile
     SwathFile.__init__
     SwathFile.store
    """
    fh = pyopenms.SwathFile()

@report
def testType():
    """
    @tests: Type
     Type.CONSENSUSXML
     Type.DTA
     Type.DTA2D
     Type.EDTA
     Type.FASTA
     Type.FEATUREXML
     Type.GELML
     Type.HARDKLOER
     Type.IDXML
     Type.INI
     Type.KROENIK
     Type.MASCOTXML
     Type.MGF
     Type.MS2
     Type.MSP
     Type.MZDATA
     Type.MZIDENTML
     Type.MZML
     Type.MZXML
     Type.OMSSAXML
     Type.PEPLIST
     Type.PEPXML
     Type.PNG
     Type.PROTXML
     Type.SIZE_OF_TYPE
     Type.TOPPAS
     Type.TRAML
     Type.TRANSFORMATIONXML
     Type.TSV
     Type.UNKNOWN
     Type.XMASS
    """
    for ti in  [
      pyopenms.FileType.CONSENSUSXML
     ,pyopenms.FileType.DTA
     ,pyopenms.FileType.DTA2D
     ,pyopenms.FileType.EDTA
     ,pyopenms.FileType.FASTA
     ,pyopenms.FileType.FEATUREXML
     ,pyopenms.FileType.GELML
     ,pyopenms.FileType.HARDKLOER
     ,pyopenms.FileType.IDXML
     ,pyopenms.FileType.INI
     ,pyopenms.FileType.KROENIK
     ,pyopenms.FileType.MASCOTXML
     ,pyopenms.FileType.MGF
     ,pyopenms.FileType.MS2
     ,pyopenms.FileType.MSP
     ,pyopenms.FileType.MZDATA
     ,pyopenms.FileType.MZIDENTML
     ,pyopenms.FileType.MZML
     ,pyopenms.FileType.MZXML
     ,pyopenms.FileType.OMSSAXML
     ,pyopenms.FileType.PEPLIST
     ,pyopenms.FileType.PEPXML
     ,pyopenms.FileType.PNG
     ,pyopenms.FileType.PROTXML
     ,pyopenms.FileType.SIZE_OF_TYPE
     ,pyopenms.FileType.TOPPAS
     ,pyopenms.FileType.TRAML
     ,pyopenms.FileType.TRANSFORMATIONXML
     ,pyopenms.FileType.TSV
     ,pyopenms.FileType.UNKNOWN
     ,pyopenms.FileType.XMASS]:
        assert ti is not None


@report
def testVersion():
    """
    @tests: VersionDetails
     VersionDetails.__init__
     VersionDetails.create
     VersionDetails.version_major
     VersionDetails.version_minor
     VersionDetails.version_patch
     VersionDetails.__eq__
     VersionDetails.__ge__
     VersionDetails.__gt__
     VersionDetails.__le__
     VersionDetails.__lt__
     VersionDetails.__ne__
     VersionInfo.getRevision
     VersionInfo.getTime
     VersionInfo.getVersion
     __version__
    """
    _testStrOutput(pyopenms.VersionInfo.getVersion())
    _testStrOutput(pyopenms.VersionInfo.getRevision())
    _testStrOutput(pyopenms.VersionInfo.getTime())

    vd = pyopenms.VersionDetails.create("19.2.1")
    assert vd.version_major == 19
    assert vd.version_minor == 2
    assert vd.version_patch == 1

    vd = pyopenms.VersionDetails.create("19.2.1-alpha")
    assert vd.version_major == 19
    assert vd.version_minor == 2
    assert vd.version_patch == 1
    assert vd.pre_release_identifier == "alpha"

    assert vd == vd
    assert not vd < vd
    assert not vd > vd

    assert isinstance(pyopenms.__version__, str)

@report
def testInspectInfile():
    """
    @tests: InspectInfile
     InspectInfile.__init__
    """
    inst = pyopenms.InspectInfile()

    assert inst.getModifications is not None
    mods = inst.getModifications()
    assert len(mods) == 0

@report
def testKernelMassTrace():
    trace = pyopenms.MassTrace()

    assert trace.getSize is not None
    assert trace.getLabel is not None
    assert trace.setLabel is not None

    assert trace.getCentroidMZ is not None
    assert trace.getCentroidRT is not None
    assert trace.getCentroidSD is not None
    assert trace.getFWHM is not None
    assert trace.getTraceLength is not None
    assert trace.getFWHMborders is not None
    assert trace.getSmoothedIntensities is not None
    assert trace.getAverageMS1CycleTime is not None

    assert trace.computeSmoothedPeakArea is not None
    assert trace.computePeakArea is not None
    assert trace.findMaxByIntPeak is not None
    assert trace.estimateFWHM is not None
    assert trace.computeFwhmArea is not None
    assert trace.computeFwhmAreaSmooth is not None
    # assert trace.computeFwhmAreaRobust is not None
    # assert trace.computeFwhmAreaSmoothRobust is not None
    assert trace.getIntensity is not None
    assert trace.getMaxIntensity is not None

    assert trace.getConvexhull is not None

    assert trace.setCentroidSD is not None
    assert trace.setSmoothedIntensities is not None
    assert trace.updateSmoothedMaxRT is not None
    assert trace.updateWeightedMeanRT is not None
    assert trace.updateSmoothedWeightedMeanRT is not None
    assert trace.updateMedianRT is not None
    assert trace.updateMedianMZ is not None
    assert trace.updateMeanMZ is not None
    assert trace.updateWeightedMeanMZ is not None
    assert trace.updateWeightedMZsd is not None
    assert trace.clearSmoothedIntensities is not None

    s = trace.getSize()

    # average peak FWHMs: accessors, and the attributes they replaced
    assert trace.getFWHMMZAvg() == 0.0
    assert trace.getFWHMIMAvg() == 0.0
    trace.setFWHMMZAvg(0.5)
    assert trace.getFWHMMZAvg() == 0.5
    assert trace.fwhm_mz_avg == 0.5
    trace.fwhm_im_avg = 0.25
    assert trace.getFWHMIMAvg() == 0.25

    # quantitation method as an argument
    peaks = []
    for rt, intensity in [(1.0, 10.0), (2.0, 30.0), (3.0, 20.0)]:
        p = pyopenms.Peak2D()
        p.setRT(rt)
        p.setMZ(100.0)
        p.setIntensity(intensity)
        peaks.append(p)
    trace = pyopenms.MassTrace(peaks)
    assert trace.getIntensity(False, pyopenms.MT_QUANTMETHOD.MT_QUANT_HEIGHT) == 30.0
    assert trace.getIntensity(False, pyopenms.MT_QUANTMETHOD.MT_QUANT_MEDIAN) == 20.0
    trace.setSmoothedIntensities([12.0, 25.0, 18.0])
    assert trace.getIntensity(True, pyopenms.MT_QUANTMETHOD.MT_QUANT_HEIGHT) == 25.0
    trace.clearSmoothedIntensities()
    assert len(trace.getSmoothedIntensities()) == 0

@report
def testElutionPeakDetection():
    detection = pyopenms.ElutionPeakDetection()

    assert detection.detectPeaks is not None
    assert detection.filterByPeakWidth is not None
    assert detection.computeMassTraceNoise is not None
    assert detection.computeMassTraceSNR is not None
    assert detection.computeApexSNR is not None
    assert detection.findLocalExtrema  is not None
    assert detection.smoothData  is not None

    trace = pyopenms.MassTrace()
    detection.smoothData(trace, 4)

@report
def testIndexedMzMLDecoder():
    decoder = pyopenms.IndexedMzMLDecoder()

    try:
        pos = decoder.findIndexListOffset("abcde", 100)
        raise Exception("Should raise an error")
    except RuntimeError:
        pass

def test_MapConversion():

    feature = pyopenms.Feature()
    feature.setRT(99)

    cmap = pyopenms.ConsensusMap()
    fmap = pyopenms.FeatureMap()
    fmap.push_back(feature)
    pyopenms.MapConversion().convert(0, fmap, cmap, 1)

    assert(cmap.size() == 1)
    assert(cmap[0].getRT() == 99.0)

    fmap = pyopenms.FeatureMap()
    pyopenms.MapConversion().convert(cmap, True, fmap)

    assert(fmap.size() == 1)
    assert(fmap[0].getRT() == 99.0)

    exp = pyopenms.MSExperiment()
    sp = pyopenms.MSSpectrum()
    peak = pyopenms.Peak1D()
    peak.setIntensity(10)
    peak.setMZ(20)
    sp.push_back(peak)
    exp.addSpectrum(sp)
    exp.addSpectrum(sp)

    # peaks cannot be converted to a ConsensusMap: the handles would refer to peak indices, not to elements with ids
    cmap = pyopenms.ConsensusMap()
    try:
        pyopenms.MapConversion().convert(0, exp, cmap, 2)
        assert False, "converting an MSExperiment must fail"
    except TypeError:
        pass

def test_BSpline2d():

    x = [1.0, 6.0, 8.0, 10.0, 15.0]
    y = [2.0, 5.0, 6.0, 12.0, 13.0]
    spline = pyopenms.BSpline2d(x,y,0, pyopenms.BSpline2d.BoundaryCondition.BC_ZERO_ENDPOINTS, 0)

    assert spline.ok()
    assert abs(spline.eval(6.0) - 5.0 < 0.01)
    assert abs(spline.derivative(6.0) - 5.0 < 0.01)

    y_new = [4.0, 5.0, 6.0, 12.0, 13.0]
    spline.solve(y_new)

    assert spline.ok()
    assert abs(spline.eval(6.0) - 5.0 < 0.01)


@report
def testDigestionEnzymeProtein():
    f = pyopenms.EmpiricalFormula()

    regex_description = ""
    psi_id = ""
    xtandem_id = ""
    comet_id = 0
    omssa_id = 0
    msgf_id = -1
    e = pyopenms.DigestionEnzymeProtein("testEnzyme", "K", set(), regex_description,
                                 f, f, psi_id, xtandem_id, comet_id, msgf_id, omssa_id)

@report
def testMRMAssay():
    e = pyopenms.MRMAssay()
    assert e
    assert "default 1 for reproducible results" in e.uisTransitions.__doc__
    assert "-1 selects a time-based seed" in e.uisTransitions.__doc__

@report
def testMRMIonSeries():
    e = pyopenms.MRMIonSeries()
    assert e

@report
def testPeptideIndexing():
    e = pyopenms.PeptideIndexing()
    assert e

@report
def testPeptideProteinResolution():
    e = pyopenms.PeptideProteinResolution(False)
    assert e

@report
def testPercolatorOutfile():
    e = pyopenms.PercolatorOutfile()
    assert e

@report
def testProteaseDB():
    edb = pyopenms.ProteaseDB()

    f = pyopenms.EmpiricalFormula()
    synonyms = set(["dummy", "other"])

    assert edb.hasEnzyme("Trypsin")

    trypsin = edb.getEnzyme("Trypsin")

    names = edb.getAllNames()
    assert "Trypsin" in names


@report
def testElementDB():
    edb = pyopenms.ElementDB.getInstance()
    del edb

    # the singleton always hands back the same immutable instance
    edb = pyopenms.ElementDB.getInstance()

    assert edb.hasElement(16)
    edb.hasElement("O")

    e = edb.getElement(16)

    assert e.getName() == "Sulfur"
    assert e.getSymbol() == "S"
    assert e.getIsotopeDistribution()

    e2 = edb.getElement("O")

    assert e2.getName() == "Oxygen"
    assert e2.getSymbol() == "O"
    assert e2.getIsotopeDistribution()
    # assert e == e2

    # the database is immutable from Python: elements expose no setters
    o = edb.getElement("O")
    assert not hasattr(o, "setName")
    assert not hasattr(o, "setIsotopeDistribution")

    #  not yet implemented
    #
    # const Map[ String, Element * ]  getNames() except + nogil 
    # const Map[ String, Element * ] getSymbols() except + nogil 
    # const Map[unsigned int, Element * ] getAtomicNumbers() except + nogil 


@pytest.mark.skip(reason="DPosition1/DPosition2 are not module-level classes; they are transparent type casters (float and tuple)")
@report
def testDPosition():
    dp = pyopenms.DPosition1()
    dp = pyopenms.DPosition1(1.0)
    assert dp[0] == 1.0

    dp = pyopenms.DPosition2()
    dp = pyopenms.DPosition2(1.0, 2.0)

    assert dp[0] == 1.0
    assert dp[1] == 2.0

    # Test __repr__ method for DPosition1
    dp1_repr = pyopenms.DPosition1(123.456)
    repr_str = repr(dp1_repr)
    assert "DPosition1(" in repr_str
    assert "x=" in repr_str

    # Test __repr__ method for DPosition2
    dp2_repr = pyopenms.DPosition2(100.0, 200.0)
    repr_str = repr(dp2_repr)
    assert "DPosition2(" in repr_str
    assert "x=" in repr_str
    assert "y=" in repr_str

@report
def testResidueDB():
    rdb = pyopenms.ResidueDB()
    del rdb

    # create a second instance of ResidueDB without anything bad happening
    rdb = pyopenms.ResidueDB()

    assert rdb.getNumberOfResidues() >= 20
    assert len(rdb.getResidueSets() ) >= 1
    el = rdb.getResidues(rdb.getResidueSets().pop())

    assert len(el) >= 1

    assert rdb.hasResidue("Glycine")
    glycine = rdb.getResidue("Glycine")

    nrr = rdb.getNumberOfResidues()

@report
def testModificationsDB():
    mdb = pyopenms.ModificationsDB()
    del mdb

    # create a second instance of ModificationsDB without anything bad happening
    mdb = pyopenms.ModificationsDB()

    assert mdb.getNumberOfModifications() > 1
    m = mdb.getModification(1)

    assert mdb.getNumberOfModifications() > 1
    m = mdb.getModification(1)
    assert m is not None

    # searchModifications returns a list (new API)
    mods = mdb.searchModifications("Phosphorylation", "T", pyopenms.ResidueModification.TermSpecificity.ANYWHERE)
    assert len(mods) == 1

    mods = mdb.searchModifications("NIC", "T", pyopenms.ResidueModification.TermSpecificity.N_TERM)
    assert len(mods) == 1

    mods = mdb.searchModifications("NIC", "T", pyopenms.ResidueModification.TermSpecificity.N_TERM)
    assert len(mods) == 1

    mods = mdb.searchModifications("Acetyl", "T", pyopenms.ResidueModification.TermSpecificity.N_TERM)
    assert len(mods) == 1
    assert list(mods)[0].getFullId() == "Acetyl (N-term)"

    m = mdb.getModification("Carboxymethyl (C)", "", pyopenms.ResidueModification.TermSpecificity.NUMBER_OF_TERM_SPECIFICITY)
    assert m.getFullId() == "Carboxymethyl (C)"

    m = mdb.getModification("Phosphorylation", "S", pyopenms.ResidueModification.TermSpecificity.ANYWHERE)
    assert m.getId() == "Phospho"

    # get out all mods (there should be many, some known ones as well!)
    mods = mdb.getAllSearchModifications()
    assert len(mods) > 100

    # nanobind returns str, not bytes
    assert "Phospho (S)" in mods
    assert "Sulfo (S)" in mods
    assert not ("Phospho" in mods)

    # search for specific modifications by mass
    m = mdb.getBestModificationByDiffMonoMass(80.0, 1.0, "T", pyopenms.ResidueModification.TermSpecificity.ANYWHERE)
    assert m is not None
    assert m.getId() == "Phospho"
    assert m.getFullName() == "Phosphorylation"
    assert m.getUniModAccession() == "UniMod:21"

    m = mdb.getBestModificationByDiffMonoMass(80, 100, "T", pyopenms.ResidueModification.TermSpecificity.ANYWHERE)
    assert m is not None
    assert m.getId() == "Phospho"
    assert m.getFullName() == "Phosphorylation"
    assert m.getUniModAccession() == "UniMod:21"

    m = mdb.getBestModificationByDiffMonoMass(16, 1.0, "M", pyopenms.ResidueModification.TermSpecificity.ANYWHERE)
    assert m is not None
    assert m.getId() == "Oxidation", m.getId()
    assert m.getFullName() == "Oxidation or Hydroxylation", m.getFullName()
    assert m.getUniModAccession() == "UniMod:35"

@report
def testRNaseDB():
    """
    @tests: RNaseDB
        const DigestionEnzymeRNA* getEnzyme(const String& name) except + nogil 
        const DigestionEnzymeRNA* getEnzymeByRegEx(const String& cleavage_regex) except + nogil 
        void getAllNames(libcpp_vector[ String ]& all_names) except + nogil 
        bool hasEnzyme(const String& name) except + nogil 
        bool hasRegEx(const String& cleavage_regex) except + nogil 
     """
    db = pyopenms.RNaseDB()
    names = db.getAllNames()

    e = db.getEnzyme("RNase_T1")
    assert e.getThreePrimeGain() == u'p'

    assert db.hasEnzyme("RNase_T1")
    

@report
def testRibonucleotideDB():
    """
    @tests: RibonucleotideDB
    """
    r = pyopenms.RibonucleotideDB()

    uridine = r.getRibonucleotide(b"U")

    assert uridine.getName() == u'uridine'
    assert uridine.getCode() == u'U'
    assert uridine.getFormula().toString() == u'C9H12N2O6'
    assert uridine.isModified() == False

@report
def testRibonucleotide():
    """
    @tests: Ribonucleotide
    """
    r = pyopenms.Ribonucleotide()

    assert not r.isModified()

    r.setHTMLCode("test")
    assert r.getHTMLCode() == "test"

    r.setOrigin("A")
    assert r.getOrigin() == "A"

    r.setNewCode("A")
    assert r.getNewCode() == "A"


@report
def testRNaseDigestion():
    """
    @tests: RNaseDigestion
     """

    dig = pyopenms.RNaseDigestion()
    dig.setEnzyme("RNase_T1")
    assert dig.getEnzymeName() == "RNase_T1"

    oligo = pyopenms.NASequence.fromString("pAUGUCGCAG");

    result = dig.digest(oligo)
    assert len(result) == 3


@report
def testNASequence():
    """
    @tests: NASequence
     """

    oligo = pyopenms.NASequence.fromString("pAUGUCGCAG");

    assert oligo.size() == 9
    seq_formula = oligo.getFormula()
    seq_formula.toString() == u'C86H108N35O64P9'

    oligo_mod = pyopenms.NASequence.fromString("A[m1A][Gm]A")
    seq_formula = oligo_mod.getFormula()
    seq_formula.toString() == u'C42H53N20O23P3'

    for r in oligo:
        pass

    assert oligo_mod[1].isModified()

    charge = 2
    oligo_mod.getMonoWeight(pyopenms.NASequence.NASFragmentType.WIon, charge)
    oligo_mod.getFormula(pyopenms.NASequence.NASFragmentType.WIon, charge)

    # Regression for #6718: retain the modified terminal sugar after base loss;
    # only phosphorothioate bonds inside the fragment contribute sulfur.
    for sequence, expected in (
        ("[dA][dA*]", "C15H18N5O7P1"),
        ("[dA][Am]", "C16H20N5O8P1"),
        ("[dA*][Am]", "C16H20N5O7P1S1"),
    ):
        fragment = pyopenms.NASequence.fromString(sequence)
        formula = fragment.getFormula(pyopenms.NASequence.NASFragmentType.AminusB, 0)
        assert formula.toString() == expected
        assert fragment.getMonoWeight(pyopenms.NASequence.NASFragmentType.AminusB, 0) == formula.getMonoWeight()

    # Test __repr__ and __str__ methods
    # Test __repr__ method
    na_repr = pyopenms.NASequence.fromString("ACGU")
    repr_str = repr(na_repr)
    assert "NASequence(" in repr_str
    assert "sequence=" in repr_str
    assert "length=" in repr_str
    assert "mono_mass=" in repr_str
    
    # Test __str__ method returns the sequence string
    str_str = str(na_repr)
    assert str_str == "ACGU"

    # Test __len__ method
    assert len(na_repr) == 4



@report
def testExperimentalDesign():
    """
    @tests: ExperimentalDesign
     ExperimentalDesign.__init__
     ExperimentalDesign.getNumberOfSamples() == 8
     ExperimentalDesign.getNumberOfFractions() == 3
     ExperimentalDesign.getNumberOfLabels() == 4
     ExperimentalDesign.getNumberOfMSFiles() == 6
     ExperimentalDesign.getNumberOfFractionGroups() == 2
     ExperimentalDesign.getSample(1, 1) == 0
     ExperimentalDesign.getSample(2, 4) == 7
     ExperimentalDesign.isFractionated()
     ExperimentalDesign.sameNrOfMSFilesPerFraction()

     ExperimentalDesignFile.__init__
     ExperimentalDesignFile.load
     """
    f = pyopenms.ExperimentalDesignFile()
    fourplex_fractionated_design = pyopenms.ExperimentalDesign()
    ed_dirname = os.path.dirname(os.path.abspath(__file__))
    ed_filename = os.path.join(ed_dirname, "ExperimentalDesign_input_2.tsv").encode()
    fourplex_fractionated_design = pyopenms.ExperimentalDesignFile.load(ed_filename, False)
    assert fourplex_fractionated_design.getNumberOfSamples() == 8
    assert fourplex_fractionated_design.getNumberOfFractions() == 3
    assert fourplex_fractionated_design.getNumberOfLabels() == 4
    assert fourplex_fractionated_design.getNumberOfMSFiles() == 6
    assert fourplex_fractionated_design.getNumberOfFractionGroups() == 2
    assert fourplex_fractionated_design.getSample(1, 1) == 0
    assert fourplex_fractionated_design.getSample(2, 4) == 7
    assert fourplex_fractionated_design.isFractionated()
    assert fourplex_fractionated_design.sameNrOfMSFilesPerFraction()
 
@report
def testGNPSExport():
    cm = pyopenms.ConsensusMap()
    
    for mz, rt, ion, linked_groups in [(222.08, 62.0, "[M+H]+", ["1","2","3"]),
                                        (244.08, 62.0, "[M+Na]+", ["1","2"]),
                                        (204.08, 62.0, "[M-H-O]+", ["3"]),
                                        (294.1, 62.0, "[M+H]+", ["4","5"])]:
        f = pyopenms.ConsensusFeature()
        f.setMZ(mz)
        f.setRT(rt)
        f.setCharge(1)
        f.setQuality(2.0)
        f.setMetaValue("best ion", ion)
        f.setMetaValue("LinkedGroups", linked_groups)
        cm.push_back(f)
    cm.setUniqueIds()

    pyopenms.IonIdentityMolecularNetworking.annotateConsensusMap(cm)

    pyopenms.IonIdentityMolecularNetworking.writeSupplementaryPairTable(cm, "SupplementaryPairsTable.csv")

    with open("SupplementaryPairsTable.csv", "r") as f:
        assert f.read() == """ID1,ID2,EdgeType,Score,Annotation
1,2,MS1 annotation,1,[M+H]+ [M+Na]+ dm/z=22.0
1,3,MS1 annotation,1,[M+H]+ [M-H-O]+ dm/z=18.0
"""
    os.remove("SupplementaryPairsTable.csv")

    pyopenms.GNPSQuantificationFile().store(cm, "FeatureQuantificationTable.txt")
    with open("FeatureQuantificationTable.txt", "r") as f:
        assert f.read() == """#MAP	id	filename	label	size
#CONSENSUS	rt_cf	mz_cf	intensity_cf	charge_cf	width_cf	quality_cf	row ID	best ion	partners	annotation network number
CONSENSUS	62.0	222.080000000000013	0.0	1	0.0	2.0	1	[M+H]+	2;3	1
CONSENSUS	62.0	244.080000000000013	0.0	1	0.0	2.0	2	[M+Na]+	1	1
CONSENSUS	62.0	204.080000000000013	0.0	1	0.0	2.0	3	[M-H-O]+	1	1
CONSENSUS	62.0	294.100000000000023	0.0	1	0.0	2.0	4	[M+H]+		2
"""
    os.remove("FeatureQuantificationTable.txt")

    # add mandatory file descriptions
    file_descriptions = {}
    for i, filename in enumerate(["1.mzML", "2.mzML"]):
        file_description = pyopenms.ColumnHeader()
        file_description.filename = filename
        file_descriptions[i] = file_description
    cm.setColumnHeaders(file_descriptions)

    pyopenms.GNPSMetaValueFile().store(cm, "MetaValueTable.tsv")
    with open("MetaValueTable.tsv", "r") as f:
        assert f.read() == """	filename	ATTRIBUTE_MAPID
0	1.mzML	MAP0
1	2.mzML	MAP1
"""
    os.remove("MetaValueTable.tsv")
