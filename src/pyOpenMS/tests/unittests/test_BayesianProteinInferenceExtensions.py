"""Tests for the optional Epifany model extensions: unobserved peptides, exact inference,
parameter choice by marginal likelihood, and posterior-based protein q-values.

Run directly:
    PYTHONPATH=OpenMS-build/pyOpenMS python3 -m pytest src/pyOpenMS/tests/unittests/test_BayesianProteinInferenceExtensions.py

Run from /tmp to avoid path shadowing between the source and the build pyopenms/.
"""

import math

import pytest

import pyopenms as oms

BPIA = oms.BayesianProteinInferenceAlgorithm


def _data(intensities=None):
    """P1 has a unique and a shared peptide, P2 only the shared one, P3 a unique one. ``intensities``: precursor
    intensity per peptide sequence."""
    prot = oms.ProteinIdentification()
    prot.setIdentifier("run")
    hits = []
    for acc in ("P1", "P2", "P3"):
        ph = oms.ProteinHit()
        ph.setAccession(acc)
        ph.setMetaValue("target_decoy", "target")
        hits.append(ph)
    prot.setHits(hits)
    peptides = oms.PeptideIdentificationList()
    for seq, prob, accs in (("PEPTIDEA", 0.9, ["P1"]), ("PEPTIDEB", 0.6, ["P1", "P2"]), ("PEPTIDEC", 0.8, ["P3"])):
        hit = oms.PeptideHit()
        hit.setSequence(oms.AASequence.fromString(seq))
        hit.setCharge(2)
        hit.setScore(prob)
        hit.setMetaValue("target_decoy", "target")
        evidences = []
        for acc in accs:
            ev = oms.PeptideEvidence()
            ev.setProteinAccession(acc)
            evidences.append(ev)
        hit.setPeptideEvidences(evidences)
        pid = oms.PeptideIdentification()
        pid.setIdentifier("run")
        pid.setScoreType("Posterior Probability")
        pid.setHigherScoreBetter(True)
        pid.setHits([hit])
        if intensities and seq in intensities:
            pid.setMetaValue(BPIA.PRECURSOR_INTENSITY, intensities[seq])
        peptides.push_back(pid)
    return [prot], peptides


def _infer(tweak=None, theoretical=None):
    bpia = BPIA()
    p = bpia.getParameters()
    p.setValue("update_PSM_probabilities", "false")
    p.setValue("model_parameters:pep_emission", 0.7)
    p.setValue("model_parameters:pep_spurious_emission", 0.05)
    p.setValue("model_parameters:prot_prior", 0.4)
    if tweak:
        tweak(p)
    bpia.setParameters(p)
    if theoretical is not None:
        bpia.setTheoreticalPeptides(theoretical)
    prots, peps = _data()
    prots = bpia.inferPosteriorProbabilities(prots, peps, False)
    return {h.getAccession(): h.getScore() for h in prots[0].getHits()}, bpia


def test_computeTheoreticalPeptides():
    # trypsin: MK | APEPTIDER | AAAK | LLLLLLK; MK is too short
    result = BPIA.computeTheoreticalPeptides([("P1", "MKAPEPTIDERAAAKLLLLLLK")], "Trypsin", 4, 40, 0.5)
    peptides = dict(result["P1"])
    assert peptides == pytest.approx({"APEPTLDER": 0.5, "AAAK": 0.5, "LLLLLLK": 0.5})

    learned = BPIA.computeTheoreticalPeptides([("P1", "MKAPEPTIDERAAAKLLLLLLK")], "Trypsin", 4, 40, 0.5,
                                              [["APEPTIDERAAAK"], ["AAAK"]], 1.0)
    peptides = dict(learned["P1"])
    # only runs in which another peptide of the protein was observed count (n/m: 1/2, 1/1, 0/2); shrunk towards the
    # pooled fraction f = 2/5 and scaled to the typical value 0.5
    f = 2 / 5
    assert peptides["APEPTLDER"] == pytest.approx((1 + f) / 3 * 0.5 / f)
    assert peptides["AAAK"] == pytest.approx((1 + f) / 2 * 0.5 / f)
    assert peptides["LLLLLLK"] == pytest.approx((0 + f) / 3 * 0.5 / f)

    # a shared peptide (AAAK, also in P2) does not count as evidence for P1 in a run; P2 has no other unique peptide
    # than GGGGGK, so any of its peptides counts for that one. n/m: P1 0/0, 1/1, 0/1; P2 GGGGGK 0/2; f = 1/4
    shared = BPIA.computeTheoreticalPeptides([("P1", "MKAPEPTIDERAAAKLLLLLLK"), ("P2", "GGGGGKAAAK")], "Trypsin", 4,
                                             40, 0.5, [["APEPTIDERAAAK"], ["AAAK"]], 1.0)
    g = 1 / 4
    assert dict(shared["P1"]) == pytest.approx({"APEPTLDER": 0.5, "AAAK": 1.0, "LLLLLLK": g / 2 * 0.5 / g})
    assert dict(shared["P2"]) == pytest.approx({"GGGGGK": g / 3 * 0.5 / g, "AAAK": 0.5})


def test_unobserved_peptides_lower_posteriors():
    exact = lambda p: p.setValue("exact_inference:max_proteins", 8)
    without, _ = _infer(exact)
    # TLDEA (I/L) is part of the observed PEPTIDEA; MISSINGK is not observed
    theoretical = {"P1": [("TLDEA", 0.9), ("MASSAGEK", 0.8)], "P2": [], "P3": []}
    with_missing, _ = _infer(exact, theoretical)
    assert with_missing["P1"] < without["P1"]
    assert with_missing["P3"] == pytest.approx(without["P3"])
    # only the unobserved peptide counts: the same as giving just that one
    only_missing, _ = _infer(exact, {"P1": [("MASSAGEK", 0.8)], "P2": [], "P3": []})
    assert with_missing["P1"] == pytest.approx(only_missing["P1"], abs=1e-12)


def test_intensity_calibration():
    # Reference run: R1 shows all 4 peptides at 1e8, R2 FFFK and GGGK (one PSM with a missed cleavage) at 1e6, so the
    # observed fraction is 0.5 at log10 intensity 6 and 1 at 8 (two bins), pooled 0.75: scale 2/3 up to 6 (also for
    # proteins without intensity), 4/3 from 8
    theoretical = {"R1": [("AAAK", 0.5), ("CCCK", 0.5), ("DDDK", 0.5), ("EEEK", 0.5)],
                   "R2": [("FFFK", 0.5), ("GGGK", 0.5), ("HHHK", 0.5), ("MMMK", 0.5)],
                   "P1": [("MASSAGEK", 0.5)], "P2": [], "P3": [("OTHERK", 0.5)]}
    reference = [[("AAAK", 1e8), ("CCCK", 1e8), ("DDDK", 1e8), ("EEEK", 1e8), ("FFFKGGGK", 1e6)]]
    scale = {"R1": 2 / 3, "R2": 2 / 3, "P1": 4 / 3, "P2": 2 / 3, "P3": 2 / 3}  # P1: PEPTIDEA at 1e8

    def run(theo, calibrate):
        bpia = BPIA()
        p = bpia.getParameters()
        p.setValue("update_PSM_probabilities", "false")
        p.setValue("model_parameters:pep_emission", 0.7)
        p.setValue("model_parameters:pep_spurious_emission", 0.05)
        p.setValue("model_parameters:prot_prior", 0.4)
        p.setValue("exact_inference:max_proteins", 8)
        bpia.setParameters(p)
        bpia.setTheoreticalPeptides(theo)
        if calibrate:
            bpia.setIntensityCalibration(reference, "Trypsin", 2)
        prots, peps = _data({"PEPTIDEA": 1e8})
        prots = bpia.inferPosteriorProbabilities(prots, peps, False)
        return {h.getAccession(): h.getScore() for h in prots[0].getHits()}

    calibrated = run(theoretical, True)
    by_hand = run({acc: [(seq, d * scale[acc]) for seq, d in peps] for acc, peps in theoretical.items()}, False)
    plain = run(theoretical, False)
    for acc in by_hand:
        assert calibrated[acc] == pytest.approx(by_hand[acc], abs=1e-12)
    assert calibrated["P1"] < plain["P1"]  # abundant: more penalty for its unobserved peptide
    assert calibrated["P3"] > plain["P3"]  # without intensity: less


def test_exact_inference_and_undamped_trees_agree():
    exact, _ = _infer(lambda p: p.setValue("exact_inference:max_proteins", 8))
    undamped, _ = _infer(lambda p: p.setValue("exact_inference:undamped_trees", "true"))
    for acc in exact:
        assert undamped[acc] == pytest.approx(exact[acc], abs=1e-6)


def test_marginal_likelihood_grid_search():
    def ml(p):
        p.setValue("model_parameters:prot_prior", -1.0)
        p.setValue("param_optimize:objective", "marginal_likelihood")
    _, bpia = _infer(ml)
    assert bpia.getParameters().getValue("model_parameters:prot_prior") in (0.2, 0.5, 0.7)


def test_applyEstimated_on_a_run():
    prot = oms.ProteinIdentification()
    prot.setScoreType("Posterior Probability")
    prot.setHigherScoreBetter(True)
    hits = []
    for acc, score, decoy in (("P1", 0.99, False), ("DECOY_X", 0.8, True), ("P2", 0.5, False)):
        ph = oms.ProteinHit()
        ph.setAccession(acc)
        ph.setScore(score)
        ph.setMetaValue("target_decoy", "decoy" if decoy else "target")
        hits.append(ph)
    prot.setHits(hits)
    oms.FalseDiscoveryRate().applyEstimated(prot, False)
    assert prot.getScoreType() == "q-value"
    q = {h.getAccession(): h.getScore() for h in prot.getHits()}
    # decoys are dropped by default; q = mean PEP of the accepted targets
    assert set(q) == {"P1", "P2"}
    assert q["P1"] == pytest.approx(0.01)
    assert q["P2"] == pytest.approx((0.01 + 0.5) / 2)


def test_pep_prior_from_data():
    # pep_prior = 1 - mean probability of the best PSM per spectrum over the target ones (input, before the cutoff);
    # the same as giving that value
    estimated, bpia = _infer(lambda p: p.setValue("model_parameters:pep_prior_from_data", "true"))
    c = float(bpia.getParameters().getValue("model_parameters:pep_prior"))
    prots, peps = _data()
    probs = [pid.getHits()[0].getScore() for pid in peps
             if not pid.getHits()[0].metaValueExists("target_decoy") or pid.getHits()[0].getMetaValue("target_decoy") != "decoy"]
    assert c == pytest.approx(1 - sum(probs) / len(probs))
    given, _ = _infer(lambda p: p.setValue("model_parameters:pep_prior", c))
    assert estimated == pytest.approx(given)
