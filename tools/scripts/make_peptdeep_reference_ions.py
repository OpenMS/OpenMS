#!/usr/bin/env python3
"""Write peptdeep's own fragment ion lists for a set of (phospho)peptides, the reference against which
PeptDeepInference_test checks PeptDeepMS2Inference::predictSpectra() (modloss on): the same ions, m/z and
relative intensities as peptdeep reports them.

peptdeep (AlphaPeptDeep, PyTorch) predicts with its pretrained 'generic' models, the ones
export_peptdeep_models_to_onnx.py exports to the ONNX models OpenMS uses, without masking the modloss
channels (mask_modloss=False). Its fragment tables are reduced to the ions it reports: m/z > 0 (it sets the
m/z of fragment charges above the precursor charge and of losses a fragment does not have to 0) and
intensity > 0. Intensities are relative to the most intense reported ion of the precursor; ions down to
MIN_INTENSITY are written, below the 0.01 the test decodes with, so that an ion near the threshold does not
make the comparison depend on the last digits.

Output (tab-separated): peptide (OpenMS notation), charge, nce, instrument, type (b/y), ordinal,
fragment_charge, loss (H3PO4 or empty), mz, intensity (relative).

Requires peptdeep (tested with 1.5.1, alphabase 1.11, torch 2.15 CPU); the models are downloaded by peptdeep.
Usage: make_peptdeep_reference_ions.py <output .tsv>
"""

import sys

import pandas as pd
from peptdeep.pretrained_models import ModelManager

MIN_INTENSITY = 0.001
CHANNELS = ["b_z1", "b_z2", "y_z1", "y_z2", "b_modloss_z1", "b_modloss_z2", "y_modloss_z1", "y_modloss_z2"]
INSTRUMENTS = ["QE", "Lumos", "timsTOF", "SciexTOF", "ThermoTOF"]
NCES = [25.0, 30.0, 35.0]

# OpenMS notation; each at precursor charges 1 to 4 (singly charged at QE, as are most of the charge 1 precursors
# below, see instrument_of()). Phospho on S, T and Y, several sites, oxidised M and carbamidomethylated C next to
# them, and peptides with a phospho site near either terminus.
PEPTIDES = [
    "PEPS(Phospho)TIDEK",
    "AGHS(Phospho)EWQK",
    "S(Phospho)PEPTIDER",
    "LGEHNIDVLEGNEQFINAAKS(Phospho)K",
    "TPS(Phospho)PKEEDEEPESPPEK",
    "RLS(Phospho)SLRASTSK",
    "VLT(Phospho)PTQVK",
    "DLYDDDDKDRT(Phospho)PK",
    "IGEGTY(Phospho)GVVYK",
    "ESEDKPEIEDVGS(Phospho)DEEEEK",
    "GDNITLLQSVS(Phospho)N",
    "HIQS(Phospho)NLDFSPVNSASSEENVK",
    "SLS(Phospho)T(Phospho)SAEK",
    "AAPEAS(Phospho)SPPASPLQHLLPGK",
    "M(Oxidation)PS(Phospho)LTEAEK",
    "NC(Carbamidomethyl)S(Phospho)PEAMEK",
    "ELSEY(Phospho)ESR",
    "S(Phospho)DNEEENGNNEK",
    "KLS(Phospho)M(Oxidation)PSNC(Carbamidomethyl)TR",
    "TEDGGWEY(Phospho)SDTEK",
    # unmodified, with most of the predicted b/y intensity in the charge 2 channels (at QE-like instruments), which
    # peptdeep leaves out for singly charged precursors
    "QYDGRPLEEGIAR",
    "IFAMDGPKPASYLSVSFC(Carbamidomethyl)NR",
    "EGDPNLGVIAETLTEHGTR",
]

MOD_NAMES = {"Phospho": "Phospho@{aa}", "Oxidation": "Oxidation@M", "Carbamidomethyl": "Carbamidomethyl@C"}


def instrument_of(k, charge):
    """QE for most singly charged precursors (where peptdeep's masking of the charge 2 channels matters most), the
    instrument classes in turn otherwise"""
    if charge == 1 and k % 3 != 0:
        return "QE"
    return INSTRUMENTS[k % len(INSTRUMENTS)]


def to_alphabase(peptide):
    """OpenMS notation -> (sequence, mods, mod_sites) of alphabase"""
    seq, mods, sites, i = "", [], [], 0
    while i < len(peptide):
        aa = peptide[i]
        i += 1
        seq += aa
        if i < len(peptide) and peptide[i] == "(":
            end = peptide.index(")", i)
            name = peptide[i + 1:end]
            mods.append(MOD_NAMES[name].format(aa=aa))
            sites.append(str(len(seq)))
            i = end + 1
    return seq, ";".join(mods), ";".join(sites)


def main(out):
    rows = []
    for p, peptide in enumerate(PEPTIDES):
        seq, mods, sites = to_alphabase(peptide)
        for charge in (1, 2, 3, 4):
            k = 4 * p + charge
            rows.append(dict(peptide=peptide, sequence=seq, mods=mods, mod_sites=sites, charge=charge,
                             nce=NCES[k % len(NCES)], instrument=instrument_of(k, charge)))
    df = pd.DataFrame(rows)
    df["nAA"] = df.sequence.str.len()

    models = ModelManager(mask_modloss=False, device="cpu")
    models.load_installed_models("generic")
    key = ["sequence", "mods", "mod_sites", "charge", "nce", "instrument"]
    result = models.predict_all(df[key + ["nAA"]].copy(), predict_items=["ms2"], multiprocessing=False)
    precursors = {tuple(r[c] for c in key): r for r in result["precursor_df"].to_dict("records")}
    mz_df, intensity_df = result["fragment_mz_df"], result["fragment_intensity_df"]

    out_rows = []
    for r in rows:
        prec = precursors[tuple(r[c] for c in key)]
        n, start, stop = int(prec["nAA"]), int(prec["frag_start_idx"]), int(prec["frag_stop_idx"])
        ions = []
        for channel in CHANNELS:
            mz, intensity = mz_df[channel].values[start:stop], intensity_df[channel].values[start:stop]
            for row in range(stop - start):
                if mz[row] > 0 and intensity[row] > 0:
                    ordinal = row + 1 if channel[0] == "b" else n - 1 - row
                    ions.append((channel[0], ordinal, int(channel[-1]), "H3PO4" if "modloss" in channel else "",
                                 float(mz[row]), float(intensity[row])))
        top = max((ion[5] for ion in ions), default=0.0)
        for ion in sorted(ions, key=lambda ion: (ion[0], ion[1], ion[2], ion[3])):
            relative = ion[5] / top
            if relative >= MIN_INTENSITY:
                out_rows.append((r["peptide"], r["charge"], r["nce"], r["instrument"]) + ion[:5] + (relative,))

    with open(out, "w", encoding="utf-8") as f:
        f.write("# peptdeep %s, alphabase %s: generic models, mask_modloss=False; tools/scripts/%s\n"
                % (__import__("peptdeep").__version__, __import__("alphabase").__version__, __file__.split("/")[-1]))
        f.write("peptide\tcharge\tnce\tinstrument\ttype\tordinal\tfragment_charge\tloss\tmz\tintensity\n")
        for row in out_rows:
            f.write("%s\t%d\t%g\t%s\t%s\t%d\t%d\t%s\t%.5f\t%.6f\n" % row)


if __name__ == "__main__":
    main(sys.argv[1])
