"""Synthetic checks for paired.py (python3 -m unittest test_paired -v)."""
import gzip, json, os, subprocess, sys, tempfile, unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import paired

HEAD = "precursor_id\tproteins\tdiscriminant_score\trun_q_value\tdecoy\tsequence\tunmodified_sequence\tcharge\n"


def table(rows, d):
    p = os.path.join(d, "t.tsv.gz")
    with gzip.open(p, "wt") as f:
        f.write(HEAD)
        for i, (prot, s, q, dec, seq, z) in enumerate(rows):
            f.write(f"{i}\t{prot}\t{s}\t{q}\t{dec}\t{seq}\t{seq.replace('(UniMod:35)', '')}\t{z}\n")
    return p


class Paired(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()
        # Protein DB: target AAAAGAAK|CCCECCCR|DDDDFDDK, entrapment pieces with the same composition, same order.
        self.fa = os.path.join(self.d, "db.fasta")
        with open(self.fa, "w") as f:
            f.write(">sp|P1|X\nAAAAGAAKCCCECCCRDDDDFDDK\n>sp|P1_p_target|X_p_target\nAAGAAAAKCCECCCCRDDFDDDDK\n")
        self.adj = os.path.join(self.d, "pep.fasta")
        with open(self.adj, "w") as f:
            f.write(">sp|AAAAGAAK_target|a\nAAAAGAAK\n>sp|AAGAAAAK_p_target|a\nAAGAAAAK\n")
            f.write(">sp|CCCECCCR_target|b\nCCCECCCR\n>sp|CCECCCCR_p_target|b\nCCECCCCR\n")

    def test_protein_map_with_missed_cleavages(self):
        st = {}
        m = paired.pair_map("protein", self.fa, st)
        self.assertEqual(m["AAAAGAAK"], "AAGAAAAK")
        self.assertEqual(m["AAAAGAAKCCCECCCR"], "AAGAAAAKCCECCCCR")
        self.assertEqual(st["ambiguous_dropped"], 0)

    def test_adjacent_map(self):
        m = paired.pair_map("adjacent", self.adj)
        self.assertEqual(m, {"AAAAGAAK": "AAGAAAAK", "CCCECCCR": "CCECCCCR"})

    def test_composition_violation_rejected(self):
        bad = os.path.join(self.d, "bad.fasta")
        with open(bad, "w") as f:
            f.write(">sp|AAAAGAAK_target|a\nAAAAGAAK\n>sp|AAGAAAAR_p_target|a\nAAGAAAAR\n")
        with self.assertRaises(SystemExit):
            paired.pair_map("adjacent", bad)

    def test_estimators(self):
        T, E = "sp|P1|X", "P1_p_target"
        rows = [
            (T, 9.0, 0.001, "false", "AAAAGAAK", 2),          # target accepted
            (E, 8.0, 0.001, "false", "AAGAAAAK", 2),          # entrapment accepted, target accepted higher: +1
            (T, 5.0, 0.004, "false", "CCCECCCR", 2),          # target accepted, lower than its entrapment
            (E, 7.0, 0.002, "false", "CCECCCCR", 2),          # E > T >= s: +2 (counts 1 + 2)
            (T, 1.0, 0.5, "false", "DDDDFDDK", 2),            # target not accepted
            (E, 6.0, 0.003, "false", "DDFDDDDK", 2),          # E >= s > T: +1 +1
            (E, 6.5, 0.003, "false", "DDFDDDDK", 3),          # paired target absent at z=3: +1 +1
            (T, 4.0, 0.004, "false", "AAAAGAAKCCCECCCR", 3),  # target accepted, entrapment absent
            ("DECOY_x", 99.0, 0.0, "true", "KAAGAAAA", 2),    # decoys ignored
            (T, 3.0, 0.004, "false", "QQQQQQQK", 2),           # target outside the map
        ]
        out = paired.evaluate("protein", self.fa, table(rows, self.d), r=1.0)
        g = next(x for x in out["grid"] if x["alpha"] == 0.005)
        self.assertEqual((g["N_T"], g["N_E"]), (4, 4))
        self.assertEqual(g["E_ge_s_gt_T"], 2)
        self.assertEqual(g["E_gt_T_ge_s"], 1)
        self.assertEqual(g["E_paired_target_absent"], 1)
        self.assertAlmostEqual(g["lower"], 4 / 8)
        self.assertAlmostEqual(g["paired"], (4 + 2 + 2) / 8)
        self.assertAlmostEqual(g["combined"], 4 * 2 / 8)
        # At alpha 0.001 only the first target and entrapment: E below T, paired = lower.
        g = next(x for x in out["grid"] if x["alpha"] == 0.001)
        self.assertEqual((g["N_T"], g["N_E"], g["paired"]), (1, 1, 0.5))

    def test_modification_key(self):
        # An oxidised entrapment pairs with the oxidised target, not the unmodified one.
        T, E = "sp|P1|X", "P1_p_target"
        rows = [(T, 9.0, 0.001, "false", "AAAAGAAK", 2), (T, 1.0, 0.5, "false", "AAAAGAAK(UniMod:35)", 2),
                (E, 5.0, 0.001, "false", "AAGAAAAK(UniMod:35)", 2)]
        g = next(x for x in paired.evaluate("protein", self.fa, table(rows, self.d))["grid"] if x["alpha"] == 0.001)
        self.assertEqual(g["E_ge_s_gt_T"], 1)

    def test_cli(self):
        rows = [("sp|P1|X", 9.0, 0.001, "false", "AAAAGAAK", 2)]
        dest = os.path.join(self.d, "o.json")
        subprocess.run([sys.executable, os.path.join(HERE, "paired.py"), "adjacent", self.adj, table(rows, self.d), dest], check=True,
                       capture_output=True)
        self.assertEqual(json.load(open(dest))["grid"][0]["N_T"], 1)


if __name__ == "__main__":
    unittest.main()
