"""Tests for scripts/summarize_landscape.py on a small graph and VCF."""
import contextlib
import gzip
import io
import math
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import summarize_landscape as sl  # noqa: E402
import pafkit  # noqa: E402

# nodes: 1 (10 bp, all), 2 (5 bp, REF only), 3 (7 bp, A and B), 4 (100 bp, B only), 5 (20 bp, Y only)
GFA = ("H\tVN:Z:1.1\nS\t1\t" + "A" * 10 + "\nS\t2\t" + "C" * 5 + "\nS\t3\t" + "G" * 7 + "\nS\t4\t" + "T" * 100 +
       "\nS\t5\t" + "A" * 20 + "\n" "W\tREF\t0\tc1\t0\t15\t>1>2\n" "W\tA\t0\ta1\t0\t17\t>1>3\n" "W\tB\t0\tb1\t0\t117\t>1>3>4\n"
       "W\tY\t0\ty1\t0\t30\t>1<5\n")
HEADER = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tY\n"
RECORDS = ["c1\t10\t.\tA\tA" + "C" * 60 + "\t60\t.\tLV=0\tGT\t1\t0\t.",          # complete insertion, carried by A
           "c1\t20\t.\t" + "G" * 80 + "\tG\t60\t.\tLV=0\tGT\t0\t1\t.",            # complete deletion, carried by B
           "c1\t30\t.\tAC\tT" + "G" * 70 + "\t60\t.\tLV=0\tGT\t1\t1\t.",           # partial insertion, both
           "c1\t40\t.\tA\tG\t60\t.\tLV=0\tGT\t1\t0\t.",                             # SNV: not an SV bubble
           "c1\t50\t.\tA\tA" + "C" * 60 + "\t60\t.\tLV=1\tGT\t1\t0\t.",            # nested: left out
           "c1\t60\t.\t" + "A" * 1_000_000 + "\tA\t60\t.\tLV=0\tGT\t0\t1\t."]      # large bubble: reported apart


class LandscapeTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.scratch = Path(self.tmp.name) / "scratch"
        self.run = self.scratch / "graph" / "GR_v1" / "all"
        (self.run / "out").mkdir(parents=True)
        (self.run / "variants").mkdir()
        (self.run / "seqfile.txt").write_text("REF\t/r\nA\t/a\nB\t/b\nY\t/y\n")
        with gzip.open(self.run / "out" / "all.full.gfa.gz", "wt") as fh:
            fh.write(GFA)
        with gzip.open(self.run / "variants" / "all.full.vcf.gz", "wt") as fh:
            fh.write(HEADER + "\n".join(RECORDS) + "\n")

    def tearDown(self):
        self.tmp.cleanup()

    def main(self, *extra):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = sl.main(["--scratch", str(self.scratch), "--stamp", "s1", "--exclude", "Y", "--min-called", "2"] + list(extra))
        return code, out.getvalue(), self.run / "landscape" / "s1"

    def test_composition_frequency_and_growth(self):
        code, out, d = self.main("--go")
        self.assertEqual(code, 0, out)
        comp = {r["genome"]: r for r in pafkit.read_table(d / "composition.tsv")}
        self.assertEqual((comp["REF"]["new_bp"], comp["A"]["new_bp"], comp["B"]["new_bp"], comp["Y"]["new_bp"]), ("15", "7", "100", "20"))
        self.assertEqual((comp["REF"]["private_bp"], comp["A"]["private_bp"], comp["B"]["private_bp"]), ("5", "0", "100"))
        self.assertEqual(comp["B"]["path_bp"], "117")
        freq = {r["genomes"]: r["bp"] for r in pafkit.read_table(d / "frequency.tsv")}
        self.assertEqual(freq, {"0": "20", "1": "105", "2": "7", "3": "10"})     # Y's node counts 0 genome-wide genomes
        growth = {r["genomes"]: int(r["expected_bp"]) for r in pafkit.read_table(d / "growth.tsv")}
        self.assertEqual(growth["3"], 122)                                        # all genome-wide sequence
        self.assertEqual(growth["1"], round(10 + 7 * 2 / 3 + 105 / 3))
        text = (d / "summary.md").read_text()
        self.assertIn("extra sequence: 127 bp = 846.67% relative to the reference, 89.44% of the graph", text)

    def test_sv_types_lengths_heatmap_and_large(self):
        code, out, d = self.main("--go")
        types = {r["type"]: r["alleles"] for r in pafkit.read_table(d / "sv_types.tsv")}
        self.assertEqual(types, {"complete_deletion": "1", "partial_deletion": "0", "partial_insertion": "1",
                                 "complete_insertion": "1", "substitution_inversion": "0"})
        lengths = {(r["log10_length_bin"], r["carriers"], r["type"]): r["alleles"] for r in pafkit.read_table(d / "sv_lengths.tsv")}
        self.assertEqual(lengths[(sl.length_bin(60), "1", "complete_insertion")], "1")
        self.assertEqual(lengths[(sl.length_bin(69), "2", "partial_insertion")], "1")
        heat = pafkit.read_table(d / "sv_heatmap.tsv")
        self.assertEqual([(r["pos"], r["A"], r["B"]) for r in heat], [("10", "60", "0"), ("20", "0", "-79"), ("30", "69", "69")])
        self.assertEqual(len(pafkit.read_table(d / "large_bubbles.tsv")), 1)

    def test_rules(self):
        self.assertEqual([sl.allele_type("A", "A" + "C" * 60), sl.allele_type("AC", "T" + "G" * 70), sl.allele_type("G" * 80, "G"),
                          sl.allele_type("ACGT" * 20, "TT"), sl.allele_type("A" * 60, "C" * 60)],
                         ["complete_insertion", "partial_insertion", "complete_deletion", "partial_deletion", "substitution_inversion"])
        self.assertEqual((sl.length_bin(60), sl.length_bin(-1000), sl.length_bin(0)), ("1.7", "3.0", "0"))

    def test_dry_run_and_no_overwrite(self):
        self.assertFalse(self.main()[2].exists())
        self.assertEqual(self.main("--go")[0], 0)
        with self.assertRaises(SystemExit):
            self.main("--go")


if __name__ == "__main__":
    unittest.main()
