"""Tests for scripts/summarize_landscape.py (rewritten 2026-12-02) on a small SV graph and VCF."""
import contextlib
import gzip
import io
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import summarize_landscape as sl  # noqa: E402
import pafkit  # noqa: E402

C = "NC_135167.1"
CORE = "GATTACACCGGTTAAGGCCTTAACCGG" * 3
SVGFA = ("S\ts1\t" + "A" * 100 + "\tLN:i:100\tSN:Z:MZ_REF#0#c1\tSO:i:0\tSR:i:0\n"
         "S\ts2\t" + "C" * 20 + "\tLN:i:20\tSN:Z:MZ_A#0#a1\tSO:i:5\tSR:i:1\n"
         "S\ts3\t" + "G" * 30 + "\tLN:i:30\tSN:Z:YH_C#0#y1\tSO:i:9\tSR:i:3\n"
         "S\ts4\t" + "T" * 50 + "\tLN:i:50\tSN:Z:MZ_REF#0#c1\tSO:i:100\tSR:i:0\nL\ts1\t+\ts4\t+\t0M\n")
HEADER = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tAS_D\tMZ_A\tMZ_B\tYH_C\tYH_LG10Y\n"
REC = lambda pos, ref, alt, gts, lv="0": "\t".join([C, str(pos), ".", ref, alt, "60", ".", "LV=" + lv, "GT"] + gts.split())
RECORDS = [REC(10, "A", "G", "1 0 0 1 ."),                                                  # SNV, the two deep benthics
           REC(20, "A", "A" + "C" * 60, "0 1 0 0 ."),                                       # complete insertion, MZ_A only
           REC(30, "T" + CORE + "C", "T" + CORE.translate(sl.COMP)[::-1] + "C", "1 0 0 1 ."),  # inversion, deep benthics
           REC(40, "ACGT" * 20, "TT", "1 1 1 1 ."),                                         # partial deletion, all but the reference
           REC(50, "A", "A" + "C" * 60, "0 1 0 0 .", lv="1"),                               # nested: left out
           REC(60, "A" * 1_000_000, "A", "0 1 1 1 ."),                                      # 1 Mb: left out
           REC(70, "AC", "TG", "0 1 1 0 ."),                                                # small, MZ_A and MZ_B
           REC(80, "A", "A" + "G" * 70, ". . 1 0 .")]                                       # called in 2 of 4: left out


class Fixture(unittest.TestCase):
    """The small graph and VCF, without tests (shared with test_plot_landscape.py)."""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.scratch = Path(self.tmp.name) / "scratch"
        self.run = self.scratch / "graph" / "GR_v1" / "all"
        (self.run / "out").mkdir(parents=True)
        (self.run / "variants").mkdir()
        (self.run / "seqfile.txt").write_text("".join("{}\t/x\n".format(s) for s in ("MZ_REF", "MZ_A", "MZ_B", "YH_C", "AS_D", "YH_LG10Y")))
        with gzip.open(self.run / "out" / "all.sv.unzipped.gfa.gz", "wt") as fh:
            fh.write(SVGFA)
        with gzip.open(self.run / "variants" / "all.full.vcf.gz", "wt") as fh:
            fh.write(HEADER + "\n".join(RECORDS) + "\n")

    def tearDown(self):
        self.tmp.cleanup()

    def main(self, *extra):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = sl.main(["--scratch", str(self.scratch), "--stamp", "s1", "--min-called", "3"] + list(extra))
        return code, out.getvalue(), self.run / "landscape" / "s1"

    def table(self, d, name):
        return pafkit.read_table(d / name)


class LandscapeTest(Fixture):
    def test_composition_from_the_sv_graph(self):
        code, out, d = self.main("--go")
        self.assertEqual(code, 0, out)
        self.assertEqual([(r["genome"], r["rank"], r["segments"], r["bp"], r["percent"]) for r in self.table(d, "composition.tsv")],
                         [("MZ_REF", "0", "2", "150", "75.000"), ("MZ_A", "1", "1", "20", "10.000"), ("YH_C", "3", "1", "30", "15.000")])
        self.assertIn("extra 50 bp = 33.33% relative to the reference", (d / "summary.md").read_text())

    def test_classes_genomes_spectrum_heatmap_windows(self):
        code, out, d = self.main("--go")
        self.assertEqual({r["class"]: r["alleles"] for r in self.table(d, "sv_types.tsv")},
                         {"complete_deletion": "0", "partial_deletion": "1", "partial_insertion": "0", "complete_insertion": "1", "inversion": "1"})
        g = {r["genome"]: r for r in self.table(d, "genomes.tsv")}
        self.assertEqual((g["AS_D"]["called"], g["AS_D"]["snv"], g["AS_D"]["inversion"], g["AS_D"]["partial_deletion"]), ("5", "1", "1", "1"))
        self.assertEqual((g["MZ_A"]["complete_insertion"], g["MZ_A"]["small"]), ("1", "1"))
        spectrum = {(r["kind"], r["carriers"]): r["alleles"] for r in self.table(d, "spectrum.tsv")}
        self.assertEqual(spectrum, {("snv", "2"): "1", ("sv", "1"): "1", ("sv", "2"): "1", ("sv", "4"): "1", ("small", "2"): "1"})
        self.assertEqual([(r["pos"], r["carriers"]) for r in self.table(d, "sv_heatmap.tsv")], [("20", "1"), ("30", "2"), ("40", "4")])
        self.assertEqual({r["kind"]: r["sites"] for r in self.table(d, "windows.tsv")}, {"small": "1", "snv": "1", "sv": "3"})
        self.assertIn("sites: 5 top-level records counted; 1 of 1 Mb or more left out", (d / "summary.md").read_text())
        with gzip.open(d / "sv_presence.tsv.gz", "rt") as fh:
            self.assertEqual(fh.readline().strip(), "#genomes\tAS_D,MZ_A,MZ_B,YH_C")

    def test_group_specific_alleles(self):
        code, out, d = self.main("--go")
        groups = {(r["level"], r["group"], r["status"], r["kind"]): r["alleles"] for r in self.table(d, "groups.tsv")}
        self.assertEqual(groups[("ecogroup", "deep_benthic", "fixed", "snv")], "1")
        self.assertEqual(groups[("ecogroup", "deep_benthic", "fixed", "sv")], "1")      # the inversion
        self.assertEqual(groups[("subradiation", "benthic", "fixed", "sv")], "1")
        self.assertEqual(groups[("species", "MZ", "fixed", "snv")], "1")                 # the reference allele, MZ only
        self.assertEqual(groups[("species", "MZ", "private", "sv")], "2")                # MZ_A's insertion; the reference's own allele
        self.assertEqual(groups[("species", "MZ", "private", "small")], "1")
        self.assertNotIn(("species", "YH", "fixed", "snv"), groups)                      # AS_D shares it

    def test_rules(self):
        self.assertEqual([sl.allele_class("A", "A" + "C" * 60), sl.allele_class("AC", "T" + "G" * 70), sl.allele_class("G" * 80, "G"),
                          sl.allele_class("ACGT" * 20, "TT"), sl.allele_class("T" + CORE + "C", "T" + CORE.translate(sl.COMP)[::-1] + "C"),
                          sl.allele_class("A" * 60, "C" * 60), sl.allele_class("AC", "TG"), sl.allele_class("A", "G")],
                         ["complete_insertion", "partial_insertion", "complete_deletion", "partial_deletion", "inversion", "small", "small", "snv"])

    def test_dry_run_and_no_overwrite(self):
        self.assertFalse(self.main()[2].exists())
        self.assertEqual(self.main("--go")[0], 0)
        with self.assertRaises(SystemExit):
            self.main("--go")


if __name__ == "__main__":
    unittest.main()
