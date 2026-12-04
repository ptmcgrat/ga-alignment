"""Tests for scripts/summarize_landscape.py (zip 024) on a small SV graph and VCF."""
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


def rec(pos, sid, ref, alt, gts, lv="0", ps=None):
    info = "LV=" + lv + (";PS=" + ps if ps else "")
    return "\t".join([C, str(pos), sid, ref, alt, "60", ".", info, "GT"] + gts.split())


RECORDS = [rec(10, ">1>3", "A", "G", "1 0 0 1 ."),                                       # SNV leaf, the two deep benthics
           rec(20, ">3>5", "A", "A" + "C" * 60, "0 1 0 0 ."),                            # complete insertion, MZ_A
           rec(30, ">5>9", "T" + CORE + "C", "T" + CORE.translate(sl.COMP)[::-1] + "C", "1 0 0 1 ."),   # inversion
           rec(200, ">9>12", "ACGT" * 20, "TT", "1 1 1 1 ."),                            # partial deletion; a parent
           rec(205, ">10>11", "C", "T", "1 0 0 0 .", lv="1", ps=">9>12"),               # SNV nested inside it: a leaf
           rec(1000, ">20>30", "A" * 1_000_000, "A", "0 1 1 1 ."),                       # 1 Mb: counted through its child
           rec(1005, ">21>22", "A", "A" + "G" * 70, "0 0 1 1 .", lv="1", ps=">20>30"),  # complete insertion inside it
           rec(1_001_500, ">40>41", "AC", "A", "0 1 1 0 ."),                             # indel
           rec(1_001_600, ">41>42", "AC", "TG", "0 0 1 0 ."),                            # MNP
           rec(1_001_700, ">42>43", "A", "A" + "G" * 70, ". . 1 0 .")]                  # called in 2 of 4: left out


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
        self.assertEqual([(r["genome"], r["rank"], r["bp"], r["percent"]) for r in self.table(d, "composition.tsv")],
                         [("MZ_REF", "0", "150", "75.000"), ("MZ_A", "1", "20", "10.000"), ("YH_C", "3", "30", "15.000")])

    def test_units_leaves_and_the_large_record(self):
        code, out, d = self.main("--go")
        self.assertEqual({r["class"]: r["alleles"] for r in self.table(d, "sv_types.tsv")},
                         {"complete_deletion": "0", "partial_deletion": "1", "partial_insertion": "0", "complete_insertion": "2", "inversion": "1"})
        self.assertIn("SV units: 4; leaves with SNVs, indels or MNPs: 4; records of 1 Mb or more, counted through their children: 1",
                      (d / "summary.md").read_text())
        g = {r["genome"]: r for r in self.table(d, "genomes.tsv")}
        self.assertEqual((g["AS_D"]["called_units"], g["AS_D"]["called_leaves"], g["AS_D"]["snv"], g["AS_D"]["inversion"]), ("4", "4", "2", "1"))
        self.assertEqual((g["MZ_B"]["complete_insertion"], g["MZ_B"]["indel"], g["MZ_B"]["mnp"], g["MZ_B"]["partial_deletion"]), ("1", "1", "1", "1"))
        spectrum = {(r["kind"], r["carriers"]): r["alleles"] for r in self.table(d, "spectrum.tsv")}
        self.assertEqual(spectrum, {("snv", "1"): "1", ("snv", "2"): "1", ("sv", "1"): "1", ("sv", "2"): "2", ("sv", "4"): "1",
                                    ("indel", "2"): "1", ("mnp", "1"): "1"})
        self.assertEqual([(r["pos"], r["carriers"]) for r in self.table(d, "sv_heatmap.tsv")], [("20", "1"), ("30", "2"), ("200", "4"), ("1005", "2")])
        windows = {(r["window_mb"], r["kind"]): r["sites"] for r in self.table(d, "windows.tsv")}
        self.assertEqual(windows, {("0", "sv"): "4", ("0", "snv"): "2", ("1", "indel"): "1", ("1", "mnp"): "1"})

    def test_groups_and_pairs(self):
        code, out, d = self.main("--go")
        groups = {(r["level"], r["group"], r["status"], r["kind"]): r["alleles"] for r in self.table(d, "groups.tsv")}
        self.assertEqual(groups[("ecogroup", "deep_benthic", "fixed", "sv")], "1")       # the inversion
        self.assertEqual(groups[("ecogroup", "deep_benthic", "fixed", "snv")], "1")
        self.assertEqual(groups[("ecogroup", "deep_benthic", "private", "snv")], "1")    # the nested SNV, AS_D only
        self.assertEqual(groups[("species", "MZ", "fixed", "sv")], "1")                   # the reference allele at the inversion
        self.assertEqual(groups[("species", "MZ", "private", "sv")], "2")
        pairs = self.table(d, "groups_pairs.tsv")
        self.assertEqual([(r["species"], r["pairs"], r["mean_fixed_per_pair"], r["mean_private_per_pair"]) for r in pairs], [("MZ", "3", "1.0", "1.3")])
        with gzip.open(d / "sv_sites.tsv.gz", "rt") as fh:
            lines = fh.read().splitlines()
        self.assertEqual((lines[0], len(lines)), ("#genomes\tMZ_REF,AS_D,MZ_A,MZ_B,YH_C", 6))
        self.assertEqual(lines[2], C + "\t20\t0,0,1,0,0")
        with gzip.open(d / "snv_sites.tsv.gz", "rt") as fh:
            self.assertEqual(len(fh.read().splitlines()), 4)

    def test_sites_table(self):
        code, out, d = self.main("--go")
        with gzip.open(d / "sites.tsv.gz", "rt") as fh:
            lines = fh.read().splitlines()
        self.assertTrue(lines[0].startswith("#sites"))
        self.assertEqual(lines[1], "chrom\tstart\tend\tkinds")
        self.assertEqual([tuple(x.split("\t")[1:]) for x in lines[2:]],
                         [("9", "10", "snv"), ("19", "20", "sv"), ("29", "112", "sv"), ("199", "279", "sv"), ("204", "205", "snv"),
                          ("1004", "1005", "sv"), ("1001499", "1001501", "indel"), ("1001599", "1001601", "mnp")])
        self.assertEqual([p.name for p in (self.run / "landscape").iterdir()], ["s1"])     # no temporary file left behind

    def test_rules(self):
        self.assertEqual([sl.allele_class("A", "A" + "C" * 60), sl.allele_class("AC", "T" + "G" * 70), sl.allele_class("G" * 80, "G"),
                          sl.allele_class("ACGT" * 20, "TT"), sl.allele_class("T" + CORE + "C", "T" + CORE.translate(sl.COMP)[::-1] + "C"),
                          sl.allele_class("A" * 60, "C" * 60), sl.allele_class("AC", "TG"), sl.allele_class("AC", "A"), sl.allele_class("A", "G")],
                         ["complete_insertion", "partial_insertion", "complete_deletion", "partial_deletion", "inversion", "mnp", "mnp", "indel", "snv"])

    def test_dry_run_and_no_overwrite(self):
        self.assertFalse(self.main()[2].exists())
        self.assertEqual(self.main("--go")[0], 0)
        with self.assertRaises(SystemExit):
            self.main("--go")


if __name__ == "__main__":
    unittest.main()
