"""Tests for scripts/species_windows.py (zip 027) on a small VCF where every outcome is known."""
import contextlib
import gzip
import importlib.util
import io
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import species_windows as sw  # noqa: E402
import pafkit  # noqa: E402

C = "NC_135167.1"
HEADER = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tMZ_A\tYH_B\tAS_C\tDT_D\tRC_E\tYH_LG10Y\n"


def rec(pos, sid, ref, alt, gts):
    return "\t".join([C, str(pos), sid, ref, alt, "60", ".", "LV=0", "GT"] + gts.split())


RECORDS = [rec(100, ">1>2", "A", "A" + "C" * 100, "0 1 1 0 0 ."),                         # insertion shared by YH and AS
           rec(200, ">2>3", "A", "A" + "G" * 100 + ",A" + "G" * 100 + "T", "0 1 0 2 0 ."),  # 100 and 101 bp: one SV by length
           rec(300, ">3>4", "A", "G", "0 0 0 1 0 ."),                                      # SNV in DT only
           rec(400, ">4>5", "C", "T", "1 1 1 1 1 ."),                                      # only the reference keeps REF: MZ
           rec(500, ">5>6", "AC", "A", "1 1 0 0 0 ."),                                     # indel shared by MZ and YH
           rec(600, ">6>7", "AC", "TG", "1 0 0 0 0 ."),                                    # MNP in MZ only
           rec(1_000_500, ">8>9", "AC", "A", "0 0 1 0 0 ."),                               # indel in AS only
           rec(1_000_600, ">9>10", "AC", "TG", "0 0 0 0 1 ."),                             # MNP in RC only
           rec(1_000_700, ">10>11", "A", "T", "1 . . . 1 .")]                              # 2 genomes called: left out
HAVE_MPL = importlib.util.find_spec("matplotlib") is not None


class SpeciesWindowsTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.scratch = Path(self.tmp.name) / "scratch"
        self.run = self.scratch / "graph" / "GR_v1" / "all"
        (self.run / "variants").mkdir(parents=True)
        (self.run / "seqfile.txt").write_text("".join("{}\t/x\n".format(s) for s in ("MZ_REF", "MZ_A", "YH_B", "AS_C", "DT_D", "RC_E", "YH_LG10Y")))
        with gzip.open(self.run / "variants" / "all.full.vcf.gz", "wt") as fh:
            fh.write(HEADER + "\n".join(RECORDS) + "\n")

    def tearDown(self):
        self.tmp.cleanup()

    def main(self, *extra):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = sw.main(["--scratch", str(self.scratch), "--stamp", "s1", "--min-called", "4", "--min-sv-sites", "1",
                            "--min-small-sites", "1"] + list(extra))
        return code, out.getvalue(), self.run / "species_windows" / "s1"

    def counts(self, d):
        with gzip.open(d / "windows.tsv.gz", "rt") as fh:
            header = fh.readline().rstrip("\n").split("\t")
            rows = [dict(zip(header, l.rstrip("\n").split("\t"))) for l in fh]
        return {(r["group"], r["kind"], r["start"]): (int(r["specific"]), int(r["sites"])) for r in rows}

    def test_groups_and_states_by_length(self):
        code, out, d = self.main("--go")
        self.assertEqual(code, 0, out)
        got = self.counts(d)
        self.assertEqual(got[("deep_benthic", "sv", "0")], (1, 2))    # shared by YH and AS, nobody else
        self.assertEqual(got[("benthic", "sv", "0")], (1, 2))
        self.assertNotIn(("YH", "sv", "0"), got)                       # the 100 and 101 bp insertions are one state: YH and DT share it
        self.assertEqual(got[("DT", "snv", "0")], (1, 2))
        self.assertEqual(got[("MZ", "snv", "0")], (1, 2))              # the reference's own state
        self.assertEqual((got[("AS", "indel", "0")], got[("AS", "indel", "1000000")]), ((0, 1), (1, 1)))
        self.assertEqual((got[("RC", "mnp", "0")], got[("RC", "mnp", "1000000")]), ((0, 1), (1, 1)))
        self.assertEqual(got[("MZ", "mnp", "0")], (1, 1))
        summary = {(r["group"], r["kind"]): r for r in pafkit.read_table(d / "summary.tsv")}
        self.assertEqual(summary[("DT", "snv")]["genome_share"], "0.50000")
        self.assertTrue((d / "regions.tsv").exists())
        if HAVE_MPL:
            self.assertTrue((d / "species_windows_deep_benthic.png").exists())

    def test_states_exactly(self):
        code, out, d = self.main("--go", "--sv-match", "exact")
        got = self.counts(d)
        self.assertEqual((got[("YH", "sv", "0")], got[("DT", "sv", "0")]), ((1, 2), (1, 2)))

    def test_statistics(self):
        self.assertEqual([round(q, 3) for q in sw.bh([0.01, 0.04, 0.03])], [0.03, 0.04, 0.04])
        rows = [(("c", i), 100, 10) for i in range(9)] + [(("c", 9), 100, 40)]
        share, phi, tested = sw.test_windows(rows, 0.05)
        self.assertAlmostEqual(share, 0.13)
        self.assertGreater(phi, 1)
        self.assertEqual([r[7] for r in tested], [""] * 9 + ["hot"])
        self.assertEqual(sw.specific_groups({"YH"}), ["YH"])
        self.assertEqual(sorted(sw.specific_groups({"YH", "AS"})), ["benthic", "deep_benthic"])
        self.assertEqual(sw.specific_groups({"YH", "DT"}), [])

    def test_dry_run(self):
        code, out, d = self.main()
        self.assertEqual(code, 0)
        self.assertIn("SV states matched by length", out)
        self.assertFalse(d.exists())


if __name__ == "__main__":
    unittest.main()
