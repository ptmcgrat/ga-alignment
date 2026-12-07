"""Tests for scripts/plot_genes.py (zip 027): the 50% and 95% spectra, counting the reference, and the figures."""
import contextlib
import gzip
import importlib.util
import io
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import plot_genes as pg  # noqa: E402
import pafkit  # noqa: E402

HAVE = all(importlib.util.find_spec(m) is not None for m in ("numpy", "matplotlib"))
CL = ("exon", "5UTR", "3UTR", "intron", "upstream", "downstream", "intergenic")


class PlotGenesTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.scratch = Path(self.tmp.name) / "scratch"
        self.run = self.scratch / "graph" / "GR_v1" / "all"
        (self.run / "genes" / "s0").mkdir(parents=True)
        (self.run / "conservation" / "s0").mkdir(parents=True)
        (self.run / "seqfile.txt").write_text("".join("{}\t/x\n".format(s) for s in ("MZ_REF", "MZ_A", "YH_B", "YH_LG10Y")))
        rows = [{"kind": k, "feature": c, "callable_bp": 10000, "sites": 5 + i, "expected_per_kbp": "1.0000"}
                for k in ("sv", "minigraph", "indel", "snv", "mnp") for i, c in enumerate(CL)]
        pafkit.write_tsv(self.run / "genes" / "s0" / "feature_density.tsv", list(rows[0]), rows)
        per = [{"genome": g, "genes": 3, "body_conserved": 2, "body_percent": "66.67", "genes_with_exons": 3, "exon_conserved": 3,
                "exon_percent": "100.00"} for g in ("MZ_REF", "MZ_A", "YH_B", "YH_LG10Y")]
        pafkit.write_tsv(self.run / "conservation" / "s0" / "per_genome.tsv", list(per[0]), per)
        with gzip.open(self.run / "conservation" / "s0" / "gene_conservation.tsv.gz", "wt") as fh:
            fh.write("gene\tname\tchrom\tstart\tend\tpart\tMZ_A\tMZ_REF\tYH_B\tYH_LG10Y\n"
                     "g1\tg1\tc1\t0\t10\tbody\t0.99000\t1.00000\t0.60000\t0.00000\n"
                     "g1\tg1\tc1\t0\t10\texon\t1.00000\t1.00000\t0.97000\t0.00000\n"
                     "g2\tg2\tc1\t20\t30\tbody\t0.40000\t1.00000\t0.10000\t0.99000\n"
                     "g2\tg2\tc1\t20\t30\texon\t0.55000\t1.00000\t0.20000\t0.99000\n")

    def tearDown(self):
        self.tmp.cleanup()

    def test_spectra_count_the_reference(self):
        path = self.run / "conservation" / "s0" / "gene_conservation.tsv.gz"
        self.assertEqual(pg.spectrum(path, "MZ_REF", ["MZ_A", "YH_B"], 0.5), {"body": {3: 1, 1: 1}, "exon": {3: 1, 2: 1}})
        self.assertEqual(pg.spectrum(path, "MZ_REF", ["MZ_A", "YH_B"], 0.95), {"body": {2: 1, 1: 1}, "exon": {3: 1, 1: 1}})

    @unittest.skipUnless(HAVE, "numpy and matplotlib not installed")
    def test_figures(self):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = pg.main(["--scratch", str(self.scratch), "--stamp", "s1", "--go"])
        self.assertEqual(code, 0)
        d = self.run / "paper_figures" / "s1"
        self.assertEqual(sorted(p.stem for p in d.glob("*.png")), ["fig6a_bars", "fig6a_ratio", "fig6b", "fig6c_50", "fig6c_95"])
        spec = {r["genomes"]: r["genes_body"] for r in pafkit.read_table(d / "spectrum_50.tsv")}
        self.assertEqual((spec["1"], spec["3"]), ("1", "1"))

    def test_dry_run_and_missing(self):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            self.assertEqual(pg.main(["--scratch", str(self.scratch), "--stamp", "s1"]), 0)
        self.assertFalse((self.run / "paper_figures").exists())
        (self.run / "genes" / "s0" / "feature_density.tsv").unlink()
        with self.assertRaises(SystemExit):
            pg.main(["--scratch", str(self.scratch)])


if __name__ == "__main__":
    unittest.main()
