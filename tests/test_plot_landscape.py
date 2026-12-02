"""Tests for scripts/plot_landscape.py on small tables (skipped where matplotlib is not installed)."""
import contextlib
import importlib.util
import io
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import plot_landscape as pl  # noqa: E402
import pafkit  # noqa: E402

HAVE_MPL = importlib.util.find_spec("matplotlib") is not None and importlib.util.find_spec("numpy") is not None


def write_tables(d):
    d.mkdir(parents=True)
    pafkit.write_tsv(d / "composition.tsv", ["genome", "order", "path_bp", "new_bp", "new_nodes", "private_bp", "private_nodes"],
                     [{"genome": g, "order": i + 1, "path_bp": 100, "new_bp": n, "new_nodes": 1, "private_bp": p, "private_nodes": 1}
                      for i, (g, n, p) in enumerate([("REF", 900_000_000, 5), ("A", 30_000_000, 10_000_000), ("B", 20_000_000, 5_000_000)])])
    pafkit.write_tsv(d / "frequency.tsv", ["genomes", "bp", "nodes"], [{"genomes": f, "bp": b, "nodes": 1} for f, b in ((1, 50_000_000), (2, 10_000_000), (3, 900_000_000))])
    pafkit.write_tsv(d / "growth.tsv", ["genomes", "expected_bp"], [{"genomes": k, "expected_bp": v} for k, v in ((1, 920_000_000), (2, 940_000_000), (3, 960_000_000))])
    pafkit.write_tsv(d / "sv_types.tsv", ["type", "alleles"], [{"type": t, "alleles": 10 * (i + 1)} for i, t in enumerate(pl.TYPES)])
    pafkit.write_tsv(d / "sv_lengths.tsv", ["log10_length_bin", "carriers", "type", "alleles"],
                     [{"log10_length_bin": b, "carriers": c, "type": t, "alleles": 5} for b in ("1.7", "3.0") for c in (1, 2) for t in pl.TYPES])
    pafkit.write_tsv(d / "sv_heatmap.tsv", ["chrom", "pos", "A", "B"],
                     [{"chrom": "c", "pos": i, "A": v, "B": w} for i, (v, w) in enumerate([(60, 0), (0, -79), ("NA", 500), (69, 69)])])
    (d / "summary.md").write_text("# tables\n")


class PlotTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.scratch = Path(self.tmp.name) / "scratch"
        self.tables = self.scratch / "graph" / "GR_v1" / "all" / "landscape" / "20261202-000000"
        write_tables(self.tables)

    def tearDown(self):
        self.tmp.cleanup()

    def main(self, *extra):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = pl.main(["--scratch", str(self.scratch)] + list(extra))
        return code, out.getvalue()

    def test_groups_of_carriers(self):
        self.assertEqual(pl.carrier_groups(24), [(1, 1), (2, 2), (3, 3), (4, 6), (7, 13), (14, 21), (22, 24)])
        self.assertEqual(pl.carrier_groups(2), [(1, 1), (2, 2)])

    def test_dry_run_draws_nothing(self):
        code, out = self.main()
        self.assertEqual(code, 0)
        self.assertFalse((self.tables / "figures").exists())

    @unittest.skipUnless(HAVE_MPL, "matplotlib not installed")
    def test_draws_every_figure_once(self):
        code, out = self.main("--go")
        self.assertEqual(code, 0, out)
        names = sorted(p.name for p in (self.tables / "figures").iterdir())
        self.assertEqual(names, sorted("{}.{}".format(f, e) for f in ("fig1c_composition", "fig3a_heatmap", "fig3b_types", "fig3c_lengths")
                                       for e in ("png", "pdf")))
        self.assertTrue(all((self.tables / "figures" / n).stat().st_size > 1000 for n in names))
        with self.assertRaises(SystemExit):
            self.main("--go")


if __name__ == "__main__":
    unittest.main()
