"""Tests for scripts/plot_landscape.py (zip 024): draws from tables made by summarize_landscape.py on a
small graph and VCF (skipped where matplotlib is not installed)."""
import contextlib
import importlib.util
import io
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import plot_landscape as pl  # noqa: E402
from test_summarize_landscape import Fixture  # noqa: E402

HAVE_MPL = importlib.util.find_spec("matplotlib") is not None and importlib.util.find_spec("numpy") is not None


class PlotTest(Fixture):
    def plot(self, *extra):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = pl.main(["--scratch", str(self.scratch)] + list(extra))
        return code, out.getvalue()

    def test_groups_of_carriers_and_tree(self):
        self.assertEqual(pl.carrier_groups(24), [(1, 1), (2, 2), (3, 3), (4, 6), (7, 13), (14, 21), (22, 24)])
        tree = pl.neighbor_joining(["a", "b", "c"], [[0, 2, 4], [2, 0, 4], [4, 4, 0]])
        self.assertTrue(tree.endswith(";") and all(x in tree for x in "abc"))

    def test_dry_run_draws_nothing(self):
        self.main("--go")
        code, out = self.plot()
        self.assertEqual(code, 0)
        self.assertFalse((self.run / "landscape" / "s1" / "figures").exists())

    @unittest.skipUnless(HAVE_MPL, "matplotlib not installed")
    def test_draws_every_figure_once(self):
        self.main("--go")
        code, out = self.plot("--go")
        self.assertEqual(code, 0, out)
        figs = self.run / "landscape" / "s1" / "figures"
        pngs = sorted(p.stem for p in figs.glob("*.png"))
        self.assertEqual(pngs, sorted(["fig1c_composition", "fig3a_heatmap", "fig3b_types", "fig3c_lengths", "genomes", "spectrum",
                                       "groups", "groups_pairs", "density_sv", "density_snv", "density_indel", "relationships"]))
        for tree in ("nj_tree_sv.nwk", "nj_tree_snv.nwk"):
            text = (figs / tree).read_text().strip()
            self.assertTrue(text.endswith(";") and "MZ_REF" in text)
        with self.assertRaises(SystemExit):
            self.plot("--go")


if __name__ == "__main__":
    unittest.main()
