"""Tests for scripts/species_windows.py (zip 028): measures, groups, callable flags, statistics and the catalogue."""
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
import summarize_landscape as sl  # noqa: E402
import pafkit  # noqa: E402

C = "NC_135167.1"
SAMPLES = ("MZ_A", "YH_B", "YH_C", "AS_D", "DT_E", "RC_F", "YH_LG10Y")
HEADER = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(SAMPLES) + "\n"


def rec(pos, sid, ref, alt, gts):
    return "\t".join([C, str(pos), sid, ref, alt, "60", ".", "LV=0", "GT"] + gts.split())


RECORDS = [rec(100, ">1>2", "A", "A" + "C" * 100, "0 1 1 1 0 0 ."),     # YH (both) and AS: deep benthic, fixed
           rec(200, ">2>3", "A", "A" + "G" * 300, "0 1 0 0 0 0 ."),     # one YH genome only: YH, polymorphic
           rec(300, ">3>4", "A", "G", "0 1 1 0 1 0 ."),                 # YH (both) and DT: deep water, fixed
           rec(400, ">4>5", "C", "T", "0 0 0 0 1 0 ."),                 # DT, fixed
           rec(500, ">5>6", "G", "A", "0 1 . 0 0 0 ."),                 # YH, with YH_C missing: not fixed
           rec(1_000_500, ">8>9", "AC", "A", "0 0 0 1 0 0 ."),          # AS, fixed
           rec(1_000_600, ">9>10", "AC", "TG", "0 0 0 0 0 1 ."),        # RC, fixed
           rec(1_000_700, ">10>11", "A", "T", "1 . . 1 . 1 .")]         # 3 genomes called: left out
GFF = "\n".join("\t".join(r) for r in [
    (C, "RefSeq", "gene", "251", "600", ".", "+", ".", "ID=gene-X;Name=geneX;gene_biotype=protein_coding"),
    (C, "Gnomon", "mRNA", "251", "600", ".", "+", ".", "ID=rna-X;Parent=gene-X"),
    (C, "Gnomon", "exon", "251", "600", ".", "+", ".", "ID=e1;Parent=rna-X"),
    (C, "Gnomon", "CDS", "281", "580", ".", "+", "0", "ID=cds-X;Parent=rna-X")]) + "\n"
PAF = "q\t1000\t0\t1000\t+\t" + C + "\t5000000\t{}\t{}\t1000\t1000\t60\ttp:A:P\n"
HAVE_MPL = importlib.util.find_spec("matplotlib") is not None


class SpeciesWindowsTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        root = Path(self.tmp.name)
        self.scratch = root / "scratch"
        self.run = self.scratch / "graph" / "GR_v1" / "all"
        (self.run / "variants").mkdir(parents=True)
        genomes = root / "Genomes" / "REF" / "acc"
        genomes.mkdir(parents=True)
        with gzip.open(genomes / "annotation.gff3.gz", "wt") as fh:
            fh.write(GFF)
        (self.run / "seqfile.txt").write_text("MZ_REF\t{}\n".format(genomes / "genome.fna.gz") + "".join("{}\t/x\n".format(s) for s in SAMPLES))
        self.vcf = self.run / "variants" / "all.full.vcf.gz"
        with gzip.open(self.vcf, "wt") as fh:
            fh.write(HEADER + "\n".join(RECORDS) + "\n")
        pw = self.scratch / "pairwise" / "PW_v1"
        pw.mkdir(parents=True)
        rows = []
        for q in SAMPLES[:-1]:
            text = PAF.format(0, 200000) + (PAF.format(1000000, 1100000) if q in ("MZ_A", "YH_B", "YH_C", "AS_D") else "")
            (pw / (q + ".paf")).write_text(text)
            rows.append({"direction": "forward", "preset": "asm5", "query_id": q, "target_id": "MZ_REF", "exit_status": "0", "paf": q + ".paf"})
        pafkit.write_tsv(pw / "manifest.tsv", list(rows[0]), rows)

    def tearDown(self):
        self.tmp.cleanup()

    def main(self, *extra):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = sw.main(["--scratch", str(self.scratch), "--stamp", "s1", "--min-called", "5", "--min-sv-sites", "1",
                            "--min-small-sites", "1"] + list(extra))
        return code, out.getvalue(), self.run / "species_windows" / "s1"

    def test_measures_by_group(self):
        parents, large = sl.scan_structure(self.vcf)
        sites, counts, fixed = sw.scan(self.vcf, "MZ_REF", set(SAMPLES[:-1]), 5, parents, large, "length", 1_000_000, 100_000)
        c = lambda m, g, k, w=0: counts.get((m, g, k, C, w), 0)
        self.assertEqual((c("any", "deep_benthic", "sv"), c("fixed", "deep_benthic", "sv"), c("fixed", "benthic", "sv")), (1, 1, 1))
        self.assertEqual((c("any", "deep_water_AS", "sv"), c("polymorphic", "deep_water_AS", "sv"), c("fixed", "deep_water_AS", "sv")), (1, 1, 0))
        self.assertEqual((c("any", "YH", "sv"), c("polymorphic", "YH", "sv"), c("fixed", "YH", "sv")), (1, 1, 0))
        self.assertEqual((c("fixed", "deep_water", "snv"), c("polymorphic", "deep_water_AS", "snv"), c("fixed", "DT", "snv")), (1, 1, 1))
        self.assertEqual((c("polymorphic", "YH", "snv"), c("fixed", "YH", "snv")), (1, 0))        # one YH genome uncalled
        self.assertEqual((c("fixed", "AS", "indel", 10), c("fixed", "RC", "mnp", 10)), (1, 1))
        self.assertEqual((sites[("sv", C, 0)], sites[("snv", C, 0)], sites.get(("snv", C, 10), 0)), (2, 3, 0))
        self.assertEqual(fixed[("deep_water", "snv")], [(C, 299, 300)])

    def test_run_flags_and_catalogue(self):
        code, out, d = self.main("--go")
        self.assertEqual(code, 0, out)
        with gzip.open(d / "windows.tsv.gz", "rt") as fh:
            header = fh.readline().rstrip("\n").split("\t")
            rows = {(r["measure"], r["group"], r["kind"], r["start"]): r for r in (dict(zip(header, l.rstrip("\n").split("\t"))) for l in fh)}
        self.assertEqual((rows[("any", "AS", "indel", "1000000")]["flag"], rows[("any", "AS", "indel", "1000000")]["call"]), ("1", "untested"))
        self.assertEqual((rows[("any", "DT", "snv", "0")]["flag"], rows[("any", "DT", "snv", "0")]["callable"]), ("0", "1.00"))
        with gzip.open(d / "fixed_sites.tsv.gz", "rt") as fh:
            fixed = [l.rstrip("\n").split("\t") for l in fh][1:]
        self.assertIn(["deep_water", "snv", C, "299", "300", "exon", "gene-X:geneX"], fixed)
        self.assertIn(["deep_benthic", "sv", C, "99", "100", "upstream", "gene-X:geneX"], fixed)
        for name in ("summary.tsv", "region_tests.tsv", "runs.tsv", "catalogue.tsv", "summary.md"):
            self.assertTrue((d / name).exists(), name)
        if HAVE_MPL:
            self.assertTrue((d / "species_windows_fixed_deep_water.png").exists())
            self.assertTrue((d / "regions_any.png").exists())

    def test_statistics(self):
        self.assertEqual([round(q, 3) for q in sw.bh([0.01, 0.04, 0.03])], [0.03, 0.04, 0.04])
        rows = [(("c", i), 100, 10) for i in range(50)] + [(("c", 50 + i), 100, 40) for i in range(5)]
        share_r, phi_r, robust = sw.test_windows(rows, 0.05, "robust")
        share_p, phi_p, pearson = sw.test_windows(rows, 0.05, "pearson")
        self.assertLess(phi_r, phi_p)
        self.assertEqual([r[7] for r in robust[50:]], ["hot"] * 5)
        self.assertGreaterEqual(sum(r[7] == "hot" for r in robust), sum(r[7] == "hot" for r in pearson))
        ns, xs = [100] * 20, [10] * 5 + [40] * 3 + [10] * 12
        n, x, ratio, pshift = sw.region_test(ns, xs, {5, 6, 7}, 190 / 2000)
        self.assertEqual((n, x), (300, 120))
        self.assertGreater(ratio, 2)
        self.assertLessEqual(pshift, 0.1)
        tested = [[("c", w), 100, 10, r, 0, 1, 1, ""] for w, r in enumerate([2, 2, 2, 2, 2, 1, 0.5, 0.5])]
        self.assertEqual([r[:5] for r in sw.runs(tested, 0.1, 1.5, 3)], [("c", 0, 4, 5, "high")])
        hot = [[("c", w), 100, 10, 2, 0, 1, 0.01, "hot" if w in (1, 2, 5) else ""] for w in range(7)]
        self.assertEqual([(c, a, b) for c, a, b, _ in sw.merge_hot(hot)], [("c", 1, 2), ("c", 5, 5)])
        self.assertEqual(sorted(sw.specific_groups({"YH", "DT"})), ["deep_water", "deep_water_AS"])

    def test_dry_run(self):
        code, out, d = self.main()
        self.assertEqual(code, 0)
        self.assertIn("deep_water", out)
        self.assertFalse(d.exists())


if __name__ == "__main__":
    unittest.main()
