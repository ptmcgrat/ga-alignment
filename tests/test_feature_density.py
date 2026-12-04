"""Tests for scripts/feature_density.py on a small annotation, three PAFs and seven bubbles (skipped without numpy)."""
import contextlib
import gzip
import importlib.util
import io
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import feature_density as fd  # noqa: E402
import pafkit  # noqa: E402

HAVE_NP = importlib.util.find_spec("numpy") is not None
GFF = "\n".join("\t".join(r) for r in [
    ("c1", "RefSeq", "gene", "10001", "20000", ".", "+", ".", "ID=gene-A;gene_biotype=protein_coding"),
    ("c1", "Gnomon", "mRNA", "10001", "20000", ".", "+", ".", "ID=rna-A;Parent=gene-A"),
    ("c1", "Gnomon", "exon", "10001", "11000", ".", "+", ".", "ID=e1;Parent=rna-A"),
    ("c1", "Gnomon", "exon", "15001", "16000", ".", "+", ".", "ID=e2;Parent=rna-A"),
    ("c1", "Gnomon", "exon", "19001", "20000", ".", "+", ".", "ID=e3;Parent=rna-A"),
    ("c1", "Gnomon", "CDS", "10501", "11000", ".", "+", "0", "ID=cds-A;Parent=rna-A"),
    ("c1", "Gnomon", "CDS", "15001", "16000", ".", "+", "0", "ID=cds-A;Parent=rna-A"),
    ("c1", "Gnomon", "CDS", "19001", "19500", ".", "+", "0", "ID=cds-A;Parent=rna-A"),
    ("c1", "RefSeq", "gene", "40001", "45000", ".", "+", ".", "ID=gene-B;gene_biotype=lncRNA"),
    ("c1", "Gnomon", "lnc_RNA", "40001", "45000", ".", "+", ".", "ID=rna-B;Parent=gene-B")]) + "\n"
PAF = "q\t1000\t0\t1000\t+\tc1\t100000\t{}\t{}\t1000\t1000\t60\ttp:A:P\n"


class FeatureDensityTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        root = Path(self.tmp.name)
        self.scratch = root / "scratch"
        run = self.scratch / "graph" / "GR_v1" / "all"
        genomes = root / "Genomes" / "REF" / "acc"
        genomes.mkdir(parents=True)
        with gzip.open(genomes / "annotation.gff3.gz", "wt") as fh:
            fh.write(GFF)
        (run / "landscape" / "s0").mkdir(parents=True)
        (run / "seqfile.txt").write_text("REF\t{}\nA\t/a\nB\t/b\nC\t/c\nYH_LG10Y\t/y\n".format(genomes / "genome.fna.gz"))
        with gzip.open(run / "landscape" / "s0" / "sv_sites.tsv.gz", "wt") as fh:
            fh.write("#genomes\tREF,A,B,C\nchrom\tpos\talleles\n" + "".join("c1\t{}\t0,1,0,0\n".format(p + 1) for p in (10600, 10100, 12000, 9000, 21000, 6000, 2000)))
        pw = self.scratch / "pairwise" / "PW_v1"
        pw.mkdir(parents=True)
        rows = []
        for q, (a, b) in (("A", (0, 30000)), ("B", (0, 30000)), ("C", (5000, 25000))):
            (pw / (q + ".paf")).write_text(PAF.format(a, b))
            rows.append({"direction": "forward", "preset": "asm5", "query_id": q, "target_id": "REF", "exit_status": "0", "paf": q + ".paf"})
        pafkit.write_tsv(pw / "manifest.tsv", list(rows[0]), rows)
        self.run = run

    def tearDown(self):
        self.tmp.cleanup()

    def main(self, *extra):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = fd.main(["--scratch", str(self.scratch), "--stamp", "s1", "--min-called", "3", "--rounds", "10"] + list(extra))
        return code, out.getvalue(), self.run / "genes" / "s1"

    def test_features_by_hierarchy(self):
        feats, used = fd.gene_features(Path(self.tmp.name) / "Genomes" / "REF" / "acc" / "annotation.gff3.gz")
        self.assertEqual(used, 1)                                   # the lncRNA is not used
        segs = [(a, b, fd.CLASSES[k]) for a, b, k in fd.paint(feats, "c1")][:-1]
        self.assertEqual(segs, [(0, 8000, "intergenic"), (8000, 10000, "upstream"), (10000, 10500, "5UTR"), (10500, 11000, "exon"),
                                (11000, 15000, "intron"), (15000, 16000, "exon"), (16000, 19000, "intron"), (19000, 19500, "exon"),
                                (19500, 20000, "3UTR"), (20000, 22000, "downstream")])

    def test_callable_mask(self):
        pw = self.scratch / "pairwise" / "PW_v1"
        self.assertEqual(fd.callable_mask([pw / "A.paf", pw / "B.paf", pw / "C.paf"], 3), {"c1": [(5000, 25000)]})
        self.assertEqual(fd.callable_mask([pw / "A.paf", pw / "B.paf", pw / "C.paf"], 2), {"c1": [(0, 30000)]})

    @unittest.skipUnless(HAVE_NP, "numpy not installed")
    def test_density_table(self):
        code, out, d = self.main("--go")
        self.assertEqual(code, 0, out)
        rows = {r["feature"]: r for r in pafkit.read_table(d / "feature_density.tsv")}
        self.assertEqual({c: (rows[c]["callable_bp"], rows[c]["bubbles"]) for c in fd.CLASSES},
                         {"exon": ("2000", "1"), "5UTR": ("500", "1"), "3UTR": ("500", "0"), "intron": ("7000", "1"),
                          "upstream": ("2000", "1"), "downstream": ("2000", "1"), "intergenic": ("6000", "1")})
        self.assertEqual(rows["exon"]["observed_per_kbp"], "0.5000")
        self.assertIn("SV bubbles at callable positions: 6 of 7", (d / "summary.md").read_text())

    def test_dry_run_and_missing_inputs(self):
        code, out, d = self.main()
        self.assertEqual(code, 0)
        self.assertFalse(d.exists())
        (self.scratch / "pairwise" / "PW_v1" / "manifest.tsv").unlink()
        with self.assertRaises(SystemExit):
            self.main()


if __name__ == "__main__":
    unittest.main()
