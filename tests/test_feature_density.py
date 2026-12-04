"""Tests for scripts/feature_density.py (zip 026) on a small annotation, three PAFs, a site table and minigraph bubbles."""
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
SITES = [(10600, 10700, "sv"), (12000, 15100, "sv"), (9000, 9500, "sv"), (21000, 21100, "sv"), (6000, 6050, "sv"),
         (2000, 2100, "sv"), (16500, 16600, "sv,snv"), (10100, 10101, "snv"), (12000, 12001, "snv"),
         (19600, 19602, "indel"), (6000, 6002, "mnp")]
BUBBLES = ("REF#0#c1\t10000\t10600\t3\t2\t0\t500\t600\t-1\t-1\t-1\ts1,s2,s3\tACGT\tACGT\n"
           "REF#0#c1\t22000\t22000\t2\t1\t0\t0\t0\t-1\t-1\t-1\ts3,s4\t*\t*\n"
           "REF#0#c1\t23000\t23100\t2\t2\t0\t0\t100\t-1\t-1\t-1\ts5,s6\t*\tACGT\n")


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
        (run / "minigraph_bubbles").mkdir()
        (run / "minigraph_bubbles" / "all.sv.unzipped.bubble.txt").write_text(BUBBLES)
        (run / "seqfile.txt").write_text("REF\t{}\nA\t/a\nB\t/b\nC\t/c\nYH_LG10Y\t/y\n".format(genomes / "genome.fna.gz"))
        with gzip.open(run / "landscape" / "s0" / "sites.tsv.gz", "wt") as fh:
            fh.write("#sites\nchrom\tstart\tend\tkinds\n" + "".join("c1\t{}\t{}\t{}\n".format(*r) for r in SITES))
        pw = self.scratch / "pairwise" / "PW_v1"
        pw.mkdir(parents=True)
        rows = []
        for q, (a, b) in (("A", (0, 30000)), ("B", (0, 30000)), ("C", (5000, 25000))):
            (pw / (q + ".paf")).write_text(PAF.format(a, b))
            rows.append({"direction": "forward", "preset": "asm5", "query_id": q, "target_id": "REF", "exit_status": "0", "paf": q + ".paf"})
        pafkit.write_tsv(pw / "manifest.tsv", list(rows[0]), rows)
        self.run = run
        self.gff = genomes / "annotation.gff3.gz"

    def tearDown(self):
        self.tmp.cleanup()

    def main(self, *extra):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = fd.main(["--scratch", str(self.scratch), "--stamp", "s1", "--min-called", "3", "--rounds", "10"] + list(extra))
        return code, out.getvalue(), self.run / "genes" / "s1"

    def test_features_by_hierarchy(self):
        feats, used = fd.gene_features(self.gff)
        self.assertEqual(used, 1)                                   # the lncRNA is not used
        segs = [(a, b, fd.CLASSES[k]) for a, b, k in fd.paint(feats, "c1")][:-1]
        self.assertEqual(segs, [(0, 8000, "intergenic"), (8000, 10000, "upstream"), (10000, 10500, "5UTR"), (10500, 11000, "exon"),
                                (11000, 15000, "intron"), (15000, 16000, "exon"), (16000, 19000, "intron"), (19000, 19500, "exon"),
                                (19500, 20000, "3UTR"), (20000, 22000, "downstream")])

    def test_callable_mask(self):
        pw = self.scratch / "pairwise" / "PW_v1"
        pafs = [pw / "A.paf", pw / "B.paf", pw / "C.paf"]
        self.assertEqual(fd.callable_mask(pafs, 3), {"c1": [(5000, 25000)]})
        self.assertEqual(fd.callable_mask(pafs, 2), {"c1": [(0, 30000)]})

    @unittest.skipUnless(HAVE_NP, "numpy not installed")
    def test_spans_take_the_highest_class_they_touch(self):
        import numpy as np
        feats, _ = fd.gene_features(self.gff)
        ch = fd.Chrom(np, fd.paint(feats, "c1"), [(5000, 25000)])
        cls = ch.span_class(np.array([12000, 12000, 2000, 9000, 19400]), np.array([15100, 12100, 2100, 10001, 19401]))
        self.assertEqual([fd.CLASSES[c] if c >= 0 else None for c in cls], ["exon", "intron", None, "5UTR", "exon"])

    @unittest.skipUnless(HAVE_NP, "numpy not installed")
    def test_density_table(self):
        code, out, d = self.main("--go")
        self.assertEqual(code, 0, out)
        rows = {(r["kind"], r["feature"]): r for r in pafkit.read_table(d / "feature_density.tsv")}
        sites = lambda kind: {c: int(rows[(kind, c)]["sites"]) for c in fd.CLASSES if int(rows[(kind, c)]["sites"])}
        self.assertEqual(sites("sv"), {"exon": 2, "intron": 1, "upstream": 1, "downstream": 1, "intergenic": 1})
        self.assertEqual(sites("minigraph"), {"exon": 1, "intergenic": 1})
        self.assertEqual(sites("snv"), {"5UTR": 1, "intron": 2})
        self.assertEqual(sites("indel"), {"3UTR": 1})
        self.assertEqual(sites("mnp"), {"intergenic": 1})
        self.assertEqual({c: rows[("sv", c)]["callable_bp"] for c in fd.CLASSES},
                         {"exon": "2000", "5UTR": "500", "3UTR": "500", "intron": "7000", "upstream": "2000", "downstream": "2000", "intergenic": "6000"})
        self.assertEqual(rows[("snv", "exon")]["expected_per_kbp"], "0.1500")      # 3 SNVs over 20 kb, exactly
        summary = (d / "summary.md").read_text()
        self.assertIn("minigraph bubbles with 2 or more paths: 2", summary)
        self.assertIn("SV units: 6 of 7 at callable positions", summary)

    def test_dry_run_and_missing_inputs(self):
        code, out, d = self.main()
        self.assertEqual(code, 0)
        self.assertFalse(d.exists())
        (self.run / "minigraph_bubbles" / "all.sv.unzipped.bubble.txt").unlink()
        with self.assertRaises(SystemExit):
            self.main()


if __name__ == "__main__":
    unittest.main()
