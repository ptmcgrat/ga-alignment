"""Tests for scripts/gene_conservation.py (zip 026), with stand-in apptainer and odgi."""
import contextlib
import gzip
import io
import json
import stat
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import gene_conservation as gc  # noqa: E402
import pafkit  # noqa: E402

APPTAINER = '#!/bin/bash\nwhile [ $# -gt 0 ] && [ "$1" != "odgi" ]; do shift; done\nexport PATH="$FAKEBIN:$PATH"\nexec "$@"\n'
ODGI = '''#!/usr/bin/env python3
import json, sys
args = sys.argv[1:]
spec = json.load(open(args[args.index("-i") + 1]))
if args[0] == "paths":
    print("\\n".join(spec["paths"]))
elif args[0] == "pav":
    sys.stderr.write("WARNING: group: unknown groupid 2620\\n")
    rows = [l.rstrip("\\n").split("\\t") for l in open(args[args.index("-b") + 1]) if l.strip()]
    print("\\t".join(["chrom", "start", "end", "name"] + spec["samples"]))
    for r in reversed(rows):
        vals = spec["pav"].get(r[3] + "@" + r[1], spec["pav"].get(r[3], {}))
        print("\\t".join(r[:4] + [str(vals.get(s, 1.0)) for s in spec["samples"]]))
'''
GFF = "\n".join("\t".join(r) for r in [
    ("c1", "RefSeq", "gene", "1001", "5000", ".", "+", ".", "ID=gene-A;Name=geneA;gene_biotype=protein_coding"),
    ("c1", "Gnomon", "mRNA", "1001", "5000", ".", "+", ".", "ID=rna-A;Parent=gene-A"),
    ("c1", "Gnomon", "exon", "1001", "1500", ".", "+", ".", "ID=e1;Parent=rna-A"),
    ("c1", "Gnomon", "exon", "3001", "3500", ".", "+", ".", "ID=e2;Parent=rna-A"),
    ("c2", "RefSeq", "gene", "101", "1100", ".", "-", ".", "ID=gene-B;Name=geneB;gene_biotype=protein_coding"),
    ("c2", "Gnomon", "mRNA", "101", "1100", ".", "-", ".", "ID=rna-B;Parent=gene-B"),
    ("c2", "Gnomon", "exon", "101", "400", ".", "-", ".", "ID=e3;Parent=rna-B"),
    ("c1", "RefSeq", "gene", "8001", "9000", ".", "+", ".", "ID=gene-C;Name=lncC;gene_biotype=lncRNA")]) + "\n"
C1 = {"paths": ["REF#0#c1#0", "A#0#a1#0", "B#0#b1#0", "YH_LG10Y#0#y1#0"], "samples": ["A", "B", "REF", "YH_LG10Y"],
      "pav": {"gene-A|body": {"A": 0.99, "B": 0.5, "YH_LG10Y": 0}, "gene-A|exon@1000": {"A": 1.0, "B": 0.9, "YH_LG10Y": 0},
              "gene-A|exon@3000": {"A": 0.92, "B": 0.9, "YH_LG10Y": 0}}}
OTHER = {"paths": ["REF#0#c2#0", "A#0#a9#0"], "samples": ["A", "B", "REF"],
         "pav": {"gene-B|body": {"A": 0.97, "B": 0.97}, "gene-B|exon": {"A": 1.0, "B": 0.5}}}


class GeneConservationTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        root = Path(self.tmp.name)
        self.scratch = root / "scratch"
        self.run = self.scratch / "graph" / "GR_v1" / "all"
        genomes = root / "Genomes" / "REF" / "acc"
        genomes.mkdir(parents=True)
        with gzip.open(genomes / "annotation.gff3.gz", "wt") as fh:
            fh.write(GFF)
        (self.run / "out" / "all.chroms").mkdir(parents=True)
        (self.run / "out" / "all.chroms" / "c1.full.og").write_text(json.dumps(C1))
        (self.run / "out" / "all.chroms" / "chrOther.full.og").write_text(json.dumps(OTHER))
        (self.run / "seqfile.txt").write_text("REF\t{}\nA\t/a\nB\t/b\nYH_LG10Y\t/y\n".format(genomes / "genome.fna.gz"))
        (self.run / "landscape" / "s0").mkdir(parents=True)
        with gzip.open(self.run / "landscape" / "s0" / "sites.tsv.gz", "wt") as fh:
            fh.write("#sites\nchrom\tstart\tend\tkinds\nc1\t5500\t5600\tsv\nc2\t200\t201\tsnv\n")
        self.bin = root / "bin"
        self.bin.mkdir()
        for name, text in (("apptainer", APPTAINER), ("odgi", ODGI)):
            f = self.bin / name
            f.write_text(text)
            f.chmod(f.stat().st_mode | stat.S_IEXEC)
        import os
        os.environ["FAKEBIN"] = str(self.bin)

    def tearDown(self):
        self.tmp.cleanup()

    def main(self, *extra):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = gc.main(["--scratch", str(self.scratch), "--stamp", "s1", "--apptainer", str(self.bin / "apptainer"),
                            "--sif", str(self.bin / "x.sif")] + list(extra))
        return code, out.getvalue(), self.run / "conservation" / "s1"

    def test_genes_and_merged_exons(self):
        genes = gc.genes_from_gff(Path(self.tmp.name) / "Genomes" / "REF" / "acc" / "annotation.gff3.gz")
        self.assertEqual(genes, {"gene-A": ("geneA", "c1", 1000, 5000, [(1000, 1500), (3000, 3500)]),
                                 "gene-B": ("geneB", "c2", 100, 1100, [(100, 400)])})     # the lncRNA is not used

    def test_conservation_tables(self):
        code, out, d = self.main("--go")
        self.assertEqual(code, 0, out)
        self.assertIn("REF#0#c1#0\t1000\t5000\tgene-A|body", (d / "bed" / "c1.full.bed").read_text())
        per = {r["genome"]: r for r in pafkit.read_table(d / "per_genome.tsv")}
        self.assertEqual((per["A"]["body_conserved"], per["A"]["exon_conserved"]), ("2", "2"))     # exon A: (500 x 1.0 + 500 x 0.92) / 1000 = 0.96
        self.assertEqual((per["B"]["body_conserved"], per["B"]["exon_conserved"]), ("1", "0"))
        self.assertEqual((per["REF"]["body_percent"], per["YH_LG10Y"]["body_conserved"]), ("100.00", "0"))
        spec = {r["genomes_conserving"]: (r["genes_body"], r["genes_exon"]) for r in pafkit.read_table(d / "spectrum.tsv")}
        self.assertEqual(spec, {"0": ("0", "0"), "1": ("1", "2"), "2": ("1", "0")})
        self.assertEqual([r["gene"] for r in pafkit.read_table(d / "sv_free_genes.tsv")], ["gene-B"])
        with gzip.open(d / "gene_conservation.tsv.gz", "rt") as fh:
            rows = [l.rstrip("\n").split("\t") for l in fh]
        self.assertEqual(rows[0][:6], ["gene", "name", "chrom", "start", "end", "part"])
        exonA = next(r for r in rows if r[0] == "gene-A" and r[5] == "exon")
        self.assertEqual(exonA[6:6 + rows[0][6:].index("B") + 1][-1], "0.90000")
        summary = (d / "summary.md").read_text()
        self.assertIn("placed on reference paths: 2 of 2", summary)
        self.assertIn("1 of 2 (50.0%; Quah et al.: 17.7%)", summary)

    def test_dry_run(self):
        code, out, d = self.main()
        self.assertEqual(code, 0)
        self.assertIn("2 chromosome graphs", out)
        self.assertFalse(d.exists())


if __name__ == "__main__":
    unittest.main()
