"""Tests for scripts/check_variants.py on a small reference and VCF."""
import contextlib
import gzip
import io
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import check_variants as cv  # noqa: E402
import pafkit  # noqa: E402

REF = "ACGT" * 50
HEADER = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n"
RECORDS = [
    "NC_1\t3\t>1>3\tG\tT\t60\t.\tLV=0;RS=3;RD=4\tGT\t1\t0",
    "NC_1\t10\t>3>5\tCGTA\tC\t60\t.\tLV=0;RS=10;RD=14\tGT\t0\t1",
    "NC_1\t20\t>5>9\tT\tT" + "A" * 60 + "\t60\t.\tLV=0;RS=20;RD=21\tGT\t1\t.",
    "NC_1\t11\t>6>8\tG\tA\t60\t.\tLV=1;PS=>3>5;RS=10;RD=14\tGT\t1\t0",
]


class CheckVariantsTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        root = Path(self.tmp.name)
        self.scratch = root / "scratch"
        self.run = self.scratch / "graph" / "GR_v1" / "all"
        (self.run / "variants").mkdir(parents=True)
        ref = root / "ref.fa.gz"
        with gzip.open(ref, "wt") as fh:
            fh.write(">NC_1 test\n" + REF + "\n")
        (self.run / "seqfile.txt").write_text("REF\t{}\nA\t/a.fa.gz\nB\t/b.fa.gz\n".format(ref))
        self.write_vcf(RECORDS)

    def write_vcf(self, records):
        with gzip.open(self.run / "variants" / "all.full.vcf.gz", "wt") as fh:
            fh.write(HEADER + "\n".join(records) + "\n")

    def tearDown(self):
        self.tmp.cleanup()

    def main(self, *extra, stamp="20261201-000000"):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = cv.main(["--scratch", str(self.scratch), "--stamp", stamp] + list(extra))
        return code, out.getvalue(), self.run / "variants" / "checks" / stamp

    def test_a_good_file_passes_and_is_summarized(self):
        code, out, d = self.main("--go")
        self.assertEqual(code, 0, out)
        self.assertIn("exact: PASS (4 records; problems: none)", (d / "report.md").read_text())
        self.assertEqual({r["level"]: r["records"] for r in pafkit.read_table(d / "levels.tsv")}, {"0": "3", "1": "1"})
        self.assertEqual({r["kind"]: r["records"] for r in pafkit.read_table(d / "kinds.tsv")},
                         {"snv": "1", "small": "1", "insertion_50": "1", "deletion_50": "0", "complex_50": "0"})
        samples = {r["sample"]: (r["called"], r["non_reference"], r["missing"]) for r in pafkit.read_table(d / "samples.tsv")}
        self.assertEqual(samples, {"A": ("3", "2", "0"), "B": ("2", "1", "1")})     # nested records are not counted twice
        self.assertEqual({r["genomes_carrying"]: r["sites"] for r in pafkit.read_table(d / "spectrum.tsv")}, {"1": "3"})

    def test_a_wrong_ref_fails(self):
        self.write_vcf([RECORDS[0].replace("\tG\tT\t", "\tC\tT\t")] + RECORDS[1:])
        code, out, d = self.main("--go")
        self.assertEqual(code, 1)
        self.assertIn("ref 1", (d / "report.md").read_text())

    def test_wrong_samples_and_rs_fail(self):
        (self.run / "seqfile.txt").write_text((self.run / "seqfile.txt").read_text().replace("B\t", "C\t"))
        self.write_vcf([RECORDS[0].replace("RS=3", "RS=4")] + RECORDS[1:])
        code, out, d = self.main("--go")
        text = (d / "report.md").read_text()
        self.assertEqual(code, 1)
        self.assertIn("samples 1", text)
        self.assertIn("rs_rd 1", text)

    def test_nested_records_carry_their_top_level_span(self):
        outside = RECORDS[3].replace("NC_1\t11\t", "NC_1\t15\t").replace("\tG\tA\t", "\tG\tA\t".replace("G", REF[14]))
        orphan = RECORDS[3].replace("RS=10;RD=14", "RS=10;RD=13")
        self.write_vcf(RECORDS[:3] + [outside, orphan])
        code, out, d = self.main("--go")
        text = (d / "report.md").read_text()
        self.assertEqual(code, 1)
        self.assertIn("nested_outside 1", text)
        self.assertIn("nested_parent 1", text)
        self.assertNotIn("rs_rd", text)

    def test_dry_run_and_no_overwrite(self):
        code, out, d = self.main()
        self.assertEqual(code, 0)
        self.assertFalse(d.exists())
        self.assertEqual(self.main("--go")[0], 0)
        with self.assertRaises(SystemExit):
            self.main("--go")

    def test_kinds(self):
        self.assertEqual([cv.kind("A", ["T"]), cv.kind("AC", ["A"]), cv.kind("A", ["A" * 60]), cv.kind("A" * 60, ["A"]),
                          cv.kind("A" * 60, ["A", "A" * 200])], ["snv", "small", "insertion_50", "deletion_50", "complex_50"])


if __name__ == "__main__":
    unittest.main()
