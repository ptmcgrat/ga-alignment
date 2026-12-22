"""Tests for scripts/plot_synteny.py (zip 032), on synthetic genomes whose arrangements are known.

The reference has two chromosomes: "LG22" (200 kb, a tandem array of a 237 bp unit at 100-110 kb) and "LG15" (100 kb).
Assemblies: MZ_B collinear; YH_C inverted at 120-180 kb, with a 2 kb assembly gap at 60 kb; YH_D the same arrangement
stored reverse-complemented; AC_E's LG22 in two sequences, the second stored reverse-complemented; RC_F with LG15 only.
The PAFs are written from the known blocks, so no aligner, genome panel or ga_common is needed."""

import csv
import contextlib
import gzip
import importlib.util
import io
import json
import random
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import plot_synteny as ps  # noqa: E402
import pafkit  # noqa: E402

HAVE_MPL = importlib.util.find_spec("matplotlib") is not None
HAVE_NUMPY = importlib.util.find_spec("numpy") is not None
COMP = bytes.maketrans(b"ACGTN", b"TGCAN")
ARGS = ["--min-contig", "20000", "--min-block", "5000", "--min-inverted", "20000", "--bin", "5000", "--zoom", "30000"]


def rc(s):
    return s.translate(COMP)[::-1]


def assemble(ref, pieces):
    seq, blocks = bytearray(), []
    for p in pieces:
        if isinstance(p, bytes):
            seq += p
            continue
        lo, hi, strand = p
        s = ref[lo:hi] if strand == "+" else rc(ref[lo:hi])
        blocks.append((len(seq), len(seq) + len(s), strand, lo, hi))
        seq += s
    return bytes(seq), blocks


def flip(seq, blocks):
    n = len(seq)
    return rc(seq), [(n - qe, n - qs, "-" if st == "+" else "+", lo, hi) for qs, qe, st, lo, hi in blocks]


def make_reference():
    rnd = random.Random(32)
    seq = lambda n: bytes(rnd.choice(b"ACGT") for _ in range(n))
    unit = seq(237)
    sat = (unit * 43)[:10_000]
    return {"NC_R1": seq(100_000) + sat + seq(90_000), "NC_R2": seq(100_000)}


LABELS = {"NC_R1": "LG22", "NC_R2": "LG15"}
INV = [(0, 120_000, "+"), (120_000, 180_000, "-"), (180_000, 200_000, "+")]
PLAN = {   # assembly: [(sequence name, target, pieces, stored reverse-complemented)]
    "MZ_B": [("MZ_B_22", "NC_R1", [(0, 200_000, "+")], False), ("MZ_B_15", "NC_R2", [(0, 100_000, "+")], False)],
    "YH_C": [("YH_C_22", "NC_R1", [(0, 60_000, "+"), b"N" * 2_000, (60_000, 120_000, "+")] + INV[1:], False),
             ("YH_C_15", "NC_R2", [(0, 100_000, "+")], False)],
    "YH_D": [("YH_D_22", "NC_R1", INV, True), ("YH_D_15", "NC_R2", [(0, 100_000, "+")], False)],
    "AC_E": [("AC_E_1", "NC_R1", [(0, 90_000, "+")], False), ("AC_E_2", "NC_R1", [(90_000, 200_000, "+")], True),
             ("AC_E_15", "NC_R2", [(0, 100_000, "+")], False)],
    "RC_F": [("RC_F_15", "NC_R2", [(0, 100_000, "+")], False)],
}


def write_genome(folder, records, labels):
    folder.mkdir(parents=True)
    with gzip.open(folder / "genome.fna.gz", "wb") as fh:
        for n, s in records.items():
            fh.write(b">" + n.encode() + b" test\n" + b"\n".join(s[i:i + 80] for i in range(0, len(s), 80)) + b"\n")
    (folder / "provenance.json").write_text(json.dumps(
        {"sequences": [{"name": n, "length": len(s), "chr_name": labels.get(n, "")} for n, s in records.items()]}))


def build_world(root):
    ref = make_reference()
    genomes, scratch = root / "Genomes", root / "scratch"
    pw = scratch / "pairwise" / "PW_v1"
    pw.mkdir(parents=True)
    write_genome(genomes / "MZ_REF", ref, LABELS)
    manifest = ["run\tdirection\tpreset\tquery_id\ttarget_id\texit_status\tpaf"]
    for asm, seqs in PLAN.items():
        records, lines = {}, []
        for qname, tname, pieces, stored_rc in seqs:
            s, blocks = assemble(ref[tname], pieces)
            if stored_rc:
                s, blocks = flip(s, blocks)
            records[qname] = s
            lines += ["\t".join(map(str, [qname, len(s), qs, qe, st, tname, len(ref[tname]), lo, hi, hi - lo, hi - lo, 60,
                                          "tp:A:P"])) for qs, qe, st, lo, hi in blocks]
        lines.append("{}\t{}\t0\t3000\t+\tNC_R1\t200000\t500\t3500\t3000\t3000\t0\ttp:A:S".format(qname, len(s)))
        (pw / "{}.asm5.paf".format(asm)).write_text("\n".join(lines) + "\n")
        write_genome(genomes / asm, records, {q: LABELS[t] for q, t, _, _ in seqs})
        manifest.append("{0}.asm5\tforward\tasm5\t{0}\tMZ_REF\t0\t{0}.asm5.paf".format(asm))
    manifest.append("MZ_B.asm5.rev\treverse\tasm5\tMZ_REF\tMZ_B\t0\tMZ_B.asm5.rev.paf")
    (pw / "manifest.tsv").write_text("\n".join(manifest) + "\n")
    (root / "cands.tsv").write_text("unit\tchromosome\tbp1\tbp2\nLG22c\tLG22\t120000\t180000\n")
    return scratch, pafkit.Deps(lambda a: genomes / a / "genome.fna.gz", {}, "MZ_REF")


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def blk(qs, qe, strand, ts, te, q="Q"):
    return {"qname": q, "qlen": 1_000_000, "qs": qs, "qe": qe, "strand": strand, "tname": "T", "ts": ts, "te": te,
            "block": te - ts, "matches": te - ts}


REGION = {"chrom": "C", "start": 0, "end": 100_000, "label": "C", "note": "", "whole": True}


def result(blocks, labels=None):
    return {"blocks": {"C": blocks}, "labels": labels or {}, "gaps": {}, "density": {}}


# ---------------------------------------------------------------- unit tests

class Geometry(unittest.TestCase):
    def test_clip_maps_reference_to_query_on_both_strands(self):
        plus = ps.clip(blk(1_000, 2_000, "+", 5_000, 6_000), 5_200, 5_600)
        self.assertEqual((plus["qs"], plus["qe"], plus["ts"], plus["te"]), (1_200, 1_600, 5_200, 5_600))
        minus = ps.clip(blk(1_000, 2_000, "-", 5_000, 6_000), 5_200, 5_600)
        self.assertEqual((minus["qs"], minus["qe"]), (1_400, 1_800))
        self.assertIsNone(ps.clip(blk(1_000, 2_000, "+", 5_000, 6_000), 6_000, 7_000))

    def test_regions_parse_clip_and_default_to_the_candidates(self):
        self.assertEqual(ps.parse_spec("LG22"), ("LG22", None, None, ""))
        self.assertEqual(ps.parse_spec("LG22:30,200,000-"), ("LG22", 30_200_000, None, ""))
        specs = ps.default_specs([("LG22c", "LG22", 32_200_000, 38_000_000)], 2_000_000)
        self.assertEqual(specs, [("LG22", None, None, ""), ("LG22", 30_200_000, 40_000_000, "LG22c")])
        r = ps.resolve(specs[1], {"LG22": 38_466_051})
        self.assertEqual((r["start"], r["end"], r["label"], r["whole"]), (30_200_000, 38_466_051, "LG22_30.20-38.47Mb", False))
        self.assertEqual(ps.resolve(specs[0], {"LG22": 38_466_051})["label"], "LG22")
        self.assertIsNone(ps.resolve(("LG22", 40_000_000, None, ""), {"LG22": 38_466_051}))

    def test_a_sequence_is_turned_to_its_main_strand_and_its_minority_shows_inverted(self):
        # stored reverse-complemented, with an inversion at 60-80 kb: the track shows it in reference orientation
        t = ps.build_track("A", result([blk(0, 20_000, "-", 80_000, 100_000), blk(20_000, 40_000, "+", 60_000, 80_000),
                                        blk(40_000, 100_000, "-", 0, 60_000)]), REGION, 10_000)
        self.assertTrue(t["segments"][0]["flip"])
        self.assertEqual([b["rel"] for b in t["blocks"]], ["+", "-", "+"])
        self.assertEqual(t["inverted"], [(60_000, 80_000)])
        self.assertAlmostEqual(ps.x_at(t, 100_000, "Q"), 0)          # the sequence's end comes first, reversed
        self.assertAlmostEqual(ps.x_at(t, 40_000, "Q"), 60_000)

    def test_sequences_are_placed_in_reference_order(self):
        t = ps.build_track("A", result([blk(0, 50_000, "+", 50_000, 100_000, q="late"),
                                        blk(0, 50_000, "-", 0, 50_000, q="early")]), REGION, 10_000)
        self.assertEqual([s["qname"] for s in t["segments"]], ["early", "late"])
        self.assertEqual([s["flip"] for s in t["segments"]], [True, False])
        self.assertEqual(t["inverted"], [])
        self.assertAlmostEqual(t["segments"][1]["x0"], 50_000 + 1_000)    # 1% of the region between sequences

    def test_ribbons_are_inverted_only_across_the_inversion(self):
        ref = ps.build_track("R", result([blk(0, 100_000, "+", 0, 100_000)]), REGION, 10_000)
        inv = ps.build_track("A", result([blk(0, 40_000, "+", 0, 40_000), blk(40_000, 60_000, "-", 40_000, 60_000),
                                          blk(60_000, 100_000, "+", 60_000, 100_000)]), REGION, 10_000)
        links = ps.ribbons(ref, inv, 1_000)
        self.assertEqual([(r["r0"], r["r1"], r["same"]) for r in links],
                         [(0, 40_000, True), (40_000, 60_000, False), (60_000, 100_000, True)])
        self.assertEqual(links[1]["lower"], (60_000, 40_000))

    def test_track_order(self):
        order = ps.track_order(["YH_YH2f", "MZ_NMetZ", "YH_YH1m", "MZ_UMD2025", "AC_fAstCal68", "MZ_MZ4f", "RC_005m",
                                "MZ_NMK2024a", "XX_1"], "MZ_NMK2024a")
        self.assertEqual(order, ["MZ_NMK2024a", "MZ_NMetZ", "MZ_MZ4f", "MZ_UMD2025", "AC_fAstCal68", "YH_YH1m", "YH_YH2f",
                                 "RC_005m", "XX_1"])


class Sequences(unittest.TestCase):
    def test_gap_runs(self):
        self.assertEqual(ps.gap_runs(b"ACGT" + b"N" * 12 + b"AC" + b"n" * 5 + b"G", 10), [(4, 16)])
        self.assertEqual(ps.gap_runs(b"ACGT" + b"N" * 12 + b"AC" + b"n" * 5 + b"G", 5), [(4, 16), (18, 23)])

    @unittest.skipUnless(HAVE_NUMPY, "numpy missing")
    def test_tandem_density_marks_the_array_only(self):
        d = ps.tandem_density(make_reference()["NC_R1"], 5_000, 10)
        self.assertEqual(len(d), 40)
        self.assertGreater(min(d[20], d[21]), 0.95)
        self.assertLess(max(list(d[:20]) + list(d[22:])), 0.01)
        self.assertEqual(float(ps.tandem_density(b"N" * 6_000, 5_000, 10).max()), 0.0)


# ---------------------------------------------------------------- the whole script

class Script(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        root = Path(cls.tmp.name)
        cls.scratch, cls.deps = build_world(root)
        cls.base = ARGS + ["--scratch", str(cls.scratch), "--candidates", str(root / "cands.tsv")]
        cls.out = cls.scratch / "pairwise" / "PW_v1" / "synteny" / "T1"
        with contextlib.redirect_stdout(io.StringIO()) as cls.printed, contextlib.redirect_stderr(io.StringIO()):
            cls.status = ps.main(cls.base + ["--go", "--stamp", "T1", "--region", "LG22", "--region", "LG22:90000-",
                                             "--region", "LG15", "--region", "LG15:150000-"], deps=cls.deps)
        cls.tracks = read_tsv(cls.out / "tracks.tsv")

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def row(self, region, asm):
        return next(r for r in self.tracks if r["region"] == region and r["assembly"] == asm)

    def test_it_runs_and_writes_every_output(self):
        self.assertEqual(self.status, 0, self.printed.getvalue())
        names = {p.name for p in self.out.iterdir()}
        self.assertTrue({"tracks.tsv", "blocks.tsv", "run.json"} <= names)
        if HAVE_MPL:
            self.assertTrue({"LG22.png", "LG22.pdf", "LG22_0.09-0.20Mb.png", "LG15.png"} <= names)
        run = json.loads((self.out / "run.json").read_text())
        self.assertEqual(run["errors"], [])
        self.assertIn("skipped LG15:150000-: outside the chromosome", run["notes"])

    def test_tracks_in_order_with_their_orientation_and_inversions(self):
        lg22 = [r for r in self.tracks if r["region"] == "LG22"]
        self.assertEqual([r["assembly"] for r in lg22 if r["order"]], ["MZ_REF", "MZ_B", "AC_E", "YH_C", "YH_D"])
        self.assertEqual(self.row("LG22", "RC_F")["note"], "no block in the region")
        self.assertEqual(self.row("LG22", "YH_C")["inverted"], "0.12-0.18")
        self.assertEqual(self.row("LG22", "YH_D")["inverted"], "0.12-0.18")
        self.assertEqual(self.row("LG22", "MZ_B")["inverted"], "")
        self.assertEqual(self.row("LG22", "AC_E")["inverted"], "")
        self.assertEqual(self.row("LG22", "YH_D")["sequences"], "YH_D_22 (LG22) 0-200000 reversed")
        self.assertEqual(self.row("LG22", "AC_E")["sequences"],
                         "AC_E_1 (LG22) 0-90000 forward; AC_E_2 (LG22) 0-110000 reversed")
        self.assertEqual(self.row("LG22", "MZ_REF")["aligned_bp"], "200000")
        self.assertEqual(self.row("LG22_0.09-0.20Mb", "AC_E")["aligned_bp"], "110000")
        self.assertEqual([r["assembly"] for r in self.tracks if r["region"] == "LG15" and r["order"]],
                         ["MZ_REF", "MZ_B", "AC_E", "YH_C", "YH_D", "RC_F"])

    def test_gaps_and_tandem_repeats(self):
        self.assertEqual((self.row("LG22", "YH_C")["gaps"], self.row("LG22", "YH_C")["gap_bp"]), ("1", "2000"))
        self.assertEqual(self.row("LG22", "MZ_B")["gaps"], "0")
        if HAVE_NUMPY:
            self.assertEqual(self.row("LG22", "MZ_REF")["tandem_bp"], "10000")
            self.assertEqual(self.row("LG15", "MZ_REF")["tandem_bp"], "0")
            self.assertIn("the reference's tandem arrays (bins at least half tandem; Mb): 0.10-0.11", self.printed.getvalue())

    def test_blocks_are_clipped_to_the_zoom(self):
        rows = [r for r in read_tsv(self.out / "blocks.tsv") if r["region"] == "LG22_0.09-0.20Mb" and r["assembly"] == "YH_C"]
        self.assertEqual([(r["ts"], r["te"], r["in_track"]) for r in rows],
                         [("90000", "120000", "+"), ("120000", "180000", "-"), ("180000", "200000", "+")])
        self.assertEqual((rows[0]["qs"], rows[0]["qe"]), ("92000", "122000"))     # after the 2 kb gap

    def test_the_secondary_record_and_the_reverse_run_are_ignored(self):
        self.assertEqual(self.row("LG22", "MZ_B")["blocks"], "1")
        self.assertNotIn("MZ_B.asm5.rev.paf", json.dumps(json.loads((self.out / "run.json").read_text())["pafs"]))

    def test_a_dry_run_writes_nothing_and_a_second_run_never_overwrites(self):
        with contextlib.redirect_stdout(io.StringIO()) as out:
            self.assertEqual(ps.main(self.base + ["--stamp", "T2"], deps=self.deps), 0)
        self.assertFalse((self.out.parent / "T2").exists())
        self.assertIn("regions LG22, LG22:90000-210000;", out.getvalue())     # the candidate's chromosome and zoom
        self.assertIn("Libraries: matplotlib ", out.getvalue())
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()) as err:
            self.assertEqual(ps.main(self.base + ["--go", "--stamp", "T1"], deps=self.deps), 2)
        self.assertIn("never overwrites", err.getvalue())

    def test_only_and_no_sequences(self):
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            status = ps.main(self.base + ["--go", "--stamp", "T3", "--only", "YH_D", "--no-sequences"], deps=self.deps)
        self.assertEqual(status, 0)
        rows = read_tsv(self.out.parent / "T3" / "tracks.tsv")
        self.assertEqual({r["assembly"] for r in rows}, {"MZ_REF", "YH_D"})
        self.assertEqual({r["region"] for r in rows}, {"LG22", "LG22_0.09-0.20Mb"})
        self.assertEqual({r["tandem_bp"] for r in rows}, {""})

    def test_a_missing_genome_still_draws_the_blocks_and_fails_the_run(self):
        deps = pafkit.Deps(lambda a: self.deps.locate(a).with_name("absent.fna.gz") if a == "YH_C" else self.deps.locate(a),
                           {}, "MZ_REF")
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()) as err:
            status = ps.main(self.base + ["--go", "--stamp", "T4", "--region", "LG22"], deps=deps)
        self.assertEqual(status, 1)
        self.assertIn("YH_C (sequences not read; blocks drawn)", err.getvalue())
        self.assertEqual(self.row_of(self.out.parent / "T4", "YH_C")["note"], "sequences not read")

    def row_of(self, folder, asm):
        return next(r for r in read_tsv(folder / "tracks.tsv") if r["assembly"] == asm)

    @unittest.skipIf(sys.platform == "darwin", "fork-based workers: run on mzebra (Linux)")
    def test_parallel_reading_gives_the_same_tables(self):
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            status = ps.main(self.base + ["--go", "--stamp", "T5", "--max-jobs", "3", "--region", "LG22", "--region",
                                          "LG22:90000-", "--region", "LG15", "--region", "LG15:150000-"], deps=self.deps)
        self.assertEqual(status, 0)
        self.assertEqual((self.out.parent / "T5" / "tracks.tsv").read_text(), (self.out / "tracks.tsv").read_text())
        self.assertEqual((self.out.parent / "T5" / "blocks.tsv").read_text(), (self.out / "blocks.tsv").read_text())


if __name__ == "__main__":
    unittest.main()
