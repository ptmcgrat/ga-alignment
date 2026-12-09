"""Tests for scripts/inversion_junctions.py (zips 030, 031), on synthetic genomes whose junctions are built base by base.

A toy aligner stands in for minimap2: exact maximal matches on both strands, which is what minimap2 reports on
error-free sequence. Without -c (the self-homology map) it reports 90% of a match's bases as matching, standing in for
minimap2's seed cover; with -c, all of them. No real PAF, genome, minimap2 or ga_common is needed."""

import collections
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
import inversion_junctions as ij  # noqa: E402
import pafkit  # noqa: E402

HAVE_MPL = importlib.util.find_spec("matplotlib") is not None
COMP = bytes.maketrans(b"ACGTN", b"TGCAN")


def rc(s):
    return s.translate(COMP)[::-1]


# ---------------------------------------------------------------- a toy minimap2

def read_fa(path):
    out, name = [], None
    for line in Path(path).read_bytes().split(b"\n"):
        if line.startswith(b">"):
            name = line[1:].split()[0].decode()
            out.append([name, b""])
        elif line:
            out[-1][1] += line.strip()
    return [(n, s.upper()) for n, s in out]


def mems(q, t, minlen, k=16):
    """Maximal exact matches (qs, qe, ts, te) of q against t, each found once per diagonal."""
    index = collections.defaultdict(list)
    for i in range(len(t) - k + 1):
        index[t[i:i + k]].append(i)
    found, covered = [], collections.defaultdict(list)
    for i in range(len(q) - k + 1):
        for j in index.get(q[i:i + k], ()):
            d = j - i
            if any(a <= i < b for a, b in covered[d]):
                continue
            a, b = i, j
            while a > 0 and b > 0 and q[a - 1] == t[b - 1]:
                a, b = a - 1, b - 1
            e, f = i + k, j + k
            while e < len(q) and f < len(t) and q[e] == t[f]:
                e, f = e + 1, f + 1
            covered[d].append((a, e))
            if e - a >= minlen:
                found.append((a, e, b, f))
    return found


def hits(qname, q, tname, t, minlen, skip_self=False, cover=1.0):
    lines = []
    for strand, qq in (("+", q), ("-", rc(q))):
        for a, e, b, f in mems(qq, t, minlen):
            qs, qe = (a, e) if strand == "+" else (len(q) - e, len(q) - a)
            if skip_self and strand == "+" and qs == b and qe == f:
                continue
            n = e - a
            lines.append("\t".join(map(str, [qname, len(q), qs, qe, strand, tname, len(t), b, f, int(n * cover), n, 60,
                                             "tp:A:P", "cs:Z::{}".format(n)])))
    return lines


class ToyMinimap2(ij.Minimap2):
    def __init__(self):
        super().__init__("toy", 1)
        self.calls = []

    def run(self, args):
        args = [str(a) for a in args]
        self.calls.append(args)
        if args == ["--version"]:
            return "toy-1\n"
        files = [a for a in args if a.endswith(".fa")]
        if "-DP" in args:                                # the self-homology map, or two copies with -c
            recs = read_fa(files[0])
            cover = 1.0 if "-c" in args else 0.9
            return "\n".join(line for qn, qs in recs for tn, ts in recs
                             for line in hits(qn, qs, tn, ts, 100, skip_self=(qn == tn), cover=cover)) + "\n"
        targets, query = read_fa(files[0]), read_fa(files[1])
        return "\n".join(line for qn, qs in query for tn, ts in targets for line in hits(qn, qs, tn, ts, 30)) + "\n"


# ---------------------------------------------------------------- synthetic genomes

def setb(arr, i, ch):
    arr[i] = ord(ch)


def make_reference():
    rnd = random.Random(30)
    seq = lambda n: bytearray(rnd.choice(b"ACGT") for _ in range(n))
    a = seq(100_000)                                   # LG2: one inversion, an inverted repeat at its breakpoints
    r = bytes(seq(300))
    a[29_800:30_100] = r
    a[69_900:70_200] = rc(r)
    for i, ch in ((29_799, "C"), (70_200, "C"), (30_100, "A"), (69_899, "A")):
        setb(a, i, ch)                                 # the repeat ends exactly where designed
    b = seq(120_000)                                   # LG20: 20a [30k, 60k), 20b [60k, 90k)
    for i, ch in ((30_000, "A"), (59_999, "A"), (29_999, "C"), (60_000, "C"),     # clean junctions at 20a
                  (29_998, "G"), (29_997, "T"), (29_996, "A"),                    # 3 bp microhomology at 20a.1R|20b.2L
                  (89_999, "C"), (89_998, "G"), (89_997, "T"), (89_996, "C"), (90_000, "G"),
                  (29_993, "A"), (29_992, "C"), (90_005, "A")):                   # DT's junctions
        setb(b, i, ch)
    c = seq(80_000)                                    # LG15: a terminal candidate
    setb(c, 50_000, "A")
    setb(c, 79_999, "A")
    ins = bytearray(b"A" + bytes(seq(23)) + b"C")
    return {"NC_A": bytes(a), "NC_B": bytes(b), "NC_C": bytes(c)}, r, bytes(ins)


def assemble(ref, pieces):
    seq, blocks, q = bytearray(), [], 0
    for p in pieces:
        if isinstance(p, bytes):
            seq += p
            q += len(p)
            continue
        lo, hi, strand = p
        s = ref[lo:hi] if strand == "+" else rc(ref[lo:hi])
        blocks.append((q, q + len(s), strand, lo, hi))
        seq += s
        q += len(s)
    return bytes(seq), blocks


def flip(seq, blocks):
    n = len(seq)
    return rc(seq), [(n - qe, n - qs, "-" if st == "+" else "+", lo, hi) for qs, qe, st, lo, hi in blocks]


def paf_lines(qname, qlen, tname, tlen, blocks):
    return ["\t".join(map(str, [qname, qlen, qs, qe, st, tname, tlen, lo, hi, hi - lo, hi - lo, 60, "tp:A:P",
                                "cs:Z::{}".format(hi - lo)])) for qs, qe, st, lo, hi in blocks]


LABELS = {"NC_A": "LG2", "NC_B": "LG20", "NC_C": "LG15"}
UNITS = "unit\tchromosome\tbp1_start\tbp1_end\tbp2_start\tbp2_end\n2\tLG2\t29000\t31000\t69000\t71000\n" \
        "20a\tLG20\t29500\t30500\t59500\t60500\n20b\tLG20\t59500\t60500\t89500\t90500\n"
CANDS = "unit\tchromosome\tbp1\tbp2\nLG15c\tLG15\t50000\t70000\n"
ARGS = ["--min-contig", "20000", "--min-interior", "10000", "--min-background", "10000", "--flank-window", "20000",
        "--max-jump", "20000", "--min-segment", "5000", "--margin", "15000", "--anchor", "3000", "--slack", "1000",
        "--max-gap", "10000", "--map-flank", "2000", "--near", "500", "--cluster-gap", "5000", "--pad", "1000",
        "--end-distance", "2000", "--standard", "AC_STD", "--min-block", "2000"]
FAMILY = ("YH_A", "YH_B")       # one family unit in the tests: both are still mapped


def build_world(root):
    ref, rep, ins = make_reference()
    A, B, C = ref["NC_A"], ref["NC_B"], ref["NC_C"]
    x1, m, x3 = 30_000, 60_000, 90_000
    inv2 = [(0, 30_000, "+"), (30_000, 70_000, "-"), (70_000, 100_000, "+")]
    double = [(0, x1, "+"), (x1, m, "-"), (m, x3, "-"), (x3, 120_000, "+")]
    plan = {
        "YH_A": {"NC_A": inv2, "NC_B": double, "NC_C": [(0, 50_000, "+"), (50_000, 80_000, "-")]},
        "YH_B": {"NC_A": inv2, "NC_B": [(0, 120_000, "+")], "NC_C": [(0, 50_000, "+"), b"N" * 100, (50_000, 80_000, "-")]},
        "AS_E": {"NC_A": inv2, "NC_B": [(0, 120_000, "+")], "NC_C": [(0, 80_000, "+")]},
        "RC_D": {"NC_A": [(0, 100_000, "+")], "NC_B": [(0, x1, "+"), (x1, m, "-"), (m, 120_000, "+")], "NC_C": [(0, 80_000, "+")]},
        "DT_C": {"NC_A": [(0, 100_000, "+")], "NC_B": [(0, x1 - 7, "+"), (x1, m, "-"), ins, (m, x3 + 5, "-"), (x3, 120_000, "+")],
                 "NC_C": [(0, 80_000, "+")]},
        "AC_STD": {"NC_A": [(0, 100_000, "+")], "NC_B": [(0, 120_000, "+")], "NC_C": [(0, 80_000, "+")]},
        "MZ_STD": {"NC_B": [(0, 120_000, "+")], "NC_C": [(0, 80_000, "+")]},
        "YH_HAP": {"NC_B": [(0, 120_000, "+")]},           # one chromosome only, like YH_LG10Y
        "CV_F": {"NC_A": [(0, 31_000, "+"), (31_000, 34_000, "-"), (34_000, 100_000, "+")],   # two junctions 3 kb apart
                 "NC_B": [(0, 120_000, "+")], "NC_C": [(0, 80_000, "+")]},
    }
    genomes = root / "Genomes"
    scratch = root / "scratch"
    pw = scratch / "pairwise" / "PW_v1"
    pw.mkdir(parents=True)
    (genomes / "MZ_REF").mkdir(parents=True)
    with gzip.open(genomes / "MZ_REF" / "genome.fna.gz", "wb") as fh:
        for n, s in ref.items():
            fh.write(b">" + n.encode() + b" chromosome\n" + b"\n".join(s[i:i + 80] for i in range(0, len(s), 80)) + b"\n")
    (genomes / "MZ_REF" / "provenance.json").write_text(json.dumps(
        {"sequences": [{"name": n, "length": len(s), "chr_name": LABELS[n]} for n, s in ref.items()]}))
    manifest = ["run\tdirection\tpreset\tquery_id\ttarget_id\texit_status\tpaf"]
    for asm, chroms in plan.items():
        records, lines = {}, []
        for tname, pieces in chroms.items():
            seq, blocks = assemble(ref[tname], pieces)
            if asm == "AS_E" and tname == "NC_A":
                seq, blocks = flip(seq, blocks)           # stored reverse-complemented, like AS_Sanger's LG16 and LG22
            qname = "{}_{}".format(asm, LABELS[tname])
            records[qname] = seq
            lines += paf_lines(qname, len(seq), tname, len(ref[tname]), blocks)
        if asm == "MZ_STD":                               # one alignment with a 12 bp insertion at 69,500
            seq = A[:69_500] + b"ACGTACGTACGT" + A[69_500:]
            records["MZ_STD_LG2"] = seq
            lines.append("\t".join(map(str, ["MZ_STD_LG2", len(seq), 0, len(seq), "+", "NC_A", len(A), 0, len(A), len(A),
                                             len(seq), 60, "tp:A:P", "cs:Z::69500+acgtacgtacgt:30500"])))
        if asm == "YH_A":                                 # a secondary alignment at the first LG2 junction
            lines.append("YH_A_LG2\t100000\t29900\t30300\t+\tNC_B\t120000\t5000\t5400\t400\t400\t0\ttp:A:S\tcs:Z::400")
        (pw / "{}.asm5.paf".format(asm)).write_text("\n".join(lines) + "\n")
        (genomes / asm).mkdir()
        with gzip.open(genomes / asm / "genome.fna.gz", "wb") as fh:
            for n, s in records.items():
                fh.write(b">" + n.encode() + b"\n" + s + b"\n")
        manifest.append("{0}.asm5\tforward\tasm5\t{0}\tMZ_REF\t0\t{0}.asm5.paf".format(asm))
    (pw / "manifest.tsv").write_text("\n".join(manifest) + "\n")
    checks = scratch / "graph" / "GR_v1" / "checks" / "20261130-000000"
    checks.mkdir(parents=True)
    (checks / "inversions.tsv").write_text(
        "run\tassembly\tunit\tcall\tbp1_observed\tbp2_observed\n"
        "all\tYH_A\t2\tinverted\t29800-30100\t69900-70200\n"
        "all\tDT_C\t20a\tinverted\t50000-51000\t59000-61000\n"
        "subset\tYH_A\t2\tinverted\t1-2\t3-4\n")
    (root / "units.tsv").write_text(UNITS)
    (root / "cands.tsv").write_text(CANDS)
    deps = pafkit.Deps(lambda a: genomes / a / "genome.fna.gz", {}, "MZ_REF")
    deps.info = {"YH_A": {"submitter": "Georgia Institute of Technology"}, "YH_B": {"submitter": "Georgia Institute of Technology"}}
    return scratch, deps, rep, ins


# ---------------------------------------------------------------- unit tests

def blk(qs, qe, strand, ts, te, q="Q", t="T"):
    return {"qname": q, "qlen": 10_000_000, "qs": qs, "qe": qe, "strand": strand, "tname": t, "tlen": 10_000_000,
            "ts": ts, "te": te, "matches": te - ts, "block": te - ts, "tp": "P"}


class Breakpoints(unittest.TestCase):
    def test_shared_intervals_merge_and_name_both_units(self):
        units = [{"unit": "11a", "chromosome": "LG11", "bp1_start": 1, "bp1_end": 2, "bp2_start": 10, "bp2_end": 12, "kind": "published"},
                 {"unit": "11b", "chromosome": "LG11", "bp1_start": 10, "bp1_end": 12, "bp2_start": 20, "bp2_end": 22, "kind": "published"}]
        bps = ij.build_breakpoints(units)
        self.assertEqual([b["id"] for b in bps["LG11"]], ["11a.1", "11a.2/11b.1", "11b.2"])
        self.assertEqual(ij.bp_of_unit(bps)[("11b", 1)], "11a.2/11b.1")
        self.assertEqual(ij.units_in("11a.2/11b.1"), {"11a", "11b"})
        self.assertEqual(ij.nearest(bps["LG11"], 15, 4)[0]["id"], "11a.2/11b.1")
        self.assertIsNone(ij.nearest(bps["LG11"], 16, 3)[0])


class Junctions(unittest.TestCase):
    BPS = ij.build_breakpoints([{"unit": "u", "chromosome": "C", "bp1_start": 1000, "bp1_end": 1000, "bp2_start": 5000,
                                 "bp2_end": 5000, "kind": "published"}])["C"]

    def labels(self, blocks):
        js = ij.label_junctions(ij.find_junctions(blocks, 500), self.BPS, 100)
        return [(j["label"], [s["pos"] for s in j["sides"]]) for j in js]

    def test_a_plain_inversion(self):
        self.assertEqual(self.labels([blk(0, 1000, "+", 0, 1000), blk(1000, 5000, "-", 1000, 5000), blk(5000, 9000, "+", 5000, 9000)]),
                         [("u.1L|u.2L", [1000, 5000]), ("u.1R|u.2R", [1000, 5000])])

    def test_the_same_inversion_stored_reverse_complemented(self):
        n = 9000
        flipped = [blk(n - 9000, n - 5000, "-", 5000, 9000), blk(n - 5000, n - 1000, "+", 1000, 5000), blk(n - 1000, n, "-", 0, 1000)]
        self.assertEqual(sorted(x[0] for x in self.labels(flipped)), ["u.1L|u.2L", "u.1R|u.2R"])

    def test_nested_blocks_and_collinear_jumps_are_not_junctions(self):
        self.assertEqual(self.labels([blk(0, 4000, "+", 0, 4000), blk(100, 200, "+", 7000, 7100), blk(4100, 9000, "+", 4300, 9200)]), [])

    def test_a_block_aligned_elsewhere_is_bridged(self):
        blocks = [blk(0, 1000, "+", 0, 1000), blk(1000, 1300, "+", 8000, 8300), blk(1300, 5300, "-", 1000, 5000),
                  blk(5300, 9000, "+", 5000, 8700)]
        js = ij.label_junctions(ij.find_junctions(blocks, 500), self.BPS, 100)
        js = ij.bridge(js, self.BPS, 100, 1000, 500)
        roles = collections.Counter(j["role"] for j in js)
        self.assertEqual(roles["part of a bridged junction"], 2)
        bridged = [j for j in js if j["via"]]
        self.assertEqual(bridged[0]["label"], "u.1L|u.2L")
        self.assertTrue(ij.used(bridged[0]))

    def test_an_insertion_in_collinear_sequence_is_not_a_junction(self):
        blocks = [blk(0, 1000, "+", 0, 1000), blk(1000, 1300, "+", 8000, 8300), blk(1300, 5000, "+", 1000, 4700)]
        js = ij.bridge(ij.label_junctions(ij.find_junctions(blocks, 500), self.BPS, 100), self.BPS, 100, 1000, 500)
        self.assertTrue(all(j["role"] == "interposed block in collinear sequence" for j in js))
        self.assertFalse(any(ij.used(j) for j in js))


class Structure(unittest.TestCase):
    def test_pick_follows_the_anchor_diagonal(self):
        # the window starts at 400 on the assembly and region s1 at 5300; the anchor's diagonal is ref - query = 5000
        a = blk(0, 1000, "+", 5000, 6000)
        good = {"tname": "s1", "strand": "+", "qs": 0, "qe": 620, "ts": 100, "te": 720}
        off = {"tname": "s1", "strand": "+", "qs": 300, "qe": 900, "ts": 2000, "te": 2600}
        self.assertIs(ij.pick([good, off], "s1", a, "end", 400, 2000, 5300, 50, 100), good)
        split = {"tname": "s1", "strand": "+", "qs": 680, "qe": 900, "ts": 780, "te": 1000}    # 60 bp further on
        far = {"tname": "s1", "strand": "+", "qs": 1300, "qe": 1500, "ts": 1400, "te": 1600}  # 400 bp beyond
        self.assertIs(ij.pick([good, split, far], "s1", a, "end", 400, 2000, 5300, 50, 100), split)
        self.assertIsNone(ij.pick([far], "s1", a, "end", 400, 2000, 5300, 50, 100))      # not from the anchor
        b = blk(1500, 3000, "-", 9000, 10500)          # the second anchor, reversed: query + ref = 12000 at its start
        h2 = {"tname": "s2", "strand": "-", "qs": 1000, "qe": 1900, "ts": 500, "te": 1400}
        self.assertIs(ij.pick([h2], "s2", b, "start", 400, 2400, 9200, 50, 100), h2)

    def test_lost_duplicated_and_neither(self):
        self.assertEqual(ij.breakpoint_result({"pos": 100, "h": 0}, {"pos": 107, "h": 0})[2], "lost 7 bp")
        self.assertEqual(ij.breakpoint_result({"pos": 105, "h": 0}, {"pos": 100, "h": 0})[2], "duplicated 5 bp")
        self.assertEqual(ij.breakpoint_result({"pos": 100, "h": 3}, {"pos": 97, "h": 3})[2],
                         "none lost or duplicated (within the homology)")
        self.assertEqual(ij.breakpoint_result({"pos": 100, "h": 2}, {"pos": 110, "h": 3})[2], "lost 10-15 bp")
        self.assertEqual(ij.breakpoint_result(None, {"pos": 1, "h": 0})[2], "one side only (R)")

    def test_carriers_without_a_junction_are_listed(self):
        calls = [{"assembly": "CV_X", "unit": "20a", "chromosome": "LG20", "call": "inverted", "bp1_observed": "1-2", "bp2_observed": ""},
                 {"assembly": "CV_X", "unit": "20b", "chromosome": "LG20", "call": "inverted", "bp1_observed": "", "bp2_observed": "5-6"},
                 {"assembly": "MZ_X", "unit": "20a", "chromosome": "LG20", "call": "normal"}]
        unit_bp = {("20a", 1): "20a.1", ("20a", 2): "20a.2/20b.1", ("20b", 1): "20a.2/20b.1", ("20b", 2): "20b.2"}
        sides = {("CV_X", "20a.1"): {"L": [{"pos": 1}], "R": []}}
        rows = ij.missing_junctions(calls, sides, unit_bp, {("CV_X", "20b"): {"bp2_observed": "7-8"}})
        self.assertEqual([(r["breakpoint"], r["result"]) for r in rows],
                         [("20a.2/20b.1", "no junction found"), ("20b.2", "no junction found")])
        self.assertEqual(rows[1]["graph"], "20b: graph 7-8")

    def test_natural_order(self):
        self.assertEqual(sorted(["LG20", "LG2", "LG15", "LG10"], key=ij.chrom_key), ["LG2", "LG10", "LG15", "LG20"])
        self.assertEqual(sorted(["20a", "9", "LG15c", "11b", "2", "11a"], key=ij.unit_key), ["2", "9", "11a", "11b", "20a", "LG15c"])

    def test_classes(self):
        self.assertEqual(ij.junction_class(0, 0, 0, 20), "clean join")
        self.assertEqual(ij.junction_class(20, 0, 0, 20), "microhomology")
        self.assertEqual(ij.junction_class(21, 0, 0, 20), "longer homology")
        self.assertEqual(ij.junction_class(0, 5, 0, 20), "inserted sequence")
        self.assertEqual(ij.junction_class(0, 5, 2, 20), "assembly gap")


class StandardArrangement(unittest.TestCase):
    REC = {"qname": "q", "qs": 1000, "qe": 1110, "strand": "+", "ts": 0, "te": 100, "cs": ":40*ag:9+tt:20-ccc:10*an:16"}

    def test_cs_window(self):
        self.assertEqual(ij.cs_window(self.REC, 30, 100), (1, 1, ["+2@50", "-3@70"]))
        self.assertEqual(ij.cs_window(self.REC, 0, 40), (0, 0, []))

    def test_lift_both_strands(self):
        self.assertEqual(ij.lift(self.REC, 45), 1045)          # before the insertion
        self.assertEqual(ij.lift(self.REC, 55), 1057)          # after it
        self.assertEqual(ij.lift(self.REC, 71), 1072)          # inside the deletion: the base before
        rev = dict(self.REC, strand="-")
        self.assertEqual(ij.lift(rev, 0), 1109)


class Repeats(unittest.TestCase):
    def test_inverted_repeat_at_both_breakpoints_counted_once(self):
        regions = [{"name": "a", "sequence": "S", "start": 1000, "end": 2000, "orientation": "+", "marks": [(100, 100), (500, 500)]},
                   {"name": "b", "sequence": "S", "start": 9000, "end": 10000, "orientation": "-", "marks": [(400, 400)]}]
        h = {"qname": "a", "qs": 450, "qe": 750, "tname": "b", "ts": 300, "te": 600, "strand": "-", "matches": 270, "block": 300}
        back = dict(h, qname="b", qs=300, qe=600, tname="a", ts=450, te=750)
        local = {"qname": "a", "qs": 800, "qe": 900, "tname": "a", "ts": 850, "te": 950, "strand": "+", "matches": 90, "block": 100}
        rows, elsewhere = ij.classify_repeats([h, back, local], regions, 100)
        self.assertEqual((len(rows), elsewhere), (1, 1))         # the local repeat lies away from both marks: counted
        r = rows[0]
        self.assertEqual((r["class"], r["at_marks"], r["copy1"], r["copy2"], r["seed_cover"], r["identity"]),
                         ("inverted repeat", "both", "S:1450-1750", "S:9400-9700", "0.900", ""))

    def test_the_nearest_of_several_marks(self):
        self.assertEqual(ij.mark_distance([(100, 100), (500, 600)], 650, 700), 50)
        self.assertEqual(ij.mark_distance([(100, 100), (500, 600)], 0, 90), 10)
        self.assertEqual(ij.mark_distance([(100, 100), (500, 600)], 90, 110), 0)

    def test_close_junctions_share_one_region(self):
        seqs = {"q": bytes(100_000), "r": bytes(50_000)}
        marks = [("q", 33_000, 33_000, "2.1R|2.1R"), ("q", 30_000, 30_010, "2.1L|2.1L"), ("q", 70_000, 70_300, "2.1L|2.2L"),
                 ("r", 1_000, 1_000, "2.1L|2.2L")]
        regions = ij.junction_regions(marks, seqs, 2_000)
        got = [(r["name"], r["sequence"], r["start"], r["end"], r["marks"]) for r in regions]
        self.assertEqual(got, [("2.1L|2.1L+1", "q", 28_000, 35_000, [(2_000, 2_010), (5_000, 5_000)]),
                               ("2.1L|2.2L#1", "q", 68_000, 72_300, [(2_000, 2_300)]),
                               ("2.1L|2.2L#2", "r", 0, 3_000, [(1_000, 1_000)])])
        self.assertEqual(len(regions[0]["seq"]), 7_000)
        q = sorted((r["start"], r["end"]) for r in regions if r["sequence"] == "q")
        self.assertTrue(all(a[1] <= b[0] for a, b in zip(q, q[1:])))      # no two regions of a sequence overlap

    def test_reference_regions_by_breakpoint(self):
        marks = [(9_100, 9_200, "x.1"), (1_000, 1_300, "2.1"), (1_500, 1_500, "2.1"), (9_000, 9_000, "2.1"),
                 (20_000, 20_000, "2.1"), (1_500, 1_500, "2.1")]
        c = ij.map_centers(marks, 4_000, "LG2", "NC_A")
        self.assertEqual([(x["name"], x["lo"], x["hi"], x["marks"]) for x in c],
                         [("2.1#1", 1_000, 1_500, [(1_000, 1_300), (1_500, 1_500)]),
                          ("2.1+x.1", 9_000, 9_200, [(9_000, 9_000), (9_100, 9_200)]),
                          ("2.1#2", 20_000, 20_000, [(20_000, 20_000)])])
        self.assertEqual(ij.map_centers([(5, 5, "2.1")], 10, "LG2", "NC_A")[0]["name"], "2.1")


class Maps(unittest.TestCase):
    """One map at a time, as the workers run them."""

    def task(self, work, mm, regions=None):
        rnd = random.Random(31)
        rand = lambda n: bytes(rnd.choice(b"ACGT") for _ in range(n))
        r = rand(400)                       # the copies end exactly: the bases beyond them do not match
        seq1 = rand(2_999) + b"A" + r + b"C" + rand(2_999)
        seq2 = rand(2_999) + b"C" + rc(r) + b"A" + rand(2_999)
        regions = regions or [{"name": "a", "sequence": "S", "start": 0, "end": len(seq1), "orientation": "+",
                               "marks": [(3_100, 3_100)], "seq": seq1},
                              {"name": "b", "sequence": "S", "start": 50_000, "end": 50_000 + len(seq2), "orientation": "+",
                               "marks": [(3_300, 3_300)], "seq": seq2}]
        return {"chromosome": "LG2", "kind": "reference", "assembly": "REF", "regions": regions, "mm": mm, "near": 500,
                "pair_limit": 5, "work": str(work)}

    def test_a_map_with_a_pair_aligned_base_by_base(self):
        with tempfile.TemporaryDirectory() as d:
            out = ij.map_worker(self.task(Path(d) / "m", ToyMinimap2()))
            self.assertFalse((Path(d) / "m").exists())                       # cleaned up when done
        self.assertEqual((out["status"], out["regions"], out["bases"], out["pairs_aligned"]), ("done", 2, 12_800, 1))
        r = next(x for x in out["repeats"] if x["class"] == "inverted repeat")
        self.assertEqual((r["at_marks"], r["length"], r["seed_cover"], r["identity"], r["pair"]),
                         ("both", 400, "0.900", "1.000", "aligned 400 bp"))
        self.assertNotIn("_copies", r)
        self.assertTrue(out["plot"] and all(len(x) == 7 for x in out["plot"]))

    def test_beyond_the_pair_limit_nothing_is_aligned(self):
        with tempfile.TemporaryDirectory() as d:
            t = self.task(Path(d) / "m", ToyMinimap2())
            t["pair_limit"] = 0
            out = ij.map_worker(t)
        r = next(x for x in out["repeats"] if x["class"] == "inverted repeat")
        self.assertEqual((r["identity"], r["pair"], out["pairs_aligned"]), ("", "not aligned (beyond the 0 longest)", 0))

    def test_a_map_that_runs_too_long_is_stopped_and_kept(self):
        class Slow(ToyMinimap2):
            def selfmap(self, fasta):
                raise ij.TimedOut("stopped after 5 s")
        with tempfile.TemporaryDirectory() as d:
            out = ij.map_worker(self.task(Path(d) / "m", Slow()))
            self.assertTrue((Path(d) / "m" / "regions.fa").exists())        # its input stays for a look
        self.assertEqual((out["status"], out["repeats"], out["plot"]), ("stopped after 5 s", [], []))
        self.assertIn("stopped after 5 s", out["error"])

    def test_a_pair_that_runs_too_long_leaves_the_map_done(self):
        class SlowPair(ToyMinimap2):
            def pairmap(self, fasta):
                raise ij.TimedOut("stopped after 5 s")
        with tempfile.TemporaryDirectory() as d:
            out = ij.map_worker(self.task(Path(d) / "m", SlowPair()))
        r = next(x for x in out["repeats"] if x["class"] == "inverted repeat")
        self.assertEqual((out["status"], r["identity"], r["pair"], out["pairs_aligned"]), ("done", "", "stopped after 5 s", 0))

    @unittest.skipIf(sys.platform == "darwin", "fork is unsafe on macOS; the script runs, and this test runs, on mzebra")
    def test_maps_run_in_parallel(self):
        with tempfile.TemporaryDirectory() as d:
            tasks = [self.task(Path(d) / "m1", ToyMinimap2()), self.task(Path(d) / "m2", ToyMinimap2())]
            tasks[1]["kind"] = "junctions"
            outs = ij.run_all(ij.map_worker, tasks, 2)
        self.assertEqual([(o["arrangement"], o["status"], o["pairs_aligned"]) for o in outs],
                         [("reference", "done", 1), ("junctions", "done", 1)])

    def test_minimap2_calls_are_stopped_after_the_limit(self):
        with self.assertRaises(ij.TimedOut) as err:
            ij.Minimap2("sleep", 1, timeout=1).run(["5"])
        self.assertEqual(str(err.exception), "stopped after 1 s")
        self.assertEqual(ij.Minimap2.SELFMAP, ["-DP", "-k19", "-w19", "-m200"])     # the cookbook's recipe exactly
        self.assertEqual(ij.Minimap2.PAIRMAP, ["-c", "-DP", "-k19", "-w19", "-m200"])


class ReadSequences(unittest.TestCase):
    def test_only_the_named_ones(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "g.fa.gz"
            with gzip.open(path, "wb") as fh:
                fh.write(b">a x\nAC\ngt\n>b\nTT\n>c\nGG\n")
            self.assertEqual(ij.read_sequences(path, ["a", "c"]), {"a": b"ACgt", "c": b"GG"})
            self.assertEqual(ij.read_sequences(path, ["a"]), {"a": b"ACgt"})


# ---------------------------------------------------------------- the whole package

class Package(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        root = Path(cls.tmp.name)
        cls.scratch, cls.deps, cls.repeat, cls.ins = build_world(root)
        cls.argv = ["--scratch", str(cls.scratch), "--units", str(root / "units.tsv"), "--candidates", str(root / "cands.tsv")] + ARGS
        if not HAVE_MPL:
            cls.argv.append("--no-plots")
        cls.mm = ToyMinimap2()
        cls.families = ij.pl.FAMILIES
        ij.pl.FAMILIES = cls.families + (FAMILY,)
        try:
            with contextlib.redirect_stdout(io.StringIO()) as out, contextlib.redirect_stderr(io.StringIO()):
                cls.status = ij.main(cls.argv + ["--go", "--stamp", "20261208-000000"], deps=cls.deps, mm=cls.mm)
        finally:
            ij.pl.FAMILIES = cls.families
        cls.out = cls.scratch / "pairwise" / "PW_v1" / "junctions" / "20261208-000000"
        cls.printed = out.getvalue()
        cls.tables = {n: pafkit.read_table(cls.out / (n + ".tsv")) for n in
                      ("calls", "junctions", "breakpoints", "sharing", "standard", "repeats", "candidates", "maps")}

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def row(self, table, **kw):
        rows = [r for r in self.tables[table] if all(r[k] == v for k, v in kw.items())]
        self.assertEqual(len(rows), 1, (table, kw, rows))
        return rows[0]

    def test_ran_cleanly(self):
        self.assertEqual(self.status, 0, self.printed)
        self.assertRegex(self.printed, r"self-test ok: inverted copy found \(5\d\d bp\); pair alignment identity 1.000; "
                                       r"realignment found")
        self.assertFalse((self.out / "work").exists())
        self.assertFalse((self.out / "stopped_maps").exists())
        run = json.loads((self.out / "run.json").read_text())
        self.assertEqual((run["minimap2"], run["errors"], run["timeout_s"]), ("toy-1", [], 600))
        self.assertEqual((run["selfmap"], run["pairmap"]), (ij.Minimap2.SELFMAP, ij.Minimap2.PAIRMAP))
        maps = [c for c in self.mm.calls if "-DP" in c and "-c" not in c]
        pairs = [c for c in self.mm.calls if "-DP" in c and "-c" in c]
        self.assertTrue(maps and pairs and any("asm5" in c for c in self.mm.calls))
        self.assertIn("maps: {0} of {0} done".format(len(self.tables["maps"])), self.printed)

    def test_calls(self):
        calls = {(r["assembly"], r["unit"]): r["call"] for r in self.tables["calls"]}
        self.assertEqual(calls[("YH_A", "2")], "inverted")
        self.assertEqual(calls[("AS_E", "2")], "inverted")
        self.assertEqual(calls[("MZ_STD", "20a")], "normal")
        self.assertEqual((calls[("RC_D", "20a")], calls[("RC_D", "20b")]), ("inverted", "normal"))
        self.assertEqual((calls[("DT_C", "20a")], calls[("DT_C", "20b")]), ("inverted", "inverted"))
        self.assertEqual((calls[("YH_A", "LG15c")], calls[("MZ_STD", "LG15c")]), ("inverted", "normal"))
        self.assertEqual(self.row("calls", assembly="YH_A", unit="2")["graph_call"], "inverted")

    def test_an_assembly_holding_one_chromosome(self):
        calls = {(r["assembly"], r["unit"]): r["call"] for r in self.tables["calls"]}
        self.assertEqual((calls[("YH_HAP", "2")], calls[("YH_HAP", "20a")]), ("not on this chromosome", "normal"))
        self.assertEqual({r["breakpoint"] for r in self.tables["standard"] if r["assembly"] == "YH_HAP"},
                         {"20a.1", "20a.2/20b.1", "20b.2"})
        self.assertFalse([c for c in self.tables["candidates"] if c["assembly"] == "YH_HAP"])

    def test_junction_labels_of_a_double_inversion(self):
        labels = sorted(r["label"] for r in self.tables["junctions"] if r["assembly"] == "YH_A" and r["chromosome"] == "LG20")
        self.assertEqual(labels, ["20a.1L|20a.2/20b.1L", "20a.1R|20b.2L", "20a.2/20b.1R|20b.2R"])

    def test_inverted_repeat_junctions_have_longer_homology(self):
        r = self.row("junctions", assembly="YH_A", label="2.1L|2.2L")
        self.assertEqual((r["class"], r["homology_bp"], r["side1_pos"], r["side2_pos"]), ("longer homology", "300", "30100", "70200"))
        self.assertEqual(r["secondary_at_junction"], "1")
        r = self.row("junctions", assembly="YH_A", label="2.1R|2.2R")
        self.assertEqual((r["homology_bp"], r["side1_pos"], r["side2_pos"]), ("300", "29800", "69900"))

    def test_a_reverse_complemented_carrier_gives_the_same_junctions(self):
        for label in ("2.1L|2.2L", "2.1R|2.2R"):
            a, e = self.row("junctions", assembly="YH_A", label=label), self.row("junctions", assembly="AS_E", label=label)
            self.assertEqual((a["side1_pos"], a["side2_pos"], a["homology_bp"]), (e["side1_pos"], e["side2_pos"], e["homology_bp"]))

    def test_clean_join_microhomology_and_insertion(self):
        r = self.row("junctions", assembly="RC_D", label="20a.1L|20a.2/20b.1L")
        self.assertEqual((r["class"], r["side1_pos"], r["side2_pos"]), ("clean join", "30000", "60000"))
        r = self.row("junctions", assembly="YH_A", label="20a.1R|20b.2L")
        self.assertEqual((r["class"], r["homology_bp"], r["homology_seq"], r["side1_pos"], r["side2_pos"]),
                         ("microhomology", "3", "GCA", "29997", "90000"))
        r = self.row("junctions", assembly="DT_C", label="20a.1R|20b.2L")
        self.assertEqual((r["class"], r["inserted_bp"]), ("inserted sequence", "25"))
        r = self.row("junctions", assembly="YH_B", label="LG15c.1L|LG15c.2L")
        self.assertEqual((r["class"], r["inserted_bp"], r["n_near_junction"]), ("assembly gap", "100", "100"))

    def test_lost_and_duplicated_bases(self):
        self.assertEqual(self.row("breakpoints", assembly="DT_C", breakpoint="20a.1")["result"], "lost 7 bp")
        self.assertEqual(self.row("breakpoints", assembly="DT_C", breakpoint="20b.2")["result"], "duplicated 5 bp")
        self.assertEqual(self.row("breakpoints", assembly="DT_C", breakpoint="20a.2/20b.1")["result"], "none lost or duplicated")
        self.assertEqual(self.row("breakpoints", assembly="YH_A", breakpoint="20a.1")["result"],
                         "none lost or duplicated (within the homology)")
        self.assertEqual(self.row("breakpoints", assembly="RC_D", breakpoint="20a.1")["result"], "none lost or duplicated")

    def test_graph_comparison(self):
        self.assertEqual(self.row("breakpoints", assembly="YH_A", breakpoint="2.1")["graph"], "2: agree")
        self.assertEqual(self.row("breakpoints", assembly="DT_C", breakpoint="20a.1")["graph"], "20a: differ by 20,000 bp")

    def test_sharing_by_position(self):
        g = [r for r in self.tables["sharing"] if r["label"] == "20a.1L|20a.2/20b.1L"]
        self.assertEqual([(r["group"], r["assemblies"], r["nearest_group"]) for r in g],
                         [("A", "RC_D,YH_A", "B (7 bp)"), ("B", "DT_C", "A (7 bp)")])
        g = self.row("sharing", label="2.1L|2.2L")
        self.assertEqual((g["assemblies"], g["n_species"], g["families"]), ("AS_E,YH_A,YH_B", "2", "2"))   # YH_A, YH_B: one family
        self.assertEqual(self.row("junctions", assembly="RC_D", label="20a.1L|20a.2/20b.1L")["sharing_group"], "A")

    def test_the_standard_arrangement(self):
        r = self.row("standard", assembly="MZ_STD", breakpoint="2.2")
        self.assertEqual((r["spanned"], r["indels"]), ("yes", "+12@69500"))
        r = self.row("standard", assembly="AC_STD", breakpoint="20a.1")
        self.assertEqual((r["spanned"], r["indels"], r["substitutions"]), ("yes", "none", "0"))
        self.assertFalse([r for r in self.tables["standard"] if r["assembly"] == "YH_A" and r["breakpoint"] == "2.1"])

    def test_repeats_in_both_arrangements(self):
        ir = [r for r in self.tables["repeats"] if r["chromosome"] == "LG2" and r["class"] == "inverted repeat" and r["at_marks"] == "both"]
        kinds = {(r["arrangement"], r["assembly"]) for r in ir}
        self.assertIn(("reference", "MZ_REF"), kinds)
        self.assertIn(("standard", "AC_STD"), kinds)
        self.assertIn(("junctions", "YH_A"), kinds)
        ref = next(r for r in ir if r["arrangement"] == "reference")
        self.assertEqual((ref["length"], ref["copy1"], ref["copy2"]), ("300", "NC_A:29800-30100", "NC_A:69900-70200"))
        self.assertEqual((ref["seed_cover"], ref["identity"], ref["pair"]), ("0.900", "1.000", "aligned 300 bp"))
        self.assertFalse([r for r in self.tables["repeats"] if r["chromosome"] == "LG20" and r["at_marks"] == "both"])

    def test_every_assembly_with_a_junction_is_mapped(self):
        lg2 = {(r["arrangement"], r["assembly"]): r for r in self.tables["maps"] if r["chromosome"] == "LG2"}
        for asm in ("YH_A", "YH_B", "AS_E", "CV_F"):                   # YH_A and YH_B are one family unit here
            self.assertEqual(lg2[("junctions", asm)]["status"], "done")
        self.assertEqual((lg2[("reference", "MZ_REF")]["regions"], lg2[("standard", "AC_STD")]["regions"]), ("2", "2"))
        self.assertEqual({r["status"] for r in self.tables["maps"]}, {"done"})

    def test_close_junctions_share_one_map_region(self):
        cv = self.row("maps", chromosome="LG2", arrangement="junctions", assembly="CV_F")
        js = [r for r in self.tables["junctions"] if r["assembly"] == "CV_F" and r["junction_id"]]
        self.assertEqual(sorted(r["label"] for r in js), ["2.1L|2.1L", "2.1R|2.1R"])
        span = max(int(r["query_end"]) for r in js) - min(int(r["query_start"]) for r in js)    # about 3 kb apart
        self.assertEqual((cv["regions"], cv["bases"]), ("1", str(span + 2 * 2_000)))
        self.assertFalse([r for r in self.tables["repeats"] if r["copy1"] == r["copy2"]])     # no overlap read as a repeat

    def test_candidate_evidence(self):
        c = self.row("candidates", candidate="LG15c", assembly="YH_A")
        self.assertEqual((c["call"], c["labels"], c["submitter"]), ("inverted", "LG15c.1L|LG15c.2L", "Georgia Institute of Technology"))
        self.assertIn("reference chromosome end", c["inverted_reaches"])
        self.assertEqual(self.row("candidates", candidate="LG15c", assembly="MZ_STD")["call"], "normal")

    def test_sequences_summary_and_figures(self):
        fasta = (self.out / "inserted.fa").read_bytes()
        self.assertIn(self.ins, fasta)
        self.assertIn(b"N" * 100, fasta)
        self.assertIn(b">YH_A 2.1L|2.2L YH_A_LG2:", (self.out / "junctions.fa").read_bytes())
        summary = (self.out / "summary.md").read_text()
        for heading in ("## Calls", "## Junctions by label", "## Breakpoints", "## Sharing", "## The standard arrangement",
                        "## Self-homology maps", "## Repeats at the breakpoints", "## Candidates", "## Read these first"):
            self.assertIn(heading, summary)
        views = (self.out / "junction_views.txt").read_text()
        self.assertIn("**YH_A 20a.1R|20b.2L** (microhomology", views)
        if HAVE_MPL:
            self.assertTrue((self.out / "dotplots" / "LG2.png").exists())

    def test_maps_that_run_too_long_are_stopped_and_reported(self):
        class Slow(ToyMinimap2):
            def selfmap(self, fasta):
                if "maps" in Path(fasta).parts:
                    raise ij.TimedOut("stopped after 600 s")
                return super().selfmap(fasta)

            def realign(self, targets, query):
                if "CV_F" in Path(query).parts:
                    raise ij.TimedOut("stopped after 600 s")
                return super().realign(targets, query)
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()) as err:
            self.assertEqual(ij.main(self.argv + ["--go", "--stamp", "20261208-000003"], deps=self.deps, mm=Slow()), 1)
        out = self.out.parent / "20261208-000003"
        maps = pafkit.read_table(out / "maps.tsv")
        self.assertEqual({r["status"] for r in maps}, {"stopped after 600 s"})
        self.assertEqual(len(list((out / "stopped_maps").glob("*.fa"))), len(maps))
        self.assertTrue((out / "stopped_maps" / "LG2_junctions_CV_F.fa").exists())
        junctions = pafkit.read_table(out / "junctions.tsv")
        self.assertEqual(len(junctions), len(self.tables["junctions"]))                     # the rest is complete
        self.assertEqual({r["realigned"] for r in junctions if r["assembly"] == "CV_F" and r["junction_id"]},
                         {"no: stopped after 600 s"})
        self.assertIn("Not done", (out / "summary.md").read_text())
        printed = err.getvalue()
        self.assertIn("ERROR self-homology map LG2 reference MZ_REF: minimap2 stopped after 600 s", printed)
        self.assertIn("ERROR realignment CV_F 2.1L|2.1L CV_F_LG2: no: stopped after 600 s", printed)

    def test_a_minimap2_that_misbehaves_stops_the_run(self):
        class Broken(ToyMinimap2):
            def selfmap(self, fasta):
                return ""
        with contextlib.redirect_stdout(io.StringIO()) as out, contextlib.redirect_stderr(io.StringIO()):
            self.assertEqual(ij.main(self.argv + ["--go", "--stamp", "20261208-000002"], deps=self.deps, mm=Broken()), 2)
        self.assertIn("self-test FAILED: inverted copy NOT FOUND", out.getvalue())
        self.assertFalse((self.out.parent / "20261208-000002").exists())

    def test_never_overwrites_and_dry_run_writes_nothing(self):
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            self.assertEqual(ij.main(self.argv + ["--go", "--stamp", "20261208-000000"], deps=self.deps, mm=ToyMinimap2()), 2)
            self.assertEqual(ij.main(self.argv + ["--stamp", "20261208-000001"], deps=self.deps, mm=ToyMinimap2()), 0)
        self.assertFalse((self.out.parent / "20261208-000001").exists())


if __name__ == "__main__":
    unittest.main()
