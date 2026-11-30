"""Tests for scripts/check_graph.py, on a synthetic 40 kb graph with an inversion (scaled down from LG9)."""

import contextlib
import datetime
import gzip
import io
import json
import random
import sys
import tarfile
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import check_graph as cg  # noqa: E402
import pafkit  # noqa: E402

random.seed(11)
N, L = 400, 100                                   # 400 nodes of 100 bp: a 40 kb reference
NODES = {str(i): bytes(random.choice(b"ACGT") for _ in range(L)) for i in range(1, N + 1)}
SKIP = set(range(351, 361))                       # reference 35,000-36,000 bp: visited by no other walk
REF_WALK = "".join(">%d" % i for i in range(1, N + 1))
A_WALK = ("".join(">%d" % i for i in range(1, 142)) + "".join("<%d" % i for i in range(300, 141, -1))
          + "".join(">%d" % i for i in range(301, N + 1) if i not in SKIP))      # inverted over 14,100-30,000
B_WALK = "".join(">%d" % i for i in range(1, N + 1) if i not in SKIP)
SCALED = ["--gap", "1000", "--min-block", "500", "--min-contig", "2000", "--min-segment", "1000", "--max-jump", "10000",
          "--flank-window", "2000", "--min-background", "500", "--min-interior", "1000", "--refonly-min", "300"]


def gz(path, text):
    Path(path).write_bytes(gzip.compress(text.encode()))


def beds(path, folder, rows):
    with tarfile.open(path, "w:gz") as tar:
        data = "".join("\t".join(map(str, r)) + "\n" for r in rows).encode()
        info = tarfile.TarInfo("{}/MZ_B.bed".format(folder))
        info.size = len(data)
        tar.addfile(info, io.BytesIO(data))


class Fixture(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root = self.root = Path(tmp.name)
        graph = {"nodes": NODES, "walks": [], "reference": "MZ_REF", "edges": 0}
        spelled = {w: cg.spell(cg.steps(w), NODES) for w in (REF_WALK, A_WALK, B_WALK)}
        self.genomes = {"MZ_REF": {"R9": spelled[REF_WALK]}, "YH_A": {"a9": spelled[A_WALK]},
                        "MZ_B": {"b9": spelled[B_WALK], "bX": b"ACGT" * 125}}
        # the reference genome, with provenance labels
        ref_dir = root / "Genomes" / "MZ_REF" / "GCA_1.1"
        ref_dir.mkdir(parents=True)
        (ref_dir / "provenance.json").write_text(json.dumps({"sequences": [{"name": "R9", "length": N * L, "chr_name": "LG9"}]}))
        # the run folder
        run = self.run = root / "scratch" / "graph" / "GR_v1" / "LG9"
        out, stats = run / "out", run / "out" / "LG9.stats"
        stats.mkdir(parents=True)
        (run / "fasta").mkdir()
        lines = []
        for sample, seqs in self.genomes.items():
            fasta = run / "fasta" / (sample + ".fa")
            fasta.write_bytes(b"".join(b">%s\n%s\n" % (n.encode(), s) for n, s in seqs.items()))
            lines.append("{}\t{}".format(sample, fasta))
        (run / "seqfile.txt").write_text("\n".join(lines) + "\n")
        (run / "run.json").write_text(json.dumps([{"exit_status": 0, "wall_s": 60, "cpu_s": 7200, "largest_process_peak_gb": 1.0}]))
        walks = [("MZ_REF", "R9", REF_WALK), ("YH_A", "a9", A_WALK), ("MZ_B", "b9", B_WALK)]
        gfa = "H\tVN:Z:1.1\tRS:Z:MZ_REF\n" + "".join("S\t{}\t{}\n".format(n, s.decode()) for n, s in NODES.items()) + \
            "L\t1\t+\t2\t+\t0M\n" + "".join("W\t{}\t0\t{}\t0\t{}\t{}\n".format(s, c, len(cg.spell(cg.steps(w), NODES)), w) for s, c, w in walks)
        gz(out / "LG9.full.gfa.gz", gfa)
        gz(out / "LG9.gfa.gz", gfa)
        sizes = {(s, c): len(seq) for s, seqs in self.genomes.items() for c, seq in seqs.items()}
        gz(out / "LG9.input-contig-sizes.tsv.gz", "#event\tpansn_prefix\tbase_contig\toffset\tlength\n" + "".join(
            "{}\t{}#0\t{}\t0\t{}\n".format(s, s, c, n) for (s, c), n in sizes.items()))
        rows = [(s, c, "R9" if c != "bX" else "_NONE_", n, n if c != "bX" else 0, 1 if c != "bX" else 0) for (s, c), n in sizes.items()]
        gz(stats / "clipped-by-input-contig.tsv.gz", "# test\n#genome\tcontig\tref_chrom\tinput_bp\tfull_bp\tfull_frags\tclip_bp\tclip_frags\n"
           + "".join("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n".format(s, c, r, n, b, f, b, f) for s, c, r, n, b, f in rows))
        (stats / "clipped-by-reference-contig.tsv").write_text(
            "# test\n#ref_chrom\tgenome\tcontigs\tinput_bp\tfull_bp\tfull_frags\tclip_bp\tclip_frags\n" + "".join(
                "{}\t{}\t1\t{}\t{}\t{}\t{}\t{}\n".format(r, s, n, b, f, b, f) for s, c, r, n, b, f in rows))
        beds(stats / "clipped.full.beds.tar.gz", "clipped.full.beds", [("bX", 0, 500, "unassigned")])
        beds(stats / "clipped.beds.tar.gz", "clipped.beds", [("bX", 0, 500, "unassigned")])
        (stats / "clipped-by-genome.tsv").write_text("#genome\treason\tintervals\tbp\tpct_of_input\nMZ_B\tunassigned\t1\t500\t1.3\n")
        gz(stats / "refgaps.bed.gz", "R9\t35000\t36000\trefgap\n")
        (stats / "inversion-stats.tsv").write_text("#ref_chrom\tsevered\tfound\tmessage\nR9\t0\t1\tnone\n")
        # the pairwise side: PAFs covering all but the reference-only stretch, and the PAF calls
        pw = root / "scratch" / "pairwise" / "PW_v1"
        (pw / "summary" / "20260101-000000").mkdir(parents=True)
        (pw / "manifest.tsv").write_text("run\tdirection\tpreset\tquery_id\tpaf\texit_status\n"
                                         "YH_A.asm5\tforward\tasm5\tYH_A\tA.paf\t0\nMZ_B.asm5\tforward\tasm5\tMZ_B\tB.paf\t0\n")
        for name in ("A.paf", "B.paf"):
            (pw / name).write_text("".join("q\t1\t0\t1\t+\tR9\t{}\t{}\t{}\t1\t1\t60\ttp:A:P\n".format(N * L, a, b)
                                           for a, b in ((0, 35000), (36000, 40000))))
        (pw / "summary" / "20260101-000000" / "inversions.tsv").write_text(
            "assembly\tunit\tpreset\tcall\tbp1_observed\tbp2_observed\n"
            "YH_A\t9\tasm5\tinverted\t14100-14100\t30000-30000\nMZ_B\t9\tasm5\tnormal\t\t\n")
        (root / "units.tsv").write_text("unit\tchromosome\tbp1_start\tbp1_end\tbp2_start\tbp2_end\n9\tLG9\t14000\t14100\t30000\t30200\n")
        (root / "expected.tsv").write_text("assembly_id\tunit\texpected\tscored\tbasis\nYH_A\t9\tinverted\tyes\tt\nMZ_B\t9\tnormal\tyes\tt\n")
        self.graph = graph
        graph["walks"] = [{"sample": s, "hap": "0", "contig": c, "start": 0, "end": len(cg.spell(cg.steps(w), NODES)), "walk": w}
                          for s, c, w in walks]

    def run_main(self, *extra, stamp=5):
        deps = pafkit.Deps(lambda a: self.root / "Genomes" / a / "GCA_1.1" / "genome.fna.gz", {"MZ_REF": "GCA_1.1"}, "MZ_REF")
        out = io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(io.StringIO()):
            code = cg.main(["--scratch", str(self.root / "scratch"), "--units", str(self.root / "units.tsv"),
                            "--expected", str(self.root / "expected.tsv")] + SCALED + list(extra), deps=deps,
                           now=datetime.datetime(2026, 1, 2, 3, 4, stamp, tzinfo=datetime.timezone.utc))
        return code, out.getvalue()


class Pieces(Fixture):
    def test_projection_gives_the_inverted_block(self):
        pos = cg.reference_positions(self.graph, "MZ_REF")
        a = next(w for w in self.graph["walks"] if w["sample"] == "YH_A")
        blocks = cg.project(a, NODES, pos, 1000)
        self.assertEqual([(b["strand"], b["ts"], b["te"]) for b in blocks],
                         [("+", 0, 14100), ("-", 14100, 30000), ("+", 30000, 40000)])

    def test_exact_passes_and_finds_a_wrong_base(self):
        problems, spelled = cg.exact_checks(self.graph, "full", self.genomes, "MZ_REF")
        self.assertEqual(problems, [])
        bad = dict(self.genomes, YH_A={"a9": self.genomes["YH_A"]["a9"][:5000] + b"N" + self.genomes["YH_A"]["a9"][5001:]})
        problems, _ = cg.exact_checks(self.graph, "full", bad, "MZ_REF")
        self.assertEqual(len(problems), 1)
        self.assertIn("at offset 5000", problems[0])

    def test_the_reference_must_be_forward_and_visit_no_node_twice(self):
        self.graph["walks"][0]["walk"] = REF_WALK.replace(">5>", "<5>").replace(">7>", ">5>", 1)
        problems, _ = cg.exact_checks(self.graph, "full", self.genomes, "MZ_REF")
        self.assertTrue(any("not forward only" in p for p in problems))
        self.assertTrue(any("visits a node twice" in p for p in problems))


class CommandLine(Fixture):
    def test_a_good_run_passes_every_check(self):
        code, out = self.run_main("--go")
        self.assertEqual(code, 0, out)
        folder = self.root / "scratch" / "graph" / "GR_v1" / "checks" / "20260102-030405"
        inv = {r["assembly"]: r for r in pafkit.read_table(folder / "inversions.tsv")}
        self.assertEqual((inv["YH_A"]["call"], inv["YH_A"]["verdict"]), ("inverted", "agree"))
        self.assertEqual(inv["YH_A"]["graph_vs_paf"], "same call; breakpoints overlap: yes, yes")
        self.assertEqual((inv["MZ_B"]["call"], inv["MZ_B"]["graph_vs_paf"]), ("normal", "same call"))
        ref = pafkit.read_table(folder / "refonly.tsv")[0]
        self.assertEqual((ref["graph_only_bp"], ref["paf_only_bp"], ref["graph_in_paf"], ref["graph_in_cactus"]), ("1000", "1000", "1.000", "1.000"))
        self.assertEqual([r["status"] for r in pafkit.read_table(folder / "accounting.tsv")], ["pass"])
        self.assertIn("known features: PASS", out)

    def test_an_accounting_difference_fails(self):
        table = self.run / "out" / "LG9.stats" / "clipped-by-reference-contig.tsv"
        table.write_text(table.read_text().replace("\t1\t39000\t39000\t1\t39000\t1\n", "\t1\t39000\t38999\t1\t39000\t1\n", 1))
        code, out = self.run_main("--go", stamp=6)
        self.assertEqual(code, 1)
        self.assertIn("accounting: 0 of 1 runs", out)

    def test_abutting_walks_count_as_one_fragment(self):
        full = self.run / "out" / "LG9.full.gfa.gz"
        text = gzip.decompress(full.read_bytes()).decode()
        b_line = next(l for l in text.splitlines() if l.startswith("W\tMZ_B"))
        cut = B_WALK.index(">201")                     # split MZ_B's walk in two at node 201
        first, second = B_WALK[:cut], B_WALK[cut:]
        n1 = len(cg.spell(cg.steps(first), NODES))
        total = len(cg.spell(cg.steps(B_WALK), NODES))
        split = "W\tMZ_B\t0\tb9\t0\t{}\t{}\nW\tMZ_B\t0\tb9\t{}\t{}\t{}".format(n1, first, n1, total, second)
        full.write_bytes(gzip.compress(text.replace(b_line, split).encode()))
        code, out = self.run_main("--go", stamp=7)
        self.assertEqual(code, 0, out)
        self.assertIn("accounting: 1 of 1 runs", out)

    def test_a_whole_genome_run_compares_the_assignment(self):
        cmd = ["cactus-pangenome", "--refContigs", "R9", "--otherContig", "chrOther", "--gfa", "full"]
        (self.run / "run.json").write_text(json.dumps([{"exit_status": 0, "mode": "whole genome", "command": cmd,
                                                         "wall_s": 60, "cpu_s": 60, "largest_process_peak_gb": 1}]))
        summary = self.root / "scratch" / "pairwise" / "PW_v1" / "summary" / "20260101-000000"
        (summary / "assignment.tsv").write_text("run\tquery\tchromosome\tshare\taligned_bp\n"
                                                "YH_A.asm5\ta9\tR9\t1.000\t39000\nMZ_B.asm5\tb9\tR9\t1.000\t39000\n"
                                                "MZ_B.asm5\tbX\tR9\t0.900\t450\n")
        code, out = self.run_main("--go", stamp=8)
        self.assertEqual(code, 0, out)
        rows = {r["contig"]: r for r in pafkit.read_table(self.root / "scratch" / "graph" / "GR_v1" / "checks" / "20260102-030408" / "assignment.tsv")}
        self.assertEqual({c: r["status"] for c, r in rows.items()}, {"a9": "same", "b9": "same", "bX": "Cactus: none"})
        self.assertEqual(rows["bX"]["cactus_reason"], "unassigned")

    def test_contigs_outside_ref_contigs_are_named_as_cactus_names_them(self):
        named = cg.graph_namer(["x", "--refContigs", "NC_1", "NC_2", "--otherContig", "chrOther", "--gfa", "full"])
        self.assertEqual((named("NC_1"), named("NW_9")), ("NC_1", "chrOther"))
        self.assertEqual(cg.graph_namer(["--refContigs", "NC_1"])("NW_9"), "NW_9")      # chromosome runs: no lumping
        self.assertEqual([cg.classify_assignment(o, c) for o, c in (("R9", "R9"), ("R9", "R1"), ("R9", "_NONE_"), ("", "R9"))],
                         ["same", "different", "Cactus: none", "no PAF alignment"])

    def test_unanchored_contigs_take_cactus_chromosome(self):
        mine = {("S", "c1"): {"ref_chrom": "_UNKNOWN_", "full_frags": 1, "full_bp": 127}, ("S", "c2"): {"ref_chrom": "R9", "full_frags": 1, "full_bp": 5}}
        self.assertEqual(cg.fill_unanchored(mine, {("S", "c1"): {"ref_chrom": "R14"}}), (1, 127))
        self.assertEqual(mine[("S", "c1")]["ref_chrom"], "R14")

    def test_absent_contigs_take_cactus_chromosome(self):
        mine = {("S", "c1"): {"ref_chrom": "_NONE_", "full_frags": 0, "full_bp": 0}, ("S", "c2"): {"ref_chrom": "_NONE_", "full_frags": 0, "full_bp": 0}}
        cactus = {("S", "c1"): {"ref_chrom": "chrOther", "input_bp": "32876"}, ("S", "c2"): {"ref_chrom": "_NONE_", "input_bp": "9"}}
        self.assertEqual(cg.fill_absent(mine, cactus), (1, 32876))
        self.assertEqual((mine[("S", "c1")]["ref_chrom"], mine[("S", "c2")]["ref_chrom"]), ("chrOther", "_NONE_"))

    def test_shared_intervals(self):
        rows = [{"run": "r", "unit": "9", "assembly": a, "call": "inverted", "bp1_observed": b1, "bp2_observed": "100-200",
                 "bp1_published": "0-50", "bp2_published": "150-300"} for a, b1 in (("YH_A", "10-40"), ("YH_B", "20-60"))]
        rows.append(dict(rows[0], assembly="YH_D", bp1_observed="-55"))          # a carrier that does not resolve it
        self.assertEqual((cg.consensus(rows)[0]["bp1_shared"], cg.consensus(rows)[0]["bp1_resolved"]), ("20-40", "2/3"))
        rows.pop()
        rows.append(dict(rows[0], assembly="DT_C", bp1_observed="100-200"))      # another species, elsewhere
        shared = {r["group"]: r for r in cg.consensus(rows)}
        self.assertEqual(sorted(shared), ["YH", "all"])                         # DT has one carrier: no row of its own
        self.assertEqual(shared["all"]["bp1_shared"], "none (intervals disjoint)")
        row = shared["YH"]
        self.assertEqual((row["carriers"], row["bp1_shared"], row["bp1_shared_width"], row["bp1_published_width"]), ("YH_A,YH_B", "20-40", 20, 50))
        rows.pop()
        rows[1]["bp1_observed"] = "45-60"
        self.assertEqual(cg.consensus(rows)[0]["bp1_shared"], "none (intervals disjoint)")

    def test_a_run_without_a_clip_graph(self):
        clip = sorted(p for p in (self.run / "out").glob("*.gfa.gz") if ".full." not in p.name)
        for p in clip:
            p.unlink()
        code, out = self.run_main("--go", stamp=9)
        self.assertEqual(code, 0, out)
        checks = self.root / "scratch" / "graph" / "GR_v1" / "checks" / "20260102-030409"
        exact = pafkit.read_table(checks / "exact.tsv")
        self.assertEqual([r["graph"] for r in exact], ["full"])
        self.assertEqual([r["status"] for r in pafkit.read_table(checks / "accounting.tsv")], ["pass"])
        self.assertEqual([r["graph"] for r in pafkit.read_table(checks / "measured.tsv")], ["full"])

    def test_dry_run_writes_nothing(self):
        code, out = self.run_main()
        self.assertEqual(code, 0)
        self.assertIn("1 finished run(s)", out)
        self.assertFalse((self.root / "scratch" / "graph" / "GR_v1" / "checks").exists())


if __name__ == "__main__":
    unittest.main()
