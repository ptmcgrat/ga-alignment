#!/usr/bin/env python3
"""Inversion junctions: the breakpoint package, stage 1 of inversion formation (spec section 5, item 11; zips 030, 031).

Evidence per assembly for project 2b, not calls: 2a does not call breakpoints or arrangements (spec section 1), and
deciding between assembly error and biology is 2b's (section 5). Reference coordinates are 0-based and half-open, as
in PAF; published intervals are as given in Supplementary file 4.

  calls        each assembly's state per unit by summarize_pairwise.py's rules (Kumar et al.'s block filters, the
               flanks next to the units, the 80% rule), for the published units and the candidates from zip 028's
               check (LG15 and LG22; --candidates)
  junctions    on each assembly sequence, consecutive blocks (Kumar et al.'s filters) where the strand changes or
               the reference jumps by more than --max-jump. Each side is named by the breakpoint within --margin bp
               (identical published intervals merged, so 11a's second breakpoint is 11b's first), L for reference
               sequence left of the breakpoint and R for sequence right of it. A block of under --bridge bp aligned
               away from the breakpoints between two sides is bridged
  structure    each junction realigned: the assembly window (--anchor bp of each anchor and what lies between)
               against the reference around both sides (minimap2 -cx asm5 --cs -P); each side's alignment starts
               from its anchor and follows hits on the anchor's diagonal (within --slack bp) toward the junction,
               across gaps of up to --join bp. Their overlap in the assembly is
               homology shared by the two sides; a gap is sequence found at neither. Classes: clean join (0 bp),
               microhomology (1 to --micro bp), longer homology, inserted sequence, assembly gap (N in the inserted
               sequence). Positions are each side's furthest extent: an L side ends within [p - h, p], an R side
               starts within [p, p + h]
  breakpoints  per assembly and breakpoint, the L side's end and the R side's start (from one junction or two):
               reference bases between them are missing at the junctions (lost), bases on both sides are present
               twice (duplicated, the mark of staggered breaks); within the homology, neither
  sharing      per junction, the assemblies whose sides overlap within --share-tolerance bp, counted by family unit
               and by species. Whether a shared junction means one origin is for stage 2
  graph        each breakpoint against the assembly's interval in the newest graph check of --graph-run, within
               --breakpoint-tolerance bp
  standard     assemblies without a junction at a breakpoint: whether one alignment spans the junctions' positions
               (+- --pad bp), with the substitutions, indels and N bases there, from the cs tags
  repeats      self-homology maps, the cookbook's recipe exactly (minimap2 -DP -k19 -w19 -m200: chaining only, so
               coordinates are approximate and a hit's matching bases are those in exact seeds, its seed cover, not
               its identity), of the breakpoint regions (+- --map-flank bp) in the reference and the --standard
               assemblies (the standard arrangement), and in every assembly with a junction, around its junctions
               (junctions closer than 2 x --map-flank share one region, so no two regions overlap). Repeats between
               regions (inverted or direct), and within a region where a copy lies at a breakpoint or junction (the
               rest are counted). For pairs between regions with both copies at their marks, the --pair-limit longest
               per map, the two copies are aligned base by base (the same options with -c) for their identity.
               Dot plots. The maps run --max-jobs at a time
  maps         each map's regions, bases, hits, rows and seconds, or why it stopped
  candidates   LG15 and LG22, for 2b: the junctions found, N bases near them, their distance to the sequence ends,
               whether the inverted stretch runs to a chromosome or sequence end, and the submitter

Every minimap2 call is stopped after --minimap2-timeout seconds and reported. Before anything is read, a self-test
checks that the installed minimap2 takes these options: it must find a known inverted copy, align it base by base, and
place a piece back on its sequence. Writes <scratch>/pairwise/<version>/junctions/<UTC stamp>/ and never overwrites. A
dry run unless --go. Exit status: 0 when every assembly and map was processed, 1 if any failed or was stopped, 2 if
it refused to start.
"""

import argparse
import collections
import concurrent.futures
import datetime
import gzip
import hashlib
import json
import multiprocessing
import shutil
import subprocess
import sys
import time
import traceback
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pafkit  # noqa: E402
import summarize_pairwise as sp  # noqa: E402
import plot_landscape as pl  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
DEFAULT_SCRATCH = Path.home() / "scratch" / "ga-alignment"
# zip 028's check (spec section 8), approximate; the junctions are looked for within --margin of each
CANDIDATES = (("LG15c", "LG15", 42_100_000, 42_900_000), ("LG22c", "LG22", 32_200_000, 38_000_000))
NOTES = {("YH_YH1m", "LG10"): "LG10 is an X/Y mosaic in this male (heterozygous, not scored)",
         ("YH_LG10Y", "LG10"): "the Y haplotig, standard on LG10"}
PILOT = ("YH_YH1m", ("2", "11a", "9", "13", "20a"))     # read these first (spec section 6, 2026-12-08)
SP_KEYS = ("min_identity", "min_block", "min_contig", "min_segment", "max_jump", "call_fraction", "min_background",
           "min_interior", "flank_window", "breakpoint_tolerance")
PLOT_HITS = 20_000  # the longest hits drawn per dot-plot panel
_REF = {}          # the reference's unit chromosomes; filled before the workers start, which read it


# ---------------------------------------------------------------- small helpers

def species_of(assembly):
    return assembly.split("_")[0]


def family_of(assembly):
    """The family unit's first member (spec section 6, 2026-12-03), or the assembly itself."""
    for family in pl.FAMILIES:
        if assembly in family:
            return family[0]
    return assembly


def read_sequences(path, names):
    """{name: bytes} for the named sequences of a FASTA (gzip, BGZF or plain), case kept; stops once all are read."""
    names = set(names)
    opener = gzip.open if str(path).endswith(".gz") else open
    seqs, name, chunks = {}, None, None
    with opener(path, "rb") as handle:
        for line in handle:
            if line.startswith(b">"):
                if chunks is not None:
                    seqs[name] = b"".join(chunks)
                    if len(seqs) == len(names):
                        chunks = None
                        break
                name = line[1:].split(None, 1)[0].decode()
                chunks = [] if name in names else None
            elif chunks is not None:
                chunks.append(line.rstrip(b"\r\n"))
    if chunks is not None:
        seqs[name] = b"".join(chunks)
    return seqs


def write_fasta(path, records):
    with open(path, "wb") as handle:
        for name, seq in records:
            handle.write(b">" + name.encode() + b"\n" + seq + b"\n")


def count_n(seq):
    return seq.count(b"N") + seq.count(b"n")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def chrom_key(label):
    n = pafkit.label_number(label)
    return (0, int(n), label) if n.isdigit() else (1, 0, label)


def unit_key(unit):
    head = unit.rstrip("abcdefghijklmnopqrstuvwxyz")
    return (0, int(head), unit) if head.isdigit() else (1, 0, unit)


def fmt_range(lo, hi):
    return "{}".format(lo) if lo == hi else "{}-{}".format(lo, hi)


class TimedOut(RuntimeError):
    """A minimap2 call stopped after the time limit."""


class Minimap2:
    """minimap2 2.31 as the project pins it. Options: -cx asm5 --cs as for the pairwise runs (README, cookbook); -P
    outputs all chains (cookbook). The self-homology map is the cookbook's recipe exactly, -DP -k19 -w19 -m200,
    without base-level alignment: the cookbook advises against -c with -P on large inputs ("base-alignment is slow"),
    and zip 030's maps with -c took up to 25 minutes, one over 90, on 1 Mb of breakpoint regions. Base-level alignment
    (-c with the same options) is kept for two repeat copies at a time. Every call can be stopped after a time limit."""
    REALIGN = ["-cx", "asm5", "--cs", "-P"]
    SELFMAP = ["-DP", "-k19", "-w19", "-m200"]
    PAIRMAP = ["-c"] + SELFMAP

    def __init__(self, exe="minimap2", threads=1, timeout=None):
        self.exe, self.threads, self.timeout = exe, max(1, int(threads or 1)), timeout

    def version(self):
        return self.run(["--version"]).strip()

    def realign(self, targets, query):
        return self.run(self.REALIGN + ["-t", str(self.threads), str(targets), str(query)])

    def selfmap(self, fasta):
        return self.run(self.SELFMAP + ["-t", str(self.threads), str(fasta), str(fasta)])

    def pairmap(self, fasta):
        return self.run(self.PAIRMAP + ["-t", str(self.threads), str(fasta), str(fasta)])

    def run(self, args):
        try:
            proc = subprocess.run([self.exe] + [str(a) for a in args], stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                  text=True, timeout=self.timeout)
        except subprocess.TimeoutExpired:
            raise TimedOut("stopped after {} s".format(self.timeout))
        if proc.returncode != 0:
            raise RuntimeError("{} exited with {}: {}".format(self.exe, proc.returncode, proc.stderr.strip()[-400:]))
        return proc.stdout


def self_test(mm, work):
    """Does the installed minimap2 take this script's options and find what they are for? A 500 bp repeat and its
    inverted copy 2 kb apart (the self-homology map); the two copies aligned base by base (the pair alignment); and a
    2.8 kb piece placed back on its sequence (the realignment)."""
    import random
    rnd = random.Random(2026)
    seq = lambda n: bytes(rnd.choice(b"ACGT") for _ in range(n))
    r = seq(500)
    t = seq(2000) + r + seq(2000) + pafkit.revcomp(r) + seq(2000)
    work.mkdir(parents=True, exist_ok=True)
    fasta, pair, query = work / "selftest.fa", work / "selftest_pair.fa", work / "selftest_query.fa"
    write_fasta(fasta, [("t", t)])
    write_fasta(pair, [("a", r), ("b", pafkit.revcomp(r))])
    write_fasta(query, [("w", t[1000:3800])])
    inv = [h for h in parse_hits(mm.selfmap(fasta)) if h["strand"] == "-" and h["block"] >= 400]
    two = [h for h in parse_hits(mm.pairmap(pair)) if h["strand"] == "-" and h["qname"] != h["tname"] and h["block"] >= 450]
    ident = max(h["matches"] / h["block"] for h in two) if two else 0
    fwd = [h for h in parse_hits(mm.realign(fasta, query)) if h["strand"] == "+" and h["ts"] <= 1050 and h["te"] >= 3750]
    text = "inverted copy {}; pair alignment {}; realignment {}".format(
        "found ({} bp)".format(max(h["block"] for h in inv)) if inv else "NOT FOUND",
        "identity {:.3f}".format(ident) if two else "NOT FOUND", "found" if fwd else "NOT FOUND")
    return bool(inv and two and ident >= 0.99 and fwd), text


def parse_hits(text):
    return [r for r in (pafkit.parse_record(line) for line in text.splitlines() if line.strip()) if r]


# ---------------------------------------------------------------- units and breakpoints

def read_candidates(path):
    if not path:
        return list(CANDIDATES)
    return [(r["unit"], r["chromosome"], int(r["bp1"]), int(r["bp2"])) for r in pafkit.read_table(path)]


def load_units(published, candidates, only=None):
    units = [dict(u, kind="published") for u in sp.read_units(published)]
    units += [{"unit": n, "chromosome": c, "bp1_start": a, "bp1_end": a, "bp2_start": b, "bp2_end": b, "kind": "candidate"}
              for n, c, a, b in candidates]
    return [u for u in units if not only or u["unit"] in only]


def build_breakpoints(units):
    """{chromosome: [breakpoint]}, identical intervals merged; ids name their units (11a.2/11b.1)."""
    out = collections.defaultdict(list)
    for u in units:
        for k in (1, 2):
            start, end = u["bp{}_start".format(k)], u["bp{}_end".format(k)]
            bps = out[u["chromosome"]]
            hit = next((b for b in bps if (b["start"], b["end"]) == (start, end)), None)
            if hit is None:
                hit = {"chromosome": u["chromosome"], "start": start, "end": end, "members": [], "kind": u["kind"]}
                bps.append(hit)
            hit["members"].append("{}.{}".format(u["unit"], k))
    for bps in out.values():
        bps.sort(key=lambda b: (b["start"], b["end"]))
        for b in bps:
            b["id"] = "/".join(b["members"])
    return dict(out)


def bp_of_unit(bps):
    """{(unit, 1 or 2): breakpoint id}."""
    return {(m.rsplit(".", 1)[0], int(m.rsplit(".", 1)[1])): b["id"] for chrom in bps.values() for b in chrom for m in b["members"]}


def units_in(bp_id):
    """The units a breakpoint id names: '11a.2/11b.1' gives {'11a', '11b'}; 'other' gives none."""
    return set() if bp_id == "other" else {m.rsplit(".", 1)[0] for m in bp_id.split("/")}


def nearest(bps, pos, margin):
    best, dist = None, None
    for b in bps:
        d = 0 if b["start"] <= pos <= b["end"] else min(abs(pos - b["start"]), abs(pos - b["end"]))
        if dist is None or d < dist:
            best, dist = b, d
    return (best, dist) if best is not None and dist <= margin else (None, dist)


# ---------------------------------------------------------------- the whole-genome PAF

def read_pass1(path, tnames, p):
    """Primary records on the unit chromosomes; per query sequence, its total of Kumar et al.'s blocks (any target);
    brief tuples of primary records elsewhere and of secondary records, for what lies in gaps and at junctions."""
    primary, totals = [], collections.Counter()
    elsewhere, secondary = collections.defaultdict(list), collections.defaultdict(list)
    for rec in pafkit.read_paf(path):
        brief = (rec["qs"], rec["qe"], rec["tname"], rec["ts"], rec["te"], rec["strand"])
        if rec["tp"] in pafkit.PRIMARY:
            if rec["block"] >= p.min_block and rec["matches"] >= p.min_identity * rec["block"]:
                totals[rec["qname"]] += rec["block"]
            if rec["tname"] in tnames:
                primary.append(rec)
            else:
                elsewhere[rec["qname"]].append(brief)
        else:
            secondary[rec["qname"]].append(brief)
    return primary, totals, elsewhere, secondary


def chromosome_blocks(primary, totals, tname, p):
    """Kumar et al.'s filters, as summarize_pairwise.kumar_blocks applies them."""
    return [r for r in primary if r["tname"] == tname and r["block"] >= p.min_block
            and r["matches"] >= p.min_identity * r["block"] and totals[r["qname"]] >= p.min_contig]


# ---------------------------------------------------------------- junctions

def side_at(block, end):
    """A block's reference position and side at its query end ('end') or start ('start')."""
    if end == "end":
        return (block["te"], "L") if block["strand"] == "+" else (block["ts"], "R")
    return (block["ts"], "R") if block["strand"] == "+" else (block["te"], "L")


def make_junction(a, b, kind, via=""):
    (p1, s1), (p2, s2) = side_at(a, "end"), side_at(b, "start")
    return {"query": a["qname"], "qlen": a["qlen"], "tname": a["tname"], "a": a, "b": b, "kind": kind, "via": via,
            "qgap": b["qs"] - a["qe"], "role": "junction",
            "sides": [{"pos": p1, "side": s1, "strand": a["strand"]}, {"pos": p2, "side": s2, "strand": b["strand"]}]}


def reference_jump(a, b):
    return b["ts"] - a["te"] if a["strand"] == "+" else a["ts"] - b["te"]


def find_junctions(blocks, max_jump):
    """Consecutive blocks along each assembly sequence that change strand or jump on the reference."""
    out, by_query = [], collections.defaultdict(list)
    for b in blocks:
        by_query[b["qname"]].append(b)
    for qname in sorted(by_query):
        kept = []
        for b in sorted(by_query[qname], key=lambda r: (r["qs"], -r["qe"])):
            if kept and b["qe"] <= kept[-1]["qe"]:
                continue                                    # inside the previous block on the assembly
            kept.append(b)
        for a, b in zip(kept, kept[1:]):
            if a["strand"] == b["strand"]:
                if abs(reference_jump(a, b)) <= max_jump:
                    continue
                out.append(make_junction(a, b, "reference jump"))
            else:
                out.append(make_junction(a, b, "strand switch"))
    return out


def label_junctions(junctions, bps, margin):
    for j in junctions:
        for s in j["sides"]:
            b, d = nearest(bps, s["pos"], margin)
            s.update(bp=b["id"] if b else "other", bp_start=b["start"] if b else s["pos"], distance=d)
        order = sorted((0, 1), key=lambda i: (j["sides"][i]["bp_start"], j["sides"][i]["side"], j["sides"][i]["pos"]))
        j["order"] = order
        j["label"] = "|".join(j["sides"][i]["bp"] + j["sides"][i]["side"] for i in order)
    return junctions


def bridge(junctions, bps, margin, max_block, max_jump):
    """Junctions A|X and X|B around a block X aligned away from every breakpoint become A|B, when A's and B's sides
    are at breakpoints; if A and B are collinear, X was an insertion and neither junction is used."""
    added = []
    for j1, j2 in zip(junctions, junctions[1:]):
        if j1["query"] != j2["query"] or j1["b"] is not j2["a"]:
            continue
        x = j1["b"]
        if x["qe"] - x["qs"] > max_block or j1["sides"][1]["bp"] != "other" or j2["sides"][0]["bp"] != "other":
            continue
        if j1["sides"][0]["bp"] == "other" or j2["sides"][1]["bp"] == "other":
            continue
        a, b = j1["a"], j2["b"]
        via = "{}:{}-{} ({})".format(x["tname"], x["ts"], x["te"], x["strand"])
        if a["strand"] == b["strand"] and abs(reference_jump(a, b)) <= max_jump:
            j1["role"] = j2["role"] = "interposed block in collinear sequence"
            continue
        j1["role"] = j2["role"] = "part of a bridged junction"
        added.append(make_junction(a, b, "strand switch" if a["strand"] != b["strand"] else "reference jump", via=via))
    return junctions + label_junctions(added, bps, margin)


def used(j):
    return j["role"] == "junction" and any(s["bp"] != "other" for s in j["sides"])


# ---------------------------------------------------------------- realignment

def diagonal(strand, q, t):
    return t - q if strand == "+" else t + q


def pick(hits, name, block, end, qa, qb, ra, tol, join):
    """The alignment continuing a block toward the junction: hits on the block's diagonal (within tol bp, taken at the
    block's end facing the junction) on the same strand; the chain starts with a hit overlapping the block's own part
    of the window and is extended by hits starting within join bp of its reach. Returns the last hit, or None."""
    if end == "end":
        want = diagonal(block["strand"], block["qe"], block["te"] if block["strand"] == "+" else block["ts"])
    else:
        want = diagonal(block["strand"], block["qs"], block["ts"] if block["strand"] == "+" else block["te"])
    on = []
    for h in hits:
        if h["tname"] != name or h["strand"] != block["strand"]:
            continue
        if end == "end":
            q, t = qa + h["qe"], ra + (h["te"] if h["strand"] == "+" else h["ts"])
        else:
            q, t = qa + h["qs"], ra + (h["ts"] if h["strand"] == "+" else h["te"])
        if abs(diagonal(h["strand"], q, t) - want) <= tol:
            on.append(h)
    if end == "end":
        lo, hi = max(block["qs"], qa) - qa, block["qe"] - qa          # the block's part of the window
        chain = [h for h in on if h["qs"] < hi and h["qe"] > lo]
        if not chain:
            return None
        cur = max(chain, key=lambda h: h["qe"])
        while True:
            nxt = [h for h in on if h["qs"] <= cur["qe"] + join and h["qe"] > cur["qe"]]
            if not nxt:
                return cur
            cur = max(nxt, key=lambda h: h["qe"])
    lo, hi = block["qs"] - qa, min(block["qe"], qb) - qa
    chain = [h for h in on if h["qs"] < hi and h["qe"] > lo]
    if not chain:
        return None
    cur = min(chain, key=lambda h: h["qs"])
    while True:
        nxt = [h for h in on if h["qe"] >= cur["qs"] - join and h["qs"] < cur["qs"]]
        if not nxt:
            return cur
        cur = min(nxt, key=lambda h: h["qs"])


def junction_class(homology, inserted, n_inserted, micro):
    if inserted:
        return "assembly gap" if n_inserted else "inserted sequence"
    if homology == 0:
        return "clean join"
    return "microhomology" if homology <= micro else "longer homology"


def realign(j, qseq, rseq, mm, work, cfg):
    """Realign one junction; returns its structure, or the reason it could not be realigned."""
    a, b = j["a"], j["b"]
    lo, hi = min(a["qe"], b["qs"]), max(a["qe"], b["qs"])
    if hi - lo > cfg["max_gap"]:
        return {"realigned": "no: anchors {:,} bp apart on the assembly".format(hi - lo)}
    qa, qb = max(0, lo - cfg["anchor"]), min(len(qseq), hi + cfg["anchor"])
    reach = cfg["anchor"] + (hi - lo) + cfg["slack"]
    regions = [(max(0, s["pos"] - reach), min(len(rseq), s["pos"] + reach)) for s in j["sides"]]
    work.mkdir(parents=True, exist_ok=True)
    targets, query = work / "regions.fa", work / "window.fa"
    write_fasta(targets, [("s1", rseq[regions[0][0]:regions[0][1]]), ("s2", rseq[regions[1][0]:regions[1][1]])])
    write_fasta(query, [("w", qseq[qa:qb])])
    hits = parse_hits(mm.realign(targets, query))
    h1 = pick(hits, "s1", a, "end", qa, qb, regions[0][0], cfg["slack"], cfg["join"])
    h2 = pick(hits, "s2", b, "start", qa, qb, regions[1][0], cfg["slack"], cfg["join"])
    out = {"hits": hits, "qa": qa, "regions": regions}
    if h1 is None or h2 is None:
        out["realigned"] = "no: no alignment continuing the {} anchor".format(
            "first" if h1 is None else "second") if (h1 is None) != (h2 is None) else "no: neither anchor realigned"
        return out
    window = qseq[qa:qb]
    e1, s2 = h1["qe"], h2["qs"]
    homology, inserted = max(0, e1 - s2), max(0, s2 - e1)
    jlo, jhi = qa + min(e1, s2), qa + max(e1, s2)
    ins = window[e1:s2] if inserted else b""
    p1 = regions[0][0] + (h1["te"] if h1["strand"] == "+" else h1["ts"])
    p2 = regions[1][0] + (h2["ts"] if h2["strand"] == "+" else h2["te"])
    out.update(realigned="yes", h1=h1, h2=h2, pos=(p1, p2), homology=homology, inserted=inserted, inserted_seq=ins,
               jlo=jlo, jhi=jhi, n_inserted=count_n(ins),
               n_near=count_n(qseq[max(0, jlo - cfg["near_n"]):jhi + cfg["near_n"]]),
               homology_seq=window[s2:e1] if homology else b"",
               cls=junction_class(homology, inserted, count_n(ins), cfg["micro"]),
               view=junction_view(window, h1, regions[0][0], h2, regions[1][0], rseq))
    return out


def junction_view(window, h1, ra1, h2, ra2, rseq, flank=40, inner=40):
    """Three lines: side 1 continued past its end, the assembly, side 2 continued before its start (both in the
    assembly's orientation; upper case where they match the assembly), and a marker line (^ homology, + inserted,
    | the junction). A shared or inserted stretch longer than 2 x inner bp is shown by its two ends ('...')."""
    e1, s2 = h1["qe"], h2["qs"]
    a, b = min(e1, s2), max(e1, s2)
    lo, hi = max(0, a - flank), min(len(window), b + flank)
    xs = list(range(lo, hi)) if b - a <= 2 * inner else list(range(lo, a + inner)) + [None] * 3 + list(range(b - inner, hi))
    comp = {"A": "T", "C": "G", "G": "C", "T": "A"}

    def asm(x):
        return chr(window[x]).upper()

    def base(t, strand):
        if not 0 <= t < len(rseq):
            return " "
        c = chr(rseq[t]).upper()
        return comp.get(c, c) if strand == "-" else c

    t1 = (lambda x: ra1 + h1["te"] - (h1["qe"] - x)) if h1["strand"] == "+" else (lambda x: ra1 + h1["ts"] + (h1["qe"] - 1 - x))
    t2 = (lambda x: ra2 + h2["ts"] + (x - h2["qs"])) if h2["strand"] == "+" else (lambda x: ra2 + h2["te"] - 1 - (x - h2["qs"]))

    def side(t, strand):
        out = []
        for x in xs:
            c = "." if x is None else base(t(x), strand)
            out.append(c if x is None or c == asm(x) else c.lower())
        return "".join(out)
    mark = "".join("." if x is None else "^" if s2 <= x < e1 else "+" if e1 <= x < s2 else "|" if x in (e1, s2) else " "
                   for x in xs)
    return {"side1": side(t1, h1["strand"]), "assembly": "".join("." if x is None else asm(x) for x in xs),
            "side2": side(t2, h2["strand"]), "mark": mark}


# ---------------------------------------------------------------- one assembly (worker)

def near_list(briefs, lo, hi, limit=4):
    hits = [x for x in briefs if x[0] < hi and x[1] > lo]
    text = ["{}:{}-{}({})".format(t, ts, te, s) for _, _, t, ts, te, s in hits[:limit]]
    return len(hits), ";".join(text) + (";..." if len(hits) > limit else "")


def pass1(task):
    """Calls, junctions and their realignment for one assembly."""
    try:
        return _pass1(task)
    except Exception:  # one assembly's failure is reported, not fatal to the others
        return {"assembly": task["assembly"], "error": traceback.format_exc()}


def _pass1(task):
    asm, p, cfg, mm = task["assembly"], task["p"], task["cfg"], task["mm"]
    units, bps, tname_of = task["units"], task["bps"], task["tname_of"]
    primary, totals, elsewhere, secondary = read_pass1(task["paf"], set(tname_of.values()), p)
    res = {"assembly": asm, "error": None, "calls": [], "junctions": [], "local": [], "fasta": [], "inserted": [],
           "regions": {}, "candidates": []}
    found, marks = [], collections.defaultdict(list)
    for chrom in sorted({u["chromosome"] for u in units}):
        tname = tname_of[chrom]
        blocks = chromosome_blocks(primary, totals, tname, p)
        chrom_units = [u for u in units if u["chromosome"] == chrom]
        for kind in ("published", "candidate"):
            group = [u for u in chrom_units if u["kind"] == kind]
            for u in group:
                call = sp.call_unit(u, group, blocks, p)
                if not blocks:
                    call.update(call="not on this chromosome", reason="no block of Kumar et al.'s filters on {}".format(chrom))
                call.update(assembly=asm, kind=kind, note=NOTES.get((asm, chrom), ""))
                res["calls"].append(call)
        junctions = label_junctions(find_junctions(blocks, p.max_jump), bps[chrom], cfg["margin"])
        junctions = bridge(junctions, bps[chrom], cfg["margin"], cfg["bridge"], p.max_jump)
        for j in junctions:
            j["chromosome"] = chrom
        found += [(chrom, j) for j in junctions]
        for u in chrom_units:
            if u["kind"] == "candidate" and blocks:
                res["candidates"].append(candidate_evidence(asm, u, blocks, junctions, res["calls"], cfg))
    wanted = sorted({j["query"] for _, j in found if used(j)})
    seqs = read_sequences(task["genome"], wanted) if wanted else {}
    work = Path(task["work"])
    for n, (chrom, j) in enumerate(found):
        row = junction_row(asm, chrom, j)
        if used(j):
            qseq, rseq = seqs.get(j["query"]), _REF[j["tname"]]
            if qseq is None:
                row["realigned"] = "no: sequence {} not in the genome file".format(j["query"])
            else:
                try:
                    r = realign(j, qseq, rseq, mm, work / str(n), cfg)
                except RuntimeError as err:
                    r = {"realigned": "no: {}".format(err)}
                fill_structure(row, j, r)
                jid = "{}|{}|{}|{}".format(asm, row["label"], j["query"], row["query_start"])
                row["junction_id"] = jid
                for h in r.get("hits", []):
                    res["local"].append({"junction_id": jid, "target": h["tname"], "qs": h["qs"], "qe": h["qe"],
                                         "strand": h["strand"], "ts": h["ts"], "te": h["te"], "matches": h["matches"],
                                         "block": h["block"], "used": "side 1" if h is r.get("h1") else "side 2" if h is r.get("h2") else ""})
                if r.get("realigned") == "yes":
                    lo, hi = r["jlo"], r["jhi"]
                    f = cfg["fasta_flank"]
                    name = "{} {} {}:{}-{}".format(asm, row["label"], j["query"], max(0, lo - f), hi + f)
                    res["fasta"].append((name, qseq[max(0, lo - f):hi + f]))
                    if r["inserted_seq"]:
                        res["inserted"].append(("{} {} {}:{}-{}".format(asm, row["label"], j["query"], lo, hi), r["inserted_seq"]))
                    row["view"] = r["view"]
                else:
                    lo = hi = (j["a"]["qe"] + j["b"]["qs"]) // 2
                n_sec, sec = near_list(secondary.get(j["query"], []), lo - 100, hi + 100)
                row.update(secondary_at_junction=n_sec, secondary_targets=sec)
                gap_lo, gap_hi = min(j["a"]["qe"], j["b"]["qs"]), max(j["a"]["qe"], j["b"]["qs"])
                row["elsewhere_in_gap"] = near_list(elsewhere.get(j["query"], []), gap_lo, gap_hi)[1] if gap_hi > gap_lo else ""
                marks[chrom].append((j["query"], lo, hi, row["label"]))
        res["junctions"].append(row)
    shutil.rmtree(work, ignore_errors=True)
    res["regions"] = {chrom: junction_regions(ms, seqs, cfg["map_flank"]) for chrom, ms in marks.items()}
    return res


def junction_row(asm, chrom, j):
    s = [j["sides"][i] for i in j["order"]]
    return {"assembly": asm, "species": species_of(asm), "family": family_of(asm), "chromosome": chrom,
            "label": j["label"], "kind": j["kind"], "role": j["role"], "via": j["via"], "query": j["query"],
            "query_length": j["qlen"], "anchor1": "{}-{} {} {}-{}".format(j["a"]["qs"], j["a"]["qe"], j["a"]["strand"], j["a"]["ts"], j["a"]["te"]),
            "anchor2": "{}-{} {} {}-{}".format(j["b"]["qs"], j["b"]["qe"], j["b"]["strand"], j["b"]["ts"], j["b"]["te"]),
            "query_gap": j["qgap"], "query_start": min(j["a"]["qe"], j["b"]["qs"]), "query_end": max(j["a"]["qe"], j["b"]["qs"]),
            "side1_bp": s[0]["bp"], "side1": s[0]["side"], "side1_paf": s[0]["pos"], "side1_distance": s[0]["distance"],
            "side2_bp": s[1]["bp"], "side2": s[1]["side"], "side2_paf": s[1]["pos"], "side2_distance": s[1]["distance"],
            "realigned": "not attempted (no side at a breakpoint)" if not used(j) else "", "side1_pos": "", "side2_pos": "",
            "homology_bp": "", "inserted_bp": "", "class": "", "n_near_junction": "", "secondary_at_junction": "",
            "secondary_targets": "", "elsewhere_in_gap": "", "junction_id": "", "homology_seq": "", "view": None,
            "end_distance": min(min(j["a"]["qe"], j["b"]["qs"]), j["qlen"] - max(j["a"]["qe"], j["b"]["qs"]))}


def fill_structure(row, j, r):
    row["realigned"] = r.get("realigned", "")
    if r.get("realigned") != "yes":
        row["class"] = "not realigned"
        row["side1_pos"], row["side2_pos"] = row["side1_paf"], row["side2_paf"]
        return
    pos = [r["pos"][i] for i in j["order"]]
    row.update(side1_pos=pos[0], side2_pos=pos[1], homology_bp=r["homology"], inserted_bp=r["inserted"],
               **{"class": r["cls"]}, n_near_junction=r["n_near"], query_start=r["jlo"], query_end=r["jhi"],
               homology_seq=r["homology_seq"].decode() if len(r["homology_seq"]) <= 200 else "{} bp".format(len(r["homology_seq"])))


# ---------------------------------------------------------------- candidates

def candidate_evidence(asm, unit, blocks, junctions, calls, cfg):
    call = next((c for c in calls if c["unit"] == unit["unit"]), {})
    mine = [j for j in junctions if used(j) and any(s["bp"].startswith(unit["unit"] + ".") for s in j["sides"])]
    main, strand = call.get("main_query", ""), call.get("background_strand", "")
    other = {"+": "-", "-": "+"}.get(strand)
    inv = [b for b in blocks if b["qname"] == main and b["strand"] == other and b["te"] > unit["bp1_start"] - cfg["margin"]]
    tlen = blocks[0]["tlen"] if blocks else 0
    to_end = []
    if inv:
        if max(b["te"] for b in inv) >= tlen - cfg["end_distance"]:
            to_end.append("reference chromosome end")
        if min(b["ts"] for b in inv) <= cfg["end_distance"]:
            to_end.append("reference chromosome start")
        qlen = inv[0]["qlen"]
        if max(b["qe"] for b in inv) >= qlen - cfg["end_distance"] or min(b["qs"] for b in inv) <= cfg["end_distance"]:
            to_end.append("assembly sequence end")
    return {"candidate": unit["unit"], "assembly": asm, "species": species_of(asm), "call": call.get("call", ""),
            "opposite_fraction": call.get("opposite_fraction", ""), "main_query": main, "junctions": len(mine),
            "labels": ";".join(sorted(j["label"] for j in mine)), "nearest_end_bp": min((min(j["a"]["qe"], j["b"]["qs"], j["qlen"] - max(j["a"]["qe"], j["b"]["qs"])) for j in mine), default=""),
            "inverted_reaches": "; ".join(to_end) or ("no" if inv else ""), "reference_length": tlen}


# ---------------------------------------------------------------- breakpoints, sharing, graph

def side_interval(side, pos, h):
    return (pos - h, pos) if side == "L" else (pos, pos + h)


def breakpoint_sides(junction_rows):
    """{(assembly, breakpoint): {'L': [...], 'R': [...]}} from the used junctions."""
    out = collections.defaultdict(lambda: {"L": [], "R": []})
    for r in junction_rows:
        if not r["junction_id"]:
            continue
        h = int(r["homology_bp"] or 0)
        for k in ("1", "2"):
            bp = r["side{}_bp".format(k)]
            if bp == "other":
                continue
            side, pos = r["side" + k], int(r["side{}_pos".format(k)])
            out[(r["assembly"], bp)][side].append({"pos": pos, "h": h, "label": r["label"], "class": r["class"]})
    return out


def breakpoint_result(L, R):
    """Bases missing (lost) or present on both sides (duplicated) at a breakpoint; ranges cover the homology."""
    if not L or not R:
        return "", "", "one side only ({})".format("L" if L else "R")
    dmin = R["pos"] - L["pos"]
    dmax = dmin + L["h"] + R["h"]
    if dmin <= 0 <= dmax:
        return dmin, dmax, "none lost or duplicated" + (" (within the homology)" if dmax > dmin else "")
    if dmin > 0:
        return dmin, dmax, "lost {} bp".format(fmt_range(dmin, dmax))
    return dmin, dmax, "duplicated {} bp".format(fmt_range(-dmax, -dmin))


def missing_junctions(calls, sides, unit_bp, graph_rows):
    """Rows for assemblies called inverted for a unit but with no junction side at one of its breakpoints."""
    rows, done = [], set()
    for c in calls:
        if c["call"] != "inverted":
            continue
        for k in (1, 2):
            bp = unit_bp.get((c["unit"], k))
            if bp is None or (c["assembly"], bp) in sides or (c["assembly"], bp) in done:
                continue
            done.add((c["assembly"], bp))
            g = graph_rows.get((c["assembly"], c["unit"]))
            rows.append({"assembly": c["assembly"], "species": species_of(c["assembly"]), "family": family_of(c["assembly"]),
                         "chromosome": c["chromosome"], "breakpoint": bp, "result": "no junction found",
                         "graph": "{}: graph {}".format(c["unit"], g.get("bp{}_observed".format(k)) or "-") if g else "",
                         "paf_segments": "{}: PAF segments {}".format(c["unit"], c.get("bp{}_observed".format(k)) or "-"),
                         "note": NOTES.get((c["assembly"], c["chromosome"]), "")})
    return rows


def group_sharing(junction_rows, tolerance):
    """Per junction label, assemblies whose two sides overlap within tolerance (union of overlapping pairs)."""
    by_label = collections.defaultdict(list)
    for r in junction_rows:
        if r["junction_id"] and r["side1_bp"] != "other" and r["side2_bp"] != "other":
            h = int(r["homology_bp"] or 0)
            iv = [side_interval(r["side" + k], int(r["side{}_pos".format(k)]), h) for k in ("1", "2")]
            by_label[(r["chromosome"], r["label"])].append((r, iv))
    groups = []
    for (chrom, label), items in sorted(by_label.items()):
        parent = list(range(len(items)))

        def find(i):
            while parent[i] != i:
                parent[i] = parent[parent[i]]
                i = parent[i]
            return i
        for i in range(len(items)):
            for k in range(i + 1, len(items)):
                if all(items[i][1][s][0] - tolerance <= items[k][1][s][1] and items[k][1][s][0] - tolerance <= items[i][1][s][1]
                       for s in (0, 1)):
                    parent[find(i)] = find(k)
        clusters = collections.defaultdict(list)
        for i in range(len(items)):
            clusters[find(i)].append(items[i])
        ordered = sorted(clusters.values(), key=lambda c: (-len(c), min(iv[0][0] for _, iv in c)))

        def apart(c1, c2):          # both sides must be near for two groups to be near
            return min(max(max(0, y[s][0] - x[s][1], x[s][0] - y[s][1]) for s in (0, 1)) for _, x in c1 for _, y in c2)
        for n, members in enumerate(ordered):
            others = [(apart(members, o), k) for k, o in enumerate(ordered) if k != n]
            close = min(others) if others else None
            rows = [r for r, _ in members]
            groups.append({"chromosome": chrom, "label": label, "group": chr(65 + n) if n < 26 else str(n),
                           "assemblies": ",".join(sorted(r["assembly"] for r in rows)), "n_assemblies": len(rows),
                           "families": len({r["family"] for r in rows}), "species": ",".join(sorted({r["species"] for r in rows})),
                           "n_species": len({r["species"] for r in rows}),
                           "side1": fmt_range(min(iv[0][0] for _, iv in members), max(iv[0][1] for _, iv in members)),
                           "side2": fmt_range(min(iv[1][0] for _, iv in members), max(iv[1][1] for _, iv in members)),
                           "classes": ";".join(sorted({"{} ({} bp)".format(r["class"], r["homology_bp"] or r["inserted_bp"] or 0) for r in rows})),
                           "nearest_group": "{} ({:,} bp)".format(chr(65 + close[1]) if close[1] < 26 else close[1], close[0]) if close else ""})
            for r in rows:
                r["sharing_group"] = groups[-1]["group"]
    return groups


def newest_graph_check(scratch, version, run):
    base = Path(scratch) / "graph" / version / "checks"
    for path in sorted(base.glob("*/inversions.tsv"), reverse=True) if base.exists() else []:
        rows = [r for r in pafkit.read_table(path) if r.get("run") == run]
        if rows:
            return path, {(r["assembly"], r["unit"]): r for r in rows}
    return None, {}


def interval_of(text):
    a, _, b = (text or "").partition("-")
    return (int(a), int(b)) if a.isdigit() and b.isdigit() else None


def compare(ours, theirs, tolerance):
    if theirs is None:
        return "no interval"
    if ours is None:
        return "no junction here"
    if ours[0] <= theirs[1] + tolerance and theirs[0] <= ours[1] + tolerance:
        return "agree"
    gap = theirs[0] - ours[1] if theirs[0] > ours[1] else ours[0] - theirs[1]
    return "differ by {:,} bp".format(gap)


# ---------------------------------------------------------------- the standard arrangement (second pass)

def cs_window(rec, lo, hi):
    """Substitutions, N bases and indels of one alignment within reference [lo, hi), from its cs."""
    pos, snv, n, indels = rec["ts"], 0, 0, []
    for m in pafkit.CS_OP.finditer(rec["cs"] or ""):
        if pos >= hi and not m.group(4):
            break
        if m.group(1):
            pos += int(m.group(1))
        elif m.group(2):
            if lo <= pos < hi:
                if m.group(3).lower() == "n":
                    n += 1
                else:
                    snv += 1
            pos += 1
        elif m.group(4):
            if lo <= pos <= hi:
                indels.append("+{}@{}".format(len(m.group(4)), pos))
                n += m.group(4).lower().count("n")
            if pos > hi:
                break
        elif m.group(5):
            length = len(m.group(5))
            if pos < hi and pos + length > lo:
                indels.append("-{}@{}".format(length, pos))
            pos += length
        else:
            pos += int(m.group(7))
    return snv, n, indels


def lift(rec, pos):
    """The assembly position aligned to reference position pos (the base before, inside a deletion), from the cs."""
    r, q = rec["ts"], 0
    for m in pafkit.CS_OP.finditer(rec["cs"] or ""):
        if m.group(1):
            k = int(m.group(1))
            if r + k > pos:
                q += pos - r
                break
            r, q = r + k, q + k
        elif m.group(2):
            if r == pos:
                break
            r, q = r + 1, q + 1
        elif m.group(4):
            q += len(m.group(4))
        elif m.group(5):
            k = len(m.group(5))
            if r + k > pos:
                break
            r += k
        else:
            r += int(m.group(7))
    return rec["qs"] + q if rec["strand"] == "+" else rec["qe"] - 1 - q


def pass2(task):
    try:
        return _pass2(task)
    except Exception:
        return {"assembly": task["assembly"], "error": traceback.format_exc()}


def _pass2(task):
    asm, windows, lifts, cfg = task["assembly"], task["windows"], task["lifts"], task["cfg"]
    need = collections.defaultdict(list)
    for w in windows:
        need[w["tname"]].append((w["lo"], w["hi"]))
    for c in lifts:
        need[c["tname"]].append((c["lo"], c["hi"]))
    recs, held = [], set()
    with open(task["paf"]) as handle:
        for line in handle:
            f = line.split("\t", 9)
            if len(f) < 9 or f[5] not in need:
                continue
            held.add(f[5])
            ts, te = int(f[7]), int(f[8])
            if not any(ts < hi and te > lo for lo, hi in need[f[5]]):
                continue
            rec = pafkit.parse_record(line, keep_strings=True)
            if rec and rec["tp"] in pafkit.PRIMARY:
                recs.append(rec)
    out = {"assembly": asm, "error": None, "standard": [], "regions": collections.defaultdict(list)}
    for w in windows:
        if w["tname"] not in held:          # this assembly holds no part of the chromosome (YH_LG10Y)
            continue
        here = [r for r in recs if r["tname"] == w["tname"] and r["ts"] < w["hi"] and r["te"] > w["lo"]]
        span = [r for r in here if r["ts"] <= w["lo"] and r["te"] >= w["hi"]]
        row = {"assembly": asm, "species": species_of(asm), "breakpoint": w["bp"], "cluster": w["cluster"],
               "window": "{}-{}".format(w["lo"], w["hi"]), "records": len(here)}
        if span:
            r = max(span, key=lambda x: x["block"])
            snv, n, indels = cs_window(r, w["lo"], w["hi"])
            shown = indels[:20] + (["... {} more".format(len(indels) - 20)] if len(indels) > 20 else [])
            row.update(spanned="yes", alignment="{}:{}-{} ({})".format(r["qname"], r["qs"], r["qe"], r["strand"]),
                       substitutions=snv, n_bases=n, indels=";".join(shown) or "none")
        else:
            ends = sorted({x for r in here for x in (r["ts"], r["te"]) if w["lo"] <= x <= w["hi"]})
            row.update(spanned="no" if here else "no alignment", alignment=";".join(
                "{}:{}-{} ({}) ref {}-{}".format(r["qname"], r["qs"], r["qe"], r["strand"], r["ts"], r["te"]) for r in here[:4]),
                substitutions="", n_bases="", indels="ends at " + ",".join(map(str, ends)) if ends else "")
        out["standard"].append(row)
    wanted = {}
    for c in lifts:
        span = [r for r in recs if r["tname"] == c["tname"] and r["ts"] <= c["lo"] and r["te"] >= c["hi"]]
        if not span:
            continue
        r = max(span, key=lambda x: x["block"])
        q1, q2 = sorted((lift(r, c["lo"]), lift(r, c["hi"])))
        wanted[c["name"] + "@" + c["chromosome"]] = (r, q1, q2, c)
    seqs = read_sequences(task["genome"], {r["qname"] for r, _, _, _ in wanted.values()}) if wanted else {}
    m = cfg["map_flank"]
    for key, (r, q1, q2, c) in wanted.items():
        qseq = seqs.get(r["qname"])
        if qseq is None:
            continue
        a, b = max(0, q1 - m), min(len(qseq), q2 + 1 + m)
        seq = qseq[a:b]
        marks = []
        for lo, hi in c["marks"]:
            p1, p2 = sorted((lift(r, lo), lift(r, hi)))
            marks.append((b - (p2 + 1), b - p1) if r["strand"] == "-" else (p1 - a, p2 + 1 - a))
        if r["strand"] == "-":                 # shown in the reference's orientation
            seq = pafkit.revcomp(seq)
        out["regions"][c["chromosome"]].append({"name": c["name"], "sequence": r["qname"], "start": a, "end": b,
                                                "orientation": r["strand"], "marks": sorted(marks), "seq": seq})
    out["regions"] = dict(out["regions"])
    return out


# ---------------------------------------------------------------- self-homology maps

def map_centers(marks, gap, chrom, tname):
    """The reference's map regions on one chromosome: marks (lo, hi, breakpoint) within gap bp of each other share
    one, so that no two regions overlap; each is named by its breakpoints ('#n' where a name repeats)."""
    groups = []
    for lo, hi, bp in sorted(marks):
        if groups and lo - groups[-1]["hi"] <= gap:
            g = groups[-1]
            g["marks"].append((lo, hi))
            g["hi"] = max(g["hi"], hi)
            if bp not in g["bps"]:
                g["bps"].append(bp)
        else:
            groups.append({"lo": lo, "hi": hi, "marks": [(lo, hi)], "bps": [bp]})
    return unique_names([{"name": "+".join(g["bps"]), "chromosome": chrom, "tname": tname, "lo": g["lo"], "hi": g["hi"],
                          "marks": sorted(set(g["marks"]))} for g in groups])


def junction_regions(marks, seqs, flank):
    """An assembly's map regions on one chromosome. Per sequence, junctions (query, lo, hi, label) within 2 x flank bp
    of each other share one region, so that no two regions overlap: flank bp beyond the outermost, each junction a
    mark. Named by the first junction's label, '+n' for n more ('#n' where a name repeats)."""
    by_query = collections.defaultdict(list)
    for q, lo, hi, label in marks:
        by_query[q].append((lo, hi, label))
    out = []
    for q in sorted(by_query):
        qseq, groups = seqs[q], []
        for lo, hi, label in sorted(by_query[q]):
            if groups and lo - groups[-1]["hi"] <= 2 * flank:
                g = groups[-1]
                g["marks"].append((lo, hi))
                g["labels"].append(label)
                g["hi"] = max(g["hi"], hi)
            else:
                groups.append({"lo": lo, "hi": hi, "marks": [(lo, hi)], "labels": [label]})
        for g in groups:
            c0, c1 = max(0, g["lo"] - flank), min(len(qseq), g["hi"] + flank)
            more = len(g["labels"]) - 1
            out.append({"name": g["labels"][0] + ("+{}".format(more) if more else ""), "sequence": q, "start": c0,
                        "end": c1, "orientation": "+", "labels": g["labels"],
                        "marks": [(a - c0, b - c0) for a, b in g["marks"]], "seq": qseq[c0:c1]})
    return unique_names(out)


def unique_names(regions):
    seen, k = collections.Counter(r["name"] for r in regions), collections.Counter()
    for r in regions:
        if seen[r["name"]] > 1:
            k[r["name"]] += 1
            r["name"] = "{}#{}".format(r["name"], k[r["name"]])
    return regions


def mark_distance(marks, s, e):
    """Distance from [s, e) to the nearest mark; 0 where they touch or overlap."""
    return min((lo - e if e <= lo else s - hi if s >= hi else 0) for lo, hi in marks)


def genome_span(region, s, e):
    if region["orientation"] == "-":
        return "{}:{}-{}".format(region["sequence"], region["end"] - e, region["end"] - s)
    return "{}:{}-{}".format(region["sequence"], region["start"] + s, region["start"] + e)


def classify_repeats(hits, regions, near):
    """Rows for repeats between regions (inverted or direct), and for repeats within a region (local) with a copy at a
    mark; each pair once. Returns the rows and the number of local repeats away from the marks."""
    by_name = {r["name"]: r for r in regions}
    rows, seen, elsewhere = [], set(), 0
    for h in hits:
        a, b = (h["qname"], h["qs"], h["qe"]), (h["tname"], h["ts"], h["te"])
        if a == b or h["qname"] not in by_name or h["tname"] not in by_name:
            continue
        key = (min(a, b), max(a, b), h["strand"])
        if key in seen:
            continue
        seen.add(key)
        (n1, s1, e1), (n2, s2, e2) = key[0], key[1]
        d1 = mark_distance(by_name[n1]["marks"], s1, e1)
        d2 = mark_distance(by_name[n2]["marks"], s2, e2)
        at = "both" if d1 <= near and d2 <= near else "one" if min(d1, d2) <= near else "neither"
        if n1 == n2 and at == "neither":
            elsewhere += 1
            continue
        if n1 != n2:
            cls = "inverted repeat" if h["strand"] == "-" else "direct repeat"
        else:
            cls = "local repeat, inverted" if h["strand"] == "-" else "local repeat, direct"
        rows.append({"region1": n1, "copy1": genome_span(by_name[n1], s1, e1), "distance1": d1,
                     "region2": n2, "copy2": genome_span(by_name[n2], s2, e2), "distance2": d2,
                     "strand": h["strand"], "length": max(e1 - s1, e2 - s2),
                     "seed_cover": "{:.3f}".format(h["matches"] / h["block"]) if h["block"] else "",
                     "identity": "", "pair": "", "class": cls, "at_marks": at, "_copies": ((n1, s1, e1), (n2, s2, e2))})
    return rows, elsewhere


def pair_identity(row, by_name, mm, work):
    """A repeat's two copies aligned base by base: (identity, what happened)."""
    (n1, s1, e1), (n2, s2, e2) = row["_copies"]
    work.mkdir(parents=True, exist_ok=True)
    fasta = work / "pair.fa"
    write_fasta(fasta, [("copy1", by_name[n1]["seq"][s1:e1]), ("copy2", by_name[n2]["seq"][s2:e2])])
    try:
        hits = parse_hits(mm.pairmap(fasta))
    except TimedOut as err:
        return "", str(err)
    except RuntimeError as err:
        return "", "failed: {}".format((str(err).splitlines() or [""])[0][:120])
    two = [h for h in hits if h["qname"] != h["tname"] and h["strand"] == row["strand"] and h["block"]]
    if not two:
        return "", "no alignment"
    h = max(two, key=lambda x: x["block"])
    return "{:.3f}".format(h["matches"] / h["block"]), "aligned {:,} bp".format(h["block"])


def map_worker(task):
    """One self-homology map: one arrangement's regions on one chromosome. Never raises: a stopped or failed map is
    reported in its row."""
    started = time.time()
    regions = task["regions"]
    out = {"chromosome": task["chromosome"], "arrangement": task["kind"], "assembly": task["assembly"],
           "regions": len(regions), "bases": sum(len(r["seq"]) for r in regions), "hits": "", "rows": "",
           "local_elsewhere": "", "pairs_aligned": "", "status": "", "seconds": "", "repeats": [], "plot": [],
           "error": None}
    try:
        _map_worker(task, out)
    except TimedOut as err:
        out.update(status=str(err), error="minimap2 {}".format(err))
    except Exception:
        out.update(status="failed", error=traceback.format_exc())
    out["seconds"] = round(time.time() - started, 1)
    return out


def _map_worker(task, out):
    regions, mm, work = task["regions"], task["mm"], Path(task["work"])
    work.mkdir(parents=True, exist_ok=True)
    fasta = work / "regions.fa"
    write_fasta(fasta, [(r["name"], r["seq"]) for r in regions])
    hits = parse_hits(mm.selfmap(fasta))
    rows, elsewhere = classify_repeats(hits, regions, task["near"])
    by_name = {r["name"]: r for r in regions}
    todo = sorted((r for r in rows if r["region1"] != r["region2"] and r["at_marks"] == "both"), key=lambda r: -r["length"])
    for k, r in enumerate(todo):
        if k < task["pair_limit"]:
            r["identity"], r["pair"] = pair_identity(r, by_name, mm, work / "pair{}".format(k))
        else:
            r["pair"] = "not aligned (beyond the {} longest)".format(task["pair_limit"])
    for r in rows:
        del r["_copies"]
    longest = sorted((h for h in hits if h["qname"] in by_name and h["tname"] in by_name), key=lambda h: -h["block"])
    out.update(hits=len(hits), rows=len(rows), local_elsewhere=elsewhere, status="done", repeats=rows,
               pairs_aligned=sum(1 for r in todo if r["identity"]),
               plot=[(h["qname"], h["qs"], h["qe"], h["tname"], h["ts"], h["te"], h["strand"]) for h in longest[:PLOT_HITS]])
    shutil.rmtree(work, ignore_errors=True)


def plot_maps(path, chrom, panels):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection
    cols = min(4, len(panels))
    rows = (len(panels) + cols - 1) // cols
    fig, axes = plt.subplots(rows, cols, figsize=(3.6 * cols, 3.6 * rows), squeeze=False)
    for ax in axes.flat[len(panels):]:
        ax.axis("off")
    for ax, (title, regions, res) in zip(axes.flat, panels):
        offset, total = {}, 0
        for r in regions:
            offset[r["name"]] = total
            total += len(r["seq"])
        segs = {"+": [], "-": []}
        for qn, qs, qe, tn, ts, te, strand in res["plot"]:
            y0, y1 = (offset[qn] + qs, offset[qn] + qe) if strand == "+" else (offset[qn] + qe, offset[qn] + qs)
            segs[strand].append([(offset[tn] + ts, y0), (offset[tn] + te, y1)])
        for strand, colour in (("+", "#2b6cb0"), ("-", "#c53030")):
            if segs[strand]:
                ax.add_collection(LineCollection(segs[strand], colors=colour, linewidths=1.0))
        for r in regions:
            o = offset[r["name"]]
            for v in (o, o + len(r["seq"])):
                ax.axvline(v, color="#999999", lw=0.5)
                ax.axhline(v, color="#999999", lw=0.5)
            for lo, hi in r["marks"]:
                ax.axvline(o + (lo + hi) / 2, color="black", lw=0.5, ls="--")
                ax.axhline(o + (lo + hi) / 2, color="black", lw=0.5, ls="--")
        ax.plot([0, total], [0, total], color="#dddddd", lw=0.5, zorder=0)
        ax.set_xlim(0, total)
        ax.set_ylim(total, 0)
        ax.set_xticks([offset[r["name"]] + len(r["seq"]) / 2 for r in regions])
        ax.set_xticklabels([r["name"] for r in regions], fontsize=6, rotation=30)
        ax.set_yticks([])
        if res["status"] != "done":
            note = " ({})".format(res["status"])
        elif res["hits"] > len(res["plot"]):
            note = " (longest {:,} of {:,} hits)".format(len(res["plot"]), res["hits"])
        else:
            note = ""
        ax.set_title(title + note, fontsize=8)
    fig.suptitle("{}: self-homology around the breakpoints (blue direct, red inverted; dashed: breakpoints or "
                 "junctions)".format(chrom), fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


# ---------------------------------------------------------------- the report

def table(header, rows):
    cell = lambda x: str(x).replace("|", "\\|")
    out = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    out += ["| " + " | ".join(cell(x) for x in r) + " |" for r in rows]
    return out


def write_summary(path, ctx):
    calls, rows, bprows, groups, std, reps, cands = (ctx[k] for k in ("calls", "junctions", "breakpoints", "sharing",
                                                                         "standard", "repeats", "candidates"))
    lines = ["# Inversion junctions, stage 1 ({})".format(ctx["stamp"]), "",
             "Evidence per assembly for project 2b; not calls. Reference coordinates are 0-based and half-open, as in "
             "PAF. Minimap2: {}. Repository version {}.".format(ctx["minimap2"], ctx["version"]), "",
             "Graph intervals from: {}".format(ctx["graph_path"] or "none found"), ""]
    lines += ["## Calls (summarize_pairwise.py's rules)", ""]
    units = sorted({(c["kind"] != "published", unit_key(c["unit"]), c["unit"]) for c in calls})
    trows = []
    for _, _, u in units:
        cs = [c for c in calls if c["unit"] == u]
        trows.append([u, ", ".join(sorted(c["assembly"] for c in cs if c["call"] == "inverted")) or "none",
                      sum(c["call"] == "normal" for c in cs), ", ".join(sorted(c["assembly"] for c in cs if c["call"] == "unresolved")) or "none",
                      ", ".join(sorted(c["assembly"] for c in cs if c["call"] == "not on this chromosome")) or "none"])
    lines += table(["unit", "inverted", "normal (n)", "unresolved", "not on this chromosome"], trows)
    lines += ["", "## Junctions by label", "", "Used junctions (a side at a breakpoint), by label: assemblies, and how many "
              "of each class (homology or inserted length in brackets: smallest-largest).", ""]
    trows = []
    by_label = collections.defaultdict(list)
    for r in rows:
        if r["junction_id"]:
            by_label[(r["chromosome"], r["label"])].append(r)
    for (chrom, label), rs in sorted(by_label.items(), key=lambda kv: (chrom_key(kv[0][0]), kv[0][1])):
        counts = collections.Counter(r["class"] for r in rs)
        sizes = [int(r["homology_bp"] or r["inserted_bp"] or 0) for r in rs if r["realigned"] == "yes"]
        trows.append([chrom, label, len(rs), "; ".join("{} {}".format(k, v) for k, v in sorted(counts.items())),
                      fmt_range(min(sizes), max(sizes)) if sizes else ""])
    lines += table(["chromosome", "junction", "assemblies", "classes", "bp"], trows)
    lines += ["", "## Breakpoints: bases lost or duplicated at the junctions", ""]
    trows = []
    by_bp = collections.defaultdict(list)
    for b in bprows:
        by_bp[(b["chromosome"], b["breakpoint"])].append(b)
    for (chrom, bp), bs in sorted(by_bp.items(), key=lambda kv: (chrom_key(kv[0][0]), kv[0][1])):
        counts = collections.Counter(b["result"] for b in bs)
        trows.append([chrom, bp, len(bs), "; ".join("{} ({})".format(k, v) for k, v in counts.most_common()),
                      "; ".join(sorted({b["graph"] for b in bs if b["graph"]}))])
    lines += table(["chromosome", "breakpoint", "assemblies", "results", "against the graph"], trows)
    lines += ["", "## Sharing (sides overlapping within {} bp)".format(ctx["share_tolerance"]), "",
              "Groups a few bp apart may be one junction with a substitution next to it, which stops an alignment short: "
              "compare their views in junction_views.txt.", ""]
    lines += table(["junction", "group", "assemblies", "families", "species", "side 1", "side 2", "classes", "nearest group"],
                   [[g["label"], g["group"], g["assemblies"], g["families"], g["species"], g["side1"], g["side2"], g["classes"],
                     g["nearest_group"]] for g in groups])
    lines += ["", "## The standard arrangement at the breakpoints", "",
              "Assemblies with no junction at a breakpoint: are the other assemblies' junction positions spanned by one alignment?", ""]
    trows = []
    by_w = collections.defaultdict(list)
    for s in std:
        by_w[(s["breakpoint"], s["cluster"], s["window"])].append(s)
    for (bp, cl, win), ss in sorted(by_w.items()):
        notspan = [s["assembly"] for s in ss if s["spanned"] != "yes"]
        ind = sorted({"{} {}".format(s["assembly"], s["indels"]) for s in ss if s["spanned"] == "yes" and s["indels"] != "none"})
        trows.append([bp, cl, win, sum(s["spanned"] == "yes" for s in ss), ", ".join(notspan) or "none", "; ".join(ind)[:400] or "none"])
    lines += table(["breakpoint", "cluster", "window", "spanned", "not spanned", "indels in the window"], trows)
    maps = ctx["maps"]
    done = [x for x in maps if x["status"] == "done"]
    lines += ["", "## Self-homology maps", "",
              "{} of {} maps done; each minimap2 call is stopped after {} s.".format(len(done), len(maps), ctx["timeout"]), ""]
    notdone = [x for x in maps if x["status"] != "done"]
    if notdone:
        lines += ["Not done (their inputs are in `stopped_maps/`):", ""]
        lines += table(["chromosome", "arrangement", "assembly", "regions", "bases", "status", "seconds"],
                       [[x["chromosome"], x["arrangement"], x["assembly"], x["regions"], x["bases"], x["status"],
                         x["seconds"]] for x in notdone])
        lines += [""]
    slow = sorted(done, key=lambda x: -x["seconds"])[:5]
    lines += ["The slowest: " + ("; ".join("{} {} {}, {:,} bp, {} s".format(x["chromosome"], x["arrangement"], x["assembly"],
                                                                         x["bases"], x["seconds"]) for x in slow) or "none")]
    lines += ["", "## Repeats at the breakpoints (self-homology maps)", "",
              "Approximate (the cookbook's map, without base-level alignment); seed cover is not identity. Identity comes "
              "from aligning the two copies base by base, for pairs between regions with both copies within {:,} bp of "
              "their breakpoints or junctions (the {} longest per map).".format(ctx["near"], ctx["pair_limit"]), ""]
    trows = []
    by_map = collections.defaultdict(list)
    for r in reps:
        by_map[(r["chromosome"], r["arrangement"], r["assembly"])].append(r)
    for (chrom, arr, asm), rs in sorted(by_map.items(), key=lambda kv: (chrom_key(kv[0][0]), kv[0][1], kv[0][2])):
        both = [r for r in rs if r["at_marks"] == "both"]
        inv = [r for r in both if r["class"] == "inverted repeat"]
        dirr = [r for r in both if r["class"] == "direct repeat"]
        loc = [r for r in both if r["class"].startswith("local")]
        best = max(inv, key=lambda r: int(r["length"]), default=None)
        trows.append([chrom, arr, asm, len(rs), len(inv), len(dirr), len(loc),
                      "{} bp, {}".format(best["length"], "identity {}".format(best["identity"]) if best["identity"]
                                         else "seed cover {} ({})".format(best["seed_cover"], best["pair"] or "not aligned"))
                      if best else ""])
    lines += table(["chromosome", "arrangement", "assembly", "rows", "inverted at both", "direct at both", "local at mark",
                    "longest inverted at both"], trows)
    lines += ["", "## Candidates (evidence for 2b)", ""]
    lines += table(["candidate", "assembly", "call", "junctions", "nearest sequence end", "inverted stretch reaches", "submitter"],
                   [[c["candidate"], c["assembly"], c["call"], c["labels"] or "none", c["nearest_end_bp"], c["inverted_reaches"],
                     c.get("submitter", "")] for c in cands])
    pilot = [r for r in rows if r["assembly"] == PILOT[0] and r["view"]
             and (units_in(r["side1_bp"]) | units_in(r["side2_bp"])) & set(PILOT[1])]
    lines += ["", "## Read these first: {}'s junctions on units {}".format(PILOT[0], ", ".join(PILOT[1])), "",
              "Side 1 continues past its end and side 2 before its start (upper case where they match the assembly); "
              "^ marks homology, + inserted sequence.", ""]
    for r in pilot:
        lines += view_block(r)
    if not pilot:
        lines += ["(none: {} has no realigned junction on these units in this run)".format(PILOT[0])]
    if ctx["errors"]:
        lines += ["", "## Errors", ""] + ["- {}: {}".format(a, e.strip().splitlines()[-1]) for a, e in ctx["errors"]]
    Path(path).write_text("\n".join(lines) + "\n")


def view_block(r):
    v = r["view"]
    return ["**{assembly} {label}** ({class}; homology {homology_bp} bp, inserted {inserted_bp} bp) on {query} at {query_start:,}; "
            "side 1 {side1_bp}{side1} at {side1_pos:,}, side 2 {side2_bp}{side2} at {side2_pos:,}".format(**r), "", "```",
            "side 1    " + v["side1"], "assembly  " + v["assembly"], "side 2    " + v["side2"], "          " + v["mark"], "```", ""]


# ---------------------------------------------------------------- main

def load_deps():
    from ga_common.paths import Paths
    from ga_common import panel
    deps = pafkit.load_deps()
    pan = panel.read_panel(str(Paths.load().config_dir / "genome_panel_P1.tsv"))
    deps.info = {r["id"]: {"submitter": r.get("submitter", ""), "sex": r.get("sex", "")} for r in pan.rows}
    return deps


def parse_args(argv):
    defaults = vars(sp.parse_args([]))
    a = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    a.add_argument("--version", default="PW_v1", help="the pairwise version folder (default: %(default)s)")
    a.add_argument("--preset", default="asm5")
    a.add_argument("--scratch", type=Path, default=DEFAULT_SCRATCH)
    a.add_argument("--units", type=Path, default=REPO / "published" / "kumar2025_suppfile4_breakpoints.tsv")
    a.add_argument("--candidates", type=Path, help="unit, chromosome, bp1, bp2 (default: LG15 and LG22 from zip 028)")
    a.add_argument("--unit", action="append", help="only these units (repeatable)")
    a.add_argument("--only", action="append", help="only these assemblies (repeatable)")
    a.add_argument("--graph-version", default="GR_v1")
    a.add_argument("--graph-run", default="all")
    for key in SP_KEYS:
        a.add_argument("--" + key.replace("_", "-"), type=type(defaults[key]), default=defaults[key],
                       help="as in summarize_pairwise.py (default: %(default)s)")
    a.add_argument("--margin", type=int, default=1_000_000, help="a junction side belongs to a breakpoint within this distance")
    a.add_argument("--bridge", type=int, default=200_000, help="largest interposed block bridged")
    a.add_argument("--anchor", type=int, default=20_000, help="bases of each anchor in the realignment window")
    a.add_argument("--slack", type=int, default=2_000, help="diagonal tolerance and region margin of the realignment")
    a.add_argument("--join", type=int, default=1_000, help="largest gap between pieces of one side's alignment")
    a.add_argument("--max-gap", type=int, default=200_000, help="largest gap or overlap between anchors to realign")
    a.add_argument("--micro", type=int, default=20, help="largest microhomology (default: %(default)s)")
    a.add_argument("--near-n", type=int, default=1_000, help="N bases counted within this distance of a junction")
    a.add_argument("--share-tolerance", type=int, default=0, help="sides this far apart still count as shared "
                                                                     "(default: %(default)s, the homology intervals must overlap)")
    a.add_argument("--cluster-gap", type=int, default=50_000, help="junction positions this far apart are separate clusters")
    a.add_argument("--pad", type=int, default=1_000, help="padding of the standard-arrangement window")
    a.add_argument("--map-flank", type=int, default=50_000, help="each side of a breakpoint in the self-homology maps")
    a.add_argument("--near", type=int, default=1_000, help="a repeat copy within this distance is at its breakpoint")
    a.add_argument("--pair-limit", type=int, default=50, help="pairs aligned base by base per map, the longest first "
                                                                  "(default: %(default)s)")
    a.add_argument("--minimap2-timeout", type=int, default=600, help="seconds before a minimap2 call is stopped "
                                                                         "(default: %(default)s)")
    a.add_argument("--end-distance", type=int, default=100_000, help="a stretch this close to an end reaches it")
    a.add_argument("--fasta-flank", type=int, default=2_000)
    a.add_argument("--standard", action="append", help="standard-arrangement assemblies mapped beside the reference "
                                                       "(default: AC_fAstCal68)")
    a.add_argument("--minimap2", default="minimap2")
    a.add_argument("--no-plots", action="store_true")
    a.add_argument("--stamp", help=argparse.SUPPRESS)
    a.add_argument("--go", action="store_true")
    pafkit.add_throttle_arguments(a)
    args = a.parse_args(argv)
    args.standard = args.standard or ["AC_fAstCal68"]
    return args


def run_all(func, tasks, jobs):
    if jobs <= 1 or len(tasks) <= 1:
        return [func(t) for t in tasks]
    ctx = multiprocessing.get_context("fork")
    with concurrent.futures.ProcessPoolExecutor(max_workers=jobs, mp_context=ctx) as pool:
        return list(pool.map(func, tasks))


def clusters_of(positions, gap):
    out = []
    for p in sorted(positions):
        if out and p - out[-1][-1] <= gap:
            out[-1].append(p)
        else:
            out.append([p])
    return out


def main(argv=None, deps=None, mm=None, now=None):
    args = parse_args(argv)
    p = sp.Params(args)
    scratch = Path(args.scratch).expanduser()
    pw = scratch / "pairwise" / args.version
    rows = [r for r in pafkit.read_manifest(pw) if r["direction"] == "forward" and r["preset"] == args.preset
            and r["exit_status"] == "0" and (not args.only or r["query_id"] in args.only)]
    units = load_units(args.units, read_candidates(args.candidates), args.unit)
    bps = build_breakpoints(units)
    graph_path, graph_rows = newest_graph_check(scratch, args.graph_version, args.graph_run)
    stamp = args.stamp or (now or datetime.datetime.now(datetime.timezone.utc)).strftime("%Y%m%d-%H%M%S")
    outdir = pw / "junctions" / stamp
    jobs = max(1, getattr(args, "max_jobs", None) or 1)
    threads = max(1, getattr(args, "threads", None) or 1)
    print("inversion_junctions.py ({}): {} forward {} runs in {}; units {}; {} breakpoints; graph intervals from {}; "
          "{} at a time, minimap2 with {} thread(s)".format(read_version(), len(rows), args.preset, pw,
                                                            ", ".join(u["unit"] for u in units), sum(len(v) for v in bps.values()),
                                                            graph_path or "(no graph check found)", jobs, threads))
    if not args.go:
        print("minimap2: {}".format(shutil.which(args.minimap2) or "NOT FOUND (activate ga-alignment)"))
        print("  realignment:          minimap2 {} -t {} regions.fa window.fa".format(" ".join(Minimap2.REALIGN), threads))
        print("  self-homology map:    minimap2 {} -t {} regions.fa regions.fa".format(" ".join(Minimap2.SELFMAP), threads))
        print("  two repeat copies:    minimap2 {} -t {} pair.fa pair.fa".format(" ".join(Minimap2.PAIRMAP), threads))
        print("  each call stopped after {} s".format(args.minimap2_timeout))
        for r in rows:
            print("  {:<24} {}".format(r["query_id"], r["paf"]))
        print("Dry run: nothing has been read or written. Add --go to write\n  {}".format(outdir))
        return 0
    if outdir.exists():
        print("STOP: {} already exists, and this script never overwrites.".format(outdir), file=sys.stderr)
        return 2
    started = time.time()
    deps = deps or load_deps()
    mm = mm or Minimap2(args.minimap2, threads, args.minimap2_timeout)
    mm_version = mm.version()
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        ok, text = self_test(mm, Path(tmp))
    print("minimap2 {}: self-test {}: {}".format(mm_version, "ok" if ok else "FAILED", text), flush=True)
    if not ok:
        print("STOP: minimap2 did not do what this script needs; nothing was written.", file=sys.stderr)
        return 2
    ref_path = deps.locate(deps.reference_id)
    ref_labels = {n: e.get("chr_name", "") for n, e in pafkit.provenance_sequences(ref_path).items()}
    tname_of = {label: n for n, label in ref_labels.items() if label}
    missing = sorted(c for c in bps if c not in tname_of)
    if missing:
        print("STOP: no reference sequence labelled {}".format(", ".join(missing)), file=sys.stderr)
        return 2
    tname_of = {c: tname_of[c] for c in bps}
    _REF.clear()
    _REF.update(read_sequences(ref_path, tname_of.values()))
    outdir.mkdir(parents=True)
    cfg = {k: getattr(args, k) for k in ("margin", "bridge", "anchor", "slack", "join", "max_gap", "micro", "near_n",
                                         "map_flank", "end_distance", "fasta_flank")}
    print("Pass 1: calls, junctions and their realignment ...", flush=True)
    tasks = [{"assembly": r["query_id"], "paf": str(pw / r["paf"]), "genome": str(deps.locate(r["query_id"])), "p": p,
              "cfg": cfg, "mm": mm, "units": units, "bps": bps, "tname_of": tname_of,
              "work": str(outdir / "work" / r["query_id"])} for r in rows]
    res1 = run_all(pass1, tasks, jobs)
    errors = [(r["assembly"], r["error"]) for r in res1 if r.get("error")]
    good = [r for r in res1 if not r.get("error")]
    calls = [c for r in good for c in r["calls"]]
    jrows = [j for r in good for j in r["junctions"]]
    errors += [("realignment {} {} {}".format(j["assembly"], j["label"], j["query"]), j["realigned"]) for j in jrows
               if str(j["realigned"]).startswith("no: stopped after")]
    info = getattr(deps, "info", {})
    for c in calls:
        g = graph_rows.get((c["assembly"], c["unit"]))
        c["graph_call"] = g["call"] if g else ""
    # breakpoints per assembly
    sides = breakpoint_sides(jrows)
    unit_bp = bp_of_unit(bps)
    bprows = []
    for (asm, bp), sd in sorted(sides.items()):
        chrom = next(c for c, lst in bps.items() if any(b["id"] == bp for b in lst))
        b = next(x for x in bps[chrom] if x["id"] == bp)
        L, R = (min(sd["L"], key=lambda x: x["pos"]) if sd["L"] else None), (min(sd["R"], key=lambda x: x["pos"]) if sd["R"] else None)
        dmin, dmax, result = breakpoint_result(L, R)
        ours = None
        if L or R:
            ivs = ([side_interval("L", L["pos"], L["h"])] if L else []) + ([side_interval("R", R["pos"], R["h"])] if R else [])
            ours = (min(i[0] for i in ivs), max(i[1] for i in ivs))
        graph, paf = [], []
        for (u, k), bid in unit_bp.items():
            if bid != bp:
                continue
            g = graph_rows.get((asm, u))
            if g and g.get("call") == "inverted":
                graph.append("{}: {}".format(u, compare(ours, interval_of(g.get("bp{}_observed".format(k))), p.breakpoint_tolerance)))
            c = next((x for x in calls if x["assembly"] == asm and x["unit"] == u), None)
            if c and c["call"] == "inverted":
                paf.append("{}: {}".format(u, compare(ours, interval_of(c.get("bp{}_observed".format(k))), p.breakpoint_tolerance)))
        bprows.append({"assembly": asm, "species": species_of(asm), "family": family_of(asm), "chromosome": chrom,
                       "breakpoint": bp, "published": "{}-{}".format(b["start"], b["end"]),
                       "L_end": L["pos"] if L else "", "L_homology": L["h"] if L else "", "L_junction": L["label"] if L else "",
                       "R_start": R["pos"] if R else "", "R_homology": R["h"] if R else "", "R_junction": R["label"] if R else "",
                       "several": "yes" if len(sd["L"]) > 1 or len(sd["R"]) > 1 else "", "difference_min": dmin,
                       "difference_max": dmax, "result": result, "graph": "; ".join(graph), "paf_segments": "; ".join(paf),
                       "note": NOTES.get((asm, chrom), "")})
    bprows += missing_junctions(calls, sides, unit_bp, graph_rows)
    groups = group_sharing(jrows, args.share_tolerance)
    # the standard arrangement: windows around the junctions' positions, for assemblies without a junction there
    windows, centers = [], {}
    by_bp_iv = collections.defaultdict(list)
    for (asm, bp), sd in sides.items():
        for side in ("L", "R"):
            for x in sd[side]:
                by_bp_iv[bp].append(side_interval(side, x["pos"], x["h"]))
    have = collections.defaultdict(set)
    for (asm, bp) in sides:
        have[bp].add(asm)
    for chrom, lst in bps.items():
        marks = []
        for b in lst:
            ivs = by_bp_iv.get(b["id"], [])
            pos = [x for iv in ivs for x in iv]
            cl = clusters_of(pos, args.cluster_gap) if pos else [[b["start"], b["end"]]]
            for n, c in enumerate(cl, 1):
                windows.append({"tname": tname_of[chrom], "chromosome": chrom, "bp": b["id"], "cluster": n,
                                "lo": max(0, min(c) - args.pad), "hi": min(len(_REF[tname_of[chrom]]), max(c) + args.pad),
                                "carriers": have.get(b["id"], set())})
            marks += [(lo, hi, b["id"]) for lo, hi in ivs] or [(b["start"], b["end"], b["id"])]
        # map regions on the chromosome: marks within 2 x --map-flank share one, so that no two regions overlap
        centers[chrom] = map_centers(marks, max(args.cluster_gap, 2 * args.map_flank), chrom, tname_of[chrom])
    print("Pass 2: the standard arrangement at {} windows ...".format(len(windows)), flush=True)
    t2 = []
    for r in rows:
        asm = r["query_id"]
        ws = [dict(w, carriers=None) for w in windows if asm not in w["carriers"]]
        lifts = [c for cs in centers.values() for c in cs] if asm in args.standard else []
        if ws or lifts:
            t2.append({"assembly": asm, "paf": str(pw / r["paf"]), "genome": str(deps.locate(asm)), "windows": ws,
                       "lifts": lifts, "cfg": cfg})
    res2 = run_all(pass2, t2, jobs)
    errors += [(r["assembly"], r["error"]) for r in res2 if r.get("error")]
    std = [s for r in res2 if not r.get("error") for s in r["standard"]]
    # self-homology maps: the reference, the standard assemblies, and every assembly with a junction near a breakpoint
    m = args.map_flank
    mtasks = []
    for chrom in sorted(bps, key=chrom_key):
        tname = tname_of[chrom]
        rseq = _REF[tname]
        ref_regions = []
        for c in centers[chrom]:
            a, z = max(0, c["lo"] - m), min(len(rseq), c["hi"] + m)
            ref_regions.append({"name": c["name"], "sequence": tname, "start": a, "end": z, "orientation": "+",
                                "marks": [(lo - a, hi - a) for lo, hi in c["marks"]], "seq": rseq[a:z]})
        arrangements = [("reference", deps.reference_id, ref_regions)]
        arrangements += [("standard", r["assembly"], r["regions"][chrom]) for r in res2
                         if not r.get("error") and r["assembly"] in args.standard and r["regions"].get(chrom)]
        arrangements += [("junctions", r["assembly"], r["regions"][chrom]) for r in sorted(good, key=lambda x: x["assembly"])
                         if r["regions"].get(chrom)]
        for kind, asm, regions in arrangements:
            if regions:
                mtasks.append({"chromosome": chrom, "kind": kind, "assembly": asm, "regions": regions, "mm": mm,
                               "near": args.near, "pair_limit": args.pair_limit,
                               "work": str(outdir / "work" / "maps" / "{}_{}_{}".format(chrom, kind, asm))})
    print("Self-homology maps: {} maps, {} at a time ...".format(len(mtasks), jobs), flush=True)
    res3 = run_all(map_worker, mtasks, jobs)
    reps, plots, maprows = [], collections.defaultdict(list), []
    for t, r in zip(mtasks, res3):
        maprows.append(r)
        reps += [dict(x, chromosome=r["chromosome"], arrangement=r["arrangement"], assembly=r["assembly"]) for x in r["repeats"]]
        plots[r["chromosome"]].append(("{}: {}".format(r["arrangement"], r["assembly"]), t["regions"], r))
        if r["status"] != "done":
            errors.append(("self-homology map {} {} {}".format(r["chromosome"], r["arrangement"], r["assembly"]),
                           r["error"] or r["status"]))
            kept = Path(t["work"]) / "regions.fa"          # its input, for a look at what stopped it
            if kept.exists():
                (outdir / "stopped_maps").mkdir(exist_ok=True)
                shutil.copy(kept, outdir / "stopped_maps" / "{}_{}_{}.fa".format(r["chromosome"], r["arrangement"], r["assembly"]))
    # candidates
    cands = [c for r in good for c in r["candidates"]]
    for c in cands:
        c["submitter"] = info.get(c["assembly"], {}).get("submitter", "(not in the panel)")
    # write
    write_fasta(outdir / "junctions.fa", [x for r in good for x in r["fasta"]])
    write_fasta(outdir / "inserted.fa", [x for r in good for x in r["inserted"]])
    pafkit.write_tsv(outdir / "calls.tsv", ["assembly", "unit", "kind", "chromosome", "call", "graph_call", "opposite_fraction",
                                            "main_query", "background_strand", "reason", "inverted_start", "inverted_end",
                                            "bp1_observed", "bp2_observed", "note"], calls)
    jcols = ["assembly", "species", "family", "chromosome", "label", "kind", "role", "via", "query", "query_length",
             "query_start", "query_end", "end_distance", "anchor1", "anchor2", "query_gap", "side1_bp", "side1", "side1_paf",
             "side1_pos", "side1_distance", "side2_bp", "side2", "side2_paf", "side2_pos", "side2_distance", "realigned",
             "class", "homology_bp", "inserted_bp", "homology_seq", "n_near_junction", "secondary_at_junction",
             "secondary_targets", "elsewhere_in_gap", "sharing_group", "junction_id"]
    pafkit.write_tsv(outdir / "junctions.tsv", jcols, jrows)
    pafkit.write_tsv(outdir / "breakpoints.tsv", ["assembly", "species", "family", "chromosome", "breakpoint", "published",
                                                  "L_end", "L_homology", "L_junction", "R_start", "R_homology", "R_junction",
                                                  "several", "difference_min", "difference_max", "result", "graph",
                                                  "paf_segments", "note"], bprows)
    pafkit.write_tsv(outdir / "sharing.tsv", ["chromosome", "label", "group", "n_assemblies", "families", "n_species",
                                              "species", "side1", "side2", "classes", "nearest_group", "assemblies"], groups)
    pafkit.write_tsv(outdir / "standard.tsv", ["breakpoint", "cluster", "window", "assembly", "species", "spanned",
                                               "alignment", "substitutions", "n_bases", "indels", "records"], std)
    pafkit.write_tsv(outdir / "repeats.tsv", ["chromosome", "arrangement", "assembly", "class", "at_marks", "strand", "length",
                                              "seed_cover", "identity", "pair", "region1", "copy1", "distance1", "region2",
                                              "copy2", "distance2"], reps)
    pafkit.write_tsv(outdir / "maps.tsv", ["chromosome", "arrangement", "assembly", "regions", "bases", "hits", "rows",
                                           "local_elsewhere", "pairs_aligned", "status", "seconds"], maprows)
    pafkit.write_tsv(outdir / "candidates.tsv", ["candidate", "assembly", "species", "submitter", "call", "opposite_fraction",
                                                 "main_query", "junctions", "labels", "nearest_end_bp", "inverted_reaches",
                                                 "reference_length"], cands)
    pafkit.write_tsv(outdir / "local_alignments.tsv", ["junction_id", "target", "qs", "qe", "strand", "ts", "te", "matches",
                                                       "block", "used"], [x for r in good for x in r["local"]])
    with open(outdir / "junction_views.txt", "w") as handle:
        for r in jrows:
            if r["view"]:
                handle.write("\n".join(view_block(r)) + "\n")
    ctx = {"stamp": stamp, "minimap2": mm_version, "version": read_version(), "graph_path": graph_path, "calls": calls,
           "junctions": jrows, "breakpoints": bprows, "sharing": groups, "standard": std, "repeats": reps,
           "candidates": cands, "errors": errors, "share_tolerance": args.share_tolerance, "near": args.near,
           "maps": maprows, "pair_limit": args.pair_limit, "timeout": args.minimap2_timeout}
    write_summary(outdir / "summary.md", ctx)
    shutil.rmtree(outdir / "work", ignore_errors=True)
    inputs = {"units": {"path": str(args.units), "sha256": sha256(args.units)},
              "pafs": [{"assembly": r["query_id"], "path": str(pw / r["paf"]), "bytes": (pw / r["paf"]).stat().st_size} for r in rows],
              "reference": str(ref_path), "graph_check": str(graph_path) if graph_path else None}
    (outdir / "run.json").write_text(json.dumps({
        "script": "scripts/inversion_junctions.py", "repository_version": read_version(), "command": sys.argv,
        "minimap2": mm_version, "realign": Minimap2.REALIGN, "selfmap": Minimap2.SELFMAP, "pairmap": Minimap2.PAIRMAP,
        "timeout_s": args.minimap2_timeout, "inputs": inputs,
        "parameters": {k: str(v) for k, v in vars(args).items()}, "wall_s": round(time.time() - started, 1),
        "errors": [a for a, _ in errors]}, indent=1) + "\n")
    if not args.no_plots:
        (outdir / "dotplots").mkdir()
        for chrom, panels in plots.items():
            try:
                plot_maps(outdir / "dotplots" / "{}.png".format(chrom), chrom, panels)
            except Exception as err:  # the tables are written; a figure is not worth the run
                errors.append(("dot plot {}".format(chrom), "{}: {}".format(type(err).__name__, err)))
    print("Results written to {}".format(outdir))
    print("Junctions used: {}; realigned: {}; breakpoints: {}; sharing groups: {}; maps: {} of {} done; repeat pairs: {}; "
          "errors: {}".format(sum(1 for r in jrows if r["junction_id"]), sum(1 for r in jrows if r["realigned"] == "yes"),
                              len(bprows), len(groups), sum(1 for r in maprows if r["status"] == "done"), len(maprows),
                              len(reps), len(errors)))
    for a, e in errors:
        print("  ERROR {}: {}".format(a, e.strip().splitlines()[-1]), file=sys.stderr)
    return 1 if errors else 0


def read_version():
    try:
        return (REPO / "VERSION").read_text().strip()
    except OSError:
        return "unknown version"


if __name__ == "__main__":
    sys.exit(main())
