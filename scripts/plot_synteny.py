#!/usr/bin/env python3
"""Synteny plots through the reference: every assembly's sequences on one chromosome, joined to the next track (zip 032).

For each region (a reference chromosome, or a stretch of one), one track per assembly: the reference first, then the
others by species in plot_genes.py's order (MZ, AC, MC, AS, YH, CV, DT, RC), each species' RefSeq assembly first and
family units together. A track holds the assembly's sequences that carry Kumar et al.'s blocks on that chromosome
(forward asm5 alignments; primary, at least 10 kb, identity at least 30%, from sequences with at least 2 Mb of such
blocks: summarize_pairwise.py's filters, read as inversion_junctions.py reads them). Each sequence is turned to its
main strand on the whole chromosome (the strand of most of its aligned bases) and laid out in reference order. Blocks
are blue where they run in their track's orientation and red where they are inverted against it. Ribbons join
neighbouring tracks where their blocks align to the same reference stretch (composed through the reference, the option
spec section 7 recommends): grey where the two run the same way, red where one is inverted against the other.
Sequence absent from the reference has no ribbon, and a sequence that lies wholly inside an inversion cannot show it
(only one that spans a breakpoint can). Unless --no-sequences, each track also shows its assembly gaps (runs of at
least --gap-min N, black ticks) and its tandem-repeat density per --bin bp (teal; the share of the bin's 19-mers seen
at least --repeat-count times within the bin), which marks satellite arrays. Published units and candidates are marked
above the reference track.

Default regions: for each candidate of zip 028 (LG15c, LG22c), its chromosome whole and the candidate +-2 Mb (--zoom).

Outputs, in <scratch>/pairwise/<version>/synteny/<UTC stamp>/:
  <region>.png, <region>.pdf   one figure per region (ribbons rasterized in the PDF)
  tracks.tsv                    per region and assembly: its sequences and their orientation, blocks, aligned reference
                                bases, inverted stretches (reference Mb, at least --min-inverted bp, a direct block
                                ends one), assembly gaps, tandem-repeat bases (bins at least half tandem)
  blocks.tsv                    every block drawn, clipped to its region, with its orientation in the track
  run.json                      inputs, parameters, timings
A dry run unless --go; never overwrites. Exit status: 0 when every assembly was read, 1 if any failed (the others are
drawn), 2 if it refused to start.
"""
import argparse
import bisect
import collections
import concurrent.futures
import datetime
import json
import math
import multiprocessing
import re
import sys
import time
import traceback
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pafkit  # noqa: E402
import summarize_pairwise as sp  # noqa: E402
import inversion_junctions as ij  # noqa: E402

DEFAULT_SCRATCH = Path.home() / "scratch" / "ga-alignment"
SPECIES_ORDER = ("MZ", "AC", "MC", "AS", "YH", "CV", "DT", "RC")      # as in plot_genes.py
DIRECT, INVERTED, RIBBON, TANDEM, INK = "#257de0", "#ec4647", "#bdbdbd", "#0f9d8a", "#333333"
K = 19
H, T = 0.09, 0.13          # half the height of a block, and the height of the tandem row above it (track units)


# ---------------------------------------------------------------- regions

def parse_spec(text):
    """'LG22' (the whole chromosome) or 'LG22:30200000-38466051'; either end may be left out."""
    chrom, sep, span = text.partition(":")
    if not sep:
        return chrom, None, None, ""
    a, _, b = span.partition("-")
    number = lambda s: int(s.replace(",", "").replace("_", "")) if s.strip() else None
    return chrom, number(a), number(b), ""


def default_specs(candidates, zoom):
    out = []
    for unit, chrom, a, b in candidates:
        out += [(chrom, None, None, ""), (chrom, a - zoom, b + zoom, unit)]
    return out


def resolve(spec, lengths):
    """The region a spec names, clipped to its chromosome; None when nothing of it is left."""
    chrom, a, b, note = spec
    n = lengths[chrom]
    start, end = max(0, a or 0), min(n, n if b is None else b)
    if end <= start:
        return None
    whole = (start, end) == (0, n)
    label = chrom if whole else "{}_{:.2f}-{:.2f}Mb".format(chrom, start / 1e6, end / 1e6)
    return {"chrom": chrom, "start": start, "end": end, "label": label, "note": note, "whole": whole}


# ---------------------------------------------------------------- reading an assembly

def brief(r):
    return {k: r[k] for k in ("qname", "qlen", "qs", "qe", "strand", "tname", "ts", "te", "block", "matches")}


def identity_block(tname, length):
    return {"qname": tname, "qlen": length, "qs": 0, "qe": length, "strand": "+", "tname": tname, "ts": 0,
            "te": length, "block": length, "matches": length}


def gap_runs(seq, min_len):
    """Runs of at least min_len N (either case): [(start, end)]."""
    return [(m.start(), m.end()) for m in re.finditer(rb"[Nn]{%d,}" % max(1, min_len), seq)]


def tandem_density(seq, bin_size, count, k=K):
    """Per bin, the share of the bin's 19-mers (those without N) seen at least count times within the bin; None
    without numpy."""
    try:
        import numpy as np
    except ImportError:
        return None
    lut = np.full(256, 4, dtype=np.uint8)
    for i, c in enumerate(b"ACGT"):
        lut[c] = lut[c + 32] = i
    arr = lut[np.frombuffer(seq, dtype=np.uint8)]
    out = np.zeros((len(arr) + bin_size - 1) // bin_size, dtype=np.float32)
    for b in range(len(out)):
        chunk = arr[b * bin_size:(b + 1) * bin_size + k - 1]
        m = min(bin_size, len(chunk) - k + 1)
        if m <= 0:
            continue
        bad = np.concatenate(([0], np.cumsum(chunk == 4)))
        ok = (bad[k:k + m] - bad[:m]) == 0
        if not ok.any():
            continue
        c = chunk.astype(np.uint64)
        code = np.zeros(m, dtype=np.uint64)
        for j in range(k):
            code = (code << np.uint64(2)) | c[j:j + m]
        _, counts = np.unique(code[ok], return_counts=True)
        out[b] = counts[counts >= count].sum() / ok.sum()
    return out


def read_assembly(task):
    started = time.time()
    try:
        out = _read_assembly(task)
    except Exception:
        out = {"assembly": task["assembly"], "error": traceback.format_exc()}
    out["seconds"] = round(time.time() - started, 1)
    return out


def _read_assembly(task):
    p, tnames, lengths = task["params"], task["tnames"], task["lengths"]
    if task["paf"]:
        primary, totals, _, _ = ij.read_pass1(task["paf"], set(tnames.values()), p)
        blocks = {c: [brief(r) for r in ij.chromosome_blocks(primary, totals, t, p)] for c, t in tnames.items()}
    else:                                   # the reference, aligned to itself
        blocks = {c: [identity_block(t, lengths[c])] for c, t in tnames.items()}
    names = sorted({b["qname"] for bs in blocks.values() for b in bs})
    labels, gaps, density, seq_error = {}, {}, {}, ""
    try:
        prov = pafkit.provenance_sequences(task["genome"])
        labels = {n: prov[n].get("chr_name") or "" for n in names if n in prov}
    except (OSError, ValueError):
        pass
    if task["sequences"] and names:
        try:
            seqs = ij.read_sequences(task["genome"], names)
            missing = sorted(set(names) - set(seqs))
            if missing:
                raise KeyError("not in the genome file: " + ", ".join(missing))
            for n, s in seqs.items():
                gaps[n] = gap_runs(s, task["gap_min"])
                density[n] = tandem_density(s, task["bin"], task["repeat_count"])
        except Exception as e:  # the blocks are still drawn
            gaps, density, seq_error = {}, {}, "{}: {}".format(type(e).__name__, e)
    return {"assembly": task["assembly"], "error": None, "blocks": blocks, "labels": labels, "gaps": gaps,
            "density": density, "seq_error": seq_error}


def run_tasks(func, tasks, jobs):
    """func over tasks, jobs at a time (fork), each reported as it finishes; results in task order."""
    results = [None] * len(tasks)

    def report(i, r):
        results[i] = r
        if r.get("error"):
            state = "FAILED: " + r["error"].strip().splitlines()[-1]
        else:
            state = "{} blocks{}".format(sum(len(v) for v in r["blocks"].values()),
                                         "; sequences not read: " + r["seq_error"] if r["seq_error"] else "")
        print("  {:<24} {:>6.0f} s  {}".format(r["assembly"], r["seconds"], state), flush=True)
    if jobs <= 1 or len(tasks) <= 1:
        for i, t in enumerate(tasks):
            report(i, func(t))
        return results
    ctx = multiprocessing.get_context("fork")
    with concurrent.futures.ProcessPoolExecutor(max_workers=jobs, mp_context=ctx) as pool:
        futures = {pool.submit(func, t): i for i, t in enumerate(tasks)}
        for f in concurrent.futures.as_completed(futures):
            report(futures[f], f.result())
    return results


# ---------------------------------------------------------------- tracks

def q_at(b, r):
    """The query position of reference position r inside block b (linear within the block)."""
    f = (r - b["ts"]) / max(1, b["te"] - b["ts"])
    return b["qs"] + f * (b["qe"] - b["qs"]) if b["strand"] == "+" else b["qe"] - f * (b["qe"] - b["qs"])


def clip(b, start, end):
    """A block cut to the reference stretch [start, end), or None."""
    ts, te = max(b["ts"], start), min(b["te"], end)
    if te <= ts:
        return None
    if (ts, te) == (b["ts"], b["te"]):
        return dict(b)
    q1, q2 = sorted((q_at(b, ts), q_at(b, te)))
    out = dict(b, ts=ts, te=te, qs=int(round(q1)), qe=int(round(q2)))
    out["block"] = max(out["qe"] - out["qs"], te - ts)
    out["matches"] = int(b["matches"] * (te - ts) / max(1, b["te"] - b["ts"]))
    return out


def weighted_median(pairs):
    pairs = sorted(pairs)
    half, acc = sum(w for _, w in pairs) / 2, 0
    for value, w in pairs:
        acc += w
        if acc >= half:
            return value
    return pairs[-1][0]


def inverted_stretches(blocks, min_len):
    """Reference intervals of consecutive inverted blocks (in reference order; a direct block ends a stretch) of at
    least min_len bp."""
    out, cur = [], None
    for b in sorted(blocks, key=lambda b: (b["ts"], b["te"])):
        if b["rel"] == "-":
            cur = [b["ts"], b["te"]] if cur is None else [cur[0], max(cur[1], b["te"])]
        elif cur is not None:
            out.append(cur)
            cur = None
    if cur is not None:
        out.append(cur)
    return [(a, z) for a, z in out if z - a >= min_len]


def build_track(assembly, res, region, min_inverted):
    """Segments (one per sequence, turned to its main strand on the whole chromosome, in reference order) and the
    region's blocks placed on them; None when the assembly has no block in the region."""
    chrom, start, end = region["chrom"], region["start"], region["end"]
    blocks = res["blocks"].get(chrom, [])
    strand_bp = collections.defaultdict(lambda: [0, 0])
    for b in blocks:
        strand_bp[b["qname"]][b["strand"] == "-"] += b["te"] - b["ts"]
    clipped = [c for c in (clip(b, start, end) for b in blocks) if c]
    if not clipped:
        return None
    by_seq = collections.defaultdict(list)
    for b in clipped:
        by_seq[b["qname"]].append(b)
    segs = [{"qname": q, "label": res["labels"].get(q, ""), "q0": min(b["qs"] for b in bs), "q1": max(b["qe"] for b in bs),
             "flip": strand_bp[q][1] > strand_bp[q][0],
             "order": weighted_median([((b["ts"] + b["te"]) / 2, b["te"] - b["ts"]) for b in bs])}
            for q, bs in by_seq.items()]
    segs.sort(key=lambda s: (s["order"], s["qname"]))
    space, x = (end - start) * 0.01, 0.0
    for s in segs:
        s["x0"] = x
        x += s["q1"] - s["q0"]
        s["x1"] = x
        x += space
    seg_of = {s["qname"]: s for s in segs}
    for b in clipped:
        b["rel"] = "+" if (b["strand"] == "+") != seg_of[b["qname"]]["flip"] else "-"
    clipped.sort(key=lambda b: (b["ts"], b["te"]))
    return {"assembly": assembly, "segments": segs, "seg_of": seg_of, "blocks": clipped, "length": x - space,
            "inverted": inverted_stretches(clipped, min_inverted), "gaps": res["gaps"], "density": res["density"]}


def x_at(track, q, qname):
    s = track["seg_of"][qname]
    return s["x0"] + (s["q1"] - q if s["flip"] else q - s["q0"])


def ribbons(upper, lower, min_len):
    """Every reference stretch that blocks of both tracks cover, at least min_len bp: its x on each track, and
    whether the two run the same way."""
    out = []
    lows = lower["blocks"]
    starts = [b["ts"] for b in lows]
    longest = max((b["te"] - b["ts"] for b in lows), default=0)
    for a in upper["blocks"]:
        for b in lows[bisect.bisect_left(starts, a["ts"] - longest):bisect.bisect_left(starts, a["te"])]:
            r0, r1 = max(a["ts"], b["ts"]), min(a["te"], b["te"])
            if r1 - r0 < min_len:
                continue
            xa = (x_at(upper, q_at(a, r0), a["qname"]), x_at(upper, q_at(a, r1), a["qname"]))
            xb = (x_at(lower, q_at(b, r0), b["qname"]), x_at(lower, q_at(b, r1), b["qname"]))
            out.append({"r0": r0, "r1": r1, "upper": xa, "lower": xb, "same": (xa[1] - xa[0]) * (xb[1] - xb[0]) > 0})
    return out


def track_order(assemblies, reference):
    """The reference first; then by species, each species' RefSeq assembly and its family unit first, family units
    together."""
    reps = {ij.species_of(a): a for a in ij.pl.REPRESENTATIVES}

    def key(a):
        code, fam = ij.species_of(a), ij.family_of(a)
        rep = reps.get(code)
        rank = 0 if a == rep else 1 if rep is not None and fam == ij.family_of(rep) else 2
        return (SPECIES_ORDER.index(code) if code in SPECIES_ORDER else len(SPECIES_ORDER), code, rank, fam, a)
    return [reference] + sorted((a for a in assemblies if a != reference), key=key)


def gaps_in(track, seg):
    return [(max(a, seg["q0"]), min(z, seg["q1"])) for a, z in track["gaps"].get(seg["qname"], [])
            if z > seg["q0"] and a < seg["q1"]]


def tandem_bins(track, seg, bin_size):
    """[(query start, query end, share)] for the bins inside a segment."""
    d = track["density"].get(seg["qname"])
    if d is None:
        return []
    lo, hi = int(seg["q0"]) // bin_size, min((int(seg["q1"]) - 1) // bin_size, len(d) - 1)
    return [(max(i * bin_size, seg["q0"]), min((i + 1) * bin_size, seg["q1"]), float(d[i])) for i in range(lo, hi + 1)]


def tandem_stretches(track, bin_size, share=0.5):
    """For the reference track: stretches of bins at least `share` tandem, merged (query = reference coordinates)."""
    out = []
    for s in track["segments"]:
        for a, z, d in tandem_bins(track, s, bin_size):
            if d < share:
                continue
            if out and a <= out[-1][1]:
                out[-1][1] = z
            else:
                out.append([a, z])
    return out


# ---------------------------------------------------------------- the figure

def nice_step(span, target=10):
    for step in (1e4, 2e4, 5e4, 1e5, 2e5, 5e5, 1e6, 2e6, 5e6, 1e7):
        if span / step <= target:
            return int(step)
    return int(2e7)


def segment_text(s):
    return "{}{}{}".format(s["qname"], " ({})".format(s["label"]) if s["label"] else "",
                           ", shown reversed" if s["flip"] else "")


def plot_region(png, pdf, title, tracks, links, units, region, args):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection, PolyCollection
    from matplotlib.colors import to_rgba
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    start, end = region["start"], region["end"]
    n = len(tracks)
    width = max(t["length"] for t in tracks)
    fig_h = 0.45 * n + 2.4
    fig, ax = plt.subplots(figsize=(13, fig_h))
    fig.subplots_adjust(left=0.105, right=0.99, top=1 - 0.95 / fig_h, bottom=1.3 / fig_h)
    ys = {t["assembly"]: -i for i, t in enumerate(tracks)}
    band, last = True, None
    for t in tracks:                                     # species on alternating bands
        code = ij.species_of(t["assembly"])
        if code != last:
            band, last = not band, code
        if band:
            ax.axhspan(ys[t["assembly"]] - 0.5, ys[t["assembly"]] + 0.5, color="#f3f3f3", lw=0, zorder=0)
    polys, faces = [], []
    for (up, low), pairs in links.items():
        yu, yl = ys[up] - H, ys[low] + H + T
        for r in pairs:
            (a0, a1), (b0, b1) = r["upper"], r["lower"]
            polys.append([(a0, yu), (a1, yu), (b1, yl), (b0, yl)])
            faces.append(to_rgba(RIBBON, 0.7) if r["same"] else to_rgba(INVERTED, 0.5))
    if polys:
        ax.add_collection(PolyCollection(polys, facecolors=faces, edgecolors="none", zorder=1, rasterized=True))
    for t in tracks:
        yt = ys[t["assembly"]]
        ax.add_collection(LineCollection([[(s["x0"], yt), (s["x1"], yt)] for s in t["segments"]], colors="#8c8c8c",
                                         linewidths=0.8, zorder=2))
        rects, cols = [], []
        for b in t["blocks"]:
            x0, x1 = sorted((x_at(t, b["qs"], b["qname"]), x_at(t, b["qe"], b["qname"])))
            rects.append([(x0, yt - H), (x1, yt - H), (x1, yt + H), (x0, yt + H)])
            cols.append(DIRECT if b["rel"] == "+" else INVERTED)
        ax.add_collection(PolyCollection(rects, facecolors=cols, edgecolors=cols, linewidths=0.3, zorder=3))
        ticks, cells, shades = [], [], []
        for s in t["segments"]:
            for a, z in gaps_in(t, s):
                xm = (x_at(t, a, s["qname"]) + x_at(t, z, s["qname"])) / 2
                ticks.append([(xm, yt - H - 0.05), (xm, yt + H + 0.03)])
            for a, z, d in tandem_bins(t, s, args.bin):
                if d >= 0.1:
                    xa, xb = sorted((x_at(t, a, s["qname"]), x_at(t, z, s["qname"])))
                    cells.append([(xa, yt + H + 0.02), (xb, yt + H + 0.02), (xb, yt + H + T), (xa, yt + H + T)])
                    shades.append(to_rgba(TANDEM, 0.25 + 0.75 * min(1.0, d)))
            if (len(t["segments"]) > 1 or s["flip"]) and s["x1"] - s["x0"] >= 0.06 * width:
                ax.text(s["x0"], yt - H - 0.03, segment_text(s), ha="left", va="top", fontsize=4.5, color="#555555",
                        zorder=5)
        if ticks:
            ax.add_collection(LineCollection(ticks, colors="black", linewidths=0.6, zorder=4))
        if cells:
            ax.add_collection(PolyCollection(cells, facecolors=shades, edgecolors="none", zorder=3))
    ref, rq = tracks[0], tracks[0]["segments"][0]["qname"]
    for u in units:                                      # units and candidates above the reference track
        a, z = max(u["bp1_start"], start), min(u["bp2_end"], end)
        if z <= a:
            continue
        xa, xz = x_at(ref, a, rq), x_at(ref, z, rq)
        yb = H + T + 0.2
        ax.plot([xa, xa, xz, xz], [yb - 0.08, yb, yb, yb - 0.08], color=INK, lw=0.8, zorder=5)
        for k in (1, 2):
            p0, p1 = u["bp{}_start".format(k)], u["bp{}_end".format(k)]
            if start <= p0 <= end or start <= p1 <= end:
                ax.plot([x_at(ref, min(max(p0, start), end), rq), x_at(ref, min(max(p1, start), end), rq)], [yb, yb],
                        color=INK, lw=3, solid_capstyle="butt", zorder=5)
        ax.text((xa + xz) / 2, yb + 0.04, "{} ({})".format(u["unit"], "candidate" if u["kind"] == "candidate" else
                                                           "Kumar et al."), ha="center", va="bottom", fontsize=6.5,
                color=INK, zorder=5)
    ax.set_xlim(-0.005 * width, 1.005 * width)
    ax.set_ylim(-(n - 1) - 0.6, H + T + 0.55)
    ax.set_yticks([ys[t["assembly"]] for t in tracks])
    ax.set_yticklabels([t["assembly"] for t in tracks], fontsize=7)
    ax.tick_params(axis="y", length=0)
    step = nice_step(width)
    ticks = list(range(0, int(width) + 1, step))
    ax.set_xticks(ticks)
    ax.set_xticklabels(["{:g}".format(v / 1e6) for v in ticks], fontsize=7)
    ax.set_xlabel("Mb along each track, from its first aligned base", fontsize=7)
    top = ax.secondary_xaxis("top", functions=(lambda x: x + start, lambda r: r - start))
    rstep = nice_step(end - start)
    rticks = list(range(int(math.ceil(start / rstep) * rstep), end + 1, rstep))
    top.set_xticks(rticks)
    top.set_xticklabels(["{:g}".format(v / 1e6) for v in rticks], fontsize=7)
    top.set_xlabel("Reference position on {} (Mb), for the top track".format(region["chrom"]), fontsize=7)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    fig.text(0.01, 1 - 0.12 / fig_h, title, ha="left", va="top", fontsize=9)
    handles = [Patch(facecolor=DIRECT, label="aligned block, in its track's orientation"),
               Patch(facecolor=INVERTED, label="inverted: a block against its track, or a ribbon between tracks"),
               Patch(facecolor=RIBBON, label="ribbon: the same reference stretch, the same orientation"),
               Line2D([], [], color="black", lw=0.8, label="assembly gap (a run of at least {:,} N)".format(args.gap_min)),
               Patch(facecolor=TANDEM, label="tandem repeats (darker: more of the {:g} kb bin)".format(args.bin / 1000))]
    fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.105, 0.38 / fig_h), ncol=3, fontsize=7,
               frameon=False)
    fig.text(0.01, 0.1 / fig_h, "Blocks: forward asm5 alignments to the reference with Kumar et al.'s filters (primary, "
             "at least 10 kb, identity at least 30%, sequences with at least 2 Mb of blocks). Each sequence is turned to "
             "its main strand on the whole chromosome and placed in reference order; one wholly inside an inversion cannot "
             "show it. Ribbons join stretches aligned to the same reference stretch; sequence absent from the reference "
             "has none.", ha="left", va="bottom", fontsize=6, color="#555555", wrap=True)
    fig.savefig(png, dpi=200)
    fig.savefig(pdf, dpi=300)
    plt.close(fig)


# ---------------------------------------------------------------- main

def parse_args(argv):
    defaults = vars(sp.parse_args([]))
    a = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    a.add_argument("--version", default="PW_v1", help="the pairwise version folder (default: %(default)s)")
    a.add_argument("--preset", default="asm5")
    a.add_argument("--scratch", type=Path, default=DEFAULT_SCRATCH)
    a.add_argument("--region", action="append", help="LG22, or LG22:30200000-38466051, either end optional (repeatable; "
                                                      "default: each candidate's chromosome, whole and around it)")
    a.add_argument("--zoom", type=int, default=2_000_000, help="bases each side of a candidate in its default zoom")
    a.add_argument("--units", type=Path, default=ij.REPO / "published" / "kumar2025_suppfile4_breakpoints.tsv")
    a.add_argument("--candidates", type=Path, help="unit, chromosome, bp1, bp2 (default: LG15 and LG22 from zip 028)")
    a.add_argument("--only", action="append", help="only these assemblies (repeatable; the reference is always drawn)")
    for key in ij.SP_KEYS:                # Kumar et al.'s filters; the other keys only complete summarize_pairwise's Params
        a.add_argument("--" + key.replace("_", "-"), type=type(defaults[key]), default=defaults[key],
                       help="a block filter, as in summarize_pairwise.py (default: %(default)s)"
                       if key in ("min_identity", "min_block", "min_contig") else argparse.SUPPRESS)
    a.add_argument("--min-inverted", type=int, default=100_000, help="inverted stretches listed from this length")
    a.add_argument("--min-ribbon", type=int, default=1_000, help="shortest shared reference stretch drawn as a ribbon")
    a.add_argument("--gap-min", type=int, default=10, help="shortest run of N drawn as an assembly gap")
    a.add_argument("--bin", type=int, default=10_000, help="bin of the tandem-repeat density")
    a.add_argument("--repeat-count", type=int, default=10, help="a 19-mer seen this often within a bin is tandem")
    a.add_argument("--no-sequences", action="store_true", help="skip reading the genomes: no gaps or tandem repeats")
    a.add_argument("--stamp", help=argparse.SUPPRESS)
    a.add_argument("--go", action="store_true", help="read and write; otherwise a dry run")
    pafkit.add_throttle_arguments(a)
    return a.parse_args(argv)


def libraries():
    out = []
    for name, use in (("matplotlib", "no figures"), ("numpy", "no tandem repeats")):
        try:
            out.append("{} {}".format(name, __import__(name).__version__))
        except ImportError:
            out.append("{} MISSING ({})".format(name, use))
    return ", ".join(out)


def describe(spec):
    chrom, a, b, _ = spec
    return chrom if a is None and b is None else "{}:{}-{}".format(chrom, "" if a is None else max(0, a),
                                                                    "" if b is None else b)


def main(argv=None, deps=None, now=None):
    args = parse_args(argv)
    p = sp.Params(args)
    pw = Path(args.scratch).expanduser() / "pairwise" / args.version
    rows = [r for r in pafkit.read_manifest(pw) if r["direction"] == "forward" and r["preset"] == args.preset
            and r["exit_status"] == "0" and (not args.only or r["query_id"] in args.only)]
    candidates = ij.read_candidates(args.candidates)
    specs = [parse_spec(t) for t in args.region] if args.region else default_specs(candidates, args.zoom)
    stamp = args.stamp or (now or datetime.datetime.now(datetime.timezone.utc)).strftime("%Y%m%d-%H%M%S")
    outdir = pw / "synteny" / stamp
    jobs = max(1, getattr(args, "max_jobs", None) or 1)
    print("plot_synteny.py ({}): {} forward {} runs in {}; regions {}; genomes {}; {} at a time".format(
        ij.read_version(), len(rows), args.preset, pw, ", ".join(describe(s) for s in specs),
        "not read" if args.no_sequences else "read for gaps and tandem repeats", jobs))
    if not args.go:
        print("Libraries: {}".format(libraries()))
        for r in rows:
            print("  {:<24} {}".format(r["query_id"], r["paf"]))
        print("Dry run: nothing has been read or written. Add --go to write\n  {}".format(outdir))
        return 0
    if outdir.exists():
        print("STOP: {} already exists, and this script never overwrites.".format(outdir), file=sys.stderr)
        return 2
    started = time.time()
    deps = deps or pafkit.load_deps()
    ref_path = deps.locate(deps.reference_id)
    prov = pafkit.provenance_sequences(ref_path)
    tname_of = {e["chr_name"]: n for n, e in prov.items() if e.get("chr_name")}
    length_of = {e["chr_name"]: int(e["length"]) for e in prov.values() if e.get("chr_name")}
    missing = sorted({s[0] for s in specs if s[0] not in tname_of})
    if missing:
        print("STOP: the reference has no sequence labelled {}".format(", ".join(missing)), file=sys.stderr)
        return 2
    regions, skipped, seen = [], [], set()
    for spec in specs:
        r = resolve(spec, length_of)
        if r is None:
            skipped.append(spec)
        elif r["label"] not in seen:
            seen.add(r["label"])
            regions.append(r)
    tnames = {c: tname_of[c] for c in sorted({r["chrom"] for r in regions}, key=ij.chrom_key)}
    common = {"params": p, "tnames": tnames, "lengths": {c: length_of[c] for c in tnames},
              "sequences": not args.no_sequences, "gap_min": args.gap_min, "bin": args.bin,
              "repeat_count": args.repeat_count}
    tasks = [dict(common, assembly=deps.reference_id, paf=None, genome=str(ref_path))]
    tasks += [dict(common, assembly=r["query_id"], paf=str(pw / r["paf"]), genome=str(deps.locate(r["query_id"])))
              for r in rows if r["query_id"] != deps.reference_id]
    print("Reading {} assemblies on {} ...".format(len(tasks), ", ".join(tnames)), flush=True)
    results = run_tasks(read_assembly, tasks, jobs)
    errors = [(r["assembly"], r["error"]) for r in results if r.get("error")]
    seq_errors = [(r["assembly"], r["seq_error"]) for r in results if not r.get("error") and r["seq_error"]]
    good = {r["assembly"]: r for r in results if not r.get("error")}
    if deps.reference_id not in good:
        print("STOP: the reference could not be read", file=sys.stderr)
        for a, e in errors:
            print("  ERROR {}: {}".format(a, e.strip().splitlines()[-1]), file=sys.stderr)
        return 1
    order = track_order(list(good), deps.reference_id)
    units = ij.load_units(args.units, candidates)
    outdir.mkdir(parents=True)
    trows, brows, drawn, notes = [], [], [], []
    for region in regions:
        label, chrom = region["label"], region["chrom"]
        tracks = []
        for asm in order:
            t = build_track(asm, good[asm], region, args.min_inverted)
            if t is None:
                trows.append({"region": label, "assembly": asm, "species": ij.species_of(asm),
                              "note": "no block in the region"})
                continue
            tracks.append(t)
            gaps = [g for s in t["segments"] for g in gaps_in(t, s)]
            tandem = sum(z - a for s in t["segments"] for a, z, d in tandem_bins(t, s, args.bin) if d >= 0.5)
            trows.append({"region": label, "order": len(tracks), "assembly": asm, "species": ij.species_of(asm),
                          "sequences": "; ".join("{} {}-{} {}".format(segment_text(dict(s, flip=False)), int(s["q0"]),
                                                                       int(s["q1"]), "reversed" if s["flip"] else "forward")
                                                 for s in t["segments"]),
                          "blocks": len(t["blocks"]), "aligned_bp": sum(b["te"] - b["ts"] for b in t["blocks"]),
                          "inverted": "; ".join("{:.2f}-{:.2f}".format(a / 1e6, z / 1e6) for a, z in t["inverted"]),
                          "gaps": len(gaps), "gap_bp": sum(z - a for a, z in gaps),
                          "tandem_bp": "" if args.no_sequences or good[asm]["seq_error"] else int(tandem),
                          "note": "sequences not read" if good[asm]["seq_error"] else ""})
            brows += [{"region": label, "assembly": asm, "sequence": b["qname"],
                       "label": good[asm]["labels"].get(b["qname"], ""), "qs": b["qs"], "qe": b["qe"],
                       "strand": b["strand"], "in_track": b["rel"], "ts": b["ts"], "te": b["te"], "block": b["block"],
                       "matches": b["matches"]} for b in t["blocks"]]
        links = {(u["assembly"], l["assembly"]): ribbons(u, l, args.min_ribbon) for u, l in zip(tracks, tracks[1:])}
        here = [u for u in units if u["chromosome"] == chrom and u["bp1_start"] < region["end"]
                and u["bp2_end"] > region["start"]]
        title = "{} ({}), {}: {} assemblies, synteny through the reference {}".format(
            chrom, tnames[chrom], "the whole chromosome, {:.2f} Mb".format(region["end"] / 1e6) if region["whole"] else
            "{:.2f}-{:.2f} Mb{}".format(region["start"] / 1e6, region["end"] / 1e6,
                                        ", around " + region["note"] if region["note"] else ""),
            len(tracks), deps.reference_id)
        try:
            plot_region(outdir / (label + ".png"), outdir / (label + ".pdf"), title, tracks, links, here, region, args)
            drawn.append(label)
        except ImportError:
            print("  matplotlib missing: {} not drawn".format(label))
        inv = ["{} {}".format(t["assembly"], ", ".join("{:.2f}-{:.2f}".format(a / 1e6, z / 1e6) for a, z in t["inverted"]))
               for t in tracks if t["inverted"]]
        print("{}: {} tracks; inverted stretches of at least {:,} bp (reference Mb): {}".format(
            label, len(tracks), args.min_inverted, "; ".join(inv) or "none"))
        arrays = tandem_stretches(tracks[0], args.bin)
        if arrays and not args.no_sequences:
            print("  the reference's tandem arrays (bins at least half tandem; Mb): {}".format(
                ", ".join("{:.2f}-{:.2f}".format(a / 1e6, z / 1e6) for a, z in arrays)))
    for spec in skipped:
        notes.append("skipped {}: outside the chromosome".format(describe(spec)))
        print("Skipped {}: outside the chromosome".format(describe(spec)))
    pafkit.write_tsv(outdir / "tracks.tsv", ["region", "order", "assembly", "species", "sequences", "blocks",
                                             "aligned_bp", "inverted", "gaps", "gap_bp", "tandem_bp", "note"], trows)
    pafkit.write_tsv(outdir / "blocks.tsv", ["region", "assembly", "sequence", "label", "qs", "qe", "strand", "in_track",
                                             "ts", "te", "block", "matches"], brows)
    (outdir / "run.json").write_text(json.dumps({
        "script": "scripts/plot_synteny.py", "repository_version": ij.read_version(), "command": sys.argv,
        "regions": regions, "reference": str(ref_path), "pafs": [str(pw / r["paf"]) for r in rows],
        "parameters": {k: str(v) for k, v in vars(args).items()}, "notes": notes,
        "seconds": {r["assembly"]: r["seconds"] for r in results}, "wall_s": round(time.time() - started, 1),
        "errors": [a for a, _ in errors], "sequences_not_read": [a for a, _ in seq_errors]}, indent=1) + "\n")
    print("Results written to {} ({}) in {:.1f} min".format(outdir, ", ".join(drawn) or "no figures",
                                                            (time.time() - started) / 60))
    for a, e in errors:
        print("  ERROR {}: {}".format(a, e.strip().splitlines()[-1]), file=sys.stderr)
    for a, e in seq_errors:
        print("  ERROR {} (sequences not read; blocks drawn): {}".format(a, e), file=sys.stderr)
    return 1 if errors or seq_errors else 0


if __name__ == "__main__":
    sys.exit(main())
